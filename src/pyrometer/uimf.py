"""Reader for UIMF files -- the SQLite container the SLIM instrument writes.

Generic format decoding only: open a file, read its global and frame
parameters, decode per-scan spectra, sum them, bin them onto an m/z grid,
integrate an m/z window, and build an arrival-time profile. What counts as a
precursor or a product -- the m/z windows, the survival-yield arithmetic --
is not here; it is per-experiment and lives with the experiment (lab record,
task 82).

This module exists rather than a per-task decoder because the decode has a
failure mode that passes the obvious checks. Every scan row carries the
writer's own `NonZeroCount`, `BPI` and `TIC`, and a reading of the stream that
puts every intensity at the wrong bin still reproduces all three -- they are
blind to position. Only `BPI_MZ` catches it. A second implementation would
plausibly get it wrong and pass its own tests.

Format facts, each verified against the files and then pinned against
PNNL-Comp-Mass-Spec/UIMF-Library at commit 7b08449 (v3.7.4-147, 2026-05-25):

- `Frame_Scans.Intensities` is an LZF-compressed, run-length-zero-encoded
  int32 array. A negative element -n is a run of n zeros; a non-negative
  element is one bin's intensity.
- Two table generations coexist. The key-value `Global_Params`/`Frame_Params`
  are preferred here, with the legacy `Global_Parameters`/`Frame_Parameters`
  as fallback, so either writer generation reads.
- m/z is `(k*(t - t0))^2` with `t = bin * BinWidth * 10` (tenths of a
  nanosecond), `k = CalibrationSlope/1e4` and `t0 = CalibrationIntercept*1e4`
  -- i.e. `MzCalibrator` composed with how `UIMFDataReader` constructs it.
  Equivalently `(slope*(bin*BinWidth/1000 - intercept))^2`.

## The zero marker, and why it is a parameter

An encoder generation that wrote these files clamped zero runs at 32768 and
emitted a literal `0` after the clamp. `RlzEncode.Decode` upstream skips such
a zero -- but only when the preceding element was `short.MinValue` or
`int.MinValue` -- and comments it as "an old bug in the run-length zero
encoding". Reading that `0` as data instead shifts every later bin in the scan
up by one per clamp.

Both readings are offered because the two answer different questions:

- `ZERO_STRUCTURAL` (default) is the upstream-correct reading. Verified here
  by reproducing the writer's `BPI_MZ` on 7127 of 7127 scans.
- `ZERO_COUNTED` reproduces `uimfpy`, whose `decode()` guards the same skip on
  `previousValue < -1e10` -- unreachable for int32, so the skip never fires.
  Numbers already published from a uimfpy pipeline can only be reproduced
  under this reading, so it is available, named, and never the default.

The difference is small but one-signed, not noise: it injects one spurious
count per clamp per scan and shifts higher-m/z bins. Do not mix the two within
one comparison.
"""

import os
import sqlite3

import numpy as np

# Reading of a literal 0 that follows a clamped zero run. See the module
# docstring: these are not interchangeable, and results carrying one must say
# which.
ZERO_STRUCTURAL = "structural"
ZERO_COUNTED = "counted"
ZERO_MARKERS = (ZERO_STRUCTURAL, ZERO_COUNTED)

# The clamp values the upstream skip is guarded on.
_SHORT_MIN = -32768
_INT_MIN = -2147483648


class UimfError(Exception):
    """A UIMF file is missing, unreadable, or not shaped the way this reads it."""


def _lzf_decompress(src):
    """LZF decompression, the variant UIMF-Library's CLZF writes.

    Pure stdlib on purpose: adding a compiled LZF binding would put a fifth
    runtime dependency in the core for one file format.
    """
    out = bytearray()
    i, n = 0, len(src)
    while i < n:
        ctrl = src[i]
        i += 1
        if ctrl < 32:
            out += src[i:i + ctrl + 1]
            i += ctrl + 1
            continue
        length = ctrl >> 5
        if length == 7:
            length += src[i]
            i += 1
        length += 2
        ref = len(out) - ((ctrl & 0x1F) << 8) - src[i] - 1
        i += 1
        if ref < 0:
            raise UimfError("LZF back-reference before start of output")
        if ref + length <= len(out):
            out += out[ref:ref + length]          # non-overlapping: one slice
        else:
            for _ in range(length):               # overlapping run
                out.append(out[ref])
                ref += 1
    return bytes(out)


def decode_rlze(values, zero_marker=ZERO_STRUCTURAL):
    """Run-length-zero-encoded int array -> (bin indices, intensities).

    `values` is the decompressed int32 stream. Returns only the bins the file
    stores; everything else in the spectrum is zero.
    """
    if zero_marker not in ZERO_MARKERS:
        raise UimfError(f"zero_marker must be one of {ZERO_MARKERS}, got {zero_marker!r}")
    v = np.asarray(values, dtype=np.int64)        # int64: -(-2**31) overflows int32
    if v.size == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)

    if zero_marker == ZERO_STRUCTURAL:
        prev = np.empty_like(v)
        prev[0] = 0
        prev[1:] = v[:-1]
        skip = (v == 0) & ((prev == _SHORT_MIN) | (prev == _INT_MIN))
    else:
        skip = np.zeros(v.shape, dtype=bool)

    # A negative element advances the bin index by its magnitude and emits
    # nothing; a kept non-negative element occupies the current index and then
    # advances it by one; a skipped marker does neither.
    advance = np.where(v < 0, -v, 1)
    advance[skip] = 0
    start = np.concatenate(([0], np.cumsum(advance)[:-1]))

    emit = (v >= 0) & ~skip
    return start[emit], v[emit]


class MzCalibrator:
    """TOF <-> m/z for one frame: `mz = (k*(t - t0))^2`, t in tenths of ns."""

    def __init__(self, k, t0, bin_width_ns=1.0):
        self.k = float(k)
        self.t0 = float(t0)
        self.bin_width_ns = float(bin_width_ns)

    @property
    def _tenths_ns_per_bin(self):
        return self.bin_width_ns * 10.0

    def bin_to_tof(self, b):
        return np.asarray(b, dtype=float) * self._tenths_ns_per_bin

    def tof_to_mz(self, tof):
        return (self.k * (np.asarray(tof, dtype=float) - self.t0)) ** 2

    def bin_to_mz(self, b):
        return self.tof_to_mz(self.bin_to_tof(b))

    def mz_to_tof(self, mz):
        return np.sqrt(np.asarray(mz, dtype=float)) / self.k + self.t0

    def mz_to_bin(self, mz):
        return self.mz_to_tof(mz) / self._tenths_ns_per_bin

    def __repr__(self):
        return (f"MzCalibrator(k={self.k!r}, t0={self.t0!r}, "
                f"bin_width_ns={self.bin_width_ns!r})")


def bin_points(mz, intensity, mz_low, mz_high, bin_width, per_point_offset=0):
    """Accumulate (m/z, intensity) points onto a uniform m/z grid.

    Bin centres are `arange(mz_low, mz_high, bin_width)` and bin j spans
    `[centre_j - bin_width/2, centre_j + bin_width/2)`. Two edge bins receive
    nothing by construction: the lowest centre (nothing can fall below the
    first edge and still be in range) and the highest. Returns
    `(centres, summed_intensity)`.

    `per_point_offset` is added to every stored point's intensity before
    accumulation. It is 0 here. Instrument conventions that treat a recorded
    zero as one count pass 1, and doing so is an experiment-level choice, not
    a property of the format -- so it is the caller's to make and to record.
    """
    centres = np.arange(mz_low, mz_high, bin_width)
    edges = (centres + (centres + bin_width)) / 2.0
    acc = np.zeros(centres.shape)
    mz = np.asarray(mz)
    if mz.size:
        idx = np.digitize(mz, edges)
        keep = (idx != 0) & (idx < centres.size)
        np.add.at(acc, idx[keep],
                  np.asarray(intensity, dtype=float)[keep] + per_point_offset)
    return centres, acc


class UimfFile:
    """One UIMF file, opened read-only.

    Usable as a context manager. Every accessor raises `UimfError` with the
    path in the message rather than letting a sqlite3 error surface from
    several frames down.
    """

    def __init__(self, path):
        self.path = os.fspath(path)
        if not os.path.isfile(self.path):
            raise UimfError(f"no UIMF file at {self.path}")
        try:
            self._con = sqlite3.connect(f"file:{self.path}?mode=ro", uri=True)
        except sqlite3.Error as exc:
            raise UimfError(f"cannot open {self.path}: {exc}") from exc
        self._tables = {r[0] for r in self._query(
            "SELECT name FROM sqlite_master WHERE type IN ('table','view')")}
        if "Frame_Scans" not in self._tables:
            raise UimfError(f"{self.path} has no Frame_Scans table -- not a UIMF file?")
        self._calibrators = {}

    # -- plumbing ---------------------------------------------------------

    def _query(self, sql, params=()):
        try:
            return self._con.execute(sql, params).fetchall()
        except sqlite3.Error as exc:
            raise UimfError(f"{self.path}: query failed ({exc}): {sql}") from exc

    def close(self):
        self._con.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False

    def __repr__(self):
        return f"UimfFile({self.path!r})"

    # -- parameters -------------------------------------------------------

    @property
    def global_params(self):
        """Global parameters as a dict of raw strings, key-value table preferred."""
        if "Global_Params" in self._tables:
            rows = self._query("SELECT ParamName, ParamValue FROM Global_Params")
            if rows:
                return {k: v for k, v in rows}
        if "Global_Parameters" not in self._tables:
            raise UimfError(f"{self.path}: no global parameter table")
        cur = self._con.execute("SELECT * FROM Global_Parameters LIMIT 1")
        cols = [d[0] for d in cur.description]
        row = cur.fetchone()
        if row is None:
            raise UimfError(f"{self.path}: Global_Parameters is empty")
        return {c: (str(v) if v is not None else None) for c, v in zip(cols, row)}

    def _global(self, *names, cast=float):
        gp = self.global_params
        for n in names:
            if gp.get(n) not in (None, ""):
                return cast(gp[n])
        raise UimfError(f"{self.path}: none of {names} present in global parameters")

    @property
    def bins(self):
        """Number of TOF bins in a frame."""
        return int(self._global("Bins", cast=float))

    @property
    def bin_width_ns(self):
        return self._global("BinWidth")

    @property
    def instrument(self):
        gp = self.global_params
        return gp.get("InstrumentName") or gp.get("Instrument_Name")

    @property
    def date_started(self):
        return self.global_params.get("DateStarted")

    @property
    def frame_numbers(self):
        return [r[0] for r in self._query(
            "SELECT DISTINCT FrameNum FROM Frame_Scans ORDER BY FrameNum")]

    def frame_params(self, frame):
        """One frame's parameters as a dict of raw strings."""
        if "Frame_Params" in self._tables:
            rows = self._query(
                "SELECT k.ParamName, p.ParamValue FROM Frame_Params p "
                "JOIN Frame_Param_Keys k ON k.ParamID = p.ParamID "
                "WHERE p.FrameNum = ?", (frame,))
            if rows:
                return {k: v for k, v in rows}
        if "Frame_Parameters" not in self._tables:
            raise UimfError(f"{self.path}: no frame parameter table")
        cur = self._con.execute(
            "SELECT * FROM Frame_Parameters WHERE FrameNum = ?", (frame,))
        cols = [d[0] for d in cur.description]
        row = cur.fetchone()
        if row is None:
            raise UimfError(f"{self.path}: no Frame_Parameters row for frame {frame}")
        return {c: (str(v) if v is not None else None) for c, v in zip(cols, row)}

    def calibrator(self, frame=1):
        """`MzCalibrator` for one frame, built the way UIMFDataReader builds it."""
        if frame not in self._calibrators:
            fp = self.frame_params(frame)
            try:
                slope = float(fp["CalibrationSlope"])
                intercept = float(fp["CalibrationIntercept"])
            except (KeyError, TypeError, ValueError) as exc:
                raise UimfError(
                    f"{self.path}: frame {frame} has no usable "
                    f"CalibrationSlope/CalibrationIntercept") from exc
            self._calibrators[frame] = MzCalibrator(
                slope / 10000.0, intercept * 10000.0, self.bin_width_ns)
        return self._calibrators[frame]

    def average_tof_length_ns(self, frame=1):
        """Mean time between TOF trigger pulses -- the scan-to-drift-time step."""
        return float(self.frame_params(frame)["AverageTOFLength"])

    # -- spectra ----------------------------------------------------------

    def scan_numbers(self, frame=1):
        return [r[0] for r in self._query(
            "SELECT ScanNum FROM Frame_Scans WHERE FrameNum = ? ORDER BY ScanNum",
            (frame,))]

    def iter_scans(self, frame=1, zero_marker=ZERO_STRUCTURAL):
        """Yield `(scan, bin indices, intensities)` for every stored scan.

        Scans the writer stored as empty are skipped, not yielded as zeros.
        """
        for scan, blob in self._query(
                "SELECT ScanNum, Intensities FROM Frame_Scans WHERE FrameNum = ? "
                "ORDER BY ScanNum", (frame,)):
            if not blob:
                continue
            vals = np.frombuffer(_lzf_decompress(blob), dtype="<i4")
            b, inten = decode_rlze(vals, zero_marker)
            yield scan, b, inten

    def scan_points(self, frame, scan, zero_marker=ZERO_STRUCTURAL):
        """One scan as `(m/z, intensity)` over the bins the file stores."""
        rows = self._query(
            "SELECT Intensities FROM Frame_Scans WHERE FrameNum = ? AND ScanNum = ?",
            (frame, scan))
        if not rows:
            raise UimfError(f"{self.path}: no frame {frame} scan {scan}")
        blob = rows[0][0]
        if not blob:
            return np.empty(0), np.empty(0, np.int64)
        b, inten = decode_rlze(np.frombuffer(_lzf_decompress(blob), dtype="<i4"),
                               zero_marker)
        return self.calibrator(frame).bin_to_mz(b), inten

    def summed_spectrum(self, frame=1, zero_marker=ZERO_STRUCTURAL):
        """Whole-frame spectrum summed over scans, as `(m/z, intensity)`.

        Dense over `bins`, so the m/z axis is every TOF bin the frame defines,
        not only the occupied ones.
        """
        nbins = self.bins
        acc = np.zeros(nbins, dtype=np.int64)
        for _, b, inten in self.iter_scans(frame, zero_marker):
            inside = b < nbins
            np.add.at(acc, b[inside], inten[inside])
        return self.calibrator(frame).bin_to_mz(np.arange(nbins)), acc

    def binned_spectrum(self, mz_low, mz_high, bin_width, frame=1,
                        zero_marker=ZERO_STRUCTURAL, per_point_offset=0):
        """Whole-frame spectrum accumulated onto a uniform m/z grid.

        Points are binned scan by scan, as the instrument's own analysis does,
        so `per_point_offset` (see `bin_points`) applies per stored point per
        scan -- not once per occupied m/z bin.
        """
        cal = self.calibrator(frame)
        centres = np.arange(mz_low, mz_high, bin_width)
        edges = (centres + (centres + bin_width)) / 2.0
        acc = np.zeros(centres.shape)
        for _, b, inten in self.iter_scans(frame, zero_marker):
            if b.size == 0:
                continue
            idx = np.digitize(cal.bin_to_mz(b), edges)
            keep = (idx != 0) & (idx < centres.size)
            np.add.at(acc, idx[keep], inten[keep].astype(float) + per_point_offset)
        return centres, acc

    def window_intensity(self, mz_low, mz_high, frame=1,
                         zero_marker=ZERO_STRUCTURAL, per_point_offset=0):
        """Total intensity in a closed m/z window `[mz_low, mz_high]`.

        Integrates the points directly, so the answer does not depend on any
        binning grid. A window taken off a grid via `binned_spectrum` instead
        includes whatever the grid's half-bin edges pull in; the two agree
        only when the window edges fall on bin edges.
        """
        cal = self.calibrator(frame)
        total = 0.0
        for _, b, inten in self.iter_scans(frame, zero_marker):
            if b.size == 0:
                continue
            mz = cal.bin_to_mz(b)
            sel = (mz >= mz_low) & (mz <= mz_high)
            total += float(inten[sel].sum() + per_point_offset * int(sel.sum()))
        return total

    def arrival_time_profile(self, mz_low, mz_high, frame=1,
                             zero_marker=ZERO_STRUCTURAL, per_point_offset=0):
        """Intensity in an m/z window against drift time -- `(ms, intensity)`.

        Drift time is `scan * AverageTOFLength`, the TOF pulse period, so the
        axis is uniform over every scan the frame declares, including the ones
        the writer stored as empty.
        """
        cal = self.calibrator(frame)
        fp = self.frame_params(frame)
        try:
            nscans = int(float(fp["Scans"]))
        except (KeyError, TypeError, ValueError) as exc:
            raise UimfError(f"{self.path}: frame {frame} declares no scan count") from exc
        prof = np.zeros(nscans)
        for scan, b, inten in self.iter_scans(frame, zero_marker):
            if b.size == 0 or scan >= nscans:
                continue
            mz = cal.bin_to_mz(b)
            sel = (mz >= mz_low) & (mz <= mz_high)
            prof[scan] += float(inten[sel].sum() + per_point_offset * int(sel.sum()))
        drift_ms = np.arange(nscans) * self.average_tof_length_ns(frame) * 1e-6
        return drift_ms, prof


def open_uimf(path):
    """Open a UIMF file read-only. Sugar for `UimfFile(path)`."""
    return UimfFile(path)

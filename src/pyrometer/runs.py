"""Reader for clockwork-acquired UIMF runs, decoded through mainspring.

A clockwork acquisition writes each run as a pair: `<stem>.uimf`, one frame per
repetition, and `<stem>.summed.uimf`, the same repetitions summed into one
frame -- FALKOR's shape. Both are WAL-mode SQLite files written by mainspring,
and the method that acquired them travels inside them with its SHA-256. This
module opens such a pair and hands back the summed spectrum on the native TOF
axis or a stated m/z grid, the repetitions for QC, and a provenance record.
The decode is mainspring's; nothing here re-implements it.

**Optional.** mainspring is the `clockwork` extra
(`uv sync --extra clockwork`), imported only when a run is opened, so
`import pyrometer.runs` works without it and `open_run` says what to install.

**Arrival profiles are mainspring's too.** `Run.arrival_profile` is
`mainspring.analysis.summed_profile` over the raw frames of the repetitions
the caller names, and `Run.summed_arrival_profile` the same over the summed
file's one frame; `window_sum` reads a channel's sum inside its arrival
window off such a profile, `smooth_profile` is `gaussian_smooth` at the
profile's own tick, and `arrival_statistics` reads mainspring's `centroid`,
`fwhm`, `median`, `rise_10_90` and `local_maxima` on that smoothed profile.
Nothing here chooses a width: the smoother's sigma and the maxima floor are
required at every call, as they are upstream, and travel in the result
(lab record, task 146; mainspring 1.15.0).

**FALKOR-era files are refused, and stay with `pyrometer.uimf`.** This is
scope, not a decode defect: this module reads what clockwork writes, and the
older files keep the frozen reader their archived numbers were produced with.
Since mainspring 1.13.0 the two decoders agree on those files bin for bin -- a
literal 0 after a zero run clamped at 32768 is skipped, `uimf.ZERO_STRUCTURAL`'s
reading -- and on the files mainspring wrote they always did (lab record, tasks
112 and 117). A file is accepted only if it carries `MainspringWriter`.

**Files are opened in place, immutable, and nothing is written beside them.**
`UimfFile(path, immutable=True)` opens `mode=ro&immutable=1`, so a WAL-mode file
gets no `-wal` or `-shm` (the default open creates both). Immutable reads skip
WAL replay, so a file with a non-empty `-wal` beside it, which holds commits its
`.uimf` has not received, is refused rather than read without them. mainspring
refuses the same file, and any it cannot read exactly that way, with
`NotImmutable`, which `open_run` reports as a `RunError` carrying its reason.

## What is refused

A run is accepted only when it is finished and says how it was acquired: a
mainspring writer stamp, no hot write-ahead log, every frame carrying its
completion marker, no method frame short of its repetitions, a summed file
that is one frame covering its whole method frame, a usable calibration that
is the same in every frame of both files, and a `ClockworkMethodText` whose
SHA-256 equals the stored `ClockworkMethodHash` and is the same text in both
files. The hash is taken over the text as stored or, as clockwork 1.2 defines
it (its method-file-format doc), with the `file_stem` line left out. A run whose writer recorded an outcome other than completed is
refused; one whose writer predates the outcome (`unknown`) is not. A summed
total below the raw sum is *not* refused -- that is a QC finding about the
acquisition, not a property of the format.

## The two conventions a caller must state

- **Stored point.** A point is a bin mainspring returns, which is a non-zero
  intensity: a literal 0 in the stream advances the bin and is not a point.
  `pyrometer.uimf` keeps such zeros as points, so the same `per_point_offset`
  inflates the two readers differently wherever literal zeros occur. That is
  why `Run.binned_spectrum` takes the offset with no default.
- **The m/z axis** is mainspring's `Calibration`: UIMF-Library's
  `(slope*(t - intercept))^2` with `t = bin*BinWidth/1000` us, clamped at the
  intercept so that the first ~100 bins read m/z 0 rather than a mirror image.
  It is `pyrometer.uimf.MzCalibrator` above the clamp. `TimeOffset` is a
  recording gate in ns, carried in the provenance and applied by neither
  reader.
"""

import contextlib
import hashlib
import os
import tomllib
from dataclasses import asdict, dataclass

import numpy as np

from .uimf import bin_points

# The run outcomes that do not mean "this run was cut short". `unknown` is
# what every file from a writer older than the outcome field reports.
_ACCEPTED_OUTCOMES = ("completed", "unknown")

_EXTRA_HINT = ("pyrometer.runs needs mainspring: install the `clockwork` extra "
               "(`uv sync --extra clockwork`, or pip install 'pyrometer[clockwork]')")


class RunError(Exception):
    """A run is missing, unfinished, unprovenanced, or not a clockwork run."""


def _mu():
    """`mainspring.uimf`, imported on first use."""
    try:
        import mainspring.uimf as mu
    except ImportError as exc:
        raise RunError(_EXTRA_HINT) from exc
    return mu


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _float(extra, name):
    v = extra.get(name)
    return None if v in (None, "") else float(v)


def _int(extra, name):
    v = extra.get(name)
    return None if v in (None, "") else int(float(v))


@dataclass(frozen=True)
class Provenance:
    """What a run's two files say about how it was acquired and written.

    Read by name from `Global_Params` and the frame parameters, never by
    ParamID: clockwork's IDs are assigned per file. `method` is
    `method_text` parsed as TOML; `method_hash` is the stored hash, which
    `open_run` has already checked against the text. `time_offset_ns` is
    recorded, not applied (module docstring). `bin_width_text` is the string as
    stored, beside the float, because the writer stores it with float noise.
    """

    summed_path: str
    summed_sha256: str
    raw_path: "str | None"
    raw_sha256: "str | None"
    mainspring_version: str
    mainspring_commit: "str | None"
    writer: str
    clockwork_version: "str | None"
    console_version: "str | None"
    acquisition_method: "str | None"
    method_text: str
    method_hash: str
    method: dict
    conditions_text: "str | None"
    box_state: "str | None"
    instrument: str
    date_started: str
    run_outcome: str
    detector_bits: "int | None"
    full_scale_v: "float | None"
    channel_offset_v: "float | None"
    inverted: "bool | None"
    tof_intensity_type: str
    bins: int
    bin_width_ns: float
    bin_width_text: str
    time_offset_ns: float
    calibration_slope: float
    calibration_intercept: float
    pusher_period_ns: float
    scans: int
    accumulations: int
    repetitions: int
    raw_frames: "int | None"

    def as_dict(self):
        """JSON-ready, for a results file. The method text is kept; its parse
        is dropped as derivable from it."""
        d = asdict(self)
        d.pop("method")
        return d


class Run:
    """One clockwork run, opened in place and immutable. Use `open_run`.

    Usable as a context manager; after `close` every accessor raises
    `RunError`. The summed file is required, the raw file optional (it is
    often not kept, or not copied); the repetition accessors raise `RunError`
    without it. A file whose size or mtime has moved since `open_run` hashed
    it is no longer the run in `provenance`: the next read raises `RunError`
    (mainspring's `NotImmutable`, reason `changed`), and the caller reopens.
    """

    def __init__(self, summed, raw, provenance):
        self._summed = summed
        self._raw = raw
        self._closed = False
        self.provenance = provenance
        self._summed_frame = None

    def close(self):
        self._closed = True
        self._summed_frame = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False

    def __repr__(self):
        return f"Run({self.provenance.summed_path!r})"

    def _require_open(self):
        if self._closed:
            raise RunError(f"{self!r} is closed")

    @contextlib.contextmanager
    def _reading(self):
        """Every read of a file: refused once closed, and mainspring's
        immutable-open refusals reported as `RunError` with their reason."""
        self._require_open()
        try:
            yield
        except _mu().NotImmutable as exc:
            raise RunError(f"{exc.path}: no longer readable as opened "
                           f"({exc.reason}): {exc}") from exc

    def _calibration(self):
        mu = _mu()
        p = self.provenance
        return mu.Calibration(p.calibration_slope, p.calibration_intercept,
                              p.bin_width_ns)

    # -- the summed spectrum ---------------------------------------------

    def summed_frame(self):
        """The summed file's one frame as a mainspring `SparseFrame`.

        Scans by TOF bins, sparse -- the source for anything not offered
        below, such as an arrival-time profile (`scan_axis_ms`).
        """
        if self._summed_frame is None:
            with self._reading():
                self._summed_frame = self._summed.read_frame(
                    self._summed.frame_numbers()[0])
        self._require_open()
        return self._summed_frame

    def summed_bins(self):
        """Summed spectrum on the native TOF axis: int64, length `bins`.

        Summed over every scan of the summed file. Index `i` is TOF bin `i`;
        `mz_axis()` is its m/z.
        """
        sf = self.summed_frame()
        acc = np.zeros(sf.bins, dtype=np.int64)
        np.add.at(acc, sf.bin_index, sf.intensity.astype(np.int64))
        return acc

    def mz_axis(self):
        """m/z at every integer TOF bin, mainspring's calibration (module
        docstring on the clamp below the intercept)."""
        return self._calibration().mz(np.arange(self.provenance.bins,
                                                dtype=np.float64))

    def scan_axis_ms(self):
        """Arrival time of every scan of the summed frame, ms:
        `scan * AverageTOFLength`."""
        p = self.provenance
        return np.arange(p.scans) * p.pusher_period_ns * 1e-6

    def binned_spectrum(self, mz_low, mz_high, bin_width, *, per_point_offset):
        """Summed spectrum accumulated onto a uniform m/z grid.

        The grid rule is `pyrometer.uimf.bin_points`'s exactly. Every stored
        point of every scan is binned, and `per_point_offset` is added once
        per such point -- required, because what a stored point *is* differs
        between this reader and `pyrometer.uimf` (module docstring).
        """
        sf = self.summed_frame()
        mz = self._calibration().mz(sf.bin_index.astype(np.float64))
        return bin_points(mz, sf.intensity.astype(np.int64), mz_low, mz_high,
                          bin_width, per_point_offset)

    # -- repetitions, from the raw file ----------------------------------

    def _require_raw(self):
        self._require_open()
        if self._raw is None:
            raise RunError(f"{self.provenance.summed_path}: no raw file beside "
                           "it, so no repetitions")

    def repetition_frames(self):
        """`repetition -> raw frame number`, ascending in repetition."""
        self._require_raw()
        with self._reading():
            g = self._raw.frame_grouping()
        return dict(sorted((g.repetition[f], f) for f in g.repetition))

    def repetition(self, k):
        """Repetition `k` (1-based) as a mainspring `SparseFrame`."""
        frames = self.repetition_frames()
        if k not in frames:
            raise RunError(f"{self.provenance.raw_path}: no repetition {k}")
        with self._reading():
            return self._raw.read_frame(frames[k])

    def iter_repetitions(self):
        """Yield `(repetition, SparseFrame)` in repetition order."""
        for k, frame in self.repetition_frames().items():
            with self._reading():
                sf = self._raw.read_frame(frame)
            yield k, sf

    def repetition_tic(self):
        """`repetition -> total ion current`, from the stored `TIC` column in
        one query -- the cheap QC view; no blob is decoded."""
        frames = self.repetition_frames()
        with self._reading():
            totals = self._raw.frame_totals()
        return {k: totals.get(f, 0.0) for k, f in frames.items()}

    def sum_repetitions(self):
        """The raw repetitions summed on the native TOF axis: int64, length
        `bins` -- to compare against `summed_bins()`."""
        acc = np.zeros(self.provenance.bins, dtype=np.int64)
        for _, sf in self.iter_repetitions():
            np.add.at(acc, sf.bin_index, sf.intensity.astype(np.int64))
        return acc

    # -- arrival profiles, through mainspring.analysis -------------------

    def arrival_profile(self, mz_window, repetitions):
        """The arrival-time profile of `mz_window` summed over `repetitions`,
        from the raw file: a mainspring `ScanProfile` -- `values` per scan
        (float64, read-only), `tick_ms` (one scan, `AverageTOFLength`), and
        `frames`, the raw frame numbers summed.

        `mainspring.analysis.summed_profile` over the raw frames of the
        repetitions given, in the order given: every stored point whose m/z
        lies in `(lo, hi)`, ends included, through each frame's own
        calibration, summed scan by scan. Which repetitions make the run --
        every one, or a first one left out -- is the caller's convention, so
        `repetitions` is required; `repetition_frames()` lists them. Raises
        `RunError` without a raw file, for an unknown repetition and for an
        empty set, and lets `summed_profile`'s `ValueError` through for a
        window that is not a finite ascending pair (lab record, task 146).
        """
        frames = self.repetition_frames()
        ks = [int(k) for k in repetitions]
        if not ks:
            raise RunError(f"{self.provenance.raw_path}: an arrival profile "
                           "needs at least one repetition")
        missing = [k for k in ks if k not in frames]
        if missing:
            raise RunError(f"{self.provenance.raw_path}: no repetition(s) "
                           f"{missing[:5]}")
        with self._reading():
            return _ma().summed_profile(self._raw, [frames[k] for k in ks],
                                        mz_window)

    def summed_arrival_profile(self, mz_window):
        """The same profile from the summed file's one frame: every
        repetition the writer summed, through the summed frame's calibration.
        Equal to `arrival_profile` over every repetition wherever the two
        files agree (`summed_bins` against `sum_repetitions`)."""
        with self._reading():
            return _ma().summed_profile(self._summed,
                                        self._summed.frame_numbers(), mz_window)


# -- reading a profile ----------------------------------------------------

def _ma():
    """`mainspring.analysis` (mainspring 1.15.0), imported on first use."""
    try:
        import mainspring.analysis as ma
    except ImportError as exc:
        raise RunError(_EXTRA_HINT) from exc
    return ma


def _profile_values(profile):
    values = np.asarray(getattr(profile, "values", profile), dtype=np.float64)
    if values.ndim != 1:
        raise ValueError(f"a profile is one-dimensional, not of shape {values.shape}")
    return values


def window_sum(profile, scan_window):
    """The intensity of `profile` inside `scan_window`: a channel's sum inside
    its arrival window.

    `scan_window` is `(lo, hi)` in scans of the profile's own axis, both ends
    included, as the arrival windows of an inventory are stated; a window
    relative to a mark (a guard-off scan) is shifted onto the axis by the
    caller before it is passed, and a channel read over its whole arrival
    passes `(0, values.size - 1)`. The window is clipped to the profile, so a
    window lying wholly outside it sums to 0; one in the wrong order is
    refused. `profile` is a `ScanProfile` or a one-dimensional array. The sum
    is float64 over stored intensities, so it is exact for integer counts
    (lab record, task 146).
    """
    values = _profile_values(profile)
    lo, hi = (int(v) for v in scan_window)
    if lo > hi:
        raise ValueError(f"scan_window must be (lo, hi) with lo <= hi, not "
                         f"{scan_window!r}")
    return float(values[max(lo, 0):hi + 1].sum())


def smooth_profile(profile, *, sigma_ms):
    """`profile` smoothed by `mainspring.analysis.gaussian_smooth` at the
    profile's own tick, with sigma = `sigma_ms`.

    Returns a `ScanProfile` with the same `tick_ms` and `frames`. `sigma_ms`
    is required, as it is upstream: no width is chosen here, and the width a
    statistic was read at is stated at every use and recorded beside it
    (`arrival_statistics` carries it). The smoother is zero-padded and
    non-negative: it cannot ring, and intensity within 5 sigma of either end
    is partly smoothed out through it.
    """
    ma = _ma()
    values = ma.gaussian_smooth(_profile_values(profile), tick_ms=profile.tick_ms,
                                sigma_ms=sigma_ms)
    values.flags.writeable = False
    return ma.ScanProfile(values=values, tick_ms=profile.tick_ms,
                          frames=profile.frames)


_STATISTICS = ("centroid", "fwhm", "median", "rise_10_90")


def arrival_statistics(profile, *, sigma_ms, maxima_fraction):
    """The arrival statistics of `profile`, read on `smooth_profile(profile,
    sigma_ms=sigma_ms)` with mainspring's definitions: `centroid` (over the
    half-maximum run around the peak), `fwhm`, `median`, `rise_10_90` (the
    leading edge's 10-90 % rise) and `local_maxima` (every local maximum at
    or above `maxima_fraction` of the largest value).

    Both keywords are required, as upstream: the width and the floor are the
    caller's at every use. Returns a dict carrying `sigma_ms`, `tick_ms`,
    `maxima_fraction` and `frames` beside each statistic in scans
    (`<name>_scans`) and in ms (`<name>_ms`: a position from scan 0, or a
    width). A statistic of a profile with nothing above zero is `None`, and
    `local_maxima` a list (lab record, task 146).
    """
    ma = _ma()
    smoothed = smooth_profile(profile, sigma_ms=sigma_ms)
    values = smoothed.values
    out = {"sigma_ms": float(sigma_ms), "tick_ms": smoothed.tick_ms,
           "maxima_fraction": float(maxima_fraction),
           "frames": list(smoothed.frames)}
    for name in _STATISTICS:
        scans = getattr(ma, name)(values)
        out[name + "_scans"] = scans
        out[name + "_ms"] = smoothed.ms(scans)
    maxima = ma.local_maxima(values, fraction=maxima_fraction)
    out["local_maxima_scans"] = None if maxima is None else maxima.tolist()
    out["local_maxima_ms"] = (None if maxima is None
                              else smoothed.ms(maxima).tolist())
    return out


# -- opening ----------------------------------------------------------------

def _pair(path):
    """`(summed, raw-or-None)` paths for a raw or a summed path."""
    mu = _mu()
    path = os.path.abspath(os.fspath(path))
    suffix = mu.SUMMED_SUFFIX
    if path.lower().endswith(suffix):
        summed = path
        raw = path[:-len(suffix)] + ".uimf"
        raw = raw if os.path.isfile(raw) else None
    elif path.lower().endswith(".uimf"):
        raw = path if os.path.isfile(path) else None
        summed = path[:-len(".uimf")] + suffix
    else:
        raise RunError(f"{path}: not a .uimf path")
    if not os.path.isfile(summed):
        raise RunError(f"{summed}: no summed file -- a run is read from its "
                       "summed file, the raw file optional (a FALKOR-era file "
                       "has none: read it with pyrometer.uimf)")
    return summed, raw


def _open(mu, src):
    """Open `src` immutable, in place; refuse a hot WAL or anything
    mainspring will not read immutable. Returns `(UimfFile, sha256)`."""
    log = mu.hot_write_ahead_log(src)
    if log is not None:
        raise RunError(f"{src}: {os.path.basename(log)} beside it still holds "
                       "commits -- the run did not close, or is in progress; "
                       "refused rather than read without them")
    try:
        f = mu.UimfFile(src, immutable=True)
    except mu.NotImmutable as exc:
        raise RunError(f"{src}: not readable immutable ({exc.reason}): {exc}") from exc
    return f, _sha256(src)


def _sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _without_file_stem(text):
    """The method text with its `file_stem` line left out: clockwork 1.2's
    hashed form, so one method acquired under two stems stamps one hash."""
    return "".join(line for line in text.splitlines(keepends=True)
                   if not line.lstrip().startswith("file_stem"))


def _check_file(mu, f, src):
    """The per-file refusals; returns `(global params, method text)`."""
    g = f.global_params()
    if not g.written_by:
        raise RunError(f"{src}: no MainspringWriter stamp -- not a file "
                       "mainspring wrote; a FALKOR-era file is read with "
                       "pyrometer.uimf")
    if g.run_outcome not in _ACCEPTED_OUTCOMES:
        raise RunError(f"{src}: the writer recorded run outcome "
                       f"{g.run_outcome!r}")
    frames = f.frame_numbers()
    if not frames:
        raise RunError(f"{src}: no frames")
    # Exact on a stamped file (checked above); immutable, `refresh` is refused.
    provisional = [n for n in frames if f.is_provisional(n)]
    if provisional:
        raise RunError(f"{src}: frame(s) {provisional} carry no "
                       "completion marker")
    text = g.extra.get("ClockworkMethodText")
    stored = g.extra.get("ClockworkMethodHash")
    if not text or not stored:
        raise RunError(f"{src}: no ClockworkMethodText/ClockworkMethodHash")
    if stored not in (_sha256_text(text), _sha256_text(_without_file_stem(text))):
        raise RunError(f"{src}: ClockworkMethodText does not hash to the stored "
                       "ClockworkMethodHash")
    return g, text


def _frame_axes(fp, g):
    return (fp.calibration_slope, fp.calibration_intercept, g.bin_width_ns,
            fp.average_tof_length_ns, fp.scans)


def open_run(path):
    """Open a clockwork run from its raw or its summed path. See the module
    docstring for what is refused; every refusal is a `RunError` naming the
    file and the reason."""
    mu = _mu()
    summed_src, raw_src = _pair(path)
    summed, summed_sha = _open(mu, summed_src)
    g, text = _check_file(mu, summed, summed_src)
    frames = summed.frame_numbers()
    grouping = summed.frame_grouping()
    if len(frames) != 1 or not grouping.grouped or not grouping.covers_whole(
            grouping.method_frame[frames[0]]):
        raise RunError(f"{summed_src}: not one frame covering its whole "
                       "method frame -- not a summed companion")
    fp = summed.frame_params(frames[0])
    cal = fp.calibration(g.bin_width_ns)
    if not (cal.done and cal.usable):
        raise RunError(f"{summed_src}: calibration not done or not usable")
    axes = _frame_axes(fp, g)
    repetitions = fp.repetitions

    raw = raw_sha = n_raw = None
    if raw_src is not None:
        raw, raw_sha = _open(mu, raw_src)
        g_raw, text_raw = _check_file(mu, raw, raw_src)
        if text_raw != text:
            raise RunError(f"{raw_src}: embeds a different method from "
                           f"{os.path.basename(summed_src)}")
        if g_raw.bins != g.bins or g_raw.bin_width_ns != g.bin_width_ns:
            raise RunError(f"{raw_src}: TOF axis differs from its summed file")
        rg = raw.frame_grouping()
        short = [m for m in rg.method_frame_numbers if rg.is_short(m)]
        if not rg.grouped or short:
            raise RunError(f"{raw_src}: method frame(s) {short} short of "
                           "their repetitions" if short else
                           f"{raw_src}: carries no repetition grouping")
        raw_frames = raw.frame_numbers()
        bad = [n for n in raw_frames
               if _frame_axes(raw.frame_params(n), g_raw) != axes]
        if bad:
            raise RunError(f"{raw_src}: frame(s) {bad[:5]} differ from the "
                           "summed frame in calibration, pusher period or "
                           "scans")
        n_raw = len(raw_frames)

    from mainspring.report import mainspring_commit
    ex = g.extra
    inverted = _int(ex, "ClockworkInverted")
    prov = Provenance(
        summed_path=summed_src, summed_sha256=summed_sha,
        raw_path=raw_src, raw_sha256=raw_sha,
        mainspring_version=_mainspring_version(),
        mainspring_commit=mainspring_commit(),
        writer=g.written_by,
        clockwork_version=ex.get("ClockworkVersion"),
        console_version=ex.get("ClockworkConsoleVersion"),
        acquisition_method=ex.get("AcquisitionMethod"),
        method_text=text, method_hash=ex["ClockworkMethodHash"],
        method=tomllib.loads(text),
        conditions_text=ex.get("ClockworkConditions"),
        box_state=ex.get("ClockworkBoxState"),
        instrument=g.instrument_name, date_started=g.date_started,
        run_outcome=g.run_outcome, detector_bits=g.detector_bits,
        full_scale_v=_float(ex, "ClockworkFullScale"),
        channel_offset_v=_float(ex, "ClockworkChannelOffset"),
        inverted=None if inverted is None else bool(inverted),
        tof_intensity_type=g.tof_intensity_type,
        bins=g.bins, bin_width_ns=g.bin_width_ns,
        bin_width_text=ex.get("BinWidth", ""),
        time_offset_ns=g.time_offset_ns,
        calibration_slope=fp.calibration_slope,
        calibration_intercept=fp.calibration_intercept,
        pusher_period_ns=fp.average_tof_length_ns,
        scans=fp.scans, accumulations=fp.accumulations,
        repetitions=repetitions, raw_frames=n_raw,
    )
    return Run(summed, raw, prov)


def _mainspring_version():
    """The installed mainspring's version, or a `RunError` naming the extra."""
    _mu()
    import mainspring
    return mainspring.__version__

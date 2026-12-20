"""The trajectory storage format: a self-describing Parquet event table.

One file per condition. A reader that has only the file -- no conditions
table, no workbench prose, no copy of this package -- can still say what the
file is, what each column means and in what unit, and where it came from,
because all of that travels in the file's own key/value metadata under the
`pyrometer` key.

What is stored
--------------
* **Required core**: `tof` (us) and `vx`, `vy`, `vz` (**km/s**). Without these
  four the file is not a trajectory and `read` refuses it.
* **Fixed superset**: canonical names, units and dtypes for every column a
  SIMION recording is known to export (`SUPERSET` below). Written when the
  write profile selects them.
* **Declared extras**: any column outside the superset, each registered in the
  metadata with a name, unit, dtype, description and source. `read` validates
  the core and hands back the rest generically, so this is a general-purpose
  trajectory store rather than a SIMION dump.
* **What a row is**: the condition block's `row_is`, `collision` or
  `timestep` (`ROW_IS`), absent meaning `collision`. Every estimator assumes
  collision rows, so the package's readers refuse a `timestep` file
  (`require_rows`); `read` itself refuses only when asked.
* **A flight's pair**: a `timestep` file is never alone. It is the companion
  of the collision file from the same flight, in the same directory; both
  condition blocks carry one `flight_id` and each names the other's basename
  as `companion`, and they agree on every other field but their own
  (`PAIR_OWN`). A timestep file also states its interval `dt_us` and its
  `sample_rule`, and carries the declared extras `tick` and `ticks`
  (`TIMESTEP_EXTRAS`). A collision file without a companion is legal and
  carries no marker: the absent field is the statement. `pair` checks the
  tie, `read_pair` reads both (lab record, tasks 134 and 136).
  `from_simion_pair` converts the recording program's two texts into the
  pair, refusing two texts that are not one flight (`flight_tie`), and
  `verify_pair` checks a pair against them (lab record, task 137).
* **What the tier-3 driver reads**: `pyrometer.tier3.measure_trajectory` takes
  the mass, atom count and gas from the condition block and the plateau from
  the workbench's `segments`, and reads three optional condition fields where
  a file carries them: `drive_axis` ("vx"/"vy"/"vz"), `drive_omega_rad_s` and
  `T_gas_K`. No file of record has them; absent, they are arguments (lab
  record, task 226).

Native values, converted on read
--------------------------------
Velocities are archived in **km/s exactly as SIMION exported them**, with the
unit in the column metadata; the documented x1e3 to m/s is applied by the
consumer (`pyrometer.data.load_trajectory`). Storing m/s would archive a value
one float rounding away from the instrument's, which is not defensible for a
file that is the only surviving copy.

Storage dtype, and why it is not the compute dtype
--------------------------------------------------
Float columns are stored **float32 by default** and `read` **always hands back
float64**. Those two facts belong together and neither is safe alone.

Storing float32 is defensible here because it is *measured* to be lossless
against the source, not because 7.2 decimal digits sounds like enough: SIMION
prints exactly six significant digits, and over ~330 M values spanning both
data trees not one loses its printed decimal on the round trip, the worst case
using 11.6 % of the available margin (lab record, task 63). That is a property
of a six-digit source, not of float32, so it is **checked rather than assumed**
-- `write` runs `decimal_preserved` over every column whenever the caller
declares how many significant digits the source carried, and raises rather
than silently dropping a digit. A future export with seven digits fails loudly.

`read` widens because storage dtype is not compute dtype. `np.mean` over 10^7
float32 values accumulates in float32, which loses far more than the storage
ever did, and the archived-outcome pins these arrays feed are held to 1e-9.
`float64` remains a permitted storage dtype for a source that needs it.

Physical layout
---------------
`tof` ascending, recorded as `sorted_by`, with row groups sized in *time* --
`ROW_GROUP_US` of flight each -- so `read(tof_range=...)` can skip whole row
groups on their `tof` statistics. Sizing in time rather than in rows is what
makes the same setting right for a 660-row/us ubiquitin condition and a
200-row/us bradykinin one. Encoding and compression level are measured rather
than assumed, and were re-measured when the storage dtype changed -- the right
answer at 4 bytes is the opposite of the right answer at 8. See `_ENCODING`.

Lab record, tasks 62 and 63, which also record why HDF5 was rejected and hold
the measurements behind `ROW_GROUP_US`, `_ENCODING` and `COMPRESSION_LEVEL`.
"""

import gzip
import hashlib
import importlib.metadata
import json
import os
import platform

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

#: 1: float64 storage, dtype pinned per column.
#: 2: storage dtype declared per column and permitted to be float32, with
#:    `read` always widening to float64 (lab record, task 63).
SCHEMA_VERSION = 2

#: Parquet file-level key the metadata document is stored under.
METADATA_KEY = b"pyrometer"

#: What a column may be stored as. `read` returns float64 regardless.
PERMITTED_DTYPES = ("int64", "float32", "float64")

#: Default storage dtype for float columns. See the module docstring: this is
#: only defensible alongside the `decimal_preserved` gate and a widening read.
DEFAULT_FLOAT_DTYPE = "float32"

_ARROW = {"int64": pa.int64(), "float32": pa.float32(),
          "float64": pa.float64()}

#: What one row of a file is, declared as `row_is` in its condition block.
#: `collision`: one row per HS1 collision, sampled at the ion's own collision
#: rate -- the recorded pool every estimator in the package de-weights
#: (`pyrometer.physics.ambient_weights`). `timestep`: one row per fixed
#: interval of flight time, already a time average; de-weighted as if it were
#: collisions it reads `T_amb_E` low by tens of kelvin, silently (lab record,
#: task 134).
ROW_IS = ("collision", "timestep")

#: A condition block without `row_is` is `collision`: every file written
#: before the field existed records one row per collision.
ROW_IS_DEFAULT = "collision"

#: What a `timestep` file's condition block must carry beyond what every file
#: does. `dt_us`: the sampling interval, us of flight time. `sample_rule`:
#: which step each row samples and which side of its exchange the velocity is
#: on. `flight_id`: the flight both files of the pair came from.
#: `companion`: the collision file's basename.
TIMESTEP_CONDITION = ("dt_us", "sample_rule", "flight_id", "companion")

#: Condition fields that belong to one file of a pair rather than to the
#: flight. The two condition blocks agree on every other field, `flight_id`
#: and `recording_side` among them.
PAIR_OWN = ("fname", "row_is", "companion", "dt_us", "sample_rule")

#: The sampling rule of the lab's wrapper (lab record, task 134): a tick lands
#: in a step with probability proportional to the step's length, so the rows,
#: each weighted by the ticks its step covered, are the time average. The
#: velocity is the one the step flew with; the post-exchange side would read
#: low by the collided fraction of the pre/post term.
SAMPLE_RULE = ("first time step ending at or past each tick; the velocity "
               "the step flew with, before HS1's exchange at its end")

#: How the recording program's JSON lines begin (`examples/simion/
#: pyrometer_hs1.lua`): the recording carries `PROGRAM_LINE` above SIMION's
#: header; a time stream's text *opens* with `TIME_STREAM_LINE`, which is how
#: `read_simion_text` knows to refuse it.
PROGRAM_LINE = "pyrometer_hs1: "
TIME_STREAM_LINE = "pyrometer_hs1_ts: "

#: The declared extras of a `timestep` file. `tick` and `ticks` are required
#: (`TIMESTEP_REQUIRED`): `ticks` is each row's weight in the time average,
#: and `tick[i+1] == tick[i] + ticks[i]` is what `verify` checks the stream
#: against. `collided` and `tof_full` are optional.
TIMESTEP_EXTRAS = {
    "tick": {"unit": "1", "dtype": "int64", "source": "the recording program",
             "description": "Index k of the first tick k*dt_us this row "
                            "samples."},
    "ticks": {"unit": "1", "dtype": "int64", "source": "the recording program",
              "description": "Ticks the sampled step covered (the row's "
                             "weight in the time average; 1 when dt_us "
                             "exceeds every step)."},
    "collided": {"unit": "1", "dtype": "int64",
                 "source": "the recording program",
                 "description": "1 if HS1 collided at the end of the sampled "
                                "step (the row's velocity is the one before "
                                "that exchange)."},
    "tof_full": {"unit": "us", "dtype": "float64",
                 "source": "the recording program",
                 "description": "Time of flight at the end of the sampled "
                                "step, %.17g."},
}
TIMESTEP_REQUIRED = ("tick", "ticks")


class StreamMismatch(ValueError):
    """A file whose rows are not the stream its consumer assumes."""


class PairMismatch(ValueError):
    """A companion that is missing, or two files that are not one flight."""


class ColumnSpec:
    """Canonical name, dtype, unit, meaning and originating SIMION header.

    `dtype` is the column's **default storage** dtype; a file declares what it
    actually used, and `read` widens floats to float64 either way.
    """

    __slots__ = ("name", "dtype", "unit", "description", "simion_header")

    def __init__(self, name, dtype, unit, description, simion_header=None):
        self.name = name
        self.dtype = dtype
        self.unit = unit
        self.description = description
        self.simion_header = simion_header

    def as_dict(self):
        return {"unit": self.unit, "dtype": self.dtype,
                "description": self.description,
                "simion_header": self.simion_header}

    def __repr__(self):
        return "<ColumnSpec {} {} [{}]>".format(self.name, self.dtype,
                                                self.unit)


# The fixed superset. Derived from the headers actually present across both
# data trees, which carry exactly two variants -- the legacy 12-column export
# ("Ion N","TOF","X","Y","Z","Vx","Vy","Vz","E","dE/dx","dE/dy","dE/dz") and
# the generated 14-column one, which adds "Mass" and "Charge". Both are covered
# here; a column outside this list must be declared as an extra.
SUPERSET = (
    ColumnSpec("ion_n", "int64", "1",
               "SIMION ion number: which flown ion the row belongs to.",
               "Ion N"),
    ColumnSpec("tof", DEFAULT_FLOAT_DTYPE, "us",
               "Time of flight at the recorded event, ascending.", "TOF"),
    ColumnSpec("mass_da", DEFAULT_FLOAT_DTYPE, "Da", "Ion mass.", "Mass"),
    ColumnSpec("charge", DEFAULT_FLOAT_DTYPE, "e",
               "Ion charge in elementary charges.", "Charge"),
    ColumnSpec("x", DEFAULT_FLOAT_DTYPE, "mm",
               "Ion position, first axis.", "X"),
    ColumnSpec("y", DEFAULT_FLOAT_DTYPE, "mm",
               "Ion position, second axis.", "Y"),
    ColumnSpec("z", DEFAULT_FLOAT_DTYPE, "mm",
               "Ion position, third axis.", "Z"),
    ColumnSpec("vx", DEFAULT_FLOAT_DTYPE, "km/s",
               "Ion velocity, first axis.", "Vx"),
    ColumnSpec("vy", DEFAULT_FLOAT_DTYPE, "km/s",
               "Ion velocity, second axis.", "Vy"),
    ColumnSpec("vz", DEFAULT_FLOAT_DTYPE, "km/s",
               "Ion velocity, third axis.", "Vz"),
    ColumnSpec("e", DEFAULT_FLOAT_DTYPE, "V",
               "Electrostatic potential at the ion (SIMION 'E').", "E"),
    ColumnSpec("de_dx", DEFAULT_FLOAT_DTYPE, "V/mm",
               "Potential gradient at the ion, first axis.", "dE/dx"),
    ColumnSpec("de_dy", DEFAULT_FLOAT_DTYPE, "V/mm",
               "Potential gradient at the ion, second axis.", "dE/dy"),
    ColumnSpec("de_dz", DEFAULT_FLOAT_DTYPE, "V/mm",
               "Potential gradient at the ion, third axis.", "dE/dz"),
)
SPECS = {c.name: c for c in SUPERSET}
SIMION_TO_CANONICAL = {c.simion_header: c.name for c in SUPERSET
                       if c.simion_header}

#: Without these four the file does not describe a trajectory.
REQUIRED = ("tof", "vx", "vy", "vz")

#: Write profiles. `core` keeps what the estimators read; `full` keeps every
#: column the source has. Both trees are archived `full`: a column the profile
#: drops is unrecoverable once the source text is gone, and `x`/`y`/`z` have a
#: consumer already (the axis-identification exploration, lab record task 23).
PROFILES = {
    "core": ("tof", "vx", "vy", "vz", "ion_n"),
    "full": None,                       # None -> everything present
}

# Row groups are sized in microseconds of flight, not in rows, so one setting
# suits every set regardless of collision rate. 200 us keeps the over-read
# under ~20 % on the narrowest segment any consumer windows to (the 1000 us
# TW-bias holds in pyrometer.data) and under ~7 % on a 3200 us CLOCK plateau,
# while leaving row groups large enough that compression does not suffer
# (measured: < 0.2 % size difference against 4x larger groups).
ROW_GROUP_US = 200.0
ROW_GROUP_MIN_ROWS = 16384
ROW_GROUP_MAX_ROWS = 1048576

COMPRESSION = "zstd"
COMPRESSION_LEVEL = 9

# Encoding, measured rather than assumed -- and **keyed on the storage dtype,
# because the answer inverts with the width** (lab record, tasks 62 and 63).
#
# At 8 bytes, BYTE_STREAM_SPLIT -- the standard advice for float columns -- is
# wrong here: SIMION prints about six significant digits, so consecutive rows
# share high bytes and zstd finds long matches across whole 8-byte words that
# splitting into byte planes destroys. Byte-splitting every float64 column came
# out 19-28 % *larger* than splitting none.
#
# At 4 bytes that argument evaporates: there is much less word-level redundancy
# to lose, and the byte planes are individually more compressible. Re-measured
# per column at float32, BYTE_STREAM_SPLIT wins on 10-13 of the float columns
# of three conditions from both trees (losing only on the two constant ones and
# on `x`), and takes a whole condition from 323.5 MB to 257.3 MB (-20 %) while
# also reading marginally faster. `tof` changes sides most clearly: 2.87 ->
# 1.97 MB split, against 3.88 -> 7.23 MB the other way at float64.
#
# So do not "simplify" this to one encoding for all floats. Each branch is the
# measured winner at its own width.
_ENCODING = {"int64": "DELTA_BINARY_PACKED",
             "float32": "BYTE_STREAM_SPLIT",
             "float64": "PLAIN"}


def encoding_for(name, dtype):
    return _ENCODING[dtype]


def decimal_preserved(values, significant_digits, dtype=None):
    """Does `dtype` keep every value's printed decimal? -> (ok, n_bad, margin).

    A value printed to N significant digits sits on a decimal grid of
    `q(x) = 10**(floor(log10|x|) - (N - 1))`. A narrowing cast preserves the
    printed decimal exactly when it lands nearer the value than half that step,
    so this is the check that a float32 archive still says what the source said
    -- not that the bits survive, but that the *digits* do.

    `margin` is the worst |error| as a fraction of the half-step: 0 is exact,
    1.0 is a lost digit. Over both data trees it measures 0.116 (lab record,
    task 63), so the guard is not close to firing -- which is the point of
    measuring it rather than trusting `FLT_DIG`.
    """
    a = np.asarray(values, dtype=np.float64)
    a = a[np.isfinite(a) & (a != 0.0)]
    if not a.size:
        return True, 0, 0.0
    narrowed = a.astype(np.dtype(dtype or DEFAULT_FLOAT_DTYPE)).astype(
        np.float64)
    q = 10.0 ** (np.floor(np.log10(np.abs(a))) - (significant_digits - 1))
    ratio = np.abs(narrowed - a) / (0.5 * q)
    n_bad = int(np.count_nonzero(ratio >= 1.0))
    return n_bad == 0, n_bad, float(ratio.max())


# ---------------------------------------------------------------------------
# metadata
# ---------------------------------------------------------------------------

def _versions():
    def v(name):
        try:
            return importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            return "unknown"

    return {"python": platform.python_version(), "numpy": v("numpy"),
            "pyarrow": v("pyarrow"), "pyrometer": v("pyrometer")}


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def source_provenance(path, header_line=None, **extra):
    """The provenance block for a file converted from `path`.

    Records the source's name, size and **sha256**, which is what lets the
    chain back to a source that is no longer held be verified rather than
    trusted: re-fetch, re-convert, compare.
    """
    out = {"source_name": os.path.basename(path),
           "source_bytes": os.path.getsize(path),
           "source_sha256": sha256_file(path)}
    if header_line is not None:
        out["source_header_line"] = header_line
    out.update(extra)
    return out


def _column_metadata(names, extras, stored=None):
    """Per-column block. `stored` overrides the default dtype with what was
    physically written, so the file declares its own storage width."""
    cols = {}
    for n in names:
        if n in SPECS:
            cols[n] = SPECS[n].as_dict()
        else:
            spec = dict(extras[n])
            for k in ("unit", "dtype", "description", "source"):
                if k not in spec:
                    raise ValueError(
                        "extra column {!r} must declare {!r}; got {}".format(
                            n, k, sorted(spec)))
            cols[n] = spec
        if stored and n in stored:
            cols[n]["dtype"] = stored[n]
    return cols


def metadata(path):
    """The `pyrometer` metadata document of an existing file."""
    return _read_metadata(pq.ParquetFile(path).schema_arrow)


def _read_metadata(schema):
    raw = (schema.metadata or {}).get(METADATA_KEY)
    if raw is None:
        raise ValueError(
            "not a pyrometer trajectory file: no {!r} key in the Parquet "
            "file metadata. The format is documented in pyrometer.traj; "
            "convert a SIMION export with traj.from_simion_text.".format(
                METADATA_KEY.decode()))
    return json.loads(raw.decode("utf-8"))


def row_is(doc):
    """What one row of the file is. -> (row_is, declared).

    `doc` is the metadata document (`metadata(path)`, or the second half of
    `read(..., meta=True)`). `declared` is False when the condition block has
    no `row_is` and `ROW_IS_DEFAULT` was applied, so a caller can say which.
    A value outside `ROW_IS` raises: a file that says something else about its
    rows has not been understood, and guessing is the hazard this exists for.
    """
    v = (doc.get("condition") or {}).get("row_is")
    if v is None:
        return ROW_IS_DEFAULT, False
    if v not in ROW_IS:
        raise ValueError(
            "condition block declares row_is {!r}; the format knows {}"
            .format(v, ", ".join(ROW_IS)))
    return v, True


_ROW_MEANS = {
    "collision": "one row per HS1 collision, sampled at the ion's own "
                 "collision rate",
    "timestep": "one row per fixed interval of flight time, already a time "
                "average",
}


def require_rows(doc, rows, consumer, path=None):
    """Refuse a file whose rows are not `rows`. -> the file's `row_is`.

    Raises `StreamMismatch` naming `consumer`, the file and both streams. The
    package's own readers call this before any column is read; call it
    yourself on `metadata(path)` before handing arrays from `read` to an
    estimator.
    """
    if rows not in ROW_IS:
        raise ValueError("rows must be one of {}; got {!r}".format(
            ", ".join(ROW_IS), rows))
    got, declared = row_is(doc)
    if got == rows:
        return got
    name = os.path.basename(path) if path else "this file"
    said = ("declares row_is {!r}".format(got) if declared else
            "has no row_is in its condition block, which reads as {!r}"
            .format(got))
    why = ("De-weighted as if it were collisions, a time stream reads T_amb_E "
           "and T_u low by tens of kelvin (lab record, task 134). Read the "
           "collision file of the same flight instead."
           if rows == "collision" else
           "A collision stream is rate-weighted and needs "
           "pyrometer.physics.ambient_weights before it is a time average.")
    raise StreamMismatch(
        "{} reads {} rows ({}), but {} {} ({}). {}".format(
            consumer, rows, _ROW_MEANS[rows], name, said, _ROW_MEANS[got],
            why))


def companion(doc):
    """The basename of the file's companion, or None if it names none."""
    return (doc.get("condition") or {}).get("companion")


def _check_condition(doc):
    """The condition-block rules `write` and `read` both enforce. -> row_is.

    Checks `doc`'s condition block and, for a timestep file, the declared
    metadata of its required extras; `_validate` adds the physical types.
    """
    rows, _ = row_is(doc)
    cond = doc.get("condition") or {}
    comp = cond.get("companion")
    if comp is not None:
        if (not isinstance(comp, str) or not comp or "/" in comp
                or "\\" in comp):
            raise ValueError(
                "companion must be the companion file's basename -- the two "
                "files of a flight share a directory; got {!r}".format(comp))
        fid = cond.get("flight_id")
        if not isinstance(fid, str) or not fid:
            raise ValueError(
                "a file naming a companion must carry the flight_id both "
                "files share; got {!r}".format(fid))
    if rows != "timestep":
        return rows
    missing = [k for k in TIMESTEP_CONDITION if cond.get(k) in (None, "")]
    if missing:
        raise ValueError(
            "a timestep file's condition block must carry {}; missing {}. A "
            "time stream is the companion of the collision file from the same "
            "flight (pyrometer.traj.tie writes both blocks)".format(
                ", ".join(TIMESTEP_CONDITION), ", ".join(missing)))
    dt = cond["dt_us"]
    if (isinstance(dt, bool) or not isinstance(dt, (int, float))
            or not np.isfinite(dt) or dt <= 0):
        raise ValueError("dt_us must be a positive number of microseconds; "
                         "got {!r}".format(dt))
    if not isinstance(cond["sample_rule"], str):
        raise ValueError("sample_rule must be a sentence; got {!r}".format(
            cond["sample_rule"]))
    cols = doc.get("columns") or {}
    for n in TIMESTEP_REQUIRED:
        spec = cols.get(n)
        if spec is None:
            raise ValueError(
                "a timestep file must carry the column {!r} (declared as in "
                "pyrometer.traj.TIMESTEP_EXTRAS)".format(n))
        if spec.get("dtype") != "int64" or spec.get("unit") != "1":
            raise ValueError(
                "timestep column {!r} declares dtype {!r}, unit {!r}; the "
                "format pins int64, '1'".format(n, spec.get("dtype"),
                                                spec.get("unit")))
    return rows


def tie(condition, *, flight_id, collision, timestep, dt_us,
        sample_rule=SAMPLE_RULE):
    """The condition blocks of one flight's pair. -> (collision, timestep).

    `condition` is the flight's block, what its collision file would carry
    alone; `collision` and `timestep` are the two files' basenames. Each block
    gets its own `fname` and `row_is`, the shared `flight_id`, and the other
    file as `companion`; the timestep block adds `dt_us` and `sample_rule`.
    Every other field is the flight's and is copied to both unchanged.
    """
    base = {k: v for k, v in (condition or {}).items() if k not in PAIR_OWN}
    base["flight_id"] = flight_id
    return (dict(base, fname=collision, row_is="collision",
                 companion=timestep),
            dict(base, fname=timestep, row_is="timestep", companion=collision,
                 dt_us=dt_us, sample_rule=sample_rule))


def _pair_problems(path, doc, other, odoc):
    """What stops two files being one flight's pair, as sentences."""
    a, b = doc.get("condition") or {}, odoc.get("condition") or {}
    name, oname = os.path.basename(path), os.path.basename(other)
    out = []
    if {row_is(doc)[0], row_is(odoc)[0]} != set(ROW_IS):
        out.append("both are {} files; a pair is one collision and one "
                   "timestep".format(row_is(doc)[0]))
    if companion(odoc) != name:
        out.append("{} names {!r} as its companion, not {}".format(
            oname, companion(odoc), name))
    if a.get("flight_id") != b.get("flight_id"):
        out.append("flight_id {!r} against {!r}".format(
            a.get("flight_id"), b.get("flight_id")))
    if a.get("recording_side") != b.get("recording_side"):
        out.append("recording_side {!r} against {!r}: both streams must be on "
                   "one side of the collision".format(
                       a.get("recording_side"), b.get("recording_side")))
    differ = sorted(k for k in set(a) | set(b)
                    if k not in PAIR_OWN + ("flight_id", "recording_side")
                    and a.get(k) != b.get(k))
    if differ:
        out.append("their condition blocks differ in {}".format(
            ", ".join(differ)))
    if (doc.get("workbench") or {}) != (odoc.get("workbench") or {}):
        out.append("their workbench blocks differ")
    return out


def pair(path):
    """The two files of `path`'s flight. -> (collision_path, timestep_path).

    `path` may be either file. `timestep_path` is None for a collision file
    that names no companion. Raises `PairMismatch` when the named companion is
    not beside the file, or when the two are not one flight: they must be one
    collision and one timestep file, name each other, and share `flight_id`,
    `recording_side`, the workbench and every condition field outside
    `PAIR_OWN`.
    """
    doc = metadata(path)
    rows = _check_condition(doc)
    comp = companion(doc)
    if comp is None:
        return path, None
    other = os.path.join(os.path.dirname(path), comp)
    if not os.path.exists(other):
        raise PairMismatch(
            "{} names its companion {!r}, which is not beside it in {}. The "
            "two files of a flight travel together; copy the companion in, "
            "or read the {} file alone".format(
                os.path.basename(path), comp,
                os.path.dirname(os.path.abspath(path)), rows))
    odoc = metadata(other)
    _check_condition(odoc)
    problems = _pair_problems(path, doc, other, odoc)
    if problems:
        raise PairMismatch("{} and its companion {} are not one flight: {}"
                           .format(os.path.basename(path), comp,
                                   "; ".join(problems)))
    return (path, other) if rows == "collision" else (other, path)


# ---------------------------------------------------------------------------
# write
# ---------------------------------------------------------------------------

def _row_group_rows(tof, row_group_us):
    span = float(tof[-1]) - float(tof[0])
    n = len(tof)
    if span <= 0.0:
        return max(ROW_GROUP_MIN_ROWS, min(n, ROW_GROUP_MAX_ROWS))
    rows = int(round(n * row_group_us / span))
    return max(ROW_GROUP_MIN_ROWS, min(rows, ROW_GROUP_MAX_ROWS))


def write(path, columns, *, profile="full", condition=None, workbench=None,
          provenance=None, extras=None, dtype=None, significant_digits=None,
          row_group_us=ROW_GROUP_US, compression=COMPRESSION,
          compression_level=COMPRESSION_LEVEL):
    """Write one condition's event table.

    `columns` maps canonical name -> 1-D numpy array, all the same length.
    Anything outside `SUPERSET` must be declared in `extras` as
    {name: {"unit", "dtype", "description", "source"}}. `condition`,
    `workbench` and `provenance` are free-form JSON-able dicts stored verbatim;
    `source_provenance` builds the usual `provenance`. What `condition` must
    say is checked here as `read` checks it: `row_is` absent or one of
    `ROW_IS`; a `companion` with its `flight_id`; and for a timestep file
    `TIMESTEP_CONDITION` and the columns `TIMESTEP_REQUIRED` (`tie` builds
    the two blocks of a pair, `TIMESTEP_EXTRAS` declares the columns).

    Float columns are cast to `dtype` (default `DEFAULT_FLOAT_DTYPE`), so a
    float64 array in gives a float32 archive out. **Declare
    `significant_digits=` whenever the source has a known printed precision**:
    every float column is then checked with `decimal_preserved` and the write
    is refused if the cast would drop a printed digit, which is what makes
    narrowing an archive defensible rather than merely small. Pass `None` only
    for a source whose precision is genuinely unknown.
    """
    extras = dict(extras or {})
    keep = PROFILES[profile] if profile in PROFILES else None
    if profile not in PROFILES:
        raise ValueError("unknown profile {!r}; have {}".format(
            profile, sorted(PROFILES)))
    order = [c.name for c in SUPERSET] + sorted(
        n for n in columns if n not in SPECS)
    names = [n for n in order
             if n in columns and (keep is None or n in keep)]

    missing = [n for n in REQUIRED if n not in names]
    if missing:
        raise ValueError(
            "the required core columns are {}; missing {} (profile {!r})"
            .format(", ".join(REQUIRED), ", ".join(missing), profile))
    undeclared = [n for n in names if n not in SPECS and n not in extras]
    if undeclared:
        raise ValueError(
            "column(s) {} are outside the fixed superset and must be declared "
            "in extras= with unit, dtype, description and source"
            .format(", ".join(undeclared)))
    _check_condition({"condition": condition,
                      "columns": _column_metadata(names, extras)})

    n_rows = len(columns[names[0]])
    fields, arrays = [], []
    stored, worst_margin = {}, {}
    for n in names:
        a = np.asarray(columns[n])
        if a.ndim != 1 or len(a) != n_rows:
            raise ValueError(
                "column {!r} has shape {}; expected 1-D of length {}".format(
                    n, a.shape, n_rows))
        declared = SPECS[n].dtype if n in SPECS else extras[n]["dtype"]
        # `dtype=` overrides the float storage width; ints are never narrowed.
        if declared != "int64" and dtype is not None:
            declared = dtype
        if declared not in PERMITTED_DTYPES:
            raise ValueError(
                "column {!r}: dtype {!r} is not supported; the format stores "
                "{}".format(n, declared, ", ".join(PERMITTED_DTYPES)))
        if declared == "int64" and a.dtype != np.int64:
            raise ValueError(
                "column {!r} is {} but the schema pins it to int64. Cast "
                "deliberately -- silent narrowing is what this check exists "
                "to stop.".format(n, a.dtype))
        if declared != "int64" and significant_digits is not None:
            ok, n_bad, margin = decimal_preserved(a, significant_digits,
                                                  declared)
            if not ok:
                raise ValueError(
                    "column {!r}: storing as {} would change the printed "
                    "value of {} of {} entries, against a source carrying {} "
                    "significant digits (worst error {:.3f} of the half-grid; "
                    "1.0 is a lost digit). Widen the storage dtype or drop "
                    "the significant_digits claim -- do not narrow an archive "
                    "past what its source said.".format(
                        n, declared, n_bad, n_rows, significant_digits,
                        margin))
            worst_margin[n] = round(margin, 6)
        stored[n] = declared
        fields.append(pa.field(n, _ARROW[declared]))
        arrays.append(pa.array(a.astype(np.dtype(declared))
                               if a.dtype != np.dtype(declared) else a))

    tof = np.asarray(columns["tof"])
    if n_rows and np.any(np.diff(tof) < 0.0):
        raise ValueError("tof must be ascending; the format records "
                         "sorted_by='tof' and readers skip row groups on it")

    prov = dict(provenance or {},
                converter="pyrometer.traj/{}".format(SCHEMA_VERSION),
                versions=_versions(),
                compression="{}:{}".format(compression, compression_level),
                encodings={n: encoding_for(n, stored[n]) for n in names})
    if significant_digits is not None:
        # The claim this archive rests on, and the measured room it had.
        prov["source_significant_digits"] = int(significant_digits)
        prov["decimal_margin"] = worst_margin
    doc = {
        "schema_version": SCHEMA_VERSION,
        "profile": profile,
        "sorted_by": "tof",
        "n_rows": int(n_rows),
        "condition": condition or {},
        "workbench": workbench or {},
        "provenance": prov,
        "columns": _column_metadata(names, extras, stored),
    }
    schema = pa.schema(fields, metadata={
        METADATA_KEY: json.dumps(doc, sort_keys=True).encode("utf-8")})
    table = pa.Table.from_arrays(arrays, schema=schema)

    enc = {n: encoding_for(n, stored[n]) for n in names}
    tmp = path + ".part"
    pq.write_table(
        table, tmp, compression=compression,
        compression_level=compression_level,
        version="2.6", data_page_version="2.0", use_dictionary=False,
        column_encoding=enc, write_statistics=True,
        row_group_size=_row_group_rows(tof, row_group_us),
        sorting_columns=[pq.SortingColumn(names.index("tof"))])
    os.replace(tmp, path)
    return path


# ---------------------------------------------------------------------------
# read
# ---------------------------------------------------------------------------

def _validate(doc, schema):
    ver = doc.get("schema_version")
    if not isinstance(ver, int) or ver > SCHEMA_VERSION:
        raise ValueError(
            "trajectory schema_version {!r}; this pyrometer.traj understands "
            "up to {}".format(ver, SCHEMA_VERSION))
    if _check_condition(doc) == "timestep":
        for n in TIMESTEP_REQUIRED:
            if n not in schema.names or schema.field(n).type != pa.int64():
                raise ValueError(
                    "timestep column {!r} declares int64 but is {}".format(
                        n, schema.field(n).type if n in schema.names
                        else "absent"))
    have = set(schema.names)
    missing = [n for n in REQUIRED if n not in have]
    if missing:
        raise ValueError("file is missing required core column(s): "
                         + ", ".join(missing))
    for n in REQUIRED:
        spec, got = SPECS[n], doc["columns"].get(n, {})
        # The unit is pinned -- it is what the numbers mean. The storage dtype
        # is declared rather than pinned (schema 2), and only has to be
        # permitted and to match what is physically there; `read` widens.
        if got.get("unit") != spec.unit:
            raise ValueError(
                "core column {!r} declares unit {!r}; the format pins {!r}"
                .format(n, got.get("unit"), spec.unit))
        declared = got.get("dtype")
        if declared not in PERMITTED_DTYPES:
            raise ValueError(
                "core column {!r} declares dtype {!r}; the format stores {}"
                .format(n, declared, ", ".join(PERMITTED_DTYPES)))
        if schema.field(n).type != _ARROW[declared]:
            raise ValueError(
                "core column {!r} declares {} but is stored as {}".format(
                    n, declared, schema.field(n).type))


def read(path, columns=None, tof_range=None, meta=False, rows=None,
         consumer="pyrometer.traj.read"):
    """Read one condition. -> {name: contiguous numpy array} (or (dict, doc)).

    `columns` selects a subset (the core four are always readable); `tof_range`
    is a half-open (lo, hi) in microseconds, matching the project's windowing
    convention -- row groups outside it are skipped on their `tof` statistics
    and the remainder is masked exactly. Arrays come back fully materialized,
    not lazy: `pyrometer.mc.simulate` gathers by random index.

    **`rows=None` reads either stream** and assumes nothing about what a row
    is; `row_is(doc)` says which it was. `rows="collision"` (or `"timestep"`)
    refuses any other file with `StreamMismatch`, naming `consumer`, before a
    column is read -- `pyrometer.data.open_trajectory` reads this way.

    **Float columns are always returned float64, whatever the file stores.**
    Storage dtype is not compute dtype: reducing over 10^7 float32 values
    accumulates in float32 and loses far more than the archive ever did. A
    caller wanting the stored width can read the declared dtype out of
    `metadata(path)["columns"]` and narrow deliberately.
    """
    pf = pq.ParquetFile(path)
    try:
        schema = pf.schema_arrow
        doc = _read_metadata(schema)
        _validate(doc, schema)
        if rows is not None:
            require_rows(doc, rows, consumer, path)

        want = list(schema.names) if columns is None else list(columns)
        unknown = [c for c in want if c not in schema.names]
        if unknown:
            raise KeyError(
                "column(s) {} are not in {}; it holds {} (profile {!r})"
                .format(", ".join(unknown), os.path.basename(path),
                        ", ".join(schema.names), doc.get("profile")))

        if tof_range is None:
            table = pf.read(columns=want)
            mask = None
        else:
            lo, hi = float(tof_range[0]), float(tof_range[1])
            need = want if "tof" in want else want + ["tof"]
            md = pf.metadata
            j = schema.get_field_index("tof")
            groups = []
            for g in range(md.num_row_groups):
                st = md.row_group(g).column(j).statistics
                if st is None or (st.max >= lo and st.min < hi):
                    groups.append(g)
            table = pf.read_row_groups(groups, columns=need) if groups else \
                pf.read(columns=need).slice(0, 0)
            tof = table.column("tof").to_numpy()
            mask = (tof >= lo) & (tof < hi)
    finally:
        pf.close()

    out = {}
    for c in want:
        a = table.column(c).to_numpy()
        if mask is not None:
            a = a[mask]
        if a.dtype != np.int64:
            a = a.astype(np.float64, copy=False)
        out[c] = np.ascontiguousarray(a)
    return (out, doc) if meta else out


def read_pair(path, columns=None, timestep_columns=None, tof_range=None,
              meta=False, consumer="pyrometer.traj.read_pair"):
    """Read both files of `path`'s flight. -> (collision, timestep).

    `path` may be either file; the tie is checked first (`pair`). Each side is
    `read`'s dict -- or (dict, doc) with `meta` -- read with `rows=` its own
    stream, and the same `tof_range` applies to both: a row is in the window
    by its own `tof`, as a collision row is. `timestep` is None for a
    collision file that names no companion. `columns` selects the collision
    file's columns and `timestep_columns` the time stream's.
    """
    cpath, tpath = pair(path)
    c = read(cpath, columns, tof_range, meta=meta, rows="collision",
             consumer=consumer)
    t = None if tpath is None else read(
        tpath, timestep_columns, tof_range, meta=meta, rows="timestep",
        consumer=consumer)
    return c, t


# ---------------------------------------------------------------------------
# SIMION text -> Parquet
# ---------------------------------------------------------------------------

def read_simion_text(path):
    """Parse a SIMION recording export. -> (header_line, {canonical: array}).

    Accepts the gzipped or plain text SIMION writes: a short preamble, one
    quoted header line containing "Ion N", then comma-separated numeric rows.
    Columns are located **by header name**, never by position -- the two data
    trees differ in width, and a positional reader takes the wrong columns
    silently. A recording's rows are collisions, so a time stream's text
    (it opens with `TIME_STREAM_LINE`) is refused with `StreamMismatch`;
    `read_time_stream_text` reads it.
    """
    opener = gzip.open if path.endswith(".gz") else open
    quotes = " \"'"
    with opener(path, "rt") as fh:
        header, header_line, first_data = None, None, None
        for i, line in enumerate(fh):
            if line.startswith(TIME_STREAM_LINE):
                raise StreamMismatch(
                    "{} is a time stream (it opens with {!r}): one row per "
                    "fixed interval of flight time, already a time average. "
                    "Read as a SIMION recording it would be taken as one row "
                    "per collision and de-weighted, reading T_amb_E and T_u "
                    "low by tens of kelvin (lab record, task 134). Convert it "
                    "beside its recording with traj.from_simion_pair, or "
                    "tools/simion_to_parquet.py --time-stream.".format(
                        os.path.basename(path), TIME_STREAM_LINE))
            if "Ion N" in line:
                header_line = line.rstrip("\r\n")
                header = [s.strip(quotes) for s in line.strip().split(",")]
            elif header is not None and line[:1].isdigit():
                first_data = i
                break
    if header is None:
        raise ValueError("no 'Ion N' header line found in " + path)
    if first_data is None:
        raise ValueError("no data rows after the header in " + path)
    unknown = [h for h in header if h not in SIMION_TO_CANONICAL]
    if unknown:
        raise ValueError(
            "SIMION header column(s) {} have no canonical name. Add them to "
            "pyrometer.traj.SUPERSET, or convert them as declared extras."
            .format(", ".join(repr(h) for h in unknown)))
    with opener(path, "rt") as fh:
        raw = np.loadtxt(fh, delimiter=",", skiprows=first_data, ndmin=2)
    if raw.shape[1] != len(header):
        raise ValueError("{}: header names {} columns, rows carry {}".format(
            path, len(header), raw.shape[1]))
    cols = {}
    for j, h in enumerate(header):
        name = SIMION_TO_CANONICAL[h]
        col = raw[:, j]
        cols[name] = (col.astype(np.int64) if SPECS[name].dtype == "int64"
                      else np.ascontiguousarray(col))
    return header_line, cols


#: SIMION's recording export prints `%g` at its default precision, so every
#: value carries six significant digits and no more -- measured across both
#: data trees, ~330 M values, none off that grid (lab record, task 63). This is
#: what `write` checks a narrowing cast against.
SIMION_SIGNIFICANT_DIGITS = 6


def from_simion_text(src, dst, *, profile="full", condition=None,
                     workbench=None, provenance=None,
                     significant_digits=SIMION_SIGNIFICANT_DIGITS, **kw):
    """Convert one SIMION export to the trajectory format. -> dst.

    The source's name, byte size, sha256 and verbatim header line are recorded
    in the file's provenance, so the chain back to a source that is no longer
    held stays checkable. The default storage dtype narrows, so the printed
    decimal is checked on the way in -- see `write`.
    """
    header_line, cols = read_simion_text(src)
    prov = source_provenance(src, header_line=header_line)
    prov.update(provenance or {})
    return write(dst, cols, profile=profile, condition=condition,
                 workbench=workbench, provenance=prov,
                 significant_digits=significant_digits, **kw)


def program_line(path, prefix=PROGRAM_LINE):
    """The JSON the recording program printed above the header, or None.

    `prefix` is `PROGRAM_LINE` for a recording, `TIME_STREAM_LINE` for a time
    stream. Only the lines before the first data row are read.
    """
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(prefix):
                return json.loads(line[len(prefix):])
            if line[:1].isdigit():
                return None
    return None


def read_time_stream_text(path):
    """Parse the time stream's text. -> (header_line, {name: array}, doc).

    The text `examples/simion/pyrometer_hs1.lua` (v3 on) writes beside the
    recording: a `TIME_STREAM_LINE` and its JSON (`doc`: the time stream's
    own condition fields, `dt_us` and `sample_rule` among them, and HS1's
    settings), a quoted header naming SIMION's fourteen elements then
    `TIMESTEP_EXTRAS`, and one comma-separated row per sampled step. Columns
    are located by header name, as in `read_simion_text`.
    """
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        first = fh.readline()
        header_line = fh.readline().rstrip("\r\n")
    if not first.startswith(TIME_STREAM_LINE):
        raise ValueError(
            "{} is not a time stream: its first line does not begin {!r}. A "
            "SIMION recording is read by read_simion_text".format(
                path, TIME_STREAM_LINE))
    doc = json.loads(first[len(TIME_STREAM_LINE):])
    header = [s.strip(" \"'") for s in header_line.strip().split(",")]
    names = []
    for h in header:
        if h in SIMION_TO_CANONICAL:
            names.append(SIMION_TO_CANONICAL[h])
        elif h in TIMESTEP_EXTRAS:
            names.append(h)
        else:
            raise ValueError(
                "{}: time-stream column {!r} is neither a SIMION element "
                "(pyrometer.traj.SUPERSET) nor one of TIMESTEP_EXTRAS".format(
                    path, h))
    missing = [n for n in REQUIRED + TIMESTEP_REQUIRED if n not in names]
    if missing:
        raise ValueError("{}: the time stream lacks {}".format(
            path, ", ".join(missing)))
    with opener(path, "rt") as fh:
        raw = np.loadtxt(fh, delimiter=",", skiprows=2, ndmin=2)
    if raw.shape[0] == 0:
        raise ValueError("no data rows after the header in " + path)
    if raw.shape[1] != len(names):
        raise ValueError("{}: header names {} columns, rows carry {}".format(
            path, len(names), raw.shape[1]))
    cols = {}
    for j, name in enumerate(names):
        dtype = (SPECS[name].dtype if name in SPECS
                 else TIMESTEP_EXTRAS[name]["dtype"])
        col = raw[:, j]
        if dtype == "int64":
            if not np.array_equal(col, np.round(col)):
                raise ValueError("{}: column {!r} holds a non-integer".format(
                    path, name))
            cols[name] = col.astype(np.int64)
        else:
            cols[name] = np.ascontiguousarray(col)
    return header_line, cols, doc


def _rows_in(a, b):
    """Which rows of `a` are rows of `b`? (n, k) and (m, k) -> bool (n,)."""
    rec = np.dtype([("f{}".format(i), np.float64) for i in range(a.shape[1])])
    ka = np.ascontiguousarray(a, dtype=np.float64).view(rec).ravel()
    kb = np.sort(np.ascontiguousarray(b, dtype=np.float64).view(rec).ravel())
    if not kb.size:
        return np.zeros(len(ka), dtype=bool)
    i = np.minimum(np.searchsorted(kb, ka), len(kb) - 1)
    return kb[i] == ka


def flight_tie(collision, timestep):
    """Do these two streams come from one flight? -> list of problems.

    `collision` and `timestep` are column dicts at one width (both parsed
    from text, or both read from Parquet). A time row flagged `collided`
    sampled a step HS1 ended with a collision, and its velocity is the one
    that step flew with -- the very velocity the recording's row for that
    collision holds, at the same printed TOF. So every such row must be a
    collision row, and a flight with collisions must leave some: two files
    from different flights fail on the first row (lab record, task 134).
    """
    if "collided" not in timestep:
        return ["the time stream carries no 'collided' column, so nothing "
                "ties it to a recording"]
    on = timestep["collided"] == 1
    keys = ("tof", "vx", "vy", "vz")
    if not len(collision["tof"]):
        return [] if not on.any() else [
            "the time stream marks collisions and the recording has none"]
    if not on.any():
        return ["no time row falls on a collision, so nothing ties the time "
                "stream to the recording's {} collisions".format(
                    len(collision["tof"]))]
    hit = _rows_in(np.column_stack([timestep[k][on] for k in keys]),
                   np.column_stack([collision[k] for k in keys]))
    if hit.all():
        return []
    j = int(np.flatnonzero(on)[np.flatnonzero(~hit)[0]])
    return ["{} of {} time rows on a collision have no collision row with "
            "their TOF and velocity (first: time row {}, TOF {:g} us): the "
            "two files are not one flight".format(
                int((~hit).sum()), int(on.sum()), j, timestep["tof"][j])]


def from_simion_pair(recording, time_stream, dst, *, timestep_dst=None,
                     flight_id=None, condition=None, workbench=None,
                     profile="full",
                     significant_digits=SIMION_SIGNIFICANT_DIGITS, **kw):
    """Convert one flight's recording and time stream. -> (dst, timestep_dst).

    `recording` is SIMION's export (one row per collision), `time_stream` the
    text the program wrote beside it. `dst` is the collision file;
    `timestep_dst` defaults to its stem plus `.timestep.parquet` in the same
    directory, which the tie requires. `flight_id` defaults to the stem of
    `dst`. `condition` is the flight's block, what the collision file would
    carry alone; `tie` writes both files' blocks from it, with `dt_us` and
    `sample_rule` taken from the time stream's own line.

    Refused before anything is written unless the texts are one flight: the
    recording's line names a time stream at the same `dt_us`, both lines
    carry the same HS1 settings, and `flight_tie` holds; and unless the time
    stream follows its sampling rule (`verify` checks the same on the file).
    """
    if not dst.endswith(".parquet"):
        raise ValueError("dst must end in .parquet; got " + dst)
    stem = os.path.basename(dst)[:-len(".parquet")]
    if timestep_dst is None:
        timestep_dst = os.path.join(os.path.dirname(dst),
                                    stem + ".timestep.parquet")
    if (os.path.dirname(os.path.abspath(timestep_dst))
            != os.path.dirname(os.path.abspath(dst))):
        raise ValueError("the two files of a flight share a directory; got "
                         "{} and {}".format(dst, timestep_dst))
    header_c, cols_c = read_simion_text(recording)
    header_t, cols_t, tdoc = read_time_stream_text(time_stream)
    rdoc = program_line(recording)
    tcond = tdoc.get("condition") or {}
    dt_us, rule = tcond.get("dt_us"), tcond.get("sample_rule")
    problems = []
    if rdoc is None:
        problems.append("the recording has no {!r} line; only "
                        "pyrometer_hs1.lua v3 or later writes a time stream"
                        .format(PROGRAM_LINE))
    elif not rdoc.get("time_stream"):
        problems.append("the recording's program wrote no time stream for "
                        "its flight")
    elif rdoc["time_stream"].get("dt_us") != dt_us:
        problems.append("the recording names a time stream at dt_us {!r}, "
                        "this one is at {!r}".format(
                            rdoc["time_stream"].get("dt_us"), dt_us))
    if rdoc is not None and rdoc.get("hs1") != tdoc.get("hs1"):
        problems.append("the two files' HS1 settings differ")
    if tcond.get("row_is") != "timestep":
        problems.append("the time stream's line declares row_is {!r}".format(
            tcond.get("row_is")))
    problems += flight_tie(cols_c, cols_t)
    if problems:
        raise PairMismatch("{} and {} are not one flight's pair: {}".format(
            os.path.basename(recording), os.path.basename(time_stream),
            "; ".join(problems)))
    rule_report = _check_ticks(time_stream, cols_t, dt_us)
    printed = np.array([float("%g" % t) for t in cols_t["tof_full"]])
    if not np.array_equal(printed, cols_t["tof"]):
        raise ValueError("{}: TOF and tof_full disagree as printed on {} "
                         "rows".format(time_stream,
                                       int((printed != cols_t["tof"]).sum())))

    fid = flight_id or stem
    ccond, tcond_out = tie(condition, flight_id=fid,
                           collision=os.path.basename(dst),
                           timestep=os.path.basename(timestep_dst),
                           dt_us=dt_us, sample_rule=rule)
    tprov = source_provenance(time_stream, header_line=header_t)
    tprov["time_stream"] = rule_report
    written = []
    try:
        write(dst, cols_c, profile=profile, condition=ccond,
              workbench=workbench,
              provenance=source_provenance(recording, header_line=header_c),
              significant_digits=significant_digits, **kw)
        written.append(dst)
        write(timestep_dst, cols_t, profile=profile, condition=tcond_out,
              workbench=workbench, provenance=tprov, extras=TIMESTEP_EXTRAS,
              significant_digits=significant_digits, **kw)
        written.append(timestep_dst)
    except BaseException:
        # Half a pair names a companion that is not there; leave neither.
        for p in written:
            os.remove(p)
        raise
    return dst, timestep_dst


def verify_pair(path, recording=None, time_stream=None):
    """Check a flight's pair. -> {"collision": report, "timestep": report}.

    `path` is either file. Checks the tie (`pair`), each file against its
    text when given (`verify`, which for the time stream includes its
    sampling rule), and `flight_tie` on the stored rows. Raises on any
    failure.
    """
    cpath, tpath = pair(path)
    if tpath is None:
        raise PairMismatch(os.path.basename(path) + " names no companion")
    out = {"collision": verify(cpath, src=recording),
           "timestep": verify(tpath, src=time_stream)}
    keys = ["tof", "vx", "vy", "vz"]
    problems = flight_tie(read(cpath, keys, rows="collision"),
                          read(tpath, keys + ["collided"], rows="timestep"))
    if problems:
        raise PairMismatch("{}: {}".format(os.path.basename(cpath),
                                           "; ".join(problems)))
    return out


def _check_ticks(dst, cols, dt_us=None):
    """A time stream covers its ticks once each, in order. -> summary.

    Every row covers `ticks >= 1` ticks starting at `tick`, so per ion the
    next row starts where this one ended: `tick[i+1] == tick[i] + ticks[i]`.
    A gap is a lost row, an overlap a double-counted one, and either moves
    the time average. With `dt_us` and the `tof_full` column, also the
    sampling rule itself: the stream starts at tick 0, no row precedes its
    first tick (`tick * dt_us <= tof_full`), and a row covers every tick up
    to the one its step ended past (`tick + ticks - 1 == max(tick,
    floor(tof_full / dt_us))`).
    """
    tick, ticks = cols["tick"], cols["ticks"]
    if np.any(ticks < 1) or np.any(tick < 0):
        raise ValueError(dst + ": a timestep row covers fewer than one tick, "
                         "or starts at a negative one")
    ion = cols.get("ion_n")
    groups = [np.arange(len(tick))] if ion is None else [
        np.flatnonzero(ion == i) for i in np.unique(ion)]
    for idx in groups:
        bad = np.flatnonzero(tick[idx][1:] != tick[idx][:-1] + ticks[idx][:-1])
        if bad.size:
            j = idx[bad[0]]
            raise ValueError(
                "{}: the time stream skips or repeats ticks: row {} covers "
                "{}..{}, the next row starts at {} ({} such rows)".format(
                    dst, j, tick[j], tick[j] + ticks[j] - 1,
                    tick[idx[bad[0] + 1]], bad.size))
    out = {"ticks_total": int(ticks.sum()), "first_tick": int(tick.min()),
           "max_ticks_per_row": int(ticks.max()) if len(ticks) else 0}
    t = cols.get("tof_full")
    if dt_us is None or t is None or not len(tick):
        return out
    for idx in groups:
        if tick[idx][0] != 0:
            raise ValueError("{}: the time stream starts at tick {}, not 0"
                             .format(dst, tick[idx][0]))
    start = tick * dt_us
    early = np.flatnonzero(t < start)
    if early.size:
        j = int(early[0])
        raise ValueError("{}: row {} ends its step at {!r} us, before its "
                         "tick {} at {!r} us ({} such rows)".format(
                             dst, j, t[j], tick[j], start[j], early.size))
    want = np.maximum(tick, np.floor(t / dt_us).astype(np.int64))
    off = np.flatnonzero(tick + ticks - 1 != want)
    if off.size:
        j = int(off[0])
        raise ValueError("{}: row {} covers ticks {}..{}, but its step ended "
                         "at {!r} us, past tick {} ({} such rows)".format(
                             dst, j, tick[j], tick[j] + ticks[j] - 1, t[j],
                             want[j], off.size))
    jitter = (t - start) / dt_us
    out.update(rule_checked=True, dt_us=dt_us,
               jitter_mean_dt=float(jitter.mean()),
               jitter_max_dt=float(jitter.max()))
    if "collided" in cols:
        out["collided_fraction"] = float(np.mean(cols["collided"]))
    return out


def verify(dst, src=None):
    """Check a converted file against its source. -> report dict.

    With `src`, re-parses the text and asserts the archive reproduces it
    exactly **at the storage width the file declares** -- so on a float32
    archive the reference is narrowed the same way rather than compared
    against a float64 parse it was never meant to equal. The printed decimal
    is checked separately and unconditionally, which is the stronger claim:
    not that the bits survive, but that the digits SIMION wrote do. Also
    re-hashes the source against the sha256 the file recorded. Without `src`,
    checks only what the file can check about itself -- for a timestep file
    that includes covering every tick once, in order, and with `tof_full`
    stored, the sampling rule (`_check_ticks`). A timestep file's `src` is
    its time-stream text (`read_time_stream_text`). Raises on any mismatch.
    """
    cols, doc = read(dst, meta=True)
    n = len(cols["tof"])
    if doc.get("n_rows") not in (None, n):
        raise ValueError("{}: metadata says {} rows, file holds {}".format(
            dst, doc["n_rows"], n))
    if np.any(np.diff(cols["tof"]) < 0.0):
        raise ValueError(dst + ": tof is not ascending")
    out = {"path": dst, "n_rows": n, "columns": sorted(cols),
           "profile": doc.get("profile"), "source_checked": False}
    timestep = row_is(doc)[0] == "timestep"
    if timestep:
        out["ticks"] = _check_ticks(dst, cols,
                                    (doc.get("condition") or {}).get("dt_us"))
    if src is None:
        return out

    prov = doc.get("provenance", {})
    got = sha256_file(src)
    if prov.get("source_sha256") not in (None, got):
        raise ValueError(
            "{}: recorded source sha256 {} but {} hashes to {}".format(
                dst, prov["source_sha256"], src, got))
    if timestep:
        header_line, ref, _ = read_time_stream_text(src)
    else:
        header_line, ref = read_simion_text(src)
    if prov.get("source_header_line") not in (None, header_line):
        raise ValueError("{}: recorded SIMION header line differs from {}"
                         .format(dst, src))
    n_src = len(ref["tof"])
    if n_src != n:
        raise ValueError("{}: {} rows against {} in {}".format(
            dst, n, n_src, src))
    dropped = sorted(set(ref) - set(cols))
    digits = prov.get("source_significant_digits")
    margins = {}
    for name, a in ref.items():
        if name not in cols:
            continue
        stored = doc.get("columns", {}).get(name, {}).get("dtype", "float64")
        # Compare at the width the file declares: `read` widened on the way
        # out, so narrow the reference the same way to ask the real question --
        # is this file what converting that source produces?
        want = a if stored == "int64" else a.astype(np.dtype(stored)).astype(
            np.float64)
        b = cols[name]
        if want.dtype != b.dtype or not np.array_equal(want, b):
            bad = int(np.count_nonzero(want != b))
            raise ValueError(
                "{}: column {!r} differs from {} at its declared storage "
                "dtype {} ({} of {} values)".format(
                    dst, name, src, stored, bad, n))
        if stored != "int64" and digits:
            ok, n_bad, margin = decimal_preserved(a, digits, stored)
            margins[name] = round(margin, 6)
            if not ok:
                raise ValueError(
                    "{}: column {!r} stored as {} no longer reproduces the {} "
                    "significant digits {} printed, for {} of {} values"
                    .format(dst, name, stored, digits, src, n_bad, n))
    out.update(source_checked=True, source=src, source_sha256=got,
               dropped_columns=dropped, decimal_margin=margins)
    return out


__all__ = ["SCHEMA_VERSION", "SUPERSET", "SPECS", "REQUIRED", "PROFILES",
           "PERMITTED_DTYPES", "DEFAULT_FLOAT_DTYPE", "ROW_GROUP_US",
           "COMPRESSION", "COMPRESSION_LEVEL", "SIMION_TO_CANONICAL",
           "SIMION_SIGNIFICANT_DIGITS", "ROW_IS", "ROW_IS_DEFAULT",
           "TIMESTEP_CONDITION", "PAIR_OWN", "SAMPLE_RULE",
           "TIMESTEP_EXTRAS", "TIMESTEP_REQUIRED", "StreamMismatch",
           "PairMismatch", "ColumnSpec", "decimal_preserved",
           "encoding_for", "metadata", "row_is", "require_rows", "companion",
           "tie", "pair", "read", "read_pair", "write", "read_simion_text",
           "from_simion_text", "sha256_file", "source_provenance", "verify",
           "PROGRAM_LINE", "TIME_STREAM_LINE", "program_line",
           "read_time_stream_text", "flight_tie", "from_simion_pair",
           "verify_pair"]

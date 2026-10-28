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


class StreamMismatch(ValueError):
    """A file whose rows are not the stream its consumer assumes."""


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
    `source_provenance` builds the usual `provenance`. The one field of
    `condition` checked here is `row_is`, which must be absent or one of
    `ROW_IS`: the readers refuse anything else.

    Float columns are cast to `dtype` (default `DEFAULT_FLOAT_DTYPE`), so a
    float64 array in gives a float32 archive out. **Declare
    `significant_digits=` whenever the source has a known printed precision**:
    every float column is then checked with `decimal_preserved` and the write
    is refused if the cast would drop a printed digit, which is what makes
    narrowing an archive defensible rather than merely small. Pass `None` only
    for a source whose precision is genuinely unknown.
    """
    extras = dict(extras or {})
    row_is({"condition": condition})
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
    row_is(doc)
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


# ---------------------------------------------------------------------------
# SIMION text -> Parquet
# ---------------------------------------------------------------------------

def read_simion_text(path):
    """Parse a SIMION recording export. -> (header_line, {canonical: array}).

    Accepts the gzipped or plain text SIMION writes: a short preamble, one
    quoted header line containing "Ion N", then comma-separated numeric rows.
    Columns are located **by header name**, never by position -- the two data
    trees differ in width, and a positional reader takes the wrong columns
    silently.
    """
    opener = gzip.open if path.endswith(".gz") else open
    quotes = " \"'"
    with opener(path, "rt") as fh:
        header, header_line, first_data = None, None, None
        for i, line in enumerate(fh):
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


def verify(dst, src=None):
    """Check a converted file against its source. -> report dict.

    With `src`, re-parses the text and asserts the archive reproduces it
    exactly **at the storage width the file declares** -- so on a float32
    archive the reference is narrowed the same way rather than compared
    against a float64 parse it was never meant to equal. The printed decimal
    is checked separately and unconditionally, which is the stronger claim:
    not that the bits survive, but that the digits SIMION wrote do. Also
    re-hashes the source against the sha256 the file recorded. Without `src`,
    checks only what the file can check about itself. Raises on any mismatch.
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
    if src is None:
        return out

    prov = doc.get("provenance", {})
    got = sha256_file(src)
    if prov.get("source_sha256") not in (None, got):
        raise ValueError(
            "{}: recorded source sha256 {} but {} hashes to {}".format(
                dst, prov["source_sha256"], src, got))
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
           "StreamMismatch", "ColumnSpec", "decimal_preserved",
           "encoding_for", "metadata", "row_is", "require_rows", "read",
           "write", "read_simion_text",
           "from_simion_text", "sha256_file", "source_provenance", "verify"]

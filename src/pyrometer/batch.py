"""A resumable queue of trajectory files -> one summary CSV of `T_u`.

Built for running a series of SIMION exports under one set of shared
parameters on a many-core machine, from this repository alone (lab record,
task 98). One file is one condition; each worker takes one file through the
recipe the worked example uses (`examples/trajectory-walkthrough.ipynb`,
sections 7 and 9) and returns one flat row; the parent process is the only
writer of the CSV and appends each row as its file finishes.

The recipe, per file:

1. Read the file -- a SIMION text export (`.txt`/`.txt.gz`, via
   `traj.read_simion_text`, velocities km/s -> m/s exactly as
   `data.open_trajectory` converts them, nothing written beside the source)
   or a converted `.parquet` (`data.open_flight`: the collision records, which
   a `row_is: timestep` file is refused as, plus the flight's time stream
   when the file names a companion). Keep only the
   events inside the CLOCK window, half-open `[lo, hi)` in microseconds like every
   `tof_range` in the package. The window is **not universal** -- it is a
   property of the flight programme, and it is a required parameter here for
   that reason. Fewer than `MIN_EVENTS` events in it is an error row.
2. Reach the time-weighted pool: the flight's time stream at its `ticks` when
   the file has one, else the recorded pool re-weighted
   (`physics.time_weights`). Not optional: the recorded pool
   over-represents fast ions. The row's `time_weighted_path` says which (lab
   record, task 138).
3. Drive the IonSPA collision update from it (heat capacity
   `data.HeatCapacity(natoms, "peptide")`), at the worked example's sizes, as
   `n_shards` ensemble shards, each on its own contiguous-block bootstrap
   resample of the window (`mc.recorded_pool_report`, `n_blocks` blocks).
   The shards run one after another inside the file's worker -- the queue's
   parallelism is one file per worker -- and fused into one loop, so they
   cost about one unsharded run. Their spread gives `T_u` its combined
   recording + Monte Carlo error (lab record, task 108).
4. Stamp the correction tier (`mc.tiered_report`, `case=None`,
   `tier="auto"`). A file outside the package's registry has no store key, so
   `mc.resolve_tier` resolves it to **tier 2** by construction, and the row
   carries the tier-2 systematic rather than a correction.
5. Read the condition's diagnostics (`sc.diagnose_condition`: the shape
   statistics on the recorded pool, the time-weighted readings on the same
   path as step 2), which also gives `T_cm` with its contiguous-block bootstrap
   sd.

The diagnostics gate nothing (lab record, task 230): they are reported, the
warning travels with the row, and every row gets its `T_u` and `sigma_T`.

**N2 only.** Every call above is the N2 branch; any other gas is refused.

Seeding: every draw for a file comes from `rng.stream` labelled by the file's
basename, so a row does not depend on which worker ran it or in what order.
The error bar comes from the shards of that one seeded run, not from seed
replicates.

Columns of the CSV, in order (`COLUMNS`):

  file              basename of the input
  path              absolute path of the input
  sha256            of the input file's bytes
  status            `ok`, or `error`
  error             `ExceptionType: message` on an error row, else empty
  T_u_K             the steady-state internal temperature, K
  T_u_sd_K          its combined statistical sd, K: the finite length of
                      this recording plus the Monte Carlo (`mc.combined_error`),
                      *within-recording* -- not calibrated to the scatter
                      between independent recordings, which it understates
                      (`mc.between_factor`; lab record, task 109)
  T_u_ci95_K        the 95 % half-width, K (Student t, Satterthwaite dof).
                      Neither covers the systematic below, nor anything
                      common to the whole window (a mis-segmented one above
                      all); both read somewhat high on a recording so long
                      that its own noise falls below a shard's Monte Carlo
  T_u_sd_rec_K,     the two terms of `T_u_sd_K`: recording and Monte Carlo
  T_u_sd_mc_K
  tier              the correction tier `T_u_K` is reported at (2 here)
  tier_name         its name in `physics.CORRECTION_TIERS`
  domain_warning    empty unless the row is at tier 3 with a correction
                      measured or applied outside `sc.TIER3_DOMAIN` (N2 at
                      298 K), when it is that warning; tier 3 is kept, not
                      refused (lab record, task 225). Always empty here,
                      where every row is N2 at tier 2
  dT_sys_lo_K,      the tier-2 systematic, K: the shift the pooled band
  dT_sys_hi_K         (`sc.BAND`, a fraction of the excess temperature) would
                      take off if it held at this condition. Both are
                      negative -- `T_u` reads high -- and `T_u_K + dT_sys_*`
                      spans the band. A systematic, not an error bar; empty
                      at tier 3, where a measured correction replaces it
  sigma_T_spread_K  ion-to-ion spread of the internal temperature,
                      sigma_u / C(T). **A spread, not a standard error of
                      `T_u`**, from the resampled width: the ion's own
                      chronological width is wider (`sc.CHRONOLOGICAL_WIDTHS`)
  T_cm_K            center-of-mass temperature (the time-averaged
                      mean-relative-energy temperature), K
  T_cm_sd_K         its contiguous-block bootstrap sd, K
  shape_class       `metric.classify` on the recorded pool (boltzmann /
                      coherent / mixture)
  Q_het_longest_window
                    `Q_het` at the longest dwell window (50 us); empty
                      (`nan`) on a window too short for it (below ~150 us)
  bimodality_time_weighted
                    the drive-axis bimodality of the time-weighted pool
  bimodality_undetermined
                    `yes` on a window shorter than
                      `sc.BIMODALITY_MIN_SPAN_US` (3200 us), else `no`
  diagnostics_warning
                    empty unless shape class `mixture` or `Q_het` at the
                      longest window above `sc.Q_HET_WARN_MAX` fires
                      `sc.diagnostics_warning`; a warning, not a refusal
  n_events          events inside the CLOCK window
  time_weighted_path
                    which stream the time-weighted legs read: `time stream` or
                      `de-weighted collision stream`
                      (`physics.TIME_WEIGHTED_PATHS` is the sentence that must
                      travel with the number)
  n_time_rows       time-stream rows inside the window (0 without one)
  m_da, natoms,     the shared parameters the row was computed under
  clock_lo_us, clock_hi_us, n_ions, drive_axis, gas, hc_profile, n_ens,
  n_steps, n_shards, n_blocks
  seed_label        the `rng.stream` label prefix the file's draws came from
  commit            this repository's commit (`+dirty` if uncommitted
                      changes were present) when the queue ran
  elapsed_s         wall time for the file, s
  finished_utc      when the row was written, ISO 8601 UTC

Resume: a rerun against an existing CSV skips every file that already has an
`ok` row with the same path, the same parameters and the same `sha256`, and
retries every file whose latest row is an `error`. Rows are only ever
appended while a queue runs; when it completes, error rows superseded by a
later row for the same file and parameters are dropped by an atomic rewrite.
A code update (`git pull`) does not invalidate finished rows -- the `commit`
column records which code produced each, and a queue that finds several
commits in one CSV says so. Start a new CSV to recompute under new code.

What a row cannot certify: **one condition per CLOCK window.** A file whose
window pools several conditions (an activation sequence fitted whole) gets a
`T_u` belonging to none of them. `diagnostics_warning` is the signal that
something in the window is not one steady deterministic drive; an empty one is
not proof that the window was segmented correctly.

A CSV written before lab record, task 255 (`COLUMNS_V2`) reads with
`read_csv` under the current names (`V2_RENAMES`); a queue will not append to
it. A row answers to an old column name with a `DeprecationWarning`
(`pyrometer.deprecated`).

A CSV written before lab record, task 231 (`COLUMNS_V1`: `licensed`,
`failing_gates`, `shape_verdict`) still reads with `read_csv`, its retired
columns as `legacy_licensed` and `legacy_failing_gates`, `shape_verdict` as
`shape_class`; a queue will not append to it.
"""

import csv
import datetime
import hashlib
import os
import signal
import subprocess
import time

import numpy as np

from . import DA, ROOT
from .deprecated import RECORD_KEYS, BatchRow

#: The worked example's Monte Carlo sizes (section 7).
N_ENS = 10000
N_STEPS = 16000

#: Shards and bootstrap blocks behind the error bar (lab record, task 108).
N_SHARDS = 16
N_BLOCKS = 50

#: Heat-capacity profile. `peptide`, never `peptide90`.
HC_PROFILE = "peptide"

#: Fewer events than this in the CLOCK window is an error row, not a number.
#: A guard against a mistyped window, not a precision criterion: the example
#: file carries ~160 events per microsecond. The diagnostics have their own
#: floors in time rather than events -- `Q_het` needs three whole windows of
#: the longest dwell time (50 us), so on a CLOCK window shorter than ~150 us it
#: is undetermined, and the bimodality needs the plateau length it was
#: calibrated on (`sc.BIMODALITY_MIN_SPAN_US`, 3200 us); the row says so
#: (`bimodality_undetermined`). Neither refuses the row.
MIN_EVENTS = 5000

GASES = ("n2",)

PARAMS = ("m_da", "natoms", "clock_lo_us", "clock_hi_us", "n_ions",
          "drive_axis", "gas", "hc_profile", "n_ens", "n_steps", "n_shards",
          "n_blocks")

COLUMNS = (("file", "path", "sha256", "status", "error",
            "T_u_K", "T_u_sd_K", "T_u_ci95_K", "T_u_sd_rec_K", "T_u_sd_mc_K",
            "tier", "tier_name", "domain_warning", "dT_sys_lo_K", "dT_sys_hi_K",
            "sigma_T_spread_K", "T_cm_K", "T_cm_sd_K",
            "shape_class", "Q_het_longest_window", "bimodality_time_weighted",
            "bimodality_undetermined", "diagnostics_warning", "n_events",
            "time_weighted_path", "n_time_rows")
           + PARAMS + ("seed_label", "commit", "elapsed_s", "finished_utc"))

#: The columns before lab record, task 255, and how `read_csv` renames them.
V2_RENAMES = dict(RECORD_KEYS["BatchRow"])
_OLD = {new: old for old, new in V2_RENAMES.items()}
COLUMNS_V2 = tuple(_OLD.get(c, c) for c in COLUMNS)

#: The columns before lab record, task 231, and how `read_csv` renames them
#: (the retired ones gate nothing; history).
COLUMNS_V1 = (COLUMNS_V2[:COLUMNS_V2.index("shape_class")]
              + ("licensed", "failing_gates", "shape_verdict")
              + COLUMNS_V2[COLUMNS_V2.index("n_events"):])
V1_RENAMES = dict(V2_RENAMES, licensed="legacy_licensed",
                  failing_gates="legacy_failing_gates",
                  shape_verdict="shape_class")

from .shard import THREAD_VARS as _THREAD_VARS                  # noqa: E402


def _sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def commit():
    """This repository's short commit, `+dirty` if the code has changes."""
    try:
        rev = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short",
                              "HEAD"], capture_output=True, text=True,
                             timeout=10).stdout.strip()
        # the code only -- changed or new files under src/ and tools/ and
        # the two project files, not whatever else a user keeps in the clone
        dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain",
                                "--", "src", "tools", "pyproject.toml",
                                "uv.lock"],
                               capture_output=True, text=True,
                               timeout=10).stdout.strip()
    except Exception:                                  # noqa: BLE001
        return "unknown"
    return (rev or "unknown") + ("+dirty" if dirty else "")


def check_params(*, m_da, natoms, clock_lo_us, clock_hi_us, n_ions,
                 drive_axis, gas, n_ens, n_steps, n_shards=N_SHARDS,
                 n_blocks=N_BLOCKS, **_):
    """Refuse a parameter set before any file is touched."""
    if gas not in GASES:
        raise ValueError(
            "gas {!r} refused: this queue runs N2 only. The time-weighted "
            "re-weighting and the MC take a gas mass, but the shape metrics "
            "and the diagnostics have no other branch, so a row on another gas "
            "would report N2 physics as if it were that gas.".format(gas))
    if not (m_da > 0 and natoms >= 3 and n_ions >= 1 and n_ens >= 1
            and n_steps >= 1):
        raise ValueError("m_da, natoms, n_ions, n_ens and n_steps must be "
                         "positive (natoms >= 3)")
    if not clock_hi_us > clock_lo_us:
        raise ValueError("CLOCK window [{}, {}) us is empty".format(
            clock_lo_us, clock_hi_us))
    if drive_axis not in (0, 1, 2):
        raise ValueError("drive_axis must be 0, 1 or 2 (vx, vy, vz)")
    if not (n_shards >= 2 and n_blocks >= 2 and n_ens >= n_shards):
        raise ValueError("the error bar needs n_shards >= 2, n_blocks >= 2 "
                         "and n_ens >= n_shards")


def read_window(path, clock_lo_us, clock_hi_us):
    """(v_ion m/s, tof us) inside `[clock_lo_us, clock_hi_us)`, and the
    file's own condition block (Parquet only, else None).

    Collision records only: a Parquet file declaring `row_is: timestep` is
    refused (`traj.StreamMismatch`), which `run_queue` turns into an error
    row. A text export carries no condition block, so it is taken as what
    SIMION's recording writes, one row per collision. `read_flight_window`
    is the same read with the flight's time stream beside it."""
    return read_flight_window(path, clock_lo_us, clock_hi_us)[:3]


def read_flight_window(path, clock_lo_us, clock_hi_us):
    """`read_window` plus the flight's time stream over the same window.

    -> (v_ion, tof, condition, timestep): `timestep` is `(v m/s, tof us,
    ticks)` when a Parquet file names a companion (`data.open_flight`,
    which checks the pair's tie and refuses a broken one), else None -- a
    text export, or a collision file without one. The recipe's time-weighted
    legs read the time stream when it is there (lab record, task 138)."""
    from . import data, traj
    if path.endswith(".parquet"):
        # the stream refusal comes first, before the pair is looked for: a
        # timestep file handed to the queue is a StreamMismatch, not a
        # question about its companion
        traj.require_rows(traj.metadata(path), "collision", "pyrometer.batch",
                          path)
        fl = data.open_flight(path, tof_range=(clock_lo_us, clock_hi_us),
                              consumer="pyrometer.batch")
        v_ion, tof, _ = fl.collision
        return (v_ion, tof, traj.metadata(fl.paths[0]).get("condition")
                or None, fl.timestep)
    if not (path.endswith(".txt") or path.endswith(".txt.gz")):
        raise ValueError("not a .txt, .txt.gz or .parquet trajectory")
    _, cols = traj.read_simion_text(path)
    tof = cols["tof"]
    if tof.size and np.any(np.diff(tof) < 0.0):
        raise ValueError("tof is not ascending; the trajectory format "
                         "requires it (see pyrometer.traj)")
    keep = (tof >= clock_lo_us) & (tof < clock_hi_us)
    # km/s as SIMION exports it -> m/s, the conversion open_trajectory makes
    v_ion = np.column_stack((cols["vx"][keep], cols["vy"][keep],
                             cols["vz"][keep])) * 1.0e3
    return v_ion, np.ascontiguousarray(tof[keep]), None, None


def estimate_file(path, *, m_da, natoms, clock_lo_us, clock_hi_us, n_ions=1,
                  drive_axis=1, gas="n2", hc_profile=HC_PROFILE, n_ens=N_ENS,
                  n_steps=N_STEPS, n_shards=N_SHARDS, n_blocks=N_BLOCKS,
                  commit_id=None):
    """One file through the recipe in the module docstring. -> one flat row.

    Raises on any failure; `run_queue` turns that into an error row.
    """
    from . import data, mc, rng, sc
    t0 = time.perf_counter()
    params = dict(m_da=float(m_da), natoms=int(natoms),
                  clock_lo_us=float(clock_lo_us),
                  clock_hi_us=float(clock_hi_us), n_ions=int(n_ions),
                  drive_axis=int(drive_axis), gas=gas, hc_profile=hc_profile,
                  n_ens=int(n_ens), n_steps=int(n_steps),
                  n_shards=int(n_shards), n_blocks=int(n_blocks))
    check_params(**params)
    if hc_profile != HC_PROFILE:
        raise ValueError("hc_profile must be {!r}".format(HC_PROFILE))
    path = os.path.abspath(path)
    base = os.path.basename(path)
    label = "batch:" + base
    row = BatchRow(file=base, path=path, sha256=_sha256(path), **params,
               seed_label=label, commit=commit_id or commit())

    v_ion, tof, cond, ts = read_flight_window(path, clock_lo_us, clock_hi_us)
    if cond and cond.get("gas") not in (None, gas):
        raise ValueError("the file's own condition block says gas {!r}; "
                         "this queue runs N2 only".format(cond["gas"]))
    n = int(v_ion.shape[0])
    if n < MIN_EVENTS:
        raise ValueError("{} events in the CLOCK window [{:g}, {:g}) us, "
                         "fewer than {}".format(n, clock_lo_us, clock_hi_us,
                                                MIN_EVENTS))

    hc = data.HeatCapacity(int(natoms), hc_profile)
    # the driver: the time stream at its ticks when the flight has one, the
    # de-weighted recorded window otherwise (the record says which)
    v_pool = v_ion if ts is None else ts[0]
    rec = mc.recorded_pool_report(v_pool, m_da, hc, label + ":mc",
                                  n_ens=n_ens, n_steps=n_steps,
                                  n_shards=n_shards, n_blocks=n_blocks,
                                  case=None, tier="auto",
                                  ticks=None if ts is None else ts[2])

    # the stream name predates task 231 and is kept, so archived rows reproduce
    lic = sc.diagnose_condition(v_ion, tof, m_da, rng.stream(label + ":licence"),
                                drive_axis=drive_axis, n_ions=n_ions,
                                timestep=ts)
    dg = lic["diagnostics"]
    sys_k = rec.get("systematic_K") or (None, None)
    row.update(
        status="ok", error="",
        T_u_K=rec["T_u"], T_u_sd_K=rec["T_u_sd"], T_u_ci95_K=rec["T_u_ci95"],
        T_u_sd_rec_K=rec["error"]["sd_rec_K"],
        T_u_sd_mc_K=rec["error"]["sd_mc_K"],
        tier=rec["tier"], tier_name=rec["tier_name"],
        domain_warning=rec.get("domain_warning") or "",
        dT_sys_lo_K=min(sys_k) if sys_k[0] is not None else None,
        dT_sys_hi_K=max(sys_k) if sys_k[0] is not None else None,
        sigma_T_spread_K=rec["sigma_T"],
        T_cm_K=lic["T_cm"], T_cm_sd_K=lic["sd_T_cm"],
        shape_class=dg["shape_class"],
        Q_het_longest_window=dg["Q_het_longest_window"],
        bimodality_time_weighted=dg["bimodality_time_weighted"],
        bimodality_undetermined="yes" if dg["bimodality_undetermined"] else "no",
        diagnostics_warning=lic["warning"] or "", n_events=n,
        time_weighted_path=rec["time_weighted_path"],
        n_time_rows=0 if ts is None else int(ts[0].shape[0]),
        elapsed_s=time.perf_counter() - t0)
    return row


# ---------------------------------------------------------------------------
# The queue.
# ---------------------------------------------------------------------------

def _worker_init():
    # Ctrl-C belongs to the parent, which terminates the pool; a worker that
    # also raised would only print a traceback per core. Thread pinning is
    # done through the environment the parent hands the pool (run_queue):
    # numpy is imported by the time an initializer runs, too late to pin it.
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def _run_one(job):
    path, params, commit_id = job
    t0 = time.perf_counter()
    try:
        row = estimate_file(path, commit_id=commit_id, **params)
    except Exception as exc:                           # noqa: BLE001
        p = os.path.abspath(path)
        row = BatchRow(file=os.path.basename(p), path=p, status="error",
                   error="{}: {}".format(type(exc).__name__, exc)
                   .replace("\n", " ").replace("\r", " "),
                   seed_label="batch:" + os.path.basename(p),
                   commit=commit_id, elapsed_s=time.perf_counter() - t0,
                   **params)
        try:
            row["sha256"] = _sha256(p)
        except OSError:
            row["sha256"] = ""
    row["finished_utc"] = datetime.datetime.now(
        datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return row


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, (float, np.floating)):
        return "{:.4f}".format(float(v))
    return str(v)


def _key(row):
    """What makes two rows the same computation: the file and the params."""
    return (os.path.normcase(os.path.abspath(row["path"])),) + tuple(
        _fmt(_coerce(k, row[k])) for k in PARAMS)


def _coerce(k, v):
    if k in ("natoms", "n_ions", "drive_axis", "n_ens", "n_steps",
             "n_shards", "n_blocks"):
        return int(v)
    if k in ("m_da", "clock_lo_us", "clock_hi_us"):
        return float(v)
    return v


def read_csv(out_csv, current_only=False):
    """Complete rows of an existing summary CSV, in file order.

    A row cut short by an interrupted write (missing fields, or a status that
    is neither `ok` nor `error`) is ignored. A CSV written before lab record,
    task 255 (`COLUMNS_V2`) or task 231 (`COLUMNS_V1`) reads with its columns
    renamed (`V2_RENAMES`, `V1_RENAMES`), unless `current_only`; any other
    header is refused: the
    CSV belongs to another version of this tool. A queue reads with
    `current_only`, so it never appends to an old CSV.
    """
    if not os.path.exists(out_csv):
        return []
    with open(out_csv, encoding="utf-8", newline="") as fh:
        rd = csv.reader(fh)
        header = next(rd, None)
        if header is None:
            return []
        cols = tuple(header)
        renames = {COLUMNS: {}, COLUMNS_V2: V2_RENAMES,
                   COLUMNS_V1: V1_RENAMES}.get(cols)
        if renames is None or (current_only and cols != COLUMNS):
            raise ValueError(
                "{} has a different column set from this version of the "
                "queue; write to a new CSV".format(out_csv))
        names = tuple(renames.get(c, c) for c in cols)
        rows = []
        for vals in rd:
            if len(vals) != len(names):
                continue
            row = BatchRow(zip(names, vals))
            if row["status"] in ("ok", "error"):
                rows.append(row)
    return rows


def _repair_tail(out_csv):
    """Drop a partial last line left by an interrupted write, so the next
    append does not glue a new row onto it."""
    with open(out_csv, "rb+") as fh:
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        if size == 0:
            return
        fh.seek(max(size - 1, 0))
        if fh.read(1) == b"\n":
            return
        fh.seek(0)
        data = fh.read()
        fh.seek(0)
        fh.truncate(data.rfind(b"\n") + 1)


def _compact(out_csv):
    """Drop error rows superseded by a later row for the same computation,
    by an atomic rewrite."""
    rows = read_csv(out_csv)
    last = {}
    for i, r in enumerate(rows):
        last[_key(r)] = i
    keep = [r for i, r in enumerate(rows)
            if r["status"] == "ok" or last[_key(r)] == i]
    if len(keep) == len(rows):
        return 0
    tmp = out_csv + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(COLUMNS)
        for r in keep:
            wr.writerow([r[c] for c in COLUMNS])
    os.replace(tmp, out_csv)
    return len(rows) - len(keep)


def plan(paths, out_csv, params):
    """Split `paths` into (to_run, skipped) against an existing CSV."""
    rows = read_csv(out_csv, current_only=True)
    probe = dict(params)
    done = {}
    for r in rows:
        done[_key(r)] = r          # latest row per computation wins
    to_run, skipped = [], []
    for p in paths:
        probe["path"] = p
        prev = done.get(_key(probe))
        if (prev is not None and prev["status"] == "ok"
                and prev["sha256"] == _sha256(p)):
            skipped.append(p)
        else:
            to_run.append(p)
    return to_run, skipped


def run_queue(paths, out_csv, workers=None, progress=print, **params):
    """Run every file in `paths` not already finished in `out_csv`.

    `params` are `estimate_file`'s keyword parameters, shared by every file.
    `workers` defaults to cores - 1. Returns a summary dict. On Ctrl-C the
    pool is terminated; every row already written stays, and a rerun picks up
    the rest.

    Call it only from under an `if __name__ == "__main__":` guard. Workers are
    spawned, so each re-imports the calling script, and a spawn pool replaces
    a worker that dies on that import without end.
    """
    import multiprocessing as mp

    params = dict(params)
    params.setdefault("n_ions", 1)
    params.setdefault("drive_axis", 1)
    params.setdefault("gas", "n2")
    params.setdefault("hc_profile", HC_PROFILE)
    params.setdefault("n_ens", N_ENS)
    params.setdefault("n_steps", N_STEPS)
    params.setdefault("n_shards", N_SHARDS)
    params.setdefault("n_blocks", N_BLOCKS)
    check_params(**params)
    paths = [os.path.abspath(p) for p in paths]
    if len({os.path.normcase(p) for p in paths}) != len(paths):
        raise ValueError("the same file appears twice in the queue")
    if workers is None:
        workers = max((os.cpu_count() or 2) - 1, 1)

    to_run, skipped = plan(paths, out_csv, params)
    commit_id = commit()
    seen = {r["commit"] for r in read_csv(out_csv) if r["status"] == "ok"}
    if seen - {commit_id}:
        progress("note: {} already holds rows from commit(s) {}; this run "
                 "is {}".format(out_csv, ", ".join(sorted(seen)), commit_id))
    for p in skipped:
        progress("skip  {}  (finished row with matching parameters)".format(
            os.path.basename(p)))

    new = not os.path.exists(out_csv) or os.path.getsize(out_csv) == 0
    if not new:
        _repair_tail(out_csv)
    summary = {"n_queued": len(paths), "n_skipped": len(skipped),
               "n_ok": 0, "n_error": 0, "interrupted": False,
               "commit": commit_id}
    if not to_run:
        summary["n_dropped"] = _compact(out_csv) if not new else 0
        return summary

    jobs = [(p, params, commit_id) for p in to_run]
    saved = {k: os.environ.get(k) for k in _THREAD_VARS}
    os.environ.update({k: "1" for k in _THREAD_VARS})
    fh = open(out_csv, "a", encoding="utf-8", newline="")
    wr = csv.writer(fh, lineterminator="\n")
    if new:
        wr.writerow(COLUMNS)
        fh.flush()
    n_workers = min(int(workers), len(jobs))
    pool = mp.get_context("spawn").Pool(n_workers, initializer=_worker_init)
    try:
        for i, row in enumerate(pool.imap_unordered(_run_one, jobs), 1):
            wr.writerow([_fmt(row.get(c)) for c in COLUMNS])
            fh.flush()
            os.fsync(fh.fileno())
            ok = row["status"] == "ok"
            summary["n_ok" if ok else "n_error"] += 1
            if ok:
                msg = ("T_u {:.1f} +/- {:.1f} K (95 %; tier {}, sys {:+.1f} "
                       "to {:+.1f} K)  shape class {}  {} events{}".format(
                           row["T_u_K"], row["T_u_ci95_K"], row["tier"],
                           # the band's smaller end first, as the record's
                           # `systematic_K` and the reporting guide give it
                           row["dT_sys_hi_K"] or 0.0,
                           row["dT_sys_lo_K"] or 0.0, row["shape_class"],
                           row["n_events"],
                           "  WARNS" if row["diagnostics_warning"] else ""))
            else:
                msg = row["error"]
            progress("[{}/{}] {:5s} {}  {:.0f} s  {}".format(
                i, len(jobs), "ok" if ok else "ERROR", row["file"],
                row["elapsed_s"], msg))
        pool.close()
    except KeyboardInterrupt:
        pool.terminate()
        summary["interrupted"] = True
        progress("interrupted: {} row(s) written; rerun the same command to "
                 "finish the rest".format(summary["n_ok"]
                                          + summary["n_error"]))
    finally:
        pool.join()
        fh.close()
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    if not summary["interrupted"]:
        summary["n_dropped"] = _compact(out_csv)
    return summary

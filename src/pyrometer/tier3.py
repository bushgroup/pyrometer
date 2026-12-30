"""One call from a trajectory file to a tier-3 correction sidecar.

`measure_trajectory(path, plateau, ...)` is the whole tier-3 workflow for a
condition outside the store: it reads a `pyrometer.traj` collision file (and
its time-stream companion, if it names one), windows the plateau, estimates
`T_u` there, reads its diagnostics (`sc.diagnose_condition`), prints what the
measurement will cost, measures the correction (`sc.measure_correction`) and
writes it as a JSON sidecar beside the trajectory, `<stem>.correction.json`,
which `sc.load_correction` reads and `pyrometer.mc` reports at tier 3. A
caller needs none of the internal call sequence. `tools/tier3_correction.py`
is the command-line form (lab record, task 226).

Only trajectory files are accepted, never bare arrays (lab record, task 226,
D3): every input then carries its own metadata, and nothing rests on
caller-supplied provenance. Where each input comes from:

==================  =========================================================
input               source
==================  =========================================================
velocities, tof     the collision file, windowed to the plateau
time stream         the companion the file names (`timestep="auto"`)
plateau             argument: a workbench segment name or `(lo, hi)` in us
span                the plateau's own length
ion count           the distinct `ion_n` inside the plateau
mass                condition block `m_da` (required)
heat capacity       condition block `natoms` with `hc_profile` (argument,
                    default "peptide"), or an `hc` argument
gas                 condition block `gas` (else workbench `gas`; else the
                    `gas` argument)
T_gas               condition block `T_gas_K` if a file carries it, else
                    the argument, else `T_GAS` (no file of record has it)
drive axis          condition block `drive_axis` if present, else argument
drive frequency     condition block `drive_omega_rad_s` if present, else
                    argument
T_u and its CI      `mc.recorded_pool_report` on the plateau, unless given
streams             `rng.stream` under `stream_prefix` and `label`
run sizes, shards   arguments, defaulting to the store's protocol
==================  =========================================================

`drive_axis`, `drive_omega_rad_s` and `T_gas_K` are optional condition-block
fields this module defines (`DRIVE_AXIS_KEY`, `DRIVE_OMEGA_KEY`,
`T_GAS_KEY`); no file of record carries them, so for those files the drive
axis and frequency are arguments. Where a file carries one and the caller
passes it too, the two must agree or the call is refused.

Refusals are `Refusal` exceptions with a named `reason` (`REFUSALS`), raised
before any Monte Carlo runs. Nothing the diagnostics read refuses (lab
record, task 230): on shape class `mixture` or a high longest-window `Q_het`
the call warns (`sc.diagnostics_warning`) and still measures. A plateau
shorter than `sc.BIMODALITY_MIN_SPAN_US` is measured too; its bimodality
reading is marked undetermined.

What this does not change. The condition record is N2 by construction
(`sc.diagnose_condition`); the measurement runs in the file's own bath and
stamps its own domain verdict (`sc.measure_correction`, lab record, task 225),
so a correction measured off N2 at 298 K is flagged, never refused, and is a
model `f` tuned to an N2-derived target. The measurement models a coherent
drive at the frequency given; whether the real drive is coherent is not
tested here (`physics.CORRECTION_TIERS[3]`).
"""

import json
import math
import os
import time

from . import T_GAS, sc
from .deprecated import Record

#: Optional condition-block fields this module reads (see the docstring).
DRIVE_AXIS_KEY = "drive_axis"            # "vx" / "vy" / "vz", or 0 / 1 / 2
DRIVE_OMEGA_KEY = "drive_omega_rad_s"    # the drive's angular frequency
T_GAS_KEY = "T_gas_K"                    # the bath temperature

AXES = {"vx": 0, "vy": 1, "vz": 2}
SIDECAR_SUFFIX = ".correction.json"

#: The `T_u` estimator's default sizes (`mc.recorded_pool_report`'s own).
T_U_SIZES = {"n_ens": 10000, "n_steps": 16000, "n_shards": None}

REFUSALS = {
    "plateau_unknown": "the plateau is not a workbench segment of this file "
                       "or not a window (lo, hi) with hi > lo",
    "plateau_empty": "no collision records fall inside the plateau",
    "drive_frequency_unknown": "neither the file (condition block "
                               "drive_omega_rad_s) nor the call gives the "
                               "drive's frequency, so the drive cannot be "
                               "matched",
    "drive_axis_unknown": "neither the file (condition block drive_axis) nor "
                          "the call names the velocity component the drive "
                          "acts along",
    "metadata_conflict": "an argument disagrees with the file's own metadata",
    "mass_unknown": "the condition block carries no m_da",
    "heat_capacity_unknown": "no hc given and the condition block carries no "
                             "natoms",
    "gas_unknown": "neither the file nor the call names the bath gas",
    "sidecar_exists": "a correction sidecar already sits beside the "
                      "trajectory; move it away rather than overwrite it",
}


class Refusal(ValueError):
    """A call `measure_trajectory` will not run; `reason` is a `REFUSALS`
    key."""

    def __init__(self, reason, detail=""):
        self.reason = reason
        super().__init__("{}: {}{}".format(
            reason, REFUSALS[reason], " ({})".format(detail) if detail else ""))


# ---------------------------------------------------------------------------
# What a measurement costs.
#
# Measured, not modelled: the production re-measurement of hold-BK-sweep-20V
# (lab record, task 225's run of task 224's check), one core of the lab's
# 18-core workstation, store run sizes, unsharded. Its eight
# self-consistent-vs-exogenous runs took 225-272 s, mean 250.5 s; its ten
# amplitude-tune iterations the rest of the 2384 s measurement, 38 s each.
# The diagnostics stage (the `T_u` estimate and the condition record) is this
# module's own, measured on the same file by this task (T_u 52-60 s on either
# stream, the record 9 s, plus the read). Other run sizes scale these
# linearly in ion-collisions, which is rough; sharding divides only the runs
# (the tune is unsharded), and assumes a free physical core per worker.
# ---------------------------------------------------------------------------

COST_SOURCE = ("lab record, tasks 225 and 226: hold-BK-sweep-20V at the "
               "store's run sizes, one core of the lab's 18-core workstation")
COST_S_PER_RUN = 250.5
COST_S_PER_TUNE_ITER = 38.0
COST_S_T_U = 55.0
COST_S_DIAGNOSTICS = 10.0


def _tune_iters(ratio):
    return 4 if ratio < 3.0 else 2        # sc.measure_correction's own rule


def cost_estimate(run_sizes=None, n_shards=None, workers=1, ratio_primary=None,
                  seeds=sc.SEEDS, ladder=sc.OMEGA_LADDER, T_u_given=False,
                  T_u_sizes=None):
    """Wall-time estimate of one `measure_trajectory` call, in seconds.

    -> dict with the run count, the tune iterations, the per-run and
    per-iteration times (`COST_S_*`, scaled to `run_sizes`), the
    diagnostics stage, and `serial_s` / `wall_s` (with `n_shards` and `workers`).
    `ratio_primary` None (before the diagnostics) assumes the near-crossover
    tune, four iterations: an upper bound.
    """
    sizes = dict(sc.RUN_SIZES_PROD, **(run_sizes or {}))
    p = sc.RUN_SIZES_PROD
    run_scale = ((sizes["n_ens"] * sizes["n_coll"]
                  + sizes["mc_ens"] * sizes["mc_steps"])
                 / (p["n_ens"] * p["n_coll"] + p["mc_ens"] * p["mc_steps"]))
    tune_scale = ((sizes["n_ens_tune"] * sizes["n_coll_tune"])
                  / (p["n_ens_tune"] * p["n_coll_tune"]))
    n_runs = len(seeds) + 2 + len(ladder)
    tune = (4 if ratio_primary is None else _tune_iters(ratio_primary)) \
        + sum(_tune_iters(r) for r in ladder)
    s_run = COST_S_PER_RUN * run_scale
    s_tune = COST_S_PER_TUNE_ITER * tune_scale
    tu = dict(T_U_SIZES, **(T_u_sizes or {}))
    s_tu = 0.0 if T_u_given else COST_S_T_U * (
        tu["n_ens"] * tu["n_steps"]
        / (T_U_SIZES["n_ens"] * T_U_SIZES["n_steps"]))
    s_lic = s_tu + COST_S_DIAGNOSTICS
    par = 1
    if n_shards is not None and int(n_shards) >= 2:
        w = 1 if workers is None else max(int(getattr(workers, "_processes",
                                                      None) or workers), 1)
        par = max(1, min(int(n_shards), w))
    serial = s_lic + tune * s_tune + n_runs * s_run
    wall = s_lic + tune * s_tune + n_runs * s_run / par
    return {"n_runs": n_runs, "tune_iterations": tune,
            "s_per_run": s_run, "s_per_tune_iteration": s_tune,
            "s_diagnostics_stage": s_lic, "parallel_runs": par,
            "serial_s": serial, "wall_s": wall,
            "toy_size": sizes != p, "upper_bound": ratio_primary is None,
            "source": COST_SOURCE}


def format_cost(c):
    """One paragraph a user reads before committing an hour of CPU."""
    lines = [
        "cost estimate{}: diagnostics stage {:.1f} min; then {} measurement runs "
        "x {:.1f} min + {} tune iterations x {:.2f} min".format(
            " (upper bound, before the diagnostics)" if c["upper_bound"] else "",
            c["s_diagnostics_stage"] / 60, c["n_runs"], c["s_per_run"] / 60,
            c["tune_iterations"], c["s_per_tune_iteration"] / 60),
        "  serial {:.1f} min on one core; {}".format(
            c["serial_s"] / 60,
            "with these shards and workers ~{:.1f} min wall ({} runs' worth "
            "in parallel; the tune stays serial)".format(
                c["wall_s"] / 60, c["parallel_runs"])
            if c["parallel_runs"] > 1 else
            "n_shards >= 2 with as many workers divides the {} runs' share "
            "({:.1f} min), not the tune".format(
                c["n_runs"], c["n_runs"] * c["s_per_run"] / 60)),
        "  measured on {}{}".format(
            c["source"], "; scaled linearly to toy sizes" if c["toy_size"]
            else "")]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# The inventory: every value the calls need, and where it came from.
# ---------------------------------------------------------------------------

def _axis(value):
    if isinstance(value, str) and value.lower() in AXES:
        return AXES[value.lower()]
    if isinstance(value, (int,)) and not isinstance(value, bool) \
            and value in (0, 1, 2):
        return int(value)
    raise ValueError("a drive axis is one of vx, vy, vz (or 0, 1, 2); got "
                     "{!r}".format(value))


class _PrefixedStream:
    """`rng.stream` under a prefix, as a picklable callable: the shards of a
    measurement run in worker processes, which a local lambda cannot reach."""

    def __init__(self, prefix):
        self.prefix = prefix

    def __call__(self, label):
        from . import rng
        return rng.stream("{}:{}".format(self.prefix, label))


def _pick(name, arg, meta, meta_key, parse=lambda x: x, default=None,
          default_note=None, refusal=None, same=lambda a, b: a == b):
    """(value, source) from an argument and the file's own field."""
    a = None if arg is None else parse(arg)
    m = None if meta is None else parse(meta)
    if a is not None and m is not None:
        if not same(a, m):
            raise Refusal("metadata_conflict", "{}: argument {!r}, file {} "
                          "{!r}".format(name, arg, meta_key, meta))
        return a, "argument, agreeing with the file's " + meta_key
    if m is not None:
        return m, "file metadata: " + meta_key
    if a is not None:
        return a, "argument"
    if default is not None:
        return default, default_note
    raise Refusal(refusal)


def sidecar_path(path):
    """Where `measure_trajectory` writes the sidecar for a trajectory: beside
    the collision file, `<stem>.correction.json`."""
    from . import traj
    cpath, _ = traj.pair(path)
    stem = os.path.basename(cpath)
    if stem.endswith(".parquet"):
        stem = stem[:-len(".parquet")]
    return os.path.join(os.path.dirname(os.path.abspath(cpath)),
                        stem + SIDECAR_SUFFIX)


def inventory(path, plateau, *, omega_rad_s=None, drive_axis=None, gas=None,
              T_gas=None, hc=None, hc_profile="peptide"):
    """Resolve every metadata-borne input of a call, or refuse.

    -> (inputs, doc, cpath): `inputs` maps each quantity to
    `{"value", "from"}`; nothing here reads a row of data.
    """
    from . import traj
    cpath, _ = traj.pair(path)
    doc = traj.metadata(cpath)
    cond = doc.get("condition") or {}
    wb = doc.get("workbench") or {}
    inp = {}

    segs = wb.get("segments") or {}
    if isinstance(plateau, str):
        if plateau not in segs:
            raise Refusal("plateau_unknown", "{!r}; the file's segments are "
                          "{}".format(plateau, sorted(segs) or "none"))
        lo, hi = (float(x) for x in segs[plateau])
        src = "file metadata: workbench.segments[{!r}]".format(plateau)
    else:
        try:
            lo, hi = (float(x) for x in plateau)
        except (TypeError, ValueError):
            raise Refusal("plateau_unknown", repr(plateau)) from None
        src = "argument"
    if not (math.isfinite(lo) and math.isfinite(hi) and hi > lo):
        raise Refusal("plateau_unknown", "[{}, {}] us".format(lo, hi))
    inp["plateau_us"] = {"value": [lo, hi], "from": src,
                         "name": plateau if isinstance(plateau, str) else None}
    span = hi - lo
    inp["span_us"] = {"value": span, "from": "the plateau's length"}

    ax, src = _pick("drive_axis", drive_axis, cond.get(DRIVE_AXIS_KEY),
                    "condition." + DRIVE_AXIS_KEY, parse=_axis,
                    refusal="drive_axis_unknown")
    inp["drive_axis"] = {"value": ax, "from": src}

    def _omega(x):
        x = float(x)
        if not (math.isfinite(x) and x > 0):
            raise Refusal("drive_frequency_unknown",
                          "not a positive frequency: {!r}".format(x))
        return x
    om, src = _pick("omega_rad_s", omega_rad_s, cond.get(DRIVE_OMEGA_KEY),
                    "condition." + DRIVE_OMEGA_KEY, parse=_omega,
                    refusal="drive_frequency_unknown",
                    same=lambda a, b: abs(a - b) <= 1e-9 * abs(b))
    inp["omega_rad_s"] = {"value": om, "from": src}

    if cond.get("m_da") is None:
        raise Refusal("mass_unknown")
    inp["m_da"] = {"value": float(cond["m_da"]),
                   "from": "file metadata: condition.m_da"}

    if hc is not None:
        inp["heat_capacity"] = {"value": {"natoms": getattr(hc, "natoms", None),
                                          "profile": getattr(hc, "profname",
                                                             None)},
                                "from": "argument (hc)"}
    elif cond.get("natoms") is None:
        raise Refusal("heat_capacity_unknown")
    else:
        inp["heat_capacity"] = {
            "value": {"natoms": int(cond["natoms"]), "profile": hc_profile},
            "from": "file metadata: condition.natoms; profile "
                    + ("argument" if hc_profile != "peptide"
                       else "default (peptide)")}

    meta_gas = cond.get("gas", wb.get("gas"))
    g, src = _pick("gas", gas, meta_gas,
                   "condition.gas" if "gas" in cond else "workbench.gas",
                   parse=lambda x: str(x).lower(), refusal="gas_unknown")
    inp["gas"] = {"value": g, "from": src}
    T, src = _pick("T_gas", T_gas, cond.get(T_GAS_KEY),
                   "condition." + T_GAS_KEY, parse=float, default=T_GAS,
                   default_note="default (pyrometer.T_GAS; the format carries "
                                "no bath temperature)",
                   same=lambda a, b: abs(a - b) <= 1e-9)
    inp["T_gas"] = {"value": T, "from": src}

    inp["flight_id"] = {"value": cond.get("flight_id"),
                        "from": "file metadata: condition.flight_id"}
    inp["recording_side"] = {"value": cond.get("recording_side"),
                             "from": "file metadata: condition.recording_side"}
    return inp, doc, cpath


# ---------------------------------------------------------------------------
# The driver.
# ---------------------------------------------------------------------------

def measure_trajectory(path, plateau, *, omega_rad_s=None, drive_axis=None,
                       case=None, gas=None, T_gas=None, hc=None,
                       hc_profile="peptide", T_u=None, T_u_ci95=None,
                       T_u_sizes=None, timestep="auto", stream_prefix="tier3",
                       label=None, run_sizes=None, n_shards=None, workers=1,
                       dry_run=False, sidecar=True, source=None,
                       metric_kwargs=None, verbose=True):
    """A trajectory file and its plateau in; its diagnostics and a measured
    `Correction` (written as a sidecar) out.

    `path` is a `pyrometer.traj` collision file or its time-stream companion.
    `plateau` is a workbench segment name (`"clock"`) or `(lo, hi)` in us. `omega_rad_s` and
    `drive_axis` ("vx"/"vy"/"vz" or 0/1/2) are needed unless the file
    carries them (the module docstring's table says where every input comes
    from). `gas`, `T_gas`, `hc` / `hc_profile` override nothing the file
    says: they fill what it lacks, and must agree with what it has.

    `T_u` (and `T_u_ci95`), if given, skip the estimator; otherwise
    `mc.recorded_pool_report` runs on the plateau at `T_U_SIZES` (override
    with `T_u_sizes`), on the time stream when one is used. `timestep`:
    `"auto"` uses the file's companion when it names one, `False` the
    collision records only (every store entry's path), `True` requires one.

    Streams: the condition record draws `rng.stream("<prefix>:license:<label>")`
    (the stream name predates task 231 and is kept, so every archived record
    reproduces), the
    estimator `"<prefix>:T_u:<label>"`, and the measurement
    `"<prefix>:<case>:..."`; `label` defaults to the file's `flight_id` (else
    its stem) and `case` to `label`. Pass the store entry's own prefix and
    label to re-measure it at common random numbers.

    `run_sizes`, `n_shards`, `workers` are `sc.measure_correction`'s; a run
    size off the store's stamps the result toy-size. The cost estimate
    (`cost_estimate`) is printed before the estimator runs and again, exact,
    after the condition record. `dry_run` stops after the record. `sidecar`: True
    writes beside the trajectory (`sidecar_path`), a path writes there,
    False writes nothing; an existing sidecar is a refusal, raised before
    anything runs, never an overwrite.

    Returns a dict: `condition` (`sc.diagnose_condition`'s record),
    `diagnostics_warning` (`sc.diagnostics_warning`, None unless a trigger
    fires), `correction` (None on a dry run), `detail` (`measure_correction`'s), `sidecar` (the path
    written, or None), `inputs` (the inventory), `cost`, `clock`
    (`sc.condition_clock` of the plateau), `wall_s` by stage.
    """
    import numpy as np

    from . import benchmark, data, mc, physics, rng

    t_start = time.time()
    inp, doc, cpath = inventory(path, plateau, omega_rad_s=omega_rad_s,
                                drive_axis=drive_axis, gas=gas, T_gas=T_gas,
                                hc=hc, hc_profile=hc_profile)
    inp = Record(inp)
    lo, hi = inp["plateau_us"]["value"]
    span = inp["span_us"]["value"]
    m_da = inp["m_da"]["value"]
    g, Tg = inp["gas"]["value"], inp["T_gas"]["value"]
    mg_da = sc._bath(g, Tg)[1]
    cond = doc.get("condition") or {}

    if sidecar is True:
        out_path = sidecar_path(cpath)
    elif sidecar:
        out_path = os.path.abspath(os.fspath(sidecar))
    else:
        out_path = None
    if out_path is not None and not dry_run and os.path.exists(out_path):
        raise Refusal("sidecar_exists", out_path)

    if label is None:
        label = cond.get("flight_id") or os.path.basename(cpath).rsplit(
            ".parquet", 1)[0]
    case = label if case is None else case
    if verbose:
        print("{}: {} plateau [{:g}, {:g}] us, {} at {:g} K, drive axis {}, "
              "omega {:.4g} rad/s".format(
                  case, os.path.basename(cpath), lo, hi, g, Tg,
                  "xyz"[inp["drive_axis"]["value"]],
                  inp["omega_rad_s"]["value"]), flush=True)
        if not dry_run:
            print(format_cost(cost_estimate(
                run_sizes, n_shards, workers, T_u_given=T_u is not None,
                T_u_sizes=T_u_sizes)), flush=True)

    consumer = "pyrometer.tier3.measure_trajectory"
    fl = data.open_flight(cpath, tof_range=(lo, hi), consumer=consumer)
    if timestep is True and fl.timestep is None:
        raise Refusal("metadata_conflict", "timestep=True but {} names no "
                      "companion".format(os.path.basename(cpath)))
    ts = fl.timestep if timestep in ("auto", True) else None
    v_ion, tof, ion_n = fl.collision
    if v_ion.shape[0] == 0:
        raise Refusal("plateau_empty", "[{:g}, {:g}] us".format(lo, hi))
    n_ions = int(np.unique(ion_n).size)
    inp["n_ions"] = {"value": n_ions,
                     "from": "data: distinct ion_n in the plateau",
                     "file_says": cond.get("n_ions")}
    inp["time_weighted_path"] = {
        "value": (physics.TIME_WEIGHTED_PATH_TIME if ts is not None
                  else physics.TIME_WEIGHTED_PATH_DEWEIGHTED),
        "from": ("the file's companion ({})".format(
            os.path.basename(fl.paths[1])) if ts is not None
            else "collision records only" + (" (timestep=False)"
                                          if fl.timestep is not None else
                                          "; the file names no companion"))}
    hc_v = inp["heat_capacity"]["value"]
    if hc is None:
        hc = data.HeatCapacity(hc_v["natoms"], hc_v["profile"])

    wall = {}
    t0 = time.time()
    if T_u is None:
        tu = dict(T_U_SIZES, **(T_u_sizes or {}))
        rec = mc.recorded_pool_report(
            v_ion if ts is None else ts[0], m_da, hc,
            "{}:T_u:{}".format(stream_prefix, label), n_ens=tu["n_ens"],
            n_steps=tu["n_steps"], n_shards=tu["n_shards"], span_us=span,
            workers=workers, tier=2, mg_da=mg_da, T_gas=Tg,
            ticks=None if ts is None else ts[2])
        T_u, T_u_ci95 = float(rec["T_u"]), float(rec["T_u_ci95"])
        inp["T_u"] = {"value": T_u, "ci95": T_u_ci95,
                      "from": "mc.recorded_pool_report on the plateau "
                              "({})".format(rec["error_kind"]),
                      "sizes": tu}
    else:
        T_u = float(T_u)
        inp["T_u"] = {"value": T_u, "ci95": T_u_ci95, "from": "argument"}
    wall["T_u"] = time.time() - t0

    t0 = time.time()
    lic = sc.diagnose_condition(
        v_ion, tof, m_da, rng.stream("{}:license:{}".format(stream_prefix,
                                                            label)),
        T_u_est=T_u, drive_axis=inp["drive_axis"]["value"],
        omega_rad_s=inp["omega_rad_s"]["value"], n_ions=n_ions, span_us=span,
        metric_kwargs=(benchmark.METRIC_SETTINGS if metric_kwargs is None
                       else metric_kwargs),
        timestep=ts)
    wall["diagnostics"] = time.time() - t0
    clock = sc.condition_clock(flight=fl, m_da=m_da, n_ions=n_ions,
                               span_us=span, T_u_est=T_u,
                               omega_rad_s=inp["omega_rad_s"]["value"],
                               timestep=ts)
    cost = cost_estimate(run_sizes, n_shards, workers,
                         ratio_primary=lic["omega_over_nu_drag"],
                         T_u_given=True)
    result = {"path": cpath, "case": case, "condition": lic, "correction": None,
              "detail": None, "sidecar": None, "inputs": inp, "cost": cost,
              "clock": clock, "wall_s": wall, "dry_run": bool(dry_run)}
    dg = lic["diagnostics"]
    result["diagnostics_warning"] = lic["warning"]
    if verbose:
        print("{}: shape class {}, Q_het(longest dwell window) {:.2g}, "
              "drive-axis bimodality {:.3f}{} -- T_u {:.2f} K, T_cm "
              "{:.2f} +/- {:.2f} K, omega/nu_drag {:.3f} ({})".format(
                  case, dg["shape_class"], dg["Q_het_longest_window"],
                  dg["bimodality_time_weighted"],
                  " (undetermined: pool shorter than {:g} us)".format(
                      sc.BIMODALITY_MIN_SPAN_US)
                  if dg["bimodality_undetermined"] else "",
                  T_u, lic["T_cm"], lic["sd_T_cm"],
                  lic["omega_over_nu_drag"], dg["time_weighted_path"]), flush=True)
    if dry_run:
        result["wall_s"]["total"] = time.time() - t_start
        if verbose:
            print(format_cost(cost), flush=True)
        return result

    if verbose:
        print(format_cost(cost), flush=True)
    t0 = time.time()
    corr, detail = sc.measure_correction(
        case, lic, hc, m_da, T_u,
        _PrefixedStream(stream_prefix),
        T_u_ci95_real=T_u_ci95, n_shards=n_shards, workers=workers,
        run_sizes=run_sizes, gas=g, T_gas=Tg, verbose=verbose,
        source=source or "pyrometer.tier3.measure_trajectory on {}, plateau "
                         "[{:g}, {:g}] us".format(os.path.basename(cpath),
                                                  lo, hi))
    wall["measure"] = time.time() - t0
    wall["total"] = time.time() - t_start
    corr.extra["trajectory"] = {
        "file": os.path.basename(cpath),
        "source_sha256": (doc.get("provenance") or {}).get("source_sha256"),
        "stream_prefix": stream_prefix, "label": label,
        "inputs": inp, "wall_s": dict(wall)}
    result.update(correction=corr, detail=detail)
    if out_path is not None:
        with open(out_path, "x", encoding="utf-8", newline="\n") as fh:
            json.dump(corr.to_dict(), fh, indent=2, sort_keys=True)
            fh.write("\n")
        result["sidecar"] = out_path
        if verbose:
            print("wrote", out_path, flush=True)
    return result

"""Self-check for a fresh clone: no lab data, no hand-supplied files needed.

Every check below is a physics identity or an exact closed form evaluated on
*synthetic, seeded* distributions -- nothing here depends on the private lab
repo (pyrometer-lab) or on a trajectory file. Checks that need the read-only
reference checkout under external/ (the heat capacity and the internal-energy
MC, both of which read GetIonSPA's heat-capacity profiles) run only if
external/ is present and are reported as skipped otherwise;
`uv run tools/bootstrap.py` fetches it. The least-squares baseline control is
*not* among them: task 61 transcribed that baseline into the package, so it
runs in a bare public clone.

This is the public counterpart of the lab repo's tools/check_core.py, which
additionally pins the shared core against numbers published in the archived
lab record and needs the lab data to run.

Run:  uv run tools/check_public.py
"""

import gzip
import json
import os
import re
import shutil
import sys
import tempfile

import numpy as np

import pyrometer
from pyrometer import KB, DA, MG, MG_DA, T_GAS, metric, physics, rng, traj


def _plain_parquet(tmp):
    """A Parquet file with no pyrometer metadata, to check read() refuses it."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    path = os.path.join(tmp, "not-a-trajectory.parquet")
    pq.write_table(pa.table({"tof": pa.array([0.0, 1.0])}), path)
    return path

FAIL = []
SKIPPED = []


def check(name, got, want, tol, unit=""):
    ok = abs(got - want) <= tol
    print("{:4s} {:52s} got {:12.5f}  want {:12.5f} +/- {:g} {}".format(
        "OK" if ok else "FAIL", name, got, want, tol, unit))
    if not ok:
        FAIL.append(name)


def check_true(name, cond):
    print("{:4s} {}".format("OK" if cond else "FAIL", name))
    if not cond:
        FAIL.append(name)


M_DA = 1060.56                      # bradykinin 1+/2+ neutral mass, Da
MI = M_DA * DA
MU = MI * MG / (MI + MG)

print("--- constants " + "-" * 60)
check("kB", KB, 1.380649e-23, 0.0, "J/K")
check("m_g (N2) / Da", MG / DA, 28.0, 1e-12)

print()
print("--- shape metrics and mean-energy T on an exact Maxwellian " + "-" * 14)
# Ambient thermal ion at T_GAS against fresh gas partners: the relative-speed
# sample is Maxwellian in the reduced mass, so <s^4>/<s^2>^2 = 5/3, R = 1,
# and mu <s^2>/(3 kB) = T_GAS. Large n, fixed named streams.
n = 400_000
g = rng.stream("check-public-ambient")
v_i = rng.thermal_v(n, T_GAS, MI, rng=g)
v_g = rng.gas_draw((n, 3), rng=g)
s = np.linalg.norm(v_i - v_g, axis=1)
check("<s^4>/<s^2>^2 (K_MB = 5/3)", physics.shape_K(s), physics.K_MB, 0.01)
check("R (R_MB = 1)", physics.shape_R(s), physics.R_MB, 0.003)
check("T_amb_E at equilibrium", physics.T_mean_energy(s, mu=MU), T_GAS, 1.0, "K")

print()
print("--- recording-rule inversion (the pipe-weighting bias) " + "-" * 18)
# A *recorded* (rate-sampled) pool from a hot Maxwellian ion: ambient_T_ion
# must undo the recording rule and recover the true translational temperature.
T_TR = 2000.0
g = rng.stream("check-public-pipe")
v_rec = metric.maxwellian_pool(120_000, T_TR, MI, g)
check("ambient_T_ion undoes rate sampling", metric.ambient_T_ion(v_rec, MI),
      T_TR, 12.0, "K")
check_true("ambient_weights ESS > 0.9 on the recorded pool",
           physics.effective_sample_size(physics.ambient_weights(v_rec))
           / v_rec.shape[0] > 0.9)
# Pipe-vs-ambient mean-energy split on an *ambient* hot pool must match the
# exact closed form pipe_bias_dT (lab record, task 13).
v_i = rng.thermal_v(n, T_TR, MI, rng=g)
v_g = rng.gas_draw((n, 3), rng=g)
s = np.linalg.norm(v_i - v_g, axis=1)
w_pipe = physics.record_rate(v_i)
dT_meas = (physics.T_mean_energy(s, w=w_pipe, mu=MU)
           - physics.T_mean_energy(s, mu=MU))
check("pipe bias == closed form", dT_meas, physics.pipe_bias_dT(T_TR, M_DA),
      0.8, "K")
# T_amb <-> T_tr inversion is exact.
T_amb = (MG_DA * T_TR + M_DA * T_GAS) / (M_DA + MG_DA)
check("T_translational_from_amb inverts T_amb(T_tr)",
      physics.T_translational_from_amb(T_amb, M_DA), T_TR, 1e-9, "K")

print()
print("--- convention guard and recoil fixed point " + "-" * 30)
check("recoil_correct fixed point at T_gas",
      physics.recoil_correct(T_GAS * (1.0 + MG_DA / M_DA), M_DA), T_GAS,
      1e-12, "K")
try:
    physics.FLUX_PAIRED.correct(500.0, M_DA)
    check_true("FLUX_PAIRED.correct refuses to drive internal energy", False)
except ValueError:
    check_true("FLUX_PAIRED.correct refuses to drive internal energy", True)
check_true("REPORTED primary is the ambient-driven T_u",
           physics.REPORTED["primary"] == "T_u_amb")

print()
print("--- the correction-tier ladder " + "-" * 43)
# The ladder is a declaration, so what a check can verify is that it stays
# well-formed and that its two structural rules are enforced in code rather
# than described in prose.
check_true("tiers are levels 0..3, contiguous",
           [t.level for t in physics.CORRECTION_TIERS] == [0, 1, 2, 3])
check_true("tier 0 (as-recorded) is prohibited",
           physics.tier(0).prohibited and not any(
               t.prohibited for t in physics.CORRECTION_TIERS[1:]))
check_true("every tier names what it does NOT remove",
           all(t.leaves for t in physics.CORRECTION_TIERS[1:]))
check_true("REPORTED carries the tier vocabulary",
           physics.REPORTED["tier_floor"] == 1
           and physics.REPORTED["tier_default"] == 2
           and physics.REPORTED["tier_best"] == physics.MAX_TIER)
check_true("tier() resolves by level and by name",
           physics.tier(3) is physics.tier("per-condition self-consistent"))

# The store: every entry must be a licensed, provenance-stamped reduction of
# the excess, and its two uncertainties must be smaller than the correction.
from pyrometer import mc, sc   # noqa: E402
check_true("every stored correction is licensed and stamped",
           bool(sc.CORRECTIONS) and all(
               c.licensed and c.source and c.licence
               for c in sc.CORRECTIONS.values()))
check_true("every stored correction reduces the excess",
           all(T_GAS < c.apply(600.0) < 600.0 for c in sc.CORRECTIONS.values()))
check_true("stored uncertainties are smaller than the corrections",
           all(0.0 < c.sig_total < c.f for c in sc.CORRECTIONS.values()))
# ...and the one-tier rule: a set falls back together, and an explicit request
# for a tier some member cannot reach is refused rather than silently dropped.
_measured = sc.measured_cases()[0]
_rows, _res = mc.tiered_report_set(
    [{"case": _measured, "T_u": 600.0}, {"case": None, "T_u": 600.0}])
check_true("a mixed set falls back to tier 2 together",
           _res["level"] == 2 and len({r["tier"] for r in _rows}) == 1
           and all(r["dT_correction_K"] == 0.0 for r in _rows))
try:
    mc.tiered_report_set([{"case": _measured, "T_u": 600.0},
                          {"case": None, "T_u": 600.0}], tier=3)
    check_true("an unreachable tier request is refused", False)
except ValueError:
    check_true("an unreachable tier request is refused", True)
try:
    mc.apply_tier(600.0, case=_measured, tier=0)
    check_true("tier 0 cannot be requested", False)
except ValueError:
    check_true("tier 0 cannot be requested", True)
_t3 = mc.apply_tier(600.0, case=_measured)
check_true("a tier-3 report stamps its tier, correction and provenance",
           _t3["tier"] == 3 and _t3["T_u"] < _t3["T_u_tier2"]
           and _t3["correction_source"] and _t3["leaves"])
_t2 = mc.apply_tier(600.0, case=None)
check_true("a tier-2 report states the systematic it leaves standing",
           _t2["tier"] == 2 and _t2["systematic_frac_excess"] == sc.BAND
           and _t2["systematic_K"][0] < 0.0)

print()
print("--- time-resolved reporting: tier cap, gates, clock " + "-" * 22)
# Structural rules of the windowed pathway (pyrometer.timeseries), data-free.
from pyrometer import benchmark, timeseries   # noqa: E402

# The cap: tier 3 is never available time-resolved, even on a licensed
# condition -- its correction f is a steady-state measurement.
try:
    timeseries.resolve_tier(_measured, tier=3)
    check_true("time-resolved tier 3 request is refused", False)
except ValueError:
    check_true("time-resolved tier 3 request is refused", True)
_r = timeseries.resolve_tier(_measured, "auto")
check_true("auto caps a licensed condition at tier 2 with the reason stated",
           _r["level"] == 2 and _r["reachable"] == 3
           and "not validated on transient" in (_r["fallback_reason"] or ""))
check_true("an explicit tier-2 request resolves unchanged",
           timeseries.resolve_tier(_measured, tier=2)["level"] == 2)
check_true("an unmeasured condition resolves to tier 2",
           timeseries.resolve_tier(None)["level"] == 2)
try:
    timeseries.resolve_tier(None, tier=0)
    check_true("tier 0 stays prohibited time-resolved", False)
except ValueError:
    check_true("tier 0 stays prohibited time-resolved", True)

# The gates, on pools with known character. The synthetic generators drive
# axis 0 (benchmark.coherent_ambient), hence drive_axis=0.
g = rng.stream("check-public-ts-gates")
v_th, _ = benchmark.record(benchmark.thermal_ambient(90_000, MI, 485.0, g), g)
check_true("gate-check pool is licence-scale", v_th.shape[0] >= 35_000)
_seg_th = timeseries.segment_gate(v_th, g, drive_axis=0)
check_true("a thermal segment passes the licence gate",
           _seg_th["passed"] and _seg_th["bimodality_ambient"]
           <= timeseries.GATE_BIMODALITY_MAX)
_gates, _v_amb, _diag = timeseries.window_gates(v_th[:35_000], g, _seg_th,
                                                drive_axis=0)
check_true("a window of a certified segment passes both gates",
           _gates["passed"] and _v_amb is not None)
check_true("the threshold applied is the segment's verdict",
           _gates["thresholds"]["segment_bimodality"]
           == _seg_th["bimodality_ambient"]
           and _gates["thresholds"]["bimodality_max"]
           == timeseries.GATE_BIMODALITY_MAX)
# The verdict is the segment's at every window size -- a small window of a
# certified segment keeps its width however noisy its own statistic is. That
# statistic is duration-driven at window scale, which is why the per-window
# threshold this replaced could not work (see timeseries.segment_gate).
_g5, _, _ = timeseries.window_gates(v_th[:5000], g, _seg_th, drive_axis=0)
check_true("a small window of a certified segment still passes",
           _g5["passed"] and not _g5["failed"])
v_co, _ = benchmark.record(
    benchmark.coherent_ambient(40_000, MI, 900.0, 1.0, g), g)
_seg_co = timeseries.segment_gate(v_co, g, drive_axis=0)
check_true("a fully coherent segment fails the licence gate",
           not _seg_co["passed"])
_gates_co, _, _ = timeseries.window_gates(v_co[:5000], g, _seg_co,
                                          drive_axis=0)
check_true("a window of an exposed segment fails the bimodality gate",
           "bimodality" in _gates_co["failed"])
_gates_thin, _v_thin, _ = timeseries.window_gates(v_th[:100], g, _seg_th,
                                                  drive_axis=0)
check_true("a thin window fails min_events and skips the resample",
           _gates_thin["failed"] == ["min_events"] and _v_thin is None)

# The clock inversion. Anchor: a stationary ion's hazard IS nu_ref, so the
# matched nu_ref equals the measured rate exactly there. On a hot pool the
# fast ions are over-recorded, so the matched nu_ref sits below the raw rate
# -- and at the real files' rate (~1.4e8/s) it is ~1e3 above NU_REF_DEFAULT,
# the trap the helper exists to defuse.
_v0 = np.full((64, 3), 1e-10)
check("nu_ref_from_rate stationary-ion anchor",
      sc.nu_ref_from_rate(1.4e8, _v0) / 1.4e8, 1.0, 1e-6)
g = rng.stream("check-public-ts-clock")
_v_hot = metric.maxwellian_pool(50_000, 2000.0, MI, g)
_nr = sc.nu_ref_from_rate(1.4e8, _v_hot)
check_true("matched nu_ref < recorded rate on a hot pool", 0.0 < _nr < 1.4e8)
check_true("matched nu_ref is ~1e3 above NU_REF_DEFAULT at the real rate",
           _nr / sc.NU_REF_DEFAULT > 100.0)
_ck = sc.condition_clock("MB-485")
check("condition_clock reads the synthetic event rate (1/DT_US)",
      _ck["nu_coll_s"] / 1.4e8, 1.0, 0.02)
check_true("condition_clock's nu_ref is far above NU_REF_DEFAULT",
           _ck["nu_ref"] / sc.NU_REF_DEFAULT > 100.0
           and _ck["omega_over_nu_drag"] is None)

print()
print("--- ordered-replay channel: fold identities, refusal, lag "
      + "-" * 15)
# The pre-registered public structural block for the ordered channel (lab
# record, tasks 58, 59). Data-free half: the fold-accumulator identities on
# programmed input, the temperature-refusal semantics of the record class,
# and transition_lag recovering injected lags on synthetic logistic traces.
# The record-level checks that need a real replay (and the heat capacity)
# are in the external-dependent section below.

# Fold accumulator: drive _PhaseAccum with a programmed per-phase-bin
# modulation plus a programmed i.i.d. ensemble spread. within must recover
# the ensemble variance, between the modulation variance, and the law of
# total variance must hold on the accumulated moments (up to the
# finite-ensemble mean jitter sw^2/n_ens, which is the walk analog the fold
# exists to drop).
g = rng.stream("check-public-ordered-fold")
_P, _NB, _SW, _NE = 10.0, 5, 0.07, 512
_m_bin = 1.0 + 0.2 * np.sin(2.0 * np.pi * (np.arange(_NB) + 0.5) / _NB)
_acc = timeseries._PhaseAccum(0.0, _P, _NB, 0.0, 200.0)
_pool = []
for _t in np.arange(0.0, 200.0, 0.05):
    _b = int(_t % _P / _P * _NB)
    _u = _m_bin[_b] + g.normal(0.0, _SW, _NE)
    _acc.add(_t, _u)
    _pool.append(_u)
_d = _acc.decompose()
check("fold within recovers the programmed ensemble variance",
      _d["within"], _SW ** 2 * (1.0 - 1.0 / _NE), 1e-4)
check("fold between recovers the phase-locked modulation variance",
      _d["between"], float(_m_bin.var()), 1e-3)
check("law of total variance on the accumulated moments",
      _d["within"] + _d["between"] + _SW ** 2 / _NE,
      float(np.concatenate(_pool).var()), 2e-4)
check_true("split-half diagnostic correlates the programmed profile",
           _acc.split_half()["corr"] > 0.99)
# Out-of-window steps are refused by the accumulator, not silently pooled.
check_true("the accumulator pools only inside the whole-cycle window",
           not _acc.add(200.0, np.ones(4)) and not _acc.add(-0.1, np.ones(4))
           and _d["n_steps"] == 4000)

# The record class: reading or writing any temperature-vocabulary key is an
# explained refusal, not a bare KeyError; ordinary keys behave as dict.
_rec = timeseries.OrderedRecord({"u_mean_replay": 1.0})
for _k in ("T_u", "T_int", "T_amb_E", "phase_T_raw", "sigma_T"):
    try:
        _rec[_k]
        _ok = False
    except KeyError as e:
        _ok = "re-weighting" in str(e) and "u_mean_replay" in str(e)
    check_true("OrderedRecord refuses {} with the explanation".format(_k),
               _ok)
try:
    _rec["T_u"] = 5.0
    check_true("OrderedRecord refuses to store a temperature key", False)
except KeyError:
    check_true("OrderedRecord refuses to store a temperature key", True)
check_true("OrderedRecord passes ordinary keys through",
           _rec["u_mean_replay"] == 1.0)

# transition_lag on synthetic logistic traces: injected lags of -20/0/+20 us
# must come back within max(2 us, 2 * fit err), with converged fits -- the
# two series deliberately in different units (K-scale vs J-scale).
g = rng.stream("check-public-ordered-lag")
_t = np.arange(0.0, 800.0, 4.0)


def _logi(t, A0, A1, tmid, w):
    return A0 + (A1 - A0) / (1.0 + np.exp(-(t - tmid) / w))


for _lag in (-20.0, 0.0, 20.0):
    _y_ref = _logi(_t, 300.0, 450.0, 400.0, 50.0) + g.normal(0.0, 2.0,
                                                             _t.shape[0])
    _y_pr = (_logi(_t, 4e-19, 7e-19, 400.0 + _lag, 60.0)
             + g.normal(0.0, 4e-21, _t.shape[0]))
    _out = timeseries.transition_lag(_t, _y_ref, _t, _y_pr, 380.0)
    check_true(
        "transition_lag recovers an injected {:+.0f} us lag "
        "(got {})".format(
            _lag, "{:+.1f} +/- {:.1f} us".format(_out["lag_us"],
                                                 _out["lag_err_us"])
            if _out["lag_us"] is not None else "failed fit"),
        _out["lag_us"] is not None
        and abs(_out["lag_us"] - _lag) <= max(2.0, 2.0 * _out["lag_err_us"]))

print()
print("--- metric null on a synthetic Boltzmann pool " + "-" * 28)
g = rng.stream("check-public-null")
v_null = metric.maxwellian_pool(100_000, 500.0, MI, g)
rec = metric.assess(v_null, M_DA, g)
check_true("classify(Boltzmann null) == 'boltzmann' (|Z_K| = {:.2f})".format(
    rec["Z_K"]), metric.classify(rec) == "boltzmann")

print()
print("--- zero-field control: the least-squares baseline " + "-" * 22)
# The least-squares baseline on a synthetic thermal ion at T_GAS must read
# T_GAS: the one condition where the current method is exactly right. This
# check is data-free and, since task 61 transcribed the baseline out of the
# retired reference checkout, dependency-free too -- so a public clone with no
# external/ at all now exercises it.
g = rng.stream("check-public-lsq")
v_i = rng.thermal_v(60_000, T_GAS, MI, rng=g)
T_lsq, _misfit, dist = physics.lsq_baseline(v_i, M_DA,
                                            seed=pyrometer.MASTER_SEED)
check("T_lsq zero-field control", T_lsq, T_GAS, 2.0, "K")
# The four members lab code touches on the returned object, and the grid the
# published method defined: np.arange(0, high, 20) excludes the stop, so
# high=2000 is 99 bins ending at 1980.
check_true("lsq dist exposes v_centers / density / residual / boltzmann_speeds",
           dist.v_centers.shape == (99,) and dist.density.shape == (99,)
           and dist.residual(T_lsq).shape == (99,)
           and dist.boltzmann_speeds(T_lsq).shape == (99,)
           and float(dist.v_centers[-1]) == 1970.0)
# Common random numbers: handed the same gas draw, the baseline is exactly
# reproducible. This is what the published class could not do (task 61).
v_g = rng.gas_draw(v_i.shape, rng=rng.stream("check-public-lsq-crn"))
T_a, _, _ = physics.lsq_baseline(v_i, M_DA, v_gas=v_g)
T_b, _, _ = physics.lsq_baseline(v_i, M_DA, v_gas=v_g)
check_true("shared gas draw gives a bit-identical fit", T_a == T_b)

print()
print("--- trajectory storage format: a data-free round trip " + "-" * 19)
# Synthesize a SIMION recording export in the 14-column generated-sweep
# layout, convert it, and read it back. This is the whole ingestion path the
# real trees now use, exercised without a byte of lab data.
_tmp = tempfile.mkdtemp(prefix="pyrometer-traj-")
g = rng.stream("check-public-traj")
_n = 4000
_tof = np.sort(g.uniform(0.0, 1000.0, _n))
_hdr = ('"Ion N","TOF","Mass","Charge","X","Y","Z","Vx","Vy","Vz","E",'
        '"dE/dx","dE/dy","dE/dz"')
_src = os.path.join(_tmp, "synthetic_25Vgact.txt.gz")
_cols = {k: g.normal(0.0, 1.0, _n) for k in
         ("x", "y", "z", "vx", "vy", "vz", "e", "de_dx", "de_dy", "de_dz")}
with gzip.open(_src, "wt") as _fh:
    _fh.write("------ Begin Next Fly'm ------\n\n\n")
    _fh.write('"Number of Ions to Fly = 1"\n\n\n' + _hdr + "\n\n")
    for _i in range(_n):
        _fh.write("1,{:.6g},1060,2,".format(_tof[_i]) + ",".join(
            "{:.6g}".format(_cols[k][_i]) for k in
            ("x", "y", "z", "vx", "vy", "vz", "e", "de_dx", "de_dy",
             "de_dz")) + "\n")

_dst = os.path.join(_tmp, "synthetic_25Vgact.parquet")
_cond = {"ion": "bradykinin", "charge": 2, "guard_V": 25,
         "row_is": "collision"}
_wb = {"vx_axis": "drift/TW", "vy_axis": "lateral in-board",
       "vz_axis": "board-normal", "row_is": "collision",
       "export_frame_is_geometry_frame": True, "decimation": None}
traj.from_simion_text(_src, _dst,
                      condition=_cond, workbench=_wb)

_hl, _ref = traj.read_simion_text(_src)
_got, _doc = traj.read(_dst, meta=True)
# The archive narrows to float32, so the reference narrows the same way: the
# question is whether the file is what converting that source produces.
_narrow = {k: (v if v.dtype == np.int64
               else v.astype(np.float32).astype(np.float64))
           for k, v in _ref.items()}
check_true("converted file reproduces the source at its storage width",
           set(_got) == set(_ref) and all(
               _got[k].dtype == _narrow[k].dtype
               and np.array_equal(_got[k], _narrow[k]) for k in _ref))
check_true("velocities are archived in km/s, unit declared, storage float32",
           all(_doc["columns"][k]["unit"] == "km/s"
               and _doc["columns"][k]["dtype"] == "float32"
               for k in ("vx", "vy", "vz")))
# The load-bearing pair: narrow on disk, wide in memory. Reducing over float32
# accumulates in float32, which loses more than the storage ever did.
check_true("read hands back float64 whatever the file stores",
           all(a.dtype == np.float64 for k, a in _got.items() if k != "ion_n")
           and _got["ion_n"].dtype == np.int64)
# ...and the reason narrowing is defensible at all: every printed decimal of a
# six-significant-digit source survives the cast, checked rather than assumed.
_ok, _nbad, _margin = traj.decimal_preserved(
    np.concatenate([v for k, v in _ref.items() if k != "ion_n"]),
    traj.SIMION_SIGNIFICANT_DIGITS)
check_true("float32 keeps every printed decimal of a 6-digit source "
           "(worst {:.3f} of the half-grid, 1.0 loses a digit)".format(_margin),
           _ok and _nbad == 0 and _margin < 0.5)
check_true("condition and workbench blocks survive the round trip",
           _doc["condition"] == _cond and _doc["workbench"] == _wb)
check_true("provenance records the source sha256, size and header line",
           _doc["provenance"]["source_sha256"] == traj.sha256_file(_src)
           and _doc["provenance"]["source_bytes"] == os.path.getsize(_src)
           and _doc["provenance"]["source_header_line"] == _hdr)
check_true("provenance records the precision claim it was checked against",
           _doc["provenance"]["source_significant_digits"]
           == traj.SIMION_SIGNIFICANT_DIGITS)
check_true("verify() re-parses the source and confirms it at storage width",
           traj.verify(_dst, src=_src)["source_checked"])

# float64 storage stays available, declared per file, and still reads float64.
_wide = os.path.join(_tmp, "wide.parquet")
traj.write(_wide, _ref, dtype="float64", significant_digits=9)
_wdoc = traj.metadata(_wide)
check_true("float64 storage is still permitted and declared per file",
           _wdoc["columns"]["vx"]["dtype"] == "float64"
           and traj.read(_wide)["vx"].dtype == np.float64
           and _wdoc["provenance"]["encodings"]["vx"] == "PLAIN"
           and _doc["provenance"]["encodings"]["vx"] == "BYTE_STREAM_SPLIT")

# A tof_range read must equal the full read masked -- same rows, same values.
_lo, _hi = 300.0, 500.0
_win = traj.read(_dst, columns=("tof", "vx", "vy", "vz"),
                 tof_range=(_lo, _hi))
_m = (_narrow["tof"] >= _lo) & (_narrow["tof"] < _hi)
check_true("tof_range read == full read masked ({} rows)".format(
    int(_m.sum())),
    _win["tof"].shape == _narrow["tof"][_m].shape
    and all(np.array_equal(_win[k], _narrow[k][_m])
            for k in ("tof", "vx", "vy", "vz"))
    and _win["vx"].flags["C_CONTIGUOUS"])

# Declared extras: an out-of-superset column round-trips with its declaration.
_extra = dict(_ref, internal_u=g.normal(size=_n))
_dst2 = os.path.join(_tmp, "extras.parquet")
traj.write(_dst2, _extra, extras={"internal_u": {
    "unit": "J", "dtype": "float32", "description": "internal energy per ion",
    "source": "check_public synthetic"}})
_back, _doc2 = traj.read(_dst2, meta=True)
check_true("a declared extra column round-trips with its declaration",
           np.array_equal(_back["internal_u"],
                          _extra["internal_u"].astype(np.float32)
                          .astype(np.float64))
           and _doc2["columns"]["internal_u"]["unit"] == "J"
           and _doc2["columns"]["internal_u"]["dtype"] == "float32"
           and _doc2["columns"]["internal_u"]["source"]
           == "check_public synthetic")

# The three refusals that keep a bad archive from being written silently.
def _refuses(fn):
    try:
        fn()
    except (ValueError, KeyError):
        return True
    return False

check_true("write refuses a table missing the required core",
           _refuses(lambda: traj.write(os.path.join(_tmp, "x.parquet"),
                                       {"tof": _tof, "vx": _cols["vx"]})))
check_true("write refuses an undeclared out-of-superset column",
           _refuses(lambda: traj.write(os.path.join(_tmp, "x.parquet"),
                                       _extra)))
check_true("write refuses an int column handed in as float",
           _refuses(lambda: traj.write(
               os.path.join(_tmp, "x.parquet"),
               dict(_ref, ion_n=_ref["ion_n"].astype(np.float64)))))
# The gate that makes narrowing safe: claim more precision than float32 can
# hold and the write is refused, rather than quietly dropping a printed digit.
check_true("write refuses a narrowing that would drop a printed digit",
           _refuses(lambda: traj.write(os.path.join(_tmp, "x.parquet"),
                                       _ref, significant_digits=9)))
check_true("read refuses a Parquet file that is not a trajectory",
           _refuses(lambda: traj.read(_plain_parquet(_tmp))))
shutil.rmtree(_tmp, ignore_errors=True)


print()
print("--- the worked example: records, and the anti-rot guard " + "-" * 17)
# examples/ is tracked, so these run in every clone with no data fetched.
# What is checked here is that the shipped *records* are intact -- the
# notebook execution below is a separate, optional check.
_EX = os.path.join(pyrometer.EXAMPLE_DIR, "data")
_STEM = "bradykinin-1plus-35Vguard"
_gz = os.path.join(_EX, _STEM + ".txt.gz")
_nb_path = os.path.join(pyrometer.EXAMPLE_DIR, "trajectory-walkthrough.ipynb")

check_true("EXAMPLE_DIR resolves and holds the export and both sidecars",
           os.path.isfile(_gz)
           and os.path.isfile(os.path.join(_EX, _STEM + ".condition.json"))
           and os.path.isfile(os.path.join(_EX, _STEM + ".workbench.json")))

# The 5 MiB refusal in .githooks/pre-commit is the one mistake in this repo
# with no clean undo, since the history must not be rewritten. Check the
# margin here too, so a re-generated example fails in the checker rather than
# at the commit.
_gz_mib = os.path.getsize(_gz) / 1048576.0
check_true("the export is under the 5 MiB pre-commit ceiling "
           "({:.2f} MiB)".format(_gz_mib), _gz_mib < 5.0)

with open(os.path.join(_EX, _STEM + ".condition.json")) as _fh:
    _cond = json.load(_fh)
with open(os.path.join(_EX, _STEM + ".workbench.json")) as _fh:
    _wb = json.load(_fh)
check_true("the condition sidecar parses and carries the ion and the "
           "instrument",
           all(k in _cond for k in ("ion", "charge", "m_da", "natoms",
                                    "guard_V", "pressure_torr", "gas",
                                    "row_is", "is_sequence")))
check_true("the workbench sidecar parses and names the axes, the row and "
           "the segments",
           all(k in _wb for k in ("axes", "row_is", "decimation", "segments"))
           and set(_wb["axes"]) == {"vx", "vy", "vz"})
# The sidecars describe *this* export, so the header they imply must be the
# header it has -- a 14-column generated-sweep export.
_hl, _ = traj.read_simion_text(_gz)
check_true("the export is the 14-column layout the sidecars describe",
           len([h.strip(' "') for h in _hl.split(",")]) == 14
           and "Ion N" in _hl)

# The anti-rot guard. The notebook ships with outputs stripped, and this is a
# pure JSON check -- no nbformat, no git filter, no nbstripout. A notebook
# committed with execution artefacts in it fails here.
with open(_nb_path, encoding="utf-8") as _fh:
    _nb = json.load(_fh)
_code = [c for c in _nb["cells"] if c["cell_type"] == "code"]
_dirty = [i for i, c in enumerate(_code)
          if c.get("outputs") or c.get("execution_count") is not None]
check_true("the notebook is committed with outputs stripped "
           "({} code cells, {} markdown)".format(
               len(_code), len(_nb["cells"]) - len(_code)),
           not _dirty and len(_code) > 0)
if _dirty:
    print("     cells carrying execution artefacts: {}".format(_dirty))


# ---------------------------------------------------------------------------
# Checks that need the reference checkout under external/.
# ---------------------------------------------------------------------------
_HAVE_EXTERNAL = os.path.isdir(os.path.join(pyrometer.EXTERNAL, "GetIonSPA"))
if not _HAVE_EXTERNAL:
    SKIPPED.append("external/GetIonSPA not present -- heat-capacity and MC "
                   "checks skipped. Run `uv run tools/bootstrap.py` first.")
else:
    from pyrometer import data, mc

    print()
    print("--- heat capacity (external/GetIonSPA hcprofiles2.json) " + "-" * 17)
    hc = data.HeatCapacity(159)          # bradykinin heavy-atom-ish size
    check_true("dof = 3N - 6", hc.dof == 3 * 159 - 6)
    check("T <-> U round trip at 500 K", hc.TfromU(hc.UfromT(500.0)), 500.0,
          0.5, "K")
    check_true("sigma_u(T) monotone",
               bool(np.all(np.diff(hc.sig_g[1:]) > 0)))

    print()
    print("--- zero-field controls (the estimators, at known truth) " + "-" * 16)
    # The ambient-driven internal-energy MC at zero field must sit at T_GAS
    # after recoil correction, with canonical width (the task 03 control,
    # synthetic edition).
    g = rng.stream("check-public-mc")
    v_i = rng.thermal_v(20_000, T_GAS, MI, rng=g)
    u, *_ = mc.simulate(v_i, MI, hc, g, n_ens=2000, n_steps=4000)
    T_u, sig_ratio, _sigma_T = mc.steady_state_report(u, hc, M_DA)
    check("T_u zero-field control", T_u, T_GAS, 3.0, "K")
    check("sigma_u/sigma_B canonical at zero field", sig_ratio, 1.0, 0.05)

    print()
    print("--- self-consistent stepper: the zero-field control " + "-" * 21)
    # The control the headline dynamics variant was selected on: no drive,
    # ensemble initialised exactly at the bath temperature, and the internal
    # steady state must stay there with **no** recoil correction applied --
    # the correction the exogenous estimator needs is precisely what a
    # recoiling ion supplies for itself. Every rejected variant fails this by
    # 10-140 K, so a reduced, seeded ensemble is enough to catch a broken one.
    # Data-free: the drive is absent and the ion is its own driver.
    ctrl = sc.zero_field_control(M_DA, hc, rng.stream("check-public-sc"),
                                 n_ens=900, n_coll=2000)
    check("SC zero-field control (no recoil correction)", ctrl["T_int"],
          T_GAS, 2.0, "K")
    check("  sigma_u/sigma_B canonical", ctrl["sig_ratio"], 1.0, 0.03)
    check_true("  cap rate dominated the hazard (no clipping)",
               ctrl["clip_count"] == 0)
    # ...and the variant it certifies is the one every stored correction was
    # measured with, so a change to either invalidates the store.
    check_true("HEADLINE is the certified variant",
               sc.HEADLINE == {"rate": "pa", "bookkeeping": "conserving",
                               "va_reduced": True})

    print()
    print("--- time-resolved windowed estimator (reduced MC per window) "
          + "-" * 12)
    # A stationary hot recorded pool with the matched synthetic event
    # spacing, cut into three windows: every window must report at the one
    # resolved tier with the full record, and each window's T_u must agree
    # with one pooled run of the same reduced estimator -- stationarity is
    # the case where the windowed and pooled numbers are the same number.
    g = rng.stream("check-public-ts-window")
    v_rec, tof_rec = benchmark.record(
        benchmark.thermal_ambient(90_000, MI, 485.0, g), g)
    _span = float(tof_rec[-1] - tof_rec[0])
    rep = timeseries.window_report(v_rec, tof_rec, M_DA, hc,
                                   window_us=_span / 3.0 * (1.0 - 1e-9),
                                   drive_axis=0)
    _rows = rep["windows"]
    check_true("3 windows, none masked, one shared tier-2 stamp",
               rep["n_windows"] == 3 and rep["n_masked"] == 0
               and all(r["tier"] == 2 for r in _rows)
               and len({r["fallback_reason"] for r in _rows}) == 1)
    _need = {"t_center_us", "t0_us", "t1_us", "window_us", "n_events",
             "ambient_ess_frac", "u_mean", "sigma_u", "T_u", "T_u_tier2",
             "sig_ratio", "sigma_T", "T_amb_E", "bimodality_ambient",
             "tier", "leaves", "gates"}
    check_true("every record carries both channels and the tier stamp",
               all(_need <= set(r.keys()) for r in _rows))
    g2 = rng.stream("check-public-ts-pooled")
    v_amb_full, _d = physics.ambient_pool(v_rec, g2)
    u, *_ = mc.simulate(v_amb_full, MI, hc, g2, n_ens=2000, n_steps=4000)
    T_ref, _sr, _st = mc.steady_state_report(u, hc, M_DA)
    for _i, _r in enumerate(_rows):
        check("window {} T_u vs pooled steady state".format(_i),
              _r["T_u"], T_ref, 8.0, "K")

    # Zero-field windowed control: the trace edition of the T_u control above.
    g = rng.stream("check-public-ts-zero")
    v0_rec, tof0 = benchmark.record(
        rng.thermal_v(60_000, T_GAS, MI, rng=g), g)
    _span0 = float(tof0[-1] - tof0[0])
    rep0 = timeseries.window_report(v0_rec, tof0, M_DA, hc,
                                    window_us=_span0 / 3.0 * (1.0 - 1e-9),
                                    drive_axis=0)
    for _i, _r in enumerate(rep0["windows"]):
        check("zero-field window {} T_u".format(_i), _r["T_u"], T_GAS,
              4.0, "K")
        check("  sigma_u/sigma_B", _r["sig_ratio"], 1.0, 0.06)

    # Gate modes. The bimodality gate is a segment-level verdict, so the two
    # cases are two traces rather than two windows of one: a certified
    # (thermal) segment and an exposed (coherent) one, each with a thin third
    # window that min_events must mask on its own.
    g = rng.stream("check-public-ts-gatemode")
    _va, _ta = benchmark.record(
        benchmark.thermal_ambient(24_000, MI, 485.0, g), g)
    _va2, _ta2 = benchmark.record(
        benchmark.thermal_ambient(24_000, MI, 485.0, g), g)
    _vb, _tb = benchmark.record(
        benchmark.coherent_ambient(24_000, MI, 900.0, 1.0, g), g)
    _vb2, _tb2 = benchmark.record(
        benchmark.coherent_ambient(24_000, MI, 900.0, 1.0, g), g)
    _tc = 400.0 + np.linspace(0.0, 199.99, 200)

    def _trace(x1, t1, x2, t2, thin):
        return (np.concatenate([x1, x2, thin]),
                np.concatenate([t1, t2 + 200.0, _tc]))

    _v_ok, _t_ok = _trace(_va, _ta, _va2, _ta2, _va[:200])
    _w = float(_t_ok.max() - _t_ok.min()) / 3.0 * (1.0 - 1e-9)
    rep_ok = timeseries.window_report(_v_ok, _t_ok, M_DA, hc, window_us=_w,
                                      gate_mode="mask", drive_axis=0)
    _ro = rep_ok["windows"]
    check_true("certified segment: only min_events masks, and only its window",
               rep_ok["segment"]["passed"]
               and np.isfinite(_ro[0]["sig_ratio"])
               and np.isfinite(_ro[1]["sig_ratio"])
               and _ro[0]["gates"]["passed"] and _ro[1]["gates"]["passed"]
               and np.isnan(_ro[2]["T_u"])
               and _ro[2]["gates"]["failed"] == ["min_events"]
               and rep_ok["n_masked"] == 1
               and rep_ok["n_width_masked"] == 0)
    check_true("masked and reported records share one key set",
               set(_ro[2].keys()) == set(_ro[0].keys()))

    _v_ex, _t_ex = _trace(_vb, _tb, _vb2, _tb2, _vb[:200])
    rep_m = timeseries.window_report(_v_ex, _t_ex, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0)
    _rm = rep_m["windows"]
    check_true("exposed segment: bimodality masks every window's widths",
               not rep_m["segment"]["passed"]
               and np.isfinite(_rm[0]["T_u"])          # tier-2 mean stays
               and np.isnan(_rm[0]["sig_ratio"])       # width channel masked
               and np.isnan(_rm[0]["sigma_u"])
               and _rm[0]["gates"]["failed"] == ["bimodality"]
               and _rm[1]["gates"]["failed"] == ["bimodality"]
               and np.isnan(_rm[2]["T_u"])
               and _rm[2]["gates"]["failed"] == ["min_events"]
               and rep_m["n_masked"] == 1
               and rep_m["n_width_masked"] == 2)
    rep_f = timeseries.window_report(_v_ex, _t_ex, M_DA, hc, window_us=_w,
                                     gate_mode="flag", drive_axis=0)
    _rf = rep_f["windows"]
    check_true("flag mode: values reported with flags; min_events still masks",
               np.isfinite(_rf[0]["T_u"]) and np.isfinite(_rf[0]["sig_ratio"])
               and _rf[0]["gates"]["failed"] == ["bimodality"]
               and np.isnan(_rf[2]["T_u"]) and rep_f["n_masked"] == 1
               and rep_f["n_width_masked"] == 0)

    # One verdict for the whole trace, which is why the caller must segment:
    # a half-coherent pool is judged as a pool, not window by window.
    _v_mix, _t_mix = _trace(_va, _ta, _vb, _tb, _va[:200])
    rep_x = timeseries.window_report(_v_mix, _t_mix, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0)
    check_true("a pooled trace gets one segment verdict, not per-window ones",
               len({tuple(w["gates"]["failed"])
                    for w in rep_x["windows"][:2]}) == 1
               and rep_x["windows"][0]["gates"]["thresholds"][
                   "segment_bimodality"]
               == rep_x["segment"]["bimodality_ambient"])

    print()
    print("--- ordered-replay channel: the record, on a synthetic replay "
          + "-" * 11)
    # The external-dependent half of the pre-registered structural block
    # (lab record, tasks 58, 59): a real (reduced) replay on a synthetic
    # stationary recorded pool, checking the record's structure -- never its
    # null values, which are the lab-side gates' job.
    g = rng.stream("check-public-ordered-replay")
    v_rec, tof_rec = benchmark.record(
        benchmark.thermal_ambient(20_000, MI, 485.0, g), g)
    rep = timeseries.ordered_width_report(
        v_rec, tof_rec, M_DA, hc, 10.0, label="check-ordered", n_ens=48,
        n_phase_bins=10, burn_cycles=3.0, burn_min_us=30.0,
        record_every_us=0.5, drive_axis=0)
    check_true("the record carries no temperature-vocabulary key",
               not any(timeseries._is_temperature_key(k) for k in rep)
               and "tier" not in rep and rep["channel"] == "ordered")
    check_true("settings carries T_gas and the rng labels, nothing hotter",
               rep["settings"]["T_gas"] == T_GAS
               and "ordered" in rep["settings"]["rng_labels"])
    try:
        rep["T_u"]
        check_true("rec['T_u'] raises with the weighting explanation", False)
    except KeyError as e:
        check_true("rec['T_u'] raises with the weighting explanation",
                   "re-weighting" in str(e) and "rate-weighted" in str(e))
    check_true("sig_ratio_pooled_naive is present (the quarantined "
               "diagnostic)", np.isfinite(rep["sig_ratio_pooled_naive"]))
    check_true("whole cycles only: the pool window is n_cycles * period",
               abs((rep["pool_window_us"][1] - rep["pool_window_us"][0])
                   - rep["n_cycles"] * rep["period_us"]) < 1e-6
               and rep["n_cycles"] >= 2 and rep["n_events_pooled"] > 0)
    check_true("the decomposition is coherent (folded^2 = within^2 + "
               "between^2, referenced widths finite)",
               abs(rep["sig_ratio_folded"] ** 2
                   - (rep["sig_ratio_within"] ** 2
                      + rep["sig_ratio_between"] ** 2)) < 1e-9
               and rep["sigma_B_ref"] > 0.0 and rep["u_mean_replay"] > 0.0)
    check("  sig_ratio_within is width-shaped on a stationary replay",
          rep["sig_ratio_within"], 1.0, 0.35)
    check_true("phase profile arrays are consistent",
               len(rep["phase_us"]) == len(rep["phase_u"])
               == len(rep["phase_weight"]) == rep["n_phase_bins"]
               and abs(sum(rep["phase_weight"]) - 1.0) < 1e-9)
    check_true("segment verdict attached as context (it decides nothing)",
               rep["segment"]["passed"] in (True, False)
               and "bimodality_ambient" in rep["segment"])
    try:
        timeseries.ordered_width_report(
            v_rec, tof_rec, M_DA, hc, 10.0, label="check-ordered-raise",
            n_ens=8, min_cycles=1000, drive_axis=0)
        check_true("fewer than min_cycles whole cycles raises", False)
    except ValueError as e:
        check_true("fewer than min_cycles whole cycles raises",
                   "whole cycles" in str(e))
    # Phase-origin invariance: the fold may not depend on the absolute clock
    # zero, so a globally shifted copy of the same events (same label, same
    # draws) must decompose identically.
    rep_sh = timeseries.ordered_width_report(
        v_rec, tof_rec + 137.03, M_DA, hc, 10.0, label="check-ordered",
        n_ens=48, n_phase_bins=10, burn_cycles=3.0, burn_min_us=30.0,
        record_every_us=0.5, drive_axis=0)
    check_true("phase-origin invariance of the decomposition",
               abs(rep_sh["sig_ratio_folded"] - rep["sig_ratio_folded"])
               < 1e-12
               and abs(rep_sh["sig_ratio_between"]
                       - rep["sig_ratio_between"]) < 1e-12
               and abs(rep_sh["u_mean_replay"] - rep["u_mean_replay"]) == 0.0)

    # ordered_trace: same refusal, unfolded trace in J/ion.
    trc = timeseries.ordered_trace(v_rec[:3000], tof_rec[:3000], M_DA, hc,
                                   label="check-ordered-trace", n_ens=16,
                                   record_every_us=0.5)
    check_true("ordered_trace record refuses temperature keys",
               trc["channel"] == "ordered"
               and not any(timeseries._is_temperature_key(k) for k in trc))
    try:
        trc["T_u"]
        check_true("  ...with the explanation", False)
    except KeyError as e:
        check_true("  ...with the explanation", "re-weighting" in str(e))
    check_true("ordered_trace arrays are aligned and chronological",
               len(trc["t_us"]) == len(trc["u_mean"]) == len(trc["u_sd_ens"])
               and bool(np.all(np.diff(trc["t_us"]) > 0))
               and bool(np.all(trc["u_mean"] > 0.0)))

# ---------------------------------------------------------------------------
# The worked example, executed. Needs the dev group (nbclient/ipykernel, which
# are deliberately not runtime dependencies) *and* external/, since sections
# 7-8 of the notebook run the MC. Mirrors the _HAVE_EXTERNAL gate above, so a
# bare clone still passes.
# ---------------------------------------------------------------------------
try:
    import nbclient
    import nbformat
    _HAVE_NB = True
except ImportError:
    _HAVE_NB = False

if not (_HAVE_NB and _HAVE_EXTERNAL):
    SKIPPED.append(
        "notebook not executed -- needs {}. Run `uv sync --group dev`{}."
        .format(" and ".join(
            ([] if _HAVE_NB else ["the dev group (nbclient/ipykernel)"])
            + ([] if _HAVE_EXTERNAL else ["external/GetIonSPA"])),
            "" if _HAVE_EXTERNAL else " and `uv run tools/bootstrap.py`"))
else:
    print()
    print("--- the worked example, executed end to end " + "-" * 29)
    _nb_doc = nbformat.read(_nb_path, as_version=4)
    _client = nbclient.NotebookClient(
        _nb_doc, timeout=1800, kernel_name="python3",
        resources={"metadata": {"path": pyrometer.ROOT}})
    try:
        _client.execute()
        _nb_err = None
    except Exception as _exc:                                  # noqa: BLE001
        _nb_err = "{}: {}".format(type(_exc).__name__, _exc)
    check_true("every cell runs", _nb_err is None)
    if _nb_err:
        print("     " + _nb_err.replace("\n", "\n     ")[:1500])
    else:
        # Not just "it ran": the temperature cells must produce finite
        # numbers. A notebook that silently took the HAVE_EXTERNAL skip
        # branch would otherwise pass this check having computed nothing.
        _text = "".join(
            o.get("text", "") for c in _nb_doc.cells
            if c.cell_type == "code" for o in c.get("outputs", [])
            if o.output_type == "stream")
        _want = ("T_lsq", "T_amb_E", "T_u", "Z_K", "verdict: coherent",
                 "of pure recording artefact")
        _miss = [w for w in _want if w not in _text]
        check_true("the estimator ladder actually ran and reported",
                   not _miss)
        if _miss:
            print("     missing from the output: {}".format(_miss))
        _nums = re.findall(r"T_u\s+(\d+\.\d+) K", _text)
        check_true("every temperature cell produced a finite number "
                   "({} T_u readings)".format(len(_nums)),
                   bool(_nums) and all(np.isfinite(float(x)) for x in _nums))
        check_true("the notebook does not report the licence it lacks",
                   "licensed as a width claim: False" in _text)

print()
if SKIPPED:
    for s_ in SKIPPED:
        print("SKIPPED:", s_)
if FAIL:
    print("FAILED:", ", ".join(FAIL))
    sys.exit(1)
print("all checks passed" + (" ({} check group(s) skipped -- see above)"
                             .format(len(SKIPPED)) if SKIPPED else ""))

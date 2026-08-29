"""Self-check for a fresh clone: no lab data, no hand-supplied files needed.

Every check below is a physics identity or an exact closed form evaluated on
*synthetic, seeded* distributions -- nothing here depends on the private lab
repo (pyrometer-lab) or on a trajectory file. Checks that need the read-only
reference checkouts under external/ (the heat capacity, the published
least-squares pipeline, the internal-energy MC) run only if external/ is
present and are reported as skipped otherwise; `uv run tools/bootstrap.py`
fetches the checkouts.

This is the public counterpart of the lab repo's tools/check_core.py, which
additionally pins the shared core against numbers published in the archived
lab record and needs the lab data to run.

Run:  uv run tools/check_public.py
"""

import os
import sys

import numpy as np

import pyrometer
from pyrometer import KB, DA, MG, MG_DA, T_GAS, metric, physics, rng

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

# The per-window gates, on pools with known character. The synthetic
# generators drive axis 0 (benchmark.coherent_ambient), hence drive_axis=0.
g = rng.stream("check-public-ts-gates")
v_th, _ = benchmark.record(benchmark.thermal_ambient(90_000, MI, 485.0, g), g)
check_true("gate-check pool is licence-scale", v_th.shape[0] >= 35_000)
_gates, _v_amb, _diag = timeseries.window_gates(v_th[:35_000], g, drive_axis=0)
check_true("a thermal window passes both gates",
           _gates["passed"] and _v_amb is not None)
# The bimodality threshold is n-aware: it clamps to the licence's own value
# at licence-scale pools and widens to the statistic's measured 1/sqrt(n)
# null envelope at window-scale counts (see timeseries.BIMODALITY_NOISE_COEF).
check_true("gate threshold clamps to the licence value at licence scale",
           _gates["thresholds"]["bimodality_max_effective"]
           == timeseries.GATE_BIMODALITY_MAX)
_g5, _, _ = timeseries.window_gates(v_th[:5000], g, drive_axis=0)
check("gate threshold widens to the null envelope at 5k events",
      _g5["thresholds"]["bimodality_max_effective"],
      1.0 + timeseries.BIMODALITY_NOISE_COEF / np.sqrt(5000.0), 1e-12)
v_co, _ = benchmark.record(
    benchmark.coherent_ambient(40_000, MI, 900.0, 1.0, g), g)
_gates_co, _, _ = timeseries.window_gates(v_co, g, drive_axis=0)
check_true("a fully coherent window fails the bimodality gate",
           "bimodality" in _gates_co["failed"])
_gates_thin, _v_thin, _ = timeseries.window_gates(v_th[:100], g, drive_axis=0)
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
print("--- metric null on a synthetic Boltzmann pool " + "-" * 28)
g = rng.stream("check-public-null")
v_null = metric.maxwellian_pool(100_000, 500.0, MI, g)
rec = metric.assess(v_null, M_DA, g)
check_true("classify(Boltzmann null) == 'boltzmann' (|Z_K| = {:.2f})".format(
    rec["Z_K"]), metric.classify(rec) == "boltzmann")

# ---------------------------------------------------------------------------
# Checks that need the reference checkouts under external/.
# ---------------------------------------------------------------------------
_HAVE_EXTERNAL = (os.path.isdir(os.path.join(pyrometer.EXTERNAL, "GetIonSPA"))
                  and os.path.isdir(os.path.join(pyrometer.EXTERNAL,
                                                 "translational-temperature")))
if not _HAVE_EXTERNAL:
    SKIPPED.append("external/ not present -- heat-capacity, lsq-baseline and "
                   "MC checks skipped. Run `uv run tools/bootstrap.py` first.")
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
    # The least-squares baseline on a synthetic thermal ion at T_GAS must read
    # T_GAS: the one condition where the current method is exactly right.
    g = rng.stream("check-public-lsq")
    v_i = rng.thermal_v(60_000, T_GAS, MI, rng=g)
    T_lsq, _misfit, _ = physics.lsq_baseline(v_i, M_DA,
                                             seed=pyrometer.MASTER_SEED)
    check("T_lsq zero-field control", T_lsq, T_GAS, 2.0, "K")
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

    # Gate modes, on a composite trace: window 0 thermal (passes), window 1
    # fully coherent (fails bimodality), window 2 thin (fails min_events).
    g = rng.stream("check-public-ts-gatemode")
    _va, _ta = benchmark.record(
        benchmark.thermal_ambient(24_000, MI, 485.0, g), g)
    _vb, _tb = benchmark.record(
        benchmark.coherent_ambient(24_000, MI, 900.0, 1.0, g), g)
    _vc = _va[:200]
    _tc = 400.0 + np.linspace(0.0, 199.99, 200)
    _v_all = np.concatenate([_va, _vb, _vc])
    _t_all = np.concatenate([_ta, _tb + 200.0, _tc])
    _w = float(_t_all.max() - _t_all.min()) / 3.0 * (1.0 - 1e-9)
    rep_m = timeseries.window_report(_v_all, _t_all, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0)
    _rm = rep_m["windows"]
    check_true("mask mode: min_events masks the window, bimodality the widths",
               np.isfinite(_rm[0]["T_u"]) and _rm[0]["gates"]["passed"]
               and np.isfinite(_rm[1]["T_u"])          # tier-2 mean stays
               and np.isnan(_rm[1]["sig_ratio"])       # width channel masked
               and np.isnan(_rm[1]["sigma_u"])
               and _rm[1]["gates"]["failed"] == ["bimodality"]
               and np.isnan(_rm[2]["T_u"])
               and _rm[2]["gates"]["failed"] == ["min_events"]
               and rep_m["n_masked"] == 1
               and rep_m["n_width_masked"] == 1)
    check_true("masked and reported records share one key set",
               set(_rm[2].keys()) == set(_rm[0].keys()))
    rep_f = timeseries.window_report(_v_all, _t_all, M_DA, hc, window_us=_w,
                                     gate_mode="flag", drive_axis=0)
    _rf = rep_f["windows"]
    check_true("flag mode: values reported with flags; min_events still masks",
               np.isfinite(_rf[1]["T_u"]) and np.isfinite(_rf[1]["sig_ratio"])
               and _rf[1]["gates"]["failed"] == ["bimodality"]
               and np.isnan(_rf[2]["T_u"]) and rep_f["n_masked"] == 1
               and rep_f["n_width_masked"] == 0)

print()
if SKIPPED:
    for s_ in SKIPPED:
        print("SKIPPED:", s_)
if FAIL:
    print("FAILED:", ", ".join(FAIL))
    sys.exit(1)
print("all checks passed" + (" (external-dependent checks skipped)"
                             if SKIPPED else ""))

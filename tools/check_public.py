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
if SKIPPED:
    for s_ in SKIPPED:
        print("SKIPPED:", s_)
if FAIL:
    print("FAILED:", ", ".join(FAIL))
    sys.exit(1)
print("all checks passed" + (" (external-dependent checks skipped)"
                             if SKIPPED else ""))

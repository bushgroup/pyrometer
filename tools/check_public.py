"""Self-check for a fresh clone: no lab data, no hand-supplied files needed.

Every check below is a physics identity or an exact closed form evaluated on
*synthetic, seeded* distributions -- nothing here depends on the private lab
repo (pyrometer-lab) or on a trajectory file. Checks that need the read-only
reference checkout under external/ (the heat capacity and the internal-energy
MC, both of which read GetIonSPA's heat-capacity profiles) run only if
external/ is present and are reported as skipped otherwise;
`uv run tools/bootstrap.py` fetches it. The relative-speed fit's control is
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
import sqlite3
import sys
import tempfile
import warnings

import numpy as np

import pyrometer
from pyrometer import KB, DA, MG, MG_DA, T_GAS, metric, physics, rng, traj, uimf


# The package and this file use the current names only: an alias reached
# anywhere but in the alias check below is an error, not a warning.
warnings.filterwarnings("error", message=r".* is deprecated: use '",
                        category=DeprecationWarning)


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
check("T_cm at equilibrium", physics.T_mean_energy(s, mu=MU), T_GAS, 1.0, "K")

print()
print("--- recording-rule inversion (the pipe-weighting bias) " + "-" * 18)
# A *recorded* (rate-sampled) pool from a hot Maxwellian ion: time_weighted_T_ion
# must undo the recording rule and recover the true translational temperature.
T_TR = 2000.0
g = rng.stream("check-public-pipe")
v_rec = metric.maxwellian_pool(120_000, T_TR, MI, g)
check("time_weighted_T_ion undoes rate sampling", metric.time_weighted_T_ion(v_rec, MI),
      T_TR, 12.0, "K")
check_true("time_weights ESS > 0.9 on the recorded pool",
           physics.effective_sample_size(physics.time_weights(v_rec))
           / v_rec.shape[0] > 0.9)
# Pipe-vs-time-average mean-energy split on a *time-weighted* hot pool must match the
# exact closed form pipe_bias_dT (lab record, task 13).
v_i = rng.thermal_v(n, T_TR, MI, rng=g)
v_g = rng.gas_draw((n, 3), rng=g)
s = np.linalg.norm(v_i - v_g, axis=1)
w_pipe = physics.record_rate(v_i)
dT_meas = (physics.T_mean_energy(s, w=w_pipe, mu=MU)
           - physics.T_mean_energy(s, mu=MU))
check("pipe bias == closed form", dT_meas, physics.pipe_bias_dT(T_TR, M_DA),
      0.8, "K")
# T_cm <-> T_tr inversion is exact.
T_cm = (MG_DA * T_TR + M_DA * T_GAS) / (M_DA + MG_DA)
check("T_translational_from_cm inverts T_cm(T_tr)",
      physics.T_translational_from_cm(T_cm, M_DA), T_TR, 1e-9, "K")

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
check_true("REPORTED names T_u, T_cm and T_rs",
           (physics.REPORTED["primary"], physics.REPORTED["comparability"],
            physics.REPORTED["continuity"]) == ("T_u", "T_cm", "T_rs"))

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

# The store: every entry must be a provenance-stamped reduction of the
# excess with its diagnostics, and its two uncertainties must be smaller than
# the correction. Until task 231 every entry carried a licence verdict and an
# unlicensed one its onset-zone reason; since task 230 the verdict is history,
# `legacy_licensed` (14 False: ten stock zone entries, hold 43-46 V). Until
# task 231 those 14 were every False; since then 6+ ubiquitin's eight hold
# entries, never licensed entries, read False too.
from pyrometer import mc, sc   # noqa: E402
check_true("every stored correction is stamped, with a shape class and its "
           "retired verdict as history; 14 2+ bradykinin and the 8 6+ ubiquitin "
           "were unlicensed",
           bool(sc.CORRECTIONS) and all(
               c.source and c.diagnostics.get("shape_class")
               in ("boltzmann", "coherent", "mixture")
               and isinstance(c.diagnostics.get("legacy_licensed"), bool)
               for c in sc.CORRECTIONS.values())
           and sorted(k for k, c in sc.CORRECTIONS.items()
                      if not c.diagnostics["legacy_licensed"] and c.ion == "BK")
           == sorted(sc.LEGACY_UNLICENSED) and len(sc.LEGACY_UNLICENSED) == 14
           and sorted(k for k, c in sc.CORRECTIONS.items()
                      if not c.diagnostics["legacy_licensed"] and c.ion == "UBQ")
           == sorted(sc.measured_cases("hold", ion="UBQ"))
           and len(sc.measured_cases("hold", ion="UBQ")) == 8)
# The retired licence's names (lab record, tasks 230 and 231): asking for one
# raises LicenceRetiredError naming its replacement -- not an AttributeError,
# so getattr with a default and hasattr cannot swallow it.


def _retired_error(fn):
    try:
        fn()
    except sc.LicenceRetiredError:
        return True
    except Exception:
        return False
    return False


_c35 = sc.CORRECTIONS["BK-sweep-35V"]
check_true("a retired licence name raises LicenceRetiredError, on the module, "
           "an entry and its constructor",
           _retired_error(lambda: _c35.licensed)
           and _retired_error(lambda: _c35.licence)
           and _retired_error(lambda: getattr(_c35, "licensed", None))
           and _retired_error(lambda: hasattr(_c35, "licensed"))
           and _retired_error(lambda: sc.license_condition)
           and _retired_error(lambda: sc.Q_HET_LICENCE_MAX)
           and _retired_error(lambda: sc.ONSET_ZONE_REALIZATION_DEPENDENT)
           and _retired_error(lambda: sc.bimodality_ceiling)
           and _retired_error(lambda: sc.Correction("x", 0.03, 0.001, 0.001,
                                                    licensed=True))
           and not hasattr(sc, "not_a_name_at_all"))
# The onset zone (lab record, tasks 124 and 130): since task 230 a stored f
# there is applied like any other (measured means applied) -- tier 3, its
# replication numbers kept as data (`BIMODALITY_REPLICATIONS`, task 231) --
# and a volt with no stored f is tier 2 because nothing was measured. Until
# task 231 the stored ten read tier 2.
_zone = sorted(k for k in sc.BIMODALITY_REPLICATIONS if sc.geometry_of(k) == "stock")
check_true("the onset zone: a stored f reaches tier 3, an unmeasured volt is "
           "tier 2 for want of one",
           bool(_zone) and all(
               mc.resolve_tier([k])["level"] == (3 if k in sc.CORRECTIONS else 2)
               and mc.resolve_tier([k])["per_case"][k]["reason"]
               == ("measured" if k in sc.CORRECTIONS else "no measured correction")
               for k in _zone)
           and all(sc.CORRECTIONS[k].diagnostics["replication"]
                   == sc.BIMODALITY_REPLICATIONS[k]
                   and sc.CORRECTIONS[k].diagnostics["replication"]["n"] >= 4
                   for k in _zone if k in sc.CORRECTIONS)
           and set(sc.measured_cases()) == set(sc.CORRECTIONS) - set(
               k for k in sc.CORRECTIONS if sc.geometry_of(k) != "stock")
           and len(_zone) == 14
           and sum(k in sc.CORRECTIONS for k in _zone) == 10)
# The one warning left of the retired verdict (lab record, task 230): shape
# class mixture or Q_het at the longest dwell window above threshold. No
# stored entry raises it; each trigger alone does; it never refuses.
_wq = sc.Q_HET_WARN_MAX
check_true("diagnostics_warning: no store entry warns; each trigger alone fires",
           all(c.diagnostics_warning is None for c in sc.CORRECTIONS.values())
           and sc.diagnostics_warning("mixture", 0.0) is not None
           and sc.diagnostics_warning("coherent", 1.01 * _wq) is not None
           and sc.diagnostics_warning("coherent", _wq) is None
           and sc.diagnostics_warning("boltzmann", float("nan")) is None
           and sc.diagnostics_warning("coherent", None) is None)
check_true("every stored correction reduces the excess",
           all(T_GAS < c.apply(600.0) < 600.0 for c in sc.CORRECTIONS.values()))
check_true("stored uncertainties are smaller than the corrections",
           all(0.0 < c.sig_total < c.f for c in sc.CORRECTIONS.values()))
# The chronological-width store (lab record, task 125): every accepted entry sits
# above the canonical band by two uncertainties while the resampled width and
# the shuffled control on the same pools sit inside 1 +/- 0.03; every entry
# that is not accepted carries a floor above the band; the arm the retired
# licence passed ("licensed arm", the stored role) is among the accepted.
_ow = {k: e for k, e in sc.CHRONOLOGICAL_WIDTHS.items() if sc.geometry_of(k) == "stock"}
check_true("chronological widths: 27 stock entries, 20 accepted, the licensed arm among them",
           len(_ow) == 27 and sum(e["accepted"] for e in _ow.values()) == 20
           and all(_ow[k]["accepted"] and _ow[k]["role"] == "licensed arm"
                   for k in ("BK-sweep-05V", "BK-sweep-15V", "BK-sweep-25V",
                             "BK-sweep-35V"))
           and all(k in sc.measured_cases() for k, e in _ow.items()
                   if e["role"] == "licensed arm"))
check_true("every accepted chronological width exceeds the band by 2 sigma; resampled "
           "and shuffled inside 1 +/- 0.03",
           all(e["width"] - 2.0 * e["unc"] > 1.015
               and abs(e["resampled"] - 1.0) <= 0.03 and abs(e["shuffled"] - 1.0) <= 0.03
               for e in _ow.values() if e["accepted"]))
check_true("every unaccepted chronological width carries a floor above the band or "
           "a verdict saying why",
           all(("floor" in e and e["floor"] > 1.015) or "indeterminate" in e["verdict"]
               for e in _ow.values() if not e["accepted"]))
check_true("chronological_width resolves a case and defaults for an unmeasured one",
           sc.chronological_width("BK-sweep-15V")["width"] == _ow["BK-sweep-15V"]["width"]
           and sc.chronological_width("not-a-case") is None)
# Geometry (lab record, task 171): the store's hold-region entries carry the
# geometry in the case name, a bare name keeps meaning the stock entry, a set
# never spans two geometries, and the hold region's chronological widths are its own.
from pyrometer import data as _data_g   # noqa: E402
_hold = sorted(k for k in sc.CORRECTIONS if sc.geometry_of(k) == "hold")
# measured_cases: 18 and 38 until task 231, the licensed subset; every
# stored f since (lab record, task 230). The hold region held 42 entries
# until task 231 added 6+ ubiquitin's eight; since then it holds 50, and
# measured_cases' default ion keeps the 2+ bradykinin sets at 28 and 42.
check_true("store by geometry: 28 stock and 50 hold entries (42 2+ bradykinin), "
           "all reachable",
           len(sc.CORRECTIONS) - len(_hold) == 28 and len(_hold) == 50
           and sc.measured_cases() == sc.measured_cases("stock")
           and len(sc.measured_cases("stock")) == 28
           and len(sc.measured_cases("hold")) == 42
           and all(k.startswith("hold-") and sc.CORRECTIONS[k].geometry == "hold"
                   for k in _hold)
           and not any(k.startswith("hold-") for k in sc.measured_cases("stock")))
# Ion (lab record, task 231): the case name carries the ion after the
# geometry prefix; measured_cases filters on it, default the 2+ bradykinin
# axis, None for every ion; an unknown ion or name is refused.
_ubq = tuple("hold-UBQ-sweep-{:02d}V".format(g) for g in range(5, 45, 5))


def _refuses(fn, *a, **kw):
    try:
        fn(*a, **kw)
    except ValueError:
        return True
    return False


check_true("ion filter: BK by default, UBQ the eight hold guards, None every ion",
           set(sc.ION_CODES) == {"BK", "UBQ"}
           and {sc.ion_of(k) for k in sc.CORRECTIONS} == {"BK", "UBQ"}
           and sc.ion_of("hold-UBQ-sweep-25V") == "UBQ" and sc.ion_of("BK-sweep-35V") == "BK"
           and sc.CORRECTIONS["hold-UBQ-sweep-25V"].ion == "UBQ"
           and sc.measured_cases("hold") == sc.measured_cases("hold", ion="BK")
           and sc.measured_cases("hold", ion="UBQ") == _ubq
           and sc.measured_cases("stock", ion="UBQ") == ()
           and set(sc.measured_cases("hold", ion=None))
           == set(sc.measured_cases("hold")) | set(_ubq)
           and len(sc.measured_cases("hold", ion=None)) == 50
           and sc.measured_cases("stock", ion=None) == sc.measured_cases("stock")
           and _refuses(sc.measured_cases, "hold", ion="ubiquitin")
           and _refuses(sc.ion_of, "GRGDS-sweep-10V"))
# 6+ ubiquitin on the hold region (lab record, task 206; registered by task
# 231): eight entries, each naming its registered dataset, sig_stat at or
# above task 206's floor, the model-class term recorded, never a licensed
# entry, and each reaching tier 3 with no warning. Bounds and the 25 V value
# from that record on the published N2 pseudo-atom fit (lab record, task 241):
# f 0.0166 to 0.0299; the term -0.0013 to +0.0023, of either sign (+0.0006 to
# +0.0019 on the April 2025 fit); five entries at the floor, 15, 20 and 30-40 V.
_u = [sc.CORRECTIONS[k] for k in _ubq]
_uf = 0.00123 / np.sqrt(3.0)
_ru = mc.resolve_tier(list(_ubq))
check_true("6+ ubiquitin hold entries: eight, tier 3, floored sig_stat, "
           "tone_minus_ou recorded",
           all(k in sc.CORRECTIONS for k in _ubq)
           and all(c.dataset == _data_g.hold_key("UBQ", g)
                   and _data_g.dataset(c.dataset).geometry == "hold"
                   and sc.correction(c.dataset) is c
                   for c, g in zip(_u, range(5, 45, 5)))
           and all(c.sig_stat >= _uf - 1e-15 for c in _u)
           and sum(abs(c.sig_stat - _uf) < 1e-15 for c in _u) == 5
           and all(-0.0014 < c.diagnostics["tone_minus_ou"] < 0.0024 for c in _u)
           and all(c.diagnostics["legacy_licensed"] is False
                   and c.diagnostics["shape_class"] == "coherent"
                   and 2.4 < c.diagnostics["bimodality_time_weighted"] < 3.1
                   and c.diagnostics_warning is None for c in _u)
           and 0.0165 < min(c.f for c in _u) and max(c.f for c in _u) < 0.0300
           and abs(sc.CORRECTIONS["hold-UBQ-sweep-25V"].f - 0.025401393824559512) < 1e-15
           and _ru["level"] == 3 and _ru["diagnostics_warnings"] == {}
           and all(r["reason"] == "measured" for r in _ru["per_case"].values())
           and "task 206" in _u[0].source and "35 V" in _u[6].note)
check_true("every hold entry names a registered hold dataset, found by any realization",
           all(_data_g.dataset(sc.CORRECTIONS[k].dataset).geometry == "hold"
               for k in _hold)
           and sc.correction("BK-hold 35Vgact r1") is sc.CORRECTIONS["hold-BK-sweep-35V"]
           and sc.correction("BK-hold 35Vgact r0") is sc.CORRECTIONS["hold-BK-sweep-35V"])
_mixed_refused = False
try:
    mc.resolve_tier(["BK-sweep-35V", "hold-BK-sweep-35V"])
except ValueError:
    _mixed_refused = True
check_true("resolve_tier refuses a set that spans the stock arrays and the hold region",
           _mixed_refused
           and mc.resolve_tier(["hold-BK-sweep-20V", "hold-BK-sweep-35V"])["level"] == 3)
# 39 V (lab record, task 177): its CLOCK plateau read 1.23, four replicated
# flights every S 1.000; the entry carries the replication and its own
# plateau's value (`HOLD_REPLICATED` until task 231).
_r39 = mc.resolve_tier(["hold-BK-sweep-35V", "hold-BK-sweep-39V"])
_e39 = sc.CORRECTIONS.get("hold-BK-sweep-39V")
check_true("hold 39 V: stored with its replication and its plateau's 1.23, "
           "the set at tier 3",
           _e39 is not None and _e39.diagnostics["legacy_licensed"]
           and _e39.diagnostics["replication"]
           == sc.BIMODALITY_REPLICATIONS["hold-BK-sweep-39V"]
           and _e39.diagnostics["replication"]["legacy_verdict"] == "licensed"
           and _e39.diagnostics["replication"]["f_w_3200us"] <= 1 / 9
           and abs(_e39.diagnostics["bimodality_time_weighted"] - 1.2325) < 1e-4
           and _r39["level"] == 3)
# The onset zone's f at 43-46 V (lab record, task 190): stored, the mean of
# two realizations, flagged unlicensed by the retired verdict; since task 230
# a set holding one is at tier 3 (tier 2 until task 231).
_zone = ["hold-BK-sweep-{}V".format(v) for v in (43, 44, 45, 46)]
_rz = mc.resolve_tier(["hold-BK-sweep-35V", "hold-BK-sweep-44V"])
check_true("hold zone 43-46 V: f stored with both realizations; the set at tier 3",
           all(k in sc.CORRECTIONS
               and sc.CORRECTIONS[k].diagnostics["legacy_licensed"] is False
               and set(sc.CORRECTIONS[k].diagnostics["realizations"]) == {"r0", "r1"}
               for k in _zone)
           and sc.correction("BK-hold 44Vgact r1") is sc.CORRECTIONS["hold-BK-sweep-44V"]
           and _rz["level"] == 3)
# Chronological widths on the hold region (lab record, tasks 176 and 190): 31 cases,
# all accepted, with the same band and control bounds as the stock entries;
# each one with a stock counterpart agrees with it (|z| < 2.6), and the 2+
# bradykinin kinetics ladder (20-46 V) rises monotonically.
_owh = {k: e for k, e in sc.CHRONOLOGICAL_WIDTHS.items() if sc.geometry_of(k) == "hold"}
_ladder = [_owh["hold-BK-sweep-{:02d}V".format(v)]["width"] for v in [20] + list(range(23, 47))]
check_true("hold chronological widths: 31 accepted, each agreeing with any stock entry; the ladder rises",
           len(_owh) == 31
           and all(e["accepted"]
                   and e["width"] - 2.0 * e["unc"] > 1.015
                   and abs(e["resampled"] - 1.0) <= 0.03 and abs(e["shuffled"] - 1.0) <= 0.03
                   and (k[len("hold-"):] not in _ow
                        or abs(e["width"] - _ow[k[len("hold-"):]]["width"])
                        < 2.6 * np.hypot(e["unc"], _ow[k[len("hold-"):]]["unc"]))
                   for k, e in _owh.items())
           and sum(k[len("hold-"):] in _ow for k in _owh) == 12
           and all(b > a for a, b in zip(_ladder, _ladder[1:])))
check_true("a hold name reads the hold width; one outside those has none, and says why",
           sc.chronological_width("hold-BK-sweep-35V") is sc.CHRONOLOGICAL_WIDTHS["hold-BK-sweep-35V"]
           and sc.chronological_width("hold-BK-sweep-35V")["width"]
           != sc.chronological_width("BK-sweep-35V")["width"]
           and set(sc.chronological_width("hold-BK-sweep-45V")["realizations"]) == {"r0", "r1"}
           and sc.chronological_width("hold-BK-sweep-50V") is None
           and "hold" in sc.CHRONOLOGICAL_WIDTH_NOT_MEASURED)
# The bar's two parts (lab record, task 196): every hold entry carries the width's move under
# the internal coupling alone and under translation alone; neither exceeds the combined bar by
# more than rounding, the coupling's low edge is the larger for 2+ bradykinin, and no stock
# entry carries a split.
_sp = {k: e.get("split") for k, e in _owh.items()}
check_true("hold chronological widths: the bar split into a coupling part and a translation part",
           set(sc.CHRONOLOGICAL_WIDTH_SPLIT) == set(_owh) and all(_sp.values())
           and sc.CHRONOLOGICAL_WIDTH_SPLIT_SCALES == {"coupling": (0.7, 1.1), "translation": (0.7, 1.15)}
           and all(s["coupling"][0] < 0.0 < s["coupling"][1]
                   and -s["coupling"][0] < _owh[k]["unc"] + 5e-4
                   and (s["translation"][0] is None or -_owh[k]["unc"] - 5e-4 < s["translation"][0] < 0.0)
                   for k, s in _sp.items())
           and all(-s["coupling"][0] > 0.7 * _owh[k]["unc"] and s["translation"][0] > 0.5 * s["coupling"][0]
                   for k, s in _sp.items() if k.startswith("hold-BK"))
           and _sp["hold-UBQ-sweep-40V"]["translation"][0] < _sp["hold-UBQ-sweep-40V"]["coupling"][0]
           and sum(s["translation"][1] is None for s in _sp.values()) == 1
           and not any("split" in e for e in _ow.values()))
# The bracket on the internal coupling (lab record, task 239): every hold entry carries the
# width's move at x0.7 (the split's own lower move) and at full translational accommodation,
# x1.348 to x1.372 by case; the upper move is flown, larger than the split's x1.1 move by more
# than the scale's ratio in ln, 0.46 to 0.97 of the combined bar, and rises along the
# 2+ bradykinin ladder; no stock entry carries a bracket. (On the April 2025 N2 pseudo-atom
# fit the scale was x1.40 to x1.53; lab record, task 241.)
_br = {k: e.get("bracket") for k, e in _owh.items()}
_brl = [_br["hold-BK-sweep-{:02d}V".format(v)]["coupling"][1] for v in [20] + list(range(23, 47))]
check_true("hold chronological widths: the coupling's bracket, x0.7 to full translational accommodation",
           set(sc.CHRONOLOGICAL_WIDTH_BRACKET) == set(_owh) and all(_br.values())
           and all(b["scales"][0] == 0.7 and 1.345 < b["scales"][1] < 1.375
                   and b["coupling"][0] == _sp[k]["coupling"][0]
                   and b["coupling"][1] > _sp[k]["coupling"][1] * np.log(b["scales"][1]) / np.log(1.1)
                   and 0.45 * _owh[k]["unc"] < b["coupling"][1] < 1.0 * _owh[k]["unc"]
                   for k, b in _br.items())
           and all(b >= a for a, b in zip(_brl, _brl[1:]))
           and not any("bracket" in e for e in _ow.values()))
_geom_required = False
try:
    _data_g.Dataset("check-public no geometry", "x.parquet", 1060.0, 150, 2, None)
except ValueError:
    _geom_required = True
check_true("every registered dataset names its geometry, and a new one must",
           _geom_required
           and all(d.geometry in _data_g.GEOMETRIES for d in _data_g.DATASETS.values())
           # 79 + 8 re-flown record flights, the 6 gated flights on the hold region, and
           # the 6 second realizations below the kinetics ladder (BK_HOLD_LOW_R1)
           and sum(d.geometry == "hold" for d in _data_g.DATASETS.values())
           == 87 + 6 + len(_data_g.BK_HOLD_LOW_R1)
           and sum(k.startswith("BK-hold-gate ") for k in _data_g.DATASETS) == 6
           and all(_data_g.DATASETS[_data_g.hold_gate_key(hi, p)].geometry == "hold"
                   for hi, p, _ in _data_g.BK_GATES))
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
           _t3["tier"] == 3 and _t3["T_u"] == 600.0
           and _t3["f"] == sc.CORRECTIONS[_measured].f
           and _t3["T_u_f"] == sc.CORRECTIONS[_measured].apply(600.0)
           and _t3["T_u_f"] < _t3["T_u"]
           and _t3["dT_correction_K"] == _t3["T_u_f"] - _t3["T_u"]
           and _t3["dT_K"] == 600.0 - T_GAS
           and _t3["correction_source"] and _t3["leaves"])
_t3e = mc.tiered_report_set([{"case": _measured, "T_u": 600.0, "T_u_sd": 2.0,
                              "T_u_ci95": 4.0}])[0][0]
check_true("T_u's error bar is T_u's; T_u_f's is the same over 1 + f",
           (_t3e["T_u_sd"], _t3e["T_u_ci95"]) == (2.0, 4.0)
           and _t3e["T_u_f_sd"] == 2.0 / (1.0 + _t3e["f"])
           and _t3e["T_u_f_ci95"] == 4.0 / (1.0 + _t3e["f"])
           and _t3["T_u_f_ci95"] is None)
_t2 = mc.apply_tier(600.0, case=None)
check_true("a tier-2 report states the systematic it leaves standing",
           _t2["tier"] == 2 and _t2["T_u"] == 600.0
           and not {"f", "T_u_f", "T_u_f_sd", "T_u_f_ci95"} & set(_t2.keys())
           and _t2["systematic_frac_excess"] == sc.BAND
           and _t2["systematic_K"][0] < 0.0)

# A sidecar Correction (sc.load_correction) goes wherever a store key does,
# and the key path is unchanged by it: the same entry passed as an object
# reports exactly what its key reports, under the same case name.
_obj = sc.CORRECTIONS[_measured]
_tk, _to = mc.apply_tier(600.0, case=_measured), mc.apply_tier(600.0, case=_obj)
check_true("a Correction object reports exactly what its store key reports",
           _tk["T_u_f"] == _to["T_u_f"] and _tk["tier"] == _to["tier"] == 3
           and _to["case"] == _measured
           and _tk["correction_sd_K"] == _to["correction_sd_K"])
_rt_tmp = tempfile.mkdtemp(prefix="pyrometer-sidecar-")
try:
    _rt_path = os.path.join(_rt_tmp, "x.correction.json")
    with open(_rt_path, "w", encoding="utf-8") as _fh:
        json.dump(dict(_obj.to_dict(), case="outside-the-store",
                       where_measured={"flight_us": 1.0}), _fh)
    _rt = sc.load_correction(_rt_path)
finally:
    shutil.rmtree(_rt_tmp, ignore_errors=True)
check_true("a sidecar round-trips, extra keys kept, none dropped",
           _rt.f == _obj.f and _rt.sig_total == _obj.sig_total
           and _rt.diagnostics == _obj.diagnostics
           and "licence" not in _obj.to_dict() and "licensed" not in _obj.to_dict()
           and _rt.extra == {"where_measured": {"flight_us": 1.0}}
           and sc.correction("outside-the-store") is None)
_r1 = mc.resolve_tier([_rt])
_rows, _res = mc.tiered_report_set([{"case": _rt, "T_u": 600.0},
                                    {"case": None, "T_u": 600.0}])
check_true("a sidecar alone reaches tier 3; beside an unmeasured member the "
           "set falls back together",
           _r1["level"] == 3 and "outside-the-store" in _r1["per_case"]
           and _res["level"] == 2 and {r["tier"] for r in _rows} == {2})
# A pre-change sidecar (a `licence` block, a top-level `licensed`; lab
# record, task 231) loads: the block becomes `diagnostics`, the verdict
# `legacy_licensed`, gating nothing. Until task 231 an unlicensed one read
# tier 2; measured means applied (task 230).
_old = {k: v for k, v in _obj.to_dict().items() if k != "diagnostics"}
_old.update(case="u", licensed=False,
            licence={"verdict": "coherent", "Q_het_longest_window": 1e-4,
                     "onset_zone_realization_dependent": True,
                     "realizations": {"r0": {"f": 0.04, "plateau_licensed": True}}})
_unl = sc.Correction.from_dict(_old)
check_true("a pre-change sidecar loads: its licence block reads as diagnostics, "
           "its verdict as history, and it reaches tier 3",
           _unl.diagnostics["shape_class"] == "coherent"
           and _unl.diagnostics["legacy_licensed"] is False
           and _unl.diagnostics["legacy_onset_zone"] is True
           and _unl.diagnostics["realizations"]["r0"]
           == {"f": 0.04, "legacy_plateau_licensed": True}
           and "licence" not in _unl.to_dict()
           and mc.resolve_tier([_unl])["level"] == 3)

print()
print("--- the renamed names: every deprecated alias resolves and warns " + "-" * 9)
# Driven from the one table of aliases, pyrometer.deprecated (lab record, task
# 255), so a line added there is checked here without an edit.
import importlib as _il                                          # noqa: E402
import inspect as _inspect                                       # noqa: E402
import subprocess as _sp                                         # noqa: E402

from pyrometer import batch as _batch_d, deprecated              # noqa: E402


def _warned(fn, old, new):
    """fn()'s value, if it raised exactly one DeprecationWarning that names
    both `old` and `new` and points at this file, else an AssertionError."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        value = fn()
    if not (len(caught) == 1
            and caught[0].category is DeprecationWarning
            and repr(old) in str(caught[0].message)
            and "use {!r}".format(new) in str(caught[0].message)
            and os.path.basename(caught[0].filename)
            == os.path.basename(__file__)):
        raise AssertionError("{} -> {}: {}".format(
            old, new, [str(c.message) for c in caught]))
    return value


def _alias_ok(fn):
    try:
        return bool(fn())
    except (AssertionError, AttributeError, KeyError, TypeError) as exc:
        print("     {}: {}".format(type(exc).__name__, exc))
        return False


def _module_alias(short, old, new):
    m = _il.import_module("pyrometer." + short)
    return (old not in vars(m) and new in vars(m)
            and _warned(lambda: getattr(m, old), old, new) is vars(m)[new])


def _key_alias(cls, old, new):
    full, empty = cls({new: 1.5}), cls()
    return (_warned(lambda: full[old], old, new) == 1.5
            and _warned(lambda: full.get(old), old, new) == 1.5
            and _warned(lambda: old in full, old, new) is True
            and _warned(lambda: full.copy()[old], old, new) == 1.5
            and _warned(lambda: full.setdefault(old, 2.0), old, new) == 1.5
            and list(full) == [new]
            and _warned(lambda: full.pop(old), old, new) == 1.5 and not full
            and cls({old: 3.0})[old] == 3.0          # a stored key wins
            and list(deprecated.renamed({old: 4.0}, cls).items()) == [(new, 4.0)]
            and (old == "correction_f" or old not in empty))


def _keyword_alias(qualified, old, new):
    short, name = qualified.split(".")
    fn = getattr(_il.import_module("pyrometer." + short), name)
    if new not in _inspect.signature(fn).parameters:
        return False

    def call():
        try:                       # the keyword is accepted; the rest of the
            fn(**{old: 400.0})     # call is missing, which is the TypeError
        except TypeError as exc:
            return "unexpected keyword" not in str(exc)
    return _warned(call, old, new)


_RENAMED_KEYS = {n for t in ("Record", "BatchRow", "MeasurementDetail")
                 for n in deprecated.RECORD_KEYS[t].values()} | {"dT_K"}


def _plain_renamed(obj, where):
    """Paths of the plain dicts inside `obj` that hold a renamed key, i.e.
    the blocks where the old key would not answer."""
    if isinstance(obj, dict):
        bad = [where] if (_RENAMED_KEYS & set(obj) and not isinstance(
            obj, (deprecated.Record, timeseries.ChronologicalRecord))) else []
        return bad + [p for k, v in obj.items()
                      for p in _plain_renamed(v, "{}[{!r}]".format(where, k))]
    if isinstance(obj, (list, tuple)):
        return [p for i, v in enumerate(obj)
                for p in _plain_renamed(v, "{}[{}]".format(where, i))]
    return []


def check_aliased(name, obj):
    bad = _plain_renamed(obj, "record")
    check_true("{}: every block with a renamed key answers for the old "
               "one".format(name), not bad)
    for p in bad[:5]:
        print("     plain dict at " + p)


from pyrometer import timeseries                                 # noqa: E402

check_aliased("the correction store",
              {k: c.diagnostics for k, c in sc.CORRECTIONS.items()})
for _short, _names in deprecated.MODULE_NAMES.items():
    _good = [_alias_ok(lambda: _module_alias(_short, o, n))
             for o, n in _names.items()]
    check_true("pyrometer.{}: {} old names resolve to the new ones, each "
               "with a warning".format(_short, len(_good)), all(_good))
for _cls_name, _names in deprecated.RECORD_KEYS.items():
    _cls = getattr(deprecated, _cls_name)
    _good = [_alias_ok(lambda: _key_alias(_cls, o, n))
             for o, n in _names.items()]
    check_true("{}: {} old keys answer for the new ones, each with a "
               "warning".format(_cls_name, len(_good)),
               _cls.ALIASES is _names and all(_good))
_good = [_alias_ok(lambda: _keyword_alias(q, o, n))
         for q, names in deprecated.KEYWORDS.items() for o, n in names.items()]
check_true("{} old keywords are accepted, each with a warning".format(
    len(_good)), all(_good))


def _classes(cls):
    return {cls}.union(*[_classes(c) for c in cls.__subclasses__()])


check_true("every record class draws its aliases from the table",
           all(any(c.ALIASES is t for t in deprecated.RECORD_KEYS.values())
               for c in _classes(deprecated.Record)))
check_true("an unknown name is still an AttributeError, an unknown key a "
           "KeyError, a retired one its own error",
           not hasattr(physics, "no_such_name") and not hasattr(metric, "x")
           and _t3.get("no_such_key") is None and "no_such_key" not in _t3)
check_true("a tier-2 report's correction_f still reads None",
           _alias_ok(lambda: _warned(lambda: _t2["correction_f"],
                                     "correction_f", "f") is None
                     and _warned(lambda: _t2.get("correction_f", 1.0),
                                 "correction_f", "f") is None))
check_true("a tier-3 report under its old keys: f, and eq 9 as the tier-2 value",
           _alias_ok(lambda: _warned(lambda: _t3["correction_f"],
                                     "correction_f", "f") == _t3["f"]
                     and _warned(lambda: _t3["T_u_tier2"],
                                 "T_u_tier2", "T_u") == 600.0))
_wd = sc.CHRONOLOGICAL_WIDTHS["hold-BK-sweep-45V"]
check_true("the stored blocks carry the aliases too, realizations included",
           _alias_ok(lambda: _warned(
               lambda: _wd["realizations"]["r0"]["iid"], "iid", "resampled")
               == _wd["realizations"]["r0"]["resampled"]
               and _warned(lambda: sc.CORRECTIONS["hold-BK-sweep-20V"]
                           .diagnostics["realizations"]["r1"]["bimodality_ambient"],
                           "bimodality_ambient", "bimodality_time_weighted") > 0))
# Files written before the change: a sidecar's diagnostics and a queue's CSV.
_old_side = json.loads(json.dumps(sc.CORRECTIONS["hold-BK-sweep-20V"].to_dict()))
_old_dg = _old_side["diagnostics"]
_old_dg["bimodality_ambient"] = _old_dg.pop("bimodality_time_weighted")
_old_dg["ambient_path"] = _old_dg.pop("time_weighted_path")
check_true("a sidecar written under the old keys loads under the new ones",
           sc.Correction.from_dict(_old_side).diagnostics
           == sc.CORRECTIONS["hold-BK-sweep-20V"].diagnostics)
with warnings.catch_warnings():
    warnings.simplefilter("ignore", UserWarning)
    _fx_side = sc.load_correction(os.path.join(
        pyrometer.ROOT, "tools", "fixtures",
        "bradykinin-2plus-35Vguard.correction-v1.json"))
check_true("the version-1 sidecar fixture loads under the new keys",
           _fx_side.diagnostics["bimodality_time_weighted"] == 1.0
           and "bimodality_ambient" not in list(_fx_side.diagnostics))
_csv_tmp = tempfile.mkdtemp(prefix="pyrometer-csv-")
try:
    _csv_ok = []
    for _cols, _gone in ((_batch_d.COLUMNS_V2, ()),
                         (_batch_d.COLUMNS_V1, ("licensed",))):
        _csv_p = os.path.join(_csv_tmp, "old.csv")
        with open(_csv_p, "w", encoding="utf-8", newline="") as _fh:
            _fh.write(",".join(_cols) + "\n")
            _fh.write(",".join("ok" if c == "status" else "v:" + c
                               for c in _cols) + "\n")
        _r0, = _batch_d.read_csv(_csv_p)
        try:
            _batch_d.read_csv(_csv_p, current_only=True)
            _csv_ok.append(False)
        except ValueError:
            pass
        _csv_ok += [_r0["T_cm_K"] == "v:T_amb_E_K"
                    and _r0["T_cm_sd_K"] == "v:T_amb_E_sd_K"
                    and _r0["time_weighted_path"] == "v:ambient_path"
                    and not set(_gone) & set(_r0)]
finally:
    shutil.rmtree(_csv_tmp, ignore_errors=True)
check_true("a CSV written under the old columns reads under the new ones, "
           "and no queue appends to it", all(_csv_ok)
           and "bimodality_ambient" in _batch_d.COLUMNS_V2
           and "T_amb_E_K" in _batch_d.COLUMNS_V1
           and "bimodality_ambient" not in _batch_d.COLUMNS_V1)
_shim = _sp.run([sys.executable, os.path.join(
    pyrometer.ROOT, "tools", "tint_queue.py"), "--help"],
    capture_output=True, text=True, encoding="utf-8")
check_true("tools/tint_queue.py warns and runs tools/flight_queue.py",
           _shim.returncode == 0 and "--clock-us" in _shim.stdout
           and "use tools/flight_queue.py" in _shim.stderr)

print()
print("--- time-resolved reporting: tier cap, gates, clock " + "-" * 22)
# Structural rules of the windowed pathway (pyrometer.timeseries), data-free.
from pyrometer import benchmark, timeseries   # noqa: E402

# The cap: tier 3 is never available time-resolved, even on a measured
# condition -- its correction f is a steady-state measurement.
try:
    timeseries.resolve_tier(_measured, tier=3)
    check_true("time-resolved tier 3 request is refused", False)
except ValueError:
    check_true("time-resolved tier 3 request is refused", True)
_r = timeseries.resolve_tier(_measured, "auto")
check_true("auto caps a measured condition at tier 2 with the reason stated",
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

# The segment's drive-axis bimodality, on pools with known character. The
# synthetic generators drive axis 0 (benchmark.coherent_time_weighted), hence
# drive_axis=0. Until task 231 a ceiling (1.2) passed the thermal segment
# and failed the coherent one; since task 230 the reading is a diagnostic
# (timeseries.segment_diagnostics), and the two still read apart.
g = rng.stream("check-public-ts-gates")
v_th, _ = benchmark.record(benchmark.thermal_time_weighted(90_000, MI, 485.0, g), g)
check_true("diagnostics-check pool is plateau-scale", v_th.shape[0] >= 35_000)
_seg_th = timeseries.segment_diagnostics(v_th, g, drive_axis=0)
check_true("a thermal segment reads near 1 (1.10 here), no verdict attached",
           _seg_th["bimodality_time_weighted"] < 1.15
           and not _seg_th["undetermined"]
           and "passed" not in _seg_th and "bimodality_max" not in _seg_th)
_gates, _v_amb, _diag = timeseries.window_gates(v_th[:35_000], g, _seg_th,
                                                drive_axis=0)
check_true("a window of a thermal segment passes its one gate",
           _gates["passed"] and _v_amb is not None)
check_true("the window carries the segment's reading, and no ceiling",
           _gates["thresholds"]["segment_bimodality"]
           == _seg_th["bimodality_time_weighted"]
           and "bimodality_max" not in _gates["thresholds"])
# The reading is the segment's at every window size; the window's own
# statistic is duration-driven at window scale, which is why a per-window
# threshold could not work (see timeseries.segment_diagnostics).
_g5, _, _ = timeseries.window_gates(v_th[:5000], g, _seg_th, drive_axis=0)
check_true("a small window of a thermal segment still passes",
           _g5["passed"] and not _g5["failed"])
v_co, _ = benchmark.record(
    benchmark.coherent_time_weighted(40_000, MI, 900.0, 1.0, g), g)
_seg_co = timeseries.segment_diagnostics(v_co, g, drive_axis=0)
check_true("a fully coherent segment reads bimodal (3.27 here)",
           _seg_co["bimodality_time_weighted"] > 2.0)
_retired_ts = False
try:
    timeseries.segment_gate
except sc.LicenceRetiredError:
    _retired_ts = True
check_true("timeseries.segment_gate is retired by name", _retired_ts)
_gates_co, _, _ = timeseries.window_gates(v_co[:5000], g, _seg_co,
                                          drive_axis=0)
# Until task 231 such a window failed a "bimodality" gate; since task 230 the
# segment's reading travels as a diagnostic and fails nothing.
check_true("a window of a bimodal segment passes, carrying the segment's reading",
           _gates_co["passed"] and not _gates_co["failed"]
           and _gates_co["thresholds"]["segment_bimodality"]
           == _seg_co["bimodality_time_weighted"])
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
check_aliased("condition_clock", _ck)
check("condition_clock reads the synthetic event rate (1/DT_US)",
      _ck["nu_coll_s"] / 1.4e8, 1.0, 0.02)
check_true("condition_clock's nu_ref is far above NU_REF_DEFAULT",
           _ck["nu_ref"] / sc.NU_REF_DEFAULT > 100.0
           and _ck["omega_over_nu_drag"] is None)

print()
print("--- chronological-replay channel: fold identities, refusal, lag "
      + "-" * 15)
# The pre-registered public structural block for the chronological channel (lab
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
_rec = timeseries.ChronologicalRecord({"u_mean_replay": 1.0})
for _k in ("T_u", "T_int", "T_cm", "phase_T_raw", "sigma_T"):
    try:
        _rec[_k]
        _ok = False
    except KeyError as e:
        _ok = "re-weighting" in str(e) and "u_mean_replay" in str(e)
    check_true("ChronologicalRecord refuses {} with the explanation".format(_k),
               _ok)
try:
    _rec["T_u"] = 5.0
    check_true("ChronologicalRecord refuses to store a temperature key", False)
except KeyError:
    check_true("ChronologicalRecord refuses to store a temperature key", True)
check_true("ChronologicalRecord passes ordinary keys through",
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
check_aliased("metric.assess", rec)
check_true("classify(Boltzmann null) == 'boltzmann' (|Z_K| = {:.2f})".format(
    rec["Z_K"]), metric.classify(rec) == "boltzmann")

print()
print("--- zero-field control: the relative-speed fit " + "-" * 22)
# The relative-speed fit on a synthetic thermal ion at T_GAS must read
# T_GAS: the one condition where the current method is exactly right. This
# check is data-free and, since task 61 transcribed the baseline out of the
# retired reference checkout, dependency-free too -- so a public clone with no
# external/ at all now exercises it.
g = rng.stream("check-public-lsq")
v_i = rng.thermal_v(60_000, T_GAS, MI, rng=g)
T_rs, _misfit, dist = physics.relative_speed_fit(v_i, M_DA,
                                            seed=pyrometer.MASTER_SEED)
check("T_rs zero-field control", T_rs, T_GAS, 2.0, "K")
# The four members lab code touches on the returned object, and the grid the
# published method defined: np.arange(0, high, 20) excludes the stop, so
# high=2000 is 99 bins ending at 1980.
check_true("lsq dist exposes v_centers / density / residual / boltzmann_speeds",
           dist.v_centers.shape == (99,) and dist.density.shape == (99,)
           and dist.residual(T_rs).shape == (99,)
           and dist.boltzmann_speeds(T_rs).shape == (99,)
           and float(dist.v_centers[-1]) == 1970.0)
# Common random numbers: handed the same gas draw, the baseline is exactly
# reproducible. This is what the published class could not do (task 61).
v_g = rng.gas_draw(v_i.shape, rng=rng.stream("check-public-lsq-crn"))
T_a, _, _ = physics.relative_speed_fit(v_i, M_DA, v_gas=v_g)
T_b, _, _ = physics.relative_speed_fit(v_i, M_DA, v_gas=v_g)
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
def _refuses(fn, exc=(ValueError, KeyError)):
    try:
        fn()
    except exc:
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

print()
print("--- what a row is: collision consumers refuse a timestep file " + "-" * 11)
# A time stream de-weighted as if it were collisions reads tens of kelvin low
# with no error (lab record, task 134), and every estimator takes bare arrays,
# so the refusal lives in the readers that turn a file into them. Three files:
# `_dst` declares collision, `_wide` declares nothing (every file written
# before the field existed), `_ts` declares timestep.
from pyrometer import batch as _batch, benchmark as _bench, data as _data
_ts = os.path.join(_tmp, "synthetic_25Vgact.timestep.parquet")
_tsx = {k: traj.TIMESTEP_EXTRAS[k] for k in traj.TIMESTEP_REQUIRED}
traj.write(_ts, dict(_ref, tick=np.arange(_n, dtype=np.int64),
                     ticks=np.ones(_n, dtype=np.int64)),
           condition=traj.tie(_cond, flight_id="check-public",
                              collision=os.path.basename(_dst),
                              timestep=os.path.basename(_ts), dt_us=0.05)[1],
           extras=_tsx, significant_digits=traj.SIMION_SIGNIFICANT_DIGITS)
check_true("row_is resolves: declared collision, absent -> collision "
           "(said so), declared timestep",
           traj.row_is(_doc) == ("collision", True)
           and traj.row_is(_wdoc) == ("collision", False)
           and traj.row_is(traj.metadata(_ts)) == ("timestep", True))
check_true("traj.read with no rows= reads either stream",
           np.array_equal(traj.read(_ts)["vx"], _narrow["vx"]))


def _mismatch(fn):
    """The StreamMismatch message `fn` raises, or None if it did not."""
    try:
        fn()
    except traj.StreamMismatch as e:
        return str(e)
    return None


_bq_ts = dict(m_da=1060.56, natoms=150, clock_lo_us=0.0, clock_hi_us=1000.0)
_data.DATASETS["check-public timestep"] = _data.Dataset(
    "check-public timestep", _ts, 1060.56, 150, 2, None, root="data-project",
    geometry="unrecorded")
try:
    _entry = {
        "traj.read(rows='collision')":
            lambda: traj.read(_ts, rows="collision"),
        "data.open_trajectory": lambda: _data.open_trajectory(_ts),
        "data.load_trajectory": lambda: _data.load_trajectory(
            _ts, root="data-project"),
        "data.Dataset.load": lambda: _data.dataset(
            "check-public timestep").load(tof_range=(0.0, 500.0)),
        "benchmark case pool": _bench._real("check-public timestep"),
        "batch.read_window": lambda: _batch.read_window(_ts, 0.0, 1000.0),
        "batch.estimate_file": lambda: _batch.estimate_file(_ts, **_bq_ts),
    }
    _msgs = {k: _mismatch(f) for k, f in _entry.items()}
finally:
    del _data.DATASETS["check-public timestep"]
for _k, _msg in _msgs.items():
    check_true("{} refuses a timestep file, naming the file".format(_k),
               _msg is not None and os.path.basename(_ts) in _msg
               and "'timestep'" in _msg)
check_true("the refusal names its consumer",
           "pyrometer.batch" in (_msgs["batch.read_window"] or "")
           and "'check-public timestep'" in (_msgs["benchmark case pool"]
                                             or "")
           and "pyrometer.data.open_trajectory" in (
               _msgs["data.open_trajectory"] or ""))
_v, _t, _ = _data.open_trajectory(_dst)
_vw, _tw, _ = _data.open_trajectory(_wide)
check_true("a collision file passes open_trajectory unchanged (m/s)",
           np.array_equal(_v[:, 0], _narrow["vx"] * 1.0e3)
           and np.array_equal(_t, _narrow["tof"]))
check_true("a file without row_is passes as collision",
           np.array_equal(_vw[:, 0], _ref["vx"] * 1.0e3)
           and np.array_equal(_tw, _ref["tof"]))
_rv, _rt, _rc = _batch.read_window(_dst, 0.0, 1000.0)
check_true("batch.read_window passes a collision file",
           np.array_equal(_rv, _v) and _rc == _cond)
check_true("a timestep consumer refuses a collision file",
           _mismatch(lambda: traj.read(_dst, rows="timestep")) is not None)
check_true("write refuses a row_is outside collision/timestep",
           _refuses(lambda: traj.write(os.path.join(_tmp, "x.parquet"), _ref,
                                       condition={"row_is": "sample"})))


def _with_row_is(src, dst, value):
    """`src` with its condition block's row_is rewritten past `write`."""
    import pyarrow.parquet as pq
    t = pq.read_table(src)
    meta = json.loads(t.schema.metadata[traj.METADATA_KEY])
    meta["condition"]["row_is"] = value
    pq.write_table(t.replace_schema_metadata(
        {traj.METADATA_KEY: json.dumps(meta).encode("utf-8")}), dst)
    return dst


check_true("read refuses a file declaring a row_is it does not know",
           _refuses(lambda: traj.read(_with_row_is(
               _dst, os.path.join(_tmp, "bad-row-is.parquet"), "sample"))))

print()
print("--- a flight's pair: the collision file and its time stream " + "-" * 12)
# A timestep file is the companion of the collision file from the same flight:
# one flight_id on both, each naming the other, every other condition field
# shared (lab record, tasks 134 and 136). A synthetic flight: `_ref`'s
# collision records and a time stream on ticks of dt, some rows covering two.
_pd = os.path.join(_tmp, "pair")
os.makedirs(_pd)
_dt = 0.05
_ticks = np.where(g.uniform(size=2000) < 0.1, 2, 1).astype(np.int64)
_tick = np.concatenate([[0], np.cumsum(_ticks)[:-1]]).astype(np.int64)
_tcols = {"ion_n": np.ones(_ticks.size, dtype=np.int64),
          "tof": (_tick + _ticks) * _dt,
          **{k: np.round(g.normal(0.0, 1.0, _ticks.size), 4)
             for k in ("vx", "vy", "vz")},
          "tick": _tick, "ticks": _ticks}
_cn, _tn = "flight.collision.parquet", "flight.timestep.parquet"
_cc, _tc = traj.tie(dict(_cond, recording_side="pre"), flight_id="cp-1",
                    collision=_cn, timestep=_tn, dt_us=_dt)
_cp, _tp = os.path.join(_pd, _cn), os.path.join(_pd, _tn)
traj.write(_cp, _ref, condition=_cc, workbench=_wb)
traj.write(_tp, _tcols, condition=_tc, workbench=_wb, extras=_tsx)
check_true("tie: one flight_id, each names the other, the rest is the "
           "flight's",
           _cc["flight_id"] == _tc["flight_id"] == "cp-1"
           and _cc["companion"] == _tn and _tc["companion"] == _cn
           and _tc["row_is"] == "timestep" and _tc["dt_us"] == _dt
           and _tc["sample_rule"] == traj.SAMPLE_RULE
           and {k: v for k, v in _cc.items() if k not in traj.PAIR_OWN}
           == {k: v for k, v in _tc.items() if k not in traj.PAIR_OWN})
check_true("pair() finds both files from either one",
           traj.pair(_cp) == traj.pair(_tp)
           and os.path.samefile(traj.pair(_tp)[0], _cp)
           and os.path.samefile(traj.pair(_cp)[1], _tp))
check_true("a collision file without a companion is legal, and unmarked",
           traj.pair(_dst) == (_dst, None)
           and "companion" not in _doc["condition"]
           and _data.open_flight(_dst).timestep is None)
check_true("verify: the time stream covers every tick once, in order",
           traj.verify(_tp)["ticks"]["ticks_total"] == int(_ticks.sum()))

_fl = _data.open_flight(_tp)
_tv, _tt, _tk = _fl.timestep
_back_t = traj.read(_tp)
check_true("open_flight: the collision side is open_trajectory's triple",
           all(np.array_equal(a, b) for a, b in
               zip(_fl.collision, _data.open_trajectory(_cp))))
check_true("open_flight: the time stream in m/s, with its int64 ticks",
           np.array_equal(_tv[:, 1], _back_t["vy"] * 1.0e3)
           and np.array_equal(_tt, _back_t["tof"])
           and _tk.dtype == np.int64 and np.array_equal(_tk, _ticks)
           and _fl.flight_id == "cp-1")
_lo, _hi = 20.0, 60.0
_fw = _data.open_flight(_cp, tof_range=(_lo, _hi))
_mc = (_fl.collision[1] >= _lo) & (_fl.collision[1] < _hi)
_mt = (_tt >= _lo) & (_tt < _hi)
check_true("tof_range applies to both streams ({} + {} rows)".format(
    int(_mc.sum()), int(_mt.sum())),
    np.array_equal(_fw.collision[0], _fl.collision[0][_mc])
    and np.array_equal(_fw.timestep[0], _tv[_mt])
    and np.array_equal(_fw.timestep[2], _tk[_mt]))
_data.DATASETS["check-public flight"] = _data.Dataset(
    "check-public flight", _tp, 1060.56, 150, 2, None, root="data-project",
    geometry="unrecorded")
try:
    _fk = _data.dataset("check-public flight").load_flight()
finally:
    del _data.DATASETS["check-public flight"]
check_true("Dataset.load_flight opens the pair by its registry key",
           _fk.paths == _fl.paths and np.array_equal(_fk.timestep[2], _tk))
check_true("Flight carries the time stream's declared dt",
           _fl.dt_us == _dt and _data.open_flight(_dst).dt_us is None)

print()
print("--- which stream a time-weighted quantity reads (data-free part) " + "-" * 12)
# Every time-weighted consumer takes the time stream when a flight has one and
# de-weights the collision records otherwise, and says which (lab record, task
# 138). The pair above is the fixture; the collision records are `_ref`'s.
from pyrometer import sc as _sc, timeseries as _tsm
_vc_fx = _data.open_trajectory(_cp)[0]
_src_d = physics.time_weighted_source(_vc_fx, None)
_src_t = physics.time_weighted_source(_vc_fx, _fl.timestep)
check_true("time_weighted_source: the de-weighted collision records without a time "
           "stream, the time rows at their ticks with one, each path named",
           _src_d[2] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
           and np.array_equal(_src_d[1], physics.time_weights(_vc_fx))
           and _src_t[2] == physics.TIME_WEIGHTED_PATH_TIME
           and np.array_equal(_src_t[0], _tv)
           and np.array_equal(_src_t[1], _tk.astype(float)))
check_true("time_weighted_source refuses a time row of zero ticks",
           _refuses(lambda: physics.time_weighted_source(
               _vc_fx, (_tv, _tt, np.zeros_like(_tk)))))
# Until task 231 the bimodality ceilings (1.2, 1.23 on the time stream)
# were keyed by these two paths and checked here; they left the package with
# the licence (lab record, task 230).
check_true("TIME_WEIGHTED_PATHS states a sentence per path",
           set(physics.TIME_WEIGHTED_PATHS) == {physics.TIME_WEIGHTED_PATH_TIME,
                                          physics.TIME_WEIGHTED_PATH_DEWEIGHTED}
           and all(len(s) > 80 for s in physics.TIME_WEIGHTED_PATHS.values()))
_vy_fx = _tv[:, 1]
check_true("bimodality(ticks=) is the statistic on the rows repeated by "
           "their ticks, and refuses ticks below 1",
           _sc.bimodality(_vy_fx, ticks=_tk)
           == _sc.bimodality(np.repeat(_vy_fx, _tk))
           and _refuses(lambda: _sc.bimodality(_vy_fx,
                                               ticks=_tk - 1)))
_sg_d = _tsm.segment_diagnostics(_vc_fx, rng.stream("check-public-sg-path"),
                                 drive_axis=0)
_sg_t = _tsm.segment_diagnostics(_tv, rng.stream("check-public-sg-path"),
                                 drive_axis=0, ticks=_tk)
check_true("segment_diagnostics names its path; the time path reads the "
           "ticks-weighted statistic",
           _sg_d["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
           and _sg_t["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
           and _sg_t["bimodality_time_weighted"]
           == _sc.bimodality(_tv[:, 0], ticks=_tk))
_nu_fx = 1.0e8
check_true("nu_ref_from_rate: explicit time weights reproduce the "
           "de-weighting path to the bit, ticks give the time path",
           _sc.nu_ref_from_rate(_nu_fx, _vc_fx)
           == _sc.nu_ref_from_rate(_nu_fx, _vc_fx,
                                   weights=physics.time_weights(_vc_fx))
           and np.isfinite(_sc.nu_ref_from_rate(_nu_fx, _tv, weights=_tk)))
_gw_d = _tsm.window_gates(_vc_fx, rng.stream("check-public-wg-path"),
                          _sg_d, min_events=10, drive_axis=0)
_gw_t = _tsm.window_gates(_vc_fx, rng.stream("check-public-wg-path"),
                          _sg_t, min_events=10, drive_axis=0,
                          timestep_w=(_tv, _tk))
check_true("window_gates: the event floor on the collision records, the pool "
           "on the path, the time path's diagnostics at ESS of its ticks",
           _gw_d[2]["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
           and _gw_t[2]["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
           and _gw_t[0]["n_events"] == _gw_d[0]["n_events"] == _vc_fx.shape[0]
           and np.array_equal(_gw_t[1], _tv)
           and abs(_gw_t[2]["ess_frac"]
                   - physics.effective_sample_size(_tk) / _tk.size) < 1e-12)
check_true("the batch CSV carries time_weighted_path and n_time_rows",
           "time_weighted_path" in _batch.COLUMNS and "n_time_rows" in _batch.COLUMNS)

# What write refuses: a time stream that does not say what it is.
_wx = os.path.join(_tmp, "x.parquet")
for _k in traj.TIMESTEP_CONDITION:
    check_true("write refuses a timestep file without {}".format(_k),
               _refuses(lambda: traj.write(
                   _wx, _tcols, extras=_tsx,
                   condition={k: v for k, v in _tc.items() if k != _k})))
check_true("write refuses a timestep file without its ticks column",
           _refuses(lambda: traj.write(
               _wx, {k: v for k, v in _tcols.items() if k != "ticks"},
               extras=_tsx, condition=_tc)))
check_true("write refuses ticks declared as a float",
           _refuses(lambda: traj.write(
               _wx, dict(_tcols, ticks=_ticks.astype(np.float64)),
               condition=_tc, extras=dict(_tsx, ticks=dict(
                   _tsx["ticks"], dtype="float64")))))
check_true("write refuses a companion given as a path",
           _refuses(lambda: traj.write(
               _wx, _ref, condition=dict(_cc, companion="../" + _tn))))
check_true("write refuses a companion without its flight_id",
           _refuses(lambda: traj.write(
               _wx, _ref, condition={k: v for k, v in _cc.items()
                                     if k != "flight_id"})))


def _with_condition(src, dst, **changes):
    """`src` with its condition block changed past `write`; None deletes."""
    import pyarrow.parquet as pq
    t = pq.read_table(src)
    meta = json.loads(t.schema.metadata[traj.METADATA_KEY])
    for k, v in changes.items():
        if v is None:
            meta["condition"].pop(k, None)
        else:
            meta["condition"][k] = v
    pq.write_table(t.replace_schema_metadata(
        {traj.METADATA_KEY: json.dumps(meta).encode("utf-8")}), dst)
    return dst


check_true("read refuses a timestep file whose dt_us went missing",
           _refuses(lambda: traj.read(_with_condition(
               _tp, os.path.join(_tmp, "no-dt.parquet"), dt_us=None))))


def _pair_error(cond_c=None, cond_t=None, drop=None):
    """The PairMismatch message from a copy of the pair, changed; else None."""
    d = tempfile.mkdtemp(dir=_tmp)
    c, t = os.path.join(d, _cn), os.path.join(d, _tn)
    _with_condition(_cp, c, **(cond_c or {}))
    _with_condition(_tp, t, **(cond_t or {}))
    if drop:
        os.remove(t if drop == "timestep" else c)
    try:
        traj.pair(c if drop != "collision" else t)
    except traj.PairMismatch as e:
        return str(e)
    return None


_pm = {
    "the named companion is missing": (_pair_error(drop="timestep"), _tn),
    "the time stream's collision file is missing":
        (_pair_error(drop="collision"), _cn),
    "flight_id disagrees": (_pair_error(cond_t={"flight_id": "cp-2"}),
                            "flight_id"),
    "the companion does not name it back":
        (_pair_error(cond_t={"companion": "other.parquet"}), "other.parquet"),
    "recording_side disagrees":
        (_pair_error(cond_t={"recording_side": "post"}), "recording_side"),
    "a shared condition field disagrees":
        (_pair_error(cond_t={"guard_V": 30}), "guard_V"),
}
for _k, (_msg, _word) in _pm.items():
    check_true("pair() refuses when {}, saying so".format(_k),
               _msg is not None and _word in _msg)
check_true("open_flight refuses a missing companion (PairMismatch)",
           _refuses(lambda: _data.open_flight(_with_condition(
               _cp, os.path.join(_tmp, "lone.parquet"))), traj.PairMismatch))
_gap = os.path.join(_tmp, "gap.parquet")
traj.write(_gap, dict(_tcols, tick=_tick + (np.arange(_tick.size) >= 1000)),
           condition=_tc, extras=_tsx)
check_true("verify refuses a time stream that skips a tick",
           _refuses(lambda: traj.verify(_gap)))
shutil.rmtree(_tmp, ignore_errors=True)


print()
print("--- the recording program's pair, as text: convert, tie, refuse " + "-" * 9)
# examples/simion/pyrometer_hs1.lua v3 writes a flight twice: the recording
# (one row per collision, pre-collision velocity) and pyrometer_ts.txt (one
# row at the first step ending at or past each tick of dt). A synthetic
# flight written the way the program writes it -- step by step, HS1's
# collision at a step's end with probability 1/20 -- then converted through
# the public path. The texts are what is tested: the reader that would
# de-weight a time stream as collisions must refuse it, and two texts from
# different flights must not become a pair.
_tmp = tempfile.mkdtemp(prefix="pyrometer-text-pair-")
with open(os.path.join(pyrometer.ROOT, "examples", "simion",
                       "pyrometer_hs1.lua"), encoding="utf-8") as _fh:
    _lua_v3 = _fh.read()


def _lua_string(name):
    """A Lua `local NAME = "..." .. "..."` constant, concatenated."""
    m = re.search(r'(?s)local {} = (".*?")\n(?!\s*\.\.)'.format(name),
                  _lua_v3)
    return "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', m.group(1))) if m \
        else None


_TS_COLS = tuple(_lua_string("TS_COLUMNS").split(","))
check_true("the program's time-stream columns are TIMESTEP_EXTRAS, its "
           "sample rule traj.SAMPLE_RULE",
           set(_TS_COLS) == set(traj.TIMESTEP_EXTRAS)
           and _lua_string("SAMPLE_RULE") == traj.SAMPLE_RULE)
check_true("the program opens its time stream with traj.TIME_STREAM_LINE "
           "and prints traj.PROGRAM_LINE",
           '"{}"'.format(traj.TIME_STREAM_LINE) in _lua_v3
           and '"{}"'.format(traj.PROGRAM_LINE) in _lua_v3)
_SIMION_HDR = ("Ion N", "TOF", "Mass", "Charge", "X", "Y", "Z", "Vx", "Vy",
               "Vz", "E", "dE/dx", "dE/dy", "dE/dz")
_HS1 = {"_gas_mass_amu": 28, "_temperature_k": 298.15, "_random_seed": 7}


def _flight(stem, label, t_end=60.0, dt=0.05, hs1=_HS1, say_ts=True):
    """Write `stem`.txt (the recording) and `stem`.ts.txt (the time
    stream) as pyrometer_hs1.lua v3 does, for one synthetic flight."""
    g = rng.stream("check-public text pair " + label)
    rec = ["Begin Next Fly'm", "pyrometer_hs1: " + json.dumps(dict(
        {"condition": {"m_da": 1060, "row_is": "collision",
                       "recording_side": "pre"}, "hs1": hs1},
        **({"time_stream": {"dt_us": dt, "file": "pyrometer_ts.txt"}}
           if say_ts else {}))),
        ",".join('"{}"'.format(h) for h in _SIMION_HDR)]
    ts = ["pyrometer_hs1_ts: " + json.dumps(
        {"condition": {"row_is": "timestep", "recording_side": "pre",
                       "dt_us": dt, "sample_rule": traj.SAMPLE_RULE},
         "hs1": hs1}),
        ",".join('"{}"'.format(h) for h in _SIMION_HDR + _TS_COLS)]
    t, k, v = 0.0, 0, g.normal(0.0, 0.3, 3)
    first = True
    while t < t_end:
        # SIMION's first step at launch speed is long, then HS1 caps them.
        t += 0.76 if first else g.uniform(0.002, 0.003)
        first = False
        hit = g.random() < 0.05
        row = "1,{:g},1060,2,0,0,0,{:g},{:g},{:g},0,0,0,0".format(t, *v)
        if hit:
            rec.append(row)
        if t >= k * dt:
            last = max(k, int(np.floor(t / dt)))
            ts.append(row + ",{},{},{},{!r}".format(k, last - k + 1,
                                                     int(hit), t))
            k = last + 1
        if hit:
            v = g.normal(0.0, 0.3, 3)
    for name, lines in ((stem + ".txt", rec), (stem + ".ts.txt", ts)):
        with open(os.path.join(_tmp, name), "w", encoding="utf-8",
                  newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")
    return os.path.join(_tmp, stem + ".txt"), os.path.join(_tmp,
                                                          stem + ".ts.txt")


_ra, _sa = _flight("flight-a", "a")
_rb, _sb = _flight("flight-b", "b")
_msg = _mismatch(lambda: traj.read_simion_text(_sa))
check_true("read_simion_text refuses a time stream's text, naming it",
           _msg is not None and "flight-a.ts.txt" in _msg)
check_true("batch.read_window and from_simion_text refuse it too",
           _mismatch(lambda: _batch.read_window(_sa, 0.0, 60.0)) is not None
           and _mismatch(lambda: traj.from_simion_text(
               _sa, os.path.join(_tmp, "ts-alone.parquet"))) is not None)
_pc = os.path.join(_tmp, "flight-a.parquet")
_pc2, _pt = traj.from_simion_pair(
    _ra, _sa, _pc, condition={"ion": "bradykinin", "guard_V": 35},
    workbench={"axes": "synthetic"})
_vp = traj.verify_pair(_pt, recording=_ra, time_stream=_sa)
_tkr = _vp["timestep"]["ticks"]
check_true("a recording and its time stream convert to a tied pair that "
           "verifies against both texts",
           _pc2 == _pc and os.path.basename(_pt) == "flight-a.timestep.parquet"
           and traj.pair(_pc) == (_pc, _pt)
           and _vp["collision"]["source_checked"]
           and _vp["timestep"]["source_checked"] and _tkr["rule_checked"])
_fl = _data.open_flight(_pc)
_hdr_t, _txt_t, _ = traj.read_time_stream_text(_sa)
check_true("the time stream covers every tick from 0 to the flight's end, "
           "the long first step as many",
           _tkr["first_tick"] == 0
           and _tkr["ticks_total"] == int(np.floor(
               _txt_t["tof_full"][-1] / 0.05)) + 1
           and _txt_t["ticks"][0] == 16 and _tkr["max_ticks_per_row"] == 16)
check_true("open_flight reads both, flight_id the stem, time rows at "
           "their own weights",
           _fl.flight_id == "flight-a" and _fl.timestep is not None
           and np.array_equal(_fl.timestep[2], _txt_t["ticks"]))
_names_before = set(os.listdir(_tmp))
_pm_txt = {
    "two flights' texts": lambda: traj.from_simion_pair(
        _ra, _sb, os.path.join(_tmp, "mixed.parquet")),
    "a recording whose program wrote no time stream": lambda:
        traj.from_simion_pair(*_flight("no-ts", "c", say_ts=False),
                              os.path.join(_tmp, "no-ts.parquet")),
    "different HS1 settings": lambda: traj.from_simion_pair(
        _ra, _flight("other-hs1", "a", hs1=dict(_HS1, _random_seed=8))[1],
        os.path.join(_tmp, "hs1.parquet")),
}
for _k, _f in _pm_txt.items():
    check_true("from_simion_pair refuses {} (PairMismatch)".format(_k),
               _refuses(_f, traj.PairMismatch))
check_true("a refused pair leaves no file behind",
           not any(n.endswith(".parquet")
                   for n in set(os.listdir(_tmp)) - _names_before))


def _edited(src, name, edit):
    """`src` with the data row at line `edit[0]` replaced by `edit[1](row)`."""
    with open(src, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    i, fn = edit
    lines[i:i + 1] = fn(lines[i])
    dst = os.path.join(_tmp, name)
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return dst


def _bump_ticks(row):
    f = row.split(",")
    f[15] = str(int(f[15]) + 1)
    return [",".join(f)]


check_true("from_simion_pair refuses a time stream missing a row",
           _refuses(lambda: traj.from_simion_pair(
               _ra, _edited(_sa, "lost.ts.txt", (40, lambda r: [])),
               os.path.join(_tmp, "lost.parquet"))))
check_true("...and one whose row covers a tick its step did not reach",
           _refuses(lambda: traj.from_simion_pair(
               _ra, _edited(_sa, "over.ts.txt", (len(_txt_t["tof"]) + 1,
                                                  _bump_ticks)),
               os.path.join(_tmp, "over.parquet"))))
import contextlib as _ctx
import importlib.util as _ilu
import io as _io
_spec = _ilu.spec_from_file_location(
    "simion_to_parquet", os.path.join(pyrometer.ROOT, "tools",
                                      "simion_to_parquet.py"))
_s2p = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_s2p)


def _s2p_run(*argv):
    out = _io.StringIO()
    with _ctx.redirect_stdout(out), _ctx.redirect_stderr(out):
        rc = _s2p.main(list(argv))
    return rc, out.getvalue()


_d2 = tempfile.mkdtemp(dir=_tmp)
for _f in (_rb, _sb):
    shutil.copy(_f, _d2)
_rc1, _out1 = _s2p_run(_d2, "--glob", "*.txt")
check_true("the converter finds <stem>.ts.txt beside its recording, skips "
           "it as a source, and writes the pair",
           _rc1 == 0 and "1 file(s) OK" in _out1
           and "tied to its recording" in _out1
           and sorted(n for n in os.listdir(_d2) if n.endswith(".parquet"))
           == ["flight-b.parquet", "flight-b.timestep.parquet"])
_rc2, _out2 = _s2p_run(os.path.join(_d2, "flight-b.txt"), "--verify-only")
os.remove(os.path.join(_d2, "flight-b.ts.txt"))
_rc3, _out3 = _s2p_run(os.path.join(_d2, "flight-b.txt"), "--overwrite")
_rc4, _ = _s2p_run(os.path.join(_d2, "flight-b.txt"), "--overwrite",
                   "--no-time-stream")
check_true("--verify-only re-checks the pair; a recording whose time "
           "stream is missing is refused unless --no-time-stream",
           _rc2 == 0 and _rc3 == 1 and "--time-stream" in _out3
           and _rc4 == 0)
shutil.rmtree(_tmp, ignore_errors=True)


print()
print("--- UIMF format: a data-free round trip " + "-" * 33)
# Build a UIMF file from a seeded synthetic spectrum and read it back through
# pyrometer.uimf. No instrument data involved: the point is that the *decode*
# is pinned, because a reading that puts every intensity at the wrong bin
# still reproduces NonZeroCount, BPI and TIC -- those are blind to position.
# So the encoder here deliberately writes the legacy clamp marker (a run of
# zeros longer than 32768, split as -32768, 0, -rest), and the checks below
# separate the two readings of it.
_tmp = tempfile.mkdtemp(prefix="pyrometer-uimf-")
_g = rng.stream("check-public-uimf")
_NBINS, _BINW = 114688, 1.0
_SLOPE, _ICEPT = 0.738123, 0.07690495
_TOFLEN = 129003.921568627
_NSCANS = 64


def _rlze_encode(spec):
    """Spectrum -> legacy run-length-zero-encoded int32, clamping at 32768."""
    out, zeros = [], 0
    for _v in spec:
        if _v == 0:
            zeros += 1
            continue
        while zeros > 32768:
            out += [-32768, 0]          # the legacy clamp marker pair
            zeros -= 32768
        if zeros:
            out.append(-zeros)
            zeros = 0
        out.append(int(_v))
    return np.array(out, dtype="<i4")


def _lzf_literal(raw):
    """Valid LZF using literal runs only -- a control byte < 32 means the next
    ctrl+1 bytes are literal, so no compressor is needed to write a legal
    stream the decompressor must handle."""
    out = bytearray()
    for _i in range(0, len(raw), 32):
        _chunk = raw[_i:_i + 32]
        out.append(len(_chunk) - 1)
        out += _chunk
    return bytes(out)


def _write_uimf(path, spectra, legacy_only=False):
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE Frame_Scans (FrameNum INTEGER NOT NULL, "
                "ScanNum SMALLINT NOT NULL, NonZeroCount INTEGER NOT NULL, "
                "BPI INTEGER NOT NULL, BPI_MZ DOUBLE NOT NULL, "
                "TIC INTEGER NOT NULL, Intensities BLOB)")
    con.execute("CREATE TABLE Global_Parameters (DateStarted TEXT, "
                "NumFrames INTEGER NOT NULL, BinWidth DOUBLE NOT NULL, "
                "Bins INTEGER NOT NULL, Instrument_Name TEXT)")
    con.execute("INSERT INTO Global_Parameters VALUES (?,?,?,?,?)",
                ("1/1/2026 00:00:00 AM", 1, _BINW, _NBINS, "SYNTHETIC"))
    con.execute("CREATE TABLE Frame_Parameters (FrameNum INTEGER PRIMARY KEY, "
                "Scans INTEGER, AverageTOFLength DOUBLE NOT NULL, "
                "CalibrationSlope DOUBLE, CalibrationIntercept DOUBLE)")
    con.execute("INSERT INTO Frame_Parameters VALUES (?,?,?,?,?)",
                (1, _NSCANS, _TOFLEN, _SLOPE, _ICEPT))
    if not legacy_only:
        con.execute("CREATE TABLE Global_Params (ParamID INTEGER NOT NULL, "
                    "ParamName TEXT NOT NULL, ParamValue TEXT, "
                    "ParamDataType TEXT NOT NULL, ParamDescription TEXT NULL)")
        con.executemany(
            "INSERT INTO Global_Params VALUES (?,?,?,?,NULL)",
            [(1, "InstrumentName", "SYNTHETIC", "System.String"),
             (5, "BinWidth", repr(_BINW), "System.Double"),
             (6, "Bins", str(_NBINS), "System.Int32"),
             (2, "DateStarted", "1/1/2026 00:00:00 AM", "System.String")])
        con.execute("CREATE TABLE Frame_Param_Keys (ParamID INTEGER NOT NULL, "
                    "ParamName TEXT NOT NULL, ParamDataType TEXT NOT NULL, "
                    "ParamDescription TEXT NULL)")
        con.execute("CREATE TABLE Frame_Params (FrameNum INTEGER NOT NULL, "
                    "ParamID INTEGER NOT NULL, ParamValue TEXT)")
        _keys = [(7, "Scans", str(_NSCANS)), (11, "AverageTOFLength", repr(_TOFLEN)),
                 (12, "CalibrationSlope", repr(_SLOPE)),
                 (13, "CalibrationIntercept", repr(_ICEPT))]
        con.executemany("INSERT INTO Frame_Param_Keys VALUES (?,?,'System.Double',NULL)",
                        [(pid, nm) for pid, nm, _ in _keys])
        con.executemany("INSERT INTO Frame_Params VALUES (1,?,?)",
                        [(pid, val) for pid, _, val in _keys])
    _cal = uimf.MzCalibrator(_SLOPE / 1e4, _ICEPT * 1e4, _BINW)
    for _scan, _spec in spectra.items():
        _blob = _lzf_literal(_rlze_encode(_spec).tobytes())
        _nz = int((_spec != 0).sum())
        _bpi = int(_spec.max())
        _bpi_mz = float(_cal.bin_to_mz(int(np.argmax(_spec))))
        con.execute("INSERT INTO Frame_Scans VALUES (1,?,?,?,?,?,?)",
                    (_scan, _nz, _bpi, _bpi_mz, int(_spec.sum()), _blob))
    con.commit()
    con.close()


# Peaks placed above bin 32768 so a clamped leading run precedes them, which
# is exactly the case the two readings disagree about.
_PEAK_BINS = [33200, 40821, 45010]
_truth = {}
for _s in range(6, _NSCANS, 8):
    _spec = np.zeros(_NBINS, dtype=np.int64)
    for _b in _PEAK_BINS:
        _w = _g.integers(1, 4)
        _spec[_b - _w:_b + _w + 1] = _g.integers(1, 5000, 2 * _w + 1)
    _truth[_s] = _spec

_path = os.path.join(_tmp, "synthetic.uimf")
_write_uimf(_path, _truth)
_clamp_truth = _truth  # the runs section decodes it through mainspring

with uimf.UimfFile(_path) as _f:
    check_true("global and frame parameters read (key-value preferred)",
               _f.bins == _NBINS and _f.instrument == "SYNTHETIC"
               and _f.frame_numbers == [1])
    _mz, _summed = _f.summed_spectrum(zero_marker=uimf.ZERO_STRUCTURAL)
    _want_sum = np.sum(list(_truth.values()), axis=0)
    check_true("decode round-trips every scan to the exact input spectrum",
               np.array_equal(_summed, _want_sum))

    # Position, the part NonZeroCount/BPI/TIC cannot see. One clamp precedes
    # every peak here, so the counted reading must sit exactly one bin high.
    _rows = dict((_r[0], _r[1:]) for _r in sqlite3.connect(_path).execute(
        "SELECT ScanNum, NonZeroCount, BPI, TIC, BPI_MZ FROM Frame_Scans"))
    _pos_ok, _field_ok, _shift_ok = True, True, True
    for _scan, _b, _i in _f.iter_scans(zero_marker=uimf.ZERO_STRUCTURAL):
        _nz, _bpi, _tic, _bpimz = _rows[_scan]
        _field_ok &= (_i.size == _nz and int(_i.max()) == _bpi
                      and int(_i.sum()) == _tic)
        _pos_ok &= np.array_equal(np.flatnonzero(_truth[_scan]), _b)
    _spurious_ok = True
    for _scan, _b, _i in _f.iter_scans(zero_marker=uimf.ZERO_COUNTED):
        # One clamp precedes all three peaks here, so every real intensity
        # moves up exactly one bin -- and the marker itself becomes a point of
        # intensity zero, which is what inflates a total when the caller adds
        # one count per stored point.
        _real = _i != 0
        _shift_ok &= np.array_equal(_b[_real], np.flatnonzero(_truth[_scan]) + 1)
        _spurious_ok &= int((~_real).sum()) == 1
    check_true("writer's NonZeroCount, BPI and TIC all reproduce", _field_ok)
    check_true("structural reading puts every intensity at its true bin", _pos_ok)
    check_true("counted reading is one bin high per clamp, as documented",
               _shift_ok)
    check_true("counted reading emits the clamp marker as a spurious zero point",
               _spurious_ok)

    # The calibration, against the BPI_MZ written from the true peak bin.
    _cal_ok = True
    for _scan, _b, _i in _f.iter_scans():
        _cal_ok &= np.isclose(_f.calibrator(1).bin_to_mz(_b[int(np.argmax(_i))]),
                              _rows[_scan][3], rtol=1e-12)
    check_true("bin -> m/z reproduces the stored BPI_MZ", _cal_ok)
    _probe = np.array([300.0, 531.3, 904.45, 1100.0])
    check_true("m/z -> bin -> m/z round-trips",
               np.allclose(_f.calibrator(1).bin_to_mz(
                   _f.calibrator(1).mz_to_bin(_probe)), _probe))

    # Window integration and binning against the truth, computed independently.
    _lo, _hi = float(_mz[_PEAK_BINS[1] - 3]), float(_mz[_PEAK_BINS[1] + 3])
    _in_window = _want_sum[(_mz >= _lo) & (_mz <= _hi)].sum()
    check("m/z window integrates to the synthesized intensity",
          _f.window_intensity(_lo, _hi), float(_in_window), 0.0)
    _npts = sum(int(((_mz[np.flatnonzero(_s2)] >= _lo)
                     & (_mz[np.flatnonzero(_s2)] <= _hi)).sum())
                for _s2 in _truth.values())
    check("per-point offset adds exactly one count per stored point",
          _f.window_intensity(_lo, _hi, per_point_offset=1),
          float(_in_window + _npts), 0.0)
    _c, _acc = _f.binned_spectrum(500.0, 1000.0, 0.1)
    _grid_truth = _want_sum[(_mz >= 500.0 - 0.05) & (_mz < 1000.0 - 0.05)].sum()
    check("binned spectrum conserves intensity over its range",
          float(_acc.sum()), float(_grid_truth), 0.0)

    # Arrival-time profile: uniform over declared scans, peaks where written.
    _t, _prof = _f.arrival_time_profile(_lo, _hi)
    check_true("arrival-time axis spans every declared scan",
               _prof.size == _NSCANS and np.isclose(
                   _t[1] - _t[0], _TOFLEN * 1e-6))
    check_true("arrival-time profile is non-zero exactly at the written scans",
               set(np.flatnonzero(_prof)) == set(_truth))

# Fallback to the legacy table generation, and the actionable errors.
_legacy = os.path.join(_tmp, "legacy.uimf")
_write_uimf(_legacy, _truth, legacy_only=True)
with uimf.UimfFile(_legacy) as _f:
    _mz2, _summed2 = _f.summed_spectrum()
    check_true("legacy-only Global_Parameters/Frame_Parameters still read",
               np.array_equal(_summed2, _want_sum))
check_true("a missing file raises UimfError, not sqlite3/OSError",
           _refuses(lambda: uimf.UimfFile(os.path.join(_tmp, "nope.uimf")),
                    uimf.UimfError))
check_true("a SQLite file that is not a UIMF raises UimfError",
           _refuses(lambda: uimf.UimfFile(_plain_parquet(_tmp)),
                    uimf.UimfError))
check_true("an unknown zero_marker is refused rather than guessed",
           _refuses(lambda: uimf.decode_rlze(np.array([-5, 3], "<i4"), "whatever"),
                    uimf.UimfError))
shutil.rmtree(_tmp, ignore_errors=True)


print()
print("--- clockwork runs: pyrometer.runs over mainspring " + "-" * 22)
# The optional reader. Without the `clockwork` extra this checks only that the
# module imports and that opening a run says what to install. With it, a
# synthetic raw + summed pair is written by mainspring's own UimfWriter --
# WAL mode, completion markers, a client method block -- and read back.
from pyrometer import runs

try:
    import mainspring.uimf as _mu
except ImportError:
    _mu = None
check_true("pyrometer.runs imports with or without mainspring", True)

if _mu is None:
    check_true("without mainspring, open_run names the extra to install",
               _refuses(lambda: runs.open_run("x.summed.uimf"), runs.RunError))
    check_true("without mainspring, smoothing a profile names the extra too",
               _refuses(lambda: runs.smooth_profile(None, sigma_ms=1.0), runs.RunError))
    check_true("window_sum needs no mainspring: it reads an array",
               runs.window_sum(np.array([1.0, 2.0, 4.0]), (1, 5)) == 6.0)
    SKIPPED.append("clockwork run round trip skipped -- needs the clockwork "
                   "extra (uv sync --extra clockwork)")
else:
    import hashlib
    import mainspring.analysis as _ma
    from mainspring.uimf.writer import ParamDef
    _tmp = tempfile.mkdtemp(prefix="pyrometer-runs-")
    _g = rng.stream("check-public-runs")
    _RB, _RW = 8192, 0.5
    _RSLOPE, _RICEPT, _RTOF = 0.738088, 0.056167, 62000.0
    _RSCANS, _NREP = 16, 3
    _METHOD = 'schema_version = 2\n[metadata]\nname = "synthetic"\n'

    # One repetition = a few occupied scans of sparse points. Repetition 1
    # carries one literal zero point, which mainspring writes into the stream
    # and does not return as a point -- the stored-point convention below.
    _reps = {}
    for _k in range(1, _NREP + 1):
        _sc = {}
        for _s in (2, 7, 11):
            _b = np.sort(_g.choice(np.arange(5000, _RB), 12, replace=False))
            _sc[_s] = (_b, _g.integers(1, 3000, _b.size).astype(np.int32))
        _reps[_k] = _sc
    _zb = _reps[1][7][0][0]
    _reps[1][7][1][0] = 0

    def _dense(scans):
        acc = np.zeros(_RB, dtype=np.int64)
        for _b, _v in scans.values():
            np.add.at(acc, _b, _v.astype(np.int64))
        return acc

    _truth = sum(_dense(_r) for _r in _reps.values())

    def _write_run(stem, *, method_hash=None, mark_rep=None, stamp=True):
        """A synthetic clockwork raw + summed pair; returns the raw path."""
        h = method_hash or hashlib.sha256(_METHOD.encode("utf-8")).hexdigest()
        extra = {ParamDef(2001, "ClockworkMethodHash", "System.String"): h,
                 ParamDef(2002, "ClockworkMethodText", "System.String"): _METHOD,
                 ParamDef(2003, "ClockworkVersion", "System.String"): "0.0.0",
                 ParamDef(2005, "ClockworkChannelOffset", "System.Double"): -0.25,
                 ParamDef(2006, "ClockworkFullScale", "System.Double"): 0.5,
                 ParamDef(2007, "ClockworkInverted", "System.Int32"): 1}
        gs = _mu.GlobalSpec(bins=_RB, bin_width_ns=_RW, instrument_name="SYNTHETIC",
                            time_offset_ns=2000, detector_bits=14, extra=extra)
        raw = os.path.join(_tmp, stem + ".uimf")
        summed = os.path.join(_tmp, stem + _mu.SUMMED_SUFFIX)
        common = dict(scans=_RSCANS, calibration_slope=_RSLOPE,
                      calibration_intercept=_RICEPT, average_tof_length_ns=_RTOF,
                      method_frame=1, repetitions=_NREP)
        with _mu.UimfWriter(raw, gs) as w:
            for _k, _sc in _reps.items():
                fr = w.add_frame(_mu.FrameSpec(repetition=_k, **common))
                w.write_scans(fr, [(s, b.astype(np.int64), v)
                                   for s, (b, v) in sorted(_sc.items())])
                if _k != mark_rep:
                    w.finalise_frame(fr)
        with _mu.UimfWriter(summed, gs) as w:
            fr = w.add_frame(_mu.FrameSpec(accumulations=_NREP, **common))
            per_scan = {}
            for _sc in _reps.values():
                for s, (b, v) in _sc.items():
                    a = per_scan.setdefault(s, np.zeros(_RB, np.int64))
                    np.add.at(a, b, v.astype(np.int64))
            w.write_scans(fr, [(s, np.flatnonzero(a), a[a != 0].astype(np.int32))
                               for s, a in sorted(per_scan.items())])
            w.finalise_frame(fr)
        if not stamp:
            for p in (raw, summed):
                con = sqlite3.connect(p)
                con.execute("DELETE FROM Global_Params WHERE ParamName = ?",
                            (_mu.WRITER_STAMP,))
                con.commit()
                con.close()
        return raw

    _raw = _write_run("good")
    _listing = sorted(os.listdir(_tmp))
    with runs.open_run(_raw) as _run:
        _p = _run.provenance
        check_true("summed spectrum round-trips at every native TOF bin",
                   np.array_equal(_run.summed_bins(), _truth))
        check_true("the repetitions sum to the summed file, bin for bin",
                   np.array_equal(_run.sum_repetitions(), _truth))
        _rep_ok = list(_run.repetition_frames()) == [1, 2, 3]
        for _k in _reps:
            _sfk = _run.repetition(_k)
            _d = np.zeros(_RB, dtype=np.int64)
            np.add.at(_d, _sfk.bin_index, _sfk.intensity.astype(np.int64))
            _rep_ok &= np.array_equal(_d, _dense(_reps[_k]))
        check_true("each repetition reads back as written, in repetition order",
                   _rep_ok)
        check_true("the literal zero is not a stored point",
                   _zb not in set(_run.repetition(1).bin_index.tolist()))
        # The m/z axis is pyrometer.uimf's MzCalibrator above the intercept
        # clamp (UIMF-Library's two constructions of the same parabola).
        _cal = uimf.MzCalibrator(_RSLOPE / 1e4, _RICEPT * 1e4, _RW)
        _above = np.arange(1000, _RB)
        check_true("m/z axis equals pyrometer.uimf's calibrator above the clamp",
                   np.allclose(_run.mz_axis()[_above], _cal.bin_to_mz(_above),
                               rtol=1e-13, atol=0))
        # The synthetic points sit at bins 5000-8191, m/z 3.25-8.89 here; the
        # grid starts inside them so its lowest-edge rule is exercised too.
        _lo_mz, _hi_mz, _w = 4.0, 9.0, 0.01
        _c, _acc = _run.binned_spectrum(_lo_mz, _hi_mz, _w, per_point_offset=0)
        _mzb = _run.mz_axis()
        _in = (_mzb >= _c[0] + _w / 2) & (_mzb < _c[-1] + _w / 2)  # bin_points
        check_true("the binned-spectrum window holds signal (not a vacuous check)",
                   _truth[_in].sum() > 0 and _truth[~_in].sum() > 0)
        check("binned spectrum conserves intensity over its range",
              float(_acc.sum()), float(_truth[_in].sum()), 0.0)
        _sf = _run.summed_frame()
        _npts = int(_in[_sf.bin_index].sum())
        _c1, _acc1 = _run.binned_spectrum(_lo_mz, _hi_mz, _w, per_point_offset=1)
        check("per-point offset adds one count per stored (non-zero) point",
              float(_acc1.sum()), float(_truth[_in].sum() + _npts), 0.0)
        check_true("binned_spectrum has no default per_point_offset",
                   _refuses(lambda: _run.binned_spectrum(4.0, 9.0, 0.01),
                            TypeError))
        # The arrival-profile layer (mainspring.analysis, 1.15.0): an m/z
        # window's intensity per scan, summed over the repetitions named.
        # The truth is built here from the synthetic points through
        # pyrometer.uimf's calibrator, scan by scan, with nothing shared
        # with the reader but the window's edges.
        _plo, _phi = 4.5, 7.5
        _pw = (_cal.bin_to_mz(np.arange(_RB)) >= _plo) & \
              (_cal.bin_to_mz(np.arange(_RB)) <= _phi)

        def _truth_profile(reps):
            prof = np.zeros(_RSCANS)
            for k in reps:
                for s, (b, v) in _reps[k].items():
                    prof[s] += v[_pw[b]].sum()
            return prof

        _all = _run.arrival_profile((_plo, _phi), [1, 2, 3])
        check_true("the window holds signal in more than one scan and leaves some out",
                   _truth_profile([1, 2, 3]).sum() > 0
                   and (_truth_profile([1, 2, 3]) > 0).sum() > 1
                   and _truth_profile([1, 2, 3]).sum() < _truth[_pw].sum() + 1
                   and _truth[~_pw].sum() > 0)
        check_true("arrival_profile over every repetition equals the truth, scan "
                   "by scan, bit for bit",
                   np.array_equal(_all.values, _truth_profile([1, 2, 3]))
                   and _all.values.size == _RSCANS)
        check_true("arrival_profile over one repetition is that repetition's",
                   np.array_equal(_run.arrival_profile((_plo, _phi), [2]).values,
                                  _truth_profile([2])))
        check_true("the repetitions' profiles sum to the summed file's, bit for bit",
                   np.array_equal(_run.summed_arrival_profile((_plo, _phi)).values,
                                  _all.values))
        check_true("a profile carries the scan tick in ms and the frames summed",
                   _all.tick_ms == _RTOF * 1e-6 and _all.frames == (1, 2, 3)
                   and not _all.values.flags.writeable)
        check_true("the frames summed are the ones named: no default repetition set",
                   _refuses(lambda: _run.arrival_profile((_plo, _phi)), TypeError)
                   and _refuses(lambda: _run.arrival_profile((_plo, _phi), []),
                                runs.RunError)
                   and _refuses(lambda: _run.arrival_profile((_plo, _phi), [1, 9]),
                                runs.RunError))
        # window_sum: a channel's sum inside its arrival window, ends included,
        # clipped to the profile, refused in the wrong order.
        _tp = _truth_profile([1, 2, 3])
        check("window_sum includes both ends of the scan window",
              runs.window_sum(_all, (2, 7)), float(_tp[2:8].sum()), 0.0)
        check("window_sum over the whole axis is the window's total",
              runs.window_sum(_all, (0, _RSCANS - 1)), float(_tp.sum()), 0.0)
        check("a window past the ends is clipped to the profile",
              runs.window_sum(_all, (-50, 500)), float(_tp.sum()), 0.0)
        check("a window wholly outside the profile sums to zero",
              runs.window_sum(_all, (100, 200)), 0.0, 0.0)
        check_true("a window in the wrong order is refused",
                   _refuses(lambda: runs.window_sum(_all, (7, 2)), ValueError))
        # smooth_profile and arrival_statistics: mainspring's smoother and
        # statistics, the width and the floor required at every call. On a
        # Gaussian of known width the statistics read mainspring's values.
        _gs, _gc = 12.0, 300
        _gx = np.arange(1000, dtype=float)
        _gauss = _ma.ScanProfile(values=np.exp(-0.5 * ((_gx - _gc) / _gs) ** 2),
                                 tick_ms=0.062, frames=(1,))
        _st = runs.arrival_statistics(_gauss, sigma_ms=0.062, maxima_fraction=0.5)
        check("centroid of a Gaussian profile (scans)", _st["centroid_scans"], _gc, 0.01)
        check("median of a Gaussian profile (scans)", _st["median_scans"], _gc, 1.0)
        check("fwhm of a Gaussian profile (scans), 2.355 sigma after a 1-scan smooth",
              _st["fwhm_scans"], 2.3548 * np.hypot(_gs, 1.0), 0.05)
        check("rise_10_90 of a Gaussian flank (scans), 1.6869 sigma",
              _st["rise_10_90_scans"], 1.6869 * np.hypot(_gs, 1.0), 0.05)
        check_true("one local maximum, at the peak, and the ms values are scans times "
                   "the tick",
                   _st["local_maxima_scans"] == [float(_gc)]
                   and _st["local_maxima_ms"] == [_gc * 0.062]
                   and _st["centroid_ms"] == _st["centroid_scans"] * 0.062
                   and _st["fwhm_ms"] == _st["fwhm_scans"] * 0.062)
        check_true("the statistics carry the width and the floor they were read at",
                   _st["sigma_ms"] == 0.062 and _st["tick_ms"] == 0.062
                   and _st["maxima_fraction"] == 0.5 and _st["frames"] == [1])
        check_true("no default width, no default floor: sigma_ms and maxima_fraction "
                   "are required",
                   _refuses(lambda: runs.smooth_profile(_gauss), TypeError)
                   and _refuses(lambda: runs.arrival_statistics(_gauss, sigma_ms=1.0),
                                TypeError)
                   and _refuses(lambda: runs.arrival_statistics(_gauss,
                                                                maxima_fraction=0.5),
                                TypeError)
                   and _refuses(lambda: runs.arrival_statistics(_gauss, 1.0, 0.5),
                                TypeError))
        _sm = runs.smooth_profile(_gauss, sigma_ms=0.062 * 4)
        check("smoothing preserves the area away from the ends",
              float(_sm.values.sum()), float(_gauss.values.sum()), 1e-9)
        check_true("smoothing keeps the tick and the frames, and widens the peak",
                   _sm.tick_ms == 0.062 and _sm.frames == (1,)
                   and _ma.fwhm(_sm.values) > _ma.fwhm(_gauss.values))
        check_true("an empty profile reads None for every statistic",
                   all(runs.arrival_statistics(
                       _ma.ScanProfile(values=np.zeros(50), tick_ms=0.062, frames=(1,)),
                       sigma_ms=0.1, maxima_fraction=0.5)[k] is None
                       for k in ("centroid_scans", "fwhm_ms", "median_scans",
                                 "rise_10_90_ms", "local_maxima_scans")))
        check_true("provenance carries the method, its hash, and the digitizer",
                   _p.method == {"schema_version": 2,
                                 "metadata": {"name": "synthetic"}}
                   and _p.method_hash == hashlib.sha256(
                       _METHOD.encode("utf-8")).hexdigest()
                   and _p.detector_bits == 14 and _p.full_scale_v == 0.5
                   and _p.channel_offset_v == -0.25 and _p.inverted is True
                   and _p.writer.startswith("mainspring"))
        check_true("provenance carries the axes, the run shape and the files' "
                   "hashes",
                   _p.bins == _RB and _p.bin_width_ns == _RW
                   and _p.time_offset_ns == 2000
                   and _p.calibration_slope == _RSLOPE
                   and _p.calibration_intercept == _RICEPT
                   and _p.pusher_period_ns == _RTOF and _p.scans == _RSCANS
                   and _p.accumulations == _NREP and _p.repetitions == _NREP
                   and _p.raw_frames == _NREP
                   and _p.raw_sha256 == hashlib.sha256(
                       open(_raw, "rb").read()).hexdigest()
                   and len(_p.summed_sha256) == 64
                   and "method" not in _p.as_dict())
    check_true("the source folder is untouched: no -wal/-shm beside the files",
               sorted(os.listdir(_tmp)) == _listing)
    check_true("a closed run refuses its accessors",
               _refuses(_run.summed_bins, runs.RunError))
    with runs.open_run(_raw[:-len(".uimf")] + _mu.SUMMED_SUFFIX) as _run2:
        check_true("a run opens from its summed path too, raw found beside it",
                   _run2.provenance.raw_path == os.path.abspath(_raw))
        # A file that moves after open is no longer the hashed run: the next
        # read is refused (mainspring's `changed`), not silently re-read.
        _st = os.stat(_raw)
        os.utime(_raw, ns=(_st.st_atime_ns, _st.st_mtime_ns + 10**10))
        try:
            _run2.repetition(1)
            _why = ""
        except runs.RunError as _e:
            _why = str(_e)
        os.utime(_raw, ns=(_st.st_atime_ns, _st.st_mtime_ns))
        check_true("a file changed after open is refused on the next read, with its reason",
                   "(changed)" in _why)

    # The refusals: each is a RunError.
    with open(_raw + "-wal", "wb") as _fh:
        _fh.write(b"\0" * 32)
    check_true("a run with a hot write-ahead log is refused",
               _refuses(lambda: runs.open_run(_raw), runs.RunError))
    os.remove(_raw + "-wal")
    check_true("a frame without its completion marker is refused",
               _refuses(lambda: runs.open_run(_write_run("open", mark_rep=2)),
                        runs.RunError))
    check_true("a method text that does not hash to its stored hash is refused",
               _refuses(lambda: runs.open_run(_write_run("bad", method_hash="0" * 64)),
                        runs.RunError))
    check_true("a file mainspring did not write is refused",
               _refuses(lambda: runs.open_run(_write_run("foreign", stamp=False)),
                        runs.RunError))
    _write_run("incomplete")
    _inc = os.path.join(_tmp, "incomplete.summed.uimf")
    _con = sqlite3.connect(_inc)
    # What the writer says from create until a run reports how it ended.
    _con.execute("INSERT INTO Global_Params SELECT MAX(ParamID) + 1, ?, ?, "
                 "'System.String', NULL FROM Global_Params",
                 (_mu.RUN_OUTCOME, _mu.OUTCOME_INCOMPLETE))
    _con.commit()
    _con.close()
    _new = sorted(os.listdir(_tmp))
    try:
        runs.open_run(_inc)
        _why = ""
    except runs.RunError as _e:
        _why = str(_e)
    # Refused by mainspring's immutable open, before pyrometer's own outcome
    # gate is reached, and nothing written beside the files.
    check_true("a run mainspring will not open immutable is refused, with its reason",
               "not readable immutable (incomplete)" in _why
               and sorted(os.listdir(_tmp)) == _new)

    # The upstream decode this module's docstring relies on: a file mainspring
    # did not write, carrying the legacy clamp marker, decodes at the true bins
    # (the UIMF-Library skip, mainspring 1.13.0) -- pyrometer.uimf's
    # ZERO_STRUCTURAL reading, checked against the same synthetic truth above.
    _pnnl = os.path.join(_tmp, "pnnl.uimf")
    _write_uimf(_pnnl, _clamp_truth)
    _sfp = _mu.UimfFile(_pnnl, immutable=True).read_frame(1)
    _scan_of = _sfp.scan_of()
    check_true("mainspring decodes an unstamped clamp-marker file at the true bins",
               all(np.array_equal(_sfp.bin_index[_scan_of == _s],
                                  np.flatnonzero(_clamp_truth[_s]))
                   and np.array_equal(_sfp.intensity[_scan_of == _s],
                                      _clamp_truth[_s][_clamp_truth[_s] != 0])
                   for _s in _clamp_truth)
               and set(np.unique(_scan_of).tolist()) == set(_clamp_truth))
    shutil.rmtree(_tmp, ignore_errors=True)


print()
print("--- the worked examples: records, and the anti-rot guard " + "-" * 16)
# examples/ is tracked, so these run in every clone with no data fetched.
# What is checked here is that the shipped *records* are intact -- the
# notebook execution below is a separate, optional check. Two examples ship:
# the 2+ file the walkthrough runs on, which carries its own tier-3
# correction, and the 1+ file the companion notebook keeps as the bimodal
# contrast.
_EX = os.path.join(pyrometer.EXAMPLE_DIR, "data")
_STEMS = ("bradykinin-2plus-35Vguard", "bradykinin-1plus-35Vguard")
_STEM = _STEMS[0]
_NB_PATHS = {
    "walkthrough": os.path.join(pyrometer.EXAMPLE_DIR,
                                "trajectory-walkthrough.ipynb"),
    "companion": os.path.join(pyrometer.EXAMPLE_DIR,
                              "reporting-companion.ipynb"),
    "tier3": os.path.join(pyrometer.EXAMPLE_DIR, "tier3-correction.ipynb"),
}
_nb_path = _NB_PATHS["walkthrough"]

for _stem in _STEMS:
    _gz = os.path.join(_EX, _stem + ".txt.gz")
    check_true("{}: the export and both sidecars are present".format(_stem),
               os.path.isfile(_gz)
               and os.path.isfile(os.path.join(_EX, _stem + ".condition.json"))
               and os.path.isfile(os.path.join(_EX, _stem + ".workbench.json")))

    # The 5 MiB refusal in .githooks/pre-commit is the one mistake in this
    # repo with no clean undo, since the history must not be rewritten. Check
    # the margin here too, so a re-generated example fails in the checker
    # rather than at the commit.
    _gz_mib = os.path.getsize(_gz) / 1048576.0
    check_true("{}: the export is under the 5 MiB pre-commit ceiling "
               "({:.2f} MiB)".format(_stem, _gz_mib), _gz_mib < 5.0)

    with open(os.path.join(_EX, _stem + ".condition.json")) as _fh:
        _cond = json.load(_fh)
    with open(os.path.join(_EX, _stem + ".workbench.json")) as _fh:
        _wb = json.load(_fh)
    check_true("{}: the condition sidecar carries the ion and the "
               "instrument".format(_stem),
               all(k in _cond for k in ("ion", "charge", "m_da", "natoms",
                                        "guard_V", "pressure_torr", "gas",
                                        "row_is", "is_sequence")))
    check_true("{}: the workbench sidecar names the axes, the row and the "
               "segments".format(_stem),
               all(k in _wb for k in ("axes", "row_is", "decimation",
                                      "segments"))
               and set(_wb["axes"]) == {"vx", "vy", "vz"})
    # The sidecars describe *this* export, so the header they imply must be
    # the header it has -- a 14-column generated-sweep export.
    _hl, _ = traj.read_simion_text(_gz)
    check_true("{}: the export is the 14-column layout the sidecars "
               "describe".format(_stem),
               len([h.strip(' "') for h in _hl.split(",")]) == 14
               and "Ion N" in _hl)

# The 2+ example's tier-3 sidecar: it loads, it is stamped with its
# diagnostics, it reduces the excess by more than its own uncertainty, it
# names where its diagnostics were read, and it sits with the store's entry
# for the same condition -- the agreement it was required to show before it
# shipped. Rewritten in the new form by task 231; its pre-change copy is
# tools/fixtures/, and it must still load to the same correction.
_side = sc.load_correction(os.path.join(_EX, _STEM + ".correction.json"))
_side_v1 = sc.load_correction(os.path.join(
    pyrometer.ROOT, "tools", "fixtures", _STEM + ".correction-v1.json"))
_st35 = sc.CORRECTIONS["BK-sweep-35V"]
check_true("both shipped 2+ sidecars name the fit this release uses, and load "
           "without a fit warning",
           _side.pseudo_atom_fit == sc.CORRECTIONS_FIT
           and _side_v1.pseudo_atom_fit == sc.CORRECTIONS_FIT
           and sc.fit_warning(_side) is None and sc.fit_warning(_side_v1) is None)
check_true("the 2+ sidecar is a stamped, storable correction with its diagnostics",
           _side.diagnostics["shape_class"] == "coherent" and _side.source
           and _side.diagnostics_warning is None
           and 0.0 < _side.sig_total < _side.f
           and T_GAS < _side.apply(600.0) < 600.0)
check_true("the 2+ sidecar records where its diagnostics were read and why "
           "the shipped file's own pool is not it",
           {"diagnostics_pool", "shipped_file"} <= set(_side.extra)
           and _side.extra["diagnostics_pool"]["flight_us"]
           > _side.extra["shipped_file"]["flight_us"]
           and _side.extra["shipped_file"]["bimodality_undetermined"] is True)
check_true("its pre-change copy (a licence block) loads to the same "
           "correction and the same diagnostics",
           _side_v1.f == _side.f and _side_v1.sig_total == _side.sig_total
           and _side_v1.diagnostics == _side.diagnostics
           and _side_v1.extra["licence_pool"] == _side.extra["diagnostics_pool"])
check_true("the 2+ sidecar agrees with the store's BK-sweep-35V within both "
           "total uncertainties (z = {:+.2f})".format(
               (_side.f - _st35.f) / np.hypot(_side.sig_total,
                                              _st35.sig_total)),
           abs(_side.f - _st35.f) <= 2.0 * np.hypot(_side.sig_total,
                                                    _st35.sig_total))
check_true("the sidecar is not a store entry: the store is unchanged by it",
           sc.correction(_side.case) is None)

# The worked measurement of the tier-3 guide: f measured again on the shipped
# 436 us flight itself. Its sidecar is the record of the numbers the guide and
# the README quote, and it agrees with the shipped correction.
_side_here = sc.load_correction(os.path.join(
    _EX, _STEM + ".this-flight.correction.json"))
_here_in = _side_here.extra["trajectory"]["inputs"]
check_true("the worked measurement's sidecar is a full-size measurement on the "
           "shipped flight's whole length, on this release's fit",
           not _side_here.toy_size and sc.fit_warning(_side_here) is None
           and _side_here.pseudo_atom_fit == sc.CORRECTIONS_FIT
           and _here_in["plateau_us"]["value"]
           == [0.0, float(_side.extra["shipped_file"]["flight_us"])]
           and _here_in["m_da"]["value"] == 1060.0
           and _here_in["drive_axis"]["value"] == 1)
check_true("it agrees with the shipped correction within both total "
           "uncertainties (z = {:+.2f})".format(
               (_side_here.f - _side.f) / np.hypot(_side_here.sig_total,
                                                   _side.sig_total)),
           abs(_side_here.f - _side.f) <= 2.0 * np.hypot(_side_here.sig_total,
                                                         _side.sig_total))
with open(os.path.join(pyrometer.ROOT, "docs", "tier3-guide.md"),
          encoding="utf-8") as _fh:
    _guide_txt = _fh.read()
with open(os.path.join(pyrometer.ROOT, "README.md"), encoding="utf-8") as _fh:
    _readme_txt = _fh.read()
_row = lambda c: "| {:.4f} | {:.4f} | {:.4f} | {:.1f} K |".format(  # noqa: E731
    c.f, c.sig_stat, c.sig_match, c.apply(717.3))
check_true("the guide's table and printed line, and the README's sentence, "
           "quote the two sidecars",
           _row(_side) in _guide_txt and _row(_side_here) in _guide_txt
           and "f = {:+.4f} (stat {:.4f}, match {:.4f})".format(
               _side_here.f, _side_here.sig_stat, _side_here.sig_match)
           in _guide_txt
           and "it gives {:.4f}, against the shipped {:.4f}".format(
               _side_here.f, _side.f) in _readme_txt)

# The anti-rot guard. The notebooks ship with outputs stripped, and this is a
# pure JSON check -- no nbformat, no git filter, no nbstripout. A notebook
# committed with execution artefacts in it fails here.
for _nb_name, _p in _NB_PATHS.items():
    with open(_p, encoding="utf-8") as _fh:
        _nb = json.load(_fh)
    _code = [c for c in _nb["cells"] if c["cell_type"] == "code"]
    _dirty = [i for i, c in enumerate(_code)
              if c.get("outputs") or c.get("execution_count") is not None]
    check_true("the {} notebook is committed with outputs stripped "
               "({} code cells, {} markdown)".format(
                   _nb_name, len(_code), len(_nb["cells"]) - len(_code)),
               not _dirty and len(_code) > 0)
    if _dirty:
        print("     cells carrying execution artefacts: {}".format(_dirty))

# The companion's tier-0 cell prints the recording bias as a difference and
# must never bind the prohibited quantity itself (lab record, task 105).
with open(_NB_PATHS["companion"], encoding="utf-8") as _fh:
    _cmp_code = "".join("".join(c["source"]) for c in json.load(_fh)["cells"]
                        if c["cell_type"] == "code")
check_true("the companion never names the prohibited tier-0 temperature in "
           "code", "T_pipe_E" not in _cmp_code)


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
    # The time-weighted-driven internal-energy MC at zero field must sit at T_GAS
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
    print("--- tier-3 measurement: the whole workflow at toy size " + "-" * 19)
    # sc.diagnose_condition -> sc.measure_correction -> Correction.to_dict ->
    # a sidecar -> sc.load_correction -> mc.resolve_tier, on a synthetic
    # coherent condition, with every run size cut to seconds (lab record,
    # task 224). The numbers mean nothing at these sizes; what is checked is
    # the protocol's structure, its refusals, the toy-size stamp, and that the
    # result travels to tier 3. The production-size re-measurement of a
    # stored entry is the lab regression's job.
    import time as _time
    _t0_toy = _time.time()
    g = rng.stream("check-public-tier3-toy")
    _vt, _tt = benchmark.record(
        benchmark.coherent_time_weighted(60_000, MI, 485.0, 0.3, g), g)
    _mk = dict(n_blocks=10, n_boot=30, n_gas=2, n_null=3)
    _lic_np = sc.diagnose_condition(_vt, _tt, M_DA, rng.stream("check-public-tier3-lic"),
                                    drive_axis=0, span_us=sc.BIMODALITY_MIN_SPAN_US,
                                    metric_kwargs=_mk)
    # the oscillator placed at the model's own crossover, omega/nu_drag = 1
    _lic_t3 = sc.diagnose_condition(_vt, _tt, M_DA, rng.stream("check-public-tier3-lic"),
                                    drive_axis=0, span_us=sc.BIMODALITY_MIN_SPAN_US,
                                    metric_kwargs=_mk, omega_rad_s=_lic_np["nu_drag_s"])
    # Until task 231 this read "is licensed"; since task 230 the record's
    # diagnostics gate nothing, and this condition fires no warning.
    check_true("the synthetic coherent condition warns of nothing, with a placement",
               _lic_t3["warning"] is None
               and abs(_lic_t3["omega_over_nu_drag"] - 1.0) < 1e-12
               and _lic_np["warning"] is None and _lic_np["omega_over_nu_drag"] is None
               and isinstance(_lic_t3, sc.ConditionRecord)
               and _retired_error(lambda: _lic_t3["licensed"])
               and _retired_error(lambda: _lic_t3["reasons"]))
    _TOY = dict(n_ens=24, n_coll=200, n_ens_tune=16, n_coll_tune=120,
                mc_ens=32, mc_steps=300, track_n=8, track_every=4)
    _streams = lambda label: rng.stream("check-public-tier3:" + label)  # noqa: E731
    _ct, _dt = sc.measure_correction("toy-coherent", _lic_t3, hc, M_DA, 480.0,
                                     _streams, T_u_ci95_real=1.0, run_sizes=_TOY,
                                     verbose=False)
    check_aliased("measure_correction", [_ct.to_dict(), _dt])
    _roles = [r["role"] for r in _dt["runs"]]
    check_true("protocol: three primary seeds, two target edges, one run per "
               "ladder rung, in that order",
               _roles == (["primary"] * len(sc.SEEDS) + ["target+", "target-"]
                          + ["omega{:g}".format(r) for r in sc.OMEGA_LADDER])
               and len(sc.SEEDS) == 3
               and len(_dt["f_primary_seeds"]) == 3
               and set(_dt["f_omega_rungs"]) == {"omega{:g}".format(r)
                                                for r in sc.OMEGA_LADDER}
               and _dt["settings"]["ratios"] == [1.0] + list(sc.OMEGA_LADDER))
    check_true("every run is at the overridden sizes, the tracks consumed",
               all(r["n_ens"] == _TOY["n_ens"] and "track" not in r
                   and "Q_het_model_0.9us_eq" in r for r in _dt["runs"])
               and _dt["settings"]["run_sizes"] == _TOY
               and _dt["settings"]["toy_size"] is True)
    check_true("the correction is f = mean of the seeds, sig_stat their SE, "
               "sig_match edges and rungs in quadrature",
               abs(_ct.f - np.mean(_dt["f_primary_seeds"])) < 1e-15
               and abs(_ct.sig_stat - _dt["sig_stat_seed_spread"]) < 1e-15
               and abs(_ct.sig_match - np.hypot(_dt["d_target"],
                                                _dt["d_omega_full"])) < 1e-15
               and np.isfinite(_ct.f)
               and _ct.diagnostics["shape_class"]
               == _lic_t3["diagnostics"]["shape_class"]
               and _ct.diagnostics["warning_when_measured"] is None
               and _ct.omega_over_nu_drag == 1.0)
    check_true("a toy-size result is stamped, and no store entry carries the stamp",
               _ct.toy_size and _ct.source.startswith(sc.TOY_SIZE_SOURCE)
               and _ct.extra["run_sizes"] == dict(sc.RUN_SIZES_PROD, **_TOY)
               and not any(c.toy_size or c.source.startswith(sc.TOY_SIZE_SOURCE)
                           for c in sc.CORRECTIONS.values()))
    check_true("the production sizes are the store's constants",
               sc.RUN_SIZES_PROD == {"n_ens": sc.N_ENS_PROD, "n_coll": sc.N_COLL_PROD,
                                     "n_ens_tune": sc.N_ENS_TUNE,
                                     "n_coll_tune": sc.N_COLL_TUNE,
                                     "mc_ens": sc.MC_ENS, "mc_steps": sc.MC_STEPS,
                                     "track_n": sc.TRACK_N,
                                     "track_every": sc.TRACK_EVERY})
    # Until task 231 an unlicensed record was refused here ("not licensed");
    # since task 230 a flagged one is measured and the warning raised.
    import warnings as _warn_mc
    with _warn_mc.catch_warnings(record=True) as _wl_mc:
        _warn_mc.simplefilter("always")
        _cw, _ = sc.measure_correction(
            "toy-flagged", dict(_lic_t3, diagnostics=dict(
                _lic_t3["diagnostics"], shape_class="mixture")),
            hc, M_DA, 480.0, _streams, run_sizes=_TOY, verbose=False)
    check_true("measure_correction measures a flagged condition and warns once",
               np.isfinite(_cw.f) and _cw.diagnostics_warning is not None
               and sum("shape class mixture" in str(w.message)
                       for w in _wl_mc) == 1)
    for _name, _call in (
            ("a condition record without a placement",
             lambda: sc.measure_correction("toy-unplaced", _lic_np, hc, M_DA,
                                           480.0, _streams, run_sizes=_TOY,
                                           verbose=False)),
            ("an unknown run-size key",
             lambda: sc.measure_correction("toy-bad", _lic_t3, hc, M_DA, 480.0,
                                           _streams, run_sizes={"n_ions": 4},
                                           verbose=False))):
        try:
            _call()
            check_true("measure_correction refuses " + _name, False)
        except ValueError as _e:
            check_true("measure_correction refuses " + _name,
                       {"a condition record without a placement": "omega/nu_drag",
                        "an unknown run-size key": "run_sizes"}[_name] in str(_e))
    _toy_tmp = tempfile.mkdtemp(prefix="pyrometer-toy-sidecar-")
    try:
        _toy_path = os.path.join(_toy_tmp, "toy.correction.json")
        with open(_toy_path, "w", encoding="utf-8") as _fh:
            json.dump(_ct.to_dict(), _fh)
        _ctr = sc.load_correction(_toy_path)
    finally:
        shutil.rmtree(_toy_tmp, ignore_errors=True)
    _rtoy = mc.resolve_tier([_ctr])
    check_true("to_dict -> sidecar -> load_correction keeps the result and its "
               "stamp, and mc.resolve_tier reaches tier 3 on it",
               _ctr.f == _ct.f and _ctr.sig_total == _ct.sig_total
               and _ctr.toy_size and _ctr.source == _ct.source
               and _rtoy["level"] == 3 and "toy-coherent" in _rtoy["per_case"])

    # The fit stamp (lab record, task 241): a measured correction names the
    # pseudo-atom mass fit it was measured on, the name survives the sidecar,
    # and a file without it, or on another fit, loads with a warning.
    import warnings as _wfit
    _dfit = _ct.to_dict()
    _dold = {k: v for k, v in _dfit.items() if k != sc.FIT_KEY}
    _dapr = dict(_dfit, **{sc.FIT_KEY: "n2-2025"})
    _fit_tmp = tempfile.mkdtemp(prefix="pyrometer-fit-stamp-")
    try:
        _seen = {}
        for _nm, _dd in (("stamped", _dfit), ("unstamped", _dold), ("april", _dapr)):
            _pp = os.path.join(_fit_tmp, _nm + ".correction.json")
            with open(_pp, "w", encoding="utf-8") as _fh:
                json.dump(_dd, _fh)
            with _wfit.catch_warnings(record=True) as _ww:
                _wfit.simplefilter("always")
                _cc = sc.load_correction(_pp)
            _seen[_nm] = (_cc, [str(x.message) for x in _ww])
    finally:
        shutil.rmtree(_fit_tmp, ignore_errors=True)
    check_true("a measured correction names its pseudo-atom fit (sc.fit_stamp), "
               "the name survives the sidecar, and it loads without a warning",
               _ct.pseudo_atom_fit == sc.CORRECTIONS_FIT == sc.fit_stamp("n2")
               and _ctr.pseudo_atom_fit == sc.CORRECTIONS_FIT
               and sc.fit_warning(_ctr) is None and _seen["stamped"][1] == [])
    check_true("a sidecar that names no fit, or the fit of April 2025, still "
               "loads to the same f, with a warning that says which",
               all(_seen[k][0].f == _ct.f for k in _seen)
               and len(_seen["unstamped"][1]) == 1
               and "April 2025" in _seen["unstamped"][1][0]
               and len(_seen["april"][1]) == 1
               and "'n2-2025'" in _seen["april"][1][0]
               and sc.fit_stamp("n2-2025") == "n2-2025"
               and sc.CORRECTIONS["BK-sweep-35V"].pseudo_atom_fit is None)

    # The domain guard (lab record, task 225): one axis, the bath, against
    # sc.TIER3_DOMAIN; outside it the correction warns and is kept at tier 3.
    import contextlib as _ctxl
    import io as _io
    import warnings as _warnings
    check_true("the validated tier-3 domain is N2 at T_GAS, with its source",
               sc.TIER3_DOMAIN["gas"] == "n2" and sc.TIER3_DOMAIN["T_gas"] == T_GAS
               and "task 225" in sc.TIER3_DOMAIN["source"]
               and sc.domain_verdict()["in_domain"]
               and sc.domain_verdict()["warning"] is None
               and not sc.domain_verdict("he")["in_domain"]
               and not sc.domain_verdict("n2", T_GAS + 20.0)["in_domain"]
               and "T_gas" in sc.domain_verdict("n2", T_GAS + 20.0)["warning"])
    check_true("an in-domain measurement records its verdict, without a warning",
               _ct.domain["recorded"] and _ct.domain["in_domain"]
               and _ct.domain_warning is None
               and _ctr.extra[sc.DOMAIN_KEY] == _ct.extra[sc.DOMAIN_KEY]
               and _dt["domain"]["gas"] == "n2"
               and _rtoy["per_case"]["toy-coherent"]["domain_warning"] is None
               and _rtoy["domain_warnings"] == {})
    with _warnings.catch_warnings(record=True) as _w_he:
        _warnings.simplefilter("always")
        _out_he = _io.StringIO()
        with _ctxl.redirect_stdout(_out_he):
            _che, _dhe = sc.measure_correction(
                "toy-coherent-he", _lic_t3, hc, M_DA, 480.0, _streams,
                T_u_ci95_real=1.0, run_sizes=_TOY, verbose=False, gas="he")
    check_true("an out-of-domain measurement is made, printed with a warning, "
               "warned of, and stamped",
               "WARNING toy-coherent-he" in _out_he.getvalue()
               and sum(issubclass(x.category, UserWarning) for x in _w_he) == 1
               and _che.domain["recorded"] and not _che.domain["in_domain"]
               and "gas he" in _che.domain_warning
               and _che.source.startswith(sc.TOY_SIZE_SOURCE + "OUT OF DOMAIN (he,")
               and _dhe["settings"]["gas"] == "he" and np.isfinite(_che.f)
               and _che.diagnostics_warning is None)
    # the bath is the run's, not a label: the same streams in He give another f
    check_true("the bath reaches the runs (same streams, He gives another f)",
               _che.f != _ct.f and _dhe["nu_drag_model_s"] != _dt["nu_drag_model_s"])
    _he_tmp = tempfile.mkdtemp(prefix="pyrometer-toy-he-sidecar-")
    try:
        _he_path = os.path.join(_he_tmp, "toy-he.correction.json")
        with open(_he_path, "w", encoding="utf-8") as _fh:
            json.dump(_che.to_dict(), _fh)
        _cher = sc.load_correction(_he_path)
    finally:
        shutil.rmtree(_he_tmp, ignore_errors=True)
    with _warnings.catch_warnings(record=True) as _w_rt:
        _warnings.simplefilter("always")
        _rhe = mc.resolve_tier([_cher])
        _ahe = mc.apply_tier(600.0, case=_cher, resolved=_rhe)
    _pc_he = _rhe["per_case"]["toy-coherent-he"]
    check_true("its verdict round-trips; resolve_tier keeps tier 3, records the "
               "warning in the case and its reason, and warns once per call",
               _cher.extra[sc.DOMAIN_KEY] == _che.extra[sc.DOMAIN_KEY]
               and _cher.domain_warning == _che.domain_warning
               and _rhe["level"] == 3 and _pc_he["available"] == 3
               and _pc_he["domain_warning"] == _che.domain_warning
               and _che.domain_warning in _pc_he["reason"]
               and _rhe["domain_warnings"] == {"toy-coherent-he": _che.domain_warning}
               and sum(issubclass(x.category, UserWarning) for x in _w_rt) == 1
               and _ahe["tier"] == 3 and _ahe["T_u_f"] != 600.0
               and _che.domain_warning in _ahe["domain_warning"])
    with _warnings.catch_warnings(record=True) as _w_ap:
        _warnings.simplefilter("always")
        _a_in = mc.apply_tier(600.0, case=_measured)
        _a_hot = mc.apply_tier(600.0, case=_measured, T_gas=T_GAS + 20.0)
        _a_t2 = mc.apply_tier(600.0, case=None, T_gas=T_GAS + 20.0)
    check_true("a stored correction applied at another T_gas warns, keeps tier 3; "
               "in domain, or at tier 2, nothing",
               _a_in["domain_warning"] is None and _a_t2["domain_warning"] is None
               and _a_hot["tier"] == 3
               and _a_hot["domain_warning"].startswith("applied: ")
               and sum(issubclass(x.category, UserWarning) for x in _w_ap) == 1)
    with _warnings.catch_warnings(record=True) as _w_st:
        _warnings.simplefilter("always")
        for _g in ("stock", "hold"):
            _rst = mc.resolve_tier(sc.measured_cases(_g))
            check_true("the stored {} entries resolve with no domain warning"
                       .format(_g), _rst["domain_warnings"] == {})
    check_true("every stored entry and sidecar reads as in domain, by default, "
               "and warns of nothing",
               all(c.domain["in_domain"] and not c.domain["recorded"]
                   and c.domain_warning is None for c in sc.CORRECTIONS.values())
               and _side.domain_warning is None and not _side.domain["recorded"]
               and sc.Correction.from_dict(sc.CORRECTIONS[_measured].to_dict())
               .domain_warning is None
               and not _w_st)
    check_true("pyrometer.batch carries a domain_warning column",
               "domain_warning" in _batch.COLUMNS
               and _batch.COLUMNS.index("domain_warning")
               == _batch.COLUMNS.index("tier_name") + 1)
    print("     (tier-3 toy workflow: {:.1f} s)".format(_time.time() - _t0_toy))

    print()
    print("--- tier-3 driver: one call from a trajectory file to a sidecar " + "-" * 9)
    # pyrometer.tier3.measure_trajectory and tools/tier3_correction.py (lab
    # record, task 226): files only, every input from the file's metadata or
    # a named argument, refusals named before any Monte Carlo, a cost
    # estimate before the measurement, a dry run that stops at the condition
    # record, and a sidecar that is never overwritten. The shipped example is
    # shorter than the 3200 us the bimodality reading needs, so the full path
    # runs on the synthetic coherent pool above, written as a file whose
    # times are stretched to a 3400 us plateau.
    import importlib.util as _ilu
    from pyrometer import tier3
    _t0_drv = _time.time()
    _spec = _ilu.spec_from_file_location(
        "tier3_correction", os.path.join(pyrometer.ROOT, "tools", "tier3_correction.py"))
    _t3cli = _ilu.module_from_spec(_spec)
    _spec.loader.exec_module(_t3cli)
    _drv_tmp = tempfile.mkdtemp(prefix="pyrometer-tier3-driver-")
    try:
        # the shipped example, converted with its own records: refused, named
        _ex_pq = os.path.join(_drv_tmp, _STEM + ".parquet")
        with open(os.path.join(_EX, _STEM + ".condition.json")) as _fh:
            _ex_cond = json.load(_fh)
        with open(os.path.join(_EX, _STEM + ".workbench.json")) as _fh:
            _ex_wb = json.load(_fh)
        traj.from_simion_text(os.path.join(_EX, _STEM + ".txt.gz"), _ex_pq,
                              condition=_ex_cond, workbench=_ex_wb)

        def _refusal(fn):
            try:
                fn()
            except tier3.Refusal as _e:
                return _e.reason
            return None
        # Until task 231 the example's 436 us plateau was refused by name
        # (plateau_shorter_than_bimodality_floor); since task 230 a short pool
        # leaves the bimodality reading undetermined and refuses nothing.
        _tu_small = {"n_ens": 64, "n_steps": 400}
        _dry_ex = tier3.measure_trajectory(
            _ex_pq, "steady", drive_axis="vy", omega_rad_s=1e6, dry_run=True,
            verbose=False, T_u_sizes=_tu_small)
        check_true("the shipped example is not refused: a dry run reads it, its "
                   "bimodality undetermined on a 436 us pool, nothing written",
                   _dry_ex["correction"] is None
                   and _dry_ex["condition"]["diagnostics"]["bimodality_undetermined"]
                   and "plateau_shorter_than_bimodality_floor" not in tier3.REFUSALS
                   and not os.path.exists(tier3.sidecar_path(_ex_pq)))
        with _ctxl.redirect_stdout(_io.StringIO()):
            _rc_ex, _ = _t3cli.main([_ex_pq, "--plateau", "steady", "--drive-axis",
                                     "vy", "--drive-hz", "1e5", "--quiet",
                                     "--dry-run"], T_u_sizes=_tu_small)
        check_true("the script's dry run exits 0 on the example and writes nothing",
                   _rc_ex == 0 and not os.path.exists(tier3.sidecar_path(_ex_pq)))

        # the synthetic coherent condition as trajectory files
        _tt_f = (_tt - _tt[0]) * (3300.0 / (_tt[-1] - _tt[0])) + 50.0
        _cols_f = {"tof": _tt_f, "vx": _vt[:, 0] / 1e3, "vy": _vt[:, 1] / 1e3,
                   "vz": _vt[:, 2] / 1e3,
                   "ion_n": np.ones(_tt_f.size, dtype=np.int64)}
        _cond_f = {"ion": "synthetic", "m_da": M_DA, "natoms": hc.natoms,
                   "gas": "n2", "n_ions": 1, "row_is": "collision"}
        _wb_f = {"segments": {"steady": [0.0, 3400.0], "short": [0.0, 436.0]}}
        _fa = os.path.join(_drv_tmp, "toy-a.parquet")
        traj.write(_fa, _cols_f, condition=_cond_f, workbench=_wb_f)
        _no = dict(verbose=False, T_u_sizes={"n_ens": 64, "n_steps": 400},
                   metric_kwargs=_mk, run_sizes=_TOY, label="toy")
        for _what, _call, _reason in (
                ("an unknown segment", lambda: tier3.measure_trajectory(
                    _fa, "clock", drive_axis="vx", omega_rad_s=1e6, **_no),
                 "plateau_unknown"),
                ("no drive frequency", lambda: tier3.measure_trajectory(
                    _fa, "steady", drive_axis="vx", dry_run=True, **_no),
                 "drive_frequency_unknown"),
                ("no drive axis", lambda: tier3.measure_trajectory(
                    _fa, "steady", omega_rad_s=1e6, dry_run=True, **_no),
                 "drive_axis_unknown"),
                ("a gas the file contradicts", lambda: tier3.measure_trajectory(
                    _fa, "steady", drive_axis="vx", omega_rad_s=1e6, gas="he",
                    dry_run=True, **_no),
                 "metadata_conflict")):
            check_true("the driver refuses {} by name ({})".format(_what, _reason),
                       _refusal(_call) == _reason)

        _dry_short = tier3.measure_trajectory(
            _fa, "short", drive_axis="vx", omega_rad_s=1e6, dry_run=True, **_no)
        check_true("a short segment is read, not refused; its bimodality "
                   "undetermined",
                   _dry_short["condition"]["diagnostics"]["bimodality_undetermined"]
                   and _dry_short["correction"] is None)

        # the dry run: the condition record and nothing else
        _dry = tier3.measure_trajectory(_fa, "steady", drive_axis="vx",
                                        omega_rad_s=1e6, dry_run=True, **_no)
        _inp = _dry["inputs"]
        check_true("a dry run returns the condition record, measures nothing, "
                   "writes nothing",
                   "licence" not in _dry and _dry["diagnostics_warning"] is None
                   and _dry["condition"]["warning"] is None
                   and _dry["correction"] is None
                   and "s_diagnostics_stage" in _dry["cost"]
                   and _dry["sidecar"] is None and _dry["dry_run"]
                   and "measure" not in _dry["wall_s"]
                   and not os.path.exists(tier3.sidecar_path(_fa)))
        check_true("the inventory says where each input came from",
                   _inp["m_da"]["from"] == "file metadata: condition.m_da"
                   and _inp["m_da"]["value"] == M_DA
                   and _inp["heat_capacity"]["value"]["natoms"] == hc.natoms
                   and _inp["omega_rad_s"]["from"] == "argument"
                   and _inp["drive_axis"]["value"] == 0
                   and _inp["gas"]["from"] == "file metadata: condition.gas"
                   and _inp["T_gas"]["value"] == T_GAS
                   and _inp["T_gas"]["from"].startswith("default")
                   and _inp["span_us"]["value"] == 3400.0
                   and _inp["n_ions"]["value"] == 1
                   and _inp["plateau_us"]["name"] == "steady"
                   and _inp["T_u"]["from"].startswith("mc.recorded_pool_report"))
        # the driver is the hand chain: the same record on the same streams
        _fl = data.open_flight(_fa, tof_range=(0.0, 3400.0))
        _lic_hand = sc.diagnose_condition(
            _fl.collision[0], _fl.collision[1], M_DA, rng.stream("tier3:license:toy"),
            T_u_est=_inp["T_u"]["value"], drive_axis=0, omega_rad_s=1e6, n_ions=1,
            span_us=3400.0, metric_kwargs=_mk)
        check_true("the driver's condition record is the hand-chained call's, "
                   "bit for bit",
                   all(_dry["condition"][k] == _lic_hand[k] for k in
                       ("T_cm", "sd_T_cm", "omega_over_nu_drag",
                        "nu_coll_s", "warning"))
                   and all(_dry["condition"]["diagnostics"][k]
                           == _lic_hand["diagnostics"][k] for k in
                           ("shape_class", "bimodality_time_weighted",
                            "Q_het_longest_window")))
        check_aliased("measure_trajectory's dry run", _dry)
        _ck_f = sc.condition_clock(path=_fa, tof_range=(0.0, 3400.0), span_us=3400.0,
                                   T_u_est=_inp["T_u"]["value"], omega_rad_s=1e6)
        check_true("condition_clock takes a file path or a Flight beside the case "
                   "key, and agrees with the condition record's placement",
                   _ck_f["case"] == "toy-a.parquet" and _ck_f["m_da"] == M_DA
                   and abs(_ck_f["omega_over_nu_drag"]
                           - _lic_hand["omega_over_nu_drag"]) < 1e-12
                   and _ck_f["nu_ref"] == _dry["clock"]["nu_ref"]
                   and sc.condition_clock(flight=_fl, span_us=3400.0,
                                          T_u_est=_inp["T_u"]["value"],
                                          omega_rad_s=1e6)["nu_ref"] == _ck_f["nu_ref"]
                   and _refuses(lambda: sc.condition_clock("MB-485", path=_fa))
                   and _refuses(lambda: sc.condition_clock()))
        _c_prod = tier3.cost_estimate()
        _c_shard = tier3.cost_estimate(n_shards=16, workers=16, ratio_primary=5.0)
        check_true("the cost estimate: 8 runs, 10 tune iterations at most, ~40 min "
                   "serial at the store's sizes; shards divide the runs only",
                   _c_prod["n_runs"] == 8 and _c_prod["tune_iterations"] == 10
                   and _c_prod["upper_bound"] and 30 * 60 < _c_prod["serial_s"] < 50 * 60
                   and _c_shard["tune_iterations"] == 8
                   and _c_shard["parallel_runs"] == 16
                   and _c_shard["wall_s"] < _c_shard["serial_s"] / 3
                   and _c_shard["wall_s"] > 8 * tier3.COST_S_PER_TUNE_ITER)

        # the file carries its drive; the script measures at toy size
        _fb = os.path.join(_drv_tmp, "toy-b.parquet")
        _nud = _dry["condition"]["nu_drag_s"]
        traj.write(_fb, _cols_f, workbench=_wb_f, condition=dict(
            _cond_f, drive_axis="vx", drive_omega_rad_s=_nud))
        _sc_b = tier3.sidecar_path(_fb)
        _argv_b = [_fb, "--plateau", "steady", "--label", "toy"]
        _kw_b = dict(run_sizes=_TOY, T_u_sizes=_no["T_u_sizes"], metric_kwargs=_mk)
        check_true("an argument that contradicts the file's drive is refused",
                   _refusal(lambda: tier3.measure_trajectory(
                       _fb, "steady", drive_axis="vy", dry_run=True, **_no))
                   == "metadata_conflict"
                   and _refusal(lambda: tier3.measure_trajectory(
                       _fb, "steady", omega_rad_s=2.0 * _nud, dry_run=True, **_no))
                   == "metadata_conflict")
        _out_b = _io.StringIO()
        with _ctxl.redirect_stdout(_out_b):
            _rc_b, _res_b = _t3cli.main(_argv_b, **_kw_b)
        _ob = _out_b.getvalue()
        check_true("the script measures from the file's own drive, printing the "
                   "cost before the first run, and writes the sidecar beside it",
                   _rc_b == 0 and _res_b["sidecar"] == _sc_b and os.path.isfile(_sc_b)
                   and _sc_b.endswith("toy-b.correction.json")
                   and "cost estimate" in _ob
                   and _ob.index("cost estimate") < _ob.index("toy:primary:s0")
                   and _res_b["inputs"]["omega_rad_s"]["from"]
                   == "file metadata: condition.drive_omega_rad_s"
                   and _res_b["inputs"]["drive_axis"]["from"]
                   == "file metadata: condition.drive_axis"
                   and _res_b["condition"]["omega_over_nu_drag"] == 1.0)
        _cb = sc.load_correction(_sc_b)
        _corr_hand, _ = sc.measure_correction(
            "toy", _dry["condition"] | {"omega_over_nu_drag": 1.0}, hc, M_DA,
            _inp["T_u"]["value"], lambda lab: rng.stream("tier3:" + lab),
            T_u_ci95_real=_inp["T_u"]["ci95"], run_sizes=_TOY, verbose=False)
        check_true("the sidecar is the hand-chained measurement's, stamped "
                   "toy-size, in domain, with its inventory, and reaches tier 3",
                   _cb.f == _res_b["correction"].f == _corr_hand.f
                   and _cb.sig_total == _corr_hand.sig_total
                   and _cb.toy_size and _cb.domain["recorded"]
                   and _cb.domain_warning is None and _cb.diagnostics_warning is None
                   and _cb.diagnostics == _corr_hand.diagnostics
                   and _cb.extra["trajectory"]["file"] == "toy-b.parquet"
                   and _cb.extra["trajectory"]["inputs"]["m_da"]["value"] == M_DA
                   and mc.resolve_tier([_cb])["level"] == 3)
        with open(_sc_b, "rb") as _fh:
            _before = _fh.read()
        with _ctxl.redirect_stderr(_io.StringIO()) as _err_b, \
                _ctxl.redirect_stdout(_io.StringIO()):
            _rc_b2, _ = _t3cli.main(_argv_b, **_kw_b)
        with open(_sc_b, "rb") as _fh:
            _after = _fh.read()
        check_true("a second run refuses to overwrite the sidecar (exit 2, by name)",
                   _rc_b2 == 2 and "sidecar_exists" in _err_b.getvalue()
                   and _before == _after)
        with _ctxl.redirect_stdout(_io.StringIO()):
            _rc_dry, _res_dry = _t3cli.main(_argv_b + ["--dry-run"], **_kw_b)
        check_true("a dry run beside an existing sidecar still reads the "
                   "condition, and touches nothing",
                   _rc_dry == 0 and _res_dry["correction"] is None
                   and _res_dry["condition"]["warning"] is None)

        # Shards in worker processes: every job must survive pickling. This
        # script cannot spawn a pool (no __main__ guard), so a stand-in pool
        # sends each job through pickle and runs it here.
        import pickle as _pickle

        class _PicklingPool:
            n_jobs = 0
            _processes = 2

            def map(self, fn, jobs):
                jobs = list(jobs)
                self.n_jobs += len(jobs)
                return [_pickle.loads(_pickle.dumps(fn))(
                    _pickle.loads(_pickle.dumps(j))) for j in jobs]

        _fc = os.path.join(_drv_tmp, "toy-c.parquet")
        shutil.copyfile(_fb, _fc)
        _pp = _PicklingPool()
        _res_c = tier3.measure_trajectory(
            _fc, "steady", label="toy", n_shards=2, workers=_pp,
            verbose=False, **_kw_b)
        check_true("a sharded measurement hands its workers only what pickles "
                   "({} jobs), and writes its sidecar".format(_pp.n_jobs),
                   _pp.n_jobs >= 16 and os.path.isfile(_res_c["sidecar"])
                   and np.isfinite(_res_c["correction"].f))
    finally:
        shutil.rmtree(_drv_tmp, ignore_errors=True)
    print("     (tier-3 driver: {:.1f} s)".format(_time.time() - _t0_drv))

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
        benchmark.thermal_time_weighted(90_000, MI, 485.0, g), g)
    _span = float(tof_rec[-1] - tof_rec[0])
    # The synthetic time base (benchmark.DT_US) makes these pools a few
    # hundred us long, below the bimodality reading's duration floor, so the
    # segment reading is placed here without the floor (segment_diagnostics'
    # documented use) and the floor itself is checked below.
    _seg_rec = timeseries.segment_diagnostics(v_rec, g, drive_axis=0)
    rep = timeseries.window_report(v_rec, tof_rec, M_DA, hc,
                                   window_us=_span / 3.0 * (1.0 - 1e-9),
                                   drive_axis=0, segment=_seg_rec)
    check_aliased("window_report", rep)
    _rows = rep["windows"]
    check_true("3 windows, none masked, one shared tier-2 stamp",
               rep["n_windows"] == 3 and rep["n_masked"] == 0
               and all(r["tier"] == 2 for r in _rows)
               and len({r["fallback_reason"] for r in _rows}) == 1)
    _need = {"t_center_us", "t0_us", "t1_us", "window_us", "n_events",
             "time_weighted_ess_frac", "u_mean", "sigma_u", "T_u",
             "sig_ratio", "sigma_T", "T_cm", "bimodality_time_weighted",
             "tier", "leaves", "gates"}
    check_true("every record carries both channels and the tier stamp",
               all(_need <= set(r.keys()) for r in _rows))
    g2 = rng.stream("check-public-ts-pooled")
    v_amb_full, _d = physics.time_weighted_pool(v_rec, g2)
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
                                    drive_axis=0,
                                    segment=timeseries.segment_diagnostics(
                                        v0_rec, g, drive_axis=0))
    for _i, _r in enumerate(rep0["windows"]):
        check("zero-field window {} T_u".format(_i), _r["T_u"], T_GAS,
              4.0, "K")
        check("  sigma_u/sigma_B", _r["sig_ratio"], 1.0, 0.06)

    # Gate modes. The bimodality is a segment-level reading, so the two
    # cases are two traces rather than two windows of one: a thermal segment
    # and a coherent one, each with a thin third window that min_events must
    # mask on its own.
    g = rng.stream("check-public-ts-gatemode")
    _va, _ta = benchmark.record(
        benchmark.thermal_time_weighted(24_000, MI, 485.0, g), g)
    _va2, _ta2 = benchmark.record(
        benchmark.thermal_time_weighted(24_000, MI, 485.0, g), g)
    _vb, _tb = benchmark.record(
        benchmark.coherent_time_weighted(24_000, MI, 900.0, 1.0, g), g)
    _vb2, _tb2 = benchmark.record(
        benchmark.coherent_time_weighted(24_000, MI, 900.0, 1.0, g), g)
    _tc = 400.0 + np.linspace(0.0, 199.99, 200)

    def _trace(x1, t1, x2, t2, thin):
        return (np.concatenate([x1, x2, thin]),
                np.concatenate([t1, t2 + 200.0, _tc]))

    _v_ok, _t_ok = _trace(_va, _ta, _va2, _ta2, _va[:200])
    _w = float(_t_ok.max() - _t_ok.min()) / 3.0 * (1.0 - 1e-9)
    # Segment readings placed without the duration floor (synthetic time
    # base, see above); the floor has its own block after this one.
    _seg_ok = timeseries.segment_diagnostics(_v_ok, g, drive_axis=0)
    rep_ok = timeseries.window_report(_v_ok, _t_ok, M_DA, hc, window_us=_w,
                                      gate_mode="mask", drive_axis=0,
                                      segment=_seg_ok)
    _ro = rep_ok["windows"]
    check_true("thermal segment: only min_events masks, and only its window",
               rep_ok["segment"]["bimodality_time_weighted"] < 1.2
               and np.isfinite(_ro[0]["sig_ratio"])
               and np.isfinite(_ro[1]["sig_ratio"])
               and _ro[0]["gates"]["passed"] and _ro[1]["gates"]["passed"]
               and np.isnan(_ro[2]["T_u"])
               and _ro[2]["gates"]["failed"] == ["min_events"]
               and rep_ok["n_masked"] == 1
               and "n_width_masked" not in rep_ok)
    check_true("masked and reported records share one key set",
               set(_ro[2].keys()) == set(_ro[0].keys()))

    _v_ex, _t_ex = _trace(_vb, _tb, _vb2, _tb2, _vb[:200])
    _seg_ex = timeseries.segment_diagnostics(_v_ex, g, drive_axis=0)
    rep_m = timeseries.window_report(_v_ex, _t_ex, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0,
                                     segment=_seg_ex)
    _rm = rep_m["windows"]
    # Since task 230 (lab record) a bimodal segment masks nothing: the
    # resampled width is reported, the segment's reading travels beside it.
    check_true("bimodal segment: widths reported, the reading a diagnostic",
               rep_m["segment"]["bimodality_time_weighted"] > 2.0
               and "passed" not in rep_m["segment"]
               and "bimodality_max" not in rep_m["settings"]
               and np.isfinite(_rm[0]["T_u"])
               and np.isfinite(_rm[0]["sig_ratio"])
               and np.isfinite(_rm[0]["sigma_u"])
               and _rm[0]["gates"]["failed"] == []
               and _rm[1]["gates"]["failed"] == []
               and _rm[0]["gates"]["thresholds"]["segment_bimodality"]
               == rep_m["segment"]["bimodality_time_weighted"]
               and np.isnan(_rm[2]["T_u"])
               and _rm[2]["gates"]["failed"] == ["min_events"]
               and rep_m["n_masked"] == 1)
    rep_f = timeseries.window_report(_v_ex, _t_ex, M_DA, hc, window_us=_w,
                                     gate_mode="flag", drive_axis=0,
                                     segment=_seg_ex)
    _rf = rep_f["windows"]
    check_true("flag mode: values reported with flags; min_events still masks",
               np.isfinite(_rf[0]["T_u"]) and np.isfinite(_rf[0]["sig_ratio"])
               and _rf[0]["gates"]["failed"] == []
               and np.isnan(_rf[2]["T_u"]) and rep_f["n_masked"] == 1)

    # One reading for the whole trace, which is why the caller must segment:
    # a half-coherent pool is read as a pool, not window by window.
    _v_mix, _t_mix = _trace(_va, _ta, _vb, _tb, _va[:200])
    rep_x = timeseries.window_report(_v_mix, _t_mix, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0,
                                     segment=timeseries.segment_diagnostics(
                                         _v_mix, g, drive_axis=0))
    check_true("a pooled trace gets one segment reading, not per-window ones",
               len({tuple(w["gates"]["failed"])
                    for w in rep_x["windows"][:2]}) == 1
               and rep_x["windows"][0]["gates"]["thresholds"][
                   "segment_bimodality"]
               == rep_x["segment"]["bimodality_time_weighted"])

    # The duration floor (lab record, task 107). The bimodality statistic
    # follows the ion's positional history, so a segment shorter than the
    # plateaus it was calibrated on is unread: the reading is
    # undetermined, and since task 230 that withholds nothing. A thermal
    # trace of ~400 us is such a segment; the same pool with its span
    # declared at the floor is not.
    rep_s = timeseries.window_report(_v_ok, _t_ok, M_DA, hc, window_us=_w,
                                     gate_mode="mask", drive_axis=0)
    _rs = rep_s["windows"]
    check_true("a trace below the duration floor gets an undetermined segment "
               "reading and keeps its widths",
               rep_s["segment"]["undetermined"]
               and rep_s["segment"]["span_us"] < timeseries.GATE_MIN_SPAN_US
               and _rs[0]["gates"]["failed"] == []
               and _rs[1]["gates"]["failed"] == []
               and np.isfinite(_rs[0]["sig_ratio"]) and np.isfinite(_rs[0]["T_u"])
               and _rs[0]["gates"]["thresholds"]["min_span_us"]
               == timeseries.GATE_MIN_SPAN_US
               and rep_s["n_masked"] == 1)
    check_true("the floor is sc.BIMODALITY_MIN_SPAN_US, shared not duplicated",
               timeseries.GATE_MIN_SPAN_US == sc.BIMODALITY_MIN_SPAN_US)
    _sg_at = timeseries.segment_diagnostics(_v_ok, g, drive_axis=0,
                                            span_us=timeseries.GATE_MIN_SPAN_US)
    _sg_under = timeseries.segment_diagnostics(
        _v_ok, g, drive_axis=0, span_us=timeseries.GATE_MIN_SPAN_US - 1.0)
    check_true("segment_diagnostics: at the floor the reading is determined, "
               "one us under it undetermined, the statistic reported either way",
               not _sg_at["undetermined"] and _sg_under["undetermined"]
               and np.isfinite(_sg_under["bimodality_time_weighted"]))
    # ...and the condition record: the same short thermal pool marks its
    # bimodality undetermined, and declaring the plateau span clears it.
    # Until task 231 the short pool was refused a licence on that reason
    # (`pool_spans_calibration_duration`), and batch named it in
    # `failing_gates`; since task 230 neither refuses.
    _lic_short = sc.diagnose_condition(_va, _ta, M_DA, g, drive_axis=0)
    _lic_span = sc.diagnose_condition(_va, _ta, M_DA, g, drive_axis=0,
                                      span_us=sc.BIMODALITY_MIN_SPAN_US)
    check_true("diagnose_condition marks a pool below the duration floor "
               "undetermined, the statistic still reported",
               _lic_short["diagnostics"]["bimodality_undetermined"]
               and _lic_short["span_us"] < sc.BIMODALITY_MIN_SPAN_US
               and _lic_short["diagnostics"]["span_us"] == _lic_short["span_us"]
               and np.isfinite(_lic_short["diagnostics"]["bimodality_time_weighted"]))
    # the two calls draw the shape statistics from one advancing stream, so
    # the class is compared as the warning reads it (mixture or not), as the
    # retired check compared the non-span reasons
    check_true("with the span declared, the flag clears and the warning's "
               "readings are unchanged",
               not _lic_span["diagnostics"]["bimodality_undetermined"]
               and (_lic_span["diagnostics"]["shape_class"] == "mixture")
               == (_lic_short["diagnostics"]["shape_class"] == "mixture")
               and np.allclose([q["Q_het"] for q in _lic_span["diagnostics"]["Q_het_dwell"]],
                               [q["Q_het"] for q in _lic_short["diagnostics"]["Q_het_dwell"]],
                               rtol=0.0, atol=0.0, equal_nan=True)
               and (_lic_span["warning"] is None) == (_lic_short["warning"] is None))
    _moved = False
    try:
        _lic_short["bimodality_time_weighted"]
    except KeyError as _e_mv:
        _moved = "diagnostics" in str(_e_mv)
    check_true("a key that moved into the diagnostics block says where it went",
               _moved)

    print()
    print("--- chronological-replay channel: the record, on a synthetic replay "
          + "-" * 11)
    # The external-dependent half of the pre-registered structural block
    # (lab record, tasks 58, 59): a real (reduced) replay on a synthetic
    # stationary recorded pool, checking the record's structure -- never its
    # null values, which are the lab-side gates' job.
    g = rng.stream("check-public-ordered-replay")
    v_rec, tof_rec = benchmark.record(
        benchmark.thermal_time_weighted(20_000, MI, 485.0, g), g)
    rep = timeseries.chronological_width_report(
        v_rec, tof_rec, M_DA, hc, 10.0, label="check-ordered", n_ens=48,
        n_phase_bins=10, burn_cycles=3.0, burn_min_us=30.0,
        record_every_us=0.5, drive_axis=0)
    check_aliased("chronological_width_report", rep)
    check_true("the record carries no temperature-vocabulary key",
               not any(timeseries._is_temperature_key(k) for k in rep)
               and "tier" not in rep and rep["channel"] == "chronological")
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
    check_true("segment reading attached as context (it decides nothing)",
               rep["segment"]["undetermined"] in (True, False)
               and "passed" not in rep["segment"]
               and "bimodality_time_weighted" in rep["segment"])
    try:
        timeseries.chronological_width_report(
            v_rec, tof_rec, M_DA, hc, 10.0, label="check-ordered-raise",
            n_ens=8, min_cycles=1000, drive_axis=0)
        check_true("fewer than min_cycles whole cycles raises", False)
    except ValueError as e:
        check_true("fewer than min_cycles whole cycles raises",
                   "whole cycles" in str(e))
    # Phase-origin invariance: the fold may not depend on the absolute clock
    # zero, so a globally shifted copy of the same events (same label, same
    # draws) must decompose identically.
    rep_sh = timeseries.chronological_width_report(
        v_rec, tof_rec + 137.03, M_DA, hc, 10.0, label="check-ordered",
        n_ens=48, n_phase_bins=10, burn_cycles=3.0, burn_min_us=30.0,
        record_every_us=0.5, drive_axis=0)
    check_true("phase-origin invariance of the decomposition",
               abs(rep_sh["sig_ratio_folded"] - rep["sig_ratio_folded"])
               < 1e-12
               and abs(rep_sh["sig_ratio_between"]
                       - rep["sig_ratio_between"]) < 1e-12
               and abs(rep_sh["u_mean_replay"] - rep["u_mean_replay"]) == 0.0)

    # chronological_trace: same refusal, unfolded trace in J/ion.
    trc = timeseries.chronological_trace(v_rec[:3000], tof_rec[:3000], M_DA, hc,
                                   label="check-ordered-trace", n_ens=16,
                                   record_every_us=0.5)
    check_true("chronological_trace record refuses temperature keys",
               trc["channel"] == "chronological"
               and not any(timeseries._is_temperature_key(k) for k in trc))
    try:
        trc["T_u"]
        check_true("  ...with the explanation", False)
    except KeyError as e:
        check_true("  ...with the explanation", "re-weighting" in str(e))
    check_true("chronological_trace arrays are aligned and chronological",
               len(trc["t_us"]) == len(trc["u_mean"]) == len(trc["u_sd_ens"])
               and bool(np.all(np.diff(trc["t_us"]) > 0))
               and bool(np.all(trc["u_mean"] > 0.0)))

    print()
    print("--- the consumers on a flight's pair: both paths, paired "
          + "-" * 16)
    # One synthetic flight: a time-weighted thermal draw is the time stream
    # (`benchmark.time_stream`), and HS1's recording of the same draw is the
    # collision stream (`benchmark.record`). Each consumer is run both ways
    # and must give the same number to sampling noise, name its path, and
    # keep every collision-stream quantity unmoved (lab record, task 138).
    g = rng.stream("check-public-two-streams")
    _va2 = benchmark.thermal_time_weighted(60_000, MI, 485.0, g)
    _vr2, _tr2 = benchmark.record(_va2, g)
    _span2 = float(_tr2[-1] - _tr2[0])
    _dt2 = _span2 / _va2.shape[0]
    _ts2 = benchmark.time_stream(_va2, dt_us=_dt2, t0_us=float(_tr2[0]))
    # the same named stream for both calls: the shape statistics draw from
    # it, and the point of the check is that they do not move with the path
    _lic_d = sc.diagnose_condition(_vr2, _tr2, M_DA,
                                  rng.stream("check-public-two-streams-lic"),
                                  drive_axis=0,
                                  span_us=sc.BIMODALITY_MIN_SPAN_US,
                                  metric_kwargs=dict(n_blocks=10, n_boot=30,
                                                     n_gas=2, n_null=3))
    _lic_t = sc.diagnose_condition(_vr2, _tr2, M_DA,
                                  rng.stream("check-public-two-streams-lic"),
                                  drive_axis=0,
                                  span_us=sc.BIMODALITY_MIN_SPAN_US,
                                  metric_kwargs=dict(n_blocks=10, n_boot=30,
                                                     n_gas=2, n_null=3),
                                  timestep=_ts2)
    # Until task 231 each record also named the ceiling it was judged
    # against (1.2 / 1.23); the ceilings left the package (task 230).
    check_true("diagnose_condition names its path",
               _lic_d["diagnostics"]["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
               and _lic_t["diagnostics"]["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
               and _lic_t["n_time_weighted_rows"] == _va2.shape[0]
               and abs(_lic_t["ess_frac"] - 1.0) < 1e-12)
    check("  T_cm, time stream vs de-weighted", _lic_t["T_cm"],
          _lic_d["T_cm"], 4.0, "K")
    check("  T_cm on the time stream is the draw's own", _lic_t["T_cm"],
          485.0, 4.0, "K")
    check_true("  the rate, placement and shape statistics did not move",
               _lic_t["nu_coll_s"] == _lic_d["nu_coll_s"]
               and _lic_t["Z_K"] == _lic_d["Z_K"]
               and _lic_t["excess_K"] == _lic_d["excess_K"]
               and _lic_t["n_events"] == _lic_d["n_events"] == _vr2.shape[0]
               and _lic_t["Q_het_spectrum"] == _lic_d["Q_het_spectrum"])
    _rp_d = mc.recorded_pool_report(_vr2, M_DA, hc, "check-public-rp-d",
                                    n_ens=800, n_steps=2500, n_shards=4,
                                    n_blocks=10, span_us=_span2)
    check_aliased("recorded_pool_report", _rp_d)
    _rp_t = mc.recorded_pool_report(_ts2[0], M_DA, hc, "check-public-rp-t",
                                    n_ens=800, n_steps=2500, n_shards=4,
                                    n_blocks=10, span_us=_span2,
                                    ticks=_ts2[2])
    check_true("recorded_pool_report stamps the path it drove from",
               _rp_d["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
               and _rp_t["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME)
    check("  T_u, time stream vs de-weighted", _rp_t["T_u"], _rp_d["T_u"],
          8.0, "K")
    _tk2 = np.ones(12, dtype=np.int64)
    _tk2[3] = 3
    _spec_t = mc._recorded_spec(_va2[:12], None, pyrometer.MG, T_GAS,
                                ticks=_tk2)
    check("  a time-stream sampler draws rows in proportion to their ticks",
          float(np.max(np.abs(mc._Weighted(_spec_t[1], _spec_t[2]).pmf()
                              - _tk2 / _tk2.sum()))), 0.0, 1e-15)
    check_true("  ...and refuses ticks below 1",
               _refuses(lambda: mc._recorded_spec(
                   _va2[:12], None, pyrometer.MG, T_GAS, ticks=_tk2 - 1)))
    _w3 = _span2 / 3.0 * (1.0 - 1e-9)
    _wr_d = timeseries.window_report(_vr2, _tr2, M_DA, hc, window_us=_w3,
                                     drive_axis=0, n_ens=500, n_steps=2000,
                                     n_shards=4, label="check-public-wr-d",
                                     segment=_tsm.segment_diagnostics(
                                         _vr2, g, drive_axis=0))
    _wr_t = timeseries.window_report(_vr2, _tr2, M_DA, hc, window_us=_w3,
                                     drive_axis=0, n_ens=500, n_steps=2000,
                                     n_shards=4, label="check-public-wr-t",
                                     timestep=_ts2)
    check_true("window_report: every window on the time path says so, the "
               "segment reading is the time stream's",
               _wr_t["settings"]["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
               and all(w["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
                       for w in _wr_t["windows"])
               and _wr_t["segment"]["time_weighted_path"]
               == physics.TIME_WEIGHTED_PATH_TIME
               and all(w["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
                       for w in _wr_d["windows"])
               and all(w["n_time_weighted_rows"] > 0 and w["time_weighted_ess_frac"] == 1.0
                       for w in _wr_t["windows"]))
    for _i, (_a, _b) in enumerate(zip(_wr_d["windows"], _wr_t["windows"])):
        check("  window {} T_u, time stream vs de-weighted".format(_i),
              _b["T_u"], _a["T_u"], 8.0, "K")
        check("  window {} T_cm".format(_i), _b["T_cm"], _a["T_cm"],
              5.0, "K")
    _ow_t = timeseries.chronological_width_report(
        _vr2[:20_000], _tr2[:20_000], M_DA, hc, 10.0,
        label="check-ordered-time", n_ens=48, n_phase_bins=10,
        burn_cycles=3.0, burn_min_us=30.0, record_every_us=0.5,
        drive_axis=0, timestep=timeseries._slice_timestep(
            _ts2, _tr2[0], _tr2[19_999] + 1e-9), dt_us=_dt2)
    check_true("chronological_width_report on the time stream: drive_path named, "
               "updates at the file's rate, the pooled width reported",
               _ow_t["drive_path"] == physics.TIME_WEIGHTED_PATH_TIME
               and abs(_ow_t["n_updates"] / 20_000 - 1.0) < 0.05
               and _ow_t["settings"]["dt_us"] == _dt2
               and _ow_t["settings"]["nu_file_per_us"] > 0.0
               and _ow_t["n_time_rows_pooled"] > 0
               and np.isfinite(_ow_t["sig_ratio_pooled"])
               and rep["drive_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
               and "sig_ratio_pooled" not in rep)
    check("  sig_ratio_pooled is width-shaped on a stationary time stream",
          _ow_t["sig_ratio_pooled"], 1.0, 0.35)
    try:
        _ow_t["T_u"]
        check_true("  the temperature refusal stands on the time stream, "
                   "saying why", False)
    except KeyError as e:
        check_true("  the temperature refusal stands on the time stream, "
                   "saying why", "time stream" in str(e)
                   and "re-weighting" in str(e))
    _tr_t = timeseries.chronological_trace(
        _vr2[:3000], _tr2[:3000], M_DA, hc, label="check-ordered-trace-t",
        n_ens=16, record_every_us=0.5, dt_us=_dt2,
        timestep=timeseries._slice_timestep(_ts2, _tr2[0],
                                            _tr2[2999] + 1e-9))
    check_true("chronological_trace on the time stream: named, chronological",
               _tr_t["drive_path"] == physics.TIME_WEIGHTED_PATH_TIME
               and bool(np.all(np.diff(_tr_t["t_us"]) > 0))
               and _tr_t["n_updates"] > 0)
    _ck_s = sc.condition_clock("MB-485")
    check_true("condition_clock: a synthetic case has no time stream and "
               "says it de-weighted",
               benchmark.case("MB-485").timestep() is None
               and _ck_s["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_DEWEIGHTED
               and _ck_s["nu_ref"] == _ck["nu_ref"])
    # the batch recipe on a written pair: the row says it read the time
    # stream; the text export earlier in this script says it de-weighted
    _bp = tempfile.mkdtemp(prefix="pyrometer-batch-pair-")
    try:
        _bc, _bt = "pair.collision.parquet", "pair.timestep.parquet"
        _ccb, _tcb = traj.tie({"m_da": M_DA, "recording_side": "pre"},
                              flight_id="check-batch-pair", collision=_bc,
                              timestep=_bt, dt_us=_dt2)
        traj.write(os.path.join(_bp, _bc),
                   {"tof": _tr2, "ion_n": np.ones(_tr2.size, dtype=np.int64),
                    "vx": _vr2[:, 0] / 1e3, "vy": _vr2[:, 1] / 1e3,
                    "vz": _vr2[:, 2] / 1e3}, condition=_ccb)
        traj.write(os.path.join(_bp, _bt),
                   {"tof": _ts2[1], "ion_n": np.ones(_ts2[1].size,
                                                     dtype=np.int64),
                    "vx": _ts2[0][:, 0] / 1e3, "vy": _ts2[0][:, 1] / 1e3,
                    "vz": _ts2[0][:, 2] / 1e3,
                    "tick": np.arange(_ts2[1].size, dtype=np.int64),
                    "ticks": _ts2[2]}, condition=_tcb,
                   extras={k: traj.TIMESTEP_EXTRAS[k]
                           for k in traj.TIMESTEP_REQUIRED})
        _row_p = _batch.estimate_file(
            os.path.join(_bp, _bc), m_da=M_DA, natoms=150,
            clock_lo_us=float(_tr2[0]), clock_hi_us=float(_tr2[-1]) + 1.0,
            drive_axis=0, n_ens=400, n_steps=1500, n_shards=4, n_blocks=10)
        _rv_p = _batch.read_flight_window(os.path.join(_bp, _bc),
                                          float(_tr2[0]),
                                          float(_tr2[-1]) + 1.0)
        check_true("batch on a pair: the row reads the time stream and "
                   "counts its rows; read_window still hands back the "
                   "collision triple",
                   _row_p["time_weighted_path"] == physics.TIME_WEIGHTED_PATH_TIME
                   and _row_p["n_time_rows"] == _va2.shape[0]
                   and _rv_p[3] is not None
                   and len(_batch.read_window(os.path.join(_bp, _bc),
                                              float(_tr2[0]),
                                              float(_tr2[-1]) + 1.0)) == 3)
        check("  its T_u agrees with the de-weighted report", _row_p["T_u_K"],
              _rp_d["T_u"], 8.0, "K")
    finally:
        shutil.rmtree(_bp, ignore_errors=True)

    print()
    print("--- ensemble shards: exact merges, and the error bar's limits "
          + "-" * 11)
    # pyrometer.shard (lab record, task 108). Serial only -- this script has
    # no __main__ guard, so it cannot spawn a pool -- but the property a pool
    # relies on is checked directly: a shard's numbers do not depend on which
    # other shards share its process, so any grouping gives the same bits.
    from pyrometer import shard
    g = rng.stream("check-public-shard-pool")
    v_sh, _t_sh = benchmark.record(
        benchmark.thermal_time_weighted(6_000, MI, 485.0, g), g)
    _sizes = shard.sizes(203, 5)
    _labs = [shard.shard_label("check-shard", k) for k in range(5)]
    _solo = [mc.simulate(v_sh, MI, hc, rng.stream(_labs[k]), n_ens=n,
                         n_steps=120, trace_moments=True)
             for k, n in enumerate(_sizes)]
    _u_sh, _tn, _tT, _ts = mc.simulate_sharded(v_sh, MI, hc, "check-shard",
                                               n_ens=203, n_steps=120,
                                               n_shards=5)
    _tT_ref, _ts_ref = mc.merge_moments([s[4] for s in _solo], hc)
    check_true("simulate_sharded = the shards run alone, concatenated (bits)",
               np.array_equal(_u_sh, np.concatenate([s[0] for s in _solo]))
               and np.array_equal(_tT, _tT_ref)
               and np.array_equal(_ts, _ts_ref))

    def _grouped(groups, spec):
        out = []
        for gr in groups:
            out += mc._fused_job((v_sh, spec, [_sizes[k] for k in gr],
                                  [_labs[k] for k in gr], hc, 120, T_GAS, 50,
                                  pyrometer.MG, T_GAS,
                                  physics.pseudoatom_mass_n2))[0]
        return out

    _spec_b = mc._recorded_spec(v_sh, 10, pyrometer.MG, T_GAS)
    _a = _grouped([[0, 1, 2, 3, 4]], _spec_b)
    _b = _grouped([[0, 1], [2], [3, 4]], _spec_b)
    check_true("bootstrap shards: any grouping gives the same bits",
               all(np.array_equal(x, y) for x, y in zip(_a, _b)))
    _w_sh = physics.time_weights(v_sh)
    _sm = mc._Weighted(_spec_b[1], _spec_b[2], np.bincount(
        np.arange(10) % 7, minlength=10))
    _p_true = _w_sh * np.repeat(np.bincount(np.arange(10) % 7,
                                            minlength=10),
                                np.diff(_spec_b[2]))
    check("the bootstrap row sampler's exact distribution",
          float(np.max(np.abs(_sm.pmf() - _p_true / _p_true.sum()))), 0.0,
          1e-15)

    _ord = np.argsort(_t_sh, kind="stable")
    _S1, _S2, _n = timeseries._replay_moments(
        v_sh[_ord][:400], hc, "check-shard-replay", 40, pyrometer.MG, T_GAS,
        4, 1)
    _alone = [timeseries._replay_fused(
        v_sh[_ord][:400], hc, [rng.stream(shard.shard_label(
            "check-shard-replay", k))], [10], pyrometer.MG, T_GAS)
        for k in range(4)]
    check_true("replay shards: fused sums = the shards run alone",
               np.array_equal(_S1, ((_alone[0][0][0] + _alone[1][0][0])
                                    + _alone[2][0][0]) + _alone[3][0][0]))

    _kw_sc = dict(n_coll_target=200, T_tr0=T_GAS, T_int0=T_GAS,
                  burn_frac=0.3, snap_every=7, **sc.HEADLINE)
    _rs = sc.run_sharded(M_DA, hc, ("none",), rng.stream, "check-shard-sc",
                         n_ens=60, n_shards=3, **_kw_sc)
    _solo_sc = [sc.run(M_DA, hc, sc.NoDrive(), rng.stream(shard.shard_label(
        "check-shard-sc", k)), n_ens=20, moments=True, **_kw_sc)
        for k in range(3)]
    check_true("sc.run_sharded: T_int of the union of solo shards",
               _rs["T_int"] == float(hc.TfromU(
                   sum(o["moments"]["acc"]["u_sum"] for o in _solo_sc)
                   / sum(o["moments"]["acc"]["n_u"] for o in _solo_sc)))
               and np.isfinite(_rs["se_T_int_replica"]))

    # combined_error's two limits, exactly: shard means all equal (no
    # recording term: the MC term alone), and no spread within any shard (no
    # MC term: the between-shard spread, inflated by 1 + 1/K, on K - 1 dof).
    g = rng.stream("check-public-shard-ci")
    _u0 = hc.UfromT(600.0)
    _base = [g.normal(0.0, 1.0, 400) for _ in range(16)]
    _eq = [_u0 * (1.0 + 0.02 * (x - x.mean()) / x.std()) for x in _base]
    _e1 = mc.combined_error(_eq, hc, M_DA)
    _allu = np.concatenate(_eq)
    check_true("no recording term: sd = the MC term exactly",
               _e1["var_rec_u"] == 0.0 and _e1["rec_floored"]
               and np.isclose(_e1["sd_K"], np.sqrt(
                   sum(x.size * x.var(ddof=1) for x in _eq) / _allu.size ** 2)
                   * _e1["dT_du"], rtol=1e-12))
    _mk = _u0 * (1.0 + 0.01 * g.normal(0.0, 1.0, 16))
    _flat = [np.full(400, m) for m in _mk]
    _e2 = mc.combined_error(_flat, hc, M_DA)
    check_true("no MC term: sd^2 = s2_between (1 + 1/K), on K - 1 dof",
               _e2["var_mc_u"] <= 1e-20 * _e2["var_total_u"]
               and np.isclose(_e2["var_total_u"],
                              _mk.var(ddof=1) * (1.0 + 1.0 / 16), rtol=1e-9)
               and np.isclose(_e2["dof"], 15.0, rtol=1e-9))
    # ...and the random-effects split in between: a known recording
    # variance, 10x a shard's MC variance, recovered on average (300 seeded
    # replicates; the mean's own noise is ~2 %).
    _ratios = []
    for _i in range(300):
        _off = g.normal(0.0, np.sqrt(10.0 / 200.0), 16)
        _ush = [_u0 * (1.0 + 0.01 * (g.normal(0.0, 1.0, 200) + o))
                for o in _off]
        _ratios.append(mc.combined_error(_ush, hc, M_DA)["var_rec_u"]
                       / ((0.01 * _u0) ** 2 * 10.0 / 200.0))
    check("  known V_rec recovered by the split (mean ratio)",
          float(np.mean(_ratios)), 1.0, 0.1)

    # the between-recording calibration (lab record, task 109): the table
    # reproduces the factors that were validated, flags the held curve, and
    # scales the recording term only -- the within-recording error is kept.
    check("between_factor(436 us, 50 blocks), the validated value",
          mc.between_factor(436.0, 50)[0], 1.649, 0.002)
    check("between_factor(100 us, 10 blocks), the windowed value",
          mc.between_factor(100.0, 10)[0], 1.532, 0.002)
    check_true("between_factor flags a recording past the curve",
               not mc.between_factor(640.0, 50)[1]
               and mc.between_factor(3200.0, 50)[1])
    _e3 = mc.combined_error(_flat, hc, M_DA, span_us=436.0, n_blocks=50)
    _F3 = mc.between_factor(436.0, 50)[0]
    check_true("between-recording: recording term x F, dof and the "
               "within-recording sd kept",
               _e3["kind"] == "between-recording"
               and _e2["kind"] == "within-recording"
               and np.isclose(_e3["var_total_u"], _F3 * _mk.var(ddof=1)
                              * (1.0 + 1.0 / 16), rtol=1e-9)
               and np.isclose(_e3["dof"], 15.0, rtol=1e-9)
               and np.isclose(_e3["sd_within_K"], _e2["sd_K"], rtol=1e-12)
               and np.isclose(_e3["sd_K"], np.sqrt(_F3) * _e2["sd_K"],
                              rtol=1e-9))
    _e4 = mc.combined_error(_eq, hc, M_DA, span_us=436.0, n_blocks=50)
    check_true("between-recording: no recording term, nothing to scale",
               np.isclose(_e4["sd_K"], _e1["sd_K"], rtol=1e-12))

# ---------------------------------------------------------------------------
# The batch queue (pyrometer.batch, tools/flight_queue.py). The refusals are
# data-free; the run needs external/ for the heat capacity and the MC. The
# queue is driven through its CLI in a subprocess, not in-process: a spawned
# worker re-imports the main module, and this script has no __main__ guard.
# ---------------------------------------------------------------------------
from pyrometer import batch

print()
print("--- batch queue: refusals " + "-" * 47)
_bq_base = dict(m_da=1060.56, natoms=150, clock_lo_us=0.0, clock_hi_us=501.0,
                n_ions=1, drive_axis=1, gas="n2", n_ens=10, n_steps=10)
check_true("a non-N2 gas is refused",
           _refuses(lambda: batch.check_params(**dict(_bq_base, gas="he"))))
check_true("an empty CLOCK window is refused",
           _refuses(lambda: batch.check_params(
               **dict(_bq_base, clock_lo_us=501.0))))
check_true("the column list carries every shared parameter",
           all(p in batch.COLUMNS for p in batch.PARAMS))
# A CSV written before task 231 (licensed / failing_gates / shape_verdict)
# still reads, its retired columns renamed; a queue will not append to it.
_v1_tmp = tempfile.mkdtemp(prefix="pyrometer-csv-v1-")
try:
    _v1_csv = os.path.join(_v1_tmp, "old.csv")
    _v1_row = {c: "" for c in batch.COLUMNS_V1}
    _v1_row.update(file="a.txt.gz", status="ok", licensed="no",
                   failing_gates="no_bimodal_driven_component",
                   shape_verdict="coherent")
    with open(_v1_csv, "w", encoding="utf-8", newline="") as _fh:
        _fh.write(",".join(batch.COLUMNS_V1) + "\n")
        _fh.write(",".join(_v1_row[c] for c in batch.COLUMNS_V1) + "\n")
    _v1_read = batch.read_csv(_v1_csv)
    _v1_refused = _refuses(lambda: batch.read_csv(_v1_csv, current_only=True))
finally:
    shutil.rmtree(_v1_tmp, ignore_errors=True)
check_true("a pre-change batch CSV reads with its retired columns renamed, "
           "and a queue refuses to append to it",
           len(_v1_read) == 1 and _v1_read[0]["legacy_licensed"] == "no"
           and _v1_read[0]["legacy_failing_gates"] == "no_bimodal_driven_component"
           and _v1_read[0]["shape_class"] == "coherent"
           and "licensed" not in _v1_read[0] and _v1_refused
           and set(batch.COLUMNS_V1) - set(batch.COLUMNS_V2)
           == {"licensed", "failing_gates", "shape_verdict"})

if not _HAVE_EXTERNAL:
    SKIPPED.append("batch queue run skipped -- needs external/GetIonSPA. "
                   "Run `uv run tools/bootstrap.py` first.")
else:
    import subprocess
    print()
    print("--- batch queue: two workers on the example export " + "-" * 22)
    _bq_tmp = tempfile.mkdtemp(prefix="pyrometer-batch-")
    try:
        _bq_src = os.path.join(pyrometer.EXAMPLE_DIR, "data",
                               "bradykinin-1plus-35Vguard.txt.gz")
        _bq_good = os.path.join(_bq_tmp, "good.txt.gz")
        _bq_bad = os.path.join(_bq_tmp, "later.txt.gz")
        shutil.copy(_bq_src, _bq_good)
        with gzip.open(_bq_bad, "wt") as fh:     # a header and no data rows
            fh.write('"Ion N","TOF","X","Y","Z","Vx","Vy","Vz"\n')
        _bq_csv = os.path.join(_bq_tmp, "summary.csv")
        _bq_cmd = [sys.executable,
                   os.path.join(pyrometer.ROOT, "tools", "flight_queue.py"),
                   _bq_good, _bq_bad, "--out", _bq_csv, "--workers", "2",
                   "--m-da", "1060.56", "--natoms", "150",
                   "--clock-us", "0", "501", "--n-ens", "400",
                   "--n-steps", "1500"]

        def _bq_run():
            return subprocess.run(_bq_cmd, capture_output=True, text=True,
                                  encoding="utf-8", timeout=900)

        _bq1 = _bq_run()
        _bq_rows = {r["file"]: r for r in batch.read_csv(_bq_csv)}
        _g = _bq_rows.get("good.txt.gz", {})
        check_true("one row per file, the bad one an error row (exit 1)",
                   _bq1.returncode == 1 and len(_bq_rows) == 2
                   and _g.get("status") == "ok"
                   and _bq_rows.get("later.txt.gz", {}).get("status")
                   == "error")
        if _bq1.returncode not in (0, 1):
            print("     " + (_bq1.stderr or _bq1.stdout)[-1500:])
        check_true("the row resolves to tier 2 (no store key) with its "
                   "systematic band",
                   _g.get("tier") == "2" and _g.get("dT_sys_lo_K", "") != ""
                   and float(_g["dT_sys_lo_K"]) < float(_g["dT_sys_hi_K"])
                   < 0.0)
        # Until task 231 the row carried `licensed` and `failing_gates`;
        # since then its diagnostics, which gate nothing.
        check_true("T_u, T_cm and the spread are finite; the row carries "
                   "its diagnostics",
                   all(np.isfinite(float(_g.get(k, "nan"))) for k in
                       ("T_u_K", "T_cm_K", "sigma_T_spread_K",
                        "bimodality_time_weighted"))
                   and _g.get("shape_class") in ("boltzmann", "coherent", "mixture")
                   and _g.get("bimodality_undetermined") in ("yes", "no")
                   and "diagnostics_warning" in _g and "licensed" not in _g)
        # Fix the bad file, rerun: the finished row is skipped, the error
        # retried, and the superseded error row compacted away.
        shutil.copy(_bq_src, _bq_bad)
        _bq2 = _bq_run()
        _bq_all = batch.read_csv(_bq_csv)
        check_true("a rerun skips the finished file and retries the error",
                   _bq2.returncode == 0
                   and "skip  good.txt.gz" in _bq2.stdout
                   and "[1/1] ok    later.txt.gz" in _bq2.stdout)
        check_true("the superseded error row is dropped, finished rows kept",
                   [(r["file"], r["status"]) for r in _bq_all]
                   == [("good.txt.gz", "ok"), ("later.txt.gz", "ok")]
                   and _bq_all[0]["T_u_K"] == _g.get("T_u_K"))
        check_true("the seed follows the file name, not the worker: the "
                   "two copies differ",
                   _bq_all[0]["T_u_K"] != _bq_all[1]["T_u_K"])
    finally:
        shutil.rmtree(_bq_tmp, ignore_errors=True)

# ---------------------------------------------------------------------------
# docs/: every `pyrometer.*` name a public doc cites (the glossary's "Where it
# enters" lines above all) must still resolve, so a rename cannot orphan an
# entry silently. Import and getattr only: nothing is called.
# ---------------------------------------------------------------------------
import glob as _glob
import importlib as _importlib


_doc_aliases = set()


def _resolves(dotted):
    parts = dotted.split(".")
    for cut in range(len(parts), 0, -1):
        try:
            obj = _importlib.import_module(".".join(parts[:cut]))
        except ImportError:
            continue
        try:
            for attr in parts[cut:]:
                obj = getattr(obj, attr)
        except AttributeError:
            return False
        except DeprecationWarning:      # an alias: it resolves, renamed
            _doc_aliases.add(dotted)
        return True
    return False


print()
print("--- docs/: cited package names resolve " + "-" * 35)
_doc_names = {}
for _doc in sorted(_glob.glob(os.path.join(pyrometer.ROOT, "docs", "*.md"))):
    with open(_doc, encoding="utf-8") as _fh:
        for _name in re.findall(r"`(pyrometer(?:\.[A-Za-z_]\w*)+)(?:\(\))?`",
                                _fh.read()):
            _doc_names.setdefault(_name, os.path.basename(_doc))
_unresolved = sorted(n for n in _doc_names if not _resolves(n))
check_true("{} distinct pyrometer.* names cited in docs/*.md all "
           "resolve".format(len(_doc_names)),
           bool(_doc_names) and not _unresolved)
for _name in _unresolved:
    print("     {} ({}) does not resolve".format(_name, _doc_names[_name]))
for _name in sorted(_doc_aliases):
    print("     note: {} ({}) is a deprecated alias".format(
        _name, _doc_names[_name]))

# ---------------------------------------------------------------------------
# docs/: every value a public doc quotes from a constant still equals it. The
# marker form is stated in docs/reported-quantities.md's header: a number (or
# "A to B"), optionally a unit or %, then the constant's name in parentheses,
# e.g. 3200 us (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`). Subscripts and attributes
# after the name are allowed (`...CORRECTION_TIERS[0].leaves`). Compared at the
# precision printed; a range against a pair or a sequence's min and max; a
# whole number against a non-text collection's length; anything else by
# looking for the printed number in the constant's text.
# ---------------------------------------------------------------------------
_NUM = r"[+\-−]?\d+(?:\.\d+)?"
_MARKER = re.compile(
    r"(?<![\d.])(?P<a>" + _NUM + r")(?:\s+to\s+(?P<b>" + _NUM + r"))?"
    r"(?P<pct>\s*%)?(?:[ \t]+[^\s(`%]{1,12})?\s+"
    r"\(`(?P<ref>pyrometer(?:\.\w+)+(?:\[(?:\d+|\"[^\"]*\")\]|\.\w+)*)`\)")


def _eval_ref(ref):
    head = re.match(r"pyrometer(?:\.\w+)+", ref).group(0)
    parts = head.split(".")
    for cut in range(len(parts), 0, -1):
        try:
            obj = _importlib.import_module(".".join(parts[:cut]))
            break
        except ImportError:
            continue
    for attr in parts[cut:]:
        obj = getattr(obj, attr)
    for key, attr in re.findall(r"\[(\d+|\"[^\"]*\")\]|\.(\w+)",
                                ref[len(head):]):
        obj = getattr(obj, attr) if attr else (
            obj[int(key)] if key[0].isdigit() else obj[key.strip('"')])
    return obj


def _texts(v, depth=0):
    if isinstance(v, str):
        return [v]
    if depth > 2:
        return []
    items = (v.values() if isinstance(v, dict) else
             v if isinstance(v, (list, tuple, set)) else
             vars(v).values() if hasattr(v, "__dict__") else ())
    return [t for x in items for t in _texts(x, depth + 1)]


def _is_num(x):
    return isinstance(x, (int, float, np.integer, np.floating)) \
        and not isinstance(x, bool)


def _marker_ok(a, b, pct, v):
    scale = 100.0 if pct else 1.0

    def close(s, want):
        s = s.replace("−", "-")
        dec = len(s.split(".")[1]) if "." in s else 0
        return abs(float(s) / scale - float(want)) <= \
            0.5 * 10.0 ** -dec / scale * 1.0001 + 1e-15
    if _is_num(v):
        return b is None and close(a, v)
    if isinstance(v, (list, tuple)) and v and all(_is_num(x) for x in v):
        return b is not None and close(a, min(v)) and close(b, max(v))
    if isinstance(v, (dict, list, tuple, set)) and not all(
            isinstance(x, str) for x in (v.values() if isinstance(v, dict)
                                         else v)):
        return b is None and not pct and a.isdigit() and int(a) == len(v)
    have = {float(t) for t in re.findall(r"\d+(?:\.\d+)?",
                                         " ".join(_texts(v)))}
    return all(abs(float(s.replace("−", "-"))) in have
               for s in ([a] if b is None else [a, b]))


print()
print("--- docs/: quoted values match their constants " + "-" * 26)
_n_markers = 0
for _doc in sorted(_glob.glob(os.path.join(pyrometer.ROOT, "docs", "*.md"))):
    with open(_doc, encoding="utf-8") as _fh:
        _txt = _fh.read()
    for _m in _MARKER.finditer(_txt):
        _n_markers += 1
        _a, _b, _pct, _ref = (_m.group("a"), _m.group("b"),
                              bool(_m.group("pct")), _m.group("ref"))
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                _ok = _marker_ok(_a, _b, _pct, _eval_ref(_ref))
        except (AttributeError, KeyError, IndexError, ValueError,
                TypeError) as _exc:
            _ok = False
            print("     {} does not evaluate: {}".format(_ref, _exc))
        check_true("{}: {}{}{} matches {}".format(
            os.path.basename(_doc), _a, " to " + _b if _b else "",
            " %" if _pct else "", _ref[len("pyrometer."):])
            .replace("−", "-"), _ok)
check_true("{} value markers found in docs/*.md".format(_n_markers),
           _n_markers > 0)

# ---------------------------------------------------------------------------
# docs/: every relative link between the public docs resolves, anchors
# included, with headings slugged the way GitHub renders them.
# ---------------------------------------------------------------------------


def _slugs(md_text):
    out = set()
    for h in re.findall(r"(?m)^#{1,6}\s+(.+?)\s*$", md_text):
        out.add(re.sub(r"[^\w\- ]", "", h.lower()).replace(" ", "-"))
    return out


print()
print("--- docs/: links between the docs resolve " + "-" * 32)
_bad_links, _n_links = [], 0
_docs_dir = os.path.join(pyrometer.ROOT, "docs")
for _doc in sorted(_glob.glob(os.path.join(_docs_dir, "*.md"))):
    with open(_doc, encoding="utf-8") as _fh:
        _txt = _fh.read()
    for _target in re.findall(r"\]\(([^)\s]+)\)", _txt):
        if re.match(r"[a-z]+:", _target):
            continue
        _n_links += 1
        _file, _, _anchor = _target.partition("#")
        _path = os.path.normpath(os.path.join(_docs_dir, _file)) if _file \
            else _doc
        if not os.path.isfile(_path):
            _bad_links.append((os.path.basename(_doc), _target))
            continue
        if _anchor:
            with open(_path, encoding="utf-8") as _fh:
                if _anchor not in _slugs(_fh.read()):
                    _bad_links.append((os.path.basename(_doc), _target))
check_true("{} relative links in docs/*.md resolve, anchors included".format(
    _n_links), not _bad_links)
for _d, _t in _bad_links:
    print("     {}: {} does not resolve".format(_d, _t))

# ---------------------------------------------------------------------------
# The SIMION recording guide and the program it ships, held to each other.
# Nothing here can fly SIMION, so the check is on names: every HS1 adjustable
# the guide's prose names must be one pyrometer_hs1.lua declares (SIMION gives
# each file only the adjustables it declares, so an undeclared one reads nil
# there), and the guide's table of printed keys must be exactly the keys of
# the program's printed condition table.
# ---------------------------------------------------------------------------
print()
print("--- docs/: the recording guide matches pyrometer_hs1.lua " + "-" * 17)
with open(os.path.join(_docs_dir, "simion-recording-guide.md"),
          encoding="utf-8") as _fh:
    _guide = _fh.read()
with open(os.path.join(pyrometer.ROOT, "examples", "simion",
                       "pyrometer_hs1.lua"), encoding="utf-8") as _fh:
    _lua = _fh.read()
_lua_code = re.sub(r"(?m)--.*$", "", _lua)
_declared = set(re.findall(r"(?m)^\s*adjustable\s+(_\w+)", _lua_code))
_prose = re.sub(r"(?s)```.*?```", "", _guide)
_named = set(re.findall(r"`(_\w+)`", _prose))
check_true("{} HS1 adjustables the guide names are all declared by the "
           "program".format(len(_named)), _named and _named <= _declared)
for _n in sorted(_named - _declared):
    print("     {} is named in the guide, not declared in the program"
          .format(_n))
_cond = re.search(r"(?s)condition\s*=\s*\{(.*?)\}", _lua_code)
_printed = set(re.findall(r"(?m)^\s*(\w+)\s*=", _cond.group(1))) \
    if _cond else set()
_rows = re.search(r"(?s)\| Printed key \|.*?\n\n", _guide)
_tabled = set()
if _rows:
    for _line in _rows.group(0).splitlines()[2:]:
        if _line.startswith("|"):
            _tabled |= set(re.findall(r"`(\w+)`", _line.split("|")[1]))
check_true("the guide's printed-key table is the program's {} condition "
           "keys".format(len(_printed)), _printed and _tabled == _printed)
for _n in sorted(_printed ^ _tabled):
    print("     {} is in {} only".format(
        _n, "the program" if _n in _printed else "the guide"))

# ---------------------------------------------------------------------------
# The worked examples, executed. Needs the dev group (nbclient/ipykernel,
# which are deliberately not runtime dependencies) *and* external/, since the
# notebooks run the MC. Mirrors the _HAVE_EXTERNAL gate above, so a bare
# clone still passes. Three notebooks run: the walkthrough on the 2+ file at
# tier 3, the reporting companion on the 2+ and 1+ files together, and the
# tier-3 notebook (docs/tier3-guide.md's steps, lab record, task 228).
# ---------------------------------------------------------------------------
try:
    import nbclient
    import nbformat
    _HAVE_NB = True
except ImportError:
    _HAVE_NB = False


def _run_notebook(path):
    """Execute one notebook in memory; return (error or None, stream text)."""
    doc = nbformat.read(path, as_version=4)
    client = nbclient.NotebookClient(
        doc, timeout=1800, kernel_name="python3",
        resources={"metadata": {"path": pyrometer.ROOT}})
    try:
        client.execute()
        err = None
    except Exception as exc:                                    # noqa: BLE001
        err = "{}: {}".format(type(exc).__name__, exc)
    text = "".join(o.get("text", "") for c in doc.cells
                   if c.cell_type == "code" for o in c.get("outputs", [])
                   if o.output_type == "stream")
    return err, text


def _missing(text, want):
    """The strings of `want` absent from `text`; a tuple is alternatives."""
    miss = [w for w in want if not any(
        a in text for a in ((w,) if isinstance(w, str) else w))]
    if miss:
        print("     missing from the output: {}".format(miss))
    return miss


if not (_HAVE_NB and _HAVE_EXTERNAL):
    SKIPPED.append(
        "notebooks not executed -- need {}. Run `uv sync --group dev`{}."
        .format(" and ".join(
            ([] if _HAVE_NB else ["the dev group (nbclient/ipykernel)"])
            + ([] if _HAVE_EXTERNAL else ["external/GetIonSPA"])),
            "" if _HAVE_EXTERNAL else " and `uv run tools/bootstrap.py`"))
else:
    print()
    print("--- the walkthrough, executed end to end " + "-" * 32)
    _nb_err, _text = _run_notebook(_NB_PATHS["walkthrough"])
    check_true("every walkthrough cell runs", _nb_err is None)
    if _nb_err:
        print("     " + _nb_err.replace("\n", "\n     ")[:1500])
    else:
        # Not just "it ran": the temperature cells must produce finite
        # numbers. A notebook that silently took the HAVE_EXTERNAL skip
        # branch would otherwise pass this check having computed nothing.
        check_true("the estimator ladder actually ran and reported",
                   not _missing(_text, (
                       "T_rs", "T_cm", "T_u", "Z_K",
                       "verdict: coherent",
                       "of pure recording artefact")))
        _nums = re.findall(r"T_u\s+(\d+\.\d+) K", _text)
        check_true("every temperature cell produced a finite number "
                   "({} T_u readings)".format(len(_nums)),
                   bool(_nums) and all(np.isfinite(float(x)) for x in _nums))
        # The 2+ file reaches tier 3 on its sidecar's measured f; the live
        # diagnostics on the short pool are shown beside the ones of record.
        # Until task 231 this read "the licence of record".
        # The width is the store's BK-sweep-35V, 1.997 (lab record, tasks 125
        # and 241; 1.939 on the April 2025 N2 pseudo-atom fit).
        check_true("the walkthrough reports at tier 3 on its measured f, its "
                   "diagnostics live and of record, and the chronological width",
                   not _missing(_text, (
                       "residual f divided out, tier 3 (per-condition "
                       "self-consistent)",
                       "reported at tier 3 (per-condition self-consistent)",
                       "diagnostics of record, from the sidecar",
                       "live diagnostics, on this file's own",
                       "undetermined: 436 us < 3200 us",
                       "chronological width at this condition "
                       "(sc.CHRONOLOGICAL_WIDTHS): 2.00")))
        check_true("T_u at tier 2 is printed beside the tier-3 T_u_f",
                   "PRIMARY, tier 2 (recoil-corrected exogenous)" in _text)

        # docs/reporting-guide.md's worked example quotes the notebook's
        # reported line verbatim; the numbers must still be the notebook's.
        # Same words, and every number within 2 % or its printed half-unit.
        _NB_LINE = ("T_u  ", "T_u_f  ", "T_cm  ", "width  ", "shape  ")
        _got = [ln for ln in _text.splitlines() if ln.startswith(_NB_LINE)]
        with open(os.path.join(pyrometer.ROOT, "docs", "reporting-guide.md"),
                  encoding="utf-8") as _fh:
            _blk = re.search(r"## A worked example.*?```text\n(.*?)```",
                             _fh.read(), re.S)
        _quoted = _blk.group(1).splitlines() if _blk else []

        def _same_line(q, g, _n=r"[+-]?\d+(?:\.\d+)?"):
            if re.sub(_n, "#", q).split() != re.sub(_n, "#", g).split():
                return False
            for x, y in zip(re.findall(_n, q), re.findall(_n, g)):
                dec = len(x.split(".")[1]) if "." in x else 0
                if abs(float(x) - float(y)) > max(
                        0.02 * abs(float(y)), 0.5 * 10.0 ** -dec) + 1e-12:
                    return False
            return True
        check_true("the reporting guide's worked example is the notebook's "
                   "reported line ({} lines)".format(len(_quoted)),
                   len(_quoted) == len(_got) >= 4
                   and all(_same_line(q, g) for q, g in zip(_quoted, _got)))
        if not len(_quoted) == len(_got) >= 4:
            print("     guide {} lines, notebook {} lines".format(
                len(_quoted), len(_got)))

    print()
    print("--- the reporting companion, executed end to end " + "-" * 24)
    _nb_err, _text = _run_notebook(_NB_PATHS["companion"])
    check_true("every companion cell runs", _nb_err is None)
    if _nb_err:
        print("     " + _nb_err.replace("\n", "\n     ")[:1500])
    else:
        check_true("both files reported, each at its own tier",
                   not _missing(_text, (
                       "1. T_u", "tier 3 (per-condition self-consistent)",
                       "tier 2 (recoil-corrected exogenous)")))
        # Until task 231 the 1+ contrast was refused its width; since task
        # 230 both report the resampled width as a control, the bimodality beside.
        check_true("both files report the resampled width as a control, each "
                   "with its drive-axis bimodality beside it",
                   not _missing(_text, (
                       "width    resampled sigma_u/sigma_B",
                       "drive-axis bimodality 1.00 of record",
                       "(undetermined)")))
        check_true("the one-tier demonstration: the mixed table resolves to "
                   "tier 2, tier 3 is refused, the 2+ file alone reaches it",
                   not _missing(_text, (
                       "TABLE resolves to tier 2", "tier=3 refused:",
                       "the 2+ file alone resolves to tier 3")))
        check_true("tier 0 is printed as a difference, labelled prohibited",
                   "PROHIBITED as a temperature" in _text)
        check_true("the time-resolved trace states its tier-2 cap",
                   "time-resolved cap" in _text)
        check_true("the live self-consistent reproduction is off by default",
                   "RUN_SC is False: skipped." in _text)
        # the tier-3 arithmetic done in the open matches the package's own
        _m = re.search(r"T_u_f tier 3\s+(\d+\.\d+) K.*?\n.*?\n"
                       r"package's own\s+(\d+\.\d+) K", _text)
        check_true("the open tier-3 arithmetic equals mc.apply_tier's",
                   bool(_m) and _m.group(1) == _m.group(2))

    print()
    print("--- the tier-3 notebook, executed end to end " + "-" * 28)
    # docs/tier3-guide.md's steps: the shipped file read by a dry run, a
    # synthetic stand-in read and measured at toy size through the driver,
    # the toy sidecar stamped, and the shipped sidecar at tier 3.
    _t0_t3nb = _time.time()
    _nb_err, _text = _run_notebook(_NB_PATHS["tier3"])
    check_true("every tier-3 notebook cell runs", _nb_err is None)
    if _nb_err:
        print("     " + _nb_err.replace("\n", "\n     ")[:1500])
    else:
        # Until task 231 the shipped file was refused by name here
        # (plateau_shorter_than_bimodality_floor, exit 2); since task 230 the
        # dry run reads it and the script's exit 2 is a missing drive axis.
        check_true("the shipped file is read, its bimodality undetermined; the "
                   "script refuses a missing drive axis (exit 2)",
                   not _missing(_text, (
                       "bimodality undetermined: True",
                       "exit status 2", "drive_axis_unknown")))
        # Until task 231 the driver's line read "synthetic: LICENSED"; since
        # task 230 it prints the shape class and the reading behind it.
        check_true("the stand-in reads boltzmann in the dry run and its production "
                   "cost printed", not _missing(_text, (
                       "synthetic: shape class boltzmann",
                       "shape class boltzmann on the de-weighted collision stream",
                       "serial 39.9 min on one core")))
        check_true("the toy measurement writes a sidecar stamped toy-size, and "
                   "a second call is refused", not _missing(_text, (
                       "wrote ", "toy_size      True", "TOY SIZE, not a store entry",
                       "refused: sidecar_exists")))
        check_true("the shipped sidecar reports at tier 3 beside its tier-2 "
                   "companion, and the off-domain warning is shown",
                   not _missing(_text, (
                       "tier 3 (per-condition self-consistent)",
                       "tier 2 (recoil-corrected exogenous)",
                       "domain warning: None",
                       "applied at T_gas 350 K: tier 3 | raised: 1 warning(s)")))
    print("     (tier-3 notebook: {:.1f} s)".format(_time.time() - _t0_t3nb))

print()
if SKIPPED:
    for s_ in SKIPPED:
        print("SKIPPED:", s_)
if FAIL:
    print("FAILED:", ", ".join(FAIL))
    sys.exit(1)
print("all checks passed" + (" ({} check group(s) skipped -- see above)"
                             .format(len(SKIPPED)) if SKIPPED else ""))

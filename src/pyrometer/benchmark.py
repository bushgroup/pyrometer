"""The task 08 benchmark set: the conditions tasks 03-06 are compared on.

Why this is code rather than a table in a note: every estimator in this
project consumes an *event pool*, so "the same condition" only means anything
if the pool is byte-identical between tasks.  `case(key).pool()` returns the
same `(v_ion, tof, m_da)` in every session, from the one master seed.

Two kinds of case:

* **real** -- a `data-sample` trajectory (lab repo), optionally restricted to
  a time window.  The windows matter: `trapped_BK_10Vamp_2.5Torr_25Vguard.txt.gz` is
  not a 25 V guard trajectory, it is a whole CLOCK activation sequence
  (5 V guard for 0-3200 us, ramp, 25 V for 3600-6800 us, ramp, 5 V for
  7200-10400 us -- stated in the CLOCK Figure-5 notebook, lab record task 08,
  and visible as v_rms 247 -> 436 -> 252 m/s).  Pooling it whole mixes two
  conditions and manufactures a tail-heavy signature that is
  not a property of either.  Tasks 03/04/06 used the pooled file.
  `trapped_UBQ_10Vamp_2.5Torr_25Vguard.txt.gz` ("UBQ 25Vguard") is the same
  hazard on a second ion: an identically-timed whole CLOCK sequence at BK's
  exact instrument conditions, added to the registry by task 12 as
  `UBQ-preCLOCK` / `UBQ-CLOCK` / `UBQ-postCLOCK` -- segmented, never pooled.
* **synthetic** -- a generator with known truth, used to calibrate the metric
  and to place the real cases on a mechanism axis.  All synthetic pools are
  produced as *recorded* pools, i.e. passed through the same collision-rate
  acceptance that makes a SIMION event line, so the metric's Maxwellian null
  applies to them unchanged.  (Tasks 03/04's synthetic controls skipped that
  step, which is worth ~0.008 in `<s^4>/<s^2>^2` at these driving levels --
  the same size as the effects being measured.)

Metric values for every case are in
the task 08 benchmark_set.json (lab record), written by
its map.py; this module deliberately holds only the definitions, so importing
it is cheap and cannot go stale against a results file.
"""

import numpy as np

from . import DA, KB, MG, T_GAS
from . import data as _data
from . import deprecated
from . import metric as _metric
from .physics import mean_rel_speed
from .rng import stream

# Mean time between recorded collisions, microseconds.  Matched to the real
# files (BK: 1.46e6 events over 10.4 ms) so that a window length in us means
# the same thing for synthetic and real cases.
DT_US = 1.0 / 140.0

# The one setting `metric.assess` must be called at for every case in
# `benchmark_set.json`, real or synthetic.  `Z_K` is referenced to a
# *measured* noise floor whose value moves with these (task 12 finding 3), so
# a quoted `Z_K` is only comparable to another quoted at the same settings --
# task 21 found `map.py` and `datasets.py` had drifted apart (40/150/5/8 vs
# 50/200/6/10).  Both scripts import this constant instead of hard-coding
# their own numbers so they cannot drift again.
METRIC_SETTINGS = dict(n_blocks=50, n_boot=200, n_gas=6, n_null=10)

# CLOCK activation sequence segments, from the Figure-5 notebook.
CLOCK_SEGMENTS = {"preCLOCK": (0.0, 3200.0),
                  "CLOCK": (3600.0, 6800.0),
                  "postCLOCK": (7200.0, 10400.0)}


# ---------------------------------------------------------------------------
# Synthetic generators.  Each returns a *time-weighted* pool; `record()` turns it
# into a recorded (collision-sampled) one.
# ---------------------------------------------------------------------------

def record(v, rng, tof=None):
    """Accept events with probability ~ nu_HS(|v|): what SIMION HS1 records."""
    p = mean_rel_speed(np.sqrt(np.einsum("ij,ij->i", v, v)))
    keep = rng.random(v.shape[0]) < p / p.max()
    if tof is None:
        return v[keep], np.arange(int(keep.sum())) * DT_US
    return v[keep], tof[keep]


def _excess_variance(mi, T_target):
    """Per-component ion velocity variance above thermal that puts the
    relative-speed distribution at T_target (task 03's control construction)."""
    mu = mi * MG / (mi + MG)
    var_hot = KB * T_target / mu - KB * T_GAS / MG
    return var_hot - KB * T_GAS / mi


def thermal_time_weighted(n, mi, T_target, rng):
    """Isotropic Maxwellian ion whose f(s) is Boltzmann at T_target."""
    var = KB * T_GAS / mi + _excess_variance(mi, T_target)
    return rng.normal(0.0, np.sqrt(var), (n, 3))


def coherent_time_weighted(n, mi, T_target, fc, rng):
    """Fraction `fc` of the excess KE moved into a coherent oscillation.

    The CLOCK Fig. 6A mechanism: a bimodal, near-fixed-|v| velocity in one
    dimension instead of a thermal spread, at fixed <v^2>.  Tail-deficient.
    """
    excess = _excess_variance(mi, T_target)
    v = rng.normal(0.0, np.sqrt(KB * T_GAS / mi + (1.0 - fc) * excess),
                   (n, 3))
    v[:, 0] += np.sqrt(6.0 * fc * excess) * np.sin(rng.uniform(0, 2 * np.pi, n))
    return v


def mixture_time_weighted(n, mi, T_target, cv, rng, n_episodes=200):
    """Local temperature wandering between contiguous episodes, CV = `cv`.

    Parameterised so that the local relative-kinetic-energy temperature (what
    `metric.heterogeneity` measures) has coefficient of variation `cv` in
    expectation over the episode draw, with the *pool* mean landing on
    `T_target` exactly (not just in expectation -- see below), and so a pure
    mixture reads <s^4>/<s^2>^2 = (5/3)(1 + cv^2) in the realised `CV_T`.
    Tail-heavy.  `n_episodes` sets the wander timescale: few long episodes are
    slow superstatistics, many short ones are fast heterogeneity the ion
    averages over.

    Per-episode ion variance is `KB*T_GAS/mi + f*excess`, i.e. only the
    *excess* over the ion's own thermal variance wanders; the episode-`k`
    local temperature is then `T_GAS + f_k*(T_target - T_GAS)`, floored at
    `T_GAS` exactly when `f_k = 0` (an ion in equilibrium with the bath, no
    excess KE -- the natural physical floor, not an arbitrary one). `f` is
    drawn Gamma-distributed (mean 1 exactly after renormalising, no negative
    tail) with its own CV inflated by `T_target/(T_target - T_GAS)` so that
    the *local temperature*'s CV comes out at `cv`. Because `f >= 0` always,
    episode variance never needs clipping to stay positive -- fixing task
    21's defect 2, where scaling the *whole* `<s^2>` (gas contribution
    included) by `f` let `a_w` fall below the fixed gas floor for a
    non-negligible fraction of episodes (9.5% at `cv` = 0.30), forcing a
    floor-clip that pulled the pool mean up by +5.8 K off its `T_target`
    label.
    """
    if cv <= 0.0:
        f = np.ones(n_episodes)
    else:
        cv_f = cv * T_target / (T_target - T_GAS)
        shape = 1.0 / cv_f ** 2
        f = rng.gamma(shape, 1.0 / shape, n_episodes)
        f = f / f.mean()
    excess = _excess_variance(mi, T_target)
    var_w = KB * T_GAS / mi + f * excess
    bounds = np.array_split(np.arange(n), n_episodes)
    v = np.empty((n, 3))
    for k, ii in enumerate(bounds):
        v[ii] = rng.normal(0.0, np.sqrt(var_w[k]), (ii.size, 3))
    return v


# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------

class Case:
    """One benchmark condition.  `pool()` -> (v_ion, tof, m_da).

    `pool()` is the **recorded** (collision) pool on every case, real or
    synthetic: the benchmark is where the shape metric's Maxwellian null is
    built, and that null is the recorded pool (lab record, task 138, which
    decided the synthetic cases stay collision-only). `timestep()` is the
    real case's time stream over the same window when its file of record
    carries a companion, else None -- every file of record, so far; a
    synthetic case has none (its time-weighted generator *is* a time pool;
    `time_stream` turns one into the triple a consumer takes).
    """

    def __init__(self, key, kind, m_da, role, note, maker, timestep=None):
        self.key = key
        self.kind = kind          # "real" | "synthetic"
        self.m_da = m_da
        self.role = role          # "control" | "mild" | "moderate" | "extreme"
        self.note = note
        self._maker = maker
        # `_real`'s maker carries its own time-stream reader; a synthetic
        # maker carries none
        self._timestep = (timestep if timestep is not None
                          else getattr(maker, "timestep", None))

    def pool(self):
        return self._maker()

    def timestep(self):
        """The flight's time stream, `(v m/s, tof us, ticks)`, or None."""
        return None if self._timestep is None else self._timestep()

    def __repr__(self):
        return "<Case {} {} {}>".format(self.key, self.kind, self.role)


def time_stream(v_amb, dt_us=DT_US, t0_us=0.0):
    """A synthetic time stream from a time-weighted pool. -> (v, tof, ticks).

    Rows equally spaced by `dt_us` from `t0_us`, one tick each: what a
    flight's companion file would hold for an ion whose velocity at the
    sample times is `v_amb`. The matching recorded pool is `record(v_amb,
    rng)`, so the two streams of one synthetic flight come from one time-weighted
    draw and a consumer's two paths can be checked against each other with
    no data (`tools/check_public.py`).
    """
    v_amb = np.asarray(v_amb, dtype=float)
    n = v_amb.shape[0]
    return (v_amb, t0_us + np.arange(n, dtype=float) * float(dt_us),
            np.ones(n, dtype=np.int64))


def _real(dataset_key, window=None):
    def make():
        d = _data.dataset(dataset_key)
        v, tof, _ = d.load(consumer="pyrometer.benchmark case {!r}".format(
            dataset_key))
        if window is not None:
            m = (tof >= window[0]) & (tof < window[1])
            v, tof = v[m], tof[m]
        else:
            # Task 18: the BK/UBQ-pooled hazard (a whole CLOCK sequence
            # fitted as one condition) must not recur silently. Cheap
            # (no MC, no fit) so it runs on every unwindowed load; only
            # warns, since the deliberate BK-pooled demonstration case is
            # unwindowed on purpose. See metric.detect_pooling.
            rec = _metric.detect_pooling(v, tof, rng=stream("pooling-check:" + dataset_key))
            if rec["flag"]:
                print("WARNING: benchmark._real({!r}) looks like it pools "
                      "multiple conditions (Z_pool={:.1f} over {:d} windows) "
                      "-- consider a window=... segment instead of the whole "
                      "file. See pyrometer.metric.detect_pooling / task 18.".format(
                          dataset_key, rec["Z_pool"], rec["n_windows"]))
        return v, tof, d.m_da
    make.timestep = _real_timestep(dataset_key, window)
    return make


def _real_timestep(dataset_key, window=None):
    """`Case.timestep` for a real case: the companion's rows over the
    case's window, read through `data.Dataset.load_flight`."""
    def make():
        d = _data.dataset(dataset_key)
        fl = d.load_flight(
            tof_range=window,
            consumer="pyrometer.benchmark case {!r}".format(dataset_key))
        return fl.timestep
    return make


def _synth(kind, m_da, n, T_target, rng_label, **kw):
    def make():
        rng = stream("benchmark:" + rng_label)
        mi = m_da * DA
        if kind == "thermal":
            v = thermal_time_weighted(n, mi, T_target, rng)
        elif kind == "coherent":
            v = coherent_time_weighted(n, mi, T_target, kw["fc"], rng)
        elif kind == "mixture":
            v = mixture_time_weighted(n, mi, T_target, kw["cv"], rng,
                                kw.get("n_episodes", 200))
        else:
            raise ValueError(kind)
        v, tof = record(v, rng)
        return v, tof, m_da
    return make


N_SYNTH = 1200000        # comparable to the real files' event counts
M_BK = 1060.56
M_UBQ = 8600.0


# ---------------------------------------------------------------------------
# The task 23 generated guard-voltage sweep: the real mechanism axis.
#
# Everything above this point placed the real conditions against *synthetic*
# mechanism axes, because no real instrument sweep existed (task 08's own
# caveat). These eight are that sweep -- 6+ ubiquitin at 15 Vpp / 3.0 Torr,
# guard 5-40 V, one axis, generated locally rather than recovered, with the
# coordinate convention and row semantics established at generation time
# (task 23; data-project/ubq-6plus/workbench.md).
#
# Two things make them different in kind from the legacy real cases:
#
#   * they reach further. Z_K runs -4.7 (5 V) to -65.4 (40 V), so the 40 V end
#     is past the synthetic `coherent-1.0` extreme (-27.5) and 3x the previous
#     strongest real case (UBQ-CLOCK, -20.4). The synthetic coherent axis is
#     now the *weaker* end of the available range.
#   * their window is not CLOCK_SEGMENTS. Same standard.lua ramp logic at
#     different rise/settle settings puts the plateau at (6300, 9500) us of a
#     15800 us flight -- see pyrometer.data.T_CLOCK_SWEEP. Applying
#     CLOCK_SEGMENTS here would silently window the pre-CLOCK hold instead.
#
# The 5 V file is a single condition throughout (its _guard_act equals
# _guard_init and this set's TW-bias offset is zero, so no electrode voltage
# moves), so `UBQ-sweep-05V` windows it only for comparable event counts, not
# because it needs segmenting.
# ---------------------------------------------------------------------------

# Roles by measured |Z_K| on the plateau, so the ladder reads mild -> extreme
# on the real axis the way the synthetic cases do on theirs.
_SWEEP_ROLE = {5: "mild", 10: "moderate", 15: "moderate", 20: "moderate",
               25: "moderate", 30: "extreme", 35: "extreme", 40: "extreme"}
_SWEEP_ZK = {5: -4.7, 10: -12.9, 15: -13.7, 20: -17.8, 25: -29.9, 30: -35.2,
             35: -56.3, 40: -65.4}


# The bk-2plus arm of the same sweep: 2+ bradykinin, 8.1x lighter, on the lab's
# improved CLOCK implementation (TW-bias offset 10 V rather than 0), which is
# what lets it run to 70 V guard. Three things make it complementary rather
# than a repeat:
#
#   * **It contains real Boltzmann conditions.** At 5 V guard the plateau reads
#     Z_K = +0.0, and the bias-10 holds read -1.2 to +1.4 across all 14 files.
#     Every UBQ condition, legacy or swept, is coherent-type; before this the
#     only Boltzmann cases in the set were synthetic.
#   * **Coherence has an onset here rather than being always-on.** Bimodality in
#     Vy is 0.97-0.98 up to 20 V guard and only reaches 3.35 at 70 V, where UBQ
#     is already 2.93 at 5 V. That is task 15 finding 4's omega/nu_drag
#     mechanism (nu_drag ~ m_g/m_i, so BK's is ~8x UBQ's) seen as a threshold.
#   * **It reaches much further in Kelvin.** T_rs 388 -> 1421 K and dT_coll
#     +0.19 -> -25.0 K, against UBQ's 370 -> 613 K and -0.46 -> -5.13 K.
#
# Its segment structure is NOT ubq's: the nonzero TW bias makes the bias ramps
# real, so there are three steady states. See pyrometer.data's T_PRE_BK /
# T_BIAS_BK / T_CLOCK_BK block -- applying T_PRE_SWEEP here would pool two
# conditions and a ramp.
_BK_SWEEP_ROLE = {5: "control", 10: "mild", 15: "moderate", 20: "moderate",
                  25: "moderate", 30: "moderate", 35: "moderate",
                  40: "moderate", 45: "moderate", 50: "extreme",
                  55: "extreme", 60: "extreme", 65: "extreme", 70: "extreme"}
_BK_SWEEP_ZK = {5: 0.0, 10: -4.6, 15: -7.4, 20: -14.3, 25: -19.5, 30: -29.0,
                35: -31.6, 40: -50.4, 45: -37.6, 50: -54.7, 55: -53.4,
                60: -70.3, 65: -49.8, 70: -72.9}
_BK_SWEEP_DTC = {5: 0.19, 10: 0.00, 15: -1.55, 20: -2.22, 25: -2.20,
                 30: -3.55, 35: -4.83, 40: -6.98, 45: -7.63, 50: -10.33,
                 55: -12.46, 60: -16.12, 65: -17.34, 70: -24.99}


def _bk_sweep_cases():
    """One case per BK plateau, plus one hold from each of its two bias levels.

    Roles are assigned on `dT_coll` rather than `Z_K`: over this axis `Z_K` is
    visibly non-monotonic at high driving (-50.4 at 40 V, -37.6 at 45, -54.7 at
    50), which is its documented 16 % reproducibility showing up, while
    `dT_coll` climbs smoothly from +0.19 to -25.0 K.
    """
    out = []
    for g in _data.BK_SWEEP_GUARDS:
        out.append(Case(
            "BK-sweep-{:02d}V".format(g), "real", M_BK, _BK_SWEEP_ROLE[g],
            "Bradykinin 2+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr N2, "
            "TW bias 10 V, {} V guard, the {}-{} us activated plateau of the "
            "generated sweep (task 23). Measured Z_K {:+.1f}, dT_coll "
            "{:+.2f} K.".format(g, int(_data.T_CLOCK_BK[0]),
                                int(_data.T_CLOCK_BK[1]), _BK_SWEEP_ZK[g],
                                _BK_SWEEP_DTC[g]),
            _real("BK-sweep {}Vgact".format(g), _data.T_CLOCK_BK)))
    # The two holds, both at guard 5 V, differing only in TW bias -- a
    # controlled pair that isolates what the bias offset does: it cools by
    # ~85 K (T_rs 475 -> 392) *and* changes the mechanism class from coherent
    # to Boltzmann. Taken from the 70 V file so they are independent pools from
    # BK-sweep-05V.
    out.append(Case(
        "BK-sweep-hold0", "real", M_BK, "mild",
        "Bradykinin 2+, guard 5 V, **TW bias 0 V**: the pre-CLOCK hold "
        "(0-3200 us) of the 70 V file. Reads coherent (Z_K ~ -4.5 to -7.5 over "
        "the 28 such windows in the sweep) at T_rs ~ 475 K.",
        _real("BK-sweep 70Vgact", _data.T_PRE_BK)))
    out.append(Case(
        "BK-sweep-hold10", "real", M_BK, "control",
        "Bradykinin 2+, guard 5 V, **TW bias 10 V**: the biased hold "
        "(5200-6200 us) of the 70 V file. Same guard as BK-sweep-hold0 and "
        "~85 K colder (T_rs 392.1 +/- 4.2 over 28 windows), and Boltzmann "
        "rather than coherent (Z_K -0.08 +/- 0.73) -- the pair isolates what "
        "the TW-bias offset does.",
        _real("BK-sweep 70Vgact", _data.T_BIAS_BK)))
    return out


# Task 36's charge-state arm: 1+ bradykinin at CLOCK Table S4's exact
# published conditions (10 Vpp / 2.5 Torr, guard 1-40 V). `tw_offset = 0.0`
# here, so the segment structure is ubq-6plus-like (T_CLOCK_SWEEP), not
# bk-2plus's five-window structure -- same window constant _sweep_cases()
# above uses.
#
# **40 V is deliberately excluded.** Two independent flights both end with
# the ion striking the board (|z| -> 3.150 mm) within ~70-1500 us of the
# guard ramp completing -- the CLOCK plateau there is a truncated, still-
# accelerating transient (v_rms still climbing past even the 35 V plateau's
# steady value when the flight ends), not a converged condition. Registered
# as a dataset (data.py) for the record, but not promoted here, the same way
# BK_DENSE_GUARDS is measured by sweep.py but withheld from CASES -- skipped
# out loud (estimators.py's "not_run" list), never silently. This is itself
# the charge-state arm's headline finding: the published implementation's
# 40 V row (Table S4, 701.2 +/- 10 K, uniquely wide CI) may be running close
# to this same ion-loss boundary, which bk-2plus's nonzero tw_offset bias
# was introduced specifically to move past ("fewer ion losses",
# data-project/bk-2plus/workbench.md).
_BK1_SWEEP_ROLE = {1: "mild", 2: "mild", 3: "mild", 4: "mild", 5: "control",
                   10: "mild", 15: "mild", 20: "moderate", 25: "moderate",
                   30: "extreme", 35: "extreme"}
_BK1_SWEEP_ZK = {1: +1.1, 2: +1.9, 3: +0.8, 4: +1.0, 5: +1.3, 10: -2.2,
                 15: -1.8, 20: -5.6, 25: -5.0, 30: -8.0, 35: -10.6}
_BK1_SWEEP_GUARDS = (1, 2, 3, 4, 5, 10, 15, 20, 25, 30, 35)   # excludes 40


def _bk1_sweep_cases():
    """One case per usable BK1 plateau, plus one independent 5 V hold.

    Visibly weaker coherence than bk-2plus at matched guards (e.g. 25 V:
    Z_K -5.0 here against bk-2plus's -19.5) -- the task 36 pre-registered
    prediction (halving the drive q*E and shrinking sigma pushes omega/nu_drag
    up, deeper into the deterministic regime) borne out in the sign of the
    difference, not just its existence.
    """
    out = []
    for g in _BK1_SWEEP_GUARDS:
        out.append(Case(
            "BK1-sweep-{:02d}V".format(g), "real", M_BK, _BK1_SWEEP_ROLE[g],
            "Bradykinin 1+, TW-SLIM stationary wave, 10 Vpp / 2.5 Torr N2 "
            "(CLOCK Table S4 conditions), {} V guard, the {}-{} us activated "
            "plateau of the task 36 charge-state-arm sweep. Measured Z_K "
            "{:+.1f}.".format(g, int(_data.T_CLOCK_SWEEP[0]),
                              int(_data.T_CLOCK_SWEEP[1]), _BK1_SWEEP_ZK[g]),
            _real("BK1-sweep {}Vgact".format(g), _data.T_CLOCK_SWEEP)))
    # Taken from the 40 V file's pre-CLOCK hold (0-6200 us) specifically, so
    # it is an independent pool from BK1-sweep-05V -- ubq-6plus's precedent.
    # This window predates the board strike (which only affects the CLOCK
    # and post segments of that file), so it is a perfectly ordinary hold.
    out.append(Case(
        "BK1-sweep-hold", "real", M_BK, "mild",
        "Bradykinin 1+, 10 Vpp / 2.5 Torr N2, guard 5 V: the pre-CLOCK hold "
        "(0-6200 us) of the 40 V file (taken before its board strike). Every "
        "file's hold is this same physical condition.",
        _real("BK1-sweep 40Vgact", _data.T_PRE_SWEEP)))
    return out


# Task 38: 1+ bradykinin on bk-2plus's conditions (the improved CLOCK
# implementation) -- data-project/bk-1plus-twbias-10/. tw_offset = 10.0 here
# (like bk-2plus, unlike bk1), so this is bk-2plus's five-window structure:
# T_CLOCK_BK for the plateau, T_PRE_BK/T_BIAS_BK/T_BIAS2_BK/T_POST_BK for the
# holds -- reused directly, the same constants bk-2plus's own cases use.
#
# **Stability ceiling measured at 50 V, not the pre-registered guess of
# "above 55 V".** 55-100 V all board-strike within 0-720 us of the CLOCK
# plateau opening (task 38; data.BK1TW10_TRUNC_GUARDS) -- confirmed 2/2 on
# 55 V with an independent collision-RNG draw, so this is a real ceiling. Not
# registered here, the same as BK1-sweep 40Vgact.
#
# Both halves of the OTHER pre-registered prediction held: |Z_K| roughly 3x
# weaker than bk-2plus at matched guard (e.g. 35 V: -12.1 here vs bk-2plus's
# -31.6, a factor of 2.6; 40 V: -10.7 vs -50.4, 4.7x -- Z_K's own 11-19%
# reproducibility means these ratios are order-of-magnitude, not precise) and
# T_rs/T_cm run cooler than bk-2plus at every matched guard (40 V: 565.4
# here vs bk-2plus's 862.3; 50 V: 631.4 vs 1027.3).
_BK1TW10_SWEEP_ROLE = {5: "control", 10: "mild", 15: "mild", 20: "moderate",
                       25: "moderate", 30: "moderate", 35: "extreme",
                       40: "extreme", 45: "extreme", 50: "extreme"}
_BK1TW10_SWEEP_ZK = {5: +0.2, 10: +0.8, 15: -0.3, 20: -3.1, 25: -4.5,
                     30: -7.4, 35: -12.1, 40: -10.7, 45: -15.3, 50: -15.1}


def _bk1tw10_sweep_cases():
    """One case per stable BK1TW10 plateau, plus one case per bias hold.

    Q_het stays <= 0.011 through the whole ladder (measured, task 38) --
    every plateau here licenses a single-T read the same way bk-2plus's does.
    """
    out = []
    for g in _data.BK1TW10_SWEEP_GUARDS:
        out.append(Case(
            "BK1TW10-sweep-{:02d}V".format(g), "real", M_BK,
            _BK1TW10_SWEEP_ROLE[g],
            "Bradykinin 1+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr N2, TW "
            "bias 10 V (improved CLOCK), {} V guard, the {}-{} us activated "
            "plateau of the task 38 sweep for Addison Roush's 1+ "
            "survival-yield experiments. Measured Z_K {:+.1f}.".format(
                g, int(_data.T_CLOCK_BK[0]), int(_data.T_CLOCK_BK[1]),
                _BK1TW10_SWEEP_ZK[g]),
            _real("BK1TW10-sweep {}Vgact".format(g), _data.T_CLOCK_BK)))
    # Both bias holds taken from the 50 V file, independent of
    # BK1TW10-sweep-05V -- the same pattern bk-2plus's own two holds use.
    out.append(Case(
        "BK1TW10-sweep-hold0", "real", M_BK, "mild",
        "Bradykinin 1+, guard 5 V, **TW bias 0 V**: the pre-CLOCK hold "
        "(0-3200 us) of the 50 V file.",
        _real("BK1TW10-sweep 50Vgact", _data.T_PRE_BK)))
    out.append(Case(
        "BK1TW10-sweep-hold10", "real", M_BK, "control",
        "Bradykinin 1+, guard 5 V, **TW bias 10 V**: the biased hold "
        "(5200-6200 us) of the 50 V file.",
        _real("BK1TW10-sweep 50Vgact", _data.T_BIAS_BK)))
    return out


# Task 35's gated-guard conditions: the mixture branch, made real.
#
# Every other real case in this set -- legacy, swept, either ion, either charge
# -- is coherent-type or Boltzmann. Task 27 showed that is not an accident of
# sampling: no *stationary* TW-SLIM trap condition can reach the tail-heavy
# branch, because at omega/nu_drag ~ 1e2-1e3 the drive is deterministic and
# there is no slow wander for the internal energy to follow. These three reach
# it by programmed non-stationarity instead -- the guard square-waved between
# two of `bk-2plus`'s OWN measured stationary plateaus (5 V and G) at 50/50
# duty, period 200 us, 16 whole cycles inside the 3200 us hold.
#
# Why they are physical mixtures rather than the task 08 pooling artefact, and
# why `_real(..., T_CLOCK_BK)` is the right constructor here: the window trims
# the pre/post holds, which genuinely are separate conditions and separately
# resolvable. What it does *not* do -- deliberately -- is sub-segment the CLOCK
# window by gate phase. Dissociation integrates over hundreds of cycles, so no
# experiment can decompose the levels, and the duty-weighted mixture P(u) is
# the only correct description of what governs the kinetics. Task 27's
# operational test: artefact-mixture = segmentable faster than the observable,
# physical mixture = not.
#
# Two things they contribute that nothing else in CASES can:
#
#   * **positive `excess_K` on real data** (+0.017 to +0.087), mirroring the
#     stationary axis's -0.005 to -0.082 at the same `T_cm`. Before these,
#     `mixture-0.30` was the only tail-heavy case in the set at all, and it is
#     synthetic.
#   * **a real case where the exogenous pipeline is wrong by a factor of
#     several.** `sigma_u/sigma_B` reads 1.013-1.105 from the i.i.d. time-weighted MC
#     while the true internal width, measured by carrying one ensemble through
#     the real chronological sequence and phase-folding it, is 2.52-7.13.
#     Every prior real case had those two agreeing at ~1.
#
# Values are the files of record (the set re-flown with pre-collision records and
# a time stream; lab record, task 151): the time-weighted values and the replay's
# drive on the time stream (`physics.TIME_WEIGHTED_PATH_TIME`), the shape statistics
# on the recorded pool. Driven once per recorded collision instead, the fold
# reads 0.2-0.4 off on these conditions.
#
# **`Z_K` is not usable to rank these and `classify` mislabels the deepest
# one.** It reads +4.4 / +4.0 / +3.0 as `excess_K` rises +0.017 / +0.051 /
# +0.087 -- anti-correlated, because the Z-score's noise floor grows with the
# pool's own spread -- and the 5<->70 gate classifies `boltzmann` (on the
# first recording it was the hand-built composition control that did, at
# `excess_K` = +0.086). Roles below are therefore assigned on `excess_K`, and
# CLAUDE.md's "compare conditions on excess_K" rule extends to classification
# on this branch.
_BK_GATE_ROLE = {20: "mild", 40: "moderate", 70: "extreme"}
_BK_GATE_ZK = {20: +4.4, 40: +4.0, 70: +3.0}
_BK_GATE_EXCESS = {20: +0.0170, 40: +0.0508, 70: +0.0870}
_BK_GATE_SIG_EXO = {20: 1.013, 40: 1.039, 70: 1.105}
_BK_GATE_SIG_TRUE = {20: 2.52, 40: 4.58, 70: 7.13}


def _bk_gate_cases():
    """One case per pre-registered gate. The period ladder is not promoted.

    The three 200 us gates are the conditions task 27 pre-registered. The three
    ladder conditions at the 5<->40 gate (P = 1, 20, 800 us) stay registered
    datasets but not benchmark cases -- the same call `BK_DENSE_GUARDS` gets:
    they exist to test the slow-gate assumption (`sigma_u/sigma_B` true runs
    0.95 -> 3.24 -> 4.58 -> 4.60 across that ladder on the time-stream drive),
    not to add mechanism coverage, and P = 1 us is a numerical control rather
    than an instrument setting. Their numbers are in the lab record (task 151).
    """
    out = []
    for g in (20, 40, 70):
        out.append(Case(
            "BK-gate-5to{:02d}V".format(g), "real", M_BK, _BK_GATE_ROLE[g],
            "Bradykinin 2+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr N2, TW "
            "bias 10 V, guard **duty-cycled 5 <-> {} V** at 50/50 duty with a "
            "200 us period (16 whole cycles in the {}-{} us hold, 10 us linear "
            "edges). Task 35. The mixture branch on real data: measured Z_K "
            "{:+.1f}, excess_K {:+.4f}, sigma_u/sigma_B {:.3f} exogenous "
            "against {:.2f} true. Do not sub-segment the CLOCK window -- the mixture "
            "is the object.".format(
                g, int(_data.T_CLOCK_BK[0]), int(_data.T_CLOCK_BK[1]),
                _BK_GATE_ZK[g], _BK_GATE_EXCESS[g], _BK_GATE_SIG_EXO[g],
                _BK_GATE_SIG_TRUE[g]),
            _real(_data.bk_gate_key(g, 200.0), _data.T_CLOCK_BK)))
    return out


def _sweep_cases():
    """One case per plateau, plus one independent 5 V hold as a baseline."""
    out = []
    for g in _data.UBQ_SWEEP_GUARDS:
        out.append(Case(
            "UBQ-sweep-{:02d}V".format(g), "real", M_UBQ, _SWEEP_ROLE[g],
            "Ubiquitin 6+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr N2, "
            "{} V guard, the {}-{} us activated plateau of the generated "
            "sweep (task 23). Measured Z_K {:+.1f}.".format(
                g, int(_data.T_CLOCK_SWEEP[0]), int(_data.T_CLOCK_SWEEP[1]),
                _SWEEP_ZK[g]),
            _real("UBQ-sweep {}Vgact".format(g), _data.T_CLOCK_SWEEP)))
    # The pre-CLOCK hold of the 40 V file: guard 5 V, the same physical
    # condition as every other file's hold, and the sweep's own zero. Taken
    # from the 40 V file specifically so it is an *independent* pool from
    # UBQ-sweep-05V rather than another window of the same trajectory.
    out.append(Case(
        "UBQ-sweep-hold", "real", M_UBQ, "mild",
        "Ubiquitin 6+, 15 Vpp / 3.0 Torr N2, guard 5 V: the pre-CLOCK hold "
        "(0-6200 us) of the 40 V file. Every file's hold is this same "
        "condition, and the 16 of them measure the metric's own "
        "reproducibility on real data (Z_K sd/mean 16.6 %, T_rs 0.1 %).",
        _real("UBQ-sweep 40Vgact", _data.T_PRE_SWEEP)))
    return out


CASES = {c.key: c for c in [
    # --- controls with known truth -------------------------------------
    Case("MB-298", "synthetic", M_BK, "control",
         "Maxwellian ion, f(s) Boltzmann at 298 K: the zero of every metric.",
         _synth("thermal", M_BK, N_SYNTH, 298.0, "mb298")),
    Case("MB-485", "synthetic", M_BK, "control",
         "Maxwellian ion driven to f(s) Boltzmann at 485 K (the CLOCK "
         "Fig. 5C temperature): tests the null at real driving.",
         _synth("thermal", M_BK, N_SYNTH, 485.0, "mb485")),

    # --- synthetic mechanism axis, both signs ---------------------------
    Case("coherent-0.5", "synthetic", M_BK, "moderate",
         "Half the excess KE in a coherent bimodal oscillation, <v^2> fixed "
         "at the 485 K value. Tail-deficient (CLOCK Fig. 6A mechanism).",
         _synth("coherent", M_BK, N_SYNTH, 485.0, "coh05", fc=0.5)),
    Case("coherent-1.0", "synthetic", M_BK, "extreme",
         "All excess KE coherent: the tail-deficient extreme.",
         _synth("coherent", M_BK, N_SYNTH, 485.0, "coh10", fc=1.0)),
    Case("mixture-0.15", "synthetic", M_BK, "moderate",
         "Local temperature wandering with CV = 0.15 over 200 episodes "
         "(~370 us each). Tail-heavy.",
         _synth("mixture", M_BK, N_SYNTH, 485.0, "mix015", cv=0.15)),
    Case("mixture-0.30", "synthetic", M_BK, "extreme",
         "Local temperature wandering with CV = 0.30: the tail-heavy "
         "extreme, and the superstatistics regime of task 05.",
         _synth("mixture", M_BK, N_SYNTH, 485.0, "mix030", cv=0.30)),

    # --- real conditions -------------------------------------------------
    Case("BK-preCLOCK", "real", M_BK, "mild",
         "Bradykinin+, TW-SLIM stationary wave, 2.5 Torr N2, 5 V guard, "
         "0-3200 us of the CLOCK sequence.",
         _real("BK 25Vguard", CLOCK_SEGMENTS["preCLOCK"])),
    Case("BK-CLOCK", "real", M_BK, "moderate",
         "The same ion at 25 V guard, 3600-6800 us: the actual activation "
         "condition, and the closest available analogue of CLOCK Fig. 5C.",
         _real("BK 25Vguard", CLOCK_SEGMENTS["CLOCK"])),
    Case("BK-postCLOCK", "real", M_BK, "mild",
         "Back to 5 V guard, 7200-10400 us: an independent repeat of "
         "BK-preCLOCK, so the two together measure real-data reproducibility.",
         _real("BK 25Vguard", CLOCK_SEGMENTS["postCLOCK"])),
    Case("BK-pooled", "real", M_BK, "moderate",
         "The whole file, all three segments pooled -- what tasks 03/04/06 "
         "called 'BK 25Vguard'. Kept as the demonstration case for what "
         "condition-pooling does to the metric, NOT as a physical condition.",
         _real("BK 25Vguard")),
    # `GRGDS` and `UBQ-5Vguard` stood here until task 61 (2026-08-29) retired
    # both conditions from the registry along with their trajectory files.
    # Neither was in CORE_SET. The full record -- both entries verbatim, the
    # standing unrecoverable-condition caveat on the 5 V guard file, and how to
    # restore them from the frozen upstream -- is in `pyrometer.data` below
    # DATASETS. GRGDS2+ was the set's only drift-cell (non-trapped,
    # non-CLOCK) real case; the drift arm is now carried by task 25's
    # generated conditions instead.

    # UBQ 6+ at BK's exact CLOCK conditions (10 Vpp/2.5 Torr), added 2026-08-18
    # (task 12). Same whole-sequence hazard as the BK file -- verified its own
    # plateau edges rather than inheriting CLOCK_SEGMENTS on faith (task 12
    # step 1): 0-3200 us at v_rms ~210, ramp 3200-3600, 3600-6800 at
    # v_rms ~359, ramp 6800-7200, 7200-10400 back at ~210 -- the same edges as
    # BK to within the 100 us window used to check them. No pooled
    # "UBQ-pooled" case is added: BK-pooled already serves as the
    # demonstration case for what condition-pooling does to the metric, and a
    # second copy of that hazard would just duplicate it.
    Case("UBQ-preCLOCK", "real", M_UBQ, "mild",
         "Ubiquitin 6+, TW-SLIM stationary wave, 2.5 Torr N2, 5 V guard, "
         "0-3200 us of the CLOCK sequence -- BK's exact conditions, "
         "8x the mass.",
         _real("UBQ 25Vguard", CLOCK_SEGMENTS["preCLOCK"])),
    Case("UBQ-CLOCK", "real", M_UBQ, "moderate",
         "The same ion at 25 V guard, 3600-6800 us: the strongest REAL "
         "non-Boltzmann case in hand (Z_K ~ -17.6, twice BK-CLOCK's -8.6), "
         "and the same instrument condition as BK-CLOCK -- the pair isolates "
         "ion identity the way CLOCK Tables S4 vs S5 do.",
         _real("UBQ 25Vguard", CLOCK_SEGMENTS["CLOCK"])),
    Case("UBQ-postCLOCK", "real", M_UBQ, "mild",
         "Back to 5 V guard, 7200-10400 us: an independent repeat of "
         "UBQ-preCLOCK.",
         _real("UBQ 25Vguard", CLOCK_SEGMENTS["postCLOCK"])),
] + _sweep_cases() + _bk_sweep_cases() + _bk1_sweep_cases()
     + _bk1tw10_sweep_cases() + _bk_gate_cases()}

# The minimum set the task asks for: one near-Boltzmann control, one
# moderate, one extreme -- with both mechanism signs represented, because a
# single scalar cannot order conditions that deviate in opposite directions.
#
# UBQ-CLOCK added 2026-08-18 (task 12), not substituted for BK-CLOCK: it is
# the strongest *real* coherent case in hand (Z_K ~ -17.6) and sits between
# BK-CLOCK (-8.6) and the synthetic coherent-1.0 extreme (-22), so keeping
# both real points brackets that gap with real data instead of one. It is
# also a different ion (8x the mass of BK) at the *same* instrument
# condition as BK-CLOCK, which is new information a single substitution
# would discard.
#
# UBQ-sweep-40V added 2026-08-20 (task 23), and again *added* rather than
# substituted. The task asked whether real cases should displace synthetic
# ones; the answer is no, for one specific reason: the synthetic cases are the
# only ones with **known truth**, which is what makes them usable for scoring
# an estimator's error against truth (lab note reporting-recipe sec 3).
# coherent-1.0 therefore stays even though UBQ-sweep-40V is now 2.4x more
# coherent than it -- the synthetic case is no longer the *extreme*, but it is
# still the only coherent case whose answer is known. What UBQ-sweep-40V adds
# is a real condition past every synthetic one, so "does this estimator hold at
# the coherent extreme" can now be asked of real driving.
#
# mixture-0.30 stays for the known-truth reason. Its *second* reason expired on
# 2026-08-23: it used to be the only tail-heavy case in the set at all, because
# no real condition -- legacy or swept -- was on the mixture branch. Task 35's
# gated conditions are, so the set no longer depends on a synthetic case to
# carry the positive sign. It stays because it is still the only tail-heavy
# case whose answer is *known*, which is exactly the argument that kept
# coherent-1.0 after UBQ-sweep-40V passed it.
# BK-sweep-05V added 2026-08-21 (task 23, bk arm). It fills a category the set
# never had: a **real Boltzmann condition**. CORE_SET's design calls for "one
# near-Boltzmann control", and until now the only one was synthetic (MB-485) --
# every real condition in the project, legacy or swept, was coherent-type. This
# one reads Z_K = +0.0 / dT_coll = +0.19 K on 569 k events.
#
# BK-sweep-70V is **not** in CORE_SET, but not for the reason first suspected.
# The worry was model validity: its T_cm = 1113 K looked close to the N2
# pseudo-atom fit's 1463 K safety cap (physics._N2_PA_TCAP_2025, the April 2025
# fit this was measured on; the published fit's cap never binds), the corner task 17
# finding 3 had to guard. **Measured, that worry is unfounded**: the highest
# per-ion internal temperature anywhere in its 10 000-ion steady-state ensemble
# is 1342 K, and the fraction of the ensemble at or above the cap is 0.000 %
# (lab record, task 23 estimators-bk.json). So the case is sound.
#
# It stays out for set minimality alone: UBQ-sweep-40V already carries the real
# coherent extreme, and every CORE_SET member costs compute in every downstream
# sweep. Reach for BK-sweep-70V deliberately when the question needs it -- in
# particular it is the **only real condition anywhere near 1000 K internal
# temperature** (T_u = 1085.6 K), which is exactly where task 25's DC arm found
# T_u's systematic growing to +10-11 % of excess, so it is the natural
# trap-versus-drift cross-check at that temperature.
# BK1-sweep-35V added 2026-08-23 (task 36, the charge-state arm). Fills a
# category the set never had: every other CORE_SET/CASES member at guard
# driving is 2+ or 6+, so nothing tested whether canonical width survives a
# charge change at fixed molecule/instrument. Its extreme guard (35 V; 40 V
# is unusable -- see _bk1_sweep_cases()) and visibly weaker coherence than
# bk-2plus at the same nominal conditions (Z_K -10.6 against bk-2plus's
# -31.6 at 35 V) is exactly the axis this case is meant to test.
# BK-gate-5to40V added 2026-08-23 (task 35). The first REAL tail-heavy
# condition in the project, and the first real case anywhere in CORE_SET where
# the exogenous pipeline and the truth disagree by more than the noise floor:
# sigma_u/sigma_B 1.039 exogenous against 4.58 true (files of record, task
# 151; 1.047 against 4.72 on the first recording). Every other CORE_SET
# member has those agreeing at ~1, which is precisely why a set built only from
# them would license "canonical width" far past where it holds. The middle gate
# rather than 5<->70 for the usual set-minimality reason, and because it is the
# one with a measured period ladder behind it.
CORE_SET = ("MB-485", "BK-CLOCK", "UBQ-CLOCK", "UBQ-sweep-40V",
            "BK-sweep-05V", "BK1-sweep-35V", "BK-gate-5to40V",
            "coherent-1.0", "mixture-0.30")


def case(key):
    if key not in CASES:
        raise KeyError("unknown benchmark case {!r}; have {}".format(
            key, sorted(CASES)))
    return CASES[key]


def keys(kind=None, role=None):
    return [k for k, c in CASES.items()
            if (kind is None or c.kind == kind)
            and (role is None or c.role == role)]


def __getattr__(name):
    """The renamed names' deprecated aliases (`pyrometer.deprecated`)."""
    return deprecated.module_attribute(__name__, name)

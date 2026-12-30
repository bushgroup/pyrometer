"""The non-Boltzmann metric (task 08).

A single scalar "how non-Boltzmann is this f(s)" is not enough, for two
reasons found by earlier tasks and confirmed here:

* the statistics of interest are **not zero on a Maxwellian ion** when they
  are computed on the pool the pipeline actually uses.  The recorded SIMION
  pool is collision-rate weighted on the ion side only, so `<s^4>/<s^2>^2`
  sits away from 5/3 and `R` away from 1 for a perfectly Maxwellian ion, by
  an amount that grows with how hard the ion is driven (task 04's
  normalisation warning).  Every statistic therefore needs a **matched
  null**, not a textbook reference value;
* the deviation is **signed by mechanism** -- coherent driving is
  tail-deficient, temperature heterogeneity is tail-heavy (tasks 03/04) --
  and the two can cancel in one scalar.

So the metric reported here is a small record per condition:

    Z_K      signed, noise-floor-referenced shape statistic (the headline)
    dT_coll  the same signal in Kelvin (task 04's metric iv)
    Z_misfit what the *current method's* fit residual can see (usually ~0)
    Q_het    the part of the shape excess explained by slow temperature
             heterogeneity, from the windowed spectrum
    Q_shape  the remainder: instantaneous, coherent-type shape deviation

`Z_*` are in units of the measured noise floor of that statistic on that
condition, so "non-Boltzmann" becomes falsifiable rather than visual.  The
floor is measured, not assumed: it combines contiguous-block event resampling
(which respects the single-trajectory autocorrelation) with the gas-draw
resampling that the current method's stochastic gas partner introduces
(task 07).

Provenance: `Sigma` and the `3 + x` collision-energy calibration are moved
here verbatim from the task 04 exploration's cw.py (lab record) because the
metric needs them; the grid and the analytic Boltzmann family are transcribed
from `src/iontemperature.py:relative_speed_distribution` in
bushgroup/translational-temperature at commit 6b51d4c, so `misfit` is the same
number the published pipeline computes. `physics.relative_speed_fit` shares
`boltzmann_speeds` from here rather than keeping a second copy (task 61).
"""

import numpy as np
from scipy.optimize import leastsq

from . import ALPHA_N2, DA, EPS0, KB, MG, QE, T_GAS
from .physics import K_MB, mean_rel_speed
from . import deprecated
from .deprecated import Record
from .rng import stream

# The current method's default grid: relative_speed_distribution(high=2000,
# step=20).  Fits are computed on this grid so `misfit` is comparable with
# pyrometer.physics.relative_speed_fit, whose `relative_speed_grid()` builds
# the same thing at an arbitrary `high`.
V_EDGES = np.arange(0.0, 2000.0, 20.0)
V_CENT = 0.5 * (V_EDGES[:-1] + V_EDGES[1:])
DV = float(V_EDGES[1] - V_EDGES[0])

MODES = ("pipe", "amb", "coll")


# ---------------------------------------------------------------------------
# Cross-section model (from the task 04 exploration's cw.py, lab record)
# ---------------------------------------------------------------------------

class Sigma:
    """Ion-neutral cross section model.  Rate kernel k(s) = s sigma(s).

        sigma(s) = sigma_HS + k_L/s      ->      k(s) = sigma_HS s + k_L

    The hard-sphere limit weights collisions ~ s; the Langevin (polarization)
    limit weights them not at all.  The two bracket every physically sensible
    weighting, and `lam` is the Langevin fraction of the rate.
    """

    def __init__(self, ccs_A2, z, mu, langevin=True):
        self.sigma_hs = ccs_A2 * 1e-20
        self.kL = (2.0 * np.pi * np.sqrt(ALPHA_N2 * (z * QE) ** 2
                                         / (4.0 * np.pi * EPS0 * mu))
                   if langevin else 0.0)

    def kernel(self, s):
        return self.sigma_hs * s + self.kL

    def lam(self, s_mean):
        return self.kL / (self.sigma_hs * s_mean + self.kL)


# Pure hard sphere, k(s) = s.  The default for the metric: it involves no
# provisional CCS value, and task 04 showed the *sign* of dT_coll is
# cross-section-model independent while the magnitude is not.
SIG_HS = Sigma(1.0, 0, 1.0, langevin=False)


# ---------------------------------------------------------------------------
# The three weightings and their summaries
# ---------------------------------------------------------------------------

def weights(v_ion, s, mode, sigma=SIG_HS):
    """Event weights turning the recorded pool into `mode`'s distribution.

    'pipe' = as recorded (the current method), 'amb' = un-weighted back to
    the time-averaged ion, 'coll' = the true flux-weighted collision ensemble.
    """
    if mode == "pipe":
        return np.ones(s.shape)
    nu = mean_rel_speed(np.sqrt(np.einsum("ij,ij->i", v_ion, v_ion)))
    if mode == "amb":
        return 1.0 / nu
    if mode == "coll":
        return sigma.kernel(s) / nu
    raise ValueError(mode)


def boltzmann_speeds(T, mu, v=V_CENT):
    """The current method's model density -- iontemperature.boltzmann_speeds."""
    return (np.power(mu / (2 * np.pi * KB * T), 1.5) * 4 * np.pi * v * v
            * np.exp(-mu * v * v / (2 * KB * T)))


def fit_boltzmann(dens, mu, T0=400.0):
    """(T, relative misfit) of the current method's one-parameter fit."""
    def resid(p):
        return boltzmann_speeds(abs(p[0]), mu) - dens
    T = abs(float(leastsq(resid, [T0])[0][0]))
    r = resid([T])
    return T, float(np.linalg.norm(r) / np.linalg.norm(dens))


def T_collision_E(s2_coll, mu, sigma=SIG_HS):
    """mu <s^2>_coll/((3 + x) k_B), x = hard-sphere fraction of the rate.

    Mean collision energy is 2 k_B T for hard spheres and 1.5 k_B T in the
    Langevin limit; x is solved self-consistently because it depends on <s>
    at the answer.  Task 04, validated to < 0.5 K on Maxwellian pools.
    """
    T = mu * s2_coll / (4.0 * KB)
    for _ in range(50):
        a = np.sqrt(KB * T / mu)
        x = 1.0 - sigma.lam(2.0 * np.sqrt(2.0 / np.pi) * a)
        T_new = mu * s2_coll / ((3.0 + x) * KB)
        if abs(T_new - T) < 1e-9:
            return T_new
        T = T_new
    return T


class Summary:
    """Per-block histograms and weighted power sums for one gas draw.

    Bootstrapping over contiguous blocks is then a sum over rows, so a
    200-replicate block bootstrap of every statistic costs one pass over the
    events instead of 200.
    """

    def __init__(self, v_ion, gas, mu, sigma=SIG_HS, n_blocks=50):
        d = v_ion - gas
        s = np.sqrt(np.einsum("ij,ij->i", d, d))
        idx = np.array_split(np.arange(s.size), n_blocks)
        self.mu = mu
        self.sigma = sigma
        self.n_blocks = n_blocks
        self.hist = {}
        self.psum = {}
        for mode in MODES:
            w = weights(v_ion, s, mode, sigma)
            H = np.empty((n_blocks, V_CENT.size))
            P = np.empty((n_blocks, 5))
            for b, ii in enumerate(idx):
                sb, wb = s[ii], w[ii]
                H[b] = np.histogram(sb, bins=V_EDGES, weights=wb)[0]
                P[b] = [np.sum(wb * sb ** k) for k in range(5)]
            self.hist[mode] = H
            self.psum[mode] = P

    def stats(self, sel=None, T0=400.0):
        """Every statistic, from the blocks selected by index array `sel`."""
        if sel is None:
            sel = np.arange(self.n_blocks)
        mu = self.mu
        out = Record()
        h = self.hist["pipe"][sel].sum(axis=0)
        dens = h / (h.sum() * DV)
        out["T_rs"], out["misfit"] = fit_boltzmann(dens, mu, T0)
        m = {mode: self.psum[mode][sel].sum(axis=0) for mode in MODES}
        p = m["pipe"]
        out["K"] = float(p[4] * p[0] / p[2] ** 2)
        out["R"] = 0.75 * float(p[3] * p[0] / (p[1] * p[2]))
        out["T_pipe_E"] = float(mu * (p[2] / p[0]) / (3.0 * KB))
        a = m["amb"]
        out["T_cm"] = float(mu * (a[2] / a[0]) / (3.0 * KB))
        c = m["coll"]
        out["T_coll_E"] = T_collision_E(float(c[2] / c[0]), mu, self.sigma)
        out["dT_coll"] = out["T_coll_E"] - out["T_cm"]
        return out

    def density(self, mode="pipe"):
        h = self.hist[mode].sum(axis=0)
        return h / (h.sum() * DV)


STAT_KEYS = ("T_rs", "misfit", "K", "R", "T_pipe_E", "T_cm", "T_coll_E",
             "dT_coll")


# ---------------------------------------------------------------------------
# The matched null: a Maxwellian ion that would have produced this pool
# ---------------------------------------------------------------------------

def time_weighted_T_ion(v_ion, mi):
    """Translational temperature of the *time-averaged* ion, m_i <v^2>_amb/3k.

    The recorded pool is collision-rate weighted, so its raw <v^2> is biased
    high; un-weighting by 1/nu_HS(|v_i|) recovers the time-weighted ion (task 04).
    """
    v2 = np.einsum("ij,ij->i", v_ion, v_ion)
    w = 1.0 / mean_rel_speed(np.sqrt(v2))
    return float(mi * np.average(v2, weights=w) / (3.0 * KB))


def maxwellian_pool(n, T_ion, mi, rng):
    """A *recorded* pool from a Maxwellian ion at T_ion: n events, rate-sampled.

    Accepts each drawn velocity with probability ~ nu_HS(|v|), which is what
    SIMION's HS1 model does implicitly when it decides a collision happened.
    The result is the correct null for any statistic computed on `f_pipe`.
    """
    sd = np.sqrt(KB * T_ion / mi)
    out = []
    got = 0
    while got < n:
        v = rng.normal(0.0, sd, (int(1.6 * (n - got)) + 1000, 3))
        p = mean_rel_speed(np.sqrt(np.einsum("ij,ij->i", v, v)))
        keep = v[rng.random(v.shape[0]) < p / p.max()]
        out.append(keep)
        got += keep.shape[0]
    return np.concatenate(out)[:n]


def null_reference(n, T_ion, mi, mu, rng, sigma=SIG_HS, n_rep=12, T0=400.0):
    """Mean and sd of every statistic for a Maxwellian ion matched to a pool.

    Each replicate redraws both the ion pool and the gas partners, so the sd
    is the i.i.d. sampling floor at this event count.  The *mean* is what a
    perfectly Boltzmann ion reads on `f_pipe` -- the offset that must be
    subtracted before calling anything non-Boltzmann.
    """
    draws = {k: [] for k in STAT_KEYS}
    for _ in range(n_rep):
        v = maxwellian_pool(n, T_ion, mi, rng)
        gas = rng.normal(0.0, np.sqrt(KB * T_GAS / MG), v.shape)
        st = Summary(v, gas, mu, sigma, n_blocks=8).stats(T0=T0)
        for k in STAT_KEYS:
            draws[k].append(st[k])
    return (Record({k: float(np.mean(v)) for k, v in draws.items()}),
            Record({k: float(np.std(v, ddof=1)) for k, v in draws.items()}))


# ---------------------------------------------------------------------------
# Noise floor: block (event) resampling + gas resampling
# ---------------------------------------------------------------------------

def noise_floor(v_ion, mu, rng, sigma=SIG_HS, n_blocks=50, n_boot=200,
                n_gas=6, T0=400.0):
    """(point, sd_block, sd_gas, sd_total, ci95, summary) per statistic.

    `sd_block` resamples contiguous event blocks, which preserves the
    autocorrelation of a single long trajectory -- the published pipeline
    resamples rows i.i.d. instead and so understates its own uncertainty.
    `sd_gas` redraws the stochastic gas partner (task 07: this alone gives
    T_rs a 0.35-0.53 K run-to-run spread).  They are independent sources, so
    the reported floor adds them in quadrature.
    """
    gas0 = rng.normal(0.0, np.sqrt(KB * T_GAS / MG), v_ion.shape)
    su = Summary(v_ion, gas0, mu, sigma, n_blocks)
    point = su.stats(T0=T0)

    boot = {k: [] for k in STAT_KEYS}
    for _ in range(n_boot):
        sel = rng.integers(0, n_blocks, n_blocks)
        st = su.stats(sel, T0=point["T_rs"])
        for k in STAT_KEYS:
            boot[k].append(st[k])
    sd_block = Record({k: float(np.std(boot[k], ddof=1)) for k in STAT_KEYS})
    ci = Record({k: [float(np.percentile(boot[k], 2.5)),
                     float(np.percentile(boot[k], 97.5))] for k in STAT_KEYS})

    gas_draws = {k: [point[k]] for k in STAT_KEYS}
    for _ in range(n_gas - 1):
        g = rng.normal(0.0, np.sqrt(KB * T_GAS / MG), v_ion.shape)
        st = Summary(v_ion, g, mu, sigma, n_blocks=4).stats(T0=point["T_rs"])
        for k in STAT_KEYS:
            gas_draws[k].append(st[k])
    sd_gas = Record({k: float(np.std(gas_draws[k], ddof=1)) for k in STAT_KEYS})
    sd_tot = Record({k: float(np.hypot(sd_block[k], sd_gas[k]))
                     for k in STAT_KEYS})
    return point, sd_block, sd_gas, sd_tot, ci, su


# ---------------------------------------------------------------------------
# Temporal heterogeneity: the part of the shape excess that is a mixture
# ---------------------------------------------------------------------------
#
# For a pool that is locally Maxwellian with a local relative-KE temperature
# T_w varying between windows,
#
#     <s^2> = a <T>,   <s^4> = (5/3) a^2 <T^2>   =>   K = (5/3)(1 + CV_T^2),
#
# exactly.  So the fractional shape excess K/(5/3) - 1 *is* the squared
# coefficient of variation of the local temperature, for a pure mixture --
# which also proves the sign: a mixture can only be tail-heavy (task 10).
# Measuring CV_T^2 directly from the trajectory's time structure therefore
# partitions the excess into a mixture part and an instantaneous-shape part.
#
# E[s^2 | v] = |v|^2 + 3 k_B T_gas/m_g exactly, so the local temperature is
# read from the ion velocities alone -- no gas draw, no gas-sampling noise.


def local_energy_series(v_ion):
    """y = |v_i|^2 + 3 k_B T_gas/m_g -- proportional to the local T, per event."""
    return np.einsum("ij,ij->i", v_ion, v_ion) + 3.0 * KB * T_GAS / MG


def _window_local_temps(v_ion, tof, tau_us, min_events=30):
    """Per-window (mean, sampling-noise-estimate) of the local temperature.

    Shared by `heterogeneity` (which needs only their pooled CV^2) and
    `detect_pooling` (which needs the per-window values themselves, to
    bootstrap a Z-score over which windows are resampled). Tumbling windows
    of `tau_us`, dropped if they contain fewer than `min_events` -- see
    `heterogeneity`'s docstring for why the noise estimate is a half-
    difference rather than a var/n_eff correction.
    """
    y = local_energy_series(v_ion)
    t0, t1 = float(np.min(tof)), float(np.max(tof))
    n_win = max(int((t1 - t0) / tau_us), 2)
    edges = np.linspace(t0, t1 + 1e-9, n_win + 1)
    idx = np.clip(np.searchsorted(edges, tof, side="right") - 1, 0, n_win - 1)
    order = np.argsort(idx, kind="stable")
    bounds = np.searchsorted(idx[order], np.arange(n_win + 1))
    means, noises = [], []
    for k in range(n_win):
        yy = y[order[bounds[k]:bounds[k + 1]]]
        if yy.size < min_events:
            continue
        h = yy.size // 2
        means.append(yy.mean())
        noises.append((yy[:h].mean() - yy[h:2 * h].mean()) ** 2 / 4.0)
    return np.asarray(means), np.asarray(noises), edges


def heterogeneity(v_ion, tof, tau_us, min_events=30):
    """Noise-corrected CV^2 of the local temperature over windows of `tau_us`.

    Returns (Q_het, n_windows).  Q_het is the mixture contribution to the
    fractional shape excess: a pure mixture has K = (5/3)(1 + Q_het).

    The sampling part of the between-window variance is estimated by the
    **half-difference** of each window, `E[(m1 - m2)^2]/4`, rather than by
    var/n_eff with an integrated autocorrelation time.  That matters: within
    a slowly wandering trajectory the autocorrelation time *is* the wander
    timescale, so an n_eff correction subtracts the very signal being
    measured (it read Q_het = -0.011 for an injected CV^2 = +0.04).  The
    half-difference captures every fluctuation faster than tau/2 and is
    blind to drift slower than the window, which is the correct split and
    errs toward under-reporting heterogeneity.
    """
    means, noises, _ = _window_local_temps(v_ion, tof, tau_us, min_events)
    if len(means) < 3:
        return float("nan"), len(means)
    var_between = means.var(ddof=1) - float(np.mean(noises))
    return float(var_between / means.mean() ** 2), len(means)


def detect_pooling(v_ion, tof, rng=None, n_windows=12, min_events=200,
                   n_boot=400, z_thresh=5.0):
    """Flags a pool that mixes more than one physical condition (task 18).

    Task 08's costliest mistake was fitting a whole CLOCK activation sequence
    (three conditions, one file) as if it were one condition; nothing in the
    pipeline enforced segmentation first. This is the automatic check: the
    same windowed-CV^2 statistic `heterogeneity` already computes, but
    reported as a bootstrapped Z-score (resampling *which windows* were
    drawn, not events within a window) rather than a bare CV^2, so "is this
    pool segmented" becomes a threshold test instead of a judgement call.

    `n_windows` defaults to a coarse 12 -- coarse enough that a genuine
    condition change (a plateau lasting ~1/3 of the file, as in the CLOCK
    sequences) shows up as a between-window variance far above the sampling
    floor, while genuine single-condition files (GRGDS's rf-confined wander,
    a stationary-wave plateau) do not. It is deliberately not tuned to
    resolve fast intrinsic heterogeneity -- that is `heterogeneity_spectrum`'s
    job -- only to catch the pooling hazard before an estimator runs on the
    file whole.

    **Known blind spot, measured by task 23 (2026-08-20): the default
    `n_windows=12` is not sensitive enough when the activated plateau is a
    small duty cycle of the file, and it misses the generated sweep.** On
    `UBQ-sweep 25Vgact` -- unambiguously three conditions, v_rms 253 -> 405 ->
    253 m/s -- the default reads `Z_pool` = +2.1, i.e. clean, where the legacy
    `UBQ 25Vguard` reads +5.4 and flags. The cause is the *denominator*, not
    the signal: `Q_het_coarse` is essentially constant (0.011-0.013) from 6 to
    96 windows, while `sd_boot` falls 0.0050 -> 0.0022 as `n_windows` goes
    12 -> 48. With only ~2.4 of 12 windows elevated (the plateau is 3200 of
    15800 us, a 20 % duty cycle, against 3200 of 10400 = 31 % in the legacy
    files), a bootstrap replicate that happens to omit the elevated windows
    reads zero, so the resampling spread swamps the statistic. `Z_pool` on that
    file crosses the threshold only at `n_windows` >= 48 (+6.0), rising to
    +8.0 at 96.

    So: **a clean result at the default is not proof of a single condition.**
    Pass a larger `n_windows` when the activated fraction of the file may be
    small, or -- better, and what task 23 does -- take the segmentation from the
    workbench LUA and confirm it against windowed `v_rms(t)`. Raising the
    default here is *not* a safe blanket fix: finer windows start resolving the
    genuine intrinsic wander this test was designed to ignore (GRGDS), which
    would trade silent misses for false alarms. Separating a step from wander
    needs a change-point test rather than a variance ratio; that is unbuilt.

    Returns a dict with `flag` (bool), `Z_pool`, `Q_het_coarse`, `n_windows`.
    """
    if rng is None:
        rng = stream("detect-pooling")
    means, noises, edges = _window_local_temps(
        v_ion, tof, (float(np.max(tof)) - float(np.min(tof))) / n_windows,
        min_events)
    nw = len(means)
    if nw < 4:
        return {"flag": False, "Z_pool": float("nan"),
               "Q_het_coarse": float("nan"), "n_windows": nw,
               "reason": "fewer than 4 usable windows"}
    q = float((means.var(ddof=1) - noises.mean()) / means.mean() ** 2)
    idx = np.arange(nw)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        pick = rng.choice(idx, size=nw, replace=True)
        vb = means[pick].var(ddof=1) - noises[pick].mean()
        boots[i] = vb / means[pick].mean() ** 2
    sd = float(np.std(boots, ddof=1))
    z = q / sd if sd > 0 else float("nan")
    return {"flag": bool(np.isfinite(z) and z > z_thresh), "Z_pool": float(z),
           "Q_het_coarse": q, "n_windows": nw, "sd_boot": sd}


def heterogeneity_spectrum(v_ion, tof, taus):
    """Q_het at a ladder of window lengths -- the heterogeneity timescale map.

    Q_het(tau) is the variance of the local temperature *after averaging it
    over tau*, so it decays once tau exceeds the wander timescale.  The
    physically meaningful evaluation point is the ion's internal relaxation
    time (0.9-8 us at 2.5-3 Torr, task 03): heterogeneity slower than that is
    a temperature the ion's internal energy actually follows -- genuine
    superstatistics -- while faster variation is averaged away internally and
    shows up only as instantaneous shape.
    """
    out = []
    for t in taus:
        q, nw = heterogeneity(v_ion, tof, t)
        out.append({"tau_us": float(t), "Q_het": q, "n_windows": nw})
    return out


# ---------------------------------------------------------------------------
# The metric record
# ---------------------------------------------------------------------------

def assess(v_ion, m_da, rng, tof=None, sigma=SIG_HS, n_blocks=50, n_boot=200,
           n_gas=6, n_null=12, tau_het_us=None, T0=400.0, label=""):
    """Full metric record for one event pool.  See module docstring."""
    mi = m_da * DA
    mu = mi * MG / (mi + MG)
    point, sd_block, sd_gas, sd_tot, ci, _ = noise_floor(
        v_ion, mu, rng, sigma, n_blocks, n_boot, n_gas, T0)
    T_ion = time_weighted_T_ion(v_ion, mi)
    null_mean, null_sd = null_reference(v_ion.shape[0], T_ion, mi, mu, rng,
                                        sigma, n_null, T0=point["T_rs"])

    rec = Record({"label": label, "m_da": m_da, "n_events": int(v_ion.shape[0]),
           "T_ion_ambient": T_ion,
           "point": point, "sd_block": sd_block, "sd_gas": sd_gas,
           "sd_total": sd_tot, "ci95": ci,
           "null_mean": null_mean, "null_sd_iid": null_sd})

    for k in ("K", "R", "misfit", "dT_coll"):
        d = point[k] - null_mean[k]
        floor = float(np.hypot(sd_tot[k], null_sd[k] / np.sqrt(n_null)))
        rec["Z_" + k] = float(d / floor) if floor > 0 else float("nan")
        rec["d_" + k] = float(d)
    # variance inflation of the current method's own uncertainty estimate
    rec["vif_T_rs"] = (float(sd_block["T_rs"] / null_sd["T_rs"])
                        if null_sd["T_rs"] > 0 else float("nan"))

    # fractional shape excess and its mixture / instantaneous partition
    rec["excess_K"] = float((point["K"] - null_mean["K"]) / K_MB)
    if tof is not None and tau_het_us is not None:
        q, nw = heterogeneity(v_ion, tof, tau_het_us)
        rec["Q_het"] = q
        rec["Q_het_windows"] = nw
        rec["Q_het_tau_us"] = float(tau_het_us)
        rec["Q_shape"] = float(rec["excess_K"] - q)
    rec["verdict"] = classify(rec)
    return rec


def classify(rec, z_thresh=3.0):
    """One-word mechanism verdict from a metric record."""
    z = rec.get("Z_K", float("nan"))
    if not np.isfinite(z) or abs(z) < z_thresh:
        return "boltzmann"
    return "mixture" if z > 0 else "coherent"


def __getattr__(name):
    """The renamed names' deprecated aliases (`pyrometer.deprecated`)."""
    return deprecated.module_attribute(__name__, name)

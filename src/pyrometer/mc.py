"""Task 03's Monte Carlo IonSPA collision-by-collision internal-energy stepper.

Promoted here by task 11, the second consumer: task 03 built it, task 11 reruns
it on the task 08 benchmark set, so it is now exactly the kind of thing task 07
said belongs in shared core rather than being copy-pasted between exploration
scripts. Extracted verbatim (algorithm unchanged) from
the task 03 exploration (lab record).

Drives the IonSPA/IICT per-collision internal-energy update
(`external/GetIonSPA/release/ionspa/spa_heat.py` `steptime()`, collision branch,
`c=1` head-on) with *exogenous* per-collision ion velocity vectors resampled
from a recorded event pool, paired with a fresh Maxwell-Boltzmann gas vector at
`T_GAS` -- exactly how `pyrometer.physics.relative_speed_fit` / the Bush pipeline's
`generate_density()` builds `f(s)`. This is the `IONSPA_PLAIN_MB` convention in
`pyrometer.physics`: its `recoil_correct()` is calibrated to the exogenous-velocity
bias this stepper introduces, and must be applied to any temperature computed
from its output (see the lab note exogenous-velocity-recoil-bias).
"""

import numpy as np

from . import DA, KB, MG, MG_DA, T_GAS
from . import deprecated
from .deprecated import TierRecord
from .physics import pseudoatom_mass_n2


def simulate(v_ion, mi_kg, hc, rng, n_ens=10000, n_steps=20000, T0=T_GAS,
             record_every=50, mg=MG, mg_da=None, T_gas=T_GAS,
             pseudoatom_mass_fn=pseudoatom_mass_n2, weights=None,
             trace_moments=False):
    """Evolve an ensemble of `n_ens` internal energies through `n_steps`
    collisions, each an i.i.d. resample of `v_ion`.

    Returns `(u, trace_n, trace_T, trace_sig)`: the final internal-energy
    ensemble (J per ion) and, every `record_every` steps, the collision index,
    the raw (uncorrected) mean-internal-energy temperature, and `u.std()` --
    the transient width trace task 10 pointed to as already covering what a
    superstatistics description of the internal-energy transient would add.

    `n_steps` collisions is assumed to be well past the internal relaxation
    time (0.9-8 us at 2.5-3 Torr for these ions, task 03), so the returned `u`
    is the steady-state ensemble, not a snapshot of the transient.

    `mg`/`T_gas` select the bath gas (default: the project's N2 at 298 K);
    `pseudoatom_mass_fn` its pseudo-atom mass fit (default: `pseudoatom_mass_n2`).
    Pass `mg_da` (Da) instead of `mg` (kg) for convenience -- it takes
    precedence when given. This generalisation (task 17) leaves every default
    exactly as before, so existing callers (task 11's re-run, `check_core.py`)
    are unaffected; only a caller passing the new kwargs drives a non-N2 gas.

    `weights` (lab record, task 108): per-row sampling weights. Given, each
    step draws rows with probability proportional to them (inverse CDF)
    instead of uniformly -- pass `physics.time_weights(v_ion)` to drive
    from the time-weighted distribution of a *recorded* pool directly, which is
    `physics.time_weighted_pool` followed by a uniform draw without the resample's
    own noise; or pass a flight's time stream as `v_ion` with its `ticks` as
    `weights`, and the driver is the time average read directly
    (`physics.time_weighted_source` hands back the pair for either path; lab
    record, task 138). `trace_moments=True` appends a fifth return value, the
    ensemble sums `{"s1": sum u, "s2": sum u^2, "n": n_ens}` at every
    recorded step, which is what lets shards' traces merge exactly
    (`simulate_sharded`). Neither changes the default path, which draws in
    exactly the order it always has.
    """
    if mg_da is not None:
        mg = mg_da * DA
    if weights is None:
        sampler = _Uniform(v_ion.shape[0])
    else:
        if np.shape(weights) != (v_ion.shape[0],) or not np.all(
                np.asarray(weights) >= 0.0):
            raise ValueError("weights must be one non-negative weight per row")
        starts = np.array([0, v_ion.shape[0]])
        sampler = _Weighted(_alias_tables(weights, starts), starts)
    u, trace_n, trace_T, trace_sig, mom = _simulate_core(
        v_ion, [sampler], [int(n_ens)], [rng], hc, n_steps, T0, record_every,
        mg, T_gas, pseudoatom_mass_fn)
    if trace_moments:
        return u, trace_n, trace_T, trace_sig, mom[0]
    return u, trace_n, trace_T, trace_sig


# Row samplers: `draw(rng, n)` -> n row indices. One per shard, so a shard's
# stream is consumed identically whether it runs alone or fused with others.

class _Uniform:
    def __init__(self, n_ev):
        self.n_ev = int(n_ev)

    def draw(self, rng, n):
        return rng.integers(0, self.n_ev, n)


def _alias_tables(w, starts):
    """Walker alias tables for the weights `w`, one table per block.

    Rows `[starts[b], starts[b+1])` form block `b`; within it a row is drawn
    with probability `w_i / W_b` by picking a slot uniformly and keeping it
    with probability `prob[slot]`, else taking `alias[slot]` (Vose's
    construction). Returns `(prob, alias, W)` with `W` the block weights.
    O(1) per draw, where an inverse-CDF search over 10^5 rows costs ~0.2 us
    per draw in cache misses -- as much as the rest of a step (lab record,
    task 108).
    """
    w = np.asarray(w, dtype=float)
    n_all = w.shape[0]
    prob = np.ones(n_all)
    alias = np.arange(n_all, dtype=np.int64)
    W = np.empty(len(starts) - 1)
    for b in range(len(starts) - 1):
        a, e = int(starts[b]), int(starts[b + 1])
        W[b] = float(w[a:e].sum())
        if e - a == 0 or not W[b] > 0.0:
            continue
        q = (w[a:e] * ((e - a) / W[b])).tolist()
        small = [i for i, x in enumerate(q) if x < 1.0]
        large = [i for i, x in enumerate(q) if x >= 1.0]
        pb, ab = prob[a:e], alias[a:e]
        while small and large:
            lo, hi = small.pop(), large.pop()
            pb[lo] = q[lo]
            ab[lo] = a + hi
            q[hi] = (q[hi] + q[lo]) - 1.0
            (small if q[hi] < 1.0 else large).append(hi)
        # leftovers are 1 up to rounding: keep themselves
    return prob, alias, W


class _Weighted:
    """Rows drawn with probability proportional to `w_i * m_b(i)`.

    `m_b` is block `b`'s multiplicity: 1 for every block of a plain weighted
    draw, or its count in one contiguous-block bootstrap resample -- the
    time-weighted distribution of the resampled recording, exactly, without
    materialising the resample. The row alias tables (`_alias_tables`) and
    the block boundaries are shared by every shard; a shard owns only an
    alias table over its `n_blocks` block masses. A draw is two uniforms:
    each picks a slot, and its fractional remainder is the alias test.
    """

    def __init__(self, tables, starts, mult=None):
        self.prob, self.alias, W = tables
        self.starts = np.asarray(starts, dtype=np.int64)
        self.lens = np.diff(self.starts)
        mult = np.ones(W.shape[0]) if mult is None else np.asarray(
            mult, dtype=float)
        nb = W.shape[0]
        self.bprob, self.balias, _ = _alias_tables(mult * W,
                                                   np.array([0, nb]))
        self.nb = nb

    def draw(self, rng, n):
        x = rng.random((2, n))
        y = x[0] * self.nb
        k = np.minimum(y.astype(np.int64), self.nb - 1)
        b = np.where(y - k < self.bprob[k], k, self.balias[k])
        z = x[1] * self.lens[b]
        j = np.minimum(z.astype(np.int64), self.lens[b] - 1)
        slot = self.starts[b] + j
        return np.where(z - j < self.prob[slot], slot, self.alias[slot])

    def pmf(self):
        """The exact distribution a draw follows, over all rows."""
        nb = self.nb
        pb = np.zeros(nb)
        np.add.at(pb, np.arange(nb), self.bprob / nb)
        np.add.at(pb, self.balias, (1.0 - self.bprob) / nb)
        out = np.zeros(self.prob.shape[0])
        per = np.repeat(pb / np.maximum(self.lens, 1), self.lens)
        np.add.at(out, np.arange(out.shape[0]), per * self.prob)
        np.add.at(out, self.alias, per * (1.0 - self.prob))
        return out


def _simulate_core(v_ion, samplers, sizes, rngs, hc, n_steps, T0,
                   record_every, mg, T_gas, pseudoatom_mass_fn):
    """`len(sizes)` shards of the collision stepper, fused into one loop.

    Shard `k` owns `sizes[k]` contiguous members, draws its rows with
    `samplers[k]` and every random number from `rngs[k]`, in the order a
    lone `simulate` call draws them; the arithmetic is elementwise, so each
    shard's members come out as if it had run alone. Returns
    `(u, trace_n, trace_T, trace_sig, moments)` with `u` the concatenated
    final ensemble, `trace_T`/`trace_sig` of the whole ensemble (the
    historical trace, bit-for-bit, when there is one shard), and `moments`
    one `{"s1", "s2", "n"}` dict per shard.
    """
    K = len(sizes)
    bounds = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    sl = [slice(bounds[k], bounds[k + 1]) for k in range(K)]
    n_all = int(bounds[-1])
    u = np.full(n_all, hc.UfromT(T0))
    sig_g = np.sqrt(KB * T_gas / mg)
    trace_n, trace_T, trace_sig = [], [], []
    s1 = [[] for _ in range(K)]
    s2 = [[] for _ in range(K)]
    for step in range(n_steps):
        if K == 1:
            vi = v_ion[samplers[0].draw(rngs[0], n_all)]
        else:
            vi = v_ion[np.concatenate([samplers[k].draw(rngs[k], sizes[k])
                                       for k in range(K)])]
        Ti = hc.TfromU(u)
        speed = np.sqrt(np.einsum("ij,ij->i", vi, vi))
        ma = pseudoatom_mass_fn(Ti, speed) * DA
        if K == 1:
            vg = rngs[0].normal(0.0, sig_g, (n_all, 3))
            za = rngs[0].normal(size=(n_all, 3))
        else:
            vg = np.concatenate([rngs[k].normal(0.0, sig_g, (sizes[k], 3))
                                 for k in range(K)])
            za = np.concatenate([rngs[k].normal(size=(sizes[k], 3))
                                 for k in range(K)])
        va = za * np.sqrt(KB * Ti / ma)[:, None]
        # IonSPA spa_heat.py steptime() collision branch, c = 1 (head-on):
        # du = ma/2 * (-2 D va.r + D^2 |r|^2),  r = va - (vg - vi),
        # D = 2 mg / (ma + mg)  ==  the pseudo-atom's elastic velocity change.
        # Mirrored as IonSPA has it, faults included: this du omits the
        # recoil term (IonSPA erratum IE-05, lab record), va is drawn at
        # kB Ti/ma rather than kB Ti (1/ma - 1/mi) (IE-06), and vg is the plain
        # Maxwell-Boltzmann partner (IE-08). recoil_correct and the declared
        # correction tiers carry them; pyrometer.sc's conserving bookkeeping
        # removes the first two.
        r = va - (vg - vi)
        Df = 2.0 * mg / (ma + mg)
        du = 0.5 * ma * (-2.0 * Df * np.einsum("ij,ij->i", va, r)
                         + Df**2 * np.einsum("ij,ij->i", r, r))
        u = np.maximum(u + du, 0.0)
        if step % record_every == 0 or step == n_steps - 1:
            trace_n.append(step)
            trace_T.append(hc.TfromU(u.mean()))
            trace_sig.append(u.std())
            for k in range(K):
                x = u[sl[k]]
                s1[k].append(float(x.sum()))
                s2[k].append(float((x * x).sum()))
    moments = [{"s1": np.array(s1[k]), "s2": np.array(s2[k]),
                "n": int(sizes[k])} for k in range(K)]
    return (u, np.array(trace_n), np.array(trace_T), np.array(trace_sig),
            moments)


def steady_state_report(u, hc, m_da, mg_da=MG_DA):
    """(T_u, sig_ratio, sigma_T) from a converged ensemble `u`.

    T_u is the recoil-corrected steady-state internal temperature
    (`pyrometer.physics.recoil_correct`, IONSPA_PLAIN_MB convention). sig_ratio is
    sigma_u/sigma_Boltzmann at T_u -- the central hypothesis's width measure
    (task 03 finding: ~1.00 when the driving f(s) is Boltzmann or coherent;
    task 10's open question was whether it survives the correctly-segmented
    coherent extreme). sigma_T is the ion-to-ion internal-temperature spread,
    sigma_u/C(T_u), a physical uncertainty with no least-squares analog.

    `mg_da` is the bath gas mass in Da (default N2); pass the driving gas's
    own mass for a non-N2 `simulate()` run (task 17), since the recoil
    correction's (1 + m_g/m_i) factor is gas-mass-dependent.
    """
    from .physics import recoil_correct
    mean_u, sig_u = float(u.mean()), float(u.std(ddof=1))
    T_raw = float(hc.TfromU(mean_u))
    T_u = float(recoil_correct(T_raw, m_da, mg_da))
    sig_B = float(hc.sigma_canonical(T_raw))
    sig_ratio = sig_u / sig_B
    sigma_T = sig_u / float(hc.CfromT(T_raw))
    return T_u, sig_ratio, sigma_T


# ---------------------------------------------------------------------------
# Sharded runs, and the error bar a recorded pool's T_u carries
# (lab record, task 108).
#
# `simulate_sharded` is `simulate` split into `n_shards` independent
# ensembles (`pyrometer.shard`): members never interact, so the merged final
# ensemble is the concatenation and the traces merge exactly on their sums.
# Shards run fused, several per process (`_simulate_core`), and a shard's
# numbers do not depend on which others it shares a process with -- so the
# result is the same bits at any `workers`, serial included, and the serial
# cost stays close to one unsharded run.
#
# `recorded_pool_report` is the reported estimator on a *recorded* pool. Each
# shard drives its own contiguous-block bootstrap resample of the recording
# (`rng.block_multiplicity`, never i.i.d. rows) from that resample's time-weighted
# distribution (`_Weighted`), so the shard-to-shard spread carries the finite-recording
# noise as well as the Monte Carlo noise, and `combined_error` splits them.
# ---------------------------------------------------------------------------

#: Contiguous blocks per bootstrap resample -- the count `sc.diagnose_condition`
#: uses for the `T_cm` sd, so the two error bars of one row are commensurable.
N_BLOCKS = 50

# The between-recording calibration (lab record, task 109). A block bootstrap
# sees only the variance a recording's own blocks carry, and a single ion's
# time-weighted <v^2> keeps correlated power out to hundreds of microseconds (the
# ion's energy switching between its guard-lateral and board-normal motions),
# so independent recordings of one condition scatter more than it says. With
# S(L) the variance per microsecond of the time-weighted <v^2> series at batch
# length L, a length-W recording bootstrapped over n_b equal blocks is short
# by
#
#     F(W, n_b) = S(W) / S(W / n_b) * n_b / (n_b - 1).
#
# S is tabulated below as (L_us, S(L)/S(1 us)), from the 34 stationary
# 2+ bradykinin plateaus (3200 us each), and validated on independent
# recordings of 6+ ubiquitin that did not set it (436 us windows, 50 blocks;
# 100 us windows, 10 blocks). Past `BETWEEN_L_MAX_US` S is held at its last
# value -- an assumption, not a measurement, flagged on every result that uses
# it.
BETWEEN_CURVE = (
    (1, 1.0), (2, 1.4964), (3, 1.8492), (4, 2.0975), (5, 2.2723),
    (6, 2.3997), (7, 2.4998), (8, 2.587), (9, 2.6686), (10, 2.747),
    (12, 2.8819), (15, 3.0005), (18, 3.0774), (22, 3.1866), (26, 3.2484),
    (32, 3.3563), (38, 3.4417), (46, 3.5222), (56, 3.5866), (68, 3.6564),
    (83, 3.7401), (100, 3.7884), (121, 3.8214), (147, 3.8786),
    (178, 3.9534), (215, 4.0222), (261, 4.0765), (316, 4.1538),
    (383, 4.2055), (436, 4.2779), (464, 4.3189), (562, 4.4082),
    (640, 4.478))
BETWEEN_L_MAX_US = 640.0


def _between_S(L_us):
    L = np.array([p[0] for p in BETWEEN_CURVE], dtype=float)
    S = np.array([p[1] for p in BETWEEN_CURVE])
    return float(np.interp(np.log(min(max(L_us, L[0]), L[-1])), np.log(L), S))


def between_factor(span_us, n_blocks):
    """The variance factor from a block-bootstrap recording term to the
    scatter between independent recordings of the same length.

    `span_us` is the recording's duration and `n_blocks` its bootstrap block
    count (blocks of `span_us / n_blocks`). -> `(F, extrapolated)`, where
    `extrapolated` is True when `span_us` lies past `BETWEEN_L_MAX_US` and F
    rests on the held curve. See `BETWEEN_CURVE`.
    """
    span_us, n_blocks = float(span_us), int(n_blocks)
    if span_us <= 0.0 or n_blocks < 2:
        raise ValueError("between_factor needs span_us > 0 and n_blocks >= 2,"
                         " got {!r}, {!r}".format(span_us, n_blocks))
    F = (_between_S(span_us) / _between_S(span_us / n_blocks)
         * n_blocks / (n_blocks - 1.0))
    return float(F), bool(span_us > BETWEEN_L_MAX_US)


def _groups(n_shards, workers):
    """Shard indices split into one contiguous group per process."""
    if hasattr(workers, "map"):
        n_groups = getattr(workers, "_processes", None) or n_shards
    else:
        n_groups = 1 if workers is None else max(int(workers), 1)
    n_groups = min(int(n_groups), n_shards)
    return [g.tolist() for g in np.array_split(np.arange(n_shards), n_groups)]


def _fused_job(job):
    from .rng import stream
    (v, spec, sizes, labels, hc, n_steps, T0, record_every, mg, T_gas,
     pmf) = job
    rngs = [stream(lab) for lab in labels]
    samplers = [_make_sampler(spec, r) for r in rngs]
    u, trace_n, _, _, mom = _simulate_core(v, samplers, sizes, rngs, hc,
                                           n_steps, T0, record_every, mg,
                                           T_gas, pmf)
    bounds = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    return ([u[bounds[k]:bounds[k + 1]].copy() for k in range(len(sizes))],
            trace_n, mom)


def _make_sampler(spec, r):
    """A shard's row sampler; a bootstrap spec draws its multiplicities from
    the shard's own stream first, before any member does."""
    kind = spec[0]
    if kind == "uniform":
        return _Uniform(spec[1])
    if kind == "weighted":
        return _Weighted(spec[1], spec[2])
    if kind == "blocks":
        from .rng import block_multiplicity
        _, tables, starts = spec
        return _Weighted(tables, starts, block_multiplicity(
            starts.shape[0] - 1, r))
    raise ValueError(kind)


def _run_sharded(v, spec, label, n_ens, n_steps, n_shards, workers, hc, T0,
                 record_every, mg, T_gas, pmf):
    """-> (per-shard final ensembles, trace_n, per-shard moments)."""
    from . import shard
    n_shards = shard.N_SHARDS if n_shards is None else int(n_shards)
    sizes = shard.sizes(n_ens, n_shards)
    groups = _groups(n_shards, workers)
    jobs = [(v, spec, [sizes[k] for k in g],
             [shard.shard_label(label, k) for k in g], hc, n_steps, T0,
             record_every, mg, T_gas, pmf) for g in groups]
    outs = shard.map_shards(_fused_job, jobs, workers)
    u_shards = [x for o in outs for x in o[0]]
    moments = [m for o in outs for m in o[2]]
    return u_shards, outs[0][1], moments


def merge_moments(parts, hc):
    """(trace_T, trace_sig) of the union ensemble, from shards' moment sums.

    `parts` are per-shard `{"s1", "s2", "n"}` dicts on one step grid; the
    result is what one ensemble of all their members traces (`sig` the
    population sd, as `simulate`'s `u.std()`).
    """
    n = float(sum(p["n"] for p in parts))
    s1 = np.sum([p["s1"] for p in parts], axis=0)
    s2 = np.sum([p["s2"] for p in parts], axis=0)
    m = s1 / n
    return hc.TfromU(m), np.sqrt(np.maximum(s2 / n - m * m, 0.0))


def simulate_sharded(v_ion, mi_kg, hc, label, n_ens=10000, n_steps=20000,
                     n_shards=None, workers=1, T0=T_GAS, record_every=50,
                     mg=MG, mg_da=None, T_gas=T_GAS,
                     pseudoatom_mass_fn=pseudoatom_mass_n2, weights=None):
    """`simulate` as `n_shards` independent shards; the same 4-tuple back.

    Shard `k` runs `shard.sizes(n_ens, n_shards)[k]` members from
    `rng.stream(shard.shard_label(label, k))` -- a label, not a generator, so
    the result reproduces from `(label, n_shards)` whatever `workers` is
    (`pyrometer.shard` for what `workers` accepts). `u` is the shards' final
    ensembles concatenated in shard order; the traces are merged from their
    moment sums (`merge_moments`). `mi_kg` is accepted for `simulate`'s
    signature and, as there, unused by the exogenous update.
    """
    if mg_da is not None:
        mg = mg_da * DA
    v_ion = np.ascontiguousarray(v_ion, dtype=float)
    if weights is None:
        spec = ("uniform", v_ion.shape[0])
    else:
        starts = np.array([0, v_ion.shape[0]])
        spec = ("weighted", _alias_tables(weights, starts), starts)
    u_shards, trace_n, mom = _run_sharded(
        v_ion, spec, label, n_ens, n_steps, n_shards, workers, hc, T0,
        record_every, mg, T_gas, pseudoatom_mass_fn)
    trace_T, trace_sig = merge_moments(mom, hc)
    return np.concatenate(u_shards), trace_n, trace_T, trace_sig


def combined_error(u_shards, hc, m_da, mg_da=MG_DA, span_us=None,
                   n_blocks=None):
    """The error of a pooled `T_u` from its shards' final ensembles.

    Every shard drove its own block-bootstrap resample of one recording.
    Within a shard members are i.i.d. given that shard's pool, so a shard
    mean's Monte Carlo variance is exactly `var_k / n_k`, and the spread of
    shard means is

        s2_between  ~  V_rec + <var_k / n_k>

    with `V_rec` the bootstrap's recording variance. The one-way
    random-effects split gives `V_rec = s2_between - <var_k / n_k>`, floored
    at 0. The pooled estimate (the mean over all shards, a bagged estimator)
    then has

        V_total = V_rec (1 + 1/K) + sum_k n_k var_k / N^2,

    the `1/K` for the resampling noise its K bootstrap pools leave in the
    mean. Neither `s2_between / K` (up to K too small when `V_rec` is small)
    nor `s2_between` (up to K too large) is that variance. Everything is in
    J/ion and mapped to kelvin at the pooled mean through
    `dT_u/du = 1 / (C(T_raw) (1 + m_g/m_i))`.

    The 95 % half-width uses a Student t with the Satterthwaite degrees of
    freedom of the two terms: `K - 1` when the recording term dominates,
    effectively infinite when it floors at 0.

    That is a *within-recording* error. Given the recording's duration
    `span_us` and its bootstrap `n_blocks`, the recording term is scaled by
    `between_factor(span_us, n_blocks)` and `sd_K` / `ci95_K` become the
    *between-recording* error -- the scatter independent recordings of the
    condition would show (lab record, task 109); the factor is taken as
    known, so the degrees of freedom are unchanged. The within-recording
    values stay in `sd_within_K` / `ci95_within_K` either way, `kind` says
    which one `sd_K` is, and `between_extrapolated` flags a factor resting
    on the held curve.
    """
    from scipy.stats import t as student_t
    u_shards = [np.asarray(u, dtype=float) for u in u_shards]
    K = len(u_shards)
    if K < 2:
        raise ValueError("combined_error needs >= 2 shards, got {}".format(K))
    n_k = np.array([u.shape[0] for u in u_shards], dtype=float)
    mean_k = np.array([u.mean() for u in u_shards])
    var_k = np.array([u.var(ddof=1) for u in u_shards])
    u_all = np.concatenate(u_shards)
    N = float(u_all.shape[0])
    s2_between = float(mean_k.var(ddof=1))
    mc_shard = float(np.mean(var_k / n_k))
    v_rec = max(s2_between - mc_shard, 0.0)
    # the pooled mean's MC variance given the shards' pools: within-shard
    # variances only (the all-member variance would add the pools' spread)
    v_mc = float(np.sum(n_k * var_k) / N ** 2)
    if span_us is not None and n_blocks:
        F, extrap = between_factor(span_us, n_blocks)
        kind = "between-recording"
    else:
        F, extrap, kind = 1.0, False, "within-recording"
    a_within = v_rec * (1.0 + 1.0 / K)
    a = F * a_within
    v_tot = a + v_mc
    dof = (v_tot ** 2 / (a ** 2 / (K - 1) + v_mc ** 2 / (N - 1))
           if v_tot > 0.0 else float("inf"))
    t95 = float(student_t.ppf(0.975, dof))
    v_within = a_within + v_mc
    dof_w = (v_within ** 2 / (a_within ** 2 / (K - 1) + v_mc ** 2 / (N - 1))
             if v_within > 0.0 else float("inf"))
    T_raw = float(hc.TfromU(u_all.mean()))
    dT_du = 1.0 / (float(hc.CfromT(T_raw)) * (1.0 + mg_da / m_da))
    sd = float(np.sqrt(v_tot) * dT_du)
    sd_w = float(np.sqrt(v_within) * dT_du)
    return {"n_shards": K, "n_members": int(N),
            "var_between_u": s2_between, "var_mc_shard_u": mc_shard,
            "var_rec_u": v_rec, "rec_floored": bool(s2_between <= mc_shard),
            "var_mc_u": v_mc, "var_total_u": v_tot, "dT_du": dT_du,
            "sd_rec_K": float(np.sqrt(v_rec) * dT_du),
            "sd_mc_K": float(np.sqrt(v_mc) * dT_du),
            "sd_K": sd, "dof": float(dof), "t95": t95,
            "ci95_K": t95 * sd, "kind": kind,
            "between_factor": F, "between_extrapolated": extrap,
            "span_us": None if span_us is None else float(span_us),
            "sd_within_K": sd_w,
            "ci95_within_K": float(student_t.ppf(0.975, dof_w)) * sd_w}


def _recorded_spec(v_ion, n_blocks, mg, T_gas, ticks=None):
    """A pool's row-sampler spec, bootstrapped over `n_blocks` contiguous
    blocks (or not at all, `n_blocks=None`): a recorded pool's time-weighted
    weights, or, given `ticks`, a time stream's own row weights (lab record,
    task 138) -- on a time stream the blocks are blocks of time."""
    from . import physics
    if ticks is None:
        w = physics.time_weights(v_ion, T_gas, mg)
    else:
        w = np.asarray(ticks, dtype=float)
        if w.shape != (v_ion.shape[0],) or not np.all(w >= 1.0):
            raise ValueError("ticks must be one weight >= 1 per time row")
    if not n_blocks:
        starts = np.array([0, v_ion.shape[0]])
        return ("weighted", _alias_tables(w, starts), starts)
    starts = np.concatenate([[0], np.cumsum(
        [len(b) for b in np.array_split(np.arange(v_ion.shape[0]),
                                        int(n_blocks))])]).astype(np.int64)
    return ("blocks", _alias_tables(w, starts), starts)


def recorded_pool_many(pools, hc, labels, *, n_ens=10000, n_steps=16000,
                       n_shards=None, n_blocks=N_BLOCKS, workers=1,
                       mg_da=MG_DA, T_gas=T_GAS, T0=T_GAS, ticks=None):
    """`recorded_pool_shards` for several recorded pools on one set of workers.

    -> one list of per-shard final ensembles per pool, in `pools` order. The
    shards of all pools are dispatched together, each pool's split into as
    many groups as the workers leave room for, so a driver with many windows
    or files keeps every process busy. The numbers do not depend on
    `workers`: a pool's shard `k` always draws from
    `rng.stream(shard.shard_label(labels[i], k))`.

    `ticks`: one entry per pool, None for a recorded pool or the time
    stream's `ticks` for a pool that is a time stream (see
    `recorded_pool_report`).
    """
    from . import shard
    n_shards = shard.N_SHARDS if n_shards is None else int(n_shards)
    pools = [np.ascontiguousarray(v, dtype=float) for v in pools]
    labels = list(labels)
    if len(labels) != len(pools):
        raise ValueError("one label per pool")
    ticks = [None] * len(pools) if ticks is None else list(ticks)
    if len(ticks) != len(pools):
        raise ValueError("one ticks entry (or None) per pool")
    mg = mg_da * DA
    sizes = shard.sizes(n_ens, n_shards)
    if hasattr(workers, "map"):
        n_proc = getattr(workers, "_processes", None) or n_shards
    else:
        n_proc = 1 if workers is None else max(int(workers), 1)
    per_pool = min(n_shards, max(1, -(-int(n_proc) // max(len(pools), 1))))
    groups = [g.tolist() for g in np.array_split(np.arange(n_shards),
                                                   per_pool)]
    jobs, owner = [], []
    for i, (v, lab, tk) in enumerate(zip(pools, labels, ticks)):
        spec = _recorded_spec(v, n_blocks, mg, T_gas, ticks=tk)
        for g in groups:
            jobs.append((v, spec, [sizes[k] for k in g],
                         [shard.shard_label(lab, k) for k in g], hc, n_steps,
                         T0, 50, mg, T_gas, pseudoatom_mass_n2))
            owner.append(i)
    outs = shard.map_shards(_fused_job, jobs, workers)
    result = [[] for _ in pools]
    for i, o in zip(owner, outs):
        result[i].extend(o[0])
    return result


def recorded_pool_shards(v_ion, hc, label, *, n_ens=10000, n_steps=16000,
                         n_shards=None, n_blocks=N_BLOCKS, workers=1,
                         mg_da=MG_DA, T_gas=T_GAS, T0=T_GAS, ticks=None):
    """The per-shard final ensembles `recorded_pool_report` is built from.

    Exposed, with `recorded_pool_many` for several pools at once, so a driver
    can dispatch its own shards and report each pool with
    `recorded_pool_record`. Arguments as `recorded_pool_report`'s.
    """
    return recorded_pool_many(
        [v_ion], hc, [label], n_ens=n_ens, n_steps=n_steps,
        n_shards=n_shards, n_blocks=n_blocks, workers=workers, mg_da=mg_da,
        T_gas=T_gas, T0=T0, ticks=[ticks])[0]


@deprecated.old_keywords("mc.recorded_pool_record")
def recorded_pool_record(u_shards, hc, m_da, *, label=None, case=None,
                         tier="auto", resolved=None, n_steps=None,
                         n_blocks=N_BLOCKS, span_us=None, mg_da=MG_DA,
                         T_gas=T_GAS, time_weighted_path=None):
    """`tiered_report` on the pooled shards, with `combined_error` attached
    (between-recording when `span_us` is given, see `recorded_pool_report`).
    `time_weighted_path` names the stream the shards drove from
    (`physics.TIME_WEIGHTED_PATH_TIME` / `TIME_WEIGHTED_PATH_DEWEIGHTED`); it defaults
    to the de-weighted collision stream, the only path before task 138."""
    from . import physics
    u = np.concatenate(u_shards)
    rec = tiered_report(u, hc, m_da, case=case, tier=tier, mg_da=mg_da,
                        T_gas=T_gas, resolved=resolved)
    rec["time_weighted_path"] = (physics.TIME_WEIGHTED_PATH_DEWEIGHTED
                                 if time_weighted_path is None
                                 else time_weighted_path)
    err = combined_error(u_shards, hc, m_da, mg_da, span_us=span_us,
                         n_blocks=n_blocks)
    rec["T_u_sd"] = err["sd_K"]
    rec["T_u_ci95"] = err["ci95_K"]
    rec["T_u_sd_within"] = err["sd_within_K"]
    rec["T_u_ci95_within"] = err["ci95_within_K"]
    _scale_errors(rec)
    rec["error_kind"] = err["kind"]
    rec["error"] = err
    rec["error_settings"] = {
        "n_ens": int(u.shape[0]),
        "n_steps": None if n_steps is None else int(n_steps),
        "n_shards": len(u_shards),
        "n_blocks": None if not n_blocks else int(n_blocks),
        "span_us": None if span_us is None else float(span_us),
        "label": label, "rng_labels": "{}:shard<k>".format(label)}
    return rec


def recorded_pool_report(v_ion, m_da, hc, label, *, n_ens=10000,
                         n_steps=16000, n_shards=None, n_blocks=N_BLOCKS,
                         span_us=None, workers=1, case=None, tier="auto",
                         resolved=None, mg_da=MG_DA, T_gas=T_GAS, ticks=None):
    """`T_u` of a recorded pool with its combined recording + MC error bar.

    `v_ion` is the **recorded** pool of one segmented condition, in recorded
    order: the bootstrap resamples contiguous blocks of it, and the order is
    what preserves its autocorrelation. Shard `k` draws its block
    multiplicities and then its members from
    `rng.stream(shard.shard_label(label, k))`, and drives
    `shard.sizes(n_ens, n_shards)[k]` members from that resample's time-weighted
    distribution. The reported `T_u` is the pooled (all-shard) ensemble's,
    stamped through `tiered_report`; `combined_error` supplies the error bar.
    Pass `n_blocks=None` to drive every shard from the original pool
    instead: no recording term, the MC-only reference.

    **Or the flight's time stream** (lab record, task 138): pass the time
    stream's velocities as `v_ion` and its `ticks` as `ticks`, and every
    shard drives from the time average directly -- rows drawn in proportion
    to their `ticks`, no `physics.time_weights` -- with the bootstrap's
    contiguous blocks now blocks of time. The record's `time_weighted_path` says
    which stream drove it (`physics.TIME_WEIGHTED_PATHS` has the sentence a reader
    needs); the two paths give the same `T_u` to the paired scatter of the
    recording itself (`T_u` follows its time-weighted pool 1.08 : 1, task 134).

    Keys added to `tiered_report`'s record:

    `span_us` is the recording's duration in microseconds (the segmented
    window, `tof` max - min for a whole flight). **Pass it**: with it the
    error bar is the *between-recording* one -- the scatter independent
    recordings of this condition would show, through `between_factor` (lab
    record, task 109). Without it the bar is the within-recording bootstrap
    alone, which on a single ion understates that scatter (by ~1.3x in sd
    on 436 us, 50 blocks), and `error_kind` says so.

    Keys added to `tiered_report`'s record:

    * `T_u_sd` / `T_u_ci95` -- the combined statistical sd and 95 %
      half-width of `T_u`; at tier 3 also `T_u_f_sd` / `T_u_f_ci95`, the
      same scaled by `1/(1 + f)`, as the residual scales the excess
      temperature; `error_kind` --
      `"between-recording"` or `"within-recording"`;
    * `T_u_sd_within` / `T_u_ci95_within` -- the uncalibrated
      within-recording error of `T_u`;
    * `error` -- `combined_error`'s full split (`sd_rec_K`, `sd_mc_K`,
      `between_factor`, `between_extrapolated`, ..., on the tier-2 scale),
      and `error_settings`.

    What the error bar covers: the recording's finite length -- calibrated,
    given `span_us`, to independent recordings of the same length -- and the
    Monte Carlo. What it cannot cover: every systematic (the tier-2 band, or
    the tier-3 correction's own uncertainty, which is stated separately), and
    anything common to the whole recording -- a mis-segmented window, or a
    condition that differs from the one intended. The calibration is
    measured to 640 us recordings; longer ones set `between_extrapolated`.
    """
    from . import physics
    u_shards = recorded_pool_shards(
        v_ion, hc, label, n_ens=n_ens, n_steps=n_steps, n_shards=n_shards,
        n_blocks=n_blocks, workers=workers, mg_da=mg_da, T_gas=T_gas,
        ticks=ticks)
    return recorded_pool_record(
        u_shards, hc, m_da, label=label, case=case, tier=tier,
        resolved=resolved, n_steps=n_steps, n_blocks=n_blocks,
        span_us=span_us, mg_da=mg_da, T_gas=T_gas,
        time_weighted_path=(physics.TIME_WEIGHTED_PATH_DEWEIGHTED
                            if ticks is None
                            else physics.TIME_WEIGHTED_PATH_TIME))


# ---------------------------------------------------------------------------
# The tiered reporting pathway.
#
# `steady_state_report` above returns a tier-2 temperature: the exogenous MC
# driven from the time-weighted pool, plus the recoil correction. Which further
# corrections a reported number carries is declared in `physics.CORRECTION_TIERS`, and the
# per-condition measurements that reach tier 3 live in `pyrometer.sc`. These
# wrappers apply that ladder and stamp the result, so the tier of a reported
# temperature travels with it instead of living in prose.
#
# Two rules are enforced here rather than documented: a set reported together
# uses one tier for all of its points or none of them, and an explicit request
# for a tier a condition cannot reach is an error, not a silent downgrade.
# Only `tier="auto"` falls back, and it falls back for the whole set together.
#
# Time-resolved reports (`pyrometer.timeseries`) reuse this pathway unchanged
# but cap at tier 2 -- see `timeseries.resolve_tier` for the reason.
#
# A `case` is a store key (`sc.CORRECTIONS`), `None` (no measured
# correction), or an `sc.Correction` object -- the last for a condition
# outside the store that carries its own sidecar (`sc.load_correction`). An
# object's diagnostics are judged on load exactly as a key's are.
# A key names its geometry: a bare name is the stock arrays', a `hold-` name
# (or a `pyrometer.data` key with `-hold `) the hold region's (lab record,
# task 171), and a set may not span two.
# ---------------------------------------------------------------------------

def _case_correction(case):
    """(label, Correction or None) for a store key, `None`, or a Correction."""
    from . import sc
    if case is None:
        return None, None
    if isinstance(case, sc.Correction):
        return case.case, case
    return case, sc.correction(case)


def resolve_tier(cases, tier="auto"):
    """The one correction tier a whole table or fit may be reported at.

    `cases` is the cases the set contains: store keys, `sc.Correction`
    objects, or `None` for conditions with no measured correction, which can
    never reach tier 3. Returns a dict carrying the resolved level, what each
    case could have reached on its own (keyed by case name), and -- when
    `tier="auto"` had to fall back -- why.

    A set is of one geometry (`sc.geometry_of`): cases that span the stock
    arrays and the hold region raise `ValueError`, at every tier, because no
    table holds both.

    A correction measured outside `sc.TIER3_DOMAIN` (`Correction.domain`;
    lab record, task 225) keeps tier 3 -- the guard warns, it does not
    refuse. Its per-case record carries `domain_warning` (`None` for every
    in-domain case) and its reason says so; the returned dict carries
    `domain_warnings`, `{case: warning}`, and when the set resolves to tier 3
    with any of them a single `UserWarning` is raised for the call.

    Every measured correction reaches tier 3 (lab record, task 230: measured
    means applied); a case without one is tier 2 because nothing was
    measured. `sc.diagnostics_warning` (shape class `mixture`, or `Q_het` at
    the longest dwell window above threshold) follows the domain warning's
    pattern: per case as `diagnostics_warning`, for the set as
    `diagnostics_warnings`, and one `UserWarning` per call at tier 3. It never
    refuses.
    """
    import warnings
    from . import physics, sc
    cases = list(cases)
    per_case = {}
    geometries = {}
    for c in cases:
        if c is None:
            continue
        label, corr = _case_correction(c)
        geometries.setdefault(sc.geometry_of(corr if corr is not None else label),
                              []).append(label)
    if len(geometries) > 1:
        raise ValueError(
            "one table, one geometry: these cases span {} ({}). Report each "
            "geometry's rows in a table of its own (lab record, task 171)."
            .format(sorted(geometries), geometries))
    for c in cases:
        c, corr = _case_correction(c)
        dom = None if corr is None else corr.domain_warning
        diag = None if corr is None else corr.diagnostics_warning
        if corr is None:
            per_case[c] = {"available": 2, "reason": "no measured correction"}
        else:
            per_case[c] = {"available": 3, "reason": "measured" + "".join(
                "; " + w for w in (dom, diag) if w)}
        per_case[c]["domain_warning"] = dom
        per_case[c]["diagnostics_warning"] = diag
    domain_warnings = {c: d["domain_warning"] for c, d in per_case.items()
                       if d["domain_warning"]}
    diagnostics_warnings = {c: d["diagnostics_warning"]
                            for c, d in per_case.items()
                            if d["diagnostics_warning"]}
    reachable = min([d["available"] for d in per_case.values()], default=2)

    if tier == "auto":
        level = reachable
        short = [c for c, d in per_case.items() if d["available"] < 3]
        reason = None if level == 3 else (
            "fell back to tier {} together: {} cannot reach tier 3 ({})".format(
                level, short,
                "; ".join(sorted({d["reason"] for d in per_case.values()
                                  if d["available"] < 3}))))
    else:
        t = physics.tier(tier)
        if t.prohibited:
            raise ValueError(
                "tier {} ({}) is prohibited: {}".format(
                    t.level, t.name, t.leaves[0] if t.leaves else t.validity))
        if t.level < 2:
            raise ValueError(
                "tier {} ({}) is a pool-level tier; an internal temperature "
                "is a tier-2 quantity by construction (it is the exogenous MC "
                "plus the recoil correction). Report T_cm at tier 1."
                .format(t.level, t.name))
        if t.level > reachable:
            short = {c: d["reason"] for c, d in per_case.items()
                     if d["available"] < t.level}
            raise ValueError(
                "tier {} requested but not available for {}. Either measure "
                "those conditions (pyrometer.sc.measure_correction) or report "
                "the whole set at tier {} -- mixing tiers within one table or "
                "fit is what the one-tier rule forbids.".format(
                    t.level, short, reachable))
        level, reason = t.level, None
    if level >= 3 and domain_warnings:
        warnings.warn("reported at tier 3 outside the validated domain: "
                      + "; ".join("{}: {}".format(c, w) for c, w
                                  in domain_warnings.items()), stacklevel=2)
    if level >= 3 and diagnostics_warnings:
        warnings.warn("reported at tier 3 on a condition the diagnostics flag: "
                      + "; ".join("{}: {}".format(c, w) for c, w
                                  in diagnostics_warnings.items()),
                      stacklevel=2)
    return {"level": level, "requested": tier, "per_case": per_case,
            "reachable": reachable, "fallback_reason": reason,
            "domain_warnings": domain_warnings,
            "diagnostics_warnings": diagnostics_warnings}


def _scale_errors(rec):
    """Fill `T_u_f_sd` / `T_u_f_ci95` from `T_u`'s own pair at tier 3."""
    if rec["tier"] >= 3:
        for k in ("sd", "ci95"):
            v = rec.get("T_u_" + k)
            rec["T_u_f_" + k] = None if v is None else v / (1.0 + rec["f"])


def apply_tier(T_u, case=None, tier="auto", T_u_ci95=None, T_gas=T_GAS,
               resolved=None, mg_da=MG_DA):
    """Report an already-computed tier-2 `T_u` at a declared correction tier.

    Returns a dict (`deprecated.TierRecord`) carrying the temperature, the
    tier it is reported at, what that tier does *not* remove, and either the
    correction applied (tier 3) or the systematic left standing (tier 2).

    **`T_u` is the same quantity at every tier**: the exogenous estimate with
    the recoil correction, the `T_u` handed in. At tier 3 the record also
    carries the measured residual `f` and the residual-corrected temperature
    `T_u_f = T_gas + (T_u - T_gas)/(1 + f)`, with `T_u_f_sd` and `T_u_f_ci95`
    (`T_u`'s own pair over `1 + f`, None where `T_u` has none);
    `dT_correction_K` is `T_u_f - T_u`. Below tier 3 there is no `f` and no
    `T_u_f`. `dT_K` is the excess temperature `T_u - T_gas`. (Until lab
    record, task 255 a tier-3 record's `T_u` was the corrected value.)

    Pass `resolved` (from `resolve_tier`) when reporting one member of a
    set, so every member is stamped with the set's shared tier. `case` is a store key, `None`, or an
    `sc.Correction` (a sidecar); the record's `case` is always the name.

    `domain_warning` (lab record, task 225) is `None` unless a tier-3
    correction is outside `sc.TIER3_DOMAIN`: measured there
    (`Correction.domain`, which `resolve_tier` has already warned of), or
    applied there -- `T_gas` or the bath mass `mg_da` off the domain, which
    raises its own `UserWarning`. Tier 3 is kept either way.
    """
    from . import physics, sc
    if resolved is None:
        resolved = resolve_tier([case], tier)
    level = resolved["level"]
    t = physics.tier(level)
    case, corr = _case_correction(case)
    dT = float(T_u) - T_gas

    rec = TierRecord({
           "case": case, "tier": level, "tier_name": t.name,
           "tier_transform": t.transform, "leaves": t.leaves,
           "requested_tier": resolved["requested"],
           "fallback_reason": resolved["fallback_reason"],
           "T_u": float(T_u), "T_u_ci95": T_u_ci95,
           "T_gas": T_gas, "dT_K": dT})
    if level >= 3:
        rec["f"] = corr.f
        rec["T_u_f"] = float(corr.apply(T_u, T_gas))
        _scale_errors(rec)
        rec["dT_correction_K"] = rec["T_u_f"] - float(T_u)
        rec["correction_sig_stat"] = corr.sig_stat
        rec["correction_sig_match"] = corr.sig_match
        rec["correction_sd_K"] = corr.uncertainty_K(T_u, T_gas)
        rec["correction_source"] = corr.source
        rec["correction_diagnostics"] = corr.diagnostics.copy()
        rec["systematic_frac_excess"] = None
        rec["systematic_K"] = None
        gas = next((k for k, g in physics.GASES.items()
                    if g["mg_da"] == mg_da), "mg_da={:g}".format(mg_da))
        applied = sc.domain_verdict(gas, T_gas)["warning"]
        if applied is not None:
            import warnings
            warnings.warn("{} applied outside the validated domain: {}".format(
                case, applied), stacklevel=2)
        msgs = [m for m in (corr.domain_warning,
                            applied and "applied: " + applied) if m]
        rec["domain_warning"] = " | ".join(msgs) if msgs else None
        rec["diagnostics_warning"] = corr.diagnostics_warning
    else:
        rec["dT_correction_K"] = 0.0
        rec["systematic_frac_excess"] = sc.BAND
        # what tier 3 would take off, if the pooled band applied here
        rec["systematic_K"] = tuple(
            -dT * f / (1.0 + f) for f in sc.BAND)
        rec["systematic_note"] = sc.BAND_NOTE
        rec["domain_warning"] = None
        rec["diagnostics_warning"] = None
    return rec


def tiered_report(u, hc, m_da, case=None, tier="auto", mg_da=MG_DA,
                  T_gas=T_GAS, resolved=None):
    """`steady_state_report` plus the correction tier, as one stamped dict.

    The width statistics are unchanged by the tier: a tier-3 correction
    scales the excess temperature of the mean, so `sig_ratio` and `sigma_T`
    describe the same ensemble either way.
    """
    T_u, sig_ratio, sigma_T = steady_state_report(u, hc, m_da, mg_da)
    rec = apply_tier(T_u, case=case, tier=tier, T_gas=T_gas,
                     resolved=resolved, mg_da=mg_da)
    rec["sig_ratio"] = sig_ratio
    rec["sigma_T"] = sigma_T
    rec["m_da"] = m_da
    rec["mg_da"] = mg_da
    return rec


def tiered_report_set(entries, tier="auto", T_gas=T_GAS):
    """Report a whole table or fit at one tier -- all points or none.

    `entries` is a sequence of dicts, each with a `case` and a tier-2 `T_u`
    (optionally `T_u_ci95` and any extra keys, which are carried through).
    Returns `(rows, resolved)`; every row is stamped with the same tier, and
    `resolved` says why that tier and what each condition could have reached.
    An entry's own `f` and `T_u_f*` are not carried through: a row holds the
    ones applied here, or none.
    """
    entries = list(entries)
    resolved = resolve_tier([e.get("case") for e in entries], tier)
    rows = []
    for e in entries:
        rec = apply_tier(e["T_u"], case=e.get("case"), tier=tier,
                         T_u_ci95=e.get("T_u_ci95"), T_gas=T_gas,
                         resolved=resolved)
        for k, v in e.items():
            if k not in ("T_u", "case", "T_u_ci95", "f", "T_u_f",
                         "T_u_f_sd", "T_u_f_ci95"):
                rec.setdefault(k, v)
        _scale_errors(rec)
        rows.append(rec)
    return rows, resolved

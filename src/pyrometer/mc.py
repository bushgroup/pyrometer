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
`T_GAS` -- exactly how `pyrometer.physics.lsq_baseline` / the Bush pipeline's
`generate_density()` builds `f(s)`. This is the `IONSPA_PLAIN_MB` convention in
`pyrometer.physics`: its `recoil_correct()` is calibrated to the exogenous-velocity
bias this stepper introduces, and must be applied to any temperature computed
from its output (see the lab note exogenous-velocity-recoil-bias).
"""

import numpy as np

from . import DA, KB, MG, MG_DA, T_GAS
from .physics import pseudoatom_mass_n2


def simulate(v_ion, mi_kg, hc, rng, n_ens=10000, n_steps=20000, T0=T_GAS,
             record_every=50, mg=MG, mg_da=None, T_gas=T_GAS,
             pseudoatom_mass_fn=pseudoatom_mass_n2):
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
    """
    if mg_da is not None:
        mg = mg_da * DA
    n_ev = v_ion.shape[0]
    u = np.full(n_ens, hc.UfromT(T0))
    sig_g = np.sqrt(KB * T_gas / mg)
    trace_n, trace_T, trace_sig = [], [], []
    for step in range(n_steps):
        vi = v_ion[rng.integers(0, n_ev, n_ens)]
        Ti = hc.TfromU(u)
        speed = np.sqrt(np.einsum("ij,ij->i", vi, vi))
        ma = pseudoatom_mass_fn(Ti, speed) * DA
        vg = rng.normal(0.0, sig_g, (n_ens, 3))
        va = rng.normal(size=(n_ens, 3)) * np.sqrt(KB * Ti / ma)[:, None]
        # IonSPA spa_heat.py steptime() collision branch, c = 1 (head-on):
        # du = ma/2 * (-2 D va.r + D^2 |r|^2),  r = va - (vg - vi),
        # D = 2 mg / (ma + mg)  ==  the pseudo-atom's elastic velocity change.
        r = va - (vg - vi)
        Df = 2.0 * mg / (ma + mg)
        du = 0.5 * ma * (-2.0 * Df * np.einsum("ij,ij->i", va, r)
                         + Df**2 * np.einsum("ij,ij->i", r, r))
        u = np.maximum(u + du, 0.0)
        if step % record_every == 0 or step == n_steps - 1:
            trace_n.append(step)
            trace_T.append(hc.TfromU(u.mean()))
            trace_sig.append(u.std())
    return u, np.array(trace_n), np.array(trace_T), np.array(trace_sig)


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
# The tiered reporting pathway.
#
# `steady_state_report` above returns a tier-2 temperature: ambient-driven
# exogenous MC plus the recoil correction. Which further corrections a
# reported number carries is declared in `physics.CORRECTION_TIERS`, and the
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
# object's recorded licence is the licence of record, exactly as a key's is.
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
    """
    from . import physics
    cases = list(cases)
    per_case = {}
    for c in cases:
        c, corr = _case_correction(c)
        if corr is None:
            per_case[c] = {"available": 2, "reason": "no measured correction"}
        elif not corr.licensed:
            per_case[c] = {"available": 2, "reason": "not licensed"}
        else:
            per_case[c] = {"available": 3, "reason": "licensed and measured"}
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
                "plus the recoil correction). Report T_amb_E at tier 1."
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
    return {"level": level, "requested": tier, "per_case": per_case,
            "reachable": reachable, "fallback_reason": reason}


def apply_tier(T_u, case=None, tier="auto", T_u_ci95=None, T_gas=T_GAS,
               resolved=None):
    """Report an already-computed tier-2 `T_u` at a declared correction tier.

    Returns a dict carrying the temperature, the tier it is reported at, what
    that tier does *not* remove, and either the correction applied (tier 3) or
    the systematic left standing (tier 2). Pass `resolved` (from
    `resolve_tier`) when reporting one member of a set, so every member is
    stamped with the set's shared tier. `case` is a store key, `None`, or an
    `sc.Correction` (a sidecar); the record's `case` is always the name.
    """
    from . import physics, sc
    if resolved is None:
        resolved = resolve_tier([case], tier)
    level = resolved["level"]
    t = physics.tier(level)
    case, corr = _case_correction(case)
    excess = float(T_u) - T_gas

    rec = {"case": case, "tier": level, "tier_name": t.name,
           "tier_transform": t.transform, "leaves": t.leaves,
           "requested_tier": resolved["requested"],
           "fallback_reason": resolved["fallback_reason"],
           "T_u_tier2": float(T_u), "T_u_ci95": T_u_ci95,
           "T_gas": T_gas, "excess_K": excess}
    if level >= 3:
        rec["T_u"] = float(corr.apply(T_u, T_gas))
        rec["dT_correction_K"] = rec["T_u"] - float(T_u)
        rec["correction_f"] = corr.f
        rec["correction_sig_stat"] = corr.sig_stat
        rec["correction_sig_match"] = corr.sig_match
        rec["correction_sd_K"] = corr.uncertainty_K(T_u, T_gas)
        rec["correction_source"] = corr.source
        rec["correction_licence"] = corr.licence
        rec["systematic_frac_excess"] = None
        rec["systematic_K"] = None
    else:
        rec["T_u"] = float(T_u)
        rec["dT_correction_K"] = 0.0
        rec["correction_f"] = None
        rec["systematic_frac_excess"] = sc.BAND
        # what tier 3 would take off, if the pooled band applied here
        rec["systematic_K"] = tuple(
            -excess * f / (1.0 + f) for f in sc.BAND)
        rec["systematic_note"] = sc.BAND_NOTE
    return rec


def tiered_report(u, hc, m_da, case=None, tier="auto", mg_da=MG_DA,
                  T_gas=T_GAS, resolved=None):
    """`steady_state_report` plus the correction tier, as one stamped dict.

    The width statistics are unchanged by the tier: a tier-3 correction is a
    multiplicative shift of the mean, so `sig_ratio` and `sigma_T` describe
    the same ensemble either way.
    """
    T_u, sig_ratio, sigma_T = steady_state_report(u, hc, m_da, mg_da)
    rec = apply_tier(T_u, case=case, tier=tier, T_gas=T_gas,
                     resolved=resolved)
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
    """
    entries = list(entries)
    resolved = resolve_tier([e.get("case") for e in entries], tier)
    rows = []
    for e in entries:
        rec = apply_tier(e["T_u"], case=e.get("case"), tier=tier,
                         T_u_ci95=e.get("T_u_ci95"), T_gas=T_gas,
                         resolved=resolved)
        for k, v in e.items():
            if k not in ("T_u", "case", "T_u_ci95"):
                rec.setdefault(k, v)
        rows.append(rec)
    return rows, resolved

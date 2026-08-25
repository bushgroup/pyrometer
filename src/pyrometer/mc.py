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

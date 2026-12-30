"""Estimator primitives shared across strategies.

Contents: the IonSPA pseudo-atom mass fit, the Wannier / two-temperature
closed form, the exogenous-drive recoil correction *bundled with its pairing
convention* (see Convention -- the one place where this layout actively
prevents a physics error), the temperature-free shape metrics, and the
relative-speed fit that defines "the current method".
"""

import numpy as np
from scipy.special import erf
from scipy.optimize import leastsq

from . import KB, DA, MASTER_SEED, MG, MG_DA, T_GAS
from . import deprecated
from .rng import gas_draw as _gas_draw, stream as _stream

# Exact reference values of the shape metrics for any Maxwell-Boltzmann
# relative-speed distribution, at any temperature and reduced mass.
K_MB = 5.0 / 3.0     # <s^4>/<s^2>^2
R_MB = 1.0           # (3/4) <s^3>/(<s><s^2>)


# ---------------------------------------------------------------------------
# Pseudo-atom mass: m_a = C1 v exp(-v/C2) + m_g, C1 = e (C3 - m_g)/C2,
# C2 = a T^2 + b T + c (Green and Prell 2026, eqs 4-7).
#
# N2 is the fit IonSPA's authors publish and distribute: the pseudo-monatomic
# nitrogen / AMBER99 row of Green and Prell 2026, SI Table S2 (doi
# 10.1021/jasms.6c00292), with the Gaussian temperature term C3 of the
# authors' later record (doi 10.5281/zenodo.24696407). It does NOT mirror the
# pinned external/GetIonSPA, whose cell.py (code of 2025-04-03) holds an
# earlier, unpublished fit; that one is kept below as
# `pseudoatom_mass_n2_2025` (lab record, tasks 240 and 241). He still mirrors
# the pin's ionspa/cell.py pseudoatom_mass() branch for gas == 'he'.
#
# What is assumed about the N2 fit, where the sources leave a choice (lab
# record, task 241; IonSPA erratum IE-11):
#  1. The speed argument is the ion's speed in the frame of the gas's bulk
#     flow, as IonSPA's spa_heat.py passes it. The paper's eq 4 writes the
#     collision speed; read that way T_u would be lower. A stated model-form
#     term, not applied.
#  2. The sign in A = f - e^2/(4d) - m_g is the authors' code's (minus). The
#     two documents of the later record print a plus.
#  3. The row is pseudo-monatomic N2 / AMBER99, the one active in the authors'
#     release; the OPLS-AA row gives T_u within 0.7 K of it.
#  4. m_g is this package's MG_DA (28.0 Da). The peak f - e^2/(4d) does not
#     depend on m_g, and 28.0134 Da moves the function by at most 0.013 Da.
#  5. The fit is used below its simulated range: nothing was simulated under
#     751 m/s, and C2 = 2599.9 m/s is a limit of the fitting, 0.1 m/s under
#     the top of the simulated speeds, not a located maximum.
#  6. Only N2 moved. The He row is the pin's.
#  7. external/ stays pinned and read-only; the authors' later cell.py is not
#     installed.
#
# The mass's dependence on ion speed is IonSPA's (erratum IE-11). The cap and
# the floor are this module's workarounds for a fit's domain: a C2 that
# crosses zero (IE-12; the April 2025 N2 fit only, at 1721 K) and a mass below
# the gas mass, then negative (IE-13; the quadratic C3 only -- the Gaussian
# C3 never falls below m_g).
# ---------------------------------------------------------------------------

def _coeff2_safe_cap(a, b, c, margin=0.85):
    """Largest T at which `coeff2 = a T^2 + b T + c` stays safely positive.

    The April 2025 N2 fit's `coeff2` is a downward parabola (a < 0) that
    crosses zero near 1721 K; above that the pseudo-atom mass formula divides
    by a near-zero or negative coeff2 and `exp(-veli/coeff2)` overflows (task
    17 found this driving the mass=200 Da / T_target=960 K sweep corner: a
    light ion's per-collision energy kick can push one ensemble member's
    internal temperature past the fit's validity range even when the mean
    stays far below it). The published N2 fit's and the He fit's `coeff2` are
    constant to rounding (`a` ~ -3e-17), so their zero is beyond 1e9 K and
    the cap never binds below it. `np.inf` if `coeff2` never turns negative
    for T > 0.
    """
    if abs(a) < 1e-30:
        return np.inf
    disc = b * b - 4.0 * a * c
    if disc < 0.0:
        return np.inf
    roots = [r for r in ((-b + np.sqrt(disc)) / (2.0 * a),
                        (-b - np.sqrt(disc)) / (2.0 * a)) if r > 0.0]
    return margin * min(roots) if roots else np.inf


def _c3_gaussian(T, mg_da, d, e, f):
    """The Gaussian temperature term: `A exp(-(T - x0)^2 / (2 s^2)) + m_g`.

    `A = f - e^2/(4d) - m_g`, `s^2 = -A/(2d)`, `x0 = e s^2/A`: the Gaussian
    whose peak, and whose curvature there, are those of the quadratic
    `d T^2 + e T + f` (d < 0), and which tends to `m_g` far from the peak
    instead of crossing it. The minus sign in `A` is the authors' code's.
    """
    A = f - e * e / (4.0 * d) - mg_da
    s2 = -A / (2.0 * d)
    x0 = e * s2 / A
    return A * np.exp(-(T - x0) ** 2 / (2.0 * s2)) + mg_da


def _pseudoatom_mass(T, veli, mg_da, a, b, c, d, e, f, T_cap=np.inf,
                     c3="quadratic"):
    """`c3`: "quadratic" (`d T^2 + e T + f`, Table S2 as printed and the
    April 2025 code) or "gaussian" (`_c3_gaussian` on the same d, e, f)."""
    T = np.minimum(T, T_cap)
    coeff2 = a * T**2 + b * T + c
    if c3 == "gaussian":
        ma_T = _c3_gaussian(T, mg_da, d, e, f)
    elif c3 == "quadratic":
        ma_T = d * T**2 + e * T + f
    else:
        raise ValueError("c3 must be 'quadratic' or 'gaussian', not {!r}".format(c3))
    coeff1 = np.e * (ma_T - mg_da) / coeff2
    ma = coeff1 * veli * np.exp(-veli / coeff2) + mg_da
    # Floor at the gas-particle mass, which is the fit's own value at zero
    # ion speed. (The pseudo-atom is the part of the ion that the gas particle
    # strikes, not the gas particle.) A quadratic `ma_T - mg_da` can cross zero
    # and turn negative before T_cap does (task 17: He at T > ~1500 K, high
    # veli -- a light, hard-driven ion's per-collision transient can reach
    # there even though its steady state sits far below), which would
    # otherwise hand `simulate()` a negative mass and a NaN velocity draw.
    # With the Gaussian term the floor never binds.
    return np.maximum(ma, mg_da)


# Green and Prell 2026, SI Table S2, pseudo-monatomic nitrogen / AMBER99.
_N2_PA_COEFFS = (-3e-17, 4e-14, 2599.9, -5e-06, -0.0048, 54.362)
_N2_PA_TCAP = _coeff2_safe_cap(*_N2_PA_COEFFS[:3])   # ~1e9 K: never binds
assert _N2_PA_COEFFS[3] < 0.0 and (
    _N2_PA_COEFFS[5] - _N2_PA_COEFFS[4] ** 2 / (4.0 * _N2_PA_COEFFS[3]) > MG_DA)


def pseudoatom_mass_n2(T, veli, mg_da=MG_DA):
    """N2 pseudo-atom mass in Daltons: the published fit, Gaussian in T.

    T in K (the ion's internal temperature); veli in m/s, the ion's speed in
    the frame of the gas's bulk flow (the lab-frame ion speed in a gas at
    rest). Coefficients and assumptions: the block comment above.
    """
    return _pseudoatom_mass(T, veli, mg_da, *_N2_PA_COEFFS, T_cap=_N2_PA_TCAP,
                            c3="gaussian")


# The fit of the IonSPA code of 2025-04-03 (the pinned external/GetIonSPA,
# cell.py "Unified PA fit numbers"), which this package used until lab record,
# task 241. Published nowhere; superseded. Kept callable so that a number of
# the earlier record can be reproduced.
_N2_PA_COEFFS_2025 = (-0.0019, 2.7834, 836.36, -2e-05, 0.0311, 59.267)
_N2_PA_TCAP_2025 = _coeff2_safe_cap(*_N2_PA_COEFFS_2025[:3])


def pseudoatom_mass_n2_2025(T, veli, mg_da=MG_DA):
    """N2 pseudo-atom mass in Daltons by the superseded April 2025 fit."""
    return _pseudoatom_mass(T, veli, mg_da, *_N2_PA_COEFFS_2025,
                            T_cap=_N2_PA_TCAP_2025)


# He unified-PA fit coefficients, taken from external/GetIonSPA rather than
# re-derived (lab record, task 17). Untested by any task before 17: no He
# trajectory exists in data-sample, so this branch is validated only against
# its own zero-field and drift-limit controls (lab record, task 17), not
# against a published T_eff the way pseudoatom_mass_n2 is (lab record, task 09).
HE_DA = 4.002602   # He atomic mass, Da


_HE_PA_COEFFS = (-3e-17, 4e-14, 2599.9, -4e-06, -0.0055, 19.479)
_HE_PA_TCAP = _coeff2_safe_cap(*_HE_PA_COEFFS[:3])


def pseudoatom_mass_he(T, veli, mg_da=HE_DA):
    """He pseudo-atom mass in Daltons. Same functional form as the N2 fit,
    coefficients from external/GetIonSPA/release/ionspa/cell.py
    pseudoatom_mass() gas == 'he' branch."""
    return _pseudoatom_mass(T, veli, mg_da, *_HE_PA_COEFFS, T_cap=_HE_PA_TCAP)


# Gas registry: mass (Da), pseudo-atom mass fit, keyed the way ionspa's
# cell.py keys self.gas. Used by the coverage sweep (task 17) to drive
# pyrometer.mc.simulate with a bath gas other than the project's default N2.
# "n2" stays first: a lookup of the gas by its mass takes the first match.
# "n2-2025" is N2 with the superseded April 2025 fit.
GASES = {
    "n2": {"mg_da": MG_DA, "pseudoatom_mass": pseudoatom_mass_n2},
    "he": {"mg_da": HE_DA, "pseudoatom_mass": pseudoatom_mass_he},
    "n2-2025": {"mg_da": MG_DA, "pseudoatom_mass": pseudoatom_mass_n2_2025},
}


# ---------------------------------------------------------------------------
# Kinetic theory
# ---------------------------------------------------------------------------

def mean_rel_speed(v, T=T_GAS, mg=MG):
    """<|v - v_g|> over a Maxwell-Boltzmann gas, for an ion of lab speed v.

    alpha * [ (x + 1/2x) erf(x) + exp(-x^2)/sqrt(pi) ],  x = v/alpha,
    alpha = sqrt(2 kB T/m_g).  This is the hard-sphere collision rate divided
    by (n sigma) -- the weight SIMION's HS1 model puts on each ion velocity
    when it decides whether a collision happens.
    """
    alpha = np.sqrt(2.0 * KB * T / mg)
    x = np.maximum(np.asarray(v, dtype=float) / alpha, 1e-9)
    return alpha * ((x + 0.5 / x) * erf(x) + np.exp(-x * x) / np.sqrt(np.pi))


# Two distinct quantities share the name "Wannier" in this project, and
# conflating them is easy: for an rf- or wave-confined ion the net drift is
# ~zero while <v^2> is large, so they differ by >75 K on the data-sample files
# (drift form -> 298.0 K; generalized form -> 373.8/421.2/395.7 K). Keep the
# names explicit.

def wannier_T_drift(v_drift, T_gas=T_GAS, mg=MG):
    """The literature closed form: T_gas + m_g v_d^2/(3 k_B).

    Allen eq 3 == Prell eq 52, with v_d the *net drift* speed. This is the
    quantity archived as `T_wannier` in task 03's results.json, and it sits at
    T_gas for confined (non-drifting) ions -- which is exactly why task 06
    concluded the substantive content is mapping oscillatory micromotion onto
    v_drift rather than the closed form itself.
    """
    return T_gas + mg * v_drift ** 2 / (3.0 * KB)


def wannier_T_from_v2(v2_mean, T_gas=T_GAS, mg=MG):
    """Generalized form: T_gas + m_g <v_ion^2>/(3 k_B).

    Replaces v_d^2 by the full mean square lab velocity, so it counts coherent
    micromotion as well as net drift. This is the analytic steady-state mean of
    the exogenous-drive internal-energy model (task 06: the mean-field limit of
    task 03, not an independent estimator) and equals the `T_pred_raw` archived
    by task 03 -- i.e. it is a *raw* value still carrying the recoil bias.
    Feed it through recoil_correct() before comparing with a temperature.
    """
    return T_gas + mg * v2_mean / (3.0 * KB)


def drift_speed(v_ion):
    """|<v_ion>| -- the net drift speed of an event pool, in m/s."""
    return float(np.linalg.norm(np.mean(np.asarray(v_ion), axis=0)))


def mean_square_speed(v_ion):
    """<|v_ion|^2> of an event pool, in m^2/s^2."""
    v = np.asarray(v_ion)
    return float(np.mean(np.einsum("ij,ij->i", v, v)))


# ---------------------------------------------------------------------------
# Pairing convention + recoil correction: a locked bundle.
#
# Task 03 found that driving a per-collision energy-transfer model with an
# *exogenous* ion velocity stream removes the recoil back-reaction, inflating
# the steady state by a factor (1 + m_g/m_i); the fix is the multiplicative
# correction below. Task 04 then found that this correction is convention-
# locked: correcting the *gas partner* draw to the physically right flux-
# weighted conditional while keeping exogenous ion velocities raises <s^2> by
# 4/3 at equilibrium and breaks the zero-field control outright (298 K truth
# -> 408.6 K). Rate and partner conventions are therefore not independently
# adjustable, and the two must travel together.
#
# Full derivation and numbers: the lab note exogenous-velocity-recoil-bias.
# ---------------------------------------------------------------------------

class Convention:
    """A gas-partner pairing convention bundled with its recoil correction.

    `internal_energy_ok` records whether this bundle may be used to drive an
    internal-energy estimator at all; `correct()` refuses if it may not, so
    the incompatibility cannot be reintroduced by picking pieces separately.
    """

    def __init__(self, name, pairing, recoil, internal_energy_ok, note=""):
        self.name = name
        self.pairing = pairing              # "plain_mb" | "flux"
        self.recoil = recoil               # "mass_ratio" | None
        self.internal_energy_ok = internal_energy_ok
        self.note = note

    def correct(self, T_raw, m_da):
        """Apply this convention's recoil correction to a raw steady state."""
        if not self.internal_energy_ok:
            raise ValueError(
                "convention {!r} must not drive an internal-energy estimator: "
                "{} See the lab note exogenous-velocity-recoil-bias.".format(
                    self.name, self.note))
        if self.recoil is None:
            return T_raw
        return recoil_correct(T_raw, m_da)

    def __repr__(self):
        return "<Convention {}>".format(self.name)


def recoil_correct(T_raw, m_da, mg_da=MG_DA):
    """T_corr = T_raw / (1 + m_g/m_i) -- exact for the plain-MB pairing.

    Multiplicative and ion/gas-mass-only, so it commutes with everything else:
    apply it as the last step of any temperature report built on exogenous
    collision driving. Returns exactly T_gas at zero field and exactly the
    Wannier form in the drift limit.

    `mg_da` defaults to the project's N2 bath gas; pass the bath gas's own
    mass (e.g. `physics.HE_DA`) for a non-N2 condition (task 17).
    """
    return T_raw / (1.0 + mg_da / m_da)


# The convention task 03 inherited from IonSPA and validated. IonSPA decides
# *whether* a collision happens from the flux-weighted mean relative speed
# (spa_heat.py steptime), but draws the partner from a plain isotropic
# Maxwell-Boltzmann (cell.py _veldist) -- rate and partner already differ
# there, and this bundle reproduces that choice (IonSPA erratum IE-08, lab
# record).
IONSPA_PLAIN_MB = Convention(
    "ionspa-plain-mb", pairing="plain_mb", recoil="mass_ratio",
    internal_energy_ok=True,
    note="IonSPA's own convention; validated against the zero-field control "
         "(298 K truth -> 298.9 K).")

# The physically correct collision-event pairing, valid for *distribution*
# work (task 04's f_coll) but not as an internal-energy driver while the ion
# velocity stream stays exogenous.
FLUX_PAIRED = Convention(
    "flux-paired", pairing="flux", recoil=None, internal_energy_ok=False,
    note="Flux-weighted pairing raises <s^2> by 4/3 at equilibrium; with an "
         "exogenous (non-recoiling) ion stream nothing pays that energy back, "
         "so the zero-field control fails (298 K -> 408.6 K). A flux-paired "
         "internal-energy estimator needs a self-consistent recoiling ion, "
         "not a recalibrated multiplier.")

CONVENTIONS = {c.name: c for c in (IONSPA_PLAIN_MB, FLUX_PAIRED)}


# ---------------------------------------------------------------------------
# Which temperature this project reports (task 13).
#
# The recorded SIMION pool is collision-rate weighted **on the ion side only**:
# an event row is written when a collision happens, so fast ion velocities are
# over-represented, while the gas partner is drawn plain-Maxwell-Boltzmann and
# is not the real partner at all. The resulting `f_pipe` is therefore a hybrid
# that corresponds to no physical ensemble, and every statistic taken on it
# carries a driving-dependent bias -- +26 K on `T_pipe_E` and +21 K on the
# Monte Carlo `T_u` at CLOCK-level driving, larger than any shape effect this
# project measures.
#
# Task 13's decision: that bias is a **bias**, not a reporting convention. It
# is removed by `time_weighted_pool()` / `time_weights()`, whose analytic size is
# `pipe_bias_dT()`. Full rationale, sizes and the ripple list:
# the lab note weighting-convention.
# ---------------------------------------------------------------------------

REPORTED = {
    "primary": "T_u",
    "primary_note": "steady-state internal temperature from the exogenous "
                    "MC driven from the time-weighted pool: "
                    "pyrometer.mc.simulate on physics.time_weighted_pool(), "
                    "then recoil_correct -- the project's thesis quantity.",
    "comparability": "T_cm",
    "comparability_note": "mu <s^2>_amb/(3 k_B): the center-of-mass "
                          "temperature, i.e. the time average of the "
                          "relative kinetic energy as a "
                          "temperature Allen eq 3 / Wannier / two-temperature "
                          "theory mean. Always print alongside the primary.",
    "continuity": "T_rs",
    "continuity_note": "the relative-speed method, i.e. the published "
                       "CLOCK/Allen convention, fitted on the *recorded* pool "
                       "as published (the one reported quantity that is; "
                       "lab record, task 104). Print it "
                       "with its measured pipe bias T_rs - T_cm beside "
                       "it, never as the answer.",
    "shape_diagnostic": "dT_coll",
    "shape_diagnostic_note": "T_coll_E - T_cm: the time-average-vs-collision-"
                             "ensemble difference, which is pure shape and is "
                             "exactly zero on any Maxwellian (task 04).",
    "never": "T_pipe_E",
    "never_note": "as-recorded second moment. Not an estimator of any ensemble "
                  "temperature; it is T_cm + pipe_bias_dT().",
    # Which corrections a reported number carries -- see CORRECTION_TIERS.
    "tier_floor": 1,
    "tier_default": 2,
    "tier_best": 3,
    "tier_note": "every reported quantity states its correction tier. Tier 1 "
                 "(time-weighted) is the mandatory floor, bar the "
                 "relative-speed temperature T_rs (tier 0 by construction, "
                 "bias stated); tier 2 is the standing "
                 "default for T_u; tier 3 applies wherever the condition's "
                 "correction is measured. See CORRECTION_TIERS "
                 "and pyrometer.mc.tiered_report.",
    "tier_rule": "one tier per table or fit -- all points or none; a set "
                 "falls back to the highest tier every member can reach.",
    "time_resolved": "window_report",
    "time_resolved_note": "windowed T_u(t)/u(t): pyrometer.timeseries."
                          "window_report -- per-window time weighting + "
                          "reduced exogenous MC, tier-stamped, capped at "
                          "tier 2 (the per-condition tier-3 corrections are "
                          "steady-state measurements, not validated on "
                          "transient windows).",
}


# ---------------------------------------------------------------------------
# The correction-tier ladder: which errors a reported number has had removed.
#
# The project already applied this ladder implicitly -- the recorded pool is
# never reported, the pipe weighting is always removed, `recoil_correct` is
# always applied to the exogenous MC steady state, and (lab record, task 50)
# a per-condition self-consistent correction is defensible where it is
# measured. Declaring it makes two things structural rather than advisory:
# a report states its tier, and a table or fit uses **one** tier throughout.
#
# The one-tier rule is a measurement, not tidiness. Propagating corrections
# through a six-point Eyring fit consistently moves the barrier enthalpy by
# +0.12 kJ/mol (the shift lands in the entropy instead, +3.4 J/mol/K, about
# 1 sigma); a uniform pooled correction by -0.38; but *mixing* the two --
# per-condition values at five points and the pooled band at the sixth --
# moves it by -2.9 kJ/mol, because a slope reads the differential between
# points (lab record, task 50). That fit's column has since been replaced;
# re-run on the column of record the mixed scheme still moves the enthalpy
# most, by -0.64 kJ/mol against the consistent scheme's +0.44, but that is
# 0.36 of the new fit's statistical error rather than comparable to it, so
# the rule rests on the structure, not on the size (lab record, task 97).
# ---------------------------------------------------------------------------

class CorrectionTier:
    """One rung of the declared error-reduction ladder.

    `transform` names what is applied, `removes` what that takes out,
    `leaves` what it explicitly does *not* -- the list a reader needs in order
    to know what a number at this tier still carries -- and `validity` the
    conditions under which the rung may be used at all.
    """

    def __init__(self, level, name, transform, removes, leaves, validity,
                 prohibited=False, note=""):
        self.level = int(level)
        self.name = name
        self.transform = transform
        self.removes = tuple(removes)
        self.leaves = tuple(leaves)
        self.validity = validity
        self.prohibited = bool(prohibited)
        self.note = note

    def __repr__(self):
        return "<CorrectionTier {} {}{}>".format(
            self.level, self.name, " PROHIBITED" if self.prohibited else "")


CORRECTION_TIERS = (
    CorrectionTier(
        0, "as-recorded",
        transform="none: the statistic is taken on the recorded pool as the "
                  "trajectory file writes it",
        removes=(),
        leaves=("the one-sided collision-rate weighting of the ion velocity, "
                "which is shape-correlated and, as the relative-speed temperature's "
                "bias T_rs - T_cm, reaches +337 K at the hardest real "
                "condition measured, in the hold region (+319 K in the stock "
                "potential arrays; pre-collision records, high=4000 grid; lab "
                "record, tasks 141 and 175)",),
        validity="never, for any reported temperature, with one scoped "
                 "exception: the relative-speed temperature T_rs, which is a "
                 "recorded-pool fit by construction (so it can be set "
                 "beside published values) and is printed with this bias "
                 "stated beside it (REPORTED['continuity_note']).",
        prohibited=True,
        note="This is what `never`/`T_pipe_E` above names. Kept in the ladder "
             "so the prohibition is a rung with a reason rather than a bare "
             "rule. The relative-speed temperature never passes through "
             "mc.tiered_report, so the refusal there is unaffected by its "
             "exception."),
    CorrectionTier(
        1, "ambient",
        transform="time_weights() / time_weighted_pool(): invert the HS1 "
                  "recording rule",
        removes=("the recording-rule weighting, exactly and without any "
                 "assumption about the ion's velocity distribution",),
        leaves=("everything downstream of the pool -- estimator bias, "
                "modelling residuals",),
        validity="always; the mandatory floor for every reported quantity "
                 "bar the relative-speed temperature (see tier 0). "
                 "Costs variance only mildly (1/nu up-weights the densely "
                 "sampled slow ions).",
        note="T_cm and every pool-level quantity live at this tier."),
    CorrectionTier(
        2, "recoil-corrected exogenous",
        transform="mc.simulate on the tier-1 pool, then recoil_correct()",
        removes=("the missing recoil back-reaction of the exogenous velocity "
                 "stream, exactly at both anchors: T_gas at zero field and "
                 "the Wannier form in the drift limit",),
        leaves=("the exogenous-driving residual against a self-consistent, "
                "recoiling ion -- a few per cent of the excess temperature, "
                "quoted as a systematic rather than removed",
                "the velocity-dependent pseudo-atom mass, and with it the "
                "speed at which its fit is read. The fit is the published "
                "one (Green and Prell 2026, pseudo-monatomic N2, AMBER99), "
                "read as its authors' code reads it, at the ion's speed in "
                "the frame of the gas. There T_u sits 0.8 to 1.0 % of the "
                "excess temperature below "
                "its value at a constant mass (three pools of record); read "
                "at the secular speed it would be that much higher. Read at "
                "the collision speed it is 1.3 to 1.6 % lower, but a model "
                "that reads the fit there does not hold the bath at zero "
                "field (see tier 3), so that reading is not an alternative "
                "of the same standing. The fit rests on no simulation "
                "between zero and 751 m/s, where these ions move (lab "
                "record, task 240). The self-consistent model reads the "
                "same fit at the same argument and is lowered more: 2.2 to "
                "3.1 % of the excess temperature, where the estimator on the model's "
                "own pools is lowered by 0.4 to 1.1 %, both against a "
                "constant mass. The fit enters the model's balance twice: "
                "in the energy exchanged per collision, as here, and in the "
                "rate at which collisions are accepted (0.2 to 1.1 % and "
                "1.8 to 2.0 % of the excess temperature). The band therefore contains "
                "the term: 57 to 71 % of the residual is the speed "
                "dependence of the mass, at the constant mass matched to "
                "each condition (2+ bradykinin and 6+ ubiquitin, the test "
                "ions, seven conditions; lab record, tasks 197, 237 and "
                "238)",),
        validity="the plain-MB gas-partner convention only (see Convention "
                 "above); the residual band was measured on coherent and "
                 "Boltzmann-type driving and does not transfer to mixture or "
                 "DC-drift conditions unchanged.",
        note="The standing default for T_u, and the fallback wherever "
             "tier 3 is unavailable. `pyrometer.sc.BAND` carries the "
             "systematic this tier leaves in place."),
    CorrectionTier(
        3, "per-condition self-consistent",
        transform="T_u_f = T_gas + (T_u - T_gas)/(1 + f): the excess "
                  "temperature of tier 2 divided through by the condition's "
                  "own measured residual f",
        removes=("the exogenous-driving residual itself, at this condition "
                 "rather than pooled -- worth -1.1 to -29.4 K on the 78 "
                 "conditions measured",),
        leaves=("the self-consistent model class's own scope: the "
                "pseudo-atom transfer function stays common-mode, and the "
                "reference truth is that model's steady state, not nature's",
                "the model-class term of f: |tone - ou| <= 0.003 on the 6+ "
                "ubiquitin test ion in the hold region; the tone high by "
                "0.005 to 0.017 on the 1+ arm class; not measured on the 2+ "
                "bradykinin axis, where no surrogate is accepted (0.005 to "
                "0.017, the nearest class's size; lab record, tasks 56 and "
                "230)",
                "the speed dependence of the pseudo-atom mass fit, which f "
                "contains: with the mass held constant in both models f "
                "falls from 0.026-0.036 to 0.008-0.017, so 57 to 71 % of f "
                "is this term at the constant mass matched to each "
                "condition, and a tier-3 temperature would be 2.2 to 3.1 % "
                "of the excess temperature higher at a constant mass or with the fit "
                "read at the secular speed. f contains the term "
                "because the fit enters the self-consistent balance in the "
                "rate at which collisions are accepted as well as in the "
                "energy exchanged per collision. With the fit read at the "
                "collision speed in both models a tier-3 temperature is 6.8 "
                "to 9.4 K lower (1.6 to 10.9 % of the excess temperature, four "
                "conditions), and that model reads 7.7 K below "
                "the bath at zero field: it fails the zero-field control "
                "and is not an alternative reading of the fit (2+ "
                "bradykinin and 6+ ubiquitin, the test ions, seven "
                "conditions; lab record, tasks 197, 237 and 238)",),
        validity="a measurement for this exact condition by the store's "
                 "protocol: an entry of pyrometer.sc.CORRECTIONS, or a "
                 "sidecar loaded with pyrometer.sc.load_correction. A "
                 "warning, never a refusal, on shape class mixture or Q_het "
                 "at the longest dwell window above "
                 "pyrometer.sc.Q_HET_WARN_MAX: the tier-2 residual can change "
                 "sign on a pooled or gated window, where a per-condition f "
                 "is not defined (lab record, task 230). Validated in N2 at "
                 "298 K only (pyrometer.sc.TIER3_DOMAIN): a correction "
                 "measured or applied in another bath keeps tier 3 and "
                 "carries a domain warning (lab record, task 225).",
        note="Preferred over the tier-2 band wherever available, and required "
             "where the measured residuals lie above the pooled band's "
             "ceiling: on 2+ bradykinin, from a T_u of about 580 to 610 K "
             "(lab record, task 241)."),
)

TIERS_BY_LEVEL = {t.level: t for t in CORRECTION_TIERS}
TIERS_BY_NAME = {t.name: t for t in CORRECTION_TIERS}
MAX_TIER = max(TIERS_BY_LEVEL)


def tier(level_or_name):
    """The `CorrectionTier` for a level (0-3) or its name."""
    if isinstance(level_or_name, CorrectionTier):
        return level_or_name
    if isinstance(level_or_name, str):
        try:
            return TIERS_BY_NAME[level_or_name]
        except KeyError:
            raise ValueError("unknown correction tier {!r}; names are {}"
                             .format(level_or_name,
                                     sorted(TIERS_BY_NAME))) from None
    try:
        return TIERS_BY_LEVEL[int(level_or_name)]
    except (KeyError, TypeError, ValueError):
        raise ValueError("unknown correction tier {!r}; levels are {}"
                         .format(level_or_name,
                                 sorted(TIERS_BY_LEVEL))) from None


def record_rate(v_ion, T_gas=T_GAS, mg=MG, lam=0.0):
    """The rate at which a SIMION HS1 run writes an event row, per event.

    Proportional to `nu_HS(|v_i|) = mean_rel_speed(|v_i|)`: the trajectory
    export records a line when a collision happens, and HS1's collision
    probability at a given ion velocity is set by the mean relative speed
    against the bath gas. Task 04 confirmed the premise empirically on all
    three sample files (local event rate vs local `nu_HS`, log-log slope
    0.89-0.93, against 1 for rate-weighted and 0 for fixed-time-step
    recording).

    `lam` is the Langevin fraction of the rate, for the *counterfactual* case
    where the physical cross section differs from the simulation's constant
    one: `sigma(s) = sigma_HS + k_L/s` makes the rate `sigma_HS nu + k_L`, so a
    fraction `lam` of it is speed-independent. **Leave it at 0 to undo
    SIMION's own recording rule** -- the trajectories were generated with HS1,
    so the hard-sphere weight is the exact one, and unlike task 04's `dT_coll`
    this correction is therefore *not* cross-section-model dependent.
    """
    nu = mean_rel_speed(np.linalg.norm(np.asarray(v_ion), axis=1), T_gas, mg)
    if lam == 0.0:
        return nu
    return (1.0 - lam) * nu + lam * float(np.mean(nu))


def time_weights(v_ion, T_gas=T_GAS, mg=MG, lam=0.0):
    """Importance weights taking the recorded pool back to the time-weighted ion.

    `w ~ 1/record_rate(v_i)`, normalised to mean 1. Exact for **any** ion
    velocity distribution, Boltzmann or not: the recording rule depends only on
    `|v_i|`, so inverting it makes no assumption about shape. What the operator
    does assume is that every collision record is one HS1 collision and that
    nothing else gates the export (task 20's open item).

    Note this is `1/nu(|v_i|)`, a function of the *recorded ion velocity* --
    not `1/k(s)`. Weighting by the relative speed would be wrong here: the gas
    partner in `f_pipe` is an independent fresh draw, not the collision
    partner, so `s` carries no recording weight to undo. It also means the
    variance cost is mild rather than severe -- `nu` is increasing in `|v_i|`,
    so `1/nu` up-weights the *slow*, most densely sampled ions.
    """
    w = 1.0 / record_rate(v_ion, T_gas, mg, lam)
    return w / w.mean()


def effective_sample_size(w):
    """Kish ESS of an importance-weight array: (sum w)^2 / sum w^2."""
    w = np.asarray(w, dtype=float)
    return float(w.sum() ** 2 / np.dot(w, w))


def time_weighted_pool(v_ion, rng, n=None, T_gas=T_GAS, mg=MG, lam=0.0):
    """Resample the recorded pool into a time-weighted one.

    Weighted resampling with replacement under `time_weights`, so the result
    is a plain event pool that any estimator written for `f_pipe` consumes
    unchanged -- in particular `pyrometer.mc.simulate`, which resamples its driving
    velocities uniformly. `n` defaults to the input size.

    Returns `(v_amb, diag)`; `diag` carries the Kish ESS, the weight range and
    the resampled-vs-input `<v^2>` ratio, which should match
    `1/pipe_bias_factor(...)` to sampling accuracy.
    """
    v_ion = np.asarray(v_ion)
    w = time_weights(v_ion, T_gas, mg, lam)
    n_out = v_ion.shape[0] if n is None else int(n)
    idx = rng.choice(v_ion.shape[0], size=n_out, replace=True, p=w / w.sum())
    v_amb = v_ion[idx]
    ess = effective_sample_size(w)
    diag = {"n_in": int(v_ion.shape[0]), "n_out": n_out,
            "ess": ess, "ess_frac": ess / v_ion.shape[0],
            "w_min": float(w.min()), "w_max": float(w.max()),
            "v2_ratio": mean_square_speed(v_amb) / mean_square_speed(v_ion)}
    return v_amb, diag


# ---------------------------------------------------------------------------
# Which stream a time-weighted quantity reads (lab record, task 134, decided
# 2026-10-28; task 138 moved the consumers).
#
# A flight may carry two files: the collision stream (one row per HS1
# collision, the pre-collision velocity) and a `row_is: timestep` companion
# (the velocity sampled every `dt` of flight time, each row weighted by its
# `ticks`). The time-weighted -- time-averaged -- distribution of the ion is reached
# from either: the time stream is already a time average, its plain
# `ticks`-weighted mean; the collision stream becomes one under
# `time_weights`, which inverts the recording rule exactly. Paired over 54
# flights the two agree in `T_cm` to 0.03 % of its value, and everything
# driven from the pool follows (`T_u` 1.08 : 1). So the choice is not about
# accuracy: it is about what a reader must be told. Files of record without a
# companion keep the de-weighting path; a file with one reads the time
# stream. **Every number states which path it took** (`time_weighted_path`), and
# `TIME_WEIGHTED_PATHS` is the sentence that travels with it.
#
# What stays on the collision stream whatever the file carries: the
# collision ensemble (`T_coll_E`, `dT_coll`'s collision leg), the event rate
# (a row count), the shape statistics (`pyrometer.metric`, whose Maxwellian
# null *is* the recorded pool), the relative-speed temperature `T_rs`, and
# `recoil_correct`.
# ---------------------------------------------------------------------------

TIME_WEIGHTED_PATH_TIME = "time stream"
TIME_WEIGHTED_PATH_DEWEIGHTED = "de-weighted collision stream"

#: What a reader of a number must be told, per path.
TIME_WEIGHTED_PATHS = {
    TIME_WEIGHTED_PATH_TIME: (
        "the time average is a plain mean over the flight's time stream, the "
        "velocity sampled every dt of flight time (each row weighted by the "
        "ticks it stands for); the sample is the velocity the step flew with, "
        "which makes it the time average (a tick lands in a step with "
        "probability proportional to the step's length), and no reweighting "
        "is applied"),
    TIME_WEIGHTED_PATH_DEWEIGHTED: (
        "the time average is the collision stream de-weighted by 1/nu(|v|), "
        "the inverse of the hard-sphere recording rate (`time_weights`), "
        "exact for any velocity distribution given one row per collision "
        "carrying the pre-collision velocity; the weight carries the flown "
        "gas (T_gas, m_g) and costs a few per cent of effective sample size"),
}


def time_weighted_source(v_ion, timestep=None, T_gas=T_GAS, mg=MG):
    """The pool a time-weighted quantity is a weighted mean over. -> (v, w, path).

    `v_ion` is the collision stream's velocities (m/s, (N, 3)); `timestep`
    is the flight's time stream as `pyrometer.data.Flight.timestep` carries
    it, `(v (M, 3) m/s, tof us, ticks)`, or None for a file without a
    companion. With a time stream the pool is its rows and the weights its
    `ticks` (`path` = `TIME_WEIGHTED_PATH_TIME`); without one the pool is the
    collision records under `time_weights` (`TIME_WEIGHTED_PATH_DEWEIGHTED`). Any
    time average is then `np.average(q, weights=w)` on either path, and a
    row sampler for the exogenous MC takes `w` as `pyrometer.mc.simulate`'s
    `weights`. The two paths are the same number to 0.03 % of `T_cm`
    (lab record, task 134); a consumer reports `path` so a reader knows
    which sentence of `TIME_WEIGHTED_PATHS` applies.
    """
    if timestep is None:
        v = np.asarray(v_ion)
        return v, time_weights(v, T_gas, mg), TIME_WEIGHTED_PATH_DEWEIGHTED
    v_t, _, ticks = timestep
    v_t = np.asarray(v_t)
    ticks = np.asarray(ticks, dtype=float)
    if v_t.ndim != 2 or v_t.shape[1] != 3 or ticks.shape != (v_t.shape[0],):
        raise ValueError("timestep must be (v (M, 3), tof (M,), ticks (M,))")
    if v_t.shape[0] == 0:
        raise ValueError("the time stream holds no rows in this window")
    if not np.all(ticks >= 1.0):
        raise ValueError("every time row stands for at least one tick")
    return v_t, ticks, TIME_WEIGHTED_PATH_TIME


# ---------------------------------------------------------------------------
# ...and its closed form, so the size of the bias is knowable without a pool.
#
# For a Maxwellian ion at translational temperature T_tr, with per-component
# variances a^2 = k_B T_tr/m_i (ion) and b^2 = k_B T_gas/m_g (gas):
#
#     <v^2>_pipe / <v^2>_amb  =  B  =  1 + (1 - lam) a^2/(3 (a^2 + b^2))
#
# exactly (derivation: condition v_i on d = v_i - v_g, then use
# E[|d|^3]/E[|d|] = 4 sigma_rel^2 for a 3D Gaussian). Two consequences worth
# keeping in one place:
#
# * <s^2>_pipe/<s^2>_amb = 1 + (1 - lam) x^2/3 with x = a^2/(a^2 + b^2), which
#   tends to 4/3 in the hot-ion limit -- **the same 4/3 task 04 Finding 4 found
#   for flux-weighting the gas partner**. The two are one error entering
#   through the two halves of the pairing: when the gas is cold compared with
#   the ion, weighting by |v_i| *is* weighting by s.
# * the exogenous steady state is linear in the driving second moment, so the
#   fractional bias of a reported temperature *excess* is exactly this ratio.
# ---------------------------------------------------------------------------

@deprecated.old_keywords("physics.T_translational_from_cm")
def T_translational_from_cm(T_cm, m_da, T_gas=T_GAS):
    """Invert T_cm = (m_g T_tr + m_i T_gas)/(m_i + m_g) for T_tr.

    The ion translational temperature a measured center-of-mass temperature
    implies -- far above it (T_cm = 485 K needs T_tr = 7568 K for
    bradykinin), which is why the bias is invisible at Allen's low-E/P
    validation conditions and large at CLOCK-level driving.
    """
    return ((m_da + MG_DA) * T_cm - m_da * T_gas) / MG_DA


def _ab2(T_tr, m_da, T_gas):
    return KB * T_tr / (m_da * DA), KB * T_gas / MG


def pipe_bias_factor(T_tr, m_da, lam=0.0, T_gas=T_GAS):
    """B = <v_i^2>_pipe/<v_i^2>_amb for a Maxwellian ion at T_tr. Exact."""
    a2, b2 = _ab2(T_tr, m_da, T_gas)
    return 1.0 + (1.0 - lam) * a2 / (3.0 * (a2 + b2))


def pipe_bias_s2_ratio(T_tr, m_da, lam=0.0, T_gas=T_GAS):
    """<s^2>_pipe/<s^2>_amb = 1 + (1 - lam) x^2/3. Tends to 4/3 hot."""
    a2, b2 = _ab2(T_tr, m_da, T_gas)
    x = a2 / (a2 + b2)
    return 1.0 + (1.0 - lam) * x * x / 3.0


def pipe_bias_dT(T_tr, m_da, lam=0.0, T_gas=T_GAS):
    """T_pipe_E - T_cm in Kelvin, closed form, for a Maxwellian ion.

        = (mu/m_i) T_tr (1 - lam) x/3,   x = a^2/(a^2 + b^2)
        = (mu/m_i)^2 T_tr^2/(3 T_cm)    at lam = 0.

    Supersedes the measured bias table in task 04 Finding 2, which was a
    least-squares difference and so had the fitter's 0.35-0.53 K stochastic
    floor mixed in: its small entries (BK at 298-600 K, UBQ everywhere) are
    that floor, not this systematic.
    """
    a2, b2 = _ab2(T_tr, m_da, T_gas)
    return (MG_DA / (m_da + MG_DA)) * T_tr * (1.0 - lam) * (a2 / (a2 + b2)) / 3.0


@deprecated.old_keywords("physics.pipe_bias_dT_from_cm")
def pipe_bias_dT_from_cm(T_cm, m_da, lam=0.0, T_gas=T_GAS):
    """`pipe_bias_dT` entered from the measurable center-of-mass temperature."""
    return pipe_bias_dT(T_translational_from_cm(T_cm, m_da, T_gas), m_da,
                        lam, T_gas)


# ---------------------------------------------------------------------------
# Temperature-free shape metrics (task 08's metric ii and task 04's R).
#
# Sign convention, shared by both: below the MB reference => tail-deficient,
# coherent-type (the CLOCK Fig. 5C mechanism); above => tail-heavy,
# mixture-type / temporal heterogeneity.
# ---------------------------------------------------------------------------

def _wmoment(s, n, w=None):
    if w is None:
        return float(np.mean(s ** n))
    return float(np.average(s ** n, weights=w))


def shape_K(s, w=None):
    """<s^4>/<s^2>^2. Exactly 5/3 for any Maxwell-Boltzmann speed sample."""
    return _wmoment(s, 4, w) / _wmoment(s, 2, w) ** 2


def shape_R(s, w=None):
    """(3/4) <s^3>/(<s><s^2>). Exactly 1 for any Maxwell-Boltzmann sample."""
    return 0.75 * _wmoment(s, 3, w) / (_wmoment(s, 1, w) * _wmoment(s, 2, w))


def T_mean_energy(s, w=None, mu=None, dof=3.0):
    """mu <s^2>_w / (dof k_B) -- the mean-relative-energy temperature.

    dof = 3 for an unweighted (time-weighted or pipeline) sample. For a
    collision-weighted sample use dof = 3 + x with x the hard-sphere fraction
    of the rate (task 04); that self-consistent solve lives in the task 04
    exploration because it needs a cross-section model.
    """
    return mu * _wmoment(s, 2, w) / (dof * KB)


# ---------------------------------------------------------------------------
# The relative-speed method: a least-squares Boltzmann fit of f(s).
#
# Transcribed from `src/iontemperature.py:relative_speed_distribution` in
# bushgroup/translational-temperature at commit 6b51d4c -- the grid
# (`np.arange(low, high, step)`, so `high` is excluded), the gas draw, the
# `density=True` histogram, the one-parameter `leastsq` and the residual
# convention are that class's `__init__` / `thermal_velocities` /
# `generate_density` / `boltzmann_speeds` / `residual` / `optimize`.
# Transcribed rather than imported (lab record, task 61) now that upstream is
# frozen: a frozen repo cannot silently fork, and importing it cost a large
# clone, a sys.path mutation, a module-scope matplotlib import in every script
# that touched the baseline, and a control a public clone could not run.
#
# Two deliberate departures from the published class, both measured before the
# dependency was cut (lab record, task 61):
#
# 1. **CODATA k_B** (pyrometer.KB = 1.380649e-23) in place of the class's
#    hardcoded 1.38066e-23. The model density depends on k and T only through
#    the product kT, so this is an exact rescaling: T reads high by
#    k_TT/k_B - 1 = +7.97e-6, i.e. +0.0024 to +0.0040 K over the conditions
#    measured -- two orders of magnitude below the run-to-run floor below.
#    Handed the *same* gas draw, the transcription reproduces the published
#    path's density array bit-identically and its fitted T to within 8.6e-8 K
#    of that pure-constant prediction.
# 2. **`rng.stream` / `rng.gas_draw`** in place of numpy's legacy global RNG.
#    End to end (each path making its own draw), the two agree on all three
#    conditions x both grids: largest mean shift +0.31 K over 12 repeats,
#    every interval overlapping, misfit means within 5e-4.
# ---------------------------------------------------------------------------

class _SpeedDistribution:
    """The fitted relative-speed distribution `relative_speed_fit` returns.

    Exposes exactly the four members lab code touches on the object the
    published class used to return -- `v_centers`, `density`, `residual(T)`
    and `boltzmann_speeds(T)` -- and nothing else. It is deliberately not the
    published class: that one also carried the trajectory importer, the
    plotting methods and the i.i.d.-row bootstrap this project does not use
    (`rng.block_bootstrap` explains why).
    """

    __slots__ = ("v_edges", "v_centers", "density", "mu", "T_gas")

    def __init__(self, v_edges, v_centers, density, mu, T_gas):
        self.v_edges = v_edges
        self.v_centers = v_centers
        self.density = density
        self.mu = mu
        self.T_gas = T_gas

    def boltzmann_speeds(self, T):
        """The model density on this grid, at temperature T."""
        # Deferred: `metric` imports from `physics`, so the dependency can
        # only run this way round. Shared rather than re-typed so `misfit`
        # here and `metric.fit_boltzmann`'s cannot drift apart.
        from .metric import boltzmann_speeds
        return boltzmann_speeds(T, self.mu, v=self.v_centers)

    def residual(self, T):
        return self.boltzmann_speeds(T) - self.density


def relative_speed_grid(high=2000.0, low=0.0, step=20.0):
    """(edges, centers) of the current method's speed grid.

    `np.arange` excludes the stop, so `high=2000` gives edges 0..1980 and 99
    bins -- there is no bin ending at `high`. Kept exact because `misfit` is
    only comparable between fits computed on the same grid.
    """
    edges = np.arange(low, high, step)
    return edges, 0.5 * (edges[:-1] + edges[1:])


def relative_speed_fit(v_ion, m_da, T_gas=T_GAS, high=2000.0, T0=None,
                       seed=MASTER_SEED, rng=None, v_gas=None):
    """(T_rs, misfit, dist) of the relative-speed method: a least-squares
    Boltzmann fit of the relative-speed distribution.

    misfit is ||residual|| / ||density||, the relative fit residual used as
    task 08's metric (i) numerator. `dist` carries `v_centers`, `density`,
    `residual(T)` and `boltzmann_speeds(T)`.

    **The baseline is stochastic**, and the cause is the gas draw itself: the
    method pairs each ion velocity with a freshly drawn Maxwell-Boltzmann gas
    partner, so the relative-speed histogram -- and the temperature fitted to
    it -- is a single realisation. Measured run-to-run sd 0.35 K (GRGDS2+) to
    0.53 K (UBQ 5Vguard), range up to 1.4 K, with misfit sd ~7e-4. The
    archived T_rs values are therefore each a single draw, and any estimator
    comparison at the ~1 K level must treat this as a noise floor (relevant to
    task 08 metric (i)).

    Controlling the draw, in increasing order of directness:

    * `seed` seeds the named stream, so the baseline is reproducible.
      `seed=None` draws from fresh entropy -- the historical unseeded
      behaviour, and the only way to sample the floor above.
    * `rng` takes a Generator, overriding `seed`.
    * `v_gas` takes the drawn gas velocities themselves, shape `v_ion.shape`.
      This is what makes **common random numbers** possible here: hand the
      same `rng.gas_draw(...)` array to `relative_speed_fit` and to the estimators
      it is differenced against, and the difference stops being swamped by
      independent sampling noise (`rng.py` requirement 2). The published class
      drew internally and could not be handed a pool, so the baseline was the
      one estimator excluded from that discipline.
    """
    mi = m_da * DA
    mu = mi * MG / (mi + MG)
    edges, centers = relative_speed_grid(high)
    if v_gas is None:
        if rng is None:
            rng = (_stream("lsq-gas", seed=seed) if seed is not None
                   else np.random.default_rng())
        v_gas = _gas_draw(v_ion.shape, T=T_gas, mg=MG, rng=rng)
    s = np.sqrt(np.sum(np.square(v_ion - v_gas), axis=1))
    density = np.histogram(s, bins=edges, density=True)[0]
    d = _SpeedDistribution(edges, centers, density, mu, T_gas)
    T_star = leastsq(d.residual, [T_gas if T0 is None else T0])[0][0]
    misfit = float(np.linalg.norm(d.residual(T_star))
                   / np.linalg.norm(d.density))
    return float(T_star), misfit, d


def fit_maxwell(density, v_cent, mu, T0=400.0, kernel=None):
    """One-parameter least squares of a (optionally rate-kerneled) MB family
    to a density on a fixed grid. Returns (T, relative misfit).

    kernel=None gives the plain s^2 exp(-mu s^2/2kT) family (the current
    method's family); pass kernel=k(s) for task 04's collision family.
    """
    dv = v_cent[1] - v_cent[0]

    def fam(T):
        f = v_cent ** 2 * np.exp(-mu * v_cent ** 2 / (2.0 * KB * T))
        if kernel is not None:
            f = f * kernel(v_cent)
        return f / (f.sum() * dv)

    T = abs(float(leastsq(lambda p: fam(abs(p[0])) - density, [T0])[0][0]))
    r = fam(T) - density
    return T, float(np.linalg.norm(r) / np.linalg.norm(density))


def __getattr__(name):
    """The renamed names' deprecated aliases (`pyrometer.deprecated`)."""
    return deprecated.module_attribute(__name__, name)

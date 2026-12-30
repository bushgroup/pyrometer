"""Self-consistent (endogenous-velocity, mutual-recoil) IonSPA Monte Carlo,
the per-condition correction store it feeds, and the workflow that grows it.

The exogenous estimator (`pyrometer.mc.simulate`) prescribes the ion velocity
stream and patches the missing recoil with a multiplicative correction
(`physics.recoil_correct`); this module makes the ion velocity a dynamical
variable, so that approximation can be *measured* instead of argued.

Promoted to shared core by its third consumer (lab record, tasks 15, 25 and
50), the criterion that promoted `pyrometer.mc` -- extracted verbatim, the
stepper's algorithm unchanged, so archived runs reproduce bit-for-bit.

Three layers, in dependency order:

* the **stepper** (`run` and the drives) -- the model class whose steady state
  is this project's reference truth;
* the **store** (`CORRECTIONS`) -- per-condition measurements of the exogenous
  estimator's residual against that truth, each with its diagnostics and a
  provenance stamp;
* the **workflow** (`diagnose_condition`, `measure_correction`) -- what turns a
  new condition into a store entry, so growing the store is routine.

Which tier of correction a reported temperature carries is declared in
`pyrometer.physics.CORRECTION_TIERS`; `pyrometer.mc.tiered_report` is the
reporting pathway that applies this store and stamps the tier.

The width the exogenous pathway reports is the *resampled* width, canonical by
construction; the width the ion has under its own chronological driving is a
separate store, `CHRONOLOGICAL_WIDTHS` (lab record, task 125; its `hold-` entries
tasks 176 and 190), measured with
SIMION's dynamics in the workbench's own field because the stepper below,
whose rate is thinned on the pseudoatom-gas pair, cannot hold a trapped ion.

Scheme
------
Event-driven with exact inhomogeneous-Poisson thinning: per ion, candidate
events arrive as a homogeneous Poisson process at a fixed cap rate `nu_max`;
a candidate at ion velocity `v(t)` becomes a collision with probability
`nu(t)/nu_max`. Between events the drive is applied analytically (sinusoid)
or exactly in distribution (Brownian velocity kick), so there is no
integrator error anywhere in the dynamics.

Because the candidate times are homogeneous-Poisson, the ion state *at
candidate times* is an unbiased time sample. Each run therefore yields three
pools from one trajectory ensemble:

* `amb`  -- ion velocities at candidate times: the time-weighted (time-averaged)
            distribution;
* `pipe` -- a parallel *observation* stream accepting candidates with
            probability ~ nu_HS(|v_i|): exactly the SIMION HS1 recording
            rule, regardless of which rate key the dynamics itself uses;
* `coll` -- ion velocities at the dynamics' own accepted collisions.

Collision model (pseudo-atom, IonSPA)
-------------------------------------
Per collision: gas partner `vg`, pseudo-atom thermal velocity `va` at the
ion's internal temperature, `r = va - (vg - v)` (the pa-gas relative
velocity), `D = 2 mg/(ma + mg)`, head-on `c = 1`.

IonSPA's own self-consistent update (spa_heat.py steptime, collision branch):

    du_ionspa = ma/2 (-2 D va.r + D^2 |r|^2)
    dv_ionspa = (ma/mi)(va - D r)

Re-deriving from the pseudo-atom picture: before the collision the pa is
internal motion, so the rest-of-ion moves at v - ma*va/(mi - ma) and the CoM
is v; after the collision the pa has va - D r relative to the old CoM, so the
new CoM is  v - (ma/mi) D r.  The coded `(ma/mi) va` term re-injects internal
momentum into the CoM (total momentum change ma*va != 0), and the coded du
books the pa energy against the *old* CoM, leaving a net energy leak
+ (ma^2/2mi) D^2 |r|^2 per collision.  The exactly momentum- and
energy-conserving bookkeeping is therefore

    dv_conserving = -(ma/mi) D r
    du_conserving = du_ionspa - (ma^2 / 2 mi) D^2 |r|^2

(with which du + d(KE_CoM) + d(KE_gas) = 0 identically, per collision).
Both variants are implemented; the zero-field control decides, and `HEADLINE`
records which one it decided on. The two faults are IonSPA errata IE-04
(momentum) and IE-05 (energy), lab record.

Either bookkeeping relaxes the ion's velocity through the pseudo-atom:
<dv> = -(2 mu(ma, mg)/mi) (v - vg) per collision, while the collision rate is
the whole ion's hard-sphere rate. That transfers 25-45 % more momentum per
collision than a hard-sphere ion of the same cross-section at ma = 44-68 Da
(IonSPA erratum IE-07, lab record); it sets this stepper's nu_drag.

Rate key and pairing
--------------------
* `rate="ion"`    -- hazard nu(|v_ion|) = C * mean_rel_speed(|v_ion|):
                     SIMION HS1's convention (and IonSPA steptime's).
  with `pairing="plain"` -- partner drawn plain-Maxwell-Boltzmann (IonSPA's
                     cell.py _veldist convention; IonSPA erratum IE-08,
                     lab record);
  with `pairing="flux"`  -- partner drawn from the flux-weighted conditional
                     f_MB(vg)|v_ion - vg| / nu(|v_ion|) by rejection.
* `rate="pa"`     -- joint thinning on the actual colliding pair: draw
                     (va, vg) first, accept with probability
                     C |v + va - vg| / nu_max.  This makes the pa-gas pair an
                     exact flux-sampled hard-sphere process, the only variant
                     with a chance of exact detailed balance.  `va_reduced`
                     additionally draws va with per-component variance
                     kB Ti (1/ma - 1/mi) instead of kB Ti/ma, so that the
                     pa's *lab* velocity is Maxwellian at (Ti, ma) when the
                     ion CoM is Maxwellian at (Ti, mi). IonSPA's kB Ti/ma is
                     IonSPA erratum IE-06, lab record.

The absolute rate scale
-----------------------
`nu_ref` is the hazard of a stationary ion. Steady states are rate-invariant,
so it only matters *relative to the drive frequency* -- which is why every
in-model ratio in the archived runs is self-consistent and no archived result
depends on its value. Its default, 1.4e5 s^-1, is nonetheless **not** the real
files' rate: they record ~140 collisions per *microsecond* (1.4e8 s^-1 on the
legacy trajectory, 2.0-2.7e8 s^-1 on the generated plateaus), so the default
sits three orders of magnitude below them. The earlier "~140 recorded
collisions per millisecond" rationale was a us/ms slip, corrected in the lab
record (task 50) along with the placement claim that inherited it: at the
files' own rate the instrument's oscillator sits near omega/nu_drag ~ 0.6-0.9,
not >> 1.

Consequence for callers: a run meant to *match* a real condition must set its
drive frequency against the model's own `nu_drag` at the achieved driving
(what `measure_correction` does), or pass a `nu_ref` measured from that
condition's event rate. Do not read the default as a physical rate.
`condition_clock()` computes that matched `nu_ref` (and the drive placement)
from a benchmark case's own event rate.

Bath gas
--------
`run()`, `zero_field_control()` and the drive-matching helpers
(`T_cm_from_v2`, `_v2_target`, `_base_amp`, `model_rates`, `qhet_tracks`)
take `mg` (kg) and, where a collision is modelled, `pseudoatom_mass_fn`, both
defaulting to the project's N2 branch, so every archived N2 run reproduces
bit-for-bit and only a caller passing the He pair (`physics.GASES["he"]`)
drives the second gas -- the same generalisation `pyrometer.mc.simulate`
carries (lab record, tasks 17 and 60). The correction store and the diagnostics
remain N2 by construction: every real condition this project holds was flown
in N2.

`measure_correction` takes the bath (`gas`, `T_gas`) and threads it through
the amplitude tune, the self-consistent runs and the exogenous estimator, so
the verdict it records is about the run it made. Its validated domain is
`TIER3_DOMAIN`, N2 at 298 K; a measurement outside it is made, printed with a
warning and stamped (`Correction.domain`), not refused (lab record, task 225).
"""

import os
import time

import numpy as np

from . import DA, KB, MG, T_GAS
from . import deprecated
from .deprecated import MeasurementDetail, Record, WidthEntry, renamed
from .physics import mean_rel_speed, pseudoatom_mass_n2

SIG_G = np.sqrt(KB * T_GAS / MG)          # gas per-component velocity sd
NU_REF_DEFAULT = 1.4e5                     # s^-1, hazard of a stationary ion

# The dynamics variant that passed the zero-field control on all three masses
# and the 485 K hot-bath control (lab record, task 15): joint flux thinning on
# the actual pa-gas pair, momentum/energy-conserving bookkeeping, and va drawn
# at the reduced variance kB Ti (1/ma - 1/mi). Every measurement in
# `CORRECTIONS` was made with it; pass `**HEADLINE` to reproduce them.
HEADLINE = {"rate": "pa", "bookkeeping": "conserving", "va_reduced": True}


# ---------------------------------------------------------------------------
# Drives.  Each returns the exact velocity increment over [t, t+dt) per ion.
# ---------------------------------------------------------------------------

class NoDrive:
    kind = "none"

    def dv(self, t, dt, rng, n):
        return None                        # nothing to add

    def init_offset(self, t, n, rng):
        return None


class CoherentDrive:
    """Uniform force F cos(w t + phi_i) on component 0, per-ion random phase.

    Free-particle response between collisions is exact:
    dv = (F/(mi w)) [sin(w(t+dt) + phi) - sin(w t + phi)].
    `amp0` = F/(mi w) is the zero-drag velocity amplitude.
    """
    kind = "coherent"

    def __init__(self, amp0, omega, rng, n):
        self.amp0 = float(amp0)
        self.omega = float(omega)
        self.phi = rng.uniform(0.0, 2.0 * np.pi, n)

    def dv(self, t, dt, rng, n):
        out = np.zeros((n, 3))
        out[:, 0] = self.amp0 * (np.sin(self.omega * (t + dt) + self.phi)
                                 - np.sin(self.omega * t + self.phi))
        return out

    def init_offset(self, t, n, rng):
        """The particular (steady) solution at time t, for transient-free
        initialisation in the underdamped regime."""
        out = np.zeros((n, 3))
        out[:, 0] = self.amp0 * np.sin(self.omega * t + self.phi)
        return out


class DriftDrive:
    """Uniform constant force on component 0: a DC drift field.

    Exact free-particle response between events: dv = (F/m_i) dt, so the
    drive is analytically integrable like the others.  The achieved drift
    velocity is an *output* of the force balance against collisional drag,
    not an input; `v_d_est` seeds only the rate cap (via `amp0`, which
    `run()` reads) and the transient-free initial offset.  This is the drive
    the DC / high-field arm uses (lab record, task 25).
    """
    kind = "drift"

    def __init__(self, accel, v_d_est=0.0):
        self.accel = float(accel)          # F/m_i, m/s^2
        self.amp0 = float(v_d_est)         # rate-cap + init estimate only

    def dv(self, t, dt, rng, n):
        out = np.zeros((n, 3))
        out[:, 0] = self.accel * dt
        return out

    def init_offset(self, t, n, rng):
        out = np.zeros((n, 3))
        out[:, 0] = self.amp0
        return out


class NoiseDrive:
    """Isotropic white-noise force: velocity diffusion q per component,
    (m/s)^2 per s.  `q` may be a scalar or a per-ion array (static
    heterogeneity -- the mixture axis)."""
    kind = "noise"

    def __init__(self, q):
        self.q = np.asarray(q, dtype=float)

    def dv(self, t, dt, rng, n):
        sd = np.sqrt(self.q * dt)          # (n,) or scalar*(n,)
        return rng.normal(size=(n, 3)) * np.broadcast_to(sd, (n,))[:, None]

    def init_offset(self, t, n, rng):
        return None


# ---------------------------------------------------------------------------
# The stepper
# ---------------------------------------------------------------------------

def _flux_partner(v, rng, sig_g=SIG_G, max_rounds=200):
    """Draw vg from f_MB(vg) |v - vg| / <|v - vg|> by rejection, per row of v.

    Envelope: |v - vg| <= |v| + |vg| and P(|vg| > 6.2 sig_g sqrt(3)) ~ 1e-9,
    so accepting with |v - vg| / (|v| + 11 sig_g) is exact to that tail.
    """
    n = v.shape[0]
    out = np.empty((n, 3))
    todo = np.arange(n)
    bound = np.sqrt(np.einsum("ij,ij->i", v, v)) + 11.0 * sig_g
    for _ in range(max_rounds):
        if todo.size == 0:
            return out
        vg = rng.normal(0.0, sig_g, (todo.size, 3))
        d = v[todo] - vg
        rel = np.sqrt(np.einsum("ij,ij->i", d, d))
        acc = rng.random(todo.size) < rel / bound[todo]
        out[todo[acc]] = vg[acc]
        todo = todo[~acc]
    raise RuntimeError("flux partner rejection did not converge")


def run(m_da, hc, drive, rng, n_ens=4000, n_coll_target=20000,
        rate="pa", pairing=None, bookkeeping="conserving", va_reduced=False,
        nu_ref=NU_REF_DEFAULT, T_tr0=T_GAS, T_int0=T_GAS, T_gas=T_GAS,
        v_cap_sigmas=6.0, burn_frac=0.25, snap_every=101, trace_every=250,
        pipe_frac=1.0, max_pool_rows=2_500_000, track_n=0, track_every=2,
        mg=MG, pseudoatom_mass_fn=pseudoatom_mass_n2, moments=False):
    """Evolve `n_ens` ions self-consistently to ~`n_coll_target` collisions each.

    Returns a dict with the three pools (post-burn-in), traces, steady-state
    summaries and diagnostics.  `T_tr0`/`T_int0` initialise the ensemble (set
    them near the expected steady state to shorten the burn-in; the burn-in
    fraction is discarded from pools and summaries regardless).  `T_gas`
    exists for the hot-bath control (equilibrium at any temperature is a
    detailed-balance test the zero-field control alone cannot provide).

    `snap_every`: every k-th candidate iteration is an observation snapshot
    (time-weighted sample of every ion + SIMION-rule pipe acceptance on the same
    rows).  Prime-ish default so snapshots do not phase-lock with anything.

    `track_n` (default off): additionally record per-ion time series -- each
    tracked ion's own clock, |v|^2 and u, every `track_every`-th candidate
    iteration post-burn-in -- for per-ion heterogeneity (Q_het) measurements
    that the pooled snapshots cannot support (lab record, task 25).  Returned
    under "track" as (n_samples, track_n) arrays; the final internal-energy
    ensemble is returned as "u_final".

    `mg` / `pseudoatom_mass_fn` select the bath gas (default N2); pass
    `physics.GASES["he"]`'s mass in kg and its fit for helium.

    A drive that declares `needs_v = True` receives the current velocities
    as a fifth argument, `drive.dv(t, dt, rng, n, v)`, so a position-carrying
    drive (an ion moving in a trap field; lab record, task 125) can
    integrate its own state between events. Every other drive is called
    exactly as before.

    `moments=True` (lab record, task 108) adds a `"moments"` entry: the raw
    steady-state accumulators, the per-block sums and the per-trace-point
    ensemble sums, which is what `merge_runs` merges shards on exactly. It
    changes nothing else.
    """
    mi = m_da * DA
    n = n_ens
    sig_g = np.sqrt(KB * T_gas / mg)
    v = rng.normal(0.0, np.sqrt(KB * T_tr0 / mi), (n, 3))
    off = drive.init_offset(0.0, n, rng)
    if off is not None:
        v += off
    u = np.full(n, float(hc.UfromT(T_int0)))

    # rate normalisation: hazard(v) = C * <|v - vg|>;  C fixes a stationary
    # ion's hazard at nu_ref.
    mrs0 = float(mean_rel_speed(1e-9, T_gas, mg))
    C = nu_ref / mrs0

    # fixed cap rate for the whole run (fixed => candidate times are
    # homogeneous Poisson => snapshots are unbiased time samples).  The cap
    # must dominate the hazard along the whole trajectory; violations are
    # counted in clip_count and reported (a handful in 1e8 proposals is the
    # design point -- see the tail bounds below).
    amp = getattr(drive, "amp0", 0.0)
    v_therm = np.sqrt(KB * max(T_tr0, T_gas) / mi)
    v_cap = v_cap_sigmas * v_therm * np.sqrt(3.0) + amp
    if rate == "ion":
        nu_max = 1.05 * C * float(mean_rel_speed(v_cap, T_gas, mg))
    elif rate == "pa":
        # bound on C |v_pa - vg| = C |v + noise|, noise per-component
        # sigma_c^2 = sigma_va^2 + sigma_g^2:  |noise| is chi_3, so
        # P(|noise| > 4.5 sqrt(3) sigma_c) ~ 1e-10 per proposal.  sigma_va is
        # bounded by the lightest pa mass (ma >= mg) at 2x the initial
        # internal temperature.
        sig_va_cap = np.sqrt(KB * 2.0 * max(T_int0, T_gas) / mg)
        nu_max = 1.05 * C * (v_cap + 4.5 * np.sqrt(
            3.0 * (sig_va_cap ** 2 + sig_g ** 2)))
    else:
        raise ValueError(rate)

    if pairing is None:
        pairing = "flux" if rate == "pa" else "plain"
    if rate == "pa" and pairing != "flux":
        raise ValueError("rate='pa' is jointly flux-paired by construction")

    n_iter = int(np.ceil(n_coll_target * nu_max / (C * float(
        mean_rel_speed(np.sqrt(3.0 * KB * max(T_tr0, T_gas) / mi) + amp / 2,
                       T_gas, mg)))))
    # generous upper bound; the loop stops on measured mean collisions.

    t = np.zeros(n)
    n_coll = np.zeros(n, dtype=np.int64)
    burn_target = burn_frac * n_coll_target

    amb_pool, pipe_pool, coll_pool = [], [], []
    amb_rows = pipe_rows = coll_rows = 0
    tr = {"it": [], "t_us": [], "T_int": [], "T_tr_xz": [], "T_tr_all": [],
          "mean_coll": [], "sig_u": []}
    clip_count = 0
    it = 0
    post = None                        # iteration index when burn-in ended

    # steady-state accumulators (post-burn-in candidate-time = time averages)
    acc = {"v2_amb": 0.0, "v2xz_amb": 0.0, "n_amb": 0,
           "v2_pipe_w": 0.0, "w_pipe": 0.0,
           "v2_coll": 0.0, "n_coll_acc": 0,
           "u_sum": 0.0, "u2_sum": 0.0, "n_u": 0}
    # per-block sums for a crude autocorrelation-respecting error bar
    blocks = []
    blk_sums = []
    blk = {"u": 0.0, "n": 0, "v2": 0.0, "nv": 0}
    trm = ({"u_sum": [], "u2_sum": [], "t_sum": [], "v2_sum": [],
            "v2xz_sum": [], "ncoll_sum": []} if moments else None)
    trk = ({"t": [], "v2": [], "u": []} if track_n else None)

    while n_coll.mean() < n_coll_target:
        it += 1
        dt = rng.exponential(1.0 / nu_max, n)
        dvd = (drive.dv(t, dt, rng, n, v) if getattr(drive, "needs_v", False)
               else drive.dv(t, dt, rng, n))
        if dvd is not None:
            v = v + dvd
        t = t + dt

        speed = np.sqrt(np.einsum("ij,ij->i", v, v))
        Ti = hc.TfromU(u)

        in_post = n_coll.mean() >= burn_target
        if in_post and post is None:
            post = it

        # --- per-ion tracking (unbiased candidate-time samples) ----------
        if trk is not None and in_post and it % track_every == 0:
            trk["t"].append(t[:track_n].copy())
            trk["v2"].append(speed[:track_n] ** 2)
            trk["u"].append(u[:track_n].copy())

        # --- observation snapshot (time-weighted + SIMION-rule pipe) -----------
        if in_post and it % snap_every == 0:
            nu_hs = mean_rel_speed(speed, T_gas, mg)
            acc["v2_amb"] += float(np.sum(speed ** 2))
            acc["v2xz_amb"] += float(np.sum(v[:, 1] ** 2 + v[:, 2] ** 2))
            acc["n_amb"] += n
            # pipe: accept ~ nu_HS(|v|); any run-constant normaliser keeps the
            # relative weighting (all that matters) exact
            keep = rng.random(n) < pipe_frac * C * nu_hs / nu_max
            acc["v2_pipe_w"] += float(np.sum(nu_hs * speed ** 2))
            acc["w_pipe"] += float(np.sum(nu_hs))
            if amb_rows < max_pool_rows:
                amb_pool.append(v.copy())
                amb_rows += n
            if pipe_rows < max_pool_rows and keep.any():
                pipe_pool.append(v[keep].copy())
                pipe_rows += int(keep.sum())
            acc["u_sum"] += float(u.sum())
            acc["u2_sum"] += float(np.dot(u, u))
            acc["n_u"] += n
            blk["u"] += float(u.sum()); blk["n"] += n
            blk["v2"] += float(np.sum(speed ** 2)); blk["nv"] += n
            if blk["n"] >= 40 * n:
                blocks.append((blk["u"] / blk["n"], blk["v2"] / blk["nv"]))
                blk_sums.append((blk["u"], blk["n"], blk["v2"], blk["nv"]))
                blk = {"u": 0.0, "n": 0, "v2": 0.0, "nv": 0}

        # --- collision proposal ------------------------------------------
        if rate == "ion":
            p = C * mean_rel_speed(speed, T_gas, mg) / nu_max
            clip_count += int(np.sum(p > 1.0))
            hit = rng.random(n) < p
            nh = int(hit.sum())
            if nh == 0:
                continue
            vh = v[hit]
            if pairing == "plain":
                vg = rng.normal(0.0, sig_g, (nh, 3))
            else:
                vg = _flux_partner(vh, rng, sig_g)
            Tih = Ti[hit]
            mah = pseudoatom_mass_fn(Tih, speed[hit]) * DA
            var_a = KB * Tih / mah
            if va_reduced:
                var_a = np.maximum(var_a - KB * Tih / mi, 1e-30)
            va = rng.normal(size=(nh, 3)) * np.sqrt(var_a)[:, None]
        else:  # rate == "pa": joint thinning on the actual pair
            ma = pseudoatom_mass_fn(Ti, speed) * DA
            var_a = KB * Ti / ma
            if va_reduced:
                var_a = np.maximum(var_a - KB * Ti / mi, 1e-30)
            va_all = rng.normal(size=(n, 3)) * np.sqrt(var_a)[:, None]
            vg_all = rng.normal(0.0, sig_g, (n, 3))
            dpa = v + va_all - vg_all
            rel = np.sqrt(np.einsum("ij,ij->i", dpa, dpa))
            p = C * rel / nu_max
            clip_count += int(np.sum(p > 1.0))
            hit = rng.random(n) < p
            nh = int(hit.sum())
            if nh == 0:
                continue
            vh, vg, va = v[hit], vg_all[hit], va_all[hit]
            mah = ma[hit]

        # --- collision update ---------------------------------------------
        r = va - (vg - vh)
        Df = 2.0 * mg / (mah + mg)
        va_r = np.einsum("ij,ij->i", va, r)
        r2 = np.einsum("ij,ij->i", r, r)
        du = 0.5 * mah * (-2.0 * Df * va_r + Df ** 2 * r2)
        if bookkeeping == "conserving":
            du = du - 0.5 * (mah ** 2 / mi) * Df ** 2 * r2
            dvi = -(mah / mi)[:, None] * Df[:, None] * r
        elif bookkeeping == "ionspa":
            dvi = (mah / mi)[:, None] * (va - Df[:, None] * r)
        else:
            raise ValueError(bookkeeping)
        u[hit] = np.maximum(u[hit] + du, 0.0)
        v[hit] += dvi
        n_coll[hit] += 1

        if in_post:
            acc["v2_coll"] += float(np.sum(np.einsum("ij,ij->i", vh, vh)))
            acc["n_coll_acc"] += nh
            if coll_rows < max_pool_rows and it % 7 == 0:
                coll_pool.append(vh.copy())
                coll_rows += nh

        # --- trace ----------------------------------------------------------
        if it % trace_every == 0:
            tr["it"].append(it)
            tr["t_us"].append(float(t.mean()) * 1e6)
            tr["T_int"].append(float(hc.TfromU(u.mean())))
            tr["T_tr_xz"].append(float(mi * np.mean(v[:, 1] ** 2
                                                    + v[:, 2] ** 2)
                                       / (2.0 * KB)))
            tr["T_tr_all"].append(float(mi * np.mean(
                np.einsum("ij,ij->i", v, v)) / (3.0 * KB)))
            tr["mean_coll"].append(float(n_coll.mean()))
            tr["sig_u"].append(float(u.std()))
            if trm is not None:
                trm["u_sum"].append(float(u.sum()))
                trm["u2_sum"].append(float(np.dot(u, u)))
                trm["t_sum"].append(float(t.sum()))
                trm["v2_sum"].append(float(np.sum(
                    np.einsum("ij,ij->i", v, v))))
                trm["v2xz_sum"].append(float(np.sum(v[:, 1] ** 2
                                                    + v[:, 2] ** 2)))
                trm["ncoll_sum"].append(float(n_coll.sum()))
        if it > 60 * n_iter:
            raise RuntimeError("runaway iteration count; check nu_max")

    # ---- summaries ---------------------------------------------------------
    amb = np.concatenate(amb_pool) if amb_pool else np.empty((0, 3))
    pipe = np.concatenate(pipe_pool) if pipe_pool else np.empty((0, 3))
    coll = np.concatenate(coll_pool) if coll_pool else np.empty((0, 3))

    mean_u = acc["u_sum"] / acc["n_u"]
    var_u = acc["u2_sum"] / acc["n_u"] - mean_u ** 2
    T_int = float(hc.TfromU(mean_u))
    sig_u = float(np.sqrt(max(var_u, 0.0)))
    sig_B = float(hc.sigma_canonical(T_int))
    v2_amb = acc["v2_amb"] / acc["n_amb"]
    v2_pipe = acc["v2_pipe_w"] / acc["w_pipe"]     # exact nu_HS weighting
    v2_coll = (acc["v2_coll"] / acc["n_coll_acc"]
               if acc["n_coll_acc"] else float("nan"))

    bl = np.asarray(blocks) if blocks else np.zeros((0, 2))
    if bl.shape[0] >= 4:
        se_T_int = float(hc.TfromU(bl[:, 0].mean() + bl[:, 0].std(ddof=1)
                                   / np.sqrt(bl.shape[0]))
                         - hc.TfromU(bl[:, 0].mean()))
        se_v2 = float(bl[:, 1].std(ddof=1) / np.sqrt(bl.shape[0]))
    else:
        se_T_int, se_v2 = float("nan"), float("nan")

    out_moments = None
    if moments:
        out_moments = {"acc": dict(acc), "blocks": blk_sums,
                       "trace": {k: np.asarray(w) for k, w in trm.items()},
                       "n_coll_sum": float(n_coll.sum())}
    return {
        "m_da": m_da, "mg": float(mg), "rate": rate, "pairing": pairing,
        "bookkeeping": bookkeeping, "va_reduced": bool(va_reduced),
        "drive": drive.kind, "n_ens": n, "n_coll_mean": float(n_coll.mean()),
        "iterations": it, "clip_count": int(clip_count),
        "acceptance": float(n_coll.sum() / (it * n)),
        "nu_max": float(nu_max), "nu_ref": float(nu_ref),
        "T_int": T_int, "se_T_int": se_T_int,
        "sig_u": sig_u, "sig_ratio": sig_u / sig_B,
        "sigma_T": sig_u / float(hc.CfromT(T_int)),
        "T_tr_xz": float(mi * (acc["v2xz_amb"] / acc["n_amb"]) / (2.0 * KB)),
        "v2_amb": float(v2_amb), "se_v2_amb": se_v2,
        "v2_pipe": float(v2_pipe), "v2_coll": float(v2_coll),
        "B_pipe": float(v2_pipe / v2_amb),
        "B_coll": float(v2_coll / v2_amb),
        "pools": {"amb": amb, "pipe": pipe, "coll": coll},
        "trace": {k: np.asarray(w) for k, w in tr.items()},
        "u_final": u.copy(),
        "track": ({k: np.asarray(w) for k, w in trk.items()}
                  if trk is not None else None),
        **({"moments": out_moments} if moments else {}),
    }


# ---------------------------------------------------------------------------
# Ensemble shards of one self-consistent run (lab record, task 108).
#
# Every ion carries its own drive phase (`CoherentDrive`), its own noise
# (`NoiseDrive`) or the common constant force (`DriftDrive`), and its own
# collisions: ions never interact, so a run of n ions is exactly the union of
# independent smaller runs, and the accumulators `run` reduces to merge
# exactly. There is no recording here, so the shard-to-shard spread is the
# run's complete Monte Carlo error -- the replica error `merge_runs` reports.
# Each shard ends on its own mean collision count, so shards stop at slightly
# different iterations; everything merged is a sum or a time average over the
# post-burn-in stretch, which that does not bias.
# ---------------------------------------------------------------------------

def make_drive(spec, rng, n):
    """A drive from a picklable spec, drawing any per-ion state from `rng`.

    `("none",)`, `("coherent", amp0, omega)`, `("drift", accel, v_d_est)`
    or `("noise", q)` -- the constructors' own arguments, in order.
    """
    kind = spec[0]
    if kind == "none":
        return NoDrive()
    if kind == "coherent":
        return CoherentDrive(spec[1], spec[2], rng, n)
    if kind == "drift":
        return DriftDrive(spec[1], spec[2])
    if kind == "noise":
        return NoiseDrive(spec[1])
    raise ValueError("unknown drive spec {!r}".format(spec))


def _run_job(job):
    m_da, hc, spec, stream_fn, label, n, kw = job
    rng = stream_fn(label)
    return run(m_da, hc, make_drive(spec, rng, n), rng, n_ens=n,
               moments=True, **kw)


def run_sharded(m_da, hc, drive_spec, stream_fn, label, n_ens=4000,
                n_shards=None, workers=1, **kw):
    """`run` as `n_shards` independent shards, merged by `merge_runs`.

    Shard `k` builds its drive (`make_drive(drive_spec, ...)`) and runs
    `shard.sizes(n_ens, n_shards)[k]` ions from
    `stream_fn(shard.shard_label(label, k))` -- the stream-then-drive order
    `sc_vs_exogenous` uses for an unsharded run. `stream_fn` is normally
    `pyrometer.rng.stream`, and must be a module-level function for
    `workers > 1`. `max_pool_rows` (in `kw`) is the cap on the merged pools,
    split across shards; `track_n` ions are tracked in shard 0.
    """
    from . import shard
    n_shards = shard.N_SHARDS if n_shards is None else int(n_shards)
    sizes = shard.sizes(n_ens, n_shards)
    cap = int(kw.pop("max_pool_rows", 2_500_000))
    track_n = int(kw.pop("track_n", 0))
    if track_n > sizes[0]:
        raise ValueError("track_n={} exceeds shard 0's {} ions".format(
            track_n, sizes[0]))
    jobs = [(m_da, hc, drive_spec, stream_fn, shard.shard_label(label, k), n,
             dict(kw, max_pool_rows=max(cap // n_shards, 1),
                  track_n=(track_n if k == 0 else 0)))
            for k, n in enumerate(sizes)]
    return merge_runs(shard.map_shards(_run_job, jobs, workers), hc, m_da)


def merge_runs(outs, hc, m_da):
    """One `run` record from shards run with `moments=True`.

    Merged exactly on sums: the steady-state accumulators (so `T_int`,
    `sig_u`, `v2_amb`, `v2_pipe`, `v2_coll`, `T_tr_xz` are those of the union
    ensemble), the pools and the final ensemble (concatenated in shard
    order), and the trace, point by point over the grid every shard reached.
    Two error bars on `T_int`:

    * `se_T_int` -- the historical one, from block means over time, the
      shards' blocks merged index by index (a block is 40 snapshots in every
      shard, so block `j` of the union is the union of the shards' block
      `j`); valid only if a block outlasts the autocorrelation time;
    * `se_T_int_replica` -- from the spread of the shards' own `T_int`: the
      shards are independent replicas, so `sd(u_k) / sqrt(K)` (J/ion, mapped
      through `TfromU` exactly as `se_T_int` is) is the pooled mean's Monte
      Carlo error with `K - 1` degrees of freedom and no autocorrelation
      assumption. `se_v2_amb_replica` likewise.
    """
    K = len(outs)
    mi = m_da * DA
    mom = [o["moments"] for o in outs]
    acc = {k: sum(m["acc"][k] for m in mom) for k in mom[0]["acc"]}
    n = int(sum(o["n_ens"] for o in outs))
    mean_u = acc["u_sum"] / acc["n_u"]
    var_u = acc["u2_sum"] / acc["n_u"] - mean_u ** 2
    T_int = float(hc.TfromU(mean_u))
    sig_u = float(np.sqrt(max(var_u, 0.0)))
    sig_B = float(hc.sigma_canonical(T_int))
    v2_amb = acc["v2_amb"] / acc["n_amb"]
    v2_pipe = acc["v2_pipe_w"] / acc["w_pipe"]
    v2_coll = (acc["v2_coll"] / acc["n_coll_acc"]
               if acc["n_coll_acc"] else float("nan"))

    nb = min(len(m["blocks"]) for m in mom)
    bl = np.array([[sum(m["blocks"][j][0] for m in mom)
                    / sum(m["blocks"][j][1] for m in mom),
                    sum(m["blocks"][j][2] for m in mom)
                    / sum(m["blocks"][j][3] for m in mom)]
                   for j in range(nb)]).reshape(-1, 2)
    if bl.shape[0] >= 4:
        se_T_int = float(hc.TfromU(bl[:, 0].mean() + bl[:, 0].std(ddof=1)
                                   / np.sqrt(bl.shape[0]))
                         - hc.TfromU(bl[:, 0].mean()))
        se_v2 = float(bl[:, 1].std(ddof=1) / np.sqrt(bl.shape[0]))
    else:
        se_T_int, se_v2 = float("nan"), float("nan")
    u_k = np.array([m["acc"]["u_sum"] / m["acc"]["n_u"] for m in mom])
    v2_k = np.array([m["acc"]["v2_amb"] / m["acc"]["n_amb"] for m in mom])
    se_u_rep = float(u_k.std(ddof=1) / np.sqrt(K))
    se_T_rep = float(hc.TfromU(mean_u + se_u_rep) - hc.TfromU(mean_u))

    n_tr = min(len(o["trace"]["it"]) for o in outs)
    tm = [m["trace"] for m in mom]
    tsum = {k: np.sum([t[k][:n_tr] for t in tm], axis=0) for k in tm[0]}
    tu = tsum["u_sum"] / n
    trace = {
        "it": np.asarray(outs[0]["trace"]["it"][:n_tr]),
        "t_us": tsum["t_sum"] / n * 1e6,
        "T_int": hc.TfromU(tu),
        "T_tr_xz": mi * tsum["v2xz_sum"] / n / (2.0 * KB),
        "T_tr_all": mi * tsum["v2_sum"] / n / (3.0 * KB),
        "mean_coll": tsum["ncoll_sum"] / n,
        "sig_u": np.sqrt(np.maximum(tsum["u2_sum"] / n - tu * tu, 0.0)),
    }
    n_coll_sum = sum(m["n_coll_sum"] for m in mom)
    o0 = outs[0]
    return {
        "m_da": m_da, "mg": o0["mg"], "rate": o0["rate"],
        "pairing": o0["pairing"], "bookkeeping": o0["bookkeeping"],
        "va_reduced": o0["va_reduced"], "drive": o0["drive"], "n_ens": n,
        "n_coll_mean": float(n_coll_sum / n),
        "iterations": int(max(o["iterations"] for o in outs)),
        "iterations_per_shard": [int(o["iterations"]) for o in outs],
        "clip_count": int(sum(o["clip_count"] for o in outs)),
        "acceptance": float(n_coll_sum / sum(o["iterations"] * o["n_ens"]
                                             for o in outs)),
        "nu_max": o0["nu_max"], "nu_ref": o0["nu_ref"],
        "T_int": T_int, "se_T_int": se_T_int,
        "se_T_int_replica": se_T_rep,
        "T_int_shards": [float(hc.TfromU(x)) for x in u_k],
        "sig_u": sig_u, "sig_ratio": sig_u / sig_B,
        "sigma_T": sig_u / float(hc.CfromT(T_int)),
        "T_tr_xz": float(mi * (acc["v2xz_amb"] / acc["n_amb"]) / (2.0 * KB)),
        "v2_amb": float(v2_amb), "se_v2_amb": se_v2,
        "se_v2_amb_replica": float(v2_k.std(ddof=1) / np.sqrt(K)),
        "v2_pipe": float(v2_pipe), "v2_coll": float(v2_coll),
        "B_pipe": float(v2_pipe / v2_amb),
        "B_coll": float(v2_coll / v2_amb),
        "pools": {k: np.concatenate([o["pools"][k] for o in outs])
                  for k in ("amb", "pipe", "coll")},
        "trace": trace,
        "u_final": np.concatenate([o["u_final"] for o in outs]),
        "track": o0["track"],
        "n_shards": K,
    }


def T_cm_from_v2(v2_amb, m_da, mg=MG, T_gas=T_GAS):
    """mu <s^2>_amb / (3 kB) with <s^2> = <v^2>_amb + 3 kB T_gas/m_g."""
    mi = m_da * DA
    mu = mi * mg / (mi + mg)
    return mu * (v2_amb + 3.0 * KB * T_gas / mg) / (3.0 * KB)


# ---------------------------------------------------------------------------
# The per-condition correction store (tier 3).
#
# Tier 2 -- the exogenous MC driven from the time-weighted pool, plus
# `physics.recoil_correct` --
# reads high against this module's steady state by a few per cent of the
# excess over T_gas. Pooled over synthetic coherent and Boltzmann-type
# conditions that residual is the standing band, quoted as a systematic
# (lab record, task 15); measured *per condition* it becomes a correction
# (lab record, task 50), which is what this store holds.
#
# Each entry is one condition, keyed by its benchmark case name, carrying
#
#   f              the residual as a fraction of the excess temperature, so that
#                  corrected T = T_gas + (T_u - T_gas)/(1 + f);
#   sig_stat       seed spread / sqrt(n_seeds) at the matched placement;
#   sig_match      drive-matching uncertainty: the target-tolerance edge runs
#                  (at +/- the measured sd of the condition's own T_cm)
#                  combined in quadrature with the omega-placement ladder;
#   diagnostics    the condition's shape class, Q_het and drive-axis
#                  bimodality (they gate nothing; lab record, task 230);
#   source         the archived measurement it was stamped from.
#
# The two uncertainties are kept separate rather than summed because they
# behave differently across a set: the statistical part is independent per
# condition, the matching part is largely common-mode.
# ---------------------------------------------------------------------------

# The bath every tier-3 correction of record was measured in, and so the one
# axis on which a correction is checked for being inside the domain it was
# validated on (lab record, task 225). Outside it a correction is still made
# and still applied at tier 3 -- a warning travels with it, nothing is
# refused. `T_gas_tol_K` reads "298 K" as stated, to the kelvin.
TIER3_DOMAIN = {"gas": "n2", "T_gas": T_GAS, "T_gas_tol_K": 0.5,
                "source": "lab record, task 225 (every store entry, sidecar "
                          "and condition record measured in N2 at the package's T_GAS)"}
DOMAIN_KEY = "domain"                     # the sidecar key the verdict sits at
FIT_KEY = "pseudo_atom_fit"               # the sidecar key that names the fit
OUT_OF_DOMAIN_SOURCE = "OUT OF DOMAIN ({}, {:g} K) -- "


def domain_verdict(gas="n2", T_gas=T_GAS):
    """Whether a bath (`gas`, `T_gas` in K) is inside `TIER3_DOMAIN`.

    Returns `{"gas", "T_gas", "in_domain", "warning"}`; `warning` is `None`
    inside the domain and otherwise one sentence naming each axis that is
    off. A warning, never a refusal: tier 3 goes through either way.
    """
    gas = str(gas).lower()
    T_gas = float(T_gas)
    off = []
    if gas != TIER3_DOMAIN["gas"]:
        off.append("gas {} (validated: {})".format(gas, TIER3_DOMAIN["gas"]))
    if abs(T_gas - TIER3_DOMAIN["T_gas"]) > TIER3_DOMAIN["T_gas_tol_K"]:
        off.append("T_gas {:g} K (validated: {:g} K)".format(
            T_gas, TIER3_DOMAIN["T_gas"]))
    warning = None if not off else (
        "tier-3 correction outside its validated domain: {}. The store, the "
        "diagnostics and the band were all measured in N2 at 298 K; this f is the "
        "model's own and has not been tested against them (lab record, task "
        "225).".format("; ".join(off)))
    return {"gas": gas, "T_gas": T_gas, "in_domain": not off,
            "warning": warning}


class LicenceRetiredError(RuntimeError):
    """A name of the retired width licence was asked for (lab record, task 230).

    Not an `AttributeError` or a `KeyError`, so `getattr(x, name, default)`,
    `hasattr` and `except KeyError` cannot swallow it: a reader that asks for
    the licence's verdict is told where its content went.
    """


#: What each retired name became (lab record, task 230; task 231's design).
RETIRED_NAMES = {
    "licensed": "nothing: tier 3 is reached wherever f is measured; a "
                "pre-change file's verdict reads as diagnostics"
                "['legacy_licensed'], which gates nothing",
    "licence": "Correction.diagnostics",
    "reasons": "the record's diagnostics block and its warning",
    "gates": "Q_HET_WARN_MAX (the bimodality ceilings left sc)",
    "verdict": "diagnostics['shape_class']",
    "license_condition": "diagnose_condition (same signature)",
    "Q_HET_LICENCE_MAX": "Q_HET_WARN_MAX (same value)",
    "BIMODALITY_LICENCE_MAX": "nothing: the bimodality ceilings left sc; "
                              "their calibration is in the lab notes",
    "BIMODALITY_LICENCE_MAX_TIME": "nothing: the bimodality ceilings left sc",
    "BIMODALITY_CEILING_BY_PATH": "nothing: the bimodality ceilings left sc",
    "BIMODALITY_CEILING_SOURCE": "nothing: the bimodality ceilings left sc",
    "bimodality_ceiling": "nothing: the bimodality ceilings left sc",
    "ONSET_ZONE_REASON": "BIMODALITY_REPLICATIONS (data, gating nothing)",
    "ONSET_ZONE_REALIZATION_DEPENDENT": "BIMODALITY_REPLICATIONS (data, "
                                        "gating nothing)",
    "HOLD_REPLICATED": "BIMODALITY_REPLICATIONS['hold-BK-sweep-39V']",
    "LICENSED_BY_REPLICATION_REASON": "diagnostics['replication']",
    "REALIZATION_REFUSED": "nothing: no stored f is refused",
    "REALIZATION_REFUSED_REASON": "nothing: no stored f is refused",
}


def _retired(name):
    return LicenceRetiredError(
        "{!r} is retired with the width licence (lab record, task 230): "
        "use {}".format(name, RETIRED_NAMES[name]))


#: How a pre-change `licence` block's keys read in a `diagnostics` block
#: (lab record, task 231). Every `legacy_*` key is a record of a retired
#: verdict and gates nothing.
LEGACY_KEYS = {
    "verdict": "shape_class",
    "licensed": "legacy_licensed",
    "reasons": "legacy_reasons",
    "gates": "legacy_gates",
    "onset_zone_realization_dependent": "legacy_onset_zone",
    "licensed_by_replication": "legacy_licensed_by_replication",
    "refused_by_realization": "legacy_refused_by_realization",
    "refused_on_this_plateau": "legacy_refused_on_this_plateau",
}


def legacy_diagnostics(licence, licensed=None):
    """A pre-change `licence` block (and a file's top-level `licensed`) as a
    `diagnostics` block: `verdict` -> `shape_class`, every retired flag under
    a `legacy_*` key (`LEGACY_KEYS`), a realization's `plateau_licensed` as
    `legacy_plateau_licensed`; everything else verbatim. Nothing in it gates.
    """
    out = {}
    for k, v in dict(licence or {}).items():
        if k == "realizations" and isinstance(v, dict):
            v = {r: {("legacy_plateau_licensed" if kk == "plateau_licensed"
                      else kk): vv for kk, vv in rec.items()}
                 for r, rec in v.items()}
        out[LEGACY_KEYS.get(k, k)] = v
    if licensed is not None:
        out["legacy_licensed"] = bool(licensed)
    return renamed(out)


class Correction:
    """One condition's measured exogenous-driving error: a tier-3 correction.

    `apply(T_u)` returns the residual-corrected temperature `T_u_f`;
    `uncertainty_K(T_u)` the Kelvin uncertainty that the correction itself
    contributes to it.
    `diagnostics` is the condition's diagnostics block (shape class, `Q_het`
    at the dwell windows, the drive-axis bimodality, ...): it gates nothing,
    and `diagnostics_warning` is judged from it on load (lab record, task
    230). `licensed` and `licence` are retired: asking for either raises
    `LicenceRetiredError`.
    """

    def __init__(self, case, f, sig_stat, sig_match, diagnostics=None,
                 source="", T_u_measured=None, T_u_ci95_measured=None,
                 omega_over_nu_drag=None, dataset=None, note="", **retired):
        for k in ("licensed", "licence"):
            if k in retired:
                raise _retired(k)
        if retired:
            raise TypeError("Correction() got unexpected keyword arguments "
                            "{}".format(sorted(retired)))
        self.case = case
        self.f = float(f)
        self.sig_stat = float(sig_stat)
        self.sig_match = float(sig_match)
        self.diagnostics = renamed(diagnostics or {})
        self.source = source
        self.T_u_measured = T_u_measured
        self.T_u_ci95_measured = T_u_ci95_measured
        self.omega_over_nu_drag = omega_over_nu_drag
        self.dataset = dataset
        self.note = note

    @property
    def licensed(self):
        raise _retired("licensed")

    @property
    def licence(self):
        raise _retired("licence")

    @property
    def geometry(self):
        """The geometry this entry was measured on, read off its case name."""
        return geometry_of(self.case)

    @property
    def ion(self):
        """The ion code this entry's case name carries (`ion_of`)."""
        return ion_of(self.case)

    @property
    def toy_size(self):
        """True for a result measured below the store's run sizes
        (`measure_correction(run_sizes=...)`): a smoke test, never an entry."""
        return bool(getattr(self, "extra", {}).get("toy_size", False))

    @property
    def domain(self):
        """The bath this correction was measured in, judged against
        `TIER3_DOMAIN`: `domain_verdict`'s record plus `recorded`.

        Read from the sidecar's `domain` key (`measure_correction` writes it)
        and re-judged on load, so the verdict always follows the constant. An
        entry without the key -- every store entry, every sidecar written
        before the key existed -- reads as N2 at `T_GAS`, `recorded: False`:
        until then `measure_correction` could run no other bath.
        """
        rec = getattr(self, "extra", {}).get(DOMAIN_KEY)
        if rec is None:
            return dict(domain_verdict(), recorded=False)
        return dict(domain_verdict(rec["gas"], rec["T_gas"]), recorded=True)

    @property
    def pseudo_atom_fit(self):
        """The pseudo-atom mass fit a sidecar says it was measured on
        (`fit_stamp`), or `None`: a store entry, whose fit is
        `CORRECTIONS_FIT`, and every sidecar written before the key existed
        carry none. `fit_warning` reads it."""
        return getattr(self, "extra", {}).get(FIT_KEY)

    @property
    def domain_warning(self):
        """`domain["warning"]`: `None` inside `TIER3_DOMAIN`."""
        return self.domain["warning"]

    @property
    def diagnostics_warning(self):
        """`diagnostics_warning` judged on load from the recorded shape class
        and longest-window `Q_het`, so it always follows the constant: `None`
        unless a trigger fires (lab record, task 230)."""
        return diagnostics_warning(self.diagnostics.get("shape_class"),
                                   self.diagnostics.get("Q_het_longest_window"))

    @property
    def sig_total(self):
        """Statistical and matching uncertainties in quadrature."""
        return float(np.hypot(self.sig_stat, self.sig_match))

    def apply(self, T_u, T_gas=T_GAS):
        """T_gas + (T_u - T_gas)/(1 + f) -- remove a +f-of-excess overestimate."""
        return T_gas + (T_u - T_gas) / (1.0 + self.f)

    def uncertainty_K(self, T_u, T_gas=T_GAS):
        """|dT/df| * sig_total: what this correction adds to the error bar."""
        return abs(T_u - T_gas) / (1.0 + self.f) ** 2 * self.sig_total

    def __repr__(self):
        return "<Correction {} f={:+.4f}+/-{:.4f} {}{}>".format(
            self.case, self.f, self.sig_total,
            self.diagnostics.get("shape_class", "shape class unrecorded"),
            ", WARNS" if self.diagnostics_warning else "")

    # The constructor's fields, in the order a sidecar file writes them.
    FIELDS = ("case", "f", "sig_stat", "sig_match", "diagnostics",
              "source", "T_u_measured", "T_u_ci95_measured",
              "omega_over_nu_drag", "dataset", "note")

    def to_dict(self):
        """The entry as plain JSON-able data, plus any extra sidecar keys.
        Writes `diagnostics`, never a `licence` block."""
        d = {k: getattr(self, k) for k in self.FIELDS}
        d.update(getattr(self, "extra", {}))
        return d

    @classmethod
    def from_dict(cls, d):
        """Rebuild an entry from `to_dict` output or a sidecar file's contents.

        A pre-change file (a `licence` block and a top-level `licensed`,
        before lab record, task 231) loads: the block becomes `diagnostics`
        by `legacy_diagnostics`, its verdict kept as `legacy_licensed`, gating
        nothing. Keys the constructor does not take (a sidecar's record of
        where its diagnostics were measured, say) are kept verbatim in
        `.extra`, so a round trip loses nothing.
        """
        d = dict(d)
        licence, licensed = d.pop("licence", None), d.pop("licensed", None)
        if "diagnostics" not in d and (licence is not None
                                       or licensed is not None):
            d["diagnostics"] = legacy_diagnostics(licence, licensed)
        kw = {k: d[k] for k in cls.FIELDS if k in d}
        corr = cls(**kw)
        corr.extra = {k: v for k, v in d.items() if k not in cls.FIELDS}
        return corr


def load_correction(path):
    """A `Correction` from a JSON sidecar file (`Correction.to_dict` shape).

    A sidecar is how a condition outside the store carries its own tier-3
    correction: the file travels beside the trajectory it was measured for,
    and the returned object can be passed wherever `pyrometer.mc` takes a
    `case` (`resolve_tier`, `apply_tier`, `tiered_report`,
    `tiered_report_set`). A pre-change sidecar (a `licence` block) loads too
    (`Correction.from_dict`); nothing is gated on load, and the diagnostics
    and domain warnings are re-judged from the recorded values.

    A file that does not name the pseudo-atom mass fit it was measured on, or
    names another than this release's, still loads, with a `UserWarning`
    (`fit_warning`): `f` depends on the fit.
    """
    import json
    with open(path, encoding="utf-8") as fh:
        corr = Correction.from_dict(json.load(fh))
    w = fit_warning(corr)
    if w is not None:
        import warnings
        warnings.warn("{}: {}".format(corr.case, w), stacklevel=2)
    return corr


# The store was grown in two passes on the post-collision files -- six
# 2+ bradykinin CLOCK conditions of the generated guard sweep (lab record,
# task 50), then every other condition of the 5-70 V bk-2plus guard axis the
# licence admitted, 28 of 34 (task 70; 47, 48, 54, 55, 60 and 70 V failed the
# time-weighted-bimodality leg on their plateau then) -- with the drive tuned to
# each condition's own measured `T_cm`, three independent seeds at the
# condition's own omega/nu_drag placement, edge runs at +/- sd(T_cm), and
# an omega ladder to 100.
#
# Every entry below is the re-measurement of that store on the file now of
# record (lab record, task 130): the same 28 keys, the same protocol, the
# licence taken by each condition's archived call on its pre-collision
# plateau, `T_u_measured` the store estimator's on that plateau. The drive
# target rose by the recording-side term (5-40 K across the axis) and `f`
# with it, by the store's own slope: +0.00057 +/- 0.00016 on average against
# +0.00053 predicted over the 35 re-measured (these 28 and seven sidecars),
# 34 of them inside two sigma of the prediction. The post-collision values
# are kept in that task's results.json, not here. `f` still rises smoothly
# with driving. (The slope and the count in this paragraph are the April 2025
# fit's, as task 130 measured them. On the published fit, lab record, task
# 241, 46 of the 78 stored `f` lie above `BAND`'s ceiling, 36 of them by more
# than their own uncertainty, which is why a per-condition value is preferred
# over the band there.)
_T130 = ("lab record, task 130 (pre-collision re-measurement of the store), "
         "correct-<case>.json")

# The N2 pseudo-atom mass fit every entry of `CORRECTIONS` and `BAND` were
# measured on: the published fit, `physics.pseudoatom_mass_n2` (lab record,
# task 241). The fit of April 2025 is `physics.GASES["n2-2025"]`.
CORRECTIONS_FIT = "n2-published"


def fit_stamp(gas="n2"):
    """The name a sidecar records under `FIT_KEY` for the pseudo-atom mass fit
    of `gas`: `CORRECTIONS_FIT` for "n2", else the `physics.GASES` key itself
    ("n2-2025" for the fit of April 2025)."""
    g = str(gas).lower()
    return CORRECTIONS_FIT if g == "n2" else g


def fit_warning(corr):
    """`None`, or why a sidecar `Correction` may not be on this release's
    pseudo-atom mass fit.

    `measure_correction` records the fit (`fit_stamp`) in the sidecar. A file
    without the key was written before it existed, on the N2 fit of April
    2025 (`physics.GASES["n2-2025"]`), where every stored `f` was 0.010 to
    0.015 larger than on the published fit. A file that names a fit other
    than the one this release uses for its bath is named. `load_correction`
    raises the text as a `UserWarning` and loads the file all the same; store
    entries carry no key and are not asked.
    """
    want = fit_stamp(corr.domain["gas"])
    have = corr.pseudo_atom_fit
    if have == want:
        return None
    if have is None:
        return ("this correction file does not name the pseudo-atom mass fit "
                "it was measured on. Files written before the key existed "
                "were measured on the N2 fit of April 2025 "
                "(physics.GASES[\"n2-2025\"]), on which f reads 0.010 to "
                "0.015 higher than on the published fit this release uses "
                "({}); re-measure it, or state the fit beside the "
                "temperature".format(want))
    return ("this correction was measured on the pseudo-atom mass fit {!r}; "
            "this release uses {!r} for that bath".format(have, want))

CORRECTIONS = {c.case: c for c in [
    Correction(
        "BK-sweep-05V", f=0.023123533131875592,
        sig_stat=0.002213276775566923, sig_match=0.011761165636796743,
        source=_T130, dataset="BK-sweep 5Vgact",
        T_u_measured=392.511253477825, T_u_ci95_measured=0.6468910699380359,
        omega_over_nu_drag=1.135559729760519,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.00344108334073781,
                     "Q_het_longest_window": 0.0007651430508275116,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-10V", f=0.024873195970507796,
        sig_stat=0.0015770375169017786, sig_match=0.00568232129314423,
        source=_T130, dataset="BK-sweep 10Vgact",
        T_u_measured=443.5999594633157, T_u_ci95_measured=0.6533029489501115,
        omega_over_nu_drag=1.0504386438053133,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.003279659919536531,
                     "Q_het_longest_window": 0.0001507077054373481,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-15V", f=0.028283790668691657,
        sig_stat=0.0010143590302626934, sig_match=0.0015624881564227106,
        source=_T130,
        T_u_measured=494.29750508735873, T_u_ci95_measured=1.0876001800051687,
        omega_over_nu_drag=0.9841745044211149,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002887929485087436,
                     "Q_het_longest_window": 0.00046704548474634357,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-20V", f=0.030921259559277325,
        sig_stat=0.00045420871898715627, sig_match=0.0020910173569469413,
        source=_T130, dataset="BK-sweep 20Vgact",
        T_u_measured=548.882224973396, T_u_ci95_measured=0.6620682315618407,
        omega_over_nu_drag=0.9252066898540253,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0035074346463991094,
                     "Q_het_longest_window": 0.0005954038783491398,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-25V", f=0.03144342649662591,
        sig_stat=0.000276687291280024, sig_match=0.002739147838515061,
        source=_T130, dataset="BK-sweep 25Vgact",
        T_u_measured=599.065846949694, T_u_ci95_measured=0.6088310831799496,
        omega_over_nu_drag=0.8803523742252147,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003249942952531581,
                     "Q_het_longest_window": 0.0005083448141457921,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-30V", f=0.034056420501160846,
        sig_stat=0.0008463957900284825, sig_match=0.006219436612552359,
        source=_T130, dataset="BK-sweep 30Vgact",
        T_u_measured=648.0480489901684, T_u_ci95_measured=0.4893022631949505,
        omega_over_nu_drag=0.8393212009269375,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002883640834977771,
                     "Q_het_longest_window": 0.00033775150512249484,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-31V", f=0.032034110547793766,
        sig_stat=0.0013040406951804354, sig_match=0.0005338932681519012,
        source=_T130, dataset="BK-sweep 31Vgact",
        T_u_measured=664.5024735371405, T_u_ci95_measured=0.7964244651854409,
        omega_over_nu_drag=0.8300069442044599,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0032803109795106872,
                     "Q_het_longest_window": 0.00023868873976982065,
                     "bimodality_time_weighted": 1.0088559880103514}),
    Correction(
        "BK-sweep-32V", f=0.03225360857516874,
        sig_stat=0.001014656940380252, sig_match=0.00224630965386501,
        source=_T130, dataset="BK-sweep 32Vgact",
        T_u_measured=665.9785768004862, T_u_ci95_measured=0.7589055783311844,
        omega_over_nu_drag=0.8284175401871509,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002756070011937396,
                     "Q_het_longest_window": 0.0006306151529350728,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-33V", f=0.035233429459612664,
        sig_stat=0.0002942376749017425, sig_match=0.002220237086559818,
        source=_T130, dataset="BK-sweep 33Vgact",
        T_u_measured=689.2862465873015, T_u_ci95_measured=0.9207056309842349,
        omega_over_nu_drag=0.8119143362949811,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0036872910234378962,
                     "Q_het_longest_window": 0.000989962480856215,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-34V", f=0.034934224943697745,
        sig_stat=0.0009425473270304851, sig_match=0.0028888832607730742,
        source=_T130, dataset="BK-sweep 34Vgact",
        T_u_measured=697.3079452162334, T_u_ci95_measured=0.7049563713040944,
        omega_over_nu_drag=0.8083166581954109,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0024260292959929135,
                     "Q_het_longest_window": 0.0002711487368399313,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-35V", f=0.034153759336371,
        sig_stat=0.0009234388975922904, sig_match=0.0020580700579335472,
        source=_T130,
        T_u_measured=705.2165128704988, T_u_ci95_measured=0.767612464643751,
        omega_over_nu_drag=0.8016535626409702,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003028150978963098,
                     "Q_het_longest_window": 0.0003162937562054337,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-36V", f=0.033162943083929135,
        sig_stat=0.0002500893571523114, sig_match=0.002118838545177339,
        source=_T130, dataset="BK-sweep 36Vgact",
        T_u_measured=718.3333636450792, T_u_ci95_measured=0.8980371467743489,
        omega_over_nu_drag=0.7938699875940063,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00313501494222169,
                     "Q_het_longest_window": 0.0005352597607392517,
                     "bimodality_time_weighted": 1.0237345281930736}),
    Correction(
        "BK-sweep-37V", f=0.034370789511350225,
        sig_stat=0.0008411650310782012, sig_match=0.0011833170661451323,
        source=_T130, dataset="BK-sweep 37Vgact",
        T_u_measured=728.5071959959944, T_u_ci95_measured=1.1614020239223242,
        omega_over_nu_drag=0.7886072992975905,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0028542177336624585,
                     "Q_het_longest_window": 0.0003301075239276185,
                     "bimodality_time_weighted": 1.0060005357621151},
        note='37 V is a dense-guard plateau: it has a dataset but no benchmark case, so this key names the condition rather than an entry of pyrometer.benchmark.CASES.'),
    Correction(
        "BK-sweep-38V", f=0.03474552980306606,
        sig_stat=0.00035106126550695806, sig_match=0.0025375186485033846,
        source=_T130, dataset="BK-sweep 38Vgact",
        T_u_measured=735.3418291076426, T_u_ci95_measured=0.48510729969597455,
        omega_over_nu_drag=0.7837605522127277,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002178012105397253,
                     "Q_het_longest_window": 0.00039118817787501755,
                     "bimodality_time_weighted": 1.0491346265536001}),
    Correction(
        "BK-sweep-39V", f=0.034885843305352986,
        sig_stat=0.0006359878580303268, sig_match=0.001580991944990084,
        source=_T130, dataset="BK-sweep 39Vgact",
        T_u_measured=744.7193644398947, T_u_ci95_measured=1.1126158383745097,
        omega_over_nu_drag=0.7789035786826176,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0021346041644054324,
                     "Q_het_longest_window": -0.00020829919692096297,
                     "bimodality_time_weighted": 1.0150316035480957}),
    Correction(
        "BK-sweep-40V", f=0.03539575657065899,
        sig_stat=0.00020968999783590095, sig_match=0.0023523142796445435,
        source=_T130,
        T_u_measured=754.366638600955, T_u_ci95_measured=0.78780715029809,
        omega_over_nu_drag=0.7715228918320133,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0026815776559753392,
                     "Q_het_longest_window": 0.0004020804385457253,
                     "bimodality_time_weighted": 1.0462408516300732}),
    Correction(
        "BK-sweep-41V", f=0.03539990263915214,
        sig_stat=0.00039369732141233575, sig_match=0.0014452844146770278,
        source=_T130, dataset="BK-sweep 41Vgact",
        T_u_measured=770.6354146883046, T_u_ci95_measured=0.7277165157211603,
        omega_over_nu_drag=0.7639867402460738,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002555400765682574,
                     "Q_het_longest_window": -0.0002146387873591022,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-42V", f=0.03687928388757266,
        sig_stat=4.7402265946694054e-05, sig_match=0.003497010983751041,
        source=_T130, dataset="BK-sweep 42Vgact",
        T_u_measured=782.432682030421, T_u_ci95_measured=0.6779554500354242,
        omega_over_nu_drag=0.7570795919088974,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002121103150789496,
                     "Q_het_longest_window": 0.0001146314314638552,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-43V", f=0.03662760923170693,
        sig_stat=0.0007289142990286853, sig_match=0.0031745793699145233,
        source=_T130, dataset="BK-sweep 43Vgact",
        T_u_measured=794.6811686554188, T_u_ci95_measured=1.4676366440279418,
        omega_over_nu_drag=0.750525407290873,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0030103403704161815,
                     "Q_het_longest_window": -0.00030955203157826837,
                     "bimodality_time_weighted": 1.0167673351050979}),
    Correction(
        "BK-sweep-44V", f=0.03571600439976246,
        sig_stat=0.0008304847343594917, sig_match=0.0018515253468439992,
        source=_T130, dataset="BK-sweep 44Vgact",
        T_u_measured=800.8780647829498, T_u_ci95_measured=1.2167310862513132,
        omega_over_nu_drag=0.750721389931315,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029014443433615553,
                     "Q_het_longest_window": 0.0008995950046488368,
                     "bimodality_time_weighted": 1.021741226378712}),
    Correction(
        "BK-sweep-45V", f=0.036052391138623664,
        sig_stat=0.0009028768001180093, sig_match=0.0027883811789612676,
        source=_T130,
        T_u_measured=816.9955220076383, T_u_ci95_measured=0.7491777578404969,
        omega_over_nu_drag=0.7417641151929122,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002375030137007877,
                     "Q_het_longest_window": 0.00031151755511044826,
                     "bimodality_time_weighted": 1.045462363125603}),
    Correction(
        "BK-sweep-46V", f=0.03767343469700094,
        sig_stat=0.0013260166339402885, sig_match=0.003473899426632697,
        source=_T130, dataset="BK-sweep 46Vgact",
        T_u_measured=832.2430935241075, T_u_ci95_measured=0.9636779302065759,
        omega_over_nu_drag=0.7328706730196228,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0016277962255594027,
                     "Q_het_longest_window": -6.368285750158079e-05,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-49V", f=0.038291667469104645,
        sig_stat=0.0003327227047073868, sig_match=0.0038878823890673327,
        source=_T130, dataset="BK-sweep 49Vgact",
        T_u_measured=863.0735941297846, T_u_ci95_measured=0.6417761234670054,
        omega_over_nu_drag=0.7208128315921115,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0010271415889124497,
                     "Q_het_longest_window": 0.0002515851034468779,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-50V", f=0.037228791676531835,
        sig_stat=0.0005864723643312735, sig_match=0.00375737971003065,
        source=_T130,
        T_u_measured=874.6737702430819, T_u_ci95_measured=1.2045819202208101,
        omega_over_nu_drag=0.7151378420344938,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0017231418008766374,
                     "Q_het_longest_window": 0.00033821776689658457,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-51V", f=0.03884740935111846,
        sig_stat=0.0006474610146294213, sig_match=0.004263709600764104,
        source=_T130, dataset="BK-sweep 51Vgact",
        T_u_measured=886.9245030963691, T_u_ci95_measured=1.2176505433297782,
        omega_over_nu_drag=0.708358471444143,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0018382182044794767,
                     "Q_het_longest_window": 0.0002070235079711216,
                     "bimodality_time_weighted": 1.0}),
    Correction(
        "BK-sweep-52V", f=0.03725341573453946,
        sig_stat=0.0006065991338145507, sig_match=0.0028656569125280434,
        source=_T130, dataset="BK-sweep 52Vgact",
        T_u_measured=899.416812436481, T_u_ci95_measured=0.976743385019583,
        omega_over_nu_drag=0.7035881574399602,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0015709476076538635,
                     "Q_het_longest_window": 6.998943404934209e-05,
                     "bimodality_time_weighted": 1.4820687809447344,
                     "legacy_refused_on_this_plateau": True}),
    Correction(
        "BK-sweep-53V", f=0.03811861461215311,
        sig_stat=0.00048190214730182523, sig_match=0.0039033706456405794,
        source=_T130, dataset="BK-sweep 53Vgact",
        T_u_measured=905.0364519875191, T_u_ci95_measured=0.7386725728671906,
        omega_over_nu_drag=0.7006495512595892,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0013969404871664222,
                     "Q_het_longest_window": -3.935946551460522e-05,
                     "bimodality_time_weighted": 1.4146974811737139,
                     "legacy_refused_on_this_plateau": True}),
    Correction(
        "BK-sweep-65V", f=0.03953697520724711,
        sig_stat=0.000676166461529645, sig_match=0.005239092523594071,
        source=_T130, dataset="BK-sweep 65Vgact",
        T_u_measured=1071.738276415723, T_u_ci95_measured=1.2715797003466076,
        omega_over_nu_drag=0.6453617347170505,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002213584045333287,
                     "Q_het_longest_window": 1.6545917789983328e-07,
                     "bimodality_time_weighted": 1.190436676693292}),
]}

# The onset zone on this axis (lab record, tasks 124 and 130): replicated
# 30 ms flights of the axis ion put the drive-axis bimodality on one smooth
# continuum -- the pooled fraction of 3200 us windows above the retired
# ceiling rises 0.13 -> 0.49 from 43 to 65 V with no step where
# single-plateau verdicts change sign -- and found no realization states, so
# a reading taken on one 3200 us plateau there is the draw's. Until lab
# record, task 230 this left the ten stored conditions among them at tier 2;
# since then a stored f is applied wherever measured, and these numbers are
# data (`BIMODALITY_REPLICATIONS`, and each stored entry's
# `diagnostics["replication"]`), gating nothing. 47, 48, 54 and 55 V carry
# no entry.
#
# The replication numbers are both replications pooled (Matt, 2026-10-27,
# task 130 option A2): task 124's eight post-collision flights per condition
# and task 130's eight re-flown pre-collision ones (four each at 43 V).
# `S_median` and `S_sd` are the median and between-realization sd of the
# whole-flight time-weighted bimodality, `f_w_3200us` the pooled fraction of
# 3200 us windows over the retired ceiling of 1.2, and
# `store_verdict_task70` the verdict task 70 recorded, history only.
_T124 = ("lab record, tasks 124 and 130 (onset-zone licence replication, "
         "both replications pooled), regate-pooled.json")
_REPLICATION_STOCK = {
    "BK-sweep-43V": {"n": 8, "n_task124": 4, "n_task130": 4, "S_median": 1.000,
                     "S_sd": 0.003, "f_w_3200us": 0.125,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-44V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.000,
                     "S_sd": 0.026, "f_w_3200us": 0.153,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-45V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.000,
                     "S_sd": 0.026, "f_w_3200us": 0.146,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-46V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.000,
                     "S_sd": 0.043, "f_w_3200us": 0.153,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-47V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.004,
                     "S_sd": 0.034, "f_w_3200us": 0.208,
                     "store_verdict_task70": "refused"},
    "BK-sweep-48V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.000,
                     "S_sd": 0.049, "f_w_3200us": 0.208,
                     "store_verdict_task70": "refused"},
    "BK-sweep-49V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.025,
                     "S_sd": 0.046, "f_w_3200us": 0.229,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-50V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.065,
                     "S_sd": 0.064, "f_w_3200us": 0.271,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-51V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.071,
                     "S_sd": 0.053, "f_w_3200us": 0.306,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-52V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.074,
                     "S_sd": 0.059, "f_w_3200us": 0.319,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-53V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.066,
                     "S_sd": 0.058, "f_w_3200us": 0.292,
                     "store_verdict_task70": "licensed"},
    "BK-sweep-54V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.112,
                     "S_sd": 0.050, "f_w_3200us": 0.368,
                     "store_verdict_task70": "refused"},
    "BK-sweep-55V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.104,
                     "S_sd": 0.064, "f_w_3200us": 0.361,
                     "store_verdict_task70": "refused"},
    "BK-sweep-65V": {"n": 16, "n_task124": 8, "n_task130": 8, "S_median": 1.154,
                     "S_sd": 0.084, "f_w_3200us": 0.493,
                     "store_verdict_task70": "licensed"},
}

# ---------------------------------------------------------------------------
# The store on the hold region, the geometry of record (lab record, task 171;
# adopted on Addison's and Matt's signatures, 2026-11-30).
#
# The record's 2+ bradykinin axis was re-flown on the hold region (region 5 of
# SLIMPHONY's boards with both junctions, on the board dimensions' half cell),
# at one rotation of region 5's frozen pattern (0) and in its tandem well, with
# the neighbours' waves travelling. Its licences and corrections were re-made
# there by tasks 124/130's protocol, unchanged except the licence's drive axis
# (x: region 5 runs along y). These entries are those measurements.
#
# **The geometry is in the key.** A hold entry's case name is the stock name
# with the prefix `hold-` (`hold-BK-sweep-35V`); a bare name is the stock
# entry, as it always was. There is no module default that changes what a bare
# name means, so every archived reader keeps its meaning and a hold row cannot
# pick up a stock f. `geometry_of(case)` reads the prefix; `pyrometer.mc.
# resolve_tier` refuses a set whose cases span geometries (one table, one
# geometry).
#
# **One rule for f: the mean over both flights wherever a condition has two.**
# Two realizations were flown on the kinetics ladder (10, 15-20 and 23-46 V),
# one elsewhere (`n_realizations`). On every two-flight condition f is measured
# on each realization and stored as their mean, both in
# `diagnostics["realizations"]` (43-46 V: lab record, task 190; 10, 15-20 and
# 23-42 V: lab record, task 234); T_u and omega stay realization 0's. A
# one-flight condition's f is its realization 0's. 39 V's plateau read a
# drive-axis bimodality of 1.23 on realization 0; four replicated 32 ms
# flights read every S 1.000 (lab record, task 177), and its entry carries
# that replication (`BIMODALITY_REPLICATIONS`). 22, 23 and 27-46 V's f sits
# above BAND's ceiling, by up to 3.1 sig_total, and is stored as measured.
# Until lab record, task 230 the retired licence held 43-46 V at tier 2; every entry here is tier 3 now, and
# `diagnostics["legacy_licensed"]` records the retired verdict. Nothing above
# 46 V is re-measured here. Chronological widths: `chronological_width`.
GEOMETRY_PREFIXES = {"stock": "", "hold": "hold-"}
GEOMETRY_DATASET_INFIXES = {"hold": "-hold "}
_T171 = ("lab record, task 171 (hold region, rotation 0, tandem well), "
         "correct-<case>.json")
_T177 = ("lab record, task 177 (hold region, rotation 0, tandem well; licensed by "
         "replication), correct-hold-BK-sweep-39V-r0.json")
_T190 = ("lab record, task 190 (hold region, rotation 0, tandem well; onset zone, "
         "mean of realizations 0 and 1), fzone190.json")
_T234 = ("lab record, task 234 (hold region, rotation 0, tandem well; "
         "mean of realizations 0 and 1), fkin234.json")

# Hold 39 V's replication (lab record, task 177): task 124's rule on 32 ms
# flights at one steady condition (the first 3200 us discarded as a settle
# window, then nine 3200 us windows). `S_median` and `S_sd` are over the fresh
# realizations, `f_w_3200us` the pooled fraction of windows over the retired
# ceiling; `plateaus` are the CLOCK realizations, context only. The 35 V
# control read 0 of 27 windows over on three flights. `legacy_verdict` is the
# retired rule's verdict, history only.
_REPLICATION_HOLD_39V = {
    "legacy_verdict": "licensed", "n": 4, "S_median": 1.000, "S_sd": 0.000,
    "f_w_3200us": 3 / 36, "n_windows_over": 3, "n_windows": 36,
    "window_max": 1.291, "plateaus": {"r0": 1.233, "r1": 1.020},
    "control_35V": {"n": 3, "f_w_3200us": 0.0}}

CORRECTIONS.update({c.case: c for c in [
    Correction(
        "hold-BK-sweep-05V", f=0.02877385344895997,
        sig_stat=0.0003205104372200398, sig_match=0.004351033263517691,
        source=_T171, dataset="BK-hold 5Vgact r0",
        T_u_measured=386.8833618302984, T_u_ci95_measured=0.5972338434879512,
        omega_over_nu_drag=1.1435390153492182,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.003548595982184329,
                     "Q_het_longest_window": 0.0008737646530971419,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-06V", f=0.026608632897540094,
        sig_stat=0.0028146395347699075, sig_match=0.0018381497244394215,
        source=_T171, dataset="BK-hold 6Vgact r0",
        T_u_measured=396.5500557851013, T_u_ci95_measured=0.6170824918236142,
        omega_over_nu_drag=1.1270432369336385,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.0035769737971554595,
                     "Q_het_longest_window": 0.00042534343523226484,
                     "bimodality_time_weighted": 1.0060153913364855,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-07V", f=0.021340844977157766,
        sig_stat=0.001750127576183047, sig_match=0.008188771185435446,
        source=_T171, dataset="BK-hold 7Vgact r0",
        T_u_measured=412.09866334085797, T_u_ci95_measured=0.6398835043093871,
        omega_over_nu_drag=1.0986470961217543,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029034114396885515,
                     "Q_het_longest_window": 0.00043393646760510297,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-08V", f=0.023437210949801324,
        sig_stat=0.0018872177679939317, sig_match=0.0019920403252102516,
        source=_T171, dataset="BK-hold 8Vgact r0",
        T_u_measured=417.7711401289801, T_u_ci95_measured=0.4002475013594506,
        omega_over_nu_drag=1.0879076571815027,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00350016457268644,
                     "Q_het_longest_window": 0.0005454336640233132,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-09V", f=0.028158787669497354,
        sig_stat=0.002249331052770267, sig_match=0.0045284835443461,
        source=_T171, dataset="BK-hold 9Vgact r0",
        T_u_measured=432.2869484682039, T_u_ci95_measured=0.4766785030860285,
        omega_over_nu_drag=1.066575448253969,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.004416830251705452,
                     "Q_het_longest_window": 0.0009445118947907001,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-10V", f=0.028163473163308316,
        sig_stat=0.0012304464578782898, sig_match=0.0024928783593816876,
        source=_T234, dataset="BK-hold 10Vgact r0",
        T_u_measured=441.54094626837843, T_u_ci95_measured=0.5278924113856053,
        omega_over_nu_drag=1.0524783009300906,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004176250696619844,
                     "Q_het_longest_window": 3.5348028679636094e-05,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.027804335740074616, 'sig_stat': 0.0012732075693676168, 'sig_match': 0.004492565604887387, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 441.54094626837843}, 'r1': {'f': 0.028522610586542017, 'sig_stat': 0.0021059288753720825, 'sig_match': 0.0020392904622464143, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 441.67281065407246}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-11V", f=0.021987364863713065,
        sig_stat=0.0007293244889734673, sig_match=0.0032424080539478913,
        source=_T171, dataset="BK-hold 11Vgact r0",
        T_u_measured=453.8737113265453, T_u_ci95_measured=0.6572508803219161,
        omega_over_nu_drag=1.034859855459033,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0033951410363545226,
                     "Q_het_longest_window": -0.00024215720684686812,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-12V", f=0.02614913154099259,
        sig_stat=0.0011711314694320052, sig_match=0.004928988886415334,
        source=_T171, dataset="BK-hold 12Vgact r0",
        T_u_measured=464.77712962115794, T_u_ci95_measured=0.8118233545611558,
        omega_over_nu_drag=1.0186836236957462,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0036484629020570635,
                     "Q_het_longest_window": 0.0008061850209038797,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-13V", f=0.02625989588954285,
        sig_stat=0.0007449905619534053, sig_match=0.005333363134729885,
        source=_T171, dataset="BK-hold 13Vgact r0",
        T_u_measured=476.24149882609265, T_u_ci95_measured=0.4300158488765764,
        omega_over_nu_drag=1.0049829710001146,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003228931747534099,
                     "Q_het_longest_window": 0.00044274168565785576,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-14V", f=0.03004107484401578,
        sig_stat=0.00021103279545960397, sig_match=0.0050282924040714215,
        source=_T171, dataset="BK-hold 14Vgact r0",
        T_u_measured=486.9976693275246, T_u_ci95_measured=0.828250518453377,
        omega_over_nu_drag=0.9918871135065228,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003747020787345913,
                     "Q_het_longest_window": 0.00020264970529632008,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-15V", f=0.026457702923575896,
        sig_stat=0.0007810869620156216, sig_match=0.00261676543016509,
        source=_T234, dataset="BK-hold 15Vgact r0",
        T_u_measured=494.0630324845959, T_u_ci95_measured=0.7615567749302121,
        omega_over_nu_drag=0.9864820982543736,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003514805492092669,
                     "Q_het_longest_window": 0.0005260526873037047,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.02619676621402621, 'sig_stat': 0.0011525794587377005, 'sig_match': 0.0033870886665057047, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 494.0630324845959}, 'r1': {'f': 0.02671863963312558, 'sig_stat': 0.0010544894310608721, 'sig_match': 0.0039553917335321525, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 500.1834324165099}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-16V", f=0.024142771228968313,
        sig_stat=0.0011380667031411276, sig_match=0.004377758175900814,
        source=_T234, dataset="BK-hold 16Vgact r0",
        T_u_measured=505.3888519477409, T_u_ci95_measured=0.7175333236839596,
        omega_over_nu_drag=0.9702387853912576,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0023494989437839293,
                     "Q_het_longest_window": 0.00044333283442877266,
                     "bimodality_time_weighted": 1.0042640788119352,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.023210817653211768, 'sig_stat': 0.0018957300105133478, 'sig_match': 0.006116262239059193, 'bimodality_time_weighted': 1.0042640788119352, 'legacy_plateau_licensed': True, 'T_u_measured': 505.3888519477409}, 'r1': {'f': 0.02507472480472486, 'sig_stat': 0.001259758314294105, 'sig_match': 0.0059813253498085745, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 505.2389549220219}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-17V", f=0.027415200669148897,
        sig_stat=0.0009708445256178195, sig_match=0.003497682007979534,
        source=_T234, dataset="BK-hold 17Vgact r0",
        T_u_measured=519.434156120891, T_u_ci95_measured=0.36700242854659704,
        omega_over_nu_drag=0.9549792004734218,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003942519501679652,
                     "Q_het_longest_window": 0.00041781275810527516,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.027652139686367688, 'sig_stat': 0.001076667027163575, 'sig_match': 0.005413925592926869, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 519.434156120891}, 'r1': {'f': 0.027178261651930106, 'sig_stat': 0.0016158417262551138, 'sig_match': 0.004404539362805605, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 518.4033632067659}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-18V", f=0.029516139697483186,
        sig_stat=0.0008301953838560914, sig_match=0.0030424397641679074,
        source=_T234, dataset="BK-hold 18Vgact r0",
        T_u_measured=530.1237980485068, T_u_ci95_measured=0.6328648075351304,
        omega_over_nu_drag=0.9425534690436813,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003989040253373554,
                     "Q_het_longest_window": 0.000530005119485745,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.02893107114164739, 'sig_stat': 0.000589367018355848, 'sig_match': 0.003977604758957806, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 530.1237980485068}, 'r1': {'f': 0.030101208253318978, 'sig_stat': 0.0015522706011447196, 'sig_match': 0.004453672461661879, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 526.769338539452}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-19V", f=0.0296947208277858,
        sig_stat=0.0006891636848746329, sig_match=0.0028712111855921938,
        source=_T234, dataset="BK-hold 19Vgact r0",
        T_u_measured=539.7858469718554, T_u_ci95_measured=0.7455500690417003,
        omega_over_nu_drag=0.9316303896147734,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003600823550246911,
                     "Q_het_longest_window": 0.0006836792994302041,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03050346433509517, 'sig_stat': 0.0013111163662442016, 'sig_match': 0.0016432468668623249, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 539.7858469718554}, 'r1': {'f': 0.02888597732047643, 'sig_stat': 0.00042515904361371663, 'sig_match': 0.005259172005284275, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 544.578592918053}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-20V", f=0.029190849038069542,
        sig_stat=0.0007037337747676805, sig_match=0.0026241514126749137,
        source=_T234, dataset="BK-hold 20Vgact r0",
        T_u_measured=548.889593496561, T_u_ci95_measured=0.9106447807484639,
        omega_over_nu_drag=0.9242931904205601,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00323237245478562,
                     "Q_het_longest_window": 0.00029718950954625464,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.028756124263728356, 'sig_stat': 0.0011092279103429412, 'sig_match': 0.0022548181518559306, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 548.889593496561}, 'r1': {'f': 0.029625573812410728, 'sig_stat': 0.0008663592476053487, 'sig_match': 0.004658812631017909, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 551.8122152558694}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-21V", f=0.026664513624221536,
        sig_stat=0.0006328795165788559, sig_match=0.00319375050034721,
        source=_T171, dataset="BK-hold 21Vgact r0",
        T_u_measured=558.4653724133583, T_u_ci95_measured=1.0300901212946456,
        omega_over_nu_drag=0.9128373274306982,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0028441080900053635,
                     "Q_het_longest_window": 0.000214697753049774,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-22V", f=0.03341162550555888,
        sig_stat=0.0005738046452800138, sig_match=0.003152368538854519,
        source=_T171, dataset="BK-hold 22Vgact r0",
        T_u_measured=577.9211402621388, T_u_ci95_measured=1.068217041567422,
        omega_over_nu_drag=0.8979546933476557,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004047001881718971,
                     "Q_het_longest_window": 0.0012908187240226743,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-23V", f=0.03212514108229185,
        sig_stat=0.0008007103444729536, sig_match=0.0016128010918452008,
        source=_T234, dataset="BK-hold 23Vgact r0",
        T_u_measured=583.5311232435612, T_u_ci95_measured=0.6369639201037218,
        omega_over_nu_drag=0.8917442338565716,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0031917163100753407,
                     "Q_het_longest_window": -0.00030223605914226416,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.031474620914272354, 'sig_stat': 0.001095215719465892, 'sig_match': 0.0026331338869422347, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 583.5311232435612}, 'r1': {'f': 0.03277566125031134, 'sig_stat': 0.00116835386369832, 'sig_match': 0.0013335701799546708, 'bimodality_time_weighted': 1.0051546391752577, 'legacy_plateau_licensed': True, 'T_u_measured': 583.0997155447127}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.6 sigma (realization 0 by 0.2)"),
    Correction(
        "hold-BK-sweep-24V", f=0.029813216732576964,
        sig_stat=0.0008033339190736558, sig_match=0.0017821241245102803,
        source=_T234, dataset="BK-hold 24Vgact r0",
        T_u_measured=596.2089191141349, T_u_ci95_measured=1.1766287321660216,
        omega_over_nu_drag=0.8830826583530461,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0027632492916317974,
                     "Q_het_longest_window": 0.000314583229663599,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03001216147580287, 'sig_stat': 0.0015291737266490326, 'sig_match': 0.003191171336567661, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 596.2089191141349}, 'r1': {'f': 0.02961427198935106, 'sig_stat': 0.0004929596898969175, 'sig_match': 0.0015368718352179597, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 596.0848024981394}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-25V", f=0.03072209678246697,
        sig_stat=0.0006651576978234521, sig_match=0.001477016065219317,
        source=_T234, dataset="BK-hold 25Vgact r0",
        T_u_measured=609.223989347408, T_u_ci95_measured=0.8439379269624638,
        omega_over_nu_drag=0.8704771691357234,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003051869416315502,
                     "Q_het_longest_window": 0.00017203130473427734,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.030584814305878727, 'sig_stat': 0.0007195153779393467, 'sig_match': 0.00242726351428111, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 609.223989347408}, 'r1': {'f': 0.030859379259055214, 'sig_stat': 0.0011189444458077347, 'sig_match': 0.0016611176196737912, 'bimodality_time_weighted': 1.0124454148471578, 'legacy_plateau_licensed': True, 'T_u_measured': 602.6903585131347}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-26V", f=0.03054306337111469,
        sig_stat=0.0007127968533831015, sig_match=0.001358455584893568,
        source=_T234, dataset="BK-hold 26Vgact r0",
        T_u_measured=609.7711946457277, T_u_ci95_measured=0.6286541005384227,
        omega_over_nu_drag=0.8696403624189474,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002415717515816865,
                     "Q_het_longest_window": 0.00043326371345320616,
                     "bimodality_time_weighted": 1.0003623938703627,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.030536855741995078, 'sig_stat': 0.0011079656107221886, 'sig_match': 0.001453639548630242, 'bimodality_time_weighted': 1.0003623938703627, 'legacy_plateau_licensed': True, 'T_u_measured': 609.7711946457277}, 'r1': {'f': 0.0305492710002343, 'sig_stat': 0.000897067233950951, 'sig_match': 0.0022952961091186083, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 610.2383396341191}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-27V", f=0.03189018611851485,
        sig_stat=0.0008538030149727914, sig_match=0.0014788556767630638,
        source=_T234, dataset="BK-hold 27Vgact r0",
        T_u_measured=627.5576244740737, T_u_ci95_measured=1.392907834293759,
        omega_over_nu_drag=0.856389850373131,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0030118673596821162,
                     "Q_het_longest_window": -0.00033974839135075124,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.032268316526438176, 'sig_stat': 0.0014594202746394994, 'sig_match': 0.002124576937479103, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 627.5576244740737}, 'r1': {'f': 0.03151205571059152, 'sig_stat': 0.0008865725099943506, 'sig_match': 0.0019137133708902767, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 621.9010762288102}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.5 sigma (realization 0 by 0.5)"),
    Correction(
        "hold-BK-sweep-28V", f=0.03295787154894899,
        sig_stat=0.0005101444098366311, sig_match=0.0025400696901438516,
        source=_T234, dataset="BK-hold 28Vgact r0",
        T_u_measured=635.6684009466347, T_u_ci95_measured=0.9574610824056108,
        omega_over_nu_drag=0.8497103384911836,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0022445137758293518,
                     "Q_het_longest_window": 0.00024353012131686,
                     "bimodality_time_weighted": 1.0089491405280844,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03272038415305947, 'sig_stat': 0.0009448236497338346, 'sig_match': 0.0029676146383454754, 'bimodality_time_weighted': 1.0089491405280844, 'legacy_plateau_licensed': True, 'T_u_measured': 635.6684009466347}, 'r1': {'f': 0.03319535894483851, 'sig_stat': 0.0003850942046485442, 'sig_match': 0.004095787888624367, 'bimodality_time_weighted': 1.0074393309732734, 'legacy_plateau_licensed': True, 'T_u_measured': 638.5499609815344}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.8 sigma (realization 0 by 0.6)"),
    Correction(
        "hold-BK-sweep-29V", f=0.03255426125543796,
        sig_stat=0.0006945229215721036, sig_match=0.0016097261907418402,
        source=_T234, dataset="BK-hold 29Vgact r0",
        T_u_measured=651.4464847113692, T_u_ci95_measured=0.5146139282908292,
        omega_over_nu_drag=0.8380274998226187,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0023081892067145712,
                     "Q_het_longest_window": -1.0442943973303607e-05,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03290966866877331, 'sig_stat': 0.0013397066389443134, 'sig_match': 0.0029755091227407775, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 651.4464847113692}, 'r1': {'f': 0.032198853842102616, 'sig_stat': 0.0003669257089994274, 'sig_match': 0.0010029762605926725, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 642.4297572284531}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.9 sigma (realization 0 by 0.6)"),
    Correction(
        "hold-BK-sweep-30V", f=0.03248547898095506,
        sig_stat=0.0007171719884078292, sig_match=0.0020989530212159255,
        source=_T234, dataset="BK-hold 30Vgact r0",
        T_u_measured=662.4583381829983, T_u_ci95_measured=0.6862498668293011,
        omega_over_nu_drag=0.8290482467539041,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002825299319512202,
                     "Q_het_longest_window": 0.00041837888117145136,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03376006725785045, 'sig_stat': 0.000642953544704407, 'sig_match': 0.002521136019957176, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 662.4583381829983}, 'r1': {'f': 0.031210890704059666, 'sig_stat': 0.001282167455202087, 'sig_match': 0.0021835721209897546, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 664.8039766127516}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.7 sigma (realization 0 by 1.1)"),
    Correction(
        "hold-BK-sweep-31V", f=0.032636734052077426,
        sig_stat=0.000470745719236465, sig_match=0.0011921457322667493,
        source=_T234, dataset="BK-hold 31Vgact r0",
        T_u_measured=664.5717418748858, T_u_ci95_measured=0.7269573709984695,
        omega_over_nu_drag=0.8275164906379291,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002329742063034346,
                     "Q_het_longest_window": 0.00039957751469905006,
                     "bimodality_time_weighted": 1.1524233049755055,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.0323461993936945, 'sig_stat': 0.0005239564869509462, 'sig_match': 0.002104766345239426, 'bimodality_time_weighted': 1.1524233049755055, 'legacy_plateau_licensed': True, 'T_u_measured': 664.5717418748858}, 'r1': {'f': 0.032927268710460346, 'sig_stat': 0.0007822248580170856, 'sig_match': 0.000957686205867056, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 669.9606111211972}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 1.3 sigma (realization 0 by 0.6)"),
    Correction(
        "hold-BK-sweep-32V", f=0.034387328769769715,
        sig_stat=0.0006024264533624703, sig_match=0.0017035768224695738,
        source=_T234, dataset="BK-hold 32Vgact r0",
        T_u_measured=682.4414854113521, T_u_ci95_measured=0.9732674405536607,
        omega_over_nu_drag=0.8165004315346375,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003432587039595769,
                     "Q_het_longest_window": 0.0009642050497963889,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03407646167533389, 'sig_stat': 0.0005016049884025596, 'sig_match': 0.0026861656190157613, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 682.4414854113521}, 'r1': {'f': 0.03469819586420555, 'sig_stat': 0.0010954738529299576, 'sig_match': 0.0020016635146367363, 'bimodality_time_weighted': 1.014928723762484, 'legacy_plateau_licensed': True, 'T_u_measured': 677.1059909197476}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 1.9 sigma (realization 0 by 1.1)"),
    Correction(
        "hold-BK-sweep-33V", f=0.03467844916106122,
        sig_stat=0.0006178424735864019, sig_match=0.0015883729892378344,
        source=_T234, dataset="BK-hold 33Vgact r0",
        T_u_measured=694.3945351506762, T_u_ci95_measured=0.8955295251083489,
        omega_over_nu_drag=0.8094990919243695,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002250102968497524,
                     "Q_het_longest_window": 0.0003436873009968604,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03416596474697209, 'sig_stat': 0.00048410396029483367, 'sig_match': 0.0017989410142833853, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 694.3945351506762}, 'r1': {'f': 0.03519093357515035, 'sig_stat': 0.0011369083711083815, 'sig_match': 0.0024093495263562896, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 694.579537697998}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 2.2 sigma (realization 0 by 1.7)"),
    Correction(
        "hold-BK-sweep-34V", f=0.0342233457601446,
        sig_stat=0.0005194107334765571, sig_match=0.002095734032946895,
        source=_T234, dataset="BK-hold 34Vgact r0",
        T_u_measured=707.6211646744496, T_u_ci95_measured=1.2824818578018646,
        omega_over_nu_drag=0.7984631272746475,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0035176859760822454,
                     "Q_het_longest_window": 0.000940034105529667,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03532150427768713, 'sig_stat': 0.0004255884116302573, 'sig_match': 0.0033601829820319408, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 707.6211646744496}, 'r1': {'f': 0.03312518724260208, 'sig_stat': 0.0009476415694178126, 'sig_match': 0.0012057223378811475, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 706.4717888906202}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 1.5 sigma (realization 0 by 1.3)"),
    Correction(
        "hold-BK-sweep-35V", f=0.033585829626013114,
        sig_stat=0.000673513628044555, sig_match=0.001590210929305706,
        source=_T234, dataset="BK-hold 35Vgact r0",
        T_u_measured=714.2376282970839, T_u_ci95_measured=0.7198572881693505,
        omega_over_nu_drag=0.7954714459690105,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00233207814859977,
                     "Q_het_longest_window": -0.0001646431386685623,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03305195827821703, 'sig_stat': 0.0006447610140721597, 'sig_match': 0.001682397088435221, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 714.2376282970839}, 'r1': {'f': 0.034119700973809196, 'sig_stat': 0.0011826942391757885, 'sig_match': 0.0024788200361396825, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 719.7265999790343}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 1.5 sigma (realization 0 by 1.1)"),
    Correction(
        "hold-BK-sweep-36V", f=0.03422374630544569,
        sig_stat=0.0008147254385048853, sig_match=0.0013320639928263518,
        source=_T234, dataset="BK-hold 36Vgact r0",
        T_u_measured=731.6260832173965, T_u_ci95_measured=0.5682941651117098,
        omega_over_nu_drag=0.7855438173807356,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004170885190593864,
                     "Q_het_longest_window": 0.0005672593159619598,
                     "bimodality_time_weighted": 1.0026694349695982,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03440078346605029, 'sig_stat': 0.0015765944942865797, 'sig_match': 0.0021371573198093676, 'bimodality_time_weighted': 1.0026694349695982, 'legacy_plateau_licensed': True, 'T_u_measured': 731.6260832173965}, 'r1': {'f': 0.034046709144841085, 'sig_stat': 0.0004116551483622598, 'sig_match': 0.001550731404655046, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 725.9779234235572}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 2.1 sigma (realization 0 by 1.3)"),
    Correction(
        "hold-BK-sweep-37V", f=0.035393763678291446,
        sig_stat=0.0007317025483898408, sig_match=0.0013494859802111808,
        source=_T234, dataset="BK-hold 37Vgact r0",
        T_u_measured=739.2583223975269, T_u_ci95_measured=0.8468673505806443,
        omega_over_nu_drag=0.7809492983414507,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0022380197864129334,
                     "Q_het_longest_window": -9.307161699774678e-06,
                     "bimodality_time_weighted": 1.011545423413721,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03507744161142464, 'sig_stat': 0.000458870849393684, 'sig_match': 0.0018498862818650754, 'bimodality_time_weighted': 1.011545423413721, 'legacy_plateau_licensed': True, 'T_u_measured': 739.2583223975269}, 'r1': {'f': 0.03571008574515825, 'sig_stat': 0.001389601389196725, 'sig_match': 0.0018606804635310126, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 730.0367622978157}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 2.9 sigma (realization 0 by 2.1)"),
    Correction(
        "hold-BK-sweep-38V", f=0.034519925162626405,
        sig_stat=0.0004208618615474095, sig_match=0.0018420314372972198,
        source=_T234, dataset="BK-hold 38Vgact r0",
        T_u_measured=747.67629873114, T_u_ci95_measured=0.8822197475312511,
        omega_over_nu_drag=0.7783114203572398,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0025536050136273645,
                     "Q_het_longest_window": 0.0001880264778927256,
                     "bimodality_time_weighted": 1.0016021214297555,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03382837793787657, 'sig_stat': 0.0007329541168373347, 'sig_match': 0.0016693003432151523, 'bimodality_time_weighted': 1.0016021214297555, 'legacy_plateau_licensed': True, 'T_u_measured': 747.67629873114}, 'r1': {'f': 0.035211472387376236, 'sig_stat': 0.000413856362318868, 'sig_match': 0.002978725460976562, 'bimodality_time_weighted': 1.1807251787635333, 'legacy_plateau_licensed': True, 'T_u_measured': 748.7429936587264}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 1.9 sigma (realization 0 by 1.6)"),
    Correction(
        "hold-BK-sweep-39V", f=0.03494465889794947,
        sig_stat=0.00027454403378541256, sig_match=0.0013068511394814263,
        source=_T234, dataset="BK-hold 39Vgact r0",
        T_u_measured=759.979293144988, T_u_ci95_measured=1.4524509386998121,
        omega_over_nu_drag=0.7697937949555628,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.001851773050882401,
                     "Q_het_longest_window": 0.0004981304502102482,
                     "bimodality_time_weighted": 1.232530673840299,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03503659124361024, 'sig_stat': 0.000282521491078457, 'sig_match': 0.0017837392865450172, 'bimodality_time_weighted': 1.232530673840299, 'legacy_plateau_licensed': False, 'T_u_measured': 759.979293144988}, 'r1': {'f': 0.0348527265522887, 'sig_stat': 0.00047082832649222406, 'sig_match': 0.0019015539792434806, 'bimodality_time_weighted': 1.0202267054908487, 'legacy_plateau_licensed': True, 'T_u_measured': 763.6218399317057}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; realization 0's f is task 177's, measured on the replicated condition; "
             "replicated: four 32 ms steady flights, every S 1.000, 3 of 36 windows "
             "over (its own plateau read 1.23 here; realization 1 read 1.02); "
             "f stored as measured: the mean above BAND's ceiling by 3.0 sigma (realization 0 by 2.2)"),
    Correction(
        "hold-BK-sweep-40V", f=0.034590036003113514,
        sig_stat=0.00020183958984909835, sig_match=0.0017150388870524939,
        source=_T234, dataset="BK-hold 40Vgact r0",
        T_u_measured=769.8748037887475, T_u_ci95_measured=1.1443271539953634,
        omega_over_nu_drag=0.7650504473192294,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002559476648312171,
                     "Q_het_longest_window": -0.0001397103137103711,
                     "bimodality_time_weighted": 1.1248355066395535,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03470765460616556, 'sig_stat': 0.00021506413632362025, 'sig_match': 0.0029246622677260117, 'bimodality_time_weighted': 1.1248355066395535, 'legacy_plateau_licensed': True, 'T_u_measured': 769.8748037887475}, 'r1': {'f': 0.03447241740006146, 'sig_stat': 0.00034162010682801486, 'sig_match': 0.0017766394155858158, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 772.2936497114677}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 2.1 sigma (realization 0 by 1.3)"),
    Correction(
        "hold-BK-sweep-41V", f=0.03618911825411562,
        sig_stat=0.00025202566882365544, sig_match=0.0016351346590874228,
        source=_T234, dataset="BK-hold 41Vgact r0",
        T_u_measured=792.1826434351661, T_u_ci95_measured=0.7834770641201152,
        omega_over_nu_drag=0.7538621969217943,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0020994776578278644,
                     "Q_het_longest_window": 0.0004225349607449177,
                     "bimodality_time_weighted": 1.0053968411150171,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03647739542174858, 'sig_stat': 0.00023389493870466, 'sig_match': 0.0021802768811546094, 'bimodality_time_weighted': 1.0053968411150171, 'legacy_plateau_licensed': True, 'T_u_measured': 792.1826434351661}, 'r1': {'f': 0.03590084108648265, 'sig_stat': 0.00044649849790608114, 'sig_match': 0.002368256580986223, 'bimodality_time_weighted': 1.1843561827139468, 'legacy_plateau_licensed': True, 'T_u_measured': 780.1904766377551}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 3.1 sigma (realization 0 by 2.5)"),
    Correction(
        "hold-BK-sweep-42V", f=0.03673086836372011,
        sig_stat=0.0006575559012624757, sig_match=0.0026714813584562775,
        source=_T234, dataset="BK-hold 42Vgact r0",
        T_u_measured=798.4421948006119, T_u_ci95_measured=0.738643971081252,
        omega_over_nu_drag=0.7506198404913951,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029498156660089543,
                     "Q_het_longest_window": 0.00034859445249449384,
                     "bimodality_time_weighted": 1.0,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03639793081308382, 'sig_stat': 0.00025412408923696325, 'sig_match': 0.0032644126507553224, 'bimodality_time_weighted': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 798.4421948006119}, 'r1': {'f': 0.0370638059143564, 'sig_stat': 0.0012903255404780262, 'sig_match': 0.004177016996543278, 'bimodality_time_weighted': 1.0247242086590165, 'legacy_plateau_licensed': True, 'T_u_measured': 795.6398772087684}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 2.1 sigma (realization 0 by 1.6)"),
    Correction(
        "hold-BK-sweep-43V", f=0.03648117568087593,
        sig_stat=0.0003720639307382762, sig_match=0.002151309200387977,
        source=_T190, dataset="BK-hold 43Vgact r0",
        T_u_measured=814.7977119225493, T_u_ci95_measured=1.295218410688522,
        omega_over_nu_drag=0.7417905295034054,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.0025901736428086647,
                     "Q_het_longest_window": 0.0001304933759726091,
                     "bimodality_time_weighted": 1.0201187967043497,
                     "time_weighted_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03682867088624254, 'sig_stat': 0.0004670606227870359, 'sig_match': 0.003992749305799466, 'bimodality_time_weighted': 1.0201187967043497, 'legacy_plateau_licensed': True, 'T_u_measured': 814.7977119225493}, 'r1': {'f': 0.03613368047550933, 'sig_stat': 0.0005792932321954515, 'sig_match': 0.0014448067042765937, 'bimodality_time_weighted': 1.1376440074793444, 'legacy_plateau_licensed': True, 'T_u_measured': 805.7943856646295}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-44V", f=0.036226067101683176,
        sig_stat=0.00027069723590670864, sig_match=0.001972113425807445,
        source=_T190, dataset="BK-hold 44Vgact r0",
        T_u_measured=826.6077356768534, T_u_ci95_measured=0.6795200028163875,
        omega_over_nu_drag=0.7370590864475173,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.0023787683978496346,
                     "Q_het_longest_window": 0.00012572483284352713,
                     "bimodality_time_weighted": 1.02076945900505,
                     "time_weighted_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03710106153042927, 'sig_stat': 0.00018373253734445242, 'sig_match': 0.0024464279472275565, 'bimodality_time_weighted': 1.02076945900505, 'legacy_plateau_licensed': True, 'T_u_measured': 826.6077356768534}, 'r1': {'f': 0.035351072672937085, 'sig_stat': 0.0005092644979095818, 'sig_match': 0.002551363312951935, 'bimodality_time_weighted': 1.203317147001331, 'legacy_plateau_licensed': False, 'T_u_measured': 818.2157893232691}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-45V", f=0.036886530660679595,
        sig_stat=0.0004856793556945357, sig_match=0.002253952334115397,
        source=_T190, dataset="BK-hold 45Vgact r0",
        T_u_measured=827.1415276260046, T_u_ci95_measured=0.48437745647771985,
        omega_over_nu_drag=0.7361989232667676,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.002283262495817024,
                     "Q_het_longest_window": 0.0005858018801777756,
                     "bimodality_time_weighted": 1.1451394862971611,
                     "time_weighted_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.0373317919815731, 'sig_stat': 0.0008850216563193928, 'sig_match': 0.0035805843635720136, 'bimodality_time_weighted': 1.1451394862971611, 'legacy_plateau_licensed': True, 'T_u_measured': 827.1415276260046}, 'r1': {'f': 0.03644126933978609, 'sig_stat': 0.0004003428705960879, 'sig_match': 0.0025899014532729395, 'bimodality_time_weighted': 1.0187171398527868, 'legacy_plateau_licensed': True, 'T_u_measured': 833.4840371558615}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-46V", f=0.03715456915212599,
        sig_stat=0.00040561719070443433, sig_match=0.0026074508527995297,
        source=_T190, dataset="BK-hold 46Vgact r0",
        T_u_measured=847.1769987927519, T_u_ci95_measured=0.8407509972894347,
        omega_over_nu_drag=0.7275317945317777,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.002505327009658347,
                     "Q_het_longest_window": 0.0009118703480023403,
                     "bimodality_time_weighted": 1.0039339907014764,
                     "time_weighted_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.036912118160576934, 'sig_stat': 0.0007855982376284357, 'sig_match': 0.003493413501193999, 'bimodality_time_weighted': 1.0039339907014764, 'legacy_plateau_licensed': True, 'T_u_measured': 847.1769987927519}, 'r1': {'f': 0.03739702014367505, 'sig_stat': 0.00020232802726000574, 'sig_match': 0.003841371106196716, 'bimodality_time_weighted': 1.093529151943469, 'legacy_plateau_licensed': True, 'T_u_measured': 843.9069973330701}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
]})

# Replicated drive-axis bimodality readings (lab record, tasks 124, 130 and
# 177): the 14 stock onset-zone volts and hold 39 V, every number as
# measured, gating nothing since lab record, task 230. A stored entry carries
# its volt's block under `diagnostics["replication"]`; 47, 48, 54 and 55 V
# have no entry to carry it, which is why the table is kept.
BIMODALITY_REPLICATIONS = {k: dict(v, source=_T124)
                           for k, v in _REPLICATION_STOCK.items()}
BIMODALITY_REPLICATIONS["hold-BK-sweep-39V"] = dict(_REPLICATION_HOLD_39V,
                                                    source=_T177)
for _key, _rep in BIMODALITY_REPLICATIONS.items():
    if _key in CORRECTIONS:
        CORRECTIONS[_key].diagnostics["replication"] = dict(_rep)

# The retired licence's verdict on each stored entry, as of lab record, task
# 230: history, read by nothing in this package. The 14 it refused are the
# ten stock onset-zone entries and hold 43-46 V.
LEGACY_UNLICENSED = (
    "BK-sweep-43V", "BK-sweep-44V", "BK-sweep-45V", "BK-sweep-46V",
    "BK-sweep-49V", "BK-sweep-50V", "BK-sweep-51V", "BK-sweep-52V",
    "BK-sweep-53V", "BK-sweep-65V", "hold-BK-sweep-43V", "hold-BK-sweep-44V",
    "hold-BK-sweep-45V", "hold-BK-sweep-46V")
for _key, _corr in CORRECTIONS.items():
    _corr.diagnostics["legacy_licensed"] = _key not in LEGACY_UNLICENSED
del _key, _rep, _corr

# 6+ ubiquitin on the hold region (lab record, task 206; registered by lab
# record, task 231, on task 230's ruling). Eight guards, 5-40 V in 5 V steps,
# one realization each (`UBQ-hold <g>Vgact r0`), measured by the store's
# protocol (`measure_correction`, the `tone` drive model) on each flight's own
# plateau: `f` and `sig_match` are the `tone` arm's, and `sig_stat` is floored
# at 0.00123/sqrt(3) = 0.00071 (the pooled `tone` seed sd over three seeds,
# task 206's floor), which lifts 15, 20, 30 and 40 V. `T_u_measured` is the
# plateau's tier-2 estimate the measurement was driven from (lab record, task
# 171), with no interval recorded. `diagnostics["tone_minus_ou"]` is the
# signed model-class term, `f` under the `tone` drive model minus `f` under
# the `ou` model on the same plateau: +0.0006 to +0.0019 here. The drive-axis
# bimodality reads 2.49-3.03 on every one of them (the ion's coherent drive,
# not a mixture), which the retired licence refused, so `legacy_licensed` is
# False on all eight: none was ever a licensed entry. Caveats, in each note:
# the tandem well is a modelling choice for this ion; one realization per
# guard; 35 V reads 1.8 `sig_total` above its neighbour on the B2 board
# geometry at the same guard (seven of eight agree within 1.0).
#
# Ion is part of the key, as geometry is: `ion_of(case)` reads it and
# `measured_cases(..., ion=)` filters on it, its default the 2+ bradykinin
# axis every reader before lab record, task 231 meant.
_T206 = ("lab record, task 206 (hold region, rotation 0, tandem well; tone arm, "
         "sig_stat floored at 0.00071), f206.json hold:ubq-g<NN>-r0")
_UBQ_NOTE = ("6+ ubiquitin: the tandem well is a modelling choice for this ion; "
             "one realization per guard (lab record, task 206)")
_UBQ_NOTE_35V = (_UBQ_NOTE + "; reads +1.8 sig_total above the B2 board "
                 "geometry's f at 35 V, the one guard of eight that does not agree")

CORRECTIONS.update({c.case: c for c in [
    Correction(
        "hold-UBQ-sweep-05V", f=0.016617143441499272,
        sig_stat=0.000731927207009393, sig_match=0.002443730723647746,
        source=_T206, dataset="UBQ-hold 5Vgact r0",
        T_u_measured=364.0636740098732, T_u_ci95_measured=None,
        omega_over_nu_drag=2.6724337133220066,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00015886974549019018,
                     "Q_het_longest_window": 3.380448297712769e-05,
                     "bimodality_time_weighted": 2.4917163684559416,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.002290594991483272},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-10V", f=0.019800384059593293,
        sig_stat=0.0012757021176251194, sig_match=0.002000584384477852,
        source=_T206, dataset="UBQ-hold 10Vgact r0",
        T_u_measured=387.82981228676607, T_u_ci95_measured=None,
        omega_over_nu_drag=2.561593540284266,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00015514937959279281,
                     "Q_het_longest_window": 1.7511622323991353e-05,
                     "bimodality_time_weighted": 2.644598219492303,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": -0.0012764080178108948},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-15V", f=0.02030671368261503,
        sig_stat=0.0007101408311032397, sig_match=0.0017545436327057644,
        source=_T206, dataset="UBQ-hold 15Vgact r0",
        T_u_measured=411.6259183551654, T_u_ci95_measured=None,
        omega_over_nu_drag=2.468427115338102,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0001666871340749278,
                     "Q_het_longest_window": 6.9655973501251015e-06,
                     "bimodality_time_weighted": 2.717904454535219,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 4.988259984588586e-05},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-20V", f=0.02353040690946732,
        sig_stat=0.0007101408311032397, sig_match=0.002235135373686639,
        source=_T206, dataset="UBQ-hold 20Vgact r0",
        T_u_measured=438.0035080136032, T_u_ci95_measured=None,
        omega_over_nu_drag=2.37453204195773,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00010952647594913561,
                     "Q_het_longest_window": 7.489832564965401e-06,
                     "bimodality_time_weighted": 2.82148040638605,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0004547346487548225},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-25V", f=0.025401393824559512,
        sig_stat=0.000819270387482224, sig_match=0.0011228151401353546,
        source=_T206, dataset="UBQ-hold 25Vgact r0",
        T_u_measured=465.0304211269137, T_u_ci95_measured=None,
        omega_over_nu_drag=2.2887591211702474,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00016084603999060626,
                     "Q_het_longest_window": 3.0097817639603708e-05,
                     "bimodality_time_weighted": 2.8849329952915768,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.002193495990604772},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-30V", f=0.02770145500078629,
        sig_stat=0.0007101408311032397, sig_match=0.0013310570716270624,
        source=_T206, dataset="UBQ-hold 30Vgact r0",
        T_u_measured=492.85093736060765, T_u_ci95_measured=None,
        omega_over_nu_drag=2.209703886442094,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00012212486585592487,
                     "Q_het_longest_window": 1.2343768328250564e-05,
                     "bimodality_time_weighted": 2.9861165919282664,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0002869233170031127},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-35V", f=0.02986397442483139,
        sig_stat=0.0007101408311032397, sig_match=0.0011205012898406594,
        source=_T206, dataset="UBQ-hold 35Vgact r0",
        T_u_measured=526.5699904150813, T_u_ci95_measured=None,
        omega_over_nu_drag=2.1236619814582083,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0001167254137160382,
                     "Q_het_longest_window": 3.437675389475104e-05,
                     "bimodality_time_weighted": 2.943927139264568,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0010278964397458894},
        note=_UBQ_NOTE_35V),
    Correction(
        "hold-UBQ-sweep-40V", f=0.029909564760132488,
        sig_stat=0.0007101408311032397, sig_match=0.0013619683016331016,
        source=_T206, dataset="UBQ-hold 40Vgact r0",
        T_u_measured=564.0552552527353, T_u_ci95_measured=None,
        omega_over_nu_drag=2.039858733601287,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00014261156049555048,
                     "Q_het_longest_window": -8.865914084663258e-06,
                     "bimodality_time_weighted": 3.0309083681176836,
                     "time_weighted_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0007470196958068581},
        note=_UBQ_NOTE),
]})
for _corr in CORRECTIONS.values():
    if _corr.case.startswith("hold-UBQ-"):
        _corr.diagnostics["legacy_licensed"] = False
del _corr


def geometry_of(case):
    """The geometry a case name belongs to: `"hold"` for a hold name, else `"stock"`.

    Accepts a `Correction` too. A store name's prefix is the rule
    (`GEOMETRY_PREFIXES`); a `pyrometer.data` key carries the geometry as an
    infix instead (`"BK-hold 35Vgact r1"`, `GEOMETRY_DATASET_INFIXES`), so both
    forms a caller may pass are read the same way.
    """
    name = case.case if isinstance(case, Correction) else str(case)
    for geom, prefix in GEOMETRY_PREFIXES.items():
        if prefix and name.startswith(prefix):
            return geom
    for geom, infix in GEOMETRY_DATASET_INFIXES.items():
        if infix in name:
            return geom
    return "stock"


# The ions the store holds, by the code their case names carry after the
# geometry prefix (`BK-sweep-35V`, `hold-UBQ-sweep-25V`).
ION_CODES = {"BK": "bradykinin 2+", "UBQ": "ubiquitin 6+"}


def ion_of(case):
    """The ion code a store case name carries: `"BK"` or `"UBQ"` (`ION_CODES`).

    Accepts a `Correction` too. The geometry prefix is skipped, so
    `ion_of("hold-UBQ-sweep-25V") == "UBQ"`. A name with no known code
    raises `ValueError`.
    """
    name = case.case if isinstance(case, Correction) else str(case)
    for prefix in GEOMETRY_PREFIXES.values():
        if prefix and name.startswith(prefix):
            name = name[len(prefix):]
            break
    code = name.split("-", 1)[0]
    if code not in ION_CODES:
        raise ValueError("no ion code in case name {!r}; have {}".format(
            case, sorted(ION_CODES)))
    return code

# The pooled fallback the band represents, for conditions with no measurement
# of their own: quoted as a *systematic* on tier 2, never applied as a
# correction (that is precisely the tier-2/tier-3 distinction).
BAND = (0.015, 0.031)
BAND_NOTE = ("+1.5 to +3.1 % of the excess temperature, measured on coherent "
             "and Boltzmann-type synthetic conditions at 485 K driving "
             "(lab record, task 15). Reads -3.0 % on a CV=0.30 mixture and "
             "rises to +10-11 % on the DC drift arm near its 1050 K ceiling "
             "(lab record, task 25), so it is not a universal band. On the "
             "published N2 pseudo-atom fit (`CORRECTIONS_FIT`); the fit of "
             "April 2025 read +2.3 to +4.7 %.")


def correction(case, default=None):
    """The stored `Correction` for a case name, or `default` if unmeasured.

    Accepts either a benchmark case name or the dataset key an entry records,
    so a caller working from `pyrometer.data` need not know the case name. A
    hold-region dataset key names a realization (`"BK-hold 35Vgact r1"`); the
    condition's entry was measured on realization 0, so any realization's key
    finds it. In the onset zone (43-46 V) the entry is the mean of both
    realizations (lab record, task 190); either realization's key finds it.
    """
    if case in CORRECTIONS:
        return CORRECTIONS[case]
    keys = {case}
    if isinstance(case, str) and case.startswith("BK-hold "):
        keys.add(case.rsplit(" r", 1)[0] + " r0")
    for c in CORRECTIONS.values():
        if c.dataset is not None and c.dataset in keys:
            return c
    return default


def measured_cases(geometry="stock", ion="BK"):
    """Case names with a measured correction on one geometry and ion: what tier 3 can reach.

    `geometry` is a key of `GEOMETRY_PREFIXES`. `"stock"` is the store's bare
    names; `"hold"` is the `hold-` names (lab record, task 171). One call
    never returns both, because no table holds both.

    `ion` is a key of `ION_CODES`, or None for every ion. The default is
    `"BK"`, the 2+ bradykinin axis, so a reader written before 6+ ubiquitin
    entered the store (lab record, task 231) is never handed one;
    `measured_cases("hold", ion="UBQ")` is the eight ubiquitin guards.

    Every stored `f` is here: measured means applied (lab record, task 230).
    """
    if geometry not in GEOMETRY_PREFIXES:
        raise ValueError("unknown geometry {!r}; have {}".format(
            geometry, sorted(GEOMETRY_PREFIXES)))
    if ion is not None and ion not in ION_CODES:
        raise ValueError("unknown ion {!r}; have {} or None".format(
            ion, sorted(ION_CODES)))
    return tuple(sorted(k for k in CORRECTIONS if geometry_of(k) == geometry
                        and (ion is None or ion_of(k) == ion)))


# ---------------------------------------------------------------------------
# The chronological-width store (lab record, task 125).
#
# `sig_ratio` as every exogenous report gives it is the width of the internal
# energy under *independently resampled* driving -- the resampled width. It reads
# 1.00 by construction wherever the driving pool's shape is reproducible, and
# the width licence certifies it. The width the ion has under its own
# chronological driving is a different quantity. It was measured with an
# instrument that is SIMION's own hard-sphere dynamics in the workbench's
# potential arrays with this pipeline's internal update carried in time (the
# time-weighted-pool, plain-partner convention, fired at the condition's own
# rate on each ion's current velocity; the stepper's headline kernel cannot hold a
# trapped ion). It has no knob: its recorded-rule pool lands within 5.6 K of
# every licence row's T_cm. On the same pools the exogenous estimator and
# a shuffled-ordering control read 0.97-1.00, so the per-ion ordering of the
# driving is the whole effect, and it is present at 5 V as at 55 V.
#
# `width` is sigma_u / sigma_B at the raw mean (`mc.steady_state_report`'s
# convention); `unc` is the three-seed SE in quadrature with the rung spread
# (collision rate x0.7 / x1.15, span x2, four Verlet sub-steps; a rung that
# loses ions is excluded, so an entry whose every rung lost ions carries the
# seed SE alone). `resampled` is the exogenous estimator on the run's own time-weighted
# pool, `shuffled` the i.i.d. limit on the same machinery. An entry is
# `accepted` when at most 0.5 % of ions reached an electrode in 2 ms, the
# shuffled control is within 1 +/- 0.03, and the pooled-reference gates on
# shape and position pass; otherwise it carries a `floor` (every valid rung
# above the canonical band by 2 sigma). The reported temperatures and the
# corrections above do not move with any of this: the ordering shifts the
# mean by 0.3-0.8 % of the excess temperature.
#
# `time_stream` (lab record, task 138): on the five conditions of the task 134
# pilot, the same quantity read off a flight's time stream by
# `timeseries.chronological_width_report(timestep=...)` -- the exogenous update
# fired at the file's own rate on the time-sampled velocity, 256 replicas
# sharing one ion's drive, pooled time-uniformly over the 6300-9500 us
# plateau -- as the mean over the pilot's flights with its across-flight SE.
# It reproduces the task 125 instrument inside that instrument's uncertainty
# at every accepted condition (1.713 against 1.695 +/- 0.125 at 15 V, 1.943
# against 1.939 +/- 0.201 at 35 V, 2.099 against 2.069 +/- 0.25 at 50 V,
# 1.548 against 1.546 +/- 0.206 for ubiquitin at 25 V), and at 70 V, where
# task 125 holds only a floor, reads 2.570 against its 2.575 reading. The
# collision stream driven one update per collision record
# (`collision_one_update_per_row`) reads 0.04-0.12 wider: the rate-weighted
# drive. Where a record has no `time_stream`, no pilot flight exists at the
# condition; the time stream is the natural input to this quantity, and a
# file of record with a companion would carry its own reading.
#
# `hold-` entries (lab record, task 176): the same protocol, unchanged in every
# number, on the hold region (rotation 0, the neighbours travelling, the lateral
# axis x), referenced to the hold flights. Eight cases: the licensed arm, the
# resting condition and ubiquitin's three. All eight are accepted, and each
# agrees with its stock entry, z -0.14 to +0.05. Task 190 added every other
# rung of the 2+ bradykinin kinetics ladder (20, 23-46 V): 19 at realization 0
# and, at 43-46 V, the mean of realizations 0 and 1 with the larger
# single-flight bar (the rate rungs, which set it, are common-mode between
# flights), both flights in `realizations`. All 27 runs accepted; the four zone
# entries agree with stock, z +0.04 to +0.06. A bare name is the stock entry.
# The hold entries carry no `time_stream`, since no hold pilot flight exists.
CHRONOLOGICAL_WIDTH_SOURCE = ("lab record, task 125 (chronological width in the file's own "
                        "field), results.json; hold- entries lab record, tasks "
                        "176 and 190")
CHRONOLOGICAL_WIDTH_NOTE = ("sigma_u/sigma_B under each ion's own chronological driving, "
                      "SIMION's dynamics in the workbench's field with the "
                      "exogenous update carried in time; the exogenous "
                      "sig_ratio is the resampled width, 1.00 by construction")
CHRONOLOGICAL_WIDTHS = {
    "BK-sweep-05V": {"width": 1.453, "unc": 0.065, "resampled": 1.0, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "BK-sweep-15V": {"width": 1.731, "unc": 0.129, "resampled": 1.005, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "time_stream": {"width": 1.752, "unc": 0.007, "n_flights": 18, "collision_one_update_per_row": 1.872, "source": "lab record, tasks 138 and 241"}},
    "BK-sweep-25V": {"width": 1.888, "unc": 0.178, "resampled": 0.992, "shuffled": 0.995, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "BK-sweep-35V": {"width": 1.997, "unc": 0.207, "resampled": 0.993, "shuffled": 0.991, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "time_stream": {"width": 2.002, "unc": 0.009, "n_flights": 24, "collision_one_update_per_row": 2.117, "source": "lab record, tasks 138 and 241"}},
    "BK-sweep-43V": {"width": 2.064, "unc": 0.229, "resampled": 0.987, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-44V": {"width": 2.072, "unc": 0.232, "resampled": 0.991, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-45V": {"width": 2.085, "unc": 0.236, "resampled": 0.979, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-46V": {"width": 2.091, "unc": 0.237, "resampled": 0.988, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-47V": {"width": 2.098, "unc": 0.246, "resampled": 0.98, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-48V": {"width": 2.112, "unc": 0.248, "resampled": 0.996, "shuffled": 0.984, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-49V": {"width": 2.123, "unc": 0.131, "resampled": 0.991, "shuffled": 0.983, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-50V": {"width": 2.133, "unc": 0.254, "resampled": 0.988, "shuffled": 0.982, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "time_stream": {"width": 2.168, "unc": 0.011, "n_flights": 4, "collision_one_update_per_row": 2.248, "source": "lab record, tasks 138 and 241"}},
    "BK-sweep-51V": {"width": 2.139, "unc": 0.145, "resampled": 0.99, "shuffled": 0.984, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-52V": {"width": 2.159, "unc": 0.165, "resampled": 0.983, "shuffled": 0.982, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.89},
    "BK-sweep-53V": {"width": 2.169, "unc": 0.274, "resampled": 0.981, "shuffled": 0.981, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-54V": {"width": 2.181, "unc": 0.187, "resampled": 0.982, "shuffled": 0.981, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.905},
    "BK-sweep-55V": {"width": 2.191, "unc": 0.21, "resampled": 0.986, "shuffled": 0.979, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 1.905},
    "BK-sweep-60V": {"width": 2.278, "unc": 0.0, "resampled": 0.981, "shuffled": 0.978, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 1.934},
    "BK-sweep-65V": {"width": 2.406, "unc": 0.001, "resampled": 0.978, "shuffled": 0.976, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.968},
    "BK-sweep-70V": {"width": 2.585, "unc": 0.001, "resampled": 0.98, "shuffled": 0.973, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 2.015, "time_stream": {"width": 2.582, "unc": 0.029, "n_flights": 4, "collision_one_update_per_row": 2.591, "source": "lab record, tasks 138 and 241"}},
    "BK-sweep-hold0": {"width": 1.629, "unc": 0.111, "resampled": 0.996, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'resting condition'},
    "BK1-sweep-15V": {"width": 1.467, "unc": 0.099, "resampled": 0.999, "shuffled": 1.001, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "BK1-sweep-35V": {"width": 2.054, "unc": 0.479, "resampled": 0.991, "shuffled": 1.001, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'measured inflated (task 56)'},
    "BK1TW10-sweep-hold0": {"width": 1.462, "unc": 0.103, "resampled": 1.001, "shuffled": 1.001, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "UBQ-sweep-10V": {"width": 1.346, "unc": 0.103, "resampled": 0.995, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "UBQ-sweep-25V": {"width": 1.576, "unc": 0.214, "resampled": 0.998, "shuffled": 0.999, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)', "time_stream": {"width": 1.579, "unc": 0.002, "n_flights": 4, "collision_one_update_per_row": 1.663, "source": "lab record, tasks 138 and 241"}},
    "UBQ-sweep-40V": {"width": 1.994, "unc": 0.469, "resampled": 0.988, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    # The hold region (lab record, task 176).
    "hold-BK-sweep-05V": {"width": 1.441, "unc": 0.06, "resampled": 1.003, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-15V": {"width": 1.731, "unc": 0.131, "resampled": 0.999, "shuffled": 0.999, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.731, 'unc': 0.131, 'resampled': 0.996, 'shuffled': 0.999}, 'r1': {'width': 1.731, 'unc': 0.122, 'resampled': 1.001, 'shuffled': 1.0}}},
    "hold-BK-sweep-25V": {"width": 1.897, "unc": 0.186, "resampled": 0.994, "shuffled": 0.996, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-35V": {"width": 2.014, "unc": 0.219, "resampled": 0.99, "shuffled": 0.991, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-hold0": {"width": 1.624, "unc": 0.107, "resampled": 1.002, "shuffled": 1.001, "accepted": True, "verdict": 'inflated, measured', "role": 'resting condition'},
    "hold-UBQ-sweep-10V": {"width": 1.335, "unc": 0.101, "resampled": 0.985, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "hold-UBQ-sweep-25V": {"width": 1.553, "unc": 0.2, "resampled": 0.993, "shuffled": 0.998, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "hold-UBQ-sweep-40V": {"width": 1.952, "unc": 0.445, "resampled": 0.999, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    # The kinetics ladder on the hold region (lab record, task 190): every rung task 176 did
    # not measure. One rule wherever a rung has two flights (15, 20 and 23-46 V; 43-46 V lab
    # record, task 190, the rest lab record, task 234): the mean of realizations 0 and 1, the
    # larger single-flight bar (the rate rungs are common-mode between flights), both in
    # `realizations`. At 25 and 35 V the width above (lab record, task 171) is already one
    # replay drawing its ions from both flights, and stands. 5 V and rest have one flight.
    "hold-BK-sweep-20V": {"width": 1.824, "unc": 0.161, "resampled": 0.995, "shuffled": 0.997, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.823, 'unc': 0.158, 'resampled': 0.997, 'shuffled': 0.997}, 'r1': {'width': 1.826, 'unc': 0.161, 'resampled': 0.994, 'shuffled': 0.997}}},
    "hold-BK-sweep-23V": {"width": 1.866, "unc": 0.175, "resampled": 0.993, "shuffled": 0.996, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.867, 'unc': 0.175, 'resampled': 0.989, 'shuffled': 0.996}, 'r1': {'width': 1.866, 'unc': 0.172, 'resampled': 0.997, 'shuffled': 0.996}}},
    "hold-BK-sweep-24V": {"width": 1.882, "unc": 0.182, "resampled": 0.994, "shuffled": 0.996, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.883, 'unc': 0.182, 'resampled': 0.991, 'shuffled': 0.995}, 'r1': {'width': 1.881, 'unc': 0.176, 'resampled': 0.997, 'shuffled': 0.997}}},
    "hold-BK-sweep-26V": {"width": 1.907, "unc": 0.187, "resampled": 0.995, "shuffled": 0.994, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.906, 'unc': 0.178, 'resampled': 0.998, 'shuffled': 0.994}, 'r1': {'width': 1.909, 'unc': 0.187, 'resampled': 0.993, 'shuffled': 0.995}}},
    "hold-BK-sweep-27V": {"width": 1.92, "unc": 0.193, "resampled": 0.99, "shuffled": 0.994, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.922, 'unc': 0.192, 'resampled': 0.99, 'shuffled': 0.994}, 'r1': {'width': 1.917, 'unc': 0.193, 'resampled': 0.99, 'shuffled': 0.995}}},
    "hold-BK-sweep-28V": {"width": 1.935, "unc": 0.196, "resampled": 0.993, "shuffled": 0.994, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.933, 'unc': 0.196, 'resampled': 0.99, 'shuffled': 0.994}, 'r1': {'width': 1.937, 'unc': 0.195, 'resampled': 0.997, 'shuffled': 0.993}}},
    "hold-BK-sweep-29V": {"width": 1.945, "unc": 0.197, "resampled": 0.991, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.947, 'unc': 0.193, 'resampled': 0.986, 'shuffled': 0.994}, 'r1': {'width': 1.943, 'unc': 0.197, 'resampled': 0.996, 'shuffled': 0.992}}},
    "hold-BK-sweep-30V": {"width": 1.959, "unc": 0.205, "resampled": 0.997, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.96, 'unc': 0.202, 'resampled': 0.998, 'shuffled': 0.993}, 'r1': {'width': 1.959, 'unc': 0.205, 'resampled': 0.995, 'shuffled': 0.992}}},
    "hold-BK-sweep-31V": {"width": 1.969, "unc": 0.207, "resampled": 0.992, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.969, 'unc': 0.207, 'resampled': 0.99, 'shuffled': 0.993}, 'r1': {'width': 1.969, 'unc': 0.204, 'resampled': 0.995, 'shuffled': 0.992}}},
    "hold-BK-sweep-32V": {"width": 1.978, "unc": 0.21, "resampled": 0.992, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.978, 'unc': 0.208, 'resampled': 0.991, 'shuffled': 0.991}, 'r1': {'width': 1.978, 'unc': 0.21, 'resampled': 0.993, 'shuffled': 0.992}}},
    "hold-BK-sweep-33V": {"width": 1.99, "unc": 0.21, "resampled": 0.989, "shuffled": 0.991, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.99, 'unc': 0.208, 'resampled': 0.989, 'shuffled': 0.992}, 'r1': {'width': 1.99, 'unc': 0.21, 'resampled': 0.988, 'shuffled': 0.991}}},
    "hold-BK-sweep-34V": {"width": 2.003, "unc": 0.217, "resampled": 0.99, "shuffled": 0.991, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.002, 'unc': 0.213, 'resampled': 0.996, 'shuffled': 0.991}, 'r1': {'width': 2.004, 'unc': 0.217, 'resampled': 0.984, 'shuffled': 0.99}}},
    "hold-BK-sweep-36V": {"width": 2.019, "unc": 0.214, "resampled": 0.991, "shuffled": 0.99, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.021, 'unc': 0.214, 'resampled': 0.995, 'shuffled': 0.991}, 'r1': {'width': 2.018, 'unc': 0.213, 'resampled': 0.987, 'shuffled': 0.989}}},
    "hold-BK-sweep-37V": {"width": 2.027, "unc": 0.221, "resampled": 0.993, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.029, 'unc': 0.221, 'resampled': 0.996, 'shuffled': 0.989}, 'r1': {'width': 2.024, 'unc': 0.217, 'resampled': 0.99, 'shuffled': 0.989}}},
    "hold-BK-sweep-38V": {"width": 2.039, "unc": 0.225, "resampled": 0.988, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.039, 'unc': 0.225, 'resampled': 0.985, 'shuffled': 0.988}, 'r1': {'width': 2.038, 'unc': 0.224, 'resampled': 0.992, 'shuffled': 0.988}}},
    "hold-BK-sweep-39V": {"width": 2.047, "unc": 0.226, "resampled": 0.991, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm (by replication)', "realizations": {'r0': {'width': 2.047, 'unc': 0.225, 'resampled': 0.991, 'shuffled': 0.988}, 'r1': {'width': 2.047, 'unc': 0.226, 'resampled': 0.99, 'shuffled': 0.988}}},
    "hold-BK-sweep-40V": {"width": 2.054, "unc": 0.226, "resampled": 0.986, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.054, 'unc': 0.225, 'resampled': 0.991, 'shuffled': 0.988}, 'r1': {'width': 2.053, 'unc': 0.226, 'resampled': 0.981, 'shuffled': 0.988}}},
    "hold-BK-sweep-41V": {"width": 2.064, "unc": 0.232, "resampled": 0.984, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.065, 'unc': 0.232, 'resampled': 0.982, 'shuffled': 0.989}, 'r1': {'width': 2.062, 'unc': 0.229, 'resampled': 0.986, 'shuffled': 0.987}}},
    "hold-BK-sweep-42V": {"width": 2.073, "unc": 0.234, "resampled": 0.991, "shuffled": 0.987, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.076, 'unc': 0.232, 'resampled': 0.998, 'shuffled': 0.986}, 'r1': {'width': 2.071, 'unc': 0.234, 'resampled': 0.985, 'shuffled': 0.988}}},
    "hold-BK-sweep-43V": {"width": 2.084, "unc": 0.239, "resampled": 0.987, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.085, 'unc': 0.096, 'resampled': 0.984, 'shuffled': 0.986}, 'r1': {'width': 2.083, 'unc': 0.239, 'resampled': 0.99, 'shuffled': 0.987}}},
    "hold-BK-sweep-44V": {"width": 2.091, "unc": 0.24, "resampled": 0.984, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.093, 'unc': 0.24, 'resampled': 0.985, 'shuffled': 0.985}, 'r1': {'width': 2.089, 'unc': 0.236, 'resampled': 0.983, 'shuffled': 0.986}}},
    "hold-BK-sweep-45V": {"width": 2.099, "unc": 0.241, "resampled": 0.986, "shuffled": 0.984, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.096, 'unc': 0.241, 'resampled': 0.991, 'shuffled': 0.984}, 'r1': {'width': 2.103, 'unc': 0.24, 'resampled': 0.981, 'shuffled': 0.984}}},
    "hold-BK-sweep-46V": {"width": 2.111, "unc": 0.244, "resampled": 0.986, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.108, 'unc': 0.242, 'resampled': 0.991, 'shuffled': 0.985}, 'r1': {'width': 2.113, 'unc': 0.244, 'resampled': 0.982, 'shuffled': 0.985}}},
}
CHRONOLOGICAL_WIDTHS = {k: renamed(e, WidthEntry)
                        for k, e in CHRONOLOGICAL_WIDTHS.items()}

# The bar, split (lab record, task 196; ruled 2026-12-22). `unc` above is the move
# of the width under the rate x0.7 rung, which scales the hard-sphere translation
# and the internal coupling together. On the hold entries each was scaled alone,
# on the archived flights themselves with common random numbers: `coupling` is
# the width's move with the internal coupling at x0.7 and x1.1 and translation
# untouched, `translation` its move with translation at x0.7 and x1.15 and the
# coupling at stock (`CHRONOLOGICAL_WIDTH_SPLIT_SCALES`). `unc` stays the measured
# combined move. The two parts do not add exactly: at x0.7 their sum, taken in
# ln(width^2 - 1), is 8 to 15 % short of the combined move. For 2+ bradykinin
# the coupling's x0.7 move is 73 to 83 % of `unc`; for 6+ ubiquitin translation
# moves the width as much as the coupling does. Realization 0's flights, except
# at 43 V, where its x0.7 rung lost ions and realization 1 (whose bar is the one
# stored) is read. `None`: the rung lost ions and was not flown. The stock
# entries carry no split.
CHRONOLOGICAL_WIDTH_SPLIT_SCALES = {"coupling": (0.7, 1.1), "translation": (0.7, 1.15)}
CHRONOLOGICAL_WIDTH_SPLIT = {
    "hold-BK-sweep-05V": {"coupling": (-0.047, 0.014), "translation": (-0.007, 0.014)},
    "hold-BK-sweep-15V": {"coupling": (-0.096, 0.03), "translation": (-0.026, 0.007)},
    "hold-BK-sweep-25V": {"coupling": (-0.137, 0.044), "translation": (-0.026, 0.01)},
    "hold-BK-sweep-35V": {"coupling": (-0.17, 0.054), "translation": (-0.028, 0.001)},
    "hold-BK-sweep-hold0": {"coupling": (-0.079, 0.024), "translation": (-0.023, 0.017)},
    "hold-UBQ-sweep-10V": {"coupling": (-0.065, 0.019), "translation": (-0.029, 0.019)},
    "hold-UBQ-sweep-25V": {"coupling": (-0.122, 0.039), "translation": (-0.079, 0.051)},
    "hold-UBQ-sweep-40V": {"coupling": (-0.183, 0.057), "translation": (-0.259, None)},
    "hold-BK-sweep-20V": {"coupling": (-0.118, 0.037), "translation": (-0.022, 0.013)},
    "hold-BK-sweep-23V": {"coupling": (-0.129, 0.04), "translation": (-0.028, 0.011)},
    "hold-BK-sweep-24V": {"coupling": (-0.133, 0.042), "translation": (-0.03, 0.008)},
    "hold-BK-sweep-26V": {"coupling": (-0.139, 0.044), "translation": (-0.016, 0.009)},
    "hold-BK-sweep-27V": {"coupling": (-0.144, 0.045), "translation": (-0.024, 0.009)},
    "hold-BK-sweep-28V": {"coupling": (-0.148, 0.047), "translation": (-0.026, 0.011)},
    "hold-BK-sweep-29V": {"coupling": (-0.151, 0.048), "translation": (-0.026, 0.004)},
    "hold-BK-sweep-30V": {"coupling": (-0.154, 0.049), "translation": (-0.03, 0.003)},
    "hold-BK-sweep-31V": {"coupling": (-0.157, 0.049), "translation": (-0.025, 0.01)},
    "hold-BK-sweep-32V": {"coupling": (-0.16, 0.051), "translation": (-0.022, 0.014)},
    "hold-BK-sweep-33V": {"coupling": (-0.163, 0.052), "translation": (-0.022, 0.004)},
    "hold-BK-sweep-34V": {"coupling": (-0.167, 0.053), "translation": (-0.02, 0.01)},
    "hold-BK-sweep-36V": {"coupling": (-0.174, 0.055), "translation": (-0.015, 0.009)},
    "hold-BK-sweep-37V": {"coupling": (-0.177, 0.056), "translation": (-0.018, 0.019)},
    "hold-BK-sweep-38V": {"coupling": (-0.18, 0.057), "translation": (-0.021, 0.006)},
    "hold-BK-sweep-39V": {"coupling": (-0.182, 0.058), "translation": (-0.021, 0.001)},
    "hold-BK-sweep-40V": {"coupling": (-0.185, 0.058), "translation": (-0.017, 0.001)},
    "hold-BK-sweep-41V": {"coupling": (-0.188, 0.06), "translation": (-0.015, 0.004)},
    "hold-BK-sweep-42V": {"coupling": (-0.19, 0.061), "translation": (-0.017, 0.002)},
    "hold-BK-sweep-44V": {"coupling": (-0.197, 0.063), "translation": (-0.019, 0.002)},
    "hold-BK-sweep-45V": {"coupling": (-0.198, 0.063), "translation": (-0.014, 0.014)},
    "hold-BK-sweep-46V": {"coupling": (-0.202, 0.065), "translation": (-0.012, 0.008)},
    "hold-BK-sweep-43V": {"coupling": (-0.193, 0.062), "translation": (-0.017, 0.006)},
}
for _k, _s in CHRONOLOGICAL_WIDTH_SPLIT.items():
    CHRONOLOGICAL_WIDTHS[_k]["split"] = _s


# The bracket on the internal coupling (lab record, task 239; ruled 2026-12-22).
# The range over which the internal coupling may differ from the model's value,
# and the width's move at each edge with translation untouched. Lower edge:
# x0.7, the `coupling` part's own lower move above. Upper edge: full
# translational accommodation, 2 k per collision against the model's
# (3/2) chi k, so the scale is 4 / (3 chi) at the case's own pseudo-atom mass,
# x1.35 to x1.37 by case on the published fit (x1.40 to x1.53 on the fit of
# April 2025): the 2 k per collision does not depend on the pseudo-atom fit,
# the multiple of the model's coupling does. The upper move was flown at that scale on the archived flights
# with common random numbers, not extrapolated: it is 2 to 11 % above the
# quadratic through the split's four scales. `scales` are the two edges,
# `coupling` the width's move at each. Realizations as in the split. For 2+
# bradykinin the upper move is 0.81 to 0.97 of `unc`, for 6+ ubiquitin 0.46 to
# 0.67. `unc` and the split are unchanged.
CHRONOLOGICAL_WIDTH_BRACKET = {
    "hold-BK-sweep-05V": {"scales": (0.7, 1.348), "coupling": (-0.047, 0.05)},
    "hold-BK-sweep-15V": {"scales": (0.7, 1.359), "coupling": (-0.096, 0.108)},
    "hold-BK-sweep-25V": {"scales": (0.7, 1.366), "coupling": (-0.137, 0.157)},
    "hold-BK-sweep-35V": {"scales": (0.7, 1.370), "coupling": (-0.17, 0.198)},
    "hold-BK-sweep-hold0": {"scales": (0.7, 1.356), "coupling": (-0.079, 0.087)},
    "hold-UBQ-sweep-10V": {"scales": (0.7, 1.348), "coupling": (-0.065, 0.068)},
    "hold-UBQ-sweep-25V": {"scales": (0.7, 1.355), "coupling": (-0.122, 0.135)},
    "hold-UBQ-sweep-40V": {"scales": (0.7, 1.362), "coupling": (-0.183, 0.203)},
    "hold-BK-sweep-20V": {"scales": (0.7, 1.362), "coupling": (-0.118, 0.133)},
    "hold-BK-sweep-23V": {"scales": (0.7, 1.364), "coupling": (-0.129, 0.147)},
    "hold-BK-sweep-24V": {"scales": (0.7, 1.365), "coupling": (-0.133, 0.152)},
    "hold-BK-sweep-26V": {"scales": (0.7, 1.366), "coupling": (-0.139, 0.16)},
    "hold-BK-sweep-27V": {"scales": (0.7, 1.367), "coupling": (-0.144, 0.166)},
    "hold-BK-sweep-28V": {"scales": (0.7, 1.367), "coupling": (-0.148, 0.17)},
    "hold-BK-sweep-29V": {"scales": (0.7, 1.368), "coupling": (-0.151, 0.175)},
    "hold-BK-sweep-30V": {"scales": (0.7, 1.368), "coupling": (-0.154, 0.177)},
    "hold-BK-sweep-31V": {"scales": (0.7, 1.368), "coupling": (-0.157, 0.179)},
    "hold-BK-sweep-32V": {"scales": (0.7, 1.369), "coupling": (-0.16, 0.185)},
    "hold-BK-sweep-33V": {"scales": (0.7, 1.369), "coupling": (-0.163, 0.19)},
    "hold-BK-sweep-34V": {"scales": (0.7, 1.370), "coupling": (-0.167, 0.195)},
    "hold-BK-sweep-36V": {"scales": (0.7, 1.370), "coupling": (-0.174, 0.202)},
    "hold-BK-sweep-37V": {"scales": (0.7, 1.370), "coupling": (-0.177, 0.206)},
    "hold-BK-sweep-38V": {"scales": (0.7, 1.371), "coupling": (-0.18, 0.209)},
    "hold-BK-sweep-39V": {"scales": (0.7, 1.371), "coupling": (-0.182, 0.213)},
    "hold-BK-sweep-40V": {"scales": (0.7, 1.371), "coupling": (-0.185, 0.215)},
    "hold-BK-sweep-41V": {"scales": (0.7, 1.371), "coupling": (-0.188, 0.22)},
    "hold-BK-sweep-42V": {"scales": (0.7, 1.372), "coupling": (-0.19, 0.223)},
    "hold-BK-sweep-44V": {"scales": (0.7, 1.372), "coupling": (-0.197, 0.231)},
    "hold-BK-sweep-45V": {"scales": (0.7, 1.372), "coupling": (-0.198, 0.232)},
    "hold-BK-sweep-46V": {"scales": (0.7, 1.372), "coupling": (-0.202, 0.237)},
    "hold-BK-sweep-43V": {"scales": (0.7, 1.372), "coupling": (-0.193, 0.226)},
}
for _k, _s in CHRONOLOGICAL_WIDTH_BRACKET.items():
    CHRONOLOGICAL_WIDTHS[_k]["bracket"] = _s


def chronological_width(case, default=None):
    """The measured chronological width for a case name, or `default` if unmeasured.

    An accepted entry carries `width` and `unc`; one that is not accepted
    carries the same numbers as a reading and a `floor`, and its `verdict`
    says so. The exogenous `sig_ratio` for the same condition is the
    resampled width, which `resampled` records from the same run.

    A hold entry also carries `split`: the bar's two parts, the width's move
    with the internal coupling scaled alone and with translation scaled alone
    (`CHRONOLOGICAL_WIDTH_SPLIT`; lab record, task 196). `unc` is their measured
    combination, not their sum.

    It carries `bracket` too: the range over which the internal coupling may
    differ from the model's value, x0.7 to full translational accommodation
    (`scales`), and the width's move at each edge (`coupling`), both flown
    (`CHRONOLOGICAL_WIDTH_BRACKET`; lab record, task 239).

    A bare name is the stock geometry's entry; a `hold-` name is the hold
    region's (lab record, tasks 176 and 190), measured for 2+ bradykinin at
    5, 15 and 20-46 V (the kinetics ladder, the onset zone's 43-46 V at the
    mean of two realizations), the resting condition and ubiquitin's three.
    **A hold name outside those returns `default`, never a stock width**;
    `CHRONOLOGICAL_WIDTH_NOT_MEASURED` says why.
    """
    return CHRONOLOGICAL_WIDTHS.get(case, default)


# Geometries whose chronological widths are measured only in part, and what a row
# outside the measured cases says instead of a width (lab record, task 171
# adopted the hold region's temperatures first; task 176 measured eight cases,
# task 190 the rest of the kinetics ladder).
CHRONOLOGICAL_WIDTH_NOT_MEASURED = {
    "hold": "not measured on the hold region for the onset zone above 46 V, "
            "the exposed cases and the 1+ sets (lab record, tasks 176 and "
            "190); the stock width is not quoted",
}


# ---------------------------------------------------------------------------
# Diagnostics: what a condition's recorded pool says about its drive.
#
# Until lab record, task 230 these were the legs of a pass/fail licence that
# decided whether a condition could carry a tier-3 correction. They now gate
# nothing: a stored or measured f is applied wherever it exists, and two of
# the readings fire one warning (`diagnostics_warning`). What each reads:
#
#   * `Q_het` at dwell windows -- heterogeneity the internal energy can
#     follow. It does not show that the drive is deterministic: a white-noise
#     drive wanders at the momentum-relaxation time, far below the dwell
#     windows, and reads low here (lab record, task 60). Canonical internal
#     width breaks around CV_T ~ 0.15-0.2, i.e. Q_het ~ 0.0225-0.04; the
#     warning fires an order of magnitude below the lower edge, at the
#     longest window measured (`Q_HET_WARN_MAX`). Whether the spectrum decays
#     is reported (`Q_het_decays`) and triggers nothing.
#   * the drive-axis bimodality of the *time-weighted* pool -- `Q_het` is blind to
#     internal energy following the drive period itself (the half-difference
#     noise estimator books sub-window variation as noise), and the model
#     structure that produces that following also produces a bimodal driven
#     component. Reported, triggering nothing; read on a pool shorter than
#     `BIMODALITY_MIN_SPAN_US` it is marked `bimodality_undetermined`. The
#     statistic follows the ion's positional history, not its event count:
#     the drive-axis position decorrelates over 45-500 us, so a window that
#     holds few such times reads bimodal however many events it contains
#     (lab record, tasks 57 and 107). Near the onset of the bimodal regime a
#     single realization scatters at every pool length measured, up to 30 ms.
#     The retired ceilings (1.2 on the de-weighted collision stream, 1.23 on
#     a time stream) and their calibration are in the lab record (tasks 53,
#     57, 107, 138).
#   * the shape class (`metric.classify`): `mixture` fires the warning.
# ---------------------------------------------------------------------------

Q_HET_WIDTH_THRESHOLD = 0.0225   # where canonical internal width breaks
Q_HET_WARN_MAX = Q_HET_WIDTH_THRESHOLD / 10.0
BIMODALITY_MIN_SPAN_US = 3200.0  # the plateau length the bimodality reading
                                 # was calibrated on; a shorter pool leaves it
                                 # undetermined
DWELL_TAUS_US = (0.9, 2.0, 8.0, 20.0, 50.0)
DWELL_MIN_US = 8.0               # windows the internal energy can follow


def diagnostics_warning(shape_class, Q_het_longest_window):
    """The one warning the retired pass/fail verdict leaves (lab record, task 230).

    Fires on shape class `mixture` or on `Q_het` at the longest dwell window
    above `Q_HET_WARN_MAX`: the signs of a pooled or gated window, where the
    tier-2 residual can change sign and a per-condition `f` is not defined.
    `None` when neither fires. A warning, never a refusal -- tier 3 goes
    through either way, as with the domain warning (task 225). A `Q_het` that
    could not be read (NaN, a window too short for the dwell ladder) does not
    fire. The drive-axis bimodality, the decay of `Q_het` and the pool's span
    are reported and trigger nothing.

    On the gated set of record (lab record, task 231) both triggers fire on
    all three files, `Q_het` at 50 us 7x-61x the threshold; no store entry
    fires (the largest stored value is 0.57x).
    """
    fired = []
    if shape_class == "mixture":
        fired.append("shape class mixture")
    q = None if Q_het_longest_window is None else float(Q_het_longest_window)
    if q is not None and np.isfinite(q) and q > Q_HET_WARN_MAX:
        fired.append("Q_het {:.4g} at the longest dwell window, above "
                     "{:g}".format(q, Q_HET_WARN_MAX))
    if not fired:
        return None
    return ("{}: the window may pool conditions or be gated, where the tier-2 "
            "residual can change sign and a per-condition f is not defined. "
            "Tier 3 is kept, not refused (lab record, task 230).".format(
                "; ".join(fired)))

def bimodality(v_comp, n_bins=61, ticks=None):
    """Side/centre density ratio of one velocity component.

    1.0 is a single-peaked (thermal) component; a coherent oscillation with
    a near-fixed |v| piles density at +/-|v| and reads well above it. The
    ratio saturates at 1.0 (it moves only once a central dip appears) and on
    a real trajectory it is a function of the pool's duration in positional
    correlation times, not of its event count -- read it on a pool of at
    least `BIMODALITY_MIN_SPAN_US` (lab record, task 107).

    `ticks` (lab record, task 138): the rows' weights when `v_comp` is one
    component of a flight's time stream -- integer multiplicities, so the
    statistic is read on the sample the rows stand for. The time stream reads
    a little higher than the de-weighted resample near 1.2 (+0.038 +/- 0.016
    on four flights; lab record, task 138), so compare readings on one
    path.
    """
    v_comp = np.asarray(v_comp)
    if ticks is not None:
        ticks = np.asarray(ticks)
        if ticks.shape != v_comp.shape or not np.all(ticks >= 1):
            raise ValueError("ticks must be one multiplicity >= 1 per row")
        v_comp = np.repeat(v_comp, ticks.astype(np.int64))
    lim = np.percentile(np.abs(v_comp), 99.9)
    h, _ = np.histogram(v_comp, bins=n_bins, range=(-lim, lim), density=True)
    centre = h[n_bins // 2]
    return float(h.max() / centre) if centre > 0 else float("inf")


def _time_weighted_T_block(v, w, m_da, rng, n_blocks, n_boot):
    """`T_cm` of a weighted pool and its contiguous-block bootstrap sd.

    -> (T_cm, sd, v2_amb). Rows are one long trajectory, so blocks of
    rows, never i.i.d. rows; on a time stream the blocks are blocks of time
    (its rows are equally spaced), on a collision stream blocks of events.
    """
    mi = m_da * DA
    mu = mi * MG / (mi + MG)
    v2 = np.einsum("ij,ij->i", v, v)
    v2_amb = float(np.average(v2, weights=w))
    T_cm = mu * (v2_amb + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    idx = np.array_split(np.arange(v2.size), n_blocks)
    sw = np.array([w[i].sum() for i in idx])
    swv = np.array([(w[i] * v2[i]).sum() for i in idx])
    draws = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, n_blocks, n_blocks)
        v2m = swv[pick].sum() / sw[pick].sum()
        draws[b] = mu * (v2m + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    return float(T_cm), float(np.std(draws, ddof=1)), v2_amb


#: Keys of the pre-change condition record that now sit in its
#: `diagnostics` block (lab record, task 231).
MOVED_TO_DIAGNOSTICS = ("Q_het_dwell_max", "Q_het_longest_window",
                        "bimodality_time_weighted", "bimodality_recorded",
                        "bimodality_undetermined", "time_weighted_path",
                        "drive_axis")


class ConditionRecord(Record):
    """`diagnose_condition`'s record: a plain dict, except that asking for a
    retired licence key (`licensed`, `reasons`, `gates`, `verdict`) raises
    `LicenceRetiredError`, and a key that moved into the `diagnostics` block
    raises a `KeyError` that names its new place."""

    _RETIRED = ("licensed", "reasons", "gates", "verdict")

    def __getitem__(self, key):
        if key in self._RETIRED and not dict.__contains__(self, key):
            raise _retired(key)
        new = self.ALIASES.get(key, key)
        if new in MOVED_TO_DIAGNOSTICS and not dict.__contains__(self, new):
            raise KeyError("{!r} moved to record['diagnostics'][{!r}] (lab "
                           "record, task 231)".format(key, new))
        return dict.__getitem__(self, key)

    def get(self, key, default=None):
        if key in self._RETIRED and not dict.__contains__(self, key):
            raise _retired(key)
        return Record.get(self, key, default)


def diagnostics_of(record):
    """The `diagnostics` block of a condition record, store entry or
    sidecar: the block itself where there is one, else a pre-change licence
    record read through `legacy_diagnostics` (archived records still load,
    whichever names their keys were written under)."""
    if isinstance(record, Correction):
        return record.diagnostics
    if "diagnostics" in record:
        block = record["diagnostics"]
        return block if isinstance(block, Record) else renamed(block)
    return legacy_diagnostics(record)


def diagnose_condition(v_ion, tof, m_da, rng, T_u_est=None, drive_axis=1,
                       omega_rad_s=None, n_ions=1, taus_us=DWELL_TAUS_US,
                       n_blocks=50, n_boot=400, metric_kwargs=None,
                       span_us=None, timestep=None):
    """Read a real condition's drive target, placement and diagnostics.

    `v_ion`/`tof` are the *recorded* pool of one segmented condition (segment
    first -- a pooled activation sequence is what the warning is for).
    `drive_axis` is the velocity component the confinement drive acts along
    (1, the lateral in-board axis, on this project's workbench).
    `omega_rad_s`, if given, is the condition's own oscillator frequency,
    from which the placement `omega/nu_drag` is computed against the file's
    own event rate -- the number `measure_correction` must match. `span_us`
    is the plateau's own duration, for that rate; it defaults to the span the
    events themselves cover, which is the same thing to within one
    inter-event gap, but pass the segment's nominal window when reproducing
    an archived placement. A span shorter than `BIMODALITY_MIN_SPAN_US`
    marks the bimodality reading undetermined; nothing is refused.

    `timestep` (lab record, task 138): the flight's time stream over the
    same window, `(v, tof, ticks)` as `pyrometer.data.Flight.timestep`
    carries it, or None for a file without a companion. The time-weighted readings
    -- the target `T_cm` with its sd, and the drive-axis bimodality --
    read the time stream when it is given (a plain `ticks`-weighted mean) and
    the de-weighted collision records otherwise (`physics.time_weights`; the
    bimodality on the `physics.time_weighted_pool` resample, as every stored value
    was read); `diagnostics["time_weighted_path"]` says which. The shape statistics,
    `Q_het`, the event rate and the placement stay on the recorded pool on
    both paths.

    Returns a `ConditionRecord`: the drive-matching target (`T_cm` with
    its contiguous-block bootstrap sd), the placement, the `Q_het` spectrum,
    a `diagnostics` block (shape class, `Q_het` at the dwell windows and
    whether it decays, the drive-axis bimodality on the time-weighted and recorded
    pools, `bimodality_undetermined`, the span, the time-weighted path, the drive
    axis) and `warning`, `diagnostics_warning`'s sentence or None. Nothing in
    it gates (lab record, task 230). The shape statistics are taken on the
    recorded pool, where the metric's Maxwellian null cancels the recording
    bias; the temperature target is taken on the time-weighted pool, where it
    must be. (Until lab record, task 231 this was `license_condition`.)
    """
    from . import metric, physics
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof)
    mi = m_da * DA

    rec = metric.assess(v_ion, m_da, rng, tof=tof, **(metric_kwargs or {}))
    shape_class = metric.classify(rec)
    spectrum = metric.heterogeneity_spectrum(v_ion, tof, taus_us)

    v_pool, w, path = physics.time_weighted_source(v_ion, timestep)
    T_cm, sd_T_cm, v2_amb = _time_weighted_T_block(v_pool, w, m_da, rng,
                                                   n_blocks, n_boot)
    bim_rec = bimodality(v_ion[:, drive_axis])
    if timestep is None:
        v_amb, diag = physics.time_weighted_pool(v_ion, rng)
        bim_amb = bimodality(v_amb[:, drive_axis])
        ess_frac = diag["ess_frac"]
    else:
        bim_amb = bimodality(v_pool[:, drive_axis], ticks=w)
        ess_frac = physics.effective_sample_size(w) / w.size

    # placement, from the condition's own recorded event rate
    v2 = np.einsum("ij,ij->i", v_ion, v_ion)
    span_s = ((float(tof[-1]) - float(tof[0])) if span_us is None
              else float(span_us)) * 1e-6
    nu_coll = v_ion.shape[0] / span_s / max(int(n_ions), 1) if span_s > 0 \
        else float("nan")
    speed = np.sqrt(v2)
    T_pa = T_cm if T_u_est is None else float(T_u_est)
    ma = pseudoatom_mass_n2(np.full(speed.shape, T_pa), speed) * DA
    gamma = float(np.mean(2.0 * ma * MG / ((ma + MG) * mi)))
    nu_drag = gamma * nu_coll
    ratio = None if omega_rad_s is None else float(omega_rad_s) / nu_drag

    dwell = [s for s in spectrum if s["tau_us"] >= DWELL_MIN_US]
    q_dwell_max = float(np.nanmax([s["Q_het"] for s in dwell])) if dwell \
        else float("nan")
    q_longest = float(dwell[-1]["Q_het"]) if dwell else float("nan")
    q_decays = bool(len(dwell) >= 2 and q_longest <= dwell[0]["Q_het"])

    span_eval_us = span_s * 1e6
    spans_floor = bool(span_eval_us >= BIMODALITY_MIN_SPAN_US - 1e-6)
    diagnostics = Record({
        "shape_class": shape_class,
        "Q_het_dwell": [{"tau_us": float(s["tau_us"]),
                         "Q_het": float(s["Q_het"])} for s in dwell],
        "Q_het_dwell_max": q_dwell_max,
        "Q_het_longest_window": q_longest,
        "Q_het_decays": q_decays,
        "bimodality_time_weighted": bim_amb,
        "bimodality_recorded": bim_rec,
        "bimodality_undetermined": not spans_floor,
        "span_us": float(span_eval_us),
        "time_weighted_path": path,
        "drive_axis": int(drive_axis),
    })
    return ConditionRecord(
        n_events=int(v_ion.shape[0]), span_us=float(span_eval_us),
        Q_het_spectrum=spectrum,
        T_cm=float(T_cm), sd_T_cm=sd_T_cm,
        v2_amb=v2_amb, ess_frac=float(ess_frac),
        n_time_weighted_rows=int(v_pool.shape[0]),
        nu_coll_s=float(nu_coll), gamma_drag=gamma,
        nu_drag_s=float(nu_drag), omega_rad_s=omega_rad_s,
        omega_over_nu_drag=ratio,
        Z_K=rec["Z_K"], excess_K=rec["excess_K"],
        diagnostics=diagnostics,
        warning=diagnostics_warning(shape_class, q_longest))


def nu_ref_from_rate(nu_coll_s, v_ion, T_gas=T_GAS, weights=None):
    """The `nu_ref` that puts `run()`'s clock on a condition's own rate.

    `run()` sets hazard(v) = C * mean_rel_speed(|v|) with C = nu_ref / mrs0
    (its rate-normalisation block), and a condition's recorded per-ion event
    rate is the time average of that hazard, so

        nu_ref = nu_coll_s * mrs0 / <mean_rel_speed(|v|)>_amb

    with the time average taken under `physics.time_weights` on the
    recorded pool `v_ion` (which makes it the harmonic mean of the recorded
    per-event rates -- exactly the inversion of the recording rule), or,
    given `weights`, as a plain weighted mean over `v_ion`: pass a flight's
    time stream as `v_ion` with its `ticks` as `weights` and the
    mean is the time average read directly (lab record, task 138). The rate
    `nu_coll_s` is events per second **per ion**, from the collision file's
    row count on either path.
    """
    from . import physics
    v_ion = np.asarray(v_ion)
    w = (physics.time_weights(v_ion, T_gas) if weights is None
         else np.asarray(weights, dtype=float))
    speed = np.linalg.norm(v_ion, axis=1)
    mrs_amb = float(np.average(mean_rel_speed(speed, T_gas), weights=w))
    mrs0 = float(mean_rel_speed(1e-9, T_gas))
    return float(nu_coll_s) * mrs0 / mrs_amb


def condition_clock(case_key=None, n_ions=1, span_us=None,
                    omega_over_nu_drag=None, omega_rad_s=None, T_u_est=None,
                    timestep="auto", *, path=None, flight=None,
                    tof_range=None, m_da=None):
    """Clock and drive placement matching `run()` to a named benchmark case,
    or to a trajectory file (`path=`) or `data.Flight` (`flight=`).

    Loads `benchmark.case(case_key).pool()` and measures the condition's own
    per-ion event rate exactly as `diagnose_condition`'s placement block does
    (`nu_coll = n_events / span_s / n_ions`, span from the events themselves
    unless `span_us` gives the segment's nominal window), the drag rate from
    the same block, and the matched `nu_ref` via `nu_ref_from_rate`. Pass the
    returned `nu_ref` into `run()` (and build the drive at the returned
    `omega_rad_s`) to get `trace["t_us"]` / `track["t"]` on the condition's
    own physical clock instead of `NU_REF_DEFAULT`'s, three orders of
    magnitude slow -- see "The absolute rate scale" in the module docstring
    (lab record, task 50).

    Omega: an explicit `omega_rad_s` wins, then an explicit
    `omega_over_nu_drag`; otherwise the ratio auto-fills from this case's
    stored measurement (`correction(case_key).omega_over_nu_drag`) where one
    exists, and both come back `None` for a case with neither.

    `timestep` (lab record, task 138): `"auto"` reads the case's time stream
    (`benchmark.Case.timestep`) when its file has a companion, so the
    time averages -- `T_cm` and `<mean_rel_speed>_amb` in `nu_ref` -- are
    the time average read directly; a file without one, every file of
    record so far, de-weights the recorded pool. Pass a `(v, tof, ticks)`
    triple to use that stream, or None to force the de-weighting path. The
    rate is the collision file's row count either way, and `time_weighted_path`
    says which path the means took.

    A file instead of a case (lab record, task 226): give exactly one of
    `case_key`, `path` (a `pyrometer.traj` collision file or its companion,
    read over `tof_range` -- pass the plateau) or `flight` (a `data.Flight`,
    used as it was read). `m_da` defaults to the file's condition block;
    `"auto"` reads the flight's own time stream; the omega auto-fill reads
    the condition block's `drive_omega_rad_s` (`pyrometer.tier3`) where the
    file carries one, since a file has no store entry. Pass `span_us` (the
    plateau's length) as for a case; the record's `case` is then the file's
    basename.
    """
    from . import benchmark, physics
    if sum(x is not None for x in (case_key, path, flight)) != 1:
        raise ValueError("condition_clock takes exactly one of case_key, path "
                         "and flight")
    file_omega = None
    if case_key is not None:
        c = benchmark.case(case_key)
        v_ion, tof, m_da = c.pool()
        if isinstance(timestep, str) and timestep == "auto":
            timestep = c.timestep()
    else:
        from . import data, traj
        if flight is None:
            flight = data.open_flight(path, tof_range=tof_range,
                                      consumer="pyrometer.sc.condition_clock")
        cond = traj.metadata(flight.paths[0]).get("condition") or {}
        if m_da is None:
            if cond.get("m_da") is None:
                raise ValueError("{} carries no condition.m_da; pass m_da"
                                 .format(flight.paths[0]))
            m_da = float(cond["m_da"])
        file_omega = cond.get("drive_omega_rad_s")
        v_ion, tof, _ = flight.collision
        if isinstance(timestep, str) and timestep == "auto":
            timestep = flight.timestep
        case_key = os.path.basename(flight.paths[0])
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof, dtype=float)
    mi = m_da * DA
    mu = mi * MG / (mi + MG)

    span = ((float(tof[-1]) - float(tof[0])) if span_us is None
            else float(span_us))
    span_s = span * 1e-6
    nu_coll = v_ion.shape[0] / span_s / max(int(n_ions), 1) if span_s > 0 \
        else float("nan")

    # drag placement, diagnose_condition's block verbatim
    v_pool, w, path = physics.time_weighted_source(v_ion, timestep)
    v2_amb = float(np.average(np.einsum("ij,ij->i", v_pool, v_pool),
                              weights=w))
    T_cm = mu * (v2_amb + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    speed = np.linalg.norm(v_ion, axis=1)
    T_pa = T_cm if T_u_est is None else float(T_u_est)
    ma = pseudoatom_mass_n2(np.full(speed.shape, T_pa), speed) * DA
    gamma = float(np.mean(2.0 * ma * MG / ((ma + MG) * mi)))
    nu_drag = gamma * nu_coll

    nu_ref = nu_ref_from_rate(nu_coll, v_pool, weights=w)

    if omega_rad_s is not None:
        ratio = float(omega_rad_s) / nu_drag
    elif omega_over_nu_drag is not None:
        ratio = float(omega_over_nu_drag)
        omega_rad_s = ratio * nu_drag
    elif file_omega is not None:
        omega_rad_s = float(file_omega)
        ratio = omega_rad_s / nu_drag
    else:
        corr = correction(case_key) if path is None and flight is None \
            else None
        ratio = None if corr is None else corr.omega_over_nu_drag
        omega_rad_s = None if ratio is None else ratio * nu_drag

    return Record({
            "case": case_key, "m_da": float(m_da),
            "n_events": int(v_ion.shape[0]), "span_us": float(span),
            "nu_coll_s": float(nu_coll), "gamma_drag": gamma,
            "nu_drag_s": float(nu_drag), "nu_ref": float(nu_ref),
            "T_cm": float(T_cm), "time_weighted_path": path,
            "omega_over_nu_drag": ratio, "omega_rad_s": omega_rad_s})


# ---------------------------------------------------------------------------
# Measuring a new condition's correction: tune, match, measure.
#
# The production settings below are the ones every stored entry was measured
# at. Changing them makes a new entry incommensurable with the rest of the
# store, so they are module constants rather than call-site defaults.
# ---------------------------------------------------------------------------

N_ENS_PROD, N_COLL_PROD = 3500, 18000       # self-consistent production run
N_ENS_TUNE, N_COLL_TUNE = 1200, 6000        # amplitude tuning run
MC_ENS, MC_STEPS = 8000, 16000              # exogenous estimator settings
OMEGA_LADDER = (3.0, 10.0, 100.0)           # placement-sensitivity rungs
TRACK_N, TRACK_EVERY = 64, 8
SEEDS = (0, 1, 2)

# Every run size `measure_correction` takes, at the store's values. A call may
# override any of them (`run_sizes=`) to exercise the protocol in seconds; the
# result is then stamped toy-size (`Correction.toy_size`, a `TOY_SIZE_SOURCE`
# prefix on its source) so it can never be mistaken for a store entry.
RUN_SIZES_PROD = {"n_ens": N_ENS_PROD, "n_coll": N_COLL_PROD,
                  "n_ens_tune": N_ENS_TUNE, "n_coll_tune": N_COLL_TUNE,
                  "mc_ens": MC_ENS, "mc_steps": MC_STEPS,
                  "track_n": TRACK_N, "track_every": TRACK_EVERY}
TOY_SIZE_SOURCE = "TOY SIZE, not a store entry -- "


def _v2_target(T_cm, m_da, mg=MG, T_gas=T_GAS):
    mi = m_da * DA
    mu = mi * mg / (mi + mg)
    return 3.0 * KB * T_cm / mu - 3.0 * KB * T_gas / mg


def _base_amp(v2_tgt, m_da, mg=MG, T_gas=T_GAS):
    """First-guess zero-drag velocity amplitude for a coherent drive."""
    mi = m_da * DA
    a2 = 2.0 * (v2_tgt - 3.0 * KB * T_gas / mi) / (1.0 + mg / mi)
    return float(np.sqrt(max(a2, 1.0)))


def model_rates(T_target, v2_target, m_da, nu_ref=NU_REF_DEFAULT, mg=MG,
                pseudoatom_mass_fn=pseudoatom_mass_n2, T_gas=T_GAS):
    """(nu_coll, gamma_drag, nu_drag) of the model at this driving level.

    The model's own drag rate is what a requested `omega/nu_drag` placement is
    set against, so that matching the ratio also matches collisions per drive
    period -- the dimensionless geometry a real condition is being compared to.
    `mg` / `pseudoatom_mass_fn` / `T_gas` select the bath, as in `run()`.
    """
    mi = m_da * DA
    v_typ = np.sqrt(v2_target)
    mrs0 = float(mean_rel_speed(1e-9, T_gas, mg))
    nu_coll = nu_ref * float(mean_rel_speed(v_typ, T_gas, mg)) / mrs0
    ma = float(pseudoatom_mass_fn(np.array([T_target]),
                                  np.array([v_typ]))[0]) * DA
    gamma = 2.0 * ma * mg / ((ma + mg) * mi)
    return nu_coll, gamma, gamma * nu_coll


def _bath(gas, T_gas):
    """(mg kg, mg_da, pseudoatom_mass_fn, T_gas) for a `physics.GASES` key."""
    from . import physics
    try:
        g = physics.GASES[str(gas).lower()]
    except KeyError:
        raise ValueError("unknown gas {!r}; the stepper knows {}".format(
            gas, sorted(physics.GASES))) from None
    return g["mg_da"] * DA, g["mg_da"], g["pseudoatom_mass"], float(T_gas)


def tune_amplitude(m_da, hc, omega, T_target, stream_fn, label, n_iter=2,
                   n_ens=None, n_coll=None, headline=None, verbose=True,
                   gas="n2", T_gas=T_GAS):
    """Multiplicative amplitude tune of a coherent drive to `T_target`.

    Two iterations suffice deep in the coherent regime; the near-crossover
    placement is sublinear (a stronger drive raises its own collision rate and
    so its own drag), so pass `n_iter=4` there. `stream_fn(label)` supplies a
    fresh named generator per iteration. `n_ens`/`n_coll` default to the
    store's tuning settings; override them only for a smoke test. `gas`
    (a `physics.GASES` key) and `T_gas` select the bath, default N2 at
    `T_GAS`.
    """
    headline = HEADLINE if headline is None else headline
    n_ens = N_ENS_TUNE if n_ens is None else n_ens
    n_coll = N_COLL_TUNE if n_coll is None else n_coll
    mg, _, pa_fn, T_gas = _bath(gas, T_gas)
    v2_tgt = _v2_target(T_target, m_da, mg, T_gas)
    exc_tgt = v2_tgt - 3.0 * KB * T_gas / (m_da * DA)
    scale = 1.0
    for it in range(n_iter):
        rng = stream_fn("{}:tune:{}".format(label, it))
        amp = _base_amp(v2_tgt, m_da, mg, T_gas) * np.sqrt(scale)
        drv = CoherentDrive(amp, omega, rng, n_ens)
        T_tr0 = m_da * DA * v2_tgt / (3.0 * KB)
        out = run(m_da, hc, drv, rng, n_ens=n_ens, n_coll_target=n_coll,
                  T_tr0=T_tr0, T_int0=T_target, burn_frac=0.5, snap_every=31,
                  T_gas=T_gas, mg=mg, pseudoatom_mass_fn=pa_fn, **headline)
        exc = out["v2_amb"] - 3.0 * KB * T_gas / (m_da * DA)
        scale *= exc_tgt / exc
        if verbose:
            print("  tune {} it{}: T_cm {:7.2f} -> scale {:.4f}".format(
                label, it, T_cm_from_v2(out["v2_amb"], m_da, mg, T_gas),
                scale), flush=True)
    return _base_amp(v2_tgt, m_da, mg, T_gas) * float(np.sqrt(scale))


def qhet_tracks(track, tau_s, min_samples=20, mg=MG, T_gas=T_GAS):
    """Per-ion noise-corrected CV^2 of the local temperature proxy.

    `pyrometer.metric.heterogeneity`'s logic applied to the model's own per-ion
    time series (`run(track_n=...)`), so the model's heterogeneity can be
    compared with a real file's at matched dwell windows. `mg` is the bath
    gas the run was driven in (the relative-speed offset depends on it), and
    `T_gas` its temperature.
    """
    t, v2 = track["t"], track["v2"]           # (n_samples, track_n)
    y_all = v2 + 3.0 * KB * T_gas / mg
    qs = []
    for i in range(t.shape[1]):
        ti, yi = t[:, i], y_all[:, i]
        t0, t1 = float(ti[0]), float(ti[-1])
        n_win = max(int((t1 - t0) / tau_s), 2)
        edges = np.linspace(t0, t1 + 1e-12, n_win + 1)
        idx = np.clip(np.searchsorted(edges, ti, side="right") - 1,
                      0, n_win - 1)
        means, noises = [], []
        for k in range(n_win):
            yy = yi[idx == k]
            if yy.size < min_samples:
                continue
            h = yy.size // 2
            means.append(yy.mean())
            noises.append((yy[:h].mean() - yy[h:2 * h].mean()) ** 2 / 4.0)
        if len(means) >= 3:
            means, noises = np.asarray(means), np.asarray(noises)
            qs.append((means.var(ddof=1) - noises.mean()) / means.mean() ** 2)
    return (float(np.mean(qs)) if qs else float("nan")), len(qs)


def _chain_job(job):
    """One shard of `sc_vs_exogenous`'s chain: the self-consistent shard, then
    the exogenous estimator on that shard's own time-weighted pool."""
    from . import mc
    (m_da, hc, spec, stream_fn, label, exog_label, n, n_exog, mc_steps,
     kw, ex_kw) = job
    out = _run_job((m_da, hc, spec, stream_fn, label, n, kw))
    u, _, _, _ = mc.simulate(out["pools"]["amb"], m_da * DA, hc,
                             stream_fn(exog_label), n_ens=n_exog,
                             n_steps=mc_steps, **ex_kw)
    return out, u


def sc_vs_exogenous(m_da, hc, omega, amp, T_target, stream_fn, label,
                    n_ens=None, n_coll=None, headline=None,
                    track_n=None, track_every=None, verbose=True,
                    n_shards=None, workers=1, mc_ens=None, mc_steps=None,
                    gas="n2", T_gas=T_GAS):
    """One production run: the self-consistent truth and the estimator's gap.

    Runs the stepper at (`omega`, `amp`), then the exogenous estimator on
    *that run's own time-weighted pool* at the store's settings, and reports the
    residual as a fraction of the excess temperature -- the quantity `f` a
    tier-3 correction divides through by. The run-size arguments (`n_ens`,
    `n_coll`, `track_n`, `track_every`, and the estimator's `mc_ens`,
    `mc_steps`) default to the store's production settings; override them
    only for a smoke test, since a differently-sized run is not commensurable
    with the store.

    `n_shards` (lab record, task 108): `None` or 1 is the unsharded run
    above, unchanged. `n_shards >= 2` runs the whole chain per shard -- the
    self-consistent shard from `stream_fn(label + ":shard<k>")` and its own
    exogenous `mc.simulate` on *that shard's* time-weighted pool, with
    `shard.sizes(mc_ens, n_shards)[k]` members from
    `stream_fn(label + ":exog:shard<k>")` -- because the residual is a ratio
    through that step. The pooled record is the union's (`merge_runs`, and
    the concatenated exogenous ensembles), and the shards are independent
    replicas of the residual itself: `resid_exog_frac_excess_replica_se` is
    `sd(f_k) / sqrt(K)` over the shards' own residuals. `workers` as in
    `pyrometer.shard`.

    `gas` (a `physics.GASES` key) and `T_gas` select the bath of both the
    self-consistent run and the exogenous estimator; the defaults, N2 at
    `T_GAS`, are the store's.
    """
    from . import mc, physics
    mg, mg_da, pa_fn, T_gas = _bath(gas, T_gas)
    bath_kw = {"T_gas": T_gas, "mg": mg, "pseudoatom_mass_fn": pa_fn}
    ex_kw = {"T0": T_gas, "T_gas": T_gas, "mg": mg,
             "pseudoatom_mass_fn": pa_fn}
    headline = HEADLINE if headline is None else headline
    n_ens = N_ENS_PROD if n_ens is None else n_ens
    n_coll = N_COLL_PROD if n_coll is None else n_coll
    track_n = TRACK_N if track_n is None else track_n
    track_every = TRACK_EVERY if track_every is None else track_every
    mc_ens = MC_ENS if mc_ens is None else mc_ens
    mc_steps = MC_STEPS if mc_steps is None else mc_steps
    t0 = time.time()
    T_tr_est = T_gas + mg * (amp ** 2 / 2.0) / (3.0 * KB)
    sharded = n_shards is not None and int(n_shards) >= 2
    if sharded:
        from . import shard
        K = int(n_shards)
        sizes = shard.sizes(n_ens, K)
        ex_sizes = shard.sizes(mc_ens, K)
        if track_n > sizes[0]:
            raise ValueError("track_n={} exceeds shard 0's {} ions".format(
                track_n, sizes[0]))
        kw = dict(n_coll_target=n_coll, T_tr0=T_tr_est, T_int0=T_target,
                  burn_frac=0.3, snap_every=61, track_every=track_every,
                  **bath_kw, **headline)
        jobs = [(m_da, hc, ("coherent", amp, omega), stream_fn,
                 shard.shard_label(label, k),
                 shard.shard_label(label + ":exog", k), n, ex_sizes[k],
                 mc_steps, dict(kw, max_pool_rows=2_500_000 // K,
                      track_n=(track_n if k == 0 else 0)), ex_kw)
                for k, n in enumerate(sizes)]
        chains = shard.map_shards(_chain_job, jobs, workers)
        out = merge_runs([c[0] for c in chains], hc, m_da)
        u_ex = [c[1] for c in chains]
    else:
        rng = stream_fn(label)
        drv = CoherentDrive(amp, omega, rng, n_ens)
        out = run(m_da, hc, drv, rng, n_ens=n_ens, n_coll_target=n_coll,
                  T_tr0=T_tr_est, T_int0=T_target, burn_frac=0.3,
                  snap_every=61, track_n=track_n, track_every=track_every,
                  **bath_kw, **headline)
    amb = out["pools"]["amb"]
    rec = Record({k: out[k] for k in
                  ("n_ens", "n_coll_mean", "acceptance", "clip_count",
                   "T_int", "se_T_int", "sig_ratio", "sigma_T", "T_tr_xz",
                   "v2_amb", "se_v2_amb")})
    rec.update(label=label, omega=float(omega), amp=float(amp),
               T_target=float(T_target), n_amb=int(amb.shape[0]))
    rec["T_cm"] = float(T_cm_from_v2(out["v2_amb"], m_da, mg, T_gas))
    rec["T_steady_amb"] = float(physics.recoil_correct(
        physics.wannier_T_from_v2(out["v2_amb"], T_gas, mg), m_da, mg_da))
    rec["target_miss_K"] = rec["T_cm"] - float(T_target)

    if sharded:
        u = np.concatenate(u_ex)
    else:
        u, _, _, _ = mc.simulate(amb, m_da * DA, hc,
                                 stream_fn(label + ":exog"),
                                 n_ens=mc_ens, n_steps=mc_steps, **ex_kw)
    T_u, sig_ratio_ex, sigma_T_ex = mc.steady_state_report(u, hc, m_da,
                                                           mg_da)
    rec["T_u_amb"] = float(T_u)
    rec["sig_ratio_exog"] = float(sig_ratio_ex)
    rec["sigma_T_exog"] = float(sigma_T_ex)

    excess = rec["T_int"] - T_gas
    rec["resid_exog"] = rec["T_u_amb"] - rec["T_int"]
    rec["resid_exog_frac_excess"] = rec["resid_exog"] / excess
    rec["resid_analytic"] = rec["T_steady_amb"] - rec["T_int"]
    rec["resid_analytic_frac_excess"] = rec["resid_analytic"] / excess
    if sharded:
        f_k = []
        for (o, _), ue in zip(chains, u_ex):
            T_k = float(mc.steady_state_report(ue, hc, m_da, mg_da)[0])
            f_k.append((T_k - o["T_int"]) / (o["T_int"] - T_gas))
        f_k = np.array(f_k)
        rec["n_shards"] = K
        rec["resid_exog_frac_excess_shards"] = f_k.tolist()
        rec["resid_exog_frac_excess_replica_se"] = float(
            f_k.std(ddof=1) / np.sqrt(K))
        rec["se_T_int_replica"] = out["se_T_int_replica"]
        rec["se_v2_amb_replica"] = out["se_v2_amb_replica"]
    rec["bimodality_driven"] = bimodality(amb[:, 0])
    rec["nu_coll_model_s"] = float(
        out["n_coll_mean"] / float(out["trace"]["t_us"][-1] * 1e-6))
    rec["track"] = out["track"]
    rec["wall_s"] = time.time() - t0
    if verbose:
        print("  {:<22s} T_int {:7.2f}(+/-{:.2f})  T_cm {:7.2f} "
              "(miss {:+.2f})  T_u {:7.2f}  resid {:+5.2f} K ({:+.3%})  "
              "sig SC {:.3f} ex {:.3f}  {:4.0f} s".format(
                  label, rec["T_int"], rec["se_T_int"], rec["T_cm"],
                  rec["target_miss_K"], rec["T_u_amb"], rec["resid_exog"],
                  rec["resid_exog_frac_excess"], rec["sig_ratio"],
                  rec["sig_ratio_exog"], rec["wall_s"]), flush=True)
    return rec


def measure_correction(case, condition, hc, m_da, T_u_real, stream_fn,
                       T_u_ci95_real=None, seeds=SEEDS, ladder=OMEGA_LADDER,
                       nu_coll_real=None, dwell_taus_us=(0.9, 8.0),
                       source="measured in this session", verbose=True,
                       n_shards=None, workers=1, run_sizes=None,
                       gas="n2", T_gas=T_GAS):
    """Tune, match and measure one condition's correction; return a `Correction`.

    `condition` is a `diagnose_condition` record for the same condition (a
    pre-change licence record still reads): it supplies the drive target
    (`T_cm` and its sd) and the placement
    (`omega/nu_drag`) that make the model run *matched* rather than merely
    similar. `stream_fn(label)` supplies named generators (pass
    `pyrometer.rng.stream`).

    The measurement is three independent seeds at the condition's own
    placement, two target-tolerance edge runs at +/- sd(`T_cm`), and one
    run per `ladder` rung, so the reported uncertainty separates a
    statistical part (seed spread) from a matching part (target tolerance and
    placement, in quadrature). Nothing in the record refuses the measurement
    (lab record, task 230): `diagnostics_warning` on the record's shape class
    and longest-window `Q_het` is printed and raised as a `UserWarning` when it
    fires, and the correction is still made. The correction's `diagnostics`
    carry the readings it was judged from and the sentence as
    `warning_when_measured`; a reader re-judges on load.

    `n_shards` (lab record, task 108): `None` is the protocol every stored
    entry was measured with, unchanged. `n_shards >= 2` runs every
    `sc_vs_exogenous` of the protocol as that many shards (`workers` as in
    `pyrometer.shard`) and takes `sig_stat` from the primary runs' replica
    errors -- `sqrt(<se_k^2>) / sqrt(n_seeds)`, on `n_seeds (n_shards - 1)`
    degrees of freedom instead of the seed spread's `n_seeds - 1` -- keeping
    the seed spread in `detail` as the cross-check. Validated against
    independent runs on three stored conditions (that task's check V7:
    variance ratio 0.88 for f). The amplitude tuning stays unsharded; the
    expectation of f does not depend on the shard size, since ions never
    interact.

    `run_sizes` overrides any of `RUN_SIZES_PROD`'s run sizes (the
    self-consistent run, the amplitude tune, the exogenous estimator, the
    per-ion tracks), threaded to `tune_amplitude` and `sc_vs_exogenous`; the
    protocol's structure is unchanged. It exists so the whole workflow can be
    exercised in seconds. A result at any size other than the store's is
    stamped: `source` gets the `TOY_SIZE_SOURCE` prefix, `.extra` carries
    `toy_size: True` and the sizes (so the stamp survives `to_dict` and
    `load_correction`), and `Correction.toy_size` reads it.

    `gas` (a `physics.GASES` key) and `T_gas` are the bath the model runs in:
    the amplitude tune, every self-consistent run and the exogenous estimator
    all take it, so the defaults (N2 at `T_GAS`) are the protocol every
    stored entry was measured with and any other bath really is that bath.
    The bath is judged against `TIER3_DOMAIN` (`domain_verdict`) and the
    verdict written into `.extra["domain"]`, so it survives `to_dict` and
    `load_correction` and `Correction.domain` reads it. Outside the domain
    the measurement is still made and returned (lab record, task 225): the
    warning is printed (whatever `verbose` says) and raised as a
    `UserWarning`, and `source` gets an `OUT_OF_DOMAIN_SOURCE` prefix. The
    condition record is the caller's and is N2 by construction
    (`diagnose_condition`), which is part of what the warning means.

    Returns `(Correction, detail)` -- `detail` carries every run and the
    settings, for archiving next to the store entry.
    """
    unknown = set(run_sizes or {}) - set(RUN_SIZES_PROD)
    if unknown:
        raise ValueError("unknown run_sizes keys {}; the overridable sizes are "
                         "{}".format(sorted(unknown), sorted(RUN_SIZES_PROD)))
    sizes = dict(RUN_SIZES_PROD, **(run_sizes or {}))
    toy = sizes != RUN_SIZES_PROD
    mg, _, pa_fn, T_gas = _bath(gas, T_gas)
    bath = {"gas": str(gas).lower(), "T_gas": T_gas}
    verdict = domain_verdict(**bath)
    tune_kw = {"n_ens": sizes["n_ens_tune"], "n_coll": sizes["n_coll_tune"]}
    run_kw = {k: sizes[k] for k in ("n_ens", "n_coll", "mc_ens", "mc_steps",
                                    "track_n", "track_every")}
    if not isinstance(condition, Record):
        condition = renamed(condition)      # an archived record's old keys
    diag_in = diagnostics_of(condition)
    diag_warning = diagnostics_warning(diag_in.get("shape_class"),
                                       diag_in.get("Q_het_longest_window"))
    T_target = condition["T_cm"]
    sd_target = condition["sd_T_cm"]
    ratio_primary = condition["omega_over_nu_drag"]
    if ratio_primary is None:
        raise ValueError(
            "condition record for {} carries no omega/nu_drag placement; pass "
            "omega_rad_s to diagnose_condition so the drive can be matched "
            "rather than assumed.".format(case))
    nu_coll_real = condition["nu_coll_s"] if nu_coll_real is None \
        else nu_coll_real

    for w in (verdict["warning"], diag_warning):
        if w is not None:
            import warnings
            print("WARNING {}: {}".format(case, w), flush=True)
            warnings.warn("{}: {}".format(case, w), stacklevel=2)
    v2_tgt = _v2_target(T_target, m_da, mg, T_gas)
    nu_coll_m, gamma_m, nu_drag_m = model_rates(
        T_target, v2_tgt, m_da, mg=mg, pseudoatom_mass_fn=pa_fn, T_gas=T_gas)
    ratios = (ratio_primary,) + tuple(ladder)
    if verbose:
        print("{}: target T_cm {:.2f} +/- {:.2f} K; model nu_drag "
              "{:.3e}/s; primary omega/nu_drag {:.3f}".format(
                  case, T_target, sd_target, nu_drag_m, ratio_primary),
              flush=True)

    amps = {r: tune_amplitude(m_da, hc, r * nu_drag_m, T_target, stream_fn,
                              "{}:r{:g}".format(case, r),
                              n_iter=(4 if r < 3.0 else 2), verbose=verbose,
                              **tune_kw, **bath)
            for r in ratios}

    runs = []
    for seed in seeds:
        runs.append(sc_vs_exogenous(
            m_da, hc, ratio_primary * nu_drag_m, amps[ratio_primary],
            T_target, stream_fn, "{}:primary:s{}".format(case, seed),
            verbose=verbose, n_shards=n_shards, workers=workers, **run_kw,
            **bath))
        runs[-1]["role"] = "primary"
    exc_tgt = v2_tgt - 3.0 * KB * T_gas / (m_da * DA)
    for sign, role in ((+1, "target+"), (-1, "target-")):
        T_edge = T_target + sign * sd_target
        exc_edge = (_v2_target(T_edge, m_da, mg, T_gas)
                    - 3.0 * KB * T_gas / (m_da * DA))
        amp_edge = amps[ratio_primary] * float(np.sqrt(exc_edge / exc_tgt))
        runs.append(sc_vs_exogenous(
            m_da, hc, ratio_primary * nu_drag_m, amp_edge, T_edge, stream_fn,
            "{}:{}".format(case, role), verbose=verbose, n_shards=n_shards,
            workers=workers, **run_kw, **bath))
        runs[-1]["role"] = role
    for r in ladder:
        runs.append(sc_vs_exogenous(
            m_da, hc, r * nu_drag_m, amps[r], T_target, stream_fn,
            "{}:omega{:g}".format(case, r), verbose=verbose,
            n_shards=n_shards, workers=workers, **run_kw, **bath))
        runs[-1]["role"] = "omega{:g}".format(r)

    # the model's own heterogeneity at dwell windows matched, in collision
    # count, to the real file's -- the dwell-window diagnostic run on the model
    for rec in runs:
        for tau_us in dwell_taus_us:
            n_coll_eq = tau_us * 1e-6 * nu_coll_real
            q, n_ok = qhet_tracks(rec["track"], n_coll_eq
                                  / rec["nu_coll_model_s"], mg=mg,
                                  T_gas=T_gas)
            rec["Q_het_model_{}us_eq".format(tau_us)] = q
            rec["Q_het_model_{}us_eq_nions".format(tau_us)] = n_ok
        rec.pop("track", None)

    prim = [r for r in runs if r["role"] == "primary"]
    f_seeds = np.array([r["resid_exog_frac_excess"] for r in prim])
    f_mean = float(f_seeds.mean())
    sd_seed = float(f_seeds.std(ddof=1))
    if n_shards is not None and int(n_shards) >= 2:
        se_rep = np.array([r["resid_exog_frac_excess_replica_se"]
                           for r in prim])
        sig_stat = float(np.sqrt(np.mean(se_rep ** 2)) / np.sqrt(len(prim)))
        sig_stat_method = "shard replicas"
    else:
        sig_stat = float(sd_seed / np.sqrt(len(prim)))
        sig_stat_method = "seed spread"
    edges = {r["role"]: r["resid_exog_frac_excess"] for r in runs
             if r["role"].startswith("target")}
    d_target = abs(edges["target+"] - edges["target-"]) / 2.0
    f_rungs = {r["role"]: r["resid_exog_frac_excess"] for r in runs
               if r["role"].startswith("omega")}
    d_omega = max(abs(v - f_mean) for v in f_rungs.values())
    sig_match = float(np.hypot(d_target, d_omega))

    if verdict["warning"] is not None:
        source = OUT_OF_DOMAIN_SOURCE.format(bath["gas"], T_gas) + source
    corr = Correction(
        case, f=f_mean, sig_stat=sig_stat, sig_match=sig_match,
        source=(TOY_SIZE_SOURCE + source if toy else source),
        T_u_measured=T_u_real,
        T_u_ci95_measured=T_u_ci95_real,
        omega_over_nu_drag=ratio_primary,
        diagnostics={
            "shape_class": diag_in.get("shape_class"),
            "Q_het_dwell_max": diag_in.get("Q_het_dwell_max"),
            "Q_het_longest_window": diag_in.get("Q_het_longest_window"),
            "bimodality_time_weighted": diag_in.get("bimodality_time_weighted"),
            # which stream the target and the bimodality were read on (lab
            # record, task 138); absent on entries measured before the field
            # existed, all read on the de-weighted collision stream
            "time_weighted_path": diag_in.get("time_weighted_path"),
            "bimodality_undetermined": diag_in.get("bimodality_undetermined"),
            "warning_when_measured": diag_warning})
    corr.extra = {DOMAIN_KEY: dict(verdict), FIT_KEY: fit_stamp(gas)}
    if toy:
        corr.extra.update({"toy_size": True, "run_sizes": dict(sizes)})
    detail = MeasurementDetail({
        "case": case, "T_target": T_target, "sd_target": sd_target,
        "time_weighted_path": diag_in.get("time_weighted_path"),
        "ratio_primary": ratio_primary, "nu_coll_model_s": nu_coll_m,
        "gamma_drag_model": gamma_m, "nu_drag_model_s": nu_drag_m,
        "f_primary_seeds": f_seeds.tolist(), "sd_seed": sd_seed,
        "sig_stat_method": sig_stat_method,
        "sig_stat_seed_spread": float(sd_seed / np.sqrt(len(prim))),
        "f_target_edges": edges, "d_target": float(d_target),
        "f_omega_rungs": f_rungs, "d_omega_full": float(d_omega),
        "settings": {"headline": dict(HEADLINE), "n_ens": sizes["n_ens"],
                     "n_coll": sizes["n_coll"], "mc_ens": sizes["mc_ens"],
                     "mc_steps": sizes["mc_steps"],
                     "run_sizes": dict(sizes), "toy_size": toy,
                     "n_shards": n_shards, "gas": bath["gas"],
                     "T_gas": T_gas,
                     "ratios": [float(r) for r in ratios]},
        "domain": dict(verdict),
        "runs": runs,
    })
    if T_u_real is not None:
        detail["T_u_f"] = float(corr.apply(T_u_real, T_gas))
        detail["sd_T_u_f"] = float(np.hypot(
            corr.uncertainty_K(T_u_real, T_gas),
            0.0 if T_u_ci95_real is None else T_u_ci95_real / 1.96))
    if verbose:
        print("{}: f = {:+.4f} (stat {:.4f}, match {:.4f})  {}".format(
            case, f_mean, sig_stat, sig_match,
            "in band" if BAND[0] <= f_mean <= BAND[1] else "OUTSIDE band"),
            flush=True)
    return corr, detail


def zero_field_control(m_da, hc, rng, n_ens=N_ENS_PROD, n_coll=12000,
                       tol_K=1.1, headline=None, mg=MG,
                       pseudoatom_mass_fn=pseudoatom_mass_n2):
    """The control every dynamics variant must pass: no drive, no correction.

    Initialised exactly at the bath temperature, a defensible self-consistent
    dynamics holds it there with **no** recoil correction applied; the offset
    is the variant's detailed-balance violation. `tol_K` is the pass band the
    headline variant was selected on (lab record, task 15). `mg` /
    `pseudoatom_mass_fn` select the bath gas, as in `run()`.
    """
    headline = HEADLINE if headline is None else headline
    out = run(m_da, hc, NoDrive(), rng, n_ens=n_ens, n_coll_target=n_coll,
              T_tr0=T_GAS, T_int0=T_GAS, burn_frac=0.3, snap_every=61,
              mg=mg, pseudoatom_mass_fn=pseudoatom_mass_fn, **headline)
    return {"T_int": out["T_int"], "se_T_int": out["se_T_int"],
            "sig_ratio": out["sig_ratio"], "v2_amb": out["v2_amb"],
            "n_coll_mean": out["n_coll_mean"],
            "acceptance": out["acceptance"], "clip_count": out["clip_count"],
            "T_tr_all": float(m_da * DA * out["v2_amb"] / (3.0 * KB)),
            "dT_vs_bath": out["T_int"] - T_GAS,
            "passes": bool(abs(out["T_int"] - T_GAS) <= tol_K),
            "tol_K": tol_K, "variant": dict(headline), "mg": float(mg)}


__all__ = ["NoDrive", "CoherentDrive", "DriftDrive", "NoiseDrive", "run",
           "HEADLINE", "NU_REF_DEFAULT", "SIG_G", "T_cm_from_v2",
           "Correction", "CORRECTIONS", "BAND", "BAND_NOTE", "correction",
           "load_correction",
           "measured_cases", "ion_of", "ION_CODES", "bimodality", "diagnose_condition",
           "ConditionRecord", "diagnostics_of", "diagnostics_warning",
           "LicenceRetiredError", "RETIRED_NAMES", "legacy_diagnostics",
           "nu_ref_from_rate", "condition_clock",
           "model_rates", "tune_amplitude", "qhet_tracks",
           "sc_vs_exogenous", "measure_correction", "zero_field_control",
           "RUN_SIZES_PROD", "TOY_SIZE_SOURCE",
           "TIER3_DOMAIN", "DOMAIN_KEY", "OUT_OF_DOMAIN_SOURCE",
           "domain_verdict",
           "make_drive", "run_sharded", "merge_runs",
           "Q_HET_WIDTH_THRESHOLD", "Q_HET_WARN_MAX",
           "BIMODALITY_MIN_SPAN_US", "BIMODALITY_REPLICATIONS",
           "LEGACY_UNLICENSED"]


def __getattr__(name):
    """A retired licence name raises `LicenceRetiredError` naming what
    replaced it (lab record, task 231); a renamed name resolves with a
    warning (`pyrometer.deprecated`); anything else is an AttributeError."""
    if name in RETIRED_NAMES and name not in ("licensed", "licence",
                                              "reasons", "gates", "verdict"):
        raise _retired(name)
    return deprecated.module_attribute(__name__, name)

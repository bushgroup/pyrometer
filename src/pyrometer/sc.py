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

The width the exogenous pathway reports is the *i.i.d.* width, canonical by
construction; the width the ion has under its own time-ordered driving is a
separate store, `ORDERED_WIDTHS` (lab record, task 125; its `hold-` entries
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

* `amb`  -- ion velocities at candidate times: the ambient (time-averaged)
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
(`T_amb_E_from_v2`, `_v2_target`, `_base_amp`, `model_rates`, `qhet_tracks`)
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
    (ambient sample of every ion + SIMION-rule pipe acceptance on the same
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

        # --- observation snapshot (ambient + SIMION-rule pipe) -----------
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


def T_amb_E_from_v2(v2_amb, m_da, mg=MG, T_gas=T_GAS):
    """mu <s^2>_amb / (3 kB) with <s^2> = <v^2>_amb + 3 kB T_gas/m_g."""
    mi = m_da * DA
    mu = mi * mg / (mi + mg)
    return mu * (v2_amb + 3.0 * KB * T_gas / mg) / (3.0 * KB)


# ---------------------------------------------------------------------------
# The per-condition correction store (tier 3).
#
# Tier 2 -- the ambient-driven exogenous MC plus `physics.recoil_correct` --
# reads high against this module's steady state by a few per cent of the
# excess over T_gas. Pooled over synthetic coherent and Boltzmann-type
# conditions that residual is the standing band, quoted as a systematic
# (lab record, task 15); measured *per condition* it becomes a correction
# (lab record, task 50), which is what this store holds.
#
# Each entry is one condition, keyed by its benchmark case name, carrying
#
#   f              the residual as a fraction of the excess, so that
#                  corrected T = T_gas + (T_u - T_gas)/(1 + f);
#   sig_stat       seed spread / sqrt(n_seeds) at the matched placement;
#   sig_match      drive-matching uncertainty: the target-tolerance edge runs
#                  (at +/- the measured sd of the condition's own T_amb_E)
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
    return out


class Correction:
    """One condition's measured exogenous-driving error: a tier-3 correction.

    `apply(T_u)` returns the tier-3 temperature; `uncertainty_K(T_u)` the
    Kelvin uncertainty that the correction itself contributes to it.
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
        self.diagnostics = dict(diagnostics or {})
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
    """
    import json
    with open(path, encoding="utf-8") as fh:
        return Correction.from_dict(json.load(fh))


# The store was grown in two passes on the post-collision files -- six
# 2+ bradykinin CLOCK conditions of the generated guard sweep (lab record,
# task 50), then every other condition of the 5-70 V bk-2plus guard axis the
# licence admitted, 28 of 34 (task 70; 47, 48, 54, 55, 60 and 70 V failed the
# ambient-bimodality leg on their plateau then) -- with the drive tuned to
# each condition's own measured `T_amb_E`, three independent seeds at the
# condition's own omega/nu_drag placement, edge runs at +/- sd(T_amb_E), and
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
# with driving and, past the standing band's ceiling, by less than its own
# uncertainty, which is why a per-condition value is preferred over the band
# there.
_T130 = ("lab record, task 130 (pre-collision re-measurement of the store), "
         "correct-<case>.json")

CORRECTIONS = {c.case: c for c in [
    Correction(
        "BK-sweep-05V", f=0.038458422900183434,
        sig_stat=0.0011165541041907, sig_match=0.01170879478659642,
        source=_T130, dataset="BK-sweep 5Vgact",
        T_u_measured=390.86930981541707, T_u_ci95_measured=0.654213439913478,
        omega_over_nu_drag=1.0298794252344439,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.00344108334073781,
                     "Q_het_longest_window": 0.0007651430508275116,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-10V", f=0.03754230246393172,
        sig_stat=0.0025175339949988643, sig_match=0.008477590531231998,
        source=_T130, dataset="BK-sweep 10Vgact",
        T_u_measured=440.75207967304743, T_u_ci95_measured=0.6746761728421111,
        omega_over_nu_drag=0.9451105164784582,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.003279659919536531,
                     "Q_het_longest_window": 0.0001507077054373481,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-15V", f=0.04069662358913397,
        sig_stat=0.000976833792774742, sig_match=0.0021468941269713387,
        source=_T130,
        T_u_measured=490.1901539586174, T_u_ci95_measured=1.0589105673613963,
        omega_over_nu_drag=0.8803783465218484,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002887929485087436,
                     "Q_het_longest_window": 0.00046704548474634357,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-20V", f=0.04302472882396519,
        sig_stat=0.00011740783018387425, sig_match=0.0014522702177307745,
        source=_T130, dataset="BK-sweep 20Vgact",
        T_u_measured=543.1037740433251, T_u_ci95_measured=0.7403790287693637,
        omega_over_nu_drag=0.8234209653270768,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0035074346463991094,
                     "Q_het_longest_window": 0.0005954038783491398,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-25V", f=0.04312314054162943,
        sig_stat=0.0011079800791459554, sig_match=0.0021455659140231483,
        source=_T130, dataset="BK-sweep 25Vgact",
        T_u_measured=591.914500654071, T_u_ci95_measured=0.639413270556032,
        omega_over_nu_drag=0.7800767964494008,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003249942952531581,
                     "Q_het_longest_window": 0.0005083448141457921,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-30V", f=0.04493173557651651,
        sig_stat=0.0008962066876749794, sig_match=0.003694737988894898,
        source=_T130, dataset="BK-sweep 30Vgact",
        T_u_measured=639.4276598238968, T_u_ci95_measured=0.47375538069850026,
        omega_over_nu_drag=0.7406095191916292,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002883640834977771,
                     "Q_het_longest_window": 0.00033775150512249484,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-31V", f=0.0440195752179068,
        sig_stat=0.0008380159135542226, sig_match=0.002100197204349619,
        source=_T130, dataset="BK-sweep 31Vgact",
        T_u_measured=655.2092062687412, T_u_ci95_measured=0.8456968187715671,
        omega_over_nu_drag=0.7314858145604578,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0032803109795106872,
                     "Q_het_longest_window": 0.00023868873976982065,
                     "bimodality_ambient": 1.0088559880103514}),
    Correction(
        "BK-sweep-32V", f=0.04366484269602274,
        sig_stat=0.0006673676096090132, sig_match=0.0007885293858584529,
        source=_T130, dataset="BK-sweep 32Vgact",
        T_u_measured=656.6691789200046, T_u_ci95_measured=0.8185754018598244,
        omega_over_nu_drag=0.7298792413556232,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002756070011937396,
                     "Q_het_longest_window": 0.0006306151529350728,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-33V", f=0.04559435243899287,
        sig_stat=0.000984516273156575, sig_match=0.0007964823545412502,
        source=_T130, dataset="BK-sweep 33Vgact",
        T_u_measured=679.3810373074775, T_u_ci95_measured=1.001286377014431,
        omega_over_nu_drag=0.7140155848153187,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0036872910234378962,
                     "Q_het_longest_window": 0.000989962480856215,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-34V", f=0.04694410568220846,
        sig_stat=0.0002978999590776214, sig_match=0.003868403703873527,
        source=_T130, dataset="BK-sweep 34Vgact",
        T_u_measured=687.2198263908656, T_u_ci95_measured=0.8191995862822463,
        omega_over_nu_drag=0.7103538606934494,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0024260292959929135,
                     "Q_het_longest_window": 0.0002711487368399313,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-35V", f=0.04519499654391867,
        sig_stat=0.0011547865302334627, sig_match=0.001489851374110156,
        source=_T130,
        T_u_measured=694.7474807887673, T_u_ci95_measured=0.6357785765847476,
        omega_over_nu_drag=0.7040586843011206,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003028150978963098,
                     "Q_het_longest_window": 0.0003162937562054337,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-36V", f=0.04442654284559825,
        sig_stat=0.0006261053830542402, sig_match=0.0022945840604916335,
        source=_T130, dataset="BK-sweep 36Vgact",
        T_u_measured=707.3549105595977, T_u_ci95_measured=0.9767804722315339,
        omega_over_nu_drag=0.6964705380057619,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00313501494222169,
                     "Q_het_longest_window": 0.0005352597607392517,
                     "bimodality_ambient": 1.0237345281930736}),
    Correction(
        "BK-sweep-37V", f=0.04515658927139654,
        sig_stat=0.00040625695049372655, sig_match=0.002442577041121155,
        source=_T130, dataset="BK-sweep 37Vgact",
        T_u_measured=716.962990330496, T_u_ci95_measured=1.067813985413811,
        omega_over_nu_drag=0.6912428737302044,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0028542177336624585,
                     "Q_het_longest_window": 0.0003301075239276185,
                     "bimodality_ambient": 1.0060005357621151},
        note='37 V is a dense-guard plateau: it has a dataset but no benchmark case, so this key names the condition rather than an entry of pyrometer.benchmark.CASES.'),
    Correction(
        "BK-sweep-38V", f=0.04551898957583844,
        sig_stat=0.0004891509324195065, sig_match=0.0032416861733104325,
        source=_T130, dataset="BK-sweep 38Vgact",
        T_u_measured=723.7709962248748, T_u_ci95_measured=0.519071252648312,
        omega_over_nu_drag=0.6866275798524681,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002178012105397253,
                     "Q_het_longest_window": 0.00039118817787501755,
                     "bimodality_ambient": 1.0491346265536001}),
    Correction(
        "BK-sweep-39V", f=0.04523679512889426,
        sig_stat=0.00010040654668980648, sig_match=0.0012862574014670788,
        source=_T130, dataset="BK-sweep 39Vgact",
        T_u_measured=733.1349038021006, T_u_ci95_measured=0.984421519791152,
        omega_over_nu_drag=0.681805719376029,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0021346041644054324,
                     "Q_het_longest_window": -0.00020829919692096297,
                     "bimodality_ambient": 1.0150316035480957}),
    Correction(
        "BK-sweep-40V", f=0.04739293660071101,
        sig_stat=0.00035238464729299364, sig_match=0.004848446497014733,
        source=_T130,
        T_u_measured=742.410979716675, T_u_ci95_measured=0.8510310030241264,
        omega_over_nu_drag=0.6747794734927179,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0026815776559753392,
                     "Q_het_longest_window": 0.0004020804385457253,
                     "bimodality_ambient": 1.0462408516300732}),
    Correction(
        "BK-sweep-41V", f=0.04716935344962244,
        sig_stat=0.0004601045001283332, sig_match=0.0036526551743204607,
        source=_T130, dataset="BK-sweep 41Vgact",
        T_u_measured=757.856278540144, T_u_ci95_measured=0.7293177004496547,
        omega_over_nu_drag=0.6673040142059249,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002555400765682574,
                     "Q_het_longest_window": -0.0002146387873591022,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-42V", f=0.04763909429120645,
        sig_stat=0.00018732281800031177, sig_match=0.005095180854579402,
        source=_T130, dataset="BK-sweep 42Vgact",
        T_u_measured=769.2651872476815, T_u_ci95_measured=0.7613772536905542,
        omega_over_nu_drag=0.6606366505163861,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002121103150789496,
                     "Q_het_longest_window": 0.0001146314314638552,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-43V", f=0.0475958208057963,
        sig_stat=0.00039357188051100336, sig_match=0.003667548389454698,
        source=_T130, dataset="BK-sweep 43Vgact",
        T_u_measured=781.2986867901109, T_u_ci95_measured=1.44894113139795,
        omega_over_nu_drag=0.6542999275149636,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0030103403704161815,
                     "Q_het_longest_window": -0.00030955203157826837,
                     "bimodality_ambient": 1.0167673351050979}),
    Correction(
        "BK-sweep-44V", f=0.04641712811720891,
        sig_stat=0.0005238309109102184, sig_match=0.002037915291931486,
        source=_T130, dataset="BK-sweep 44Vgact",
        T_u_measured=787.4087502304498, T_u_ci95_measured=1.1879186978129679,
        omega_over_nu_drag=0.6540842304712803,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029014443433615553,
                     "Q_het_longest_window": 0.0008995950046488368,
                     "bimodality_ambient": 1.021741226378712}),
    Correction(
        "BK-sweep-45V", f=0.04800570788961452,
        sig_stat=0.0007867014158153503, sig_match=0.0029816204772844536,
        source=_T130,
        T_u_measured=802.7401630472884, T_u_ci95_measured=0.8168343867932285,
        omega_over_nu_drag=0.6454201164783363,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002375030137007877,
                     "Q_het_longest_window": 0.00031151755511044826,
                     "bimodality_ambient": 1.045462363125603}),
    Correction(
        "BK-sweep-46V", f=0.04855945923417377,
        sig_stat=0.0009124855330586089, sig_match=0.004194890058777822,
        source=_T130, dataset="BK-sweep 46Vgact",
        T_u_measured=817.4931645537151, T_u_ci95_measured=1.0187146980261004,
        omega_over_nu_drag=0.6368332957898261,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0016277962255594027,
                     "Q_het_longest_window": -6.368285750158079e-05,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-49V", f=0.04873345874880732,
        sig_stat=0.0004291265381060749, sig_match=0.003898608546382515,
        source=_T130, dataset="BK-sweep 49Vgact",
        T_u_measured=847.5456937357853, T_u_ci95_measured=0.4561365435440053,
        omega_over_nu_drag=0.6247353276347698,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0010271415889124497,
                     "Q_het_longest_window": 0.0002515851034468779,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-50V", f=0.048633707073309364,
        sig_stat=0.0009575631037325949, sig_match=0.0035259601524138093,
        source=_T130,
        T_u_measured=858.8118922870951, T_u_ci95_measured=1.1559964733602137,
        omega_over_nu_drag=0.6191768994220705,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0017231418008766374,
                     "Q_het_longest_window": 0.00033821776689658457,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-51V", f=0.04923717957728321,
        sig_stat=0.0007921843262026316, sig_match=0.0048956789189041824,
        source=_T130, dataset="BK-sweep 51Vgact",
        T_u_measured=870.904974512482, T_u_ci95_measured=1.206157978166584,
        omega_over_nu_drag=0.6126867347316105,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0018382182044794767,
                     "Q_het_longest_window": 0.0002070235079711216,
                     "bimodality_ambient": 1.0}),
    Correction(
        "BK-sweep-52V", f=0.04906140357890334,
        sig_stat=0.0012134960719596705, sig_match=0.00405623523802626,
        source=_T130, dataset="BK-sweep 52Vgact",
        T_u_measured=882.8799518613564, T_u_ci95_measured=1.0774066345286817,
        omega_over_nu_drag=0.6078573178436887,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0015709476076538635,
                     "Q_het_longest_window": 6.998943404934209e-05,
                     "bimodality_ambient": 1.4820687809447344,
                     "legacy_refused_on_this_plateau": True}),
    Correction(
        "BK-sweep-53V", f=0.04881414501795193,
        sig_stat=0.00014192464841594583, sig_match=0.005214581395680396,
        source=_T130, dataset="BK-sweep 53Vgact",
        T_u_measured=888.3721413131503, T_u_ci95_measured=0.7487123807406589,
        omega_over_nu_drag=0.6050094952584826,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0013969404871664222,
                     "Q_het_longest_window": -3.935946551460522e-05,
                     "bimodality_ambient": 1.4146974811737139,
                     "legacy_refused_on_this_plateau": True}),
    Correction(
        "BK-sweep-65V", f=0.05097985720872602,
        sig_stat=0.0009486083669710343, sig_match=0.007350453299156349,
        source=_T130, dataset="BK-sweep 65Vgact",
        T_u_measured=1051.0526955002324, T_u_ci95_measured=1.3161943449546845,
        omega_over_nu_drag=0.5495875305576706,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002213584045333287,
                     "Q_het_longest_window": 1.6545917789983328e-07,
                     "bimodality_ambient": 1.190436676693292}),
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
# whole-flight ambient bimodality, `f_w_3200us` the pooled fraction of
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
# that replication (`BIMODALITY_REPLICATIONS`). 42-46 V's f sits just above
# BAND's ceiling and is stored as measured. Until lab record, task 230 the
# retired licence held 43-46 V at tier 2; every entry here is tier 3 now, and
# `diagnostics["legacy_licensed"]` records the retired verdict. Nothing above
# 46 V is re-measured here. Ordered widths: `ordered_width`.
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
        "hold-BK-sweep-05V", f=0.038061632847864374,
        sig_stat=0.0013209487159952917, sig_match=0.005828550589267492,
        source=_T171, dataset="BK-hold 5Vgact r0",
        T_u_measured=385.20423027066545, T_u_ci95_measured=0.569788771865052,
        omega_over_nu_drag=1.0382293192993568,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.003548595982184329,
                     "Q_het_longest_window": 0.0008737646530971419,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-06V", f=0.03753820900723482,
        sig_stat=0.00104447638103509, sig_match=0.005188715555819043,
        source=_T171, dataset="BK-hold 6Vgact r0",
        T_u_measured=394.77848769190126, T_u_ci95_measured=0.5884242931746905,
        omega_over_nu_drag=1.0213549576845675,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.0035769737971554595,
                     "Q_het_longest_window": 0.00042534343523226484,
                     "bimodality_ambient": 1.0060153913364855,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-07V", f=0.030836417570595475,
        sig_stat=0.002138233954644628, sig_match=0.006991891604310899,
        source=_T171, dataset="BK-hold 7Vgact r0",
        T_u_measured=409.85802389364045, T_u_ci95_measured=0.641583158768439,
        omega_over_nu_drag=0.9928248119789964,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029034114396885515,
                     "Q_het_longest_window": 0.00043393646760510297,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-08V", f=0.03378227990155949,
        sig_stat=0.0015745961882092001, sig_match=0.0019081043524142687,
        source=_T171, dataset="BK-hold 8Vgact r0",
        T_u_measured=415.37392603783735, T_u_ci95_measured=0.4160230163276059,
        omega_over_nu_drag=0.9822789332006002,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00350016457268644,
                     "Q_het_longest_window": 0.0005454336640233132,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-09V", f=0.038970799111008,
        sig_stat=0.0019122149087569514, sig_match=0.00797636507427155,
        source=_T171, dataset="BK-hold 9Vgact r0",
        T_u_measured=429.36892151917107, T_u_ci95_measured=0.45070692494944753,
        omega_over_nu_drag=0.9610623106818331,
        diagnostics={"shape_class": "boltzmann", "Q_het_dwell_max": 0.004416830251705452,
                     "Q_het_longest_window": 0.0009445118947907001,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-10V", f=0.04111007485076902,
        sig_stat=0.0015888375100114073, sig_match=0.004149613710049214,
        source=_T234, dataset="BK-hold 10Vgact r0",
        T_u_measured=438.7590185151275, T_u_ci95_measured=0.4877766896807181,
        omega_over_nu_drag=0.9472837315206983,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004176250696619844,
                     "Q_het_longest_window": 3.5348028679636094e-05,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04015851432125384, 'sig_stat': 0.0008734589667248195, 'sig_match': 0.006819315416006124, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 438.7590185151275}, 'r1': {'f': 0.0420616353802842, 'sig_stat': 0.0030552721591251093, 'sig_match': 0.0043303860407831974, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 438.85715666909897}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-11V", f=0.03532228077833477,
        sig_stat=0.0003482309391200008, sig_match=0.0028292665425405875,
        source=_T171, dataset="BK-hold 11Vgact r0",
        T_u_measured=450.6872302317291, T_u_ci95_measured=0.6386515456945175,
        omega_over_nu_drag=0.9298543779677658,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0033951410363545226,
                     "Q_het_longest_window": -0.00024215720684686812,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-12V", f=0.03635719305601626,
        sig_stat=0.0015237810215446466, sig_match=0.005485802460007785,
        source=_T171, dataset="BK-hold 12Vgact r0",
        T_u_measured=461.28274970832257, T_u_ci95_measured=0.790036947917705,
        omega_over_nu_drag=0.9142207110049723,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0036484629020570635,
                     "Q_het_longest_window": 0.0008061850209038797,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-13V", f=0.03843326202298983,
        sig_stat=0.0009279786356836166, sig_match=0.0054999966093975065,
        source=_T171, dataset="BK-hold 13Vgact r0",
        T_u_measured=472.32108244051744, T_u_ci95_measured=0.48085634723852383,
        omega_over_nu_drag=0.9006593524387431,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003228931747534099,
                     "Q_het_longest_window": 0.00044274168565785576,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-14V", f=0.04221597420398097,
        sig_stat=0.0019973130105351523, sig_match=0.007372418694201632,
        source=_T171, dataset="BK-hold 14Vgact r0",
        T_u_measured=482.72630284393875, T_u_ci95_measured=0.7939902858326797,
        omega_over_nu_drag=0.887983726158295,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003747020787345913,
                     "Q_het_longest_window": 0.00020264970529632008,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-15V", f=0.04125031043980285,
        sig_stat=0.0009473280903993908, sig_match=0.0032714138673567796,
        source=_T234, dataset="BK-hold 15Vgact r0",
        T_u_measured=489.9919204759507, T_u_ci95_measured=0.7656568843919568,
        omega_over_nu_drag=0.8824748576094239,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003514805492092669,
                     "Q_het_longest_window": 0.0005260526873037047,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.040469775479139096, 'sig_stat': 0.0013077438822645087, 'sig_match': 0.0063181197759953015, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 489.9919204759507}, 'r1': {'f': 0.04203084540046661, 'sig_stat': 0.0013709587819620164, 'sig_match': 0.0006730660911385783, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 495.814398354683}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-16V", f=0.0374911194085231,
        sig_stat=0.0005146768892645979, sig_match=0.003203317447755056,
        source=_T234, dataset="BK-hold 16Vgact r0",
        T_u_measured=500.8744419535657, T_u_ci95_measured=0.7291214397851811,
        omega_over_nu_drag=0.8669456754570272,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0023494989437839293,
                     "Q_het_longest_window": 0.00044333283442877266,
                     "bimodality_ambient": 1.0042640788119352,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.036755036869442696, 'sig_stat': 0.0009576516461329716, 'sig_match': 0.003908431036406324, 'bimodality_ambient': 1.0042640788119352, 'legacy_plateau_licensed': True, 'T_u_measured': 500.8744419535657}, 'r1': {'f': 0.038227201947603505, 'sig_stat': 0.0003774553298486356, 'sig_match': 0.004858175326258557, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 500.640380534468}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-17V", f=0.03705637738352818,
        sig_stat=0.0010002578136345112, sig_match=0.0036265878663693453,
        source=_T234, dataset="BK-hold 17Vgact r0",
        T_u_measured=514.3035362623292, T_u_ci95_measured=0.3342180975902376,
        omega_over_nu_drag=0.8522822079788785,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003942519501679652,
                     "Q_het_longest_window": 0.00041781275810527516,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.0369237027990328, 'sig_stat': 0.001964225673538054, 'sig_match': 0.0054115673602909515, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 514.3035362623292}, 'r1': {'f': 0.03718905196802356, 'sig_stat': 0.000379315539309357, 'sig_match': 0.0048221454492309735, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 513.3273928516768}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-18V", f=0.04005435898625241,
        sig_stat=0.0006446307709505557, sig_match=0.0031486490933435745,
        source=_T234, dataset="BK-hold 18Vgact r0",
        T_u_measured=524.7007044657947, T_u_ci95_measured=0.6111366848477143,
        omega_over_nu_drag=0.8402446184912346,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003989040253373554,
                     "Q_het_longest_window": 0.000530005119485745,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.03949643606640081, 'sig_stat': 0.0011858697635910261, 'sig_match': 0.0032147151357516746, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 524.7007044657947}, 'r1': {'f': 0.04061228190610402, 'sig_stat': 0.0005058737265620688, 'sig_match': 0.005298722403564787, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 521.4856706463382}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-19V", f=0.0414556333506412,
        sig_stat=0.001036189118460536, sig_match=0.0035076870972310784,
        source=_T234, dataset="BK-hold 19Vgact r0",
        T_u_measured=534.3699335963641, T_u_ci95_measured=0.8462122519598463,
        omega_over_nu_drag=0.8298088594454766,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003600823550246911,
                     "Q_het_longest_window": 0.0006836792994302041,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04241164641035769, 'sig_stat': 0.001246982032536348, 'sig_match': 0.005392218701536564, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 534.3699335963641}, 'r1': {'f': 0.04049962029092472, 'sig_stat': 0.001655230306451525, 'sig_match': 0.004060001069178553, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 539.0192130016159}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-20V", f=0.041484697026889915,
        sig_stat=0.0007970377735684619, sig_match=0.001885789549587812,
        source=_T234, dataset="BK-hold 20Vgact r0",
        T_u_measured=543.0920886732252, T_u_ci95_measured=0.8329107328682134,
        omega_over_nu_drag=0.8225439388428565,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00323237245478562,
                     "Q_het_longest_window": 0.00029718950954625464,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04122565055551789, 'sig_stat': 0.0008023679589229157, 'sig_match': 0.0030017449054260967, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 543.0920886732252}, 'r1': {'f': 0.04174374349826194, 'sig_stat': 0.0013774187847106476, 'sig_match': 0.0022239415744946395, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 545.9895254258906}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-21V", f=0.039969294068098814,
        sig_stat=0.0021222745164071154, sig_match=0.0025286339083052892,
        source=_T171, dataset="BK-hold 21Vgact r0",
        T_u_measured=552.3716632035785, T_u_ci95_measured=1.069631038979749,
        omega_over_nu_drag=0.8116656067281692,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0028441080900053635,
                     "Q_het_longest_window": 0.000214697753049774,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-22V", f=0.043045155522304646,
        sig_stat=0.0007014215406567725, sig_match=0.0037123790660392665,
        source=_T171, dataset="BK-hold 22Vgact r0",
        T_u_measured=571.0876542747804, T_u_ci95_measured=1.0997542814044683,
        omega_over_nu_drag=0.7971112032784081,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004047001881718971,
                     "Q_het_longest_window": 0.0012908187240226743,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1}),
    Correction(
        "hold-BK-sweep-23V", f=0.0430010527737609,
        sig_stat=0.0009084562805409601, sig_match=0.0011982194949918432,
        source=_T234, dataset="BK-hold 23Vgact r0",
        T_u_measured=576.439122605801, T_u_ci95_measured=0.5939063778763363,
        omega_over_nu_drag=0.7912352156492463,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0031917163100753407,
                     "Q_het_longest_window": -0.00030223605914226416,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04288552412170798, 'sig_stat': 0.0008500856641700698, 'sig_match': 0.0013350006880158494, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 576.439122605801}, 'r1': {'f': 0.043116581425813816, 'sig_stat': 0.0016057788198222673, 'sig_match': 0.0019766905468308854, 'bimodality_ambient': 1.0051546391752577, 'legacy_plateau_licensed': True, 'T_u_measured': 576.1800126391173}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-24V", f=0.041835643343549875,
        sig_stat=0.0009647918129265669, sig_match=0.0016834343702513477,
        source=_T234, dataset="BK-hold 24Vgact r0",
        T_u_measured=589.0281279474111, T_u_ci95_measured=1.0647682396895508,
        omega_over_nu_drag=0.7826773385074014,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0027632492916317974,
                     "Q_het_longest_window": 0.000314583229663599,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04251033034551421, 'sig_stat': 0.0015797100757290292, 'sig_match': 0.0007132454962255021, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 589.0281279474111}, 'r1': {'f': 0.041160956341585536, 'sig_stat': 0.0011080654519479934, 'sig_match': 0.0030010457802922192, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 589.0833766505668}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-25V", f=0.04316172582942022,
        sig_stat=0.000881935101229728, sig_match=0.002852066208947719,
        source=_T234, dataset="BK-hold 25Vgact r0",
        T_u_measured=601.6630083233101, T_u_ci95_measured=0.8317108278648585,
        omega_over_nu_drag=0.7707014756767224,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003051869416315502,
                     "Q_het_longest_window": 0.00017203130473427734,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04424590690378071, 'sig_stat': 0.0010665148153854687, 'sig_match': 0.002460763232057789, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 601.6630083233101}, 'r1': {'f': 0.042077544755059725, 'sig_stat': 0.0014049143175609187, 'sig_match': 0.00466690224331218, 'bimodality_ambient': 1.0124454148471578, 'legacy_plateau_licensed': True, 'T_u_measured': 595.3302679571583}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-26V", f=0.04274243744206133,
        sig_stat=0.0004962012752952863, sig_match=0.00111207127121813,
        source=_T234, dataset="BK-hold 26Vgact r0",
        T_u_measured=602.1433599766261, T_u_ci95_measured=0.5908990542487407,
        omega_over_nu_drag=0.7698467321986704,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002415717515816865,
                     "Q_het_longest_window": 0.00043326371345320616,
                     "bimodality_ambient": 1.0003623938703627,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04302276542181525, 'sig_stat': 0.00018281129445955912, 'sig_match': 0.0008104215136978127, 'bimodality_ambient': 1.0003623938703627, 'legacy_plateau_licensed': True, 'T_u_measured': 602.1433599766261}, 'r1': {'f': 0.04246210946230742, 'sig_stat': 0.0009754193216441299, 'sig_match': 0.0019939137178621676, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 602.6824462421569}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-27V", f=0.04228394028030614,
        sig_stat=0.0007077376601614993, sig_match=0.002278008662825728,
        source=_T234, dataset="BK-hold 27Vgact r0",
        T_u_measured=619.3254184629611, T_u_ci95_measured=1.2996729079374385,
        omega_over_nu_drag=0.7570321207184791,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0030118673596821162,
                     "Q_het_longest_window": -0.00033974839135075124,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.041464693491365105, 'sig_stat': 0.0005746029456197611, 'sig_match': 0.0026780764388462234, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 619.3254184629611}, 'r1': {'f': 0.04310318706924717, 'sig_stat': 0.001293600339103461, 'sig_match': 0.0033015964705839207, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 613.861443446273}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-28V", f=0.043490493968244684,
        sig_stat=0.000567063322929945, sig_match=0.0027351697485665264,
        source=_T234, dataset="BK-hold 28Vgact r0",
        T_u_measured=627.1159006841032, T_u_ci95_measured=0.9958039902177349,
        omega_over_nu_drag=0.7505910565877231,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0022445137758293518,
                     "Q_het_longest_window": 0.00024353012131686,
                     "bimodality_ambient": 1.0089491405280844,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.042801864120499626, 'sig_stat': 0.0009840449434600493, 'sig_match': 0.004696411805547133, 'bimodality_ambient': 1.0089491405280844, 'legacy_plateau_licensed': True, 'T_u_measured': 627.1159006841032}, 'r1': {'f': 0.04417912381598974, 'sig_stat': 0.0005638251485169073, 'sig_match': 0.002443662435319146, 'bimodality_ambient': 1.0074393309732734, 'legacy_plateau_licensed': True, 'T_u_measured': 629.9481439897833}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-29V", f=0.04492931114121037,
        sig_stat=0.0007255285333010761, sig_match=0.0024312758502429664,
        source=_T234, dataset="BK-hold 29Vgact r0",
        T_u_measured=642.6848941777008, T_u_ci95_measured=0.5233067080817384,
        omega_over_nu_drag=0.7393121168824964,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0023081892067145712,
                     "Q_het_longest_window": -1.0442943973303607e-05,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.0441712322185925, 'sig_stat': 0.001263322703529713, 'sig_match': 0.002140473667865641, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 642.6848941777008}, 'r1': {'f': 0.045687390063828236, 'sig_stat': 0.0007138503745760867, 'sig_match': 0.00409439212892495, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 633.9897369126351}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-30V", f=0.0445588924801799,
        sig_stat=0.0007547813356966909, sig_match=0.0012372501318366207,
        source=_T234, dataset="BK-hold 30Vgact r0",
        T_u_measured=653.2199150598873, T_u_ci95_measured=0.6638316478818176,
        omega_over_nu_drag=0.7307315772589774,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002825299319512202,
                     "Q_het_longest_window": 0.00041837888117145136,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04510491528066432, 'sig_stat': 0.0009550982752990258, 'sig_match': 0.001708874735405849, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 653.2199150598873}, 'r1': {'f': 0.04401286967969548, 'sig_stat': 0.001169002456535122, 'sig_match': 0.0014178628632611568, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 655.4483902229957}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-31V", f=0.043736841803374914,
        sig_stat=0.0004878300291029186, sig_match=0.0017481502136482711,
        source=_T234, dataset="BK-hold 31Vgact r0",
        T_u_measured=655.3164039159469, T_u_ci95_measured=0.752413282485181,
        omega_over_nu_drag=0.7291794257112121,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002329742063034346,
                     "Q_het_longest_window": 0.00039957751469905006,
                     "bimodality_ambient": 1.1524233049755055,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04367833873732661, 'sig_stat': 0.0008291440648240609, 'sig_match': 0.0033468499296760877, 'bimodality_ambient': 1.1524233049755055, 'legacy_plateau_licensed': True, 'T_u_measured': 655.3164039159469}, 'r1': {'f': 0.04379534486942322, 'sig_stat': 0.0005142301711736206, 'sig_match': 0.0010045007671440275, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 660.4515230932799}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-32V", f=0.04403411199061679,
        sig_stat=0.00019364024419151846, sig_match=0.002249108935423772,
        source=_T234, dataset="BK-hold 32Vgact r0",
        T_u_measured=672.3431701128156, T_u_ci95_measured=0.9279360978127356,
        omega_over_nu_drag=0.7184939225136746,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.003432587039595769,
                     "Q_het_longest_window": 0.0009642050497963889,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.044109991145129125, 'sig_stat': 0.0003870166495462986, 'sig_match': 0.002627225261595475, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 672.3431701128156}, 'r1': {'f': 0.043958232836104456, 'sig_stat': 1.4292993254076373e-05, 'sig_match': 0.00364809825170441, 'bimodality_ambient': 1.014928723762484, 'legacy_plateau_licensed': True, 'T_u_measured': 667.2577484609591}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-33V", f=0.045290795336243875,
        sig_stat=0.00044546348726314764, sig_match=0.0021244270691878463,
        source=_T234, dataset="BK-hold 33Vgact r0",
        T_u_measured=684.3862147579646, T_u_ci95_measured=0.808890991602314,
        omega_over_nu_drag=0.7115866009004733,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002250102968497524,
                     "Q_het_longest_window": 0.0003436873009968604,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.044708655721085976, 'sig_stat': 0.0006003124723145305, 'sig_match': 0.0030752397644468847, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 684.3862147579646}, 'r1': {'f': 0.04587293495140177, 'sig_stat': 0.000658312850795269, 'sig_match': 0.0026907463191858487, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 684.5513439669221}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-34V", f=0.04550634098305343,
        sig_stat=0.0006494681857162407, sig_match=0.001771475272198207,
        source=_T234, dataset="BK-hold 34Vgact r0",
        T_u_measured=696.7527827801341, T_u_ci95_measured=1.257473830119785,
        omega_over_nu_drag=0.7011333139969006,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0035176859760822454,
                     "Q_het_longest_window": 0.000940034105529667,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04646332363034441, 'sig_stat': 0.001027384533659058, 'sig_match': 0.001888399739974965, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 696.7527827801341}, 'r1': {'f': 0.04454935833576245, 'sig_stat': 0.0007948060876895327, 'sig_match': 0.0023072021656623683, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 695.9204673008915}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-35V", f=0.045197577101609245,
        sig_stat=0.0005482084841012413, sig_match=0.0021897481801023836,
        source=_T234, dataset="BK-hold 35Vgact r0",
        T_u_measured=703.3984208435986, T_u_ci95_measured=0.6192694510231019,
        omega_over_nu_drag=0.6981268586640614,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00233207814859977,
                     "Q_het_longest_window": -0.0001646431386685623,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.044851734438727246, 'sig_stat': 0.0005781243864247243, 'sig_match': 0.001732428370509991, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 703.3984208435986}, 'r1': {'f': 0.04554341976449124, 'sig_stat': 0.0009316127746995314, 'sig_match': 0.003962354315330931, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 708.5772729827354}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-36V", f=0.04459185933915441,
        sig_stat=0.0007134749740256886, sig_match=0.001357765738673177,
        source=_T234, dataset="BK-hold 36Vgact r0",
        T_u_measured=720.0719396032152, T_u_ci95_measured=0.5426503385500613,
        omega_over_nu_drag=0.6884219925852644,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.004170885190593864,
                     "Q_het_longest_window": 0.0005672593159619598,
                     "bimodality_ambient": 1.0026694349695982,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04460405970787651, 'sig_stat': 0.001043696691169474, 'sig_match': 0.002288545953872374, 'bimodality_ambient': 1.0026694349695982, 'legacy_plateau_licensed': True, 'T_u_measured': 720.0719396032152}, 'r1': {'f': 0.04457965897043232, 'sig_stat': 0.0009730793241487148, 'sig_match': 0.0014615311236800394, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 714.7031631384018}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-37V", f=0.045866040819641934,
        sig_stat=0.00048776788537204646, sig_match=0.001981731175679416,
        source=_T234, dataset="BK-hold 37Vgact r0",
        T_u_measured=727.7210789896702, T_u_ci95_measured=0.8058953733960951,
        omega_over_nu_drag=0.68392234401869,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0022380197864129334,
                     "Q_het_longest_window": -9.307161699774678e-06,
                     "bimodality_ambient": 1.011545423413721,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04609547325585917, 'sig_stat': 0.0002960000912365847, 'sig_match': 0.0034893347758500172, 'bimodality_ambient': 1.011545423413721, 'legacy_plateau_licensed': True, 'T_u_measured': 727.7210789896702}, 'r1': {'f': 0.045636608383424704, 'sig_stat': 0.0009295450424746533, 'sig_match': 0.0018229151547804663, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 718.540419386258}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-38V", f=0.0458009318471475,
        sig_stat=0.0005117833752923913, sig_match=0.002856403098665815,
        source=_T234, dataset="BK-hold 38Vgact r0",
        T_u_measured=735.9661840762441, T_u_ci95_measured=0.8438167319081956,
        omega_over_nu_drag=0.6811348887659139,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0025536050136273645,
                     "Q_het_longest_window": 0.0001880264778927256,
                     "bimodality_ambient": 1.0016021214297555,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04503290821424535, 'sig_stat': 0.0008303175701900315, 'sig_match': 0.002051136613753008, 'bimodality_ambient': 1.0016021214297555, 'legacy_plateau_licensed': True, 'T_u_measured': 735.9661840762441}, 'r1': {'f': 0.046568955480049655, 'sig_stat': 0.0005985496015673325, 'sig_match': 0.005105835096946202, 'bimodality_ambient': 1.1807251787635333, 'legacy_plateau_licensed': True, 'T_u_measured': 736.9674195858885}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-39V", f=0.04649438320334891,
        sig_stat=0.00048629805022209083, sig_match=0.0016443383241779032,
        source=_T234, dataset="BK-hold 39Vgact r0",
        T_u_measured=747.5896338495681, T_u_ci95_measured=1.4063159914008494,
        omega_over_nu_drag=0.672959665879011,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.001851773050882401,
                     "Q_het_longest_window": 0.0004981304502102482,
                     "bimodality_ambient": 1.232530673840299,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04657669269992768, 'sig_stat': 0.0009406560176408317, 'sig_match': 0.0027046256727879035, 'bimodality_ambient': 1.232530673840299, 'legacy_plateau_licensed': False, 'T_u_measured': 747.5896338495681}, 'r1': {'f': 0.046412073706770134, 'sig_stat': 0.00024720321817346935, 'sig_match': 0.0018636777228451162, 'bimodality_ambient': 1.0202267054908487, 'legacy_plateau_licensed': True, 'T_u_measured': 751.1555691076495}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; realization 0's f is task 177's, measured on the replicated condition; "
             "replicated: four 32 ms steady flights, every S 1.000, 3 of 36 windows "
             "over (its own plateau read 1.23 here; realization 1 read 1.02)"),
    Correction(
        "hold-BK-sweep-40V", f=0.04672516380675688,
        sig_stat=0.00040828139236696783, sig_match=0.0023528167116407604,
        source=_T234, dataset="BK-hold 40Vgact r0",
        T_u_measured=757.3161486791058, T_u_ci95_measured=1.0270134405508928,
        omega_over_nu_drag=0.6682726634384354,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.002559476648312171,
                     "Q_het_longest_window": -0.0001397103137103711,
                     "bimodality_ambient": 1.1248355066395535,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.046903108621729216, 'sig_stat': 0.0007025303511364587, 'sig_match': 0.004415419134561977, 'bimodality_ambient': 1.1248355066395535, 'legacy_plateau_licensed': True, 'T_u_measured': 757.3161486791058}, 'r1': {'f': 0.04654721899178454, 'sig_stat': 0.0004162041411909833, 'sig_match': 0.0015875775104686894, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 759.5752612053684}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-41V", f=0.046679611922514734,
        sig_stat=0.0005105880324561663, sig_match=0.002065859158801413,
        source=_T234, dataset="BK-hold 41Vgact r0",
        T_u_measured=779.022039548383, T_u_ci95_measured=0.7990251998621856,
        omega_over_nu_drag=0.6572989843473571,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0020994776578278644,
                     "Q_het_longest_window": 0.0004225349607449177,
                     "bimodality_ambient": 1.0053968411150171,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04696483922151636, 'sig_stat': 0.0009186052270681774, 'sig_match': 0.0032592056604783, 'bimodality_ambient': 1.0053968411150171, 'legacy_plateau_licensed': True, 'T_u_measured': 779.022039548383}, 'r1': {'f': 0.046394384623513106, 'sig_stat': 0.0004460549207809044, 'sig_match': 0.00247452142248514, 'bimodality_ambient': 1.1843561827139468, 'legacy_plateau_licensed': True, 'T_u_measured': 767.1936355280964}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-42V", f=0.04753320020172673,
        sig_stat=0.0006724273067120444, sig_match=0.0020883928209529654,
        source=_T234, dataset="BK-hold 42Vgact r0",
        T_u_measured=784.8819286802167, T_u_ci95_measured=0.805971533671472,
        omega_over_nu_drag=0.6541705459560141,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0029498156660089543,
                     "Q_het_longest_window": 0.00034859445249449384,
                     "bimodality_ambient": 1.0,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04802836052496783, 'sig_stat': 0.000553665548736691, 'sig_match': 0.002837435831035954, 'bimodality_ambient': 1.0, 'legacy_plateau_licensed': True, 'T_u_measured': 784.8819286802167}, 'r1': {'f': 0.04703803987848563, 'sig_stat': 0.0012255971570586128, 'sig_match': 0.002900648413775085, 'bimodality_ambient': 1.0247242086590165, 'legacy_plateau_licensed': True, 'T_u_measured': 782.5011374839398}}},
        note="f is the mean of realizations 0 and 1 (task 234 D1, task 190's rule); T_u and omega are realization 0's; "
             "f stored as measured: the mean above BAND's ceiling by 0.2 sigma (realization 0 by 0.4)"),
    Correction(
        "hold-BK-sweep-43V", f=0.04807962771630808,
        sig_stat=0.00029456481817077124, sig_match=0.0035438050083149712,
        source=_T190, dataset="BK-hold 43Vgact r0",
        T_u_measured=800.7680029761219, T_u_ci95_measured=1.1476931200556144,
        omega_over_nu_drag=0.6455653508689712,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.0025901736428086647,
                     "Q_het_longest_window": 0.0001304933759726091,
                     "bimodality_ambient": 1.0201187967043497,
                     "ambient_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04788763889083999, 'sig_stat': 0.0005730964718227319, 'sig_match': 0.005201763845802746, 'bimodality_ambient': 1.0201187967043497, 'legacy_plateau_licensed': True, 'T_u_measured': 800.7680029761219}, 'r1': {'f': 0.048271616541776176, 'sig_stat': 0.00013650700494939762, 'sig_match': 0.004798794619893004, 'bimodality_ambient': 1.1376440074793444, 'legacy_plateau_licensed': True, 'T_u_measured': 792.15107665297}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-44V", f=0.0475960254772774,
        sig_stat=0.00015358970847918356, sig_match=0.0027754620663150925,
        source=_T190, dataset="BK-hold 44Vgact r0",
        T_u_measured=811.967409525625, T_u_ci95_measured=0.7655658497259539,
        omega_over_nu_drag=0.6408160276759376,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.0023787683978496346,
                     "Q_het_longest_window": 0.00012572483284352713,
                     "bimodality_ambient": 1.02076945900505,
                     "ambient_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.048051443089475454, 'sig_stat': 0.0002623622920439373, 'sig_match': 0.004026091836133926, 'bimodality_ambient': 1.02076945900505, 'legacy_plateau_licensed': True, 'T_u_measured': 811.967409525625}, 'r1': {'f': 0.04714060786507934, 'sig_stat': 0.00015976614759182913, 'sig_match': 0.0037112965991996935, 'bimodality_ambient': 1.203317147001331, 'legacy_plateau_licensed': False, 'T_u_measured': 804.1505400982268}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-45V", f=0.0476598884934933,
        sig_stat=0.0004629646491961525, sig_match=0.003354832277616235,
        source=_T190, dataset="BK-hold 45Vgact r0",
        T_u_measured=812.6269782894669, T_u_ci95_measured=0.5840826403617433,
        omega_over_nu_drag=0.6400044807908783,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.002283262495817024,
                     "Q_het_longest_window": 0.0005858018801777756,
                     "bimodality_ambient": 1.1451394862971611,
                     "ambient_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04766721305615978, 'sig_stat': 0.0007814659934701824, 'sig_match': 0.004797481566985552, 'bimodality_ambient': 1.1451394862971611, 'legacy_plateau_licensed': True, 'T_u_measured': 812.6269782894669}, 'r1': {'f': 0.04765256393082682, 'sig_stat': 0.0004966447086911599, 'sig_match': 0.004690794651368119, 'bimodality_ambient': 1.0187171398527868, 'legacy_plateau_licensed': True, 'T_u_measured': 818.733593854557}}},
        note="onset zone: f is the mean of realizations 0 and 1 "
             "(task 190 D5); T_u and omega are realization 0's"),
    Correction(
        "hold-BK-sweep-46V", f=0.048163624557251164,
        sig_stat=0.0005301218085207063, sig_match=0.0027734351211004195,
        source=_T190, dataset="BK-hold 46Vgact r0",
        T_u_measured=832.3971600269148, T_u_ci95_measured=0.8723433364668876,
        omega_over_nu_drag=0.6314336437356168,
        diagnostics={"shape_class": 'coherent', "Q_het_dwell_max": 0.002505327009658347,
                     "Q_het_longest_window": 0.0009118703480023403,
                     "bimodality_ambient": 1.0039339907014764,
                     "ambient_path": 'de-weighted collision stream', "n_realizations": 2,
                     "realizations": {'r0': {'f': 0.04811022497086506, 'sig_stat': 0.0010516387533097207, 'sig_match': 0.00360751025954363, 'bimodality_ambient': 1.0039339907014764, 'legacy_plateau_licensed': True, 'T_u_measured': 832.3971600269148}, 'r1': {'f': 0.04821702414363726, 'sig_stat': 0.00013480526701221152, 'sig_match': 0.00421215302995936, 'bimodality_ambient': 1.093529151943469, 'legacy_plateau_licensed': True, 'T_u_measured': 829.1359729497459}}},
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
# guard; 35 V reads 2.1 `sig_total` above its neighbour on the B2 board
# geometry at the same guard (seven of eight agree within 1.0).
#
# Ion is part of the key, as geometry is: `ion_of(case)` reads it and
# `measured_cases(..., ion=)` filters on it, its default the 2+ bradykinin
# axis every reader before lab record, task 231 meant.
_T206 = ("lab record, task 206 (hold region, rotation 0, tandem well; tone arm, "
         "sig_stat floored at 0.00071), f206.json hold:ubq-g<NN>-r0")
_UBQ_NOTE = ("6+ ubiquitin: the tandem well is a modelling choice for this ion; "
             "one realization per guard (lab record, task 206)")
_UBQ_NOTE_35V = (_UBQ_NOTE + "; reads +2.1 sig_total above the B2 board "
                 "geometry's f at 35 V, the one guard of eight that does not agree")

CORRECTIONS.update({c.case: c for c in [
    Correction(
        "hold-UBQ-sweep-05V", f=0.027008419787497195,
        sig_stat=0.0011810183387701999, sig_match=0.0024213113909946266,
        source=_T206, dataset="UBQ-hold 5Vgact r0",
        T_u_measured=363.2252219058951, T_u_ci95_measured=None,
        omega_over_nu_drag=2.445861012849666,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00015886974549019018,
                     "Q_het_longest_window": 3.380448297712769e-05,
                     "bimodality_ambient": 2.4917163684559416,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0019279095622784584},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-10V", f=0.03132528226302527,
        sig_stat=0.0013952571848724516, sig_match=0.002875829868941845,
        source=_T206, dataset="UBQ-hold 10Vgact r0",
        T_u_measured=386.5200122195917, T_u_ci95_measured=None,
        omega_over_nu_drag=2.3304151008569396,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00015514937959279281,
                     "Q_het_longest_window": 1.7511622323991353e-05,
                     "bimodality_ambient": 2.644598219492303,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0007774281292065414},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-15V", f=0.030834067836120933,
        sig_stat=0.0007101408311032397, sig_match=0.0020907304137220504,
        source=_T206, dataset="UBQ-hold 15Vgact r0",
        T_u_measured=409.78775975881734, T_u_ci95_measured=None,
        omega_over_nu_drag=2.235348655133943,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0001666871340749278,
                     "Q_het_longest_window": 6.9655973501251015e-06,
                     "bimodality_ambient": 2.717904454535219,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0015796392401125625},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-20V", f=0.0360673989721735,
        sig_stat=0.0007101408311032397, sig_match=0.0015775121098032777,
        source=_T206, dataset="UBQ-hold 20Vgact r0",
        T_u_measured=435.514262982416, T_u_ci95_measured=None,
        omega_over_nu_drag=2.1414912901562912,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00010952647594913561,
                     "Q_het_longest_window": 7.489832564965401e-06,
                     "bimodality_ambient": 2.82148040638605,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0019000642743866175},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-25V", f=0.03570154214704649,
        sig_stat=0.0007482486987452486, sig_match=0.0017885737839479358,
        source=_T206, dataset="UBQ-hold 25Vgact r0",
        T_u_measured=461.9226380457196, T_u_ci95_measured=None,
        omega_over_nu_drag=2.0570417418003113,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00016084603999060626,
                     "Q_het_longest_window": 3.0097817639603708e-05,
                     "bimodality_ambient": 2.8849329952915768,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0016453113808329936},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-30V", f=0.03873008614686159,
        sig_stat=0.0007101408311032397, sig_match=0.0004605045045988212,
        source=_T206, dataset="UBQ-hold 30Vgact r0",
        T_u_measured=488.91406177873284, T_u_ci95_measured=None,
        omega_over_nu_drag=1.979769588392252,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00012212486585592487,
                     "Q_het_longest_window": 1.2343768328250564e-05,
                     "bimodality_ambient": 2.9861165919282664,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0005581134706474852},
        note=_UBQ_NOTE),
    Correction(
        "hold-UBQ-sweep-35V", f=0.040313796247304946,
        sig_stat=0.000757260069997049, sig_match=0.0006971536203115555,
        source=_T206, dataset="UBQ-hold 35Vgact r0",
        T_u_measured=521.7722340906059, T_u_ci95_measured=None,
        omega_over_nu_drag=1.896215518411221,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.0001167254137160382,
                     "Q_het_longest_window": 3.437675389475104e-05,
                     "bimodality_ambient": 2.943927139264568,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.00107057258615071},
        note=_UBQ_NOTE_35V),
    Correction(
        "hold-UBQ-sweep-40V", f=0.04089308983012952,
        sig_stat=0.0007101408311032397, sig_match=0.0009807884712938022,
        source=_T206, dataset="UBQ-hold 40Vgact r0",
        T_u_measured=558.259645413016, T_u_ci95_measured=None,
        omega_over_nu_drag=1.8150194872959458,
        diagnostics={"shape_class": "coherent", "Q_het_dwell_max": 0.00014261156049555048,
                     "Q_het_longest_window": -8.865914084663258e-06,
                     "bimodality_ambient": 3.0309083681176836,
                     "ambient_path": "de-weighted collision stream", "n_realizations": 1,
                     "tone_minus_ou": 0.0015034141667448764},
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
BAND = (0.023, 0.047)
BAND_NOTE = ("+2.3 to +4.7 % of the excess over T_gas, measured on coherent "
             "and Boltzmann-type synthetic conditions at 485 K driving "
             "(lab record, task 15). Reads -3.1 % on a CV=0.30 mixture and "
             "rises to +12-14 % on the DC drift arm near its 1050 K ceiling "
             "(lab record, task 25), so it is not a universal band.")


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
# The ordered-width store (lab record, task 125).
#
# `sig_ratio` as every exogenous report gives it is the width of the internal
# energy under *independently resampled* driving -- the i.i.d. width. It reads
# 1.00 by construction wherever the driving pool's shape is reproducible, and
# the width licence certifies it. The width the ion has under its own
# time-ordered driving is a different quantity. It was measured with an
# instrument that is SIMION's own hard-sphere dynamics in the workbench's
# potential arrays with this pipeline's internal update carried in time (the
# ambient-pool, plain-partner convention, fired at the condition's own rate on
# each ion's current velocity; the stepper's headline kernel cannot hold a
# trapped ion). It has no knob: its recorded-rule pool lands within 5.6 K of
# every licence row's T_amb_E. On the same pools the exogenous estimator and
# a shuffled-ordering control read 0.98-1.01, so the per-ion ordering of the
# driving is the whole effect, and it is present at 5 V as at 55 V.
#
# `width` is sigma_u / sigma_B at the raw mean (`mc.steady_state_report`'s
# convention); `unc` is the three-seed SE in quadrature with the rung spread
# (collision rate x0.7 / x1.15, span x2, four Verlet sub-steps; a rung that
# loses ions is excluded, so an entry whose every rung lost ions carries the
# seed SE alone). `iid` is the exogenous estimator on the run's own ambient
# pool, `shuffled` the i.i.d. limit on the same machinery. An entry is
# `accepted` when at most 0.5 % of ions reached an electrode in 2 ms, the
# shuffled control is within 1 +/- 0.03, and the pooled-reference gates on
# shape and position pass; otherwise it carries a `floor` (every valid rung
# above the canonical band by 2 sigma). The reported temperatures and the
# corrections above do not move with any of this: the ordering shifts the
# mean by 0.3-0.8 % of the excess.
#
# `time_stream` (lab record, task 138): on the five conditions of the task 134
# pilot, the same quantity read off a flight's time stream by
# `timeseries.ordered_width_report(timestep=...)` -- the exogenous update
# fired at the file's own rate on the time-sampled velocity, 256 replicas
# sharing one ion's drive, pooled time-uniformly over the 6300-9500 us
# plateau -- as the mean over the pilot's flights with its across-flight SE.
# It reproduces the task 125 instrument inside that instrument's uncertainty
# at every accepted condition (1.713 against 1.695 +/- 0.125 at 15 V, 1.943
# against 1.939 +/- 0.201 at 35 V, 2.099 against 2.069 +/- 0.25 at 50 V,
# 1.548 against 1.546 +/- 0.206 for ubiquitin at 25 V), and at 70 V, where
# task 125 holds only a floor, reads 2.570 against its 2.575 reading. The
# collision stream driven one update per recorded row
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
ORDERED_WIDTH_SOURCE = ("lab record, task 125 (ordered width in the file's own "
                        "field), results.json; hold- entries lab record, tasks "
                        "176 and 190")
ORDERED_WIDTH_NOTE = ("sigma_u/sigma_B under each ion's own time-ordered driving, "
                      "SIMION's dynamics in the workbench's field with the "
                      "exogenous update carried in time; the exogenous "
                      "sig_ratio is the i.i.d. width, 1.00 by construction")
ORDERED_WIDTHS = {
    "BK-sweep-05V": {"width": 1.435, "unc": 0.063, "iid": 1.001, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "BK-sweep-15V": {"width": 1.695, "unc": 0.125, "iid": 1.007, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "time_stream": {"width": 1.713, "unc": 0.006, "n_flights": 18, "collision_one_update_per_row": 1.837, "source": "lab record, task 138"}},
    "BK-sweep-25V": {"width": 1.84, "unc": 0.172, "iid": 0.995, "shuffled": 0.995, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "BK-sweep-35V": {"width": 1.939, "unc": 0.201, "iid": 0.996, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "time_stream": {"width": 1.943, "unc": 0.008, "n_flights": 24, "collision_one_update_per_row": 2.065, "source": "lab record, task 138"}},
    "BK-sweep-43V": {"width": 2.001, "unc": 0.222, "iid": 0.995, "shuffled": 0.987, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-44V": {"width": 2.009, "unc": 0.225, "iid": 1.001, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-45V": {"width": 2.021, "unc": 0.231, "iid": 0.988, "shuffled": 0.987, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-46V": {"width": 2.028, "unc": 0.232, "iid": 0.997, "shuffled": 0.987, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-47V": {"width": 2.034, "unc": 0.24, "iid": 0.987, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-48V": {"width": 2.047, "unc": 0.242, "iid": 1.005, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-49V": {"width": 2.058, "unc": 0.129, "iid": 0.999, "shuffled": 0.984, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-50V": {"width": 2.069, "unc": 0.25, "iid": 0.998, "shuffled": 0.984, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "time_stream": {"width": 2.099, "unc": 0.01, "n_flights": 4, "collision_one_update_per_row": 2.2, "source": "lab record, task 138"}},
    "BK-sweep-51V": {"width": 2.074, "unc": 0.145, "iid": 1.0, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-52V": {"width": 2.093, "unc": 0.166, "iid": 0.995, "shuffled": 0.983, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.83},
    "BK-sweep-53V": {"width": 2.105, "unc": 0.27, "iid": 0.991, "shuffled": 0.983, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone'},
    "BK-sweep-54V": {"width": 2.117, "unc": 0.189, "iid": 0.992, "shuffled": 0.983, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.844},
    "BK-sweep-55V": {"width": 2.127, "unc": 0.215, "iid": 0.997, "shuffled": 0.981, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 1.843},
    "BK-sweep-60V": {"width": 2.22, "unc": 0.0, "iid": 0.996, "shuffled": 0.981, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 1.874},
    "BK-sweep-65V": {"width": 2.366, "unc": 0.001, "iid": 0.994, "shuffled": 0.978, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'onset zone', "floor": 1.911},
    "BK-sweep-70V": {"width": 2.575, "unc": 0.001, "iid": 1.004, "shuffled": 0.975, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'exposed (tasks 54/56)', "floor": 1.964, "time_stream": {"width": 2.57, "unc": 0.032, "n_flights": 4, "collision_one_update_per_row": 2.608, "source": "lab record, task 138"}},
    "BK-sweep-hold0": {"width": 1.6, "unc": 0.108, "iid": 0.997, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'resting condition'},
    "BK1-sweep-15V": {"width": 1.446, "unc": 0.096, "iid": 0.999, "shuffled": 1.001, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "BK1-sweep-35V": {"width": 2.003, "unc": 0.461, "iid": 0.992, "shuffled": 1.001, "accepted": False, "verdict": 'indeterminate, no accepted surrogate', "role": 'measured inflated (task 56)'},
    "BK1TW10-sweep-hold0": {"width": 1.443, "unc": 0.098, "iid": 1.004, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "UBQ-sweep-10V": {"width": 1.33, "unc": 0.099, "iid": 0.996, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "UBQ-sweep-25V": {"width": 1.546, "unc": 0.206, "iid": 1.0, "shuffled": 0.999, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)', "time_stream": {"width": 1.548, "unc": 0.002, "n_flights": 4, "collision_one_update_per_row": 1.632, "source": "lab record, task 138"}},
    "UBQ-sweep-40V": {"width": 1.94, "unc": 0.449, "iid": 0.992, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    # The hold region (lab record, task 176).
    "hold-BK-sweep-05V": {"width": 1.423, "unc": 0.058, "iid": 1.004, "shuffled": 1.0, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-15V": {"width": 1.694, "unc": 0.127, "iid": 1.0, "shuffled": 0.999, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.693, 'unc': 0.127, 'iid': 0.997, 'shuffled': 0.998}, 'r1': {'width': 1.694, 'unc': 0.119, 'iid': 1.003, 'shuffled': 1.0}}},
    "hold-BK-sweep-25V": {"width": 1.848, "unc": 0.181, "iid": 0.996, "shuffled": 0.996, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-35V": {"width": 1.955, "unc": 0.214, "iid": 0.997, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm'},
    "hold-BK-sweep-hold0": {"width": 1.595, "unc": 0.104, "iid": 1.003, "shuffled": 1.001, "accepted": True, "verdict": 'inflated, measured', "role": 'resting condition'},
    "hold-UBQ-sweep-10V": {"width": 1.32, "unc": 0.097, "iid": 0.987, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "hold-UBQ-sweep-25V": {"width": 1.524, "unc": 0.193, "iid": 0.996, "shuffled": 0.998, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    "hold-UBQ-sweep-40V": {"width": 1.899, "unc": 0.425, "iid": 1.004, "shuffled": 0.994, "accepted": True, "verdict": 'inflated, measured', "role": 'measured inflated (task 56)'},
    # The kinetics ladder on the hold region (lab record, task 190): every rung task 176 did
    # not measure. One rule wherever a rung has two flights (15, 20 and 23-46 V; 43-46 V lab
    # record, task 190, the rest lab record, task 234): the mean of realizations 0 and 1, the
    # larger single-flight bar (the rate rungs are common-mode between flights), both in
    # `realizations`. At 25 and 35 V the width above (lab record, task 171) is already one
    # replay drawing its ions from both flights, and stands. 5 V and rest have one flight.
    "hold-BK-sweep-20V": {"width": 1.78, "unc": 0.157, "iid": 1.0, "shuffled": 0.997, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.779, 'unc': 0.153, 'iid': 1.001, 'shuffled': 0.997}, 'r1': {'width': 1.782, 'unc': 0.157, 'iid': 0.999, 'shuffled': 0.997}}},
    "hold-BK-sweep-23V": {"width": 1.821, "unc": 0.171, "iid": 0.997, "shuffled": 0.997, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.821, 'unc': 0.171, 'iid': 0.992, 'shuffled': 0.997}, 'r1': {'width': 1.82, 'unc': 0.167, 'iid': 1.002, 'shuffled': 0.996}}},
    "hold-BK-sweep-24V": {"width": 1.833, "unc": 0.175, "iid": 0.997, "shuffled": 0.996, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.834, 'unc': 0.175, 'iid': 0.994, 'shuffled': 0.995}, 'r1': {'width': 1.833, 'unc': 0.17, 'iid': 1.0, 'shuffled': 0.997}}},
    "hold-BK-sweep-26V": {"width": 1.857, "unc": 0.183, "iid": 0.999, "shuffled": 0.995, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.856, 'unc': 0.173, 'iid': 1.001, 'shuffled': 0.994}, 'r1': {'width': 1.859, 'unc': 0.183, 'iid': 0.997, 'shuffled': 0.996}}},
    "hold-BK-sweep-27V": {"width": 1.87, "unc": 0.188, "iid": 0.996, "shuffled": 0.995, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.872, 'unc': 0.188, 'iid': 0.995, 'shuffled': 0.995}, 'r1': {'width': 1.867, 'unc': 0.188, 'iid': 0.997, 'shuffled': 0.996}}},
    "hold-BK-sweep-28V": {"width": 1.882, "unc": 0.189, "iid": 0.999, "shuffled": 0.994, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.88, 'unc': 0.189, 'iid': 0.996, 'shuffled': 0.995}, 'r1': {'width': 1.884, 'unc': 0.189, 'iid': 1.002, 'shuffled': 0.994}}},
    "hold-BK-sweep-29V": {"width": 1.891, "unc": 0.19, "iid": 0.996, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.893, 'unc': 0.187, 'iid': 0.991, 'shuffled': 0.994}, 'r1': {'width': 1.889, 'unc': 0.19, 'iid': 1.0, 'shuffled': 0.993}}},
    "hold-BK-sweep-30V": {"width": 1.905, "unc": 0.2, "iid": 1.001, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.905, 'unc': 0.197, 'iid': 1.002, 'shuffled': 0.994}, 'r1': {'width': 1.905, 'unc': 0.2, 'iid': 1.0, 'shuffled': 0.992}}},
    "hold-BK-sweep-31V": {"width": 1.914, "unc": 0.202, "iid": 1.0, "shuffled": 0.993, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.914, 'unc': 0.202, 'iid': 0.998, 'shuffled': 0.993}, 'r1': {'width': 1.914, 'unc': 0.198, 'iid': 1.001, 'shuffled': 0.993}}},
    "hold-BK-sweep-32V": {"width": 1.923, "unc": 0.204, "iid": 0.999, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.923, 'unc': 0.202, 'iid': 0.999, 'shuffled': 0.992}, 'r1': {'width': 1.922, 'unc': 0.204, 'iid': 0.999, 'shuffled': 0.993}}},
    "hold-BK-sweep-33V": {"width": 1.932, "unc": 0.203, "iid": 0.995, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.932, 'unc': 0.2, 'iid': 0.995, 'shuffled': 0.993}, 'r1': {'width': 1.932, 'unc': 0.203, 'iid': 0.995, 'shuffled': 0.992}}},
    "hold-BK-sweep-34V": {"width": 1.945, "unc": 0.211, "iid": 0.996, "shuffled": 0.992, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.944, 'unc': 0.208, 'iid': 1.001, 'shuffled': 0.992}, 'r1': {'width': 1.945, 'unc': 0.211, 'iid': 0.991, 'shuffled': 0.991}}},
    "hold-BK-sweep-36V": {"width": 1.96, "unc": 0.209, "iid": 0.998, "shuffled": 0.991, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.962, 'unc': 0.209, 'iid': 1.003, 'shuffled': 0.992}, 'r1': {'width': 1.959, 'unc': 0.208, 'iid': 0.992, 'shuffled': 0.99}}},
    "hold-BK-sweep-37V": {"width": 1.966, "unc": 0.214, "iid": 0.999, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.968, 'unc': 0.214, 'iid': 1.003, 'shuffled': 0.989}, 'r1': {'width': 1.963, 'unc': 0.21, 'iid': 0.996, 'shuffled': 0.99}}},
    "hold-BK-sweep-38V": {"width": 1.977, "unc": 0.218, "iid": 0.995, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.977, 'unc': 0.218, 'iid': 0.992, 'shuffled': 0.989}, 'r1': {'width': 1.977, 'unc': 0.218, 'iid': 0.998, 'shuffled': 0.989}}},
    "hold-BK-sweep-39V": {"width": 1.985, "unc": 0.22, "iid": 0.998, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm (by replication)', "realizations": {'r0': {'width': 1.985, 'unc': 0.22, 'iid': 1.0, 'shuffled': 0.989}, 'r1': {'width': 1.985, 'unc': 0.22, 'iid': 0.997, 'shuffled': 0.989}}},
    "hold-BK-sweep-40V": {"width": 1.991, "unc": 0.22, "iid": 0.994, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 1.992, 'unc': 0.219, 'iid': 0.998, 'shuffled': 0.989}, 'r1': {'width': 1.991, 'unc': 0.22, 'iid': 0.991, 'shuffled': 0.989}}},
    "hold-BK-sweep-41V": {"width": 2.0, "unc": 0.225, "iid": 0.992, "shuffled": 0.989, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.002, 'unc': 0.225, 'iid': 0.99, 'shuffled': 0.99}, 'r1': {'width': 1.999, 'unc': 0.222, 'iid': 0.993, 'shuffled': 0.988}}},
    "hold-BK-sweep-42V": {"width": 2.009, "unc": 0.226, "iid": 0.999, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'licensed arm', "realizations": {'r0': {'width': 2.011, 'unc': 0.224, 'iid': 1.005, 'shuffled': 0.988}, 'r1': {'width': 2.006, 'unc': 0.226, 'iid': 0.992, 'shuffled': 0.989}}},
    "hold-BK-sweep-43V": {"width": 2.019, "unc": 0.233, "iid": 0.996, "shuffled": 0.988, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.02, 'unc': 0.094, 'iid': 0.995, 'shuffled': 0.987}, 'r1': {'width': 2.019, 'unc': 0.233, 'iid': 0.997, 'shuffled': 0.988}}},
    "hold-BK-sweep-44V": {"width": 2.027, "unc": 0.234, "iid": 0.992, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.028, 'unc': 0.234, 'iid': 0.994, 'shuffled': 0.986}, 'r1': {'width': 2.025, 'unc': 0.231, 'iid': 0.99, 'shuffled': 0.987}}},
    "hold-BK-sweep-45V": {"width": 2.034, "unc": 0.234, "iid": 0.994, "shuffled": 0.985, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.031, 'unc': 0.234, 'iid': 1.0, 'shuffled': 0.985}, 'r1': {'width': 2.037, 'unc': 0.234, 'iid': 0.989, 'shuffled': 0.985}}},
    "hold-BK-sweep-46V": {"width": 2.044, "unc": 0.238, "iid": 0.994, "shuffled": 0.986, "accepted": True, "verdict": 'inflated, measured', "role": 'onset zone', "realizations": {'r0': {'width': 2.042, 'unc': 0.236, 'iid': 1.0, 'shuffled': 0.986}, 'r1': {'width': 2.047, 'unc': 0.238, 'iid': 0.988, 'shuffled': 0.987}}},
}

# The bar, split (lab record, task 196; ruled 2026-12-22). `unc` above is the move
# of the width under the rate x0.7 rung, which scales the hard-sphere translation
# and the internal coupling together. On the hold entries each was scaled alone,
# on the archived flights themselves with common random numbers: `coupling` is
# the width's move with the internal coupling at x0.7 and x1.1 and translation
# untouched, `translation` its move with translation at x0.7 and x1.15 and the
# coupling at stock (`ORDERED_WIDTH_SPLIT_SCALES`). `unc` stays the measured
# combined move. The two parts do not add exactly: at x0.7 their sum, taken in
# ln(width^2 - 1), is 8 to 15 % short of the combined move. For 2+ bradykinin
# the coupling's x0.7 move is 71 to 80 % of `unc`; for 6+ ubiquitin translation
# moves the width as much as the coupling does. Realization 0's flights, except
# at 43 V, where its x0.7 rung lost ions and realization 1 (whose bar is the one
# stored) is read. `None`: the rung lost ions and was not flown. The stock
# entries carry no split.
ORDERED_WIDTH_SPLIT_SCALES = {"coupling": (0.7, 1.1), "translation": (0.7, 1.15)}
ORDERED_WIDTH_SPLIT = {
    "hold-BK-sweep-05V": {"coupling": (-0.045, 0.014), "translation": (-0.008, 0.013)},
    "hold-BK-sweep-15V": {"coupling": (-0.092, 0.028), "translation": (-0.028, 0.007)},
    "hold-BK-sweep-25V": {"coupling": (-0.13, 0.041), "translation": (-0.03, 0.011)},
    "hold-BK-sweep-35V": {"coupling": (-0.161, 0.051), "translation": (-0.034, 0.002)},
    "hold-BK-sweep-hold0": {"coupling": (-0.075, 0.023), "translation": (-0.024, 0.017)},
    "hold-UBQ-sweep-10V": {"coupling": (-0.063, 0.018), "translation": (-0.028, 0.018)},
    "hold-UBQ-sweep-25V": {"coupling": (-0.116, 0.037), "translation": (-0.077, 0.049)},
    "hold-UBQ-sweep-40V": {"coupling": (-0.174, 0.055), "translation": (-0.249, None)},
    "hold-BK-sweep-20V": {"coupling": (-0.112, 0.035), "translation": (-0.024, 0.014)},
    "hold-BK-sweep-23V": {"coupling": (-0.123, 0.038), "translation": (-0.031, 0.01)},
    "hold-BK-sweep-24V": {"coupling": (-0.126, 0.04), "translation": (-0.031, 0.009)},
    "hold-BK-sweep-26V": {"coupling": (-0.132, 0.042), "translation": (-0.02, 0.01)},
    "hold-BK-sweep-27V": {"coupling": (-0.137, 0.043), "translation": (-0.028, 0.01)},
    "hold-BK-sweep-28V": {"coupling": (-0.14, 0.044), "translation": (-0.029, 0.012)},
    "hold-BK-sweep-29V": {"coupling": (-0.143, 0.045), "translation": (-0.03, 0.005)},
    "hold-BK-sweep-30V": {"coupling": (-0.146, 0.046), "translation": (-0.034, 0.005)},
    "hold-BK-sweep-31V": {"coupling": (-0.149, 0.047), "translation": (-0.03, 0.012)},
    "hold-BK-sweep-32V": {"coupling": (-0.152, 0.049), "translation": (-0.026, 0.015)},
    "hold-BK-sweep-33V": {"coupling": (-0.155, 0.049), "translation": (-0.025, 0.005)},
    "hold-BK-sweep-34V": {"coupling": (-0.158, 0.05), "translation": (-0.025, 0.012)},
    "hold-BK-sweep-36V": {"coupling": (-0.165, 0.052), "translation": (-0.021, 0.01)},
    "hold-BK-sweep-37V": {"coupling": (-0.167, 0.053), "translation": (-0.022, 0.021)},
    "hold-BK-sweep-38V": {"coupling": (-0.17, 0.053), "translation": (-0.026, 0.008)},
    "hold-BK-sweep-39V": {"coupling": (-0.172, 0.054), "translation": (-0.027, 0.004)},
    "hold-BK-sweep-40V": {"coupling": (-0.175, 0.055), "translation": (-0.024, 0.003)},
    "hold-BK-sweep-41V": {"coupling": (-0.177, 0.056), "translation": (-0.022, 0.006)},
    "hold-BK-sweep-42V": {"coupling": (-0.179, 0.057), "translation": (-0.022, 0.005)},
    "hold-BK-sweep-44V": {"coupling": (-0.187, 0.059), "translation": (-0.027, 0.005)},
    "hold-BK-sweep-45V": {"coupling": (-0.186, 0.059), "translation": (-0.021, 0.016)},
    "hold-BK-sweep-46V": {"coupling": (-0.191, 0.061), "translation": (-0.019, 0.012)},
    "hold-BK-sweep-43V": {"coupling": (-0.182, 0.058), "translation": (-0.024, 0.009)},
}
for _k, _s in ORDERED_WIDTH_SPLIT.items():
    ORDERED_WIDTHS[_k]["split"] = _s


# The bracket on the internal coupling (lab record, task 239; ruled 2026-12-22).
# The range over which the internal coupling may differ from the model's value,
# and the width's move at each edge with translation untouched. Lower edge:
# x0.7, the `coupling` part's own lower move above. Upper edge: full
# translational accommodation, 2 k per collision against the model's
# (3/2) chi k, so the scale is 4 / (3 chi) at the case's own pseudo-atom mass,
# x1.40 to x1.53 by case; a ceiling that does not depend on which pseudo-atom
# fit is right. The upper move was flown at that scale on the archived flights
# with common random numbers, not extrapolated: it is 3 to 12 % above the
# quadratic through the split's four scales. `scales` are the two edges,
# `coupling` the width's move at each. Realizations as in the split. For 2+
# bradykinin the upper move is 0.96 to 1.32 of `unc`, for 6+ ubiquitin 0.58 to
# 0.82. `unc` and the split are unchanged.
ORDERED_WIDTH_BRACKET = {
    "hold-BK-sweep-05V": {"scales": (0.7, 1.407), "coupling": (-0.045, 0.056)},
    "hold-BK-sweep-15V": {"scales": (0.7, 1.448), "coupling": (-0.092, 0.128)},
    "hold-BK-sweep-25V": {"scales": (0.7, 1.478), "coupling": (-0.13, 0.193)},
    "hold-BK-sweep-35V": {"scales": (0.7, 1.503), "coupling": (-0.161, 0.253)},
    "hold-BK-sweep-hold0": {"scales": (0.7, 1.438), "coupling": (-0.075, 0.101)},
    "hold-UBQ-sweep-10V": {"scales": (0.7, 1.403), "coupling": (-0.063, 0.077)},
    "hold-UBQ-sweep-25V": {"scales": (0.7, 1.435), "coupling": (-0.116, 0.158)},
    "hold-UBQ-sweep-40V": {"scales": (0.7, 1.465), "coupling": (-0.174, 0.247)},
    "hold-BK-sweep-20V": {"scales": (0.7, 1.464), "coupling": (-0.112, 0.162)},
    "hold-BK-sweep-23V": {"scales": (0.7, 1.473), "coupling": (-0.123, 0.18)},
    "hold-BK-sweep-24V": {"scales": (0.7, 1.476), "coupling": (-0.126, 0.186)},
    "hold-BK-sweep-26V": {"scales": (0.7, 1.480), "coupling": (-0.132, 0.198)},
    "hold-BK-sweep-27V": {"scales": (0.7, 1.484), "coupling": (-0.137, 0.206)},
    "hold-BK-sweep-28V": {"scales": (0.7, 1.485), "coupling": (-0.14, 0.211)},
    "hold-BK-sweep-29V": {"scales": (0.7, 1.489), "coupling": (-0.143, 0.219)},
    "hold-BK-sweep-30V": {"scales": (0.7, 1.492), "coupling": (-0.146, 0.224)},
    "hold-BK-sweep-31V": {"scales": (0.7, 1.492), "coupling": (-0.149, 0.227)},
    "hold-BK-sweep-32V": {"scales": (0.7, 1.496), "coupling": (-0.152, 0.234)},
    "hold-BK-sweep-33V": {"scales": (0.7, 1.498), "coupling": (-0.155, 0.241)},
    "hold-BK-sweep-34V": {"scales": (0.7, 1.502), "coupling": (-0.158, 0.248)},
    "hold-BK-sweep-36V": {"scales": (0.7, 1.506), "coupling": (-0.165, 0.261)},
    "hold-BK-sweep-37V": {"scales": (0.7, 1.508), "coupling": (-0.167, 0.263)},
    "hold-BK-sweep-38V": {"scales": (0.7, 1.510), "coupling": (-0.17, 0.269)},
    "hold-BK-sweep-39V": {"scales": (0.7, 1.512), "coupling": (-0.172, 0.276)},
    "hold-BK-sweep-40V": {"scales": (0.7, 1.514), "coupling": (-0.175, 0.279)},
    "hold-BK-sweep-41V": {"scales": (0.7, 1.518), "coupling": (-0.177, 0.288)},
    "hold-BK-sweep-42V": {"scales": (0.7, 1.519), "coupling": (-0.179, 0.292)},
    "hold-BK-sweep-44V": {"scales": (0.7, 1.525), "coupling": (-0.187, 0.303)},
    "hold-BK-sweep-45V": {"scales": (0.7, 1.525), "coupling": (-0.186, 0.307)},
    "hold-BK-sweep-46V": {"scales": (0.7, 1.528), "coupling": (-0.191, 0.314)},
    "hold-BK-sweep-43V": {"scales": (0.7, 1.521), "coupling": (-0.182, 0.297)},
}
for _k, _s in ORDERED_WIDTH_BRACKET.items():
    ORDERED_WIDTHS[_k]["bracket"] = _s


def ordered_width(case, default=None):
    """The measured ordered width for a case name, or `default` if unmeasured.

    An accepted entry carries `width` and `unc`; one that is not accepted
    carries the same numbers as a reading and a `floor`, and its `verdict`
    says so. The exogenous `sig_ratio` for the same condition is the i.i.d.
    width, which `iid` records from the same run.

    A hold entry also carries `split`: the bar's two parts, the width's move
    with the internal coupling scaled alone and with translation scaled alone
    (`ORDERED_WIDTH_SPLIT`; lab record, task 196). `unc` is their measured
    combination, not their sum.

    It carries `bracket` too: the range over which the internal coupling may
    differ from the model's value, x0.7 to full translational accommodation
    (`scales`), and the width's move at each edge (`coupling`), both flown
    (`ORDERED_WIDTH_BRACKET`; lab record, task 239).

    A bare name is the stock geometry's entry; a `hold-` name is the hold
    region's (lab record, tasks 176 and 190), measured for 2+ bradykinin at
    5, 15 and 20-46 V (the kinetics ladder, the onset zone's 43-46 V at the
    mean of two realizations), the resting condition and ubiquitin's three.
    **A hold name outside those returns `default`, never a stock width**; `ORDERED_WIDTH_NOT_MEASURED`
    says why.
    """
    return ORDERED_WIDTHS.get(case, default)


# Geometries whose ordered widths are measured only in part, and what a row
# outside the measured cases says instead of a width (lab record, task 171
# adopted the hold region's temperatures first; task 176 measured eight cases,
# task 190 the rest of the kinetics ladder).
ORDERED_WIDTH_NOT_MEASURED = {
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
#   * the drive-axis bimodality of the *ambient* pool -- `Q_het` is blind to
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


def _ambient_T_block(v, w, m_da, rng, n_blocks, n_boot):
    """`T_amb_E` of a weighted pool and its contiguous-block bootstrap sd.

    -> (T_amb_E, sd, v2_amb). Rows are one long trajectory, so blocks of
    rows, never i.i.d. rows; on a time stream the blocks are blocks of time
    (its rows are equally spaced), on a collision stream blocks of events.
    """
    mi = m_da * DA
    mu = mi * MG / (mi + MG)
    v2 = np.einsum("ij,ij->i", v, v)
    v2_amb = float(np.average(v2, weights=w))
    T_amb_E = mu * (v2_amb + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    idx = np.array_split(np.arange(v2.size), n_blocks)
    sw = np.array([w[i].sum() for i in idx])
    swv = np.array([(w[i] * v2[i]).sum() for i in idx])
    draws = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, n_blocks, n_blocks)
        v2m = swv[pick].sum() / sw[pick].sum()
        draws[b] = mu * (v2m + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    return float(T_amb_E), float(np.std(draws, ddof=1)), v2_amb


#: Keys of the pre-change condition record that now sit in its
#: `diagnostics` block (lab record, task 231).
MOVED_TO_DIAGNOSTICS = ("Q_het_dwell_max", "Q_het_longest_window",
                        "bimodality_ambient", "bimodality_recorded",
                        "bimodality_undetermined", "ambient_path",
                        "drive_axis")


class ConditionRecord(dict):
    """`diagnose_condition`'s record: a plain dict, except that asking for a
    retired licence key (`licensed`, `reasons`, `gates`, `verdict`) raises
    `LicenceRetiredError`, and a key that moved into the `diagnostics` block
    raises a `KeyError` that names its new place."""

    _RETIRED = ("licensed", "reasons", "gates", "verdict")

    def __getitem__(self, key):
        if key in self._RETIRED and not dict.__contains__(self, key):
            raise _retired(key)
        if key in MOVED_TO_DIAGNOSTICS and not dict.__contains__(self, key):
            raise KeyError("{!r} moved to record['diagnostics'][{!r}] (lab "
                           "record, task 231)".format(key, key))
        return dict.__getitem__(self, key)

    def get(self, key, default=None):
        if key in self._RETIRED and not dict.__contains__(self, key):
            raise _retired(key)
        return dict.get(self, key, default)


def diagnostics_of(record):
    """The `diagnostics` block of a condition record, store entry or
    sidecar: the block itself where there is one, else a pre-change licence
    record read through `legacy_diagnostics` (archived records still load)."""
    if isinstance(record, Correction):
        return record.diagnostics
    if "diagnostics" in record:
        return record["diagnostics"]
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
    carries it, or None for a file without a companion. The ambient readings
    -- the target `T_amb_E` with its sd, and the drive-axis bimodality --
    read the time stream when it is given (a plain `ticks`-weighted mean) and
    the de-weighted collision rows otherwise (`physics.ambient_weights`; the
    bimodality on the `physics.ambient_pool` resample, as every stored value
    was read); `diagnostics["ambient_path"]` says which. The shape statistics,
    `Q_het`, the event rate and the placement stay on the recorded pool on
    both paths.

    Returns a `ConditionRecord`: the drive-matching target (`T_amb_E` with
    its contiguous-block bootstrap sd), the placement, the `Q_het` spectrum,
    a `diagnostics` block (shape class, `Q_het` at the dwell windows and
    whether it decays, the drive-axis bimodality on the ambient and recorded
    pools, `bimodality_undetermined`, the span, the ambient path, the drive
    axis) and `warning`, `diagnostics_warning`'s sentence or None. Nothing in
    it gates (lab record, task 230). The shape statistics are taken on the
    recorded pool, where the metric's Maxwellian null cancels the recording
    bias; the temperature target is taken on the ambient pool, where it
    must be. (Until lab record, task 231 this was `license_condition`.)
    """
    from . import metric, physics
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof)
    mi = m_da * DA

    rec = metric.assess(v_ion, m_da, rng, tof=tof, **(metric_kwargs or {}))
    shape_class = metric.classify(rec)
    spectrum = metric.heterogeneity_spectrum(v_ion, tof, taus_us)

    v_pool, w, path = physics.ambient_source(v_ion, timestep)
    T_amb_E, sd_T_amb_E, v2_amb = _ambient_T_block(v_pool, w, m_da, rng,
                                                    n_blocks, n_boot)
    bim_rec = bimodality(v_ion[:, drive_axis])
    if timestep is None:
        v_amb, diag = physics.ambient_pool(v_ion, rng)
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
    T_pa = T_amb_E if T_u_est is None else float(T_u_est)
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
    diagnostics = {
        "shape_class": shape_class,
        "Q_het_dwell": [{"tau_us": float(s["tau_us"]),
                         "Q_het": float(s["Q_het"])} for s in dwell],
        "Q_het_dwell_max": q_dwell_max,
        "Q_het_longest_window": q_longest,
        "Q_het_decays": q_decays,
        "bimodality_ambient": bim_amb,
        "bimodality_recorded": bim_rec,
        "bimodality_undetermined": not spans_floor,
        "span_us": float(span_eval_us),
        "ambient_path": path,
        "drive_axis": int(drive_axis),
    }
    return ConditionRecord(
        n_events=int(v_ion.shape[0]), span_us=float(span_eval_us),
        Q_het_spectrum=spectrum,
        T_amb_E=float(T_amb_E), sd_T_amb_E=sd_T_amb_E,
        v2_amb=v2_amb, ess_frac=float(ess_frac),
        n_ambient_rows=int(v_pool.shape[0]),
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
    rate is the ambient time average of that hazard, so

        nu_ref = nu_coll_s * mrs0 / <mean_rel_speed(|v|)>_amb

    with the ambient mean taken under `physics.ambient_weights` on the
    recorded pool `v_ion` (which makes it the harmonic mean of the recorded
    per-event rates -- exactly the inversion of the recording rule), or,
    given `weights`, as a plain weighted mean over `v_ion`: pass a flight's
    time stream as `v_ion` with its `ticks` as `weights` and the ambient
    mean is the time average read directly (lab record, task 138). The rate
    `nu_coll_s` is events per second **per ion**, from the collision file's
    row count on either path.
    """
    from . import physics
    v_ion = np.asarray(v_ion)
    w = (physics.ambient_weights(v_ion, T_gas) if weights is None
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
    ambient means -- `T_amb_E` and `<mean_rel_speed>_amb` in `nu_ref` -- are
    the time average read directly; a file without one, every file of
    record so far, de-weights the recorded pool. Pass a `(v, tof, ticks)`
    triple to use that stream, or None to force the de-weighting path. The
    rate is the collision file's row count either way, and `ambient_path`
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
    v_pool, w, path = physics.ambient_source(v_ion, timestep)
    v2_amb = float(np.average(np.einsum("ij,ij->i", v_pool, v_pool),
                              weights=w))
    T_amb_E = mu * (v2_amb + 3.0 * KB * T_GAS / MG) / (3.0 * KB)
    speed = np.linalg.norm(v_ion, axis=1)
    T_pa = T_amb_E if T_u_est is None else float(T_u_est)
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

    return {"case": case_key, "m_da": float(m_da),
            "n_events": int(v_ion.shape[0]), "span_us": float(span),
            "nu_coll_s": float(nu_coll), "gamma_drag": gamma,
            "nu_drag_s": float(nu_drag), "nu_ref": float(nu_ref),
            "T_amb_E": float(T_amb_E), "ambient_path": path,
            "omega_over_nu_drag": ratio, "omega_rad_s": omega_rad_s}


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


def _v2_target(T_amb_E, m_da, mg=MG, T_gas=T_GAS):
    mi = m_da * DA
    mu = mi * mg / (mi + mg)
    return 3.0 * KB * T_amb_E / mu - 3.0 * KB * T_gas / mg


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
            print("  tune {} it{}: T_amb_E {:7.2f} -> scale {:.4f}".format(
                label, it, T_amb_E_from_v2(out["v2_amb"], m_da, mg, T_gas),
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
    the exogenous estimator on that shard's own ambient pool."""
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
    *that run's own ambient pool* at the store's settings, and reports the
    residual as a fraction of the excess over T_gas -- the quantity `f` a
    tier-3 correction divides through by. The run-size arguments (`n_ens`,
    `n_coll`, `track_n`, `track_every`, and the estimator's `mc_ens`,
    `mc_steps`) default to the store's production settings; override them
    only for a smoke test, since a differently-sized run is not commensurable
    with the store.

    `n_shards` (lab record, task 108): `None` or 1 is the unsharded run
    above, unchanged. `n_shards >= 2` runs the whole chain per shard -- the
    self-consistent shard from `stream_fn(label + ":shard<k>")` and its own
    exogenous `mc.simulate` on *that shard's* ambient pool, with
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
    rec = {k: out[k] for k in
           ("n_ens", "n_coll_mean", "acceptance", "clip_count", "T_int",
            "se_T_int", "sig_ratio", "sigma_T", "T_tr_xz", "v2_amb",
            "se_v2_amb")}
    rec.update(label=label, omega=float(omega), amp=float(amp),
               T_target=float(T_target), n_amb=int(amb.shape[0]))
    rec["T_amb_E"] = float(T_amb_E_from_v2(out["v2_amb"], m_da, mg, T_gas))
    rec["T_steady_amb"] = float(physics.recoil_correct(
        physics.wannier_T_from_v2(out["v2_amb"], T_gas, mg), m_da, mg_da))
    rec["target_miss_K"] = rec["T_amb_E"] - float(T_target)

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
        print("  {:<22s} T_int {:7.2f}(+/-{:.2f})  T_amb_E {:7.2f} "
              "(miss {:+.2f})  T_u {:7.2f}  resid {:+5.2f} K ({:+.3%})  "
              "sig SC {:.3f} ex {:.3f}  {:4.0f} s".format(
                  label, rec["T_int"], rec["se_T_int"], rec["T_amb_E"],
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
    (`T_amb_E` and its sd) and the placement
    (`omega/nu_drag`) that make the model run *matched* rather than merely
    similar. `stream_fn(label)` supplies named generators (pass
    `pyrometer.rng.stream`).

    The measurement is three independent seeds at the condition's own
    placement, two target-tolerance edge runs at +/- sd(`T_amb_E`), and one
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
    diag_in = diagnostics_of(condition)
    diag_warning = diagnostics_warning(diag_in.get("shape_class"),
                                       diag_in.get("Q_het_longest_window"))
    T_target = condition["T_amb_E"]
    sd_target = condition["sd_T_amb_E"]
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
        print("{}: target T_amb_E {:.2f} +/- {:.2f} K; model nu_drag "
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
            "bimodality_ambient": diag_in.get("bimodality_ambient"),
            # which stream the target and the bimodality were read on (lab
            # record, task 138); absent on entries measured before the field
            # existed, all read on the de-weighted collision stream
            "ambient_path": diag_in.get("ambient_path"),
            "bimodality_undetermined": diag_in.get("bimodality_undetermined"),
            "warning_when_measured": diag_warning})
    corr.extra = {DOMAIN_KEY: dict(verdict)}
    if toy:
        corr.extra.update({"toy_size": True, "run_sizes": dict(sizes)})
    detail = {
        "case": case, "T_target": T_target, "sd_target": sd_target,
        "ambient_path": diag_in.get("ambient_path"),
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
    }
    if T_u_real is not None:
        detail["T_u_corrected"] = float(corr.apply(T_u_real, T_gas))
        detail["sd_T_u_corrected"] = float(np.hypot(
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
           "HEADLINE", "NU_REF_DEFAULT", "SIG_G", "T_amb_E_from_v2",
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
    replaced it (lab record, task 231); anything else is an AttributeError."""
    if name in RETIRED_NAMES and name not in ("licensed", "licence",
                                              "reasons", "gates", "verdict"):
        raise _retired(name)
    raise AttributeError("module {!r} has no attribute {!r}".format(
        __name__, name))

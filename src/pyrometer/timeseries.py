"""Time-resolved reporting: internal energy and temperature as functions of time.

Promoted from the windowed-trace exploration in the lab record (task 18), the
same promotion event that moved the exogenous MC (task 11) and the
self-consistent stepper here. Two channels:

* `window_report` -- the reported channel. Slice one segmented condition's
  recorded events into fixed-width time windows and run the standing tier-2
  estimator independently per window (ambient re-weighting, reduced exogenous
  MC, recoil correction), returning both the energy (`u_mean`, `sigma_u`) and
  temperature (`T_u`, `sig_ratio`, `sigma_T`) channels per window, each window
  tier-stamped through the same `mc.apply_tier` pathway a steady-state report
  uses. Time-resolved reports **cap at tier 2**: the per-condition tier-3
  corrections in `pyrometer.sc.CORRECTIONS` were measured against steady-state
  self-consistent runs, and their residual fraction `f` is not validated on
  transients -- see `resolve_tier`.

* `model_series` -- the model-side channel: the self-consistent stepper's own
  trace (`pyrometer.sc.run`) reshaped to this module's key vocabulary. Its
  `T_int` is that model's truth, not a reported estimate, so it carries no
  tier stamp; its clock is physical only when `nu_ref` was matched to the
  condition's own event rate (`pyrometer.sc.condition_clock`).

Structural caveats a caller must know (all measured, lab record, task 18):

* **This estimator cannot show an equilibration lag.** Each window's MC runs
  to its own steady state under its own driving, so a real lag between the
  driving and the internal energy is invisible by construction. The lag was
  measured separately with an ordered (chronological-replay) estimator: it is
  consistent with zero to +/- 9-23 us on all four ramps measured, below one
  default window.

* **No per-window shape statistics are reported.** The windowed `Z_K`
  denominator is a *measured* noise floor that inflates as events per window
  fall, so per-window `Z_K` systematically under-flags real coherence -- it is
  a trend, never a verdict. Callers who want a shape trace should run
  `pyrometer.metric.assess` per window themselves with that caveat in hand,
  and use `excess_K`/`dT_coll` (no measured quantity in the denominator) for
  anything quantitative.

* **Per-window `sig_ratio` is the exogenous width, and the bimodality gate
  guards the width channel only.** Where the ambient bimodality gate fails,
  the exogenous width does not measure the true internal width (measured true
  widths 1.38-1.51 where the exogenous reads ~1; lab record, task 54) -- so
  in `gate_mode="mask"` a bimodality failure masks `sigma_u`/`sig_ratio`/
  `sigma_T` and keeps the temperature/energy means, exactly mirroring the
  steady-state pipeline, where that gate withdrew widths but tier-2 `T_u` is
  the standing default for coherent-driven conditions (it is the input every
  tier-3 correction is applied to). Only `min_events` masks a whole window.

The ordered-replay channel (widths and lags through the actual recorded
sequence, phase-folded) remains lab-side pending its promotion gates; its
temperature is a tier-0-class quantity (it drives from the recorded,
rate-weighted pool) and will never be reported from it.
"""

import numpy as np

from . import DA, KB, MG_DA, T_GAS
from . import mc, physics, sc
from .rng import stream

# The measured window-width knee (lab record, task 18): block-bootstrap
# sd(T_lsq) vs window width on the noisier real file falls 24.9 K (10 us)
# -> 8.6 K (100 us) -> 2.2 K (1600 us); 100 us keeps the noise floor well
# under the ~150 K plateau-to-plateau swing while giving ~4 points across a
# ~400 us ramp.
WINDOW_US = 100.0

# Reduced exogenous-MC settings validated against the project standard
# (8000/16000): +0.16 to -3.5 K in T_u and <= 0.034 in sigma_u/sigma_B at
# both plateau and single-window pool sizes, 13-14x faster (lab record,
# task 18) -- needed because one trace runs ~100 independent MCs.
MC_N_ENS = 2000
MC_N_STEPS = 4000

# Per-window floor below which no estimator runs (lab record, task 18).
MIN_EVENTS = 500

# Time-resolved reports cap at tier 2 -- see resolve_tier().
TIER_CAP = 2

# The same ambient-pool drive-axis gate the tier-3 licence uses
# (sc.license_condition); shared, not duplicated, so the two cannot drift.
GATE_BIMODALITY_MAX = sc.BIMODALITY_LICENCE_MAX

# The licence threshold was calibrated on full segments (1e5-1e6 events),
# where the thermal null reads 1.00-1.04. At per-window event counts the
# max/centre histogram ratio has a 1/sqrt(n) noise floor: on seeded synthetic
# thermal recorded pools (benchmark.thermal_ambient + record, 298 and 485 K,
# 60 replicates each) the null's p99 reads ~1.41 at 5k events, ~1.22 at 15k
# and ~1.10 at 50k -- so a fixed 1.2 gate false-fires on 2-27 % of genuinely
# thermal windows. The failure mode the gate exists to catch reads 2.4-2.5 on
# real periodic following and >= 2.58 on the synthetic coherent extreme at
# window scale. The per-window threshold is therefore
#     max(bimodality_max, 1 + BIMODALITY_NOISE_COEF / sqrt(n)),
# with the coefficient set to the measured null envelope (max observed
# excess-over-1 times sqrt(n) was 36.2 at 5k events; 36 also brackets the
# 15k and 50k envelopes). It reduces to the licence's own 1.2 for
# n >= ~32k and still separates the >= 2.4 failure mode down to ~700 events;
# below that the statistic cannot discriminate and the gate is effectively
# blind -- the min_events floor is doing the work there.
BIMODALITY_NOISE_COEF = 36.0


def window_gates(v_w, rng, *, min_events=MIN_EVENTS,
                 bimodality_max=GATE_BIMODALITY_MAX, drive_axis=1,
                 T_gas=T_GAS, mg_da=MG_DA):
    """Evaluate one window's quality gates. -> (gates, v_amb, diag)

    Gates, in order:

    * `"min_events"` -- fewer than `min_events` recorded events. Nothing
      sound can be computed, so the ambient resample is skipped too and
      `(gates, None, None)` is returned.
    * `"bimodality"` -- `sc.bimodality` of the ambient-resampled pool's
      `drive_axis` component exceeds the *effective* threshold
      `max(bimodality_max, 1 + BIMODALITY_NOISE_COEF/sqrt(n))`. This is the
      tier-3 licence's own gate (periodic drive-following produces 2.4-2.5
      against 1.00-1.04 on licensed conditions), widened at window-scale
      event counts to the statistic's measured 1/sqrt(n) null envelope --
      see `BIMODALITY_NOISE_COEF`. It marks the windows whose exogenous
      width cannot be trusted (lab record, task 54); the temperature/energy
      means stay reportable at tier 2 (see the module docstring). The
      applied threshold travels in
      `thresholds["bimodality_max_effective"]`.

    `v_amb`/`diag` are `physics.ambient_pool`'s resample and diagnostics --
    returned so the estimator consumes exactly the pool the gate judged (one
    resample per window).
    """
    v_w = np.asarray(v_w)
    n = int(v_w.shape[0])
    bim_eff = max(float(bimodality_max),
                  1.0 + BIMODALITY_NOISE_COEF / np.sqrt(max(n, 1)))
    gates = {"n_events": n, "failed": [],
             "bimodality_ambient": float("nan"),
             "thresholds": {"min_events": int(min_events),
                            "bimodality_max": float(bimodality_max),
                            "bimodality_max_effective": float(bim_eff)}}
    if n < int(min_events):
        gates["failed"].append("min_events")
        gates["passed"] = False
        return gates, None, None
    v_amb, diag = physics.ambient_pool(v_w, rng, T_gas=T_gas, mg=mg_da * DA)
    bim = sc.bimodality(v_amb[:, drive_axis])
    gates["bimodality_ambient"] = float(bim)
    if bim > bim_eff:
        gates["failed"].append("bimodality")
    gates["passed"] = not gates["failed"]
    return gates, v_amb, diag


def resolve_tier(case, tier="auto"):
    """`mc.resolve_tier` with the time-resolved cap at tier 2.

    The tier-3 transform divides the excess through by the condition's own
    measured exogenous residual `f` -- but every `f` in `sc.CORRECTIONS` was
    measured against a steady-state self-consistent run (lab record, tasks
    18, 50), and nothing establishes that the residual of a *transient*
    window is the same fraction. So an explicit request for a tier above 2
    raises, and `tier="auto"` on a licensed condition resolves to 2 with the
    cap recorded in `fallback_reason` -- never silently to 3. Tier 0 and
    tier 1 requests are refused by `mc.resolve_tier` itself, unchanged.
    """
    if tier != "auto":
        t = physics.tier(tier)
        if t.level > TIER_CAP:
            raise ValueError(
                "tier {} ({}) is not available time-resolved: its correction "
                "f was measured against steady-state self-consistent runs "
                "and is not validated on transient windows (lab record, "
                "tasks 18, 50). Report the trace at tier 2.".format(
                    t.level, t.name))
        return mc.resolve_tier([case], tier)
    resolved = mc.resolve_tier([case], "auto")
    if resolved["level"] > TIER_CAP:
        resolved = dict(resolved)
        resolved["level"] = TIER_CAP
        resolved["fallback_reason"] = (
            "time-resolved cap: tier 3 is reachable at steady state for this "
            "condition but its correction is not validated on transient "
            "windows (lab record, tasks 18, 50); reported at tier 2.")
    return resolved


def _masked_record(t0, t1, window_us, gates, gate_mode, case, resolved,
                   T_gas):
    """A NaN record with the full key set, so a masked trace stays plottable."""
    rec = mc.apply_tier(float("nan"), case=case, resolved=resolved,
                        T_gas=T_gas)
    rec.update({
        "t_center_us": float(0.5 * (t0 + t1)),
        "t0_us": float(t0), "t1_us": float(t1),
        "window_us": float(window_us),
        "n_events": gates["n_events"],
        "ambient_ess_frac": float("nan"),
        "u_mean": float("nan"), "sigma_u": float("nan"),
        "sig_ratio": float("nan"), "sigma_T": float("nan"),
        "T_amb_E": float("nan"),
        "bimodality_ambient": gates["bimodality_ambient"],
        "gates": {"passed": gates["passed"], "failed": list(gates["failed"]),
                  "mode": gate_mode, "thresholds": gates["thresholds"]},
    })
    return rec


def window_report(v_ion, tof, m_da, hc, case=None, label=None,
                  window_us=WINDOW_US, tier="auto", gate_mode="mask",
                  min_events=MIN_EVENTS, bimodality_max=GATE_BIMODALITY_MAX,
                  drive_axis=1, n_ens=MC_N_ENS, n_steps=MC_N_STEPS,
                  mg_da=MG_DA, T_gas=T_GAS):
    """Windowed, tier-stamped time series of the internal energy/temperature.

    `v_ion`/`tof` are the recorded events of **one segmented condition**
    (segment first -- `pyrometer.metric.detect_pooling`); `tof` in
    microseconds. Each `window_us`-wide window is estimated independently at
    the standing tier-2 pathway: `physics.ambient_pool` (tier 1),
    `mc.simulate` at the reduced settings, `mc.steady_state_report` (recoil),
    `mc.apply_tier` with the trace's single resolved tier. Both channels are
    in every record -- energy (`u_mean`, `sigma_u`, J/ion) and temperature
    (`T_u`, `sig_ratio`, `sigma_T`, K) -- so the caller picks the plotting
    axis. See the module docstring for what this estimator structurally
    cannot show (equilibration lag) and does not report (per-window shape
    statistics).

    `gate_mode="mask"` (default): a window failing a gate gets NaN values in
    the channel that gate distrusts, plus `gates["failed"]` naming what
    failed, so the trace stays plottable with gaps -- `min_events` masks the
    whole window (nothing sound to compute), `bimodality` masks the width
    channel only (`sigma_u`, `sig_ratio`, `sigma_T`; the tier-2 means stay
    reported -- module docstring, width caveat). `"flag"`: values are
    reported wherever computable and the flags travel with the record.

    One tier for the whole trace: `resolve_tier(case, tier)` is called once
    and its result stamps every window (the `tiered_report_set` mechanism),
    capped at tier 2.

    Reproducibility: window `k` draws everything (ambient resample, MC) from
    `rng.stream("timeseries:{label}:{k}")`, `label` defaulting to `case`, so
    the whole trace reproduces from the label alone and adding a window
    cannot shift another window's numbers.

    Returns `{"windows": [...], "resolved": ..., "settings": ...,
    "n_windows": int, "n_masked": int, "n_width_masked": int}` --
    `n_masked` counts fully masked windows, `n_width_masked` those whose
    width channel alone is masked.
    """
    if gate_mode not in ("mask", "flag"):
        raise ValueError("gate_mode must be 'mask' or 'flag', got {!r}"
                         .format(gate_mode))
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof, dtype=float)
    label = label if label is not None else (case or "timeseries")
    mi = m_da * DA
    mg = mg_da * DA
    mu = mi * mg / (mi + mg)

    resolved = resolve_tier(case, tier)

    t0, t1 = float(tof.min()), float(tof.max())
    n_win = max(1, int((t1 - t0) / float(window_us)))
    edges = np.linspace(t0, t1 + 1e-6, n_win + 1)

    rows = []
    n_masked = 0
    n_width_masked = 0
    for k in range(n_win):
        m = (tof >= edges[k]) & (tof < edges[k + 1])
        v_w = v_ion[m]
        rk = stream("timeseries:{}:{}".format(label, k))
        gates, v_amb, diag = window_gates(
            v_w, rk, min_events=min_events, bimodality_max=bimodality_max,
            drive_axis=drive_axis, T_gas=T_gas, mg_da=mg_da)
        if "min_events" in gates["failed"]:
            rows.append(_masked_record(edges[k], edges[k + 1], window_us,
                                       gates, gate_mode, case, resolved,
                                       T_gas))
            n_masked += 1
            continue

        u, _, _, _ = mc.simulate(v_amb, mi, hc, rk, n_ens=n_ens,
                                 n_steps=n_steps, mg_da=mg_da, T_gas=T_gas)
        T_u, sig_ratio, sigma_T = mc.steady_state_report(u, hc, m_da, mg_da)
        rec = mc.apply_tier(T_u, case=case, resolved=resolved, T_gas=T_gas)

        # the tier-1 pool-level channel, at the licence's own estimator:
        # ambient-weighted <v^2> of the recorded window, not the resample.
        w = physics.ambient_weights(v_w, T_gas, mg)
        v2_amb = float(np.average(np.einsum("ij,ij->i", v_w, v_w), weights=w))
        T_amb_E = mu * (v2_amb + 3.0 * KB * T_gas / mg) / (3.0 * KB)

        rec.update({
            "t_center_us": float(0.5 * (edges[k] + edges[k + 1])),
            "t0_us": float(edges[k]), "t1_us": float(edges[k + 1]),
            "window_us": float(window_us),
            "n_events": gates["n_events"],
            "ambient_ess_frac": float(diag["ess_frac"]),
            "u_mean": float(u.mean()), "sigma_u": float(u.std(ddof=1)),
            "sig_ratio": float(sig_ratio), "sigma_T": float(sigma_T),
            "T_amb_E": float(T_amb_E),
            "bimodality_ambient": gates["bimodality_ambient"],
            "gates": {"passed": gates["passed"],
                      "failed": list(gates["failed"]),
                      "mode": gate_mode, "thresholds": gates["thresholds"]},
        })
        if "bimodality" in gates["failed"] and gate_mode == "mask":
            rec["sigma_u"] = float("nan")
            rec["sig_ratio"] = float("nan")
            rec["sigma_T"] = float("nan")
            n_width_masked += 1
        rows.append(rec)

    return {
        "windows": rows, "resolved": resolved,
        "n_windows": len(rows), "n_masked": n_masked,
        "n_width_masked": n_width_masked,
        "settings": {"window_us": float(window_us), "n_ens": int(n_ens),
                     "n_steps": int(n_steps), "min_events": int(min_events),
                     "bimodality_max": float(bimodality_max),
                     "gate_mode": gate_mode, "drive_axis": int(drive_axis),
                     "mg_da": float(mg_da), "T_gas": float(T_gas),
                     "label": label,
                     "rng_labels": "timeseries:{}:<k>".format(label)},
    }


def model_series(out, hc):
    """`sc.run`'s trace as records in `window_report`'s key vocabulary.

    `out` is a `pyrometer.sc.run` return value. Each point carries both
    channels (`u_mean` J/ion, `T_int` K) plus the width (`sigma_u`,
    `sig_ratio`), the translational trace and the mean collision count.
    **No tier stamp, and the temperature key is `T_int`, not `T_u`**: this is
    the self-consistent model's own truth -- the ion recoils for itself, so
    no recoil correction applies and nothing here is a reported estimate of a
    real condition.

    The clock (`t_center_us`) is physical only if the run's `nu_ref` was
    matched to the condition's own event rate -- `sc.condition_clock` does
    that; at `sc.NU_REF_DEFAULT` it sits three orders of magnitude slow
    (lab record, task 50; see the rate-scale section of `pyrometer.sc`).

    Returns `{"points": [...], "track": ..., "nu_ref": float,
    "drive": str, "channel": "model"}`; `track` passes through the per-ion
    `(t, |v|^2, u)` series when the run recorded them (`track_n`).
    """
    tr = out["trace"]
    rows = []
    for i in range(len(tr["t_us"])):
        T = float(tr["T_int"][i])
        su = float(tr["sig_u"][i])
        rows.append({
            "t_center_us": float(tr["t_us"][i]),
            "T_int": T, "u_mean": float(hc.UfromT(T)),
            "sigma_u": su,
            "sig_ratio": su / float(hc.sigma_canonical(T)),
            "T_tr_all": float(tr["T_tr_all"][i]),
            "mean_coll": float(tr["mean_coll"][i]),
            "channel": "model",
        })
    return {"points": rows, "track": out.get("track"),
            "nu_ref": float(out["nu_ref"]), "drive": out["drive"],
            "channel": "model"}


__all__ = ["WINDOW_US", "MC_N_ENS", "MC_N_STEPS", "MIN_EVENTS", "TIER_CAP",
           "GATE_BIMODALITY_MAX", "BIMODALITY_NOISE_COEF", "window_gates",
           "resolve_tier", "window_report", "model_series"]

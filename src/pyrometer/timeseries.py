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
  widths 1.21-1.85 where the exogenous reads ~1; lab record, tasks 54, 56) --
  so in `gate_mode="mask"` a bimodality failure masks `sigma_u`/`sig_ratio`/
  `sigma_T` and keeps the temperature/energy means, exactly mirroring the
  steady-state pipeline, where that gate withdrew widths but tier-2 `T_u` is
  the standing default for coherent-driven conditions (it is the input every
  tier-3 correction is applied to). Only `min_events` masks a whole window.

* **That gate is a property of the condition, not of the window** -- it is
  evaluated once, on the whole segment's ambient pool (`segment_gate`), and
  every window carries the same verdict. Per-window `bimodality_ambient` is
  still reported, and it is a *diagnostic, never a verdict*: the same trap
  the windowed `Z_K` falls into, arrived at from the other direction. See
  `segment_gate` for the measurement that settled it.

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


def segment_gate(v_ion, rng, *, bimodality_max=GATE_BIMODALITY_MAX,
                 drive_axis=1, T_gas=T_GAS, mg_da=MG_DA):
    """The width-trust verdict for a whole segmented condition.

    `sc.bimodality` of the ambient-resampled `drive_axis` component of the
    **entire** input pool, against the tier-3 licence's own threshold. This is
    `sc.license_condition`'s bimodality leg, computed at the scale it was
    calibrated at; `window_report` evaluates it once and stamps every window
    of the segment with the result.

    **Why it is not evaluated per window** (lab record, task 57, which
    replaced a per-window threshold calibrated on synthetic i.i.d. pools).
    The statistic only converges to 1 on a thermal component over many
    independent samples of the drive axis, and the events inside one window
    are not independent -- they are consecutive points on one continuous
    trajectory. On the real conditions the licence *certifies* (segment-scale
    1.00-1.05), per-window values at the default window read 1.07-1.83 in the
    median and to 3.0 in the tail, while equal-sized samples drawn from
    across the same segment read 1.02-1.20: the excess is temporal, not a
    small-sample effect. Thinning windows to a fixed event count confirms it
    directly -- the value keeps falling with window *duration* at fixed count
    (log-log slope -0.11 to -0.62 on those conditions) where a count-driven
    floor would be flat. The scale that sets it is the drive-axis envelope
    autocorrelation time, measured at 22-56 us on ten of the eleven certified
    conditions against a 100 us default window; the eleventh, at 5 us, is the
    one whose windows do sit near the i.i.d. null.

    The consequence is that no per-window threshold works. Over 11 certified
    and 9 gate-failing real conditions, the best achievable per-window
    threshold at the default window still false-fires on 36 % of certified
    windows while missing 12 % of exposed ones (AUC 0.81), and the overlap
    survives to 800 us windows. At segment scale the same statistic separates
    the two classes completely (certified <= 1.05, exposed >= 1.28 across
    those 20 conditions), which is where the gate belongs.

    Returns a dict carrying the value, the threshold and the verdict; pass it
    to `window_gates`, or hand `window_report` one measured elsewhere (the
    `bimodality_ambient` of `sc.license_condition` on the same pool is this
    same quantity).
    """
    v_ion = np.asarray(v_ion)
    v_amb, _ = physics.ambient_pool(v_ion, rng, T_gas=T_gas, mg=mg_da * DA)
    bim = float(sc.bimodality(v_amb[:, drive_axis]))
    return {"n_events": int(v_ion.shape[0]),
            "bimodality_ambient": bim,
            "bimodality_max": float(bimodality_max),
            "drive_axis": int(drive_axis),
            "passed": bool(bim <= float(bimodality_max))}


def window_gates(v_w, rng, segment, *, min_events=MIN_EVENTS, drive_axis=1,
                 T_gas=T_GAS, mg_da=MG_DA):
    """Evaluate one window's quality gates. -> (gates, v_amb, diag)

    `segment` is the condition-level verdict from `segment_gate`. It is
    required, and it is the only thing the bimodality gate consults: the
    width-trust decision cannot be made from one window's events at all (see
    `segment_gate` for the measurement that settled that).

    Gates, in order:

    * `"min_events"` -- fewer than `min_events` recorded events. Nothing
      sound can be computed, so the ambient resample is skipped too and
      `(gates, None, None)` is returned.
    * `"bimodality"` -- the *segment* failed `segment_gate`: this condition's
      ambient drive-axis pool is bimodal past the tier-3 licence's threshold
      (periodic drive-following reads 1.28-3.02 there against 1.00-1.05 on
      licensed conditions). It marks the windows whose exogenous width cannot
      be trusted (lab record, tasks 54, 56); the temperature/energy means
      stay reportable at tier 2 -- see the module docstring. Every window of
      one segment carries the same verdict.

    `gates["bimodality_ambient"]` is this window's own value of the
    statistic. It is reported as a **diagnostic only**: at window scale it is
    duration-driven and decides nothing. The verdict actually applied travels
    in `thresholds["segment_bimodality"]`.

    `v_amb`/`diag` are `physics.ambient_pool`'s resample and diagnostics --
    returned so the estimator consumes exactly the pool the gate judged (one
    resample per window).
    """
    v_w = np.asarray(v_w)
    n = int(v_w.shape[0])
    gates = {"n_events": n, "failed": [],
             "bimodality_ambient": float("nan"),
             "thresholds": {
                 "min_events": int(min_events),
                 "bimodality_max": float(segment["bimodality_max"]),
                 "segment_bimodality":
                     float(segment["bimodality_ambient"])}}
    if n < int(min_events):
        gates["failed"].append("min_events")
        gates["passed"] = False
        return gates, None, None
    v_amb, diag = physics.ambient_pool(v_w, rng, T_gas=T_gas, mg=mg_da * DA)
    gates["bimodality_ambient"] = float(sc.bimodality(v_amb[:, drive_axis]))
    if not segment["passed"]:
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
                  segment=None, drive_axis=1, n_ens=MC_N_ENS,
                  n_steps=MC_N_STEPS, mg_da=MG_DA, T_gas=T_GAS):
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

    **The bimodality gate is evaluated once for the whole trace**, by
    `segment_gate` on the entire input pool, and applies to every window
    (`segment_gate` says why it cannot be per-window). So the width channel
    is withdrawn for all windows or for none, matching the segment-scale
    licence verdict the condition already has. Pass `segment=` a verdict dict
    to skip the extra ambient resample -- e.g. one built from an
    `sc.license_condition` run on the same pool. That makes the segmentation
    prerequisite load-bearing in one more place: hand this function a pooled
    activation sequence rather than one condition and the gate averages over
    it (`pyrometer.metric.detect_pooling` first).

    One tier for the whole trace: `resolve_tier(case, tier)` is called once
    and its result stamps every window (the `tiered_report_set` mechanism),
    capped at tier 2.

    Reproducibility: window `k` draws everything (ambient resample, MC) from
    `rng.stream("timeseries:{label}:{k}")`, `label` defaulting to `case`, so
    the whole trace reproduces from the label alone and adding a window
    cannot shift another window's numbers.

    Returns `{"windows": [...], "resolved": ..., "segment": ...,
    "settings": ..., "n_windows": int, "n_masked": int,
    "n_width_masked": int}` -- `n_masked` counts fully masked windows,
    `n_width_masked` those whose width channel alone is masked, and
    `"segment"` is the `segment_gate` verdict every window was stamped with.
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
    if segment is None:
        segment = segment_gate(
            v_ion, stream("timeseries:{}:segment".format(label)),
            bimodality_max=bimodality_max, drive_axis=drive_axis,
            T_gas=T_gas, mg_da=mg_da)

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
            v_w, rk, segment, min_events=min_events, drive_axis=drive_axis,
            T_gas=T_gas, mg_da=mg_da)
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
        "windows": rows, "resolved": resolved, "segment": segment,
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
           "GATE_BIMODALITY_MAX", "segment_gate", "window_gates",
           "resolve_tier", "window_report", "model_series"]

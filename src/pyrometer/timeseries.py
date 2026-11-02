"""Time-resolved reporting: internal energy and temperature as functions of time.

Promoted from the windowed-trace exploration in the lab record (task 18), the
same promotion event that moved the exogenous MC (task 11) and the
self-consistent stepper here; the ordered-replay channel followed under its
own pre-registered gates (lab record, tasks 58, 59). Three channels:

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

* `ordered_width_report` / `ordered_trace` -- the ordered-replay channel
  (lab record, tasks 18, 35, 58): one ensemble carried through the *actual*
  recorded collision sequence in chronological order, the only estimator here
  that carries internal-energy state through time. `ordered_width_report`
  phase-folds the replay at a stated **programmed** period and reports
  `sig_ratio_folded` -- the phase-locked width at that period, the true-width
  estimator on a gated (programmed-modulation) condition and a lower bound
  everywhere else, because the fold removes aperiodic envelope-following
  width -- what the ensemble mean does as it follows the one shared drive,
  common-mode and phase-uncorrelated (measured: folded 1.022 at 70 V, where
  the ordered width is 2.57; lab record, tasks 59, 125, 142). Unfolded and
  pooled, the replay *is* that ordered width: `sig_ratio_pooled` on a time
  stream, rate-weighted as `sig_ratio_pooled_naive` on a collision record.
  `ordered_trace` is the unfolded trace, for lag work (`transition_lag`).
  **Neither reports a temperature**: driven from a collision record the
  replay is rate-weighted and no ordered analog of the ambient re-weighting
  exists; driven from a time stream that ground is gone, and the channel
  still leaves the temperature to `window_report` -- the records refuse
  temperature keys with the explanation (see `OrderedRecord`).

**Which stream the ambient legs read** (lab record, tasks 134 and 138). A
flight may carry a `row_is: timestep` companion beside its collision file
(`pyrometer.data.open_flight`). Every entry point here takes it as
`timestep=(v, tof, ticks)`: `window_report`'s per-window driver and
`T_amb_E`, `segment_gate`'s and `window_gates`'s bimodality, and the ordered
replay's drive then read the time stream -- a plain `ticks`-weighted mean,
updates at the file's own rate -- and the de-weighted collision rows
otherwise, which is every file of record without a companion. The event
floor (`min_events`) and the event rate stay on the collision rows on both
paths, and every record says which path it took in `ambient_path`
(`physics.AMBIENT_PATHS` has the sentence a reader needs).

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

"""

import numpy as np
from scipy.optimize import curve_fit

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

# The per-window error bar (lab record, tasks 108-109): each window's T_u is
# the pooled estimate of `WINDOW_N_SHARDS` shards, each driving its own
# contiguous-block bootstrap resample of the window's recorded events
# (`mc.recorded_pool_report`), and its recording term is calibrated to the
# scatter between independent windows (`mc.between_factor(window_us,
# n_blocks)`, 1.53 at 100 us / 10 blocks). Uncalibrated, the within-window
# bootstrap read 1.68 / 1.45 / 1.28 x too narrow in sd at 50 / 20 / 10 blocks
# on 6 x 32 windows of stationary plateaus; the count stays 10, the least
# short of the three, so the factor has the least to carry.
WINDOW_N_SHARDS = 16
WINDOW_N_BLOCKS = 10

# Time-resolved reports cap at tier 2 -- see resolve_tier().
TIER_CAP = 2

# The same ambient-pool drive-axis gate the tier-3 licence uses
# (sc.license_condition); shared, not duplicated, so the two cannot drift.
GATE_BIMODALITY_MAX = sc.BIMODALITY_LICENCE_MAX
# ...and its duration floor: a segment shorter than the plateaus the
# threshold was set on leaves the verdict undetermined (lab record, task 107).
GATE_MIN_SPAN_US = sc.BIMODALITY_MIN_SPAN_US


def segment_gate(v_ion, rng, *, bimodality_max=None,
                 drive_axis=1, T_gas=T_GAS, mg_da=MG_DA, span_us=None,
                 min_span_us=GATE_MIN_SPAN_US, ticks=None):
    """The width-trust verdict for a whole segmented condition.

    `sc.bimodality` of the ambient-resampled `drive_axis` component of the
    **entire** input pool, against the tier-3 licence's own threshold. This is
    `sc.license_condition`'s bimodality leg, computed at the scale it was
    calibrated at; `window_report` evaluates it once and stamps every window
    of the segment with the result.

    `ticks` (lab record, task 138): given, `v_ion` is the segment's **time
    stream** and `ticks` its row weights; the statistic is then read on
    that sample directly, no resample, and judged against the time stream's
    own ceiling, `sc.BIMODALITY_LICENCE_MAX_TIME`, which is not the
    resample's (`sc.bimodality_ceiling`; the comment above that constant
    says why). `bimodality_max` overrides the path's ceiling when given.
    The verdict carries `ambient_path`.

    `span_us`, if given, is the segment's duration, and a segment shorter
    than `min_span_us` is returned **undetermined** (`passed` False,
    `undetermined` True): the statistic follows the ion's positional
    history, which decorrelates over 45-500 us, so a short segment sees a
    near-fixed micromotion amplitude and reads bimodal whatever its event
    count, while a long one averages over amplitudes (lab record, task 107;
    `sc.BIMODALITY_MIN_SPAN_US`). `window_report` passes its trace span.
    Without `span_us` the floor is not applied -- for a pool whose time base
    is synthetic, or a verdict the caller has already placed at segment
    scale.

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
    if ticks is None:
        path = physics.AMBIENT_PATH_DEWEIGHTED
        v_amb, _ = physics.ambient_pool(v_ion, rng, T_gas=T_gas,
                                        mg=mg_da * DA)
        bim = float(sc.bimodality(v_amb[:, drive_axis]))
    else:
        path = physics.AMBIENT_PATH_TIME
        bim = float(sc.bimodality(v_ion[:, drive_axis], ticks=ticks))
    if bimodality_max is None:
        bimodality_max = sc.bimodality_ceiling(path)
    undetermined = bool(span_us is not None
                        and float(span_us) < float(min_span_us) - 1e-6)
    return {"n_events": int(v_ion.shape[0]),
            "bimodality_ambient": bim,
            "bimodality_max": float(bimodality_max),
            "ambient_path": path,
            "drive_axis": int(drive_axis),
            "span_us": None if span_us is None else float(span_us),
            "min_span_us": float(min_span_us),
            "undetermined": undetermined,
            "passed": bool(bim <= float(bimodality_max)) and not undetermined}


def window_gates(v_w, rng, segment, *, min_events=MIN_EVENTS, drive_axis=1,
                 T_gas=T_GAS, mg_da=MG_DA, timestep_w=None):
    """Evaluate one window's quality gates. -> (gates, v_amb, diag)

    `segment` is the condition-level verdict from `segment_gate`. It is
    required, and it is the only thing the bimodality gate consults: the
    width-trust decision cannot be made from one window's events at all (see
    `segment_gate` for the measurement that settled that).

    `timestep_w` (lab record, task 138): the window's rows of the flight's
    time stream, `(v, ticks)`, when the flight has one. The event floor is
    still taken on the window's recorded events `v_w`; the ambient pool is
    then the time rows at their `ticks` -- returned as `v_amb` with
    `diag["ticks"]`, no resample -- and the diagnostic bimodality is read on
    them. `diag["ambient_path"]` says which.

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
    * `"segment_span"` -- the segment was too short for its verdict to be
      read at all (`segment["undetermined"]`, lab record, task 107). The
      width channel is withheld exactly as for `"bimodality"`, but the
      condition is not thereby exposed: it is unread.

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
                     float(segment["bimodality_ambient"]),
                 "segment_span_us": segment.get("span_us"),
                 "min_span_us": float(segment.get("min_span_us",
                                                  GATE_MIN_SPAN_US))}}
    if n < int(min_events):
        gates["failed"].append("min_events")
        gates["passed"] = False
        return gates, None, None
    if timestep_w is None:
        v_amb, diag = physics.ambient_pool(v_w, rng, T_gas=T_gas,
                                           mg=mg_da * DA)
        diag["ambient_path"] = physics.AMBIENT_PATH_DEWEIGHTED
        gates["bimodality_ambient"] = float(sc.bimodality(
            v_amb[:, drive_axis]))
    else:
        v_amb, tk = timestep_w
        v_amb = np.asarray(v_amb)
        tk = np.asarray(tk, dtype=float)
        if v_amb.shape[0] == 0:
            raise ValueError("the window holds recorded events but no time "
                             "rows; the two streams do not cover the same "
                             "span")
        diag = {"n_in": int(v_amb.shape[0]), "n_out": int(v_amb.shape[0]),
                "ess": physics.effective_sample_size(tk),
                "ess_frac": physics.effective_sample_size(tk) / tk.size,
                "w_min": float(tk.min()), "w_max": float(tk.max()),
                "v2_ratio": 1.0, "ticks": tk,
                "ambient_path": physics.AMBIENT_PATH_TIME}
        gates["bimodality_ambient"] = float(sc.bimodality(
            v_amb[:, drive_axis], ticks=tk))
    if segment.get("undetermined", False):
        gates["failed"].append("segment_span")
    elif not segment["passed"]:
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
                   T_gas, m_da, mg_da, ambient_path):
    """A NaN record with the full key set, so a masked trace stays plottable."""
    rec = mc.apply_tier(float("nan"), case=case, resolved=resolved,
                        T_gas=T_gas)
    rec.update({
        "t_center_us": float(0.5 * (t0 + t1)),
        "t0_us": float(t0), "t1_us": float(t1),
        "window_us": float(window_us),
        "n_events": gates["n_events"],
        "n_ambient_rows": 0,
        "ambient_ess_frac": float("nan"),
        "u_mean": float("nan"), "sigma_u": float("nan"),
        "sig_ratio": float("nan"), "sigma_T": float("nan"),
        "T_u_sd": float("nan"), "T_u_ci95": float("nan"),
        "T_u_sd_tier2": float("nan"), "T_u_ci95_tier2": float("nan"),
        "T_u_sd_within": float("nan"), "T_u_ci95_within": float("nan"),
        "error_kind": None, "error": None, "error_settings": None,
        "m_da": m_da, "mg_da": mg_da,
        "T_amb_E": float("nan"),
        "ambient_path": ambient_path,
        "bimodality_ambient": gates["bimodality_ambient"],
        "gates": {"passed": gates["passed"], "failed": list(gates["failed"]),
                  "mode": gate_mode, "thresholds": gates["thresholds"]},
    })
    return rec


def _slice_timestep(timestep, lo, hi):
    """The time rows of `timestep` with `lo <= tof < hi`. -> (v, tof, ticks)."""
    v_t, tof_t, ticks = timestep
    tof_t = np.asarray(tof_t, dtype=float)
    m = (tof_t >= lo) & (tof_t < hi)
    return np.asarray(v_t)[m], tof_t[m], np.asarray(ticks)[m]


def window_report(v_ion, tof, m_da, hc, case=None, label=None,
                  window_us=WINDOW_US, tier="auto", gate_mode="mask",
                  min_events=MIN_EVENTS, bimodality_max=None,
                  segment=None, drive_axis=1, n_ens=MC_N_ENS,
                  n_steps=MC_N_STEPS, mg_da=MG_DA, T_gas=T_GAS,
                  n_shards=WINDOW_N_SHARDS, n_blocks=WINDOW_N_BLOCKS,
                  workers=1, timestep=None):
    """Windowed, tier-stamped time series of the internal energy/temperature.

    `v_ion`/`tof` are the recorded events of **one segmented condition**
    (segment first -- `pyrometer.metric.detect_pooling`); `tof` in
    microseconds. Each `window_us`-wide window is estimated independently at
    the standing tier-2 pathway: `physics.ambient_pool` (tier 1),
    `mc.simulate` at the reduced settings, `mc.steady_state_report` (recoil),
    `mc.apply_tier` with the trace's single resolved tier -- run as
    `mc.recorded_pool_report` on the window's recorded events, so each
    window's `T_u` carries `T_u_sd` / `T_u_ci95`, its combined recording + MC
    error (lab record, task 108; `n_shards`, `n_blocks`, and `workers` as in
    `pyrometer.shard` -- every window's shards go to the workers together),
    its recording term calibrated to the scatter between independent windows
    of that length (`mc.between_factor`, task 109; the uncalibrated value is
    `T_u_sd_within`). That error bar covers the window's finite recording and
    the MC; like the trace itself it cannot show an equilibration lag, and it
    carries none of the tier-2 systematic. Both channels are in every record -- energy (`u_mean`, `sigma_u`, J/ion) and temperature
    (`T_u`, `sig_ratio`, `sigma_T`, K) -- so the caller picks the plotting
    axis. See the module docstring for what this estimator structurally
    cannot show (equilibration lag) and does not report (per-window shape
    statistics).

    `timestep` (lab record, task 138): the flight's time stream over the
    same segment, `(v, tof, ticks)` as `pyrometer.data.Flight.timestep`
    carries it. Given, every ambient leg reads it -- the segment gate, each
    window's driver (`mc.recorded_pool_many` on the window's time rows at
    their `ticks`, blocks of time) and its `T_amb_E` -- and the de-weighted
    recorded events otherwise. The windows are still cut on `tof`, the
    `min_events` floor is still the window's recorded-event count, and every
    record carries `ambient_path`. `bimodality_max` defaults to the path's
    own ceiling (`sc.bimodality_ceiling`).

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
    it (`pyrometer.metric.detect_pooling` first). The trace's own span is
    handed to `segment_gate`, so a trace shorter than `GATE_MIN_SPAN_US`
    gets an **undetermined** segment verdict and its width channel is
    withheld on every window under the gate name `"segment_span"` (lab
    record, task 107) -- a precomputed `segment=` carries its own verdict
    and is not re-judged.

    One tier for the whole trace: `resolve_tier(case, tier)` is called once
    and its result stamps every window (the `tiered_report_set` mechanism),
    capped at tier 2.

    Reproducibility: window `k` draws its gate's ambient resample from
    `rng.stream("timeseries:{label}:{k}")` and shard `j` of its estimator from
    `rng.stream("timeseries:{label}:{k}:mc:shard{j}")`, `label` defaulting to
    `case`, so the whole trace reproduces from the label (and `n_shards`)
    alone, at any `workers`, and adding a window cannot shift another
    window's numbers.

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
    ambient_path = (physics.AMBIENT_PATH_DEWEIGHTED if timestep is None
                    else physics.AMBIENT_PATH_TIME)
    if bimodality_max is None:
        bimodality_max = sc.bimodality_ceiling(ambient_path)

    resolved = resolve_tier(case, tier)
    t0, t1 = float(tof.min()), float(tof.max())
    if segment is None:
        if timestep is None:
            segment = segment_gate(
                v_ion, stream("timeseries:{}:segment".format(label)),
                bimodality_max=bimodality_max, drive_axis=drive_axis,
                T_gas=T_gas, mg_da=mg_da, span_us=t1 - t0)
        else:
            v_ts, _, tk_s = _slice_timestep(timestep, t0, t1 + 1e-6)
            segment = segment_gate(
                v_ts, stream("timeseries:{}:segment".format(label)),
                bimodality_max=bimodality_max, drive_axis=drive_axis,
                T_gas=T_gas, mg_da=mg_da, span_us=t1 - t0, ticks=tk_s)

    n_win = max(1, int((t1 - t0) / float(window_us)))
    edges = np.linspace(t0, t1 + 1e-6, n_win + 1)

    rows = []
    n_masked = 0
    n_width_masked = 0
    wins = []
    for k in range(n_win):
        m = (tof >= edges[k]) & (tof < edges[k + 1])
        v_w = v_ion[m]
        rk = stream("timeseries:{}:{}".format(label, k))
        if timestep is None:
            ts_w = None
        else:
            v_tw, _, tk_w = _slice_timestep(timestep, edges[k], edges[k + 1])
            ts_w = (v_tw, tk_w)
        gates, v_amb, diag = window_gates(
            v_w, rk, segment, min_events=min_events, drive_axis=drive_axis,
            T_gas=T_gas, mg_da=mg_da, timestep_w=ts_w)
        wins.append((k, v_w, gates, diag, ts_w))
    live = [w for w in wins if "min_events" not in w[2]["failed"]]
    shards = mc.recorded_pool_many(
        [w[1] if w[4] is None else w[4][0] for w in live], hc,
        ["timeseries:{}:{}:mc".format(label, w[0]) for w in live],
        n_ens=n_ens, n_steps=n_steps, n_shards=n_shards, n_blocks=n_blocks,
        workers=workers, mg_da=mg_da, T_gas=T_gas,
        ticks=[None if w[4] is None else w[4][1] for w in live]) \
        if live else []
    by_k = {w[0]: u for w, u in zip(live, shards)}
    for k, v_w, gates, diag, ts_w in wins:
        if "min_events" in gates["failed"]:
            rows.append(_masked_record(edges[k], edges[k + 1], window_us,
                                       gates, gate_mode, case, resolved,
                                       T_gas, m_da, mg_da, ambient_path))
            n_masked += 1
            continue

        u_shards = by_k[k]
        u = np.concatenate(u_shards)
        if len(u_shards) >= 2:
            rec = mc.recorded_pool_record(
                u_shards, hc, m_da, label="timeseries:{}:{}:mc".format(
                    label, k), case=case, resolved=resolved,
                n_steps=n_steps, n_blocks=n_blocks,
                span_us=float(edges[k + 1] - edges[k]), mg_da=mg_da,
                T_gas=T_gas, ambient_path=ambient_path)
        else:
            rec = mc.tiered_report(u, hc, m_da, case=case, mg_da=mg_da,
                                   T_gas=T_gas, resolved=resolved)
            rec.update(T_u_sd=float("nan"), T_u_ci95=float("nan"),
                       T_u_sd_tier2=float("nan"),
                       T_u_ci95_tier2=float("nan"),
                       T_u_sd_within=float("nan"),
                       T_u_ci95_within=float("nan"), error_kind=None,
                       error=None, error_settings=None,
                       ambient_path=ambient_path)
        sig_ratio, sigma_T = rec["sig_ratio"], rec["sigma_T"]

        # the tier-1 pool-level channel, at the licence's own estimator:
        # the ambient mean on the window's own path -- the time rows at
        # their ticks, or the ambient-weighted recorded window (never the
        # resample).
        v_src, w, _ = physics.ambient_source(
            v_w, None if ts_w is None else (ts_w[0], None, ts_w[1]),
            T_gas=T_gas, mg=mg)
        v2_amb = float(np.average(np.einsum("ij,ij->i", v_src, v_src),
                                  weights=w))
        T_amb_E = mu * (v2_amb + 3.0 * KB * T_gas / mg) / (3.0 * KB)

        rec.update({
            "t_center_us": float(0.5 * (edges[k] + edges[k + 1])),
            "t0_us": float(edges[k]), "t1_us": float(edges[k + 1]),
            "window_us": float(window_us),
            "n_events": gates["n_events"],
            "n_ambient_rows": int(v_src.shape[0]),
            "ambient_ess_frac": float(diag["ess_frac"]),
            "u_mean": float(u.mean()), "sigma_u": float(u.std(ddof=1)),
            "sig_ratio": float(sig_ratio), "sigma_T": float(sigma_T),
            "T_amb_E": float(T_amb_E),
            "bimodality_ambient": gates["bimodality_ambient"],
            "gates": {"passed": gates["passed"],
                      "failed": list(gates["failed"]),
                      "mode": gate_mode, "thresholds": gates["thresholds"]},
        })
        if gate_mode == "mask" and ("bimodality" in gates["failed"]
                                    or "segment_span" in gates["failed"]):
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
                     "ambient_path": ambient_path,
                     "gate_mode": gate_mode, "drive_axis": int(drive_axis),
                     "mg_da": float(mg_da), "T_gas": float(T_gas),
                     "label": label, "n_shards": int(n_shards),
                     "n_blocks": None if not n_blocks else int(n_blocks),
                     "rng_labels": "timeseries:{}:<k>[:mc:shard<j>]".format(
                         label)},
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


# ---------------------------------------------------------------------------
# The ordered-replay channel (lab record, tasks 18, 35, 58, 59).
# ---------------------------------------------------------------------------

# Defaults promoted from the measurements that set them (lab record, tasks 18,
# 35): the width fold pools ~16 gate cycles so n_ens=1500 is not the limiting
# statistic; the trace runs 300 because a lag fit wants time resolution, not
# ensemble depth. Burn-in is max(2 periods, 400 us) -- the slower of the two
# equilibration scales seen on the real holds.
ORDERED_N_ENS = 1500
ORDERED_TRACE_N_ENS = 300
ORDERED_PHASE_BINS = 20
ORDERED_BURN_CYCLES = 2.0
ORDERED_BURN_MIN_US = 400.0
ORDERED_MIN_CYCLES = 2
ORDERED_RECORD_US = 2.0

# Ensemble shards of one replay (lab record, task 108). Members share only the
# recorded sequence, so the replay splits into independent shards whose
# per-event ensemble sums add exactly; this is for speed alone. Every shard
# sees the same recorded velocities, so the drive's component of the width --
# the ensemble mean following the one shared drive -- is common to all of
# them, and their spread says nothing about it or about the between-phase
# term: no error bar is formed from these shards.
ORDERED_N_SHARDS = 8

_ORDERED_T_REFUSAL = (
    "the ordered-replay channel reports no temperature -- permanently on a "
    "collision-recorded sequence (lab record, tasks 58, 142). There the "
    "replay drives from the recorded -- rate-weighted, pipe-biased -- event "
    "sequence, and no ordered analog of the ambient re-weighting exists: the "
    "update is stateful, so importance weights on increments change the "
    "dynamics rather than the average, and thinning events to 1/w breaks the "
    "real per-time collision rate that the lag channel exists to preserve. A "
    "temperature formed from this pool would carry the recording-rule bias "
    "(+9 to +187 K equivalent on the stationary anchors). The mean is "
    "published as u_mean_replay (J/ion, named for what it is); the folded "
    "width ratio survives the bias because it is referenced to canonical at "
    "the replay's own mean (measured 0.98-1.02 on stationary plateaus, and "
    "the same on both streams of one flight). For a reported temperature use "
    "window_report. On a flight's time stream (timestep=...) the replay "
    "drives at the file's own rate on the time-sampled velocity, so the "
    "rate-weighted bias is absent from its mean and the ground above with "
    "it -- but the channel still reports no temperature, as a policy of the "
    "record: that number is window_report's or mc.recorded_pool_report's, "
    "stamped with its tier, and this channel's record stays a width and a "
    "trace."
)


def _time_stream_updates(v_t, tof_t, ticks, nu_per_us, dt_us, rng):
    """The replay's update sequence from a time stream (lab record, task 134,
    M4; task 138). -> (v_seq, t_seq, n_per_row).

    Row `i` of the time stream stands for `ticks[i]` ticks of `dt_us` and
    carries the velocity the ion flew with; the IonSPA update fires at the
    file's own constant rate `nu_per_us` (the collision file's row count over
    its span), so the row drives `N_i ~ Poisson(nu_per_us * dt_us * ticks_i)`
    updates on that velocity, at times uniform in its interval. Pooled
    time-uniformly this is the single ion's time distribution -- task 125's
    finding-4 convention read off the record instead of re-simulated, and
    it reproduces that instrument at every pilot condition.
    """
    v_t = np.asarray(v_t, dtype=float)
    tof_t = np.asarray(tof_t, dtype=float)
    ticks = np.asarray(ticks, dtype=float)
    lam = float(nu_per_us) * float(dt_us) * ticks
    n = rng.poisson(lam)
    v_seq = np.repeat(v_t, n, axis=0)
    row = np.repeat(np.arange(v_t.shape[0]), n)
    off = rng.random(int(n.sum())) * (float(dt_us) * ticks[row])
    # sort the offsets within each row so the sequence is chronological
    order = np.lexsort((off, row))
    t_seq = (tof_t[row] + off)[order]
    v_seq = v_seq[order]
    return np.ascontiguousarray(v_seq), t_seq, n


def _infer_dt_us(tof_t, ticks):
    """`dt` of a time stream from its own rows: the span over the ticks
    between its first and last row. Pass the declared `dt_us`
    (`pyrometer.data.Flight.dt_us`) when you have it."""
    tof_t = np.asarray(tof_t, dtype=float)
    ticks = np.asarray(ticks, dtype=float)
    if tof_t.shape[0] < 2:
        raise ValueError("a time stream of one row has no dt; pass dt_us")
    return float((tof_t[-1] - tof_t[0]) / ticks[:-1].sum())


def _is_temperature_key(key):
    k = str(key)
    return (k == "T" or k.startswith("T_") or k.startswith("phase_T")
            or k.endswith("_T") or "temperature" in k.lower())


class OrderedRecord(dict):
    """An ordered-channel record: a dict that refuses temperature keys.

    Reading *or writing* any temperature-vocabulary key (`T_u`, `T_int`,
    `T_amb_E`, `phase_T*`, `sigma_T`, ...) raises a `KeyError` carrying the
    weighting explanation, so `rec["T_u"]` is an explained refusal rather
    than a bare missing-key error. On a collision-recorded drive the refusal
    is structural and permanent; on a time-stream drive its ground is gone
    and it stands as the record's policy -- see the module docstring and
    `ordered_width_report`. Everything else behaves as a plain dict.
    """

    def __missing__(self, key):
        if _is_temperature_key(key):
            raise KeyError("{!r}: {}".format(key, _ORDERED_T_REFUSAL))
        raise KeyError(key)

    def __setitem__(self, key, value):
        if _is_temperature_key(key):
            raise KeyError("{!r}: {}".format(key, _ORDERED_T_REFUSAL))
        dict.__setitem__(self, key, value)


class _PhaseAccum:
    """Per-phase-bin moment accumulator: the fold lives here, not downstream.

    `add(t, u)` books one replay step into the phase bin of `t` -- the step
    count, the ensemble mean of `u`, and the (population) ensemble variance
    -- but only inside the whole-cycle pool window `[t0, t1)`, so the fold is
    applied in the accumulator over exact per-bin sums rather than to a
    stored trace after the fact (lab record, task 35's estimator shape).
    Phase is `(t - t_origin) mod period`; each bin also keeps first-half /
    second-half cycle sums for the split-half diagnostic.

    `decompose()` returns the law-of-total-variance split on the accumulated
    moments:

        sigma_true^2 = E_phase[ Var_ens(u) ]  +  Var_phase( E[u | phase] )
                       "within", canonical      "between", the locked signal

    Averaging each bin over the pooled cycles removes the ensemble mean's
    walk with the shared drive -- the ion's aperiodic envelope-following
    width, common-mode across members and uncorrelated with phase -- while
    keeping anything phase-locked at the stated period, which is exactly the
    split the unfolded pooled width cannot make.
    """

    def __init__(self, t_origin, period_us, n_bins, t0, t1):
        self.t_origin = float(t_origin)
        self.period = float(period_us)
        self.n_bins = int(n_bins)
        self.t0, self.t1 = float(t0), float(t1)
        self.n_cycles = int(round((self.t1 - self.t0) / self.period))
        self._n_first = self.n_cycles // 2
        self.b_n = np.zeros(self.n_bins)
        self.b_mean = np.zeros(self.n_bins)
        self.b_var = np.zeros(self.n_bins)
        self.h_n = np.zeros((2, self.n_bins))
        self.h_mean = np.zeros((2, self.n_bins))

    def add(self, t, u):
        """Book one step; returns True iff `t` fell inside the pool window."""
        return self.add_moments(t, float(u.sum()), float(np.dot(u, u)),
                                u.shape[0])

    def add_moments(self, t, s1, s2, n):
        """`add` from the step's ensemble sums `s1 = sum u`, `s2 = sum u^2`
        over `n` members -- all a fold needs, and what shards merge on."""
        if not (self.t0 <= t < self.t1):
            return False
        m = float(s1) / n
        var = float(s2) / n - m * m
        b = int((t - self.t_origin) % self.period / self.period * self.n_bins)
        b = self.n_bins - 1 if b >= self.n_bins else b
        self.b_n[b] += 1.0
        self.b_mean[b] += m
        self.b_var[b] += var
        h = 0 if int((t - self.t0) / self.period) < self._n_first else 1
        self.h_n[h, b] += 1.0
        self.h_mean[h, b] += m
        return True

    def decompose(self):
        ok = self.b_n > 0
        w = self.b_n[ok] / self.b_n[ok].sum()
        mean_b = self.b_mean[ok] / self.b_n[ok]
        var_b = self.b_var[ok] / self.b_n[ok]
        u_bar = float((w * mean_b).sum())
        return {"u_bar": u_bar,
                "within": float((w * var_b).sum()),
                "between": float((w * (mean_b - u_bar) ** 2).sum()),
                "w": w, "mean_b": mean_b, "ok": ok,
                "n_steps": int(self.b_n.sum())}

    def split_half(self):
        """Phase profile of the first vs second half of the pooled cycles.

        The internal check that the stated period is right: a wrong period or
        a drifting one decorrelates the two half-profiles. Diagnostic only --
        it is meaningful when the between term is large and pure noise
        (corr ~ 0, or nan on an exactly flat profile) when it is not; nothing
        gates on it (lab record, task 58).
        """
        both = (self.h_n[0] > 0) & (self.h_n[1] > 0)
        out = {"n_cycles_first": int(self._n_first),
               "n_cycles_second": int(self.n_cycles - self._n_first),
               "n_bins_compared": int(both.sum()), "corr": float("nan")}
        if both.sum() >= 3:
            a = self.h_mean[0, both] / self.h_n[0, both]
            b = self.h_mean[1, both] / self.h_n[1, both]
            if a.std() > 0.0 and b.std() > 0.0:
                out["corr"] = float(np.corrcoef(a, b)[0, 1])
        return out


def _ordered_replay(v_ord, tof_ord, hc, rng, n_ens, mg, T_gas):
    """Carry ONE ensemble through the recorded collision sequence, in order.

    The private core both public entry points consume. Same per-collision
    IonSPA update as `mc.simulate`, with one structural difference: every
    ensemble member sees the *same* recorded ion velocity at each step, in
    recorded order, differing only in independent gas-partner draws. No
    resampling, no thinning -- each recorded event drives exactly one update,
    so the per-time collision rate is the real one (which is what makes the
    lag physical) and the pipe-weighting critique of treating the pool as
    i.i.d. does not arise; what remains is the rate-weighted *mean* bias the
    temperature refusal exists for. Yields `(t_us, u)` after every event; `u`
    is the live ensemble array (J/ion) -- callers must copy it to keep it.
    """
    u = np.full(int(n_ens), float(hc.UfromT(T_gas)))
    sig_g = np.sqrt(KB * T_gas / mg)
    for i in range(v_ord.shape[0]):
        vi = v_ord[i]
        Ti = hc.TfromU(u)
        speed = float(np.sqrt(vi[0] ** 2 + vi[1] ** 2 + vi[2] ** 2))
        ma = physics.pseudoatom_mass_n2(Ti, speed) * DA
        vg = rng.normal(0.0, sig_g, (u.shape[0], 3))
        va = rng.normal(size=(u.shape[0], 3)) * np.sqrt(KB * Ti / ma)[:, None]
        r = va - (vg - vi[None, :])
        Df = 2.0 * mg / (ma + mg)
        du = 0.5 * ma * (-2.0 * Df * np.einsum("ij,ij->i", va, r)
                         + Df ** 2 * np.einsum("ij,ij->i", r, r))
        u = np.maximum(u + du, 0.0)
        yield float(tof_ord[i]), u


def _replay_fused(v_ord, hc, rngs, sizes, mg, T_gas):
    """`_ordered_replay` for several shards at once. -> (s1, s2), (K, n_ev).

    Shard `k` owns `sizes[k]` contiguous members and draws from `rngs[k]` in
    the order a lone replay would; `s1[k, i]`/`s2[k, i]` are its sum of `u`
    and of `u^2` after event `i`. Elementwise arithmetic and segment sums
    (`np.add.reduceat`) make each shard's row independent of the others it
    is fused with.
    """
    K = len(sizes)
    bounds = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    n_all = int(bounds[-1])
    n_ev = v_ord.shape[0]
    u = np.full(n_all, float(hc.UfromT(T_gas)))
    sig_g = np.sqrt(KB * T_gas / mg)
    s1 = np.empty((K, n_ev))
    s2 = np.empty((K, n_ev))
    starts = bounds[:-1]
    for i in range(n_ev):
        vi = v_ord[i]
        Ti = hc.TfromU(u)
        speed = float(np.sqrt(vi[0] ** 2 + vi[1] ** 2 + vi[2] ** 2))
        ma = physics.pseudoatom_mass_n2(Ti, speed) * DA
        if K == 1:
            vg = rngs[0].normal(0.0, sig_g, (n_all, 3))
            za = rngs[0].normal(size=(n_all, 3))
        else:
            vg = np.concatenate([rngs[k].normal(0.0, sig_g, (sizes[k], 3))
                                 for k in range(K)])
            za = np.concatenate([rngs[k].normal(size=(sizes[k], 3))
                                 for k in range(K)])
        va = za * np.sqrt(KB * Ti / ma)[:, None]
        r = va - (vg - vi[None, :])
        Df = 2.0 * mg / (ma + mg)
        du = 0.5 * ma * (-2.0 * Df * np.einsum("ij,ij->i", va, r)
                         + Df ** 2 * np.einsum("ij,ij->i", r, r))
        u = np.maximum(u + du, 0.0)
        s1[:, i] = np.add.reduceat(u, starts)
        s2[:, i] = np.add.reduceat(u * u, starts)
    return s1, s2


def _replay_job(job):
    v_ord, hc, labels, sizes, mg, T_gas = job
    return _replay_fused(v_ord, hc, [stream(lab) for lab in labels], sizes,
                         mg, T_gas)


def _replay_moments(v_ord, hc, label, n_ens, mg, T_gas, n_shards, workers):
    """The ordered replay of `n_ens` members as `n_shards` shards.

    -> `(S1, S2, n)`: per recorded event, the whole ensemble's sum of `u` and
    of `u^2` (shard sums added in shard order, so the result is the same bits
    at any `workers`), and the member count. Shard `k` draws from
    `rng.stream(shard.shard_label(label, k))`.
    """
    from . import mc, shard
    sizes = shard.sizes(n_ens, n_shards)
    jobs = [(v_ord, hc, [shard.shard_label(label, k) for k in g],
             [sizes[k] for k in g], mg, T_gas)
            for g in mc._groups(n_shards, workers)]
    outs = shard.map_shards(_replay_job, jobs, workers)
    s1 = np.concatenate([o[0] for o in outs])
    s2 = np.concatenate([o[1] for o in outs])
    S1, S2 = s1[0].copy(), s2[0].copy()
    for k in range(1, s1.shape[0]):
        S1 += s1[k]
        S2 += s2[k]
    return S1, S2, int(n_ens)


def ordered_width_report(v_ion, tof, m_da, hc, period_us, *, label=None,
                         n_ens=ORDERED_N_ENS, n_phase_bins=ORDERED_PHASE_BINS,
                         burn_cycles=ORDERED_BURN_CYCLES,
                         burn_min_us=ORDERED_BURN_MIN_US,
                         min_cycles=ORDERED_MIN_CYCLES,
                         record_every_us=ORDERED_RECORD_US, drive_axis=1,
                         segment=None, mg_da=MG_DA, T_gas=T_GAS,
                         n_shards=ORDERED_N_SHARDS, workers=1, timestep=None,
                         dt_us=None):
    """The phase-locked internal-energy width at a stated programmed period.

    **On a flight's time stream** (`timestep=(v, tof, ticks)` over the same
    window, `dt_us` its declared interval -- `pyrometer.data.Flight.dt_us`
    -- inferred from the rows if not given; lab record, tasks 134 and 138):
    the replay drives from the time-sampled velocity at the collision file's
    own rate (`_time_stream_updates`) instead of one update per recorded
    event. That drive is rate-unbiased, and the record gains
    `sig_ratio_pooled`, the time-uniform pooled width over the whole-cycle
    window at the raw mean -- task 125's ordered-width convention
    (`sc.ORDERED_WIDTHS`) read off the record, which reproduces that
    instrument inside its uncertainty at every pilot condition. On the
    collision stream the same pooled quantity is `sig_ratio_pooled_naive`,
    the ordered width read rate-weighted, 0.04-0.12 wider. The fold
    runs on both paths unchanged; `drive_path` says which drove the replay.
    The temperature refusal stands on both (`OrderedRecord`).

    Replays the recorded events of **one segmented condition** in
    chronological order (`_ordered_replay`), burns in
    `max(burn_cycles * period_us, burn_min_us)`, pools **whole cycles only**
    (raises if fewer than `min_cycles` fit -- no silent fallback), and folds
    in the accumulator at `period_us` (`_PhaseAccum`). The reported number is

        sig_ratio_folded^2 = sig_ratio_within^2 + sig_ratio_between^2

    referenced to the canonical width at the replay's own mean. **What it
    is**: on a gated condition -- programmed modulation, physically pooled
    faster than the observable -- the width is phase-locked at the gate
    period by construction, so this is the true-width estimator of record
    there (measured 2.52-7.13 on the time-stream drive against exogenous
    reads of 1.01-1.11; lab record, task 151). On a gated condition the drive
    path matters: one update per collision row over-represents the hot phase,
    and the folded width reads 0.2-0.4 off the time-stream drive, all of it in
    the between part, so pass `timestep=` there whenever the flight has one.
    **What it is everywhere else**: a lower bound. The fold
    removes everything not phase-locked at `period_us`, which includes the
    ion's aperiodic envelope-following width -- the ensemble mean following
    the shared drive, whose pooled size is the ordered width -- so a folded
    ~1 on a non-gated condition says only that nothing is locked at that
    period, never that the width is canonical (measured: folded 1.022 at
    70 V, where the ordered width is 2.57; lab record, tasks 58, 125, 142).

    `period_us` is the **programmed** modulation period (the gate period on
    the gated class) and must be passed explicitly. Never a carrier period
    and never estimated from the data: the fold survives only while
    dP/P << 1/(n_phase_bins * n_cycles), a budget the carrier knowledge
    misses ~30x over a hold-length pool (lab record, task 58). The
    `phase_split_half` diagnostic (first- vs second-half phase profiles) is
    the internal check that the stated period is right; nothing gates on it.

    **No temperature is ever reported** -- the returned `OrderedRecord`
    refuses temperature keys with the explanation, and there is no tier
    stamp: the tier ladder is temperature vocabulary. The mean is
    `u_mean_replay` (J/ion, named for what it is; rate-weighted on a
    collision record); the phase profile is `phase_u` (J/ion).
    `sig_ratio_pooled_naive` is the un-folded pooled value on the collision
    stream, kept as a diagnostic of what the fold cannot see -- the ordered
    width, read rate-weighted (1.47-2.49 on stationary plateaus at 5-70 V
    where the fold reads 0.98-1.02; lab record, tasks 35, 142).

    Gate interactions: `segment` is a `segment_gate` verdict, computed here
    if not passed, and attached as **context that decides nothing**. On a
    gated condition it fails by construction -- the ambient pool is a
    duty-weighted mixture -- and that failure is precisely why this channel
    is the estimator of record there; likewise `metric.detect_pooling`
    flagging a gated hold is the correct answer, not a defect (lab record,
    task 35). Nothing is masked: the folded number is a valid lower bound
    everywhere.

    Cost: ~5 min per 3200 us hold (~6e5 events) at `n_ens=1500` in one
    unsharded process -- one numpy op per recorded collision, with a fixed
    per-event floor. The replay runs as `n_shards` ensemble shards
    (`pyrometer.shard`; `workers` as there, serial by default), for speed
    only: see `ORDERED_N_SHARDS` for why no error bar comes from them.
    Reproducibility: shard `k` of the replay draws from
    `rng.stream("timeseries:ordered:{label}:replay:shard{k}")` and the segment
    gate from `...:segment`, so the record reproduces from the label and
    `n_shards` alone, whatever `workers` is.
    """
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof, dtype=float)
    period = float(period_us)
    if not period > 0.0:
        raise ValueError("period_us must be positive, got {!r}"
                         .format(period_us))
    label = label if label is not None else "ordered"
    order = np.argsort(tof, kind="stable")
    v_ord, tof_ord = v_ion[order], tof[order]
    t_first, t_last = float(tof_ord[0]), float(tof_ord[-1])

    t0 = t_first + max(float(burn_cycles) * period, float(burn_min_us))
    n_cyc = int(np.floor((t_last - t0) / period))
    if n_cyc < int(min_cycles):
        raise ValueError(
            "ordered_width_report pools whole cycles only: {} cycle(s) of "
            "period_us={} fit after the {:.1f} us burn-in of a "
            "[{:.1f}, {:.1f}] us input, below min_cycles={}. A partial cycle "
            "weights one phase above its duty for a bookkeeping reason, so "
            "there is no silent fallback -- shorten the burn-in explicitly, "
            "or use a longer input.".format(
                n_cyc, period, t0 - t_first, t_first, t_last, min_cycles))
    t1 = t0 + n_cyc * period

    if segment is None:
        if timestep is None:
            segment = segment_gate(
                v_ion, stream("timeseries:ordered:{}:segment".format(label)),
                drive_axis=drive_axis, T_gas=T_gas, mg_da=mg_da,
                span_us=t_last - t_first)
        else:
            segment = segment_gate(
                np.asarray(timestep[0]),
                stream("timeseries:ordered:{}:segment".format(label)),
                drive_axis=drive_axis, T_gas=T_gas, mg_da=mg_da,
                span_us=t_last - t_first, ticks=timestep[2])

    drive = _replay_input(v_ord, tof_ord, timestep, dt_us, label)
    acc = _PhaseAccum(t_first, period, n_phase_bins, t0, t1)
    S1, S2, n = _replay_moments(
        drive["v"], hc, "timeseries:ordered:{}:replay".format(label),
        int(n_ens), mg_da * DA, T_gas, int(n_shards), workers)
    t_upd = drive["t"]
    trace_t, trace_u = [], []
    last = -np.inf
    n_pooled = 0
    for i in range(t_upd.shape[0]):
        t = float(t_upd[i])
        n_pooled += acc.add_moments(t, S1[i], S2[i], n)
        if t - last >= float(record_every_us):
            trace_t.append(t)
            trace_u.append(float(S1[i]) / n)
            last = t

    dec = acc.decompose()
    u_bar, within, between = dec["u_bar"], dec["within"], dec["between"]
    sig_B = float(hc.sigma_canonical(hc.TfromU(u_bar)))
    tr_t, tr_u = np.array(trace_t), np.array(trace_u)
    m = (tr_t >= t0) & (tr_t < t1)
    naive = (float(np.sqrt(within + tr_u[m].var()) / sig_B)
             if m.any() else float("nan"))
    idx = np.arange(acc.n_bins)[dec["ok"]]

    rec = OrderedRecord({
        "channel": "ordered",
        "drive_path": drive["path"],
        "period_us": period,
        "n_phase_bins": int(n_phase_bins),
        "n_cycles": int(n_cyc),
        "pool_window_us": [t0, t1],
        "n_events_replayed": int(v_ord.shape[0]),
        "n_updates": int(t_upd.shape[0]),
        "n_events_pooled": int(n_pooled),
        "n_ens": int(n_ens),
        "u_mean_replay": u_bar,
        "sigma_u_folded": float(np.sqrt(within + between)),
        "sigma_B_ref": sig_B,
        "sig_ratio_folded": float(np.sqrt(within + between) / sig_B),
        "sig_ratio_within": float(np.sqrt(within) / sig_B),
        "sig_ratio_between": float(np.sqrt(between) / sig_B),
        "sig_ratio_pooled_naive": naive,
        "phase_us": ((idx + 0.5) * period / acc.n_bins).tolist(),
        "phase_u": dec["mean_b"].tolist(),
        "phase_weight": dec["w"].tolist(),
        "phase_split_half": acc.split_half(),
        "trace": {"t_us": tr_t.tolist(), "u_mean": tr_u.tolist()},
        "segment": segment,
        "settings": {"label": label, "m_da": float(m_da),
                     "mg_da": float(mg_da), "T_gas": float(T_gas),
                     "burn_cycles": float(burn_cycles),
                     "burn_min_us": float(burn_min_us),
                     "min_cycles": int(min_cycles),
                     "record_every_us": float(record_every_us),
                     "drive_axis": int(drive_axis),
                     "n_shards": int(n_shards),
                     "nu_file_per_us": drive["nu_per_us"],
                     "dt_us": drive["dt_us"],
                     "rng_labels":
                         "timeseries:ordered:{}:{{segment,replay:shard<k>"
                         "{}}}".format(label, ",updates"
                                       if timestep is not None else "")},
    })
    if timestep is not None:
        # the time-uniform pooled width over the whole-cycle window: the
        # state after each row's last update, weighted by the row's ticks
        # (rows before the first update carry no state and are skipped)
        n_row = drive["n_per_row"]
        tof_t = drive["tof_t"]
        tk = drive["ticks"]
        last_i = np.cumsum(n_row) - 1
        on = (tof_t >= t0) & (tof_t < t1) & (last_i >= 0)
        wsum = float(tk[on].sum())
        m1 = float(np.sum(tk[on] * S1[last_i[on]] / n) / wsum)
        m2 = float(np.sum(tk[on] * S2[last_i[on]] / n) / wsum)
        var = max(m2 - m1 * m1, 0.0)
        sig_B_pooled = float(hc.sigma_canonical(hc.TfromU(m1)))
        rec["u_mean_pooled"] = m1
        rec["sig_ratio_pooled"] = float(np.sqrt(var) / sig_B_pooled)
        rec["n_time_rows_pooled"] = int(on.sum())
    return rec


def _replay_input(v_ord, tof_ord, timestep, dt_us, label):
    """What the replay is driven with: the recorded events in order, or the
    time stream's Poisson update sequence at the file's own rate."""
    if timestep is None:
        return {"path": physics.AMBIENT_PATH_DEWEIGHTED, "v": v_ord,
                "t": tof_ord, "nu_per_us": None, "dt_us": None}
    v_t, tof_t, ticks = timestep
    v_t = np.asarray(v_t, dtype=float)
    tof_t = np.asarray(tof_t, dtype=float)
    ticks = np.asarray(ticks, dtype=float)
    if v_t.shape[0] == 0:
        raise ValueError("the time stream holds no rows in this window")
    span = float(tof_ord[-1]) - float(tof_ord[0])
    if not span > 0.0:
        raise ValueError("the recorded events span no time; the file's rate "
                         "cannot be read off them")
    nu_per_us = v_ord.shape[0] / span
    dt = _infer_dt_us(tof_t, ticks) if dt_us is None else float(dt_us)
    v_seq, t_seq, n_row = _time_stream_updates(
        v_t, tof_t, ticks, nu_per_us,
        dt, stream("timeseries:ordered:{}:updates".format(label)))
    return {"path": physics.AMBIENT_PATH_TIME, "v": v_seq, "t": t_seq,
            "nu_per_us": float(nu_per_us), "dt_us": dt, "n_per_row": n_row,
            "tof_t": tof_t, "ticks": ticks}


def ordered_trace(v_ion, tof, m_da, hc, *, label=None,
                  n_ens=ORDERED_TRACE_N_ENS, record_every_us=1.0,
                  mg_da=MG_DA, T_gas=T_GAS, n_shards=ORDERED_N_SHARDS,
                  workers=1, timestep=None, dt_us=None):
    """The unfolded chronological replay trace, for lag work and plotting.

    `timestep` / `dt_us` as in `ordered_width_report`: given, the replay
    drives from the flight's time stream at the file's own rate, and the
    trace is recorded at the update times; `drive_path` says which.

    One ensemble through the recorded sequence (`_ordered_replay`), recorded
    every `record_every_us`: `t_us`, `u_mean`, `u_sd_ens` (numpy arrays,
    J/ion). This is the only estimator in the package that carries
    internal-energy state through time, so a transition in `u_mean(t)`
    trailing the translational transition at the same wall-clock time is a
    genuine equilibration signal -- fit both with `transition_lag`. The
    ensemble starts at `T_gas` internal energy: give the input a margin
    before any feature of interest (the measured lags used ~500 us; lab
    record, task 18).

    Same temperature refusal as `ordered_width_report`, same grounds; the
    record is an `OrderedRecord` and the trace is published in J/ion.
    Sharded as `ordered_width_report` is (`n_shards`, `workers`), for speed
    only. Reproducibility: shard `k` draws from
    `rng.stream("timeseries:ordered:{label}:trace:shard{k}")`.
    """
    v_ion = np.asarray(v_ion)
    tof = np.asarray(tof, dtype=float)
    label = label if label is not None else "ordered"
    order = np.argsort(tof, kind="stable")
    v_ord, tof_ord = v_ion[order], tof[order]
    drive = _replay_input(v_ord, tof_ord, timestep, dt_us, label)
    S1, S2, n = _replay_moments(
        drive["v"], hc, "timeseries:ordered:{}:trace".format(label),
        int(n_ens), mg_da * DA, T_gas, int(n_shards), workers)
    t_upd = drive["t"]
    trace_t, trace_u, trace_sd = [], [], []
    last = -np.inf
    for i in range(t_upd.shape[0]):
        t = float(t_upd[i])
        if t - last >= float(record_every_us):
            m = float(S1[i]) / n
            trace_t.append(t)
            trace_u.append(m)
            trace_sd.append(float(np.sqrt(max(float(S2[i]) / n - m * m,
                                              0.0))))
            last = t
    return OrderedRecord({
        "channel": "ordered",
        "drive_path": drive["path"],
        "t_us": np.array(trace_t),
        "u_mean": np.array(trace_u),
        "u_sd_ens": np.array(trace_sd),
        "n_events_replayed": int(v_ord.shape[0]),
        "n_updates": int(t_upd.shape[0]),
        "n_ens": int(n_ens),
        "settings": {"label": label, "m_da": float(m_da),
                     "mg_da": float(mg_da), "T_gas": float(T_gas),
                     "record_every_us": float(record_every_us),
                     "n_shards": int(n_shards),
                     "nu_file_per_us": drive["nu_per_us"],
                     "dt_us": drive["dt_us"],
                     "rng_labels":
                         "timeseries:ordered:{}:{{trace:shard<k>{}}}".format(
                             label, ",updates" if timestep is not None
                             else "")},
    })


def _logistic(t, A0, A1, tmid, w):
    return A0 + (A1 - A0) / (1.0 + np.exp(-(t - tmid) / w))


def _fit_transition(t, y, tmid_guess, w_guess):
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    p0 = [float(y[:5].mean()), float(y[-5:].mean()), float(tmid_guess),
          float(w_guess)]
    try:
        popt, pcov = curve_fit(_logistic, t, y, p0=p0, maxfev=20000)
        perr = np.sqrt(np.diag(pcov))
        return {"A0": float(popt[0]), "A1": float(popt[1]),
                "tmid": float(popt[2]), "w": float(popt[3]),
                "tmid_err": float(perr[2]), "w_err": float(perr[3])}
    except Exception as e:                          # curve_fit's failure modes
        return {"error": str(e)}


def transition_lag(t_ref, y_ref, t_probe, y_probe, tmid_guess, *,
                   w_guess=100.0):
    """Lag of one transition behind another: paired logistic center fits.

    Fits `A0 + (A1 - A0) / (1 + exp(-(t - tmid)/w))` independently to the
    reference series (typically a translational trace) and the probe series
    (typically `ordered_trace`'s `u_mean`), and differences the centers:
    `lag_us = tmid_probe - tmid_ref`, positive when the probe trails. The fit
    is unit-agnostic -- the two series need not share units or sampling, only
    a clock -- and each must span its transition with settled ends (the
    initial amplitudes come from the first/last five points). `tmid_guess` is
    the shared initial center (us); `w_guess` the initial width.

    Returns `{"fit_ref", "fit_probe", "lag_us", "lag_err_us"}`; a failed fit
    carries `{"error": ...}` in its slot and `lag_us`/`lag_err_us` are None.
    `lag_err_us` is the quadrature sum of the two center errors. Measured on
    the four real ramps in hand, the lag is consistent with zero to
    +/- 9-23 us (lab record, task 18).
    """
    fit_ref = _fit_transition(t_ref, y_ref, tmid_guess, w_guess)
    fit_probe = _fit_transition(t_probe, y_probe, tmid_guess, w_guess)
    out = {"fit_ref": fit_ref, "fit_probe": fit_probe,
           "lag_us": None, "lag_err_us": None}
    if "tmid" in fit_ref and "tmid" in fit_probe:
        out["lag_us"] = fit_probe["tmid"] - fit_ref["tmid"]
        out["lag_err_us"] = float(np.hypot(fit_ref["tmid_err"],
                                           fit_probe["tmid_err"]))
    return out


__all__ = ["WINDOW_US", "MC_N_ENS", "MC_N_STEPS", "MIN_EVENTS", "TIER_CAP",
           "WINDOW_N_SHARDS", "WINDOW_N_BLOCKS",
           "GATE_BIMODALITY_MAX", "GATE_MIN_SPAN_US", "segment_gate",
           "window_gates",
           "resolve_tier", "window_report", "model_series",
           "ORDERED_N_ENS", "ORDERED_TRACE_N_ENS", "ORDERED_PHASE_BINS",
           "ORDERED_BURN_CYCLES", "ORDERED_BURN_MIN_US", "ORDERED_MIN_CYCLES",
           "ORDERED_RECORD_US", "ORDERED_N_SHARDS", "OrderedRecord", "ordered_width_report",
           "ordered_trace", "transition_lag"]

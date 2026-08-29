# pyrometer

pyrometer estimates the steady-state effective temperature of activated ions during ion
mobility and mass spectrometry experiments, starting from relative ion-neutral speed
distributions extracted from SIMION trajectories. The current method, a least-squares
Boltzmann fit to the speed distribution, loses meaning once that distribution is
non-Boltzmann. pyrometer instead drives a collision-by-collision internal-energy model with
the simulated velocities and reports the temperature of the ion's internal-energy steady
state, which stays near-Boltzmann under trapping conditions where the speed distribution does
not. The name is from pyrometry, i.e., inferring the temperature of something you cannot put
a thermometer into.

## What it reports

The reported set is declared in code as `pyrometer.physics.REPORTED`:

- **`T_u`**, the steady-state internal temperature from the collision update driven by the
  ambient (un-weighted) ion velocity pool. Driving the estimator with the recorded,
  collision-rate-weighted pool instead adds a one-sided bias that reaches hundreds of Kelvin
  at strong driving; `pyrometer.physics.ambient_weights` removes it exactly.
- **`T_amb_E`**, the ambient mean-relative-energy temperature, for comparability with
  two-temperature and Wannier theory.
- **`T_lsq`**, the least-squares Boltzmann fit, kept for continuity with prior work.
- **`Z_K`** and **`dT_coll`**, signed diagnostics of non-Boltzmann shape, with `Q_het` and
  `Q_shape` partitioning its mechanism (`pyrometer.metric`).
- **`T_u(t)` and `u(t)`**, the same internal temperature and energy as functions of time:
  `pyrometer.timeseries.window_report` runs the estimator independently per fixed-width time
  window, with per-window quality gates and the tier stamp on every window. Time-resolved
  reports cap at tier 2, because the per-condition corrections are steady-state measurements.
  `pyrometer.timeseries.model_series` and `pyrometer.sc.condition_clock` expose the
  self-consistent model's own trajectories on a condition's physical clock.
- **`sig_ratio_folded`**, the phase-locked internal-energy width at a stated programmed
  modulation period: `pyrometer.timeseries.ordered_width_report` replays the recorded collision
  sequence in chronological order and phase-folds it over whole cycles. On a condition whose
  driving is programmed to cycle (a gated guard), this is the width estimator of record; on any
  other condition it is a lower bound, because the fold cannot see width that is not
  phase-locked. This channel never reports a temperature — its driving pool is rate-weighted by
  construction, and the record refuses temperature keys with the explanation.
  `pyrometer.timeseries.ordered_trace` and `transition_lag` expose the same replay unfolded, for
  measuring equilibration lags between the translational and internal-energy transitions.

Every reported number also states its **correction tier**: how much of the known error it has
actually had removed, as opposed to merely stated. The ladder is declared in
`pyrometer.physics.CORRECTION_TIERS` and runs from the as-recorded pool (prohibited), through the
ambient pool and the recoil correction that every internal temperature carries, to a correction
measured at that one condition against the self-consistent, mutually recoiling model in
`pyrometer.sc`. Two rules are enforced rather than recommended: a report carries its tier, and one
table or fit uses a single tier for all of its points, because a mixture of tiers biases any
quantity read off the differences between conditions.

## Fresh clone

```
git clone https://github.com/bushgroup/pyrometer
cd pyrometer
git config core.hooksPath .githooks
uv sync                        # creates .venv/, installs pyrometer editable, from uv.lock
uv run tools/check_public.py   # data-free self-check on synthetic, seeded distributions
uv run tools/bootstrap.py      # clones the two reference checkouts into external/
uv run tools/check_public.py   # now also runs the checks that need them
```

`uv run <script>` needs no flags and no venv activation: `pyproject.toml` and the committed
`uv.lock` pin the interpreter (CPython 3.12, via `.python-version`) and the library versions.
Use `uv run` or activate `.venv/` rather than a bare `python` on `PATH`.

`git config core.hooksPath .githooks` is per-clone and not tracked by git. Without it,
commits do not receive the `Assisted-by:` trailer rewrite, and nothing refuses an oversized
file entering history.

## Layout

```
src/pyrometer/   constants, dataset registry, trajectory ingestion, heat capacity, physics
                 primitives, internal-energy MC, the self-consistent MC with its correction
                 store and licensing workflow, the non-Boltzmann metric, the benchmark-case
                 registry, windowed time-resolved reporting, and figure/results conventions
tools/           bootstrap.py (fetches external/) and check_public.py (the self-check)
external/        two other labs' published code, cloned in place by bootstrap.py and imported
                 in place, never vendored (not in this repository; see below)
```

## Reference code

Two published codebases are imported in place from `external/`, at commits pinned in
`tools/bootstrap.py`. They are the other labs' published record, so pyrometer calls them
rather than vendoring them:

- **[bushgroup/translational-temperature](https://github.com/bushgroup/translational-temperature)**,
  the SIMION-trajectory-to-speed-distribution pipeline and the published least-squares
  baseline that `T_lsq` wraps for bit-compatibility.
- **[prellgroup/GetIonSPA](https://github.com/prellgroup/GetIonSPA)**, the
  collision-by-collision internal-energy model (IonSPA) whose heat-capacity profiles and
  collision update the steady-state estimator builds on.

Without `external/`, the package imports and the data-free layers work; the heat capacity,
the internal-energy MC, and the least-squares baseline raise a specific error naming what to
fetch.

## Development record and data

The project's development record, i.e., the task history, working notes, per-task exploration
scripts, and the generated SIMION sweeps and measured instrument data, lives in a private
companion repository. When that repository is present (as a sibling checkout, or named by the
`PYROMETER_LAB` environment variable), `pyrometer.data` resolves and loads its datasets;
without it, the physics, metric, and MC layers are fully functional on synthetic input, which
is exactly what `tools/check_public.py` verifies.

This repository is private and carries no license file; licensing will be resolved before any
visibility change.

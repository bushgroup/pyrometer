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
uv run tools/bootstrap.py      # clones the reference checkout into external/
uv run tools/check_public.py   # now also runs the checks that need it
```

`uv run <script>` needs no flags and no venv activation: `pyproject.toml` and the committed
`uv.lock` pin the interpreter (CPython 3.12, via `.python-version`) and the library versions.
Use `uv run` or activate `.venv/` rather than a bare `python` on `PATH`.

`git config core.hooksPath .githooks` is per-clone and not tracked by git. Without it,
commits do not receive the `Assisted-by:` trailer rewrite, and nothing refuses an oversized
file entering history.

## Worked example

`examples/trajectory-walkthrough.ipynb` takes one real SIMION recording export
the whole way — text to Parquet to three effective temperatures — against a
purpose-built trajectory that ships with it. It is the fastest way to see the
path, and it is written to be pointed at your own export: its last section
lists what to change.

```
uv sync --group dev
uv run jupyter lab examples/trajectory-walkthrough.ipynb
```

Sections 1–6 need nothing fetched; sections 7–8 use `external/` and skip with
a message when it is absent. The notebook ships with outputs stripped, and
`check_public.py` both refuses one committed with execution artefacts in it
and executes it end to end whenever the dev group and `external/` are present,
so it cannot rot silently.

On its one condition the three estimators read about 552 K (`T_lsq`, the
published least-squares fit), 547 K (`T_amb_E`) and 539 K (`T_u`, the primary,
at correction tier 2) — and the same cell shows the step that is not optional,
since `T_lsq` computed on the recorded pool rather than the ambient one reads
about 596 K, of which **+44 K is pure recording artefact**. `examples/README.md`
says what the file is and, at more length, what it is not.

## Layout

```
src/pyrometer/   constants, dataset registry, the trajectory storage format and its
                 ingestion, heat capacity, physics primitives, internal-energy MC, the
                 self-consistent MC with its correction store and licensing workflow, the
                 non-Boltzmann metric, the benchmark-case registry, windowed time-resolved
                 reporting, and figure/results conventions
tools/           bootstrap.py (fetches external/), simion_to_parquet.py (the converter CLI)
                 and check_public.py (the self-check)
examples/        the worked example: one purpose-built SIMION export with its condition and
                 workbench records, and the notebook that walks export -> Parquet ->
                 temperature. pyrometer.EXAMPLE_DIR resolves it
external/        another lab's published code, cloned in place by bootstrap.py and imported
                 in place, never vendored (not in this repository; see below)
```

## Trajectory files

`pyrometer.traj` defines how this project stores a trajectory: **a
self-describing Parquet event table, one file per condition**. A reader holding
only the file — no conditions table, no lab notes, no copy of this package —
can still say what the file is, because the condition, the workbench facts
(what each velocity axis physically is, what one row represents, the segment
structure), the unit and meaning of every column, and the provenance of the
SIMION export it was converted from all travel in the file's own metadata.

- Required core: `tof` (µs) and `vx`/`vy`/`vz` (**km/s, as the instrument
  exported them**; the documented ×1e3 to m/s is applied on read).
- A fixed superset of canonical names for every known SIMION column, plus
  declared extras for anything else — so it stores trajectories generally, not
  SIMION dumps.
- `tof` ascending with row groups sized in microseconds of flight, so
  `traj.read(path, tof_range=(lo, hi))` skips whole row groups instead of
  decompressing a flight to keep a plateau.
- **Float columns are stored `float32` and `read` always hands back `float64`.**
  Those belong together. Narrowing is defensible because it is *measured*
  lossless against the source, not because 7.2 digits sounds like enough:
  SIMION prints six significant digits, and `write` checks every column with
  `traj.decimal_preserved`, refusing a cast that would drop a printed digit
  rather than rounding it away. Widening on read matters because storage dtype
  is not compute dtype — reducing over 10⁷ float32 values accumulates in
  float32 and loses far more than the archive ever did. `float64` storage stays
  available for a source that needs it, declared per file.

`tools/simion_to_parquet.py` converts a SIMION recording export and verifies
the result against it column by column — at the declared storage width, and
against the source's printed precision — before it counts as done.
`check_public.py` round-trips the whole path on synthetic data, so a clone with
no trajectories at all still exercises it, and `examples/` walks the same path
on a real one. To open a trajectory you already have — your own converted
export, rather than a key in one of this project's data trees — use
`pyrometer.data.open_trajectory(path)`, which returns `(v_ion, tof, ion_n)`
with velocities in m/s.

## Reference code

One published codebase is imported in place from `external/`, at a commit pinned in
`tools/bootstrap.py`. It is another lab's published record and it is still evolving, so
pyrometer calls it rather than vendoring a copy that could silently fork:

- **[prellgroup/GetIonSPA](https://github.com/prellgroup/GetIonSPA)**, the
  collision-by-collision internal-energy model (IonSPA) whose heat-capacity profiles and
  collision update the steady-state estimator builds on.

Without `external/`, the package imports and the data-free layers work — including the
least-squares `T_lsq` baseline and its zero-field control; only the heat capacity and the
internal-energy MC raise a specific error naming what to fetch.

A second codebase,
**[bushgroup/translational-temperature](https://github.com/bushgroup/translational-temperature)**,
was imported here until its development ended. Its least-squares Boltzmann fit of the
relative-speed distribution — the published method `T_lsq` reproduces — is now transcribed
into `pyrometer.physics.lsq_baseline`, with a provenance comment naming the source file,
function and pinned commit, and with the two measured departures from it (CODATA `k_B`, and
the project's seeded RNG in place of numpy's legacy global one) stated there in Kelvin. That
repository stays public and frozen at the pinned commit, which is what makes transcription
safe: a frozen upstream cannot fork away from the copy.

## Development record and data

The project's development record, i.e., the task history, working notes, per-task exploration
scripts, and the generated SIMION sweeps and measured instrument data, lives in a private
companion repository. When that repository is present (as a sibling checkout, or named by the
`PYROMETER_LAB` environment variable), `pyrometer.data` resolves and loads its datasets;
without it, the physics, metric, and MC layers are fully functional on synthetic input, which
is exactly what `tools/check_public.py` verifies.

This repository is private and carries no license file; licensing will be resolved before any
visibility change.

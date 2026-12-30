# pyrometer

![pyrometer: How hot is an ion? Illustration of a glowing ion, drawn as a cluster of spheres, among gas particles.](docs/pyrometer-banner.png)

pyrometer estimates the steady-state effective temperature of activated ions during ion
mobility and mass spectrometry experiments, starting from relative ion-neutral speed
distributions extracted from SIMION trajectories. The current method, a least-squares
Boltzmann fit to the speed distribution, loses meaning once that distribution is
non-Boltzmann. pyrometer instead drives a collision-by-collision internal-energy model with
the simulated velocities and reports the temperature of the steady state of the internal
energy of the ion, i.e., the temperature at which heating and cooling by collisions balance.
It is written for mass spectrometrists who simulate ion motion in SIMION and need a temperature
for the ions they simulate. The name is from pyrometry, i.e., inferring the temperature of
something you cannot put a thermometer into.

The words this project uses, several of which mean something narrower here than in everyday ion
mobility usage, are defined in [`docs/glossary.md`](docs/glossary.md). The numbers it reports,
with how to quote each one and when it means what it says, are defined in
[`docs/reported-quantities.md`](docs/reported-quantities.md), and
[`docs/reporting-guide.md`](docs/reporting-guide.md) says what to quote for a condition, which
caveats travel with it, and walks the example notebook through to a reported line.

## What it reports

The reported set is declared in code as `pyrometer.physics.REPORTED`:

- **`T_u`**, the steady-state internal temperature from the collision update driven by the
  ambient (un-weighted) ion velocity pool. Driving the estimator with the recorded,
  collision-rate-weighted pool instead adds a one-sided bias that reaches hundreds of Kelvin
  at strong driving; `pyrometer.physics.ambient_weights` removes it exactly.
- **`T_amb_E`**, the ambient mean-relative-energy temperature, for comparability with
  two-temperature and Wannier theory.
- **`T_lsq`**, the least-squares Boltzmann fit, kept for continuity with prior work. It is
  fitted on the recorded pool, as published values are, and printed with that pool's bias
  (`T_lsq − T_amb_E`) beside it; it is never the answer.
- **`Z_K`** and **`dT_coll`**, signed diagnostics of non-Boltzmann shape, with `Q_het` and
  `Q_shape` partitioning its mechanism (`pyrometer.metric`).
- **`T_u(t)` and `u(t)`**, the same internal temperature and energy as functions of time:
  `pyrometer.timeseries.window_report` runs the estimator independently per fixed-width time
  window, with a per-window event floor and the tier stamp on every window. Time-resolved
  reports cap at tier 2, because the per-condition corrections are steady-state measurements.
  `pyrometer.timeseries.model_series` and `pyrometer.sc.condition_clock` expose the
  self-consistent model's own trajectories on a condition's physical clock.
- **`sig_ratio_folded`**, the phase-locked internal-energy width at a stated programmed
  modulation period: `pyrometer.timeseries.ordered_width_report` replays the recorded collision
  sequence in chronological order and phase-folds it over whole cycles. On a condition whose
  driving is programmed to cycle (a gated guard), this is the width estimator of record; on any
  other condition it is a lower bound, because the fold cannot see width that is not
  phase-locked. This channel never reports a temperature, because its driving pool is
  rate-weighted by construction, and the record refuses temperature keys with the explanation.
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

## What it does not model

- **The rotation of nitrogen is neither modelled nor measured.** The simulated collisions and the
  internal-energy model both treat N2 as a structureless sphere, whereas a nitrogen molecule
  rotates. If its rotation takes up energy from the ion, `T_u` in nitrogen reads high, by an
  amount this project has not measured. No correction tier removes the term, and the
  systematic band does not include it. See
  [the glossary](docs/glossary.md#rotation-of-nitrogen).
- **The width reported with `T_u` is a control, not the width of the ion.** It comes from
  independently resampled driving. The width of the ion under its own time-ordered driving is
  larger (`pyrometer.sc.ORDERED_WIDTHS`).
- **One window must hold one condition.** An activation sequence taken whole gives a temperature
  that belongs to none of its parts.

The [reporting guide](docs/reporting-guide.md#standing-caveats) states the limits that travel
with a reported number.

## Install and check

```
git clone https://github.com/bushgroup/pyrometer
cd pyrometer
uv sync                        # creates .venv/, installs pyrometer editable, from uv.lock
uv run tools/check_public.py   # data-free self-check on synthetic, seeded distributions
uv run tools/bootstrap.py      # clones the reference checkout into external/
uv run tools/check_public.py   # now also runs the checks that need it
```

`uv run <script>` needs no flags and no venv activation: `pyproject.toml` and the committed
`uv.lock` pin the interpreter (CPython 3.12, via `.python-version`) and the library versions.
Use `uv run` or activate `.venv/` rather than a bare `python` on `PATH`.

To contribute commits, also run `git config core.hooksPath .githooks` once per clone. The hooks
put the `Assisted-by:` trailer in the form this project uses and refuse files over 5 MiB.

## Worked example

`examples/trajectory-walkthrough.ipynb` takes one real SIMION recording export
the whole way, from text to Parquet to three effective temperatures, with a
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
and executes it, and the companion below, end to end whenever the dev group
and `external/` are present, so neither can rot silently.

The ion is 2+ bradykinin held at one activated trap condition. On it the two
answer quantities read about 722 K (`T_amb_E`) and 706 K (`T_u`, the primary,
at correction tier 3 on the file's own measured correction; 720 K at tier 2),
and the published least-squares fit `T_lsq`, on the recorded pool as
published, reads about 844 K. The same cell shows the step that is not
optional: the same fit on the ambient pool reads about 744 K, so **+100 K of
that 844 K is pure recording artefact**. `examples/README.md` says what the
file is and, at more length, what it is not.

`examples/reporting-companion.ipynb` follows `docs/reporting-guide.md`
section by section on the same file, beside a 1+ bradykinin file that
carries no measured correction, so the two correction tiers can be seen side by side.

## Running a series of files

`tools/tint_queue.py` runs a directory of trajectory files through the worked example's recipe
and writes one CSV with one row per file: `T_u` with its correction tier and systematic band,
`T_amb_E`, and the condition's diagnostics. It needs this repository and `external/`, nothing else.

```
git clone https://github.com/bushgroup/pyrometer
cd pyrometer
uv run tools/bootstrap.py
uv run tools/tint_queue.py path/to/exports --glob "*.txt.gz" --out series.csv \
    --m-da 1060.56 --natoms 150 --clock-us 6300 9500
```

`git pull` picks up updates. Inputs are SIMION recording exports (`.txt` or `.txt.gz`) or
converted `.parquet` files, and nothing is written beside them. An export has to be recorded one
row per collision, each carrying the velocity before that collision;
`docs/simion-recording-guide.md` says how, and ships the SIMION program that writes such rows.

**One set of flags covers every file in an invocation.** `--m-da` (ion mass, Da), `--natoms`
(for the heat capacity) and `--clock-us LO HI` (the CLOCK window, half-open, in microseconds of
flight) are required, while `--n-ions` (ions per file, default 1) and `--drive-axis` (the velocity
component the confinement drive acts along, default 1, the lateral in-board axis) have
defaults. A series that varies any of them is run as separate invocations, which may write to the
same CSV because every row records the parameters it was computed under. The window has no
default because it is not universal: it is set by the flight programme, and two of this project's
own sweep families use windows that differ from the legacy one.

**The queue runs in parallel and resumes.** Files run one per worker process (`--workers`,
default one fewer than the machine's cores), and each row is written as its file finishes.
Running the same command again skips every file already finished with the same parameters and
retries every file that failed, so an interrupted queue (Ctrl-C, a closed terminal, a reboot) is
finished by running it again. A file that fails becomes an error row, with the reason in the
`error` column, and the queue carries on. On the 1+ example file one row takes about 60 s at the
default Monte Carlo sizes.

### What the columns mean

`pyrometer.batch` documents every column; these are the ones to read first.

- `T_u_K`: the steady-state internal temperature, the reported quantity.
- `tier` and `dT_sys_lo_K`, `dT_sys_hi_K`: every row here is reported at **tier 2**, because a
  file outside this package's registry has no measured correction of its own. Tier 2 reads high
  by a measured 1.5 to 3.1 % of the excess over the 298 K bath, and the two columns give that
  band in Kelvin at this row's temperature (both negative, so `T_u_K + dT_sys_*` spans it). It
  is a systematic, stated and not removed. All rows share the tier, so a table or fit across them
  is consistent, but it must not mix these rows with numbers corrected to tier 3.
- `T_u_sd_K` and `T_u_ci95_K`: the statistical error of `T_u`, from the finite length of the
  trajectory and from the Monte Carlo, with the two terms in `T_u_sd_rec_K` and `T_u_sd_mc_K`.
  It is the error within this one recording, and it understates the scatter between independent
  recordings of the same condition. On the 1+ example file it reads 4.8 K, nearly all of it the
  recording.
- `sigma_T_spread_K`: the ion-to-ion spread of the internal temperature. It is not an error bar
  on `T_u`. On the 1+ example file six copies under six seeds gave `T_u` values with a standard
  deviation of 1.6 K, which is how far reseeding alone moves one row, while `sigma_T_spread_K`
  read 36 K.
- `T_amb_E_K` and `T_amb_E_sd_K`: the ambient mean-relative-energy temperature and its bootstrap
  standard deviation over contiguous blocks of the trajectory. That standard deviation (4.7 K on
  the 1+ example) is a measure of how much a trajectory of this length limits any temperature
  taken from it.
- `shape_class`, `Q_het_longest_window`, `bimodality_ambient` and `bimodality_undetermined`: the
  condition's diagnostics: its shape class, `Q_het` at the longest dwell window, and the
  drive-axis bimodality, marked undetermined (`yes`) on a window shorter than 3200 µs. They gate
  nothing.
- `diagnostics_warning`: empty unless the shape class is `mixture` or `Q_het` at the longest
  dwell window is above `pyrometer.sc.Q_HET_WARN_MAX`, when it is the warning that the window
  may pool conditions or be gated. A warning, not a refusal. A CSV written before the licence
  was retired (lab record, task 231), with `licensed` and `failing_gates` columns, still reads
  with `pyrometer.batch.read_csv`, but a queue will not append to it.

### What a row cannot tell you

**No row says the internal-energy distribution is canonical.** `sigma_T_spread_K` comes from
independently resampled driving, and the ion's own width under its time-ordered driving is wider
(`pyrometer.sc.ORDERED_WIDTHS`; lab record, task 125), so quote it as a spread and nothing more.
The diagnostics do not change that, and they do not move `T_u`. On a CLOCK window shorter than
about 150 µs `Q_het_longest_window` cannot be read and is empty.

**One CLOCK window must hold one condition.** A window that pools several conditions, such as an
activation sequence taken whole, produces a `T_u` that belongs to none of them.
`diagnostics_warning` is the signal that something in the window is not one steady, deterministic
drive. An empty one is not proof that the window was segmented correctly.

**N2 only.** Any other `--gas` is refused, because the condition diagnostics and the shape
metrics have no other branch.

## Layout

```
src/pyrometer/   constants, dataset registry, the trajectory storage format and its
                 ingestion, heat capacity, physics primitives, internal-energy MC, the
                 self-consistent MC with its correction store and condition diagnostics, the
                 non-Boltzmann metric, the benchmark-case registry, windowed time-resolved
                 reporting, the resumable batch queue, and figure/results conventions
tools/           bootstrap.py (fetches external/), simion_to_parquet.py (the converter CLI),
                 tint_queue.py (the batch CLI) and check_public.py (the self-check)
examples/        the worked example: one purpose-built SIMION export with its condition and
                 workbench records, and the notebook that walks export -> Parquet ->
                 temperature. pyrometer.EXAMPLE_DIR resolves it. simion/ holds the SIMION
                 program that records a flight the same way
external/        another lab's published code, cloned in place by bootstrap.py and imported
                 in place, never vendored (not in this repository; see below)
```

## Trajectory files

`pyrometer.traj` defines how this project stores a trajectory: **a
self-describing Parquet event table, one file per condition**. A reader holding
only the file, with no conditions table, no lab notes, and no copy of this package,
can still say what the file is, because the condition, the workbench facts
(what each velocity axis physically is, what one row represents, the segment
structure), the unit and meaning of every column, and the provenance of the
SIMION export it was converted from all travel in the file's own metadata.

- Required core: `tof` (µs) and `vx`/`vy`/`vz` (**km/s, as the instrument
  exported them**; the documented ×1e3 to m/s is applied on read).
- A fixed superset of canonical names for every known SIMION column, plus
  declared extras for anything else, so it stores trajectories generally, not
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
  is not compute dtype: reducing over 10⁷ float32 values accumulates in
  float32 and loses far more than the archive ever did. `float64` storage stays
  available for a source that needs it, declared per file.

`tools/simion_to_parquet.py` converts a SIMION recording export and verifies
the result against it column by column, at the declared storage width and
against the printed precision of the source, before it counts as done.
`check_public.py` round-trips the whole path on synthetic data, so a clone with
no trajectories at all still exercises it, and `examples/` walks the same path
on a real one. To open a trajectory you already have, i.e., your own converted
export rather than a key in one of the data trees of this project, use
`pyrometer.data.open_trajectory(path)`, which returns `(v_ion, tof, ion_n)`
with velocities in m/s.

## Reference code

One published codebase is read in place from `external/`, at a commit pinned in
`tools/bootstrap.py`. It belongs to another lab and is still evolving, so pyrometer reads the
copy you download rather than including one:

- **[prellgroup/GetIonSPA](https://github.com/prellgroup/GetIonSPA)**, the
  internal-energy model (IonSPA) of the Prell group at the University of Oregon. pyrometer reads
  its heat-capacity profiles, and implements the collision update of its published equations in
  code of its own.

**IonSPA has its own license, which pyrometer does not change.** `tools/bootstrap.py` downloads
IonSPA from its authors, and no IonSPA file is included here. Its license allows non-profit
research use within your institution and does not allow you to redistribute it. Read
`external/GetIonSPA/LICENSE` before you use it.

Without `external/`, the package imports and the data-free layers work, including the
least-squares `T_lsq` baseline and its zero-field control; only the heat capacity and the
internal-energy MC raise a specific error naming what to fetch.

A second codebase,
**[bushgroup/translational-temperature](https://github.com/bushgroup/translational-temperature)**,
was imported here until its development ended. Its least-squares Boltzmann fit of the
relative-speed distribution, i.e., the published method that `T_lsq` reproduces, is now transcribed
into `pyrometer.physics.lsq_baseline`, with a provenance comment naming the source file,
function and pinned commit, and with the two measured departures from it (CODATA `k_B`, and
the project's seeded RNG in place of numpy's legacy global one) stated there in Kelvin. That
repository stays public and frozen at the pinned commit, which is what makes transcription
safe: a frozen upstream cannot fork away from the copy.

## What to cite

If you report a temperature from pyrometer, cite the work its model is built on, and state the
version of pyrometer you used (the tag, or the commit).

- **The collision model.** J. S. Prell, *Int. J. Mass Spectrom.*, 2024, **504**, 117290,
  [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290).
- **The heat capacities.** L. R. Paris, A. W. Green and J. S. Prell, *J. Am. Soc. Mass Spectrom.*,
  2025, **36**, 862–872, [10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).
- **The pseudo-atom mass in nitrogen.** A. W. Green and J. S. Prell, *J. Am. Soc. Mass Spectrom.*,
  2026, **37**, 2552–2564, [10.1021/jasms.6c00292](https://doi.org/10.1021/jasms.6c00292), and
  A. Green and J. Prell, Zenodo, 2026,
  [10.5281/zenodo.24696407](https://doi.org/10.5281/zenodo.24696407). The Zenodo record is
  licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). pyrometer uses its
  coefficients unchanged and its function with two changes, stated in `pyrometer.physics`: the
  sign of one term, and a floor at the mass of the gas.
- **IonSPA itself**, whose license asks you to cite the first two papers above and S. O. Shepherd, A. W. Green,
  E. P. Wylie, K. R. Newton, R. T. Kurulugama and J. S. Prell, *J. Am. Chem. Soc.*, 2025, **147**,
  46854–46870, [10.1021/jacs.5c07327](https://doi.org/10.1021/jacs.5c07327).

## Development record and data

The project's development record, i.e., the task history, working notes, per-task exploration
scripts, and the generated SIMION sweeps and measured instrument data, lives in a private
companion repository. When that repository is present (as a sibling checkout, or named by the
`PYROMETER_LAB` environment variable), `pyrometer.data` resolves and loads its datasets;
without it, the physics, metric, and (once `external/` is fetched) MC layers are fully
functional on synthetic input, which is exactly what `tools/check_public.py` verifies.

## License

pyrometer is distributed under the [BSD 3-Clause license](LICENSE), Copyright (c) 2026, University
of Washington. A few parts came from other work and keep its terms; they are listed in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md). The license does not cover IonSPA, which
`tools/bootstrap.py` downloads from its authors under their own license.

# Columns of the batch queue

`tools/flight_queue.py` writes one CSV with one row per trajectory file. This document says what
each column holds, in the order in which the columns are written
(`pyrometer.batch.COLUMNS`). The quantities are defined in
[reported-quantities.md](reported-quantities.md) and the words in the [glossary](glossary.md), and
this document links to them and defines none of its own. The [README](../README.md#running-a-series-of-files)
says how to run the queue, and the [reporting guide](reporting-guide.md#what-to-quote-in-order)
says what to quote from a row.

Read `status`, `T_u_K`, `T_u_ci95_K`, `dT_sys_lo_K`, `dT_sys_hi_K`, and `diagnostics_warning`
first. The numbers given as examples are those of one worked example, the shipped 2+ bradykinin flight,
`examples/data/bradykinin-2plus-35Vguard.txt.gz`, over its whole 436 µs.

## The file

| Column | What it holds |
| --- | --- |
| `file` | Name of the input file. |
| `path` | Its absolute path. |
| `sha256` | The SHA-256 of its bytes, which is how a rerun knows that the file has not changed. |
| `status` | `ok` or `error`. |
| `error` | On an error row, the type of the error and its message. Empty otherwise. |

## The internal temperature

| Column | What it holds |
| --- | --- |
| `T_u_K` | The [steady-state internal temperature, `T_u`](reported-quantities.md#steady-state-internal-temperature-t_u), in K. This is the number to report. Example: 717.3. |
| `T_u_sd_K` | Its [statistical standard deviation](reported-quantities.md#error-bar-of-t_u-t_u_sd), in K, from the finite length of the recording and from the Monte Carlo. It is the error within this one recording, and it understates the scatter between independent recordings of the same condition. Example: 6.7. |
| `T_u_ci95_K` | The half-width of the 95 % interval, in K, from the same two terms. It does not cover the systematic below, nor a time window that was set wrongly. Example: 14.3. |
| `T_u_sd_rec_K` | The part of `T_u_sd_K` that is from the recording. Example: 6.5. |
| `T_u_sd_mc_K` | The part of `T_u_sd_K` that is from the Monte Carlo. Example: 0.4. |

## The correction tier

| Column | What it holds |
| --- | --- |
| `tier` | The [correction tier](reported-quantities.md#correction-tier) of `T_u_K`. It is 2 in every row, because the queue looks for no measured residual. |
| `tier_name` | The name of that tier in `pyrometer.physics.CORRECTION_TIERS`. |
| `domain_warning` | Text only for a tier-3 temperature outside the bath in which tier 3 was validated (`pyrometer.sc.TIER3_DOMAIN`). It is therefore always empty here. |
| `dT_sys_lo_K` | The lower end of the [systematic band](reported-quantities.md#systematic-band), in K. Example: −12.6. |
| `dT_sys_hi_K` | The upper end of the band, in K. Example: −6.2. |

At tier 2, `T_u` reads high by +1.5 to +3.1 % (`pyrometer.sc.BAND`) of the excess temperature
`T_u − T_gas`. The two `dT_sys` columns give that band in kelvin at the temperature of the row.
Both are negative, so that `T_u_K + dT_sys_lo_K` to `T_u_K + dT_sys_hi_K` spans it. The band is a
systematic, is stated beside `T_u_K`, and is not applied to it. All rows of the queue share the
tier, so a table or fit across them is consistent, but it must not mix them with values of
`T_u_f`, i.e., with temperatures that are corrected to tier 3.

## The spread and the comparison temperature

| Column | What it holds |
| --- | --- |
| `sigma_T_spread_K` | The [spread of the internal temperature](reported-quantities.md#internal-temperature-spread-σ_t) from ion to ion, in K. It is not an error bar on `T_u`. Example: 43.7. |
| `T_cm_K` | The [center-of-mass temperature, `T_cm`](reported-quantities.md#center-of-mass-temperature-t_cm), in K, i.e., the temperature of two-temperature theory. Example: 721.7. |
| `T_cm_sd_K` | Its standard deviation, in K, from a bootstrap over contiguous blocks of the recording. It measures how much a recording of this length limits any temperature that is taken from it. Example: 6.7. |

`sigma_T_spread_K` belongs to the resampled width, i.e., to velocities that are resampled
independently. The [chronological width](reported-quantities.md#chronological-width), i.e., the width of the
internal-energy distribution of the ion under its own velocities in the order in which they
occurred, is larger wherever it was measured
on a driven condition (`pyrometer.sc.CHRONOLOGICAL_WIDTHS`), so no row says that the
internal-energy distribution is canonical.

## The diagnostics

The [diagnostics](reported-quantities.md#diagnostics) describe the condition. They change no
temperature, and they withhold none.

| Column | What it holds |
| --- | --- |
| `shape_class` | The shape of the relative-speed distribution: `boltzmann`, `coherent`, or `mixture`. |
| `Q_het_longest_window` | [`Q_het` at the longest dwell window](reported-quantities.md#dwell-window-heterogeneity-q_het_longest_window), the last of `pyrometer.sc.DWELL_TAUS_US`. It is `nan` on a time window too short to hold three of them. |
| `bimodality_time_weighted` | The [drive-axis bimodality](reported-quantities.md#drive-axis-bimodality-bimodality_time_weighted) of the time-weighted pool. |
| `bimodality_undetermined` | `yes` on a time window shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`), and `no` otherwise. That length was calibrated on the device of the examples, and another device may need a longer window. |
| `diagnostics_warning` | The [diagnostics warning](reported-quantities.md#diagnostics-warning-diagnostics_warning), if the shape class is `mixture` or `Q_het_longest_window` is above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`). Empty otherwise. |

The warning says that the window may pool several conditions or be gated. Quote it with the
temperature. An empty cell is not proof that the window holds one condition.

## The pool

| Column | What it holds |
| --- | --- |
| `n_events` | Collision records inside the time window. |
| `time_weighted_path` | How the [time-weighted pool](glossary.md#time-weighted-pool) was obtained: `time stream`, from velocities that were recorded at equal intervals of flight time, or `de-weighted collision stream`, from the collision records with each weighted by its mean time between collisions. See [time-weighted path](reported-quantities.md#time-weighted-path-time_weighted_path). |
| `n_time_rows` | Rows of the time stream inside the window, or 0 for a flight without one. |

## The parameters

A row records every parameter it was computed under, so that runs with different parameters can
share one CSV.

| Column | Flag | What it holds |
| --- | --- | --- |
| `m_da` | `--m-da` | Mass of the ion, in Da. |
| `natoms` | `--natoms` | Number of atoms of the ion, for the heat capacity. |
| `clock_lo_us` | `--clock-us` | Start of the time window, in µs of flight. The window includes it. |
| `clock_hi_us` | `--clock-us` | End of the time window, in µs of flight. The window excludes it. |
| `n_ions` | `--n-ions` | Ions flown per file. |
| `drive_axis` | `--drive-axis` | Velocity component along which the confining field oscillates: 0, 1, or 2 for `vx`, `vy`, or `vz`. Only the bimodality uses it. |
| `gas` | `--gas` | The gas. Only `n2` is accepted, because the diagnostics have no other branch. |
| `hc_profile` | none | The heat-capacity profile, always `peptide`. |
| `n_ens` | `--n-ens` | Ions in the Monte Carlo ensemble. |
| `n_steps` | `--n-steps` | Collisions per ion of the ensemble. |
| `n_shards` | `--n-shards` | Parts into which the ensemble is divided. The spread between them yields the error bar. |
| `n_blocks` | `--n-blocks` | Contiguous blocks of the recording in each bootstrap resample. |

## The run

| Column | What it holds |
| --- | --- |
| `seed_label` | The label of the random streams of the file. It is made from the file name, so a rerun of the same file with the same parameters and code returns the same numbers. |
| `commit` | The commit of pyrometer that computed the row, with `+dirty` if the code had uncommitted changes. |
| `elapsed_s` | Wall time of the file, in s. |
| `finished_utc` | When the row was written, in UTC. |

## Reruns and older files

- **A rerun of the same command** skips each file that has an `ok` row with the same path,
  parameters, and contents, and retries each file whose latest row is an error. When the queue
  completes, an error row that a later row replaces is removed.
- **New code does not invalidate old rows.** The queue prints a note when one CSV holds rows from
  several commits. Start a new CSV to compute every row with one version.
- **A CSV with older column names** (`T_amb_E_K`, `T_amb_E_sd_K`, `bimodality_ambient`,
  `ambient_path`, or the still older `licensed` and `failing_gates`) is read by
  `pyrometer.batch.read_csv`, which returns the current names. The queue does not append to such
  a file and asks for a new one.

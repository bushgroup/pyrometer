# A worked example

One real SIMION trajectory, walked the whole way: gzipped recording export →
self-describing Parquet → three effective temperatures that disagree.

```bash
uv run tools/bootstrap.py          # once, for sections 7-8
uv sync --group dev                # once, to run the notebook
uv run jupyter lab examples/trajectory-walkthrough.ipynb
```

Sections 1–6 run in a bare clone with nothing fetched. Sections 7–8 need the
read-only reference checkout under `external/`, and say so and skip rather
than failing when it is absent.

## What is here

| file | |
|---|---|
| `trajectory-walkthrough.ipynb` | the notebook. Ships with outputs stripped |
| `data/bradykinin-1plus-35Vguard.txt.gz` | the SIMION recording export, 3.2 MiB |
| `data/bradykinin-1plus-35Vguard.condition.json` | what the ion and the instrument were |
| `data/bradykinin-1plus-35Vguard.workbench.json` | what the columns and rows mean |

The two JSON sidecars are **tracked, and they are the record.** The notebook
also builds them inline, field by field, because typing them out is how you
learn which facts a trajectory file cannot tell you about itself — and then it
asserts that what it typed agrees with the tracked pair. A condition record
that exists only inside an editable notebook cell is not a record.

The `.parquet` the notebook produces, and the copies it writes, land in
`examples/out/`, which is gitignored. Only the source is tracked: the Parquet
is derived from it in three seconds, and the conversion is the thing being
taught.

## What it is for

**Primarily, to onboard you onto your own data.** If you have a SIMION
recording export and want a temperature out of it, this is the path, and
section 9 lists the five substitutions that make it yours. `load_trajectory`
resolves keys against data trees you do not have; `data.open_trajectory(path)`
reads a file you do have, and the notebook uses it throughout for that reason.

**Secondarily, to show why the package exists.** On this condition:

| | |
|---|---|
| `T_lsq`, the published least-squares Boltzmann fit, on the recorded pool | ≈ 600 K |
| `T_amb_E`, the mean relative kinetic energy | ≈ 547 K |
| `T_u`, the steady-state internal temperature | ≈ 539 K, tier 2 |

Three answers to "how hot is this ion", differing by more than their own
sampling noise, because they are three different questions. The first is
fitted on the recorded pool because that is what published values are, so it
is the number to set beside one, never the answer. The same cell shows the
step that is not optional: on the ambient pool the same fit reads ≈ 552 K, so
**+48 K of the first number is pure recording artefact**. A row exists because
a collision happened, and a fast ion collides more often.

An example where all three agreed would teach nothing.

## What it is not

One short flight, at one condition, on one instrument model, from one
realization of a stochastic collision simulation. Specifically:

- **Not a calibration point, and not a benchmark.** It is deliberately absent
  from `pyrometer.data.DATASETS`. A newcomer with their own file has an
  explicit path, not a registry key, which is the other reason it is not
  registered.
- **Not a measurement of bradykinin.** It is a simulation of one, under one
  collision model, at one set of voltages.
- **Not reproducible to the digit.** The estimators carry a few kelvin of
  sampling noise at this pool size, and the least-squares baseline draws its
  gas partners fresh on every call. Re-running the notebook moves the numbers
  above by a kelvin or two; the *differences* between them are much steadier,
  which is why the notebook prints those too.
- **Not safe to extend.** Held continuously at this guard voltage, this ion
  reaches the board at around 4.3 ms. The 501 µs flight never comes close, but
  a longer one at the same condition will not survive.

## Adapting it

Section 9 of the notebook is the checklist. The short version: point it at
your export, write your own `condition` and `workbench` blocks and track them
as files, keep the `full` write profile for anything you are archiving, and
**segment before you fit** — a file holding several conditions fitted as one
manufactures a signature belonging to none of them.

The notebook is executed by `uv run tools/check_public.py` whenever the dev
group and `external/` are both present, so it cannot rot silently. That check
also refuses a notebook committed with execution artefacts in it.

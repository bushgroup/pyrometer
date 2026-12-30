# pyrometer documentation

These documents say what pyrometer's words and numbers mean, and how to report them. They are
written for a mass spectrometrist who knows ion activation, drift physics and two-temperature
theory and has not seen this project. How to install and run the package is in the
[top-level README](../README.md); the worked examples are the three notebooks in `examples/`, of
which `reporting-companion.ipynb` follows the reporting guide section by section and
`tier3-correction.ipynb` the tier-3 guide.

## The documents

| Document | Read it to find out |
| --- | --- |
| [glossary.md](glossary.md) | What a word means here, where several mean something narrower than in everyday ion mobility usage, and which `pyrometer` function or constant carries each idea. |
| [reported-quantities.md](reported-quantities.md) | What each number pyrometer reports is, its units and correction tier, what is printed beside it, and the condition under which it means what it says. |
| [simion-recording-guide.md](simion-recording-guide.md) | How to record a SIMION flight that pyrometer can read: the recording contract, the Data Recording settings, the program `examples/simion/pyrometer_hs1.lua` that makes a stock HS1 flight meet the contract, and the checks that take an export to a verified `.parquet`. |
| [reporting-guide.md](reporting-guide.md) | What to quote for one simulated condition, in what order, which caveats travel with the numbers, and a worked example carried from the example notebook to a reported line. Its companion notebook, `examples/reporting-companion.ipynb`, works each section on real trajectories. |
| [tier3-guide.md](tier3-guide.md) | How to go from your own converted flight to a tier-3 correction sidecar, or to a reasoned stop at tier 2: what each step needs, what it costs, and where the correction has and has not been validated. Its companion notebook, `examples/tier3-correction.ipynb`, runs each step on the shipped example and a synthetic stand-in. |
| [batch-columns.md](batch-columns.md) | What each column of the summary CSV of the batch queue, `tools/flight_queue.py`, means. |
| [trajectory-format.md](trajectory-format.md) | What a `.parquet` trajectory file holds, and how a SIMION export is converted to one and verified. |

The terms and symbols are those of the manuscript, i.e., the article that defines these quantities;
a name the package used before it is given on the `*Also:*` line of the entry that replaced it.

The first two documents and the reporting guide are layered. The glossary defines the words, the
reported quantities are defined in those words, and the reporting guide defines nothing of its own:
it only uses the other two. The recording guide comes before all three: it produces the file the
others are about, and it too defines nothing of its own. The tier-3 guide sits between the
recording guide and the reporting guide, for a condition that is to be reported at tier 3, and
defines nothing either. The last two are references for the files the package writes and reads. A
reader who wants to report a number can start at the reporting guide and follow its links back; a
reader who wants the physics can read the glossary top to bottom, since it runs from physics
background to the project's conventions.

## How the documents are kept honest

`uv run tools/check_public.py` reads every `.md` file in this directory and checks three things,
so a change to the code cannot leave the prose behind silently.

1. **Every cited `pyrometer.*` name resolves**, so a renamed function cannot orphan an entry.
2. **Every quoted value still equals its constant**, at the precision printed. The marker form
   (a number, then the constant's name in backticks and parentheses) is stated in the header of
   [reported-quantities.md](reported-quantities.md#reported-quantities).
3. **Every relative link between the documents resolves**, anchors included, with headings
   slugged the way GitHub renders them.

## Adding a document

- **Re-include it by name in `.gitignore`.** Everything else in `docs/` is ignored, because this
  directory also holds copyrighted reference papers that are not the project's to license; one
  `!docs/<name>.md` line per public document keeps a paper's text from being tracked by accident.
- **Use the glossary's heading form** if the document defines terms: one `###` heading per term,
  its symbols in backticks after a comma, other names on an `*Also:*` line immediately below. The
  form is stated in [the glossary's header](glossary.md#how-to-read-an-entry).
- **Link, do not redefine.** A word the glossary defines, or a quantity the reported-quantities
  document defines, is linked to its entry there.
- **Run `uv run tools/check_public.py`** before committing.

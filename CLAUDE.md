# pyrometer — public-role code repo

Shared-core package `pyrometer` for steady-state effective temperatures of activated ions.
This is the **public-role half of a two-repo arrangement** (lab record, task 39): it carries
`src/pyrometer/`, the project files, and the public self-check — nothing else. The project's
narrative and data live in the private sibling **`bushgroup/pyrometer-lab`** (tasks, notes,
explorations, `data-project/`, `data-experiment/`, and the working CLAUDE.md with the full
scientific state, standing caveats and never-do list).

**Sessions are based here.** A gitignored `CLAUDE.local.md` imports the lab repo's CLAUDE.md;
if you are reading this file *without* that import, you have a public clone — the package and
`tools/check_public.py` are fully usable, the lab material is not yours to see.

## Rules that live with the code

- **Run anything with `uv run <path/to/script.py>`** — no flags, no venv activation. Never
  rely on the `python` on PATH.
- **`uv run tools/check_public.py`** after touching `src/pyrometer/` **or `examples/`** —
  data-free, seeded, and it exercises the external-dependent layers when `external/` is
  present and executes the example notebook when the `dev` group is too. The lab-side
  regression (`check_core.py`, run from the lab repo root) is the stronger gate; run both
  when you have the lab checkout.
- **`examples/` ships with the notebook's outputs stripped**, and `check_public.py` fails on
  one that does not. Re-run it before committing only through a tool that strips, or clear
  the cells by hand; `examples/out/` is where its generated files belong and is ignored.
- **`external/` is read-only reference material** (another lab's published code —
  `prellgroup/GetIonSPA` — fetched by `uv run tools/bootstrap.py` at a pinned commit). Never
  vendor, edit or reformat it. `pyrometer.external` is the only module that knows its layout.
- **Lab-side paths resolve through `pyrometer._lab_dir`**: `$PYROMETER_LAB`, then this root,
  then the sibling `../pyrometer-lab`. Code in `src/` must keep referring to lab material in
  opaque form ("lab record, task NN"), never by a path that only resolves lab-side.
- **Public commit messages are self-contained statements of the change.** Task IDs may appear
  as opaque references ("lab record, task 39") at most. Trailer is `Assisted-by: <model
  name>`, no email — never `Co-Authored-By:`. `.githooks/commit-msg` rewrites,
  `.githooks/pre-commit` rejects staged files over 5 MiB; both need
  `git config core.hooksPath .githooks` once per clone.
- **Commit identity is per sitting** on a shared account: `user.useConfigOnly=true`, set by the
  lab repo's `tools/who.ps1`; if nobody is set, ask who is sitting before committing.
- **`docs/` is gitignored for the reference PDFs; the project's own public docs are re-included
  by name** in `.gitignore` (`!docs/glossary.md`), one line per new doc. They follow the heading
  form stated in `docs/glossary.md`'s header, and `check_public.py` resolves their `pyrometer.*`
  names.
- **`.gitattributes` pins `* text=auto eol=lf`.**
- **BSD 3-Clause** (`LICENSE`). Code or numbers taken from elsewhere get an entry in
  `THIRD-PARTY-NOTICES.md`. The go-public date is an open decision (lab record, task 185).

## Maintaining this file

This file stays lean: rules for working *in this repo*, nothing about the science. Findings,
caveats and conventions belong in the lab repo's CLAUDE.md and notes. Keep it under 60 lines.

"""The one place that knows the layout of the read-only reference checkout.

Decision (lab record, task 07): **import from `external/` in place, do not
vendor.** Rationale: `prellgroup/GetIonSPA` is the published record of that
lab's method and is still evolving, so a vendored copy would silently fork;
and every number this project reports is meant to be comparable to what their
code does. The cost is that `external/` must be present -- so each accessor
raises a specific, actionable error rather than an ImportError or a
FileNotFoundError from three frames down.

If a repo function ever has to be modified rather than called, copy it into
`pyrometer/` with an explicit provenance comment naming file and function --
never edit anything under `external/`.

`external/` also holds two checkouts this module deliberately does not know
about, because nothing imports them: `UIMF-Library` and `uimfpy`, pinned by
`tools/bootstrap.py` for lab record, task 82. They are the sources
`pyrometer.uimf`'s decode was checked against -- read, not called -- so a
clone without them loses documentation, not behaviour, and no accessor here
needs to raise for their absence.

There was a second checkout here, `bushgroup/translational-temperature`, and
task 61 (2026-08-29) retired it. The rationale above turns on *silently
forking a moving record*: that repo's development ended, it stays public and
frozen at the commit `tools/bootstrap.py` pinned, and a frozen upstream cannot
fork -- leaving only the costs (a large clone, a sys.path mutation, a
module-scope matplotlib import in every script that touched the baseline, and
a control a public clone could not run). Its one function is now transcribed,
under the escape hatch above, into `physics.relative_speed_fit`; its two benchmark
trajectory files moved to the lab repo's `data-sample/`. The rationale still
holds for GetIonSPA, which is another lab's and still evolving.
"""

import os

from . import EXTERNAL

GETIONSPA = os.path.join(EXTERNAL, "GetIonSPA")

# repo-internal paths, isolated here so a repo re-layout is a one-line fix
_SPA_PKG = os.path.join(GETIONSPA, "release", "ionspa")


def _require(path, what, repo):
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{what} not found at {path}. Expected the read-only reference "
            f"repo {repo} under external/. Run "
            f"`uv run tools/bootstrap.py` to fetch it, or see the README's "
            f"'Reference code' section.")
    return path


def spa_file(fname):
    """Absolute path to a file inside the IonSPA release package."""
    return _require(os.path.join(_SPA_PKG, fname), f"IonSPA file {fname!r}",
                    "prellgroup/GetIonSPA")

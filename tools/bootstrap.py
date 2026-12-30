"""Fetch the read-only reference checkout a clone cannot ship: clone
prellgroup/GetIonSPA at its pinned commit into external/ and extract its
release zip.

`pyrometer.external` requires `external/GetIonSPA/` to be present (import in
place, never vendor: it is the published record of that lab's method, it is
still evolving, and every number this project reports is meant to be
comparable to what their code does), but it is not ours to redistribute, so it
is excluded from this repo. This script clones it at the commit this project
has been validated against, which enables the external-dependent checks in
`uv run tools/check_public.py`.

GetIonSPA's `main` branch is README/LICENSE only -- the actual programs ship
as a zip attached to a release *tag*, not committed to any branch. So
GetIonSPA needs an extra step beyond clone+checkout: fetch the `IonSPAfull1.0`
tag and unzip its `IonSPA-main.zip` blob into `release/`.

Run:  uv run tools/bootstrap.py
"""

import io
import os
import subprocess
import sys
import zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
EXTERNAL = os.path.join(ROOT, "external")

# Pinned 2026-08-19/20 (lab record, tasks 02 and 22).
#
# bushgroup/translational-temperature was cloned here too until task 61
# (2026-08-29) retired the dependency. Kept as provenance rather than deleted:
# https://github.com/bushgroup/translational-temperature at commit 6b51d4c is
# the source the relative-speed fit (`physics.relative_speed_fit`) was transcribed
# from, and the origin of the two trajectory files now in the lab repo's
# data-sample/. That repo is public and frozen at that commit, so it is also
# where anything dropped is re-fetched from.
GETIONSPA_URL = "https://github.com/prellgroup/GetIonSPA.git"
GETIONSPA_COMMIT = "e6cc4a2"           # main, README/LICENSE only
GETIONSPA_RELEASE_TAG = "IonSPAfull1.0"  # the actual programs, as a zip blob
GETIONSPA_RELEASE_ZIP = "IonSPA-main.zip"

# Pinned 2026-08-31 (lab record, task 82). Neither is imported: `pyrometer.uimf`
# is a from-scratch decoder, and these are the sources it was checked against.
# They are cloned rather than cited because the checks are specific enough that
# a reader needs the code -- the exact guard on a zero-marker skip, and the
# unit conversions between a stored calibration slope and an m/z.
#
# UIMF-Library is the format's reference implementation: `RlzEncode.Decode`
# fixes how a literal zero after a clamped run is read, and `UIMFDataReader`
# fixes how `MzCalibrator` is constructed from CalibrationSlope/Intercept.
UIMF_LIBRARY_URL = "https://github.com/PNNL-Comp-Mass-Spec/UIMF-Library.git"
UIMF_LIBRARY_COMMIT = "7b08449"          # v3.7.4-147, 2026-05-25
# uimfpy is what the instrument-side analysis scripts actually ran. Its
# `decode()` guards the same zero-marker skip on `previousValue < -1e10`, which
# no int32 value satisfies, so the skip never fires. That is why
# `pyrometer.uimf` offers ZERO_COUNTED at all: numbers already published from
# a uimfpy pipeline reproduce only under that reading.
UIMFPY_URL = "https://github.com/PNNL-Comp-Mass-Spec/uimfpy.git"
UIMFPY_COMMIT = "e127a91"                # master, 2022-12-14

# The path pyrometer.external actually reads -- verified after cloning.
_HCPROFILES = os.path.join(EXTERNAL, "GetIonSPA", "release", "ionspa", "hcprofiles2.json")


def run(*args, **kw):
    print("+", " ".join(args))
    return subprocess.run(args, check=True, **kw)


def clone_and_checkout(name, url, commit):
    dest = os.path.join(EXTERNAL, name)
    if os.path.isdir(dest):
        print(f"{dest} already exists -- skipping clone (not touching it).")
        return dest
    run("git", "clone", url, dest)
    run("git", "-C", dest, "checkout", commit)
    return dest


def extract_zip_blob(repo_dir, tag, path_in_repo, dest_dir, strip_prefix):
    """git show <tag>:<path> is a zip blob committed to a release tag (not a
    branch); unzip it in memory and write out with strip_prefix removed."""
    blob = run("git", "-C", repo_dir, "show", f"{tag}:{path_in_repo}",
              capture_output=True).stdout
    with zipfile.ZipFile(io.BytesIO(blob)) as zf:
        for info in zf.infolist():
            name = info.filename
            if not name.startswith(strip_prefix):
                continue
            rel = name[len(strip_prefix):]
            if not rel:
                continue
            out_path = os.path.join(dest_dir, rel)
            if info.is_dir() or name.endswith("/"):
                os.makedirs(out_path, exist_ok=True)
                continue
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with zf.open(info) as src, open(out_path, "wb") as dst:
                dst.write(src.read())


def bootstrap_getionspa():
    dest = clone_and_checkout("GetIonSPA", GETIONSPA_URL, GETIONSPA_COMMIT)
    release_dir = os.path.join(dest, "release")
    if os.path.isdir(release_dir):
        print(f"{release_dir} already exists -- skipping release extraction.")
        return
    run("git", "-C", dest, "fetch", "--tags")
    print(f"Extracting {GETIONSPA_RELEASE_ZIP} from tag {GETIONSPA_RELEASE_TAG} into {release_dir}")
    extract_zip_blob(dest, GETIONSPA_RELEASE_TAG, GETIONSPA_RELEASE_ZIP,
                     release_dir, "IonSPA-main/")


def main():
    os.makedirs(EXTERNAL, exist_ok=True)
    bootstrap_getionspa()
    # Documentation, not a dependency: check_public.py's UIMF checks are
    # data-free and self-contained, and pyrometer.uimf imports nothing from
    # either of these. A clone that skips them still passes every check.
    clone_and_checkout("UIMF-Library", UIMF_LIBRARY_URL, UIMF_LIBRARY_COMMIT)
    clone_and_checkout("uimfpy", UIMFPY_URL, UIMFPY_COMMIT)

    print()
    missing = [p for p in (_HCPROFILES,) if not os.path.exists(p)]
    if missing:
        print("MISSING after clone (repo layout may have changed upstream):")
        for p in missing:
            print(" -", p)
        sys.exit(1)
    print("The reference checkout is present and pyrometer.external's expected "
          "path resolves.")
    print()
    print("Next: the quick start in README.md. The self-check, "
          "uv run tools/check_public.py, is optional and takes several "
          "minutes.")


if __name__ == "__main__":
    main()

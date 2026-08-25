"""Fetch the read-only reference checkouts a clone cannot ship: clone the two
reference repos at their pinned commits into external/ and extract GetIonSPA's
release zip.

`pyrometer.external` requires `external/translational-temperature/` and
`external/GetIonSPA/` to be present (import in place, never vendor: both are
the published record of the two labs' methods, and every number this project
reports is meant to be comparable to what their code does), but they are not
ours to redistribute, so they are excluded from this repo. This script clones
them at the commits this project has been validated against, which enables
the external-dependent checks in `uv run tools/check_public.py`.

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
TRANSLATIONAL_URL = "https://github.com/bushgroup/translational-temperature.git"
TRANSLATIONAL_COMMIT = "6b51d4c"
GETIONSPA_URL = "https://github.com/prellgroup/GetIonSPA.git"
GETIONSPA_COMMIT = "e6cc4a2"           # main, README/LICENSE only
GETIONSPA_RELEASE_TAG = "IonSPAfull1.0"  # the actual programs, as a zip blob
GETIONSPA_RELEASE_ZIP = "IonSPA-main.zip"

# The paths pyrometer.external actually reads -- verified after cloning.
_TT_DATA = os.path.join(EXTERNAL, "translational-temperature", "data-sample")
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
    clone_and_checkout("translational-temperature", TRANSLATIONAL_URL, TRANSLATIONAL_COMMIT)
    bootstrap_getionspa()

    print()
    missing = [p for p in (_TT_DATA, _HCPROFILES) if not os.path.exists(p)]
    if missing:
        print("MISSING after clone (repo layout may have changed upstream):")
        for p in missing:
            print(" -", p)
        sys.exit(1)
    print("Both reference checkouts present and pyrometer.external's expected "
          "paths resolve.")
    print()
    print("Next: uv run tools/check_public.py")


if __name__ == "__main__":
    main()

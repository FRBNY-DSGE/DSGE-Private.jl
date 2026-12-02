#!/usr/bin/env python3
"""Snapshot the four current main commits into matching A and B environments."""

from pathlib import Path
import io
import json
import subprocess
import tarfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DEV = ROOT.parent
RUN = HERE / "run"
PACKAGES = ("DSGE", "SMC", "ModelConstructors", "StateSpaceRoutines")


def git(package, *args):
    return subprocess.check_output(["git", "-C", str(DEV / package), *args]).decode().strip()


def main():
    if RUN.exists():
        raise SystemExit(f"{RUN} already exists; keep or move the existing results first")
    commits = {p: git(p, "rev-parse", "origin/main") for p in PACKAGES}
    manifest_template = (ROOT / "Manifest.toml").read_text()

    for setup in ("A", "B"):
        base = RUN / setup
        for package in PACKAGES:
            source = DEV / package
            dest = base / "src" / package
            dest.mkdir(parents=True)
            archive = subprocess.check_output(
                ["git", "-C", str(source), "archive", commits[package]]
            )
            with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
                tar.extractall(dest, filter="data")

        if setup == "B":
            for package in PACKAGES:
                subprocess.run(
                    ["git", "apply", f"--directory={base.relative_to(ROOT) / 'src' / package}",
                     str(HERE / f"oct28_{package}.patch")],
                    cwd=ROOT, check=True,
                )

        env = base / "env"
        env.mkdir()
        (env / "Project.toml").write_text(
            '[deps]\n'
            'DSGE = "6cf23378-2c47-544c-b0c3-6efefe57ca11"\n'
            'ClusterManagers = "34f1f09b-3a8b-5176-ab39-66d58a4d544e"\n'
        )
        manifest = manifest_template.replace('path = "."', f'path = "{base / "src" / "DSGE"}"', 1)
        for package in PACKAGES[1:]:
            old = f'path = "{DEV / package}"'
            if manifest.count(old) != 1:
                raise RuntimeError(f"Expected one manifest path for {package}")
            manifest = manifest.replace(old, f'path = "{base / "src" / package}"')
        (env / "Manifest.toml").write_text(manifest)
        (base / "depot").mkdir()

    (RUN / "commits.json").write_text(json.dumps(commits, indent=2) + "\n")
    print(json.dumps(commits, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Verify the project's staged-science release policy. Requires Python 3.11+."""

import argparse
import json
import tomllib
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
DIRECT = {"scientific-workflow", "staged-math", "staged-physics"}
UPSTREAM = DIRECT | {"staged-compute", "staged-cubecl-cpu", "scientific-workflow-macros"}


def read(path):
    with path.open("rb") as manifest:
        return tomllib.load(manifest)


def check(offline):
    manifest = read(ROOT / "Cargo.toml")
    workspace = manifest["workspace"]
    for member in [".", *workspace["members"]]:
        config = read(ROOT / member / "Cargo.toml")
        for section in ("dependencies", "dev-dependencies", "build-dependencies"):
            for name, spec in config.get(section, {}).items():
                if isinstance(spec, dict):
                    name = spec.get("package", name)
                if name in UPSTREAM and (name not in DIRECT or spec != {"workspace": True}):
                    raise ValueError(f"{member} must inherit {name} from the workspace")

    lock = read(ROOT / "Cargo.lock")["package"]
    for name in sorted(UPSTREAM):
        versions = [p for p in lock if p["name"] == name]
        if len(versions) != 1 or versions[0].get("source") != REGISTRY:
            raise ValueError(f"Expected exactly one crates.io release of {name}")
        package = versions[0]
        version = package["version"]
        if name in DIRECT:
            dep = workspace["dependencies"][name]
            if isinstance(dep, dict):
                if {"git", "path", "registry"} & dep.keys():
                    raise ValueError(f"Unexpected source override for {name}")
                dep = dep["version"]
            if dep != f"={version}":
                raise ValueError(f"Pin {name} to the locked release")
        if not offline:
            url = f"https://index.crates.io/{name[:2]}/{name[2:4]}/{name}"
            request = Request(url, headers={"User-Agent": "numerical-methods-for-physics"})
            with urlopen(request, timeout=30) as response:
                releases = [json.loads(line) for line in response]
            active = {r["vers"]: r["cksum"] for r in releases if not r["yanked"]}
            if active != {version: package["checksum"]}:
                raise ValueError(f"Review {name} release status and checksum, active {list(active)}")
        print(name, version, "lock checked" if offline else "sole active version and checksum verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Only check manifests and lockfile")
    check(parser.parse_args().offline)

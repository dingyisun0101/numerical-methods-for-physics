#!/usr/bin/env python3
"""Verify the project's Wishbone and Workflow dependency policy. Requires Python 3.11+."""

import argparse
import json
import tomllib
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
DIRECT = {"scientific-workflow", "wishbone", "wishbone-physics"}
REQUIRED = DIRECT | {"wishbone-cuda", "scientific-workflow-macros"}
LEGACY = {"staged-cubecl-cpu", "staged-compute", "staged-math", "staged-physics"}
UPSTREAM = REQUIRED | LEGACY


def read(path):
    with path.open("rb") as manifest:
        return tomllib.load(manifest)


def check(offline, latest, migration=False):
    manifest = read(ROOT / "Cargo.toml")
    workspace = manifest["workspace"]
    if manifest.get("patch") or manifest.get("replace"):
        raise ValueError("Remove Cargo source overrides")
    if "wishbone" not in workspace["dependencies"]["scientific-workflow"].get("features", []):
        raise ValueError("Enable Workflow's Wishbone feature")
    for member in [".", *workspace["members"]]:
        config = read(ROOT / member / "Cargo.toml")
        for section in ("dependencies", "dev-dependencies", "build-dependencies"):
            for name, spec in config.get(section, {}).items():
                if isinstance(spec, dict):
                    name = spec.get("package", name)
                if name in UPSTREAM and (name not in DIRECT or spec != {"workspace": True}):
                    raise ValueError(f"{member} must inherit {name} from the workspace")

    lock = read(ROOT / "Cargo.lock")["package"]
    problems = []
    present = {p["name"] for p in lock}
    if present & LEGACY:
        raise ValueError(f"Unexpected retired backend: {present & LEGACY}")
    for name in sorted(REQUIRED):
        versions = [p for p in lock if p["name"] == name]
        if len(versions) != 1:
            raise ValueError(f"Expected one locked version of {name}")
        local = "source" not in versions[0]
        if not (migration and local) and versions[0].get("source") != REGISTRY:
            raise ValueError(f"Expected a crates.io release of {name}")
        package = versions[0]
        version = package["version"]
        if name in DIRECT:
            dep = workspace["dependencies"][name]
            if isinstance(dep, dict):
                if {"git", "registry"} & dep.keys() or ("path" in dep) != local:
                    raise ValueError(f"Unexpected source override for {name}")
                if local:
                    source = read(ROOT / dep["path"] / "Cargo.toml")["package"]
                    if (source["name"], source["version"]) != (name, version):
                        raise ValueError(f"Local dependency mismatch for {name}")
                dep = dep["version"]
            if dep != f"={version}":
                raise ValueError(f"Pin {name} to the locked release")
        if migration and local:
            print(name, version, "local migration only")
            continue
        if len(package.get("checksum", "")) != 64:
            raise ValueError(f"Missing checksum for {name}")
        if not (offline or migration):
            url = f"https://index.crates.io/{name[:2]}/{name[2:4]}/{name}"
            request = Request(url, headers={"User-Agent": "numerical-methods-for-physics"})
            with urlopen(request, timeout=30) as response:
                releases = [json.loads(line) for line in response]
            release = next((r for r in releases if r["vers"] == version), None)
            if release is None:
                problems.append(f"{name} {version} is missing from crates.io")
                continue
            if release["yanked"]:
                problems.append(f"{name} {version} was yanked")
                continue
            if release["cksum"] != package.get("checksum"):
                problems.append(f"{name} {version} has a checksum mismatch")
                continue
            if latest:
                stable = (r["vers"] for r in releases if not r["yanked"] and "-" not in r["vers"])
                newest = max(stable, key=lambda v: tuple(map(int, v.split("+")[0].split("."))))
                if version != newest:
                    problems.append(f"{name} {version} is behind stable release {newest}")
                    continue
        status = "lock checked" if offline or migration else "locked version unyanked and checksum verified"
        if latest:
            status += " (latest stable)"
        print(name, version, status)
    if problems:
        raise ValueError("\n".join(problems))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--migration", action="store_true", help="Allow local checkouts for development only")
    mode.add_argument("--offline", action="store_true", help="Only check manifests and lockfile")
    mode.add_argument("--latest", action="store_true", help="Also require the latest stable, unyanked releases")
    args = parser.parse_args()
    try:
        check(args.offline, args.latest, args.migration)
    except ValueError as error:
        raise SystemExit(str(error)) from None

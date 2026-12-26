#!/usr/bin/env python3
"""Compare two directories of complete exported campaigns, one per objective."""

import argparse
import json
from pathlib import Path

from compare import compare, packet_tolerance, require

ROOT = Path(__file__).resolve().parents[1]
ACCELERATED = {"coupled-chain": "cuda-site-stencil", "heat-equation": "cuda-site-stencil",
               "quantum-tunneling": "cuda-spectral"}


def verify_placement(model, study, row):
    """Require device work only for trajectories with a resident evolution."""
    run = row.get("conditions", row)
    usage = run["usage"]
    provider = ACCELERATED.get(model)
    if model == "heat-equation" and run["parameters"]["method"] != "forward":
        provider = None
    if provider is None:
        require(usage["gpu_steps"] == 0, f"Unexpected accelerator work for {model}/{study}")
    else:
        require(usage["provider"] == provider and usage["placement"] == "gpu"
                and usage["gpu_steps"] == run["parameters"]["steps"],
                f"Incomplete resident execution for {model}/{study}")


def campaigns(root, profile):
    """Index the reports by scientific identity, never timestamp order."""
    expected = {}
    for path in ROOT.glob("cases/*/*/campaigns/*/campaign.json"):
        model = path.parents[2].name.split("-", 1)[1]
        expected[model, path.parent.name] = {p.name for p in (path.parent / "studies").iterdir()
                                             if p.is_dir()}
    found = {}
    for path in sorted(root.glob("*/answers.json")):
        report = json.loads(path.read_text())
        objective = report["objective"]
        if objective["profile"] != profile or objective["study_only"] is not None:
            continue
        key = report["model"], objective["name"]
        require(key in expected and key not in found, f"Unexpected or duplicate campaign {key} in {root}")
        found[key] = path.parent
        products = [json.loads(p.read_text())["study"]
                    for p in path.parent.glob("*-summary.json")]
        require(set(products) == expected[key], f"Missing or unexpected studies in {path}")
        extra = 2 if key[0] == "brownian-motion" else 0
        require(len(products) == len(expected[key]) + extra, f"Unexpected product count in {path}")
        if key[0] == "brownian-motion":
            require(products.count("crossover") == 3, "Expected three independent crossover results")
    require(found.keys() == expected.keys(), f"Campaign mismatch in {root}: {found.keys() ^ expected.keys()}")
    return found


def verify(cpu_root, gpu_root, profile):
    cpu = campaigns(cpu_root, profile)
    gpu = campaigns(gpu_root, profile)
    tasks = 0
    records = []
    for key in sorted(cpu):
        model, objective = key
        products = []
        devices = set()
        for name, count, steps, error in compare(cpu[key], gpu[key]):
            tasks += count
            summary = json.loads((gpu[key] / f"{name}-summary.json").read_text())
            devices.update(summary["execution"]["devices"])
            providers = {r.get("conditions", r)["usage"]["provider"] for r in summary["series"]}
            for row in summary["series"]:
                verify_placement(model, name, row)
            products.append(dict(product=name, precision=summary["precision"], series=count,
                                 mixed_providers=sorted(providers),
                                 gpu_steps=steps,
                                 packet_tolerance=packet_tolerance(summary),
                                 max_absolute_difference=error))
        records.append(dict(model=model, objective=objective, cpu_run=cpu[key].name,
                            mixed_run=gpu[key].name, devices=sorted(devices), products=products))
    require(tasks == {"quick": 543, "full": 876}[profile], "Unexpected workload count")
    return dict(profile=profile, tasks=tasks, campaigns=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=("quick", "full"))
    parser.add_argument("cpu", type=Path, help="Directory containing the CPU report directories")
    parser.add_argument("gpu", type=Path, help="Directory containing the mixed report directories")
    args = parser.parse_args()
    print(json.dumps(verify(args.cpu, args.gpu, args.profile), indent=2, allow_nan=False))

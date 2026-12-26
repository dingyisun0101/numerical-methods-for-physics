#!/usr/bin/env python3
"""Compare matching CPU and mixed Workflow exports. Requires Python 3.10+."""

import argparse
import csv
import json
import math
import hashlib
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def difference(a, b, key):
    """Return maximum absolute error, rejecting missing or mismatched data."""
    if isinstance(a, dict) and isinstance(b, dict):
        require(a.keys() == b.keys(), f"Different fields at {key}")
        return max((difference(a[k], b[k], f"{key}.{k}") for k in a), default=0)
    if isinstance(a, list) and isinstance(b, list):
        return max((difference(x, y, f"{key}[{i}]")
                    for i, (x, y) in enumerate(zip(a, b, strict=True))), default=0)
    if isinstance(a, float) and isinstance(b, float):
        require(math.isfinite(a) and math.isfinite(b)
                and math.isclose(a, b, abs_tol=1e-10, rel_tol=1e-9),
                f"Mismatch at {key}, CPU {a}, mixed {b}")
        return abs(a - b)
    require(type(a) is type(b) and a == b, f"Mismatch at {key}, CPU {a}, mixed {b}")
    return 0


def checkpoint_content(restart):
    """Verify the opaque archive bytes and compare the model's validated state key."""
    wire = bytes(restart.pop("checkpoint"))
    digest = bytes(restart.pop("checkpoint_sha256"))
    require(wire and hashlib.sha256(wire).digest() == digest, "Corrupt oscillator checkpoint")
    key = bytes(restart.pop("comparison_key"))
    require(key, "Missing checkpoint comparison key")
    return key


def check_plans(usage, path):
    """Reconcile execution totals with confirmed work on every managed binding."""
    confirmed = device = 0
    providers = set()
    placements = set()
    for index, plan in enumerate(usage["plans"]):
        require(plan["plan"] == index and plan["placement"] in {"cpu", "gpu", "mixed"},
                f"Invalid plan in {path}")
        providers.add(plan["provider"])
        placements.add(plan["placement"])
        for run in plan["runs"]:
            steps = run["confirmed_steps"]
            require(run["valid"] and type(steps) is int and steps >= 0 and run["start"] >= 0,
                    f"Unconfirmed run in {path}")
            # A resumed run's start is already included in its predecessor.
            confirmed += steps
            if plan["placement"] != "cpu":
                device += steps
    provider = next(iter(providers), "native") if len(providers) <= 1 else "multiple"
    placement = next(iter(placements), "cpu") if len(placements) <= 1 else "mixed"
    require((confirmed, device, provider, placement) ==
            (usage["confirmed_steps"], usage["gpu_steps"], usage["provider"], usage["placement"]),
            f"Plan evidence differs from totals in {path}")


def check_summary(path, gpu):
    doc = json.loads(path.read_text())
    info = doc.pop("execution")
    mode = "Mixed" if gpu else "Cpu"
    require(info["mode"] == mode and info["cuda_build"] == gpu, f"Wrong build or mode in {path}")
    require(bool(info["devices"]) == gpu and not info["fallback"], f"Device mismatch in {path}")
    require(len(doc["series"]) == info["trajectories"] > 0, f"Missing trajectory in {path}")
    steps = accelerated = 0
    for row in doc["series"]:
        conditions = row.get("conditions", row)
        usage = conditions.pop("usage")
        require(usage["mode"] == mode and not usage["fallback"], f"Wrong policy in {path}")
        require(usage["device"] in info["devices"] if gpu else usage["device"] is None,
                f"Missing device record in {path}")
        if "restart" in conditions:
            restart = conditions["restart"]
            require(restart["verified_steps"] > 0, f"Missing restart check in {path}")
            restart["checkpoint"] = checkpoint_content(restart)
        count = usage["gpu_steps"]
        require(usage["placement"] in {"cpu","gpu","mixed"} and usage["provider"],
                f"Missing plan in {path}")
        require((count == 0 if usage["placement"] == "cpu" else
                 0 < count <= usage["confirmed_steps"]), f"Invalid placement evidence in {path}")
        check_plans(usage, path)
        steps += count
        accelerated += count > 0
    require(accelerated == info["trajectories_with_gpu_steps"], f"Wrong number of GPU series in {path}")
    require(steps == info["gpu_steps"] and (gpu or steps == 0),
            f"Inconsistent GPU step count in {path}")
    return doc, steps


def tables(cpu, gpu):
    worst = 0
    with cpu.open(newline="") as left, gpu.open(newline="") as right:
        rows = zip(csv.reader(left), csv.reader(right), strict=True)
        a, b = next(rows)
        require(a == b, f"Column mismatch in {cpu.name}")
        for index, (a, b) in enumerate(rows, 2):
            if a == b:
                continue
            for x, y in zip(a, b, strict=True):
                if x != y:
                    worst = max(worst, difference(float(x), float(y), f"{cpu.name} row {index}"))
    return worst


class ReportLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.files = set()

    def handle_starttag(self, tag, attrs):
        for k, path in attrs:
            if k in ("href", "src") and path and not path.startswith("#"):
                self.files.add(path)


def report(folder, names):
    """Check that the portable report still works without the Workflow store."""
    links = ReportLinks()
    links.feed((folder / "index.html").read_text())
    expected = {"answers.json"} | {f"{name}-{suffix}" for name in names
                                  for suffix in ("figure.svg", "samples.csv", "metrics.csv", "summary.json")}
    require(links.files == expected, f"Missing or unexpected report links in {folder}")
    answers = json.loads((folder / "answers.json").read_text())
    require(names == set(answers["studies"]), f"Wrong studies in {folder}")
    for name in names:
        summary = json.loads((folder / f"{name}-summary.json").read_text())
        facts = answers["studies"][name].pop("execution")
        require(facts == summary["execution"], f"Incorrect execution details in {name}")
        require(answers["objective"] == summary["objective"], f"Objective mismatch in {name}")
    return answers


def compare(cpu, gpu):
    def studies(folder):
        return {p.name.removesuffix("-summary.json") for p in folder.glob("*-summary.json")}

    names = studies(cpu)
    require(names and names == studies(gpu), "Select two exports with the same studies")
    answers = None
    if any((folder / "answers.json").exists() for folder in (cpu, gpu)):
        answers = report(cpu, names), report(gpu, names)
        difference(*answers, "answers")
    for name in sorted(names):
        left, _ = check_summary(cpu / f"{name}-summary.json", False)
        right, steps = check_summary(gpu / f"{name}-summary.json", True)
        for a, b in zip(left["series"], right["series"], strict=True):
            require(a.get("conditions", a)["parameters"] == b.get("conditions", b)["parameters"]
                    and a.get("seed") == b.get("seed"), f"Different inputs in {name}")
        worst = difference(left, right, name)
        if answers:
            a, b = (run["studies"][name]["estimates"] for run in answers)
            worst = max(worst, difference(a, b, f"{name} estimates"))
        for kind in ("samples", "metrics"):
            file = f"{name}-{kind}.csv"
            worst = max(worst, tables(cpu / file, gpu / file))
        for folder in (cpu, gpu):
            ET.parse(folder / f"{name}-figure.svg")
        yield name, len(left["series"]), steps, worst


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpu", type=Path)
    parser.add_argument("gpu", type=Path)
    parser.add_argument("--require-dispatch", action="store_true",
                        help="Require at least one confirmed CUDA step across these studies")
    args = parser.parse_args()
    total = 0
    for study, count, steps, worst in compare(args.cpu, args.gpu):
        unit = "trajectory" if count == 1 else "trajectories"
        print(f"{study}   {count} {unit}   {steps} GPU steps   max |difference| {worst:.4g}")
        total += steps
    if args.require_dispatch and not total:
        parser.error("The GPU initialized but no numerical steps were recorded")

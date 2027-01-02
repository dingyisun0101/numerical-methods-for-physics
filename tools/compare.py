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


def packet_tolerance(summary):
    """Count two transforms on each device and cap the empirical allowance at 0.2%."""
    if summary["precision"] == "f32" and summary["model"] == "quantum-tunneling":
        steps = max(row["parameters"]["steps"] for row in summary["series"])
        return min(0.002, 4 * steps * 2**-23)
    return 0.


def difference(a, b, key, tolerance=0.):
    """Return maximum absolute error, rejecting missing or mismatched data."""
    if isinstance(a, dict) and isinstance(b, dict):
        require(a.keys() == b.keys(), f"Different fields at {key}")
        return max((difference(a[k], b[k], f"{key}.{k}", tolerance) for k in a), default=0)
    if isinstance(a, list) and isinstance(b, list):
        return max((difference(x, y, f"{key}[{i}]", tolerance)
                    for i, (x, y) in enumerate(zip(a, b, strict=True))), default=0)
    if isinstance(a, float) and isinstance(b, float):
        require(math.isfinite(a) and math.isfinite(b)
                and math.isclose(a, b, abs_tol=max(1e-10, tolerance), rel_tol=max(1e-9, tolerance)),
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


def check_accelerated(model, row, path, *, require_mixed):
    """Reconstruct the expected GPU work from the actual scientific controls."""
    conditions = row.get("conditions", row)
    usage = conditions["usage"]
    data = conditions["parameters"]
    steps = data.get("steps")
    if model == "harmonic-oscillator":
        # Convergence compares a common end time inside longer recorded trajectories.
        recorded = row["recorded_iterations"]
        require(0 < row["metrics"]["transitions"] <= recorded, f"Invalid trajectory in {path}")
        steps = recorded + conditions.get("restart", {}).get("verified_steps", 0)
        expected = {"scalar_multiplication": steps}
    elif model == "coupled-chain":
        expected = {"stencil": steps, "componentwise_addition": steps,
                    "linear_combination": steps}
    elif model == "heat-equation":
        op = "stencil" if data["method"] == "forward" else "componentwise_multiplication"
        expected = {op: steps}
    elif model == "quantum-tunneling":
        expected = {"fourier_transform": 2 * steps, "componentwise_multiplication": 3 * steps}
    elif model == "quantum-wells":
        steps = steps // 4 + 1
        expected = {"componentwise_multiplication": steps}
    elif model == "brownian-motion":
        expected = {"scalar_multiplication": steps}
    elif model == "kepler":
        steps = (steps + 255) // 256
        expected = {"componentwise_multiplication": steps}
    elif model == "ising":
        observations = 65536 if data["exact"] else data["sweeps"]
        steps = (observations + 255) // 256
        expected = {"componentwise_multiplication": steps}
    elif model == "capacitor":
        steps = row["counts"]["iterations"] + 1
        expected = {"scalar_multiplication": steps, "componentwise_subtraction": steps}
    elif model == "lennard-jones":
        steps += data["warmup"]
        expected = {"scalar_multiplication": 2 * steps}
    else:
        raise ValueError(f"Unknown GPU model {model}")
    require(type(usage["host_operations"]) is int, f"Invalid host operation count in {path}")
    mixed = usage["placement"] == "mixed" and usage["host_operations"] > 0
    gpu_only = (not require_mixed and usage["placement"] == "gpu"
                and usage.get("preference") == {"require": "gpu"}
                and usage["required_gpu_steps"] and usage["host_operations"] == 0)
    policy = "mixed" if require_mixed else "accelerated"
    require((mixed or gpu_only)
            and usage["gpu_steps"] == steps > 0
            and usage["gpu_operations"] == expected and usage["gpu_stage"]
            and usage["device"] and not usage["fallback"],
            f"Incomplete {policy} execution of {model} in {path}")


def check_plans(usage, path):
    """Check Wishbone dispatch evidence or an archived plan-based report."""
    if usage["provider"] == "wishbone":
        operations = usage["gpu_operations"]
        require(all(type(n) is int and n > 0 for n in operations.values()),
                f"Invalid GPU operation counts in {path}")
        transforms = operations.get("fourier_transform", 0)
        steps = (usage["gpu_steps"] if "gpu_stage" in usage else
                 operations.get("stencil", 0) + transforms // 2)
        require(transforms % 2 == 0 and usage["gpu_dispatches"] == sum(operations.values())
                and steps == usage["gpu_steps"]
                and (not usage["required_gpu_steps"] or steps > 0)
                and (not operations or usage.get("device")),
                f"Wishbone dispatch evidence differs from totals in {path}")
        return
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
    width = doc.get("precision")
    require(width in ("f32", "f64"), f"Missing precision in {path}")
    mode = "Mixed" if gpu else "Cpu"
    # A CUDA-capable runner can also execute an explicit --cpu reference.
    require(info["mode"] == mode and type(info["cuda_build"]) is bool
            and (not gpu or info["cuda_build"]), f"Wrong build or mode in {path}")
    require(bool(info["devices"]) == gpu and not info["fallback"], f"Device mismatch in {path}")
    require(len(doc["series"]) == info["trajectories"] > 0, f"Missing trajectory in {path}")
    steps = accelerated = 0
    for row in doc["series"]:
        conditions = row.get("conditions", row)
        if gpu and "gpu_stage" in conditions["usage"]:
            check_accelerated(doc["model"], row, path, require_mixed=False)
        usage = conditions.pop("usage")
        require(usage.get("precision") == width, f"Wrong trajectory precision in {path}")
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
        if "gpu_stage" in usage:
            if not gpu:
                require(type(usage["host_operations"]) is int and usage["host_operations"] > 0,
                        f"Missing host operation evidence in {path}")
            require((gpu and count > 0) or
                    (not gpu and count == 0 and usage["placement"] == "cpu"
                     and usage["gpu_dispatches"] == 0), f"Invalid placement evidence in {path}")
        elif usage["placement"] == "cpu":
            require(count == 0, f"Invalid placement evidence in {path}")
        else:
            limit = (conditions["parameters"]["steps"] if usage["provider"] == "wishbone"
                     else usage["confirmed_steps"])
            require(0 < count <= limit, f"Invalid placement evidence in {path}")
        check_plans(usage, path)
        steps += count
        accelerated += count > 0
    require(accelerated == info["trajectories_with_gpu_steps"], f"Wrong number of GPU series in {path}")
    require(steps == info["gpu_steps"] and (gpu or steps == 0),
            f"Inconsistent GPU step count in {path}")
    return doc, steps


def tables(cpu, gpu, tolerance=0.):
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
                    worst = max(worst, difference(float(x), float(y), f"{cpu.name} row {index}", tolerance))
    return worst


class ReportLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.files = set()

    def handle_starttag(self, tag, attrs):
        for k, path in attrs:
            if k in ("href", "src") and path and not path.startswith("#"):
                self.files.add(path)


def check_design(answers, summary, name):
    """Preserve scientific meaning independently of numerical agreement."""
    if "design" not in summary:
        return  # Historical reports predate the design declaration.
    design = summary["design"]
    require(design and design == answers.get("design"), f"Different study design in {name}")
    require(design.get("analysis_precision") == "f64", f"Wrong analysis precision in {name}")
    require(design["quantities"] and answers.get("estimates"), f"Empty report in {name}")
    unresolved = []
    for index, series in enumerate(summary["series"]):
        counts, flags = series.get("counts", {}), series.get("flags", {})
        missing = series.get("unresolved", {})
        metrics = series["metrics"]
        require(all(type(n) is int and n >= 0 and n == metrics.get(k)
                    for k, n in counts.items()), f"Count mismatch in {name}")
        require(all(type(v) is bool and k not in metrics for k, v in flags.items()),
                f"Invalid flag in {name}")
        if missing:
            require(not missing.keys() & metrics.keys(), f"Unresolved value in {name}")
            unresolved.append(dict(series=index, reasons=missing))
    require(answers.get("unresolved") == unresolved, f"Lost unresolved measurements in {name}")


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
        check_design(answers["studies"][name], summary, name)
        facts = answers["studies"][name].pop("execution")
        require(answers["studies"][name].get("precision") == summary.get("precision"),
                f"Wrong report precision in {name}")
        require(facts == summary["execution"], f"Incorrect execution details in {name}")
        require(answers["model"] == summary["model"], f"Model mismatch in {name}")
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
        # Only the estimates below may use the solver's roundoff budget.
        headers = [{k: v for k, v in run.items() if k != "studies"} for run in answers]
        difference(*headers, "answers")
    for name in sorted(names):
        left, _ = check_summary(cpu / f"{name}-summary.json", False)
        right, steps = check_summary(gpu / f"{name}-summary.json", True)
        require(left["precision"] == right["precision"], f"Different precision in {name}")
        for a, b in zip(left["series"], right["series"], strict=True):
            require(a.get("conditions", a)["parameters"] == b.get("conditions", b)["parameters"]
                    and a.get("seed") == b.get("seed"), f"Different inputs in {name}")
        tolerance = packet_tolerance(left)
        worst = difference(left, right, name, tolerance)
        if answers:
            a, b = (run["studies"][name]["estimates"] for run in answers)
            worst = max(worst, difference(a, b, f"{name} estimates", tolerance))
        for kind in ("samples", "metrics"):
            file = f"{name}-{kind}.csv"
            worst = max(worst, tables(cpu / file, gpu / file, tolerance))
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

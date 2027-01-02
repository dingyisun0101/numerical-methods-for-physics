#!/usr/bin/env python3
"""Compare quick f64 CPU exports from ccf7aab and the Wishbone port."""
import argparse
import json
from pathlib import Path
import struct

from compare import check_summary, difference, report, require
from verify_campaigns import campaigns


def normalize(model, old, new):
    """Retain physical settings and state across the two wire formats."""
    if model == "harmonic-oscillator":
        require(new.pop("recorded_iterations") >= new["metrics"]["transitions"],
                "Comparison window exceeds recorded trajectory")
        old, new = old["conditions"], new["conditions"]
        if "restart" in old:
            # The legacy f64 state key ends with iteration, position and velocity.
            prior = old["restart"].pop("checkpoint")
            current = json.loads(new["restart"].pop("checkpoint"))
            require(current["revision"] == 3 and current["precision"] == "Double"
                    and current["parameters"] == new["parameters"]
                    and prior[-24:] == struct.pack("<Qdd", current["iteration"], *current["coordinates"]),
                    "Oscillator restart state changed")
    elif model == "heat-equation":
        excitation = new["parameters"]["mode"]
        require(list(excitation) in (["profile"], ["mode"]), "Invalid heat excitation")
        new["parameters"]["mode"] = next(iter(excitation.values()))
    require(old["parameters"] == new["parameters"] and old.get("seed") == new.get("seed"),
            f"Different inputs for {model}")


def verify(before, after):
    left, right = campaigns(before, "quick"), campaigns(after, "quick")
    records = []
    tasks = 0
    for key in sorted(left):
        model, objective = key
        paths = (left[key], right[key])
        products = {p.name.removesuffix("-summary.json") for p in paths[0].glob("*-summary.json")}
        reports = [report(path, products) for path in paths]
        for name in sorted(products):
            a, b = [check_summary(p / f"{name}-summary.json", False)[0] for p in paths]
            require(a["precision"] == b["precision"] == "f64", "Expected double precision")
            identical = total = 0
            solver = []
            for old, new in zip(a["series"], b["series"], strict=True):
                normalize(model, old, new)
                tasks += 1
                total += len(old["metrics"])
                identical += sum(v == new["metrics"][k] for k, v in old["metrics"].items())
                if model == "capacitor":
                    # Retain both convergence records. The two CG solvers normalize
                    # their search directions differently and can stop a step apart.
                    runs = []
                    for row in (old, new):
                        metrics = row["metrics"]
                        iterations = row["counts"].pop("iterations")
                        residual = metrics.pop("residual")
                        require(iterations == metrics.pop("iterations") and row["flags"]["target_met"]
                                and 0 <= residual <= metrics["threshold"], "CG missed target")
                        runs.append(dict(iterations=iterations, residual=residual,
                                         threshold=metrics["threshold"]))
                    solver.append(dict(before=runs[0], after=runs[1]))
            errors = [difference(a, b, name)]
            estimates = [r["studies"][name]["estimates"] for r in reports]
            errors.append(difference(*estimates, f"{name} estimates"))
            records.append(dict(model=model, objective=objective, product=name,
                                trajectories=len(a["series"]), metrics=total,
                                exact_metrics=identical, max_absolute_difference=max(errors)))
            if solver:
                records[-1]["cg"] = solver
    require(tasks == 543 and len(records) == 46, "Incomplete quick comparison")
    return dict(baseline="ccf7aab", profile="quick", precision="f64",
                tasks=tasks, products=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.before, args.after), indent=2, allow_nan=False))

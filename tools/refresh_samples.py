#!/usr/bin/env python3
"""Regenerate the selected CPU sample tables, plots, fits and guide figures."""

import argparse
import csv
import json
import re
import shutil
from pathlib import Path

from compare import require
from verify_campaigns import ROOT, campaigns


def rows(series):
    for index, item in enumerate(series):
        if "conditions" in item:
            conditions = item["conditions"]
            inputs = dict(conditions["parameters"])
            inputs.update(inputs.pop("equation")["anchored"])
            if "restart" in conditions:
                inputs["verified_steps"] = conditions["restart"]["verified_steps"]
        else:
            inputs = {"seed": item["seed"], **item["parameters"]}
        yield {"series": index, **inputs, **item["metrics"], **item.get("counts", {}), **item.get("flags", {})}


def refresh(full, quick):
    reports = campaigns(full, "full")
    compact = campaigns(quick, "quick")
    for path in sorted(ROOT.glob("results/*/*/estimates.json")):
        model = path.parent.name.split("-", 1)[1]
        selection = json.loads(path.read_text())
        for name, sample in selection.items():
            key = model, sample["objective"]
            folder = reports[key]
            answers = json.loads((folder / "answers.json").read_text())
            summary = json.loads((folder / f"{name}-summary.json").read_text())
            require(summary["execution"]["mode"] == "Cpu" and sample["study"] == summary["study"],
                    f"Expected CPU sample for {key}/{name}")
            require(summary["precision"] == "f64", f"Expected a double-precision reference in {folder}")
            sample.update(cpu_run=folder.name, profile="full", precision=summary["precision"],
                          series=len(summary["series"]), design=summary.get("design"),
                          unresolved=answers["studies"][name].get("unresolved", []),
                          estimates=answers["studies"][name]["estimates"], fits=summary["fits"])
            table = path.with_name(f"{name}.csv")
            # Keep the published column order, including optional observables.
            with table.open(newline="") as source:
                fields = next(csv.reader(source))
            data = list(rows(summary["series"]))
            present = set().union(*(row.keys() for row in data))
            # Keep established columns, appending the new numerical checks.
            allowed = {"mode_limit", "field_limit", "multiplier_limit", "norm_limit", "angular_limit",
                       "target_met", "scaled_residual", "charge_limit", "momentum_limit"}
            if summary.get("design"):
                allowed.update({"replica", "axis", "verlet"})
                if not any("reference_error" in row for row in data) and model == "capacitor":
                    fields = [f for f in fields if f != "reference_error"]
            fields += sorted((present - set(fields)) & allowed)
            require(set(fields) == present,
                    f"Changed columns in {table}")
            with table.open("w", newline="") as target:
                writer = csv.DictWriter(target, fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(data)
            shutil.copyfile(folder / f"{name}-figure.svg", path.with_name(f"{name}.svg"))
            samples = path.with_name(f"{name}-samples.csv")
            if samples.exists():
                shutil.copyfile(folder / samples.name, samples)
        path.write_text(json.dumps(selection, indent=2, ensure_ascii=False, allow_nan=False) + "\n")

        stem = path.parent.name
        guide = (ROOT / "docs" / "cases" / f"{stem}.md").read_text()
        study, = re.findall(r"Compact CPU result from the `([^`]+)` study", guide)
        # The crossover has three replicas. Use the lowest filename consistently.
        candidates = []
        for (case, _), folder in compact.items():
            if case == model:
                for p in folder.glob(f"{study}*-summary.json"):
                    summary = json.loads(p.read_text())
                    if summary["study"] == study:
                        require(summary["execution"]["mode"] == "Cpu" and summary["precision"] == "f64",
                                f"Expected a double-precision CPU sample in {p}")
                        product = p.name.removesuffix("-summary.json")
                        candidates.append(folder / f"{product}-figure.svg")
        require(candidates, f"Missing compact CPU sample for {model}/{study}")
        shutil.copyfile(min(candidates), ROOT / "docs" / "figures" / f"{stem}.svg")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full", type=Path, help="Full CPU results directory")
    parser.add_argument("quick", type=Path, help="Quick CPU results directory")
    args = parser.parse_args()
    refresh(args.full, args.quick)

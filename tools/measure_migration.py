#!/usr/bin/env python3
"""Compare optimized CPU reference tests and mixed CPU/CUDA Workflow studies."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess
import sys
import tempfile
import time

from compare import check_accelerated, check_plans, difference, require, tables

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ("baseline", "current")
SUITES = {"reference": 18, "oscillator": 7}
STUDIES = {
    "coupled-chain": "pulse",
    "harmonic-oscillator": "phase",
    "heat-equation": "alternating",
    "quantum-tunneling": "free-spectrum",
    "quantum-wells": "transfer",
    "brownian-motion": "crossover",
    "kepler": "ellipse",
    "ising": "enumeration",
    "capacitor": "uniform",
    "lennard-jones": "conservation",
}
LEGACY_GPU = {"coupled-chain", "heat-equation", "quantum-tunneling"}


def prepare(source, work, label):
    """Save both runners before Cargo can reuse their output names."""
    suites = ["-p", "physics-models", "--test", "reference",
              "-p", "harmonic-oscillator", "--test", "oscillator"]
    for args in [["test", "--no-run", *suites], ["build", "-p", "physics-runner", "--features", "cuda"]]:
        cmd = ["cargo", *args, "--release", "--locked", "--offline",
               "--message-format=json-render-diagnostics"]
        for line in subprocess.check_output(cmd, cwd=source, text=True).splitlines():
            artifact = json.loads(line)
            if artifact.get("executable"):
                name = artifact["target"]["name"]
                if name in SUITES or name == "physics-runner":
                    kind = "cuda" if name == "physics-runner" else name
                    shutil.copy2(artifact["executable"], work / f"{label}-{kind}")


def elapsed(cmd, **options):
    start = time.perf_counter_ns()
    output = subprocess.check_output(cmd, text=True, **options)
    return (time.perf_counter_ns() - start) / 1e6, output


def experiment(run, rounds=8):
    for version in SOURCES:
        run(version)
    ms = {version: [] for version in SOURCES}
    for index in range(rounds):
        for version in SOURCES[::1 if index % 2 == 0 else -1]:
            ms[version].append(round(run(version), 6))
    ratio = median(ms["current"]) / median(ms["baseline"])
    return {"milliseconds": ms, "median_ratio": round(ratio, 4)}


def test_suite(work, name, count):
    def binary(version):
        return work / f"{version}-{name}"

    cases = []
    for version in SOURCES:
        listing = subprocess.check_output([binary(version), "--list"], text=True)
        cases.append(sorted(line[:-6] for line in listing.splitlines() if line.endswith(": test")))
    require(cases[0] == cases[1] and len(cases[0]) == count, f"Unexpected {name} tests")

    def run(version, case=None):
        args = ["--exact", case] if case else []
        ms, output = elapsed([binary(version), "--test-threads=1", "--quiet", *args])
        require(f"test result: ok. {1 if case else count} passed;" in output, output)
        return ms

    results = {name: experiment(run)}
    if name == "reference":
        for case in cases[0]:
            results[case] = experiment(lambda version: run(version, case))
    return results


def libraries(model):
    root = ROOT / "target/cuda-runtime/nvidia"
    names = [("PHYSICS_NVRTC", "cuda_nvrtc/lib/libnvrtc.so.12"),
             ("PHYSICS_NVRTC_BUILTINS", "cuda_nvrtc/lib/libnvrtc-builtins.so.12.9")]
    if model == "quantum-tunneling":
        names.extend([("PHYSICS_CUFFT", "cufft/lib/libcufft.so.11"),
                      ("PHYSICS_NVJITLINK", "nvjitlink/lib/libnvJitLink.so.12")])
    return os.pathsep.join(str(os.environ.get(key, root / path)) for key, path in names)


def mixed_study(work, sources, model, study):
    args = ["run", model, "--study", study, "--precision", "f64"]
    if model != "coupled-chain":
        args.append("--quick")
    baseline = "--require-gpu" if model in LEGACY_GPU else "--require-device"
    evidence = {}
    controls = {}
    errors = []
    with tempfile.TemporaryDirectory() as scratch:
        reference = Path(scratch) / "reference"

        def run(version):
            old = version == "baseline"
            # The detached engine can finish workspace cleanup just after export.
            # The outer directory also cleans any remaining files after the series.
            with tempfile.TemporaryDirectory(dir=scratch, ignore_cleanup_errors=True) as output:
                cmd = [work / f"{version}-cuda", *args, baseline if old else "--require-mixed"]
                env = dict(os.environ, PHYSICS_OUTPUT=output)
                env["LD_PRELOAD" if old else "WORKFLOW_RUNTIME_LIBRARIES"] = libraries(model)
                ms, _ = elapsed(cmd, cwd=sources[version], env=env)
                folder, = (Path(output) / "results").iterdir()
                steps = 0
                dispatches = 0
                host = 0
                for path in sorted(folder.glob("*-summary.json")):
                    doc = json.loads(path.read_text())
                    require(doc["execution"]["mode"] == "Mixed", "Expected mixed mode")
                    for index, row in enumerate(doc["series"]):
                        conditions = row.get("conditions", row)
                        usage = conditions["usage"]
                        require(usage["device"] and not usage["fallback"], "Missing GPU grant")
                        require(usage["device"].split()[0] == "cuda:0", "Different GPU ordinal")
                        check_plans(usage, path)
                        if not old:
                            check_accelerated(model, row, path, require_mixed=True)
                            require(usage["required_gpu_steps"], "GPU execution was optional")
                            dispatches += usage["gpu_dispatches"]
                            host += usage["host_operations"]
                        steps += usage["gpu_steps"]
                        params = conditions["parameters"]
                        if model == "heat-equation" and not old:
                            params["mode"] = params["mode"]["mode"]
                        key = (path.name, index)
                        value = (params, row.get("seed"))
                        require(controls.setdefault(key, value) == value, "Different inputs or seed")
                if not old or model in LEGACY_GPU:
                    require(steps > 0, "Missing numerical GPU work")
                if model == "coupled-chain":
                    require(steps == 3072 and row["counts"]["pulse_origins"] == 128,
                            "Expected full 128-site chain")
                    require(row["metrics"]["translation_error"] == 0, "Pulse translation failed")
                    if not reference.exists():
                        shutil.copytree(folder, reference)
                    for name in ["pulse-metrics.csv", "pulse-samples.csv"]:
                        errors.append(tables(reference / name, folder / name))
                    expected = json.loads((reference / "pulse-summary.json").read_text())
                    for summary in [expected, doc]:
                        del summary["series"][0]["usage"]
                        # Legacy labels include the model name after the device ordinal.
                        summary["execution"]["devices"] = [d.split()[0] for d in summary["execution"]["devices"]]
                    errors.append(difference(expected, doc, "pulse"))
                evidence[version] = {"gpu_steps": steps}
                if not old:
                    evidence[version].update(gpu_dispatches=dispatches, host_operations=host)
                return ms

        result = experiment(run, rounds=4)
    if errors:
        result["maximum_absolute_difference"] = max(errors)
    return {**result, **evidence, "command": args, "baseline_policy": baseline}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Scratch directory with ccf7aab in baseline/")
    parser.add_argument("--built", action="store_true", help="Reuse the six prepared binaries")
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    work = args.work.resolve()
    sources = {"baseline": work / "baseline", "current": ROOT}
    os.environ.update(CARGO_INCREMENTAL="0", CARGO_PROFILE_RELEASE_DEBUG="0",
                      CARGO_BUILD_JOBS="2", RAYON_NUM_THREADS="4", CARGO_TARGET_DIR=str(work / "target"))
    result = {"rustc": subprocess.check_output(["rustc", "-V"], text=True).strip(),
              "cpus": sorted(os.sched_getaffinity(0)), "sha256": {}, "mixed": {}, "cpu": {}}
    for label, source in sources.items():
        if not args.built:
            prepare(source, work, label)
        for target in [*SUITES, "cuda"]:
            path = work / f"{label}-{target}"
            result["sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    if args.prepare_only:
        return
    for name, count in SUITES.items():
        print(f"Measuring {name}", file=sys.stderr)
        result["cpu"].update(test_suite(work, name, count))
        (work / "measurements.json").write_text(json.dumps(result, indent=2))
    for model, study in STUDIES.items():
        print(f"Measuring {model}/{study}", file=sys.stderr)
        result["mixed"][model] = mixed_study(work, sources, model, study)
        (work / "measurements.json").write_text(json.dumps(result, indent=2))
        print(f"{model} ratio {result['mixed'][model]['median_ratio']}", file=sys.stderr)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

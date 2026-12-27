"""Regression checks for the evidence that distinguishes CPU and CUDA results."""

import json
import tempfile
import unittest
import hashlib
from pathlib import Path

from verify_campaigns import verify_placement
from compare import check_design, check_plans, check_summary, checkpoint_content, difference, packet_tolerance


def checkpoint(wire, key=b"state"):
    return dict(checkpoint=list(wire), checkpoint_sha256=list(hashlib.sha256(wire).digest()),
                comparison_key=list(key))


class ComparisonTests(unittest.TestCase):
    def test_experiment_and_measurement_domains_survive_export(self):
        design = dict(analysis_precision="f64", quantities={"T": {"unit": "probability"}})
        row = dict(counts={"n": 7}, metrics={"n": 7.}, flags={"target_met": False},
                   unresolved={"T": "no plateau"})
        summary = dict(design=design, series=[row])
        answer = dict(design=design, estimates={"T": None},
                      unresolved=[dict(series=0, reasons=row["unresolved"])])
        check_design(answer, summary, "plateau")
        for change in (dict(design=None), dict(estimates={}), dict(unresolved=[])):
            with self.assertRaises(ValueError):
                check_design({**answer, **change}, summary, "plateau")
        for key, value in (("counts", {"n": 7.}), ("flags", {"target_met": 0}),
                           ("metrics", {"n": 7., "T": 0.})):
            with self.assertRaises(ValueError):
                check_design(answer, dict(summary, series=[{**row, key: value}]), "plateau")

    def test_heat_dispatch_depends_on_the_trajectory_method(self):
        def check(method, provider, placement, steps):
            verify_placement("heat-equation", "cooling", {
                "parameters": dict(method=method, steps=64),
                "usage": dict(provider=provider, placement=placement, gpu_steps=steps),
            })

        check("forward", "cuda-site-stencil", "gpu", 64)
        for method in ("midpoint", "exact"):
            check(method, "native", "cpu", 0)
            with self.assertRaisesRegex(ValueError, "Unexpected accelerator"):
                check(method, "cuda-site-stencil", "gpu", 64)
        for provider, steps in (("native", 0), ("cuda-spectral", 64), ("cuda-site-stencil", 63)):
            with self.assertRaisesRegex(ValueError, "Incomplete resident"):
                check("forward", provider, "gpu", steps)

    def test_only_single_precision_fft_uses_accumulated_roundoff(self):
        summary = dict(precision="f32", model="quantum-tunneling",
                       series=[dict(parameters=dict(steps=800))])
        tol = packet_tolerance(summary)
        self.assertEqual(tol, 4 * 800 * 2**-23)
        summary["series"][0]["parameters"]["steps"] = 100_000
        self.assertEqual(packet_tolerance(summary), 0.002)
        self.assertEqual(difference(0., tol, "norm", tol), tol)
        with self.assertRaises(ValueError):
            difference(0., tol * 2, "norm", tol)
        summary["precision"] = "f64"
        self.assertEqual(packet_tolerance(summary), 0.)
        summary.update(precision="f32", model="coupled-chain")
        self.assertEqual(packet_tolerance(summary), 0.)

    def test_compare_validated_state_across_opaque_formats(self):
        cpu = checkpoint_content(checkpoint(b"host"))
        mixed = checkpoint_content(checkpoint(b"rayon"))
        self.assertEqual(cpu, mixed)
        changed = checkpoint_content(checkpoint(b"rayon", b"changed state"))
        with self.assertRaisesRegex(ValueError, "Mismatch"):
            difference(cpu, changed, "saved state")

    def test_invalid_checkpoint_is_rejected_before_comparison(self):
        damaged = checkpoint(b"host")
        damaged["checkpoint"][0] ^= 1
        with self.assertRaisesRegex(ValueError, "Corrupt"):
            checkpoint_content(damaged)
        with self.assertRaisesRegex(ValueError, "Missing checkpoint"):
            checkpoint_content(checkpoint(b"host", b""))

    def test_resumed_runs_count_only_confirmed_work(self):
        replay = dict(start=200, confirmed_steps=200, valid=True)
        primary = dict(start=0, confirmed_steps=400, valid=True)
        plan = dict(plan=0, provider="host", placement="cpu", runs=[primary, replay])
        usage = dict(provider="host", placement="cpu", confirmed_steps=600, gpu_steps=0,
                     plans=[plan])
        check_plans(usage, "phase")
        usage["confirmed_steps"] += replay["start"]
        with self.assertRaisesRegex(ValueError, "Plan evidence"):
            check_plans(usage, "phase")
        replay["valid"] = False
        with self.assertRaisesRegex(ValueError, "Unconfirmed"):
            check_plans(usage, "phase")

    def test_device_initialization_does_not_count_as_a_step(self):
        execution = dict(mode="Mixed", cuda_build=True, devices=["cuda:0"], fallback=[],
                         gpu_steps=0, trajectories=1, trajectories_with_gpu_steps=0)
        usage = dict(precision="f32", mode="Mixed", device="cuda:0", fallback=None, provider="native",
                     placement="cpu", confirmed_steps=0, gpu_steps=0, plans=[])
        summary = dict(precision="f32", execution=execution, series=[dict(usage=usage)])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test-summary.json"
            path.write_text(json.dumps(summary))
            self.assertEqual(check_summary(path, True)[1], 0)
            usage.update(precision="f64")
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "trajectory precision"):
                check_summary(path, True)
            usage.update(precision="f32", placement="gpu", gpu_steps=2, confirmed_steps=1)
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "Invalid placement"):
                check_summary(path, True)
            usage.update(confirmed_steps=2, provider="cuda")
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "Plan evidence"):
                check_summary(path, True)
            usage["plans"] = [dict(plan=0, provider="cuda", placement="gpu",
                                   runs=[dict(start=0, confirmed_steps=2, valid=True)])]
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "Wrong number"):
                check_summary(path, True)


if __name__ == "__main__":
    unittest.main()

"""Regression checks for the evidence that distinguishes CPU and CUDA results."""

import json
import tempfile
import struct
import unittest
import hashlib
from pathlib import Path

from verify_campaigns import verify_placement
from compare_migration import normalize
from compare import check_design, check_plans, check_summary, checkpoint_content, difference, packet_tolerance


def checkpoint(wire, key=b"state"):
    return dict(checkpoint=list(wire), checkpoint_sha256=list(hashlib.sha256(wire).digest()),
                comparison_key=list(key))


class ComparisonTests(unittest.TestCase):
    def test_migration_retains_oscillator_coordinates(self):
        def before():
            state = struct.pack("<Qdd", 200, 0.5, -0.25)
            return dict(conditions=dict(parameters={}, restart=dict(checkpoint=state)))

        def after(velocity):
            state = dict(revision=3, iteration=200, precision="Double",
                         parameters={}, coordinates=[0.5, velocity])
            return dict(conditions=dict(parameters={}, restart=dict(checkpoint=json.dumps(state))),
                        metrics=dict(transitions=400), recorded_iterations=400)

        with self.assertRaisesRegex(ValueError, "restart state"):
            normalize("harmonic-oscillator", before(), after(0.25))
        normalize("harmonic-oscillator", before(), after(-0.25))

    def test_migration_preserves_heat_profile_and_seed(self):
        before = dict(parameters=dict(mode="pulse"), seed=7)
        after = dict(parameters=dict(mode=dict(profile="pulse")), seed=7)
        normalize("heat-equation", before, after)
        self.assertEqual(before, after)
        with self.assertRaisesRegex(ValueError, "Different inputs"):
            normalize("heat-equation", before, dict(parameters=dict(mode=dict(profile="pulse")), seed=8))

    def test_wishbone_counts_full_split_steps(self):
        usage = dict(provider="wishbone", placement="gpu", device="cuda:0", gpu_steps=3,
                     gpu_dispatches=15, required_gpu_steps=True,
                     gpu_operations={"fourier_transform": 6, "componentwise_multiplication": 9})
        row = dict(usage=usage, parameters={"steps": 3})
        check_plans(usage, "free")
        verify_placement("quantum-tunneling", "free", row)
        usage["gpu_operations"]["componentwise_multiplication"] = 8
        with self.assertRaises(ValueError):
            verify_placement("quantum-tunneling", "free", row)
        with self.assertRaises(ValueError):
            check_plans(usage, "free")

    def test_only_explicit_gpu_policy_can_omit_host_work(self):
        usage = dict(precision="f64", mode="Mixed", device="cuda:0", fallback=None,
                     provider="wishbone", placement="gpu", preference={"require": "gpu"},
                     required_gpu_steps=True, gpu_steps=3, gpu_stage="forward heat update",
                     host_operations=0, gpu_dispatches=3, gpu_operations={"stencil": 3})
        row = dict(parameters=dict(method="forward", steps=3), usage=usage)
        execution = dict(cuda_build=True, mode="Mixed", devices=["cuda:0"], fallback=None,
                         trajectories=1, trajectories_with_gpu_steps=1, gpu_steps=3)
        doc = dict(model="heat-equation", precision="f64", execution=execution, series=[row])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "summary.json"
            path.write_text(json.dumps(doc))
            self.assertEqual(check_summary(path, True)[1], 3)
            with self.assertRaises(ValueError):
                verify_placement("heat-equation", "grid", row)
            for change in (dict(preference={"require": "mixed"}), dict(host_operations=1),
                           dict(required_gpu_steps=False), dict(gpu_operations={"other": 3})):
                row["usage"] = {**usage, **change}
                path.write_text(json.dumps(doc))
                with self.assertRaises(ValueError):
                    check_summary(path, True)

    def test_cpu_reference_may_use_same_binary_as_mixed(self):
        execution = dict(mode="Cpu", cuda_build=True, devices=[], fallback=[],
                         gpu_steps=0, trajectories=1, trajectories_with_gpu_steps=0)
        usage = dict(precision="f64", mode="Cpu", device=None, fallback=None, provider="wishbone",
                     placement="cpu", gpu_steps=0, gpu_stage="spring force", host_operations=7,
                     gpu_dispatches=0, gpu_operations={}, required_gpu_steps=False)
        summary = dict(precision="f64", execution=execution, series=[dict(usage=usage)])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test-summary.json"
            path.write_text(json.dumps(summary))
            self.assertEqual(check_summary(path, False)[1], 0)
            usage.update(host_operations=0)
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "host operation"):
                check_summary(path, False)
            usage.update(host_operations=7, gpu_dispatches=1, gpu_operations={"scalar_multiplication": 1})
            path.write_text(json.dumps(summary))
            with self.assertRaises(ValueError):
                check_summary(path, False)

    def test_convergence_checks_the_complete_recorded_trajectory(self):
        usage = dict(provider="wishbone", placement="mixed", device="cuda:0", gpu_steps=1600,
                     host_operations=9600, required_gpu_steps=True, fallback=None,
                     gpu_dispatches=1600, gpu_stage="spring force",
                     gpu_operations={"scalar_multiplication": 1600})
        row = dict(conditions=dict(usage=usage, parameters={}), recorded_iterations=1600,
                   metrics={"transitions": 400})
        verify_placement("harmonic-oscillator", "convergence", row)
        usage.update(gpu_steps=400, gpu_dispatches=400, gpu_operations={"scalar_multiplication": 400})
        with self.assertRaises(ValueError):
            verify_placement("harmonic-oscillator", "convergence", row)

    def test_mixed_work_requires_host_and_all_batches(self):
        usage = dict(provider="wishbone", placement="mixed", device="cuda:0", gpu_steps=2,
                     host_operations=3, required_gpu_steps=True, fallback=None,
                     gpu_dispatches=2, gpu_stage="moment batch",
                     gpu_operations={"componentwise_multiplication": 2})
        row = dict(usage=usage, parameters={"exact": False, "sweeps": 257})
        verify_placement("ising", "scaling", row)
        for change in [dict(host_operations=0), dict(gpu_steps=1), dict(required_gpu_steps=False),
                       dict(gpu_operations={"componentwise_multiplication": 1}), dict(device=None)]:
            with self.assertRaises(ValueError):
                verify_placement("ising", "scaling", {**row, "usage": {**usage, **change}})

    def test_chain_requires_an_ordered_drift_on_every_step(self):
        def verify(operations):
            usage = dict(provider="wishbone", placement="mixed", device="cuda:0",
                         gpu_steps=3, host_operations=2, required_gpu_steps=True,
                         gpu_dispatches=sum(operations.values()), gpu_stage="chain update",
                         gpu_operations=operations, fallback=None)
            check_plans(usage, "pulse")
            verify_placement("coupled-chain", "pulse", dict(usage=usage, parameters={"steps": 3}))

        expected = dict(stencil=3, componentwise_addition=3, linear_combination=3)
        verify(expected)
        for operation in expected:
            with self.assertRaisesRegex(ValueError, "Incomplete mixed execution"):
                verify({**expected, operation: 2})
        with self.assertRaisesRegex(ValueError, "Incomplete mixed execution"):
            verify(dict(stencil=3, scalar_multiplication=3, componentwise_addition=6))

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

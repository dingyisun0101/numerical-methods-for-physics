"""Regression checks for the evidence that distinguishes CPU and CUDA results."""

import json
import tempfile
import unittest
import hashlib
from pathlib import Path

from compare import check_plans, check_summary, checkpoint_content, difference


def checkpoint(wire, key=b"state"):
    return dict(checkpoint=list(wire), checkpoint_sha256=list(hashlib.sha256(wire).digest()),
                comparison_key=list(key))


class ComparisonTests(unittest.TestCase):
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
        usage = dict(mode="Mixed", device="cuda:0", fallback=None, provider="native",
                     placement="cpu", confirmed_steps=0, gpu_steps=0, plans=[])
        summary = dict(execution=execution, series=[dict(usage=usage)])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test-summary.json"
            path.write_text(json.dumps(summary))
            self.assertEqual(check_summary(path, True)[1], 0)
            usage.update(placement="gpu", gpu_steps=2, confirmed_steps=1)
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

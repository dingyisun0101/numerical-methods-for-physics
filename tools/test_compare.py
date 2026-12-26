"""Regression checks for the evidence that distinguishes CPU and CUDA results."""

import json
import tempfile
import unittest
import zlib
from pathlib import Path

from compare import check_summary, checkpoint_content, difference


def checkpoint(provider, state=b"x" * 64):
    def string(value):
        return len(value).to_bytes(8, "little") + value

    data = (b"staged-compute/checkpoint/v1\0" + string(b"oscillator") +
            (1).to_bytes(8, "little") + string(provider.encode()) + state)
    return data + zlib.crc32(data).to_bytes(4, "little")


class ComparisonTests(unittest.TestCase):
    def test_only_provider_and_original_checksum_may_differ(self):
        cpu = checkpoint_content(checkpoint("host"), "host")
        mixed = checkpoint_content(checkpoint("rayon"), "rayon")
        self.assertEqual(cpu, mixed)
        changed = checkpoint_content(checkpoint("rayon", b"y" * 64), "rayon")
        with self.assertRaisesRegex(ValueError, "Mismatch"):
            difference(cpu, changed, "saved state")

    def test_invalid_checkpoint_is_rejected_before_comparison(self):
        original = checkpoint("host")
        damaged = bytearray(original)
        damaged[-5] ^= 1
        with self.assertRaisesRegex(ValueError, "Corrupt"):
            checkpoint_content(damaged, "host")
        with self.assertRaisesRegex(ValueError, "provider mismatch"):
            checkpoint_content(original, "rayon")

    def test_device_initialization_does_not_count_as_a_step(self):
        execution = dict(mode="Mixed", cuda_build=True, devices=["cuda:0"], fallback=[],
                         gpu_steps=0, trajectories=1, trajectories_with_gpu_steps=0)
        usage = dict(mode="Mixed", device="cuda:0", fallback=None, provider="native",
                     placement="cpu", confirmed_steps=0, gpu_steps=0)
        summary = dict(execution=execution, series=[dict(usage=usage)])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test-summary.json"
            path.write_text(json.dumps(summary))
            self.assertEqual(check_summary(path, True)[1], 0)
            usage.update(placement="gpu", gpu_steps=2, confirmed_steps=1)
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "Invalid placement"):
                check_summary(path, True)
            usage.update(confirmed_steps=2)
            path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "Wrong number"):
                check_summary(path, True)


if __name__ == "__main__":
    unittest.main()

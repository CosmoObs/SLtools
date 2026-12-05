from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("make") and shutil.which("cc"), "requires make and cc")
class NativeDistribution(unittest.TestCase):
    def test_packaged_concentration_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "release"
            base.mkdir()
            marker = base / "keep"
            marker.touch()
            subprocess.run([ROOT / "build.sh", "sltools", "--no-doc", "-o", base], check=True)
            self.assertTrue(marker.exists())
            unpacked = Path(tmp) / "unpacked"
            unpacked.mkdir()
            shutil.unpack_archive(str(base) + ".tgz", unpacked, filter="data")
            package = unpacked / "release"
            self.assertIn("version=" + (ROOT / "etc/version.txt").read_text().strip(),
                          (package / "install.sh").read_text())
            module = package / "lens/get_nfw_concentration"
            subprocess.run(["make"], cwd=module, check=True)
            # Compute A * log10(M) + B from rows of the shipped Gao table.
            for z, a, b in [(0, -0.138, 2.646), (0.25, -0.1315, 2.509), (3, -0.035, 0.577)]:
                result = subprocess.run(
                    ["./get_nfw_concentration", "-p", "-m", "1e13", "-z", str(z)],
                    cwd=module, capture_output=True, text=True, check=True,
                )
                mean, sigma = map(float, result.stdout.split())
                self.assertAlmostEqual(mean, a * 13 + b, delta=0.0051)
                self.assertAlmostEqual(sigma, 0.1)

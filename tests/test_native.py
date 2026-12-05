from pathlib import Path
import shutil
import subprocess
import sys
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


@unittest.skipUnless(
    sys.platform.startswith("linux") and shutil.which("make") and shutil.which("swig")
    and shutil.which("gcc") and shutil.which("g++"),
    "requires Linux, make, swig, gcc and g++",
)
class NativeExtensions(unittest.TestCase):
    def test_extensions_match_executables(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "sltools"
            shutil.copytree(ROOT / "sltools/lens", package / "lens")
            (package / "__init__.py").touch()
            for module in ("get_nfw_concentration", "compute_nfw_lens_parameters"):
                build = ["make", "-s", "-C", package / "lens" / module]
                subprocess.run(build + ["module_lnx", f"PYTHONBIN={sys.executable}"],
                               check=True, capture_output=True)
                subprocess.run(build + [module], check=True, capture_output=True)

            concentration = package / "lens/get_nfw_concentration"
            cli = subprocess.run(
                ["./get_nfw_concentration", "-p", "-m", "1e13", "-z", "0.25"],
                cwd=concentration, capture_output=True, text=True, check=True,
            ).stdout.split()
            lens = package / "lens/compute_nfw_lens_parameters"
            arguments = ["0.3", "1.0", "1.0", "5.0", "0.3", "0.7"]
            lens_cli = subprocess.run(
                ["./compute_nfw_lens_parameters", *arguments],
                cwd=lens, capture_output=True, text=True, check=True,
            ).stdout.split()
            script = (
                "import sys\n"
                "from sltools.lens import get_nfw_concentration as g\n"
                "from sltools.lens import compute_nfw_lens_parameters as c\n"
                "g.read_config(sys.argv[1])\n"
                "print(g.mean_log10c(1e13, 0.25), g.sigma_log10c(1e13, 0.25))\n"
                "args = [float(a) for a in sys.argv[2:]]\n"
                "print(c.kappa_s(*args), c.x_s(args[0], *args[2:]))\n"
            )
            result = subprocess.run(
                [sys.executable, "-c", script,
                 concentration / "get_nfw_concentration.conf", *arguments],
                cwd=tmp, capture_output=True, text=True, check=True,
            ).stdout.split()
            mean, sigma, kappa, x = map(float, result)
            # O executável imprime a média com %.2f.
            self.assertAlmostEqual(mean, float(cli[0]), delta=0.005)
            self.assertAlmostEqual(sigma, float(cli[1]), places=5)
            self.assertAlmostEqual(kappa, float(lens_cli[1]), places=5)
            self.assertAlmostEqual(x, float(lens_cli[3]), places=5)

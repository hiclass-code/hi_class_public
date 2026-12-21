"""Run after building class with python3 test/test_braiding_crossing.py."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


CLASS = Path(os.environ.get("CLASS_EXECUTABLE", Path(__file__).resolve().parents[1] / "class"))


class BraidingCrossingTest(unittest.TestCase):
    def spectrum(self, method, trace=None, braiding=3.5):
        # alpha_B = 3.5 Omega_DE crosses 2 near z=0.186 on this background.
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "result"
            ini = root.with_suffix(".ini")
            settings = f"""Omega_Lambda = 0
Omega_fld = 0
Omega_smg = -1
gravity_model = propto_omega
parameters_smg = 1., {braiding}, 0., 0., 1.
expansion_model = lcdm
expansion_smg = 0.5
background_Nloga = 10000
output = mPk
P_k_max_1/Mpc = 0.3
root = {root}
overwrite_root = yes
method_qs_smg = {method}
"""
            if trace is not None:
                settings += f"get_h_from_trace = {trace}\n"
            ini.write_text(settings)
            result = subprocess.run([str(CLASS), str(ini)], capture_output=True,
                                    text=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            warnings = result.stderr.count("Automatically enabling get_h_from_trace")
            self.assertEqual(warnings, int(braiding == 3.5 and trace != "yes"))
            return Path(f"{root}_pk.dat").read_bytes()

    def test_crossing(self):
        for method in ("fully_dynamic", "automatic"):
            with self.subTest(method=method):
                reference = self.spectrum(method, "yes")
                for trace in (None, "no"):
                    self.assertEqual(self.spectrum(method, trace), reference)

    def test_no_crossing(self):
        self.assertEqual(self.spectrum("fully_dynamic", braiding=1.),
                         self.spectrum("fully_dynamic", "no", braiding=1.))


if __name__ == "__main__":
    unittest.main()

"""Regression for the external-field attractor in the V_x basis."""
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class ExternalFieldTest(unittest.TestCase):
    def test_cubic_galileon_initial_velocity(self):
        # The metric alone is insensitive to the early scalar amplitude.
        # Compare both scalar variables against the pre-refactor solution
        # (6e016d44) at the first stored step for k = 0.001 / Mpc.
        with tempfile.TemporaryDirectory() as work:
            root = Path(work) / "result"
            ini = root.with_suffix(".ini")
            ini.write_text(f"""Omega_Lambda = 0
Omega_fld = 0
Omega_smg = -1
gravity_model = galileon
gravity_submodel = cubic
H0 = 75.50415
omega_cdm = 0.1242302
omega_b = 0.02172526
tau_reio = 0.05206174
pert_initial_conditions_smg = ext_field_attr
method_qs_smg = fully_dynamic
use_pert_var_deltaphi_smg = no
output = mPk
P_k_max_1/Mpc = 0.015
tol_perturbations_integration = 1e-7
k_output_values = 0.001
overwrite_root = yes
root = {root}
""")
            run = subprocess.run([CLASS, ini], cwd=work, text=True,
                                 capture_output=True, timeout=90)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            with (Path(work) / "result_perturbations_k0_s.dat").open() as data:
                next(data)
                titles = re.findall(r"\d+:(\S+)", next(data))
                row = dict(zip(titles, map(float, next(data).split())))
            for key, expected in (("V_x_smg", 0.01363204314631),
                                  ("V_x_prime_smg", 0.0005842303657055)):
                self.assertTrue(math.isclose(row[key], expected, rel_tol=1e-6),
                                (key, row[key], expected))


if __name__ == "__main__":
    unittest.main()

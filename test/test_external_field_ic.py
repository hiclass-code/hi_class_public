"""Regression for the external-field attractor in both scalar bases."""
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
    def cubic_row(self, basis):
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
use_pert_var_deltaphi_smg = {basis}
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
                return dict(zip(titles, map(float, next(data).split())))

    def test_cubic_galileon_initial_velocity(self):
        row = self.cubic_row("no")
        for key, expected in (("V_x_smg", 0.01363204314631),
                              ("V_x_prime_smg", 0.0005842303657055)):
            self.assertTrue(math.isclose(row[key], expected, rel_tol=1e-6),
                            (key, row[key], expected))

    def test_native_field_attractor(self):
        # Reference first stored step with the C-basis radiation-era source.
        row = self.cubic_row("yes")
        for key, expected in (("delta_phi_smg", -4.752465815845e-15),
                              ("delta_phi_prime_smg", -3.773406393221e-16)):
            self.assertTrue(math.isclose(row[key], expected, rel_tol=1e-4),
                            (key, row[key], expected))

    def test_field_reversal(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work) / "turn"
            ini = root.with_suffix(".ini")
            spectra = []
            for start in (0.0015, 0.0045):
                ini.write_text(f"""Omega_fld = 0
Omega_smg = 0.05
gravity_model = quintessence_monomial
parameters_smg = 2., 10, -1., 0.1
tuning_index_smg = 3
background_Nloga = 20000
use_pert_var_deltaphi_smg = yes
pert_initial_conditions_smg = ext_field_attr
method_qs_smg = fully_dynamic
start_small_k_at_tau_c_over_tau_h = {start}
tol_perturbations_integration = 1e-6
output = mPk
P_k_max_1/Mpc = 0.015
write background = yes
output_background_smg = 2
overwrite_root = yes
root = {root}
""")
                run = subprocess.run([CLASS, ini], cwd=work, text=True,
                                     capture_output=True, timeout=90)
                self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                with (Path(work) / "turn_pk.dat").open() as data:
                    spectra.append(dict(tuple(map(float, line.split()))
                                        for line in data if not line.startswith("#")))
            with (Path(work) / "turn_background.dat").open() as data:
                titles = next(line for line in data if "1:z" in line)
                index = re.findall(r"\d+:(\S+)", titles).index("phi'")
                velocities = [float(line.split()[index]) for line in data]
            self.assertLess(min(velocities), 0)
            self.assertGreater(max(velocities), 0)
            self.assertTrue(spectra[0])
            self.assertEqual(spectra[0].keys(), spectra[1].keys())
            for k, power in spectra[0].items():
                self.assertTrue(math.isfinite(power) and power > 0)
                self.assertTrue(math.isclose(power, spectra[1][k], rel_tol=3e-4), k)


if __name__ == "__main__":
    unittest.main()

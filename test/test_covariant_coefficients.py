"""Radiation-era limits for covariant theories with very small kinetic D."""
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class CovariantCoefficientsTest(unittest.TestCase):
    def early_background(self, model):
        example = REPO / "gravity_models" / (model + ".ini")
        settings = {}
        for line in example.read_text().splitlines():
            key, sep, value = line.partition("#")[0].partition("=")
            if sep and key.strip() in {
                "Omega_Lambda", "Omega_fld", "Omega_smg", "gravity_model",
                "gravity_submodel", "parameters_smg", "a_min_stability_test_smg",
                "H0", "omega_b", "omega_cdm",
            }:
                settings[key.strip()] = value.strip()
        with tempfile.TemporaryDirectory() as work:
            ini = Path(work) / "model.ini"
            ini.write_text("".join(f"{key} = {value}\n" for key, value in settings.items()) + """
root = result
overwrite_root = yes
write background = yes
output_background_smg = 3
background_Nloga = 10000
output = mPk
P_k_max_1/Mpc = 0.01
method_qs_smg = fully_dynamic
use_pert_var_deltaphi_smg = no
pert_initial_conditions_smg = ext_field_attr
""")
            run = subprocess.run([CLASS, ini], cwd=work, text=True,
                                 capture_output=True, timeout=90)
            self.assertEqual(run.returncode, 0, (run.stdout + run.stderr)[-1500:])
            with (Path(work) / "result_background.dat").open() as data:
                titles = re.findall(r"\d+:(\S+)", next(line for line in data if "1:z" in line))
                first = dict(zip(titles, map(float, next(data).split())))
                self.assertTrue(math.isfinite(first["c_s^2"]))
                row = next(line for line in data if float(line.split()[0]) <= 1e10)
                return dict(zip(titles, map(float, row.split())))

    def test_thawing_quintessence(self):
        row = self.early_background("quintessence_monomial")
        self.assertEqual(row["c_s^2"], 1.)
        for key, value in (("A9", 0.5), ("A12", -12.), ("A13", -1.)):
            self.assertAlmostEqual(row[key] / row["kin"], value, delta=1e-4)

    def test_cccg_normal_branch(self):
        # The old A12/D spuriously triggered the external-field tachyon test.
        row = self.early_background("cccg_exp")
        self.assertAlmostEqual(row["A12"] / row["kin"], 0.5, delta=1e-4)
        self.assertAlmostEqual(row["c_s^2"], 0.5, delta=1e-4)

    def test_glpv_sound_speed(self):
        # Reference from the alpha expression with 2 - 2 M^2 = -2 Delta M^2.
        row = self.early_background("glpv_galileon_cg")
        self.assertAlmostEqual(row["c_s^2"], 2.05061232, delta=1e-5)


if __name__ == "__main__":
    unittest.main()

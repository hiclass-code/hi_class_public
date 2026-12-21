"""Check the pressure convention used by the CLASS perturbation sums."""
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

import numpy as np


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class PressureTest(unittest.TestCase):
    def test_external_pressure_derivative(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = -0.9
            config = f"""Omega_Lambda = 0
Omega_fld = 0.1
Omega_smg = -1
w0_fld = {w}
wa_fld = 0
use_ppf = yes
gravity_model = propto_omega
parameters_smg = 1., 0.625, 0., 0., 1.
expansion_model = wowa
expansion_smg = 0.6, -0.95, 0.
"""
            ini = Path(tmp) / "test.ini"
            ini.write_text(config + """
output = mPk
P_k_max_1/Mpc = 0.1
write_background = yes
output_background_smg = 2
root = result
overwrite_root = yes
""")
            run = subprocess.run([str(CLASS), str(ini)], cwd=tmp, capture_output=True,
                                 text=True, timeout=90)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            path = Path(tmp) / "result_background.dat"
            with path.open() as stream:
                header = next(line for line in stream if "1:z" in line)
            labels = [s.strip() for s in re.split(r"\s+\d+:", header)[1:]]
            self.assertEqual(labels.count("(.)p_tot_prime"), 1)
            bg = dict(zip(labels, np.loadtxt(path).T))
            # Dust has zero pressure. SMG contributes to p_tot only.
            radiation = bg["(.)rho_g"] + bg["(.)rho_ur"]
            fluid = w * bg["(.)rho_fld"]
            np.testing.assert_allclose(bg["(.)p_tot"], radiation/3 + fluid + bg["(.)p_smg"],
                                       rtol=1e-9)
            expected = bg["H [1/Mpc]"]/(1 + bg["z"]) * (-4*radiation/3 - 3*(1+w)*fluid)
            np.testing.assert_allclose(bg["(.)p_tot_prime"], expected, rtol=1e-9)
            self.assertTrue(np.isfinite(np.loadtxt(Path(tmp) / "result_pk.dat")).all())


if __name__ == "__main__":
    unittest.main()

"""Small-scale evolution with beyond-Horndeski braiding and radiation streaming."""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class BeyondHorndeskiTest(unittest.TestCase):
    def test_high_k_radiation_streaming(self):
        # The original equation stalled near a zero of V_x'. A partial fix
        # could finish with a high-k spike and a huge lensing potential.
        example = (REPO / "gravity_models/propto_omega_bh.ini").read_text()
        with tempfile.TemporaryDirectory() as work:
            ini = Path(work) / "model.ini"
            ini.write_text(example.split("root =")[0] + """
root = result
overwrite_root = yes
output = mPk,tCl,pCl,lCl
l_max_scalars = 2500
lensing = yes
P_k_max_1/Mpc = 10
tol_perturbations_integration = 1e-6
pert_initial_conditions_smg = ext_field_attr
method_qs_smg = fully_dynamic
""")
            run = subprocess.run([CLASS, ini], cwd=work, text=True,
                                 capture_output=True, timeout=180)
            self.assertEqual(run.returncode, 0, (run.stdout + run.stderr)[-1500:])
            with (Path(work) / "result_pk.dat").open() as data:
                power = [float(p) for k, p in (line.split() for line in data
                                               if not line.startswith("#")) if float(k) > 5.]
            self.assertGreaterEqual(len(power), 4)
            self.assertTrue(all(math.isfinite(p) and p > 0 for p in power))
            self.assertTrue(all(a > b for a, b in zip(power, power[1:])), power)
            with (Path(work) / "result_cl.dat").open() as data:
                phi = {int(row[0]): float(row[5]) for row in
                       (line.split() for line in data if not line.startswith("#"))}
            # Dimensionless l(l+1) C_l^phiphi / (2 pi), from a 1e-7 run.
            for ell, ref in ((1000, 5.78184e-15), (2500, 1.49339e-16)):
                self.assertTrue(math.isclose(phi[ell], ref, rel_tol=0.01), (ell, phi[ell]))


if __name__ == "__main__":
    unittest.main()

"""Run after building class with python3 test/test_qs_transitions.py."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class QSTransitionTest(unittest.TestCase):
    def spectra(self, method, extra):
        example = (REPO / "gravity_models/galileon_4nu.ini").read_text()
        settings = example.split("output =")[0]
        overrides = {line.split("=")[0].strip() for line in extra.splitlines() if "=" in line}
        settings = "\n".join(line for line in settings.splitlines()
                             if line.split("=")[0].strip() not in overrides)
        with tempfile.TemporaryDirectory() as directory:
            ini = Path(directory) / "test.ini"
            ini.write_text(settings + f"""
output = mPk
P_k_max_1/Mpc = 0.05
root = result
overwrite_root = yes
perturbations_verbose = 3
method_qs_smg = {method}
{extra}
""")
            run = subprocess.run([str(CLASS), str(ini)], cwd=directory, text=True,
                                 capture_output=True, timeout=90)
            self.assertEqual(run.returncode, 0, (run.stdout + run.stderr)[-1500:])
            if method == "automatic":
                for direction in ("on", "off"):
                    self.assertIn(f"will switch {direction} the quasi_static", run.stdout)
            spectra = {}
            for name in ("pk", "pk_cb"):
                rows = (Path(directory) / f"result_{name}.dat").read_text().splitlines()
                spectra[name] = {float(k): float(p) for k, p in
                                 (row.split() for row in rows if row and not row.startswith("#"))}
                self.assertTrue(spectra[name])
            return spectra

    def compare(self, extra):
        reference = self.spectra("fully_dynamic", extra)
        automatic = self.spectra("automatic", extra)
        for name, powers in reference.items():
            self.assertEqual(powers.keys(), automatic[name].keys())
            for k, power in powers.items():
                self.assertLess(abs(automatic[name][k] / power - 1), 1e-3, (name, k))

    def test_deltaphi_rejects_qs(self):
        for model, option in (("galileon_4nu", "use_pert_var_deltaphi_smg = yes"),
                              ("quintessence_tracker", "")):
            example = (REPO / "gravity_models" / f"{model}.ini").read_text()
            for method in ("automatic", "quasi_static", "quasi_static_debug"):
                with self.subTest(model=model, method=method), tempfile.TemporaryDirectory() as directory:
                    ini = Path(directory) / "test.ini"
                    ini.write_text(example + f"\n{option}\nmethod_qs_smg = {method}\n")
                    run = subprocess.run([str(CLASS), str(ini)], cwd=directory, text=True,
                                         capture_output=True, timeout=30)
                    self.assertNotEqual(run.returncode, 0)
                    self.assertIn("Set method_qs_smg = fully_dynamic", run.stdout + run.stderr)

    def test_neutrino_fluid(self):
        self.compare("")

    def test_neutrino_pressure_with_trace(self):
        # Exercise the h-prime formulation with two different neutrino masses.
        self.compare("""get_h_from_trace = yes
N_ncdm = 2
deg_ncdm = 2, 1
m_ncdm = 0.15, 0.178626""")

    def test_active_hierarchies(self):
        # Keep photons, ur, idr and the momentum-dependent ncdm hierarchy active.
        self.compare("""N_idr = 0.1
radiation_streaming_trigger_tau_over_tau_k = 1e5
idr_streaming_trigger_tau_over_tau_k = 2e5
ur_fluid_trigger_tau_over_tau_k = 3e5
ncdm_fluid_trigger_tau_over_tau_k = 4e5""")


if __name__ == "__main__":
    unittest.main()

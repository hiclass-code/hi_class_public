"""Check the model-specific defaults for attractor_ic_smg."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
CLASS = Path(os.environ.get("CLASS_EXECUTABLE", REPO / "class")).resolve()


class AttractorDefaultsTest(unittest.TestCase):
    def test_default_matches_explicit_setting(self):
        for model in ("galileon_4", "glpv_galileon_4"):
            with self.subTest(model=model), tempfile.TemporaryDirectory() as tmp:
                example = (REPO / "gravity_models" / (model + ".ini")).read_text()
                omit = {"root", "overwrite_root", "output", "attractor_ic_smg", "write_parameters",
                        "write_thermodynamics"}
                config = "\n".join(line for line in example.splitlines()
                                   if line.partition("=")[0].strip().replace(" ", "_") not in omit)
                for root, option in (("implicit", ""), ("explicit", "attractor_ic_smg = yes")):
                    ini = Path(tmp) / "model.ini"
                    ini.write_text(f"{config}\nroot = {root}\noverwrite_root = yes\n{option}\n")
                    run = subprocess.run([str(CLASS), str(ini)], cwd=tmp, capture_output=True,
                                         text=True, timeout=60)
                    self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                implicit = (Path(tmp) / "implicit_background.dat").read_bytes()
                explicit = (Path(tmp) / "explicit_background.dat").read_bytes()
                self.assertTrue(implicit and implicit == explicit, f"{model} default differs from yes")


if __name__ == "__main__":
    unittest.main()

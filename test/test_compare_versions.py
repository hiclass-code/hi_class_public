"""Numerical comparison and reporting tests, independent of CLASS builds."""
import contextlib
import importlib.util
import io
from pathlib import Path
import tempfile
import unittest

script = Path(__file__).resolve().parents[1] / "scripts" / "compare_versions.py"
spec = importlib.util.spec_from_file_location("compare_versions", script)
cv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cv)


class ComparisonTest(unittest.TestCase):
    def compare(self, ref, cur, **kwargs):
        with tempfile.TemporaryDirectory() as tmp:
            old, new = Path(tmp) / "old", Path(tmp) / "new"
            old.write_text(ref)
            new.write_text(cur)
            return cv.compare(old, new, **{"rtol": 0, "atol": 0, **kwargs})

    def test_schema(self):
        old = "# 1:z 2:A 3:B 4:C\n0 1 2 3\n"
        new = "# 1:z 2:B 3:D 4:A\n0 2 5 1\n"
        ok, value, _, note = self.compare(old, new)
        self.assertTrue(ok)
        self.assertEqual(value, 0)
        self.assertIn("+1/-1", note)
        self.assertIn("reordered", note)
        with self.assertRaisesRegex(ValueError, "no shared"):
            self.compare(old, "# 1:z 2:D\n0 1\n")

    def test_duplicate_and_zero(self):
        header = "# 1:z 2:A 3:A\n"
        ok, value, _, _ = self.compare(header+"0 1 0\n", header+"0 1 2\n")
        self.assertFalse(ok)
        self.assertEqual(value, float("inf"))

    def test_cross_spectra(self):
        header = "# 1:l 2:TT 3:EE 4:phiphi 5:TE 6:TPhi 7:Ephi\n"
        old = header+"2 4 9 16 0 0 0\n"
        for label, row in [("TE", "3 0 0"), ("TPhi", "0 4 0"), ("Ephi", "0 0 6")]:
            new = header+"2 4 9 16 "+row+"\n"
            self.assertEqual(self.compare(old, new)[:3], (False, 0.5, label))
            self.assertTrue(self.compare(old, new, rtol=0.5)[0])

    def test_grid_and_nan(self):
        old = "# 1:k 2:P\n1 1\n"
        new = "# 1:k 2:P\n1.000000001 1\n"
        with self.assertRaisesRegex(ValueError, "grid"):
            self.compare(old, new)
        self.assertTrue(self.compare(old, new, grid_rtol=1e-8)[0])
        with self.assertRaisesRegex(ValueError, "non-finite"):
            self.compare(old, "# 1:k 2:P\n1 nan\n")

    def test_background_floor(self):
        header = "# 1:z 2:A5 3:pressure\n"
        old = header + "10 1e-211 1e53\n0 0.001 1e-15\n"
        new = old.replace("1e-211", "5e-194")
        self.assertFalse(self.compare(old, new)[0])
        self.assertTrue(self.compare(old, new, background_floor=1e-20)[0])
        for changed in (new.replace("1e-15", "2e-15"), new.replace("5e-194", "1e-5")):
            self.assertFalse(self.compare(old, changed, background_floor=1e-20)[0])

    def test_report(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            result = cv.report([("model", ("PASS", {"pk": "0"}, ["columns +1/-0"], []))])
        self.assertEqual(result, 0)
        self.assertIn("PASS (1)", out.getvalue())
        self.assertIn("(1) columns +1/-0", out.getvalue())


if __name__ == "__main__":
    unittest.main()

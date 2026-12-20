"""End-to-end tests for native dataset splitting."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXE = Path(os.environ.get("CCHEM_EXE", "build/cchem")).resolve()
if __name__ == "__main__" and len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
    EXE = Path(sys.argv.pop(1)).resolve()


@unittest.skipUnless(__name__ == "__main__" or "CCHEM_EXE" in os.environ,
                     "Run via CTest or set CCHEM_EXE to the compiled cchem binary")
class SplitTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.source = self.directory / "data.csv"
        self.source.write_text('smiles,id\nCC,1\nCO,2\nO,3\nN,4\nC,5\nC=C,6\n')

    def split(self, *args, outputs="a,b", success=True):
        proc = subprocess.run([str(EXE), "split", "-f", "data.csv", "-o", outputs, *args],
                              cwd=self.directory, capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0 if success else 1, proc.stderr)
        self.assertNotIn("runtime error:", proc.stderr)
        self.assertNotIn("AddressSanitizer", proc.stderr)
        return proc

    def rows(self, name):
        with (self.directory / name).open(newline="") as stream:
            return list(csv.reader(stream))

    def test_records_and_rounding(self):
        self.source.write_text('\nsmiles,notes\nCC,"a,b"\n\nO,"one\ntwo"\nCO,3\nCl,4\nN,5\nC,6')
        self.split("--smiles-col", "smiles", "--seed", "42", outputs="a,b,c,d")
        parts = [self.rows(f) for f in "abcd"]
        self.assertEqual([len(part) - 1 for part in parts], [2, 2, 1, 1])
        for part in parts:
            self.assertEqual(part[0], ["smiles", "notes"])
        self.assertCountEqual([row for part in parts for row in part[1:]],
                              [row for row in self.rows("data.csv") if row][1:])
        self.source.write_text('smiles\n""\n\nCC\n')
        self.split("--split-ratios", "1, 1")
        self.assertCountEqual(self.rows("a")[1:] + self.rows("b")[1:], [[""], ["CC"]])

    def test_rejects_partial_input_and_preserves_destinations(self):
        for name in "ab":
            (self.directory / name).write_text("previous")
        for bad in ['CO,"open', 'CO,"bad"quote', "C\0O,2", "CC,2,extra"]:
            self.source.write_text("smiles,id\nO,1\n" + bad)
            self.split(success=False)
        self.source.write_text("smiles\n\n")
        self.split(success=False)
        self.source.write_text("smiles\nCC\nO\n")
        self.split(outputs="a,missing/b", success=False)
        for name in "ab":
            self.assertEqual((self.directory / name).read_text(), "previous")
        self.assertEqual(sorted(p.name for p in self.directory.iterdir()), ["a", "b", "data.csv"])

    def test_no_aliases_or_missing_paths(self):
        original = self.source.read_bytes()
        for outputs in ["data.csv,b", "a,./data.csv", "a,a", "a,./a", "a,,b", "a,b,",
                        "a,b,c,d,e,f,g,h,i,j,k"]:
            self.split(outputs=outputs, success=False)
        self.assertEqual(self.source.read_bytes(), original)
        self.assertEqual(list(self.directory.iterdir()), [self.source])

    @unittest.skipIf(os.name == "nt", "POSIX file identity checks")
    def test_links_to_input(self):
        original = self.source.read_bytes()
        os.link(self.source, self.directory / "hardlink")
        os.symlink(self.source, self.directory / "symlink")
        for alias in ("hardlink", "symlink"):
            self.split(outputs=f"a,{alias}", success=False)
            self.assertTrue(self.source.samefile(self.directory / alias))
        self.assertEqual(self.source.read_bytes(), original)
        self.assertFalse((self.directory / "a").exists())

    def test_invalid_options(self):
        for ratio in ["1,,1", "2x,1", "NaN,1", "1,inf", "1e308,1e308", "0,1", "1,1,"]:
            self.split("--split-ratios", ratio, success=False)
        for args in [("--seed", "-1"), ("-n", "3x"), ("--stratified",)]:
            self.split(*args, success=False)
        self.assertEqual(list(self.directory.iterdir()), [self.source])

    def test_scaffold_grouping_and_stratification(self):
        args = ["--splitting-method", "scaffold", "--seed", "12", "--split-ratios", "1,1"]
        self.source.write_text("smiles\nCC\nO\nCc1ccccc1\nc1ccccc1\nC1CC1\nC1CCC1\n")
        self.split(*args)
        self.assertEqual([len(self.rows(p)) - 1 for p in "ab"], [3, 3])
        for name in "ab":
            rows = self.rows(name)
            self.assertEqual(["CC"] in rows, ["O"] in rows)
            self.assertEqual(["Cc1ccccc1"] in rows, ["c1ccccc1"] in rows)

        self.source.write_text("smiles\nC1CC1\nC1CCC1\nC1CCCC1\nC1CCCCC1\nc1ccccc1\nc1ccncc1\n")
        self.split(*args, "--stratified", "--threads", "1")
        a, b = self.rows("a")[1:], self.rows("b")[1:]
        self.assertEqual((len(a), len(b)), (3, 3))
        self.assertCountEqual(a + b, self.rows("data.csv")[1:])
        self.split(*args, "--stratified", "-n", "3")
        self.assertEqual(self.rows("a")[1:], a)

    def test_bad_smiles_is_not_an_empty_scaffold(self):
        self.source.write_text("smiles,id\nCC,1\nC1CC,2\nO,3\n")
        proc = self.split("--splitting-method", "scaffold", success=False)
        self.assertIn("row 2", proc.stderr)
        self.assertEqual(list(self.directory.iterdir()), [self.source])


if __name__ == "__main__":
    unittest.main()

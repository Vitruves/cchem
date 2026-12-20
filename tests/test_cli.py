"""End-to-end tests for the native cchem CLI (commands, styling, completions, batch depict)."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

EXE = Path(os.environ.get("CCHEM_EXE", "build/cchem")).resolve()
if __name__ == "__main__" and len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
    EXE = Path(sys.argv.pop(1)).resolve()


@unittest.skipUnless(__name__ == "__main__" or "CCHEM_EXE" in os.environ,
                     "Run via CTest or set CCHEM_EXE to the compiled cchem binary")
class NativeCliTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.dir = Path(self.temp.name)

    def run_cli(self, *args, expect_ok=True, env_extra=None):
        env = os.environ.copy()
        if env_extra:
            env.update(env_extra)
        proc = subprocess.run(
            [str(EXE), *map(str, args)],
            cwd=self.dir,
            capture_output=True,
            text=True,
            timeout=60,
            env=env,
        )
        if expect_ok:
            self.assertEqual(proc.returncode, 0, f"args={args}\nstderr={proc.stderr}\nstdout={proc.stdout}")
        else:
            self.assertNotEqual(proc.returncode, 0, f"expected failure for args={args}")
        self.assertNotIn("AddressSanitizer", proc.stderr)
        self.assertNotIn("runtime error:", proc.stderr)
        return proc

    def test_help_and_ansi_colors(self):
        plain = self.run_cli("--help", env_extra={"NO_COLOR": "1"})
        self.assertIn("Usage:", plain.stdout)
        self.assertIn("completions", plain.stdout)
        self.assertIn("scaffold", plain.stdout)
        self.assertNotIn("\033[", plain.stdout)

        colored = self.run_cli("--help", env_extra={"FORCE_COLOR": "1", "NO_COLOR": ""})
        self.assertIn("\033[1;33mUsage:", colored.stdout)
        self.assertIn("\033[1;35mcchem", colored.stdout)

    def test_sanitize_tautomers_compare_scaffold_info(self):
        # sanitize
        r = self.run_cli("sanitize", "-S", "[Na+].CC(=O)[O-]", "--unsalt", "--neutralize")
        self.assertEqual(r.stdout.strip(), "CC(=O)O")

        # tautomers
        r = self.run_cli("tautomers", "-S", "CC(=O)NC")
        self.assertGreaterEqual(len(r.stdout.strip().splitlines()), 1)
        r_can = self.run_cli("taut", "-S", "CC(=O)NC", "--canonical")
        self.assertTrue(r_can.stdout.strip())

        # compare
        r_eq = self.run_cli("compare", "CCO", "OCC")
        self.assertEqual(r_eq.stdout.strip(), "equivalent")
        r_diff = self.run_cli("cmp", "CCO", "CCC", expect_ok=False)
        self.assertEqual(r_diff.stdout.strip(), "different")
        r_nostereo = self.run_cli("compare", "C/C=C/C", "C/C=C\\C", "--no-stereo")
        self.assertEqual(r_nostereo.stdout.strip(), "equivalent")

        # scaffold (single + TSV batch)
        r_scaf = self.run_cli("scaffold", "-S", "CC(=O)Oc1ccccc1C(=O)O")
        self.assertEqual(r_scaf.stdout.strip(), "c1ccccc1")
        tsv = self.dir / "mols.tsv"
        tsv.write_text("id\tsmiles\n1\tCC(=O)Oc1ccccc1C(=O)O\n2\tCCO\n")
        out_tsv = self.dir / "scaf.tsv"
        self.run_cli("scaf", "-f", tsv, "--smiles-col", "smiles", "-o", out_tsv)
        with out_tsv.open(newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        self.assertEqual(rows, [["id", "smiles", "scaffold"], ["1", "CC(=O)Oc1ccccc1C(=O)O", "c1ccccc1"], ["2", "CCO", ""]])

        # info (text + json)
        r_info = self.run_cli("info", "-S", "CCO", "--json")
        data = json.loads(r_info.stdout)
        self.assertEqual(data["canonical_smiles"], "CCO")
        self.assertAlmostEqual(data["MolecularWeight"], 46.069, places=2)

    def test_validate_and_compute_extensions(self):
        smi = self.dir / "mols.smi"
        smi.write_text("# header comment\nCCO ethanol\nC1CC broken\nc1ccccc1 benzene\n")
        r = self.run_cli("validate", "-f", smi, "-v", expect_ok=False)
        self.assertIn("CCO: valid", r.stdout)
        self.assertIn("C1CC: invalid", r.stdout)
        valid_out = self.dir / "valid.smi"
        self.run_cli("validate", "-f", smi, "--valid-only", "-o", valid_out, expect_ok=False)
        self.assertEqual(valid_out.read_text().splitlines(), ["CCO\tethanol", "c1ccccc1\tbenzene"])

        # compute --list --search and --category
        r_list = self.run_cli("compute", "--list", "--search", "WCLogP")
        self.assertIn("WCLogP", r_list.stdout.splitlines())
        r_cat = self.run_cli("compute", "--list", "--category", "counts")
        self.assertIn("CarbonCount", r_cat.stdout.splitlines())

        # compute single -o CSV
        desc_csv = self.dir / "desc.csv"
        self.run_cli("compute", "-S", "CCO", "-d", "CarbonCount,OxygenCount", "-o", desc_csv)
        with desc_csv.open(newline="") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows, [["descriptor", "value"], ["CarbonCount", "2"], ["OxygenCount", "1"]])

    def test_fingerprint_and_similarity(self):
        r_fp = self.run_cli("fp", "-S", "CCO", "-t", "morgan", "--nbits", "64", "--format", "bitstring")
        bits = r_fp.stdout.strip()
        self.assertEqual(len(bits), 64)
        self.assertTrue(set(bits) <= {"0", "1"})
        self.assertIn("1", bits)

        r_json = self.run_cli("fingerprint", "-S", "c1ccccc1", "-t", "wave", "--format", "json")
        payload = json.loads(r_json.stdout)
        self.assertEqual(len(payload["values"]), 1024)

        r_sim = self.run_cli("similarity", "c1ccccc1", "c1ccccc1", "-t", "morgan")
        self.assertAlmostEqual(float(r_sim.stdout.strip()), 1.0, places=5)

        r_wave = self.run_cli("sim", "CCO", "CCCO", "-t", "wave", "--metric", "cosine")
        val = float(r_wave.stdout.strip())
        self.assertGreater(val, 0.0)
        self.assertLessEqual(val, 1.0001)

        # Library screening
        lib = self.dir / "lib.smi"
        lib.write_text("CCO ethanol\nc1ccccc1 benzene\nCCCO propanol\n")
        r_screen = self.run_cli("similarity", "-S", "CCO", "-f", lib, "--top", "2")
        lines = r_screen.stdout.strip().splitlines()
        self.assertEqual(len(lines), 2)
        self.assertTrue(lines[0].startswith("1.000000\tethanol\tCCO"))

    def test_split_tsv(self):
        tsv = self.dir / "data.tsv"
        tsv.write_text("smiles\tid\nCC\t1\nCO\t2\nCc1ccccc1\t3\nc1ccccc1\t4\nC1CC1\t5\nC1CCC1\t6\n")
        a, b = self.dir / "train.tsv", self.dir / "test.tsv"
        self.run_cli("split", "-f", tsv, "-s", "smiles", "-o", f"{a},{b}", "-m", "scaffold", "-r", "50,50", "--seed", "7")
        with a.open(newline="") as fa, b.open(newline="") as fb:
            ra = list(csv.reader(fa, delimiter="\t"))
            rb = list(csv.reader(fb, delimiter="\t"))
        self.assertEqual(ra[0], ["smiles", "id"])
        self.assertEqual(rb[0], ["smiles", "id"])
        self.assertEqual(len(ra) - 1 + len(rb) - 1, 6)

    def test_depict_batch_csv_tsv_smi(self):
        # Check if binary was compiled with Cairo
        help_out = self.run_cli("--help").stdout
        if "depict" not in help_out:
            self.skipTest("Built without Cairo")

        # 1) CSV with --smiles-col and --name-col into directory (PNG)
        csv_file = self.dir / "mols.csv"
        csv_file.write_text("mol_id,structure\nethanol,CCO\nbenzene,c1ccccc1\nethanol,OCC\n")
        out_csv = self.dir / "img_csv"
        self.run_cli("depict", "-f", csv_file, "--smiles-col", "structure", "--name-col", "mol_id",
                     "-o", out_csv, "-W", "200", "-H", "200")
        self.assertTrue((out_csv / "ethanol.png").is_file())
        self.assertTrue((out_csv / "benzene.png").is_file())
        # Duplicate name should be deduplicated rather than overwritten
        self.assertTrue((out_csv / "ethanol_2.png").is_file())
        self.assertGreater((out_csv / "benzene.png").stat().st_size, 100)

        # 2) TSV with auto-detected SMILES column and SVG template
        tsv_file = self.dir / "mols.tsv"
        tsv_file.write_text("name\tSMILES\naspirin\tCC(=O)Oc1ccccc1C(=O)O\ncaffeine\tCn1cnc2c1c(=O)n(C)c(=O)n2C\n")
        self.run_cli("depict", "-f", tsv_file, "--name-col", "name",
                     "-o", str(self.dir / "img_tsv/{name}.svg"), "-W", "200", "-H", "200")
        svg = (self.dir / "img_tsv" / "aspirin.svg").read_text()
        self.assertIn("<svg", svg)
        self.assertTrue((self.dir / "img_tsv" / "caffeine.svg").is_file())

        # 3) SMI with named + unnamed entries + limit/offset
        smi_file = self.dir / "mols.smi"
        smi_file.write_text("# comment\nCCO ethanol\nc1ccccc1\nCC(=O)O acetic\n")
        out_smi = self.dir / "img_smi"
        self.run_cli("depict", "-f", smi_file, "-o", out_smi, "--format", "svg", "-W", "200", "-H", "200")
        self.assertTrue((out_smi / "ethanol.svg").is_file())
        self.assertTrue((out_smi / "mol_0002.svg").is_file())
        self.assertTrue((out_smi / "acetic.svg").is_file())

        # 4) Error when --smiles-col doesn't exist
        self.run_cli("depict", "-f", csv_file, "--smiles-col", "nonexistent", "-o", self.dir / "err_out",
                     expect_ok=False)

    def test_completions(self):
        for shell in ("bash", "zsh", "fish", "powershell"):
            r = self.run_cli("completions", shell)
            self.assertIn("cchem", r.stdout)
            self.assertIn("split", r.stdout)
            self.assertIn("depict", r.stdout)
            if shell == "bash" and os.name != "nt" and shutil.which("bash"):
                chk = subprocess.run(["bash", "-n"], input=r.stdout, text=True, capture_output=True)
                self.assertEqual(chk.returncode, 0, chk.stderr)
            if shell == "zsh" and os.name != "nt" and shutil.which("zsh"):
                chk = subprocess.run(["zsh", "-n"], input=r.stdout, text=True, capture_output=True)
                self.assertEqual(chk.returncode, 0, chk.stderr)


if __name__ == "__main__":
    unittest.main()

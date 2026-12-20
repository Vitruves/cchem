"""End-to-end tests for the cchem compute command. Requires only Python 3."""
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXE = Path(os.environ.get("CCHEM_EXE", "build/cchem")).resolve()
if __name__ == "__main__" and len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
    EXE = Path(sys.argv.pop(1)).resolve()
COLUMNS = ["MolecularWeight", "HBondAcceptorCount", "TPSA", "WCLogP",
           "ccLogP", "ccLogD74", "CLogS", "MQN42", "BCUTl_hi1",
           "Pharm2D_AL_2", "Pharm2D_DL_2", "Pharm2D_AN_2",
           "MLFER_A", "MLFER_BH", "MLFER_BO", "MLFER_S", "MLFER_E", "MLFER_L"]


def run(*arguments, success=True):
    proc = subprocess.run([str(EXE), "compute", *map(str, arguments)], text=True,
                          capture_output=True, timeout=60)
    if (proc.returncode == 0) != success or "runtime error:" in proc.stderr:
        raise AssertionError(f"status {proc.returncode}\n{proc.stdout[-500:]}\n{proc.stderr[-1500:]}")
    return proc


def read(path):
    with path.open(newline="") as f:
        return list(csv.reader(f))


@unittest.skipUnless(__name__ == "__main__" or "CCHEM_EXE" in os.environ,
                     "Run via CTest or set CCHEM_EXE to the compiled cchem binary")
class ComputeTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.source = self.directory / "structures.csv"
        self.header = ["id", "smiles", "notes, source", "last"]
        self.rows = [
            ["1", "CCO", '74, "EtOH"\nmeasured', ""],
            ["2", "CC(=O)O", 'a"b' * 30000, "ok"],
            ["3", "C1CC", "unclosed ring", ""],
            ["4", "OCC", "NaN", "4"],
            ["5", "", "no molecule", ""],
            ["6", "C1=CC=CC=C1", "", "6"],
            ["7", "CC(=O)[O-].[Na+]", "salt", ""],
            ["8", "c1ccccc1", "aromatic", "8"],
        ]
        for n in range(9, 134):
            self.rows.append([str(n), "CO" if n % 2 else "CCN", "0,1", ""])
        with self.source.open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.writer(f)
            writer.writerow(self.header)
            writer.writerows(self.rows[:2])
            f.write("\r\n")
            writer.writerows(self.rows[2:])

    def compute(self, path, threads=3, columns=COLUMNS, source=None, extra=(), success=True):
        return run("-f", source or self.source, "-s", "smiles", "-n", threads,
                   "-d", ",".join(columns), "-o", path, *extra, success=success)

    def test_composition_round_trip(self):
        columns = ["HeavyAtomCount", "HydrogenCount", "ExplicitHCount", "FragmentCount",
                   "NetCharge", "FormalChargeCount", "TotalBondCount", "RingCount",
                   "MolecularWeight", "HeavyAtomMolWt", "ExactMass"]
        electron = 0.000548579909
        cases = {
            "[HH]": (0, 2, 1, 1, 0, 0, 0, 0, 2.016, 0, 2.015650064),
            "[H][H]": (0, 2, 2, 1, 0, 0, 0, 0, 2.016, 0, 2.015650064),
            "[H+].[Cl-]": (1, 1, 1, 2, 0, 2, 0, 0, 36.461, 35.453, 35.976677712),
            "[13CH3]CO": (3, 6, 0, 1, 0, 0, 2, 0, 47.06135484, 41.01335484, 47.045219652),
            "[H]O[2H]": (1, 2, 2, 1, 0, 0, 0, 0, 19.021101778, 15.999, 19.016841430),
            "[NH4+]": (1, 4, 0, 1, 1, 1, 0, 0, 18.039, 14.007, 18.034374128 - electron),
            "[H][N+]([H])([H])[H]": (1, 4, 4, 1, 1, 1, 0, 0, 18.039, 14.007, 18.034374128 - electron),
            "[O-2]": (1, 0, 0, 1, -2, 1, 0, 0, 15.999, 15.999, 15.994914620 + 2*electron),
            "C1=CC=CC=C1": (6, 6, 0, 1, 0, 0, 6, 1, 78.114, 72.066, 78.046950192),
        }
        self.source.write_text("smiles\n" + "\n".join(cases) + "\n")
        dest = self.directory / "basics.csv"
        for threads, extra in ((1, ("--no-canonicalization",)), (4, ())):
            self.compute(dest, threads, columns, extra=extra)
            data = read(dest)
            self.assertEqual(data[0], ["smiles", *columns])
            self.assertEqual([r[0] for r in data[1:]], list(cases))
            for smi, *values in data[1:]:
                self.assertEqual(tuple(map(float, values)), cases[smi], smi)
        try:
            import pyarrow.parquet as pq
        except ImportError:
            return  # CSV runs even without the optional Parquet reader.
        dest = self.directory / "basics.parquet"
        self.compute(dest, 3, columns)
        table = pq.read_table(dest, columns=columns)
        self.assertEqual([tuple(r[k] for k in columns) for r in table.to_pylist()], list(cases.values()))

    def test_order_and_precision(self):
        a, b = self.directory / "a.csv", self.directory / "b.csv"
        run1 = self.compute(a, 1)
        self.assertIn("2 invalid", run1.stderr)
        self.compute(b, 4)
        one, four = read(a), read(b)
        self.assertEqual(one, four)
        self.assertEqual(one[0], self.header + COLUMNS)
        self.assertEqual([r[:4] for r in one[1:]], self.rows)
        self.assertTrue(all(len(r) == len(one[0]) for r in one))
        self.assertAlmostEqual(float(one[1][4]), 46.069, places=10)
        self.assertEqual(one[1][-9:-6], ["1", "1", "0"])
        self.assertEqual(one[2][-9:-6], ["1", "1", "1"])
        self.assertEqual(list(map(float, one[1][-6:])), [0.348, 0.385, 0.375, 0.449, 0.205, 1.622])
        self.assertEqual(one[2][5], "1")
        self.assertEqual(one[1][4:], one[4][4:])
        self.assertEqual(one[6][4:], one[8][4:])
        for index in (3, 5):
            self.assertTrue(all(math.isnan(float(v)) for v in one[index][4:]))
        self.assertTrue(all(math.isnan(float(v)) for v in one[7][8:11]))
        self.assertTrue(all(math.isfinite(float(v)) for v in one[1][4:]))
        self.compute(b, 2, extra=("--no-canonicalization",))
        direct = read(b)
        for left, right in zip(one[1:], direct[1:]):
            for x, y in zip(left[4:], right[4:]):
                if not (math.isnan(float(x)) and math.isnan(float(y))):
                    self.assertAlmostEqual(float(x), float(y), places=9)

    def test_wide_table_and_invalid_rows(self):
        dest = self.directory / "wide.csv"
        self.source.write_text("id,smiles,tail\n1,CCO\n2\n3,CCC," + "x" * 80000)
        self.compute(dest, columns=["all"])
        rows = read(dest)
        self.assertEqual(sum(name.startswith("Pharm2D_") for name in rows[0]), 280)
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(len(r) == len(rows[0]) for r in rows))
        self.assertEqual(rows[1][:3], ["1", "CCO", ""])
        self.assertEqual(rows[2][:3], ["2", "", ""])
        self.assertTrue(all(math.isnan(float(v)) for v in rows[2][3:]))
        self.assertEqual(rows[3][2], "x" * 80000)
        for name in COLUMNS:
            single = run("-S", "CCO", "-d", name).stdout.strip().split(": ")[-1]
            self.assertEqual(rows[1][rows[0].index(name)], single)

    def test_failed_write_preserves_previous_table(self):
        original = self.source.read_bytes()
        self.compute(f"{self.directory}/./structures.csv", success=False)
        self.assertEqual(self.source.read_bytes(), original)
        dest = self.directory / "existing.csv"
        dest.write_text("previous")
        for bad in ["1,C,extra", '1,"unclosed', "1,C\x00CC", '1,"C"extra']:
            self.source.write_text("id,smiles\n" + bad)
            self.compute(dest, success=False)
            self.assertEqual(dest.read_text(), "previous")
        self.compute(self.source, success=False)
        self.compute(dest, columns=["unknown"], success=False)

    def test_canonicalize_before_compute(self):
        dest, result = self.directory / "canonical.csv", self.directory / "result.csv"
        proc = subprocess.run([str(EXE), "canonicalize", "-f", str(self.source),
                               "-s", "smiles", "-c", "structure", "--sanitize", "unsalt",
                               "-o", str(dest), "-n", "4"], capture_output=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = read(dest)
        self.assertEqual(rows[0], self.header + ["structure"])
        self.assertEqual([r[:4] for r in rows[1:]], self.rows)
        self.assertEqual(rows[3][4], "")
        self.assertEqual(rows[1][4], rows[4][4])
        self.assertEqual(rows[6][4], rows[8][4])
        self.assertNotIn(".", rows[7][4])
        run("-f", dest, "-s", "structure", "-o", result, "-d", "CarbonCount")
        self.assertEqual(read(result)[7][-1], "2")

    def test_parquet_cli_round_trip(self):
        # Exercise all format combinations without an optional Python reader.
        first = self.directory / "computed.PQ"
        second = self.directory / "canonical.parquet"
        dest = self.directory / "result.csv"
        self.compute(first, columns=["CarbonCount"])
        proc = subprocess.run([str(EXE), "canonicalize", "-f", str(first),
                               "-s", "smiles", "-c", "structure", "-o", str(second),
                               "-n", "3"], capture_output=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.compute(dest, source=second, columns=["HeavyAtomCount"])
        rows = read(dest)
        self.assertEqual(rows[0], self.header + ["CarbonCount", "structure", "HeavyAtomCount"])
        self.assertEqual([r[:4] for r in rows[1:]], self.rows)
        self.assertEqual(rows[1][-3:], rows[4][-3:])
        self.assertEqual(rows[1][-1], "3")
        self.assertTrue(math.isnan(float(rows[3][-3])))
        self.assertEqual(rows[3][-2], "")
        self.assertTrue(math.isnan(float(rows[3][-1])))

    def test_nullable_parquet_input(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is optional")
        source, dest = self.directory / "in.pq", self.directory / "out.parquet"
        size = 439
        ids = list(range(size))
        scores = [i / 17 if i % 11 else None for i in ids]
        smiles = [["CCC", "CCO", "O", "CC(=O)N"][i % 4] if i % 17 else None for i in ids]
        table = pa.table({"id": ids, "score": scores, "smiles": smiles})
        pq.write_table(table, source, row_group_size=67)
        result = self.compute(dest, source=source, columns=["all"])
        self.assertIn("26 invalid", result.stderr)
        rows = pq.read_table(dest, columns=["id", "score", "smiles", "MolecularWeight"])
        self.assertTrue(rows.select(table.column_names).equals(table))
        for i, row in enumerate(rows.to_pylist()):
            if smiles[i]:
                self.assertAlmostEqual(row["MolecularWeight"], [44.097, 46.069, 18.015, 59.068][i % 4])
            else:
                self.assertTrue(math.isnan(row["MolecularWeight"]))

    def test_parquet_batch_boundaries(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is optional")
        source, dest = self.directory / "in.pq", self.directory / "out.parquet"
        # Cross the 10,000-row batch boundary inside a row group, then change groups.
        ids = range(10039)
        smiles = ["CO" if i % 7 else "C" for i in ids]
        notes = [f"échantillon {i} " + "x" * (i % 300) if i % 11 else None for i in ids]
        table = pa.table({"id": [2**53 + i for i in ids], "smiles": smiles, "note": notes,
                          "flag": [bool(i % 2) if i % 13 else None for i in ids],
                          "binary": [b"a\0b" if i % 3 else None for i in ids]})
        pq.write_table(table, source, compression="zstd", row_group_size=10007,
                       data_page_size=4096, write_batch_size=111, use_dictionary=["smiles"],
                       use_byte_stream_split=["id"] if int(pa.__version__.split(".")[0]) >= 18 else False)
        self.compute(dest, source=source, columns=["HeavyAtomCount"])
        result = pq.read_table(dest)
        self.assertTrue(result.select(table.column_names).equals(table))
        self.assertEqual(result["HeavyAtomCount"].to_pylist(), [2 if i % 7 else 1 for i in ids])

    def test_parquet_nulls_and_empty_strings(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is optional")
        source, dest = self.directory / "in.pq", self.directory / "out.parquet"
        table = pa.table({"smiles": [None, "", "CO", "CC"],
                          "code": pa.array([None, 0, -1, 2], type=pa.int32()),
                          "missing": pa.array([None] * 4, type=pa.float32())})
        pq.write_table(table, source, row_group_size=2)
        self.compute(dest, source=source, columns=["CarbonCount"])
        result = pq.read_table(dest)
        self.assertTrue(result.select(table.column_names).equals(table))
        self.assertTrue(all(math.isnan(v) for v in result["CarbonCount"].to_pylist()[:2]))
        csv_out = self.directory / "result.csv"
        self.compute(csv_out, source=source, columns=["CarbonCount"])
        self.assertEqual([row[:3] for row in read(csv_out)[1:]],
                         [["", "", ""], ["", "0", ""], ["CO", "-1", ""], ["CC", "2", ""]])

    def test_invalid_parquet_preserves_output(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is optional")
        source, dest = self.directory / "in.pq", self.directory / "out.parquet"
        dest.write_bytes(b"previous")
        for nested in ([{"id": 1}], [[1, 2]]):
            pq.write_table(pa.table({"smiles": ["C"], "metadata": nested}), source)
            proc = self.compute(dest, source=source, success=False)
            self.assertIn("flat Parquet", proc.stderr)
            self.assertEqual(dest.read_bytes(), b"previous")

        pq.write_table(pa.table({"smiles": ["C\0CO"]}), source)
        self.compute(dest, source=source, success=False)
        self.assertEqual(dest.read_bytes(), b"previous")

        # Damage only the second group's ZSTD frame, leaving the footer readable.
        pq.write_table(pa.table({"smiles": ["C", "CO", "CCO", "N"]}), source,
                       row_group_size=2, use_dictionary=False, compression="zstd")
        page = pq.read_metadata(source).row_group(1).column(0).data_page_offset
        data = bytearray(source.read_bytes())
        data[data.index(b"\x28\xb5\x2f\xfd", page)] = 0
        source.write_bytes(data)
        proc = self.compute(dest, source=source, success=False)
        self.assertIn("data row 3", proc.stderr)
        self.assertIn("file offset", proc.stderr)
        self.assertEqual(dest.read_bytes(), b"previous")

    def test_parquet(self):
        try:
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is optional")
        a, b = self.directory / "a.parquet", self.directory / "b.pq"
        self.compute(a)
        table = pq.read_table(a)
        self.assertEqual(table.column_names, self.header + COLUMNS)
        self.assertEqual(table.num_rows, len(self.rows))
        self.assertEqual([v.decode() if isinstance(v, bytes) else v for v in
                          table.column(self.header[2]).to_pylist()], [r[2] for r in self.rows])
        self.assertTrue(math.isnan(table.column("TPSA")[2].as_py()))
        self.assertAlmostEqual(table.column("WCLogP")[0].as_py(), -0.0014, places=12)
        self.compute(b, source=a, columns=["ExactMass"])
        again = pq.read_table(b)
        self.assertEqual(again.num_rows, len(self.rows))
        self.assertAlmostEqual(again.column("ExactMass")[0].as_py(), 46.041864812, places=8)
        self.assertAlmostEqual(float(again.column("ccLogP")[0].as_py()),
                               table.column("ccLogP")[0].as_py(), places=12)


if __name__ == "__main__":
    unittest.main()

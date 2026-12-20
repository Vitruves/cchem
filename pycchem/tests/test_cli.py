"""Tests for pycchem new bindings (splitter, scaffold, tautomers, similarity) and rich-argparse CLI."""

import csv
import json
from pathlib import Path

import pytest


def test_murcko_scaffold_api():
    import pycchem

    assert pycchem.murcko_scaffold("CC(=O)Oc1ccccc1C(=O)O") == "c1ccccc1"
    assert pycchem.murcko_scaffold("CCO") == ""
    assert pycchem.Molecule("CC(=O)Oc1ccccc1C(=O)O").murcko_scaffold == "c1ccccc1"


def test_tautomers_api():
    import pycchem

    tauts = pycchem.tautomers("CC(=O)NC")
    assert len(tauts) >= 1
    assert pycchem.canonical_tautomer("CC(=O)NC") in tauts
    scored = pycchem.tautomers("CC(=O)NC", with_scores=True)
    assert any(is_canon for _, _, is_canon in scored)
    assert pycchem.Molecule("CC(=O)NC").tautomers() == tauts


def test_splitter_api(tmp_path):
    import pycchem

    smiles = ["CC", "O", "Cc1ccccc1", "c1ccccc1", "C1CC1", "C1CCC1"]
    parts = pycchem.split_dataset(smiles, ratios=(0.5, 0.5), method="scaffold", seed=12)
    assert len(parts) == 2
    assert sorted(i for p in parts for i in p) == list(range(len(smiles)))
    # Benzene and toluene share Murcko scaffold c1ccccc1 -> same bucket
    in_first = [2 in parts[0], 3 in parts[0]]
    assert in_first[0] == in_first[1]

    # split_csv on TSV
    src = tmp_path / "data.tsv"
    src.write_text("smiles\tid\nCC\t1\nCO\t2\nCc1ccccc1\t3\nc1ccccc1\t4\nC1CC1\t5\nC1CCC1\t6\n")
    out_a, out_b = tmp_path / "train.tsv", tmp_path / "test.tsv"
    pycchem.split_csv(str(src), [str(out_a), str(out_b)], smiles_col="smiles", ratios="50,50", method="scaffold", seed=42)
    with out_a.open(newline="") as fa, out_b.open(newline="") as fb:
        ra = list(csv.reader(fa, delimiter="\t"))
        rb = list(csv.reader(fb, delimiter="\t"))
    assert ra[0] == ["smiles", "id"]
    assert len(ra) - 1 + len(rb) - 1 == 6


def test_fingerprint_similarity_and_categories():
    import pycchem

    assert pycchem.fingerprint_similarity("c1ccccc1", "c1ccccc1", fp_type="morgan") == pytest.approx(1.0)
    assert 0.0 < pycchem.fingerprint_similarity("CCO", "CCCO", fp_type="wave", metric="cosine") <= 1.0
    assert pycchem.fingerprint_similarity("CCO", "CCO", fp_type="autocorr2d", metric="l2") == pytest.approx(0.0, abs=1e-6)

    cats = pycchem.descriptor_categories()
    assert any(c.lower() == "counts" for c in cats)
    assert "CarbonCount" in pycchem.list_descriptors(category="counts")
    assert "WCLogP" in pycchem.list_descriptors(search="wclogp")


def test_python_cli_all_commands(capsys, tmp_path):
    from pycchem.cli import HAS_RICH, main

    assert HAS_RICH

    # completions
    for shell in ("bash", "zsh", "fish", "powershell"):
        assert main(["completions", shell]) == 0
        out = capsys.readouterr().out
        assert "cchem" in out and "split" in out and "depict" in out

    # sanitize + compare + scaffold + tautomers + info
    assert main(["sanitize", "-S", "[Na+].CC(=O)[O-]", "--unsalt", "--neutralize"]) == 0
    assert capsys.readouterr().out.strip() == "CC(=O)O"

    assert main(["compare", "CCO", "OCC"]) == 0
    assert capsys.readouterr().out.strip() == "equivalent"

    assert main(["scaffold", "-S", "CC(=O)Oc1ccccc1C(=O)O"]) == 0
    assert capsys.readouterr().out.strip() == "c1ccccc1"

    assert main(["tautomers", "-S", "CC(=O)NC", "--canonical"]) == 0
    assert capsys.readouterr().out.strip()

    assert main(["info", "-S", "CCO", "--json"]) == 0
    info_data = json.loads(capsys.readouterr().out)
    assert info_data["canonical_smiles"] == "CCO"
    assert info_data["MolecularWeight"] == pytest.approx(46.069, abs=1e-2)

    # fingerprint & similarity
    assert main(["fp", "-S", "CCO", "-t", "morgan", "--nbits", "64", "--format", "bitstring"]) == 0
    bits = capsys.readouterr().out.strip()
    assert len(bits) == 64 and set(bits) <= {"0", "1"}

    assert main(["sim", "c1ccccc1", "c1ccccc1"]) == 0
    assert float(capsys.readouterr().out.strip()) == pytest.approx(1.0)

    # split CLI
    src = tmp_path / "data.csv"
    src.write_text("smiles,id\nCC,1\nCO,2\nCc1ccccc1,3\nc1ccccc1,4\nC1CC1,5\nC1CCC1,6\n")
    tr, te = tmp_path / "tr.csv", tmp_path / "te.csv"
    assert main(["split", "-f", str(src), "-s", "smiles", "-o", f"{tr},{te}", "-m", "scaffold", "-r", "50,50", "--seed", "7"]) == 0
    assert tr.is_file() and te.is_file()

    # batch compute CLI (TSV)
    tsv_in = tmp_path / "in.tsv"
    tsv_in.write_text("id\tsmiles\n1\tCCO\n2\tc1ccccc1\n")
    tsv_out = tmp_path / "out.tsv"
    assert main(["compute", "-f", str(tsv_in), "-s", "smiles", "-d", "CarbonCount,OxygenCount", "-o", str(tsv_out)]) == 0
    with tsv_out.open(newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert rows == [["id", "smiles", "CarbonCount", "OxygenCount"], ["1", "CCO", "2", "1"], ["2", "c1ccccc1", "6", "0"]]


def test_python_cli_depict_delegation(tmp_path):
    from pycchem.cli import _find_native_cchem, main

    if not _find_native_cchem():
        pytest.skip("Native cchem binary not built")

    csv_file = tmp_path / "mols.csv"
    csv_file.write_text("name,smiles\nethanol,CCO\nbenzene,c1ccccc1\n")
    out_dir = tmp_path / "imgs"
    rc = main(["depict", "-f", str(csv_file), "--smiles-col", "smiles", "--name-col", "name",
               "-o", str(out_dir), "--format", "svg", "-W", "200", "-H", "200"])
    assert rc == 0
    assert (out_dir / "ethanol.svg").is_file()
    assert (out_dir / "benzene.svg").is_file()

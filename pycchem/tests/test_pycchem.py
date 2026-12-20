"""
Tests for pycchem Python bindings
"""

import pytest


def test_version():
    from importlib.metadata import version
    import pycchem
    assert pycchem.__version__ == pycchem.version() == version("pycchem")


def test_canonicalize_simple():
    """Test basic canonicalization."""
    import pycchem

    # Simple molecules
    assert pycchem.canonicalize("C") == "C"
    assert pycchem.canonicalize("CC") == "CC"
    assert pycchem.canonicalize("CCO") == "CCO"
    assert pycchem.canonicalize("OCC") == "CCO"  # Should canonicalize


def test_canonicalize_aromatic():
    """Test aromatic canonicalization."""
    import pycchem

    # Benzene
    result = pycchem.canonicalize("c1ccccc1")
    assert "c" in result.lower()  # Should be aromatic

    # Kekule form should aromatize
    result = pycchem.canonicalize("C1=CC=CC=C1")
    assert "c" in result.lower()


def test_canonicalize_stereo():
    """Test stereochemistry preservation."""
    import pycchem

    # E/Z isomers should be preserved
    e_isomer = pycchem.canonicalize("C/C=C/C")
    z_isomer = pycchem.canonicalize("C/C=C\\C")
    assert e_isomer != z_isomer
    assert pycchem.canonicalize_batch([e_isomer, z_isomer], isomeric=False) == ["CC=CC"] * 2


def test_smiles_file_cli(capsys, tmp_path):
    import pycchem
    from pycchem.cli import main

    source = tmp_path / "input.smi"
    source.write_text("C/C=C\\C\nC\0O\n# comment\nOCC\n", encoding="utf-8-sig")
    assert main(["canonicalize", "-f", str(source), "--no-stereo", "-v"]) == 0
    captured = capsys.readouterr()
    assert captured.out.splitlines() == ["CC=CC", "CCO"]
    assert "NUL" in captured.err
    assert main(["validate", "-f", str(source), "-v"]) == 1
    assert capsys.readouterr().out.splitlines() == ["C/C=C\\C: valid", "C\0O: invalid", "OCC: valid"]
    assert pycchem.canonicalize_batch(["C", "C\0O", "O"]) == ["C", None, "O"]

    source.write_bytes(b"CCO\n\xff\n")
    for command in ("canonicalize", "validate"):
        assert main([command, "-f", str(source)]) == 1
        assert "Error reading file" in capsys.readouterr().err


def test_validate():
    """Test SMILES validation."""
    import pycchem

    assert pycchem.validate("CCO") is True
    assert pycchem.validate("c1ccccc1") is True
    assert pycchem.validate("") is False
    assert pycchem.validate("XYZ") is False


def test_are_equivalent():
    """Test molecule equivalence checking."""
    import pycchem

    assert pycchem.are_equivalent("CCO", "OCC") is True
    assert pycchem.are_equivalent("CCO", "CCC") is False
    assert pycchem.are_equivalent("c1ccccc1", "C1=CC=CC=C1") is True
    assert pycchem.are_equivalent("F/C=C/Cl", "Cl/C=C/F")
    assert not pycchem.are_equivalent("F/C=C/Cl", "Cl/C=C\\F")


def test_sanitize_unsalt():
    """Test salt removal."""
    import pycchem

    # Remove sodium
    result = pycchem.sanitize("[Na+].CCO", operations=["unsalt"])
    assert "Na" not in result
    assert "C" in result


def test_sanitize_neutralize():
    """Test charge neutralization."""
    import pycchem

    # Neutralize carboxylate
    result = pycchem.sanitize("CC(=O)[O-]", operations=["neutralize"])
    assert pycchem.are_equivalent(result, "CC(=O)O")


def test_sanitize_complete():
    """Test complete sanitization."""
    import pycchem

    result = pycchem.sanitize("[Na+].CC(=O)[O-]")
    assert "Na" not in result


def test_molecule_class():
    """Test Molecule class."""
    import pycchem

    mol = pycchem.Molecule("CCO")
    assert mol.smiles == "CCO"
    assert mol.canonical_smiles == "CCO"
    assert str(mol) == "CCO"


def test_shallow_copy_keeps_native_molecule_alive():
    import copy
    import gc
    import pycchem

    original = pycchem.Molecule("OCC")
    duplicate = copy.copy(original)
    del original
    gc.collect()
    assert duplicate.canonical_smiles == "CCO"
    assert duplicate.descriptor("CarbonCount") == 2


def test_molecule_descriptors():
    """Test descriptor computation."""
    import pycchem

    mol = pycchem.Molecule("CCO")
    descs = mol.descriptors()

    assert descs["MolecularWeight"] == pytest.approx(46.069)
    assert descs["WCLogP"] == pytest.approx(-0.0014)
    assert mol.descriptors(["CarbonCount", "OxygenCount"]) == {"CarbonCount": 2, "OxygenCount": 1}
    descs["CarbonCount"] = 100
    assert mol.descriptors()["CarbonCount"] == 2


def test_compute_descriptor():
    import pycchem
    mol = pycchem.Molecule("CCO")
    assert mol.descriptor("CarbonCount") == 2
    assert mol.descriptor("carboncount") == 2
    with pytest.raises(pycchem.CChemError):
        mol.descriptor("does_not_exist")
    assert mol.descriptors(["unknown", "TPSA"]) == {"unknown": None, "TPSA": 20.23}
    assert mol.descriptors([]) == {}
    with pytest.raises(TypeError):
        mol.descriptors("TPSA")


def test_list_descriptors():
    """Test listing descriptors."""
    import pycchem

    names = pycchem.list_descriptors()
    assert len(names) > 1600
    assert len(set(map(str.lower, names))) == len(names)
    assert all(isinstance(n, str) for n in names)


def test_canonicalize_batch():
    """Test batch canonicalization."""
    import pycchem

    smiles_list = ["CCO", "c1ccccc1", "CC(=O)O"]
    results = pycchem.canonicalize_batch(smiles_list)

    assert len(results) == 3
    assert all(r is not None for r in results)


def test_error_handling():
    """Test error handling."""
    import pycchem
    from pycchem import ParseError

    with pytest.raises((ParseError, pycchem.CChemError)):
        pycchem.canonicalize("invalid_smiles_xyz123")


def test_compute_cli(capsys, tmp_path):
    import csv
    import pycchem
    from pycchem.cli import main
    args = ["compute", "-S", "CCO", "-d"]
    assert main(args + ["ExactMass,CarbonCount"]) == 0
    assert capsys.readouterr().out.splitlines() == ["ExactMass: 46.041864812", "CarbonCount: 2"]
    dest = tmp_path / "descriptors.csv"
    assert main(args + ["WCLogP,TPSA", "-o", str(dest)]) == 0
    with dest.open(newline="") as f:
        rows = list(csv.reader(f))
    assert rows[0] == ["descriptor", "value"]
    assert [row[0] for row in rows[1:]] == ["WCLogP", "TPSA"]
    assert float(rows[1][1]) == pycchem.Molecule("CCO").descriptor("WCLogP")
    assert main(args + ["typo"]) != 0
    assert "typo" in capsys.readouterr().err


def test_molecule_repr():
    """Test molecule string representation."""
    import pycchem

    mol = pycchem.Molecule("CCO")
    assert "CCO" in repr(mol)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])

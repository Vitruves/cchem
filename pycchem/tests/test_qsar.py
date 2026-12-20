"""Public API regressions. Native tests also run without the QSAR extra."""

import math
from concurrent.futures import ThreadPoolExecutor

import pytest

from pycchem import Molecule, ParseError, canonicalize, list_descriptors

PREDICTORS = ("ccLogP", "ccLogD74", "CLogS")


@pytest.fixture(scope="module")
def qsar():
    pytest.importorskip("numpy")
    pytest.importorskip("scipy")
    from pycchem import qsar
    return qsar


def test_native_fingerprint():
    benzene = Molecule("c1ccccc1")
    for radius in (0, 1, 2, 8):
        counts = benzene.circular_fingerprint(radius)
        assert sorted(counts.values()) == [6] * (radius + 1)
        assert all(isinstance(k, int) and 0 <= k < 2**64 for k in counts)
        assert counts == Molecule("C1=CC=CC=C1").circular_fingerprint(radius)
    assert Molecule("[H]").circular_fingerprint() == {}
    assert Molecule("C[NH3+]").circular_fingerprint() != Molecule("CN").circular_fingerprint()
    for radius in (2.0, False, "2"):
        with pytest.raises(TypeError):
            benzene.circular_fingerprint(radius)
    for radius in (-1, 9):
        with pytest.raises(ValueError):
            benzene.circular_fingerprint(radius)


def test_native_pharmacophore():
    ethanol = Molecule("CCO")
    assert ethanol.pharmacophore_fingerprint(0) == {16: 1, 0: 1, 3: 1}
    assert Molecule("[H]").pharmacophore_fingerprint() == {}
    assert Molecule("c1ccccc1").pharmacophore_fingerprint(0) == {64: 6}
    assert Molecule("FCCl").pharmacophore_fingerprint(0) == {32: 2, 16: 1}
    assert Molecule("C[N+](=O)[O-]").pharmacophore_fingerprint(0) == {0: 2, 2: 2}
    for radius in (1, 2, 8):
        counts = ethanol.pharmacophore_fingerprint(radius)
        assert sum(counts.values()) == 3 * (radius + 1)
        assert counts == Molecule("[H]OCC").pharmacophore_fingerprint(radius)
    with pytest.raises(ValueError):
        ethanol.pharmacophore_fingerprint(9)
    with pytest.raises(TypeError):
        ethanol.pharmacophore_fingerprint(False)


@pytest.mark.parametrize("smi", [
    "c1ccccc1", "c1ccncc1", "c1ccc2[nH]ccc2c1", "[cH-]1cccc1", "O=c1cccc[nH]1",
    "c1ccc2ccccc2c1", "c1ccc(-c2ccccc2)cc1", "O=[p+]1oc2ccccc2c2ccccc21",
    "C[s+]1cccc1", "O[s+]1nccn1", "c1cc[o+]cc1", "[sH+]1cccc1",
])
def test_kekule_round_trip(smi):
    kekule = canonicalize(smi, kekulize=True)
    assert "=" in kekule and not set("cnops").intersection(kekule)
    a, b = Molecule(smi), Molecule(kekule)
    assert a.circular_fingerprint() == b.circular_fingerprint()
    assert a.pharmacophore_fingerprint() == b.pharmacophore_fingerprint()
    columns = ("AromaticRingCount", "ExactMass", "WCLogP", "HBondDonorCount", "TPSA")
    assert a.descriptors(columns) == pytest.approx(b.descriptors(columns))


def test_native_validation():
    with pytest.raises(ValueError, match="NUL"):
        Molecule("C\0O")
    for bad in ("CCO sample", "CCé", "C=", "C(C)(C)(C)(C)C", "c1cccc1"):
        with pytest.raises(ParseError):
            Molecule(bad)
    m = Molecule("CCO")
    assert m.descriptors(["CarbonCount", "unknown", "CarbonCount"]) == {
        "CarbonCount": 2, "unknown": None
    }
    with pytest.raises(ValueError, match="NUL"):
        m.descriptors(["CarbonCount\0ignore"])


def test_prediction_domain():
    for s in ("[Na+].CC(=O)[O-]", "C.C", "N", "[13CH4]", "[CH3]", "C[SiH3]", "C" * 101,
              "[c]1ccccc1", "[n+]1ccccc1", "C[S]", "C[P]", "C[PH]", "C[P+](C)C", "C[O]"):
        assert all(math.isnan(x) for x in Molecule(s).descriptors(PREDICTORS).values())
    for s in ("[cH-]1cccc1", "C[S-]", "C[S+](C)C", "O=[p+]1oc2ccccc2c2ccccc21",
              "C[I](C)C", "[C-]#[O+]"):
        assert all(math.isfinite(Molecule(s).descriptor(k)) for k in ("ccLogD74", "CLogS")), s
    charged = Molecule("C[NH3+]").descriptors(PREDICTORS)
    assert math.isnan(charged["ccLogP"])
    assert all(math.isfinite(charged[k]) for k in ("ccLogD74", "CLogS"))


def test_threads_and_column_order():
    names = ("TPSA", "AromaticRingCount", *PREDICTORS, "BCUTc_hi1", "Chi2v", "PEOE_VSA8",
             "Pharm2D_AL_2", "Pharm2D_DA_2", "MLFER_A")
    inputs = ["CCO", "CC(=O)N", "C1CCC1", "c1ccccc1", "CNC(=O)OC"] * 16
    expected = {s: {k: Molecule(s).descriptor(k) for k in names} for s in set(inputs)}

    def compute(i):
        return Molecule(inputs[i]).descriptors(names if i % 2 else names[::-1])

    with ThreadPoolExecutor(max_workers=4) as pool:
        for s, row in zip(inputs, pool.map(compute, range(len(inputs)))):
            assert row == pytest.approx(expected[s], abs=1e-10)


def test_profile_and_invariance(qsar):
    import numpy as np
    assert len(set(qsar.COLUMNS)) == len(qsar.COLUMNS) == 216
    assert set(qsar.COLUMNS) <= set(list_descriptors())
    assert set(qsar.COLUMNS).isdisjoint(PREDICTORS)
    assert qsar.COLUMNS[0] == "WCLogP"
    assert len(set(qsar.PHARMACOLOGY)) == len(qsar.PHARMACOLOGY) == 502
    assert set(qsar.PHARM2D) == {k for k in list_descriptors() if k.startswith("Pharm2D_")}
    assert qsar.PHARMACOLOGY == qsar.COLUMNS + qsar.MLFER + qsar.PHARM2D
    for pair in (
        ("CCO", "[H]OC([H])([H])C([H])([H])[H]"),
        ("OC(=O)c1ccccc1", "C1=CC=CC=C1C(=O)O"),
        ("N[C@H](C)CO", "N[C@@H](C)CO"),
        ("C/C=C/C", "C/C=C\\C"),
        ("O=[N+]([O-])c1ccccc1", "N(=O)(=O)c1ccccc1"),
    ):
        x, fp = qsar.featurize(iter(pair), qsar.COLUMNS + PREDICTORS)
        assert x.shape == (2, 219) and x.dtype == np.float64
        np.testing.assert_allclose(x[0], x[1], rtol=1e-9, atol=1e-9)
        assert fp[0] == fp[1]
        x, fp = qsar.featurize(pair, qsar.PHARMACOLOGY, fingerprint="pharmacophore")
        assert x.shape == (2, 502)
        np.testing.assert_allclose(x[0], x[1], rtol=1e-9, atol=1e-9)
        assert fp[0] == fp[1] == Molecule(pair[0]).pharmacophore_fingerprint()


def test_featurize_errors(qsar):
    for smiles, columns, error in (
        ([], ["TPSA"], "At least one"),
        (["C"], [], "At least one"),
        (["C"], ["TPSA", "TPSA"], "Duplicate"),
        (["C"], ["missing"], "Unknown"),
        (["CC", "C1CC"], ["TPSA"], "row 1"),
        (["C", "C\0"], ["TPSA"], "row 1"),
        (["C", "C.C"], ["ccLogP"], "Nonfinite ccLogP on row 1"),
    ):
        with pytest.raises(ValueError, match=error):
            qsar.featurize(smiles, columns)
    with pytest.raises(TypeError):
        qsar.featurize("CCO")
    with pytest.raises(ValueError, match="fingerprint"):
        qsar.featurize(["C"], fingerprint="both")
    with pytest.raises(ValueError, match="fingerprint"):
        qsar.QSARModel(fingerprint="missing")


def test_sparse_vocabulary(qsar):
    import numpy as np
    # Distinct uint64 identifiers that would coincide after folding.
    large = 2**64 - 1
    fp = [{large: 3, 7: 1}, {}, {large - 2048: 2}]
    x = qsar.count_matrix(fp)
    assert x.format == "csr"
    np.testing.assert_array_equal(x.toarray(), [[1, 0, 3], [0, 0, 0], [0, 2, 0]])
    np.testing.assert_array_equal(qsar.count_matrix(fp, [large, 7]).toarray(),
                                  [[3, 1], [0, 0], [0, 0]])
    with pytest.raises(ValueError, match="Duplicate"):
        qsar.count_matrix(fp, [7, 7])


@pytest.mark.parametrize("weight", [0.0, 0.5, 1.0])
@pytest.mark.parametrize("fingerprint", ["circular", "pharmacophore", "both"])
def test_kernel_against_dense_reference(qsar, weight, fingerprint):
    import numpy as np
    train = ["CCC", "CCO", "c1ccccc1", "CC(=O)O", "CC(C)C"]
    query = ["CCCl", "OCC", "CC[NH3+]"]
    n = len(train)
    y = np.array([[1.1, 1], [-0.2, 0], [2.4, 1], [0.1, 0], [1.4, 1]])
    columns = qsar.COLUMNS if fingerprint == "circular" else qsar.PHARMACOLOGY
    x, _ = qsar.featurize(train + query, columns)
    dev = x[:n].std(0)
    z = x[:, dev > 1e-8] / dev[dev > 1e-8]
    d = ((z[:, None, :] - z[None, :n, :]) ** 2).sum(2)
    rbf = np.exp(-d / np.median(d[:n]))

    # Use the union, including Cl and other environments absent from train.
    similarity = np.zeros_like(d)
    kinds = ("circular", "pharmacophore") if fingerprint == "both" else (fingerprint,)
    for kind in kinds:
        fp = [getattr(Molecule(s), kind + "_fingerprint")() for s in train + query]
        ids = sorted(set().union(*fp))
        counts = np.array([[row.get(k, 0) for k in ids] for row in fp])
        for a in (counts, (counts > 0).astype(int)):
            dot = a @ a[:n].T
            norm = (a * a).sum(1)
            similarity += 0.5 / len(kinds) * dot / (norm[:, None] + norm[None, :n] - dot)
    kernel = (1 - weight) * rbf + weight * similarity
    coef = np.linalg.solve(kernel[:n] + 0.1 * np.eye(n), y - y.mean(0))
    expected = kernel[n:] @ coef + y.mean(0)

    model = qsar.QSARModel(fingerprint_weight=weight, columns=columns, fingerprint=fingerprint).fit(train, y)
    prediction, nearest = model.predict(query, return_similarity=True)
    np.testing.assert_allclose(prediction, expected, atol=1e-10)
    np.testing.assert_allclose(nearest, similarity[n:].max(1), atol=1e-12)
    assert nearest[1] == pytest.approx(1.0)
    assert 0 < nearest[0] < 1
    one = model.fit(train, y[:, 0]).predict(query)
    assert one.shape == (len(query),)
    np.testing.assert_allclose(one, expected[:, 0], atol=1e-10)


def test_model_input_and_constant_features(qsar):
    import numpy as np
    for args in ({"alpha": 0}, {"alpha": np.nan}, {"fingerprint_weight": 1.01}):
        with pytest.raises(ValueError):
            qsar.QSARModel(**args)
    model = qsar.QSARModel()
    with pytest.raises(ValueError, match="fit"):
        model.predict(["C"])
    for y in (0, [], [1], [0, np.inf], [np.nan, 0], [[], []], [[[1]], [[2]]]):
        with pytest.raises(ValueError, match="target"):
            model.fit(["C", "CC"], y)
    result = model.fit(["CC", "CC"], [1, 3]).predict(["CC", "CO"])
    np.testing.assert_allclose(result, [2, 2])


def test_mlfer_columns(qsar):
    import numpy as np
    names = list(qsar.MLFER)
    assert len(set(names)) == 6 and set(names).isdisjoint(qsar.COLUMNS)
    training = ["CCO", "CCOC", "CN", "c1ccccc1"]
    y = [0.1, 0.7, 0.2, 1.1]
    x, _ = qsar.featurize(training, columns=names)
    np.testing.assert_array_equal(x[0], [0.348, 0.385, 0.375, 0.449, 0.205, 1.622])
    model = qsar.QSARModel(columns=names, fingerprint_weight=0).fit(training, y)
    names.clear()
    observed = model.predict(["OCC", "CCO", "CCN"])
    assert np.isfinite(observed).all()
    assert observed[0] == pytest.approx(observed[1])
    assert observed[0] != pytest.approx(observed[2])
    with pytest.raises(TypeError):
        qsar.QSARModel(columns="MLFER_A")
    with pytest.raises(ValueError, match="Duplicate"):
        qsar.QSARModel(columns=["MLFER_A"] * 2).fit(training, y)


def test_wave_and_autocorr2d_fingerprints(qsar):
    import numpy as np
    a, b = Molecule("CC(=O)Oc1ccccc1C(=O)O"), Molecule("O=C(O)c1ccccc1OC(=O)C")
    wa, wb = a.wave_fingerprint(), b.wave_fingerprint()
    aa, ab = a.autocorr2d_fingerprint(), b.autocorr2d_fingerprint()
    assert len(wa) == 1024 and len(aa) == 310
    np.testing.assert_allclose(wa, wb, atol=1e-4)
    np.testing.assert_allclose(aa, ab, atol=1e-4)

    # Custom WaveFP dimensions and validation
    assert len(a.wave_fingerprint(radius=2, channels=64)) == 384
    with pytest.raises(ValueError):
        a.wave_fingerprint(radius=5)
    with pytest.raises(ValueError):
        a.wave_fingerprint(channels=96)
    with pytest.raises(TypeError):
        a.wave_fingerprint(radius=True)

    # Explicit H & Kekule invariance
    for s1, s2 in (("CCO", "[H]OC([H])([H])C([H])([H])[H]"), ("c1ccccc1", "C1=CC=CC=C1")):
        np.testing.assert_allclose(Molecule(s1).wave_fingerprint(), Molecule(s2).wave_fingerprint(), atol=1e-4)
        np.testing.assert_allclose(Molecule(s1).autocorr2d_fingerprint(), Molecule(s2).autocorr2d_fingerprint(), atol=1e-4)

    # Matrix helpers & QSARModel integration
    train = ["CCC", "CCO", "c1ccccc1", "CC(=O)O", "CC(C)C", "Clc1ccccc1"]
    query = ["CCCl", "OCC", "Brc1ccccc1"]
    y = np.array([1.1, -0.2, 2.4, 0.1, 1.4, 2.9])
    W = qsar.wave_matrix(train, radius=2, channels=64)
    A = qsar.autocorr2d_matrix(train)
    assert W.shape == (6, 384) and np.isfinite(W).all()
    assert A.shape == (6, 310) and np.isfinite(A).all()

    for fp in ("wave", "autocorr2d", "wave+autocorr2d", "wave+circular", "autocorr2d+circular"):
        model = qsar.QSARModel(fingerprint_weight=1.0, fingerprint=fp).fit(train, y)
        preds, sim = model.predict(query, return_similarity=True)
        assert preds.shape == (3,) and np.isfinite(preds).all()
        assert sim.shape == (3,) and np.isfinite(sim).all()
        assert sim[1] == pytest.approx(1.0, abs=1e-5)


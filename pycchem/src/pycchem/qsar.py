"""QSAR with native 2D structures. Install with the optional [qsar] extra.

The default feature set contains no fitted predictions or SMILES text
statistics. The models are meant for small and medium-sized data sets.
"""
from __future__ import annotations

from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.sparse import csr_matrix

from . import CChemError, Molecule, list_descriptors

__all__ = [
    "COLUMNS", "MLFER", "PHARM2D", "PHARMACOLOGY",
    "featurize", "count_matrix", "wave_matrix", "autocorr2d_matrix", "QSARModel",
]


def _numbered(prefix, n):
    return [f"{prefix}{i}" for i in range(1, n + 1)]


# The first column is also the fixed, analytical baseline for logP.
CORE = """WCLogP MolarRefractivity MolecularWeight TPSA ClassicalTPSA
HeavyAtomCount HydrogenCount HBondDonorCount HBondAcceptorCount
RotatableBondCount FractionCSP3 RingCount AromaticRingCount HeterocyclicRingCount
SaturatedRingCount AromaticAtomCount AromaticBondCount SingleBondCount DoubleBondCount
BalabanJ WienerIndex LabuteASA HallKierAlpha Chi0 Chi1 Kappa1 Kappa2 Kappa3
Chi0v Chi1v Chi2v Chi3v Chi4v MaxEState MinEState MaxPartialCharge MinPartialCharge""".split()
VSA = (_numbered("SlogP_VSA", 12) + _numbered("SMR_VSA", 10) +
       _numbered("PEOE_VSA", 14) + _numbered("EState_VSA", 11) + _numbered("VSA_EState", 10))
GROUPS = """NitrogenCount OxygenCount AromaticNitrogenCount AromaticCarbonCount
AliphaticRingCount AromaticHeterocycleCount HalogenCount MethylCount MethyleneCount
HydroxylCount PhenylCount EtherCount CarbonylCount CarboxylCount EsterCount AmideCount
SulfonamideCount SulfoneCount NitrileCount NitroCount UreaCount ThiolCount KetoneCount
PrimaryAmineCount SecondaryAmineCount TertiaryAmineCount GuanidineCount AmidineCount
StronglyAcidicCount ModeratelyAcidicCount WeaklyAcidicCount StronglyBasicCount
ModeratelyBasicCount WeaklyBasicCount TotalAcidicFunctions TotalBasicFunctions
MeanAcidicPotential MeanBasicPotential NetCharge""".split()
TOPOLOGY = """MolecularDiameter MeanPathLength EState_Sum_C EState_Sum_N EState_Sum_O
EState_Sum_S EState_Avg_C EState_Avg_N EState_Avg_O EState_Std EState_AbsSum
MeanAbsCharge ChargeVariance ChargeSeparation TotalPositiveCharge TotalNegativeCharge
AP_HeteroTotal""".split() + [
    f"AP_{pair}{i}" for pair in ("CC", "CN", "CO", "NN", "OO", "NO") for i in range(1, 5)
]
COLUMNS = tuple(CORE + VSA + _numbered("MQN", 42) + GROUPS + TOPOLOGY)
MLFER = ("MLFER_A", "MLFER_BH", "MLFER_BO", "MLFER_S", "MLFER_E", "MLFER_L")
PHARM2D = tuple(f"Pharm2D_{a}{b}_{d}" for a, b in combinations_with_replacement("DAPNLXR", 2)
                for d in range(1, 11))
PHARMACOLOGY = COLUMNS + MLFER + PHARM2D
_FINGERPRINTS = {"circular": Molecule.circular_fingerprint,
                 "pharmacophore": Molecule.pharmacophore_fingerprint}
_DENSE_FINGERPRINTS = ("wave", "autocorr2d")
_MODEL_FINGERPRINTS = {
    "circular": ("circular",),
    "pharmacophore": ("pharmacophore",),
    "both": ("circular", "pharmacophore"),
    "wave": ("wave",),
    "autocorr2d": ("autocorr2d",),
    "wave+autocorr2d": ("wave", "autocorr2d"),
    "wave+circular": ("wave", "circular"),
    "autocorr2d+circular": ("autocorr2d", "circular"),
}


def wave_matrix(smiles, radius=3, channels=128):
    """Return an (N, (radius + 1) * 2 * channels) float64 WaveFP matrix."""
    if isinstance(smiles, (str, bytes)):
        raise TypeError("Pass a sequence of SMILES")
    smiles = list(smiles)
    if not smiles:
        raise ValueError("At least one molecule is required")
    dim = (radius + 1) * 2 * channels
    out = np.empty((len(smiles), dim), dtype=np.float64)
    for i, smi in enumerate(smiles):
        try:
            out[i] = Molecule(smi).wave_fingerprint(radius=radius, channels=channels)
        except (CChemError, ValueError, TypeError) as exc:
            raise ValueError(f"Cannot featurize row {i}: {exc}") from exc
    return out


def autocorr2d_matrix(smiles):
    """Return an (N, 310) float64 bit-parallel 2D autocorrelation matrix."""
    if isinstance(smiles, (str, bytes)):
        raise TypeError("Pass a sequence of SMILES")
    smiles = list(smiles)
    if not smiles:
        raise ValueError("At least one molecule is required")
    out = np.empty((len(smiles), 310), dtype=np.float64)
    for i, smi in enumerate(smiles):
        try:
            out[i] = Molecule(smi).autocorr2d_fingerprint()
        except (CChemError, ValueError, TypeError) as exc:
            raise ValueError(f"Cannot featurize row {i}: {exc}") from exc
    return out


def featurize(smiles, columns=COLUMNS, radius=2, *, fingerprint="circular"):
    """Return a float64 descriptor matrix and a list of fingerprint counts.

    Each row corresponds to one input SMILES, in the same order. No row
    is silently dropped. Use PHARMACOLOGY to include Abraham parameters
    and site pairs. Set fingerprint="pharmacophore" for role environments.
    """
    if fingerprint not in _FINGERPRINTS:
        raise ValueError("fingerprint must be 'circular' or 'pharmacophore'")
    x, (counts,) = _featurize(smiles, columns, radius, (_FINGERPRINTS[fingerprint],))
    return x, counts


def _featurize(smiles, columns, radius, methods):
    if isinstance(smiles, (str, bytes)) or isinstance(columns, str):
        raise TypeError("Pass a sequence of SMILES and a sequence of column names")
    smiles, columns = list(smiles), tuple(columns)
    if not smiles or not columns:
        raise ValueError("At least one molecule and one descriptor are required")
    if len(set(columns)) != len(columns):
        raise ValueError("Duplicate descriptor name")
    unknown = set(columns) - set(list_descriptors())
    if unknown:
        raise ValueError(f"Unknown descriptors: {sorted(unknown)}")
    x = np.empty((len(smiles), len(columns)), dtype=np.float64)
    fingerprints = tuple([] for _ in methods)
    for i, smi in enumerate(smiles):
        try:
            mol = Molecule(smi)
            values = mol.descriptors(columns)
            x[i] = [values[name] for name in columns]
            for counts, method in zip(fingerprints, methods):
                counts.append(method(mol, radius))
        except (CChemError, ValueError, TypeError) as exc:
            raise ValueError(f"Cannot featurize row {i}: {exc}") from exc
    if not np.isfinite(x).all():
        i, j = np.argwhere(~np.isfinite(x))[0]
        raise ValueError(f"Nonfinite {columns[j]} on row {i}")
    return x, fingerprints


def count_matrix(fingerprints, vocabulary=None):
    """Convert sparse counts to CSR. Columns follow vocabulary or sorted IDs.

    Pass the same training vocabulary to transform new molecules.
    Identifiers outside that vocabulary are skipped.
    """
    fingerprints = list(fingerprints)
    if vocabulary is None:
        vocabulary = sorted({key for row in fingerprints for key in row})
    cols = {}
    for i, key in enumerate(vocabulary):
        if key in cols:
            raise ValueError("Duplicate fingerprint identifier")
        cols[key] = i
    indptr, indices, values = [0], [], []
    for row in fingerprints:
        for key, count in row.items():
            if key in cols:
                indices.append(cols[key])
                values.append(count)
        indptr.append(len(values))
    return csr_matrix((values, indices, indptr), shape=(len(fingerprints), len(cols)),
                      dtype=np.float64)


def _squared_distances(x, reference):
    result = x @ reference.T
    result *= -2
    result += np.sum(x * x, axis=1)[:, None]
    result += np.sum(reference * reference, axis=1)[None, :]
    return np.maximum(result, 0, out=result)


def _tanimoto(query, reference):
    """Average of count and presence Tanimoto similarities.

    The union aligns exact identifiers. New environments must contribute
    to the query norm even when none occurs in the training data.
    """
    same = query is reference
    counts = count_matrix(query if same else query + reference)
    left = counts if same else counts[:len(query)]
    right = counts if same else counts[len(query):]
    similarities = None
    for _ in range(2):
        dot = (left @ right.T).toarray()
        norm = np.asarray(left.multiply(left).sum(axis=1))
        other = np.asarray(right.multiply(right).sum(axis=1))
        dot /= np.maximum(norm + other.T - dot, 1)
        if similarities is None:
            similarities = dot
        else:
            similarities += dot
        left.data.fill(1)
        right.data.fill(1)
    return similarities * 0.5


def _similarity(query, reference):
    # Keep the identifier spaces separate and give each representation
    # equal weight regardless of the size of its vocabulary.
    result = _tanimoto(query[0], reference[0])
    for left, right in zip(query[1:], reference[1:]):
        result += _tanimoto(left, right)
    if len(query) > 1:
        result /= len(query)
    return result


class QSARModel:
    """Kernel ridge regression on native descriptors and molecular fingerprints.

    Standardization and the median squared RBF distance are fitted on
    training molecules alone. The default kernel is the mean of the RBF
    and fingerprint similarities. A binary target yields ranking scores,
    not calibrated probabilities. Memory is quadratic in the training size.
    Pass columns=MLFER or columns=COLUMNS + MLFER to use Abraham parameters.
    PHARMACOLOGY also includes 280 pharmacophore pairs. Supported fingerprint
    modes: 'circular', 'pharmacophore', 'both', 'wave', 'autocorr2d',
    'wave+autocorr2d', 'wave+circular', and 'autocorr2d+circular'.
    """

    def __init__(self, alpha=0.1, fingerprint_weight=0.5, *, columns=COLUMNS, fingerprint="circular"):
        if not np.isfinite(alpha) or alpha <= 0:
            raise ValueError("alpha must be finite and positive")
        if not 0 <= fingerprint_weight <= 1:
            raise ValueError("fingerprint_weight must be between zero and one")
        if isinstance(columns, (str, bytes)):
            raise TypeError("Pass a sequence of descriptor names")
        if fingerprint not in _MODEL_FINGERPRINTS:
            raise ValueError(f"Unsupported fingerprint: {fingerprint!r}")
        self.fingerprint = fingerprint
        self.columns = tuple(columns)
        self.alpha = float(alpha)
        self.fingerprint_weight = float(fingerprint_weight)

    @staticmethod
    def _fit_rbf_block(x):
        dev = x.std(axis=0)
        keep = dev > 1e-8
        if not keep.any():
            return keep, np.zeros(0), np.ones(0), np.zeros((len(x), 0)), 1.0, np.ones((len(x), len(x)))
        center = x[:, keep].mean(axis=0)
        scaled = (x[:, keep] - center) / dev[keep]
        d = _squared_distances(scaled, scaled)
        width = max(float(np.median(d)), 1e-8)
        d /= -width
        np.exp(d, out=d)
        return keep, center, dev[keep], scaled, width, d

    @staticmethod
    def _eval_rbf_block(x, state):
        keep, center, dev, ref_scaled, width = state
        if not keep.any():
            return np.ones((len(x), len(ref_scaled)))
        scaled = (x[:, keep] - center) / dev
        d = _squared_distances(scaled, ref_scaled)
        d /= -width
        np.exp(d, out=d)
        return d

    def _extract_all(self, smiles, columns, need_descriptors):
        if isinstance(smiles, (str, bytes)):
            raise TypeError("Pass a sequence of SMILES")
        smiles = list(smiles)
        if not smiles:
            raise ValueError("At least one molecule is required")
        parts = _MODEL_FINGERPRINTS[self.fingerprint]
        sparse_kinds = tuple(k for k in parts if k in _FINGERPRINTS)
        dense_kinds = tuple(k for k in parts if k in _DENSE_FINGERPRINTS)

        x = None
        if need_descriptors:
            if not columns:
                raise ValueError("At least one molecule and one descriptor are required")
            if len(set(columns)) != len(columns):
                raise ValueError("Duplicate descriptor name")
            unknown = set(columns) - set(list_descriptors())
            if unknown:
                raise ValueError(f"Unknown descriptors: {sorted(unknown)}")
            x = np.empty((len(smiles), len(columns)), dtype=np.float64)

        sparse_fps = {k: [] for k in sparse_kinds}
        dense_fps = {
            k: np.empty((len(smiles), 1024 if k == "wave" else 310), dtype=np.float64)
            for k in dense_kinds
        }
        for i, smi in enumerate(smiles):
            try:
                mol = Molecule(smi)
                if need_descriptors:
                    values = mol.descriptors(columns)
                    x[i] = [values[name] for name in columns]
                for k in sparse_kinds:
                    sparse_fps[k].append(_FINGERPRINTS[k](mol, 2))
                for k in dense_kinds:
                    dense_fps[k][i] = (mol.wave_fingerprint() if k == "wave"
                                       else mol.autocorr2d_fingerprint())
            except (CChemError, ValueError, TypeError) as exc:
                raise ValueError(f"Cannot featurize row {i}: {exc}") from exc
        if need_descriptors and not np.isfinite(x).all():
            i, j = np.argwhere(~np.isfinite(x))[0]
            raise ValueError(f"Nonfinite {columns[j]} on row {i}")
        return len(smiles), x, sparse_fps, dense_fps

    def fit(self, smiles, y):
        """Fit one or more endpoints from a vector or row-aligned 2D array."""
        weight = self.fingerprint_weight
        need_desc = weight < 1 or self.fingerprint in ("circular", "pharmacophore", "both")
        n, x, sparse_fps, dense_fps = self._extract_all(smiles, self.columns, need_desc)
        y = np.asarray(y, dtype=np.float64)
        if y.ndim not in (1, 2) or len(y) != n or not y.size or not np.isfinite(y).all():
            raise ValueError("Provide one finite target row per SMILES")

        parts = _MODEL_FINGERPRINTS[self.fingerprint]
        fp_kernel = np.zeros((n, n), dtype=np.float64)
        dense_states = {}
        for k in parts:
            if k in _FINGERPRINTS:
                fp_kernel += _tanimoto(sparse_fps[k], sparse_fps[k])
            else:
                keep, center, dev, scaled, width, kb = self._fit_rbf_block(dense_fps[k])
                dense_states[k] = (keep, center, dev, scaled, width)
                fp_kernel += kb
        fp_kernel /= len(parts)

        if weight < 1:
            keep, center, dev, scaled, width, desc_kernel = self._fit_rbf_block(x)
            desc_state = (keep, center, dev, scaled, width)
            kernel = (1 - weight) * desc_kernel + weight * fp_kernel if weight else desc_kernel
        else:
            desc_state = None
            kernel = fp_kernel

        kernel.flat[::n + 1] += self.alpha
        baseline = y.mean(axis=0)
        coef = cho_solve(cho_factor(kernel, overwrite_a=True), y - baseline)
        self._desc_state = desc_state
        self._sparse_fps = sparse_fps
        self._dense_states = dense_states
        self._columns = self.columns
        self._parts = parts
        self._weight, self._baseline, self._coef = weight, baseline, coef
        return self

    def predict(self, smiles, *, return_similarity=False):
        """Predict in input order. Optionally also return the highest
        fingerprint similarity to any training structure per query.
        Similarity describes structural proximity, not predictive confidence.
        """
        if not hasattr(self, "_coef"):
            raise ValueError("Call fit before predict")
        weight = self._weight
        need_desc = weight < 1
        n_q, x, sparse_fps, dense_fps = self._extract_all(smiles, self._columns, need_desc)
        similarity = None
        if weight or return_similarity:
            parts = self._parts
            n_tr = len(self._coef)
            similarity = np.zeros((n_q, n_tr), dtype=np.float64)
            for k in parts:
                if k in _FINGERPRINTS:
                    similarity += _tanimoto(sparse_fps[k], self._sparse_fps[k])
                else:
                    similarity += self._eval_rbf_block(dense_fps[k], self._dense_states[k])
            similarity /= len(parts)
        if weight < 1:
            desc_kernel = self._eval_rbf_block(x, self._desc_state)
            kernel = (1 - weight) * desc_kernel + weight * similarity if weight else desc_kernel
        else:
            kernel = similarity
        scores = kernel @ self._coef + self._baseline
        if return_similarity:
            return scores, similarity.max(axis=1)
        return scores

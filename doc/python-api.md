# Python API (`pycchem`)

`pycchem` wraps the compiled C11 `cchem` core via ABI3 CFFI with zero Python-loop chemistry logic and zero external toolkit dependencies.

---

## Core Molecule & Descriptor API

```python
import pycchem

mol = pycchem.Molecule("CN1CCN(CC1)C/2=N/c4ccccc4Nc3sc(C)cc\\23")
print(mol.canonical_smiles)

# Single descriptor
mw = mol.descriptor("MolecularWeight")

# Selected batch (shares one thread-local molecular cache in C)
props = mol.descriptors(["MolecularWeight", "WCLogP", "TPSA", "QED", "MLFER_A", "MLFER_L"])

# All 4,022 registered descriptors
all_props = mol.descriptors()

# List every registered descriptor name
names = pycchem.list_descriptors()
```

---

## Canonicalization, Sanitization & Validation

```python
import pycchem

pycchem.canonicalize("C(C)O")                                # 'CCO'
pycchem.sanitize("[Na+].CC(=O)[O-]", operations="complete")  # 'CC(=O)O'
pycchem.validate("c1ccccc1")                                 # True
pycchem.are_equivalent("CCO", "OCC")                         # True
```

---

## Native Fingerprints in Pure C

`pycchem` exposes four distinct native fingerprint engines compiled in C11:

```python
mol = pycchem.Molecule("CC(=O)Oc1ccccc1C(=O)O")

# 1. Sparse circular Morgan-style environments (radius 0..r -> count dict)
circ = mol.circular_fingerprint(radius=2)

# 2. Sparse pharmacophore-role circular environments (7-role bitmasks)
pharm = mol.pharmacophore_fingerprint(radius=2)

# 3. Continuous WaveFP (Kuramoto harmonic phase-coupled oscillator, float vector)
wave = mol.wave_fingerprint(radius=3, channels=128)

# 4. Bit-parallel 310-float 2D property autocorrelation fingerprint
ac2d = mol.autocorr2d_fingerprint()
```

---

## QSAR Utilities (`pycchem.qsar`)

Install the optional QSAR extra (`pip install "pycchem[qsar]"`) for curated leak-free profiles and NumPy/SciPy helpers:

```python
from pycchem.qsar import COLUMNS, MLFER, PHARM2D, PHARMACOLOGY, featurize, QSARModel

smiles = ["CCO", "CC(=O)N", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"]

# 216-column default leak-free QSAR profile + radius-2 circular fingerprints
X_core, fps = featurize(smiles, columns=COLUMNS)

# 502-column pharmacology profile (COLUMNS + 6 MLFER + 280 Pharm2D pairs)
X_pharm, role_fps = featurize(smiles, columns=PHARMACOLOGY, fingerprint="pharmacophore")
```

For full-spectrum ML modeling (e.g., LightGBM / XGBoost), exclude the embedded fitted models (`ccLogP`, `ccLogD74`, `CLogS`, `GoldenTrianglePass`, `CNS_MPO_Wager`), empirical endpoint equations (`ESOL_LogS`, `BBB_LogBB_Clark`, `CNS_MPO`), and SMILES-text/hash descriptors—see [`benchmarks/qsar/readme_benchmark.py`](../benchmarks/qsar/readme_benchmark.py) for the exact reference exclusion list.

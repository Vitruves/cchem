# pycchem

Python bindings for [cchem](https://github.com/Vitruves/cchem). The C extension parses SMILES, calculates 4,022 descriptors, generates five fingerprints and runs three embedded property estimators. The optional QSAR module fits a model to your own measurements.

## Installation

The core package needs Python 3.9+ and CFFI. The `qsar` extra adds NumPy and SciPy. A source build needs a C11 compiler. From the repository root, run

```bash
python -m pip install './pycchem[qsar]'
```

Omit `[qsar]` for just the native interface. The source distribution bundles all C sources and parameters needed by the extension. Descriptor calculations and fitted model inference require no external chemistry or machine-learning runtime.

## Parse a molecule and calculate descriptors

```python
import pycchem

mol = pycchem.Molecule("OCC")
assert mol.canonical_smiles == "CCO"
assert pycchem.are_equivalent("CCO", "OCC")
print(mol.descriptors(["MolecularWeight", "ExactMass", "TPSA", "CarbonCount"]))
# {'MolecularWeight': 46.069, 'ExactMass': 46.041864812, 'TPSA': 20.23, 'CarbonCount': 2}

print(mol.descriptor("HBondAcceptorCount"))  # 1
print(mol.circular_fingerprint(radius=2))    # {64-bit identifier: count, ...}
print(pycchem.canonicalize("c1ccccc1", kekulize=True))  # C1=CC=CC=C1
```

`Molecule.descriptor(name)` raises `CChemError` for an unknown name. `Molecule.descriptors(names)` calculates selected columns in a single native batch and returns `None` for unknown names. Calling `descriptors()` returns all registered results. Use `pycchem.list_descriptors()` to inspect the available names.

### Composition, mass and charge

```python
from pycchem import Molecule

cols = ["HydrogenCount", "HeavyAtomCount", "TotalBondCount", "NetCharge", "MolecularWeight"]
ion = Molecule("[NH4+]")
expanded = Molecule("[H][N+]([H])([H])[H]")
assert expanded.descriptors(cols) == ion.descriptors(cols)
assert [ion.descriptor(k) for k in cols] == [4, 1, 0, 1, 18.039]
assert ion.descriptor("ExplicitHCount") == 0
assert expanded.descriptor("ExplicitHCount") == 4
```

`AtomCount` is an alias of `HeavyAtomCount`. Both require atomic number greater than one. Deuterium and tritium count as H. A dummy attachment label such as `[3*]` has zero mass and stays in the topology. `FragmentCount` includes all connected components, including isolated protons and dihydrogen. `ComponentCount` counts components after removing H vertices. For `[Ca+2].[Cl-].[Cl-]`, `FormalChargeCount` is 3 and `NetCharge` is 0.

`MolecularWeight` uses average atomic masses for unlabelled atoms. `HeavyAtomMolWt` omits all H. `ExactMass` uses the most abundant isotope and subtracts the net charge times the electron mass. Labelled isotopes use their tabulated masses, with the supplied mass number as a fallback for unknown isotopes. All three masses are in Da.

`TPSA` counts nitrogen and oxygen fragments. `ClassicalTPSA` includes sulfur and phosphorus as well. `WCLogP` and `MolarRefractivity` use the Wildman–Crippen fragment rules. The partial charges are Gasteiger–Marsili estimates. See the [fundamental descriptor audit](https://github.com/Vitruves/cchem/blob/main/benchmarks/qsar/README.md#fundamental-descriptors) for the numerical checks and remaining limitations.

### Chains, functional groups and distances

`LongestAliphaticChain` counts consecutive acyclic sp³ carbons on the longest path. `MaxConjugatedSystemSize` counts atoms joined by conjugated bonds. It gives 0 for ethene, 4 for butadiene and 3 for acetamide. `AmideNHCount` counts neutral donor nitrogens in amides, lactams, thioamides and sulfonamides. An NH₂ group or a nitrogen shared by two carbonyls counts once.

Functional groups, acidic oxygen sites and hydrogen-bond counts recognize both double-bond and charge-separated drawings of sulfinyl, sulfonyl and phosphoryl groups. For example, `CS(=O)(=O)N` and `C[S+2]([O-])([O-])N` each have one sulfonamide, two acceptors and zero acidic oxygens. Formal charge counts, bond orders, TPSA and Wildman–Crippen fragments use the drawing supplied by the caller.

`StereocenterCount` includes potential sites. `ChiralCenterCount` counts assigned tetrahedral sites. The comparison of ligands treats equivalent terminal oxo and anionic oxygen atoms on sulfur or phosphorus alike. An OH group or an isotope label can distinguish the ligands. Thus `COP(=O)([O-])OCC` has zero potential centers and `COP(=O)(O)OCC` has one.

`BasicToAromMinDist` measures the shortest distance in bonds from a candidate basic or cationic nitrogen to any aromatic ring. A ring nitrogen in pyridine gives zero. The same value is used when no connected pair exists. `BasicToAromSpanCount` counts rings whose nearest such nitrogen lies three to seven bonds away. The imino nitrogen represents an amidine or guanidine once. Internal charge separation in nitro groups and N-oxides contributes no cationic site.

`ZwitterionFlag` indicates opposite ionizable sites in the same connected component. Both `NCC(=O)O` and `[NH3+]CC(=O)[O-]` give one. Separate ions in `[NH4+].[O-]C(=O)C` give zero. These structural rules assume no pH. Acid and base class midpoints are heuristic values.

For sulfonamides, `TotalAcidicFunctions` counts each neutral N–H site once. Sulfamide has two such nitrogens. Two sulfonyl groups sharing one NH contribute one site. `SuperBasicCount` covers carbanions other than cyanide, alkoxides, NH₂⁻ and its alkyl derivatives. Adjacent opposite formal charges, as in azides and isocyanides, do not create an extra basic site.

`IMHB_5RingCount` and `IMHB_6RingCount` use the same donor and acceptor sites as `HBondDonorCount` and `HBondAcceptorCount`. They count candidate pairs at distances three and four, respectively. A reciprocal pair counts once and shields both donors. `DonorAcceptorDyadCount` counts mixed donor–acceptor pairs at two or three bonds. `WaterBridgePotentialCount` counts pairs of hydrogen-bonding sites at four or five bonds. These graph motifs do not establish that a hydrogen bond forms in 3D.

`PathCount1` through `PathCount7` and `MPC2` through `MPC8` count simple paths in the hydrogen-suppressed graph. Each path and its reverse count once. `piPCk` takes the natural logarithm of one plus the sum of products of bond orders over paths of length k. Aromatic bonds have order 1.5. Both totals through order eight include the individual vertices at order zero.

`MIC0` through `MIC2` weight the entropy of each structural class by its mean atomic mass. All hydrogens participate. Isotopic labels affect the weight and leave the structural classes unchanged. For example, `[13CH3]C` and `C[13CH3]` give identical values. `BIC0` through `BIC2` use the sum of formal bond orders including H. Aromatic neighbors stay equivalent across Kekulé spellings.

`SandersonMeanEN`, `EffectivePolarizabilityDensity` and both `PaulingBondIonicity` columns include hydrogen. They return NaN if a required atomic constant is missing. The covalent diameter and span ratio use heavy-atom bonds and return NaN for a bond to a dummy attachment point.

### Abraham solute parameters

The six MLFER columns use the [Platts fragment model](https://doi.org/10.1021/ci980339t) in pure C. No extra package or Java runtime is required.

```python
from pycchem import Molecule

names = ["MLFER_A", "MLFER_BH", "MLFER_BO", "MLFER_S", "MLFER_E", "MLFER_L"]
params = Molecule("CCO").descriptors(names)
print([params[k] for k in names])  # [0.348, 0.385, 0.375, 0.449, 0.205, 1.622]
```

A is hydrogen-bond acidity. BH and BO are the two basicity scales B and B₀. S denotes dipolarity/polarizability, E is excess molar refraction in units of 10 cm³/mol and L is log₁₀ of the gas-to-n-hexadecane partition coefficient at 298 K. These are empirical estimates for organic solutes. Use caution with ions, radicals, mixtures and unusual elements. The [validation report](https://github.com/Vitruves/cchem/blob/main/benchmarks/qsar/README.md#abraham-solute-parameters) separates agreement with PaDEL from errors against tabulated solute parameters.

### Pharmacophore features

The 280 `Pharm2D` counts and the pharmacophore fingerprint share seven site definitions. Both are calculated in C. The profile uses the molecule's input charge state. It assumes no pH or 3D conformation.

| Code | Bit | Site |
|---|---:|---|
| D | 1 | Hydrogen-bond donor |
| A | 2 | Hydrogen-bond acceptor |
| P | 4 | Strongly or moderately basic nitrogen, or positively charged N, P or S |
| N | 8 | Oxoacid OH or its conjugate base, or negatively charged N, O or S |
| L | 16 | Neutral nonaromatic carbon with only C, H or halogen neighbors |
| X | 32 | Neutral F, Cl, Br or I attached to carbon |
| R | 64 | Aromatic ring for pairs, aromatic atom for fingerprints |

P and N omit local charge pairs such as nitro and N-oxide groups. They describe candidate sites, with no numerical pKa implied. In `Pharm2D_XY_d`, the two codes follow the order in the table and `d` runs from 1 through 10. Distances count shortest paths in heavy-atom bonds. Distances to rings use the closest ring atom. Disconnected sites, shared atoms at distance zero and paths over ten bonds contribute nothing. A pair of sites with both roles counts once in each applicable column.

```python
from pycchem import Molecule

glycine = Molecule("[NH3+]CC(=O)[O-]")
assert glycine.descriptor("Pharm2D_PN_3") == 1
assert Molecule("OCCO").descriptor("Pharm2D_DA_3") == 1
assert Molecule("Fc1ccc(Cl)cc1").descriptor("Pharm2D_XR_1") == 2
assert Molecule("CCO").pharmacophore_fingerprint(0) == {16: 1, 0: 1, 3: 1}
```

Radius-zero identifiers are bit masks. For instance, 3 marks an atom that is both donor and acceptor. Zero is a valid seed for an unclassified heavy atom. Each subsequent radius combines the previous identifier with the sorted neighboring environments and bond orders.

### Validation and preprocessing

```python
import pycchem

assert pycchem.validate("CCO")
assert not pycchem.validate("C1CC")
assert pycchem.canonicalize_batch(["OCC", "C1CC"]) == ["CCO", None]
acid = pycchem.sanitize("[Na+].CC(=O)[O-]", operations=["unsalt", "neutralize"])
assert pycchem.are_equivalent(acid, "CC(=O)O")
```

Pass one SMILES per string, without molecule names or other fields. `Molecule` raises `ParseError` for invalid input. `sanitize` defaults to `"complete"`. Select operations explicitly when protonation or counterions are relevant to the endpoint. Available operations include `unsalt`, `aromatize`, `kekulize`, `neutralize`, `normalize`, `remove_stereo`, `remove_isotopes`, `remove_h` and `validate`.

## Build a feature matrix

```python
from pycchem.qsar import COLUMNS, count_matrix, featurize

x, fp = featurize(["CCO", "CC(=O)N", "c1ccccc1"])
assert x.shape == (3, 216)
assert COLUMNS[0] == "WCLogP"
vocabulary = sorted(set().union(*fp))
train_counts = count_matrix(fp, vocabulary)

new_x, new_fp = featurize(["CCN"])
new_counts = count_matrix(new_fp, vocabulary)
assert new_counts.shape[1] == train_counts.shape[1]
```

`featurize(smiles, columns=COLUMNS, radius=2, fingerprint="circular")` returns a float64 matrix and a list of fingerprint dictionaries in input order. Invalid structures and nonfinite values raise an exception identifying the zero-based row. Unknown or duplicate names fail before calculation. The default profile avoids fitted outputs and SMILES text descriptors.

```python
from pycchem.qsar import COLUMNS, MLFER, PHARM2D, PHARMACOLOGY, featurize

assert PHARMACOLOGY == COLUMNS + MLFER + PHARM2D
x, roles = featurize(["CNC", "Oc1ccccc1"], columns=PHARMACOLOGY,
                     fingerprint="pharmacophore")
assert x.shape == (2, 502) and len(roles) == 2
```

Each heavy atom contributes an identifier once per radius from zero through the requested radius (maximum eight). The identifiers are specific to cchem. The 2D profile and fingerprints ignore stereochemistry. Keep the same vocabulary and column order when applying an external model. `count_matrix` returns a SciPy CSR matrix and skips unseen identifiers for a supplied vocabulary.

## Fit a QSAR model

The reported prediction scores below come from an earlier run, before the latest descriptor fixes and MLFER ring convention update.

The following example uses the small predefined BACE training set. In a checkout, download the checksummed public file via [`benchmarks/qsar/datasets.py`](https://github.com/Vitruves/cchem/blob/main/benchmarks/qsar/datasets.py) or by running [`benchmarks/qsar/readme_benchmark.py`](https://github.com/Vitruves/cchem/blob/main/benchmarks/qsar/readme_benchmark.py).

```bash
python -m pip install -r benchmarks/qsar/requirements.txt
python benchmarks/qsar/readme_benchmark.py
```

```python
import csv
from pycchem.qsar import QSARModel

with open("build/qsar/data/bace.csv", newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

train = [r for r in rows if r["Model"] == "Train"]
test = [r for r in rows if r["Model"] == "Test"]
model = QSARModel().fit([r["mol"] for r in train], [float(r["pIC50"]) for r in train])
predicted, nearest = model.predict([r["mol"] for r in test], return_similarity=True)
assert predicted.shape == nearest.shape == (1265,)
print(predicted[:3], nearest[:3])
```

Use `from pycchem.qsar import COLUMNS, MLFER, QSARModel` and `QSARModel(columns=COLUMNS + MLFER)` to include the six solvation columns. For a model using only these six inputs, use `QSARModel(columns=MLFER, fingerprint_weight=0)`. The default 216-column profile stays unchanged.

For activity prediction, try `QSARModel(columns=PHARMACOLOGY, fingerprint="both")` with `PHARMACOLOGY` imported from `pycchem.qsar`. The two identifier spaces stay separate. The default weighting gives the descriptor kernel 50%, the atomic fingerprint 25% and the pharmacophore fingerprint 25%. Set `fingerprint_weight=1` to use only the two fingerprint similarities, or `fingerprint="pharmacophore"` to select the role fingerprint alone for the fingerprint term.

Across 30 [MoleculeACE datasets](https://github.com/Vitruves/cchem/blob/main/benchmarks/qsar/README.md#pharmacological-benchmarks), the expanded profile with both fingerprints reduced mean test RMSE from 0.643 to 0.636 compared with the default model. Mean RMSE on activity cliffs went from 0.733 to 0.717. Nine datasets had higher overall error with the expanded model. Select the representation using validation data for your endpoint.

The estimator accepts either a finite target vector or a matrix with one row per molecule. It centers the target on its training mean, standardizes the descriptors on training rows and fits kernel ridge regression. `alpha` controls regularization (default 0.1). `fingerprint_weight` ranges from 0 for a descriptor RBF kernel to 1 for the fingerprint kernel. The default is 0.5. Training memory grows quadratically with sample count.

The optional similarity is the highest training match using the mean of count and presence Tanimoto similarities. Query-only environments reduce this similarity. It describes structural proximity. Prediction errors need separate validation. A binary target yields ranking scores that can fall outside [0, 1].

On BACE, the source split above gives R² 0.339 with 203 training molecules. Five-fold scaffold-disjoint evaluation with larger training sets gives R² 0.734 and ROC-AUC 0.895 for the separate classification target. See the [full protocol, controls and results](https://github.com/Vitruves/cchem/tree/main/benchmarks/qsar) before comparing models.

## Embedded estimators and compatibility

```python
from pycchem import Molecule

print(Molecule("CCO").descriptors(["ccLogP", "ccLogD74", "CLogS"]))
```

These are trained estimates. `ccLogP` models the residual to `WCLogP` for neutral structures. `ccLogD74` uses a local `LOGD` column with unverified measurement pH. `CLogS` estimates log solubility. Results can be `NaN` for multiple fragments, isotope labels, common radicals, unsupported atoms or valences, missing carbon, or more than 100 heavy atoms. Supported heavy elements are C, N, O, F, P, S, Cl, Br and I. Passing those checks alone does not establish reliability for unfamiliar chemical series.

**Upgrading to 2.0** requires regenerating feature matrices and refitting downstream models. Changes include ring perception, charges, H-bond definitions, MQN numbering, BCUT spectra, new descriptor families, and the three fitted estimators. The complete registry also contains traversal-dependent features and empirical proxies. See [`benchmarks/qsar`](https://github.com/Vitruves/cchem/tree/main/benchmarks/qsar) for the leakage-free benchmark protocol and exclusion list.

## Command line

```bash
cchem canonicalize -S "C(C)O"
cchem validate -S "CCO" -v
cchem compute -S "CCO" -d MolecularWeight,TPSA,WCLogP
cchem compute -S "CCO" --all -o descriptors.csv
cchem compute --list
cchem sanitize -S "[Na+].CC(=O)[O-]"
cchem compare "CCO" "OCC"
cchem --version
```

The Python command writes descriptor/value rows for a single molecule. Build the native CLI for parallel CSV and Parquet file processing.

## License

Apache License 2.0. See `LICENSE-RDKit.txt`, `LICENSE-Mordred.txt` and `LICENSE-xxHash.txt` for third-party definitions, tables and code.

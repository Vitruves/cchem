<p align="center"><img src="res/img/cchem.png" alt="cchem" width="132" /></p>

<h1 align="center">cchem</h1>

<p align="center"><b>Chemistry starts with C.</b><br />The letter, the element, the language.<br />Cheminformatics in plain C11: canonical SMILES, 4,022 descriptors, five fingerprints and 2D/3D depiction, with nothing between your molecules and the processor.</p>

<p align="center">
  <a href="https://github.com/Vitruves/cchem/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/Vitruves/cchem/ci.yml?branch=main&style=flat-square&label=CI" alt="CI status" /></a>
  <a href="https://github.com/Vitruves/cchem/actions/workflows/wheels.yml"><img src="https://img.shields.io/github/actions/workflow/status/Vitruves/cchem/wheels.yml?style=flat-square&label=Wheels" alt="Wheels build status" /></a>
  <a href="https://github.com/Vitruves/cchem/actions/workflows/pages.yml"><img src="https://img.shields.io/github/actions/workflow/status/Vitruves/cchem/pages.yml?branch=main&style=flat-square&label=Pages" alt="Pages deploy status" /></a>
  <a href="https://pypi.org/project/pycchem/"><img src="https://img.shields.io/pypi/v/pycchem?style=flat-square&label=PyPI&color=0AA5C2" alt="PyPI version" /></a>
  <a href="https://pepy.tech/projects/pycchem"><img src="https://img.shields.io/pepy/dt/pycchem?style=flat-square&label=pycchem%20downloads&color=0AA5C2" alt="pycchem total downloads" /></a>
  <a href="https://pypi.org/project/pycchem/"><img src="https://img.shields.io/pypi/dm/pycchem?style=flat-square&label=downloads%2Fmonth&color=0AA5C2" alt="pycchem monthly downloads" /></a><br />
  <a href="https://github.com/Vitruves/cchem"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2FVitruves%2Fcchem%2Fmain%2Fdocs%2Fbadges%2Fclones.json&style=flat-square" alt="Git clones since 2026-12-20" /></a>
  <a href="#instruction-sets"><img src="https://img.shields.io/badge/SIMD-ARM%20NEON-00b894?style=flat-square" alt="SIMD ARM NEON optimized" /></a>
  <a href="#instruction-sets"><img src="https://img.shields.io/badge/AVX2%20%2F%20AVX--512-in%20progress-d97706?style=flat-square" alt="AVX2 and AVX-512 in progress" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/licence-Apache%202.0-555555?style=flat-square" alt="Apache 2.0 licence" /></a>
</p>

<p align="center"><a href="https://vitruves.github.io/cchem/"><b>Website with the interactive figures</b></a></p>

<img src="res/icons/install.svg" alt="" width="100%" />

## Install

<table>
<tr><th width="50%" align="left">Python</th><th width="50%" align="left">C library and command line</th></tr>
<tr><td valign="top">

```bash
pip install pycchem
pip install "pycchem[qsar]"   # NumPy, SciPy helpers
```

Wheels for Linux x86-64, macOS (Apple silicon and Intel) and Windows x64, Python 3.9 to 3.13. The wheel carries the compiled engine: no RDKit, Open Babel or Java to install.

```python
import pycchem

mol = pycchem.Molecule("CC(=O)Oc1ccccc1C(=O)O")
mol.canonical_smiles
mol.descriptors(["MolecularWeight", "WCLogP", "QED"])
mol.descriptors()                    # all 4,022
mol.morgan_fingerprint(radius=2)
```

</td><td valign="top">

```bash
# Homebrew (macOS / Linux)
brew install vitruves/cchem/cchem

# From source (CMake, Make, or Xmake)
git clone https://github.com/Vitruves/cchem.git
cd cchem
make                                # or: cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
make test                           # or: xmake f -m release --tests=y && xmake && xmake test
```

Needs a C11 compiler, CMake 3.16 or later, zlib and zstd. Cairo and libjpeg are only used by `depict`; pass `-DWITH_CAIRO=OFF` to build without them.

```bash
brew install cairo jpeg zstd        # macOS
sudo apt-get install libcairo2-dev libjpeg-dev \
    zlib1g-dev libzstd-dev          # Debian, Ubuntu
vcpkg install cairo libjpeg-turbo zstd zlib \
    pthreads getopt --triplet x64-windows
```

</td></tr>
</table>

<details>
<summary>Calling the library from C</summary>

```c
#include <stdio.h>
#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"

int main(void) {
    descriptors_init();
    char err[256];
    molecule_t* mol = smiles_to_molecule("CC(=O)Oc1ccccc1C(=O)O", err, sizeof(err));
    if (!mol) { fprintf(stderr, "%s\n", err); return 1; }

    const char* names[] = {"MolecularWeight", "WCLogP", "QED"};
    descriptor_value_t values[3];
    descriptors_compute_batch(mol, names, 3, values);
    printf("%.3f %.3f %.3f\n", values[0].d, values[1].d, values[2].d);   /* 180.159 1.310 0.550 */

    molecule_free(mol);
    return 0;
}
```

```bash
cc -std=c11 -Iinclude example.c build/libcchem_lib.a -lm -lpthread -o example
```

</details>

<details>
<summary>Build options</summary>

| CMake option | Default | Effect |
|---|---|---|
| `CMAKE_BUILD_TYPE` | `Release` | `Release` (with link-time optimization), `Debug`, `RelWithDebInfo` |
| `ENABLE_NATIVE_ARCH` | `ON` | Tune for the host CPU. Turn `OFF` for a binary that has to run on other machines |
| `WITH_CAIRO` | `ON` | Build the `depict` command (needs Cairo and libjpeg) |
| `ENABLE_SANITIZERS` | `OFF` | AddressSanitizer and UBSan, `Debug` builds only |

</details>

<img src="res/icons/calls.svg" alt="" width="100%" />

## Pinout

Six jobs, one engine.

| Job | Command line | Python |
|---|---|---|
| Canonicalize | `cchem canonicalize -S "C1=CC=CC=C1"` | `pycchem.canonicalize("C1=CC=CC=C1")` |
| Sanitize | `cchem canonicalize -S "[Na+].CC(=O)[O-]" --sanitize complete` | `pycchem.sanitize("[Na+].CC(=O)[O-]")` |
| Descriptors | `cchem compute -f library.parquet -s smiles -d all -o features.parquet -n 8` | `pycchem.Molecule(smiles).descriptors()` |
| Fingerprints | C API: `molecule_morgan_fingerprint()` and siblings | `mol.morgan_fingerprint()`, `mol.circular_fingerprint()`, `mol.pharmacophore_fingerprint()`, `mol.wave_fingerprint()`, `mol.autocorr2d_fingerprint()` |
| Depict | `cchem depict -S "c1ccccc1" -o benzene.svg --colored-atoms --transparent-background` | command line only |
| Split | `cchem split -f data.csv -s smiles -o train.csv,val.csv,test.csv --splitting-method scaffold` | command line only |

Input and output are CSV or Apache Parquet; `-n` sets the thread count. `cchem <command> --help` lists every option.

<img src="res/icons/specs.svg" alt="" width="100%" />

## Specifications

| Parameter | Value | Conditions |
|---|---|---|
| Descriptors | 4,022 | 61 modules, one call |
| Fingerprints | 5 | Morgan (Rogers–Hahn), circular, pharmacophore, WaveFP, 2D autocorrelation |
| Agreement with RDKit | 6,962,949 of 6,962,949 values | 57 core columns, 122,157 structures, RDKit 2026.09.1 |
| Agreement with Open Babel | 122,163 of 122,163 structures | 118 element counts and net charge |
| Agreement with QM9 coordinate tables | 2,142,152 of 2,142,160 values | 133,885 molecules; the 8 differences come from one record whose table contradicts its own SMILES |
| Language | C11, POSIX threads | No C++ runtime, JVM or interpreter |
| File formats | CSV, Apache Parquet | Read and written by the command line |

The audits behind these numbers, with their scripts and outputs, are in [benchmarks/qsar](benchmarks/qsar/README.md).

<img src="res/icons/performance.svg" alt="" width="100%" />

## Typical performance

cchem against RDKit, Mordred and PaDEL-Descriptor: the same molecules, the same 5-fold Bemis-Murcko scaffold folds and the same fixed LightGBM settings for every toolkit, once with descriptors alone and once with descriptors and fingerprints.

<!-- benchmark:start -->
<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/img/bench_speed_dark.png" />
    <source media="(prefers-color-scheme: light)" srcset="res/img/bench_speed_light.png" />
    <img src="res/img/bench_speed_light.png" alt="Molecules per second for cchem, pycchem, RDKit, Mordred and PaDEL, from a new process and with warm workers" width="100%" />
  </picture>
</p>

From a new process, cchem (C/pthreads) computes 4,022 descriptors for 1,513 molecules in 0.42 s (3,580 mol/s: 3.2× pycchem, 4.9× RDKit, 1.9× Open Babel, 59× Mordred, 389× PaDEL; **14.40M desc/s**: 91× RDKit, 473× Open Babel, 146× Mordred, 1,082× PaDEL per descriptor). Once running it takes 0.41 s (14.82M desc/s). Apple M3, 8 threads or processes per toolkit.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/img/bench_regression_dark.png" />
    <source media="(prefers-color-scheme: light)" srcset="res/img/bench_regression_light.png" />
    <img src="res/img/bench_regression_light.png" alt="RMSE and R squared of the four toolkits on ESOL, Lipophilicity, FreeSolv, BACE pIC50, EGFR pIC50" width="100%" />
  </picture>
</p>

Descriptors: cchem has the lowest RMSE on 5 of 5 panels, 0.9% to 13.1% below the next toolkit. Descriptors and fingerprints: cchem has the lowest RMSE on 5 of 5 panels, 0.1% to 14.3% below the next toolkit.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/img/bench_roc_2x2_dark.png" />
    <source media="(prefers-color-scheme: light)" srcset="res/img/bench_roc_2x2_light.png" />
    <img src="res/img/bench_roc_2x2_light.png" alt="ROC curves of the four toolkits on BACE, BBBP, ClinTox, SIDER Hepatobiliary, SIDER Immune, Tox21 SR-MMP" width="100%" />
  </picture>
</p>

Descriptors: cchem has the highest ROC AUC on 4 of 6 panels, 0.005 to 0.033 above the next toolkit (PaDEL is 0.002 higher on BACE; RDKit is 0.003 higher on SIDER Immune). Descriptors and fingerprints: cchem has the highest ROC AUC on 5 of 6 panels, 0.003 to 0.040 above the next toolkit (RDKit is 0.000 higher on SIDER Immune).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/img/bench_models_dark.png" />
    <source media="(prefers-color-scheme: light)" srcset="res/img/bench_models_light.png" />
    <img src="res/img/bench_models_light.png" alt="Mean regression R squared and mean classification ROC AUC across LightGBM, XGBoost, Random Forest and Ridge/Logistic" width="100%" />
  </picture>
</p>

Across four distinct downstream model families (LightGBM, XGBoost, Random Forest, and L2-regularized Ridge/Logistic Regression) on identical 5-fold scaffold splits, cchem features consistently match or outperform RDKit, Mordred and PaDEL.

**What cchem is not allowed to use**

- On every panel cchem runs without its fitted estimators and the rules that call them (CLogS, CNS_MPO_Wager, GoldenTrianglePass, ccLogD74, ccLogP), without the published equations that predict a benchmark endpoint (BBB_LogBB_Clark, CNS_MPO, ESOL_LogS) and without its 60 SMILES text and hash features. That leaves 3,954 of 4,022 descriptors.
- ESOL, Lipophilicity, FreeSolv and BACE were used while cchem's own descriptor families were developed. On these panels the 1,756 descriptors of the families designed or selected with that feedback are removed, together with the 372 other descriptors original to cchem, and the pharmacophore fingerprint. cchem keeps 1,826 descriptors with a published definition and its published Morgan (radius 2, 2,048 bins) and 2D autocorrelation (310) fingerprints.
- EGFR pIC50, BBBP, ClinTox, SIDER Hepatobiliary, SIDER Immune and Tox21 SR-MMP were never used during development, so cchem runs there with the full set and all three fingerprints.
- RDKit: its 217 descriptors, plus Morgan counts (radius 2, 2,048 bins). Mordred: all 2D descriptors, plus the same Morgan counts since it has no fingerprint. PaDEL: all 1D and 2D descriptors, plus its PubChem fingerprint.
- Molecules for which a toolkit returned no descriptor at all stay in their fold with missing values: 2 of 4,200 on Lipophilicity (PaDEL), 1 of 1,513 on BACE pIC50 (PaDEL), 1 of 1,513 on BACE (PaDEL), 6 of 2,039 on BBBP (PaDEL), 17 of 1,480 on ClinTox (PaDEL), 45 of 1,427 on SIDER Hepatobiliary (PaDEL), 45 of 1,427 on SIDER Immune (PaDEL), 18 of 5,804 on Tox21 SR-MMP (PaDEL).

<details>
<summary>Raw numbers</summary>

**Throughput**, BACE, 1,513 molecules, 8 threads or processes, Apple M3

| Features | Toolkit | Columns | Fresh (s) | mol/s | desc/s | Warm (s) | mol/s | desc/s |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Descriptors | cchem | 4,022 | 0.423 | 3,580 | 14.40M desc/s | 0.411 | 3,684 | 14.82M desc/s |
| Descriptors | pycchem | 4,022 | 1.346 | 1,124 | 4.52M desc/s | 1.104 | 1,371 | 5.51M desc/s |
| Descriptors | RDKit | 217 | 2.083 | 726 | 157.6k desc/s | 2.007 | 754 | 163.6k desc/s |
| Descriptors | Open Babel | 16 | 0.795 | 1,903 | 30.4k desc/s | 0.215 | 7,027 | 112.4k desc/s |
| Descriptors | Mordred | 1,612 | 24.750 | 61.1 | 98.5k desc/s | 23.589 | 64.1 | 103.4k desc/s |
| Descriptors | PaDEL | 1,444 | 164.120 | 9.2 | 13.3k desc/s | none | none | none |
| Descriptors and fingerprints | cchem | 7,404 | 0.453 | 3,340 | 24.73M desc/s | 0.442 | 3,423 | 25.34M desc/s |
| Descriptors and fingerprints | pycchem | 7,404 | 1.395 | 1,085 | 8.03M desc/s | 1.157 | 1,308 | 9.68M desc/s |
| Descriptors and fingerprints | RDKit | 2,265 | 2.184 | 693 | 1.57M desc/s | 2.075 | 729 | 1.65M desc/s |
| Descriptors and fingerprints | Open Babel | 1,040 | 0.915 | 1,654 | 1.72M desc/s | 0.309 | 4,902 | 5.10M desc/s |
| Descriptors and fingerprints | Mordred | 3,660 | 26.887 | 56.3 | 206.0k desc/s | 23.624 | 64.0 | 234.4k desc/s |
| Descriptors and fingerprints | PaDEL | 2,325 | 189.932 | 8.0 | 18.5k desc/s | none | none | none |

Speed: 1,513 BACE molecules, 8 threads or worker processes, all toolkits timed in one sitting. Fresh process: a new process per toolkit, from launch until the feature matrix is in memory (interpreter or JVM start, imports, worker start-up and computation). Warm: workers already running, median of several passes. PaDEL starts a new JVM for every job and only has the first number. cchem computes all of its registered descriptors.

**Regression, RMSE (lower is better)**

| Panel | Features | cchem | RDKit | Mordred | PaDEL | cchem, all families ¹ |
|---|---|---:|---:|---:|---:|---:|
| ESOL (1,128) | Descriptors | **0.7774** | 0.7949 | 0.8455 | 0.8191 | 0.7201 |
| ESOL (1,128) | Descriptors and fingerprints | **0.7487** | 0.7599 | 0.8028 | 0.8242 | 0.7251 |
| Lipophilicity (4,200) | Descriptors | **0.6633** | 0.6905 | 0.6821 | 0.6932 | 0.5920 |
| Lipophilicity (4,200) | Descriptors and fingerprints | **0.6553** | 0.6758 | 0.6738 | 0.6851 | 0.5955 |
| FreeSolv (642) | Descriptors | **1.5857** | 1.8257 | 2.0587 | 1.8453 | 1.6801 |
| FreeSolv (642) | Descriptors and fingerprints | **1.5928** | 1.8594 | 2.0521 | 1.8720 | 1.6941 |
| BACE pIC50 (1,513) | Descriptors | **0.7429** | 0.7538 | 0.7500 | 0.7497 | 0.7228 |
| BACE pIC50 (1,513) | Descriptors and fingerprints | **0.7330** | 0.7340 | 0.7456 | 0.7391 | 0.7258 |
| EGFR pIC50 (5,568) | Descriptors | **0.8856** | 0.9343 | 0.9071 | 0.9020 | same as cchem |
| EGFR pIC50 (5,568) | Descriptors and fingerprints | **0.8896** | 0.8958 | 0.8912 | 0.9015 | same as cchem |

**Regression, R² (higher is better)**

| Panel | Features | cchem | RDKit | Mordred | PaDEL | cchem, all families ¹ |
|---|---|---:|---:|---:|---:|---:|
| ESOL (1,128) | Descriptors | **0.8624** | 0.8561 | 0.8372 | 0.8472 | 0.8819 |
| ESOL (1,128) | Descriptors and fingerprints | **0.8723** | 0.8685 | 0.8532 | 0.8453 | 0.8803 |
| Lipophilicity (4,200) | Descriptors | **0.6959** | 0.6704 | 0.6784 | 0.6679 | 0.7578 |
| Lipophilicity (4,200) | Descriptors and fingerprints | **0.7032** | 0.6843 | 0.6863 | 0.6756 | 0.7549 |
| FreeSolv (642) | Descriptors | **0.8299** | 0.7745 | 0.7133 | 0.7697 | 0.8090 |
| FreeSolv (642) | Descriptors and fingerprints | **0.8284** | 0.7661 | 0.7151 | 0.7629 | 0.8059 |
| BACE pIC50 (1,513) | Descriptors | **0.6935** | 0.6844 | 0.6877 | 0.6879 | 0.7099 |
| BACE pIC50 (1,513) | Descriptors and fingerprints | **0.7016** | 0.7008 | 0.6913 | 0.6967 | 0.7075 |
| EGFR pIC50 (5,568) | Descriptors | **0.6019** | 0.5569 | 0.5823 | 0.5870 | same as cchem |
| EGFR pIC50 (5,568) | Descriptors and fingerprints | **0.5983** | 0.5926 | 0.5968 | 0.5875 | same as cchem |

**Classification, ROC AUC (higher is better)**

| Panel | Features | cchem | RDKit | Mordred | PaDEL | cchem, all families ¹ |
|---|---|---:|---:|---:|---:|---:|
| BACE (1,513) | Descriptors | 0.8859 | 0.8751 | 0.8847 | **0.8882** | 0.8927 |
| BACE (1,513) | Descriptors and fingerprints | **0.8888** | 0.8814 | 0.8845 | 0.8839 | 0.8925 |
| BBBP (2,039) | Descriptors | **0.9164** | 0.9066 | 0.9100 | 0.9043 | same as cchem |
| BBBP (2,039) | Descriptors and fingerprints | **0.9151** | 0.9102 | 0.9107 | 0.9056 | same as cchem |
| ClinTox (1,480) | Descriptors | **0.9177** | 0.8849 | 0.8271 | 0.8767 | same as cchem |
| ClinTox (1,480) | Descriptors and fingerprints | **0.9101** | 0.8787 | 0.8220 | 0.8789 | same as cchem |
| SIDER Hepatobiliary (1,427) | Descriptors | **0.7201** | 0.6783 | 0.6909 | 0.6748 | same as cchem |
| SIDER Hepatobiliary (1,427) | Descriptors and fingerprints | **0.7333** | 0.6784 | 0.6937 | 0.6736 | same as cchem |
| SIDER Immune (1,427) | Descriptors | 0.6306 | **0.6334** | 0.6210 | 0.6179 | same as cchem |
| SIDER Immune (1,427) | Descriptors and fingerprints | 0.6349 | **0.6349** | 0.6135 | 0.6273 | same as cchem |
| Tox21 SR-MMP (5,804) | Descriptors | **0.9102** | 0.9047 | 0.8956 | 0.8959 | same as cchem |
| Tox21 SR-MMP (5,804) | Descriptors and fingerprints | **0.9099** | 0.9070 | 0.8927 | 0.8967 | same as cchem |

¹ cchem with the descriptor families that were developed on that panel left in. Shown for transparency; this is not a leakage-free number and is not used anywhere else.

**Multi-model summary (descriptors and fingerprints, mean across panels)**

| Model | Metric (mean across panels) | cchem | RDKit | Mordred | PaDEL |
|---|---|---:|---:|---:|---:|
| LightGBM | Regression R² (5 panels) | **0.7408** | 0.7225 | 0.7085 | 0.7136 |
| LightGBM | Classification ROC AUC (6 panels) | **0.8320** | 0.8151 | 0.8029 | 0.8110 |
| XGBoost | Regression R² (5 panels) | **0.7318** | 0.7241 | 0.7000 | 0.7188 |
| XGBoost | Classification ROC AUC (6 panels) | **0.8314** | 0.8160 | 0.8039 | 0.8110 |
| Random Forest | Regression R² (5 panels) | **0.6585** | 0.6376 | 0.6005 | 0.6288 |
| Random Forest | Classification ROC AUC (6 panels) | **0.8280** | 0.8162 | 0.7878 | 0.8017 |
| Ridge / Logistic | Regression R² (5 panels) | 0.6558 | 0.6317 | 0.6318 | **0.6569** |
| Ridge / Logistic | Classification ROC AUC (6 panels) | **0.8006** | 0.7701 | 0.7770 | 0.7865 |

**Statistical significance (paired bootstrap for RMSE, exact DeLong test for ROC AUC, Holm–Bonferroni corrected; global Wilcoxon signed-rank across all panels × 4 ML models)**

| Task | Features | cchem vs | Wins / total | Sig. wins (p_Holm<0.05) | Sig. losses | Median gain | Wilcoxon p |
|---|---|---|---|---:|---:|---:|---:|
| Regression (ΔRMSE) | Descriptors | RDKit | 17/20 | 10 | 1 | +0.0223 | 2.32e-03 (**) |
| Regression (ΔRMSE) | Descriptors | Mordred | 20/20 | 17 | 0 | +0.0419 | 1.91e-06 (***) |
| Regression (ΔRMSE) | Descriptors | PaDEL | 18/20 | 15 | 0 | +0.0339 | 8.20e-05 (***) |
| Regression (ΔRMSE) | Descriptors and fingerprints | RDKit | 17/20 | 10 | 2 | +0.0149 | 2.71e-03 (**) |
| Regression (ΔRMSE) | Descriptors and fingerprints | Mordred | 18/20 | 14 | 1 | +0.0332 | 2.61e-04 (***) |
| Regression (ΔRMSE) | Descriptors and fingerprints | PaDEL | 17/20 | 14 | 1 | +0.0253 | 3.65e-03 (**) |
| Classification (ΔAUC) | Descriptors | RDKit | 20/24 | 11 | 0 | +0.0101 | 2.05e-04 (***) |
| Classification (ΔAUC) | Descriptors | Mordred | 24/24 | 11 | 0 | +0.0121 | 1.19e-07 (***) |
| Classification (ΔAUC) | Descriptors | PaDEL | 22/24 | 14 | 0 | +0.0148 | 8.35e-07 (***) |
| Classification (ΔAUC) | Descriptors and fingerprints | RDKit | 18/24 | 11 | 0 | +0.0065 | 2.78e-04 (***) |
| Classification (ΔAUC) | Descriptors and fingerprints | Mordred | 22/24 | 14 | 0 | +0.0153 | 1.67e-06 (***) |
| Classification (ΔAUC) | Descriptors and fingerprints | PaDEL | 23/24 | 13 | 0 | +0.0138 | 3.58e-07 (***) |

LightGBM 4.7.0, identical for every toolkit and panel: `n_estimators=500, learning_rate=0.05, num_leaves=31, max_depth=6, subsample=0.8, subsample_freq=1, colsample_bytree=0.35, min_child_samples=20, reg_alpha=0.1, reg_lambda=1.0, random_state=42`. XGBoost 3.4.1, scikit-learn 1.9.1 (RandomForest n_estimators=300, Ridge alpha=100, LogisticRegression C=0.1). cchem 2.0.0, RDKit 2026.09.1, Mordred 0.6.0, PaDEL 2.21. Best value per row in bold.

</details>
<!-- benchmark:end -->

The figures, the sentences under them and the raw numbers above are generated: [`readme_benchmark.py`](benchmarks/qsar/readme_benchmark.py) runs the benchmark and documents what it needs (RDKit, Mordred, LightGBM, Java, PaDEL-Descriptor 2.21), [`plot_readme_benchmarks.py`](benchmarks/qsar/plot_readme_benchmarks.py) draws the figures and rewrites this section.

```bash
python benchmarks/qsar/readme_benchmark.py
python benchmarks/qsar/plot_readme_benchmarks.py
```

<img src="res/icons/depiction.svg" alt="" width="100%" />

## Depiction

Six drugs drawn by `cchem depict`. GitHub shows the black or the white set to match your theme.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/img/depict_mosaic_dark.png" />
    <source media="(prefers-color-scheme: light)" srcset="res/img/depict_mosaic_light.png" />
    <img src="res/img/depict_mosaic_light.png" alt="Olanzapine, celecoxib, diazepam, omeprazole, rivaroxaban and sildenafil drawn by cchem, three by two" width="100%" />
  </picture>
</p>

```bash
cchem depict -S "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21" -o diazepam.svg --colored-atoms --transparent-background
cchem depict -S "Cn1cnc2c1c(=O)n(C)c(=O)n2C" -o caffeine.png -m 3d -s balls-sticks    # MMFF94 geometry
```

<img src="res/icons/simd.svg" alt="" width="100%" />

## Instruction sets

The dense kernels are written with SIMD intrinsics instead of being left to the compiler: the eigensolver, Cholesky factorization, all-pairs shortest paths, the radial and autocorrelation sums, the fingerprints. The ARM NEON versions (Apple silicon, Graviton and other AArch64) live in 16 source files, and a plain C11 version of each kernel runs on every other platform. AVX2 and AVX-512 versions are in progress.

<img src="res/icons/docs.svg" alt="" width="100%" />

## Documents

[Command line](doc/cli-reference.md), [Python API](doc/python-api.md), [architecture](doc/architecture-simd.md), [adding a descriptor](doc/descriptors.md), [benchmarks](benchmarks/qsar/README.md).

## Citation

If you use `cchem` or `pycchem` in your research, please cite it via [CITATION.cff](CITATION.cff):

```bibtex
@software{natter2026cchem,
  author       = {Natter, Johan H. G.},
  title        = {cchem: a high-performance cheminformatics engine in plain C11},
  version      = {2.0.0},
  year         = {2026},
  month        = dec,
  url          = {https://github.com/Vitruves/cchem},
  license      = {Apache-2.0}
}
```

Apache 2.0, see [LICENSE](LICENSE). Parameter tables derived from RDKit, Mordred and xxHash keep their notices in [pycchem](pycchem/).

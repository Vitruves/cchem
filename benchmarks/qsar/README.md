# QSAR Accuracy & Throughput Benchmarks

This directory contains the reproducible benchmark suite behind the figures and tables in the root [`README.md`](../../README.md) and the [interactive website](https://vitruves.github.io/cchem/).

## Files

| File | Role |
|---|---|
| [`readme_benchmark.py`](readme_benchmark.py) | Runs 5-fold Bemis–Murcko scaffold CV across 4 regression + 4 classification panels and measures BACE featurization throughput (`cchem`, `pycchem`, `RDKit`, `Mordred`, `PaDEL`). |
| [`plot_readme_benchmarks.py`](plot_readme_benchmarks.py) | Draws light/dark PNG figures into `res/img/`, writes `docs/data/benchmark_data.json`, and updates the benchmark section of `README.md`. |
| [`featurizers.py`](featurizers.py) | Standalone per-toolkit featurizers (`cchem`, `pycchem`, `rdkit`, `mordred`) used for both fresh-process and warm-worker timings. |
| [`fastbatch.c`](fastbatch.c) | Native C/pthreads batch driver compiled on demand against `build/libcchem_lib.a`. |
| [`datasets.py`](datasets.py) | Public MoleculeNet dataset loader with pinned SHA-256 checksums. |
| [`descriptor_modules.py`](descriptor_modules.py) | Maps each registered descriptor to its C source module (`descriptor_modules.tsv`). |
| [`readme_benchmark_results.json`](readme_benchmark_results.json) | Latest recorded benchmark metrics and throughput timings. |
| [`classic_audit.tsv`](classic_audit.tsv) | Per-descriptor RDKit numerical comparison table used by `scripts/site_field_data.py`. |

## Protocol

- **Leakage-free evaluation**: On every panel, `cchem` excludes its embedded fitted estimators (`ccLogP`, `ccLogD74`, `CLogS`, `GoldenTrianglePass`, `CNS_MPO_Wager`), published endpoint equations (`ESOL_LogS`, `BBB_LogBB_Clark`, `CNS_MPO`), and SMILES text/hash features. On the development panels (`ESOL`, `Lipophilicity`, `FreeSolv`, `BACE`), `cchem` is further restricted to descriptors with a published definition (`1,826` descriptors) and published fingerprints (`Morgan` + `Autocorr2D`). On held-out panels (`BBBP`, `ClinTox`, `Tox21 SR-MMP`), the full clean descriptor set (`3,954` descriptors) and all fingerprints run.
- **Identical downstream model**: Fixed LightGBM (`n_estimators=500, learning_rate=0.05, num_leaves=31, max_depth=6, subsample=0.8, colsample_bytree=0.35, random_state=42`) across every toolkit and panel.
- **Throughput**: Measured on the 1,513 BACE molecules with 8 threads or worker processes, reporting both **fresh process** (including interpreter/JVM startup and worker spawn) and **warm workers** (median of repeated passes).

## Running

Requires Python 3.9+, `pycchem`, RDKit, Mordred, LightGBM, Matplotlib, Java, and PaDEL-Descriptor 2.21 unpacked in `build/qsar/padel`:

```bash
python -m pip install -r benchmarks/qsar/requirements.txt
python benchmarks/qsar/readme_benchmark.py
python benchmarks/qsar/plot_readme_benchmarks.py
```

Intermediate feature matrices and CV scores are cached under `build/qsar/readme_cache/` (override via `CCHEM_BENCH_CACHE`).

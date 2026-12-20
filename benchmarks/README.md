# cchem Benchmarks

Reproducible QSAR accuracy and featurization throughput benchmarks comparing **cchem** (C11/pthreads), **pycchem** (Python bindings), **RDKit**, **Mordred**, and **PaDEL-Descriptor** on identical Bemis–Murcko scaffold splits and LightGBM settings.

All scripts and results live in [`benchmarks/qsar/`](qsar/README.md).

## Quick Start

```bash
# Build cchem and install pycchem
make release
python -m pip install ./pycchem -r benchmarks/qsar/requirements.txt

# Run accuracy (8 panels) + throughput (BACE, 1,513 molecules) benchmarks
python benchmarks/qsar/readme_benchmark.py

# Regenerate README figures, website JSON (docs/data/benchmark_data.json), and README tables
python benchmarks/qsar/plot_readme_benchmarks.py
```

Pass `--skip-speed` to `readme_benchmark.py` to run only the QSAR cross-validation panels.

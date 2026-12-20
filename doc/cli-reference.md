# CLI Reference

The native `cchem` binary provides multi-threaded batch processing over CSV and Apache Parquet files alongside single-molecule operations and 2D/3D rendering.

---

## `canonicalize`

Convert SMILES to canonical form (aromatized by default) with optional chemical sanitization and tautomer enumeration.

```bash
# Single molecule
cchem canonicalize -S "C(C)O"

# Complete sanitization (unsalt + aromatize + neutralize + normalize + validate)
cchem canonicalize -S "[Na+].CC(=O)[O-]" --sanitize complete

# Custom sanitization pipeline
cchem canonicalize -S "[NH3+]Cc1ccccc1.[Cl-]" --sanitize unsalt,neutralize,aromatize

# Batch CSV / Parquet across 8 threads
cchem canonicalize -f molecules.parquet -s smiles -c canonical -o clean.parquet -n 8

# Enumerate tautomers
cchem canonicalize -S "CC(=O)CC" --list-tautomers
```

| Option | Description |
|---|---|
| `-S, --smiles <str>` | Single SMILES string |
| `-f, --file <path>` | Input CSV or Parquet file |
| `-s, --col <name>` | Input SMILES column name (required with `-f`) |
| `-c, --outcol <name>` | Output canonical SMILES column name |
| `-o, --output <path>` | Output file path |
| `-n, --ncpu <num>` | Worker threads (default: auto) |
| `--sanitize <opts>` | `complete` or comma-separated: `unsalt`, `aromatize`, `kekulize`, `neutralize`, `normalize`, `remove-stereo`, `remove-isotopes`, `remove-h`, `validate` |
| `--list-tautomers` | Enumerate keto-enol / amide-imidic tautomers |

---

## `compute`

Compute any subset—or all 4,022 registered descriptors—with thread-local caching and stable input row ordering.

```bash
# Specific descriptors on a single SMILES
cchem compute -S "CCO" -d MolecularWeight,WCLogP,TPSA,MLFER_A,MLFER_L

# All descriptors on CSV or Apache Parquet across 8 pthreads
cchem compute -f library.csv -s smiles -d all -o features.csv -n 8
cchem compute -f library.parquet -s smiles -d all -o features.parquet -n 8

# List every registered descriptor
cchem compute --list
```

| Option | Description |
|---|---|
| `-S, --smiles <str>` | Single SMILES string |
| `-f, --file <path>` | Input CSV or Parquet file |
| `-s, --col <name>` | SMILES column name |
| `-d, --descriptors <list>` | Comma-separated names or `all` |
| `-o, --output <path>` | Output CSV or Parquet file |
| `-n, --ncpu <num>` | Number of worker threads |
| `-l, --list` | Print all registered descriptors |
| `--no-canonicalization` | Skip canonical rewrite while retaining validation |

---

## `depict`

Generate publication-quality 2D or MMFF94-optimized 3D molecular graphics (`.svg`, `.png`, `.jpg`).

```bash
# 2D transparent SVG with colored CPK heteroatoms
cchem depict -S "CN1CCN(CC1)C/2=N/c4ccccc4Nc3sc(C)cc\23" \
    -o olanzapine.svg -W 600 -H 450 --colored-atoms \
    --bond-width 2.5 --line-cap round --transparent-background

# 3D ball-and-stick with MMFF94 energy minimization
cchem depict -S "Cn1cnc2c1c(=O)n(C)c(=O)n2C" \
    -o caffeine_3d.png -m 3d -s balls-sticks --max-iter 500
```

| Option | Description |
|---|---|
| `-S, --smiles <str>` | Input SMILES |
| `-o, --output <path>` | Output path (`.svg`, `.png`, `.jpg`) |
| `-m, --mode <2d\|3d>` | 2D layout (default) or 3D MMFF94 geometry |
| `-s, --style <style>` | `wireframe`, `sticks`, `balls-sticks`, `spacefill`, `surface` |
| `-W, -H <px>` | Canvas width and height (default `800×800`) |
| `--colored-atoms` | Color heteroatom labels with CPK palette |
| `--bond-width <f>` | Bond stroke width in pixels |
| `--line-cap <style>` | `round`, `butt`, or `square` |
| `--transparent-background` | Transparent canvas (PNG / SVG only) |
| `--show-carbons`, `--terminal-carbons`, `--show-hydrogens` | Explicit atom label controls |
| `--toggle-aromaticity` | Render aromatic circles |
| `--max-iter <N>` | Max MMFF94 optimization iterations (3D mode) |

---

## `split`

Split molecular CSV datasets into 2–10 partitions using random or Bemis–Murcko scaffold grouping.

```bash
# Deterministic 80/10/10 Murcko scaffold split
cchem split -f data.csv -s smiles -o train.csv,val.csv,test.csv \
    --split-ratios 80,10,10 --splitting-method scaffold
```

| Option | Description |
|---|---|
| `-f, --file <path>` | Input CSV file |
| `-o, --output <paths>` | Comma-separated output paths (2–10 files) |
| `-s, --smiles-col <name>` | SMILES column name (default `smiles`) |
| `--split-ratios <ratios>` | Positive weights (default `80,20` or `80,10,10`) |
| `--splitting-method <m>` | `random` or `scaffold` (Bemis–Murcko) |
| `--stratified` | Distribute each scaffold across splits |
| `--seed <int>` | RNG seed (`0` uses current time) |

---

## `validate`

```bash
cchem validate -S "c1ccccc1" -v
```

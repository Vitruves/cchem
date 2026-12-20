# Architecture, Descriptors & SIMD Vectorization

## Bare-Metal C11 Architecture

`cchem` is engineered from scratch in standard **C11** with zero external runtime dependencies (no JVM, no C++ Boost graph layers, no Python descriptor loops):

1. **Zero-Copy SMILES Lexer & Sanitizer** (`src/canonicalizer/`) — Direct parsing into compact structures with Hückel `4n+2` aromaticity, Morgan canonicalization, E/Z + tetrahedral stereochemistry, and tautomer enumeration.
2. **Thread-Local Molecular Cache** (`src/descriptors/cache.h`) — A generation-scoped cache computes BFS all-pairs shortest paths, symmetrized smallest rings, Gasteiger partial charges, Wildman–Crippen types, E-State vectors, and Ertl TPSA **once per molecule** and reuses them across all 4,022 descriptors without lock contention.
3. **Hand-Tuned SIMD Vector Kernels** (`src/descriptors/fast_linalg.c`, `qsar_simd.c`, `qsar_physics.c`, `qsar_topo_fields.c`, `qsar_chemphys.c`) — Dense symmetric eigensolvers, SPD Cholesky, Floyd-Warshall APSP, and topological field sweeps execute directly in hardware vector registers.

---

## SIMD Acceleration Status & Roadmap

| Backend | Register Width | Status | Accelerated Kernels |
|---|---|---|---|
| **ARM64 NEON** | 128-bit (`float64x2_t`, `int16x8_t`) | **Live (Production)** | 2-lane SoA Householder + DSTERF QL, SPD Cholesky, 4-row-blocked `int16x8_t` Floyd-Warshall, RDF-2D, Ollivier-Ricci, Phonon & Diffusion fields |
| **x86-64 AVX2 + FMA3** | 256-bit (`__m256d`, `__m256i`) | **Coming Soon** | 4-lane double-precision linear algebra, 16-wide shortest-path kernels, vectorized field sweeps |
| **x86-64 AVX-512** | 512-bit (`__m512d`, `__m512i`) | **Coming Soon** | 8-lane eigensolvers, masked distance kernels, high-throughput HPC screening |
| **Portable C11 Scalar** | 64-bit IEEE-754 | **Live (Exact Parity)** | Universal fallback on Linux, macOS, Windows, and RISC-V with bit-verified agreement |

---

## Descriptor Registry Overview (4,022 Descriptors)

| Family | Examples & Scope |
|---|---|
| **Composition & Mass** | All 118 element counts, 3,111 isotope masses, exact ionic mass, valence electrons, formal charges |
| **Surface, Polarity & Lipophilicity** | Ertl TPSA, Classical TPSA, Labute ASA, 57 VSA bins (SlogP/SMR/PEOE/EState), Wildman–Crippen `WCLogP` & `MR` |
| **Abraham Solvation (MLFER)** | 6 Platts fragment parameters (`MLFER_A`, `MLFER_BH`, `MLFER_BO`, `MLFER_S`, `MLFER_E`, `MLFER_L`) in pure C |
| **2D Pharmacophores (`Pharm2D`)** | 280 site-pair counts across 7 pharmacophoric roles at bond distances 1–10 |
| **Classical Topology & Spectra** | Chi, Kappa, Hall–Kier, Wiener, Balaban J, Zagreb, E-State, BCUT, MQN (42), walk counts, atom pairs |
| **Graph Physics & Geometry (NEON)** | Discrete Ollivier-Ricci & Forman-Ricci curvature, elastic spring-network phonon spectra & thermal B-factors, heat-kernel spectral dimensions, 0D persistent homology barcodes, RDF-2D & Yukawa electrostatics |
| **Specialized Chemistry (NEON)** | VSEPR cone angles, Baeyer ring strain, NBO `n→π*` delocalization, HSAB electrophilicity, Verloop Sterimol 2D, Gordy bond force constants, local π-orbital projections |
| **Medicinal Chemistry & ADME** | QED, Veber/Egan/Ghose/Muegge/Ro3/bRo5 filters, IMHB shielding, metabolic soft spots, MCE-18 |
| **Embedded Property Estimators** | Compiled-weight C estimators `ccLogP`, `ccLogD74`, `CLogS` (always excluded in QSAR benchmarks to prevent data leakage) |

To contribute new descriptors in C, see [Extending the Descriptor Registry](descriptors.md).

---

## Accuracy Audits

Full independent numerical verification against RDKit, Open Babel, PaDEL-Descriptor, and QM9 coordinate tables is documented in [`benchmarks/qsar/README.md`](../benchmarks/qsar/README.md):

- **Core descriptors vs RDKit**: **6,962,949 / 6,962,949** exact/1e-10 matches across 57 core columns on 122,157 structures.
- **Formulas & charges vs Open Babel**: **122,163 / 122,163** structures agreed across all 118 element counts and net charge.
- **QM9 XYZ independent check**: **2,142,152 / 2,142,160** values matched across all 133,885 QM9 entries (the 8 diffs stem from 1 upstream QM9 formula mismatch).
- **Abraham MLFER vs PaDEL 2.21**: **1,008 / 1,008** exact matches on fixed controls and **78,271 / 78,306** on public Kekulé benchmarks.

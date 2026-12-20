#!/usr/bin/env python3
"""cchem, RDKit and Mordred featurizers shared by readme_benchmark.py and its fresh-process timing.

Every toolkit is imported inside the function that needs it, so a new process
pays for exactly one toolkit and nothing else. Run as a script, this file does
one featurization and exits; readme_benchmark.py times that process from outside:

    python featurizers.py cchem     <desc|desc_fp> <smiles file> <threads> <fastbatch library> <descriptor names file>
    python featurizers.py pycchem   <desc|desc_fp> <smiles file> <threads> <descriptor names file>
    python featurizers.py rdkit     <desc|desc_fp> <smiles file> <threads>
    python featurizers.py openbabel <desc|desc_fp> <smiles file> <threads>
    python featurizers.py mordred   <desc|desc_fp> <smiles file> <threads>

The SMILES file and the names file hold one entry per line. The script prints
the shape of the feature matrix it built.
"""

import ctypes
import os
import sys
import time
import warnings

N_CIRCULAR_BITS = 2048       # cchem Rogers-Hahn Morgan fingerprint, folded counts (radius 2)
N_AUTOCORR2D_BITS = 310      # cchem 2D property autocorrelation fingerprint (Broto-Moreau/Moran/Geary)
N_PHARMACOPHORE_BITS = 1024  # cchem pharmacophore fingerprint, folded counts
N_MORGAN_BITS = 2048         # RDKit Morgan counts, radius 2
N_OB_FP2_BITS = 1024         # Open Babel FP2 path fingerprint bits
OB_NUMERIC_DESCS = (
    "HBA1", "HBA2", "HBD", "MP", "MR", "MW", "TPSA",
    "abonds", "atoms", "bonds", "dbonds", "logP", "nF", "rotors", "sbonds", "tbonds",
)


def ensure_rdbase():
    """Point RDKit at a data directory that has FragmentDescriptors.csv.

    Without it RDKit exposes 132 descriptors instead of 217. Must run before the
    first `import rdkit` of a process.
    """
    import sysconfig

    current = os.environ.get("RDBASE", "")
    if os.path.exists(os.path.join(current, "Data", "FragmentDescriptors.csv")):
        return
    for candidate in (
        os.path.join(sysconfig.get_paths()["purelib"], "rdkit"),
        "/opt/homebrew/share/RDKit",
        "/opt/homebrew/lib/python3.9/site-packages/rdkit",
    ):
        if os.path.exists(os.path.join(candidate, "Data", "FragmentDescriptors.csv")):
            os.environ["RDBASE"] = candidate
            return


# ---------------------------------------------------------------------------
# cchem, through the pthreads batch driver in fastbatch.c
# ---------------------------------------------------------------------------
def cchem_width(n_names: int, include_fp: bool) -> int:
    return n_names + (N_CIRCULAR_BITS + N_AUTOCORR2D_BITS + N_PHARMACOPHORE_BITS if include_fp else 0)


def cchem_featurize_into(library, smiles, names, include_fp: bool, n_threads: int, out_pointer) -> float:
    """Fill a caller-allocated row-major buffer of doubles (rows = molecules,
    columns = cchem_width). Returns the seconds spent in the C call, which
    leaves out loading the library and registering the descriptors."""
    lib = ctypes.CDLL(str(library))
    lib.cchem_fast_init.restype = ctypes.c_int
    lib.cchem_fast_init()
    c_smiles = (ctypes.c_char_p * len(smiles))(*[s.encode("utf-8") for s in smiles])
    c_names = (ctypes.c_char_p * len(names))(*[d.encode("utf-8") for d in names])
    t0 = time.perf_counter()
    rc = lib.cchem_fast_featurize(c_smiles, len(smiles), c_names, len(names), 1 if include_fp else 0, n_threads, out_pointer)
    seconds = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"cchem_fast_featurize failed: {rc}")
    return seconds


# ---------------------------------------------------------------------------
# pycchem (Python CFFI bindings), one worker process per thread
# ---------------------------------------------------------------------------
def pycchem_chunk(args):
    """Compute cchem descriptors (and optional fingerprints) through pycchem."""
    chunk_smiles, names, include_fp = args
    import numpy as np
    import pycchem

    n_desc = len(names)
    width = cchem_width(n_desc, include_fp)
    out = np.full((len(chunk_smiles), width), np.nan, dtype=np.float32)
    off_ac = n_desc + N_CIRCULAR_BITS
    off_ph = off_ac + N_AUTOCORR2D_BITS
    for i, smi in enumerate(chunk_smiles):
        try:
            mol = pycchem.Molecule(smi)
        except Exception:
            continue
        vals = mol.descriptors(names)
        for j, name in enumerate(names):
            v = vals[name]
            if v is not None:
                fv = float(v)
                if np.isfinite(fv):
                    out[i, j] = fv
        if include_fp:
            out[i, n_desc:] = 0.0
            for fid, cnt in mol.morgan_fingerprint(radius=2).items():
                out[i, n_desc + (fid % N_CIRCULAR_BITS)] += cnt
            ac = mol.autocorr2d_fingerprint()
            out[i, off_ac:off_ph] = ac[:N_AUTOCORR2D_BITS]
            for fid, cnt in mol.pharmacophore_fingerprint(radius=2).items():
                out[i, off_ph + (fid % N_PHARMACOPHORE_BITS)] += cnt
    return out


def featurize_pycchem(smiles, names, include_fp: bool, n_threads: int):
    return _pooled(pycchem_chunk, [(chunk, names, include_fp) for chunk in spread(smiles, n_threads)], len(smiles), n_threads)


# ---------------------------------------------------------------------------
# Open Babel (16 built-in numeric OBDescriptors + optional 1,024-bit FP2)
# ---------------------------------------------------------------------------
def openbabel_chunk(args):
    chunk_smiles, include_fp = args
    import numpy as np
    from openbabel import openbabel as ob, pybel

    ob.obErrorLog.SetOutputLevel(0)
    n_desc = len(OB_NUMERIC_DESCS)
    width = n_desc + (N_OB_FP2_BITS if include_fp else 0)
    out = np.full((len(chunk_smiles), width), np.nan, dtype=np.float32)
    for i, smi in enumerate(chunk_smiles):
        try:
            mol = pybel.readstring("smi", smi)
        except Exception:
            continue
        vals = mol.calcdesc(list(OB_NUMERIC_DESCS))
        for j, name in enumerate(OB_NUMERIC_DESCS):
            v = vals.get(name)
            if isinstance(v, (int, float)) and np.isfinite(v):
                out[i, j] = float(v)
        if include_fp:
            out[i, n_desc:] = 0.0
            for b in mol.calcfp("FP2").bits:
                if 1 <= b <= N_OB_FP2_BITS:
                    out[i, n_desc + b - 1] = 1.0
    return out


def featurize_openbabel(smiles, include_fp: bool, n_threads: int):
    return _pooled(openbabel_chunk, [(chunk, include_fp) for chunk in spread(smiles, n_threads)], len(smiles), n_threads)


# ---------------------------------------------------------------------------
# RDKit and Mordred, one worker process per thread
# ---------------------------------------------------------------------------
def spread(items, n: int):
    """Deal items to n workers, round robin."""
    return [items[i::n] for i in range(n)]


def _gather(parts, n_rows: int, n: int):
    """Inverse of spread() for the per-worker result blocks."""
    import numpy as np

    out = np.empty((n_rows, parts[0].shape[1]), dtype=np.float32)
    for worker, part in enumerate(parts):
        out[worker::n] = part
    return out


def rdkit_chunk(args):
    """All RDKit descriptors, plus Morgan counts when asked for."""
    chunk_smiles, include_fp = args
    ensure_rdbase()
    import numpy as np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    warnings.filterwarnings("ignore")
    desc_fns = [fn for _, fn in Descriptors._descList]
    n_desc = len(desc_fns)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=N_MORGAN_BITS) if include_fp else None
    out = np.full((len(chunk_smiles), n_desc + (N_MORGAN_BITS if include_fp else 0)), np.nan, dtype=np.float32)
    for i, smi in enumerate(chunk_smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        for j, fn in enumerate(desc_fns):
            try:
                v = float(fn(mol))
                out[i, j] = v if np.isfinite(v) else np.nan
            except Exception:
                out[i, j] = np.nan
        if include_fp:
            out[i, n_desc:] = gen.GetCountFingerprintAsNumPy(mol).astype(np.float32)
    return out


def morgan_chunk(chunk_smiles):
    ensure_rdbase()
    import numpy as np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=N_MORGAN_BITS)
    out = np.zeros((len(chunk_smiles), N_MORGAN_BITS), dtype=np.float32)
    for i, smi in enumerate(chunk_smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            out[i] = gen.GetCountFingerprintAsNumPy(mol).astype(np.float32)
    return out


_MORDRED_CALCULATOR = None


def mordred_calculator():
    """All 2D Mordred descriptors; built once per worker process."""
    global _MORDRED_CALCULATOR
    if _MORDRED_CALCULATOR is None:
        ensure_rdbase()
        import numpy as np

        if not hasattr(np, "product"):  # Mordred 1.2 still calls the name NumPy 2 removed
            np.product = np.prod
        from mordred import Calculator, descriptors as mdesc
        from mordred._base.calculator import get_descriptors_from_module

        calc = Calculator(ignore_3D=True)
        for dcls in get_descriptors_from_module(mdesc, True):
            try:
                for d in dcls.preset():
                    if not d.require_3D:
                        calc.register(d)
            except TypeError:
                try:
                    for d in dcls.preset("1.2.0"):
                        if not d.require_3D:
                            calc.register(d)
                except Exception:
                    pass
        _MORDRED_CALCULATOR = calc
    return _MORDRED_CALCULATOR


def mordred_chunk(chunk_smiles):
    calc = mordred_calculator()
    import numpy as np
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    warnings.filterwarnings("ignore")
    out = np.full((len(chunk_smiles), len(calc.descriptors)), np.nan, dtype=np.float32)
    for i, smi in enumerate(chunk_smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            for j, val in enumerate(calc(mol)):
                try:
                    fv = float(val)
                    if np.isfinite(fv):
                        out[i, j] = fv
                except Exception:
                    pass
        except Exception:
            pass
    return out


def _pooled(chunk_fn, chunks, n_rows: int, n_threads: int):
    """Run chunk_fn in n_threads new worker processes; the clock includes starting them."""
    from concurrent.futures import ProcessPoolExecutor

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=n_threads) as pool:
        parts = list(pool.map(chunk_fn, chunks))
    out = _gather(parts, n_rows, n_threads)
    return out, time.perf_counter() - t0


def featurize_rdkit(smiles, include_fp: bool, n_threads: int):
    return _pooled(rdkit_chunk, [(chunk, include_fp) for chunk in spread(smiles, n_threads)], len(smiles), n_threads)


def morgan_counts(smiles, n_threads: int):
    return _pooled(morgan_chunk, spread(smiles, n_threads), len(smiles), n_threads)


def featurize_mordred(smiles, include_fp: bool, n_threads: int):
    """Mordred has no fingerprint of its own: with include_fp it borrows RDKit's Morgan counts."""
    out, seconds = _pooled(mordred_chunk, spread(smiles, n_threads), len(smiles), n_threads)
    if include_fp:
        import numpy as np

        fp, fp_seconds = morgan_counts(smiles, n_threads)
        return np.hstack([out, fp]), seconds + fp_seconds
    return out, seconds


# ---------------------------------------------------------------------------
# One featurization in this process, for the fresh-process timing
# ---------------------------------------------------------------------------
def main(argv):
    toolkit, mode, smiles_path, n_threads = argv[0], argv[1], argv[2], int(argv[3])
    if mode not in ("desc", "desc_fp"):
        raise SystemExit(f"unknown feature set: {mode}")
    include_fp = mode == "desc_fp"
    with open(smiles_path, encoding="utf-8") as handle:
        smiles = handle.read().split()
    if toolkit == "cchem":
        with open(argv[5], encoding="utf-8") as handle:
            names = handle.read().split()
        width = cchem_width(len(names), include_fp)
        out = (ctypes.c_double * (len(smiles) * width))()
        cchem_featurize_into(argv[4], smiles, names, include_fp, n_threads, out)
        shape = (len(smiles), width)
    elif toolkit == "pycchem":
        with open(argv[4], encoding="utf-8") as handle:
            names = handle.read().split()
        shape = featurize_pycchem(smiles, names, include_fp, n_threads)[0].shape
    elif toolkit == "rdkit":
        shape = featurize_rdkit(smiles, include_fp, n_threads)[0].shape
    elif toolkit == "openbabel":
        shape = featurize_openbabel(smiles, include_fp, n_threads)[0].shape
    elif toolkit == "mordred":
        shape = featurize_mordred(smiles, include_fp, n_threads)[0].shape
    else:
        raise SystemExit(f"unknown toolkit: {toolkit}")
    print(shape[0], shape[1])


if __name__ == "__main__":
    main(sys.argv[1:])

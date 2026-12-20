#!/usr/bin/env python3
"""QSAR accuracy and featurization speed of cchem against RDKit, Mordred and PaDEL.

Four regression panels (RMSE, R2), four classification panels (ROC) and one
throughput test, under two feature sets: descriptors, and descriptors plus
fingerprints. Every toolkit gets the same molecules, the same deterministic
5-fold Bemis-Murcko scaffold folds and the same fixed LightGBM parameters.

What cchem is not allowed to use
--------------------------------
Everywhere:
  - its fitted estimators (ccLogP, ccLogD74, CLogS) and the two rules that call
    them (GoldenTrianglePass, CNS_MPO_Wager);
  - published equations that predict a benchmark endpoint directly
    (ESOL_LogS, BBB_LogBB_Clark, CNS_MPO);
  - the 60 SMILES text and hash features.
On the development panels (ESOL, Lipophilicity, FreeSolv, BACE):
  - every descriptor family that was designed or selected with feedback from
    those panels (the qsar_* modules and pi_response, see their file headers and
    context.md), and the other families original to cchem that were added in
    the same campaign (pharm2d, adme_ext, physchem_graph, noncovalent);
  - the pharmacophore fingerprint, which shares its site definitions with
    pharm2d. Only the circular fingerprint is kept.
  What remains there are descriptors with a published definition, listed module
  by module in PUBLISHED_DEFINITION_MODULES. A module added to cchem later is
  left out of these panels until it is reviewed and added to that list.
BBBP, ClinTox and Tox21 were never used while developing cchem, so the full
descriptor set (minus the "everywhere" list) and both fingerprints run on them.

For transparency the development panels are also scored with the full set; it
is stored as "cchem_all" and is not a leakage-free number.

Speed
-----
Two numbers per toolkit and feature set, on the 1,513 BACE molecules with 8
threads or worker processes, all taken in one sitting (run this on an idle
machine):
  - fresh process: a new process per toolkit, timed from launch until the
    feature matrix is in memory. Interpreter or JVM start, imports, worker
    start-up and the computation all count (featurizers.py is that process);
  - warm: workers already started and warmed on a few molecules, median of
    several passes over the whole set.
PaDEL is a command-line Java program that starts a new JVM for every job, so
it only has the first number. cchem computes every registered descriptor here.

    python benchmarks/qsar/readme_benchmark.py               # everything
    python benchmarks/qsar/readme_benchmark.py --skip-speed  # accuracy only
    python benchmarks/qsar/plot_readme_benchmarks.py         # figures, site data, README numbers

Needs RDKit, Mordred, LightGBM, Java and PaDEL-Descriptor 2.21 unpacked in
build/qsar/padel (http://www.yapcwsoft.com/dd/padeldescriptor/). The public
tables are downloaded on first use and checked against pinned SHA-256 digests.

Features and scores are cached (build/qsar/readme_cache, or $CCHEM_BENCH_CACHE),
so an interrupted run resumes where it stopped.
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from featurizers import (  # benchmarks/qsar/featurizers.py
    N_AUTOCORR2D_BITS, N_CIRCULAR_BITS, N_PHARMACOPHORE_BITS, N_MORGAN_BITS,
    cchem_featurize_into, cchem_width, ensure_rdbase,
    featurize_mordred, featurize_rdkit, morgan_chunk, morgan_counts, mordred_chunk,
    openbabel_chunk, pycchem_chunk, rdkit_chunk, spread,
)

ensure_rdbase()  # before the first import of rdkit: all 217 descriptors, not 132

import lightgbm as lgb
import numpy as np
if not hasattr(np, "product"):
    np.product = np.prod
import pandas as pd
import pycchem
from scipy import stats as sp_stats
import sklearn
import xgboost as xgb
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import mean_squared_error, r2_score, roc_auc_score, roc_curve
from sklearn.preprocessing import StandardScaler

from datasets import BASE_URL, EGFR_URL, SOURCES, verified_file  # benchmarks/qsar/datasets.py

RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "build" / "qsar" / "data"
PADEL_JAR = ROOT / "build" / "qsar" / "padel" / "PaDEL-Descriptor.jar"
FASTBATCH_SRC = Path(__file__).with_name("fastbatch.c")
FASTBATCH_LIB = ROOT / "build" / "qsar" / ("libcchem_fastbatch.dylib" if sys.platform == "darwin" else "libcchem_fastbatch.so")
CCHEM_STATIC_LIB = ROOT / "build" / "libcchem_lib.a"
MODULES_TSV = Path(__file__).with_name("descriptor_modules.tsv")
FEATURIZERS = Path(__file__).with_name("featurizers.py")
CACHE_DIR = Path(os.environ.get("CCHEM_BENCH_CACHE", ROOT / "build" / "qsar" / "readme_cache"))
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = ROOT / "benchmarks" / "qsar" / "readme_benchmark_results.json"

N_THREADS = 8

# SHA-256 of the files as served by the MoleculeNet bucket (BASE_URL); the four
# regression tables are pinned in datasets.py.
DATA_DIGESTS = {name: digest for name, digest, _, _ in SOURCES.values()} | {
    "BBBP.csv": "d07a38487aeac5cee5508413e468043ef3097451d2a112701c2d60be9ec6b662",
    "clintox.csv.gz": "7324a84a180ad9068d3847677c85d58e8432e82b3ae6ac95cf0e98b3a58d9697",
    "sider.csv": "71efc6ac4ca82d6545bc512509863281be0f17234afd7adaf71a71899988302e",
    "tox21.csv.gz": "45d09792492ce049039dd24aa27b07fc79ce20c573187d4d90bcd178c0c0d360",
}


def data_file(name: str) -> Path:
    """Local copy of a public table, downloaded on first use and checked against its digest."""
    base = EGFR_URL if name == "EGFR_compounds.csv" else BASE_URL
    return verified_file(DATA_DIR / name, base + name, DATA_DIGESTS[name])

# Explicit zero-leakage exclusion sets for cchem
EXCLUDED_TRAINED_MODELS = {
    "ccLogP",           # embedded ML estimator trained on local logp.csv
    "ccLogD74",         # embedded ML estimator trained on local logd.csv
    "CLogS",            # embedded ML estimator trained on local solubility.csv (overlaps ESOL)
    "GoldenTrianglePass",  # invokes ccLogD74 internally
    "CNS_MPO_Wager",       # invokes ccLogD74 internally
}
EXCLUDED_EMPIRICAL_ENDPOINTS = {
    "ESOL_LogS",        # Delaney (2004) analytical ESOL equation fitted on ESOL
    "BBB_LogBB_Clark",  # Clark (1999) blood-brain barrier logBB empirical equation
    "CNS_MPO",          # CNS multiparameter optimization heuristic
}
EXCLUDED_TEXT_HASH = {
    # bitstring.c (30)
    "LowercaseRatio", "CaseAlternation", "Bit5Sum", "CaseEntropy",
    "BitColumnSum", "BitColumnVariance", "HighNibbleSum", "LowNibbleSum",
    "NibbleRatio", "HammingDistanceSum", "MeanHammingDistance", "XORChainValue",
    "BitTransitions", "TotalPopcount", "MeanPopcount", "PopcountVariance",
    "BitDensity", "StructureCharCount", "DigitCount", "BranchDepth",
    "ShannonEntropy", "UniqueCharCount", "StringLength", "DJB2Hash",
    "CharacterSum", "HeteroCharSum", "CarbonCharRatio", "ENegPopcount",
    "WeightedElemSum", "MeanCharValue",
    # hash.c (30)
    "HashFull0", "HashFull1", "HashFull2", "HashBigram", "HashTrigram",
    "HashQuadgram", "HashAromatic", "HashAliphatic", "HashHetero", "HashRing",
    "HashBranch", "MinHash0", "MinHash1", "MinHash2", "MinHash3", "MinHash4",
    "MinHash5", "MinHash6", "MinHash7", "HashWindowMin", "HashWindowMax",
    "HashWindowMean", "HashPosWeight", "HashXorChain", "HashTransition",
    "HashAcidic", "HashBasic", "HashEntropy", "HashMinVar", "HashIonizable",
}
ALL_EXCLUDED_CCHEM = EXCLUDED_TRAINED_MODELS | EXCLUDED_EMPIRICAL_ENDPOINTS | EXCLUDED_TEXT_HASH

# Panels that were used while cchem's own descriptor families were developed.
DEVELOPMENT_PANELS = {"esol", "lipo", "freesolv", "bace_reg", "bace_cls"}
# Modules whose headers or reports document design or selection against those panels.
PANEL_INFORMED_MODULES = {
    "qsar_simd", "qsar_orig", "qsar_bitopic", "qsar_tensor", "qsar_physics", "qsar_infogeo",
    "qsar_binding", "qsar_topo_fields", "qsar_frontier", "qsar_frontier2", "qsar_context",
    "pi_response", "qsar_chemphys", "qsar_bitgraph",
}
# Other families original to cchem from the same campaign. No record ties them to a
# panel, but they have no published definition either, so they are removed as well.
UNDOCUMENTED_ORIGINAL_MODULES = {"pharm2d", "adme_ext", "physchem_graph", "noncovalent"}
# The only modules cchem may use on a development panel: descriptors whose
# definition comes from the literature. An allow-list on purpose: a module added
# later stays out of those panels until someone reviews it and lists it here.
PUBLISHED_DEFINITION_MODULES = {
    "counts", "logp", "ratios", "electronic", "steric", "energetic", "acidbase",
    "topology", "fractional", "graph", "autocorrelations",
    "functional", "pharmacophore", "mqn", "estate", "vsa", "chi", "atompairs", "bcut", "zagreb",
    "infocontent", "walkcounts", "estate_sums", "eta", "ringcomplexity", "cpsa", "bcut_ext", "moments",
    "aromatic", "atompairs_ext", "framework", "constitutional", "mlfer", "medchem", "general_ext",
    "qsar_classic", "qsar_classic2", "rdkit_classic", "rdkit_fragments",
}


def descriptor_modules() -> dict[str, str]:
    """Registering module of every descriptor (see descriptor_modules.py)."""
    rows = [line.split("\t") for line in MODULES_TSV.read_text().splitlines()[1:] if line]
    table = {name: module for module, name in rows}
    registered = set(pycchem.list_descriptors())
    if set(table) != registered:
        raise RuntimeError("descriptor_modules.tsv is stale: run benchmarks/qsar/descriptor_modules.py")
    return table


def cchem_column_mask(panel_key: str, include_fp: bool, everything: bool) -> np.ndarray:
    """Columns of the cached cchem matrix that the protocol allows on a panel."""
    names = get_clean_cchem_descriptors()
    n_fp = N_CIRCULAR_BITS + N_AUTOCORR2D_BITS + N_PHARMACOPHORE_BITS if include_fp else 0
    mask = np.ones(len(names) + n_fp, dtype=bool)
    if everything or panel_key not in DEVELOPMENT_PANELS:
        return mask
    modules = descriptor_modules()
    mask[: len(names)] = [modules[name] in PUBLISHED_DEFINITION_MODULES for name in names]
    if include_fp:
        mask[len(names) + N_CIRCULAR_BITS + N_AUTOCORR2D_BITS:] = False
    return mask

# Fixed ML hyperparameters (identical across all toolkits & panels)
LGBM_PARAMS = dict(
    n_estimators=500,
    learning_rate=0.05,
    num_leaves=31,
    max_depth=6,
    subsample=0.8,
    subsample_freq=1,
    colsample_bytree=0.35,
    min_child_samples=20,
    reg_alpha=0.1,
    reg_lambda=1.0,
    random_state=42,
    n_jobs=N_THREADS,
    verbosity=-1,
)

XGB_PARAMS = dict(
    n_estimators=500,
    learning_rate=0.05,
    max_depth=6,
    subsample=0.8,
    colsample_bytree=0.35,
    reg_alpha=0.1,
    reg_lambda=1.0,
    tree_method="hist",
    random_state=42,
    n_jobs=N_THREADS,
    verbosity=0,
)

RF_PARAMS = dict(
    n_estimators=300,
    max_features="sqrt",
    min_samples_leaf=2,
    random_state=42,
    n_jobs=N_THREADS,
)

MODEL_SPECS = [
    ("lgbm", "LightGBM"),
    ("xgb", "XGBoost"),
    ("rf", "Random Forest"),
    ("linear", "Ridge / Logistic"),
]

# ---------------------------------------------------------------------------
# Deterministic Bemis-Murcko 5-fold scaffold split
# ---------------------------------------------------------------------------
def murcko_folds(smiles_list: list[str], n_folds: int = 5) -> np.ndarray:
    scaffolds = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            scaffolds.append("")
        else:
            scaffolds.append(MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False))
    remaining = np.full(n_folds, len(scaffolds) / n_folds, dtype=float)
    alloc = {}
    for key, sz in sorted(Counter(scaffolds).items(), key=lambda kv: (-kv[1], kv[0])):
        f = int(np.argmax(remaining))
        alloc[key] = f
        remaining[f] -= sz
    return np.array([alloc[g] for g in scaffolds], dtype=np.int32)


def load_panel(name: str):
    if name == "esol":
        df = pd.read_csv(data_file("delaney-processed.csv"))
        smiles = [str(s).strip() for s in df["smiles"]]
        y = df["measured log solubility in mols per litre"].to_numpy(dtype=np.float64)
        task = "regression"
    elif name == "lipo":
        df = pd.read_csv(data_file("Lipophilicity.csv"))
        smiles = [str(s).strip() for s in df["smiles"]]
        y = df["exp"].to_numpy(dtype=np.float64)
        task = "regression"
    elif name == "freesolv":
        df = pd.read_csv(data_file("SAMPL.csv"))
        smiles = [str(s).strip() for s in df["smiles"]]
        y = df["expt"].to_numpy(dtype=np.float64)
        task = "regression"
    elif name == "bace_reg":
        df = pd.read_csv(data_file("bace.csv"))
        smiles = [str(s).strip() for s in df["mol"]]
        y = df["pIC50"].to_numpy(dtype=np.float64)
        task = "regression"
    elif name == "egfr_reg":
        df = pd.read_csv(data_file("EGFR_compounds.csv"))
        keep_s, keep_y = [], []
        for s, v in zip(df["smiles"], df["pIC50"]):
            s = str(s).strip()
            if pd.notna(v) and Chem.MolFromSmiles(s) is not None:
                keep_s.append(s)
                keep_y.append(float(v))
        smiles, y = keep_s, np.array(keep_y, dtype=np.float64)
        task = "regression"
    elif name == "bace_cls":
        df = pd.read_csv(data_file("bace.csv"))
        smiles = [str(s).strip() for s in df["mol"]]
        y = df["Class"].to_numpy(dtype=np.int32)
        task = "classification"
    elif name == "bbbp":
        df = pd.read_csv(data_file("BBBP.csv"))
        keep_s, keep_y = [], []
        for s, v in zip(df["smiles"], df["p_np"]):
            s = str(s).strip()
            if Chem.MolFromSmiles(s) is not None and pd.notna(v):
                keep_s.append(s)
                keep_y.append(int(v))
        smiles, y = keep_s, np.array(keep_y, dtype=np.int32)
        task = "classification"
    elif name == "clintox":
        df = pd.read_csv(data_file("clintox.csv.gz"))
        keep_s, keep_y = [], []
        for s, v in zip(df["smiles"], df["CT_TOX"]):
            s = str(s).strip()
            if Chem.MolFromSmiles(s) is not None and pd.notna(v):
                keep_s.append(s)
                keep_y.append(int(v))
        smiles, y = keep_s, np.array(keep_y, dtype=np.int32)
        task = "classification"
    elif name in ("sider_hep", "sider_immune"):
        df = pd.read_csv(data_file("sider.csv"))
        col = "Hepatobiliary disorders" if name == "sider_hep" else "Immune system disorders"
        keep_s, keep_y = [], []
        for s, v in zip(df["smiles"], df[col]):
            s = str(s).strip()
            if pd.notna(v) and Chem.MolFromSmiles(s) is not None:
                keep_s.append(s)
                keep_y.append(int(v))
        smiles, y = keep_s, np.array(keep_y, dtype=np.int32)
        task = "classification"
    elif name == "tox21_srmmp":
        df = pd.read_csv(data_file("tox21.csv.gz"))
        keep_s, keep_y = [], []
        for s, v in zip(df["smiles"], df["SR-MMP"]):
            s = str(s).strip()
            if pd.notna(v) and Chem.MolFromSmiles(s) is not None:
                keep_s.append(s)
                keep_y.append(int(v))
        smiles, y = keep_s, np.array(keep_y, dtype=np.int32)
        task = "classification"
    else:
        raise ValueError(name)
    folds = murcko_folds(smiles, 5)
    return smiles, y, folds, task


# ---------------------------------------------------------------------------
# Featurizers (with disk caching + exact wall-clock timing)
# ---------------------------------------------------------------------------
def get_clean_cchem_descriptors() -> list[str]:
    all_d = pycchem.list_descriptors()
    clean = [d for d in all_d if d not in ALL_EXCLUDED_CCHEM]
    return clean


def ensure_fastbatch() -> Path:
    """Build the small pthreads batch driver around the C API if it is missing or stale."""
    newest = max(FASTBATCH_SRC.stat().st_mtime, CCHEM_STATIC_LIB.stat().st_mtime)
    if not FASTBATCH_LIB.exists() or FASTBATCH_LIB.stat().st_mtime < newest:
        FASTBATCH_LIB.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["cc", "-O3", "-std=c11", "-shared", "-fPIC", "-I", str(ROOT / "include"),
             str(FASTBATCH_SRC), str(CCHEM_STATIC_LIB), "-lm", "-lpthread", "-o", str(FASTBATCH_LIB)],
            check=True,
        )
    return FASTBATCH_LIB


def featurize_cchem(smiles: list[str], include_fp: bool, n_threads: int = N_THREADS, descs: list[str] | None = None):
    """cchem features as float32, and the seconds spent in the C call."""
    if descs is None:
        descs = get_clean_cchem_descriptors()
    out = np.empty((len(smiles), cchem_width(len(descs), include_fp)), dtype=np.float64)
    dt = cchem_featurize_into(ensure_fastbatch(), smiles, descs, include_fp, n_threads,
                              out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return out.astype(np.float32), dt


def _padel_run_batch(smiles_indexed: list[tuple[int, str]], include_fp: bool, n_threads: int, fp_only: bool, idle_timeout_s: float = 10.0, max_wall_s: float | None = None):
    """Run PaDEL once on a list of (orig_idx, smiles), without -maxruntime (Java 21 safe).

    The JVM is stopped if out.csv stops growing for idle_timeout_s (PaDEL can
    hang on a molecule) or when max_wall_s is reached. Returns the rows it
    wrote, the seconds it ran, the number of feature columns and why it was
    stopped: None, "stalled" or "wall". Molecules without a row are the
    caller's to retry.
    """
    cut = None
    if not smiles_indexed:
        return {}, 0.0, None, cut
    with tempfile.TemporaryDirectory() as td:
        smi_path = os.path.join(td, "in.smi")
        out_csv = os.path.join(td, "out.csv")
        with open(smi_path, "w", encoding="utf-8") as f:
            for orig_i, s in smiles_indexed:
                f.write(f"{s}\tmol_{orig_i}\n")
        cmd = [
            "java", "-Djava.awt.headless=true", "-Xmx4g",
            "-jar", str(PADEL_JAR),
        ]
        if not fp_only:
            cmd.append("-2d")
        if include_fp or fp_only:
            cmd.append("-fingerprints")
        cmd += [
            "-detectaromaticity",
            "-dir", smi_path,
            "-file", out_csv,
            "-threads", str(n_threads),
        ]
        t0 = time.perf_counter()
        proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        last_size = -1
        last_growth = time.perf_counter()
        stalled_at = None
        max_wall = max_wall_s or max(60.0, 0.35 * len(smiles_indexed))
        while proc.poll() is None:
            time.sleep(0.5)
            now = time.perf_counter()
            sz = os.path.getsize(out_csv) if os.path.exists(out_csv) else 0
            if sz > last_size:
                last_size = sz
                last_growth = now
            # Give JVM initial 15s warmup before enforcing idle watchdog
            if (now - t0) > 15.0 and last_size > 100 and (now - last_growth) >= idle_timeout_s:
                proc.terminate()
                try:
                    proc.wait(timeout=3)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
                stalled_at = last_growth
                cut = "stalled"
                break
            if (now - t0) > max_wall:
                proc.kill()
                proc.wait()
                cut = "wall"
                break
        dt = (stalled_at if stalled_at is not None else time.perf_counter()) - t0
        if os.path.exists(out_csv) and os.path.getsize(out_csv) > 10:
            try:
                df = pd.read_csv(out_csv, low_memory=False, on_bad_lines="skip")
                feat_cols = [c for c in df.columns if c != "Name"]
                df_num = df[feat_cols].apply(pd.to_numeric, errors="coerce")
                vals = np.array(df_num.to_numpy(dtype=np.float32), copy=True)
                rows_map = {}
                for r_i, nm in enumerate(df["Name"]):
                    s_nm = str(nm)
                    if s_nm.startswith("mol_"):
                        try:
                            orig_i = int(s_nm[4:])
                        except ValueError:
                            continue
                        row = vals[r_i]
                        row[~np.isfinite(row)] = np.nan
                        rows_map[orig_i] = row
                return rows_map, dt, len(feat_cols), cut
            except Exception:
                pass
    return {}, 0.0, None, cut


def featurize_padel(smiles: list[str], include_fp: bool, n_threads: int = N_THREADS, fp_only: bool = False):
    """PaDEL features, up to 1,000 molecules per JVM.

    When a JVM is stopped before the end of its batch, the molecules it had not
    finished go back in the queue. After a stall, the n_threads molecules that
    were in flight are first tried one at a time with 30 s each, so the one
    PaDEL hangs on cannot take the others down again. Only molecules PaDEL
    itself fails on are left without features.
    """
    queue = list(enumerate(smiles))
    all_rows = {}
    total_dt = 0.0
    n_cols = None

    def run(chunk, threads, idle_timeout_s):
        nonlocal total_dt, n_cols
        rows_map, dt, nc, cut = _padel_run_batch(chunk, include_fp, threads, fp_only, idle_timeout_s=idle_timeout_s)
        all_rows.update(rows_map)
        total_dt += dt
        if nc is not None:
            n_cols = nc
        return cut, [item for item in chunk if item[0] not in rows_map]

    while queue:
        chunk, queue = queue[:1000], queue[1000:]
        cut, unfinished = run(chunk, n_threads, 10.0)
        if cut == "stalled":
            for item in unfinished[:n_threads]:
                run([item], 1, 30.0)
            unfinished = unfinished[n_threads:]
        if cut is not None:
            if len(unfinished) == len(chunk):
                raise RuntimeError(f"PaDEL made no progress on a batch of {len(chunk)} molecules")
            queue = unfinished + queue
    if n_cols is None:
        raise RuntimeError("PaDEL produced 0 valid batches")
    mat = np.full((len(smiles), n_cols), np.nan, dtype=np.float32)
    for orig_i, row in all_rows.items():
        if len(row) == n_cols:
            mat[orig_i] = row
    return mat, total_dt


def get_features_cached(panel_key: str, toolkit: str, include_fp: bool, smiles: list[str]):
    # Share cache for panels with identical SMILES (bace_reg/bace_cls, sider_hep/sider_immune)
    if panel_key.startswith("bace"):
        smi_key = "bace"
    elif panel_key.startswith("sider"):
        smi_key = "sider"
    else:
        smi_key = panel_key
    mode = "desc_fp" if include_fp else "desc"
    npy_path = CACHE_DIR / f"{smi_key}__{toolkit}__{mode}.npy"
    meta_path = CACHE_DIR / f"{smi_key}__{toolkit}__{mode}.json"
    # A cchem matrix is only as good as the registry it was computed with.
    columns = hashlib.sha1("\n".join(get_clean_cchem_descriptors()).encode()).hexdigest()[:16] if toolkit == "cchem" else None
    if npy_path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text())
        if meta.get("n_rows") == len(smiles) and meta.get("columns") == columns:
            return np.load(npy_path), meta["elapsed_s"]
    if toolkit == "cchem":  # scores computed from an older matrix go with it
        for stale in CACHE_DIR.glob(f"eval_*{smi_key}*__cchem*__{mode}.json"):
            stale.unlink()

    # Reuse cached descriptors when building desc_fp for slow external toolkits
    if toolkit == "mordred" and include_fp:
        base_x, base_dt = get_features_cached(panel_key, "mordred", False, smiles)
        fp_x, fp_dt = morgan_counts(smiles, N_THREADS)
        X = np.hstack([base_x, fp_x])
        dt = base_dt + fp_dt
    elif toolkit == "padel" and include_fp:
        base_x, base_dt = get_features_cached(panel_key, "padel", False, smiles)
        fp_x, fp_dt = featurize_padel(smiles, include_fp=True, n_threads=N_THREADS, fp_only=True)
        X = np.hstack([base_x, fp_x])
        dt = base_dt + fp_dt
    elif toolkit == "cchem":
        X, dt = featurize_cchem(smiles, include_fp, N_THREADS)
    elif toolkit == "rdkit":
        X, dt = featurize_rdkit(smiles, include_fp, N_THREADS)
    elif toolkit == "mordred":
        X, dt = featurize_mordred(smiles, include_fp, N_THREADS)
    elif toolkit == "padel":
        X, dt = featurize_padel(smiles, include_fp, N_THREADS)
    else:
        raise ValueError(toolkit)

    # Clean +/-inf to NaN and clip extreme float32 overflows
    X = np.where(np.isfinite(X), X, np.nan).astype(np.float32)
    np.save(npy_path, X)
    meta_path.write_text(json.dumps({"n_rows": len(smiles), "n_cols": int(X.shape[1]), "elapsed_s": dt, "columns": columns}))
    return X, dt


# ---------------------------------------------------------------------------
# Fixed-hyperparameter 5-fold scaffold CV evaluation (LightGBM, XGBoost, RF, Ridge/Logistic)
# ---------------------------------------------------------------------------
def evaluate_cv(X: np.ndarray, y: np.ndarray, folds: np.ndarray, task: str, model_id: str = "lgbm"):
    # Drop columns that are all-NaN or strictly constant across dataset
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        col_min = np.nanmin(X, axis=0)
        col_max = np.nanmax(X, axis=0)
    keep = np.isfinite(col_min) & np.isfinite(col_max) & ((col_max - col_min) > 1e-12)
    Xk = np.ascontiguousarray(X[:, keep], dtype=np.float32)

    oof = np.zeros(len(y), dtype=np.float64)
    fold_metrics = []
    for f in range(5):
        te = folds == f
        tr = ~te
        X_tr, X_te = Xk[tr], Xk[te]
        if model_id in ("rf", "linear"):
            imp = SimpleImputer(strategy="median")
            X_tr = imp.fit_transform(X_tr)
            X_te = imp.transform(X_te)
            if model_id == "linear":
                scaler = StandardScaler()
                X_tr = np.clip(scaler.fit_transform(X_tr), -10.0, 10.0)
                X_te = np.clip(scaler.transform(X_te), -10.0, 10.0)
        if task == "regression":
            if model_id == "lgbm":
                model = lgb.LGBMRegressor(**LGBM_PARAMS)
            elif model_id == "xgb":
                model = xgb.XGBRegressor(**XGB_PARAMS)
            elif model_id == "rf":
                model = RandomForestRegressor(**RF_PARAMS)
            elif model_id == "linear":
                model = Ridge(alpha=100.0)
            else:
                raise ValueError(model_id)
            model.fit(X_tr, y[tr])
            pred = model.predict(X_te)
            oof[te] = pred
            fold_metrics.append({
                "rmse": float(np.sqrt(mean_squared_error(y[te], pred))),
                "r2": float(r2_score(y[te], pred)),
            })
        else:
            if model_id == "lgbm":
                model = lgb.LGBMClassifier(**LGBM_PARAMS)
            elif model_id == "xgb":
                model = xgb.XGBClassifier(**XGB_PARAMS, eval_metric="logloss")
            elif model_id == "rf":
                model = RandomForestClassifier(**RF_PARAMS)
            elif model_id == "linear":
                model = LogisticRegression(C=0.1, max_iter=1000, solver="lbfgs")
            else:
                raise ValueError(model_id)
            model.fit(X_tr, y[tr])
            pred = model.predict_proba(X_te)[:, 1]
            oof[te] = pred
            fold_metrics.append({
                "roc_auc": float(roc_auc_score(y[te], pred)),
            })

    if task == "regression":
        rmse = float(np.sqrt(mean_squared_error(y, oof)))
        r2 = float(r2_score(y, oof))
        return {
            "rmse": rmse,
            "r2": r2,
            "fold_rmse_mean": float(np.mean([m["rmse"] for m in fold_metrics])),
            "fold_rmse_std": float(np.std([m["rmse"] for m in fold_metrics])),
            "fold_r2_mean": float(np.mean([m["r2"] for m in fold_metrics])),
            "n_features_total": int(X.shape[1]),
            "n_features_active": int(keep.sum()),
        }, oof
    else:
        auc = float(roc_auc_score(y, oof))
        fpr, tpr, _ = roc_curve(y, oof)
        grid_n = 121 if model_id == "lgbm" else 61
        grid_fpr = np.linspace(0.0, 1.0, grid_n)
        grid_tpr = np.interp(grid_fpr, fpr, tpr)
        grid_tpr[0] = 0.0
        grid_tpr[-1] = 1.0
        return {
            "roc_auc": auc,
            "fold_auc_mean": float(np.mean([m["roc_auc"] for m in fold_metrics])),
            "fold_auc_std": float(np.std([m["roc_auc"] for m in fold_metrics])),
            "roc_fpr": [round(float(v), 5) for v in grid_fpr],
            "roc_tpr": [round(float(v), 5) for v in grid_tpr],
            "n_features_total": int(X.shape[1]),
            "n_features_active": int(keep.sum()),
        }, oof


# ---------------------------------------------------------------------------
# Paired statistical significance tests (Bootstrap RMSE + Exact DeLong ROC AUC)
# ---------------------------------------------------------------------------
def _sig_stars(p: float) -> str:
    if not np.isfinite(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _holm_adjust(pvals: dict[str, float]) -> dict[str, float]:
    """Holm-Bonferroni step-down adjustment across a small dict of comparisons."""
    items = sorted(pvals.items(), key=lambda kv: (1.0 if not np.isfinite(kv[1]) else kv[1]))
    m = len(items)
    adj, running = {}, 0.0
    for rank, (k, p) in enumerate(items):
        val = 1.0 if not np.isfinite(p) else min(1.0, p * (m - rank))
        running = max(running, val)
        adj[k] = running
    return adj


def paired_rmse_significance(y: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray, n_boot: int = 10000) -> dict:
    """Paired bootstrap test on ΔRMSE = RMSE(a) - RMSE(b) + Wilcoxon on squared errors."""
    se_a = (y - pred_a) ** 2
    se_b = (y - pred_b) ** 2
    delta_obs = float(np.sqrt(np.mean(se_a)) - np.sqrt(np.mean(se_b)))

    rng = np.random.default_rng(42)
    n = len(y)
    # Vectorized chunked bootstrap to keep peak RAM small
    diffs = np.empty(n_boot, dtype=np.float64)
    step = 1000
    for start in range(0, n_boot, step):
        k = min(step, n_boot - start)
        idx = rng.integers(0, n, size=(k, n))
        diffs[start:start + k] = np.sqrt(se_a[idx].mean(axis=1)) - np.sqrt(se_b[idx].mean(axis=1))

    ci_lo, ci_hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
    # Two-sided paired bootstrap p-value (centered null)
    p_pos = float(np.mean(diffs >= 0.0))
    p_neg = float(np.mean(diffs <= 0.0))
    p_boot = float(min(1.0, 2.0 * min(p_pos, p_neg)))
    if p_boot == 0.0:
        p_boot = 1.0 / (n_boot + 1)

    try:
        diff_se = se_a - se_b
        p_wilcoxon = float(sp_stats.wilcoxon(diff_se).pvalue) if np.any(diff_se != 0) else 1.0
    except Exception:
        p_wilcoxon = 1.0

    return {
        "test": "paired_bootstrap",
        "delta": round(delta_obs, 5),
        "ci95": [round(ci_lo, 5), round(ci_hi, 5)],
        "p_value": float(f"{p_boot:.3e}"),
        "p_wilcoxon": float(f"{p_wilcoxon:.3e}"),
        "cchem_better": delta_obs < 0.0,
    }


def _compute_midrank(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x)
    z = x[order]
    n = len(x)
    t = np.zeros(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j < n and z[j] == z[i]:
            j += 1
        t[i:j] = 0.5 * (i + j - 1) + 1.0
        i = j
    out = np.empty(n, dtype=np.float64)
    out[order] = t
    return out


def paired_delong_significance(y: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray) -> dict:
    """Exact two-sided DeLong test (Sun & Xu 2014) for correlated ROC AUCs."""
    pos = y == 1
    neg = ~pos
    m = int(pos.sum())
    n = int(neg.sum())
    preds = np.vstack([pred_a, pred_b])
    tx = np.empty((2, m), dtype=np.float64)
    ty = np.empty((2, n), dtype=np.float64)
    tz = np.empty((2, m + n), dtype=np.float64)
    for r in range(2):
        xp = preds[r, pos]
        xn = preds[r, neg]
        tx[r] = _compute_midrank(xp)
        ty[r] = _compute_midrank(xn)
        tz[r] = _compute_midrank(np.concatenate([xp, xn]))
    aucs = (tz[:, :m].sum(axis=1) - m * (m + 1.0) / 2.0) / (m * n)
    v01 = (tz[:, :m] - tx) / n
    v10 = 1.0 - (tz[:, m:] - ty) / m
    sx = np.cov(v01)
    sy = np.cov(v10)
    cov = sx / m + sy / n
    delta = float(aucs[0] - aucs[1])
    var = float(cov[0, 0] + cov[1, 1] - 2.0 * cov[0, 1])
    if var <= 1e-18:
        se = 0.0
        z = 0.0
        p = 1.0
    else:
        se = float(np.sqrt(var))
        z = delta / se
        p = float(2.0 * sp_stats.norm.sf(abs(z)))
    return {
        "test": "delong",
        "delta": round(delta, 5),
        "ci95": [round(delta - 1.959964 * se, 5), round(delta + 1.959964 * se, 5)],
        "z": round(float(z), 3),
        "p_value": float(f"{p:.3e}"),
        "cchem_better": delta > 0.0,
    }


def _warm(_):
    time.sleep(0.4)
    return os.getpid()


def _warm_pool_seconds(chunk_fn, chunks_for, smiles, repeats: int):
    """Median wall time of chunk_fn over N_THREADS worker processes that are already running.

    Interpreter start-up, imports and (for Mordred) building the calculator are
    paid before the clock starts, as cchem's own warm-up is.
    """
    chunks = chunks_for(smiles)
    with ProcessPoolExecutor(max_workers=N_THREADS) as pool:
        list(pool.map(_warm, range(N_THREADS)))
        list(pool.map(chunk_fn, chunks_for(smiles[: 2 * N_THREADS])))
        times = []
        for _ in range(repeats):
            t0 = time.perf_counter()
            parts = list(pool.map(chunk_fn, chunks))
            times.append(time.perf_counter() - t0)
    return float(np.median(times)), int(parts[0].shape[1])


def _fresh_process_seconds(toolkit: str, mode: str, smiles_path: Path, n_molecules: int, repeats: int, extra=()):
    """Median wall time of `python featurizers.py ...` run in a new process each time."""
    command = [sys.executable, str(FEATURIZERS), toolkit, mode, str(smiles_path), str(N_THREADS), *map(str, extra)]
    times, n_features = [], None
    for _ in range(repeats):
        t0 = time.perf_counter()
        done = subprocess.run(command, capture_output=True, text=True, check=True)
        times.append(time.perf_counter() - t0)
        rows, n_features = (int(v) for v in done.stdout.split())
        if rows != n_molecules:
            raise RuntimeError(f"{toolkit} {mode}: {rows} rows for {n_molecules} molecules")
    return float(np.median(times)), n_features


def run_speed_benchmark(smiles: list[str]):
    """Throughput on one set of molecules, N_THREADS threads or processes per toolkit.

    Each entry has a "fresh" timing (new process, start-up included) and, except
    for PaDEL, a "warm" one (workers already running). cchem computes every
    registered descriptor. Mordred has no fingerprint of its own and borrows
    RDKit's Morgan counts, as in the accuracy runs. PaDEL runs last: its two jobs
    take minutes and heat the machine.
    """
    n = len(smiles)
    all_descriptors = pycchem.list_descriptors()
    library = ensure_fastbatch()
    modes = [(False, "desc"), (True, "desc_fp")]

    def timing(seconds, repeats, n_features, n_done=n):
        mps = n_done / seconds
        return {
            "seconds": round(seconds, 4),
            "mol_per_sec": round(mps, 1),
            "desc_per_sec": round(mps * n_features, 1),
            "repeats": repeats,
        }

    speed = {mode: {} for _, mode in modes}
    with tempfile.TemporaryDirectory() as td:
        smiles_path, names_path = Path(td) / "smiles.txt", Path(td) / "names.txt"
        smiles_path.write_text("\n".join(smiles) + "\n")
        names_path.write_text("\n".join(all_descriptors) + "\n")

        morgan_warm, _ = _warm_pool_seconds(morgan_chunk, lambda items: spread(items, N_THREADS), smiles, repeats=3)
        mordred_warm, mordred_cols = _warm_pool_seconds(mordred_chunk, lambda items: spread(items, N_THREADS), smiles, repeats=3)
        for include_fp, mode in modes:
            fresh, cols = _fresh_process_seconds("cchem", mode, smiles_path, n, 5, extra=(library, names_path))
            featurize_cchem(smiles[:64], include_fp, N_THREADS, all_descriptors)
            warm = float(np.median([featurize_cchem(smiles, include_fp, N_THREADS, all_descriptors)[1] for _ in range(5)]))
            speed[mode]["cchem"] = {"n_features": cols, "n_molecules": n, "fresh": timing(fresh, 5, cols), "warm": timing(warm, 5, cols)}

            fresh, cols = _fresh_process_seconds("pycchem", mode, smiles_path, n, 3, extra=(names_path,))
            warm, _ = _warm_pool_seconds(pycchem_chunk, lambda items: [(c, all_descriptors, include_fp) for c in spread(items, N_THREADS)], smiles, repeats=3)
            speed[mode]["pycchem"] = {"n_features": cols, "n_molecules": n, "fresh": timing(fresh, 3, cols), "warm": timing(warm, 3, cols)}

            fresh, cols = _fresh_process_seconds("rdkit", mode, smiles_path, n, 3)
            warm, _ = _warm_pool_seconds(rdkit_chunk, lambda items: [(c, include_fp) for c in spread(items, N_THREADS)], smiles, repeats=3)
            speed[mode]["rdkit"] = {"n_features": cols, "n_molecules": n, "fresh": timing(fresh, 3, cols), "warm": timing(warm, 3, cols)}

            fresh, cols = _fresh_process_seconds("openbabel", mode, smiles_path, n, 3)
            warm, _ = _warm_pool_seconds(openbabel_chunk, lambda items: [(c, include_fp) for c in spread(items, N_THREADS)], smiles, repeats=3)
            speed[mode]["openbabel"] = {"n_features": cols, "n_molecules": n, "fresh": timing(fresh, 3, cols), "warm": timing(warm, 3, cols)}

            fresh, cols = _fresh_process_seconds("mordred", mode, smiles_path, n, 3)
            warm = mordred_warm + (morgan_warm if include_fp else 0.0)
            speed[mode]["mordred"] = {"n_features": cols, "n_molecules": n, "fresh": timing(fresh, 3, cols), "warm": timing(warm, 3, cols)}
            assert cols == mordred_cols + (N_MORGAN_BITS if include_fp else 0)

    for include_fp, mode in modes:
        rows, seconds, cols, _ = _padel_run_batch(list(enumerate(smiles)), include_fp, N_THREADS, fp_only=False,
                                                  idle_timeout_s=60.0, max_wall_s=3600.0)
        if not rows:
            raise RuntimeError(f"PaDEL produced no rows for the {mode} speed run")
        speed[mode]["padel"] = {"n_features": int(cols), "n_molecules": len(rows), "fresh": timing(seconds, 1, int(cols), n_done=len(rows))}

    for mode, group in speed.items():
        for tk, e in group.items():
            warm = f"{e['warm']['seconds']:8.3f} s warm ({e['warm']['desc_per_sec']/1e6:.2f}M desc/s)" if "warm" in e else "   (no warm mode)"
            print(f"  [{mode:7s}] {tk:9s} | {e['fresh']['seconds']:8.3f} s fresh ({e['fresh']['mol_per_sec']:7.1f} mol/s, {e['fresh']['desc_per_sec']/1e6:.2f}M desc/s) | {warm} | {e['n_features']} features", flush=True)
    return speed


def evaluate_cv_cached(panel_key: str, mode: str, name: str, X: np.ndarray, y: np.ndarray, folds: np.ndarray, task: str, dt: float, model_id: str = "lgbm"):
    prefix = "eval" if model_id == "lgbm" else f"eval__{model_id}"
    ev_path = CACHE_DIR / f"{prefix}__{panel_key}__{name}__{mode}.json"
    oof_path = CACHE_DIR / f"oof__{model_id}__{panel_key}__{name}__{mode}.npy"
    if ev_path.exists() and oof_path.exists():
        oof = np.load(oof_path)
        if len(oof) == len(y):
            return json.loads(ev_path.read_text()), oof
    ev, oof = evaluate_cv(X, y, folds, task, model_id=model_id)
    ev["featurize_seconds"] = round(dt, 3)
    ev["mol_per_sec"] = round(len(y) / max(dt, 1e-6), 1)
    ev_path.write_text(json.dumps(ev))
    np.save(oof_path, oof.astype(np.float64))
    return ev, oof


REGRESSION_PANELS = [
    ("esol", "ESOL", "Aqueous solubility, log mol/L"),
    ("lipo", "Lipophilicity", "Octanol/water logD at pH 7.4"),
    ("freesolv", "FreeSolv", "Hydration free energy, kcal/mol"),
    ("bace_reg", "BACE pIC50", "Beta-secretase 1 inhibition, pIC50"),
    ("egfr_reg", "EGFR pIC50", "EGFR kinase inhibition, ChEMBL pIC50"),
]
CLASSIFICATION_PANELS = [
    ("bace_cls", "BACE", "Beta-secretase 1 inhibitor, yes or no"),
    ("bbbp", "BBBP", "Crosses the blood-brain barrier"),
    ("clintox", "ClinTox", "Failed clinical trials for toxicity"),
    ("sider_hep", "SIDER Hepatobiliary", "Drug-induced hepatobiliary disorders"),
    ("sider_immune", "SIDER Immune", "Drug-induced immune system disorders"),
    ("tox21_srmmp", "Tox21 SR-MMP", "Disrupts mitochondrial membrane potential"),
]


def run_panel(key: str, label: str, description: str) -> dict:
    smiles, y, folds, task = load_panel(key)
    development = key in DEVELOPMENT_PANELS
    panel = {
        "label": label, "description": description, "n_samples": len(smiles),
        "development_panel": development, "desc": {}, "desc_fp": {},
        "models": {mid: {"desc": {}, "desc_fp": {}} for mid, _ in MODEL_SPECS},
    }
    if task == "classification":
        panel["positive_rate"] = round(float(np.mean(y)), 4)
    print(f"\n=== {label} ({task}, n={len(smiles)}, {'development' if development else 'held-out'} panel) ===", flush=True)
    for include_fp, mode in [(False, "desc"), (True, "desc_fp")]:
        X_cchem, dt_cchem = get_features_cached(key, "cchem", include_fp, smiles)
        # (name in the results, name in the score cache, feature matrix, featurization time)
        runs = []
        if development:
            allowed = cchem_column_mask(key, include_fp, everything=False)
            runs.append(("cchem", "cchem_published", X_cchem[:, allowed], dt_cchem))
            runs.append(("cchem_all", "cchem", X_cchem, dt_cchem))
        else:
            runs.append(("cchem", "cchem", X_cchem, dt_cchem))
        for tk in ("rdkit", "mordred", "padel"):
            X, dt = get_features_cached(key, tk, include_fp, smiles)
            runs.append((tk, tk, X, dt))
        oofs = {mid: {} for mid, _ in MODEL_SPECS}
        for name, cache_name, X, dt in runs:
            rows_missing = int(np.isnan(X).all(axis=1).sum())
            for mid, _ in MODEL_SPECS:
                if name == "cchem_all" and mid != "lgbm":
                    continue
                ev, oof = evaluate_cv_cached(key, mode, cache_name, X, y, folds, task, dt, model_id=mid)
                ev["rows_without_features"] = rows_missing
                panel["models"][mid][mode][name] = ev
                oofs[mid][name] = oof
                if mid == "lgbm":
                    panel[mode][name] = ev
            ev = panel[mode][name]
            score = f"RMSE={ev['rmse']:.4f} R2={ev['r2']:.4f}" if task == "regression" else f"ROC-AUC={ev['roc_auc']:.4f}"
            print(f"  [{mode:7s}] {name:9s} | {score} | features {ev['n_features_active']}/{ev['n_features_total']}", flush=True)

        # Compute paired statistical significance: cchem vs rdkit, mordred, padel
        for mid, mname in MODEL_SPECS:
            cc_oof = oofs[mid].get("cchem")
            if cc_oof is None:
                continue
            raw_sig = {}
            for other in ("rdkit", "mordred", "padel"):
                oth_oof = oofs[mid].get(other)
                if oth_oof is None:
                    continue
                if task == "regression":
                    raw_sig[other] = paired_rmse_significance(y, cc_oof, oth_oof)
                else:
                    raw_sig[other] = paired_delong_significance(y, cc_oof, oth_oof)
            adj = _holm_adjust({k: v["p_value"] for k, v in raw_sig.items()})
            for k, v in raw_sig.items():
                v["p_holm"] = float(f"{adj[k]:.3e}")
                v["stars"] = _sig_stars(v["p_holm"])
                v["significant"] = v["p_holm"] < 0.05
            panel["models"][mid][mode]["significance"] = raw_sig
            if mid == "lgbm":
                panel[mode]["significance"] = raw_sig
            parts = " | ".join(
                f"vs {o}: Δ={v['delta']:+.4f} (p={v['p_holm']:.2g} {v['stars']})"
                for o, v in raw_sig.items()
            )
            print(f"    sig [{mode:7s}] {mname:16s} -> {parts}", flush=True)
    return panel


SPEED_PROTOCOL = (
    "Speed: 1,513 BACE molecules, 8 threads or worker processes, all toolkits timed in one sitting. "
    "Fresh process: a new process per toolkit, from launch until the feature matrix is in memory "
    "(interpreter or JVM start, imports, worker start-up and computation). Warm: workers already "
    "running, median of several passes. PaDEL starts a new JVM for every job and only has the first number. "
    "cchem computes all of its registered descriptors."
)


def main():
    skip_speed = "--skip-speed" in sys.argv[1:]
    reuse_speed = "--reuse-speed" in sys.argv[1:]
    prev_results = json.loads(OUT_JSON.read_text()) if (reuse_speed and OUT_JSON.exists()) else {}
    clean = get_clean_cchem_descriptors()
    modules = descriptor_modules()
    n_published = sum(modules[name] in PUBLISHED_DEFINITION_MODULES for name in clean)
    n_informed = sum(modules[name] in PANEL_INFORMED_MODULES for name in clean)
    n_original = sum(modules[name] in UNDOCUMENTED_ORIGINAL_MODULES for name in clean)
    unreviewed = sorted({modules[name] for name in clean} - PUBLISHED_DEFINITION_MODULES - PANEL_INFORMED_MODULES - UNDOCUMENTED_ORIGINAL_MODULES)
    n_unreviewed = len(clean) - n_published - n_informed - n_original
    later = (f" The {n_unreviewed:,} descriptors of modules added after this protocol was written ({', '.join(unreviewed)}) "
             "are left out there as well until they are reviewed.") if unreviewed else ""

    cpu_brand = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip() if sys.platform == "darwin" else platform.processor()
    results = {
        "metadata": {
            "cpu": cpu_brand,
            "arch": platform.machine(),
            "n_threads": N_THREADS,
            "cchem_version": pycchem.version(),
            "rdkit_version": __import__("rdkit").__version__,
            "openbabel_version": __import__("openbabel").__version__,
            "mordred_version": __import__("mordred").__version__,
            "padel_version": "2.21",
            "lightgbm_version": lgb.__version__,
            "xgboost_version": xgb.__version__,
            "sklearn_version": sklearn.__version__,
            "models": [{"id": mid, "name": mname} for mid, mname in MODEL_SPECS],
            "lgbm_params": LGBM_PARAMS,
            "xgb_params": XGB_PARAMS,
            "rf_params": RF_PARAMS,
            "cchem_total_registered": len(pycchem.list_descriptors()),
            "cchem_full_set": len(clean),
            "cchem_published_set": n_published,
            "excluded_trained_models": sorted(EXCLUDED_TRAINED_MODELS),
            "excluded_empirical_endpoints": sorted(EXCLUDED_EMPIRICAL_ENDPOINTS),
            "excluded_text_hash_count": len(EXCLUDED_TEXT_HASH),
            "development_panels": sorted(DEVELOPMENT_PANELS),
            "panel_informed_modules": sorted(PANEL_INFORMED_MODULES),
            "undocumented_original_modules": sorted(UNDOCUMENTED_ORIGINAL_MODULES),
            "unreviewed_modules": unreviewed,
            "protocol": [
                f"On every panel cchem runs without its fitted estimators and the rules that call them ({', '.join(sorted(EXCLUDED_TRAINED_MODELS))}), without the published equations that predict a benchmark endpoint ({', '.join(sorted(EXCLUDED_EMPIRICAL_ENDPOINTS))}) and without its {len(EXCLUDED_TEXT_HASH)} SMILES text and hash features. That leaves {len(clean):,} of {len(pycchem.list_descriptors()):,} descriptors.",
                f"ESOL, Lipophilicity, FreeSolv and BACE were used while cchem's own descriptor families were developed. On these panels the {n_informed:,} descriptors of the families designed or selected with that feedback are removed, together with the {n_original:,} other descriptors original to cchem, and the pharmacophore fingerprint. cchem keeps {n_published:,} descriptors with a published definition and its published Morgan (radius 2, 2,048 bins) and 2D autocorrelation (310) fingerprints.{later}",
                "EGFR pIC50, BBBP, ClinTox, SIDER Hepatobiliary, SIDER Immune and Tox21 SR-MMP were never used during development, so cchem runs there with the full set and all three fingerprints.",
                f"RDKit: its {len(Descriptors._descList)} descriptors, plus Morgan counts (radius 2, 2,048 bins). Mordred: all 2D descriptors, plus the same Morgan counts since it has no fingerprint. PaDEL: all 1D and 2D descriptors, plus its PubChem fingerprint.",
            ],
        },
        "regression": {key: run_panel(key, label, desc) for key, label, desc in REGRESSION_PANELS},
        "classification": {key: run_panel(key, label, desc) for key, label, desc in CLASSIFICATION_PANELS},
    }

    # Global cross-panel Wilcoxon signed-rank test (cchem vs each competitor across all panels x 4 models)
    sig_summary = {}
    for group_name, metric, lower in [("regression", "rmse", True), ("classification", "roc_auc", False)]:
        sig_summary[group_name] = {}
        for mode in ("desc", "desc_fp"):
            sig_summary[group_name][mode] = {}
            for other in ("rdkit", "mordred", "padel"):
                deltas = []
                n_wins, n_sig_wins, n_sig_losses = 0, 0, 0
                for pan in results[group_name].values():
                    for mid, _ in MODEL_SPECS:
                        mgrp = pan["models"][mid][mode]
                        diff = mgrp["cchem"][metric] - mgrp[other][metric]
                        better = (diff < 0) if lower else (diff > 0)
                        # Orient positive = cchem better
                        deltas.append(-diff if lower else diff)
                        if better:
                            n_wins += 1
                        sig = mgrp.get("significance", {}).get(other, {})
                        if sig.get("significant"):
                            if better:
                                n_sig_wins += 1
                            else:
                                n_sig_losses += 1
                arr = np.array(deltas, dtype=np.float64)
                try:
                    p_w = float(sp_stats.wilcoxon(arr).pvalue) if np.any(arr != 0) else 1.0
                except Exception:
                    p_w = 1.0
                sig_summary[group_name][mode][other] = {
                    "n_comparisons": len(deltas),
                    "cchem_wins": n_wins,
                    "sig_wins": n_sig_wins,
                    "sig_losses": n_sig_losses,
                    "median_gain": round(float(np.median(arr)), 5),
                    "p_wilcoxon": float(f"{p_w:.3e}"),
                    "stars": _sig_stars(p_w),
                }
    results["significance_summary"] = sig_summary

    if reuse_speed and "speed_bace_1513" in prev_results:
        print("\nReusing previously measured throughput from existing JSON (--reuse-speed).", flush=True)
        results["speed_bace_1513"] = prev_results["speed_bace_1513"]
        results["metadata"]["speed_protocol"] = prev_results.get("metadata", {}).get("speed_protocol", SPEED_PROTOCOL)
    elif skip_speed:
        print("\nThroughput not measured (--skip-speed).", flush=True)
    else:
        print("\n=== Throughput (BACE, 1,513 molecules) ===", flush=True)
        bace_smiles, _, _, _ = load_panel("bace_reg")
        results["speed_bace_1513"] = run_speed_benchmark(bace_smiles)
        results["metadata"]["speed_protocol"] = SPEED_PROTOCOL

    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

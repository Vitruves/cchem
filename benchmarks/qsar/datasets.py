"""Checksummed MoleculeNet and TeachOpenCADD inputs, with structure-based splits."""
from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


BASE_URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/"
EGFR_URL = ("https://raw.githubusercontent.com/volkamerlab/teachopencadd/"
            "ea055ef7b14d57eda20482c42c7b39da0fd8368a/"
            "teachopencadd/talktorials/T001_query_chembl/data/")
SOURCES = {
    "bace": ("bace.csv", "f3fb9ce90bada3e2bd6148b0df13f8f8145a357bf87df0dd5b391ede974fc737",
             "mol", "pIC50"),
    "egfr": ("EGFR_compounds.csv", "58205d3f80e2a3157a00ff4cfcca3a8a05e7d0e662c99e701497deb486b34016",
             "smiles", "pIC50"),
    "esol": ("delaney-processed.csv", "8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189",
             "smiles", "measured log solubility in mols per litre"),
    "lipo": ("Lipophilicity.csv", "aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd",
             "smiles", "exp"),
    "freesolv": ("SAMPL.csv", "ab5895d914ee87cb563bd7b9611e869527bba45bec6b014d34dc495a0f9dcb72",
                 "smiles", "expt"),
}


def verified_file(path, url, expected):
    """Return a local copy only if its bytes match the pinned digest."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(url, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for downloaded {path.name}")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return path


def public_file(name, directory):
    filename, expected, _, _ = SOURCES[name]
    url = (EGFR_URL if name == "egfr" else BASE_URL) + filename
    return verified_file(Path(directory) / filename, url, expected)


def public_data(name, directory):
    _, _, smiles_col, y_col = SOURCES[name]
    path = public_file(name, directory)
    smiles, targets = [], []
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            smiles.append(row[smiles_col].strip())
            y = [float(row[y_col])]
            if name == "bace":
                y.append(float(row["Class"]))
            targets.append(y)
    return smiles, np.asarray(targets)


def identity_and_scaffold(mol):
    """Ignore stereo for both duplicate checks and Bemis–Murcko grouping."""
    key = Chem.MolToSmiles(mol, isomericSmiles=False)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    return key, scaffold


def partitions(groups, fractions):
    """Allocate whole groups to the largest remaining deficit, largest first.

    Uses only scaffold strings and frequencies, never endpoints. Acyclic
    molecules share one scaffold. Ties are resolved lexicographically.
    """
    if not np.isclose(sum(fractions), 1) or min(fractions) <= 0:
        raise ValueError("Invalid partition sizes")
    remaining = np.array(fractions, dtype=float) * len(groups)
    allocation = {}
    for key, size in sorted(Counter(groups).items(), key=lambda item: (-item[1], item[0])):
        fold = int(np.argmax(remaining))
        allocation[key] = fold
        remaining[fold] -= size
    result = np.array([allocation[g] for g in groups])
    if len(set(result)) != len(fractions):
        raise ValueError("Insufficient independent scaffold groups")
    return result

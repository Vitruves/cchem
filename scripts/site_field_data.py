#!/usr/bin/env python3
"""Data behind the dot field of the website.

One dot per registered descriptor, grouped into seven families.
docs/data/families.json is small and drawn first: the families with their
sizes, and the descriptors that classic_audit.tsv compares with RDKit.
docs/data/descriptor_field.json holds every descriptor name and, for each
molecule of docs/data/molecules.json, its value and where that value falls
among 4,200 drug-like molecules (the Lipophilicity table of MoleculeNet), as a
percentile.

    python scripts/site_field_data.py

Run it again when descriptors are added, after benchmarks/qsar/descriptor_modules.py.
A module that is not assigned to a family below stops the script.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import pycchem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "qsar"))
from datasets import BASE_URL, SOURCES, verified_file  # noqa: E402

MODULES_TSV = ROOT / "benchmarks" / "qsar" / "descriptor_modules.tsv"
MOLECULES = ROOT / "docs" / "data" / "molecules.json"
AUDIT_TSV = ROOT / "benchmarks" / "qsar" / "classic_audit.tsv"
OUT = ROOT / "docs" / "data" / "descriptor_field.json"
OUT_FAMILIES = ROOT / "docs" / "data" / "families.json"

# (name, what is in it, registering modules), in the order the site draws them.
FAMILIES = [
    ("Composition and counts",
     "Atoms, bonds, rings, functional groups, molecular quantum numbers, element fractions and framework measures.",
     ["counts", "ratios", "fractional", "functional", "mqn", "framework", "constitutional", "aromatic", "ringcomplexity", "rdkit_fragments"]),
    ("Topology",
     "Chi and kappa indices, Zagreb and Wiener-type indices, walk and path counts, information content, eigenvalue and distance-matrix invariants.",
     ["topology", "graph", "chi", "zagreb", "infocontent", "walkcounts", "eta", "qsar_classic", "qsar_classic2", "moments", "general_ext"]),
    ("Electronic and surface",
     "E-state, VSA and CPSA bins, BCUT eigenvalues, Moreau-Broto, Moran and Geary autocorrelations, atom pairs.",
     ["electronic", "autocorrelations", "estate", "vsa", "atompairs", "bcut", "estate_sums", "cpsa", "bcut_ext", "atompairs_ext", "steric", "energetic"]),
    ("Physical and medicinal chemistry",
     "Crippen logP and refractivity, acid and base classes, Abraham solute parameters, QED and the published drug-likeness rules, ADME heuristics.",
     ["logp", "acidbase", "solubility", "logd74", "pharmacophore", "mlfer", "medchem", "adme_ext", "physchem_graph", "noncovalent"]),
    ("Pharmacophore pairs",
     "Counts of feature pairs (donor, acceptor, aromatic, hydrophobe, charged) at each topological distance.",
     ["pharm2d"]),
    ("Graph physics",
     "Original to cchem: Ollivier-Ricci curvature, spring-network phonon spectra, heat-kernel dimension, persistent homology of atomic fields, 2D generalized-Born solvation, Hodge decomposition of bond flows.",
     ["qsar_simd", "qsar_orig", "qsar_bitopic", "qsar_tensor", "qsar_physics", "qsar_infogeo", "qsar_binding", "qsar_topo_fields",
      "qsar_frontier", "qsar_frontier2", "qsar_context", "pi_response", "qsar_chemphys", "qsar_bitgraph"]),
    ("SMILES text and hashes",
     "String statistics and hashes of the input SMILES, kept for compatibility and left out of every benchmark on this page.",
     ["bitstring", "hash"]),
]
# rdkit_classic mixes three kinds of descriptors, so it is split by name.
RDKIT_CLASSIC = {
    "Electronic and surface": {"MaxAbsEStateIndex", "MinAbsEStateIndex", "MaxAbsPartialCharge", "MinAbsPartialCharge"},
    "Topology": {"Chi0n", "Chi1n", "Chi2n", "Chi3n", "Chi4n", "Ipc", "AvgIpc", "Phi"},
}
REFERENCE = "lipo"  # 4,200 drug-like molecules


def family_of_every_descriptor() -> dict[str, str]:
    module_family = {module: name for name, _, modules in FAMILIES for module in modules}
    rows = [line.split("\t") for line in MODULES_TSV.read_text().splitlines()[1:] if line]
    family = {}
    for module, descriptor in rows:
        if module == "rdkit_classic":
            family[descriptor] = next((name for name, members in RDKIT_CLASSIC.items() if descriptor in members), "Composition and counts")
        elif module in module_family:
            family[descriptor] = module_family[module]
        else:
            raise SystemExit(f"module {module} has no family: add it to FAMILIES in {Path(__file__).name}")
    if set(family) != set(pycchem.list_descriptors()):
        raise SystemExit("descriptor_modules.tsv is stale: run benchmarks/qsar/descriptor_modules.py")
    return family


def number(value):
    """A JSON number with four significant digits, or None for a missing value."""
    if value is None or isinstance(value, str) or not math.isfinite(value):
        return None
    return int(value) if float(value).is_integer() and abs(value) < 1e15 else float(f"{value:.4g}")


def main():
    family = family_of_every_descriptor()
    order = {name: i for i, (name, _, _) in enumerate(FAMILIES)}
    registered = pycchem.list_descriptors()
    names = sorted(registered, key=lambda d: (order[family[d]], registered.index(d)))

    file_name, digest, smiles_column, _ = SOURCES[REFERENCE]
    table = verified_file(ROOT / "build" / "qsar" / "data" / file_name, BASE_URL + file_name, digest)
    with open(table, newline="", encoding="utf-8") as handle:
        reference_smiles = [row[smiles_column] for row in csv.DictReader(handle)]

    def vector(smiles: str) -> list[float]:
        values = pycchem.Molecule(smiles).descriptors()
        return [float(v) if isinstance(v, (int, float)) else math.nan for v in (values.get(d) for d in names)]

    reference = np.array([vector(s) for s in reference_smiles], dtype=float)
    present = np.isfinite(reference)

    molecules = []
    for molecule in json.loads(MOLECULES.read_text()):
        values = np.array(vector(molecule["smiles"]), dtype=float)
        # Mid-rank percentile among the reference molecules that have a value.
        below = ((reference < values) & present).sum(axis=0)
        equal = ((reference == values) & present).sum(axis=0)
        counted = np.maximum(present.sum(axis=0), 1)
        rank = 100.0 * (below + 0.5 * equal) / counted
        molecules.append({
            "id": molecule["id"], "name": molecule["name"], "role": molecule["role"], "smiles": molecule["smiles"],
            "values": [number(v) for v in values],
            "percentile": [None if not math.isfinite(v) else int(round(r)) for v, r in zip(values, rank)],
        })

    counts = {name: sum(family[d] == name for d in names) for name, _, _ in FAMILIES}
    with open(AUDIT_TSV, newline="", encoding="utf-8") as handle:
        core = [row for row in csv.DictReader(handle, delimiter="\t") if row["family"] == "core"]
    OUT_FAMILIES.write_text(json.dumps({
        "total": len(names),
        "families": [{"name": name, "text": text, "n": counts[name]} for name, text, _ in FAMILIES],
        "rdkit_audit": {
            "indices": sorted(names.index(row["column"]) for row in core),
            "structures": max(int(row["rows"]) for row in core),
            "values": sum(int(row["finite_pairs"]) for row in core),
            "matching": sum(int(row["matching"]) for row in core),
        },
    }, separators=(",", ":")))
    OUT.write_text(json.dumps({
        "names": names,
        "reference": {"name": "Lipophilicity table of MoleculeNet", "n_molecules": len(reference_smiles)},
        "molecules": molecules,
    }, separators=(",", ":")))
    print(f"wrote {OUT_FAMILIES.relative_to(ROOT)} and {OUT.relative_to(ROOT)}: {len(names):,} descriptors, {len(molecules)} molecules, {OUT.stat().st_size / 1024:.0f} KB")
    print("  " + ", ".join(f"{name} {n:,}" for name, n in counts.items()))


if __name__ == "__main__":
    main()

"""
Command-line interface for pycchem.

Provides full feature parity and matching visual styling with the native cchem C CLI,
powered by rich-argparse.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

try:
    from rich_argparse import RawDescriptionRichHelpFormatter as _BaseHelpFormatter
    from rich.console import Console
    from rich.table import Table

    HAS_RICH = True
except ImportError:  # pragma: no cover - fallback when rich-argparse is absent
    _BaseHelpFormatter = argparse.RawDescriptionHelpFormatter
    Console = None  # type: ignore[assignment]
    Table = None  # type: ignore[assignment]
    HAS_RICH = False


class CChemHelpFormatter(_BaseHelpFormatter):
    """Unified rich-argparse theme matching the native C CLI palette."""

    if HAS_RICH:
        styles = {
            "argparse.args": "cyan",
            "argparse.groups": "bold yellow",
            "argparse.help": "default",
            "argparse.metavar": "green",
            "argparse.syntax": "bold",
            "argparse.text": "default",
            "argparse.prog": "bold magenta",
            "argparse.default": "dim italic",
        }
        group_name_formatter = str.title


def _err(msg: str) -> None:
    """Print an error message to stderr (styled when connected to a TTY)."""
    if HAS_RICH and sys.stderr.isatty() and not os.environ.get("NO_COLOR"):
        Console(stderr=True).print(f"[bold red]Error:[/bold red] {msg}", highlight=False)
    else:
        print(f"Error: {msg}", file=sys.stderr)


# ============================================================================
# Unified SMILES File Reader (CSV, TSV, SMI)
# ============================================================================

_SMILES_CANDIDATES = (
    "smiles",
    "canonical_smiles",
    "smi",
    "isomeric_smiles",
    "mol",
    "structure",
    "compound_smiles",
)


def _detect_format(path: str) -> str:
    ext = Path(path).suffix.lower()
    if ext == ".csv":
        return "csv"
    if ext == ".tsv":
        return "tsv"
    return "smi"


def _detect_delimiter(path: str) -> str:
    return "\t" if Path(path).suffix.lower() == ".tsv" else ","


def _find_column(header: Sequence[str], col_name: Optional[str]) -> int:
    if col_name:
        if col_name in header:
            return header.index(col_name)
        lowered = [h.lower() for h in header]
        if col_name.lower() in lowered:
            return lowered.index(col_name.lower())
        raise ValueError(f"Column '{col_name}' not found in header: {', '.join(header)}")

    lowered = [h.lower() for h in header]
    for cand in _SMILES_CANDIDATES:
        if cand in lowered:
            return lowered.index(cand)
    if len(header) == 1:
        return 0
    raise ValueError(
        "Could not auto-detect SMILES column; specify -s/--smiles-col "
        f"(available: {', '.join(header)})"
    )


def _read_records(
    path: str,
    smiles_col: Optional[str] = None,
    name_col: Optional[str] = None,
) -> Tuple[Optional[List[str]], List[Tuple[str, Optional[str], Optional[List[str]]]]]:
    """Read (smiles, name, raw_row) tuples from .smi, .csv, or .tsv."""
    fmt = _detect_format(path)
    records: List[Tuple[str, Optional[str], Optional[List[str]]]] = []

    if fmt == "smi":
        with open(path, encoding="utf-8-sig") as f:
            for line in f:
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                parts = stripped.split(None, 2)
                smi = parts[0]
                name = parts[1] if len(parts) > 1 else None
                records.append((smi, name, None))
        return None, records

    delim = "\t" if fmt == "tsv" else ","
    with open(path, encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter=delim)
        header = None
        for row in reader:
            if row:
                header = row
                break
        if not header:
            raise ValueError(f"File is empty: {path}")
        smi_idx = _find_column(header, smiles_col)
        name_idx = None
        if name_col:
            if name_col not in header:
                raise ValueError(f"Name column '{name_col}' not found in {path}")
            name_idx = header.index(name_col)

        for row in reader:
            if not row:
                continue
            smi = row[smi_idx] if smi_idx < len(row) else ""
            name = (row[name_idx] if name_idx is not None and name_idx < len(row) else None) or None
            records.append((smi, name, row))

    return header, records


def _parse_sanitize_ops(ops_str: str) -> List[str]:
    ops = [op.strip().lower().replace("-", "_") for op in ops_str.split(",") if op.strip()]
    if not ops:
        raise ValueError("Empty sanitization operations")
    return ops


# ============================================================================
# Commands
# ============================================================================

def cmd_canonicalize(args: argparse.Namespace) -> int:
    """Canonicalize SMILES strings (single or batch)."""
    import pycchem

    san_ops = None
    if args.sanitize:
        try:
            san_ops = _parse_sanitize_ops(args.sanitize)
        except ValueError as e:
            _err(str(e))
            return 1

    if args.smiles:
        if args.list_tautomers:
            try:
                smi = pycchem.sanitize(args.smiles, operations=san_ops) if san_ops else args.smiles
                entries = pycchem.tautomers(smi, with_scores=True)
                if args.verbose:
                    print(f"Found {len(entries)} tautomer(s):")
                for idx, (t_smi, _score, is_canon) in enumerate(entries, 1):
                    if args.verbose:
                        suffix = " (canonical)" if is_canon else ""
                        print(f"{idx}. {t_smi}{suffix}")
                    else:
                        print(t_smi)
                return 0
            except (pycchem.CChemError, ValueError) as e:
                _err(str(e))
                return 1
        try:
            if san_ops:
                eff = list(san_ops)
                if args.no_stereo and "remove_stereo" not in eff:
                    eff.append("remove_stereo")
                if args.kekulize and "kekulize" not in eff:
                    eff.append("kekulize")
                print(pycchem.sanitize(args.smiles, operations=eff))
            else:
                print(
                    pycchem.canonicalize(
                        args.smiles,
                        isomeric=not args.no_stereo,
                        kekulize=args.kekulize,
                    )
                )
            return 0
        except (pycchem.CChemError, ValueError) as e:
            _err(str(e))
            return 1

    if not args.file:
        _err("No SMILES provided. Use -S/--smiles or -f/--file.")
        return 1

    if args.list_tautomers:
        _err("--list-tautomers requires a single SMILES (-S)")
        return 1

    try:
        header, records = _read_records(args.file, args.smiles_col)
    except (OSError, UnicodeError, ValueError) as e:
        print(f"Error reading file: {e}", file=sys.stderr)
        return 1

    if not records:
        _err("No SMILES found in input file.")
        return 1

    tabular_out = bool(args.output and header is not None and _detect_format(args.output) in ("csv", "tsv"))
    out_rows: List[List[str]] = []
    out_lines: List[str] = []
    errors = 0

    for smi, name, raw_row in records:
        canon = ""
        if smi:
            try:
                if san_ops:
                    eff = list(san_ops)
                    if args.no_stereo and "remove_stereo" not in eff:
                        eff.append("remove_stereo")
                    if args.kekulize and "kekulize" not in eff:
                        eff.append("kekulize")
                    canon = pycchem.sanitize(smi, operations=eff)
                else:
                    canon = pycchem.canonicalize(
                        smi,
                        isomeric=not args.no_stereo,
                        kekulize=args.kekulize,
                    )
            except (pycchem.CChemError, ValueError) as e:
                errors += 1
                if args.verbose:
                    print(f"Error: {smi} -> {e}", file=sys.stderr)
        else:
            errors += 1

        if tabular_out and raw_row is not None:
            padded = list(raw_row) + [""] * max(0, len(header or []) - len(raw_row))
            out_rows.append(padded + [canon])
        elif canon:
            out_lines.append(f"{canon}\t{name}" if (name and args.output) else canon)

    try:
        if tabular_out and args.output and header is not None:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(list(header) + [args.outcol])
                w.writerows(out_rows)
        elif args.output:
            with open(args.output, "w", encoding="utf-8") as f:
                for line in out_lines:
                    f.write(line + "\n")
        else:
            for line in out_lines:
                print(line)
    except OSError as e:
        _err(f"Failed to write output: {e}")
        return 1

    return 1 if errors == len(records) else 0


def cmd_validate(args: argparse.Namespace) -> int:
    """Validate SMILES syntax (single or batch)."""
    import pycchem

    if args.smiles:
        valid = pycchem.validate(args.smiles)
        if args.verbose:
            print(f"{'Valid' if valid else 'Invalid'} SMILES: {args.smiles}")
        else:
            print("valid" if valid else "invalid")
        return 0 if valid else 1

    if not args.file:
        _err("No SMILES provided. Use -S/--smiles or -f/--file.")
        return 1

    try:
        _header, records = _read_records(args.file, args.smiles_col)
    except (OSError, UnicodeError, ValueError) as e:
        print(f"Error reading file: {e}", file=sys.stderr)
        return 1

    if not records:
        _err("No SMILES found in input file.")
        return 1

    tabular_out = bool(args.output and not args.valid_only and _detect_format(args.output) in ("csv", "tsv"))
    out_rows = []
    out_lines = []
    all_valid = True

    for idx, (smi, name, _raw) in enumerate(records, 1):
        valid = bool(smi) and pycchem.validate(smi)
        if not valid:
            all_valid = False
        if tabular_out:
            out_rows.append([str(idx), smi, "true" if valid else "false"])
        elif args.valid_only:
            if valid:
                out_lines.append(f"{smi}\t{name}" if name else smi)
        else:
            if args.verbose or not valid:
                status = "valid" if valid else "invalid"
                out_lines.append(f"{smi}: {status}")

    try:
        if tabular_out and args.output:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(["row", "smiles", "valid"])
                w.writerows(out_rows)
        elif args.output:
            with open(args.output, "w", encoding="utf-8") as f:
                for line in out_lines:
                    f.write(line + "\n")
        else:
            for line in out_lines:
                print(line)
    except OSError as e:
        _err(f"Failed to write output: {e}")
        return 1

    return 0 if all_valid else 1


def cmd_sanitize(args: argparse.Namespace) -> int:
    """Sanitize and normalize SMILES strings."""
    import pycchem

    operations: List[str] = []
    if args.ops:
        try:
            operations.extend(_parse_sanitize_ops(args.ops))
        except ValueError as e:
            _err(str(e))
            return 1
    for flag, op in (
        ("unsalt", "unsalt"),
        ("neutralize", "neutralize"),
        ("aromatize", "aromatize"),
        ("kekulize", "kekulize"),
        ("normalize", "normalize"),
        ("remove_stereo", "remove_stereo"),
        ("remove_isotopes", "remove_isotopes"),
        ("remove_h", "remove_h"),
        ("validate", "validate"),
    ):
        if getattr(args, flag, False) and op not in operations:
            operations.append(op)

    eff_ops = operations if operations else "complete"

    if args.smiles:
        try:
            print(pycchem.sanitize(args.smiles, operations=eff_ops))
            return 0
        except (pycchem.CChemError, ValueError) as e:
            _err(str(e))
            return 1

    if not args.file:
        _err("SMILES string (-S/--smiles) or input file (-f/--file) required.")
        return 1

    try:
        header, records = _read_records(args.file, args.smiles_col)
    except (OSError, UnicodeError, ValueError) as e:
        _err(f"Error reading file: {e}")
        return 1

    tabular_out = bool(args.output and header is not None and _detect_format(args.output) in ("csv", "tsv"))
    out_rows = []
    out_lines = []
    errors = 0

    for smi, name, raw_row in records:
        san = ""
        if smi:
            try:
                san = pycchem.sanitize(smi, operations=eff_ops)
            except (pycchem.CChemError, ValueError) as e:
                errors += 1
                if args.verbose:
                    print(f"Error: {smi} -> {e}", file=sys.stderr)
        else:
            errors += 1

        if tabular_out and raw_row is not None:
            padded = list(raw_row) + [""] * max(0, len(header or []) - len(raw_row))
            out_rows.append(padded + [san])
        elif san:
            out_lines.append(f"{san}\t{name}" if (name and args.output) else san)

    try:
        if tabular_out and args.output and header is not None:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(list(header) + [args.outcol])
                w.writerows(out_rows)
        elif args.output:
            with open(args.output, "w", encoding="utf-8") as f:
                for line in out_lines:
                    f.write(line + "\n")
        else:
            for line in out_lines:
                print(line)
    except OSError as e:
        _err(f"Failed to write output: {e}")
        return 1

    return 1 if records and errors == len(records) else 0


def cmd_tautomers(args: argparse.Namespace) -> int:
    """Enumerate tautomers or compute canonical tautomer."""
    import pycchem

    def _emit_one(smi: str, out_fp) -> bool:
        try:
            if args.canonical:
                out_fp.write(pycchem.canonical_tautomer(smi, max_tautomers=args.max) + "\n")
                return True
            entries = pycchem.tautomers(smi, max_tautomers=args.max, with_scores=True)
            if args.verbose:
                out_fp.write(f"Found {len(entries)} tautomer(s) for {smi}:\n")
            for idx, (t_smi, score, is_canon) in enumerate(entries, 1):
                if args.verbose:
                    marker = " (canonical)" if is_canon else ""
                    out_fp.write(f"  {idx:2d}. {t_smi:<40s} score={score:.2f}{marker}\n")
                else:
                    out_fp.write(t_smi + "\n")
            return True
        except (pycchem.CChemError, ValueError) as e:
            _err(str(e))
            return False

    out_fp = open(args.output, "w", encoding="utf-8") if args.output else sys.stdout
    try:
        if args.smiles:
            return 0 if _emit_one(args.smiles, out_fp) else 1
        if not args.file:
            _err("SMILES string (-S/--smiles) or input file (-f/--file) required.")
            return 1
        try:
            _header, records = _read_records(args.file, args.smiles_col)
        except (OSError, UnicodeError, ValueError) as e:
            _err(f"Error reading file: {e}")
            return 1
        ok = sum(1 for smi, _, _ in records if smi and _emit_one(smi, out_fp))
        return 0 if ok > 0 else 1
    finally:
        if args.output:
            out_fp.close()


def cmd_compare(args: argparse.Namespace) -> int:
    """Compare two SMILES strings."""
    import pycchem

    try:
        c1 = pycchem.canonicalize(args.smiles1, isomeric=not args.no_stereo)
        c2 = pycchem.canonicalize(args.smiles2, isomeric=not args.no_stereo)
    except (pycchem.CChemError, ValueError) as e:
        _err(str(e))
        return 1

    equivalent = c1 == c2
    if args.verbose:
        print(f"SMILES 1 canonical: {c1}")
        print(f"SMILES 2 canonical: {c2}")
        print(f"Result: {'equivalent' if equivalent else 'different'}")
    else:
        print("equivalent" if equivalent else "different")
    return 0 if equivalent else 1


def cmd_scaffold(args: argparse.Namespace) -> int:
    """Extract Bemis-Murcko scaffolds."""
    import pycchem

    if args.smiles:
        try:
            print(pycchem.murcko_scaffold(args.smiles))
            return 0
        except (pycchem.CChemError, ValueError) as e:
            _err(str(e))
            return 1

    if not args.file:
        _err("SMILES string (-S/--smiles) or input file (-f/--file) required.")
        return 1

    try:
        header, records = _read_records(args.file, args.smiles_col)
    except (OSError, UnicodeError, ValueError) as e:
        _err(f"Error reading file: {e}")
        return 1

    tabular_out = bool(args.output and header is not None and _detect_format(args.output) in ("csv", "tsv"))
    out_rows = []
    out_lines = []

    for idx, (smi, name, raw_row) in enumerate(records, 1):
        scaf = ""
        if smi:
            try:
                scaf = pycchem.murcko_scaffold(smi)
            except (pycchem.CChemError, ValueError) as e:
                if args.verbose:
                    print(f"Row {idx} error ({smi}): {e}", file=sys.stderr)
        if tabular_out and raw_row is not None:
            padded = list(raw_row) + [""] * max(0, len(header or []) - len(raw_row))
            out_rows.append(padded + [scaf])
        else:
            out_lines.append(f"{scaf}\t{name}" if name else scaf)

    try:
        if tabular_out and args.output and header is not None:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(list(header) + [args.outcol])
                w.writerows(out_rows)
        elif args.output:
            with open(args.output, "w", encoding="utf-8") as f:
                for line in out_lines:
                    f.write(line + "\n")
        else:
            for line in out_lines:
                print(line)
    except OSError as e:
        _err(f"Failed to write output: {e}")
        return 1

    return 0


def cmd_compute(args: argparse.Namespace) -> int:
    """Compute molecular descriptors (single or batch)."""
    import pycchem

    if args.list:
        try:
            descriptors = pycchem.list_descriptors(category=args.category, search=args.search)
        except ValueError as e:
            _err(str(e))
            return 1
        for name in descriptors:
            print(name)
        print(f"\nTotal: {len(descriptors)} descriptors", file=sys.stderr)
        return 0

    names: Optional[List[str]]
    if args.descriptor:
        if args.descriptor.strip().lower() == "all":
            names = None
        else:
            names = [name.strip() for name in args.descriptor.split(",") if name.strip()]
    elif args.category:
        try:
            names = pycchem.list_descriptors(category=args.category)
        except ValueError as e:
            _err(str(e))
            return 1
    elif args.all:
        names = None
    elif args.file:
        names = None
    else:
        _err("Specify -d DESCRIPTOR, --all, --category, or --list")
        return 1

    # Single SMILES mode
    if args.smiles:
        try:
            smi = args.smiles if args.no_canonicalization else pycchem.canonicalize(args.smiles)
            mol = pycchem.Molecule(smi)
        except (pycchem.CChemError, ValueError) as e:
            _err(f"Error parsing SMILES: {e}")
            return 1

        try:
            results = mol.descriptors(names)
            unknown = [name for name, value in results.items() if value is None]
            if unknown:
                print(f"Unknown descriptors: {', '.join(unknown)}", file=sys.stderr)
                return 1
            if args.output:
                with open(args.output, "w", newline="", encoding="utf-8") as f:
                    writer = csv.writer(f, delimiter=_detect_delimiter(args.output))
                    writer.writerow(["descriptor", "value"])
                    writer.writerows(results.items())
                print(f"Wrote {len(results)} descriptors to {args.output}")
            else:
                for name, value in results.items():
                    print(f"{name}: {value}")
            return 0
        except (OSError, pycchem.CChemError) as e:
            _err(str(e))
            return 1

    # Batch mode (CSV/TSV/SMI)
    if args.file:
        if not args.output:
            _err("Output file required (-o/--output) in batch mode")
            return 1
        try:
            header, records = _read_records(args.file, args.smiles_col)
        except (OSError, UnicodeError, ValueError) as e:
            _err(f"Error reading file: {e}")
            return 1

        desc_cols = names if names is not None else pycchem.list_descriptors()
        # Validate requested descriptors up front using a tiny molecule
        if names is not None:
            probe = pycchem.Molecule("C").descriptors(desc_cols)
            unknown = [n for n, v in probe.items() if v is None]
            if unknown:
                print(f"Unknown descriptors: {', '.join(unknown)}", file=sys.stderr)
                return 1

        base_header = list(header) if header is not None else ["smiles"]
        try:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(base_header + list(desc_cols))
                success = 0
                for smi, _name, raw_row in records:
                    base = (
                        list(raw_row) + [""] * max(0, len(base_header) - len(raw_row))
                        if raw_row is not None
                        else [smi]
                    )
                    vals = ["NaN"] * len(desc_cols)
                    if smi:
                        try:
                            eff = smi if args.no_canonicalization else pycchem.canonicalize(smi)
                            res = pycchem.Molecule(eff).descriptors(desc_cols)
                            vals = [str(res[c]) for c in desc_cols]
                            success += 1
                        except (pycchem.CChemError, ValueError):
                            pass
                    w.writerow(base + vals)
            print(
                f"Processed: {success}/{len(records)} ({len(records) - success} invalid) -> {args.output}",
                file=sys.stderr,
            )
            return 0
        except OSError as e:
            _err(f"Failed to write output: {e}")
            return 1

    _err("SMILES (-S/--smiles) or input file (-f/--file) required.")
    return 1


def _compute_fp_object(mol, fp_type: str, radius: int, channels: int):
    ft = fp_type.lower()
    if ft in ("morgan", "ecfp"):
        return False, mol.morgan_fingerprint(radius)
    if ft == "circular":
        return False, mol.circular_fingerprint(radius)
    if ft in ("pharmacophore", "pharm"):
        return False, mol.pharmacophore_fingerprint(radius)
    if ft in ("wave", "wavefp"):
        return True, mol.wave_fingerprint(radius=radius, channels=channels)
    if ft in ("autocorr2d", "autocorr"):
        return True, mol.autocorr2d_fingerprint()
    raise ValueError(f"Unknown fingerprint type: {fp_type}")


def cmd_fingerprint(args: argparse.Namespace) -> int:
    """Compute molecular fingerprints."""
    import pycchem

    ft = args.type.lower()
    radius = args.radius if args.radius is not None else (3 if ft in ("wave", "wavefp") else 2)
    nbits = args.nbits
    if args.format == "bitstring" and not nbits:
        nbits = 2048

    items: List[Tuple[str, Optional[str]]] = []
    if args.smiles:
        items.append((args.smiles, None))
    elif args.file:
        try:
            _hdr, recs = _read_records(args.file, args.smiles_col)
            items = [(s, n) for s, n, _ in recs]
        except (OSError, UnicodeError, ValueError) as e:
            _err(f"Error reading file: {e}")
            return 1
    else:
        _err("SMILES (-S/--smiles) or input file (-f/--file) required.")
        return 1

    out_fp = open(args.output, "w", encoding="utf-8", newline="") if args.output else sys.stdout
    wrote_header = False
    errors = 0
    try:
        for smi, _name in items:
            try:
                mol = pycchem.Molecule(smi)
                is_cont, fp = _compute_fp_object(mol, ft, radius, args.channels)
            except (pycchem.CChemError, ValueError) as e:
                errors += 1
                if args.verbose:
                    print(f"Error ({smi}): {e}", file=sys.stderr)
                continue

            if is_cont:
                vec: List[float] = fp
                if args.format == "json":
                    out_fp.write(json.dumps({"smiles": smi, "values": [round(v, 6) for v in vec]}) + "\n")
                elif args.format == "csv":
                    w = csv.writer(out_fp)
                    if not wrote_header:
                        w.writerow(["smiles"] + [f"fp_{i}" for i in range(len(vec))])
                        wrote_header = True
                    w.writerow([smi] + [f"{v:.6g}" for v in vec])
                else:
                    out_fp.write(" ".join(f"{v:.6g}" for v in vec) + "\n")
            else:
                counts = dict(sorted(fp.items()))
                if nbits:
                    bits = [0] * nbits
                    for k, v in counts.items():
                        bits[k % nbits] += v
                    if args.format == "bitstring":
                        out_fp.write("".join("1" if b else "0" for b in bits) + "\n")
                    elif args.format == "json":
                        on = {str(i): b for i, b in enumerate(bits) if b}
                        out_fp.write(json.dumps({"smiles": smi, "nbits": nbits, "on_bits": on}) + "\n")
                    elif args.format == "csv":
                        w = csv.writer(out_fp)
                        if not wrote_header:
                            w.writerow(["smiles"] + [f"bit_{i}" for i in range(nbits)])
                            wrote_header = True
                        w.writerow([smi] + [1 if b else 0 for b in bits])
                    else:
                        out_fp.write(" ".join(f"{i}:{b}" for i, b in enumerate(bits) if b) + "\n")
                else:
                    if args.format == "json":
                        out_fp.write(
                            json.dumps({"smiles": smi, "features": {str(k): v for k, v in counts.items()}}) + "\n"
                        )
                    elif args.format == "csv":
                        w = csv.writer(out_fp)
                        if not wrote_header:
                            w.writerow(["smiles", "features"])
                            wrote_header = True
                        w.writerow([smi, " ".join(f"{k}:{v}" for k, v in counts.items())])
                    else:
                        out_fp.write(" ".join(f"{k}:{v}" for k, v in counts.items()) + "\n")
    finally:
        if args.output:
            out_fp.close()

    return 1 if items and errors == len(items) else 0


def cmd_similarity(args: argparse.Namespace) -> int:
    """Compute pairwise molecular similarity or screen a library."""
    import pycchem

    ft = args.type.lower()
    is_cont = ft in ("wave", "wavefp", "autocorr2d", "autocorr")
    metric = (args.metric or ("cosine" if is_cont else "tanimoto")).lower()

    # Pairwise mode
    if not args.file:
        s1 = args.smiles or (args.smiles_pair[0] if len(args.smiles_pair) >= 1 else None)
        s2 = (
            args.smiles_pair[0]
            if (args.smiles and len(args.smiles_pair) >= 1)
            else (args.smiles_pair[1] if len(args.smiles_pair) >= 2 else None)
        )
        if not s1 or not s2:
            _err("Provide two SMILES strings or use -S <query> -f <library>.")
            return 1
        try:
            score = pycchem.fingerprint_similarity(
                s1,
                s2,
                fp_type=ft,
                radius=args.radius,
                channels=args.channels,
                metric=metric,
                binary=args.binary,
            )
            print(f"{score:.6f}")
            return 0
        except (pycchem.CChemError, ValueError) as e:
            _err(str(e))
            return 1

    # Library screening mode
    query = args.smiles or (args.smiles_pair[0] if args.smiles_pair else None)
    if not query:
        _err("Query SMILES required (-S/--smiles)")
        return 1

    try:
        _hdr, records = _read_records(args.file, args.smiles_col, args.name_col)
    except (OSError, UnicodeError, ValueError) as e:
        _err(f"Error reading file: {e}")
        return 1

    hits: List[Tuple[float, int, Optional[str], str]] = []
    for idx, (smi, name, _raw) in enumerate(records, 1):
        if not smi:
            continue
        try:
            score = pycchem.fingerprint_similarity(
                query,
                smi,
                fp_type=ft,
                radius=args.radius,
                channels=args.channels,
                metric=metric,
                binary=args.binary,
            )
        except (pycchem.CChemError, ValueError) as e:
            if args.verbose:
                print(f"Row {idx} invalid SMILES ({smi}): {e}", file=sys.stderr)
            continue
        if args.threshold is not None:
            if metric == "l2" and score > args.threshold:
                continue
            if metric != "l2" and score < args.threshold:
                continue
        hits.append((score, idx, name, smi))

    hits.sort(key=lambda h: (h[0] if metric == "l2" else -h[0], h[1]))
    if args.top and args.top > 0:
        hits = hits[: args.top]

    if args.output:
        try:
            with open(args.output, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=_detect_delimiter(args.output))
                w.writerow(["rank", "name", "smiles", "similarity"])
                for rank, (score, _idx, name, smi) in enumerate(hits, 1):
                    w.writerow([rank, name or "", smi, f"{score:.6f}"])
        except OSError as e:
            _err(f"Failed to write output: {e}")
            return 1
    else:
        for score, _idx, name, smi in hits:
            if name:
                print(f"{score:.6f}\t{name}\t{smi}")
            else:
                print(f"{score:.6f}\t{smi}")
    return 0


def cmd_split(args: argparse.Namespace) -> int:
    """Split a CSV/TSV dataset into train/val/test sets using native C splitter."""
    import pycchem

    outputs = [p for p in args.output.split(",")]
    if any(not p for p in outputs) or not 2 <= len(outputs) <= 10:
        _err("Specify 2 to 10 nonempty comma-separated output paths (-o/--output)")
        return 1

    try:
        pycchem.split_csv(
            args.file,
            outputs,
            smiles_col=args.smiles_col,
            ratios=args.split_ratios,
            method=args.splitting_method,
            stratified=args.stratified,
            seed=args.seed,
            verbose=args.verbose,
        )
        return 0
    except (pycchem.CChemError, ValueError) as e:
        _err(str(e))
        return 1


def _is_native_binary(path: Path) -> bool:
    """Check if path is a native compiled executable (not a Python script or pip launcher)."""
    try:
        with open(path, "rb") as f:
            magic = f.read(4)
            if magic.startswith(b"#!"):
                return False
            # ELF, Mach-O (32/64/universal)
            if magic == b"\x7fELF" or magic in (
                b"\xfe\xed\xfa\xce", b"\xce\xfa\xed\xfe",
                b"\xfe\xed\xfa\xcf", b"\xcf\xfa\xed\xfe",
                b"\xca\xfe\xba\xbe",
            ):
                return True
            # Windows PE (MZ): reject pip/distlib console-script launchers
            # which append a small zip containing __main__.py -> pycchem.cli.
            if magic[:2] == b"MZ":
                f.seek(0, os.SEEK_END)
                size = f.tell()
                tail_len = min(size, 65536)
                f.seek(size - tail_len)
                tail = f.read(tail_len)
                if b"__main__.py" in tail or b"pycchem.cli" in tail:
                    return False
                return True
            return False
    except OSError:
        return False


def _find_native_cchem() -> Optional[str]:
    """Locate the native C cchem binary without recursing into the Python CLI."""
    candidates: List[Path] = []
    env_bin = os.environ.get("CCHEM_BIN")
    if env_bin:
        candidates.append(Path(env_bin))

    # Check repo checkout build directory relative to this module or CWD
    roots = [Path.cwd()]
    parents = Path(__file__).resolve().parents
    if len(parents) > 3:
        roots.append(parents[3])
    for root in roots:
        for name in ("cchem", "cchem.exe"):
            candidates.append(root / "build" / name)

    # Scan PATH for any native binary named cchem
    for directory in os.environ.get("PATH", "").split(os.pathsep):
        if not directory:
            continue
        for name in ("cchem", "cchem.exe"):
            p = Path(directory) / name
            if p.is_file():
                candidates.append(p)

    for cand in candidates:
        if cand.is_file() and os.access(cand, os.X_OK) and _is_native_binary(cand):
            return str(cand)
    return None


def cmd_depict(args: argparse.Namespace) -> int:
    """Depict molecules (delegates to the native cchem binary)."""
    if os.environ.get("CCHEM_DELEGATING") == "1":
        _err("Recursive depict delegation detected; set CCHEM_BIN to the native C binary.")
        return 1
    native = _find_native_cchem()
    if not native:
        _err("The 'depict' command requires the native cchem binary (built with Cairo).")
        print("", file=sys.stderr)
        print("Build from source or set CCHEM_BIN=/path/to/cchem:", file=sys.stderr)
        print("  git clone https://github.com/Vitruves/cchem.git", file=sys.stderr)
        print("  cd cchem && cmake -B build && cmake --build build -j", file=sys.stderr)
        print("", file=sys.stderr)
        print("Examples:", file=sys.stderr)
        print("  cchem depict -S 'c1ccccc1' -o benzene.png", file=sys.stderr)
        print("  cchem depict -f mols.csv --smiles-col smiles -o images/", file=sys.stderr)
        return 1

    # Forward the exact subcommand arguments directly to the native binary
    raw = getattr(args, "_raw_subargs", None)
    if raw is None:
        return 1
    proc = subprocess.run([native, "depict", *raw], env={**os.environ, "CCHEM_DELEGATING": "1"})
    return proc.returncode


def cmd_info(args: argparse.Namespace) -> int:
    """Display physicochemical and structural summary of a molecule."""
    import pycchem

    smi = args.smiles or args.positional_smiles
    if not smi:
        _err("SMILES string required (-S/--smiles or positional argument)")
        return 1

    try:
        canon = pycchem.canonicalize(smi)
        mol = pycchem.Molecule(canon)
        scaf = mol.murcko_scaffold
    except (pycchem.CChemError, ValueError) as e:
        _err(str(e))
        return 1

    metrics = [
        "MolecularWeight",
        "ExactMass",
        "HeavyAtomCount",
        "HydrogenCount",
        "TotalBondCount",
        "RingCount",
        "AromaticRingCount",
        "HBondDonorCount",
        "HBondAcceptorCount",
        "RotatableBondCount",
        "TPSA",
        "WCLogP",
        "FractionCSP3",
        "QED",
        "NetCharge",
    ]
    vals = mol.descriptors(metrics)

    if args.json:
        payload = {
            "input_smiles": smi,
            "canonical_smiles": canon,
            "murcko_scaffold": scaf,
            **{k: v for k, v in vals.items() if v is not None},
        }
        print(json.dumps(payload, indent=2))
        return 0

    rows = [
        ("Input SMILES", smi),
        ("Canonical SMILES", canon),
        ("Murcko Scaffold", scaf or "(acyclic)"),
    ]
    for k in metrics:
        v = vals.get(k)
        if v is not None:
            formatted = f"{v:.4g}" if isinstance(v, float) and not math.isnan(v) else str(v)
            rows.append((k, formatted))

    if HAS_RICH and sys.stdout.isatty() and not os.environ.get("NO_COLOR"):
        table = Table(title="Molecule Summary", show_header=False, box=None, padding=(0, 2))
        table.add_column("Property", style="cyan")
        table.add_column("Value")
        for k, v in rows:
            table.add_row(f"{k}:", v)
        Console().print(table)
    else:
        print("Molecule Summary")
        for k, v in rows:
            print(f"  {k + ':':<22s} {v}")
    return 0


# ============================================================================
# Shell Completions (bash, zsh, fish, powershell)
# ============================================================================

_BASH_COMPLETION = r'''# Bash completion for cchem
# Enable with: eval "$(cchem completions bash)"
_cchem_completions() {
    local cur prev words cword
    if declare -F _init_completion >/dev/null 2>&1; then
        _init_completion || return
    else
        cur="${COMP_WORDS[COMP_CWORD]}"
        prev="${COMP_WORDS[COMP_CWORD-1]}"
        words=("${COMP_WORDS[@]}")
        cword=$COMP_CWORD
    fi

    local commands="canonicalize validate sanitize tautomers compare scaffold compute fingerprint similarity split depict info completions version help"
    local cmd=""
    local i
    for ((i=1; i < cword; i++)); do
        case "${words[i]}" in
            -*) ;;
            *) cmd="${words[i]}"; break ;;
        esac
    done

    if [[ -z "$cmd" ]]; then
        if [[ "$cur" == -* ]]; then
            COMPREPLY=( $(compgen -W "-h --help -V --version" -- "$cur") )
        else
            COMPREPLY=( $(compgen -W "$commands" -- "$cur") )
        fi
        return 0
    fi

    case "$prev" in
        -f|--file|-o|--output)
            COMPREPLY=( $(compgen -f -- "$cur") )
            return 0 ;;
        --sanitize|--ops|--operations)
            COMPREPLY=( $(compgen -W "complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate" -- "$cur") )
            return 0 ;;
        -d|--descriptors|--descriptor)
            local prefix="" last="$cur"
            if [[ "$cur" == *,* ]]; then
                prefix="${cur%,*},"
                last="${cur##*,}"
            fi
            local descs="all $(cchem compute --list 2>/dev/null)"
            local matches=$(compgen -W "$descs" -- "$last")
            COMPREPLY=()
            local m
            for m in $matches; do
                COMPREPLY+=( "${prefix}${m}" )
            done
            return 0 ;;
        --category)
            COMPREPLY=( $(compgen -W "counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional" -- "$cur") )
            return 0 ;;
        -t|--type)
            COMPREPLY=( $(compgen -W "morgan circular pharmacophore wave autocorr2d" -- "$cur") )
            return 0 ;;
        --metric)
            COMPREPLY=( $(compgen -W "tanimoto dice cosine l2" -- "$cur") )
            return 0 ;;
        --splitting-method|--method)
            COMPREPLY=( $(compgen -W "random scaffold" -- "$cur") )
            return 0 ;;
        --style)
            COMPREPLY=( $(compgen -W "wireframe sticks balls-sticks spacefill surface" -- "$cur") )
            return 0 ;;
        --mode)
            COMPREPLY=( $(compgen -W "2d 3d" -- "$cur") )
            return 0 ;;
        --line-cap)
            COMPREPLY=( $(compgen -W "round butt square" -- "$cur") )
            return 0 ;;
        --surface-color)
            COMPREPLY=( $(compgen -W "uniform atom polarity" -- "$cur") )
            return 0 ;;
        --format)
            if [[ "$cmd" == "depict" || "$cmd" == "draw" || "$cmd" == "render" ]]; then
                COMPREPLY=( $(compgen -W "png jpg svg" -- "$cur") )
            else
                COMPREPLY=( $(compgen -W "text json csv bitstring" -- "$cur") )
            fi
            return 0 ;;
    esac

    case "$cmd" in
        canonicalize|canon|c)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output --no-stereo -k --kekulize --sanitize --list-tautomers -v --verbose -h --help" -- "$cur") ) ;;
        validate|val|v)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -o --output --valid-only -v --verbose -h --help" -- "$cur") ) ;;
        sanitize|san|s)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output --ops --operations --unsalt --neutralize --aromatize --kekulize --normalize --remove-stereo --remove-isotopes --remove-h --validate -v --verbose -h --help" -- "$cur") ) ;;
        tautomers|taut)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -o --output --canonical --max -v --verbose -h --help" -- "$cur") ) ;;
        compare|cmp|eq)
            COMPREPLY=( $(compgen -W "--no-stereo -v --verbose -h --help" -- "$cur") ) ;;
        scaffold|scaf|murcko)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output -v --verbose -h --help" -- "$cur") ) ;;
        compute|desc|d)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -d --descriptors -a --all -o --output --no-canonicalization -l --list --category --search -v --verbose -h --help" -- "$cur") ) ;;
        fingerprint|fp)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col -o --output -t --type -r --radius --channels --nbits --format -v --verbose -h --help" -- "$cur") ) ;;
        similarity|sim)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file -s --smiles-col --col --name-col -o --output -t --type -r --radius --channels --metric --binary --top --threshold -v --verbose -h --help" -- "$cur") ) ;;
        split|sp)
            COMPREPLY=( $(compgen -W "-f --file -o --output -s --smiles-col --col -r --split-ratios --ratios -m --splitting-method --method --stratified -n --ncpu --threads --seed -v --verbose -h --help" -- "$cur") ) ;;
        depict|draw|render)
            COMPREPLY=( $(compgen -W "-S --smiles -f --file --smiles-col --col --name-col --delimiter --prefix --format --limit --offset -o --output -s --style -m --mode -W --width -H --height --margin --scale --bond-length --bond-width --heteroatom-gap --line-cap --show-carbons --show-hydrogens --terminal-carbons --font-scale --colored-atoms --atom-filling --proportional-atoms --no-proportional --surface-color --max-iter --toggle-aromaticity --transparent --transparent-background --quality -v --verbose --debug -h --help" -- "$cur") ) ;;
        info|i)
            COMPREPLY=( $(compgen -W "-S --smiles --json -h --help" -- "$cur") ) ;;
        completions|completion)
            COMPREPLY=( $(compgen -W "bash zsh fish powershell -h --help" -- "$cur") ) ;;
    esac
}
complete -F _cchem_completions cchem
'''

_ZSH_COMPLETION = r'''#compdef cchem
# Zsh completion for cchem
# Enable with: eval "$(cchem completions zsh)"
_cchem_descriptors() {
    local -a descs
    descs=(all ${(f)"$(cchem compute --list 2>/dev/null)"})
    _values -s , 'descriptor' $descs
}

_cchem() {
    local context state line
    typeset -A opt_args

    local -a commands
    commands=(
        'canonicalize:Canonicalize SMILES strings'
        'validate:Validate SMILES syntax'
        'sanitize:Sanitize and normalize SMILES strings'
        'tautomers:Enumerate tautomers or compute canonical tautomer'
        'compare:Check chemical equivalence of two SMILES'
        'scaffold:Extract Bemis-Murcko scaffolds'
        'compute:Compute 3,800+ molecular descriptors'
        'fingerprint:Compute molecular fingerprints (Morgan, WaveFP, etc.)'
        'similarity:Compute pairwise similarity or screen libraries'
        'split:Split dataset into train/val/test sets'
        'depict:Generate 2D/3D molecular structure images'
        'info:Display physicochemical summary of a molecule'
        'completions:Generate shell completion scripts'
        'version:Show version information'
        'help:Show help message'
    )

    _arguments -C \
        '(-h --help)'{-h,--help}'[Show help message]' \
        '(-V --version)'{-V,--version}'[Show version information]' \
        '1:command:->cmd' \
        '*::arg:->args'

    case $state in
        cmd)
            _describe -t commands 'cchem command' commands
            ;;
        args)
            case $words[1] in
                canonicalize|canon|c)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[Single SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(csv|tsv|smi|smiles)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '--no-stereo[Ignore stereochemistry]' \
                        '(-k --kekulize)'{-k,--kekulize}'[Output Kekule form]' \
                        '--sanitize[Sanitization operations]:ops:(complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate)' \
                        '--list-tautomers[List tautomers]' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                validate|val|v)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '--valid-only[Output only valid entries]' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                sanitize|san|s)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '(--ops --operations)'{--ops,--operations}'[Operations list]:ops:(complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate)' \
                        '--unsalt[Remove salts]' '--neutralize[Neutralize charges]' \
                        '--aromatize[Aromatize rings]' '--kekulize[Kekulize rings]' \
                        '--normalize[Normalize functional groups]' '--remove-stereo[Remove stereochemistry]' \
                        '--remove-isotopes[Remove isotopes]' '--remove-h[Remove explicit H]' \
                        '--validate[Validate structure]' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                tautomers|taut)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '--canonical[Canonical tautomer only]' '--max[Max tautomers]:count:' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                compare|cmp|eq)
                    _arguments '--no-stereo[Ignore stereochemistry]' '(-v --verbose)'{-v,--verbose}'[Verbose output]' '(-h --help)'{-h,--help}'[Show help]' '1:smiles1:' '2:smiles2:' ;;
                scaffold|scaf|murcko)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                compute|desc|d)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(csv|tsv|smi|smiles)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-d --descriptors --descriptor)'{-d,--descriptors,--descriptor}'[Descriptor list]:descriptors:_cchem_descriptors' \
                        '(-a --all)'{-a,--all}'[Compute all descriptors]' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '--no-canonicalization[Skip canonicalization]' \
                        '(-l --list)'{-l,--list}'[List available descriptors]' \
                        '--category[Filter by category]:category:(counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional)' \
                        '--search[Search descriptor names]:pattern:' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                fingerprint|fp)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '(-t --type)'{-t,--type}'[Fingerprint type]:type:(morgan circular pharmacophore wave autocorr2d)' \
                        '(-r --radius)'{-r,--radius}'[Radius]:radius:' \
                        '--channels[WaveFP channels]:channels:(64 128 192 256)' \
                        '--nbits[Fold to N bits]:nbits:(512 1024 2048 4096)' \
                        '--format[Output format]:format:(text json csv bitstring)' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                similarity|sim)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[Query SMILES]:smiles:' \
                        '(-f --file)'{-f,--file}'[Library file]:file:_files -g "*.(smi|smiles|csv|tsv)"' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '--name-col[Name column]:column:' \
                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \
                        '(-t --type)'{-t,--type}'[Fingerprint type]:type:(morgan circular pharmacophore wave autocorr2d)' \
                        '(-r --radius)'{-r,--radius}'[Radius]:radius:' \
                        '--channels[WaveFP channels]:channels:(64 128 192 256)' \
                        '--metric[Similarity metric]:metric:(tanimoto dice cosine l2)' \
                        '--binary[Binary mode]' '--top[Top K hits]:k:' '--threshold[Min threshold]:t:' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                split|sp)
                    _arguments \
                        '(-f --file)'{-f,--file}'[Input CSV/TSV file]:file:_files -g "*.(csv|tsv)"' \
                        '(-o --output)'{-o,--output}'[Comma-separated output files]:files:' \
                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \
                        '(-r --split-ratios --ratios)'{-r,--split-ratios,--ratios}'[Split ratios]:ratios:' \
                        '(-m --splitting-method --method)'{-m,--splitting-method,--method}'[Method]:method:(random scaffold)' \
                        '--stratified[Stratified scaffold split]' \
                        '(-n --ncpu --threads)'{-n,--ncpu,--threads}'[Worker threads]:count:' \
                        '--seed[Random seed]:seed:' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \
                        '(-h --help)'{-h,--help}'[Show help]' ;;
                depict|draw|render)
                    _arguments \
                        '(-S --smiles)'{-S,--smiles}'[Single SMILES]:smiles:' \
                        '(-f --file)'{-f,--file}'[Input file (CSV/TSV/SMI)]:file:_files -g "*.(csv|tsv|smi|smiles|txt)"' \
                        '(--smiles-col --col)'{--smiles-col,--col}'[SMILES column name]:column:' \
                        '--name-col[Name/ID column]:column:' \
                        '--delimiter[Field delimiter]:delim:' '--prefix[Filename prefix]:prefix:' \
                        '--format[Batch image format]:format:(png jpg svg)' \
                        '--limit[Max molecules]:n:' '--offset[Skip rows]:n:' \
                        '(-o --output)'{-o,--output}'[Output file or directory]:path:_files' \
                        '(-s --style)'{-s,--style}'[Render style]:style:(wireframe sticks balls-sticks spacefill surface)' \
                        '(-m --mode)'{-m,--mode}'[Depiction mode]:mode:(2d 3d)' \
                        '(-W --width)'{-W,--width}'[Width in px]:px:' '(-H --height)'{-H,--height}'[Height in px]:px:' \
                        '--margin[Margin]:px:' '--scale[Resolution scale]:factor:' \
                        '--line-cap[Line cap]:cap:(round butt square)' \
                        '--surface-color[Surface color]:mode:(uniform atom polarity)' \
                        '(--transparent --transparent-background)'{--transparent,--transparent-background}'[Transparent background]' \
                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' '(-h --help)'{-h,--help}'[Show help]' ;;
                info|i)
                    _arguments '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' '--json[Output JSON]' '(-h --help)'{-h,--help}'[Show help]' ;;
                completions|completion)
                    _arguments '1:shell:(bash zsh fish powershell)' '(-h --help)'{-h,--help}'[Show help]' ;;
            esac
            ;;
    esac
}

if [ "$funcstack[1]" = "_cchem" ]; then
    _cchem "$@"
else
    compdef _cchem cchem
fi
'''

_FISH_COMPLETION = r'''# Fish completion for cchem
# Enable with: cchem completions fish | source
set -l cchem_cmds canonicalize canon c validate val v sanitize san s tautomers taut compare cmp eq scaffold scaf murcko compute desc d fingerprint fp similarity sim split sp depict draw render info i completions completion version help

complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a canonicalize -d 'Canonicalize SMILES strings'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a validate -d 'Validate SMILES syntax'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a sanitize -d 'Sanitize and normalize SMILES'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a tautomers -d 'Enumerate tautomers'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a compare -d 'Compare two SMILES strings'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a scaffold -d 'Extract Bemis-Murcko scaffolds'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a compute -d 'Compute molecular descriptors'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a fingerprint -d 'Compute molecular fingerprints'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a similarity -d 'Compute molecular similarity'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a split -d 'Split dataset (random/scaffold)'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a depict -d 'Generate 2D/3D structure images'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a info -d 'Molecule physicochemical summary'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a completions -d 'Generate shell completions'
complete -c cchem -f -n "not __fish_seen_subcommand_from $cchem_cmds" -a version -d 'Show version'

complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s d -l descriptors -r -f -a 'all (cchem compute --list 2>/dev/null)' -d 'Descriptors'
complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -l category -r -f -a 'counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional' -d 'Filter category'
complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp similarity sim' -s t -l type -r -f -a 'morgan circular pharmacophore wave autocorr2d' -d 'Fingerprint type'
complete -c cchem -n '__fish_seen_subcommand_from similarity sim' -l metric -r -f -a 'tanimoto dice cosine l2' -d 'Similarity metric'
complete -c cchem -n '__fish_seen_subcommand_from split sp' -s m -l splitting-method -r -f -a 'random scaffold' -d 'Splitting method'
complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s s -l style -r -f -a 'wireframe sticks balls-sticks spacefill surface' -d 'Render style'
complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s m -l mode -r -f -a '2d 3d' -d 'Depiction mode'
complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l format -r -f -a 'png jpg svg' -d 'Batch image format'
complete -c cchem -f -n '__fish_seen_subcommand_from completions completion' -a 'bash zsh fish powershell' -d 'Shell'
'''

_POWERSHELL_COMPLETION = r'''# PowerShell completion for cchem
# Enable with: cchem completions powershell | Out-String | Invoke-Expression
Register-ArgumentCompleter -Native -CommandName cchem -ScriptBlock {
    param($wordToComplete, $commandAst, $cursorPosition)
    $tokens = $commandAst.CommandElements | ForEach-Object { $_.Extent.Text }
    $commands = @('canonicalize','validate','sanitize','tautomers','compare','scaffold','compute','fingerprint','similarity','split','depict','info','completions','version','help')
    if ($tokens.Count -le 2 -and ($tokens.Count -lt 2 -or $tokens[1] -eq $wordToComplete)) {
        $commands | Where-Object { $_ -like "$wordToComplete*" } | ForEach-Object {
            [System.Management.Automation.CompletionResult]::new($_, $_, 'ParameterValue', $_)
        }
        return
    }
    $sub = $tokens[1]
    $opts = switch ($sub) {
        'canonicalize' { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','--no-stereo','-k','--kekulize','--sanitize','--list-tautomers','-v','--verbose','-h','--help') }
        'validate'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','--valid-only','-v','--verbose','-h','--help') }
        'sanitize'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','--ops','--unsalt','--neutralize','--aromatize','--kekulize','--normalize','--remove-stereo','--remove-isotopes','--remove-h','--validate','-v','--verbose','-h','--help') }
        'tautomers'    { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','--canonical','--max','-v','--verbose','-h','--help') }
        'compare'      { @('--no-stereo','-v','--verbose','-h','--help') }
        'scaffold'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','-v','--verbose','-h','--help') }
        'compute'      { @('-S','--smiles','-f','--file','-s','--smiles-col','-d','--descriptors','-a','--all','-o','--output','--no-canonicalization','-l','--list','--category','--search','-v','--verbose','-h','--help') }
        'fingerprint'  { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','-t','--type','-r','--radius','--channels','--nbits','--format','-v','--verbose','-h','--help') }
        'similarity'   { @('-S','--smiles','-f','--file','-s','--smiles-col','--name-col','-o','--output','-t','--type','-r','--radius','--channels','--metric','--binary','--top','--threshold','-v','--verbose','-h','--help') }
        'split'        { @('-f','--file','-o','--output','-s','--smiles-col','-r','--split-ratios','-m','--splitting-method','--stratified','-n','--ncpu','--seed','-v','--verbose','-h','--help') }
        'depict'       { @('-S','--smiles','-f','--file','--smiles-col','--name-col','--delimiter','--prefix','--format','--limit','--offset','-o','--output','-s','--style','-m','--mode','-W','--width','-H','--height','--margin','--scale','--transparent','-v','--verbose','-h','--help') }
        'info'         { @('-S','--smiles','--json','-h','--help') }
        'completions'  { @('bash','zsh','fish','powershell') }
        default        { @('-h','--help') }
    }
    $opts | Where-Object { $_ -like "$wordToComplete*" } | ForEach-Object {
        [System.Management.Automation.CompletionResult]::new($_, $_, 'ParameterValue', $_)
    }
}
'''

_COMPLETION_SCRIPTS = {
    "bash": _BASH_COMPLETION,
    "zsh": _ZSH_COMPLETION,
    "fish": _FISH_COMPLETION,
    "powershell": _POWERSHELL_COMPLETION,
    "pwsh": _POWERSHELL_COMPLETION,
}


def cmd_completions(args: argparse.Namespace) -> int:
    """Generate shell completion scripts."""
    script = _COMPLETION_SCRIPTS.get(args.shell.lower())
    if not script:
        _err(f"Unsupported shell: {args.shell}")
        return 1
    sys.stdout.write(script)
    return 0


def cmd_version(args: argparse.Namespace) -> int:
    """Show version information."""
    import pycchem

    print(f"pycchem {pycchem.__version__}")
    print(f"cchem library {pycchem.version()}")
    return 0


# ============================================================================
# Argument Parser Construction
# ============================================================================

def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cchem",
        description="High-performance cheminformatics toolkit (Python / C11).",
        epilog=(
            "Examples:\n"
            "  cchem canonicalize -S \"C(C)O\"\n"
            "  cchem compute -S \"CCO\" -d MolecularWeight,TPSA,WCLogP\n"
            "  cchem split -f data.csv -s smiles -o train.csv,test.csv -m scaffold\n"
            "  cchem depict -f mols.csv --smiles-col smiles -o images/ --format png\n"
            "  cchem completions zsh\n"
        ),
        formatter_class=CChemHelpFormatter,
    )
    parser.add_argument(
        "--version", "-V",
        action="store_true",
        help="Show version information and exit",
    )

    subparsers = parser.add_subparsers(
        dest="command",
        title="Commands",
        metavar="<command>",
    )

    def _add_sub(name: str, **kwargs) -> argparse.ArgumentParser:
        kwargs.setdefault("formatter_class", CChemHelpFormatter)
        return subparsers.add_parser(name, **kwargs)

    # canonicalize
    p_canon = _add_sub(
        "canonicalize",
        aliases=["canon", "c"],
        help="Canonicalize SMILES strings (single or CSV/TSV/SMI batch)",
        description="Canonicalize SMILES strings (aromatized by default). Supports single SMILES and CSV/TSV/SMI files.",
        epilog=(
            "Examples:\n"
            "  cchem canonicalize -S \"C(C)O\"\n"
            "  cchem canonicalize -S \"[Na+].CC(=O)[O-]\" --sanitize unsalt\n"
            "  cchem canonicalize -f data.csv -s smiles -o canonical.csv\n"
        ),
    )
    g = p_canon.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string to canonicalize")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-c", "--outcol", default="canonical_smiles", metavar="NAME", help="Output column name (default: %(default)s)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output file (.smi, .csv, .tsv)")
    g2 = p_canon.add_argument_group("Canonicalization & Sanitization")
    g2.add_argument("--no-stereo", action="store_true", help="Ignore stereochemistry")
    g2.add_argument("-k", "--kekulize", action="store_true", help="Output Kekule form")
    g2.add_argument("--sanitize", metavar="OPTS", help="Apply sanitization ('complete' or comma-separated list)")
    g2.add_argument("--list-tautomers", action="store_true", help="List tautomeric forms instead of canonicalizing")
    p_canon.add_argument("-v", "--verbose", action="store_true", help="Show detailed errors")
    p_canon.set_defaults(func=cmd_canonicalize)

    # validate
    p_val = _add_sub(
        "validate",
        aliases=["val", "v"],
        help="Validate SMILES syntax (single or CSV/TSV/SMI batch)",
        description="Validate SMILES syntax for a single string or a CSV/TSV/SMI file.",
    )
    g = p_val.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string to validate")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-o", "--output", metavar="FILE", help="Optional output file")
    g.add_argument("--valid-only", action="store_true", help="Output only valid SMILES")
    p_val.add_argument("-v", "--verbose", action="store_true", help="Show all results")
    p_val.set_defaults(func=cmd_validate)

    # sanitize
    p_san = _add_sub(
        "sanitize",
        aliases=["san", "s"],
        help="Sanitize and normalize SMILES strings",
        description="Sanitize and normalize SMILES strings (unsalt, neutralize, aromatize, etc.).",
    )
    g = p_san.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-c", "--outcol", default="sanitized_smiles", metavar="NAME", help="Output column name (default: %(default)s)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output file")
    g2 = p_san.add_argument_group("Operations (default: complete)")
    g2.add_argument("--ops", "--operations", dest="ops", metavar="LIST", help="Comma-separated operations or 'complete'")
    g2.add_argument("--unsalt", action="store_true", help="Remove salts, keep largest fragment")
    g2.add_argument("--neutralize", action="store_true", help="Neutralize formal charges")
    g2.add_argument("--aromatize", action="store_true", help="Perceive and apply aromaticity")
    g2.add_argument("--kekulize", action="store_true", help="Convert aromatic bonds to Kekule form")
    g2.add_argument("--normalize", action="store_true", help="Normalize functional groups")
    g2.add_argument("--remove-stereo", action="store_true", help="Remove stereochemistry")
    g2.add_argument("--remove-isotopes", action="store_true", help="Remove isotope labels")
    g2.add_argument("--remove-h", action="store_true", help="Remove explicit hydrogens")
    g2.add_argument("--validate", action="store_true", help="Validate structure")
    p_san.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_san.set_defaults(func=cmd_sanitize)

    # tautomers
    p_taut = _add_sub(
        "tautomers",
        aliases=["taut"],
        help="Enumerate tautomers or compute canonical tautomer",
        description="Enumerate tautomeric forms or return the canonical tautomer.",
    )
    g = p_taut.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output file")
    p_taut.add_argument("--canonical", action="store_true", help="Output only the canonical tautomer")
    p_taut.add_argument("--max", type=int, default=100, metavar="N", help="Maximum tautomers (default: %(default)s)")
    p_taut.add_argument("-v", "--verbose", action="store_true", help="Show stability scores and canonical marker")
    p_taut.set_defaults(func=cmd_tautomers)

    # compare
    p_cmp = _add_sub(
        "compare",
        aliases=["cmp", "eq"],
        help="Compare two SMILES strings for equivalence",
        description="Check whether two SMILES strings represent the same molecule.",
    )
    p_cmp.add_argument("smiles1", metavar="SMILES1", help="First SMILES string")
    p_cmp.add_argument("smiles2", metavar="SMILES2", help="Second SMILES string")
    p_cmp.add_argument("--no-stereo", action="store_true", help="Ignore stereochemistry")
    p_cmp.add_argument("-v", "--verbose", action="store_true", help="Show canonical forms")
    p_cmp.set_defaults(func=cmd_compare)

    # scaffold
    p_scaf = _add_sub(
        "scaffold",
        aliases=["scaf", "murcko"],
        help="Extract Bemis-Murcko scaffolds",
        description="Extract Bemis-Murcko scaffolds from SMILES strings or tabular files.",
    )
    g = p_scaf.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-c", "--outcol", default="scaffold", metavar="NAME", help="Output column name (default: %(default)s)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output file (.smi, .csv, .tsv)")
    p_scaf.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_scaf.set_defaults(func=cmd_scaffold)

    # compute
    p_comp = _add_sub(
        "compute",
        aliases=["desc", "d"],
        help="Compute 3,800+ molecular descriptors",
        description="Compute molecular descriptors from single SMILES or CSV/TSV/SMI datasets.",
    )
    g = p_comp.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.csv, .tsv, .smi)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output CSV/TSV file")
    g2 = p_comp.add_argument_group("Descriptor Selection")
    g2.add_argument("-d", "--descriptors", "--descriptor", dest="descriptor", metavar="LIST", help="Comma-separated descriptor names or 'all'")
    g2.add_argument("-a", "--all", action="store_true", help="Compute all descriptors")
    g2.add_argument("--category", metavar="CAT", help="Filter by category (counts, ratios, properties, electronic, steric, energetic, bitstring, fingerprint, custom, constitutional)")
    g2.add_argument("-l", "--list", action="store_true", help="List available descriptors")
    g2.add_argument("--search", metavar="PATTERN", help="Filter --list by case-insensitive substring")
    g2.add_argument("--no-canonicalization", action="store_true", help="Skip canonicalization before computing")
    p_comp.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_comp.set_defaults(func=cmd_compute)

    # fingerprint
    p_fp = _add_sub(
        "fingerprint",
        aliases=["fp"],
        help="Compute molecular fingerprints (Morgan, circular, pharmacophore, WaveFP, Autocorr2D)",
        description="Compute sparse, folded, or continuous molecular fingerprints.",
    )
    g = p_fp.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string")
    g.add_argument("-f", "--file", metavar="FILE", help="Input file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output file")
    g2 = p_fp.add_argument_group("Fingerprint Options")
    g2.add_argument("-t", "--type", default="morgan", choices=["morgan", "circular", "pharmacophore", "wave", "autocorr2d"], help="Fingerprint algorithm (default: %(default)s)")
    g2.add_argument("-r", "--radius", type=int, metavar="N", help="Radius (default: 2 discrete, 3 wave)")
    g2.add_argument("--channels", type=int, default=128, metavar="N", help="WaveFP channels: 64, 128, 192, 256 (default: %(default)s)")
    g2.add_argument("--nbits", type=int, default=0, metavar="N", help="Fold discrete fingerprint to N bits")
    g2.add_argument("--format", default="text", choices=["text", "json", "csv", "bitstring"], help="Output format (default: %(default)s)")
    p_fp.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_fp.set_defaults(func=cmd_fingerprint)

    # similarity
    p_sim = _add_sub(
        "similarity",
        aliases=["sim"],
        help="Pairwise similarity or library screening",
        description="Compute pairwise molecular similarity or screen a library file against a query SMILES.",
    )
    g = p_sim.add_argument_group("Input / Output")
    g.add_argument("smiles_pair", nargs="*", metavar="SMILES", help="Two SMILES strings for pairwise similarity")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Query SMILES string (for screening with -f)")
    g.add_argument("-f", "--file", metavar="FILE", help="Library file (.smi, .csv, .tsv)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name (CSV/TSV)")
    g.add_argument("--name-col", metavar="NAME", help="Optional name/ID column (CSV/TSV)")
    g.add_argument("-o", "--output", metavar="FILE", help="Output CSV/TSV file")
    g2 = p_sim.add_argument_group("Similarity Options")
    g2.add_argument("-t", "--type", default="morgan", choices=["morgan", "circular", "pharmacophore", "wave", "autocorr2d"], help="Fingerprint algorithm (default: %(default)s)")
    g2.add_argument("-r", "--radius", type=int, metavar="N", help="Fingerprint radius")
    g2.add_argument("--channels", type=int, default=128, metavar="N", help="WaveFP channels (default: %(default)s)")
    g2.add_argument("--metric", choices=["tanimoto", "dice", "cosine", "l2"], help="Metric (default: tanimoto discrete, cosine continuous)")
    g2.add_argument("--binary", action="store_true", help="Use binary presence/absence for discrete fingerprints")
    g2.add_argument("--top", type=int, default=0, metavar="K", help="Return only top K hits")
    g2.add_argument("--threshold", type=float, metavar="T", help="Similarity threshold filter")
    p_sim.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_sim.set_defaults(func=cmd_similarity)

    # split
    p_split = _add_sub(
        "split",
        aliases=["sp"],
        help="Split CSV/TSV dataset into train/val/test sets (random or scaffold)",
        description="Split a CSV or TSV dataset into train/validation/test sets (random or Bemis-Murcko scaffold).",
        epilog=(
            "Examples:\n"
            "  cchem split -f data.csv -s smiles -o train.csv,test.csv\n"
            "  cchem split -f data.csv -s smiles -o train.csv,val.csv,test.csv -r 80,10,10\n"
            "  cchem split -f data.tsv -s smiles -o train.tsv,test.tsv -m scaffold --stratified --seed 42\n"
        ),
    )
    g = p_split.add_argument_group("Input / Output")
    g.add_argument("-f", "--file", required=True, metavar="FILE", help="Input CSV or TSV file")
    g.add_argument("-o", "--output", required=True, metavar="F1,F2,...", help="Comma-separated output file names (2 to 10)")
    g.add_argument("-s", "--smiles-col", "--col", dest="smiles_col", default="smiles", metavar="NAME", help="SMILES column name (default: %(default)s)")
    g2 = p_split.add_argument_group("Split Options")
    g2.add_argument("-r", "--split-ratios", "--ratios", dest="split_ratios", metavar="RATIOS", help="Split ratios, e.g. '80,10,10' or '0.8,0.1,0.1'")
    g2.add_argument("-m", "--splitting-method", "--method", dest="splitting_method", default="random", choices=["random", "scaffold"], help="Splitting method (default: %(default)s)")
    g2.add_argument("--stratified", action="store_true", help="Distribute each scaffold proportionally across splits")
    g2.add_argument("-n", "--ncpu", "--threads", dest="ncpu", type=int, default=0, metavar="N", help="Worker threads")
    g2.add_argument("--seed", type=int, default=0, metavar="N", help="Random seed (0 uses current time)")
    p_split.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_split.set_defaults(func=cmd_split)

    # depict (delegates to native cchem binary)
    p_dep = _add_sub(
        "depict",
        aliases=["draw", "render"],
        help="Generate 2D/3D structure images (single or CSV/TSV/SMI batch; uses native cchem)",
        description="Generate 2D/3D molecular structure images from a SMILES or CSV/TSV/SMI file (delegates to native cchem binary).",
        epilog=(
            "Examples:\n"
            "  cchem depict -S \"c1ccccc1\" -o benzene.png\n"
            "  cchem depict -f mols.smi -o images/ --format svg\n"
            "  cchem depict -f data.csv --smiles-col smiles --name-col id -o images/\n"
            "  cchem depict -f data.tsv --smiles-col SMILES -o \"out/{name}.png\"\n"
        ),
    )
    g = p_dep.add_argument_group("Input / Output")
    g.add_argument("-S", "--smiles", metavar="SMILES", help="Single SMILES string to depict")
    g.add_argument("-f", "--file", metavar="FILE", help="Batch input file (.csv, .tsv, .smi, .smiles, .txt)")
    g.add_argument("--smiles-col", "--col", dest="smiles_col", metavar="NAME", help="SMILES column name for CSV/TSV")
    g.add_argument("--name-col", metavar="NAME", help="Name/ID column for output filenames")
    g.add_argument("--delimiter", metavar="CHAR", help="Field delimiter override")
    g.add_argument("-o", "--output", metavar="PATH", help="Output image file (single) or directory/template (batch)")
    g.add_argument("--format", choices=["png", "jpg", "svg"], help="Batch output image format (default: png)")
    g.add_argument("--prefix", default="mol_", metavar="STR", help="Filename prefix when unnamed (default: %(default)s)")
    g.add_argument("--offset", type=int, default=0, metavar="N", help="Skip first N molecules in batch mode")
    g.add_argument("--limit", type=int, default=0, metavar="N", help="Max molecules to depict in batch mode")
    g2 = p_dep.add_argument_group("Render Style & Dimensions")
    g2.add_argument("-s", "--style", choices=["wireframe", "sticks", "balls-sticks", "spacefill", "surface"], default="wireframe", help="Render style")
    g2.add_argument("-m", "--mode", choices=["2d", "3d"], default="2d", help="Depiction mode (default: %(default)s)")
    g2.add_argument("-W", "--width", type=int, default=800, metavar="PX", help="Image width")
    g2.add_argument("-H", "--height", type=int, default=800, metavar="PX", help="Image height")
    g2.add_argument("--margin", type=int, default=50, metavar="PX", help="Margin in pixels")
    g2.add_argument("--scale", type=float, default=1.0, metavar="FACTOR", help="Resolution multiplier")
    g2.add_argument("--bond-length", type=float, metavar="PX", help="Bond length")
    g2.add_argument("--bond-width", type=float, metavar="PX", help="Bond line width")
    g2.add_argument("--heteroatom-gap", type=float, metavar="0-1", help="Gap at heteroatoms")
    g2.add_argument("--line-cap", choices=["round", "butt", "square"], help="Line cap style")
    g2.add_argument("--show-carbons", action="store_true", help="Show 'C' labels on carbons")
    g2.add_argument("--show-hydrogens", action="store_true", help="Show hydrogen labels")
    g2.add_argument("--terminal-carbons", action="store_true", help="Show CH3 on terminal carbons")
    g2.add_argument("--font-scale", type=float, metavar="N", help="Font scaling factor")
    g2.add_argument("--colored-atoms", action="store_true", help="Use element colors for atom labels")
    g2.add_argument("--atom-filling", action="store_true", help="Draw atoms as filled CPK spheres")
    g2.add_argument("--proportional-atoms", action="store_true", help="Scale atoms by VDW radius")
    g2.add_argument("--no-proportional", action="store_true", help="Disable proportional sizing")
    g2.add_argument("--surface-color", choices=["uniform", "atom", "polarity"], help="Surface color mode")
    g2.add_argument("--max-iter", type=int, metavar="N", help="3D optimization iterations")
    g2.add_argument("--toggle-aromaticity", action="store_true", help="Draw aromatic circles")
    g2.add_argument("--transparent", "--transparent-background", action="store_true", help="Transparent background (PNG/SVG)")
    g2.add_argument("--quality", type=int, metavar="1-100", help="JPEG quality")
    p_dep.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    p_dep.add_argument("--debug", action="store_true", help="Debug output")
    p_dep.set_defaults(func=cmd_depict)

    # info
    p_info = _add_sub(
        "info",
        aliases=["i"],
        help="Display physicochemical and structural summary of a molecule",
        description="Display a rich physicochemical and structural summary of a molecule.",
    )
    p_info.add_argument("positional_smiles", nargs="?", metavar="SMILES", help="SMILES string")
    p_info.add_argument("-S", "--smiles", metavar="SMILES", help="SMILES string")
    p_info.add_argument("--json", action="store_true", help="Output machine-readable JSON")
    p_info.set_defaults(func=cmd_info)

    # completions
    p_comp_sh = _add_sub(
        "completions",
        aliases=["completion"],
        help="Generate shell completions (bash, zsh, fish, powershell)",
        description="Generate shell completion scripts for cchem.",
        epilog=(
            "Examples:\n"
            "  eval \"$(cchem completions bash)\"\n"
            "  eval \"$(cchem completions zsh)\"\n"
            "  cchem completions fish | source\n"
        ),
    )
    p_comp_sh.add_argument("shell", choices=["bash", "zsh", "fish", "powershell"], help="Target shell")
    p_comp_sh.set_defaults(func=cmd_completions)

    # version subcommand
    p_ver = _add_sub("version", help="Show version information")
    p_ver.set_defaults(func=cmd_version)

    # help subcommand
    p_help = _add_sub("help", help="Show this help message")
    p_help.set_defaults(func=lambda _args: (parser.print_help(), 0)[1])

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    """Main entry point for the CLI."""
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    parser = _build_parser()
    args = parser.parse_args(raw_argv)

    if args.version:
        return cmd_version(args)

    if not args.command:
        parser.print_help()
        return 0

    if args.command in ("depict", "draw", "render"):
        # Pass the original subcommand flags through to the native binary
        idx = next((i for i, tok in enumerate(raw_argv) if tok in ("depict", "draw", "render")), None)
        args._raw_subargs = raw_argv[idx + 1 :] if idx is not None else []

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())

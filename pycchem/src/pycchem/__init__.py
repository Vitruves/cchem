"""
pycchem - Python bindings for cchem cheminformatics library

High-performance SMILES canonicalization and molecular descriptor computation.

Example usage:
    >>> import pycchem
    >>> pycchem.canonicalize("c1ccccc1")
    'c1ccccc1'
    >>> mol = pycchem.Molecule("CCO")
    >>> mol.descriptors()["MolecularWeight"]
    46.069
"""

from __future__ import annotations

import atexit
from collections import Counter
from functools import lru_cache
from typing import Dict, List, Optional, Union

try:
    from ._cchem_ffi import ffi, lib
except ImportError as e:
    raise ImportError(
        "cchem C library not found. Make sure cchem is compiled and installed."
    ) from e


__version__ = ffi.string(lib.cchem_version()).decode("ascii")
__all__ = [
    "Molecule",
    "canonicalize",
    "canonicalize_batch",
    "sanitize",
    "validate",
    "are_equivalent",
    "tautomers",
    "canonical_tautomer",
    "murcko_scaffold",
    "split_dataset",
    "split_csv",
    "fingerprint_similarity",
    "compute_descriptor",
    "compute_descriptors",
    "list_descriptors",
    "descriptor_categories",
    "version",
    "CChemError",
    "ParseError",
    "InvalidSmilesError",
]


# ============================================================================
# Exceptions
# ============================================================================

class CChemError(Exception):
    """Base exception for cchem errors."""
    pass


class ParseError(CChemError):
    """SMILES parsing error."""
    pass


class InvalidSmilesError(CChemError):
    """Invalid SMILES string."""
    pass


# Status code to exception mapping
_STATUS_EXCEPTIONS = {
    lib.CCHEM_ERROR_INVALID_INPUT: (CChemError, "Invalid input"),
    lib.CCHEM_ERROR_MEMORY: (CChemError, "Memory allocation failed"),
    lib.CCHEM_ERROR_PARSE: (ParseError, "Parse error"),
    lib.CCHEM_ERROR_INVALID_SMILES: (InvalidSmilesError, "Invalid SMILES"),
    lib.CCHEM_ERROR_RING_CLOSURE: (ParseError, "Ring closure error"),
    lib.CCHEM_ERROR_STEREO: (CChemError, "Stereochemistry error"),
    lib.CCHEM_ERROR_FILE_IO: (CChemError, "File I/O error"),
    lib.CCHEM_ERROR_THREAD: (CChemError, "Threading error"),
    lib.CCHEM_ERROR_NOT_IMPLEMENTED: (CChemError, "Not implemented"),
}


def _check_status(status: int, error_buf=None) -> None:
    """Check status code and raise appropriate exception."""
    if status == lib.CCHEM_OK:
        return
    exc_class, default_msg = _STATUS_EXCEPTIONS.get(status, (CChemError, "Unknown error"))
    if error_buf is not None:
        msg = ffi.string(error_buf).decode("utf-8")
        if msg:
            raise exc_class(msg)
    raise exc_class(default_msg)


def _encode_smiles(smiles: str) -> bytes:
    """Encode SMILES string to bytes."""
    if not isinstance(smiles, str):
        raise TypeError(f"Expected str, got {type(smiles).__name__}")
    if "\0" in smiles:
        raise ValueError("Embedded NUL characters are not supported")
    return smiles.encode("utf-8")


# ============================================================================
# Library Initialization
# ============================================================================

# Initialize library and descriptors on import
lib.cchem_init()
lib.descriptors_init()


@atexit.register
def _cleanup():
    """Cleanup library resources on exit."""
    lib.descriptors_cleanup()
    lib.cchem_cleanup()


def version() -> str:
    """Get cchem library version."""
    return __version__


# ============================================================================
# Molecule Class
# ============================================================================

@lru_cache(maxsize=64)
def _resolve_descriptors(names):
    """Reuse the immutable registry entries for a requested column order."""
    known = [(name, lib.descriptor_get(_encode_smiles(name))) for name in names]
    known = [(name, d) for name, d in known if d != ffi.NULL]
    defs = ffi.new("const descriptor_def_t*[]", [d for _, d in known])
    columns = [(name, d.value_type == lib.DESC_VALUE_INT) for name, d in known]
    return defs, columns


class Molecule:
    """
    Molecular structure parsed from SMILES.

    Provides access to canonicalization, sanitization, and descriptor computation.

    Example:
        >>> mol = Molecule("CCO")
        >>> mol.canonical_smiles
        'CCO'
        >>> mol.descriptors()["MolecularWeight"]
        46.069
    """

    __slots__ = ("_mol", "_smiles", "_canonical_smiles", "_descriptors_cache")

    def __init__(self, smiles: str):
        """
        Create a Molecule from a SMILES string.

        Args:
            smiles: SMILES string to parse

        Raises:
            ParseError: If SMILES cannot be parsed
            InvalidSmilesError: If SMILES is invalid
        """
        self._smiles = smiles
        self._canonical_smiles: Optional[str] = None
        self._descriptors_cache: Optional[Dict[str, Union[int, float]]] = None

        error_buf = ffi.new("char[512]")
        mol = lib.smiles_to_molecule(_encode_smiles(smiles), error_buf, 512)
        if mol == ffi.NULL:
            msg = ffi.string(error_buf).decode("utf-8")
            raise ParseError(msg or f"Failed to parse SMILES: {smiles}")

        # Shallow copies share this handle. Free it when the last reference goes away.
        self._mol = ffi.gc(mol, lib.molecule_free)

    def __repr__(self) -> str:
        return f"Molecule({self._smiles!r})"

    def __str__(self) -> str:
        return self.canonical_smiles

    @property
    def smiles(self) -> str:
        """Original SMILES string."""
        return self._smiles

    @property
    def canonical_smiles(self) -> str:
        """Canonical SMILES representation."""
        if self._canonical_smiles is None:
            result = lib.molecule_to_canonical_smiles(self._mol, ffi.NULL)
            if result == ffi.NULL:
                raise CChemError("Failed to generate canonical SMILES")
            try:
                self._canonical_smiles = ffi.string(result).decode("utf-8")
            finally:
                lib.free(result)
        return self._canonical_smiles

    @property
    def murcko_scaffold(self) -> str:
        """Bemis-Murcko scaffold SMILES (empty string for acyclic molecules)."""
        buf = ffi.new("char[4096]")
        status = lib.molecule_get_murcko_scaffold(self._mol, buf, 4096)
        _check_status(status)
        return ffi.string(buf).decode("utf-8")

    def tautomers(self, max_tautomers: int = 100) -> List[str]:
        """Enumerate tautomeric forms of this molecule."""
        if not 1 <= max_tautomers <= lib.MAX_TAUTOMERS:
            raise ValueError(f"max_tautomers must be between 1 and {lib.MAX_TAUTOMERS}")
        opts = ffi.new("tautomer_options_t*", lib.TAUTOMER_OPTIONS_DEFAULT)
        opts.max_tautomers = max_tautomers
        res = ffi.new("tautomer_result_t*")
        status = lib.tautomer_enumerate(self._mol, opts, res)
        _check_status(status)
        try:
            return [ffi.string(res.smiles[i]).decode("utf-8") for i in range(res.num_tautomers)]
        finally:
            lib.tautomer_result_free(res)

    def descriptors(self, names: Optional[List[str]] = None) -> Dict[str, Optional[Union[int, float]]]:
        """
        Compute molecular descriptors.

        Args:
            names: List of descriptor names to compute. If None, computes all descriptors.

        Returns:
            Dictionary mapping descriptor names to values. Unknown names map to None.

        Example:
            >>> mol = Molecule("CCO")
            >>> mol.descriptors(["MolecularWeight", "CarbonCount"])
            {'MolecularWeight': 46.069, 'CarbonCount': 2}
        """
        if names is None:
            # Compute all descriptors (cached)
            if self._descriptors_cache is not None:
                return self._descriptors_cache.copy()

            num_desc = lib.descriptor_count()
            names_arr = ffi.new("const char*[]", num_desc)
            values_arr = ffi.new("descriptor_value_t[]", num_desc)

            count = lib.descriptors_compute_all(self._mol, names_arr, values_arr, num_desc)

            if count < 0:
                raise CChemError("Failed to compute descriptors")

            result = {}
            for i in range(count):
                name = ffi.string(names_arr[i]).decode("utf-8")
                desc_def = lib.descriptor_get(names_arr[i])
                if desc_def != ffi.NULL and desc_def.value_type == lib.DESC_VALUE_INT:
                    result[name] = values_arr[i].i
                else:
                    result[name] = values_arr[i].d

            self._descriptors_cache = result
            return result.copy()
        if isinstance(names, str):
            raise TypeError("Pass a list of descriptor names or use descriptor(name)")
        result = dict.fromkeys(names)
        defs, columns = _resolve_descriptors(tuple(result))
        if columns:
            values = ffi.new("descriptor_value_t[]", len(columns))
            _check_status(lib.descriptors_compute_resolved(self._mol, defs, len(columns), values))
            for i, (name, integer) in enumerate(columns):
                result[name] = values[i].i if integer else values[i].d
        return result

    def circular_fingerprint(self, radius: int = 2) -> Dict[int, int]:
        """Return a sparse 2D fingerprint mapping environment IDs to counts.

        Each heavy atom contributes once per radius from zero through
        `radius`. The identifiers are specific to cchem. Hydrogen atoms
        are implicit in the environments and stereochemistry is ignored.
        """
        return self._fingerprint(lib.molecule_circular_fingerprint, radius)

    def morgan_fingerprint(self, radius: int = 2) -> Dict[int, int]:
        """Return a sparse Rogers & Hahn (2010) Morgan/ECFP fingerprint with
        bond-set deduplication per radius, mapping environment IDs to counts.
        """
        return self._fingerprint(lib.molecule_morgan_fingerprint, radius)

    def pharmacophore_fingerprint(self, radius: int = 2) -> Dict[int, int]:
        """Return circular counts seeded with pharmacophore roles in C.

        Radius-zero IDs are masks for donor, acceptor, positive, negative,
        lipophilic, halogen and aromatic roles, from the least significant
        bit. Higher radii incorporate bond types and neighboring roles.
        """
        return self._fingerprint(lib.molecule_pharmacophore_fingerprint, radius)

    def wave_fingerprint(self, radius: int = 3, channels: int = 128) -> List[float]:
        """Return the continuous WaveFP (Kuramoto Characteristic-Wave Oscillator) fingerprint.

        Computes `(radius + 1) * 2 * channels` floats in pure C using multi-octave
        orthogonal harmonic probes and nonlinear Kuramoto phase-coupled wave
        refinement across bonds. Invariant to atom ordering, explicit hydrogens,
        and Kekule/aromatic representation.
        """
        if not isinstance(radius, int) or isinstance(radius, bool):
            raise TypeError("radius must be an integer")
        if not isinstance(channels, int) or isinstance(channels, bool):
            raise TypeError("channels must be an integer")
        if not 0 <= radius <= lib.CCHEM_WAVE_FP_MAX_RADIUS:
            raise ValueError(f"radius must be between 0 and {lib.CCHEM_WAVE_FP_MAX_RADIUS}")
        if not (64 <= channels <= lib.CCHEM_WAVE_FP_MAX_CHANNELS and channels % 64 == 0):
            raise ValueError(
                f"channels must be a multiple of 64 between 64 and {lib.CCHEM_WAVE_FP_MAX_CHANNELS}"
            )
        n = lib.molecule_wave_fingerprint(self._mol, radius, channels, ffi.NULL, 0)
        if n < 0:
            _check_status(n)
        buf = ffi.new("float[]", n)
        status = lib.molecule_wave_fingerprint(self._mol, radius, channels, buf, n)
        if status < 0:
            _check_status(status)
        return [float(buf[i]) for i in range(n)]

    def autocorr2d_fingerprint(self) -> List[float]:
        """Return the 310-float bit-parallel 2D property autocorrelation fingerprint.

        Computes linear sums, Broto-Moreau (ATS), centered (ATSC), Moran (MATS),
        and Geary (GATS) 2D autocorrelations across 10 physicochemical weighting
        schemes for topological lags 0..7 in pure C.
        """
        n = lib.CCHEM_AUTOCORR2D_FP_SIZE
        buf = ffi.new("float[]", n)
        status = lib.molecule_autocorr2d_fingerprint(self._mol, buf, n)
        if status < 0:
            _check_status(status)
        return [float(buf[i]) for i in range(n)]

    def _fingerprint(self, function, radius: int) -> Dict[int, int]:
        if not isinstance(radius, int) or isinstance(radius, bool):
            raise TypeError("radius must be an integer")
        if not 0 <= radius <= lib.CCHEM_MAX_FP_RADIUS:
            raise ValueError(f"radius must be between 0 and {lib.CCHEM_MAX_FP_RADIUS}")
        n = function(self._mol, radius, ffi.NULL, 0)
        if n < 0:
            _check_status(n)
        ids = ffi.new("uint64_t[]", n)
        status = function(self._mol, radius, ids, n)
        if status < 0:
            _check_status(status)
        return dict(Counter(ids[i] for i in range(status)))

    def descriptor(self, name: str) -> Union[int, float]:
        """
        Compute a single descriptor.

        Args:
            name: Descriptor name

        Returns:
            Descriptor value

        Raises:
            CChemError: If descriptor computation fails
        """
        value = ffi.new("descriptor_value_t*")
        status = lib.descriptor_compute(self._mol, _encode_smiles(name), value)
        _check_status(status)

        desc_def = lib.descriptor_get(_encode_smiles(name))
        if desc_def != ffi.NULL and desc_def.value_type == lib.DESC_VALUE_INT:
            return value.i
        return value.d


# ============================================================================
# High-Level Functions
# ============================================================================

def canonicalize(
    smiles: str,
    *,
    isomeric: bool = True,
    kekulize: bool = False,
) -> str:
    """
    Canonicalize a SMILES string.

    Args:
        smiles: SMILES string to canonicalize
        isomeric: Include stereochemistry (default: True)
        kekulize: Convert aromatic to Kekule form (default: False)

    Returns:
        Canonical SMILES string

    Raises:
        ParseError: If SMILES cannot be parsed
        InvalidSmilesError: If SMILES is invalid

    Example:
        >>> canonicalize("C(C)O")
        'CCO'
        >>> canonicalize("c1ccccc1")
        'c1ccccc1'
    """
    error_buf = ffi.new("char[512]")

    # Use default options with modifications
    options = ffi.new("canon_options_t*")
    options.preserve_stereo = isomeric
    options.kekulize = kekulize
    options.remove_explicit_h = True
    options.remove_atom_maps = False
    options.canonical_stereo = True
    options.use_isomeric = isomeric
    options.use_isotopes = True
    options.use_charges = True

    result = lib.smiles_canonicalize(_encode_smiles(smiles), options, error_buf, 512)

    if result == ffi.NULL:
        msg = ffi.string(error_buf).decode("utf-8")
        raise ParseError(msg or f"Failed to canonicalize: {smiles}")

    try:
        return ffi.string(result).decode("utf-8")
    finally:
        lib.free(result)


def canonicalize_batch(
    smiles_list: List[str],
    *,
    isomeric: bool = True,
    n_threads: int = 1,
) -> List[Optional[str]]:
    """
    Canonicalize multiple SMILES strings.

    Args:
        smiles_list: List of SMILES strings
        isomeric: Include stereochemistry (default: True)
        n_threads: Number of threads (currently single-threaded in Python)

    Returns:
        List of canonical SMILES (None for failed entries)

    Example:
        >>> canonicalize_batch(["CCO", "c1ccccc1", "invalid"])
        ['CCO', 'c1ccccc1', None]
    """
    # TODO: Implement native C batch processing for better performance
    results = []
    for smi in smiles_list:
        try:
            results.append(canonicalize(smi, isomeric=isomeric))
        except (CChemError, ValueError):
            results.append(None)
    return results


# Sanitization flag mapping
_SANITIZE_FLAGS = {
    "unsalt": lib.SANITIZE_UNSALT,
    "aromatize": lib.SANITIZE_AROMATIZE,
    "kekulize": lib.SANITIZE_KEKULIZE,
    "neutralize": lib.SANITIZE_NEUTRALIZE,
    "remove_stereo": lib.SANITIZE_REMOVE_STEREO,
    "remove_isotopes": lib.SANITIZE_REMOVE_ISOTOPES,
    "remove_h": lib.SANITIZE_REMOVE_H,
    "normalize": lib.SANITIZE_NORMALIZE,
    "validate": lib.SANITIZE_VALIDATE,
    "complete": (
        lib.SANITIZE_UNSALT | lib.SANITIZE_AROMATIZE |
        lib.SANITIZE_NEUTRALIZE | lib.SANITIZE_NORMALIZE |
        lib.SANITIZE_VALIDATE
    ),
}


def sanitize(
    smiles: str,
    *,
    operations: Union[str, List[str]] = "complete",
) -> str:
    """
    Sanitize a SMILES string.

    Args:
        smiles: SMILES string to sanitize
        operations: Sanitization operations to apply. Can be:
            - "complete": Full sanitization (unsalt + aromatize + neutralize + normalize + validate)
            - List of operations: ["unsalt", "aromatize", "neutralize", "normalize",
                                   "kekulize", "remove_stereo", "remove_isotopes",
                                   "remove_h", "validate"]

    Returns:
        Sanitized SMILES string

    Example:
        >>> sanitize("[Na+].CC(=O)[O-]")
        'CC(=O)O'
        >>> sanitize("C1=CC=CC=C1", operations=["aromatize"])
        'c1ccccc1'
    """
    if isinstance(operations, str):
        if operations not in _SANITIZE_FLAGS:
            raise ValueError(f"Unknown sanitization operation: {operations}")
        flags = _SANITIZE_FLAGS[operations]
    else:
        flags = 0
        for op in operations:
            if op not in _SANITIZE_FLAGS:
                raise ValueError(f"Unknown sanitization operation: {op}")
            flags |= _SANITIZE_FLAGS[op]

    error_buf = ffi.new("char[512]")
    result = lib.smiles_sanitize(_encode_smiles(smiles), flags, error_buf, 512)

    if result == ffi.NULL:
        msg = ffi.string(error_buf).decode("utf-8")
        raise ParseError(msg or f"Failed to sanitize: {smiles}")

    try:
        return ffi.string(result).decode("utf-8")
    finally:
        lib.free(result)


def validate(smiles: str) -> bool:
    """
    Validate SMILES syntax.

    Args:
        smiles: SMILES string to validate

    Returns:
        True if valid, False otherwise

    Example:
        >>> validate("CCO")
        True
        >>> validate("invalid")
        False
    """
    error_buf = ffi.new("char[512]")
    try:
        encoded = _encode_smiles(smiles)
    except ValueError:
        return False
    status = lib.smiles_validate(encoded, error_buf, 512)
    return status == lib.CCHEM_OK


def are_equivalent(smiles1: str, smiles2: str) -> bool:
    """
    Check if two SMILES strings represent the same molecule.

    Args:
        smiles1: First SMILES string
        smiles2: Second SMILES string

    Returns:
        True if equivalent, False otherwise

    Example:
        >>> are_equivalent("CCO", "OCC")
        True
        >>> are_equivalent("CCO", "CCC")
        False
    """
    return lib.smiles_are_equivalent(_encode_smiles(smiles1), _encode_smiles(smiles2))


def compute_descriptor(smiles: str, name: str) -> Union[int, float]:
    """
    Compute a single descriptor for a SMILES string.

    Args:
        smiles: SMILES string
        name: Descriptor name

    Returns:
        Descriptor value

    Example:
        >>> compute_descriptor("CCO", "MolecularWeight")
        46.069
    """
    mol = Molecule(smiles)
    return mol.descriptor(name)


def compute_descriptors(
    smiles: str,
    names: Optional[List[str]] = None,
) -> Dict[str, Union[int, float]]:
    """
    Compute descriptors for a SMILES string.

    Args:
        smiles: SMILES string
        names: List of descriptor names (None for all)

    Returns:
        Dictionary of descriptor values

    Example:
        >>> compute_descriptors("CCO", ["MolecularWeight", "CarbonCount"])
        {'MolecularWeight': 46.069, 'CarbonCount': 2}
    """
    mol = Molecule(smiles)
    return mol.descriptors(names)


def descriptor_categories() -> List[str]:
    """Return available descriptor category names."""
    cats = []
    for c in range(lib.DESC_CATEGORY_COUNT):
        name = lib.descriptor_category_name(c)
        if name != ffi.NULL:
            cats.append(ffi.string(name).decode("utf-8"))
    return cats


def list_descriptors(
    *,
    category: Optional[str] = None,
    search: Optional[str] = None,
) -> List[str]:
    """
    List all available descriptor names, optionally filtered by category or substring.

    Args:
        category: Optional category name (see descriptor_categories())
        search: Optional case-insensitive substring filter

    Returns:
        Sorted list of descriptor names
    """
    num_desc = lib.descriptor_count()
    descriptors = ffi.new("const descriptor_def_t*[]", num_desc)
    if category is not None:
        cat_idx = None
        for c in range(lib.DESC_CATEGORY_COUNT):
            cname = lib.descriptor_category_name(c)
            if cname != ffi.NULL and ffi.string(cname).decode("utf-8").lower() == category.lower():
                cat_idx = c
                break
        if cat_idx is None:
            raise ValueError(f"Unknown descriptor category: {category!r}")
        count = lib.descriptor_get_by_category(cat_idx, descriptors, num_desc)
    else:
        count = lib.descriptor_get_all(descriptors, num_desc)

    needle = search.lower() if search else None
    names = []
    for i in range(count):
        if descriptors[i] != ffi.NULL:
            name = ffi.string(descriptors[i].name).decode("utf-8")
            if needle is not None:
                desc = ffi.string(descriptors[i].description).decode("utf-8")
                if needle not in name.lower() and needle not in desc.lower():
                    continue
            names.append(name)

    return sorted(names)


def murcko_scaffold(smiles: str) -> str:
    """Extract Bemis-Murcko scaffold SMILES (empty string for acyclic molecules)."""
    buf = ffi.new("char[4096]")
    err = ffi.new("char[512]")
    status = lib.smiles_get_murcko_scaffold(_encode_smiles(smiles), buf, 4096, err, 512)
    _check_status(status, err)
    return ffi.string(buf).decode("utf-8")


def tautomers(
    smiles: str,
    *,
    max_tautomers: int = 100,
    with_scores: bool = False,
):
    """
    Enumerate tautomeric forms of a SMILES string.

    Args:
        smiles: Input SMILES string
        max_tautomers: Maximum number of tautomers (1..100)
        with_scores: If True, return list of (smiles, score, is_canonical) tuples

    Returns:
        List of tautomer SMILES strings (or tuples when with_scores=True)
    """
    if not 1 <= max_tautomers <= lib.MAX_TAUTOMERS:
        raise ValueError(f"max_tautomers must be between 1 and {lib.MAX_TAUTOMERS}")
    mol = Molecule(smiles)
    opts = ffi.new("tautomer_options_t*", lib.TAUTOMER_OPTIONS_DEFAULT)
    opts.max_tautomers = max_tautomers
    res = ffi.new("tautomer_result_t*")
    status = lib.tautomer_enumerate(mol._mol, opts, res)
    _check_status(status)
    try:
        if with_scores:
            return [
                (
                    ffi.string(res.smiles[i]).decode("utf-8"),
                    float(res.scores[i]) if res.scores != ffi.NULL else 0.0,
                    i == res.canonical_idx,
                )
                for i in range(res.num_tautomers)
            ]
        return [ffi.string(res.smiles[i]).decode("utf-8") for i in range(res.num_tautomers)]
    finally:
        lib.tautomer_result_free(res)


def canonical_tautomer(smiles: str, *, max_tautomers: int = 100) -> str:
    """Return the most stable (canonical) tautomeric form of a SMILES string."""
    if not 1 <= max_tautomers <= lib.MAX_TAUTOMERS:
        raise ValueError(f"max_tautomers must be between 1 and {lib.MAX_TAUTOMERS}")
    opts = ffi.new("tautomer_options_t*", lib.TAUTOMER_OPTIONS_DEFAULT)
    opts.max_tautomers = max_tautomers
    err = ffi.new("char[512]")
    result = lib.tautomer_canonical(_encode_smiles(smiles), opts, err, 512)
    if result == ffi.NULL:
        msg = ffi.string(err).decode("utf-8")
        raise ParseError(msg or f"Failed to compute canonical tautomer: {smiles}")
    try:
        return ffi.string(result).decode("utf-8")
    finally:
        lib.free(result)


def _build_split_options(
    num_splits: int,
    ratios: Optional[Union[str, List[float]]] = None,
    method: str = "random",
    stratified: bool = False,
    seed: int = 0,
    verbose: bool = False,
):
    if not 2 <= num_splits <= lib.SPLITTER_MAX_SPLITS:
        raise ValueError(f"num_splits must be between 2 and {lib.SPLITTER_MAX_SPLITS}")
    if method == "random":
        c_method = lib.SPLIT_METHOD_RANDOM
    elif method == "scaffold":
        c_method = lib.SPLIT_METHOD_SCAFFOLD
    else:
        raise ValueError(f"Unknown splitting method: {method!r}. Use 'random' or 'scaffold'.")
    if stratified and c_method != lib.SPLIT_METHOD_SCAFFOLD:
        raise ValueError("stratified=True requires method='scaffold'")
    if seed < 0:
        raise ValueError("seed must be non-negative")

    opts = ffi.new("split_options_t*")
    opts.method = c_method
    opts.num_splits = num_splits
    opts.seed = seed
    opts.num_threads = 1
    opts.verbose = verbose
    opts.stratified = stratified

    if ratios is None:
        if num_splits == 2:
            norm = [0.8, 0.2]
        elif num_splits == 3:
            norm = [0.8, 0.1, 0.1]
        else:
            norm = [1.0 / num_splits] * num_splits
    elif isinstance(ratios, str):
        c_ratios = ffi.new("double[10]")
        c_n = ffi.new("int*")
        status = lib.splitter_parse_ratios(_encode_smiles(ratios), c_ratios, c_n)
        if status != lib.CCHEM_OK:
            raise ValueError(f"Invalid split ratios: {ratios!r}")
        if c_n[0] != num_splits:
            raise ValueError(f"Number of ratios ({c_n[0]}) must match number of splits ({num_splits})")
        norm = [float(c_ratios[i]) for i in range(num_splits)]
    else:
        vals = [float(r) for r in ratios]
        if len(vals) != num_splits:
            raise ValueError(f"Number of ratios ({len(vals)}) must match number of splits ({num_splits})")
        if any(r <= 0 for r in vals):
            raise ValueError("All split ratios must be positive")
        total = sum(vals)
        norm = [r / total for r in vals]

    for i, r in enumerate(norm):
        opts.ratios[i] = r
    return opts


def split_dataset(
    smiles_list: List[str],
    *,
    ratios: Union[str, List[float]] = (0.8, 0.2),
    method: str = "random",
    stratified: bool = False,
    seed: int = 0,
) -> List[List[int]]:
    """
    Split a list of SMILES into train/val/test index partitions.

    Args:
        smiles_list: Sequence of SMILES strings
        ratios: Split ratios (e.g. (0.8, 0.2), (80, 10, 10), or "80,10,10")
        method: "random" or "scaffold" (Bemis-Murcko)
        stratified: For scaffold split, distribute each scaffold across all splits
        seed: Random seed (0 uses current time)

    Returns:
        List of index lists, one per split
    """
    smiles_seq = list(smiles_list)
    if not smiles_seq:
        raise ValueError("smiles_list must not be empty")
    if isinstance(ratios, str):
        num_splits = len(ratios.split(","))
    else:
        ratios = list(ratios)
        num_splits = len(ratios)

    opts = _build_split_options(num_splits, ratios, method=method, stratified=stratified, seed=seed)

    if method == "random":
        res = lib.splitter_random_split(len(smiles_seq), opts)
        if res == ffi.NULL:
            raise CChemError("Random split failed")
    else:
        encoded = [ffi.new("char[]", _encode_smiles(s)) for s in smiles_seq]
        arr = ffi.new("const char*[]", encoded)
        err = ffi.new("char[512]")
        res = lib.splitter_scaffold_split(arr, len(smiles_seq), opts, err, 512)
        if res == ffi.NULL:
            msg = ffi.string(err).decode("utf-8")
            raise CChemError(msg or "Scaffold split failed")

    try:
        buckets: List[List[int]] = [[] for _ in range(res.num_splits)]
        for i in range(res.num_assignments):
            a = res.assignments[i]
            buckets[a.split_idx].append(a.original_idx)
        return buckets
    finally:
        lib.split_result_free(res)


def split_csv(
    input_file: str,
    output_files: List[str],
    *,
    smiles_col: str = "smiles",
    ratios: Optional[Union[str, List[float]]] = None,
    method: str = "random",
    stratified: bool = False,
    seed: int = 0,
    verbose: bool = False,
) -> None:
    """
    Split a CSV or TSV file into multiple output files using the native C splitter.

    Args:
        input_file: Input CSV/TSV file path
        output_files: List of 2..10 output file paths
        smiles_col: SMILES column name (default: "smiles")
        ratios: Split ratios (string or sequence of numbers)
        method: "random" or "scaffold"
        stratified: Stratified scaffold split
        seed: Random seed
        verbose: Print verbose progress
    """
    outputs = list(output_files)
    opts = _build_split_options(
        len(outputs), ratios, method=method, stratified=stratified, seed=seed, verbose=verbose
    )
    c_outputs = [ffi.new("char[]", _encode_smiles(p)) for p in outputs]
    arr = ffi.new("const char*[]", c_outputs)
    err = ffi.new("char[512]")
    status = lib.splitter_split_csv(
        _encode_smiles(input_file),
        arr,
        len(outputs),
        _encode_smiles(smiles_col),
        opts,
        err,
        512,
    )
    _check_status(status, err)


def fingerprint_similarity(
    smiles1: str,
    smiles2: str,
    *,
    fp_type: str = "morgan",
    radius: Optional[int] = None,
    channels: int = 128,
    metric: Optional[str] = None,
    binary: bool = False,
) -> float:
    """Compute pairwise molecular similarity (or L2 distance for continuous fingerprints)."""
    import math

    m1 = Molecule(smiles1)
    m2 = Molecule(smiles2)
    ft = fp_type.lower()

    if ft in ("wave", "wavefp", "autocorr2d", "autocorr"):
        if ft in ("wave", "wavefp"):
            r = 3 if radius is None else radius
            v1 = m1.wave_fingerprint(radius=r, channels=channels)
            v2 = m2.wave_fingerprint(radius=r, channels=channels)
        else:
            v1 = m1.autocorr2d_fingerprint()
            v2 = m2.autocorr2d_fingerprint()
        n = len(v1)
        a = ffi.new("float[]", v1)
        b = ffi.new("float[]", v2)
        m = (metric or "cosine").lower()
        if m == "cosine":
            return float(lib.fingerprint_cosine_similarity(a, b, n))
        if m == "tanimoto":
            return float(lib.fingerprint_tanimoto_continuous(a, b, n))
        if m == "l2":
            return math.sqrt(float(lib.fingerprint_l2_distance_sq(a, b, n)))
        raise ValueError(f"Unsupported continuous metric: {metric!r}")

    r = 2 if radius is None else radius
    if ft in ("morgan", "ecfp"):
        f1, f2 = m1.morgan_fingerprint(r), m2.morgan_fingerprint(r)
    elif ft == "circular":
        f1, f2 = m1.circular_fingerprint(r), m2.circular_fingerprint(r)
    elif ft in ("pharmacophore", "pharm"):
        f1, f2 = m1.pharmacophore_fingerprint(r), m2.pharmacophore_fingerprint(r)
    else:
        raise ValueError(f"Unknown fingerprint type: {fp_type!r}")

    if binary:
        f1 = {k: 1 for k in f1}
        f2 = {k: 1 for k in f2}

    m = (metric or "tanimoto").lower()
    keys = set(f1) & set(f2)
    inter = sum(min(f1[k], f2[k]) for k in keys)
    sa = sum(f1.values())
    sb = sum(f2.values())
    if m == "tanimoto":
        denom = sa + sb - inter
        return float(inter / denom) if denom > 0 else 1.0
    if m == "dice":
        denom = sa + sb
        return float(2.0 * inter / denom) if denom > 0 else 1.0
    if m == "cosine":
        dot = sum(f1[k] * f2[k] for k in keys)
        na = math.sqrt(sum(v * v for v in f1.values()))
        nb = math.sqrt(sum(v * v for v in f2.values()))
        denom = na * nb
        return float(dot / denom) if denom > 0 else 1.0
    raise ValueError(f"Unsupported discrete metric: {metric!r}")

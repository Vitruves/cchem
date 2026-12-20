"""
cffi build script for pycchem bindings
"""

import os
import sys
from pathlib import Path
from cffi import FFI

# Find the cchem root directory (parent of pycchem)
_this_dir = Path(__file__).resolve().parent  # .../pycchem/src/pycchem
_pycchem_root = _this_dir.parent.parent  # .../pycchem/src/pycchem -> .../pycchem
_cchem_root = _pycchem_root / "native"  # bundled in source distributions
if not _cchem_root.is_dir():
    _cchem_root = _pycchem_root.parent

# Include and library directories
_include_dir = _cchem_root / "include"
_build_dir = _cchem_root / "build"

# Fallback to environment variables if set
if "CCHEM_INCLUDE_DIR" in os.environ:
    _include_dir = Path(os.environ["CCHEM_INCLUDE_DIR"])
if "CCHEM_LIBRARY_DIR" in os.environ:
    _build_dir = Path(os.environ["CCHEM_LIBRARY_DIR"])

ffi = FFI()

# C declarations - minimal interface for Python bindings
ffi.cdef("""
    /* Status codes */
    typedef enum {
        CCHEM_OK = 0,
        CCHEM_ERROR_INVALID_INPUT = -1,
        CCHEM_ERROR_MEMORY = -2,
        CCHEM_ERROR_PARSE = -3,
        CCHEM_ERROR_INVALID_SMILES = -4,
        CCHEM_ERROR_RING_CLOSURE = -5,
        CCHEM_ERROR_STEREO = -6,
        CCHEM_ERROR_FILE_IO = -7,
        CCHEM_ERROR_THREAD = -8,
        CCHEM_ERROR_NOT_IMPLEMENTED = -9
    } cchem_status_t;

    /* Opaque molecule handle */
    typedef struct molecule_t molecule_t;

    /* Descriptor value */
    typedef union {
        int64_t i;
        double d;
    } descriptor_value_t;

    typedef enum {
        DESC_VALUE_INT = 0,
        DESC_VALUE_DOUBLE = 1
    } descriptor_value_type_t;

    /* Descriptor definition (partial) */
    typedef struct {
        char name[64];
        char description[128];
        int category;
        descriptor_value_type_t value_type;
        ...;
    } descriptor_def_t;

    /* Sanitization flags */
    typedef enum {
        SANITIZE_NONE           = 0,
        SANITIZE_UNSALT         = 1,
        SANITIZE_AROMATIZE      = 2,
        SANITIZE_KEKULIZE       = 4,
        SANITIZE_NEUTRALIZE     = 8,
        SANITIZE_REMOVE_STEREO  = 16,
        SANITIZE_REMOVE_ISOTOPES = 32,
        SANITIZE_REMOVE_H       = 64,
        SANITIZE_NORMALIZE      = 128,
        SANITIZE_VALIDATE       = 256,
        SANITIZE_CLEANUP        = 512,
        SANITIZE_ALL            = 0xFFFF
    } sanitize_flags_t;

    /* Canonicalization options */
    typedef struct {
        bool preserve_stereo;
        bool kekulize;
        bool remove_explicit_h;
        bool remove_atom_maps;
        bool canonical_stereo;
        bool use_isomeric;
        bool use_isotopes;
        bool use_charges;
    } canon_options_t;

    extern const canon_options_t CANON_OPTIONS_DEFAULT;

    /* ========== Core Functions ========== */

    /* Library init/cleanup */
    const char* cchem_version(void);
    cchem_status_t cchem_init(void);
    void cchem_cleanup(void);

    /* Molecule parsing and freeing */
    molecule_t* smiles_to_molecule(const char* smiles, char* error_buf, size_t error_buf_size);
    void molecule_free(molecule_t* mol);

    /* SMILES validation */
    cchem_status_t smiles_validate(const char* smiles, char* error_buf, size_t error_buf_size);

    /* Canonicalization */
    char* smiles_canonicalize(const char* smiles, const canon_options_t* options,
                              char* error_buf, size_t error_buf_size);
    char* molecule_to_canonical_smiles(const molecule_t* mol, const canon_options_t* options);
    cchem_status_t molecule_canonicalize(molecule_t* mol, const canon_options_t* options);

    /* Equivalence check */
    bool smiles_are_equivalent(const char* smiles1, const char* smiles2);

    /* Sanitization */
    char* smiles_sanitize(const char* smiles, sanitize_flags_t flags,
                          char* error_buf, size_t error_buf_size);
    cchem_status_t sanitize_parse_flags(const char* str, sanitize_flags_t* flags);

    /* Tautomers */
    #define MAX_TAUTOMERS ...
    typedef struct {
        int max_tautomers;
        bool include_input;
        bool canonical_only;
        bool consider_rings;
        bool keto_enol;
        bool amide_imidic;
        bool lactam_lactim;
        bool nitroso_oxime;
        bool phosphate;
    } tautomer_options_t;

    extern const tautomer_options_t TAUTOMER_OPTIONS_DEFAULT;

    typedef struct {
        char** smiles;
        double* scores;
        int num_tautomers;
        int canonical_idx;
    } tautomer_result_t;

    cchem_status_t tautomer_enumerate(const molecule_t* mol,
                                      const tautomer_options_t* options,
                                      tautomer_result_t* result);
    char* tautomer_canonical(const char* smiles,
                             const tautomer_options_t* options,
                             char* error_buf, size_t error_buf_size);
    void tautomer_result_free(tautomer_result_t* result);

    /* Splitter & Murcko Scaffold */
    #define SPLITTER_MAX_SPLITS 10

    typedef enum {
        SPLIT_METHOD_RANDOM = 0,
        SPLIT_METHOD_SCAFFOLD = 1
    } split_method_t;

    typedef struct {
        split_method_t method;
        int num_splits;
        double ratios[10];
        unsigned int seed;
        int num_threads;
        bool verbose;
        bool stratified;
    } split_options_t;

    typedef struct {
        int split_idx;
        int original_idx;
    } split_assignment_t;

    typedef struct {
        split_assignment_t* assignments;
        int num_assignments;
        int* split_counts;
        int num_splits;
        int num_scaffolds;
    } split_result_t;

    cchem_status_t splitter_parse_ratios(const char* ratio_str, double* ratios, int* num_ratios);
    cchem_status_t molecule_get_murcko_scaffold(const molecule_t* mol,
                                                char* scaffold_buf,
                                                size_t scaffold_buf_size);
    cchem_status_t smiles_get_murcko_scaffold(const char* smiles,
                                              char* scaffold_buf,
                                              size_t scaffold_buf_size,
                                              char* error_buf,
                                              size_t error_buf_size);
    void split_result_free(split_result_t* result);
    split_result_t* splitter_random_split(int num_rows, const split_options_t* options);
    split_result_t* splitter_scaffold_split(const char** smiles,
                                            int num_molecules,
                                            const split_options_t* options,
                                            char* error_buf,
                                            size_t error_buf_size);
    cchem_status_t splitter_split_csv(const char* input_file,
                                      const char** output_files,
                                      int num_outputs,
                                      const char* smiles_col,
                                      const split_options_t* options,
                                      char* error_buf,
                                      size_t error_buf_size);

    /* ========== Descriptors ========== */

    typedef enum {
        DESC_CATEGORY_COUNTS = 0,
        DESC_CATEGORY_RATIOS,
        DESC_CATEGORY_PROPERTIES,
        DESC_CATEGORY_ELECTRONIC,
        DESC_CATEGORY_STERIC,
        DESC_CATEGORY_ENERGETIC,
        DESC_CATEGORY_BITSTRING,
        DESC_CATEGORY_FINGERPRINT,
        DESC_CATEGORY_CUSTOM,
        DESC_CATEGORY_CONSTITUTIONAL,
        DESC_CATEGORY_COUNT
    } descriptor_category_t;

    void descriptors_init(void);
    void descriptors_cleanup(void);
    int descriptor_count(void);
    const descriptor_def_t* descriptor_get(const char* name);
    const char* descriptor_category_name(descriptor_category_t category);
    int descriptor_get_by_category(descriptor_category_t category,
                                   const descriptor_def_t** out_descriptors,
                                   int max_descriptors);

    cchem_status_t descriptor_compute(const molecule_t* mol,
                                      const char* name,
                                      descriptor_value_t* value);

    #define CCHEM_MAX_FP_RADIUS ...
    #define CCHEM_WAVE_FP_DEFAULT_RADIUS ...
    #define CCHEM_WAVE_FP_DEFAULT_CHANNELS ...
    #define CCHEM_WAVE_FP_MAX_RADIUS ...
    #define CCHEM_WAVE_FP_MAX_CHANNELS ...
    #define CCHEM_AUTOCORR2D_FP_SIZE ...
    int molecule_circular_fingerprint(const molecule_t* mol, int radius,
                                      uint64_t* ids, size_t capacity);
    int molecule_morgan_fingerprint(const molecule_t* mol, int radius,
                                    uint64_t* ids, size_t capacity);
    int molecule_pharmacophore_fingerprint(const molecule_t* mol, int radius,
                                           uint64_t* ids, size_t capacity);
    int molecule_wave_fingerprint(const molecule_t* mol, int radius, int channels,
                                  float* out, size_t capacity);
    int molecule_autocorr2d_fingerprint(const molecule_t* mol, float* out, size_t capacity);
    double fingerprint_cosine_similarity(const float* a, const float* b, size_t len);
    double fingerprint_tanimoto_continuous(const float* a, const float* b, size_t len);
    double fingerprint_l2_distance_sq(const float* a, const float* b, size_t len);
    cchem_status_t descriptors_compute_resolved(const molecule_t* mol,
                                                const descriptor_def_t* const* defs,
                                                int count, descriptor_value_t* values);

    int descriptors_compute_all(const molecule_t* mol,
                                const char** out_names,
                                descriptor_value_t* out_values,
                                int max_descriptors);

    int descriptor_get_all(const descriptor_def_t** out_descriptors, int max_descriptors);

    /* ========== Memory ========== */
    void free(void* ptr);
""")

# Only the core, descriptor engine, and splitter are needed. Do not depend on
# Parquet, the CLI, or the optional graphics libraries for a Python wheel.
_src_dir = _cchem_root / "src"
_sources = [
    _src_dir / "cchem_api.c",
    _src_dir / "utils" / "memory.c",
    _src_dir / "utils" / "csv.c",
    _src_dir / "utils" / "output.c",
    _src_dir / "splitter" / "splitter.c",
]
for subdirectory in ("canonicalizer", "descriptors"):
    _sources.extend(sorted((_src_dir / subdirectory).glob("*.c")))
_sources = [Path(os.path.relpath(p, _pycchem_root)).as_posix() for p in _sources]
_libraries = [] if sys.platform == "win32" else ["m"]
_extra_compile_args = (
    ["/DCCHEM_BUILDING_EXTENSION", "/D_CRT_SECURE_NO_WARNINGS", "/D_CRT_NONSTDC_NO_DEPRECATE", "/std:c11"]
    if sys.platform == "win32"
    else ["-DCCHEM_BUILDING_EXTENSION", "-std=gnu11"]
)

ffi.set_source(
    "pycchem._cchem_ffi",
    """
    #include "cchem/cchem.h"
    #include <stdlib.h>
    """,
    sources=_sources,
    libraries=_libraries,
    include_dirs=[str(_include_dir)],
    library_dirs=[str(_build_dir)],
    extra_compile_args=_extra_compile_args,
)

if __name__ == "__main__":
    ffi.compile(verbose=True)

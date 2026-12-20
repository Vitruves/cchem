/**
 * @file cmd_fp.c
 * @brief Fingerprint and similarity commands (morgan, circular, pharmacophore, wave, autocorr2d)
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"
#include <math.h>
#include <limits.h>

typedef enum {
    FP_MORGAN = 0,
    FP_CIRCULAR,
    FP_PHARMACOPHORE,
    FP_WAVE,
    FP_AUTOCORR2D
} fp_type_t;

typedef enum {
    SIM_TANIMOTO = 0,
    SIM_DICE,
    SIM_COSINE,
    SIM_L2
} sim_metric_t;

static bool parse_fp_type(const char* s, fp_type_t* out) {
    if (!s) return false;
    if (strcasecmp(s, "morgan") == 0 || strcasecmp(s, "ecfp") == 0) { *out = FP_MORGAN; return true; }
    if (strcasecmp(s, "circular") == 0) { *out = FP_CIRCULAR; return true; }
    if (strcasecmp(s, "pharmacophore") == 0 || strcasecmp(s, "pharm") == 0) { *out = FP_PHARMACOPHORE; return true; }
    if (strcasecmp(s, "wave") == 0 || strcasecmp(s, "wavefp") == 0) { *out = FP_WAVE; return true; }
    if (strcasecmp(s, "autocorr2d") == 0 || strcasecmp(s, "autocorr") == 0) { *out = FP_AUTOCORR2D; return true; }
    return false;
}

static bool fp_is_continuous(fp_type_t t) {
    return t == FP_WAVE || t == FP_AUTOCORR2D;
}

typedef struct {
    uint64_t id;
    int count;
} fp_entry_t;

static int cmp_u64(const void* a, const void* b) {
    uint64_t x = *(const uint64_t*)a;
    uint64_t y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

/* Compute sorted unique (id, count) entries for a discrete fingerprint */
static int compute_discrete_fp(const molecule_t* mol, fp_type_t type, int radius,
                               fp_entry_t** out_entries) {
    *out_entries = NULL;
    int (*fn)(const molecule_t*, int, uint64_t*, size_t) = molecule_morgan_fingerprint;
    if (type == FP_CIRCULAR) fn = molecule_circular_fingerprint;
    else if (type == FP_PHARMACOPHORE) fn = molecule_pharmacophore_fingerprint;

    int n = fn(mol, radius, NULL, 0);
    if (n < 0) return -1;
    if (n == 0) return 0;

    uint64_t* ids = (uint64_t*)malloc((size_t)n * sizeof(uint64_t));
    if (!ids) return -1;
    int got = fn(mol, radius, ids, (size_t)n);
    if (got < 0) { free(ids); return -1; }

    qsort(ids, (size_t)got, sizeof(uint64_t), cmp_u64);
    fp_entry_t* entries = (fp_entry_t*)malloc((size_t)got * sizeof(fp_entry_t));
    if (!entries) { free(ids); return -1; }

    int uniq = 0;
    for (int i = 0; i < got; i++) {
        if (uniq > 0 && entries[uniq - 1].id == ids[i]) {
            entries[uniq - 1].count++;
        } else {
            entries[uniq].id = ids[i];
            entries[uniq].count = 1;
            uniq++;
        }
    }
    free(ids);
    *out_entries = entries;
    return uniq;
}

static int compute_continuous_fp(const molecule_t* mol, fp_type_t type, int radius, int channels,
                                 float** out_vec) {
    *out_vec = NULL;
    int n = (type == FP_WAVE)
        ? molecule_wave_fingerprint(mol, radius, channels, NULL, 0)
        : CCHEM_AUTOCORR2D_FP_SIZE;
    if (n <= 0) return -1;
    float* vec = (float*)malloc((size_t)n * sizeof(float));
    if (!vec) return -1;
    int rc = (type == FP_WAVE)
        ? molecule_wave_fingerprint(mol, radius, channels, vec, (size_t)n)
        : molecule_autocorr2d_fingerprint(mol, vec, (size_t)n);
    if (rc < 0) { free(vec); return -1; }
    *out_vec = vec;
    return n;
}

/* Discrete similarity between two sorted fp_entry_t arrays */
static double discrete_similarity(const fp_entry_t* a, int na,
                                  const fp_entry_t* b, int nb,
                                  sim_metric_t metric, bool binary) {
    double inter = 0.0, sum_a = 0.0, sum_b = 0.0;
    double dot = 0.0, norm_a = 0.0, norm_b = 0.0;
    for (int i = 0; i < na; i++) {
        double ca = binary ? 1.0 : (double)a[i].count;
        sum_a += ca;
        norm_a += ca * ca;
    }
    for (int j = 0; j < nb; j++) {
        double cb = binary ? 1.0 : (double)b[j].count;
        sum_b += cb;
        norm_b += cb * cb;
    }
    int i = 0, j = 0;
    while (i < na && j < nb) {
        if (a[i].id == b[j].id) {
            double ca = binary ? 1.0 : (double)a[i].count;
            double cb = binary ? 1.0 : (double)b[j].count;
            inter += (ca < cb) ? ca : cb;
            dot += ca * cb;
            i++; j++;
        } else if (a[i].id < b[j].id) {
            i++;
        } else {
            j++;
        }
    }

    if (metric == SIM_DICE) {
        double denom = sum_a + sum_b;
        return denom > 0.0 ? (2.0 * inter / denom) : 1.0;
    }
    if (metric == SIM_COSINE) {
        double denom = sqrt(norm_a * norm_b);
        return denom > 0.0 ? (dot / denom) : 1.0;
    }
    /* Tanimoto / Ruzicka */
    double denom = sum_a + sum_b - inter;
    return denom > 0.0 ? (inter / denom) : 1.0;
}

/* ============================================================================
 * FINGERPRINT COMMAND
 * ============================================================================ */

void print_fingerprint_usage(const char* prog_name) {
    cli_print_usage(prog_name, "fingerprint", "[OPTIONS]");
    cli_print_description("Compute molecular fingerprints (Morgan, circular, pharmacophore, WaveFP, Autocorr2D).");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV)");
    cli_print_option("-o, --output", "FILE", "Output file");

    cli_print_section("Fingerprint Options");
    cli_print_option("-t, --type", "TYPE", "morgan (default), circular, pharmacophore, wave, autocorr2d");
    cli_print_option("-r, --radius", "N", "Radius (default: 2 discrete, 3 wave)");
    cli_print_option("--channels", "N", "Channels for wave fingerprint: 64, 128, 192, 256 (default: 128)");
    cli_print_option("--nbits", "N", "Fold discrete fingerprint into N-bit vector (e.g. 2048)");
    cli_print_option("--format", "FMT", "Output format: text (default), json, csv, bitstring");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "fingerprint -S \"c1ccccc1\" -t morgan -r 2", "Sparse Morgan counts");
    cli_print_example(prog_name, "fingerprint -S \"CCO\" -t morgan --nbits 128 --format bitstring", NULL);
    cli_print_example(prog_name, "fingerprint -S \"CCO\" -t wave --format json", "WaveFP vector");
    cli_print_example(prog_name, "fingerprint -f mols.csv -s smiles -t autocorr2d --format csv -o fp.csv", NULL);
}

static int emit_fp_for_mol(const char* smiles, const molecule_t* mol,
                           fp_type_t type, int radius, int channels,
                           int nbits, const char* fmt, bool* wrote_header, FILE* out_fp) {
    if (fp_is_continuous(type)) {
        float* vec = NULL;
        int n = compute_continuous_fp(mol, type, radius, channels, &vec);
        if (n < 0) return 1;

        if (strcasecmp(fmt, "json") == 0) {
            fprintf(out_fp, "{\"smiles\": \"%s\", \"values\": [", smiles);
            for (int i = 0; i < n; i++) {
                fprintf(out_fp, "%s%.6g", i ? ", " : "", (double)vec[i]);
            }
            fprintf(out_fp, "]}\n");
        } else if (strcasecmp(fmt, "csv") == 0) {
            if (!*wrote_header) {
                fprintf(out_fp, "smiles");
                for (int i = 0; i < n; i++) fprintf(out_fp, ",fp_%d", i);
                fputc('\n', out_fp);
                *wrote_header = true;
            }
            fprintf(out_fp, "\"%s\"", smiles);
            for (int i = 0; i < n; i++) fprintf(out_fp, ",%.6g", (double)vec[i]);
            fputc('\n', out_fp);
        } else {
            for (int i = 0; i < n; i++) {
                fprintf(out_fp, "%s%.6g", i ? " " : "", (double)vec[i]);
            }
            fputc('\n', out_fp);
        }
        free(vec);
        return 0;
    }

    fp_entry_t* entries = NULL;
    int uniq = compute_discrete_fp(mol, type, radius, &entries);
    if (uniq < 0) return 1;

    if (nbits > 0) {
        int* bits = (int*)calloc((size_t)nbits, sizeof(int));
        if (!bits) { free(entries); return 1; }
        for (int i = 0; i < uniq; i++) {
            bits[entries[i].id % (uint64_t)nbits] += entries[i].count;
        }
        if (strcasecmp(fmt, "bitstring") == 0) {
            for (int i = 0; i < nbits; i++) fputc(bits[i] ? '1' : '0', out_fp);
            fputc('\n', out_fp);
        } else if (strcasecmp(fmt, "json") == 0) {
            fprintf(out_fp, "{\"smiles\": \"%s\", \"nbits\": %d, \"on_bits\": {", smiles, nbits);
            bool first = true;
            for (int i = 0; i < nbits; i++) {
                if (bits[i]) {
                    fprintf(out_fp, "%s\"%d\": %d", first ? "" : ", ", i, bits[i]);
                    first = false;
                }
            }
            fprintf(out_fp, "}}\n");
        } else if (strcasecmp(fmt, "csv") == 0) {
            if (!*wrote_header) {
                fprintf(out_fp, "smiles");
                for (int i = 0; i < nbits; i++) fprintf(out_fp, ",bit_%d", i);
                fputc('\n', out_fp);
                *wrote_header = true;
            }
            fprintf(out_fp, "\"%s\"", smiles);
            for (int i = 0; i < nbits; i++) fprintf(out_fp, ",%d", bits[i] ? 1 : 0);
            fputc('\n', out_fp);
        } else {
            bool first = true;
            for (int i = 0; i < nbits; i++) {
                if (bits[i]) {
                    fprintf(out_fp, "%s%d:%d", first ? "" : " ", i, bits[i]);
                    first = false;
                }
            }
            fputc('\n', out_fp);
        }
        free(bits);
    } else {
        if (strcasecmp(fmt, "json") == 0) {
            fprintf(out_fp, "{\"smiles\": \"%s\", \"features\": {", smiles);
            for (int i = 0; i < uniq; i++) {
                fprintf(out_fp, "%s\"%llu\": %d", i ? ", " : "",
                        (unsigned long long)entries[i].id, entries[i].count);
            }
            fprintf(out_fp, "}}\n");
        } else if (strcasecmp(fmt, "csv") == 0) {
            if (!*wrote_header) {
                fprintf(out_fp, "smiles,features\n");
                *wrote_header = true;
            }
            fprintf(out_fp, "\"%s\",\"", smiles);
            for (int i = 0; i < uniq; i++) {
                fprintf(out_fp, "%s%llu:%d", i ? " " : "",
                        (unsigned long long)entries[i].id, entries[i].count);
            }
            fprintf(out_fp, "\"\n");
        } else {
            for (int i = 0; i < uniq; i++) {
                fprintf(out_fp, "%s%llu:%d", i ? " " : "",
                        (unsigned long long)entries[i].id, entries[i].count);
            }
            fputc('\n', out_fp);
        }
    }

    free(entries);
    return 0;
}

int cmd_fingerprint(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",     required_argument, 0, 'S'},
        {"file",       required_argument, 0, 'f'},
        {"smiles-col", required_argument, 0, 's'},
        {"col",        required_argument, 0, 's'},
        {"output",     required_argument, 0, 'o'},
        {"type",       required_argument, 0, 't'},
        {"radius",     required_argument, 0, 'r'},
        {"channels",   required_argument, 0, 1000},
        {"nbits",      required_argument, 0, 1001},
        {"format",     required_argument, 0, 1002},
        {"verbose",    no_argument,       0, 'v'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* smiles_col = NULL;
    const char* output_file = NULL;
    fp_type_t fp_type = FP_MORGAN;
    int radius = -1;
    int channels = CCHEM_WAVE_FP_DEFAULT_CHANNELS;
    int nbits = 0;
    const char* fmt = "text";
    bool verbose = false;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:f:s:o:t:r:vh", long_options, NULL)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'o': output_file = optarg; break;
            case 't':
                if (!parse_fp_type(optarg, &fp_type)) {
                    cli_print_error("Unknown fingerprint type '%s'. Use morgan, circular, pharmacophore, wave, or autocorr2d.", optarg);
                    return 1;
                }
                break;
            case 'r': radius = atoi(optarg); break;
            case 1000: channels = atoi(optarg); break;
            case 1001: nbits = atoi(optarg); break;
            case 1002: fmt = optarg; break;
            case 'v': verbose = true; break;
            case 'h': print_fingerprint_usage(argv[0]); return 0;
            default: print_fingerprint_usage(argv[0]); return 1;
        }
    }

    if (radius < 0) {
        radius = (fp_type == FP_WAVE) ? CCHEM_WAVE_FP_DEFAULT_RADIUS : 2;
    }
    if (fp_type == FP_WAVE) {
        if (radius < 0 || radius > CCHEM_WAVE_FP_MAX_RADIUS) {
            cli_print_error("WaveFP radius must be between 0 and %d", CCHEM_WAVE_FP_MAX_RADIUS);
            return 1;
        }
        if (channels < 64 || channels > CCHEM_WAVE_FP_MAX_CHANNELS || (channels % 64) != 0) {
            cli_print_error("WaveFP channels must be a multiple of 64 between 64 and %d", CCHEM_WAVE_FP_MAX_CHANNELS);
            return 1;
        }
    } else if (!fp_is_continuous(fp_type)) {
        if (radius < 0 || radius > CCHEM_MAX_FP_RADIUS) {
            cli_print_error("Radius must be between 0 and %d", CCHEM_MAX_FP_RADIUS);
            return 1;
        }
        if (nbits < 0 || nbits > 65536) {
            cli_print_error("--nbits must be between 0 and 65536");
            return 1;
        }
        if (strcasecmp(fmt, "bitstring") == 0 && nbits == 0) {
            nbits = 2048;
        }
    }

    FILE* out_fp = stdout;
    if (output_file) {
        out_fp = fopen(output_file, "w");
        if (!out_fp) {
            cli_print_error("Failed to open output file: %s", output_file);
            return 1;
        }
    }

    bool wrote_header = false;
    int status = 0;

    if (smiles) {
        char err[256];
        molecule_t* mol = smiles_to_molecule(smiles, err, sizeof(err));
        if (!mol) {
            cli_print_error("%s", err);
            if (output_file) fclose(out_fp);
            return 1;
        }
        status = emit_fp_for_mol(smiles, mol, fp_type, radius, channels, nbits, fmt, &wrote_header, out_fp);
        molecule_free(mol);
    } else if (input_file) {
        char err[256];
        smiles_reader_t* reader = smiles_reader_open(input_file, smiles_col, NULL, 0, err, sizeof(err));
        if (!reader) {
            cli_print_error("%s", err);
            if (output_file) fclose(out_fp);
            return 1;
        }
        const char* smi = NULL;
        const char* name = NULL;
        size_t total = 0, errors = 0;
        int rc;
        while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
            total++;
            molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
            if (!mol) {
                errors++;
                if (verbose) fprintf(stderr, "Row %zu error (%s): %s\n", total, smi, err);
                continue;
            }
            if (emit_fp_for_mol(smi, mol, fp_type, radius, channels, nbits, fmt, &wrote_header, out_fp) != 0) {
                errors++;
            }
            molecule_free(mol);
        }
        smiles_reader_close(reader);
        status = (rc < 0 || (total > 0 && errors == total)) ? 1 : 0;
    } else {
        cli_print_error("No input specified. Use -S/--smiles or -f/--file.");
        print_fingerprint_usage(argv[0]);
        status = 1;
    }

    if (output_file) fclose(out_fp);
    return status;
}

/* ============================================================================
 * SIMILARITY COMMAND
 * ============================================================================ */

void print_similarity_usage(const char* prog_name) {
    cli_print_usage(prog_name, "similarity", "[OPTIONS] [SMILES1 SMILES2]");
    cli_print_description("Compute pairwise molecular similarity or screen a library against a query.");

    cli_print_section("Input / Output");
    cli_print_option("SMILES1 SMILES2", NULL, "Two SMILES strings for pairwise similarity");
    cli_print_option("-S, --smiles", "SMILES", "Query SMILES string (for library screening with -f)");
    cli_print_option("-f, --file", "FILE", "Library file (.smi, .csv, .tsv) to screen");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV)");
    cli_print_option("--name-col", "NAME", "Optional name/ID column (CSV/TSV)");
    cli_print_option("-o, --output", "FILE", "Output file (CSV/TSV)");

    cli_print_section("Similarity Options");
    cli_print_option("-t, --type", "TYPE", "morgan (default), circular, pharmacophore, wave, autocorr2d");
    cli_print_option("-r, --radius", "N", "Fingerprint radius (default: 2 discrete, 3 wave)");
    cli_print_option("--channels", "N", "Channels for wave fingerprint (default: 128)");
    cli_print_option("--metric", "METRIC", "tanimoto (default discrete), dice, cosine (default continuous), l2");
    cli_print_option("--binary", NULL, "Use binary presence/absence for discrete fingerprints");
    cli_print_option("--top", "K", "Show only top K most similar hits (screening mode)");
    cli_print_option("--threshold", "T", "Minimum similarity threshold (screening mode)");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "similarity \"CCO\" \"CCCO\"", "Pairwise Morgan Tanimoto");
    cli_print_example(prog_name, "similarity \"c1ccccc1\" \"Cc1ccccc1\" -t wave --metric cosine", NULL);
    cli_print_example(prog_name, "similarity -S \"c1ccccc1\" -f library.smi --top 10", "Top-10 similarity search");
}

typedef struct {
    char* smiles;
    char* name;
    double score;
    size_t row;
} sim_hit_t;

static bool g_sort_asc = false;

static int cmp_hits(const void* a, const void* b) {
    const sim_hit_t* x = (const sim_hit_t*)a;
    const sim_hit_t* y = (const sim_hit_t*)b;
    if (x->score != y->score) {
        if (g_sort_asc) return (x->score > y->score) ? 1 : -1;
        return (x->score < y->score) ? 1 : -1;
    }
    return (x->row > y->row) - (x->row < y->row);
}

int cmd_similarity(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",     required_argument, 0, 'S'},
        {"file",       required_argument, 0, 'f'},
        {"smiles-col", required_argument, 0, 's'},
        {"col",        required_argument, 0, 's'},
        {"name-col",   required_argument, 0, 1005},
        {"output",     required_argument, 0, 'o'},
        {"type",       required_argument, 0, 't'},
        {"radius",     required_argument, 0, 'r'},
        {"channels",   required_argument, 0, 1000},
        {"metric",     required_argument, 0, 1001},
        {"binary",     no_argument,       0, 1002},
        {"top",        required_argument, 0, 1003},
        {"threshold",  required_argument, 0, 1004},
        {"verbose",    no_argument,       0, 'v'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* query = NULL;
    const char* lib_file = NULL;
    const char* smiles_col = NULL;
    const char* name_col = NULL;
    const char* output_file = NULL;
    fp_type_t fp_type = FP_MORGAN;
    int radius = -1;
    int channels = CCHEM_WAVE_FP_DEFAULT_CHANNELS;
    const char* metric_str = NULL;
    bool binary = false;
    int top_k = 0;
    double threshold = -1e30;
    bool has_threshold = false;
    bool verbose = false;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:f:s:o:t:r:vh", long_options, NULL)) != -1) {
        switch (opt) {
            case 'S': query = optarg; break;
            case 'f': lib_file = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'o': output_file = optarg; break;
            case 't':
                if (!parse_fp_type(optarg, &fp_type)) {
                    cli_print_error("Unknown fingerprint type '%s'", optarg);
                    return 1;
                }
                break;
            case 'r': radius = atoi(optarg); break;
            case 1000: channels = atoi(optarg); break;
            case 1001: metric_str = optarg; break;
            case 1002: binary = true; break;
            case 1003: top_k = atoi(optarg); break;
            case 1004: threshold = atof(optarg); has_threshold = true; break;
            case 1005: name_col = optarg; break;
            case 'v': verbose = true; break;
            case 'h': print_similarity_usage(argv[0]); return 0;
            default: print_similarity_usage(argv[0]); return 1;
        }
    }

    if (radius < 0) radius = (fp_type == FP_WAVE) ? CCHEM_WAVE_FP_DEFAULT_RADIUS : 2;

    sim_metric_t metric = fp_is_continuous(fp_type) ? SIM_COSINE : SIM_TANIMOTO;
    if (metric_str) {
        if (strcasecmp(metric_str, "tanimoto") == 0) metric = SIM_TANIMOTO;
        else if (strcasecmp(metric_str, "dice") == 0) metric = SIM_DICE;
        else if (strcasecmp(metric_str, "cosine") == 0) metric = SIM_COSINE;
        else if (strcasecmp(metric_str, "l2") == 0) metric = SIM_L2;
        else {
            cli_print_error("Unknown metric '%s'. Use tanimoto, dice, cosine, or l2.", metric_str);
            return 1;
        }
    }

    if (fp_is_continuous(fp_type) && metric == SIM_DICE) {
        cli_print_error("Metric 'dice' is only supported for discrete fingerprints");
        return 1;
    }
    if (!fp_is_continuous(fp_type) && metric == SIM_L2) {
        cli_print_error("Metric 'l2' is only supported for continuous fingerprints (wave, autocorr2d)");
        return 1;
    }

    /* Pairwise mode */
    if (!lib_file) {
        const char* s1 = query;
        const char* s2 = NULL;
        if (!s1 && optind < argc) s1 = argv[optind++];
        if (optind < argc) s2 = argv[optind++];
        if (!s1 || !s2) {
            cli_print_error("Provide two SMILES strings or use -S <query> -f <library>");
            print_similarity_usage(argv[0]);
            return 1;
        }

        char err[256];
        molecule_t* m1 = smiles_to_molecule(s1, err, sizeof(err));
        if (!m1) { cli_print_error("Invalid first SMILES: %s", err); return 1; }
        molecule_t* m2 = smiles_to_molecule(s2, err, sizeof(err));
        if (!m2) { cli_print_error("Invalid second SMILES: %s", err); molecule_free(m1); return 1; }

        double score = 0.0;
        if (fp_is_continuous(fp_type)) {
            float *v1 = NULL, *v2 = NULL;
            int n1 = compute_continuous_fp(m1, fp_type, radius, channels, &v1);
            int n2 = compute_continuous_fp(m2, fp_type, radius, channels, &v2);
            if (n1 <= 0 || n1 != n2) {
                free(v1); free(v2); molecule_free(m1); molecule_free(m2);
                cli_print_error("Fingerprint computation failed");
                return 1;
            }
            if (metric == SIM_COSINE) score = fingerprint_cosine_similarity(v1, v2, (size_t)n1);
            else if (metric == SIM_TANIMOTO) score = fingerprint_tanimoto_continuous(v1, v2, (size_t)n1);
            else score = sqrt(fingerprint_l2_distance_sq(v1, v2, (size_t)n1));
            free(v1); free(v2);
        } else {
            fp_entry_t *e1 = NULL, *e2 = NULL;
            int n1 = compute_discrete_fp(m1, fp_type, radius, &e1);
            int n2 = compute_discrete_fp(m2, fp_type, radius, &e2);
            if (n1 < 0 || n2 < 0) {
                free(e1); free(e2); molecule_free(m1); molecule_free(m2);
                cli_print_error("Fingerprint computation failed");
                return 1;
            }
            score = discrete_similarity(e1, n1, e2, n2, metric, binary);
            free(e1); free(e2);
        }

        printf("%.6f\n", score);
        molecule_free(m1);
        molecule_free(m2);
        return 0;
    }

    /* Screening mode: -S query -f library */
    if (!query && optind < argc) query = argv[optind];
    if (!query) {
        cli_print_error("Query SMILES required (-S/--smiles)");
        return 1;
    }

    char err[256];
    molecule_t* qmol = smiles_to_molecule(query, err, sizeof(err));
    if (!qmol) { cli_print_error("Invalid query SMILES: %s", err); return 1; }

    fp_entry_t* q_entries = NULL;
    int q_n = 0;
    float* q_vec = NULL;
    int q_len = 0;
    if (fp_is_continuous(fp_type)) {
        q_len = compute_continuous_fp(qmol, fp_type, radius, channels, &q_vec);
        if (q_len <= 0) { molecule_free(qmol); cli_print_error("Query fingerprint failed"); return 1; }
    } else {
        q_n = compute_discrete_fp(qmol, fp_type, radius, &q_entries);
        if (q_n < 0) { molecule_free(qmol); cli_print_error("Query fingerprint failed"); return 1; }
    }
    molecule_free(qmol);

    smiles_reader_t* reader = smiles_reader_open(lib_file, smiles_col, name_col, 0, err, sizeof(err));
    if (!reader) {
        cli_print_error("%s", err);
        free(q_entries); free(q_vec);
        return 1;
    }

    size_t cap = 256, count = 0;
    sim_hit_t* hits = (sim_hit_t*)malloc(cap * sizeof(sim_hit_t));
    if (!hits) {
        smiles_reader_close(reader); free(q_entries); free(q_vec);
        return 1;
    }

    const char* smi = NULL;
    const char* name = NULL;
    size_t row = 0;
    int rc;
    while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
        row++;
        molecule_t* m = smiles_to_molecule(smi, err, sizeof(err));
        if (!m) {
            if (verbose) fprintf(stderr, "Row %zu invalid SMILES: %s\n", row, smi);
            continue;
        }
        double score = 0.0;
        bool ok = true;
        if (fp_is_continuous(fp_type)) {
            float* v = NULL;
            int n = compute_continuous_fp(m, fp_type, radius, channels, &v);
            if (n != q_len) ok = false;
            else if (metric == SIM_COSINE) score = fingerprint_cosine_similarity(q_vec, v, (size_t)n);
            else if (metric == SIM_TANIMOTO) score = fingerprint_tanimoto_continuous(q_vec, v, (size_t)n);
            else score = sqrt(fingerprint_l2_distance_sq(q_vec, v, (size_t)n));
            free(v);
        } else {
            fp_entry_t* e = NULL;
            int n = compute_discrete_fp(m, fp_type, radius, &e);
            if (n < 0) ok = false;
            else score = discrete_similarity(q_entries, q_n, e, n, metric, binary);
            free(e);
        }
        molecule_free(m);
        if (!ok) continue;

        if (has_threshold) {
            if (metric == SIM_L2 ? (score > threshold) : (score < threshold)) continue;
        }

        if (count == cap) {
            cap *= 2;
            sim_hit_t* next = (sim_hit_t*)realloc(hits, cap * sizeof(sim_hit_t));
            if (!next) { rc = -1; break; }
            hits = next;
        }
        hits[count].smiles = strdup(smi);
        hits[count].name = name ? strdup(name) : NULL;
        hits[count].score = score;
        hits[count].row = row;
        count++;
    }

    smiles_reader_close(reader);
    free(q_entries);
    free(q_vec);

    if (rc < 0) {
        for (size_t i = 0; i < count; i++) { free(hits[i].smiles); free(hits[i].name); }
        free(hits);
        return 1;
    }

    g_sort_asc = (metric == SIM_L2);
    qsort(hits, count, sizeof(sim_hit_t), cmp_hits);

    size_t limit = (top_k > 0 && (size_t)top_k < count) ? (size_t)top_k : count;

    if (output_file) {
        csv_writer_t* w = csv_writer_create_with_delimiter(output_file, csv_detect_delimiter(output_file));
        if (!w) {
            cli_print_error("Failed to create output file: %s", output_file);
            for (size_t i = 0; i < count; i++) { free(hits[i].smiles); free(hits[i].name); }
            free(hits);
            return 1;
        }
        const char* hdr[] = {"rank", "name", "smiles", "similarity"};
        csv_writer_write_fields(w, hdr, 4);
        for (size_t i = 0; i < limit; i++) {
            char rank_buf[32], score_buf[32];
            snprintf(rank_buf, sizeof(rank_buf), "%zu", i + 1);
            snprintf(score_buf, sizeof(score_buf), "%.6f", hits[i].score);
            const char* fields[] = {rank_buf, hits[i].name ? hits[i].name : "", hits[i].smiles, score_buf};
            csv_writer_write_fields(w, fields, 4);
        }
        csv_writer_finish(w);
    } else {
        for (size_t i = 0; i < limit; i++) {
            if (hits[i].name && *hits[i].name) {
                printf("%.6f\t%s\t%s\n", hits[i].score, hits[i].name, hits[i].smiles);
            } else {
                printf("%.6f\t%s\n", hits[i].score, hits[i].smiles);
            }
        }
    }

    for (size_t i = 0; i < count; i++) {
        free(hits[i].smiles);
        free(hits[i].name);
    }
    free(hits);
    return 0;
}

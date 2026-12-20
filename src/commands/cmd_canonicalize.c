/**
 * @file cmd_canonicalize.c
 * @brief Canonicalize command implementation
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"
#include "table.h"
#include <limits.h>

static bool is_parquet_path(const char* path) {
    if (!path) return false;
    const char* ext = strrchr(path, '.');
    return ext && (strcasecmp(ext, ".parquet") == 0 || strcasecmp(ext, ".pq") == 0);
}

void print_canonicalize_usage(const char* prog_name) {
    cli_print_usage(prog_name, "canonicalize", "[OPTIONS]");
    cli_print_description("Canonicalize SMILES strings (aromatized by default). Supports single SMILES and CSV/TSV/SMI/Parquet files.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string to canonicalize");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv, .parquet)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "Input SMILES column name (CSV/TSV/Parquet)");
    cli_print_option("-c, --outcol", "NAME", "Output column name (default: canonical_smiles)");
    cli_print_option("-o, --output", "FILE", "Output file (.smi, .csv, .tsv, .parquet)");
    cli_print_option("-n, --ncpu, --threads", "N", "Number of CPU cores for parallel processing (default: auto)");

    cli_print_section("Canonicalization & Sanitization");
    cli_print_option("--no-stereo", NULL, "Ignore stereochemistry");
    cli_print_option("-k, --kekulize", NULL, "Output Kekule form instead of aromatic SMILES");
    cli_print_option("--sanitize", "OPTS",
        "Apply sanitization before canonicalization ('complete' or comma-separated:\n"
        "unsalt, aromatize, kekulize, neutralize, normalize, remove-stereo,\n"
        "remove-isotopes, remove-h, validate)");
    cli_print_option("--list-tautomers", NULL, "List all tautomeric forms instead of canonicalizing");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "canonicalize -S \"c1ccccc1\"", NULL);
    cli_print_example(prog_name, "canonicalize -S \"[Na+].CC(=O)[O-]\" --sanitize unsalt", NULL);
    cli_print_example(prog_name, "canonicalize -f input.csv -s smiles -c canonical -o output.csv -n 4", NULL);
    cli_print_example(prog_name, "canonicalize -f input.smi --no-stereo", NULL);
}

int cmd_canonicalize(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",         required_argument, 0, 'S'},
        {"file",           required_argument, 0, 'f'},
        {"smiles-col",     required_argument, 0, 's'},
        {"col",            required_argument, 0, 's'},
        {"outcol",         required_argument, 0, 'c'},
        {"output",         required_argument, 0, 'o'},
        {"ncpu",           required_argument, 0, 'n'},
        {"threads",        required_argument, 0, 'n'},
        {"no-stereo",      no_argument,       0, 1002},
        {"kekulize",       no_argument,       0, 'k'},
        {"sanitize",       required_argument, 0, 1000},
        {"list-tautomers", no_argument,       0, 1001},
        {"verbose",        no_argument,       0, 'v'},
        {"help",           no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    char* smiles = NULL;
    char* input_file = NULL;
    char* input_col = NULL;
    char* output_col = "canonical_smiles";
    char* output_file = NULL;
    int ncpu = 0;  /* 0 = auto */
    bool verbose = false;
    bool no_stereo = false;
    bool kekulize = false;
    char* sanitize_str = NULL;
    bool list_tautomers = false;

    optind = 1;
    int opt;
    int option_index = 0;

    while ((opt = getopt_long(argc, argv, "S:f:s:c:o:n:kvh", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': input_col = optarg; break;
            case 'c': output_col = optarg; break;
            case 'o': output_file = optarg; break;
            case 'n': {
                char* end;
                long cores = strtol(optarg, &end, 10);
                if (!*optarg || *end || cores < 0 || cores > INT_MAX) {
                    cli_print_error("invalid worker count: %s", optarg);
                    return 1;
                }
                ncpu = (int)cores;
                break;
            }
            case 'k': kekulize = true; break;
            case 1000: sanitize_str = optarg; break;
            case 1001: list_tautomers = true; break;
            case 1002: no_stereo = true; break;
            case 'v': verbose = true; break;
            case 'h':
                print_canonicalize_usage(argv[0]);
                return 0;
            default:
                print_canonicalize_usage(argv[0]);
                return 1;
        }
    }

    sanitize_flags_t sanitize_flags = SANITIZE_NONE;
    if (sanitize_str && sanitize_parse_flags(sanitize_str, &sanitize_flags) != CCHEM_OK) {
        cli_print_error("Invalid sanitize option: %s", sanitize_str);
        return 1;
    }
    if (kekulize) sanitize_flags |= SANITIZE_KEKULIZE;
    if (no_stereo && sanitize_flags != SANITIZE_NONE) sanitize_flags |= SANITIZE_REMOVE_STEREO;

    canon_options_t canon_opts = CANON_OPTIONS_DEFAULT;
    if (no_stereo) {
        canon_opts.preserve_stereo = false;
        canon_opts.use_isomeric = false;
    }
    if (kekulize) {
        canon_opts.kekulize = true;
    }

    if (smiles) {
        char error_buf[256];
        /* Handle list-tautomers mode */
        if (list_tautomers) {
            molecule_t* mol = smiles_to_molecule(smiles, error_buf, sizeof(error_buf));
            if (!mol) {
                cli_print_error("%s", error_buf);
                return 1;
            }

            if (sanitize_flags != SANITIZE_NONE) {
                sanitize_options_t san_opts = SANITIZE_OPTIONS_DEFAULT;
                san_opts.flags = sanitize_flags;
                if (molecule_sanitize(mol, &san_opts, error_buf, sizeof(error_buf)) != CCHEM_OK) {
                    cli_print_error("%s", error_buf);
                    molecule_free(mol);
                    return 1;
                }
            }

            tautomer_result_t result;
            tautomer_options_t taut_opts = TAUTOMER_OPTIONS_DEFAULT;

            if (tautomer_enumerate(mol, &taut_opts, &result) != CCHEM_OK) {
                cli_print_error("Tautomer enumeration failed");
                molecule_free(mol);
                return 1;
            }

            if (verbose) {
                printf("Found %d tautomer(s):\n", result.num_tautomers);
            }

            for (int i = 0; i < result.num_tautomers; i++) {
                if (verbose) {
                    printf("%d. %s%s\n", i + 1, result.smiles[i],
                           i == result.canonical_idx ? " (canonical)" : "");
                } else {
                    printf("%s\n", result.smiles[i]);
                }
            }

            tautomer_result_free(&result);
            molecule_free(mol);
            return 0;
        }

        char* canonical = (sanitize_flags != SANITIZE_NONE) ?
            smiles_sanitize(smiles, sanitize_flags, error_buf, sizeof(error_buf)) :
            smiles_canonicalize(smiles, &canon_opts, error_buf, sizeof(error_buf));

        if (canonical) {
            printf("%s\n", canonical);
            free(canonical);
            return 0;
        } else {
            cli_print_error("%s", error_buf);
            return 1;
        }
    }

    /* Batch mode */
    if (input_file) {
        if (list_tautomers) {
            cli_print_error("--list-tautomers requires a single SMILES (-S)");
            return 1;
        }

        smiles_file_format_t fmt = smiles_detect_format(input_file);
        bool is_table_input = (fmt == SMILES_FILE_CSV || fmt == SMILES_FILE_TSV || is_parquet_path(input_file));

        if (is_table_input && output_file) {
            if (!input_col) {
                cli_print_error("Input column name required (-s/--smiles-col)");
                return 1;
            }

            if (verbose) {
                printf("Processing: %s\n", input_file);
                printf("Input column: %s\n", input_col);
                printf("Output column: %s\n", output_col);
                printf("Output file: %s\n", output_file);
                printf("CPU cores: %s\n", ncpu > 0 ? "specified" : "auto");
                printf("\n");
            }

            sanitize_flags_t eff_san = sanitize_flags;
            if (no_stereo && eff_san == SANITIZE_NONE) {
                eff_san = SANITIZE_REMOVE_STEREO | SANITIZE_AROMATIZE;
            }
            table_options_t options = {
                .input_file = input_file, .output_file = output_file, .input_col = input_col,
                .canonical_col = output_col, .sanitize = eff_san,
                .workers = ncpu, .verbose = verbose
            };
            return process_molecule_table(&options);
        }

        /* Streaming mode for .smi or stdout output */
        char err[256];
        smiles_reader_t* reader = smiles_reader_open(input_file, input_col, NULL, 0, err, sizeof(err));
        if (!reader) {
            cli_print_error("%s", err);
            return 1;
        }

        FILE* out_fp = stdout;
        if (output_file) {
            out_fp = fopen(output_file, "w");
            if (!out_fp) {
                cli_print_error("Failed to open output file: %s", output_file);
                smiles_reader_close(reader);
                return 1;
            }
        }

        const char* smi = NULL;
        const char* name = NULL;
        size_t total = 0, errors = 0;
        int rc;
        while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
            total++;
            char error_buf[256];
            char* canonical = (sanitize_flags != SANITIZE_NONE) ?
                smiles_sanitize(smi, sanitize_flags, error_buf, sizeof(error_buf)) :
                smiles_canonicalize(smi, &canon_opts, error_buf, sizeof(error_buf));
            if (canonical) {
                if (name && *name) fprintf(out_fp, "%s\t%s\n", canonical, name);
                else fprintf(out_fp, "%s\n", canonical);
                free(canonical);
            } else {
                errors++;
                if (verbose) fprintf(stderr, "Error: %s -> %s\n", smi, error_buf);
            }
        }

        if (output_file) fclose(out_fp);
        smiles_reader_close(reader);
        if (rc < 0) return 1;
        return (total > 0 && errors == total) ? 1 : 0;
    }

    cli_print_error("No input specified. Use -S for single SMILES or -f for a file.");
    print_canonicalize_usage(argv[0]);
    return 1;
}

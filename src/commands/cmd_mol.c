/**
 * @file cmd_mol.c
 * @brief Molecular utility commands: sanitize, tautomers, compare, scaffold, info
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"
#include "table.h"
#include <limits.h>
#include <math.h>

static bool is_parquet_file(const char* path) {
    if (!path) return false;
    const char* ext = strrchr(path, '.');
    return ext && (strcasecmp(ext, ".parquet") == 0 || strcasecmp(ext, ".pq") == 0);
}

/* ============================================================================
 * SANITIZE COMMAND
 * ============================================================================ */

void print_sanitize_usage(const char* prog_name) {
    cli_print_usage(prog_name, "sanitize", "[OPTIONS]");
    cli_print_description("Sanitize and normalize SMILES strings (unsalt, neutralize, aromatize, etc.).");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string to sanitize");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv, .parquet)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV/Parquet)");
    cli_print_option("-c, --outcol", "NAME", "Output column name (default: sanitized_smiles)");
    cli_print_option("-o, --output", "FILE", "Output file (.smi, .csv, .tsv, .parquet)");
    cli_print_option("-n, --ncpu, --threads", "N", "Worker threads for batch tables (default: auto)");

    cli_print_section("Operations (default: complete)");
    cli_print_option("--ops, --operations", "LIST", "Comma-separated operations or 'complete'");
    cli_print_option("--unsalt", NULL, "Remove salts, keep largest organic fragment");
    cli_print_option("--neutralize", NULL, "Neutralize formal charges");
    cli_print_option("--aromatize", NULL, "Perceive and apply aromaticity");
    cli_print_option("--kekulize", NULL, "Convert aromatic bonds to Kekule form");
    cli_print_option("--normalize", NULL, "Normalize functional groups (nitro, etc.)");
    cli_print_option("--remove-stereo", NULL, "Remove stereochemistry");
    cli_print_option("--remove-isotopes", NULL, "Remove isotope labels");
    cli_print_option("--remove-h", NULL, "Remove explicit hydrogens");
    cli_print_option("--validate", NULL, "Validate structure");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "sanitize -S \"[Na+].CC(=O)[O-]\"", "Complete sanitization");
    cli_print_example(prog_name, "sanitize -S \"[Na+].CC(=O)[O-]\" --unsalt --neutralize", NULL);
    cli_print_example(prog_name, "sanitize -f mols.csv -s smiles -o clean.csv --unsalt", NULL);
}

int cmd_sanitize(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",          required_argument, 0, 'S'},
        {"file",            required_argument, 0, 'f'},
        {"smiles-col",      required_argument, 0, 's'},
        {"col",             required_argument, 0, 's'},
        {"outcol",          required_argument, 0, 'c'},
        {"output",          required_argument, 0, 'o'},
        {"ncpu",            required_argument, 0, 'n'},
        {"threads",         required_argument, 0, 'n'},
        {"ops",             required_argument, 0, 1000},
        {"operations",      required_argument, 0, 1000},
        {"unsalt",          no_argument,       0, 1001},
        {"neutralize",      no_argument,       0, 1002},
        {"aromatize",       no_argument,       0, 1003},
        {"kekulize",        no_argument,       0, 1004},
        {"normalize",       no_argument,       0, 1005},
        {"remove-stereo",   no_argument,       0, 1006},
        {"remove-isotopes", no_argument,       0, 1007},
        {"remove-h",        no_argument,       0, 1008},
        {"validate",        no_argument,       0, 1009},
        {"verbose",         no_argument,       0, 'v'},
        {"help",            no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* input_col = NULL;
    const char* output_col = "sanitized_smiles";
    const char* output_file = NULL;
    const char* ops_str = NULL;
    int ncpu = 0;
    bool verbose = false;
    sanitize_flags_t flags = SANITIZE_NONE;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:f:s:c:o:n:vh", long_options, NULL)) != -1) {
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
            case 1000: ops_str = optarg; break;
            case 1001: flags |= SANITIZE_UNSALT; break;
            case 1002: flags |= SANITIZE_NEUTRALIZE; break;
            case 1003: flags |= SANITIZE_AROMATIZE; break;
            case 1004: flags |= SANITIZE_KEKULIZE; break;
            case 1005: flags |= SANITIZE_NORMALIZE; break;
            case 1006: flags |= SANITIZE_REMOVE_STEREO; break;
            case 1007: flags |= SANITIZE_REMOVE_ISOTOPES; break;
            case 1008: flags |= SANITIZE_REMOVE_H; break;
            case 1009: flags |= SANITIZE_VALIDATE; break;
            case 'v': verbose = true; break;
            case 'h': print_sanitize_usage(argv[0]); return 0;
            default: print_sanitize_usage(argv[0]); return 1;
        }
    }

    if (ops_str) {
        sanitize_flags_t parsed = SANITIZE_NONE;
        if (sanitize_parse_flags(ops_str, &parsed) != CCHEM_OK) {
            cli_print_error("Invalid sanitize option: %s", ops_str);
            return 1;
        }
        flags |= parsed;
    }
    if (flags == SANITIZE_NONE) {
        flags = SANITIZE_COMPLETE;
    }

    if (smiles) {
        char error_buf[256];
        char* out = smiles_sanitize(smiles, flags, error_buf, sizeof(error_buf));
        if (!out) {
            cli_print_error("%s", error_buf);
            return 1;
        }
        printf("%s\n", out);
        free(out);
        return 0;
    }

    if (input_file) {
        smiles_file_format_t fmt = smiles_detect_format(input_file);
        if ((fmt == SMILES_FILE_CSV || fmt == SMILES_FILE_TSV || is_parquet_file(input_file)) && output_file) {
            const char* col = input_col ? input_col : "smiles";
            table_options_t options = {
                .input_file = input_file,
                .output_file = output_file,
                .input_col = col,
                .canonical_col = output_col,
                .sanitize = flags,
                .workers = ncpu,
                .verbose = verbose
            };
            return process_molecule_table(&options);
        }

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
            char* sanitized = smiles_sanitize(smi, flags, error_buf, sizeof(error_buf));
            if (sanitized) {
                if (name && *name) fprintf(out_fp, "%s\t%s\n", sanitized, name);
                else fprintf(out_fp, "%s\n", sanitized);
                free(sanitized);
            } else {
                errors++;
                if (verbose) {
                    fprintf(stderr, "Row %zu error (%s): %s\n", total, smi, error_buf);
                }
            }
        }

        if (output_file) fclose(out_fp);
        smiles_reader_close(reader);
        if (rc < 0) return 1;
        return (total > 0 && errors == total) ? 1 : 0;
    }

    cli_print_error("No input specified. Use -S/--smiles or -f/--file.");
    print_sanitize_usage(argv[0]);
    return 1;
}

/* ============================================================================
 * TAUTOMERS COMMAND
 * ============================================================================ */

void print_tautomers_usage(const char* prog_name) {
    cli_print_usage(prog_name, "tautomers", "[OPTIONS]");
    cli_print_description("Enumerate tautomeric forms or compute the canonical tautomer.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV)");
    cli_print_option("-o, --output", "FILE", "Output file");

    cli_print_section("Options");
    cli_print_option("--canonical", NULL, "Output only the canonical (most stable) tautomer");
    cli_print_option("--max", "N", "Maximum number of tautomers per molecule (default: 100)");
    cli_print_option("-v, --verbose", NULL, "Show stability scores and canonical marker");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "tautomers -S \"CC(=O)NC\"", "Enumerate all tautomers");
    cli_print_example(prog_name, "tautomers -S \"CC(=O)NC\" --canonical", "Canonical tautomer only");
    cli_print_example(prog_name, "tautomers -f mols.smi --canonical", NULL);
}

static int run_tautomers_one(const char* smiles, const tautomer_options_t* opts,
                             bool canonical_only, bool verbose, FILE* out_fp) {
    char error_buf[256];
    if (canonical_only) {
        char* canon = tautomer_canonical(smiles, opts, error_buf, sizeof(error_buf));
        if (!canon) {
            cli_print_error("%s", error_buf);
            return 1;
        }
        fprintf(out_fp, "%s\n", canon);
        free(canon);
        return 0;
    }

    molecule_t* mol = smiles_to_molecule(smiles, error_buf, sizeof(error_buf));
    if (!mol) {
        cli_print_error("%s", error_buf);
        return 1;
    }

    tautomer_result_t res;
    if (tautomer_enumerate(mol, opts, &res) != CCHEM_OK) {
        cli_print_error("Tautomer enumeration failed for: %s", smiles);
        molecule_free(mol);
        return 1;
    }

    if (verbose) {
        fprintf(out_fp, "Found %d tautomer(s) for %s:\n", res.num_tautomers, smiles);
    }
    for (int i = 0; i < res.num_tautomers; i++) {
        if (verbose) {
            fprintf(out_fp, "  %2d. %-40s score=%.2f%s\n",
                    i + 1, res.smiles[i],
                    res.scores ? res.scores[i] : 0.0,
                    i == res.canonical_idx ? " (canonical)" : "");
        } else {
            fprintf(out_fp, "%s\n", res.smiles[i]);
        }
    }

    tautomer_result_free(&res);
    molecule_free(mol);
    return 0;
}

int cmd_tautomers(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",     required_argument, 0, 'S'},
        {"file",       required_argument, 0, 'f'},
        {"smiles-col", required_argument, 0, 's'},
        {"col",        required_argument, 0, 's'},
        {"output",     required_argument, 0, 'o'},
        {"canonical",  no_argument,       0, 1000},
        {"max",        required_argument, 0, 1001},
        {"verbose",    no_argument,       0, 'v'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* smiles_col = NULL;
    const char* output_file = NULL;
    bool canonical_only = false;
    bool verbose = false;
    tautomer_options_t taut_opts = TAUTOMER_OPTIONS_DEFAULT;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:f:s:o:vh", long_options, NULL)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'o': output_file = optarg; break;
            case 1000: canonical_only = true; break;
            case 1001: {
                int m = atoi(optarg);
                if (m < 1 || m > MAX_TAUTOMERS) {
                    cli_print_error("--max must be between 1 and %d", MAX_TAUTOMERS);
                    return 1;
                }
                taut_opts.max_tautomers = m;
                break;
            }
            case 'v': verbose = true; break;
            case 'h': print_tautomers_usage(argv[0]); return 0;
            default: print_tautomers_usage(argv[0]); return 1;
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

    int status = 0;
    if (smiles) {
        status = run_tautomers_one(smiles, &taut_opts, canonical_only, verbose, out_fp);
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
            if (run_tautomers_one(smi, &taut_opts, canonical_only, verbose, out_fp) != 0) {
                errors++;
            }
        }
        smiles_reader_close(reader);
        status = (rc < 0 || (total > 0 && errors == total)) ? 1 : 0;
    } else {
        cli_print_error("No input specified. Use -S/--smiles or -f/--file.");
        print_tautomers_usage(argv[0]);
        status = 1;
    }

    if (output_file) fclose(out_fp);
    return status;
}

/* ============================================================================
 * COMPARE COMMAND
 * ============================================================================ */

void print_compare_usage(const char* prog_name) {
    cli_print_usage(prog_name, "compare", "[OPTIONS] SMILES1 SMILES2");
    cli_print_description("Check whether two SMILES strings represent the same molecule.");

    cli_print_section("Arguments");
    cli_print_option("SMILES1", NULL, "First SMILES string");
    cli_print_option("SMILES2", NULL, "Second SMILES string");

    cli_print_section("Options");
    cli_print_option("--no-stereo", NULL, "Ignore stereochemistry when comparing");
    cli_print_option("-v, --verbose", NULL, "Print canonical SMILES of both molecules");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "compare \"CCO\" \"OCC\"", "Returns exit code 0 (equivalent)");
    cli_print_example(prog_name, "compare \"c1ccccc1\" \"C1=CC=CC=C1\" -v", NULL);
}

int cmd_compare(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"no-stereo", no_argument, 0, 1000},
        {"verbose",   no_argument, 0, 'v'},
        {"help",      no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    bool no_stereo = false;
    bool verbose = false;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "vh", long_options, NULL)) != -1) {
        switch (opt) {
            case 1000: no_stereo = true; break;
            case 'v': verbose = true; break;
            case 'h': print_compare_usage(argv[0]); return 0;
            default: print_compare_usage(argv[0]); return 1;
        }
    }

    if (optind + 2 > argc) {
        cli_print_error("Two SMILES strings required: %s compare <SMILES1> <SMILES2>",
                        cli_basename(argv[0]));
        return 1;
    }

    const char* s1 = argv[optind];
    const char* s2 = argv[optind + 1];
    char err[256];

    canon_options_t opts = CANON_OPTIONS_DEFAULT;
    if (no_stereo) {
        opts.preserve_stereo = false;
        opts.use_isomeric = false;
    }

    char* c1 = smiles_canonicalize(s1, &opts, err, sizeof(err));
    if (!c1) {
        cli_print_error("Invalid first SMILES: %s", err);
        return 1;
    }
    char* c2 = smiles_canonicalize(s2, &opts, err, sizeof(err));
    if (!c2) {
        cli_print_error("Invalid second SMILES: %s", err);
        free(c1);
        return 1;
    }

    bool eq = (strcmp(c1, c2) == 0);
    if (verbose) {
        cli_print_kv("SMILES 1 canonical:", c1);
        cli_print_kv("SMILES 2 canonical:", c2);
        cli_print_kv("Result:", eq ? "equivalent" : "different");
    } else {
        printf("%s\n", eq ? "equivalent" : "different");
    }

    free(c1);
    free(c2);
    return eq ? 0 : 1;
}

/* ============================================================================
 * SCAFFOLD COMMAND
 * ============================================================================ */

void print_scaffold_usage(const char* prog_name) {
    cli_print_usage(prog_name, "scaffold", "[OPTIONS]");
    cli_print_description("Extract Bemis-Murcko scaffolds from SMILES strings or tabular files.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV; auto-detected if omitted)");
    cli_print_option("-c, --outcol", "NAME", "Output column name for CSV/TSV (default: scaffold)");
    cli_print_option("-o, --output", "FILE", "Output file (.smi, .csv, .tsv)");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "scaffold -S \"CC(=O)Oc1ccccc1C(=O)O\"", "Aspirin -> c1ccccc1");
    cli_print_example(prog_name, "scaffold -f compounds.csv --smiles-col smiles -o scaffolds.csv", NULL);
}

int cmd_scaffold(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",     required_argument, 0, 'S'},
        {"file",       required_argument, 0, 'f'},
        {"smiles-col", required_argument, 0, 's'},
        {"col",        required_argument, 0, 's'},
        {"outcol",     required_argument, 0, 'c'},
        {"output",     required_argument, 0, 'o'},
        {"verbose",    no_argument,       0, 'v'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* smiles_col = NULL;
    const char* outcol = "scaffold";
    const char* output_file = NULL;
    bool verbose = false;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:f:s:c:o:vh", long_options, NULL)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'c': outcol = optarg; break;
            case 'o': output_file = optarg; break;
            case 'v': verbose = true; break;
            case 'h': print_scaffold_usage(argv[0]); return 0;
            default: print_scaffold_usage(argv[0]); return 1;
        }
    }

    if (smiles) {
        char buf[4096];
        char err[256];
        if (smiles_get_murcko_scaffold(smiles, buf, sizeof(buf), err, sizeof(err)) != CCHEM_OK) {
            cli_print_error("%s", err);
            return 1;
        }
        printf("%s\n", buf);
        return 0;
    }

    if (input_file) {
        char err[256];
        smiles_reader_t* reader = smiles_reader_open(input_file, smiles_col, NULL, 0, err, sizeof(err));
        if (!reader) {
            cli_print_error("%s", err);
            return 1;
        }

        /* If input is CSV/TSV and output is CSV/TSV, preserve all input columns + append outcol */
        bool tabular_out = output_file && reader->has_header &&
                           (smiles_detect_format(output_file) == SMILES_FILE_CSV ||
                            smiles_detect_format(output_file) == SMILES_FILE_TSV);

        csv_writer_t* writer = NULL;
        FILE* out_fp = stdout;
        if (tabular_out) {
            writer = csv_writer_create_with_delimiter(output_file, csv_detect_delimiter(output_file));
            if (!writer) {
                cli_print_error("Failed to create output file: %s", output_file);
                smiles_reader_close(reader);
                return 1;
            }
            int n = reader->header->num_fields;
            const char** hdr = (const char**)malloc((size_t)(n + 1) * sizeof(char*));
            if (!hdr) {
                csv_writer_free(writer);
                smiles_reader_close(reader);
                return 1;
            }
            for (int i = 0; i < n; i++) hdr[i] = reader->header->fields[i];
            hdr[n] = outcol;
            csv_writer_write_fields(writer, hdr, n + 1);
            free(hdr);
        } else if (output_file) {
            out_fp = fopen(output_file, "w");
            if (!out_fp) {
                cli_print_error("Failed to open output file: %s", output_file);
                smiles_reader_close(reader);
                return 1;
            }
        }

        const char* smi = NULL;
        const char* name = NULL;
        size_t total = 0, ok_count = 0;
        int rc;
        while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
            total++;
            char buf[4096];
            char serr[256];
            bool ok = (smi && *smi &&
                       smiles_get_murcko_scaffold(smi, buf, sizeof(buf), serr, sizeof(serr)) == CCHEM_OK);
            if (ok) ok_count++;
            else {
                buf[0] = '\0';
                if (verbose) fprintf(stderr, "Row %zu error (%s): %s\n", total, smi ? smi : "", serr);
            }

            if (tabular_out) {
                int n = reader->header->num_fields;
                const char** fields = (const char**)malloc((size_t)(n + 1) * sizeof(char*));
                if (!fields) { rc = -1; break; }
                for (int i = 0; i < n; i++) {
                    fields[i] = (i < reader->row->num_fields) ? reader->row->fields[i] : "";
                }
                fields[n] = buf;
                csv_writer_write_fields(writer, fields, n + 1);
                free(fields);
            } else {
                if (name && *name) fprintf(out_fp, "%s\t%s\n", buf, name);
                else fprintf(out_fp, "%s\n", buf);
            }
        }

        if (writer) csv_writer_finish(writer);
        else if (output_file) fclose(out_fp);
        smiles_reader_close(reader);

        if (verbose && total > 0) {
            fprintf(stderr, "Extracted scaffolds: %zu/%zu\n", ok_count, total);
        }
        return rc < 0 ? 1 : 0;
    }

    cli_print_error("No input specified. Use -S/--smiles or -f/--file.");
    print_scaffold_usage(argv[0]);
    return 1;
}

/* ============================================================================
 * INFO COMMAND
 * ============================================================================ */

void print_info_usage(const char* prog_name) {
    cli_print_usage(prog_name, "info", "[OPTIONS] [SMILES]");
    cli_print_description("Display a rich physicochemical and structural summary of a molecule.");

    cli_print_section("Input");
    cli_print_option("-S, --smiles", "SMILES", "SMILES string to inspect (or positional argument)");

    cli_print_section("Options");
    cli_print_option("--json", NULL, "Output machine-readable JSON");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "info -S \"CC(=O)Oc1ccccc1C(=O)O\"", "Inspect aspirin");
    cli_print_example(prog_name, "info \"c1ccccc1\" --json", "JSON output");
}

static void json_print_escaped(const char* s) {
    putchar('"');
    for (; s && *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        putchar(*s);
    }
    putchar('"');
}

int cmd_info(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles", required_argument, 0, 'S'},
        {"json",   no_argument,       0, 1000},
        {"help",   no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    bool as_json = false;

    optind = 1;
    int opt;
    while ((opt = getopt_long(argc, argv, "S:h", long_options, NULL)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 1000: as_json = true; break;
            case 'h': print_info_usage(argv[0]); return 0;
            default: print_info_usage(argv[0]); return 1;
        }
    }

    if (!smiles && optind < argc) {
        smiles = argv[optind];
    }
    if (!smiles) {
        cli_print_error("SMILES string required (-S/--smiles or positional argument)");
        return 1;
    }

    descriptors_init();

    char err[256];
    char* canon = smiles_canonicalize(smiles, NULL, err, sizeof(err));
    if (!canon) {
        cli_print_error("%s", err);
        return 1;
    }

    molecule_t* mol = smiles_to_molecule(canon, err, sizeof(err));
    if (!mol) {
        cli_print_error("%s", err);
        free(canon);
        return 1;
    }

    char scaffold[4096] = {0};
    molecule_get_murcko_scaffold(mol, scaffold, sizeof(scaffold));

    static const char* metric_names[] = {
        "MolecularWeight", "ExactMass", "HeavyAtomCount", "HydrogenCount",
        "TotalBondCount", "RingCount", "AromaticRingCount",
        "HBondDonorCount", "HBondAcceptorCount", "RotatableBondCount",
        "TPSA", "WCLogP", "FractionCSP3", "QED", "NetCharge"
    };
    const int n_metrics = (int)(sizeof(metric_names) / sizeof(metric_names[0]));
    const descriptor_def_t* defs[16];
    descriptor_value_t vals[16];
    int resolved = 0;
    for (int i = 0; i < n_metrics; i++) {
        defs[i] = descriptor_get(metric_names[i]);
        if (defs[i]) resolved++;
    }

    /* Compute available descriptors */
    for (int i = 0; i < n_metrics; i++) {
        if (defs[i]) {
            descriptor_compute(mol, metric_names[i], &vals[i]);
        } else {
            vals[i].d = 0.0;
        }
    }

    if (as_json) {
        printf("{\n");
        printf("  \"input_smiles\": "); json_print_escaped(smiles); printf(",\n");
        printf("  \"canonical_smiles\": "); json_print_escaped(canon); printf(",\n");
        printf("  \"murcko_scaffold\": "); json_print_escaped(scaffold);
        for (int i = 0; i < n_metrics; i++) {
            if (!defs[i]) continue;
            char buf[32];
            descriptor_format_value(defs[i], &vals[i], buf, sizeof(buf));
            printf(",\n  \"%s\": %s", defs[i]->name, buf);
        }
        printf("\n}\n");
    } else {
        printf("%sMolecule Summary%s\n", cli_c_group(stdout), cli_c_reset(stdout));
        cli_print_kv("Input SMILES:", smiles);
        cli_print_kv("Canonical SMILES:", canon);
        cli_print_kv("Murcko Scaffold:", scaffold[0] ? scaffold : "(acyclic)");
        for (int i = 0; i < n_metrics; i++) {
            if (!defs[i]) continue;
            char buf[32];
            descriptor_format_value(defs[i], &vals[i], buf, sizeof(buf));
            char label[80];
            snprintf(label, sizeof(label), "%s:", defs[i]->name);
            cli_print_kv(label, buf);
        }
    }

    (void)resolved;
    molecule_free(mol);
    free(canon);
    return 0;
}

/**
 * @file cmd_compute.c
 * @brief Compute command implementation with pipeline streaming
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"
#include <ctype.h>
#include <limits.h>
#include "table.h"

static bool str_contains_ci(const char* haystack, const char* needle) {
    if (!needle || !*needle) return true;
    if (!haystack) return false;
    size_t nlen = strlen(needle);
    for (const char* p = haystack; *p; p++) {
        size_t i = 0;
        while (i < nlen && p[i] &&
               tolower((unsigned char)p[i]) == tolower((unsigned char)needle[i])) {
            i++;
        }
        if (i == nlen) return true;
    }
    return false;
}

static bool parse_category(const char* name, descriptor_category_t* out) {
    if (!name) return false;
    for (int c = 0; c < DESC_CATEGORY_COUNT; c++) {
        const char* cname = descriptor_category_name((descriptor_category_t)c);
        if (cname && strcasecmp(cname, name) == 0) {
            *out = (descriptor_category_t)c;
            return true;
        }
    }
    return false;
}

void print_compute_usage(const char* prog_name) {
    cli_print_usage(prog_name, "compute", "[OPTIONS]");
    cli_print_description("Compute 3,800+ molecular descriptors from SMILES strings or tabular datasets.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string");
    cli_print_option("-f, --file", "FILE", "Input file (.csv, .tsv, .parquet, .pq)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "Input SMILES column name (required with -f)");
    cli_print_option("-o, --output", "FILE", "Output file (.csv, .tsv, .parquet, .pq)");
    cli_print_option("-n, --ncpu, --threads", "N", "Number of CPU cores (default: auto)");

    cli_print_section("Descriptor Selection");
    cli_print_option("-d, --descriptors", "LIST", "Comma-separated descriptor names or 'all' (default: all)");
    cli_print_option("-a, --all", NULL, "Compute all available descriptors");
    cli_print_option("--category", "CAT", "Select or filter descriptors by category (counts, ratios, properties, electronic, steric, energetic, bitstring, fingerprint, custom, constitutional)");
    cli_print_option("-l, --list", NULL, "List available descriptor names");
    cli_print_option("--search", "PATTERN", "Filter --list output by case-insensitive substring");
    cli_print_option("--no-canonicalization", NULL, "Skip canonicalization, parse input SMILES directly (faster)");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "compute -S \"CCO\" -d MolecularWeight,TPSA,WCLogP", NULL);
    cli_print_example(prog_name, "compute -S \"c1ccccc1\" --all", NULL);
    cli_print_example(prog_name, "compute -f input.csv -s smiles -d CarbonCount,RingCount -o output.csv", NULL);
    cli_print_example(prog_name, "compute -f input.parquet -s smiles -d all -o output.parquet", NULL);
    cli_print_example(prog_name, "compute --list --search LogP", "Find LogP descriptors");
}

int cmd_compute(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",              required_argument, 0, 'S'},
        {"file",                required_argument, 0, 'f'},
        {"smiles-col",          required_argument, 0, 's'},
        {"col",                 required_argument, 0, 's'},
        {"descriptors",         required_argument, 0, 'd'},
        {"descriptor",          required_argument, 0, 'd'},
        {"all",                 no_argument,       0, 'a'},
        {"output",              required_argument, 0, 'o'},
        {"ncpu",                required_argument, 0, 'n'},
        {"threads",             required_argument, 0, 'n'},
        {"no-canonicalization", no_argument,       0, 1000},
        {"category",            required_argument, 0, 1001},
        {"search",              required_argument, 0, 1002},
        {"list",                no_argument,       0, 'l'},
        {"verbose",             no_argument,       0, 'v'},
        {"help",                no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    char* smiles = NULL;
    char* input_file = NULL;
    char* input_col = NULL;
    char* desc_list = "all";
    char* output_file = NULL;
    const char* category_str = NULL;
    const char* search_str = NULL;
    int ncpu = 0;  /* 0 = auto */
    bool list_descriptors = false;
    bool verbose = false;
    bool skip_canonicalization = false;

    optind = 1;
    int opt;
    int option_index = 0;

    /* Initialize descriptor registry */
    descriptors_init();

    while ((opt = getopt_long(argc, argv, "S:f:s:d:ao:n:lvh", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': input_col = optarg; break;
            case 'd': desc_list = optarg; break;
            case 'a': desc_list = "all"; break;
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
            case 1000: skip_canonicalization = true; break;
            case 1001: category_str = optarg; break;
            case 1002: search_str = optarg; break;
            case 'l': list_descriptors = true; break;
            case 'v': verbose = true; break;
            case 'h':
                print_compute_usage(argv[0]);
                return 0;
            default:
                print_compute_usage(argv[0]);
                return 1;
        }
    }

    descriptor_category_t filter_cat = DESC_CATEGORY_COUNT;
    if (category_str && !parse_category(category_str, &filter_cat)) {
        cli_print_error("Unknown category '%s'", category_str);
        return 1;
    }

    /* List descriptors mode */
    if (list_descriptors) {
        if (!category_str && !search_str) {
            descriptor_list_all();
            return 0;
        }
        const descriptor_def_t* all_defs[MAX_DESCRIPTORS];
        int total = (filter_cat != DESC_CATEGORY_COUNT)
            ? descriptor_get_by_category(filter_cat, all_defs, MAX_DESCRIPTORS)
            : descriptor_get_all(all_defs, MAX_DESCRIPTORS);
        int shown = 0;
        for (int i = 0; i < total; i++) {
            if (!all_defs[i]) continue;
            if (search_str && !str_contains_ci(all_defs[i]->name, search_str) &&
                !str_contains_ci(all_defs[i]->description, search_str)) {
                continue;
            }
            if (verbose) {
                printf("%-36s [%s] %s\n", all_defs[i]->name,
                       descriptor_category_name(all_defs[i]->category),
                       all_defs[i]->description);
            } else {
                printf("%s\n", all_defs[i]->name);
            }
            shown++;
        }
        if (verbose) fprintf(stderr, "Total: %d descriptor(s)\n", shown);
        return 0;
    }

    /* Parse descriptor names (or filter by category) */
    char* desc_names[MAX_DESCRIPTORS];
    int num_descs = 0;
    if (filter_cat != DESC_CATEGORY_COUNT && strcmp(desc_list, "all") == 0) {
        const descriptor_def_t* cat_defs[MAX_DESCRIPTORS];
        int n = descriptor_get_by_category(filter_cat, cat_defs, MAX_DESCRIPTORS);
        for (int i = 0; i < n; i++) {
            desc_names[num_descs++] = strdup(cat_defs[i]->name);
        }
    } else {
        num_descs = descriptor_parse_names(desc_list, desc_names, MAX_DESCRIPTORS);
    }

    if (num_descs <= 0) {
        cli_print_error("Invalid descriptor specification: %s", desc_list);
        fprintf(stderr, "Use --list to see available descriptors\n");
        return 1;
    }

    /* Single SMILES mode */
    if (smiles) {
        char error_buf[256];
        molecule_t* mol = NULL;
        char* canonical = NULL;

        if (skip_canonicalization) {
            mol = smiles_to_molecule(smiles, error_buf, sizeof(error_buf));
            if (!mol) {
                cli_print_error("%s", error_buf);
                descriptor_free_names(desc_names, num_descs);
                return 1;
            }
        } else {
            canonical = smiles_canonicalize(smiles, NULL, error_buf, sizeof(error_buf));
            if (!canonical) {
                cli_print_error("%s", error_buf);
                descriptor_free_names(desc_names, num_descs);
                return 1;
            }

            mol = smiles_to_molecule(canonical, error_buf, sizeof(error_buf));
            if (!mol) {
                cli_print_error("%s", error_buf);
                free(canonical);
                descriptor_free_names(desc_names, num_descs);
                return 1;
            }
        }

        if (verbose && !output_file) {
            printf("SMILES: %s\n", smiles);
            if (canonical) printf("Canonical: %s\n", canonical);
            else printf("(canonicalization skipped)\n");
            printf("\n");
        }

        const descriptor_def_t* defs[MAX_DESCRIPTORS];
        descriptor_value_t values[MAX_DESCRIPTORS];
        for (int i = 0; i < num_descs; i++) defs[i] = descriptor_get(desc_names[i]);
        cchem_status_t status = descriptors_compute_resolved(mol, defs, num_descs, values);
        if (status == CCHEM_OK) {
            if (output_file) {
                csv_writer_t* w = csv_writer_create_with_delimiter(output_file, csv_detect_delimiter(output_file));
                if (!w) {
                    cli_print_error("Failed to create output file: %s", output_file);
                    status = CCHEM_ERROR_FILE_IO;
                } else {
                    const char* hdr[] = {"descriptor", "value"};
                    csv_writer_write_fields(w, hdr, 2);
                    for (int i = 0; i < num_descs; i++) {
                        char buf[32];
                        descriptor_format_value(defs[i], &values[i], buf, sizeof(buf));
                        const char* row[] = {defs[i]->name, buf};
                        csv_writer_write_fields(w, row, 2);
                    }
                    if (csv_writer_finish(w) != CSV_OK) status = CCHEM_ERROR_FILE_IO;
                    else if (verbose) fprintf(stderr, "Wrote %d descriptors to %s\n", num_descs, output_file);
                }
            } else {
                for (int i = 0; i < num_descs; i++) {
                    char buf[32];
                    descriptor_format_value(defs[i], &values[i], buf, sizeof(buf));
                    printf("%s: %s\n", defs[i]->name, buf);
                }
            }
        } else {
            cli_print_error("Descriptor computation failed (%d)", (int)status);
        }
        molecule_free(mol);
        free(canonical);
        descriptor_free_names(desc_names, num_descs);
        return status == CCHEM_OK ? 0 : 1;
    }

    /* Batch mode (CSV, TSV, or Parquet) */
    if (input_file) {
        if (!input_col) {
            cli_print_error("Input column name required (-s/--smiles-col)");
            descriptor_free_names(desc_names, num_descs);
            return 1;
        }
        if (!output_file) {
            cli_print_error("Output file required (-o/--output)");
            descriptor_free_names(desc_names, num_descs);
            return 1;
        }

        if (verbose) {
            printf("Processing: %s\n", input_file);
            printf("Input column: %s\n", input_col);
            printf("Descriptors: %s\n", desc_list);
            printf("Output file: %s\n", output_file);
            printf("CPU cores: %s\n", ncpu > 0 ? "specified" : "auto");
            if (skip_canonicalization) printf("Canonicalization: skipped\n");
            printf("\n");
        }

        table_options_t options = {
            .input_file = input_file, .output_file = output_file, .input_col = input_col,
            .descriptors = desc_names, .num_descriptors = num_descs,
            .workers = ncpu, .skip_canon = skip_canonicalization, .verbose = verbose
        };
        int result = process_molecule_table(&options);
        descriptor_free_names(desc_names, num_descs);
        return result;
    }

    cli_print_error("No input specified. Use -S for single SMILES or -f for a file.");
    print_compute_usage(argv[0]);
    descriptor_free_names(desc_names, num_descs);
    return 1;
}

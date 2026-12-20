/**
 * @file cmd_split.c
 * @brief Split command implementation
 */

#include "cchem/utils/commands.h"
#include "cli_style.h"
#include <errno.h>
#include <limits.h>

void print_split_usage(const char* prog_name) {
    cli_print_usage(prog_name, "split", "[OPTIONS]");
    cli_print_description("Split a CSV or TSV dataset into train/validation/test sets (random or Bemis-Murcko scaffold).");

    cli_print_section("Input / Output");
    cli_print_option("-f, --file", "FILE", "Input CSV or TSV file (required)");
    cli_print_option("-o, --output", "F1,F2,...", "Comma-separated output file names, 2 to 10 (required)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (default: smiles)");

    cli_print_section("Split Options");
    cli_print_option("-r, --split-ratios, --ratios", "RATIOS",
        "Split ratios, e.g. '80,10,10' or '0.8,0.1,0.1'\n"
        "(default: 80,20 for 2 outputs; 80,10,10 for 3)");
    cli_print_option("-m, --splitting-method, --method", "METHOD",
        "Splitting method: 'random' (default) or 'scaffold'");
    cli_print_option("--stratified", NULL,
        "For scaffold split: distribute each scaffold proportionally across splits");
    cli_print_option("-n, --ncpu, --threads", "N", "Number of CPU cores (default: all)");
    cli_print_option("--seed", "N", "Random seed (0 uses current time)");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "split -f data.csv -s smiles -o train.csv,test.csv", NULL);
    cli_print_example(prog_name, "split -f data.csv -s smiles -o train.csv,val.csv,test.csv -r 80,10,10", NULL);
    cli_print_example(prog_name, "split -f data.tsv -s smiles -o train.tsv,test.tsv -m scaffold --seed 42", NULL);
    cli_print_example(prog_name, "split -f data.csv -s smiles -o train.csv,test.csv -m scaffold --stratified", NULL);
}

int cmd_split(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"file",             required_argument, 0, 'f'},
        {"output",           required_argument, 0, 'o'},
        {"smiles-col",       required_argument, 0, 's'},
        {"col",              required_argument, 0, 's'},
        {"split-ratios",     required_argument, 0, 'r'},
        {"ratios",           required_argument, 0, 'r'},
        {"splitting-method", required_argument, 0, 'm'},
        {"method",           required_argument, 0, 'm'},
        {"stratified",       no_argument,       0, 1003},
        {"threads",          required_argument, 0, 'n'},
        {"ncpu",             required_argument, 0, 'n'},
        {"seed",             required_argument, 0, 1002},
        {"verbose",          no_argument,       0, 'v'},
        {"help",             no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    char* input_file = NULL;
    char* output_str = NULL;
    const char* smiles_col = "smiles";
    char* ratio_str = NULL;
    char* method_str = "random";
    int ncpu = 0;
    unsigned int seed = 0;
    bool verbose = false;
    bool stratified = false;

    optind = 1;
    int opt;
    int option_index = 0;

    while ((opt = getopt_long(argc, argv, "f:o:s:r:m:n:vh", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'f': input_file = optarg; break;
            case 'o': output_str = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'r': ratio_str = optarg; break;
            case 'm': method_str = optarg; break;
            case 'n':
            case 1002: {  /* --seed */
                char* end;
                errno = 0;
                unsigned long long value = strtoull(optarg, &end, 10);
                if (errno == ERANGE || end == optarg || *end || strchr(optarg, '-') ||
                    value > (opt == 'n' ? INT_MAX : UINT_MAX)) {
                    cli_print_error("Invalid %s: %s", opt == 'n' ? "worker count" : "seed", optarg);
                    return 1;
                }
                if (opt == 'n') ncpu = (int)value;
                else seed = (unsigned int)value;
                break;
            }
            case 1003: stratified = true; break;
            case 'v': verbose = true; break;
            case 'h':
                print_split_usage(argv[0]);
                return 0;
            default:
                print_split_usage(argv[0]);
                return 1;
        }
    }

    if (!input_file) {
        cli_print_error("Input file required (-f/--file)");
        return 1;
    }
    if (!output_str) {
        cli_print_error("Output files required (-o/--output)");
        return 1;
    }
    if (!*smiles_col) {
        cli_print_error("Empty SMILES column name");
        return 1;
    }

    split_method_t method = SPLIT_METHOD_RANDOM;
    if (strcmp(method_str, "scaffold") == 0) {
        method = SPLIT_METHOD_SCAFFOLD;
    } else if (strcmp(method_str, "random") != 0) {
        cli_print_error("Unknown splitting method '%s'. Use 'random' or 'scaffold'.", method_str);
        return 1;
    }

    if (stratified && method != SPLIT_METHOD_SCAFFOLD) {
        cli_print_error("--stratified requires --splitting-method scaffold");
        return 1;
    }

    /* Keep empty tokens visible so a missing filename cannot shift the ratios. */
    const char* output_files[SPLITTER_MAX_SPLITS];
    int num_outputs = 0;
    char* output_copy = strdup(output_str);
    if (!output_copy) {
        cli_print_error("Memory allocation failed");
        return 1;
    }
    char* token = output_copy;
    while (token && *token && num_outputs < SPLITTER_MAX_SPLITS) {
        char* comma = strchr(token, ',');
        if (comma == token) break;
        if (comma) *comma = '\0';
        output_files[num_outputs++] = token;
        token = comma ? comma + 1 : NULL;
    }
    if (token || num_outputs < 2) {
        cli_print_error("Specify 2 to %d nonempty output paths", SPLITTER_MAX_SPLITS);
        free(output_copy);
        return 1;
    }

    split_options_t options = SPLIT_OPTIONS_DEFAULT;
    options.method = method;
    options.num_splits = num_outputs;
    options.num_threads = ncpu;
    options.seed = seed;
    options.verbose = verbose;
    options.stratified = stratified;

    if (ratio_str) {
        int num_ratios;
        if (splitter_parse_ratios(ratio_str, options.ratios, &num_ratios) != CCHEM_OK) {
            cli_print_error("Invalid split ratios '%s'", ratio_str);
            free(output_copy);
            return 1;
        }
        if (num_ratios != num_outputs) {
            cli_print_error("Number of ratios (%d) must match number of output files (%d)",
                            num_ratios, num_outputs);
            free(output_copy);
            return 1;
        }
    } else {
        if (num_outputs == 2) {
            options.ratios[0] = 0.8;
            options.ratios[1] = 0.2;
        } else if (num_outputs == 3) {
            options.ratios[0] = 0.8;
            options.ratios[1] = 0.1;
            options.ratios[2] = 0.1;
        } else {
            for (int i = 0; i < num_outputs; i++) {
                options.ratios[i] = 1.0 / num_outputs;
            }
        }
    }

    char error_buf[512];
    cchem_status_t status = splitter_split_csv(
        input_file, output_files, num_outputs, smiles_col,
        &options, error_buf, sizeof(error_buf));
    free(output_copy);

    if (status != CCHEM_OK) {
        cli_print_error("%s", error_buf);
        return 1;
    }

    return 0;
}

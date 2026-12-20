/**
 * @file cmd_validate.c
 * @brief Validate command implementation (single SMILES and CSV/TSV/SMI batch)
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"

void print_validate_usage(const char* prog_name) {
    cli_print_usage(prog_name, "validate", "[OPTIONS]");
    cli_print_description("Validate SMILES syntax for a single string or a CSV/TSV/SMI file.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string to validate");
    cli_print_option("-f, --file", "FILE", "Input file (.smi, .csv, .tsv)");
    cli_print_option("-s, --smiles-col, --col", "NAME", "SMILES column name (CSV/TSV; auto-detected if omitted)");
    cli_print_option("-o, --output", "FILE", "Optional output file (.csv, .tsv, or valid SMILES)");
    cli_print_option("--valid-only", NULL, "In batch mode, write/print only valid SMILES");

    cli_print_section("Options");
    cli_print_option("-v, --verbose", NULL, "Show status for every molecule (including valid)");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "validate -S \"CCO\"", NULL);
    cli_print_example(prog_name, "validate -f mols.smi -v", NULL);
    cli_print_example(prog_name, "validate -f data.csv --smiles-col smiles -o report.csv", NULL);
}

int cmd_validate(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",     required_argument, 0, 'S'},
        {"file",       required_argument, 0, 'f'},
        {"smiles-col", required_argument, 0, 's'},
        {"col",        required_argument, 0, 's'},
        {"output",     required_argument, 0, 'o'},
        {"valid-only", no_argument,       0, 1000},
        {"verbose",    no_argument,       0, 'v'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* smiles_col = NULL;
    const char* output_file = NULL;
    bool valid_only = false;
    bool verbose = false;

    optind = 1;
    int opt;
    int option_index = 0;

    while ((opt = getopt_long(argc, argv, "S:f:s:o:vh", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 's': smiles_col = optarg; break;
            case 'o': output_file = optarg; break;
            case 1000: valid_only = true; break;
            case 'v': verbose = true; break;
            case 'h':
                print_validate_usage(argv[0]);
                return 0;
            default:
                print_validate_usage(argv[0]);
                return 1;
        }
    }

    if (smiles) {
        char error_buf[256];
        cchem_status_t status = smiles_validate(smiles, error_buf, sizeof(error_buf));

        if (status == CCHEM_OK) {
            if (verbose) printf("Valid SMILES: %s\n", smiles);
            else printf("valid\n");
            return 0;
        } else {
            if (verbose) {
                printf("Invalid SMILES: %s\n", smiles);
                printf("Error: %s\n", error_buf);
            } else {
                printf("invalid: %s\n", error_buf);
            }
            return 1;
        }
    }

    if (input_file) {
        char err[256];
        smiles_reader_t* reader = smiles_reader_open(input_file, smiles_col, NULL, 0, err, sizeof(err));
        if (!reader) {
            cli_print_error("%s", err);
            return 1;
        }

        bool tabular_out = output_file && !valid_only &&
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
            const char* hdr[] = {"row", "smiles", "valid", "error"};
            csv_writer_write_fields(writer, hdr, 4);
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
        size_t total = 0, valid_count = 0;
        int rc;
        while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
            total++;
            char error_buf[256] = {0};
            bool ok = (smi && *smi && smiles_validate(smi, error_buf, sizeof(error_buf)) == CCHEM_OK);
            if (ok) valid_count++;

            if (tabular_out) {
                char row_buf[32];
                snprintf(row_buf, sizeof(row_buf), "%zu", total);
                const char* fields[] = {row_buf, smi ? smi : "", ok ? "true" : "false", ok ? "" : error_buf};
                csv_writer_write_fields(writer, fields, 4);
            } else if (valid_only) {
                if (ok) {
                    if (name && *name) fprintf(out_fp, "%s\t%s\n", smi, name);
                    else fprintf(out_fp, "%s\n", smi);
                }
            } else {
                if (verbose || !ok) {
                    fprintf(out_fp, "%s: %s\n", smi ? smi : "", ok ? "valid" : "invalid");
                }
            }
        }

        if (writer) csv_writer_finish(writer);
        else if (output_file) fclose(out_fp);
        smiles_reader_close(reader);

        if (rc < 0) return 1;
        if (verbose) {
            fprintf(stderr, "Valid: %zu/%zu (%zu invalid)\n", valid_count, total, total - valid_count);
        }
        return (valid_count == total) ? 0 : 1;
    }

    cli_print_error("SMILES string (-S/--smiles) or input file (-f/--file) required");
    return 1;
}

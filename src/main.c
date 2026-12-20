/**
 * @file main.c
 * @brief cchem CLI - High-performance cheminformatics command line interface
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cchem/cchem.h"
#include "cchem/utils/commands.h"
#include "commands/cli_style.h"

static void print_version(void) {
    printf("%scchem%s %s\n", cli_c_prog(stdout), cli_c_reset(stdout), VERSION);
    printf("High-performance cheminformatics library written in pure C\n");
}

static void print_usage(const char* prog_name) {
    cli_print_usage(prog_name, NULL, "[OPTIONS] <COMMAND> [ARGS...]");
    cli_print_description("High-performance cheminformatics toolkit written in pure C.");

    cli_print_section("Molecule Commands");
    cli_print_command("canonicalize", "canon, c",   "Canonicalize SMILES strings (single or batch)");
    cli_print_command("validate",     "val, v",     "Validate SMILES syntax (single or batch)");
    cli_print_command("sanitize",     "san, s",     "Sanitize and normalize SMILES strings");
    cli_print_command("tautomers",    "taut",       "Enumerate tautomers or get canonical tautomer");
    cli_print_command("compare",      "cmp, eq",    "Check chemical equivalence of two SMILES");
    cli_print_command("scaffold",     "scaf",       "Extract Bemis-Murcko scaffolds");
    cli_print_command("info",         "i",          "Display physicochemical summary of a molecule");

    cli_print_section("Descriptors & ML Commands");
    cli_print_command("compute",      "desc, d",    "Compute 3,800+ molecular descriptors");
    cli_print_command("fingerprint",  "fp",         "Compute molecular fingerprints (Morgan, WaveFP, etc.)");
    cli_print_command("similarity",   "sim",        "Pairwise similarity and library screening");
    cli_print_command("split",        "sp",         "Split CSV/TSV datasets (random or scaffold)");
#ifdef HAVE_CAIRO
    cli_print_command("depict",       "draw",       "Generate 2D/3D images (single or CSV/TSV/SMI batch)");
#endif

    cli_print_section("Utility Commands");
    cli_print_command("completions",  "completion", "Generate shell completions (bash, zsh, fish, powershell)");
    cli_print_command("version",      NULL,         "Show version information");
    cli_print_command("help",         NULL,         "Show this help message");

    cli_print_section("Options");
    cli_print_option("-V, --version", NULL, "Show version information and exit");
    cli_print_option("-h, --help",    NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "canonicalize -S \"C(C)O\"", "Canonicalize a SMILES");
    cli_print_example(prog_name, "compute -S \"CCO\" -d MolecularWeight,TPSA,WCLogP", "Compute descriptors");
    cli_print_example(prog_name, "split -f data.csv -s smiles -o train.csv,test.csv -m scaffold", "Scaffold split");
#ifdef HAVE_CAIRO
    cli_print_example(prog_name, "depict -f mols.csv --smiles-col smiles -o images/ --format png", "Batch depiction");
#endif
    cli_print_example(prog_name, "completions zsh", "Generate zsh shell completions");
    printf("\nRun '%s <command> --help' for detailed options.\n", cli_basename(prog_name));
}

int main(int argc, char* argv[]) {
    const char* prog_name = argv[0];

    if (argc < 2) {
        print_usage(prog_name);
        return 1;
    }

    const char* command = argv[1];

    /* Shift arguments for subcommand parsing, keeping program name in argv[0] */
    argc--;
    argv++;
    argv[0] = (char*)prog_name;

    if (strcmp(command, "canonicalize") == 0 || strcmp(command, "canon") == 0 || strcmp(command, "c") == 0) {
        return cmd_canonicalize(argc, argv);
    } else if (strcmp(command, "compute") == 0 || strcmp(command, "desc") == 0 || strcmp(command, "d") == 0) {
        return cmd_compute(argc, argv);
#ifdef HAVE_CAIRO
    } else if (strcmp(command, "depict") == 0 || strcmp(command, "draw") == 0 || strcmp(command, "render") == 0) {
        return cmd_depict(argc, argv);
#endif
    } else if (strcmp(command, "split") == 0 || strcmp(command, "sp") == 0) {
        return cmd_split(argc, argv);
    } else if (strcmp(command, "validate") == 0 || strcmp(command, "val") == 0 || strcmp(command, "v") == 0) {
        return cmd_validate(argc, argv);
    } else if (strcmp(command, "sanitize") == 0 || strcmp(command, "san") == 0 || strcmp(command, "s") == 0) {
        return cmd_sanitize(argc, argv);
    } else if (strcmp(command, "tautomers") == 0 || strcmp(command, "taut") == 0) {
        return cmd_tautomers(argc, argv);
    } else if (strcmp(command, "compare") == 0 || strcmp(command, "cmp") == 0 || strcmp(command, "eq") == 0) {
        return cmd_compare(argc, argv);
    } else if (strcmp(command, "scaffold") == 0 || strcmp(command, "scaf") == 0 || strcmp(command, "murcko") == 0) {
        return cmd_scaffold(argc, argv);
    } else if (strcmp(command, "fingerprint") == 0 || strcmp(command, "fp") == 0) {
        return cmd_fingerprint(argc, argv);
    } else if (strcmp(command, "similarity") == 0 || strcmp(command, "sim") == 0) {
        return cmd_similarity(argc, argv);
    } else if (strcmp(command, "info") == 0 || strcmp(command, "i") == 0) {
        return cmd_info(argc, argv);
    } else if (strcmp(command, "completions") == 0 || strcmp(command, "completion") == 0) {
        return cmd_completions(argc, argv);
    } else if (strcmp(command, "version") == 0 || strcmp(command, "--version") == 0 || strcmp(command, "-V") == 0) {
        print_version();
        return 0;
    } else if (strcmp(command, "help") == 0 || strcmp(command, "--help") == 0 || strcmp(command, "-h") == 0) {
        print_usage(prog_name);
        return 0;
    } else {
        cli_print_error("Unknown command: %s", command);
        print_usage(prog_name);
        return 1;
    }
}

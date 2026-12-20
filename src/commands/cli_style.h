/**
 * @file cli_style.h
 * @brief Rich-argparse-like terminal styling and unified SMILES file reader (CSV/TSV/SMI)
 */

#ifndef CCHEM_CLI_STYLE_H
#define CCHEM_CLI_STYLE_H

#include <stdio.h>
#include <stdbool.h>
#include <stddef.h>
#include "cchem/utils/csv.h"

/* ANSI color control (respects NO_COLOR, FORCE_COLOR, CLICOLOR_FORCE, isatty) */
bool cli_use_color(FILE* stream);
const char* cli_c_reset(FILE* stream);
const char* cli_c_bold(FILE* stream);
const char* cli_c_dim(FILE* stream);
const char* cli_c_prog(FILE* stream);      /* bold magenta */
const char* cli_c_group(FILE* stream);     /* bold yellow */
const char* cli_c_arg(FILE* stream);       /* cyan */
const char* cli_c_metavar(FILE* stream);   /* green */
const char* cli_c_err(FILE* stream);       /* bold red */
const char* cli_c_ok(FILE* stream);        /* bold green */

/* Rich-argparse-matching help printers */
const char* cli_basename(const char* prog_name);
void cli_print_usage(const char* prog_name, const char* subcmd, const char* synopsis);
void cli_print_description(const char* desc);
void cli_print_section(const char* title);
void cli_print_command(const char* name, const char* aliases, const char* desc);
void cli_print_option(const char* flags, const char* metavar, const char* desc);
void cli_print_example(const char* prog_name, const char* args, const char* comment);
void cli_print_kv(const char* key, const char* value);
void cli_print_error(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

/* ============================================================================
 * Unified SMILES File Reader (CSV, TSV, SMI/SMILES/TXT)
 * ============================================================================ */

typedef enum {
    SMILES_FILE_SMI = 0,  /* Whitespace-separated: SMILES [NAME] */
    SMILES_FILE_CSV = 1,  /* Comma-separated with header */
    SMILES_FILE_TSV = 2   /* Tab-separated with header */
} smiles_file_format_t;

typedef struct {
    smiles_file_format_t format;
    char delimiter;
    bool has_header;
    FILE* smi_file;
    char* line_buf;
    size_t line_cap;
    csv_reader_t* csv;
    csv_row_t* header;
    csv_row_t* row;
    int smiles_col;
    int name_col;
    size_t row_index;
    bool at_eof;
    char error_msg[256];
} smiles_reader_t;

/**
 * @brief Parse a user-provided delimiter string (e.g. ",", "\t", "tab", ";", "space")
 * @return Delimiter character, or '\0' if invalid
 */
char cli_parse_delimiter(const char* str);

/**
 * @brief Detect file format from extension (.csv, .tsv, .smi/.smiles/.txt)
 */
smiles_file_format_t smiles_detect_format(const char* path);

/**
 * @brief Open a CSV, TSV, or SMI file for streaming SMILES (and optional names)
 *
 * @param path Input file path
 * @param smiles_col Column name for CSV/TSV (NULL to auto-detect common names)
 * @param name_col Optional name/ID column name for CSV/TSV (NULL if unused)
 * @param delimiter Optional delimiter override (0 = auto-detect from extension)
 * @param error_buf Buffer for error message
 * @param error_buf_size Size of error buffer
 * @return Reader handle, or NULL on error
 */
smiles_reader_t* smiles_reader_open(const char* path,
                                    const char* smiles_col,
                                    const char* name_col,
                                    char delimiter,
                                    char* error_buf,
                                    size_t error_buf_size);

/**
 * @brief Read the next molecule entry from a SMILES reader
 *
 * Pointers written to out_smiles and out_name remain valid until the next call
 * or smiles_reader_close().
 *
 * @return 1 if a record was read, 0 on clean EOF, -1 on error
 */
int smiles_reader_next(smiles_reader_t* reader,
                       const char** out_smiles,
                       const char** out_name);

/**
 * @brief Close and free a SMILES reader
 */
void smiles_reader_close(smiles_reader_t* reader);

#endif /* CCHEM_CLI_STYLE_H */

#ifndef CCHEM_COMMAND_TABLE_H
#define CCHEM_COMMAND_TABLE_H

#include "cchem/utils/commands.h"

/* Append either one canonical SMILES column or the requested descriptors. */
typedef struct {
    const char* input_file;
    const char* output_file;
    const char* input_col;
    int workers;
    bool verbose;
    const char* canonical_col;
    sanitize_flags_t sanitize;
    char** descriptors;
    int num_descriptors;
    bool skip_canon;
} table_options_t;

int process_molecule_table(const table_options_t* options);

#endif

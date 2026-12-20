/**
 * @file cli_style.c
 * @brief Rich-argparse-like terminal styling and unified SMILES file reader
 */

#include "cchem/compat.h"
#include "cli_style.h"
#include <stdarg.h>
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <io.h>
#include <windows.h>
#define isatty _isatty
#define fileno _fileno
#else
#include <unistd.h>
#endif

static bool g_vt_initialized = false;

static void init_terminal(void) {
    if (g_vt_initialized) return;
    g_vt_initialized = true;
#ifdef _WIN32
    HANDLE hOut = GetStdHandle(STD_OUTPUT_HANDLE);
    if (hOut != INVALID_HANDLE_VALUE) {
        DWORD mode = 0;
        if (GetConsoleMode(hOut, &mode)) {
            SetConsoleMode(hOut, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
        }
    }
    HANDLE hErr = GetStdHandle(STD_ERROR_HANDLE);
    if (hErr != INVALID_HANDLE_VALUE) {
        DWORD mode = 0;
        if (GetConsoleMode(hErr, &mode)) {
            SetConsoleMode(hErr, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
        }
    }
#endif
}

bool cli_use_color(FILE* stream) {
    if (!stream) return false;
    const char* no_color = getenv("NO_COLOR");
    if (no_color && no_color[0] != '\0') return false;

    const char* force = getenv("FORCE_COLOR");
    if (!force) force = getenv("CLICOLOR_FORCE");
    if (force && force[0] != '\0' && strcmp(force, "0") != 0) {
        init_terminal();
        return true;
    }

    const char* term = getenv("TERM");
    if (term && strcmp(term, "dumb") == 0) return false;

    if (!isatty(fileno(stream))) return false;
    init_terminal();
    return true;
}

const char* cli_c_reset(FILE* s)   { return cli_use_color(s) ? "\033[0m"    : ""; }
const char* cli_c_bold(FILE* s)    { return cli_use_color(s) ? "\033[1m"    : ""; }
const char* cli_c_dim(FILE* s)     { return cli_use_color(s) ? "\033[2m"    : ""; }
const char* cli_c_prog(FILE* s)    { return cli_use_color(s) ? "\033[1;35m" : ""; }
const char* cli_c_group(FILE* s)   { return cli_use_color(s) ? "\033[1;33m" : ""; }
const char* cli_c_arg(FILE* s)     { return cli_use_color(s) ? "\033[36m"   : ""; }
const char* cli_c_metavar(FILE* s) { return cli_use_color(s) ? "\033[32m"   : ""; }
const char* cli_c_err(FILE* s)     { return cli_use_color(s) ? "\033[1;31m" : ""; }
const char* cli_c_ok(FILE* s)      { return cli_use_color(s) ? "\033[1;32m" : ""; }

const char* cli_basename(const char* prog_name) {
    if (!prog_name || !*prog_name) return "cchem";
    const char* slash = strrchr(prog_name, '/');
    const char* bslash = strrchr(prog_name, '\\');
    const char* base = prog_name;
    if (slash && slash + 1 > base) base = slash + 1;
    if (bslash && bslash + 1 > base) base = bslash + 1;
    return *base ? base : "cchem";
}

void cli_print_usage(const char* prog_name, const char* subcmd, const char* synopsis) {
    const char* base = cli_basename(prog_name);
    printf("%sUsage:%s %s%s%s",
           cli_c_group(stdout), cli_c_reset(stdout),
           cli_c_prog(stdout), base, cli_c_reset(stdout));
    if (subcmd && *subcmd) {
        printf(" %s%s%s", cli_c_arg(stdout), subcmd, cli_c_reset(stdout));
    }
    if (synopsis && *synopsis) {
        printf(" %s", synopsis);
    }
    printf("\n");
}

void cli_print_description(const char* desc) {
    if (desc && *desc) {
        printf("\n%s\n", desc);
    }
}

void cli_print_section(const char* title) {
    printf("\n%s%s:%s\n", cli_c_group(stdout), title, cli_c_reset(stdout));
}

void cli_print_command(const char* name, const char* aliases, const char* desc) {
    const int col_width = 26;
    int printed = (int)strlen(name);
    printf("  %s%s%s", cli_c_arg(stdout), name, cli_c_reset(stdout));
    if (aliases && *aliases) {
        printf(" %s(%s)%s", cli_c_dim(stdout), aliases, cli_c_reset(stdout));
        printed += 3 + (int)strlen(aliases);
    }
    if (printed >= col_width) {
        printf("\n  %*s%s\n", col_width, "", desc ? desc : "");
    } else {
        printf("%*s%s\n", col_width - printed, "", desc ? desc : "");
    }
}

void cli_print_option(const char* flags, const char* metavar, const char* desc) {
    const int col_width = 28;
    int printed = (int)strlen(flags);
    printf("  %s%s%s", cli_c_arg(stdout), flags, cli_c_reset(stdout));
    if (metavar && *metavar) {
        printf(" %s%s%s", cli_c_metavar(stdout), metavar, cli_c_reset(stdout));
        printed += 1 + (int)strlen(metavar);
    }

    if (!desc || !*desc) {
        printf("\n");
        return;
    }

    bool first_line = true;
    const char* p = desc;
    while (*p) {
        const char* nl = strchr(p, '\n');
        size_t len = nl ? (size_t)(nl - p) : strlen(p);
        if (first_line) {
            if (printed >= col_width) {
                printf("\n  %*s%.*s\n", col_width, "", (int)len, p);
            } else {
                printf("%*s%.*s\n", col_width - printed, "", (int)len, p);
            }
            first_line = false;
        } else {
            printf("  %*s%.*s\n", col_width, "", (int)len, p);
        }
        if (!nl) break;
        p = nl + 1;
    }
}

void cli_print_example(const char* prog_name, const char* args, const char* comment) {
    const char* base = cli_basename(prog_name);
    printf("  %s%s%s %s",
           cli_c_prog(stdout), base, cli_c_reset(stdout),
           args ? args : "");
    if (comment && *comment) {
        printf("  %s# %s%s", cli_c_dim(stdout), comment, cli_c_reset(stdout));
    }
    printf("\n");
}

void cli_print_kv(const char* key, const char* value) {
    printf("  %s%-22s%s %s\n",
           cli_c_arg(stdout), key, cli_c_reset(stdout),
           value ? value : "");
}

void cli_print_error(const char* fmt, ...) {
    fprintf(stderr, "%sError:%s ", cli_c_err(stderr), cli_c_reset(stderr));
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

/* ============================================================================
 * Unified SMILES File Reader Implementation
 * ============================================================================ */

char cli_parse_delimiter(const char* str) {
    if (!str || !*str) return '\0';
    if (strcmp(str, "\\t") == 0 || strcasecmp(str, "tab") == 0) return '\t';
    if (strcasecmp(str, "comma") == 0) return ',';
    if (strcasecmp(str, "space") == 0) return ' ';
    if (strcasecmp(str, "semicolon") == 0) return ';';
    if (strlen(str) == 1) return str[0];
    return '\0';
}

smiles_file_format_t smiles_detect_format(const char* path) {
    if (!path) return SMILES_FILE_SMI;
    const char* ext = strrchr(path, '.');
    if (!ext) return SMILES_FILE_SMI;
    if (strcasecmp(ext, ".csv") == 0) return SMILES_FILE_CSV;
    if (strcasecmp(ext, ".tsv") == 0) return SMILES_FILE_TSV;
    return SMILES_FILE_SMI;
}

static int find_column_ci(const csv_row_t* header, const char* name) {
    if (!header || !name) return -1;
    int exact = csv_find_column(header, name);
    if (exact >= 0) return exact;
    for (int i = 0; i < header->num_fields; i++) {
        if (header->fields[i] && strcasecmp(header->fields[i], name) == 0) {
            return i;
        }
    }
    return -1;
}

static int autodetect_smiles_column(const csv_row_t* header) {
    static const char* candidates[] = {
        "smiles", "canonical_smiles", "smi", "isomeric_smiles",
        "mol", "structure", "compound_smiles", NULL
    };
    for (int c = 0; candidates[c]; c++) {
        int idx = find_column_ci(header, candidates[c]);
        if (idx >= 0) return idx;
    }
    if (header && header->num_fields == 1) return 0;
    return -1;
}

smiles_reader_t* smiles_reader_open(const char* path,
                                    const char* smiles_col,
                                    const char* name_col,
                                    char delimiter,
                                    char* error_buf,
                                    size_t error_buf_size) {
    if (error_buf && error_buf_size) error_buf[0] = '\0';
    if (!path || !*path) {
        if (error_buf) snprintf(error_buf, error_buf_size, "Empty input file path");
        return NULL;
    }

    smiles_reader_t* r = (smiles_reader_t*)calloc(1, sizeof(smiles_reader_t));
    if (!r) {
        if (error_buf) snprintf(error_buf, error_buf_size, "Memory allocation failed");
        return NULL;
    }
    r->smiles_col = -1;
    r->name_col = -1;

    smiles_file_format_t fmt = smiles_detect_format(path);
    if (delimiter == '\t') {
        fmt = SMILES_FILE_TSV;
    } else if (delimiter == ',' || delimiter == ';') {
        fmt = SMILES_FILE_CSV;
    } else if (delimiter == ' ') {
        fmt = SMILES_FILE_SMI;
    }
    r->format = fmt;

    if (fmt == SMILES_FILE_SMI) {
        r->smi_file = fopen(path, "r");
        if (!r->smi_file) {
            if (error_buf) snprintf(error_buf, error_buf_size, "Failed to open file: %s", path);
            free(r);
            return NULL;
        }
        r->line_cap = 4096;
        r->line_buf = (char*)malloc(r->line_cap);
        if (!r->line_buf) {
            fclose(r->smi_file);
            free(r);
            if (error_buf) snprintf(error_buf, error_buf_size, "Memory allocation failed");
            return NULL;
        }
        r->delimiter = delimiter ? delimiter : ' ';
        r->has_header = false;
        return r;
    }

    /* CSV / TSV mode */
    char delim = delimiter ? delimiter : (fmt == SMILES_FILE_TSV ? '\t' : ',');
    r->delimiter = delim;
    r->has_header = true;
    r->csv = csv_reader_create_with_delimiter(path, delim);
    r->header = csv_row_create();
    r->row = csv_row_create();
    if (!r->csv || !r->header || !r->row) {
        if (error_buf) snprintf(error_buf, error_buf_size, "Failed to open file: %s", path);
        smiles_reader_close(r);
        return NULL;
    }

    /* Read header row (skipping leading empty lines) */
    csv_status_t st;
    bool got_header = false;
    while ((st = csv_reader_next(r->csv, r->header)) == CSV_OK) {
        if (r->header->num_fields > 0) {
            got_header = true;
            break;
        }
    }
    if (!got_header) {
        if (error_buf) snprintf(error_buf, error_buf_size, "File is empty or unreadable: %s", path);
        smiles_reader_close(r);
        return NULL;
    }

    if (smiles_col && *smiles_col) {
        r->smiles_col = csv_find_column(r->header, smiles_col);
        if (r->smiles_col < 0) {
            if (error_buf) {
                snprintf(error_buf, error_buf_size,
                         "Column '%s' not found in %s", smiles_col, path);
            }
            smiles_reader_close(r);
            return NULL;
        }
    } else {
        r->smiles_col = autodetect_smiles_column(r->header);
        if (r->smiles_col < 0) {
            if (error_buf) {
                snprintf(error_buf, error_buf_size,
                         "Could not auto-detect SMILES column in %s; specify --smiles-col", path);
            }
            smiles_reader_close(r);
            return NULL;
        }
    }

    if (name_col && *name_col) {
        r->name_col = csv_find_column(r->header, name_col);
        if (r->name_col < 0) {
            if (error_buf) {
                snprintf(error_buf, error_buf_size,
                         "Name column '%s' not found in %s", name_col, path);
            }
            smiles_reader_close(r);
            return NULL;
        }
    }

    return r;
}

static int read_smi_line(smiles_reader_t* r, size_t* out_len) {
    size_t n = 0;
    for (;;) {
        int ch = getc(r->smi_file);
        if (ch == EOF) {
            if (ferror(r->smi_file)) return -1;
            if (n == 0) {
                r->at_eof = true;
                return 0;
            }
            break;
        }
        if (ch == '\n') break;
        if (n + 1 >= r->line_cap) {
            size_t next_cap = r->line_cap * 2;
            char* next = (char*)realloc(r->line_buf, next_cap);
            if (!next) return -1;
            r->line_buf = next;
            r->line_cap = next_cap;
        }
        r->line_buf[n++] = (char)ch;
    }
    if (n > 0 && r->line_buf[n - 1] == '\r') n--;
    r->line_buf[n] = '\0';
    if (r->row_index == 0 && n >= 3 && memcmp(r->line_buf, "\xef\xbb\xbf", 3) == 0) {
        memmove(r->line_buf, r->line_buf + 3, n - 2);
        n -= 3;
    }
    *out_len = n;
    return 1;
}

int smiles_reader_next(smiles_reader_t* r,
                       const char** out_smiles,
                       const char** out_name) {
    if (!r || !out_smiles) return -1;
    *out_smiles = NULL;
    if (out_name) *out_name = NULL;
    if (r->at_eof) return 0;

    if (r->format == SMILES_FILE_SMI) {
        for (;;) {
            size_t len = 0;
            int rc = read_smi_line(r, &len);
            if (rc <= 0) return rc;

            char* p = r->line_buf;
            while (*p == ' ' || *p == '\t') p++;
            if (!*p || *p == '#') continue;

            /* First token is SMILES */
            char* smi = p;
            while (*p && *p != ' ' && *p != '\t') p++;
            char* name = NULL;
            if (*p) {
                *p++ = '\0';
                while (*p == ' ' || *p == '\t') p++;
                if (*p) {
                    name = p;
                    /* Trim trailing whitespace from name */
                    char* end = name + strlen(name);
                    while (end > name && (end[-1] == ' ' || end[-1] == '\t')) {
                        *--end = '\0';
                    }
                    /* If name contains further whitespace, take only the first token */
                    char* sp = name;
                    while (*sp && *sp != ' ' && *sp != '\t') sp++;
                    *sp = '\0';
                    if (!*name) name = NULL;
                }
            }

            r->row_index++;
            *out_smiles = smi;
            if (out_name) *out_name = name;
            return 1;
        }
    }

    /* CSV / TSV */
    for (;;) {
        csv_status_t st = csv_reader_next(r->csv, r->row);
        if (st != CSV_OK) {
            if (csv_reader_at_end(r->csv)) {
                r->at_eof = true;
                return 0;
            }
            snprintf(r->error_msg, sizeof(r->error_msg),
                     "CSV/TSV parse error at line %d", csv_reader_get_line(r->csv));
            return -1;
        }
        if (r->row->num_fields == 0) continue;

        r->row_index++;
        const char* smi = csv_row_get_field(r->row, r->smiles_col);
        *out_smiles = smi ? smi : "";
        if (out_name && r->name_col >= 0) {
            const char* nm = csv_row_get_field(r->row, r->name_col);
            *out_name = (nm && *nm) ? nm : NULL;
        }
        return 1;
    }
}

void smiles_reader_close(smiles_reader_t* r) {
    if (!r) return;
    if (r->smi_file) fclose(r->smi_file);
    free(r->line_buf);
    csv_reader_free(r->csv);
    csv_row_free(r->header);
    csv_row_free(r->row);
    free(r);
}

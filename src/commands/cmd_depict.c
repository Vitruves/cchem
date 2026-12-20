/**
 * @file cmd_depict.c
 * @brief Depict command implementation (single SMILES and batch CSV/TSV/SMI)
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#include <sys/types.h>
#define MKDIR(p) mkdir((p), 0755)
#endif

void print_depict_usage(const char* prog_name) {
    cli_print_usage(prog_name, "depict", "[OPTIONS]");
    cli_print_description("Generate publication-quality 2D/3D molecular structure images from a SMILES or CSV/TSV/SMI file.");

    cli_print_section("Input / Output");
    cli_print_option("-S, --smiles", "SMILES", "Single SMILES string to depict");
    cli_print_option("-f, --file", "FILE", "Batch input file (.csv, .tsv, .smi, .smiles, .txt)");
    cli_print_option("--smiles-col, --col", "NAME", "SMILES column name for CSV/TSV (auto-detected if omitted)");
    cli_print_option("--name-col", "NAME", "Name/ID column for output filenames (CSV/TSV; .smi uses 2nd field)");
    cli_print_option("--delimiter", "CHAR", "Field delimiter override (auto: ',' for .csv, tab for .tsv, space for .smi)");
    cli_print_option("-o, --output", "PATH",
        "Single mode: output image (.png, .jpg, .svg)\n"
        "Batch mode: output directory or template (e.g. out/{name}.svg)");
    cli_print_option("--format", "FMT", "Batch output format: png (default), jpg, svg");
    cli_print_option("--prefix", "STR", "Filename prefix when molecule has no name (default: mol_)");
    cli_print_option("--offset", "N", "Skip first N molecules in batch mode");
    cli_print_option("--limit", "N", "Maximum number of molecules to depict in batch mode");

    cli_print_section("Render Style");
    cli_print_option("-s, --style", "STYLE", "wireframe (default), sticks, balls-sticks, spacefill, surface");
    cli_print_option("-m, --mode", "MODE", "2d (default) or 3d (MMFF94 optimized geometry)");

    cli_print_section("Dimensions");
    cli_print_option("-W, --width", "PX", "Image width (default: 800)");
    cli_print_option("-H, --height", "PX", "Image height (default: 800)");
    cli_print_option("--margin", "PX", "Margin (default: 50)");
    cli_print_option("--scale", "FACTOR", "Resolution multiplier (e.g., 2.0 for 2x)");

    cli_print_section("Bond Rendering");
    cli_print_option("--bond-length", "PX", "Bond length (default: 35)");
    cli_print_option("--bond-width", "PX", "Bond line width (default: 1.8)");
    cli_print_option("--heteroatom-gap", "0-1", "Gap at heteroatoms (default: 1.0, 0 to disable)");
    cli_print_option("--line-cap", "STYLE", "round, butt (default), square");

    cli_print_section("Atom Labels");
    cli_print_option("--show-carbons", NULL, "Show 'C' labels on carbons");
    cli_print_option("--show-hydrogens", NULL, "Show hydrogen labels");
    cli_print_option("--terminal-carbons", NULL, "Show CH3 on terminal carbons");
    cli_print_option("--font-scale", "N", "Font scaling factor (default: 1.0)");
    cli_print_option("--colored-atoms", NULL, "Use element colors for atom labels");

    cli_print_section("3D / Surface Options");
    cli_print_option("--atom-filling", NULL, "Draw atoms as filled CPK spheres");
    cli_print_option("--proportional-atoms", NULL, "Scale atoms by VDW radius (default: on)");
    cli_print_option("--no-proportional", NULL, "Disable proportional sizing");
    cli_print_option("--surface-color", "MODE", "uniform, atom, polarity (for -s surface)");
    cli_print_option("--max-iter", "N", "3D optimization iterations (default: 500)");

    cli_print_section("Other Options");
    cli_print_option("--toggle-aromaticity", NULL, "Draw aromatic circles");
    cli_print_option("--transparent, --transparent-background", NULL, "Transparent background (PNG/SVG only)");
    cli_print_option("--quality", "1-100", "JPEG quality (default: 95)");
    cli_print_option("-v, --verbose", NULL, "Verbose output");
    cli_print_option("--debug", NULL, "Print debug information");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "depict -S \"c1ccccc1\" -o benzene.png", "Single PNG");
    cli_print_example(prog_name, "depict -S \"CCO\" -o ethanol.png -m 3d -s balls-sticks", "3D rendering");
    cli_print_example(prog_name, "depict -f mols.smi -o images/ --format svg", "Batch from SMI");
    cli_print_example(prog_name, "depict -f data.csv --smiles-col smiles --name-col id -o images/", "Batch from CSV");
    cli_print_example(prog_name, "depict -f data.tsv --smiles-col SMILES -o \"out/{name}.png\"", "Batch from TSV");
}

static bool mkdir_p(const char* dir) {
    if (!dir || !*dir) return true;
    char* copy = strdup(dir);
    if (!copy) return false;

    size_t len = strlen(copy);
    while (len > 1 && (copy[len - 1] == '/' || copy[len - 1] == '\\')) {
        copy[--len] = '\0';
    }

    for (char* p = copy + 1; *p; p++) {
        if (*p == '/' || *p == '\\') {
            char saved = *p;
            *p = '\0';
            if (MKDIR(copy) != 0 && errno != EEXIST) {
                free(copy);
                return false;
            }
            *p = saved;
        }
    }

    bool ok = (MKDIR(copy) == 0 || errno == EEXIST);
    free(copy);
    return ok;
}

static bool ensure_parent_dir(const char* filepath) {
    const char* slash = strrchr(filepath, '/');
    const char* bslash = strrchr(filepath, '\\');
    const char* sep = slash > bslash ? slash : bslash;
    if (!sep || sep == filepath) return true;
    size_t len = (size_t)(sep - filepath);
    char* parent = (char*)malloc(len + 1);
    if (!parent) return false;
    memcpy(parent, filepath, len);
    parent[len] = '\0';
    bool ok = mkdir_p(parent);
    free(parent);
    return ok;
}

static bool parse_image_format(const char* s, image_format_t* out, const char** out_ext) {
    if (!s) return false;
    if (s[0] == '.') s++;
    if (strcasecmp(s, "png") == 0) {
        *out = IMG_FORMAT_PNG;
        if (out_ext) *out_ext = "png";
        return true;
    }
    if (strcasecmp(s, "jpg") == 0 || strcasecmp(s, "jpeg") == 0) {
        *out = IMG_FORMAT_JPEG;
        if (out_ext) *out_ext = "jpg";
        return true;
    }
    if (strcasecmp(s, "svg") == 0) {
        *out = IMG_FORMAT_SVG;
        if (out_ext) *out_ext = "svg";
        return true;
    }
    return false;
}

/* Sanitize a molecule name/ID so it is safe as a single filename stem */
static void sanitize_filename(const char* name, char* out, size_t out_size) {
    if (!out || out_size < 2) return;
    size_t j = 0;
    if (name) {
        for (size_t i = 0; name[i] && j + 1 < out_size && j < 180; i++) {
            unsigned char c = (unsigned char)name[i];
            if (isalnum(c) || c == '-' || c == '_' || c == '.') {
                if (j == 0 && c == '.') out[j++] = '_';
                else out[j++] = (char)c;
            } else {
                out[j++] = '_';
            }
        }
    }
    out[j] = '\0';
    /* Avoid "." or ".." or empty */
    if (j == 0 || strcmp(out, ".") == 0 || strcmp(out, "..") == 0) {
        snprintf(out, out_size, "mol");
    }
}

/* Simple dynamic list to deduplicate generated output paths in batch mode */
typedef struct {
    char** items;
    size_t count;
    size_t cap;
} name_set_t;

static void name_set_free(name_set_t* set) {
    for (size_t i = 0; i < set->count; i++) free(set->items[i]);
    free(set->items);
    set->items = NULL;
    set->count = set->cap = 0;
}

static bool name_set_contains(const name_set_t* set, const char* key) {
    for (size_t i = 0; i < set->count; i++) {
        if (strcmp(set->items[i], key) == 0) return true;
    }
    return false;
}

static void name_set_add(name_set_t* set, const char* key) {
    if (set->count == set->cap) {
        size_t ncap = set->cap ? set->cap * 2 : 64;
        char** next = (char**)realloc(set->items, ncap * sizeof(char*));
        if (!next) return;
        set->items = next;
        set->cap = ncap;
    }
    set->items[set->count++] = strdup(key);
}

/* Expand {name}, {id}, {index} placeholders in a template path */
static void expand_template(const char* tmpl, const char* name, size_t idx,
                            char* out, size_t out_size) {
    char idx_buf[32];
    snprintf(idx_buf, sizeof(idx_buf), "%04zu", idx);

    size_t j = 0;
    for (const char* p = tmpl; *p && j + 1 < out_size; ) {
        if (strncmp(p, "{name}", 6) == 0 || strncmp(p, "{id}", 4) == 0) {
            size_t tok_len = (p[1] == 'n') ? 6 : 4;
            size_t nlen = strlen(name);
            if (j + nlen >= out_size) nlen = out_size - 1 - j;
            memcpy(out + j, name, nlen);
            j += nlen;
            p += tok_len;
        } else if (strncmp(p, "{index}", 7) == 0) {
            size_t ilen = strlen(idx_buf);
            if (j + ilen >= out_size) ilen = out_size - 1 - j;
            memcpy(out + j, idx_buf, ilen);
            j += ilen;
            p += 7;
        } else {
            out[j++] = *p++;
        }
    }
    out[j] = '\0';
}

int cmd_depict(int argc, char* argv[]) {
    static struct option long_options[] = {
        {"smiles",                 required_argument, 0, 'S'},
        {"file",                   required_argument, 0, 'f'},
        {"smiles-col",             required_argument, 0, 1021},
        {"col",                    required_argument, 0, 1021},
        {"name-col",               required_argument, 0, 1022},
        {"delimiter",              required_argument, 0, 1023},
        {"prefix",                 required_argument, 0, 1024},
        {"format",                 required_argument, 0, 1025},
        {"limit",                  required_argument, 0, 1026},
        {"offset",                 required_argument, 0, 1027},
        {"output",                 required_argument, 0, 'o'},
        {"mode",                   required_argument, 0, 'm'},
        {"style",                  required_argument, 0, 's'},
        {"width",                  required_argument, 0, 'W'},
        {"height",                 required_argument, 0, 'H'},
        {"bond-length",            required_argument, 0, 1000},
        {"bond-width",             required_argument, 0, 1001},
        {"margin",                 required_argument, 0, 1002},
        {"show-carbons",           no_argument,       0, 1003},
        {"show-hydrogens",         no_argument,       0, 1004},
        {"toggle-aromaticity",     no_argument,       0, 1005},
        {"atom-filling",           no_argument,       0, 1006},
        {"colored-atoms",          no_argument,       0, 1007},
        {"quality",                required_argument, 0, 1008},
        {"max-iter",               required_argument, 0, 1009},
        {"proportional-atoms",     no_argument,       0, 1010},
        {"no-proportional",        no_argument,       0, 1011},
        {"surface-color",          required_argument, 0, 1012},
        {"modern",                 no_argument,       0, 1013},
        {"heteroatom-gap",         required_argument, 0, 1014},
        {"scale",                  required_argument, 0, 1015},
        {"line-cap",               required_argument, 0, 1016},
        {"terminal-carbons",       no_argument,       0, 1017},
        {"verbose",                no_argument,       0, 'v'},
        {"debug",                  no_argument,       0, 1018},
        {"font-scale",             required_argument, 0, 1019},
        {"transparent-background", no_argument,       0, 1020},
        {"transparent",            no_argument,       0, 1020},
        {"help",                   no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    const char* smiles = NULL;
    const char* input_file = NULL;
    const char* smiles_col = NULL;
    const char* name_col = NULL;
    const char* delim_str = NULL;
    const char* prefix = "mol_";
    const char* format_str = NULL;
    const char* output_path = NULL;
    size_t limit = 0;
    size_t offset = 0;
    bool verbose = false;

    depictor_options_t options = DEPICTOR_OPTIONS_DEFAULT;

    optind = 1;
    int opt;
    int option_index = 0;

    while ((opt = getopt_long(argc, argv, "S:f:o:m:s:W:H:vh", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'S': smiles = optarg; break;
            case 'f': input_file = optarg; break;
            case 'o': output_path = optarg; break;
            case 1021: smiles_col = optarg; break;
            case 1022: name_col = optarg; break;
            case 1023: delim_str = optarg; break;
            case 1024: prefix = optarg; break;
            case 1025: format_str = optarg; break;
            case 1026: {
                long v = strtol(optarg, NULL, 10);
                if (v < 0) { cli_print_error("--limit must be non-negative"); return 1; }
                limit = (size_t)v;
                break;
            }
            case 1027: {
                long v = strtol(optarg, NULL, 10);
                if (v < 0) { cli_print_error("--offset must be non-negative"); return 1; }
                offset = (size_t)v;
                break;
            }
            case 'm':
                if (strcasecmp(optarg, "2d") == 0) {
                    options.mode = DEPICT_MODE_2D;
                } else if (strcasecmp(optarg, "3d") == 0) {
                    options.mode = DEPICT_MODE_3D;
                } else {
                    cli_print_error("Invalid mode '%s'. Use '2d' or '3d'.", optarg);
                    return 1;
                }
                break;
            case 's':  /* --style */
                if (strcmp(optarg, "wireframe") == 0) {
                    options.render_style = RENDER_STYLE_WIREFRAME;
                } else if (strcmp(optarg, "sticks") == 0) {
                    options.render_style = RENDER_STYLE_STICKS;
                } else if (strcmp(optarg, "balls-sticks") == 0 || strcmp(optarg, "balls") == 0) {
                    options.render_style = RENDER_STYLE_BALLS_AND_STICKS;
                } else if (strcmp(optarg, "spacefill") == 0 || strcmp(optarg, "cpk") == 0) {
                    options.render_style = RENDER_STYLE_SPACEFILL;
                } else if (strcmp(optarg, "surface") == 0) {
                    options.render_style = RENDER_STYLE_SURFACE;
                } else {
                    cli_print_error("Invalid style '%s'. Use wireframe, sticks, balls-sticks, spacefill, or surface.", optarg);
                    return 1;
                }
                break;
            case 'W':
                options.width = atoi(optarg);
                if (options.width < 50 || options.width > 4096) {
                    cli_print_error("Width must be between 50 and 4096.");
                    return 1;
                }
                break;
            case 'H':
                options.height = atoi(optarg);
                if (options.height < 50 || options.height > 4096) {
                    cli_print_error("Height must be between 50 and 4096.");
                    return 1;
                }
                break;
            case 1000: options.bond_length = atof(optarg); break;
            case 1001: options.bond_width = atof(optarg); break;
            case 1002: options.margin = atoi(optarg); break;
            case 1003: options.show_carbons = true; break;
            case 1004: options.show_hydrogens = true; break;
            case 1005: options.draw_aromatic_circles = true; break;
            case 1006: options.atom_filling = true; break;
            case 1007: options.colored_atoms = true; break;
            case 1008:
                options.jpeg_quality = atoi(optarg);
                if (options.jpeg_quality < 1) options.jpeg_quality = 1;
                if (options.jpeg_quality > 100) options.jpeg_quality = 100;
                break;
            case 1009: options.max_iterations = atoi(optarg); break;
            case 1010: options.proportional_atoms = true; break;
            case 1011: options.proportional_atoms = false; break;
            case 1012:
                if (strcmp(optarg, "uniform") == 0 || strcmp(optarg, "blue") == 0) {
                    options.surface_color = SURFACE_COLOR_UNIFORM;
                } else if (strcmp(optarg, "atom") == 0 || strcmp(optarg, "element") == 0) {
                    options.surface_color = SURFACE_COLOR_ATOM;
                } else if (strcmp(optarg, "polarity") == 0 || strcmp(optarg, "charge") == 0) {
                    options.surface_color = SURFACE_COLOR_POLARITY;
                } else {
                    cli_print_error("Invalid surface color '%s'. Use uniform, atom, or polarity.", optarg);
                    return 1;
                }
                break;
            case 1013: break; /* --modern compatibility */
            case 1014:
                options.heteroatom_gap = atof(optarg);
                if (options.heteroatom_gap < 0.0) options.heteroatom_gap = 0.0;
                if (options.heteroatom_gap > 1.0) options.heteroatom_gap = 1.0;
                break;
            case 1015:
                options.scale_factor = atof(optarg);
                if (options.scale_factor < 0.1) options.scale_factor = 0.1;
                if (options.scale_factor > 10.0) options.scale_factor = 10.0;
                break;
            case 1016:
                if (strcmp(optarg, "round") == 0) options.line_cap = LINE_CAP_ROUND;
                else if (strcmp(optarg, "butt") == 0) options.line_cap = LINE_CAP_BUTT;
                else if (strcmp(optarg, "square") == 0) options.line_cap = LINE_CAP_SQUARE;
                else {
                    cli_print_error("Invalid line cap '%s'. Use round, butt, or square.", optarg);
                    return 1;
                }
                break;
            case 1017: options.terminal_carbon_labels = true; break;
            case 1018: options.debug = true; break;
            case 1019:
                options.font_scale = atof(optarg);
                if (options.font_scale < 0.1) options.font_scale = 0.1;
                if (options.font_scale > 3.0) options.font_scale = 3.0;
                break;
            case 1020: options.transparent_background = true; break;
            case 'v': verbose = true; break;
            case 'h':
                print_depict_usage(argv[0]);
                return 0;
            default:
                print_depict_usage(argv[0]);
                return 1;
        }
    }

    if (!smiles && !input_file) {
        cli_print_error("SMILES string (-S/--smiles) or input file (-f/--file) required");
        print_depict_usage(argv[0]);
        return 1;
    }

    if (smiles && input_file) {
        cli_print_error("Specify either -S/--smiles or -f/--file, not both");
        return 1;
    }

    if (!output_path) {
        cli_print_error("Output file or directory required (-o/--output)");
        print_depict_usage(argv[0]);
        return 1;
    }

    /* Resolve explicit --format if given */
    const char* batch_ext = "png";
    if (format_str) {
        if (!parse_image_format(format_str, &options.format, &batch_ext)) {
            cli_print_error("Invalid format '%s'. Use png, jpg, or svg.", format_str);
            return 1;
        }
    }

    /* ========================================================================
     * Single SMILES mode
     * ======================================================================== */
    if (smiles) {
        if (!format_str) {
            const char* ext = strrchr(output_path, '.');
            if (ext) parse_image_format(ext, &options.format, NULL);
        }

        if (options.transparent_background && options.format == IMG_FORMAT_JPEG) {
            cli_print_error("--transparent-background is not supported with JPEG output. Use PNG or SVG.");
            return 1;
        }

        const char* style_name = "wireframe";
        switch (options.render_style) {
            case RENDER_STYLE_WIREFRAME: style_name = "wireframe"; break;
            case RENDER_STYLE_STICKS: style_name = "sticks"; break;
            case RENDER_STYLE_BALLS_AND_STICKS: style_name = "balls-and-sticks"; break;
            case RENDER_STYLE_SPACEFILL: style_name = "spacefill"; break;
            case RENDER_STYLE_SURFACE: style_name = "surface"; break;
        }

        char error_buf[256];
        depict_info_t info = {0};
        cchem_status_t status = verbose
            ? depict_smiles_verbose(smiles, output_path, &options, &info, error_buf, sizeof(error_buf))
            : depict_smiles(smiles, output_path, &options, error_buf, sizeof(error_buf));

        if (status == CCHEM_OK) {
            if (verbose) {
                printf("-- Depiction Summary --\n");
                printf("Input SMILES:     %s\n", smiles);
                printf("Canonical SMILES: %s\n", info.canonical_smiles);
                printf("Output file:      %s\n", output_path);
                printf("Mode:             %s\n", options.mode == DEPICT_MODE_2D ? "2D" : "3D (MMFF94)");
                printf("Render style:     %s\n", style_name);
                printf("Dimensions:       %dx%d\n", options.width, options.height);
                printf("Molecule:         %d atoms, %d bonds, %d rings\n",
                       info.num_atoms, info.num_bonds, info.num_rings);
                if (options.mode == DEPICT_MODE_3D) {
                    printf("MMFF94 Energy:    %.2f -> %.2f kcal/mol (delta: %.2f)\n",
                           info.energy_initial, info.energy_final,
                           info.energy_initial - info.energy_final);
                }
            }
            return 0;
        } else {
            cli_print_error("%s", error_buf);
            return 1;
        }
    }

    /* ========================================================================
     * Batch mode: CSV, TSV, or SMI
     * ======================================================================== */
    char delimiter = 0;
    if (delim_str) {
        delimiter = cli_parse_delimiter(delim_str);
        if (!delimiter) {
            cli_print_error("Invalid delimiter '%s'. Use ',', '\\t' (or 'tab'), ';', or 'space'.", delim_str);
            return 1;
        }
    }

    char err[256];
    smiles_reader_t* reader = smiles_reader_open(input_file, smiles_col, name_col, delimiter, err, sizeof(err));
    if (!reader) {
        cli_print_error("%s", err);
        return 1;
    }

    /* Determine output mode:
     * 1) Template containing {name}, {id}, or {index}
     * 2) Path ending in .png/.jpg/.jpeg/.svg -> stem_{name}.ext
     * 3) Directory -> dir/{name}.{format} */
    bool is_template = (strstr(output_path, "{name}") != NULL ||
                        strstr(output_path, "{id}") != NULL ||
                        strstr(output_path, "{index}") != NULL);

    char effective_template[1024];
    if (is_template) {
        snprintf(effective_template, sizeof(effective_template), "%s", output_path);
        if (!format_str) {
            const char* ext = strrchr(output_path, '.');
            if (ext) parse_image_format(ext, &options.format, &batch_ext);
        }
        if (!ensure_parent_dir(output_path)) {
            cli_print_error("Failed to create parent directory for: %s", output_path);
            smiles_reader_close(reader);
            return 1;
        }
    } else {
        image_format_t ext_fmt;
        const char* ext_name = NULL;
        const char* dot = strrchr(output_path, '.');
        const char* slash = strrchr(output_path, '/');
        if (dot && (!slash || dot > slash) && parse_image_format(dot, &ext_fmt, &ext_name)) {
            if (!format_str) {
                options.format = ext_fmt;
                batch_ext = ext_name;
            }
            size_t stem_len = (size_t)(dot - output_path);
            snprintf(effective_template, sizeof(effective_template), "%.*s_{name}.%s",
                     (int)stem_len, output_path, batch_ext);
            if (!ensure_parent_dir(output_path)) {
                cli_print_error("Failed to create parent directory for: %s", output_path);
                smiles_reader_close(reader);
                return 1;
            }
        } else {
            if (!mkdir_p(output_path)) {
                cli_print_error("Failed to create output directory: %s", output_path);
                smiles_reader_close(reader);
                return 1;
            }
            size_t dlen = strlen(output_path);
            bool has_sep = (dlen > 0 && (output_path[dlen - 1] == '/' || output_path[dlen - 1] == '\\'));
            snprintf(effective_template, sizeof(effective_template), "%s%s{name}.%s",
                     output_path, has_sep ? "" : "/", batch_ext);
        }
    }

    if (options.transparent_background && options.format == IMG_FORMAT_JPEG) {
        cli_print_error("--transparent-background is not supported with JPEG output. Use PNG or SVG.");
        smiles_reader_close(reader);
        return 1;
    }

    name_set_t used_names = {0};
    const char* smi = NULL;
    const char* name = NULL;
    size_t seen = 0, processed = 0, succeeded = 0, failed = 0;
    int rc;

    while ((rc = smiles_reader_next(reader, &smi, &name)) == 1) {
        seen++;
        if (seen <= offset) continue;
        if (limit > 0 && processed >= limit) break;
        processed++;

        char base_stem[256];
        if (name && *name) {
            sanitize_filename(name, base_stem, sizeof(base_stem));
        } else {
            snprintf(base_stem, sizeof(base_stem), "%s%04zu", prefix, seen);
        }

        /* Deduplicate filename stem if repeated */
        char unique_stem[280];
        snprintf(unique_stem, sizeof(unique_stem), "%s", base_stem);
        int dup = 2;
        while (name_set_contains(&used_names, unique_stem)) {
            snprintf(unique_stem, sizeof(unique_stem), "%s_%d", base_stem, dup++);
        }
        name_set_add(&used_names, unique_stem);

        char out_file[1400];
        expand_template(effective_template, unique_stem, seen, out_file, sizeof(out_file));

        if (!smi || !*smi) {
            failed++;
            if (verbose) fprintf(stderr, "[%zu] skipped empty SMILES\n", seen);
            continue;
        }

        char derr[256] = {0};
        cchem_status_t st = depict_smiles(smi, out_file, &options, derr, sizeof(derr));
        if (st == CCHEM_OK) {
            succeeded++;
            if (verbose) fprintf(stderr, "[%zu] %s -> %s\n", seen, smi, out_file);
        } else {
            failed++;
            if (verbose) fprintf(stderr, "[%zu] failed (%s): %s\n", seen, smi, derr);
        }
    }

    name_set_free(&used_names);
    smiles_reader_close(reader);

    if (rc < 0) {
        cli_print_error("Error reading input file: %s", input_file);
        return 1;
    }

    fprintf(stderr, "Depicted %zu/%zu molecule(s) (%zu failed) -> %s\n",
            succeeded, processed, failed, output_path);

    if (processed == 0 || succeeded == 0) return 1;
    return 0;
}

/**
 * @file render.c
 * @brief Molecular rendering with Cairo, native libjpeg export, and ARM NEON surface kernels
 */

#include "cchem/compat.h"
#include "cchem/depictor/render.h"
#include "cchem/depictor/colors.h"
#include "cchem/depictor/layout2d.h"
#include "cchem/canonicalizer/element.h"
#include "cchem/canonicalizer/bond.h"
#include "../descriptors/charges.h"
#include "depictor_simd.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cairo/cairo.h>
#include <cairo/cairo-svg.h>
#include <jpeglib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Base font size constant (internal) */
#define BASE_FONT_SIZE 3.5

struct render_context {
    cairo_surface_t* surface;
    cairo_t* cr;
    int width;
    int height;
    rgb_color_t background;
    image_format_t format;
    char* svg_filename;
};

/* ============== Context Management ============== */

render_context_t* render_context_create(int width, int height, rgb_color_t background) {
    return render_context_create_ex(width, height, background, IMG_FORMAT_PNG, NULL, false);
}

render_context_t* render_context_create_ex(int width, int height, rgb_color_t background,
                                           image_format_t format, const char* svg_filename,
                                           bool transparent_background) {
    render_context_t* ctx = calloc(1, sizeof(render_context_t));
    if (!ctx) return NULL;

    ctx->format = format;
    ctx->width = width;
    ctx->height = height;
    ctx->background = background;
    ctx->svg_filename = svg_filename ? strdup(svg_filename) : NULL;

    if (format == IMG_FORMAT_SVG && svg_filename) {
        ctx->surface = cairo_svg_surface_create(svg_filename, width, height);
    } else {
        ctx->surface = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, width, height);
    }

    if (cairo_surface_status(ctx->surface) != CAIRO_STATUS_SUCCESS) {
        free(ctx->svg_filename);
        free(ctx);
        return NULL;
    }

    ctx->cr = cairo_create(ctx->surface);
    if (cairo_status(ctx->cr) != CAIRO_STATUS_SUCCESS) {
        cairo_surface_destroy(ctx->surface);
        free(ctx->svg_filename);
        free(ctx);
        return NULL;
    }

    cairo_set_antialias(ctx->cr, CAIRO_ANTIALIAS_BEST);

    if (transparent_background) {
        if (format != IMG_FORMAT_SVG) {
            cairo_save(ctx->cr);
            cairo_set_operator(ctx->cr, CAIRO_OPERATOR_CLEAR);
            cairo_paint(ctx->cr);
            cairo_restore(ctx->cr);
        }
    } else {
        cairo_set_source_rgb(ctx->cr,
                             background.r / 255.0,
                             background.g / 255.0,
                             background.b / 255.0);
        cairo_paint(ctx->cr);
    }

    return ctx;
}

void render_context_free(render_context_t* ctx) {
    if (!ctx) return;
    if (ctx->cr) cairo_destroy(ctx->cr);
    if (ctx->surface) cairo_surface_destroy(ctx->surface);
    free(ctx->svg_filename);
    free(ctx);
}

/* ============== Drawing Primitives ============== */

static inline void set_color(cairo_t* cr, rgb_color_t color) {
    cairo_set_source_rgb(cr, color.r / 255.0, color.g / 255.0, color.b / 255.0);
}

static cairo_line_cap_t get_cairo_line_cap(line_cap_t cap) {
    switch (cap) {
        case LINE_CAP_BUTT:   return CAIRO_LINE_CAP_BUTT;
        case LINE_CAP_SQUARE: return CAIRO_LINE_CAP_SQUARE;
        case LINE_CAP_ROUND:
        default:              return CAIRO_LINE_CAP_ROUND;
    }
}

/* 2D wireframe label/bond color: crisp black for C and H, CPK element color for heteroatoms */
static inline rgb_color_t wireframe_atom_color(element_t elem, bool colored_atoms) {
    if (!colored_atoms || elem == ELEM_C || elem == ELEM_H) {
        return (rgb_color_t){0, 0, 0};
    }
    return atom_get_color(elem);
}

static inline bool rgb_equal(rgb_color_t a, rgb_color_t b) {
    return a.r == b.r && a.g == b.g && a.b == b.b;
}

static void draw_bond_segment(cairo_t* cr, point2d_t p1, point2d_t p2,
                              rgb_color_t c1, rgb_color_t c2,
                              double width, line_cap_t cap) {
    cairo_set_line_width(cr, width);
    cairo_set_line_cap(cr, get_cairo_line_cap(cap));
    if (rgb_equal(c1, c2)) {
        set_color(cr, c1);
        cairo_move_to(cr, p1.x, p1.y);
        cairo_line_to(cr, p2.x, p2.y);
        cairo_stroke(cr);
    } else {
        point2d_t mid = {(p1.x + p2.x) * 0.5, (p1.y + p2.y) * 0.5};
        set_color(cr, c1);
        cairo_move_to(cr, p1.x, p1.y);
        cairo_line_to(cr, mid.x, mid.y);
        cairo_stroke(cr);

        set_color(cr, c2);
        cairo_move_to(cr, mid.x, mid.y);
        cairo_line_to(cr, p2.x, p2.y);
        cairo_stroke(cr);
    }
}

/* Calculate bond gap endpoints for modern style (bond shortening at labeled atoms) */
void calculate_bond_gap(point2d_t p1, point2d_t p2,
                        bool gap_at_p1, bool gap_at_p2,
                        double gap_factor, double base_scale, double font_scale,
                        point2d_t* out_p1, point2d_t* out_p2) {
    double dx = p2.x - p1.x;
    double dy = p2.y - p1.y;
    double len = hypot(dx, dy);
    if (len < 0.001) {
        *out_p1 = p1;
        *out_p2 = p2;
        return;
    }

    double ux = dx / len;
    double uy = dy / len;

    double fs = (font_scale > 0.0) ? font_scale : 1.0;
    double actual_font = BASE_FONT_SIZE * base_scale * 0.24 * fs;
    double gap_size = actual_font * 0.78 * gap_factor;

    double t1 = gap_at_p1 ? (gap_size / len) : 0.0;
    double t2 = gap_at_p2 ? (gap_size / len) : 0.0;

    if (t1 + t2 >= 0.8) {
        double total = t1 + t2;
        t1 = t1 / total * 0.4;
        t2 = t2 / total * 0.4;
    }

    out_p1->x = p1.x + ux * (len * t1);
    out_p1->y = p1.y + uy * (len * t1);
    out_p2->x = p2.x - ux * (len * t2);
    out_p2->y = p2.y - uy * (len * t2);
}

/* ============== Bond Rendering ============== */

static void render_wedge_bond(cairo_t* cr, point2d_t p1, point2d_t p2,
                              rgb_color_t c1, rgb_color_t c2,
                              double width, double avg_bond_len) {
    point2d_t dir = point2d_sub(p2, p1);
    double len = point2d_length(dir);
    if (len < 0.01) return;

    point2d_t perp = {-dir.y / len, dir.x / len};
    double wedge_width = fmin(width * 4.5, avg_bond_len * 0.22);
    if (wedge_width < width * 2.0) wedge_width = width * 2.0;

    point2d_t offset = point2d_scale(perp, wedge_width * 0.5);
    point2d_t p2a = point2d_add(p2, offset);
    point2d_t p2b = point2d_sub(p2, offset);

    if (rgb_equal(c1, c2)) {
        set_color(cr, c1);
        cairo_move_to(cr, p1.x, p1.y);
        cairo_line_to(cr, p2a.x, p2a.y);
        cairo_line_to(cr, p2b.x, p2b.y);
        cairo_close_path(cr);
        cairo_fill(cr);
    } else {
        /* Split wedge cleanly at midpoint (RDKit half-bond coloring style) */
        point2d_t mid = {(p1.x + p2.x) * 0.5, (p1.y + p2.y) * 0.5};
        point2d_t half_off = point2d_scale(offset, 0.5);
        point2d_t ma = point2d_add(mid, half_off);
        point2d_t mb = point2d_sub(mid, half_off);

        set_color(cr, c1);
        cairo_move_to(cr, p1.x, p1.y);
        cairo_line_to(cr, ma.x, ma.y);
        cairo_line_to(cr, mb.x, mb.y);
        cairo_close_path(cr);
        cairo_fill(cr);

        set_color(cr, c2);
        cairo_move_to(cr, ma.x, ma.y);
        cairo_line_to(cr, p2a.x, p2a.y);
        cairo_line_to(cr, p2b.x, p2b.y);
        cairo_line_to(cr, mb.x, mb.y);
        cairo_close_path(cr);
        cairo_fill(cr);
    }
}

static void render_dash_bond(cairo_t* cr, point2d_t p1, point2d_t p2,
                             rgb_color_t c1, rgb_color_t c2,
                             double width, double avg_bond_len) {
    point2d_t dir = point2d_sub(p2, p1);
    double length = point2d_length(dir);
    if (length < 0.01) return;

    dir = point2d_scale(dir, 1.0 / length);
    point2d_t perp = point2d_perp(dir);
    double max_hash_w = fmin(width * 4.0, avg_bond_len * 0.22);
    if (max_hash_w < width * 1.8) max_hash_w = width * 1.8;

    int num_hashes = (length < 18.0) ? 5 : 7;
    int split_idx = num_hashes / 2;
    cairo_set_line_width(cr, fmax(0.7, width * 0.75));
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_BUTT);

    if (rgb_equal(c1, c2)) {
        set_color(cr, c1);
        for (int i = 1; i <= num_hashes; i++) {
            double t = (double)i / (double)num_hashes;
            point2d_t center = point2d_add(p1, point2d_scale(dir, t * length));
            double hash_width = width * 0.6 + (max_hash_w - width * 0.6) * t;
            point2d_t offset = point2d_scale(perp, hash_width * 0.5);
            cairo_move_to(cr, center.x + offset.x, center.y + offset.y);
            cairo_line_to(cr, center.x - offset.x, center.y - offset.y);
        }
        cairo_stroke(cr);
    } else {
        set_color(cr, c1);
        for (int i = 1; i <= split_idx; i++) {
            double t = (double)i / (double)num_hashes;
            point2d_t center = point2d_add(p1, point2d_scale(dir, t * length));
            double hash_width = width * 0.6 + (max_hash_w - width * 0.6) * t;
            point2d_t offset = point2d_scale(perp, hash_width * 0.5);
            cairo_move_to(cr, center.x + offset.x, center.y + offset.y);
            cairo_line_to(cr, center.x - offset.x, center.y - offset.y);
        }
        cairo_stroke(cr);

        set_color(cr, c2);
        for (int i = split_idx + 1; i <= num_hashes; i++) {
            double t = (double)i / (double)num_hashes;
            point2d_t center = point2d_add(p1, point2d_scale(dir, t * length));
            double hash_width = width * 0.6 + (max_hash_w - width * 0.6) * t;
            point2d_t offset = point2d_scale(perp, hash_width * 0.5);
            cairo_move_to(cr, center.x + offset.x, center.y + offset.y);
            cairo_line_to(cr, center.x - offset.x, center.y - offset.y);
        }
        cairo_stroke(cr);
    }
}

/* ============== Atom Labeling & Chemistry Rules ============== */

static double get_atom_render_radius(const atom_t* atom, const depictor_options_t* opts,
                                     double base_scale) {
    double vdw = atom_get_vdw_radius(atom->element);
    double cov = atom_get_covalent_radius(atom->element);

    switch (opts->render_style) {
        case RENDER_STYLE_SPACEFILL:
            return vdw * opts->atom_radius_scale * base_scale;

        case RENDER_STYLE_BALLS_AND_STICKS:
            if (opts->proportional_atoms) {
                return vdw * opts->atom_radius_scale * base_scale * 0.5;
            }
            return cov * opts->atom_radius_scale * base_scale * 0.6;

        case RENDER_STYLE_STICKS:
            if (opts->proportional_atoms && atom->element != ELEM_C) {
                return cov * opts->atom_radius_scale * base_scale * 0.4;
            }
            return opts->bond_width * 1.5;

        case RENDER_STYLE_SURFACE:
            return vdw * opts->atom_radius_scale * base_scale;

        case RENDER_STYLE_WIREFRAME:
        default:
            return 0.0;
    }
}

/* O(deg) terminal carbon check */
static bool is_terminal_carbon(const molecule_t* mol, int atom_idx) {
    const atom_t* atom = &mol->atoms[atom_idx];
    if (atom->element != ELEM_C) return false;

    int heavy_neighbors = 0;
    for (int j = 0; j < atom->num_neighbors; j++) {
        if (mol->atoms[atom->neighbors[j]].element != ELEM_H) {
            heavy_neighbors++;
        }
    }
    return heavy_neighbors <= 1;
}

/* Check if carbon is the central atom of an allene/cumulene (=C=) */
static bool is_allene_center(const molecule_t* mol, int atom_idx) {
    const atom_t* atom = &mol->atoms[atom_idx];
    if (atom->element != ELEM_C || atom->num_neighbors != 2 || atom->ring_count > 0) {
        return false;
    }
    int dbl = 0;
    for (int j = 0; j < 2; j++) {
        int bidx = atom->neighbor_bonds[j];
        if (bidx >= 0 && bond_base_type(mol->bonds[bidx].type) == BOND_DOUBLE) {
            dbl++;
        }
    }
    return dbl == 2;
}

/* Determine whether an atom must display a text label (IUPAC / ChemDraw / RDKit rules):
 * Always show: heteroatoms, charged carbons, isotopic carbons, isolated carbons (CH4),
 * allene/cumulene central carbons (=C=), explicit show_carbons, or terminal CH3 when requested. */
static bool should_show_label_ex(const atom_t* atom, const depictor_options_t* opts,
                                 const molecule_t* mol, int atom_idx) {
    if (opts->render_style == RENDER_STYLE_SPACEFILL) {
        return opts->show_carbons || atom->element != ELEM_C;
    }
    if (opts->show_carbons) return true;
    if (atom->element != ELEM_C) return true;
    if (atom->charge != 0) return true;
    if (atom->isotope != 0) return true;
    if (atom->num_neighbors == 0) return true;
    if (mol && atom_idx >= 0 && is_allene_center(mol, atom_idx)) return true;
    if (opts->show_hydrogens && atom->implicit_h_count > 0) return true;
    if (opts->terminal_carbon_labels && mol && atom_idx >= 0 &&
        is_terminal_carbon(mol, atom_idx) && atom->implicit_h_count >= 3) {
        return true;
    }
    return false;
}

/* O(deg) average bond direction for H placement (left vs right) */
static point2d_t calculate_avg_bond_direction(const molecule_t* mol, int atom_idx,
                                              const mol_coords_t* coords) {
    const atom_t* atom = &mol->atoms[atom_idx];
    point2d_t avg_dir = {0.0, 0.0};
    int bond_count = 0;

    for (int j = 0; j < atom->num_neighbors; j++) {
        int other = atom->neighbors[j];
        if (mol->atoms[other].element != ELEM_H) {
            avg_dir.x += coords->coords_2d[other].x - coords->coords_2d[atom_idx].x;
            avg_dir.y += coords->coords_2d[other].y - coords->coords_2d[atom_idx].y;
            bond_count++;
        }
    }

    if (bond_count > 0) {
        avg_dir.x /= bond_count;
        avg_dir.y /= bond_count;
    }
    return avg_dir;
}

static void format_charge_string(int charge, char* out, size_t out_size) {
    out[0] = '\0';
    if (charge == 1) {
        snprintf(out, out_size, "+");
    } else if (charge == -1) {
        snprintf(out, out_size, "\xE2\x88\x92"); /* Unicode minus sign U+2212 */
    } else if (charge > 1) {
        snprintf(out, out_size, "%d+", charge);
    } else if (charge < -1) {
        snprintf(out, out_size, "%d\xE2\x88\x92", -charge);
    }
}

/* Structured rich atom label with superscript isotope, symbol, subscript H count,
 * and superscript formal charge. */
typedef struct {
    char iso[12];
    const char* symbol;
    int h_count;
    bool h_on_left;
    char charge[16];
} rich_label_t;

static void build_rich_label(const atom_t* atom, const depictor_options_t* opts,
                             const molecule_t* mol, int atom_idx,
                             const mol_coords_t* coords, rich_label_t* out) {
    memset(out, 0, sizeof(*out));
    out->symbol = element_to_symbol(atom->element);

    if (atom->isotope > 0) {
        snprintf(out->iso, sizeof(out->iso), "%d", atom->isotope);
    }
    format_charge_string(atom->charge, out->charge, sizeof(out->charge));

    /* Whenever an atom is displayed with a label, show its implicit H count
     * (for heteroatoms, charged/isotopic/isolated/terminal carbons, or show_hydrogens). */
    bool is_heteroatom = (atom->element != ELEM_C && atom->element != ELEM_H);
    bool show_h = (atom->implicit_h_count > 0) && (
        is_heteroatom ||
        opts->show_hydrogens ||
        atom->charge != 0 ||
        atom->isotope != 0 ||
        atom->num_neighbors == 0 ||
        opts->show_carbons ||
        (opts->terminal_carbon_labels && atom->implicit_h_count >= 3)
    );
    out->h_count = show_h ? atom->implicit_h_count : 0;

    if (out->h_count > 0 && mol && coords && atom_idx >= 0 && atom->num_neighbors > 0) {
        point2d_t avg_dir = calculate_avg_bond_direction(mol, atom_idx, coords);
        /* If average bond points right, put H on left (HO-, H2N-, H3C-) */
        out->h_on_left = (avg_dir.x > 0.1 && out->iso[0] == '\0');
    }
}

/* Draw rich label centered on the main element symbol at `pos` (so bonds point
 * directly at the atom's chemical symbol, not the midpoint of H2N or NH3+!) */
static void draw_rich_label(cairo_t* cr, const rich_label_t* lbl, point2d_t pos,
                            double font_size) {
    double sub_size = font_size * 0.68;
    double sup_size = font_size * 0.68;

    cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);

    cairo_set_font_size(cr, font_size);
    cairo_text_extents_t sym_ext, h_ext;
    cairo_text_extents(cr, lbl->symbol, &sym_ext);
    cairo_text_extents(cr, "H", &h_ext);

    char h_num[8] = "";
    cairo_text_extents_t hnum_ext = {0};
    if (lbl->h_count > 1) {
        snprintf(h_num, sizeof(h_num), "%d", lbl->h_count);
        cairo_set_font_size(cr, sub_size);
        cairo_text_extents(cr, h_num, &hnum_ext);
    }

    cairo_text_extents_t iso_ext = {0};
    if (lbl->iso[0]) {
        cairo_set_font_size(cr, sup_size);
        cairo_text_extents(cr, lbl->iso, &iso_ext);
    }

    /* Anchor main symbol centered on `pos` */
    double sym_x = pos.x - sym_ext.width * 0.5 - sym_ext.x_bearing;
    double baseline_y = pos.y + sym_ext.height * 0.5;
    double sub_y = baseline_y + font_size * 0.22;
    double sup_y = baseline_y - sym_ext.height * 0.72;

    /* Draw main element symbol */
    cairo_set_font_size(cr, font_size);
    cairo_move_to(cr, sym_x, baseline_y);
    cairo_show_text(cr, lbl->symbol);

    double right_x = sym_x + sym_ext.x_advance;
    double left_x  = sym_x + sym_ext.x_bearing;

    /* Draw isotope prefix as superscript to the left of symbol */
    if (lbl->iso[0]) {
        cairo_set_font_size(cr, sup_size);
        double ix = left_x - iso_ext.x_advance - font_size * 0.04;
        cairo_move_to(cr, ix, sup_y);
        cairo_show_text(cr, lbl->iso);
        left_x = ix;
    }

    /* Draw attached hydrogens (left or right) */
    if (lbl->h_count > 0) {
        if (lbl->h_on_left) {
            double h_block_w = h_ext.x_advance + (lbl->h_count > 1 ? hnum_ext.x_advance : 0.0);
            double hx = left_x - h_block_w - font_size * 0.04;
            cairo_set_font_size(cr, font_size);
            cairo_move_to(cr, hx, baseline_y);
            cairo_show_text(cr, "H");
            if (lbl->h_count > 1) {
                cairo_set_font_size(cr, sub_size);
                cairo_move_to(cr, hx + h_ext.x_advance, sub_y);
                cairo_show_text(cr, h_num);
            }
        } else {
            cairo_set_font_size(cr, font_size);
            cairo_move_to(cr, right_x, baseline_y);
            cairo_show_text(cr, "H");
            right_x += h_ext.x_advance;
            if (lbl->h_count > 1) {
                cairo_set_font_size(cr, sub_size);
                cairo_move_to(cr, right_x, sub_y);
                cairo_show_text(cr, h_num);
                right_x += hnum_ext.x_advance;
            }
        }
    }

    /* Draw formal charge as superscript on the right */
    if (lbl->charge[0]) {
        cairo_set_font_size(cr, sup_size);
        cairo_move_to(cr, right_x + font_size * 0.03, sup_y);
        cairo_show_text(cr, lbl->charge);
    }
}

/* Render atom as filled sphere with 3D shading effect */
static void render_atom_sphere(cairo_t* cr, const atom_t* atom, point2d_t pos,
                               double radius) {
    rgb_color_t base_color = atom_get_color(atom->element);

    cairo_pattern_t* gradient = cairo_pattern_create_radial(
        pos.x - radius * 0.3, pos.y - radius * 0.3, radius * 0.1,
        pos.x, pos.y, radius
    );

    double hr = fmin(1.0, base_color.r / 255.0 + 0.4);
    double hg = fmin(1.0, base_color.g / 255.0 + 0.4);
    double hb = fmin(1.0, base_color.b / 255.0 + 0.4);

    double sr = base_color.r / 255.0 * 0.6;
    double sg = base_color.g / 255.0 * 0.6;
    double sb = base_color.b / 255.0 * 0.6;

    cairo_pattern_add_color_stop_rgb(gradient, 0.0, hr, hg, hb);
    cairo_pattern_add_color_stop_rgb(gradient, 0.5, base_color.r / 255.0,
                                     base_color.g / 255.0, base_color.b / 255.0);
    cairo_pattern_add_color_stop_rgb(gradient, 1.0, sr, sg, sb);

    cairo_arc(cr, pos.x, pos.y, radius, 0, 2.0 * M_PI);
    cairo_set_source(cr, gradient);
    cairo_fill(cr);
    cairo_pattern_destroy(gradient);

    cairo_arc(cr, pos.x, pos.y, radius, 0, 2.0 * M_PI);
    cairo_set_source_rgba(cr, 0, 0, 0, 0.3);
    cairo_set_line_width(cr, 0.5);
    cairo_stroke(cr);
}

static void render_atom_label_modern_ex(cairo_t* cr, const atom_t* atom, point2d_t pos,
                                        const depictor_options_t* opts,
                                        const molecule_t* mol, int atom_idx,
                                        const mol_coords_t* coords, double base_scale) {
    rich_label_t lbl;
    build_rich_label(atom, opts, mol, atom_idx, coords, &lbl);

    double fs = (opts->font_scale > 0.0) ? opts->font_scale : 1.0;
    double font_size = BASE_FONT_SIZE * base_scale * 0.24 * fs;
    if (font_size < 6.0) font_size = 6.0;

    set_color(cr, wireframe_atom_color(atom->element, opts->colored_atoms));

    draw_rich_label(cr, &lbl, pos, font_size);
}

static void render_atom_label_ex(cairo_t* cr, const molecule_t* mol, int atom_idx,
                                 point2d_t pos, const depictor_options_t* opts,
                                 rgb_color_t bg, double base_scale,
                                 const mol_coords_t* coords) {
    const atom_t* atom = &mol->atoms[atom_idx];

    bool show_sphere = (opts->render_style == RENDER_STYLE_BALLS_AND_STICKS ||
                        opts->render_style == RENDER_STYLE_SPACEFILL ||
                        opts->atom_filling);

    double radius = get_atom_render_radius(atom, opts, base_scale);

    if (show_sphere && radius > 0.0) {
        render_atom_sphere(cr, atom, pos, radius);
        if (should_show_label_ex(atom, opts, mol, atom_idx) &&
            opts->render_style != RENDER_STYLE_SPACEFILL) {
            rich_label_t lbl;
            build_rich_label(atom, opts, mol, atom_idx, coords, &lbl);
            double font_size = fmin(radius * 1.05, BASE_FONT_SIZE * opts->font_scale * 8.0);
            if (font_size < 6.0) font_size = 6.0;
            cairo_set_source_rgb(cr, 1, 1, 1);
            draw_rich_label(cr, &lbl, pos, font_size);
        }
        return;
    }

    if (!should_show_label_ex(atom, opts, mol, atom_idx)) return;

    if (opts->style_preset == DEPICT_STYLE_MODERN) {
        render_atom_label_modern_ex(cr, atom, pos, opts, mol, atom_idx, coords, base_scale);
        return;
    }

    /* Default style: circle background */
    rich_label_t lbl;
    build_rich_label(atom, opts, mol, atom_idx, coords, &lbl);

    double font_size = BASE_FONT_SIZE * base_scale * 0.24 * ((opts->font_scale > 0.0) ? opts->font_scale : 1.0);
    if (font_size < 6.0) font_size = 6.0;
    double label_radius = font_size * 0.72 + 3.0;

    if (opts->transparent_background) {
        cairo_save(cr);
        cairo_set_operator(cr, CAIRO_OPERATOR_CLEAR);
        cairo_arc(cr, pos.x, pos.y, label_radius, 0, 2.0 * M_PI);
        cairo_fill(cr);
        cairo_restore(cr);
    } else {
        set_color(cr, bg);
        cairo_arc(cr, pos.x, pos.y, label_radius, 0, 2.0 * M_PI);
        cairo_fill(cr);
    }

    cairo_set_line_width(cr, 0.8);
    cairo_arc(cr, pos.x, pos.y, label_radius, 0, 2.0 * M_PI);
    rgb_color_t outline = {0, 0, 0};
    set_color(cr, outline);
    cairo_stroke(cr);

    set_color(cr, wireframe_atom_color(atom->element, opts->colored_atoms));
    draw_rich_label(cr, &lbl, pos, font_size);
}

/* ============== ARM NEON Accelerated Molecular Surface Rendering ============== */

/* Single-pass atom-splatted Gaussian metaball surface with real Gasteiger PEOE
 * partial charges (for polarity mode) and direct ARGB32 image buffer blitting. */
static void render_molecular_surface(cairo_t* cr, const molecule_t* mol,
                                     const mol_coords_t* coords,
                                     const depictor_options_t* opts,
                                     double base_scale) {
    const int n = mol->num_atoms;
    if (n <= 0) return;

    float* ax = malloc((size_t)n * sizeof(float));
    float* ay = malloc((size_t)n * sizeof(float));
    float* radii = malloc((size_t)n * sizeof(float));
    float* inv_r2 = malloc((size_t)n * sizeof(float));
    float* col_r = malloc((size_t)n * sizeof(float));
    float* col_g = malloc((size_t)n * sizeof(float));
    float* col_b = malloc((size_t)n * sizeof(float));
    float* atom_q = malloc((size_t)n * sizeof(float));

    if (!ax || !ay || !radii || !inv_r2 || !col_r || !col_g || !col_b || !atom_q) {
        free(ax); free(ay); free(radii); free(inv_r2);
        free(col_r); free(col_g); free(col_b); free(atom_q);
        return;
    }

    /* Compute real Gasteiger PEOE partial charges ONCE for polarity surface mode */
    const double* gq = (opts->surface_color == SURFACE_COLOR_POLARITY) ? gasteiger_charges(mol) : NULL;

    double min_x = 1e9, min_y = 1e9, max_x = -1e9, max_y = -1e9;
    float max_radius = 0.0f;

    for (int i = 0; i < n; i++) {
        double vdw = atom_get_vdw_radius(mol->atoms[i].element);
        float r = (float)(vdw * opts->atom_radius_scale * base_scale);
        if (r < 1.0f) r = 1.0f;
        radii[i] = r;
        inv_r2[i] = -0.8f / (r * r);
        if (r > max_radius) max_radius = r;

        ax[i] = (float)coords->coords_2d[i].x;
        ay[i] = (float)coords->coords_2d[i].y;

        double pad = r * 2.0;
        if (ax[i] - pad < min_x) min_x = ax[i] - pad;
        if (ay[i] - pad < min_y) min_y = ay[i] - pad;
        if (ax[i] + pad > max_x) max_x = ax[i] + pad;
        if (ay[i] + pad > max_y) max_y = ay[i] + pad;

        rgb_color_t c = atom_get_color(mol->atoms[i].element);
        col_r[i] = c.r / 255.0f;
        col_g[i] = c.g / 255.0f;
        col_b[i] = c.b / 255.0f;

        if (gq && isfinite(gq[i])) {
            /* Scale PEOE charge to [-1, 1] for high-contrast electrostatic map */
            float q = (float)(gq[i] * 2.0);
            if (q > 1.0f) q = 1.0f;
            if (q < -1.0f) q = -1.0f;
            atom_q[i] = q;
        } else {
            float q = (float)mol->atoms[i].charge * 0.6f;
            if (q > 1.0f) q = 1.0f;
            if (q < -1.0f) q = -1.0f;
            atom_q[i] = q;
        }
    }

    double grid_step = 1.0;
    int grid_w = (int)((max_x - min_x) / grid_step) + 4;
    int grid_h = (int)((max_y - min_y) / grid_step) + 4;
    if (grid_w > 1000) { grid_step *= grid_w / 1000.0; grid_w = 1000; }
    if (grid_h > 1000) { grid_step *= grid_h / 1000.0; grid_h = 1000; }
    if (grid_w < 4) grid_w = 4;
    if (grid_h < 4) grid_h = 4;

    const size_t npix = (size_t)grid_w * (size_t)grid_h;
    float* field = calloc(npix, sizeof(float));
    float* occ   = calloc(npix, sizeof(float));
    float* acc_r = (opts->surface_color == SURFACE_COLOR_ATOM) ? calloc(npix, sizeof(float)) : NULL;
    float* acc_g = (opts->surface_color == SURFACE_COLOR_ATOM) ? calloc(npix, sizeof(float)) : NULL;
    float* acc_b = (opts->surface_color == SURFACE_COLOR_ATOM) ? calloc(npix, sizeof(float)) : NULL;
    float* acc_q = (opts->surface_color == SURFACE_COLOR_POLARITY) ? calloc(npix, sizeof(float)) : NULL;

    if (!field || !occ ||
        (opts->surface_color == SURFACE_COLOR_ATOM && (!acc_r || !acc_g || !acc_b)) ||
        (opts->surface_color == SURFACE_COLOR_POLARITY && !acc_q)) {
        free(field); free(occ); free(acc_r); free(acc_g); free(acc_b); free(acc_q);
        free(ax); free(ay); free(radii); free(inv_r2);
        free(col_r); free(col_g); free(col_b); free(atom_q);
        return;
    }

    const float f_min_x = (float)min_x;
    const float f_min_y = (float)min_y;
    const float f_step  = (float)grid_step;
    const float inv_step = 1.0f / f_step;
    const float probe_r = max_radius * 0.3f;

    /* Pass 1: Per-atom bounding-box splat (ARM NEON 4-pixel vector inner loop)
     * Computes Gaussian field, weighted color/charge, and cavity occlusion in ONE pass. */
    for (int i = 0; i < n; i++) {
        const float cx = ax[i];
        const float cy = ay[i];
        const float r  = radii[i];
        const float k_ir2 = inv_r2[i]; /* -0.8 / r^2 */
        const float occ_rad = r + probe_r;
        const float inv_occ_rad = 1.0f / occ_rad;
        const float occ_rad2 = occ_rad * occ_rad;

        /* Cutoff radius where exp(-0.8 * d^2 / r^2) < 5e-5 -> d > 3.5 * r */
        const float cut_r = fmaxf(r * 3.5f, occ_rad);

        int gx0 = (int)floorf((cx - cut_r - f_min_x) * inv_step);
        int gx1 = (int)ceilf((cx + cut_r - f_min_x) * inv_step);
        int gy0 = (int)floorf((cy - cut_r - f_min_y) * inv_step);
        int gy1 = (int)ceilf((cy + cut_r - f_min_y) * inv_step);

        if (gx0 < 0) gx0 = 0;
        if (gy0 < 0) gy0 = 0;
        if (gx1 >= grid_w) gx1 = grid_w - 1;
        if (gy1 >= grid_h) gy1 = grid_h - 1;
        if (gx0 > gx1 || gy0 > gy1) continue;

        const float cr_i = col_r[i], cg_i = col_g[i], cb_i = col_b[i];
        const float q_i  = atom_q[i];

#if DEPICT_HAVE_NEON
        const float32x4_t v_step4 = {0.0f, f_step, 2.0f * f_step, 3.0f * f_step};
        const float32x4_t v_kir2  = vdupq_n_f32(k_ir2);
        const float32x4_t v_orad2 = vdupq_n_f32(occ_rad2);
        const float32x4_t v_iorad = vdupq_n_f32(inv_occ_rad);
        const float32x4_t v_one   = vdupq_n_f32(1.0f);
        const float32x4_t v_zero  = vdupq_n_f32(0.0f);
        const float32x4_t v_cr    = vdupq_n_f32(cr_i);
        const float32x4_t v_cg    = vdupq_n_f32(cg_i);
        const float32x4_t v_cb    = vdupq_n_f32(cb_i);
        const float32x4_t v_q     = vdupq_n_f32(q_i);
#endif

        for (int gy = gy0; gy <= gy1; gy++) {
            const float dy = (f_min_y + gy * f_step) - cy;
            const float dy2 = dy * dy;
            const size_t row = (size_t)gy * (size_t)grid_w;

            int gx = gx0;
#if DEPICT_HAVE_NEON
            const float32x4_t v_dy2 = vdupq_n_f32(dy2);
            for (; gx + 3 <= gx1; gx += 4) {
                float dx0 = (f_min_x + gx * f_step) - cx;
                float32x4_t v_dx = vaddq_f32(vdupq_n_f32(dx0), v_step4);
                float32x4_t v_d2 = vfmaq_f32(v_dy2, v_dx, v_dx);
                float32x4_t v_w  = depict_neon_exp_neg_f32(vmulq_f32(v_d2, v_kir2));

                size_t idx = row + (size_t)gx;
                vst1q_f32(field + idx, vaddq_f32(vld1q_f32(field + idx), v_w));

                if (acc_r) {
                    vst1q_f32(acc_r + idx, vfmaq_f32(vld1q_f32(acc_r + idx), v_w, v_cr));
                    vst1q_f32(acc_g + idx, vfmaq_f32(vld1q_f32(acc_g + idx), v_w, v_cg));
                    vst1q_f32(acc_b + idx, vfmaq_f32(vld1q_f32(acc_b + idx), v_w, v_cb));
                } else if (acc_q) {
                    vst1q_f32(acc_q + idx, vfmaq_f32(vld1q_f32(acc_q + idx), v_w, v_q));
                }

                /* Smooth quadratic cavity occlusion within occ_rad */
                uint32x4_t omask = vcltq_f32(v_d2, v_orad2);
                if (vmaxvq_u32(omask) != 0) {
                    float32x4_t v_d = vsqrtq_f32(vmaxq_f32(v_d2, v_zero));
                    float32x4_t v_t = vsubq_f32(v_one, vmulq_f32(v_d, v_iorad));
                    v_t = vbslq_f32(omask, vmulq_f32(v_t, v_t), v_zero);
                    vst1q_f32(occ + idx, vaddq_f32(vld1q_f32(occ + idx), v_t));
                }
            }
#endif
            for (; gx <= gx1; gx++) {
                float dx = (f_min_x + gx * f_step) - cx;
                float d2 = dx * dx + dy2;
                float w = expf(d2 * k_ir2);
                size_t idx = row + (size_t)gx;
                field[idx] += w;
                if (acc_r) {
                    acc_r[idx] += w * cr_i;
                    acc_g[idx] += w * cg_i;
                    acc_b[idx] += w * cb_i;
                } else if (acc_q) {
                    acc_q[idx] += w * q_i;
                }
                if (d2 < occ_rad2) {
                    float t = 1.0f - sqrtf(d2) * inv_occ_rad;
                    occ[idx] += t * t;
                }
            }
        }
    }

    /* Pass 2: Shade directly into an ARGB32 Cairo image surface and blit once */
    cairo_surface_t* surf = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, grid_w, grid_h);
    if (cairo_surface_status(surf) == CAIRO_STATUS_SUCCESS) {
        cairo_surface_flush(surf);
        unsigned char* pixels = cairo_image_surface_get_data(surf);
        int stride = cairo_image_surface_get_stride(surf);
        memset(pixels, 0, (size_t)stride * (size_t)grid_h);

        const float threshold = 0.25f;
        const float bulge_scale = 3.0f;

        /* Pre-normalized light and Blinn-Phong half-vector */
        const float l_len = sqrtf(0.6f * 0.6f + 0.6f * 0.6f + 0.5f * 0.5f);
        const float lx = -0.6f / l_len, ly = -0.6f / l_len, lz = 0.5f / l_len;
        const float h_len = sqrtf(lx * lx + ly * ly + (lz + 1.0f) * (lz + 1.0f));
        const float hx = lx / h_len, hy = ly / h_len, hz = (lz + 1.0f) / h_len;

        for (int gy = 0; gy < grid_h; gy++) {
            uint32_t* dst_row = (uint32_t*)(pixels + (size_t)gy * (size_t)stride);
            const size_t row = (size_t)gy * (size_t)grid_w;

            for (int gx = 0; gx < grid_w; gx++) {
                const size_t idx = row + (size_t)gx;
                const float v = field[idx];
                if (v < threshold) continue;

                float base_r, base_g, base_b;
                if (acc_r) {
                    float inv_v = 1.0f / v;
                    base_r = acc_r[idx] * inv_v;
                    base_g = acc_g[idx] * inv_v;
                    base_b = acc_b[idx] * inv_v;
                } else if (acc_q) {
                    float charge = acc_q[idx] / v;
                    if (charge < 0.0f) {
                        float t = fminf(1.0f, -charge);
                        base_r = 1.0f;
                        base_g = 1.0f - t * 0.7f;
                        base_b = 1.0f - t * 0.7f;
                    } else {
                        float t = fminf(1.0f, charge);
                        base_r = 1.0f - t * 0.7f;
                        base_g = 1.0f - t * 0.4f;
                        base_b = 1.0f;
                    }
                } else {
                    base_r = 0.15f; base_g = 0.50f; base_b = 0.85f;
                }

                float gx_grad = (gx > 0 && gx < grid_w - 1) ? (field[idx + 1] - field[idx - 1]) : 0.0f;
                float gy_grad = (gy > 0 && gy < grid_h - 1) ? (field[idx + grid_w] - field[idx - grid_w]) : 0.0f;

                float nx = -gx_grad * bulge_scale;
                float ny = -gy_grad * bulge_scale;
                float nz = 1.0f;
                float inv_n = 1.0f / sqrtf(nx * nx + ny * ny + 1.0f);
                nx *= inv_n; ny *= inv_n; nz *= inv_n;

                float ndotl = nx * lx + ny * ly + nz * lz;
                float diffuse = ndotl > 0.0f ? ndotl : 0.0f;
                float wrap_diffuse = (ndotl + 0.5f) * (1.0f / 1.5f);
                if (wrap_diffuse < 0.0f) wrap_diffuse = 0.0f;

                float spec_dot = nx * hx + ny * hy + nz * hz;
                float specular = 0.0f;
                if (spec_dot > 0.0f) {
                    /* Fast exact-exponentiation spec_dot^30 via squaring */
                    float s2 = spec_dot * spec_dot;
                    float s4 = s2 * s2;
                    float s8 = s4 * s4;
                    float s16 = s8 * s8;
                    specular = s16 * s8 * s4 * s2;
                }

                float occlusion = fminf(0.6f, occ[idx] * 0.15f);

                float edge_factor = 1.0f;
                if (v < threshold * 1.5f) {
                    float t = (v - threshold) / (threshold * 0.5f);
                    t = fmaxf(0.0f, fminf(1.0f, t));
                    edge_factor = 0.6f + 0.4f * t;
                }

                float light = 0.25f + 0.45f * wrap_diffuse + 0.30f * diffuse;
                light *= (1.0f - occlusion * 0.4f) * edge_factor;
                light = fminf(1.0f, fmaxf(0.15f, light));

                float fresnel = (1.0f - nz) * (1.0f - nz) * 0.2f;
                float r = fminf(1.0f, fmaxf(0.0f, base_r * light + specular * 0.6f + fresnel));
                float g = fminf(1.0f, fmaxf(0.0f, base_g * light + specular * 0.6f + fresnel));
                float b = fminf(1.0f, fmaxf(0.0f, base_b * light + specular * 0.5f + fresnel));

                uint32_t R = (uint32_t)(r * 255.0f + 0.5f);
                uint32_t G = (uint32_t)(g * 255.0f + 0.5f);
                uint32_t B = (uint32_t)(b * 255.0f + 0.5f);
                dst_row[gx] = (0xFFu << 24) | (R << 16) | (G << 8) | B;
            }
        }

        cairo_surface_mark_dirty(surf);
        cairo_save(cr);
        cairo_translate(cr, min_x, min_y);
        cairo_scale(cr, grid_step, grid_step);
        cairo_set_source_surface(cr, surf, 0.0, 0.0);
        cairo_paint(cr);
        cairo_restore(cr);
    }
    cairo_surface_destroy(surf);

    free(field); free(occ); free(acc_r); free(acc_g); free(acc_b); free(acc_q);
    free(ax); free(ay); free(radii); free(inv_r2);
    free(col_r); free(col_g); free(col_b); free(atom_q);
}

/* ============== Main Rendering ============== */

static bool needs_bond_gap(const molecule_t* mol, int atom_idx, const depictor_options_t* opts) {
    if (opts->heteroatom_gap <= 0.0) return false;
    return should_show_label_ex(&mol->atoms[atom_idx], opts, mol, atom_idx);
}

/* Pick the best ring for placing the inner double-bond line:
 * prefer aromatic rings over aliphatic rings in fused systems (e.g., tetralin/indane),
 * then smaller rings. */
static int pick_double_bond_ring(const molecule_t* mol, const bond_t* bond) {
    int best = bond->ring_ids[0];
    for (int k = 1; k < bond->num_rings; k++) {
        int r = bond->ring_ids[k];
        if (r < 0 || r >= mol->num_rings) continue;
        bool best_ar = mol->rings[best].aromatic;
        bool cur_ar  = mol->rings[r].aromatic;
        if (cur_ar && !best_ar) {
            best = r;
        } else if (cur_ar == best_ar && mol->rings[r].size < mol->rings[best].size) {
            best = r;
        }
    }
    return best;
}

cchem_status_t render_molecule(render_context_t* ctx, const molecule_t* mol,
                               const mol_coords_t* coords, const depictor_options_t* opts) {
    if (!ctx || !mol || !coords || !opts) return CCHEM_ERROR_INVALID_INPUT;
    if (!coords->has_2d) return CCHEM_ERROR_INVALID_INPUT;

    /* Calculate average rendered bond length in pixels */
    double avg_bond_len = 0.0;
    if (mol->num_bonds > 0) {
        for (int b = 0; b < mol->num_bonds; b++) {
            avg_bond_len += point2d_distance(coords->coords_2d[mol->bonds[b].atom1],
                                             coords->coords_2d[mol->bonds[b].atom2]);
        }
        avg_bond_len /= mol->num_bonds;
    } else {
        avg_bond_len = fmin(opts->bond_length * 2.5, fmin(ctx->width, ctx->height) * 0.20);
    }
    if (avg_bond_len < 1.0) avg_bond_len = opts->bond_length;
    double base_scale = avg_bond_len / 1.5;

    if (opts->render_style == RENDER_STYLE_SURFACE) {
        render_molecular_surface(ctx->cr, mol, coords, opts, base_scale);
        return CCHEM_OK;
    }

    /* Scale bond width and multiple-bond offsets cleanly to actual rendered bond length
     * so large molecules (100-500+ atoms) stay crisp and proportional. */
    double bond_width = opts->bond_width;
    if (opts->render_style == RENDER_STYLE_BALLS_AND_STICKS) {
        bond_width = fmin(opts->bond_width * 3.0, avg_bond_len * 0.25);
    } else if (opts->render_style == RENDER_STYLE_STICKS) {
        bond_width = fmin(opts->bond_width * 2.5, avg_bond_len * 0.20);
    } else {
        bond_width = fmin(opts->bond_width, fmax(0.8, avg_bond_len * 0.095));
    }

    double dbl_offset  = opts->double_bond_offset * avg_bond_len;
    double trpl_offset = opts->triple_bond_offset * avg_bond_len;
    bool apply_gaps = (opts->heteroatom_gap > 0.0);
    bool use_colored_sticks = (opts->render_style == RENDER_STYLE_STICKS ||
                               opts->render_style == RENDER_STYLE_BALLS_AND_STICKS);

    if (opts->render_style != RENDER_STYLE_SPACEFILL) {
        for (int b = 0; b < mol->num_bonds; b++) {
            const bond_t* bond = &mol->bonds[b];
            int i = bond->atom1;
            int j = bond->atom2;

            point2d_t p1 = coords->coords_2d[i];
            point2d_t p2 = coords->coords_2d[j];

            bool gap1 = apply_gaps && needs_bond_gap(mol, i, opts);
            bool gap2 = apply_gaps && needs_bond_gap(mol, j, opts);
            point2d_t gp1, gp2;
            calculate_bond_gap(p1, p2, gap1, gap2, opts->heteroatom_gap, base_scale, opts->font_scale, &gp1, &gp2);

            int order = bond_get_int_order(bond);
            rgb_color_t wc1 = use_colored_sticks
                                  ? atom_get_color(mol->atoms[i].element)
                                  : wireframe_atom_color(mol->atoms[i].element, opts->colored_atoms);
            rgb_color_t wc2 = use_colored_sticks
                                  ? atom_get_color(mol->atoms[j].element)
                                  : wireframe_atom_color(mol->atoms[j].element, opts->colored_atoms);

            /* Tetrahedral wedge/dash bonds (stereo_atom is the chiral center = narrow tip) */
            if (bond->stereo_type == BOND_UP) {
                point2d_t stereo_gp1 = gp1, stereo_gp2 = gp2;
                rgb_color_t sc1 = wc1, sc2 = wc2;
                if (bond->stereo_atom == j) {
                    stereo_gp1 = gp2; stereo_gp2 = gp1;
                    sc1 = wc2; sc2 = wc1;
                }
                render_wedge_bond(ctx->cr, stereo_gp1, stereo_gp2, sc1, sc2, bond_width, avg_bond_len);
            }
            else if (bond->stereo_type == BOND_DOWN) {
                point2d_t stereo_gp1 = gp1, stereo_gp2 = gp2;
                rgb_color_t sc1 = wc1, sc2 = wc2;
                if (bond->stereo_atom == j) {
                    stereo_gp1 = gp2; stereo_gp2 = gp1;
                    sc1 = wc2; sc2 = wc1;
                }
                render_dash_bond(ctx->cr, stereo_gp1, stereo_gp2, sc1, sc2, bond_width, avg_bond_len);
            }
            else if (order == 1) {
                draw_bond_segment(ctx->cr, gp1, gp2, wc1, wc2, bond_width, opts->line_cap);
            }
            else if (order == 2) {
                point2d_t dir = point2d_sub(p2, p1);
                point2d_t perp = point2d_normalize(point2d_perp(dir));

                if (bond->in_ring && bond->num_rings > 0 && mol->rings_computed) {
                    int ring_idx = pick_double_bond_ring(mol, bond);
                    const ring_t* ring = &mol->rings[ring_idx];
                    point2d_t ring_center = {0, 0};
                    for (int ri = 0; ri < ring->size; ri++) {
                        ring_center = point2d_add(ring_center, coords->coords_2d[ring->atoms[ri]]);
                    }
                    ring_center = point2d_scale(ring_center, 1.0 / ring->size);

                    point2d_t bond_mid = point2d_scale(point2d_add(p1, p2), 0.5);
                    point2d_t to_center = point2d_sub(ring_center, bond_mid);
                    double dot = perp.x * to_center.x + perp.y * to_center.y;
                    point2d_t inward = (dot >= 0.0) ? perp : point2d_scale(perp, -1.0);

                    point2d_t inner_offset = point2d_scale(inward, dbl_offset * 1.65);
                    point2d_t gp1_inner = point2d_add(gp1, inner_offset);
                    point2d_t gp2_inner = point2d_add(gp2, inner_offset);

                    point2d_t shorten = point2d_scale(point2d_sub(gp2, gp1), 0.12);
                    gp1_inner = point2d_add(gp1_inner, shorten);
                    gp2_inner = point2d_sub(gp2_inner, shorten);

                    double inner_w = use_colored_sticks ? (bond_width * 0.7) : bond_width;
                    draw_bond_segment(ctx->cr, gp1, gp2, wc1, wc2, bond_width, opts->line_cap);
                    draw_bond_segment(ctx->cr, gp1_inner, gp2_inner, wc1, wc2, inner_w, opts->line_cap);
                } else {
                    point2d_t offset = point2d_scale(perp, dbl_offset * 0.85);
                    point2d_t gp1a = point2d_add(gp1, offset);
                    point2d_t gp2a = point2d_add(gp2, offset);
                    point2d_t gp1b = point2d_sub(gp1, offset);
                    point2d_t gp2b = point2d_sub(gp2, offset);

                    double dw = use_colored_sticks ? (bond_width * 0.7) : bond_width;
                    draw_bond_segment(ctx->cr, gp1a, gp2a, wc1, wc2, dw, opts->line_cap);
                    draw_bond_segment(ctx->cr, gp1b, gp2b, wc1, wc2, dw, opts->line_cap);
                }
            }
            else if (order == 3) {
                point2d_t dir = point2d_sub(p2, p1);
                point2d_t perp = point2d_normalize(point2d_perp(dir));
                point2d_t offset = point2d_scale(perp, trpl_offset * 0.85);

                point2d_t gp1a = point2d_add(gp1, offset);
                point2d_t gp2a = point2d_add(gp2, offset);
                point2d_t gp1b = point2d_sub(gp1, offset);
                point2d_t gp2b = point2d_sub(gp2, offset);

                double tw = use_colored_sticks ? (bond_width * 0.6) : bond_width;
                draw_bond_segment(ctx->cr, gp1, gp2, wc1, wc2, tw, opts->line_cap);
                draw_bond_segment(ctx->cr, gp1a, gp2a, wc1, wc2, tw, opts->line_cap);
                draw_bond_segment(ctx->cr, gp1b, gp2b, wc1, wc2, tw, opts->line_cap);
            }
            else {
                draw_bond_segment(ctx->cr, gp1, gp2, wc1, wc2, bond_width, opts->line_cap);
            }
        }
    }

    /* Aromatic circles */
    if (opts->draw_aromatic_circles && mol->rings_computed) {
        for (int r = 0; r < mol->num_rings; r++) {
            if (!mol->rings[r].aromatic) continue;

            point2d_t center = {0, 0};
            for (int ri = 0; ri < mol->rings[r].size; ri++) {
                center = point2d_add(center, coords->coords_2d[mol->rings[r].atoms[ri]]);
            }
            center = point2d_scale(center, 1.0 / mol->rings[r].size);

            double radius = point2d_distance(center, coords->coords_2d[mol->rings[r].atoms[0]]) * 0.6;

            cairo_set_line_width(ctx->cr, bond_width);
            cairo_set_line_cap(ctx->cr, get_cairo_line_cap(opts->line_cap));
            cairo_arc(ctx->cr, center.x, center.y, radius, 0, 2.0 * M_PI);
            rgb_color_t black = {0, 0, 0};
            set_color(ctx->cr, black);
            cairo_stroke(ctx->cr);
        }
    }

    /* Atom labels / spheres */
    for (int i = 0; i < mol->num_atoms; i++) {
        render_atom_label_ex(ctx->cr, mol, i, coords->coords_2d[i],
                             opts, ctx->background, base_scale, coords);
    }

    return CCHEM_OK;
}

/* ============== File Output ============== */

cchem_status_t render_save_png(render_context_t* ctx, const char* filename) {
    if (!ctx || !filename) return CCHEM_ERROR_INVALID_INPUT;

    cairo_surface_flush(ctx->surface);
    cairo_status_t status = cairo_surface_write_to_png(ctx->surface, filename);
    return (status == CAIRO_STATUS_SUCCESS) ? CCHEM_OK : CCHEM_ERROR_FILE_IO;
}

/* Native libjpeg export with ARM NEON BGRA->RGB row conversion (no shell-out / temp file) */
cchem_status_t render_save_jpeg(render_context_t* ctx, const char* filename, int quality) {
    if (!ctx || !filename) return CCHEM_ERROR_INVALID_INPUT;
    if (ctx->format == IMG_FORMAT_SVG) return CCHEM_ERROR_INVALID_INPUT;

    cairo_surface_flush(ctx->surface);
    const unsigned char* src_data = cairo_image_surface_get_data(ctx->surface);
    const int width  = cairo_image_surface_get_width(ctx->surface);
    const int height = cairo_image_surface_get_height(ctx->surface);
    const int stride = cairo_image_surface_get_stride(ctx->surface);
    if (!src_data || width <= 0 || height <= 0) return CCHEM_ERROR_INVALID_INPUT;

    FILE* fp = fopen(filename, "wb");
    if (!fp) return CCHEM_ERROR_FILE_IO;

    unsigned char* rgb_row = malloc((size_t)width * 3);
    if (!rgb_row) {
        fclose(fp);
        return CCHEM_ERROR_MEMORY;
    }

    struct jpeg_compress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_compress(&cinfo);
    jpeg_stdio_dest(&cinfo, fp);

    cinfo.image_width = (JDIMENSION)width;
    cinfo.image_height = (JDIMENSION)height;
    cinfo.input_components = 3;
    cinfo.in_color_space = JCS_RGB;

    jpeg_set_defaults(&cinfo);
    if (quality < 1) quality = 1;
    if (quality > 100) quality = 100;
    jpeg_set_quality(&cinfo, quality, TRUE);
    jpeg_start_compress(&cinfo, TRUE);

    for (int y = 0; y < height; y++) {
        const unsigned char* s = src_data + (size_t)y * (size_t)stride;
        unsigned char* d = rgb_row;
        int x = 0;
#if DEPICT_HAVE_NEON && (!defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
        /* Cairo ARGB32 on little-endian is BGRA in byte order */
        for (; x + 15 < width; x += 16) {
            uint8x16x4_t bgra = vld4q_u8(s + (size_t)x * 4);
            uint8x16x3_t rgb;
            rgb.val[0] = bgra.val[2]; /* R */
            rgb.val[1] = bgra.val[1]; /* G */
            rgb.val[2] = bgra.val[0]; /* B */
            vst3q_u8(d + (size_t)x * 3, rgb);
        }
#endif
        for (; x < width; x++) {
            uint32_t px;
            memcpy(&px, s + (size_t)x * 4, sizeof(px));
            d[(size_t)x * 3 + 0] = (unsigned char)((px >> 16) & 0xFF);
            d[(size_t)x * 3 + 1] = (unsigned char)((px >>  8) & 0xFF);
            d[(size_t)x * 3 + 2] = (unsigned char)( px        & 0xFF);
        }
        JSAMPROW row_ptr = rgb_row;
        jpeg_write_scanlines(&cinfo, &row_ptr, 1);
    }

    jpeg_finish_compress(&cinfo);
    jpeg_destroy_compress(&cinfo);
    free(rgb_row);
    fclose(fp);
    return CCHEM_OK;
}

cchem_status_t render_save_svg(render_context_t* ctx, const char* filename) {
    if (!ctx || !filename) return CCHEM_ERROR_INVALID_INPUT;

    if (ctx->format == IMG_FORMAT_SVG) {
        cairo_surface_flush(ctx->surface);
        cairo_surface_finish(ctx->surface);
        return CCHEM_OK;
    }

    return CCHEM_ERROR_INVALID_INPUT;
}

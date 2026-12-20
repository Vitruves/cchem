#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"

enum { COUNT = 105 };
static const descriptor_def_t* defs[COUNT];

#define CHECK(expr) do { \
    if (!(expr)) { fprintf(stderr, "Line %d: %s\n", __LINE__, #expr); exit(1); } \
} while (0)

static void compute(const char* smiles, descriptor_value_t* values) {
    char error[256];
    molecule_t* mol = smiles_to_molecule(smiles, error, sizeof(error));
    if (!mol) fprintf(stderr, "%s: %s\n", smiles, error);
    CHECK(mol);
    CHECK(descriptors_compute_resolved(mol, defs, COUNT, values) == CCHEM_OK);
    molecule_free(mol);
    for (int i = 0; i < COUNT; i++) CHECK(isfinite(values[i].d));
}

static void expect(const char* smiles, const char* name, double expected) {
    descriptor_value_t values[COUNT];
    compute(smiles, values);
    for (int i = 0; i < COUNT; i++) {
        if (strcmp(defs[i]->name, name)) continue;
        if (fabs(values[i].d - expected) > 1e-10) {
            fprintf(stderr, "%s on %s: got %.12g, expected %.12g\n", name, smiles, values[i].d, expected);
            exit(1);
        }
        return;
    }
    fprintf(stderr, "Missing descriptor %s\n", name);
    exit(1);
}

static void equivalent(const char* left, const char* right) {
    descriptor_value_t a[COUNT], b[COUNT];
    compute(left, a);
    compute(right, b);
    for (int i = 0; i < COUNT; i++) {
        if (fabs(a[i].d - b[i].d) > 1e-9) {
            fprintf(stderr, "%s on %s / %s: %.12g vs %.12g\n", defs[i]->name,
                    left, right, a[i].d, b[i].d);
            exit(1);
        }
    }
}

int main(void) {
    descriptors_init();
    int n = 0;
    for (int i = 0; i < descriptor_count(); i++) {
        const descriptor_def_t* d = &g_descriptor_registry.descriptors[i];
        if (strncmp(d->name, "Site", 4)) continue;
        CHECK(n < COUNT && d->value_type == DESC_VALUE_DOUBLE && descriptor_get(d->name) == d);
        defs[n++] = d;
    }
    CHECK(n == COUNT);

    expect("CCO", "SiteShell_O_H", 3);
    expect("CCO", "SiteVar_HBA_H", .25);
    expect("CCO", "SiteEdge_HBD_Degree", 1);
    expect("CCCCO", "SiteDrop_HBD_H", -.5);
    expect("OCCc1ccccc1", "SiteCurve_HBD_Arom", 1);
    expect("NCC", "SiteTie_HBD_Me", 1);
    expect("NCC(C)N", "SiteLead_N_Me", .5);
    expect("OC(C)CCl", "SiteH_HBD_Hal", 2.0 / 3);
    expect("CC.O", "SiteTie_HBD_Me", 0);
    expect("NC.CC", "SiteLead_N_Me", 0);
    expect("CO", "SiteEdge_HBD_Degree", 0);

    equivalent("OC(=O)c1ccc(Cl)cc1", "ClC1=CC=C(C=C1)C(O)=O");
    equivalent("CCN(CC)C(=O)CO", "[H]OCC(=O)N(CC)C([H])([H])C");
    equivalent("CCOc1ncccc1C(C)N", "NC(C)c1cccnc1OCC");
    equivalent("[Na+].CC(=O)[O-]", "[O-]C(=O)C.[Na+]");
    equivalent("[H][H]", "[Na+]");
    char chain[160];
    memset(chain, 'C', sizeof(chain));
    chain[0] = 'O';
    chain[sizeof(chain) - 1] = '\0';
    expect(chain, "SiteShell_O_H", 2);
    return 0;
}

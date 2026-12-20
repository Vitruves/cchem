#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"

#define CHECK(expr) do { \
    if (!(expr)) { fprintf(stderr, "Line %d: %s\n", __LINE__, #expr); exit(1); } \
} while (0)

enum { COUNT = 9 };
static const descriptor_def_t* defs[COUNT];

static void check(const char* smiles, const double* expected) {
    char error[256];
    molecule_t* mol = smiles_to_molecule(smiles, error, sizeof(error));
    CHECK(mol);
    descriptor_value_t values[COUNT];
    CHECK(descriptors_compute_resolved(mol, defs, COUNT, values) == CCHEM_OK);
    for (int i = 0; i < COUNT; i++) {
        if (!isfinite(values[i].d) || fabs(values[i].d - expected[i]) > 1e-10) {
            fprintf(stderr, "%s on %s got %.12g, expected %.12g\n", defs[i]->name,
                    smiles, values[i].d, expected[i]);
            exit(1);
        }
    }
    molecule_free(mol);
}

int main(void) {
    descriptors_init();
    const char* names[COUNT] = {
        "PiMO_Electron_MaxNH", "PiMO_Dual_MeanArCH", "PiMO_Dual_MaxIpso",
        "PiMO_Charge_MeanIpso", "PiMO_Polar_MaxExit", "PiMO_BondHole_MeanHet",
        "PiMO_BondHole_MinAll", "PiMO_BondElectron_MaxAr", "PiMO_BondElectron_MaxLink"
    };
    for (int i = 0; i < COUNT; i++) {
        defs[i] = descriptor_get(names[i]);
        CHECK(defs[i] && defs[i]->value_type == DESC_VALUE_DOUBLE);
    }
    /* Restrict the registry to these projections. No other registered compute
     * function should be needed during calculation. */
    for (int i = 0; i < descriptor_count(); i++) {
        descriptor_def_t* d = &g_descriptor_registry.descriptors[i];
        if (strncmp(d->name, "PiMO_", 5)) d->compute = NULL;
    }

    const double zero[COUNT] = {0};
    check("CCO", zero);
    check("[H][H]", zero);
    check("C=C", (double[COUNT]){[6] = .5});
    /* Twofold degeneracy of both frontier levels in benzene. */
    const double benzene[COUNT] = {[6] = 1.0/6, [7] = -1.0/6};
    check("c1ccccc1", benzene);
    check("C1=CC=CC=C1", benzene);
    check("C=C.c1ccccc1", benzene);

    /* Independent diagonalization of [[0,1,.8],[1,1,0],[.8,0,1.5]]
     * (C,O,N, four electrons), and the six-cycle with H[3,3] = 0.5. */
    const double amide[COUNT] = {
        .083515352631833, 0, 0, 0, .301665312420349, .011093027425987,
        -.122035917244019, 0, -.628950883446225
    };
    check("CC(=O)N", amide);
    check("[H]N([H])C(C)=O", amide);
    check("NC(=O)C.[Na+]", amide);
    const double pyridine[COUNT] = {
        0, -.154667192798862, .320647800173120, .050087331010361,
        .396690057340902, 0, 0, -.047675705941809, 0
    };
    check("Cc1ccncc1", pyridine);
    check("N1=CC=C(C)C=C1", pyridine);
    char chain[160];
    memset(chain, 'C', 140);
    strcpy(chain + 140, "C(=O)N");
    check(chain, amide);
    return 0;
}

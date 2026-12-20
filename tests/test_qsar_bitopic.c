/* Unit tests for qsar_bitopic.c (216 descriptors).
 * Validates registration, physical/regiochemical/cliff separation (3-pyridyl vs 4-pyridyl,
 * 2,3-diCl vs 3,4-diCl, dumbbell eigenvalue gap, inter-ring linker lengths, Brandes betweenness),
 * strict atom-order / Kekule / explicit-H invariance across ALL 216 descriptors,
 * batch-vs-solo consistency, and giant n=150 heap fallback.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"
#include "cchem/canonicalizer/molecule.h"
#include "cchem/utils/descriptors.h"

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg) do { \
    if (cond) { g_pass++; } \
    else { g_fail++; fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, msg); } \
} while (0)

#define CHECK_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b); \
    if (isfinite(_a) && isfinite(_b) && fabs(_a - _b) <= (tol)) { g_pass++; } \
    else { g_fail++; fprintf(stderr, "FAIL [%s:%d]: %s (got %.8g, expected %.8g, diff %.3e)\n", \
                             __FILE__, __LINE__, msg, _a, _b, fabs(_a - _b)); } \
} while (0)

static molecule_t* parse_mol(const char* smi) {
    char err[256] = {0};
    molecule_t* m = smiles_to_molecule(smi, err, sizeof(err));
    if (!m) { fprintf(stderr, "Parse failed for %s: %s\n", smi, err); return NULL; }
    molecule_find_rings(m);
    return m;
}

static double get_desc(const molecule_t* m, const char* name) {
    descriptor_value_t v = {0};
    return descriptor_compute(m, name, &v) == CCHEM_OK ? v.d : NAN;
}

static int get_bitopic_names(const char** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int total = descriptor_get_all(all, MAX_DESCRIPTORS);
    int s = -1, e = -1;
    for (int i = 0; i < total; i++) {
        if (strcmp(all[i]->name, "Regio_Het_Ortho") == 0) s = i;
        if (strcmp(all[i]->name, "SharpLag_AcylArom_d7") == 0) e = i;
    }
    if (s < 0 || e < s) return 0;
    int cnt = e - s + 1;
    if (cnt > cap) cnt = cap;
    for (int i = 0; i < cnt; i++) out[i] = all[s + i]->name;
    return cnt;
}

static void check_inv(const char* label, const char* s1, const char* s2,
                      const char** names, int nd, double tol) {
    molecule_t* m1 = parse_mol(s1);
    molecule_t* m2 = parse_mol(s2);
    CHECK(m1 && m2, label);
    if (!m1 || !m2) { if (m1) molecule_free(m1); if (m2) molecule_free(m2); return; }
    descriptor_value_t v1[256], v2[256];
    CHECK(descriptors_compute_batch(m1, names, nd, v1) == CCHEM_OK, label);
    CHECK(descriptors_compute_batch(m2, names, nd, v2) == CCHEM_OK, label);
    int bad = 0;
    for (int i = 0; i < nd; i++) {
        double a = v1[i].d, b = v2[i].d;
        double df = fabs(a - b);
        if (!isfinite(a) || !isfinite(b) || df > tol * (1.0 + fmax(fabs(a), fabs(b)))) {
            if (bad < 5) fprintf(stderr, "  Mismatch [%s] %s: %.10g vs %.10g\n", label, names[i], a, b);
            bad++;
        }
    }
    CHECK(bad == 0, label);
    molecule_free(m1);
    molecule_free(m2);
}

int main(void) {
    descriptors_init();
    const char* names[256];
    int nd = get_bitopic_names(names, 256);
    printf("qsar_bitopic registered count: %d (total registry: %d)\n", nd, descriptor_count());
    CHECK(nd == 216, "Exactly 216 qsar_bitopic descriptors registered");

    /* 1. Exact Activity-Cliff & Physical Monotonicity Checks */
    molecule_t* pyr3 = parse_mol("CN1CCN(c2cccnc2)CC1");
    molecule_t* pyr4 = parse_mol("CN1CCN(c2ccncc2)CC1");
    molecule_t* cl23 = parse_mol("Clc1cccc(N2CCN(CCCCNC(=O)c3ccccc3)CC2)c1Cl");
    molecule_t* cl34 = parse_mol("Clc1ccc(N2CCN(CCCCNC(=O)c3ccccc3)CC2)cc1Cl");
    molecule_t* rod  = parse_mol("c1ccccc1CCCCCCc2ccccc2");
    molecule_t* star = parse_mol("c1ccccc1C(c2ccccc2)(c3ccccc3)C");
    molecule_t* atet = parse_mol("CCCN(CCC)C1CCc2ccccc2C1");
    molecule_t* thiq = parse_mol("CN1CCc2ccccc2C1");

    /* 3-pyridyl vs 4-pyridyl separation (x500 cliff in CHEMBL234_Ki!) */
    CHECK(get_desc(pyr3, "Regio_NArHet_Meta") >= 1.0, "3-pyridyl has NArHet_Meta >= 1");
    CHECK_NEAR(get_desc(pyr3, "Regio_NArHet_Para"), 0.0, 1e-9, "3-pyridyl has NArHet_Para == 0");
    CHECK(get_desc(pyr4, "Regio_NArHet_Para") >= 1.0, "4-pyridyl has NArHet_Para >= 1");
    CHECK_NEAR(get_desc(pyr4, "Regio_NArHet_Meta"), 0.0, 1e-9, "4-pyridyl has NArHet_Meta == 0");
    CHECK(get_desc(pyr3, "Arch_ArylPiperazine") >= 1.0, "Arylpiperazine detected");

    /* 2,3-diCl vs 3,4-diCl regiochemistry & bitopic linker length */
    CHECK(get_desc(cl23, "Regio_Pat23") >= 1.0, "2,3-diCl detected via Regio_Pat23");
    CHECK(get_desc(cl34, "Regio_Pat34") >= 1.0, "3,4-diCl detected via Regio_Pat34");
    CHECK(get_desc(cl23, "Regio_Hal_Ortho") >= 1.0, "2,3-diCl has ortho halogen");
    CHECK_NEAR(get_desc(cl34, "Regio_Hal_Ortho"), 0.0, 1e-9, "3,4-diCl has zero ortho halogen");
    CHECK(get_desc(cl23, "RingSys_PairL1") >= 1.0, "Aryl-piperazine direct L=1 detected");
    CHECK_NEAR(get_desc(cl23, "Bitopic_BaseNearAcyl"), 6.0, 1e-9, "4-carbon amide linker BaseNearAcyl == 6");
    CHECK(get_desc(cl23, "Betw_LinkerMax") > get_desc(cl23, "Betw_TermMean"), "Linker betweenness > terminal");

    /* Spectral Dumbbell Eigenvalue Gap (Rod/Bitopic >> Star/Branched) */
    CHECK(get_desc(rod, "D_Eig_Lo1") < -10.0, "Rod has strong negative dumbbell eigenvalue");
    CHECK(get_desc(rod, "D_Eig_LoGap12") > get_desc(star, "D_Eig_LoGap12"), "Dumbbell rod LoGap12 > 3-way star");
    CHECK_NEAR(get_desc(rod, "ArSys_MinDist_Min"), 7.0, 1e-9, "Hexamethylene diaryl ArSys_MinDist == 7");
    CHECK(get_desc(rod, "ArSys_PairL7") >= 1.0, "ArSys_PairL7 == 1");

    /* Amine architecture & N-alkyl chain length */
    CHECK(get_desc(atet, "Arch_Aminotetralin") >= 1.0, "Aminotetralin detected");
    CHECK_NEAR(get_desc(atet, "Base_MaxAlkylLen"), 3.0, 1e-9, "Di-n-propyl amine Base_MaxAlkylLen == 3");
    CHECK_NEAR(get_desc(atet, "Base_NAlkylChains"), 2.0, 1e-9, "Di-n-propyl amine has 2 alkyl chains");
    CHECK(get_desc(thiq, "Arch_THIQ") >= 1.0, "THIQ detected");

    molecule_free(pyr3); molecule_free(pyr4); molecule_free(cl23); molecule_free(cl34);
    molecule_free(rod); molecule_free(star); molecule_free(atet); molecule_free(thiq);

    /* 2. Atom-Order, Kekule, and Explicit-H Invariance across ALL 216 descriptors */
    check_inv("AtomOrder 2,3-diCl bitopic D3 ligand",
        "Clc1cccc(N2CCN(CCCCNC(=O)c3ccccc3)CC2)c1Cl",
        "O=C(NCCCCN1CCN(c2cccc(Cl)c2Cl)CC1)c1ccccc1", names, nd, 1e-7);
    check_inv("AtomOrder 3-pyridyl bitopic cliff",
        "c1cnc(N[C@H]2CC[C@H](CCN3CCN(c4cccnc4)CC3)CC2)nc1",
        "c1ccc(N2CCN(CC[C@H]3CC[C@H](Nc4ncccn4)CC3)CC2)cn1", names, nd, 1e-7);
    check_inv("AtomOrder symmetric piperazine",
        "C1CNCCN1", "N1CCNCC1", names, nd, 1e-7);
    check_inv("AtomOrder hydrocarbon 2-methylpentane",
        "CCCC(C)C", "CC(C)CCC", names, nd, 1e-7);
    check_inv("AtomOrder biphenyl-hexane",
        "c1ccccc1CCCCCCc2ccccc2", "c1ccc(CCCCCCc2ccccc2)cc1", names, nd, 1e-7);
    check_inv("AtomOrder disconnected salt",
        "CCN.O=C(O)c1ccccc1", "O=C(O)c1ccccc1.NCC", names, nd, 1e-7);
    check_inv("Kekule Indole-amide",
        "O=C(NCCCN1CCN(c2ccccc2)CC1)c1ccc2[nH]ccc2c1",
        "O=C(NCCCN1CCN(C2=CC=CC=C2)CC1)C1=CC=C2C(=C1)C=CN2", names, nd, 1e-7);
    check_inv("ExplicitH Pyridine-amine",
        "CNc1cccnc1", "[H]N(C([H])([H])[H])c1c([H])c([H])c([H])nc1[H]", names, nd, 1e-7);

    /* 3. Batch == Solo consistency + Edge cases + Giant n=150 heap path */
    const char* mols[] = {
        "C", "[Na+]", "CCN.Cl",
        "Clc1cccc(N2CCN(CCCCNC(=O)c3ccccc3)CC2)c1Cl",
        "CCCN(CCC)C1CCc2nc(N)sc2C1"
    };
    for (size_t k = 0; k < sizeof(mols) / sizeof(*mols); k++) {
        molecule_t* m = parse_mol(mols[k]);
        CHECK(m != NULL, mols[k]);
        if (!m) continue;
        descriptor_value_t vb[256];
        CHECK(descriptors_compute_batch(m, names, nd, vb) == CCHEM_OK, "batch ok");
        int bad = 0;
        for (int i = 0; i < nd; i++) {
            descriptor_value_t vs = {0};
            if (descriptor_compute(m, names[i], &vs) != CCHEM_OK ||
                !isfinite(vb[i].d) || !isfinite(vs.d) ||
                fabs(vb[i].d - vs.d) > 1e-12 * (1.0 + fabs(vb[i].d))) bad++;
        }
        CHECK(bad == 0, "batch == solo exact & finite");
        molecule_free(m);
    }

    /* Giant n=150 heap fallback */
    {
        char big[320];
        int p = 0;
        for (int i = 0; i < 150; i++) big[p++] = (i % 15 == 5) ? 'N' : ((i % 15 == 10) ? 'O' : 'C');
        big[p] = '\0';
        molecule_t* mb = parse_mol(big);
        CHECK(mb != NULL && mb->num_atoms == 150, "Giant n=150 parsed");
        if (mb) {
            descriptor_value_t vb[256];
            CHECK(descriptors_compute_batch(mb, names, nd, vb) == CCHEM_OK, "Giant n=150 batch ok");
            int bad = 0;
            for (int i = 0; i < nd; i++) if (!isfinite(vb[i].d)) bad++;
            CHECK(bad == 0, "Giant n=150 all 216 finite");
            molecule_free(mb);
        }
    }

    descriptors_cleanup();
    printf("test_qsar_bitopic: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}

/* Unit tests for original high-value first-principles QSAR descriptors (qsar_orig.c).
 * Validates registration, physical monotonicity, exact analytical checks,
 * atom-order / Kekule / explicit-H invariance across ALL 551 descriptors,
 * batch-vs-solo consistency, and edge/giant-molecule heap paths.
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
    if (!m) {
        fprintf(stderr, "Parse failed for %s: %s\n", smi, err);
        return NULL;
    }
    molecule_find_rings(m);
    return m;
}

static double get_desc(const molecule_t* m, const char* name) {
    descriptor_value_t v;
    v.d = 0.0;
    cchem_status_t st = descriptor_compute(m, name, &v);
    if (st != CCHEM_OK) return NAN;
    return v.d;
}

/* Collect all 551 qsar_orig descriptor defs by finding MicroPKa_AcidMin .. CrowdShell_Norm_d8 */
static int get_orig_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int total = descriptor_get_all(all, MAX_DESCRIPTORS);
    int start = -1, end = -1;
    for (int i = 0; i < total; i++) {
        if (strcmp(all[i]->name, "MicroPKa_AcidMin") == 0) start = i;
        if (strcmp(all[i]->name, "CrowdShell_Norm_d8") == 0) end = i;
    }
    if (start < 0 || end < start) return 0;
    int cnt = end - start + 1;
    if (cnt > cap) cnt = cap;
    for (int i = 0; i < cnt; i++) out[i] = all[start + i];
    return cnt;
}

static void check_invariance_pair(const char* label, const char* smi1, const char* smi2,
                                  const char** names, int nd, double tol) {
    molecule_t* m1 = parse_mol(smi1);
    molecule_t* m2 = parse_mol(smi2);
    CHECK(m1 && m2, label);
    if (!m1 || !m2) { if (m1) molecule_free(m1); if (m2) molecule_free(m2); return; }

    descriptor_value_t v1[600], v2[600];
    cchem_status_t s1 = descriptors_compute_batch(m1, names, nd, v1);
    cchem_status_t s2 = descriptors_compute_batch(m2, names, nd, v2);
    CHECK(s1 == CCHEM_OK && s2 == CCHEM_OK, label);

    int bad = 0;
    double max_diff = 0.0;
    const char* worst_name = "";
    for (int i = 0; i < nd; i++) {
        double a = v1[i].d, b = v2[i].d;
        double scale = 1.0 + fmax(fabs(a), fabs(b));
        double df = fabs(a - b);
        if (!isfinite(a) || !isfinite(b) || df > tol * scale) {
            if (bad < 5) {
                fprintf(stderr, "  Invariance mismatch [%s] %s: %.10g vs %.10g (diff=%.3e)\n",
                        label, names[i], a, b, df);
            }
            bad++;
        }
        if (df > max_diff) { max_diff = df; worst_name = names[i]; }
    }
    if (bad > 0) {
        fprintf(stderr, "  Total %d mismatches in %s (worst %s diff=%.3e)\n", bad, label, worst_name, max_diff);
    }
    CHECK(bad == 0, label);
    molecule_free(m1);
    molecule_free(m2);
}

int main(void) {
    descriptors_init();

    const descriptor_def_t* defs[600];
    const char* names[600];
    int nd = get_orig_defs(defs, 600);
    for (int i = 0; i < nd; i++) names[i] = defs[i]->name;
    printf("qsar_orig registered count: %d (total registry: %d)\n", nd, descriptor_count());
    CHECK(nd == 551, "Exactly 551 qsar_orig descriptors registered");

    /* 1. Physical & chemical monotonicity checks */
    molecule_t* acoh    = parse_mol("CC(=O)O");
    molecule_t* tfa     = parse_mol("FC(F)(F)C(=O)O");
    molecule_t* etnh2   = parse_mol("CCN");
    molecule_t* aniline = parse_mol("Nc1ccccc1");
    molecule_t* gly     = parse_mol("NCC(=O)O");
    molecule_t* hexane  = parse_mol("CCCCCC");
    molecule_t* cychex  = parse_mol("C1CCCCC1");
    molecule_t* benzene = parse_mol("c1ccccc1");
    molecule_t* glucose = parse_mol("OCC1OC(O)C(O)C(O)C1O");
    molecule_t* uracil  = parse_mol("c1c(c(=O)[nH]c(=O)[nH]1)I");
    molecule_t* bpm     = parse_mol("c1ccccc1Cc2ccccc2");
    molecule_t* tol_m   = parse_mol("Cc1ccccc1");
    molecule_t* hea     = parse_mol("NCC(O)c1ccccc1");
    molecule_t* oxyl    = parse_mol("Cc1ccccc1C");
    molecule_t* mxyl    = parse_mol("Cc1cccc(C)c1");
    molecule_t* pxyl    = parse_mol("Cc1ccc(C)cc1");

    CHECK(get_desc(acoh, "MicroPKa_AcidMin") < 5.5, "AcOH acidic pKa < 5.5");
    CHECK(get_desc(acoh, "HH_AnionFrac74") > 0.95, "AcOH >95% anionic at pH 7.4");
    CHECK(get_desc(acoh, "HH_LogD74Shift") < -1.5, "AcOH negative logD74 shift");
    CHECK(get_desc(tfa, "MicroPKa_AcidMin") < get_desc(acoh, "MicroPKa_AcidMin"), "TFA stronger acid than AcOH");
    CHECK(get_desc(etnh2, "MicroPKa_BaseMax") > 9.5, "Ethylamine basic pKa > 9.5");
    CHECK(get_desc(etnh2, "HH_CationFrac74") > 0.95, "Ethylamine >95% cationic at pH 7.4");
    CHECK(get_desc(aniline, "MicroPKa_BaseMax") < get_desc(etnh2, "MicroPKa_BaseMax"), "Aniline weaker base than ethylamine");
    CHECK(get_desc(gly, "HH_Zwitterion74") > 0.9, "Glycine zwitterion at pH 7.4");
    CHECK(get_desc(gly, "Zwitterion_Prox") > 0.2, "Glycine high salt-bridge proximity");
    CHECK(get_desc(acoh, "HH_EstLogD50") > get_desc(acoh, "HH_EstLogD74"), "Acid logD(5.0) > logD(7.4)");
    CHECK(get_desc(acoh, "HH_EstLogD74") > get_desc(acoh, "HH_EstLogD90"), "Acid logD(7.4) > logD(9.0)");
    CHECK(get_desc(etnh2, "HH_EstLogD50") < get_desc(etnh2, "HH_EstLogD74"), "Base logD(5.0) < logD(7.4)");
    CHECK(get_desc(etnh2, "HH_EstLogD74") < get_desc(etnh2, "HH_EstLogD90"), "Base logD(7.4) < logD(9.0)");
    CHECK(get_desc(acoh, "GB2D_IonDelta") < -0.1, "Ionization increases negative Born solvation energy");

    CHECK_NEAR(get_desc(hexane, "LSER_V_McGowan"), 0.9540, 1e-4, "Hexane exact McGowan V = 0.9540");
    CHECK_NEAR(get_desc(benzene, "LSER_V_McGowan"), 0.7164, 1e-4, "Benzene exact McGowan V = 0.7164");
    CHECK(get_desc(glucose, "Solv2D_Est") < get_desc(hexane, "Solv2D_Est") - 15.0, "Glucose far more solvated than hexane");
    CHECK(get_desc(glucose, "LSER_HydEst") < get_desc(hexane, "LSER_HydEst") - 15.0, "Glucose LSER hydration << hexane");
    CHECK(get_desc(uracil, "AromLactam_Pol") > 1.0, "5-Iodouracil lactam/imide polarity detected");
    CHECK(get_desc(uracil, "Imide_Pol") > 0.1, "5-Iodouracil imide polarity detected");

    CHECK_NEAR(get_desc(hexane, "EffRes_Ratio"), 1.0, 1e-6, "Linear tree EffRes_Ratio == 1.0");
    CHECK(get_desc(cychex, "EffRes_Ratio") < 0.75, "Cyclohexane ring EffRes_Ratio < 0.75");

    CHECK_NEAR(get_desc(bpm, "Zone_Ring_Frac"), 12.0 / 13.0, 1e-6, "Diphenylmethane Ring zone 12/13");
    CHECK_NEAR(get_desc(bpm, "Zone_Linker_Frac"), 1.0 / 13.0, 1e-6, "Diphenylmethane Linker zone 1/13");
    CHECK_NEAR(get_desc(bpm, "Zone_Term_Frac"), 0.0, 1e-6, "Diphenylmethane Term zone 0");
    CHECK_NEAR(get_desc(tol_m, "Zone_Term_Frac"), 1.0 / 7.0, 1e-6, "Toluene Term zone 1/7");
    CHECK_NEAR(get_desc(tol_m, "Zone_Linker_Frac"), 0.0, 1e-6, "Toluene Linker zone 0");

    CHECK(get_desc(hea, "TopoTorsion_15") >= 1.0, "Aminoalcohol TopoTorsion_15 >= 1");
    CHECK(get_desc(hea, "Triplet_HEA_Bridge") >= 1.0, "Aminoalcohol Triplet_HEA_Bridge >= 1");
    CHECK_NEAR(get_desc(oxyl, "Triplet_ArOrthoSub"), 1.0, 1e-6, "o-Xylene ArOrthoSub == 1");
    CHECK_NEAR(get_desc(mxyl, "Triplet_ArMetaSub"),  1.0, 1e-6, "m-Xylene ArMetaSub == 1");
    CHECK_NEAR(get_desc(pxyl, "Triplet_ArParaSub"),  1.0, 1e-6, "p-Xylene ArParaSub == 1");

    /* Chebyshev GFT non-negative & bounded */
    double g_sum = get_desc(hea, "GFT_Low_LogP") + get_desc(hea, "GFT_Mid_LogP") + get_desc(hea, "GFT_High_LogP");
    CHECK(g_sum > 0.0 && g_sum <= 1.0 + 1e-9, "Chebyshev GFT energy bounded in (0, 1]");

    molecule_free(acoh); molecule_free(tfa); molecule_free(etnh2); molecule_free(aniline);
    molecule_free(gly); molecule_free(hexane); molecule_free(cychex); molecule_free(benzene);
    molecule_free(glucose); molecule_free(uracil); molecule_free(bpm); molecule_free(tol_m);
    molecule_free(hea); molecule_free(oxyl); molecule_free(mxyl); molecule_free(pxyl);

    /* 2. Atom-order, Kekule, and Explicit-H invariance across ALL 551 descriptors */
    check_invariance_pair("AtomOrder Aspirin",
        "CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(C)=O", names, nd, 1e-7);
    check_invariance_pair("AtomOrder Ibuprofen",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "O=C(O)C(C)c1ccc(CC(C)C)cc1", names, nd, 1e-7);
    check_invariance_pair("AtomOrder Piperazine (symmetric)",
        "C1CNCCN1", "N1CCNCC1", names, nd, 1e-7);
    check_invariance_pair("AtomOrder Benzene (degenerate MDS)",
        "c1ccccc1", "C1=CC=CC=C1", names, nd, 1e-7);
    check_invariance_pair("AtomOrder Adamantane (3-fold degenerate MDS)",
        "C1C2CC3CC1CC(C2)C3", "C12CC3CC(C1)CC(C2)C3", names, nd, 1e-7);
    check_invariance_pair("AtomOrder 5-Iodouracil",
        "c1c(c(=O)[nH]c(=O)[nH]1)I", "Ic1c[nH]c(=O)[nH]c1=O", names, nd, 1e-7);
    check_invariance_pair("AtomOrder BACE-like inhibitor",
        "Fc1cc(F)cc(C[C@H](NC(=O)c2ccccc2)[C@H](O)C[NH2+]C2CC2)c1",
        "C1CC1[NH2+]C[C@@H](O)[C@@H](Cc1cc(F)cc(F)c1)NC(=O)c1ccccc1", names, nd, 1e-7);
    check_invariance_pair("AtomOrder Disconnected salt",
        "CCN.O=C(O)c1ccccc1", "O=C(O)c1ccccc1.NCC", names, nd, 1e-7);
    check_invariance_pair("Kekule Indole",
        "c1ccc2[nH]ccc2c1", "C1=CC=C2C(=C1)C=CN2", names, nd, 1e-7);
    check_invariance_pair("Kekule Pyridine",
        "c1ccncc1", "C1=CC=NC=C1", names, nd, 1e-7);
    check_invariance_pair("ExplicitH Ethanol",
        "CCO", "[H]OC([H])([H])C([H])([H])[H]", names, nd, 1e-7);
    check_invariance_pair("ExplicitH AceticAcid",
        "CC(=O)O", "[H]OC(=O)C([H])([H])[H]", names, nd, 1e-7);
    check_invariance_pair("ExplicitH Phenol",
        "Oc1ccccc1", "[H]Oc1c([H])c([H])c([H])c([H])c1[H]", names, nd, 1e-7);

    /* 3. Batch vs Solo consistency across diverse molecules */
    const char* batch_mols[] = {
        "C", "[Na+]", "O", "CCN.Cl",
        "CC(=O)Oc1ccccc1C(=O)O",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "CC(C)NCC(O)COc1cccc2ccccc12",
        "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1",
        "C1CCCCCCCCCCCCCCC1"
    };
    for (size_t k = 0; k < sizeof(batch_mols) / sizeof(*batch_mols); k++) {
        molecule_t* m = parse_mol(batch_mols[k]);
        CHECK(m != NULL, batch_mols[k]);
        if (!m) continue;
        descriptor_value_t vb[600];
        CHECK(descriptors_compute_batch(m, names, nd, vb) == CCHEM_OK, "batch ok");
        int bad = 0;
        for (int i = 0; i < nd; i++) {
            descriptor_value_t vs;
            vs.d = 0.0;
            cchem_status_t st = descriptor_compute(m, names[i], &vs);
            if (st != CCHEM_OK || !isfinite(vb[i].d) || !isfinite(vs.d) ||
                fabs(vb[i].d - vs.d) > 1e-12 * (1.0 + fabs(vb[i].d))) {
                bad++;
            }
        }
        CHECK(bad == 0, "batch == solo exact & finite");
        molecule_free(m);
    }

    /* 4. Giant molecule heap fallback (n = 150 > QORIG_STACK_ATOMS=128) */
    {
        char big[320];
        int p = 0;
        for (int i = 0; i < 150; i++) {
            if (i % 15 == 5) big[p++] = 'N';
            else if (i % 15 == 10) big[p++] = 'O';
            else big[p++] = 'C';
        }
        big[p] = '\0';
        molecule_t* mbig = parse_mol(big);
        CHECK(mbig != NULL && mbig->num_atoms == 150, "Giant n=150 parsed");
        if (mbig) {
            descriptor_value_t vb[600];
            CHECK(descriptors_compute_batch(mbig, names, nd, vb) == CCHEM_OK, "Giant n=150 batch ok");
            int bad = 0;
            for (int i = 0; i < nd; i++) if (!isfinite(vb[i].d)) bad++;
            CHECK(bad == 0, "Giant n=150 all 551 finite");
            CHECK(vb[0].d >= 0.0, "Giant n=150 valid pKa");
            molecule_free(mbig);
        }
    }

    descriptors_cleanup();
    printf("test_qsar_orig: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}

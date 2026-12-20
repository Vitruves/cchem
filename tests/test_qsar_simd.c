/* Unit tests for SIMD NEON-native universal QSAR descriptors (qsar_simd.c). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg) do { \
    if (cond) { g_pass++; } \
    else { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, msg); g_fail++; } \
} while (0)

#define CHECK_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b); \
    if (isfinite(_a) && isfinite(_b) && fabs(_a - _b) <= (tol)) { g_pass++; } \
    else { \
        fprintf(stderr, "FAIL [%s:%d]: %s (got %.12g, expected %.12g, diff %.3e)\n", \
                __FILE__, __LINE__, msg, _a, _b, fabs(_a - _b)); \
        g_fail++; \
    } \
} while (0)

static const char* ALL_NAMES[64] = {
    "RDF2D_u_15", "RDF2D_u_25", "RDF2D_u_35", "RDF2D_u_45", "RDF2D_u_55",
    "RDF2D_q_15", "RDF2D_q_25", "RDF2D_q_35", "RDF2D_q_45", "RDF2D_q_55",
    "RDF2D_l_15", "RDF2D_l_25", "RDF2D_l_35", "RDF2D_l_45", "RDF2D_l_55",
    "RDF2D_p_15", "RDF2D_p_25", "RDF2D_p_35", "RDF2D_p_45", "RDF2D_p_55",
    "CrossCorr_LP_1", "CrossCorr_LP_2", "CrossCorr_LP_3", "CrossCorr_LP_46",
    "CrossCorr_QP_1", "CrossCorr_QP_2", "CrossCorr_QP_3", "CrossCorr_QP_46",
    "CrossCorr_QL_1", "CrossCorr_QL_2", "CrossCorr_QL_3", "CrossCorr_QL_46",
    "CrossCorr_ES_1", "CrossCorr_ES_2", "CrossCorr_ES_3", "CrossCorr_ES_46",
    "FieldDirichlet_Q", "FieldDirichlet_LogP", "FieldDirichlet_EState", "FieldDirichlet_EN",
    "DiffRetain2_Q", "DiffRetain2_LogP", "DiffRetain2_EState", "DiffRetain2_EN",
    "DiffRetain4_Q", "DiffRetain4_LogP", "DiffRetain4_EState", "DiffRetain4_EN",
    "WaveletBand_Q", "WaveletBand_LogP", "WaveletBand_EState", "WaveletBand_EN",
    "TopoCoulomb_Total", "TopoCoulomb_Attr", "TopoCoulomb_Repul", "TopoYukawa_Energy",
    "TopoChargeSpan", "TopoDipoleMoment", "TopoLipophilicMoment", "TopoPolarMoment",
    "TopoLondon_Disp", "TopoHarary_Charge", "TopoHarary_LogP", "TopoDebye_Ind"
};

static molecule_t* parse_mol(const char* smi) {
    char err[256] = {0};
    molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
    if (!mol) fprintf(stderr, "Parse error on %s: %s\n", smi, err);
    return mol;
}

static double get_desc(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    cchem_status_t st = descriptor_compute(mol, name, &v);
    CHECK(st == CCHEM_OK, name);
    return v.d;
}

static void test_analytical_exact(void) {
    /* 1. Ethane (CC): 1 heavy pair at d = 1, identical carbons */
    molecule_t* ethane = parse_mol("CC");
    CHECK(ethane != NULL, "parse ethane");
    CHECK_NEAR(get_desc(ethane, "RDF2D_u_15"), exp(-0.5),  1e-12, "ethane RDF2D_u_15");
    CHECK_NEAR(get_desc(ethane, "RDF2D_u_25"), exp(-4.5),  1e-12, "ethane RDF2D_u_25");
    CHECK_NEAR(get_desc(ethane, "RDF2D_u_35"), exp(-12.5), 1e-12, "ethane RDF2D_u_35");
    /* In Gasteiger PEOE, each CH3 carbon carries identical negative partial charge
     * from its 3 H atoms -> zero attractive Coulomb, positive repulsive C-C Coulomb,
     * zero dipole moment, and zero charge gradient/Dirichlet energy. */
    CHECK_NEAR(get_desc(ethane, "TopoCoulomb_Attr"),  0.0, 1e-12, "ethane Coulomb Attr 0");
    CHECK(get_desc(ethane, "TopoCoulomb_Repul") > 0.0, "ethane Coulomb Repul > 0");
    CHECK_NEAR(get_desc(ethane, "TopoCoulomb_Total"), get_desc(ethane, "TopoCoulomb_Repul"),
               1e-12, "ethane Coulomb Total == Repul");
    CHECK_NEAR(get_desc(ethane, "TopoHarary_Charge"), 0.0, 1e-12, "ethane Harary_Charge 0");
    CHECK_NEAR(get_desc(ethane, "TopoDipoleMoment"),  0.0, 1e-12, "ethane dipole 0");
    CHECK_NEAR(get_desc(ethane, "TopoPolarMoment"),   0.0, 1e-12, "ethane polar moment 0");
    CHECK_NEAR(get_desc(ethane, "FieldDirichlet_Q"),  0.0, 1e-12, "ethane Dirichlet_Q 0");
    CHECK_NEAR(get_desc(ethane, "FieldDirichlet_EN"), 0.0, 1e-12, "ethane Dirichlet_EN 0");
    CHECK_NEAR(get_desc(ethane, "CrossCorr_LP_1"),    0.0, 1e-12, "ethane CrossCorr_LP_1 0");
    molecule_free(ethane);

    /* 2. Methanol (CO): 2-node heteronuclear graph -> exact P=[[0,1],[1,0]] eigenstructure */
    molecule_t* meoh = parse_mol("CO");
    CHECK(meoh != NULL, "parse methanol");
    CHECK_NEAR(get_desc(meoh, "FieldDirichlet_Q"),      2.0, 1e-12, "MeOH Dirichlet_Q == 2");
    CHECK_NEAR(get_desc(meoh, "FieldDirichlet_LogP"),   2.0, 1e-12, "MeOH Dirichlet_LogP == 2");
    CHECK_NEAR(get_desc(meoh, "FieldDirichlet_EState"), 2.0, 1e-12, "MeOH Dirichlet_EState == 2");
    CHECK_NEAR(get_desc(meoh, "FieldDirichlet_EN"),     2.0, 1e-12, "MeOH Dirichlet_EN == 2");
    CHECK_NEAR(get_desc(meoh, "DiffRetain2_Q"),         1.0, 1e-12, "MeOH DiffRetain2_Q == 1");
    CHECK_NEAR(get_desc(meoh, "DiffRetain4_Q"),         1.0, 1e-12, "MeOH DiffRetain4_Q == 1");
    CHECK_NEAR(get_desc(meoh, "WaveletBand_Q"),         0.0, 1e-12, "MeOH WaveletBand_Q == 0");
    CHECK_NEAR(get_desc(meoh, "WaveletBand_EN"),        0.0, 1e-12, "MeOH WaveletBand_EN == 0");
    CHECK_NEAR(get_desc(meoh, "TopoChargeSpan"),        1.0, 1e-12, "MeOH ChargeSpan == 1");
    CHECK(get_desc(meoh, "TopoCoulomb_Total") < 0.0, "MeOH opposite charges -> negative Coulomb");
    CHECK(get_desc(meoh, "TopoDipoleMoment")  > 0.0, "MeOH dipole > 0");
    CHECK(get_desc(meoh, "TopoPolarMoment")   > 0.0, "MeOH polar moment > 0");
    molecule_free(meoh);

    /* 3. Benzene: 6 pairs @ d=1, 6 pairs @ d=2, 3 pairs @ d=3 */
    molecule_t* benz = parse_mol("c1ccccc1");
    CHECK(benz != NULL, "parse benzene");
    double exp_u15 = 12.0 * exp(-0.5) + 3.0 * exp(-4.5);
    double exp_u25 = 9.0  * exp(-0.5) + 6.0 * exp(-4.5);
    CHECK_NEAR(get_desc(benz, "RDF2D_u_15"), exp_u15, 1e-11, "benzene RDF2D_u_15");
    CHECK_NEAR(get_desc(benz, "RDF2D_u_25"), exp_u25, 1e-11, "benzene RDF2D_u_25");
    CHECK_NEAR(get_desc(benz, "TopoLipophilicMoment"), 0.0, 1e-12, "benzene lipophilic moment 0");
    CHECK_NEAR(get_desc(benz, "TopoPolarMoment"),      0.0, 1e-12, "benzene polar moment 0");
    molecule_free(benz);
}

static void test_chemical_monotonicity_and_bounds(void) {
    const char* drugs[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "CC(=O)Oc1ccccc1C(=O)O",
        "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21",
        "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O",
        "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "[NH3+]CC(=O)[O-]",
        "C1C2CC3CC1CC(C2)C3"
    };
    for (size_t m = 0; m < sizeof(drugs) / sizeof(drugs[0]); m++) {
        molecule_t* mol = parse_mol(drugs[m]);
        CHECK(mol != NULL, drugs[m]);
        descriptor_value_t batch[64], solo[64];
        CHECK(descriptors_compute_batch(mol, ALL_NAMES, 64, batch) == CCHEM_OK, "batch ok");
        for (int i = 0; i < 64; i++) {
            CHECK(isfinite(batch[i].d), ALL_NAMES[i]);
            CHECK(descriptor_compute(mol, ALL_NAMES[i], &solo[i]) == CCHEM_OK, "solo ok");
            CHECK_NEAR(batch[i].d, solo[i].d, 1e-12, "batch vs solo exact");
        }
        /* Exact algebraic identity: Total == Repul - Attr */
        CHECK_NEAR(batch[52].d, batch[54].d - batch[53].d, 1e-12, "Coulomb Total == Repul - Attr");
        CHECK(batch[53].d >= 0.0 && batch[54].d >= 0.0, "Coulomb Attr/Repul >= 0");
        CHECK(batch[56].d >= 0.0 && batch[57].d >= 0.0, "ChargeSpan/Dipole >= 0");
        CHECK(batch[58].d >= 0.0 && batch[59].d >= 0.0, "Moments >= 0");
        CHECK(batch[60].d >= 0.0 && batch[61].d >= 0.0 && batch[62].d >= 0.0 && batch[63].d >= 0.0,
              "London/Harary/Debye >= 0");
        for (int c = 0; c < 4; c++) {
            CHECK(batch[36 + c].d >= 0.0, "FieldDirichlet >= 0");
            CHECK(batch[40 + c].d >= 0.0 && batch[40 + c].d <= 1.0 + 1e-11, "DiffRetain2 in [0,1]");
            CHECK(batch[44 + c].d >= 0.0 && batch[44 + c].d <= 1.0 + 1e-11, "DiffRetain4 in [0,1]");
            CHECK(batch[48 + c].d >= 0.0 && batch[48 + c].d <= 2.0 + 1e-11, "WaveletBand in [0,2]");
        }
        molecule_free(mol);
    }

    /* Amphiphilic surfactant (decanoic acid) vs alternating polyether (triethylene glycol)
     * vs pure alkane (undecane) */
    molecule_t* dec_acid = parse_mol("CCCCCCCCCC(=O)O");
    molecule_t* peg3     = parse_mol("OCCOCCOCCO");
    molecule_t* undecane = parse_mol("CCCCCCCCCCC");
    molecule_t* butane   = parse_mol("CCCC");

    /* Domain segregation: coherent lipophilic tail + polar head has LOWER Dirichlet roughness
     * in LogP than an alternating C-C-O-C-C-O chain! */
    CHECK(get_desc(dec_acid, "FieldDirichlet_LogP") < get_desc(peg3, "FieldDirichlet_LogP"),
          "surfactant has lower LogP Dirichlet energy than alternating PEG");
    /* Amphiphilic polar/lipophilic moment >> pure alkane */
    CHECK(get_desc(dec_acid, "TopoPolarMoment") > get_desc(undecane, "TopoPolarMoment") + 5.0,
          "decanoic acid polar moment > undecane");
    CHECK(get_desc(dec_acid, "TopoLipophilicMoment") > get_desc(undecane, "TopoLipophilicMoment"),
          "decanoic acid lipophilic moment > undecane");
    CHECK(get_desc(dec_acid, "TopoDebye_Ind") > get_desc(undecane, "TopoDebye_Ind"),
          "decanoic acid Debye induction > undecane");
    /* Longer chain -> higher long-range RDF & London dispersion */
    CHECK(get_desc(undecane, "RDF2D_u_55") > get_desc(butane, "RDF2D_u_55"),
          "undecane RDF2D_u_55 > butane");
    CHECK(get_desc(undecane, "TopoLondon_Disp") > get_desc(butane, "TopoLondon_Disp"),
          "undecane London dispersion > butane");

    molecule_free(dec_acid);
    molecule_free(peg3);
    molecule_free(undecane);
    molecule_free(butane);
}

static void test_invariance(void) {
    const char* pairs[][2] = {
        /* Atom permutation */
        {"CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(C)=O"},
        /* Kekule vs aromatic */
        {"c1ccc2c(c1)ccc(=O)o2", "O=C1C=CC2=CC=CC=C2O1"},
        /* Explicit H vs implicit H */
        {"CC(N)C(=O)O", "[H]OC(=O)C([H])(C([H])([H])[H])N([H])[H]"},
        /* Complex drug permutation */
        {"Cn1cnc2c1c(=O)n(c(=O)n2C)C", "O=c1c2c(ncn2C)n(C)c(=O)n1C"}
    };
    for (size_t p = 0; p < sizeof(pairs) / sizeof(pairs[0]); p++) {
        molecule_t* a = parse_mol(pairs[p][0]);
        molecule_t* b = parse_mol(pairs[p][1]);
        CHECK(a && b, "parse invariance pair");
        descriptor_value_t va[64], vb[64];
        CHECK(descriptors_compute_batch(a, ALL_NAMES, 64, va) == CCHEM_OK, "inv batch a");
        CHECK(descriptors_compute_batch(b, ALL_NAMES, 64, vb) == CCHEM_OK, "inv batch b");
        for (int i = 0; i < 64; i++) {
            double tol = 1e-10 * fmax(1.0, fabs(va[i].d));
            CHECK_NEAR(va[i].d, vb[i].d, tol, ALL_NAMES[i]);
        }
        molecule_free(a);
        molecule_free(b);
    }
}

static void test_edge_and_large_heap_cases(void) {
    /* Single heavy atom */
    molecule_t* methane = parse_mol("C");
    descriptor_value_t v[64];
    CHECK(descriptors_compute_batch(methane, ALL_NAMES, 64, v) == CCHEM_OK, "methane ok");
    for (int i = 0; i < 64; i++) CHECK_NEAR(v[i].d, 0.0, 1e-12, "methane all 0");
    molecule_free(methane);

    /* Disconnected salt: [Na+] should not create fake pairs with acetate */
    molecule_t* ac     = parse_mol("CC(=O)[O-]");
    molecule_t* ac_na  = parse_mol("CC(=O)[O-].[Na+]");
    CHECK_NEAR(get_desc(ac, "RDF2D_u_15"), get_desc(ac_na, "RDF2D_u_15"), 1e-12,
               "disconnected salt preserves RDF2D_u_15");
    CHECK_NEAR(get_desc(ac, "TopoCoulomb_Total"), get_desc(ac_na, "TopoCoulomb_Total"), 1e-12,
               "disconnected salt preserves Coulomb");
    molecule_free(ac);
    molecule_free(ac_na);

    /* Giant molecule (145 heavy atoms: exercises heap buffer + d >= 128 path) */
    char giant[256];
    for (int i = 0; i < 142; i++) giant[i] = 'C';
    strcpy(giant + 142, "(=O)O");
    molecule_t* big = parse_mol(giant);
    CHECK(big != NULL, "parse 145-atom fatty acid");
    CHECK(descriptors_compute_batch(big, ALL_NAMES, 64, v) == CCHEM_OK, "145-atom batch ok");
    for (int i = 0; i < 64; i++) CHECK(isfinite(v[i].d), ALL_NAMES[i]);
    CHECK(v[57].d > 0.0 && v[60].d > 0.0, "145-atom dipole & London > 0");
    molecule_free(big);
}

int main(void) {
    descriptors_init();
    for (int i = 0; i < 64; i++) {
        CHECK(descriptor_get(ALL_NAMES[i]) != NULL, ALL_NAMES[i]);
    }
    test_analytical_exact();
    test_chemical_monotonicity_and_bounds();
    test_invariance();
    test_edge_and_large_heap_cases();

    printf("test_qsar_simd: %d/%d assertions passed\n", g_pass, g_pass + g_fail);
    return g_fail == 0 ? 0 : 1;
}

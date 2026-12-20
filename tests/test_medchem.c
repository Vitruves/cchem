#include "cchem/cchem.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, msg); \
        return 1; \
    } \
    tests_passed++; \
} while (0)

#define ASSERT_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b), _t = (tol); \
    tests_run++; \
    if (!isfinite(_a) || fabs(_a - _b) > _t) { \
        fprintf(stderr, "FAIL [%s:%d]: %s (got %.6f, expected %.6f +/- %.6f)\n", \
                __FILE__, __LINE__, msg, _a, _b, _t); \
        return 1; \
    } \
    tests_passed++; \
} while (0)

static const char* MEDCHEM_NAMES[] = {
    "QED",
    "QED_Unweighted",
    "QED_Max",
    "VeberViolations",
    "EganPass",
    "GhoseViolations",
    "MueggeViolations",
    "Ro3Violations",
    "Ro3ExtViolations",
    "Pfizer375Warning",
    "GSK4400Pass",
    "GoldenTrianglePass",
    "BeyondRo5",
    "CNS_MPO_Wager",
    "BBB_LogBB_Clark",
    "PgpEffluxRuleOf4",
    "PFI",
    "ESOL_LogS",
    "MCE18",
    "ZwitterionFlag",
    "CationicAmphiphileRisk",
    "MedChemAlertCount",
    "MichaelAcceptorCount",
    "MetabolicSoftSpotCount",
};

static const int NUM_MEDCHEM = (int)(sizeof(MEDCHEM_NAMES) / sizeof(MEDCHEM_NAMES[0]));

static molecule_t* parse_mol(const char* smiles) {
    molecule_t* mol = molecule_create();
    if (!mol) return NULL;
    char err[256] = {0};
    if (smiles_to_molecule_reuse(mol, smiles, err, sizeof(err)) != CCHEM_OK) {
        fprintf(stderr, "SMILES parse failed for '%s': %s\n", smiles, err);
        molecule_free(mol);
        return NULL;
    }
    return mol;
}

static double get_double(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    cchem_status_t st = descriptor_compute(mol, name, &v);
    if (st != CCHEM_OK) {
        fprintf(stderr, "descriptor_compute(%s) failed: %d\n", name, st);
        return NAN;
    }
    return v.d;
}

static int get_int(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    cchem_status_t st = descriptor_compute(mol, name, &v);
    if (st != CCHEM_OK) {
        fprintf(stderr, "descriptor_compute(%s) failed: %d\n", name, st);
        return -999999;
    }
    return v.i;
}

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_MEDCHEM; i++) {
        const descriptor_def_t* def = descriptor_get(MEDCHEM_NAMES[i]);
        ASSERT(def != NULL, MEDCHEM_NAMES[i]);
    }

    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule created");

    descriptor_value_t vals[24];
    cchem_status_t st = descriptors_compute_batch(empty, MEDCHEM_NAMES, NUM_MEDCHEM, vals);
    ASSERT(st == CCHEM_OK, "batch on empty molecule succeeds");
    for (int i = 0; i < NUM_MEDCHEM; i++) {
        const descriptor_def_t* def = descriptor_get(MEDCHEM_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            ASSERT(isfinite(vals[i].d), "empty double descriptor is finite");
        }
    }
    ASSERT_NEAR(get_double(empty, "QED"), 0.0, 1e-12, "empty QED is 0");
    ASSERT(get_int(empty, "MedChemAlertCount") == 0, "empty alerts == 0");
    ASSERT(get_int(empty, "MichaelAcceptorCount") == 0, "empty michael == 0");
    ASSERT(get_int(empty, "MetabolicSoftSpotCount") == 0, "empty soft spots == 0");
    molecule_free(empty);
    return 0;
}

static int test_caffeine_and_ibuprofen(void) {
    /* Caffeine */
    molecule_t* caf = parse_mol("Cn1cnc2c1c(=O)n(c(=O)n2C)C");
    ASSERT(caf != NULL, "parse caffeine");

    double qed_caf = get_double(caf, "QED");
    double qed_u_caf = get_double(caf, "QED_Unweighted");
    double qed_m_caf = get_double(caf, "QED_Max");
    ASSERT_NEAR(qed_caf, 0.5384628262372215, 1e-10, "caffeine QED");
    ASSERT_NEAR(qed_u_caf, 0.5932138843113357, 1e-10, "caffeine QED_Unweighted");
    ASSERT_NEAR(qed_m_caf, 0.5580069735809716, 1e-10, "caffeine QED_Max");
    ASSERT(get_int(caf, "VeberViolations") == 0, "caffeine Veber == 0");
    ASSERT(get_int(caf, "EganPass") == 1, "caffeine EganPass == 1");
    ASSERT(get_int(caf, "GhoseViolations") == 1, "caffeine Ghose == 1");
    ASSERT(get_int(caf, "GSK4400Pass") == 1, "caffeine GSK4400Pass == 1");
    ASSERT(get_int(caf, "Pfizer375Warning") == 0, "caffeine Pfizer375 == 0");
    ASSERT(get_int(caf, "BeyondRo5") == 0, "caffeine BeyondRo5 == 0");
    ASSERT(get_int(caf, "MedChemAlertCount") == 0, "caffeine 0 alerts");
    ASSERT(get_int(caf, "MichaelAcceptorCount") == 0, "caffeine 0 Michael acceptors");
    ASSERT(get_int(caf, "PgpEffluxRuleOf4") == 0, "caffeine Pgp 0 (N+O=6 indeterminate)");
    ASSERT(get_double(caf, "CNS_MPO_Wager") >= 4.5, "caffeine CNS MPO >= 4.5");
    ASSERT(get_int(caf, "ZwitterionFlag") == 0, "caffeine not zwitterion");
    ASSERT(get_int(caf, "CationicAmphiphileRisk") == 0, "caffeine not CAD");
    ASSERT(get_int(caf, "MetabolicSoftSpotCount") >= 3, "caffeine 3 N-methyl soft spots");
    molecule_free(caf);

    /* Ibuprofen */
    molecule_t* ibu = parse_mol("CC(C)Cc1ccc(C(C)C(=O)O)cc1");
    ASSERT(ibu != NULL, "parse ibuprofen");

    double qed_ibu = get_double(ibu, "QED");
    ASSERT_NEAR(qed_ibu, 0.8215995486924976, 1e-10, "ibuprofen QED");
    ASSERT_NEAR(get_double(ibu, "QED_Unweighted"), 0.8514261462396133, 1e-10, "ibuprofen QED_Unweighted");
    ASSERT_NEAR(get_double(ibu, "QED_Max"), 0.8176682664558756, 1e-10, "ibuprofen QED_Max");
    ASSERT(get_int(ibu, "VeberViolations") == 0, "ibuprofen Veber == 0");
    ASSERT(get_int(ibu, "EganPass") == 1, "ibuprofen EganPass == 1");
    ASSERT(get_int(ibu, "GhoseViolations") == 0, "ibuprofen Ghose == 0");
    ASSERT(get_int(ibu, "MueggeViolations") == 0, "ibuprofen Muegge == 0");
    ASSERT(get_int(ibu, "GSK4400Pass") == 1, "ibuprofen GSK4400Pass == 1");
    ASSERT(get_int(ibu, "GoldenTrianglePass") == 1, "ibuprofen GoldenTrianglePass == 1");
    ASSERT(get_int(ibu, "MedChemAlertCount") == 0, "ibuprofen 0 alerts");
    double pfi_ibu = get_double(ibu, "PFI");
    ASSERT(pfi_ibu > 3.5 && pfi_ibu < 5.0, "ibuprofen PFI ~4.07");
    double esol_ibu = get_double(ibu, "ESOL_LogS");
    ASSERT(esol_ibu > -4.5 && esol_ibu < -2.5, "ibuprofen ESOL_LogS ~ -3.4");
    double mce18_ibu = get_double(ibu, "MCE18");
    ASSERT(mce18_ibu > 10.0 && mce18_ibu < 30.0, "ibuprofen MCE18 > 10");
    ASSERT(get_int(ibu, "MetabolicSoftSpotCount") >= 2, "ibuprofen benzylic + methine soft spots");
    molecule_free(ibu);

    /* Aspirin */
    molecule_t* asp = parse_mol("CC(=O)Oc1ccccc1C(=O)O");
    ASSERT(asp != NULL, "parse aspirin");
    double qed_asp = get_double(asp, "QED");
    /* QED matches both ester patterns (RDKit queries 52 and 104).
     * The separate medicinal chemistry filter has one ester class. */
    ASSERT_NEAR(qed_asp, 0.5501217966938848, 1e-10, "aspirin QED");
    ASSERT_NEAR(get_double(asp, "QED_Unweighted"), 0.6734029196324833, 1e-10, "aspirin QED_Unweighted");
    ASSERT_NEAR(get_double(asp, "QED_Max"), 0.49146289874883387, 1e-10, "aspirin QED_Max");
    ASSERT(get_int(asp, "MedChemAlertCount") == 1, "aspirin phenolic ester alert");
    ASSERT(get_int(asp, "VeberViolations") == 0, "aspirin Veber == 0");
    molecule_free(asp);

    return 0;
}

static int test_cns_cad_zwitterion_fragments_bro5(void) {
    /* Diazepam: classic CNS drug */
    molecule_t* dzp = parse_mol("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21");
    ASSERT(dzp != NULL, "parse diazepam");
    ASSERT(get_double(dzp, "CNS_MPO_Wager") >= 4.0, "diazepam high CNS MPO");
    ASSERT(get_double(dzp, "BBB_LogBB_Clark") > 0.0, "diazepam positive LogBB");
    ASSERT(get_int(dzp, "PgpEffluxRuleOf4") == -1, "diazepam Pgp -1 (N+O=3, MW<400)");
    ASSERT(get_int(dzp, "MedChemAlertCount") == 0, "diazepam 0 alerts");
    molecule_free(dzp);

    /* Chlorpromazine: cationic amphiphilic drug (CAD) + Pfizer 3/75 */
    molecule_t* cpz = parse_mol("CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21");
    ASSERT(cpz != NULL, "parse chlorpromazine");
    ASSERT(get_int(cpz, "CationicAmphiphileRisk") == 1, "chlorpromazine CAD risk == 1");
    ASSERT(get_int(cpz, "Pfizer375Warning") == 1, "chlorpromazine Pfizer 3/75 warning == 1");
    ASSERT(get_int(cpz, "ZwitterionFlag") == 0, "chlorpromazine not zwitterion");
    molecule_free(cpz);

    /* Glycine & Ciprofloxacin: zwitterions */
    molecule_t* gly = parse_mol("NCC(=O)O");
    ASSERT(gly != NULL, "parse glycine");
    ASSERT(get_int(gly, "ZwitterionFlag") == 1, "glycine zwitterion == 1");
    ASSERT(get_int(gly, "CationicAmphiphileRisk") == 0, "glycine not CAD");
    molecule_free(gly);

    molecule_t* cip = parse_mol("O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O");
    ASSERT(cip != NULL, "parse ciprofloxacin");
    ASSERT(get_int(cip, "ZwitterionFlag") == 1, "ciprofloxacin zwitterion == 1");
    ASSERT(get_int(cip, "CationicAmphiphileRisk") == 0, "ciprofloxacin not CAD");
    molecule_free(cip);

    /* Fragment (2-methylpyridine): passes Astex Ro3 & extended Ro3 */
    molecule_t* frag = parse_mol("Cc1cccnc1");
    ASSERT(frag != NULL, "parse 2-methylpyridine");
    ASSERT(get_int(frag, "Ro3Violations") == 0, "fragment Ro3 == 0");
    ASSERT(get_int(frag, "Ro3ExtViolations") == 0, "fragment Ro3Ext == 0");
    molecule_free(frag);

    /* Atorvastatin: bRo5 oral drug (MW ~558.6) */
    molecule_t* ator = parse_mol(
        "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CCC(O)CC(O)CC(=O)O");
    ASSERT(ator != NULL, "parse atorvastatin");
    ASSERT(get_int(ator, "BeyondRo5") == 1, "atorvastatin BeyondRo5 == 1");
    ASSERT(get_int(ator, "GSK4400Pass") == 0, "atorvastatin GSK4400Pass == 0");
    ASSERT(get_int(ator, "GoldenTrianglePass") == 0, "atorvastatin GoldenTrianglePass == 0");
    molecule_free(ator);

    /* High-MW neutral polar peptide: P-gp Rule of 4 substrate (+1) */
    molecule_t* big_polar = parse_mol(
        "COC(=O)CC(O)CC(O)C(=O)NC(CC(=O)NC)C(=O)NC(CC(=O)NC)C(=O)Nc1ccccc1");
    ASSERT(big_polar != NULL, "parse big polar peptide");
    ASSERT(get_int(big_polar, "PgpEffluxRuleOf4") == 1, "big polar peptide Pgp == +1");
    ASSERT(get_int(big_polar, "VeberViolations") >= 1, "big polar peptide Veber >= 1");
    molecule_free(big_polar);

    return 0;
}

static int test_structural_alerts_and_electrophiles(void) {
    struct {
        const char* name;
        const char* smiles;
        int min_alerts;
        int min_michael;
    } cases[] = {
        {"acrylamide", "C=CC(=O)NC", 1, 1},
        {"vinyl_sulfone", "C=CS(=O)(=O)C", 1, 1},
        {"benzoquinone", "O=C1C=CC(=O)C=C1", 1, 2},
        {"epoxide", "C1CO1", 1, 0},
        {"acyl_chloride", "CC(=O)Cl", 1, 0},
        {"acetaldehyde", "CC=O", 1, 0},
        {"catechol", "Oc1ccccc1O", 1, 0},
        {"rhodanine", "O=C1CSC(=S)N1", 1, 0},
        {"nitrobenzene", "O=[N+]([O-])c1ccccc1", 1, 0},
        {"aniline", "Nc1ccccc1", 1, 0},
        {"hydrazine", "NNc1ccccc1", 1, 0},
        {"alkyl_bromide", "CCCBr", 1, 0},
        {"peroxide", "COOC", 1, 0},
        {"disulfide", "CSSC", 1, 0},
        {"thiol", "CCS", 1, 0},
        {"clean_amide", "CC(=O)NCc1ccccc1", 0, 0},
    };
    int n = (int)(sizeof(cases) / sizeof(cases[0]));
    for (int i = 0; i < n; i++) {
        molecule_t* mol = parse_mol(cases[i].smiles);
        ASSERT(mol != NULL, cases[i].name);
        int alerts = get_int(mol, "MedChemAlertCount");
        int mich = get_int(mol, "MichaelAcceptorCount");
        if (cases[i].min_alerts == 0) {
            ASSERT(alerts == 0, cases[i].name);
        } else {
            ASSERT(alerts >= cases[i].min_alerts, cases[i].name);
        }
        if (cases[i].min_michael == 0) {
            ASSERT(mich == 0, cases[i].name);
        } else {
            ASSERT(mich >= cases[i].min_michael, cases[i].name);
        }
        molecule_free(mol);
    }
    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* test_smiles[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21",
        "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21",
        "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O",
    };
    int n_mols = (int)(sizeof(test_smiles) / sizeof(test_smiles[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names != NULL && all_vals != NULL, "alloc all_names/all_vals");

    for (int m = 0; m < n_mols; m++) {
        molecule_t* mol = parse_mol(test_smiles[m]);
        ASSERT(mol != NULL, "parse test mol for batch check");

        descriptor_value_t batch_vals[24];
        ASSERT(descriptors_compute_batch(mol, MEDCHEM_NAMES, NUM_MEDCHEM, batch_vals) == CCHEM_OK,
               "batch compute succeeds");

        /* Reverse order batch to verify lazy LogD metric caching works regardless of order */
        const char* rev_names[24];
        for (int i = 0; i < NUM_MEDCHEM; i++) {
            rev_names[i] = MEDCHEM_NAMES[NUM_MEDCHEM - 1 - i];
        }
        descriptor_value_t rev_vals[24];
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_MEDCHEM, rev_vals) == CCHEM_OK,
               "reverse batch compute succeeds");

        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_MEDCHEM, "compute_all succeeds");

        for (int i = 0; i < NUM_MEDCHEM; i++) {
            const descriptor_def_t* def = descriptor_get(MEDCHEM_NAMES[i]);
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, MEDCHEM_NAMES[i], &single) == CCHEM_OK,
                   "single compute succeeds");

            descriptor_value_t rev = rev_vals[NUM_MEDCHEM - 1 - i];
            const descriptor_value_t* from_all = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], MEDCHEM_NAMES[i]) == 0) {
                    from_all = &all_vals[k];
                    break;
                }
            }
            ASSERT(from_all != NULL, "descriptor present in compute_all");

            if (def->value_type == DESC_VALUE_DOUBLE) {
                ASSERT_NEAR(batch_vals[i].d, single.d, 1e-12, "batch == single double");
                ASSERT_NEAR(rev.d, single.d, 1e-12, "rev batch == single double");
                ASSERT_NEAR(from_all->d, single.d, 1e-12, "all == single double");
            } else {
                ASSERT(batch_vals[i].i == single.i, "batch == single int");
                ASSERT(rev.i == single.i, "rev batch == single int");
                ASSERT(from_all->i == single.i, "all == single int");
            }
        }

        molecule_free(mol);
    }

    free(all_names);
    free(all_vals);
    return 0;
}

int main(void) {
    descriptors_init();

    int rc = 0;
    if (test_registry_and_empty() != 0) rc = 1;
    if (rc == 0 && test_caffeine_and_ibuprofen() != 0) rc = 1;
    if (rc == 0 && test_cns_cad_zwitterion_fragments_bro5() != 0) rc = 1;
    if (rc == 0 && test_structural_alerts_and_electrophiles() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;

    descriptors_cleanup();
    if (rc == 0) {
        printf("test_medchem: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}

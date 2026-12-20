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

static const char* ADME_NAMES[] = {
    "IMHB_5RingCount",
    "IMHB_6RingCount",
    "ShieldedDonorFraction",
    "ExposedDonorCount",
    "PolarAtomMeanShielding",
    "HydrophobicPolarSegregation",
    "PolarClusterMaxSize",
    "HydrophobicPatchMaxSize",
    "HydrophobicPatchCount",
    "MaxPolarSeparation",
    "MaxHydrophobicSpan",
    "BasicToAromMinDist",
    "BasicToAromSpanCount",
    "AcidToBaseMinDist",
    "BasicNitrogenMaxShielding",
    "LysosomalTrappingBaseCount",
    "UGTGlucuronidationSites",
    "EsteraseHydrolysisSites",
    "AldehydeOxidaseSites",
    "CYP_O_DealkylationSites",
    "CYP_N_DealkylationSites",
    "CYP_AromaticHydroxylationSites",
    "CYP_BenzylicAllylicSites",
    "CYP_HeteroatomOxidationSites",
    "MaxConjugatedSystemSize",
    "LongestAliphaticChain",
    "BiarylAxisCount",
    "OrthoSubstitutedBiarylCount",
    "AmideNHCount",
    "QuaternaryAmmoniumCount",
    "FluorineAromaticCount",
    "CF3GroupCount",
    "BioisostereAcidCount",
    "MacrocycleRingSize",
};

static const int NUM_ADME = (int)(sizeof(ADME_NAMES) / sizeof(ADME_NAMES[0]));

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

static double get_d(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    if (descriptor_compute(mol, name, &v) != CCHEM_OK) return NAN;
    return v.d;
}

static int get_i(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    if (descriptor_compute(mol, name, &v) != CCHEM_OK) return -999999;
    return v.i;
}

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_ADME; i++) {
        ASSERT(descriptor_get(ADME_NAMES[i]) != NULL, ADME_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule created");

    descriptor_value_t vals[34];
    ASSERT(descriptors_compute_batch(empty, ADME_NAMES, NUM_ADME, vals) == CCHEM_OK,
           "batch on empty succeeds");
    for (int i = 0; i < NUM_ADME; i++) {
        const descriptor_def_t* def = descriptor_get(ADME_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            ASSERT(isfinite(vals[i].d), "empty double finite");
        } else {
            ASSERT(vals[i].i == 0, "empty int == 0");
        }
    }
    molecule_free(empty);
    return 0;
}

static int test_imhb_and_segregation(void) {
    /* Salicylic acid vs para-hydroxybenzoic acid (classic IMHB pair!) */
    molecule_t* sal = parse_mol("O=C(O)c1ccccc1O");
    molecule_t* phba = parse_mol("O=C(O)c1ccc(O)cc1");
    ASSERT(sal && phba, "parse salicylic & p-HBA");
    ASSERT(get_i(sal, "IMHB_6RingCount") == 2, "two distinct candidate pairs");
    ASSERT_NEAR(get_d(sal, "ShieldedDonorFraction"), 1., 0., "both salicylic acid donors");
    ASSERT(get_i(phba, "IMHB_5RingCount") == 0, "p-HBA has 0 5-ring IMHB");
    ASSERT(get_i(phba, "IMHB_6RingCount") == 0, "p-HBA has 0 6-ring IMHB");
    ASSERT_NEAR(get_d(phba, "ShieldedDonorFraction"), 0.0, 1e-12, "p-HBA 0 shielded");
    ASSERT(get_i(phba, "ExposedDonorCount") == 2, "p-HBA 2 exposed donors");
    ASSERT(get_i(phba, "MaxPolarSeparation") > get_i(sal, "MaxPolarSeparation"),
           "p-HBA has larger polar span than salicylic acid");
    molecule_free(sal);
    molecule_free(phba);

    /* Catechol: 5-ring IMHB */
    molecule_t* cat = parse_mol("Oc1ccccc1O");
    ASSERT(cat != NULL, "parse catechol");
    ASSERT(get_i(cat, "IMHB_5RingCount") == 1, "catechol 1 5-ring IMHB");
    ASSERT(get_i(cat, "ExposedDonorCount") == 0, "a reciprocal pair shields both donors");
    molecule_free(cat);

    molecule_t* thiol = parse_mol("OCCS.CO");
    molecule_t* water = parse_mol("O");
    molecule_t* linear = parse_mol("OC#CO");
    molecule_t* furan = parse_mol("OCc1ccco1");
    molecule_t* piperazine = parse_mol("N1CCNCC1");
    ASSERT(thiol && water && linear && furan && piperazine, "donor site controls");
    ASSERT(get_i(thiol, "IMHB_5RingCount") == 1, "thiol donor or acceptor");
    ASSERT(get_i(thiol, "ExposedDonorCount") == 1, "isolated alcohol remains exposed");
    ASSERT_NEAR(get_d(thiol, "ShieldedDonorFraction"), 2./3., 1e-12, "one reciprocal pair");
    ASSERT(get_i(water, "ExposedDonorCount") == 0, "same donor definition as HBondDonorCount");
    ASSERT(get_i(linear, "IMHB_5RingCount") == 0, "linear triple bond inside shortest path");
    ASSERT(get_i(furan, "IMHB_5RingCount") == 1, "aromatic oxygen acceptor");
    ASSERT(get_i(piperazine, "ExposedDonorCount") == 2, "donors sharing a small ring");
    molecule_free(thiol); molecule_free(water); molecule_free(linear);
    molecule_free(furan); molecule_free(piperazine);

    /* Steric polar shielding: di-tert-butyl ether vs methanol */
    molecule_t* dtbe = parse_mol("CC(C)(C)OC(C)(C)C");
    molecule_t* meoh = parse_mol("CO");
    ASSERT(dtbe && meoh, "parse dtbe & meoh");
    ASSERT(get_d(dtbe, "PolarAtomMeanShielding") > get_d(meoh, "PolarAtomMeanShielding") + 4.0,
           "sterically shielded ether > methanol");
    molecule_free(dtbe);
    molecule_free(meoh);

    /* Amphiphilic segregation: 1-octanol (surfactant) vs triethylene glycol (dispersed) */
    molecule_t* oct = parse_mol("CCCCCCCCO");
    molecule_t* teg = parse_mol("OCCOCCOCCO");
    ASSERT(oct && teg, "parse octanol & TEG");
    ASSERT(get_d(oct, "HydrophobicPolarSegregation") > 2.0, "octanol strong segregation");
    ASSERT(get_d(oct, "HydrophobicPolarSegregation") > get_d(teg, "HydrophobicPolarSegregation") + 1.5,
           "octanol more segregated than TEG");
    ASSERT(get_i(oct, "LongestAliphaticChain") == 8, "octanol 8-C aliphatic chain");
    ASSERT(get_i(oct, "HydrophobicPatchMaxSize") == 7, "octanol 7-C apolar tail");
    ASSERT(get_i(oct, "HydrophobicPatchCount") == 1, "octanol 1 apolar patch");
    molecule_free(oct);
    molecule_free(teg);

    return 0;
}

static int test_pharmacophore_geometry(void) {
    /* Chlorpromazine: classic hERG / CYP2D6 / lysosomal trapping CAD */
    molecule_t* cpz = parse_mol("CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21");
    ASSERT(cpz != NULL, "parse chlorpromazine");
    ASSERT(get_i(cpz, "BasicToAromMinDist") == 5, "chlorpromazine basic N to arom ring d=5");
    ASSERT(get_i(cpz, "BasicToAromSpanCount") == 2, "chlorpromazine 2 arom rings in 3-7 bond span");
    ASSERT(get_i(cpz, "LysosomalTrappingBaseCount") == 1, "chlorpromazine 1 lysosomal base");
    ASSERT(get_i(cpz, "CYP_HeteroatomOxidationSites") >= 2, "chlorpromazine S + 3-amine N oxidation");
    ASSERT(get_i(cpz, "AcidToBaseMinDist") == 0, "chlorpromazine not zwitterion");
    molecule_free(cpz);

    /* Glycine vs Ciprofloxacin: short vs long zwitterion separation */
    molecule_t* gly = parse_mol("NCC(=O)O");
    molecule_t* cip = parse_mol("O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O");
    ASSERT(gly && cip, "parse glycine & ciprofloxacin");
    ASSERT(get_i(gly, "AcidToBaseMinDist") == 3, "glycine acid-base d=3");
    ASSERT(get_i(cip, "AcidToBaseMinDist") >= 8, "ciprofloxacin long-range zwitterion");
    ASSERT(get_i(cip, "FluorineAromaticCount") == 1, "ciprofloxacin 1 Ar-F");
    molecule_free(gly);
    molecule_free(cip);

    return 0;
}

static int test_metabolic_enzymes_and_motifs(void) {
    /* Aldehyde Oxidase (AO) */
    molecule_t* pyr = parse_mol("c1ccncc1");
    molecule_t* qnz = parse_mol("c1ccc2ncncc2c1");
    molecule_t* lut = parse_mol("Cc1cccc(C)n1");
    molecule_t* bnz = parse_mol("c1ccccc1");
    ASSERT(pyr && qnz && lut && bnz, "parse AO test set");
    ASSERT(get_i(pyr, "AldehydeOxidaseSites") == 2, "pyridine 2 AO sites");
    ASSERT(get_i(qnz, "AldehydeOxidaseSites") == 2, "quinazoline 2 AO sites (C2, C4)");
    ASSERT(get_i(lut, "AldehydeOxidaseSites") == 0, "2,6-lutidine 0 AO sites (blocked)");
    ASSERT(get_i(bnz, "AldehydeOxidaseSites") == 0, "benzene 0 AO sites");
    molecule_free(pyr); molecule_free(qnz); molecule_free(lut); molecule_free(bnz);

    /* Esterase & Quaternary ammonium: Acetylcholine & Aspirin */
    molecule_t* ach = parse_mol("CC(=O)OCC[N+](C)(C)C");
    molecule_t* asp = parse_mol("CC(=O)Oc1ccccc1C(=O)O");
    ASSERT(ach && asp, "parse ACh & aspirin");
    ASSERT(get_i(ach, "QuaternaryAmmoniumCount") == 1, "ACh 1 quaternary ammonium");
    ASSERT(get_i(ach, "EsteraseHydrolysisSites") == 1, "ACh 1 esterase site");
    ASSERT(get_i(asp, "EsteraseHydrolysisSites") == 1, "aspirin 1 esterase site");
    ASSERT(get_i(asp, "UGTGlucuronidationSites") == 1, "aspirin 1 COOH UGT site");
    molecule_free(ach);
    molecule_free(asp);

    /* CYP sites: anisole, nitrobenzene, ibuprofen, fluoxetine */
    molecule_t* ani = parse_mol("COc1ccccc1");
    molecule_t* nbn = parse_mol("O=[N+]([O-])c1ccccc1");
    molecule_t* ibu = parse_mol("CC(C)Cc1ccc(C(C)C(=O)O)cc1");
    molecule_t* flx = parse_mol("CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1");
    ASSERT(ani && nbn && ibu && flx, "parse CYP set");
    ASSERT(get_i(ani, "CYP_O_DealkylationSites") == 1, "anisole 1 O-dealkylation site");
    ASSERT(get_i(ani, "CYP_AromaticHydroxylationSites") == 5, "anisole 5 arom OH sites");
    ASSERT(get_i(nbn, "CYP_AromaticHydroxylationSites") == 0, "nitrobenzene deactivated -> 0 arom OH");
    ASSERT(get_i(ibu, "CYP_BenzylicAllylicSites") == 2, "ibuprofen 2 benzylic C-H");
    ASSERT(get_i(ibu, "CYP_AromaticHydroxylationSites") == 4, "ibuprofen 4 arom OH sites");
    ASSERT(get_i(ibu, "EsteraseHydrolysisSites") == 0, "ibuprofen 0 esterase sites");
    ASSERT(get_i(flx, "CF3GroupCount") == 1, "fluoxetine 1 CF3");
    ASSERT(get_i(flx, "LysosomalTrappingBaseCount") == 1, "fluoxetine 1 basic amine");
    ASSERT(get_i(flx, "CYP_N_DealkylationSites") >= 2, "fluoxetine >= 2 N-dealkylation sites");
    molecule_free(ani); molecule_free(nbn); molecule_free(ibu); molecule_free(flx);

    /* Biaryl axes, ortho twist, bioisosteres, amide NH, macrocycles */
    molecule_t* biph = parse_mol("c1ccccc1-c2ccccc2");
    molecule_t* obiph = parse_mol("Cc1ccccc1-c2ccccc2");
    molecule_t* tet = parse_mol("c1ccc(-c2ccccc2-c2nnn[nH]2)cc1");
    molecule_t* pep = parse_mol("CC(=O)NC(C)C(=O)NC");
    molecule_t* mac = parse_mol("C1CCCCCCCCCCCCC1");
    ASSERT(biph && obiph && tet && pep && mac, "parse motif set");
    ASSERT(get_i(biph, "BiarylAxisCount") == 1, "biphenyl 1 biaryl axis");
    ASSERT(get_i(biph, "OrthoSubstitutedBiarylCount") == 0, "biphenyl 0 ortho-sub biaryl");
    ASSERT(get_i(biph, "MaxConjugatedSystemSize") == 12, "biphenyl 12-atom conjugated system");
    ASSERT(get_i(obiph, "BiarylAxisCount") == 1, "2-methylbiphenyl 1 biaryl axis");
    ASSERT(get_i(obiph, "OrthoSubstitutedBiarylCount") == 1, "2-methylbiphenyl 1 ortho-sub biaryl");
    ASSERT(get_i(tet, "BioisostereAcidCount") == 1, "biphenyltetrazole 1 bioisostere acid");
    ASSERT(get_i(tet, "UGTGlucuronidationSites") >= 1, "tetrazole UGT site");
    ASSERT(get_i(pep, "AmideNHCount") == 2, "dipeptide 2 amide NH");
    ASSERT(get_i(mac, "MacrocycleRingSize") == 14, "cyclotetradecane macrocycle size 14");
    molecule_free(biph); molecule_free(obiph); molecule_free(tet);
    molecule_free(pep); molecule_free(mac);

    return 0;
}

static int test_local_groups(void) {
    const struct { const char* smiles; const char* column; int expected; } cases[] = {
        {"C=C.CC=O.C#N", "MaxConjugatedSystemSize", 0},
        {"C=CC=C.CC(=O)N", "MaxConjugatedSystemSize", 4},
        {"[CH2-]CC", "LongestAliphaticChain", 3},
        {"CC(C)CC1CC1", "LongestAliphaticChain", 3},
        {"CC(=O)/NC(=O)C", "AmideNHCount", 1},
        {"O=c1cccc[nH]1", "AmideNHCount", 1},
        {"CC(=O)[NH-]", "AmideNHCount", 0},
        {"NC(=O)N", "AmideNHCount", 2},
        {"C[N+](C)(C)/C", "QuaternaryAmmoniumCount", 1},
        {"F[n+]1ccccc1.Fc1ccccc1", "FluorineAromaticCount", 1},
        {"FC(F)(F)F.FC(F)F", "CF3GroupCount", 0},
        {"c1ccccc1/c2ccccc2", "BiarylAxisCount", 1},
        {"c1ccccc1-c2cccc3ccccc23", "OrthoSubstitutedBiarylCount", 0},
        {"Cc1ccccc1-c2ccccc2C", "OrthoSubstitutedBiarylCount", 1},
        {"C1CCCCCCCCCC1", "MacrocycleRingSize", 0},
        {"C1CCCCCCCCCCC1", "MacrocycleRingSize", 12},
        {"n1ccccc1", "BasicToAromMinDist", 0},
        {"NCCCc1ccccc1", "BasicToAromMinDist", 4},
        {"NCCCc1ccncc1", "BasicToAromMinDist", 0},
        {"NCCCc1ccncc1", "BasicToAromSpanCount", 0},
        {"C[N+](C)(C)CCc1ccccc1", "BasicToAromSpanCount", 1},
        {"NCC.CC(=O)O", "AcidToBaseMinDist", 0},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); i++) {
        molecule_t* mol = parse_mol(cases[i].smiles);
        ASSERT(mol != NULL, cases[i].smiles);
        ASSERT(get_i(mol, cases[i].column) == cases[i].expected, cases[i].column);
        molecule_free(mol);
    }
    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "O=C(O)c1ccccc1O",
        "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21",
        "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O",
        "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1",
        "c1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[34], rev[34];
        const char* rev_names[34];
        for (int i = 0; i < NUM_ADME; i++) rev_names[i] = ADME_NAMES[NUM_ADME - 1 - i];

        ASSERT(descriptors_compute_batch(mol, ADME_NAMES, NUM_ADME, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_ADME, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_ADME, "compute_all ok");

        for (int i = 0; i < NUM_ADME; i++) {
            const descriptor_def_t* def = descriptor_get(ADME_NAMES[i]);
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, ADME_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_ADME - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], ADME_NAMES[i]) == 0) {
                    av = &all_vals[k];
                    break;
                }
            }
            ASSERT(av != NULL, "present in compute_all");
            if (def->value_type == DESC_VALUE_DOUBLE) {
                ASSERT_NEAR(fwd[i].d, single.d, 1e-12, "fwd == single");
                ASSERT_NEAR(rv.d, single.d, 1e-12, "rev == single");
                ASSERT_NEAR(av->d, single.d, 1e-12, "all == single");
            } else {
                ASSERT(fwd[i].i == single.i, "fwd == single int");
                ASSERT(rv.i == single.i, "rev == single int");
                ASSERT(av->i == single.i, "all == single int");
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
    if (rc == 0 && test_imhb_and_segregation() != 0) rc = 1;
    if (rc == 0 && test_pharmacophore_geometry() != 0) rc = 1;
    if (rc == 0 && test_metabolic_enzymes_and_motifs() != 0) rc = 1;
    if (rc == 0 && test_local_groups() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_adme_ext: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}

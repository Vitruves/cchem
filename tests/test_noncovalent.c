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

static const char* NC_NAMES[] = {
    "HalogenBondPotentialSum",
    "HalogenBondPotentialMax",
    "HalogenBondStrongCount",
    "HalogenBeltAcceptorSum",
    "ChalcogenBondDonorCount",
    "ChalcogenBondPotentialSum",
    "ChalcogenBondPotentialMax",
    "IntramolChalcogenLockCount",
    "PnictogenBondPotential",
    "TetrelSigmaHoleCount",
    "PiHoleCarbonylPotential",
    "PiStackingPotentialSum",
    "AromaticQuadrupoleMaxRich",
    "AromaticQuadrupoleMaxPoor",
    "PiDonorAcceptorComplementarity",
    "CationPiBinderPotential",
    "AnionPiBinderPotential",
    "CHPiDonorPotential",
    "SulfurPiInteractionSites",
    "MultipolarFluorineCount",
    "AmidePiStackingPotential",
    "CationPiDonorCount",
    "SaltBridgePotentialCount",
    "MetalBindingGroupCount",
    "BidentateChelateMotifCount",
    "HemeIronCoordNitrogenCount",
    "LewisAcidCenterCount",
    "DonorAcceptorDyadCount",
    "WaterBridgePotentialCount",
    "NonCovalentInteractionRichness",
};

static const int NUM_NC = (int)(sizeof(NC_NAMES) / sizeof(NC_NAMES[0]));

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
    for (int i = 0; i < NUM_NC; i++) {
        ASSERT(descriptor_get(NC_NAMES[i]) != NULL, NC_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule created");

    descriptor_value_t vals[30];
    ASSERT(descriptors_compute_batch(empty, NC_NAMES, NUM_NC, vals) == CCHEM_OK,
           "batch on empty succeeds");
    for (int i = 0; i < NUM_NC; i++) {
        const descriptor_def_t* def = descriptor_get(NC_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            ASSERT(isfinite(vals[i].d), "empty double finite");
            ASSERT_NEAR(vals[i].d, 0.0, 1e-12, "empty double == 0");
        } else {
            ASSERT(vals[i].i == 0, "empty int == 0");
        }
    }
    molecule_free(empty);
    return 0;
}

static int test_halogen_and_chalcogen_sigma_holes(void) {
    /* Halogen sigma-hole ordering: I-C6F5 > 4-NO2-Ph-I > Ph-I > Ph-Br > Ph-Cl > Ph-F (0) */
    molecule_t* ic6f5 = parse_mol("Fc1c(F)c(F)c(I)c(F)c1F");
    molecule_t* no2phi = parse_mol("O=[N+]([O-])c1ccc(I)cc1");
    molecule_t* phi = parse_mol("Ic1ccccc1");
    molecule_t* phbr = parse_mol("Brc1ccccc1");
    molecule_t* phcl = parse_mol("Clc1ccccc1");
    molecule_t* phf = parse_mol("Fc1ccccc1");
    molecule_t* cf3i = parse_mol("FC(F)(F)I");
    molecule_t* ch3i = parse_mol("CI");
    molecule_t* cci = parse_mol("C#CI");
    ASSERT(ic6f5 && no2phi && phi && phbr && phcl && phf && cf3i && ch3i && cci, "parse XB set");

    ASSERT(get_d(ic6f5, "HalogenBondPotentialMax") > get_d(no2phi, "HalogenBondPotentialMax"),
           "I-C6F5 > 4-NO2-Ph-I");
    ASSERT(get_d(no2phi, "HalogenBondPotentialMax") > get_d(phi, "HalogenBondPotentialMax"),
           "4-NO2-Ph-I > Ph-I");
    ASSERT(get_d(phi, "HalogenBondPotentialMax") > get_d(phbr, "HalogenBondPotentialMax"),
           "Ph-I > Ph-Br");
    ASSERT(get_d(phbr, "HalogenBondPotentialMax") > get_d(phcl, "HalogenBondPotentialMax"),
           "Ph-Br > Ph-Cl");
    ASSERT(get_d(phcl, "HalogenBondPotentialMax") > 5.0, "Ph-Cl > 5");
    ASSERT_NEAR(get_d(phf, "HalogenBondPotentialMax"), 0.0, 1e-12, "Ph-F no sigma-hole");
    ASSERT(get_d(phf, "HalogenBeltAcceptorSum") > get_d(phi, "HalogenBeltAcceptorSum"),
           "F negative belt > I negative belt");
    ASSERT(get_d(cci, "HalogenBondPotentialMax") > get_d(phi, "HalogenBondPotentialMax"),
           "sp C#CI > sp2 Ph-I");
    ASSERT(get_d(cf3i, "HalogenBondPotentialMax") > get_d(ch3i, "HalogenBondPotentialMax") + 5.0,
           "CF3-I strongly activated vs CH3-I");
    ASSERT(get_i(ic6f5, "MultipolarFluorineCount") == 5, "I-C6F5 has 5 multipolar F");
    ASSERT(get_i(ic6f5, "HalogenBondStrongCount") == 1, "I-C6F5 1 strong XB donor");

    molecule_free(ic6f5); molecule_free(no2phi); molecule_free(phi);
    molecule_free(phbr); molecule_free(phcl); molecule_free(phf);
    molecule_free(cf3i); molecule_free(ch3i); molecule_free(cci);

    /* Chalcogen sigma-holes & 1,4 / 1,5 S...O conformational locks */
    molecule_t* dmse = parse_mol("C[Se]C");
    molecule_t* dms = parse_mol("CSC");
    molecule_t* acth = parse_mol("CC(=O)Nc1nccs1");
    molecule_t* thald = parse_mol("O=Cc1cccs1");
    ASSERT(dmse && dms && acth && thald, "parse chalcogen set");
    ASSERT(get_d(dmse, "ChalcogenBondPotentialMax") > get_d(dms, "ChalcogenBondPotentialMax"),
           "Se > S chalcogen sigma-hole");
    ASSERT(get_d(acth, "ChalcogenBondPotentialMax") > get_d(dms, "ChalcogenBondPotentialMax"),
           "thiazole > dialkyl sulfide chalcogen hole");
    ASSERT(get_i(acth, "ChalcogenBondDonorCount") == 1, "2-acetamidothiazole 1 chalcogen donor");
    ASSERT(get_i(acth, "IntramolChalcogenLockCount") >= 1, "2-acetamidothiazole 1,5-S...O lock");
    ASSERT(get_i(thald, "IntramolChalcogenLockCount") >= 1, "thiophene-2-carbaldehyde 1,4-S...O lock");
    ASSERT(get_i(acth, "SulfurPiInteractionSites") == 1, "thiazole S-pi site");

    molecule_free(dmse); molecule_free(dms); molecule_free(acth); molecule_free(thald);
    return 0;
}

static int test_pnictogen_tetrel_pihole_and_pi_systems(void) {
    /* Pnictogen, Tetrel, Pi-hole ordering */
    molecule_t* pom3 = parse_mol("COP(OC)OC");
    molecule_t* pme3 = parse_mol("CP(C)C");
    molecule_t* epox = parse_mol("C1CO1");
    molecule_t* accl = parse_mol("CC(=O)Cl");
    molecule_t* ald = parse_mol("CC=O");
    molecule_t* ket = parse_mol("CC(=O)C");
    molecule_t* amd = parse_mol("CC(=O)NC");
    molecule_t* urea = parse_mol("NC(=O)N");
    ASSERT(pom3 && pme3 && epox && accl && ald && ket && amd && urea, "parse pnictogen/pi-hole set");

    ASSERT(get_d(pom3, "PnictogenBondPotential") > get_d(pme3, "PnictogenBondPotential"),
           "P(OMe)3 > PMe3 pnictogen potential");
    ASSERT(get_i(epox, "TetrelSigmaHoleCount") == 2, "epoxide 2 strained tetrel C");
    ASSERT(get_d(accl, "PiHoleCarbonylPotential") > get_d(ald, "PiHoleCarbonylPotential"),
           "acyl chloride > aldehyde pi-hole");
    ASSERT(get_d(ald, "PiHoleCarbonylPotential") > get_d(ket, "PiHoleCarbonylPotential"),
           "aldehyde > ketone pi-hole");
    ASSERT(get_d(ket, "PiHoleCarbonylPotential") > get_d(amd, "PiHoleCarbonylPotential"),
           "ketone > amide pi-hole");
    ASSERT(get_d(amd, "PiHoleCarbonylPotential") > get_d(urea, "PiHoleCarbonylPotential"),
           "amide > urea pi-hole");
    ASSERT(get_d(urea, "AmidePiStackingPotential") > get_d(amd, "AmidePiStackingPotential"),
           "urea > amide pi-stacking");

    molecule_free(pom3); molecule_free(pme3); molecule_free(epox);
    molecule_free(accl); molecule_free(ald); molecule_free(ket);
    molecule_free(amd); molecule_free(urea);

    /* Aromatic quadrupole Q_zz, cation-pi, anion-pi & donor-acceptor complementarity */
    molecule_t* ind = parse_mol("c1ccc2[nH]ccc2c1");
    molecule_t* phoh = parse_mol("Oc1ccccc1");
    molecule_t* bnz = parse_mol("c1ccccc1");
    molecule_t* pyr = parse_mol("c1ccncc1");
    molecule_t* triaz = parse_mol("c1ncncn1");
    molecule_t* c6f6 = parse_mol("Fc1c(F)c(F)c(F)c(F)c1F");
    molecule_t* dact = parse_mol("CN(C)c1ccc(-c2ccc([N+](=O)[O-])cc2)cc1");
    molecule_t* biph = parse_mol("c1ccccc1-c2ccccc2");
    molecule_t* alk = parse_mol("C#C");
    ASSERT(ind && phoh && bnz && pyr && triaz && c6f6 && dact && biph && alk, "parse pi set");

    ASSERT(get_d(ind, "AromaticQuadrupoleMaxRich") > get_d(phoh, "AromaticQuadrupoleMaxRich"),
           "indole > phenol pi-richness");
    ASSERT(get_d(phoh, "AromaticQuadrupoleMaxRich") > get_d(bnz, "AromaticQuadrupoleMaxRich"),
           "phenol > benzene pi-richness");
    ASSERT(get_d(bnz, "AromaticQuadrupoleMaxRich") > get_d(pyr, "AromaticQuadrupoleMaxRich"),
           "benzene > pyridine pi-richness");
    ASSERT(get_d(c6f6, "AnionPiBinderPotential") > 1.0, "C6F6 strong anion-pi binder");
    ASSERT_NEAR(get_d(c6f6, "CationPiBinderPotential"), 0.0, 1e-12, "C6F6 0 cation-pi");
    ASSERT(get_d(triaz, "AnionPiBinderPotential") > 1.0, "triazine strong anion-pi binder");
    ASSERT_NEAR(get_d(bnz, "AnionPiBinderPotential"), 0.0, 1e-12, "benzene 0 anion-pi");
    ASSERT(get_d(dact, "PiDonorAcceptorComplementarity") > 1.5, "push-pull biphenyl high pi contrast");
    ASSERT_NEAR(get_d(biph, "PiDonorAcceptorComplementarity"), 0.0, 1e-12, "biphenyl 0 pi contrast");
    ASSERT(get_d(alk, "CHPiDonorPotential") > 3.0, "acetylene strong CH-pi donor");

    molecule_free(ind); molecule_free(phoh); molecule_free(bnz);
    molecule_free(pyr); molecule_free(triaz); molecule_free(c6f6);
    molecule_free(dact); molecule_free(biph); molecule_free(alk);
    return 0;
}

static int test_metal_chelation_heme_and_dyads(void) {
    molecule_t* cat = parse_mol("Oc1ccccc1O");
    molecule_t* hxa = parse_mol("CC(=O)NO");
    molecule_t* bipy = parse_mol("c1ccc(-c2ccccn2)nc1");
    molecule_t* sulf = parse_mol("NS(=O)(=O)c1ccccc1");
    molecule_t* imz = parse_mol("c1c[nH]cn1");
    molecule_t* lut = parse_mol("Cc1cccc(C)n1");
    molecule_t* bor = parse_mol("OB(O)c1ccccc1");
    molecule_t* apyr = parse_mol("Nc1ccccn1");
    ASSERT(cat && hxa && bipy && sulf && imz && lut && bor && apyr, "parse metal/dyad set");

    ASSERT(get_i(cat, "BidentateChelateMotifCount") == 1, "catechol 1 bidentate chelate");
    ASSERT(get_i(hxa, "BidentateChelateMotifCount") >= 1, "hydroxamic acid bidentate chelate");
    ASSERT(get_i(hxa, "MetalBindingGroupCount") >= 1, "hydroxamic acid MBG");
    ASSERT(get_i(bipy, "BidentateChelateMotifCount") == 1, "2,2'-bipyridine bidentate chelate");
    ASSERT(get_i(sulf, "MetalBindingGroupCount") == 1, "primary sulfonamide MBG");
    ASSERT(get_i(imz, "HemeIronCoordNitrogenCount") == 1, "imidazole 1 heme-Fe N");
    ASSERT(get_i(imz, "MetalBindingGroupCount") >= 1, "imidazole MBG");
    ASSERT(get_i(lut, "HemeIronCoordNitrogenCount") == 0, "2,6-lutidine sterically blocked -> 0 heme N");
    ASSERT(get_i(bor, "LewisAcidCenterCount") == 1, "phenylboronic acid 1 Lewis acid center");
    ASSERT(get_i(apyr, "DonorAcceptorDyadCount") == 1, "2-aminopyridine 1 hinge dyad");

    molecule_free(cat); molecule_free(hxa); molecule_free(bipy); molecule_free(sulf);
    molecule_free(imz); molecule_free(lut); molecule_free(bor); molecule_free(apyr);
    return 0;
}

static int test_polar_site_counts(void) {
    static const struct { const char *smiles, *column; int expected; } cases[] = {
        {"CS/C=C/C", "ChalcogenBondDonorCount", 1},
        {"C/C=C\\SC", "SulfurPiInteractionSites", 1},
        {"C/N=C(/N)C", "CationPiDonorCount", 1},
        {"CN=C(N)C", "SaltBridgePotentialCount", 1},
        {"NC(=N)N", "CationPiDonorCount", 1},
        {"NC(=[NH2+])N", "SaltBridgePotentialCount", 1},
        {"C[N+](C)(C)[O-]", "SaltBridgePotentialCount", 0},
        {"[O-][n+]1ccccc1", "CationPiDonorCount", 0},
        {"C[N+](C)(C)C", "CationPiDonorCount", 1},
        {"CS(=O)[O-]", "SaltBridgePotentialCount", 1},
        {"C[S+](C)[O-]", "SaltBridgePotentialCount", 0},
        {"C[SH]", "ThiolCount", 1},
        {"[H]SC", "ThiolCount", 1},
        {"[SH]=O", "ThiolCount", 0},
        {"C#[SH]", "ThiolCount", 0},
        {"NC(=N)N", "DonorAcceptorDyadCount", 2},
        {"NC(=[NH2+])N", "DonorAcceptorDyadCount", 0},
        {"OCCS", "DonorAcceptorDyadCount", 1},
        {"OCCCS", "WaterBridgePotentialCount", 1},
        {"OCC.CS", "WaterBridgePotentialCount", 0},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); i++) {
        molecule_t* mol = parse_mol(cases[i].smiles);
        ASSERT(mol, cases[i].smiles);
        ASSERT(get_i(mol, cases[i].column) == cases[i].expected, cases[i].smiles);
        molecule_free(mol);
    }
    /* A ring score of exactly zero must not create another contact
     * category depending on the order in which substituents are read. */
    molecule_t* neutral = parse_mol("CCNC1CC(C)S(=O)(=O)c2sc(cc12)S(=O)(=O)N");
    molecule_t* direct = parse_mol("CS(=O)c1ccccc1");
    molecule_t* separated = parse_mol("C[S+]([O-])c1ccccc1");
    ASSERT(neutral && direct && separated, "parse ring substituents");
    ASSERT_NEAR(get_d(neutral, "AnionPiBinderPotential"), 0.0, 0.0, "zero ring score");
    ASSERT_NEAR(get_d(direct, "AromaticQuadrupoleMaxRich"),
                get_d(separated, "AromaticQuadrupoleMaxRich"), 0.0, "sulfoxide spellings");
    molecule_free(neutral);
    molecule_free(direct);
    molecule_free(separated);
    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "Fc1c(F)c(F)c(I)c(F)c1F",
        "CC(=O)Nc1nccs1",
        "CN(C)c1ccc(-c2ccc([N+](=O)[O-])cc2)cc1",
        "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O",
        "OB(O)c1ccc(NS(=O)(=O)c2nccs2)cc1",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[30], rev[30];
        const char* rev_names[30];
        for (int i = 0; i < NUM_NC; i++) rev_names[i] = NC_NAMES[NUM_NC - 1 - i];

        ASSERT(descriptors_compute_batch(mol, NC_NAMES, NUM_NC, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_NC, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_NC, "compute_all ok");

        for (int i = 0; i < NUM_NC; i++) {
            const descriptor_def_t* def = descriptor_get(NC_NAMES[i]);
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, NC_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_NC - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], NC_NAMES[i]) == 0) {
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
    if (rc == 0 && test_halogen_and_chalcogen_sigma_holes() != 0) rc = 1;
    if (rc == 0 && test_pnictogen_tetrel_pihole_and_pi_systems() != 0) rc = 1;
    if (rc == 0 && test_metal_chelation_heme_and_dyads() != 0) rc = 1;
    if (rc == 0 && test_polar_site_counts() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_noncovalent: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}

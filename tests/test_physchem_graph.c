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
        fprintf(stderr, "FAIL [%s:%d]: %s (got %.8f, expected %.8f +/- %.8f)\n", \
                __FILE__, __LINE__, msg, _a, _b, _t); \
        return 1; \
    } \
    tests_passed++; \
} while (0)

static const char* PG_NAMES[] = {
    "HuckelHOMO",
    "HuckelLUMO",
    "HuckelHOMOLUMOGap",
    "HuckelPiEnergy",
    "HuckelDelocalizationEnergy",
    "HuckelChemicalPotential",
    "HuckelElectrophilicity",
    "SandersonMeanEN",
    "EEM_MolecularPotential",
    "EEM_MolecularCapacitance",
    "EEM_ElectrostaticEnergy",
    "EEM_MaxPosCharge",
    "EEM_MinNegCharge",
    "EEM_TopoDipoleMoment",
    "PaulingBondIonicityMean",
    "PaulingBondIonicityMax",
    "GraphCovalentDiameter",
    "GraphCovalentSpanRatio",
    "EstimatedEnthalpyAtomization",
    "WeakestBondEnergy",
    "LondonDispersionRootC6",
    "IntramolecularDispersionEnergy",
    "EffectivePolarizabilityDensity",
    "VibrationalZeroPointProxy",
    "VibrationalEntropyProxy",
    "SoftestCollectiveMode",
    "StiffestBondMode",
    "WeightedResistanceDiameter",
};

static const int NUM_PG = (int)(sizeof(PG_NAMES) / sizeof(PG_NAMES[0]));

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

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_PG; i++) {
        ASSERT(descriptor_get(PG_NAMES[i]) != NULL, PG_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule created");

    descriptor_value_t vals[28];
    ASSERT(descriptors_compute_batch(empty, PG_NAMES, NUM_PG, vals) == CCHEM_OK,
           "batch on empty succeeds");
    for (int i = 0; i < NUM_PG; i++) {
        ASSERT(isfinite(vals[i].d), "empty double finite");
        ASSERT_NEAR(vals[i].d, 0.0, 1e-12, "empty double == 0");
    }
    molecule_free(empty);
    return 0;
}

static int test_huckel_quantum_laws(void) {
    /* Ethylene: exact analytical HMO */
    molecule_t* eth = parse_mol("C=C");
    ASSERT(eth != NULL, "parse ethylene");
    ASSERT_NEAR(get_d(eth, "HuckelHOMO"), 1.0, 1e-6, "ethylene HOMO == 1");
    ASSERT_NEAR(get_d(eth, "HuckelLUMO"), -1.0, 1e-6, "ethylene LUMO == -1");
    ASSERT_NEAR(get_d(eth, "HuckelHOMOLUMOGap"), 2.0, 1e-6, "ethylene gap == 2");
    ASSERT_NEAR(get_d(eth, "HuckelPiEnergy"), 2.0, 1e-6, "ethylene E_pi == 2");
    ASSERT_NEAR(get_d(eth, "HuckelDelocalizationEnergy"), 0.0, 1e-6, "ethylene deloc == 0");
    ASSERT_NEAR(get_d(eth, "HuckelChemicalPotential"), 0.0, 1e-6, "ethylene mu == 0");
    ASSERT_NEAR(get_d(eth, "HuckelElectrophilicity"), 0.0, 1e-6, "ethylene omega == 0");
    molecule_free(eth);

    /* Benzene: E_pi = 8, E_deloc = 2, gap = 2 */
    molecule_t* bnz = parse_mol("c1ccccc1");
    ASSERT(bnz != NULL, "parse benzene");
    ASSERT_NEAR(get_d(bnz, "HuckelHOMO"), 1.0, 1e-6, "benzene HOMO == 1");
    ASSERT_NEAR(get_d(bnz, "HuckelLUMO"), -1.0, 1e-6, "benzene LUMO == -1");
    ASSERT_NEAR(get_d(bnz, "HuckelHOMOLUMOGap"), 2.0, 1e-6, "benzene gap == 2");
    ASSERT_NEAR(get_d(bnz, "HuckelPiEnergy"), 8.0, 1e-6, "benzene E_pi == 8");
    ASSERT_NEAR(get_d(bnz, "HuckelDelocalizationEnergy"), 2.0, 1e-6, "benzene deloc == 2");
    molecule_free(bnz);

    /* Naphthalene & Anthracene: exact conjugation redshift */
    molecule_t* naph = parse_mol("c1ccc2ccccc2c1");
    molecule_t* anth = parse_mol("c1ccc2cc3ccccc3cc2c1");
    ASSERT(naph && anth, "parse naphthalene & anthracene");
    ASSERT_NEAR(get_d(naph, "HuckelHOMO"), 0.61803399, 1e-5, "naphthalene HOMO == (sqrt(5)-1)/2");
    ASSERT_NEAR(get_d(naph, "HuckelHOMOLUMOGap"), 1.23606798, 1e-5, "naphthalene gap");
    ASSERT_NEAR(get_d(naph, "HuckelDelocalizationEnergy"), 3.683239, 1e-4, "naphthalene deloc");
    ASSERT_NEAR(get_d(anth, "HuckelHOMOLUMOGap"), 0.82842712, 1e-5, "anthracene gap == 2*(sqrt(2)-1)");
    molecule_free(naph);
    molecule_free(anth);

    /* Acrolein (electrophile) vs Cyclohexane (saturated) */
    molecule_t* acr = parse_mol("C=CC=O");
    molecule_t* cyc = parse_mol("C1CCCCC1");
    ASSERT(acr && cyc, "parse acrolein & cyclohexane");
    ASSERT(get_d(acr, "HuckelElectrophilicity") > 0.05, "acrolein electrophilic");
    ASSERT_NEAR(get_d(cyc, "HuckelPiEnergy"), 0.0, 1e-12, "cyclohexane no pi system");
    molecule_free(acr);
    molecule_free(cyc);

    return 0;
}

static int test_eem_bde_dispersion_and_vibrational(void) {
    /* Benzene: symmetric nonpolar -> zero EEM charges & zero dipole */
    molecule_t* bnz = parse_mol("c1ccccc1");
    molecule_t* cf = parse_mol("CF");
    molecule_t* nbn = parse_mol("O=[N+]([O-])c1ccccc1");
    ASSERT(bnz && cf && nbn, "parse EEM set");
    ASSERT_NEAR(get_d(bnz, "EEM_MaxPosCharge"), 0.0, 1e-9, "benzene q_max == 0");
    ASSERT_NEAR(get_d(bnz, "EEM_MinNegCharge"), 0.0, 1e-9, "benzene q_min == 0");
    ASSERT_NEAR(get_d(bnz, "EEM_TopoDipoleMoment"), 0.0, 1e-9, "benzene dipole == 0");
    ASSERT(get_d(cf, "EEM_MinNegCharge") < -0.1, "fluoromethane negative F charge");
    ASSERT(get_d(cf, "EEM_MaxPosCharge") > 0.1, "fluoromethane positive C charge");
    ASSERT(get_d(cf, "EEM_ElectrostaticEnergy") < 0.0, "fluoromethane stabilizing elec energy");
    ASSERT(get_d(cf, "EEM_TopoDipoleMoment") > 1.0, "fluoromethane nonzero dipole (Debye)");
    ASSERT_NEAR(get_d(cf, "EEM_TopoDipoleMoment"),
                4.80320425 * get_d(cf, "EEM_MaxPosCharge") * get_d(cf, "GraphCovalentDiameter"),
                1e-12, "two-site graph moment equals charge times distance");
    const char* symmetric[] = {"ClCCl", "C(Cl)Cl", "CCCCCCCCC", "CCOCCOCC", "CCSSCC.ClCCCl"};
    for (size_t i = 0; i < sizeof(symmetric)/sizeof(*symmetric); i++) {
        molecule_t* path = parse_mol(symmetric[i]);
        ASSERT(path, symmetric[i]);
        ASSERT_NEAR(get_d(path, "EEM_TopoDipoleMoment"), 0.0, 1e-12, symmetric[i]);
        molecule_free(path);
    }
    ASSERT(get_d(nbn, "EEM_TopoDipoleMoment") > 2.0, "nitrobenzene strong dipole");
    ASSERT(get_d(nbn, "EEM_MolecularCapacitance") > get_d(cf, "EEM_MolecularCapacitance"),
           "larger molecule has higher capacitance");
    molecule_free(bnz); molecule_free(cf); molecule_free(nbn);

    /* Sanderson, Pauling ionicity, BDE weakest bond & covalent diameter */
    molecule_t* h2o2 = parse_mol("OO");
    molecule_t* ds = parse_mol("CSSC");
    molecule_t* cf4 = parse_mol("FC(F)(F)F");
    molecule_t* ch4 = parse_mol("C");
    molecule_t* c4i = parse_mol("CCCCI");
    molecule_t* c4f = parse_mol("CCCCF");
    ASSERT(h2o2 && ds && cf4 && ch4 && c4i && c4f, "parse thermochem set");
    ASSERT_NEAR(get_d(h2o2, "WeakestBondEnergy"), 35.0, 1e-6, "peroxide O-O BDE == 35");
    ASSERT_NEAR(get_d(ds, "WeakestBondEnergy"), 54.0, 1e-6, "disulfide S-S BDE == 54");
    ASSERT_NEAR(get_d(cf4, "WeakestBondEnergy"), 116.0, 1e-6, "CF4 C-F BDE == 116");
    ASSERT(get_d(cf4, "SandersonMeanEN") > get_d(ch4, "SandersonMeanEN") + 0.8, "Sanderson CF4 >> CH4");
    ASSERT(get_d(cf4, "PaulingBondIonicityMax") > 0.35, "C-F high Pauling ionicity");
    ASSERT(get_d(c4i, "GraphCovalentDiameter") > get_d(c4f, "GraphCovalentDiameter") + 0.5,
           "1-iodobutane longer covalent diameter than 1-fluorobutane");
    ASSERT(get_d(c4i, "LondonDispersionRootC6") > get_d(c4f, "LondonDispersionRootC6"),
           "iodine stronger London C6 than fluorine");
    molecule_free(h2o2); molecule_free(ds); molecule_free(cf4);
    molecule_free(ch4); molecule_free(c4i); molecule_free(c4f);

    /* Polarizability density & Intramolecular dispersion */
    molecule_t* pf6 = parse_mol("FC(F)(F)C(F)(F)F");
    molecule_t* adam = parse_mol("C1C2CC3CC1CC(C2)C3");
    molecule_t* dec = parse_mol("CCCCCCCCCC");
    molecule_t* bnz2 = parse_mol("c1ccccc1");
    ASSERT(pf6 && adam && dec && bnz2, "parse dispersion set");
    ASSERT(get_d(bnz2, "EffectivePolarizabilityDensity") >
           get_d(pf6, "EffectivePolarizabilityDensity") * 1.5,
           "benzene polarizability density >> perfluoroethane");
    ASSERT(get_d(adam, "IntramolecularDispersionEnergy") >
           get_d(dec, "IntramolecularDispersionEnergy") * 1.3,
           "adamantane cage intramolecular dispersion > n-decane");
    molecule_free(pf6); molecule_free(adam); molecule_free(dec); molecule_free(bnz2);

    /* Exact weighted resistance diameter & vibrational modes */
    molecule_t* p4 = parse_mol("CCCC");
    molecule_t* btd = parse_mol("C=CC=C");
    molecule_t* cyc6 = parse_mol("C1CCCCC1");
    molecule_t* bnz3 = parse_mol("c1ccccc1");
    molecule_t* ethyne = parse_mol("C#C");
    molecule_t* ethane = parse_mol("CC");
    molecule_t* dec2 = parse_mol("CCCCCCCCCC");
    ASSERT(p4 && btd && cyc6 && bnz3 && ethyne && ethane && dec2, "parse vib/resist set");
    ASSERT_NEAR(get_d(p4, "WeightedResistanceDiameter"), 3.0, 1e-6, "P4 Reff == 3.0");
    ASSERT_NEAR(get_d(btd, "WeightedResistanceDiameter"), 2.0, 1e-6, "butadiene Reff == 2.0");
    ASSERT_NEAR(get_d(cyc6, "WeightedResistanceDiameter"), 1.5, 1e-6, "cyclohexane Reff == 1.5");
    ASSERT_NEAR(get_d(bnz3, "WeightedResistanceDiameter"), 1.0, 1e-6, "benzene Reff == 1.0");
    ASSERT(get_d(bnz3, "SoftestCollectiveMode") > get_d(dec2, "SoftestCollectiveMode") * 2.0,
           "rigid benzene softest mode >> floppy decane");
    ASSERT(get_d(ethyne, "StiffestBondMode") > get_d(ethane, "StiffestBondMode") * 1.5,
           "triple bond C#C stiffer than single C-C");
    molecule_free(p4); molecule_free(btd); molecule_free(cyc6);
    molecule_free(bnz3); molecule_free(ethyne); molecule_free(ethane); molecule_free(dec2);

    return 0;
}

static int test_atomic_table_inputs(void) {
    /* A missing constant has to remain missing even if there is another
     * bond for which a Pauling difference is available. */
    molecule_t* pt = parse_mol("[Pt]");
    molecule_t* og = parse_mol("[Og]CO");
    molecule_t* water = parse_mol("[2H]O[H]");
    ASSERT(pt && og && water, "atomic table probes");
    ASSERT(isnan(get_d(pt, "SandersonMeanEN")), "Pt has no tabulated Sanderson value");
    ASSERT(isfinite(get_d(pt, "EffectivePolarizabilityDensity")), "Pt density is available");
    ASSERT(isnan(get_d(og, "PaulingBondIonicityMean")), "missing EN in mean");
    ASSERT(isnan(get_d(og, "PaulingBondIonicityMax")), "missing EN in maximum");
    ASSERT(isnan(get_d(og, "EffectivePolarizabilityDensity")), "missing polarizability");
    double ion = 1. - exp(-0.25 * (3.44 - 2.2) * (3.44 - 2.2));
    ASSERT_NEAR(get_d(water, "PaulingBondIonicityMean"), ion, 1e-12, "two O-H bonds");
    ASSERT_NEAR(get_d(water, "SandersonMeanEN"), cbrt(2.592*2.592*3.654), 1e-12, "water");
    molecule_free(pt); molecule_free(og); molecule_free(water);

    molecule_t* fragment = parse_mol("[3*]CC");
    molecule_t* separate = parse_mol("[3*].CC");
    ASSERT(fragment && separate, "attachment point probes");
    ASSERT(isnan(get_d(fragment, "GraphCovalentDiameter")), "undefined bond length");
    ASSERT(isnan(get_d(fragment, "GraphCovalentSpanRatio")), "undefined total length");
    ASSERT_NEAR(get_d(separate, "GraphCovalentDiameter"), 1.52, 1e-12, "only C-C needs a radius");
    ASSERT_NEAR(get_d(separate, "GraphCovalentSpanRatio"), 1., 1e-12, "one defined bond");
    molecule_free(fragment); molecule_free(separate);

    /* Check lookup by unordered atomic numbers. B sorts before C and O. */
    molecule_t* borane = parse_mol("B(C)(C)C");
    molecule_t* acid = parse_mol("OB(O)O");
    ASSERT(borane && acid, "boron probe inputs");
    ASSERT_NEAR(get_d(borane, "WeakestBondEnergy"), 89., 1e-12, "B-C table entry");
    ASSERT_NEAR(get_d(borane, "EstimatedEnthalpyAtomization"), 3*89 + 9*99, 1e-12, "B-C and C-H");
    ASSERT_NEAR(get_d(acid, "EstimatedEnthalpyAtomization"), 3*125 + 3*111, 1e-12, "B-O and O-H");
    molecule_free(borane); molecule_free(acid);
    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "O=[N+]([O-])c1ccccc1",
        "CC(=O)[O-].[Na+]",
        "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[28], rev[28];
        const char* rev_names[28];
        for (int i = 0; i < NUM_PG; i++) rev_names[i] = PG_NAMES[NUM_PG - 1 - i];

        ASSERT(descriptors_compute_batch(mol, PG_NAMES, NUM_PG, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_PG, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_PG, "compute_all ok");

        for (int i = 0; i < NUM_PG; i++) {
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, PG_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_PG - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], PG_NAMES[i]) == 0) {
                    av = &all_vals[k];
                    break;
                }
            }
            ASSERT(av != NULL, "present in compute_all");
            ASSERT_NEAR(fwd[i].d, single.d, 1e-11, "fwd == single");
            ASSERT_NEAR(rv.d, single.d, 1e-11, "rev == single");
            ASSERT_NEAR(av->d, single.d, 1e-11, "all == single");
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
    if (rc == 0 && test_huckel_quantum_laws() != 0) rc = 1;
    if (rc == 0 && test_eem_bde_dispersion_and_vibrational() != 0) rc = 1;
    if (rc == 0 && test_atomic_table_inputs() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_physchem_graph: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}

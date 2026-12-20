"""Small positive and negative controls for structural counts."""
import pytest

from pycchem import Molecule


@pytest.mark.parametrize("name,positive,negative", [
    ("AcylHalide", "CC(=O)Cl", "ClCC=O"),
    ("Anhydride", "CC(=O)OC(C)=O", "CC(=O)OC"),
    ("Imine", "CC=NC", "NC(=N)N"),
    ("Oxime", "CC=NO", "CC=NOC"),
    ("Hydrazine", "CNN", "CN=NC"),
    ("Hydrazone", "CC=NN", "CC=NO"),
    ("Azo", "CN=NC", "CN=[N+]=[N-]"),
    ("Azide", "CN=[N+]=[N-]", "CC=[N+]=[N-]"),
    ("Azide", "C[N-][N+]#N", "C[N+]#N"),
    ("Diazo", "CC=[N+]=[N-]", "CN=[N+]=[N-]"),
    ("QuatAmmonium", "C[N+](C)(C)C", "C[NH+](C)C"),
    ("NOxide", "[O-][n+]1ccccc1", "C[N+](=O)[O-]"),
    ("NOxide", "C[N+](C)(C)[O-]", "CO[N+](=O)[O-]"),
    ("Sulfide", "CSC", "CC(=O)SC"),
    ("Disulfide", "CSSC", "CSC"),
    ("Sulfoxide", "CS(C)=O", "CS(C)(=O)=O"),
    ("Sulfoxide", "C[S+](C)[O-]", "CS(=O)O"),
    ("SulfonicAcid", "CS(=O)(=O)O", "OS(=O)(=O)O"),
    ("SulfonateEster", "CS(=O)(=O)OC", "COS(=O)(=O)OC"),
    ("Peroxide", "COOC", "COC"),
    ("Acetal", "COCOC", "OCO"),
    ("Hemiacetal", "COCO", "COCOC"),
    ("Enol", "C=CO", "Oc1ccccc1"),
    ("Thiourea", "NC(=S)N", "NC(=O)N"),
    ("Carbamate", "CNC(=O)OC", "CNC(=O)O"),
    ("Isocyanate", "CN=C=O", "COC#N"),
    ("Isothiocyanate", "CN=C=S", "CSC#N"),
    ("Phosphate", "COP(=O)(O)O", "CP(=O)(O)O"),
    ("Phosphonate", "CP(=O)(O)O", "CP(=O)(C)O"),
    ("Vinyl", "C=CC", "CC=CC"),
    ("Allyl", "C=CCO", "CC=CCCO"),
    ("Benzyl", "OCc1ccccc1", "Cc1ccccc1"),
    ("Pyrimidine", "n1cnccc1", "n1ccncc1"),
    ("Pyrimidine", "c1ncccn1", "n1ncccc1"),
    ("Pyridine", "n1ccccc1", "n1ncccc1"),
    ("Pyrrole", "c1cc[nH]c1", "c1nc[nH]c1"),
    ("Imidazole", "c1nc[nH]c1", "c1cc[nH]n1"),
    ("Oxazole", "o1cncc1", "o1nccc1"),
    ("Thiazole", "s1cncc1", "s1nccc1"),
    ("Triazole", "c1nn[nH]c1", "c1nn[nH]n1"),
    ("Tetrazole", "c1nn[nH]n1", "c1nn[nH]c1"),
    ("Epoxide", "C1CO1", "C1=CO1"),
    ("Aziridine", "C1CN1", "C1=CN1"),
    ("Cyclohexane", "C1CCCCC1", "C1CC=CCC1"),
    ("Piperidine", "N1CCCCC1", "O=C1CCCCN1"),
    ("Piperazine", "N1CCNCC1", "N1CNCCC1"),
    ("Morpholine", "N1CCOCC1", "N1COCCC1"),
    ("Pyrrolidine", "N1CCCC1", "N1CC=CC1"),
    ("THF", "O1CCCC1", "O1CC=CC1"),
    ("Lactam", "O=C1CCCCN1", "O=C1NCCN1"),
    ("Lactone", "O=C1CCCO1", "O=C1OC(=O)CC1"),
    ("BetaLactam", "O=C1CCN1", "O=C1CCCN1"),
])
def test_specificity(name, positive, negative):
    key = name + "Count"
    assert Molecule(positive).descriptor(key) == 1
    assert Molecule(negative).descriptor(key) == 0


@pytest.mark.parametrize("base,acid,base_sites,acid_sites", [
    ("CN", "C[NH3+]", (1, 1, 26.02), (1, 0, 27.64)),
    ("CNC", "C[NH2+]C", (1, 1, 12.03), (1, 0, 16.61)),
    ("CN(C)C", "C[NH+](C)C", (0, 1, 3.24), (1, 0, 4.44)),
    # RDKit's donor convention excludes protonated aromatic nitrogen.
    ("c1ccncc1", "c1cc[nH+]cc1", (0, 1, 12.89), (0, 0, 14.14)),
    ("CC(=N)N", "CC(=[NH2+])N", (2, 1, 49.87), (2, 0, 51.61)),
    ("NC(=N)N", "NC(=[NH2+])N", (3, 1, 75.89), (3, 0, 77.63)),
    ("CC(=O)[O-]", "CC(=O)O", (0, 2, 40.13), (1, 1, 37.30)),
    ("CS(=O)(=O)[NH-]", "CS(=O)(=O)N", (0, 2, 57.94), (1, 2, 60.16)),
])
def test_add_one_proton(base, acid, base_sites, acid_sites):
    sites = ["HBondDonorCount", "HBondAcceptorCount", "TPSA"]
    keys = sites + ["NetCharge", "HydrogenCount", "NumValenceElectrons", "NumRadicalElectrons",
                    "HeavyAtomMolWt", "ExactMass"]
    b, a = (Molecule(s).descriptors(keys) for s in (base, acid))
    for row, expected in ((b, base_sites), (a, acid_sites)):
        assert [row[k] for k in sites] == pytest.approx(expected, abs=1e-12, rel=0)
    for key in ("NetCharge", "HydrogenCount"):
        assert a[key] == b[key] + 1
    for key in ("NumValenceElectrons", "HeavyAtomMolWt", "NumRadicalElectrons"):
        assert a[key] == b[key]
    assert a["ExactMass"] - b["ExactMass"] == pytest.approx(1.007825032 - .000548579909, abs=1e-10)


@pytest.mark.parametrize("smiles,expected", [
    ("NCC(=O)O", dict(FormalChargeCount=0, HBondDonorCount=2, TPSA=63.32,
                     BasicNitrogenCount=1, AcidicOxygenCount=1, ZwitterionFlag=1, ChargeablePathSum=3)),
    ("[NH3+]CC(=O)[O-]", dict(FormalChargeCount=2, HBondDonorCount=1, TPSA=67.77,
                             BasicNitrogenCount=0, AcidicOxygenCount=1, ZwitterionFlag=1, ChargeablePathSum=3)),
    ("[NH4+].[O-]C(=O)C", dict(FormalChargeCount=2, AcidicOxygenCount=1, ZwitterionFlag=0,
                              ChargeablePathSum=0, AcidToBaseMinDist=0, FragmentCount=2)),
    ("C[N+](C)(C)C.[Cl-]", dict(QuaternaryAmmoniumCount=1, TertiaryAmineCount=0, HBondDonorCount=0,
                                HBondAcceptorCount=0, ZwitterionFlag=0, ChargeablePathSum=0)),
    ("[O-][n+]1ccccc1", dict(NOxideCount=1, AcidicOxygenCount=0, ZwitterionFlag=0)),
    ("C[N+](=O)[O-]", dict(NitroCount=1, AcidicOxygenCount=0, ZwitterionFlag=0)),
    ("NC(=N)N", dict(GuanidineCount=1, AmidineCount=0, BasicNitrogenCount=1, PrimaryAmineCount=0)),
    ("CC(=N)N", dict(GuanidineCount=0, AmidineCount=1, BasicNitrogenCount=1, PrimaryAmineCount=0)),
    ("CC(=O)N", dict(AmideCount=1, AmideNHCount=1, PrimaryAmineCount=0, BasicNitrogenCount=0)),
    ("Nc1ccccc1", dict(PrimaryAmineCount=1, WeaklyBasicCount=1, BasicNitrogenCount=0)),
])
def test_neutral_groups_and_opposite_sites(smiles, expected):
    expected["NetCharge"] = 0
    assert Molecule(smiles).descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("left,right,group,hbd,hba,tpsa", [
    ("CC(=O)C", "C=C(O)C", "KetoneCount", (0, 1), (1, 1), (17.07, 20.23)),
    ("O=c1cccc[nH]1", "Oc1ccccn1", "AmideNHCount", (1, 1), (1, 2), (32.86, 33.12)),
])
def test_tautomers_keep_distinct_sites(left, right, group, hbd, hba, tpsa):
    shared = ["HydrogenCount", "NumValenceElectrons", "ExactMass", "NetCharge"]
    a, b = Molecule(left), Molecule(right)
    assert a.descriptors(shared) == b.descriptors(shared)
    for i, mol in enumerate((a, b)):
        expected = {group: 1-i, "HydroxylCount": i, "HBondDonorCount": hbd[i],
                    "HBondAcceptorCount": hba[i], "TPSA": tpsa[i]}
        assert mol.descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("end,group,acidic,acceptors,donors", [
    ("C", "SulfoneCount", 0, 2, 0),
    ("N", "SulfonamideCount", 0, 2, 1),
    ("N(C)C", "SulfonamideCount", 0, 2, 0),
    ("O", "SulfonicAcidCount", 1, 2, 1),
    ("[O-]", None, 1, 3, 0),
    ("OC", "SulfonateEsterCount", 0, 3, 0),
])
def test_sulfonyl_spellings(end, group, acidic, acceptors, donors):
    groups = ("SulfoneCount", "SulfoxideCount", "SulfonamideCount", "SulfonicAcidCount",
              "SulfonateEsterCount")
    expected = {name: int(name == group) for name in groups}
    expected.update(AcidicOxygenCount=acidic, HBondAcceptorCount=acceptors, HBondDonorCount=donors,
                    AmideNHCount=int(end == "N"), SuperAcidicCount=int(end == "O"),
                    BioisostereAcidCount=acidic, SaltBridgePotentialCount=acidic,
                    NetCharge=-int(end == "[O-]"))
    for i, start in enumerate(("CS(=O)(=O)", "C[S+](=O)([O-])", "C[S+2]([O-])([O-])")):
        expected.update(DoubleBondCount=2-i, FormalChargeCount=(0, 2, 3)[i]-expected["NetCharge"])
        mol = Molecule(start + end)
        assert mol.descriptors(expected) == expected
        assert {k: v for k, v in mol.descriptors().items() if k in expected} == expected


@pytest.mark.parametrize("k", range(4))
def test_phosphate_protonation_series(k):
    arms = ["[O-]"]*k + ["O"]*(3-k)
    for i, center in enumerate(("P(=O)", "[P+]([O-])")):
        mol = Molecule(f"{center}({arms[0]})({arms[1]}){arms[2]}")
        expected = dict(PhosphateCount=1, PhosphonateCount=0, NetCharge=-k,
                        FormalChargeCount=k+2*i, HydrogenCount=3-k, NumValenceElectrons=32,
                        HydroxylCount=3-k, AcidicOxygenCount=3, StronglyAcidicCount=3-k,
                        HBondDonorCount=3-k, HBondAcceptorCount=1+k, DoubleBondCount=1-i)
        assert mol.descriptors(expected) == expected


@pytest.mark.parametrize("smiles,expected", [
    ("C1CC[S+2](C1)([O-])[O-]", dict(SulfoneCount=1, AcidicOxygenCount=0, FormalChargeCount=3)),
    ("O[S+2]([O-])([O-])O", dict(SulfonicAcidCount=0, AcidicOxygenCount=2, HBondAcceptorCount=2)),
    ("CS(=O)[O-]", dict(SulfonicAcidCount=0, AcidicOxygenCount=1, SulfoneCount=0)),
    ("NS(=O)[O-]", dict(AmideNHCount=0, SulfonamideCount=0, AcidicOxygenCount=1)),
    ("C[S+](C)[O-]", dict(SulfoxideCount=1, AcidicOxygenCount=0, HBondAcceptorCount=1)),
    ("C[P+]([O-])(O)O", dict(PhosphonateCount=1, AcidicOxygenCount=2, HBondAcceptorCount=1)),
    ("C[P+](C)(C)[O-]", dict(PhosphonateCount=0, BioisostereAcidCount=0, AcidicOxygenCount=0)),
    ("CO[P+]([O-])(OC)OC", dict(PhosphateCount=1, AcidicOxygenCount=0, HBondAcceptorCount=4)),
    ("COP(OC)OC", dict(PhosphateCount=0, AcidicOxygenCount=0)),
    ("C[P+](C)(C)C", dict(PhosphateCount=0, PhosphonateCount=0, AcidicOxygenCount=0)),
    ("CP(O)(O)O", dict(PhosphonateCount=0, AcidicOxygenCount=0)),
    ("OP(O)(O)O", dict(PhosphateCount=0, AcidicOxygenCount=0)),
    ("O[P+][O-]", dict(PhosphateCount=0, AcidicOxygenCount=0, StronglyAcidicCount=0)),
])
def test_oxo_specificity(smiles, expected):
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,potential,assigned", [
    ("C[S@+](=O)([O-])CC", 0, 0), ("C[S@+](=O)([18O-])CC", 1, 1),
    ("CS(=O)CC", 1, 0), ("CS(=O)[O-]", 0, 0),
    ("CO[P@](=O)([O-])OCC", 0, 0), ("CO[P@](=O)(O)OCC", 1, 1),
    ("CP(=O)([18O-])CC", 1, 0),
    ("OC(CS(=O)(=O)N)C[S+](=O)([O-])N", 0, 0),
    ("OC(CS(=O)(=O)N)C[S+](=O)([18O-])N", 2, 0),
])
def test_equivalent_oxo_ligands(smiles, potential, assigned):
    expected = dict(StereocenterCount=potential, ChiralCenterCount=assigned, ChiralCenters=assigned)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,sites,bases,bridges", [
    ("CN=C(N)C", 1, 1, 1), ("C/N=C(/N)C", 1, 1, 1), (r"C\N=C(/N)C", 1, 1, 1),
    ("NC(=N)N", 1, 1, 1), ("NC(=[NH2+])N", 1, 0, 1), ("NC(=N)NC(=N)N", 2, 2, 2),
    ("N=C=N", 0, 0, 0), ("CN=C=O", 0, 0, 0), ("CC(=O)N", 0, 0, 0),
    ("[O-][n+]1ccccc1", 0, 0, 0), ("C[N+](C)(C)[O-]", 0, 0, 0),
    ("C[N+](=O)[O-]", 0, 0, 0), ("C[N+](C)(C)C", 1, 0, 1),
    ("NCC(=O)O", 1, 1, 2), ("[NH3+]CC(=O)[O-]", 1, 0, 2),
    ("CS(=O)O", 0, 0, 1), ("CS(=O)[O-]", 0, 0, 1), ("C[S+](C)[O-]", 0, 0, 0),
    ("OP(=O)(O)O", 0, 0, 1), ("[O-][P+]([O-])([O-])[O-]", 0, 0, 1),
])
def test_ionizable_groups(smiles, sites, bases, bridges):
    expected = dict(CationPiDonorCount=sites, BasicNitrogenCount=bases,
                    SaltBridgePotentialCount=bridges)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,sites", [
    ("NS(=O)(=O)N", 2), ("N[S+2]([O-])([O-])N", 2),
    ("CS(=O)(=O)NS(=O)(=O)C", 1), ("C[S+](=O)([O-])NS(=O)(=O)C", 1),
    ("CS(=O)(=O)N(C)S(=O)(=O)C", 0), ("CS(=O)(=O)[N-]S(=O)(=O)C", 0),
    ("CC(=O)NS(=O)(=O)N", 2), ("CS(=O)(=O)N", 1), ("CS(=O)(=O)N(C)C", 0),
])
def test_sulfonamide_nh_sites(smiles, sites):
    expected = dict(AmideNHCount=sites, TotalAcidicFunctions=sites, HBondDonorCount=sites)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,count", [
    ("[NH2-]", 1), ("[H][N-][H]", 1), ("C[NH-]", 1), ("C[N-]C", 1),
    ("[CH3-]", 1), ("[C-]#C", 1), ("C[O-].[Na+]", 1),
    ("[C-]#[O+]", 0), ("[C-]#N", 0), ("[C-]#[N+]C", 0),
    ("CN=[N+]=[N-]", 0), ("C[N-][N+]#N", 0), ("[N-]=[N+]=[N-]", 0),
    ("CC=[N+]=[N-]", 0), ("C[CH-][N+]#N", 0), ("[O-]c1ccccc1", 0),
    ("[O-]C#N", 0), ("CC(=O)[O-]", 0), ("c1nnn[n-]1", 0),
    ("[N-]1C(=O)CCC1=O", 0), ("CS(=O)(=O)[N-]S(=O)(=O)C", 0),
])
def test_anionic_base_class(smiles, count):
    assert Molecule(smiles).descriptor("SuperBasicCount") == count


@pytest.mark.parametrize("smiles,count", [
    ("COC(=O)O", 1), ("COC(=O)OC", 0), ("C[O+]=C(O)C", 0), ("C[OH+]C(=O)O", 0),
])
def test_carbonate_and_oxonium_bridges(smiles, count):
    assert Molecule(smiles).descriptor("TotalAcidicFunctions") == count


@pytest.mark.parametrize("smiles,sites", [
    ("CS", 1), ("[H]SC", 1), ("[2H]SC", 1), ("SCCS", 2),
    ("C[S-]", 0), ("[SH-]", 0), ("S", 0), ("[SH]=O", 0),
    ("C=[SH]", 0), ("[SH]#C", 0), ("C[SH]=O", 0),
])
def test_terminal_sulfur_hydrogen(smiles, sites):
    expected = dict(ThiolCount=sites, WeaklyAcidicCount=sites, SulfurPiInteractionSites=sites)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,distance", [
    ("O=C(O)Cc1ccncc1", 6), ("O=C([O-])Cc1cc[nH+]cc1", 6),
    ("O=C(O)Cc1cc[n+]([O-])cc1", 0), ("O=C([O-])C.[nH+]1ccccc1", 0),
])
def test_basic_and_cationic_nitrogen_distance(smiles, distance):
    assert Molecule(smiles).descriptor("AcidToBaseMinDist") == distance


@pytest.mark.parametrize("smiles,hbd,hba,dyads,bridges", [
    ("OCCS", 2, 2, 1, 0), ("OCCO", 2, 2, 1, 0), ("OCc1ccco1", 1, 2, 1, 0),
    ("OCCCS", 2, 2, 0, 1), ("OCCCCS", 2, 2, 0, 1), ("OCCCCCS", 2, 2, 0, 0),
    ("OCC.CS", 2, 2, 0, 0), ("NC(=N)N", 3, 1, 2, 0), ("NC(=[NH2+])N", 3, 0, 0, 0),
    ("NC(=O)O", 2, 1, 2, 0), ("CS(=O)(=O)N", 1, 2, 2, 0),
    ("C[S+2]([O-])([O-])N", 1, 2, 2, 0),
])
def test_pairs_use_the_same_hbond_sites(smiles, hbd, hba, dyads, bridges):
    expected = dict(HBondDonorCount=hbd, HBondAcceptorCount=hba,
                    DonorAcceptorDyadCount=dyads, WaterBridgePotentialCount=bridges)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("x", ["S", "[Se]", "[Te]"])
def test_directional_single_bonds(x):
    columns = ["ChalcogenBondDonorCount", "IntramolChalcogenLockCount",
               "SulfurPiInteractionSites", "ChalcogenBondPotentialMax", "ChalcogenBondPotentialSum"]
    expected = Molecule(f"C{x}C=CO").descriptors(columns)
    assert expected["ChalcogenBondDonorCount"] == expected["IntramolChalcogenLockCount"] == 1
    assert expected["SulfurPiInteractionSites"] == int(x == "S")
    for form in (f"C{x}/C=C/O", fr"C{x}/C=C\O", fr"O\C=C\{x}C", f"[H]O/C=C/{x}C"):
        assert Molecule(form).descriptors(columns) == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("smiles,expected", [
    ("CCCCCC", dict(CoreSize=0, MurckoScaffold=0, TerminalChains=1, MaxTerminalLen=6)),
    ("CC(C)c1ccccc1", dict(TerminalChains=1, TerminalGroups=2, BranchChains=1, MaxTerminalLen=2)),
    ("c1ccccc1-c2ccccc2", dict(RingSystems=2, LinkerAtoms=0, LinkerBonds=1, RingBridges=1)),
    ("c1ccccc1CCOc2ccccc2", dict(MaxLinkerLength=3, LinkerBonds=4, LinkerHetero=1, LinkerAtoms=3)),
    ("O=C1CCCCN1", dict(CoreSize=6, MurckoScaffold=7, SideChainAtoms=0)),
    ("C1CCC2(CC1)CCCC2", dict(RingSystems=2, SpiroJunctions=1, FusedPairs=0)),
    ("c1ccccc1.c1ccccc1", dict(RingSystems=2, LinkerBonds=0, TerminalChains=0)),
])
def test_framework(smiles, expected):
    target = {"Frame_" + k: v for k, v in expected.items()}
    assert Molecule(smiles).descriptors(target) == target


@pytest.mark.parametrize("smiles,expected", [
    ("CCO", [0.348, 0.385, 0.375, 0.449, 0.205, 1.622]),
    ("c1ccccc1", [0.003, 0.137, 0.136, 0.577, 0.656, 2.944]),
    ("O=C1NC=CC=C1", [0.605, 0.759, 0.752, 1.113, 0.858, 4.276]),
    ("O=c1[nH]cccc1", [0.605, 0.759, 0.752, 1.113, 0.858, 4.276]),
    ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", [0.003, 1.312, 1.213, 0.996, 1.595, 9.567]),
    ("CC(=O)Oc1ccccc1C(=O)O", [0.591, 0.794, 0.792, 1.341, 0.824, 6.086]),
])
def test_abraham_solute_parameters(smiles, expected):
    names = ["MLFER_A", "MLFER_BH", "MLFER_BO", "MLFER_S", "MLFER_E", "MLFER_L"]
    mol = Molecule(smiles)
    assert mol.descriptors(names) == dict(zip(names, expected))
    assert [mol.descriptor(name) for name in names] == expected
    table = mol.descriptors()
    assert [table[name] for name in names] == expected

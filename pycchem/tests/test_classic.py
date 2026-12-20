"""Small fixed chemical controls. They run with just pycchem and pytest."""

import math

import pytest

from pycchem import Molecule, ParseError, canonicalize, sanitize


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6, 8, 12, 31, 64, 65, 128, 1000, 10000])
def test_linear_alkane(n):
    """Closed-form CnH(2n+2) counts, including the graph's size limit."""
    h = 2*n + 2
    expected = dict(CarbonCount=n, HeavyAtomCount=n, AtomCount=n, HydrogenCount=h,
                    ExplicitHCount=0, HeteroatomCount=0, TotalBondCount=n-1, SingleBondCount=n-1,
                    DoubleBondCount=0, TripleBondCount=0, RingCount=0, BranchPointCount=0,
                    TerminalAtomCount=2 if n > 1 else 0, Degree2AtomCount=max(n-2, 0),
                    MethylCount=2 if n > 1 else 0, MethyleneCount=max(n-2, 0),
                    SP3CarbonCount=n, FractionCSP3=1., RotatableBondCount=max(n-3, 0),
                    UnsaturationCount=0, NumValenceElectrons=4*n+h, NumRadicalElectrons=0,
                    HeavyAtomMolWt=12011*n/1000, MolecularWeight=(12011*n+1008*h)/1000,
                    ExactMass=(12000000000*n+1007825032*h)/1e9)
    assert Molecule("C"*n).descriptors(expected) == expected


@pytest.mark.parametrize("n", [3, 4, 5, 6, 7, 8, 12, 18, 30, 65, 100])
def test_cycloalkane(n):
    expected = dict(CarbonCount=n, HydrogenCount=2*n, RingAtomCount=n, ChainAtomCount=0,
                    TotalBondCount=n, SingleBondCount=n, RingBondCount=n, TerminalAtomCount=0,
                    RotatableBondCount=0, RingCount=1, AromaticRingCount=0, AliphaticRingCount=1,
                    SaturatedRingCount=1, CarbocycleCount=1, HeterocycleCount=0,
                    LargeRingCount=int(n >= 7), UnsaturationCount=1, NumValenceElectrons=6*n,
                    MacrocycleRingSize=n if n >= 12 else 0, LongestAliphaticChain=0,
                    HydrophobicPatchMaxSize=n, HydrophobicPatchCount=1, MaxHydrophobicSpan=n//2)
    assert Molecule("C1"+"C"*(n-1)+"1").descriptors(expected) == expected


@pytest.mark.parametrize("smiles,h,radicals,aromatic,doubles", [
    ("P1C=CC=C1", 5, 0, 5, 0), ("N1C=CC=C1", 5, 0, 5, 0),
    ("[N]1C=CC=C1", 4, 1, 0, 2), ("[O+]1C=CC=C1", 4, 1, 0, 2),
    ("b1ccccc1", 5, 0, 6, 0), ("[bH-]1ccccc1", 6, 0, 6, 0),
    ("[b-]1ccccc1", 5, 1, 0, 3), ("[c-]1ccccc1", 5, 0, 6, 0),
    ("[n+]1ccccc1", 5, 1, 0, 3), ("[P+]1=CC=CC=C1", 5, 1, 0, 3),
    ("c1cc[te]c1", 4, 0, 5, 0), ("[Se+]1=CC=CC=C1", 5, 0, 6, 0),
    ("[siH]1ccccc1", 6, 0, 6, 0), ("[SiH-]1=CC=CC=C1", 6, 0, 0, 3),
    ("[SiH+]1C=CC=CC=C1", 7, 0, 7, 0), ("[as]1ccccc1", 5, 0, 0, 3),
])
def test_ring_pi_donors(smiles, h, radicals, aromatic, doubles):
    expected = dict(HydrogenCount=h, NumRadicalElectrons=radicals, AromaticAtomCount=aromatic,
                    AromaticBondCount=aromatic, DoubleBondCount=doubles)
    for s in (smiles, canonicalize(smiles), canonicalize(smiles, kekulize=True)):
        assert Molecule(s).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,expected", [
    ("NC(=O)N", dict(AmideNHCount=2, AmideCount=1)),
    ("CC(=O)NC(=O)C", dict(AmideNHCount=1, AmideCount=2)),
    ("CC(=O)/NC", dict(AmideNHCount=1)),
    ("[2H]N([3H])C(=O)C", dict(AmideNHCount=1)),
    ("CC(=O)N(C)C", dict(AmideNHCount=0)),
    ("CC(=O)[NH-]", dict(AmideNHCount=0)),
    ("O=c1cccc[nH]1", dict(AmideNHCount=1)),
    ("CC(=S)N.CS(=O)(=O)N", dict(AmideNHCount=2)),
    ("[O-][S+](=O)(N)C", dict(AmideNHCount=1)),
    ("C[N+](C)(C)/C", dict(QuaternaryAmmoniumCount=1)),
    ("C[NH+](C)C", dict(QuaternaryAmmoniumCount=0)),
    ("Fc1ccccc1F", dict(FluorineAromaticCount=2)),
    ("F[n+]1ccccc1.F[b-]1ccccc1", dict(FluorineAromaticCount=0)),
    ("FC(F)(F)C(F)(F)F", dict(CF3GroupCount=2)),
    ("FC(F)F.FC(F)(F)F.[2H]C(F)(F)F", dict(CF3GroupCount=0)),
    ("c1ccccc1/c2ccccc2", dict(BiarylAxisCount=1, OrthoSubstitutedBiarylCount=0)),
    ("Cc1ccccc1-c2ccccc2C", dict(BiarylAxisCount=1, OrthoSubstitutedBiarylCount=1)),
    ("c1ccccc1-c2cccc3ccccc23", dict(BiarylAxisCount=1, OrthoSubstitutedBiarylCount=0)),
    ("Cc1ccc(-c2ccccc2)cc1", dict(BiarylAxisCount=1, OrthoSubstitutedBiarylCount=0)),
    ("C=C.CC=O.C#N.CS(=O)(=O)N", dict(MaxConjugatedSystemSize=0)),
    ("C=CC=C.CC(=O)N", dict(MaxConjugatedSystemSize=4)),
    ("CC(=O)N", dict(MaxConjugatedSystemSize=3)),
    ("CC(C)CC1CC1", dict(LongestAliphaticChain=3)),
    ("[CH2-]CC", dict(LongestAliphaticChain=3)),
    ("CCCCOCCCC", dict(LongestAliphaticChain=4, PolarClusterMaxSize=1,
                      HydrophobicPatchMaxSize=3, HydrophobicPatchCount=2,
                      MaxHydrophobicSpan=8, PolarAtomMeanShielding=4.)),
    ("OCOCO.[Na+]", dict(PolarClusterMaxSize=3, MaxPolarSeparation=4)),
    ("[Na+].[Cl-].CCC", dict(MaxPolarSeparation=0, MaxHydrophobicSpan=2,
                             HydrophobicPolarSegregation=0.)),
])
def test_simple_sites_and_chains(smiles, expected):
    for s in (smiles, canonicalize(smiles), canonicalize(smiles, kekulize=True)):
        assert Molecule(s).descriptors(expected) == expected


@pytest.mark.parametrize("n", [1, 2, 3, 7, 8, 9, 63, 64, 65, 256, 10000])
def test_simple_paths(n):
    counts = [max(0, n-k) for k in range(9)]
    expected = {f"MPC{k}": counts[k] for k in range(2, 9)}
    expected.update({f"PathCount{k}": counts[k] for k in range(1, 8)})
    expected.update({f"piPC{k}": math.log1p(counts[k]) for k in range(1, 9)})
    expected.update(TMPC8=sum(counts), TpiPC8=math.log1p(sum(counts)))
    assert Molecule("C"*n).descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


def test_large_branching_tree_paths():
    # Six children at each of four levels. The eighth-order paths
    # join leaves from distinct branches through the central vertex.
    s = "C"
    for _ in range(4):
        s = "[Fe]" + f"({s})"*5 + s
    n = sum(6**k for k in range(5))
    total = n*(n+1)//2  # diameter eight, exactly one path per pair including self
    expected = dict(TMPC8=total, TpiPC8=math.log1p(total), MPC8=math.comb(6, 2)*6**6,
                    MPC2=5433, PathCount2=5433., MPC3=9252, PathCount3=9252.)
    assert Molecule(s).descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("smiles,expected", [
    ("CCC.C", dict(MDEC_11=.5, MDEC_12=2., MDEC_22=0.)),
    ("C1CC1", dict(MDEC_22=3., MPC3=0, TMPC8=9, Has3Cycle=1.)),
    ("OC(O)O", dict(MDEO_11=1.5, MDEO_12=0.)),
    ("NCN", dict(MDEN_11=.5)),
    ("CCC.CCC", dict(MDEC_11=1., MDEC_12=4., MDEC_22=0.)),
    ("C#CC=C", dict(piPC1=math.log(7), piPC2=math.log(6), piPC3=math.log(7))),
    ("c1ccccc1", dict(MPC5=6, MPC6=0, piPC5=math.log1p(6*1.5**5))),
    ("C12C3C4C1C1C2C3C41", dict(MPC4=72, MPC6=96, MPC7=72, MPC8=0, Has4Cycle=1.)),
])
def test_distances_and_bond_weights(smiles, expected):
    assert Molecule(smiles).descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("n", [12, 64, 65, 500, 1500, 3000])
def test_distance_classes_on_linear_chains(n):
    m = n-2  # degree-two carbons
    pairs = math.comb(m, 2)
    # There are m-d internal pairs at distance d. Only the two
    # terminal-to-internal pairs at each lag contribute to GGI.
    logs = math.fsum((m-d)*math.log(d) for d in range(1, m))
    expected = dict(MDEC_11=1/(n-1), MDEC_12=2*m*math.exp(-math.lgamma(m+1)/m),
                    MDEC_22=pairs*math.exp(-logs/pairs))
    for k in range(1, 11):
        expected[f"GGI{k}"] = 2/(k+1)**2
        expected[f"JGI{k}"] = expected[f"GGI{k}"]/(n-k)
    expected["JGT10"] = math.fsum(expected[f"JGI{k}"] for k in range(1, 11))
    for s in ("C"*n, "C(" + "C"*(n//4) + ")" + "C"*(n-n//4-1)):
        values = Molecule(s).descriptors(expected)
        assert values == pytest.approx(expected, abs=1e-10, rel=0)


@pytest.mark.parametrize("n", [2, 3, 5, 12, 31, 64, 101])
def test_chain_eigenvector_and_mixtures(n):
    """The leading unit vector of a path is a single sine wave."""
    wave = [math.sqrt(2/(n+1))*math.sin(math.pi*i/(n+1)) for i in range(1, n+1)]
    ve = math.fsum(wave)
    vr = math.fsum(1/math.sqrt(x*y) for x, y in zip(wave, wave[1:]))
    chain = "C"*n
    for other, count, ties in (("", n, 1), ("." + chain, 2*n, 2), ("." + chain[:-1], 2*n-1, 1)):
        # A shorter chain has a strictly smaller spectral radius.
        # Equal paths share the unit norm.
        expected = dict(MaxEigenvectorCentrality=max(wave)/math.sqrt(ties),
                        VE1_A=ve*math.sqrt(ties), VE2_A=ve*math.sqrt(ties)/count,
                        VR1_A=vr*ties**1.5, VR2_A=vr*ties**1.5/count)
        got = Molecule(chain+other).descriptors(expected)
        assert got == pytest.approx(expected, abs=1e-11, rel=1e-11)


@pytest.mark.parametrize("smiles,minimum,rings", [
    ("c1ccncc1", 0, 0), ("NCCCc1ccncc1", 0, 0), ("NCC.c1ccccc1", 0, 0),
    ("NCc1ccccc1", 2, 0), ("NCCc1ccccc1", 3, 1), ("NCCCCCCc1ccccc1", 7, 1),
    ("NCCCCCCCc1ccccc1", 8, 0), ("NCC(c1ccccc1)c2ccccc2", 3, 2),
])
def test_nearest_aromatic_ring(smiles, minimum, rings):
    expected = dict(BasicToAromMinDist=minimum, BasicToAromSpanCount=rings)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,five,six,exposed,fraction", [
    ("O", 0, 0, 0, 0.), ("[OH-]", 0, 0, 0, 0.), ("[NH4+]", 0, 0, 1, 0.),
    ("OCCO", 1, 0, 0, 1.), ("OCCCO", 0, 1, 0, 1.), ("OCCCCO", 0, 0, 2, 0.),
    ("OCCS", 1, 0, 0, 1.), ("OCc1ccco1", 1, 0, 0, 1.), ("[2H]OCCS[H]", 1, 0, 0, 1.),
    ("OCC(O)CO", 2, 1, 0, 1.), ("OCCO.CO", 1, 0, 1, 2/3),
    ("N1CCNCC1", 0, 0, 2, 0.), ("O1CCCNCCC1", 0, 1, 0, 1.),
    ("OC#CO", 0, 0, 2, 0.), ("OCCC#N", 0, 0, 1, 0.),
    ("O=C(O)c1ccccc1O", 0, 2, 0, 1.), ("O=C(O)c1ccc(O)cc1", 0, 0, 2, 0.),
])
def test_donor_contacts(smiles, five, six, exposed, fraction):
    expected = dict(IMHB_5RingCount=five, IMHB_6RingCount=six, ExposedDonorCount=exposed,
                    ShieldedDonorFraction=fraction)
    for form in (smiles, canonicalize(smiles), canonicalize(smiles, kekulize=True)):
        assert Molecule(form).descriptors(expected) == expected


@pytest.mark.parametrize("forms,n1,n2,z1,z2,m1,m2,b", [
    (("[13CH3]C", "C[13CH3]", "[H][13C]([H])([H])C"), 2, 6, 6, 1,
     (12.011+13.00335484)/2, 1.008, 7),
    (("O[2H]", "[H]O[2H]", "[2H]O[H]"), 1, 2, 8, 1, 15.999, (1.008+2.014101778)/2, 2),
    (("c1ccccc1", "C1=CC=CC=C1", "[H]c1ccccc1"), 6, 6, 6, 1, 12.011, 1.008, 15),
])
def test_weighted_information_two_equivalence_classes(forms, n1, n2, z1, z2, m1, m2, b):
    t1, t2 = (-p*math.log2(p) for p in (n1/(n1+n2), n2/(n1+n2)))
    expected = {}
    for k in range(3):
        expected[f"MIC{k}"] = m1*t1 + m2*t2
        expected[f"ZMIC{k}"] = n1*z1*t1 + n2*z2*t2
        expected[f"BIC{k}"] = (t1+t2)/math.log2(b)
    values = [Molecule(s).descriptors(expected) for s in forms]
    assert values[0] == values[1] == values[2]
    assert values[0] == pytest.approx(expected, abs=1e-12, rel=0)


@pytest.mark.parametrize("smiles,bond_sum,classes", [
    ("c1ccoc1", 11, ((4, 4, 1), (2, 2, 4, 1), (2, 2, 2, 2, 1))),
    ("C1=COC=C1", 11, ((4, 4, 1), (2, 2, 4, 1), (2, 2, 2, 2, 1))),
    ("c1ccsc1", 11, ((4, 4, 1), (2, 2, 4, 1), (2, 2, 2, 2, 1))),
    ("n1ccccc1", 14, ((5, 5, 1), (5, 3, 2, 1), (3, 2, 2, 2, 1, 1))),
    ("c1ccc2ccccc2c1", 24, ((10, 8),)),
    ("O=c1cccc[nH]1", 15, ((5, 5, 1, 1),)),
])
def test_formal_bond_sum_and_aromatic_classes(smiles, bond_sum, classes):
    expected = {}
    for k, sizes in enumerate(classes):
        n = sum(sizes)
        entropy = sum(x/n*math.log2(n/x) for x in sizes)
        expected[f"BIC{k}"] = entropy/math.log2(bond_sum)
    for form in (smiles, canonicalize(smiles, kekulize=True)):
        assert Molecule(form).descriptors(expected) == pytest.approx(expected, abs=1e-12, rel=0)


def test_atomic_inputs_and_bonds():
    water = dict(SandersonMeanEN=(2.592**2*3.654)**(1/3),
                 PaulingBondIonicityMean=1 - math.exp(-.25*(3.44-2.20)**2),
                 PaulingBondIonicityMax=1 - math.exp(-.25*(3.44-2.20)**2),
                 GraphCovalentDiameter=0., GraphCovalentSpanRatio=0.)
    for s in ("O", "[H]O[H]", "[2H]O[3H]"):
        assert Molecule(s).descriptors(water) == pytest.approx(water, abs=1e-12, rel=0)
    assert math.isnan(Molecule("[Pt]").descriptor("SandersonMeanEN"))
    missing = ("SandersonMeanEN", "PaulingBondIonicityMean", "PaulingBondIonicityMax",
               "EffectivePolarizabilityDensity")
    assert all(map(math.isnan, Molecule("[Og]CO").descriptors(missing).values()))
    metric = ("GraphCovalentDiameter", "GraphCovalentSpanRatio")
    assert all(map(math.isnan, Molecule("[3*]CC").descriptors(metric).values()))
    assert tuple(Molecule("[3*].CC").descriptors(metric).values()) == (1.52, 1.)
    assert Molecule("B(C)(C)C").descriptor("WeakestBondEnergy") == 89.
    assert Molecule("B(O)(O)O").descriptor("EstimatedEnthalpyAtomization") == 3*125 + 3*111


@pytest.mark.parametrize("smiles,bonds,unsaturation", [
    ("C", (0, 0, 0, 0), 0),
    ("[H]C([H])([H])O[H]", (1, 0, 0, 0), 0),
    ("C/C=C/C", (2, 1, 0, 0), 1),
    ("C-1CCCCC/1", (6, 0, 0, 0), 1),
    ("C=1CCCCC=1", (5, 1, 0, 0), 2),
    ("C=1.C1", (0, 1, 0, 0), 1),
    ("C=C=C", (0, 2, 0, 0), 2),
    ("C#CC#N", (1, 0, 2, 0), 4),
    ("O=C=O", (0, 2, 0, 0), 2),
    ("C1=CCCCC1", (5, 1, 0, 0), 2),
    ("C1=CC=CC=C1", (0, 0, 0, 6), 4),
    ("c1ccccc1-c2ccccc2", (1, 0, 0, 12), 8),
    ("c1ccc2ccccc2c1", (0, 0, 0, 11), 7),
    ("c1cc[nH]c1", (0, 0, 0, 5), 3),
    ("[Na+].CC(=O)[O-]", (2, 1, 0, 0), 1),
    ("CC.C#N.C1CC1", (4, 0, 1, 0), 3),
])
def test_bond_order_accounting(smiles, bonds, unsaturation):
    names = ("SingleBondCount", "DoubleBondCount", "TripleBondCount", "AromaticBondCount")
    expected = dict(zip(names, bonds))
    expected.update(TotalBondCount=sum(bonds), GraphEdgeCount=sum(bonds), UnsaturationCount=unsaturation)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("opening,closing", [("=", "/"), ("#", "\\"), ("-", "="), ("=", "#")])
def test_inconsistent_ring_orders_rejected_in_both_directions(opening, closing):
    for a, b in ((opening, closing), (closing, opening)):
        with pytest.raises(ParseError, match="Inconsistent ring bond types"):
            Molecule(f"C{a}1CCCCC{b}1")


@pytest.mark.parametrize("smiles,positive,negative,net", [
    ("[Mg+2]", 1, 0, 2),
    ("[O-2]", 0, 1, -2),
    ("[Ca+2].[Cl-].[Cl-]", 1, 2, 0),
    ("[Fe+3].[Cl-]", 1, 1, 2),
    ("[H+].[Cl-]", 1, 1, 0),
    ("[Na+].[H-]", 1, 1, 0),
    ("[NH3+]CC(=O)[O-]", 1, 1, 0),
    ("CN(=O)=O", 1, 1, 0),
    ("[O-][n+]1ccccc1", 1, 1, 0),
])
def test_charged_atoms_and_net_charge(smiles, positive, negative, net):
    expected = dict(PositiveChargeCount=positive, PositiveChargeCenters=positive,
                    NegativeChargeCount=negative, NegativeChargeCenters=negative,
                    FormalChargeCount=positive+negative, NetCharge=net)
    assert Molecule(smiles).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,remaining", [
    ("[H]O[H]", 0), ("[H][NH3+]", 0), ("[H][n]1cccc1", 0), ("[H]Oc1ccccc1", 0),
    ("[H][13C]([H])([H])[H]", 0), ("[H]S([H])(C)C", 0), ("[H][C@](F)(C)Cl", 1),
    ("[H]O[2H]", 1), ("[3H]C([2H])([H])[H]", 2), ("[H+].[Cl-]", 1),
    ("[Na+].[H-]", 1), ("[H][H]", 2), ("[2H][H].O", 2),
    ("[H][Co]", 0), ("[FeH9][H]", 1), ("[Fe]" + "([H])"*9 + "[H]", 1),
])
def test_suppressing_h_preserves_composition(smiles, remaining):
    cols = """MolecularWeight HeavyAtomMolWt ExactMass HydrogenCount HeavyAtomCount
        NetCharge FormalChargeCount FragmentCount RingCount RingAtomCount RingBondCount
        TotalBondCount NumValenceElectrons NumRadicalElectrons ChiralCenterCount""".split()
    before = Molecule(smiles).descriptors(cols)
    result = Molecule(sanitize(smiles, operations="remove_h"))
    assert result.descriptors(cols) == before
    assert result.descriptor("ExplicitHCount") == remaining


def test_reordering_and_expanding_isotope_mixture_is_exact():
    parts = ["[13CH3]CO", "[2H]O[3H]", "[NH4+]", "[37Cl-]", "[Fe+2]", "[O-2]"] * 100
    a, b = ".".join(parts), ".".join(sorted(parts))
    expanded = b.replace("[NH4+]", "[H][N+]([H])([H])[H]")
    cols = ["MolecularWeight", "HeavyAtomMolWt", "ExactMass", "HydrogenCount", "NetCharge"]
    expected = Molecule(a).descriptors(cols)
    assert Molecule(b).descriptors(cols) == Molecule(expanded).descriptors(cols) == expected


@pytest.mark.parametrize("smiles,heavy,h,weight,heavy_weight,exact", [
    ("[12*]", 0, 0, 0, 0, 0),
    ("[3*]C", 1, 3, 15.035, 12.011, 15.023475096),
    ("[13*]C[12*]", 1, 2, 14.027, 12.011, 14.015650064),
    ("[3*]C(=O)N[1*]", 3, 1, 43.025, 42.017, 43.005813652),
    ("[999C]", 1, 0, 999, 999, 999),
])
def test_attachment_labels_and_unknown_isotope(smiles, heavy, h, weight, heavy_weight, exact):
    expected = dict(HeavyAtomCount=heavy, AtomCount=heavy, HeavyAtomCount2=heavy,
                    EState_nHeavy=heavy, HydrogenCount=h,
                    HeavyAtomDensity=heavy/weight if weight else 0,
                    MolecularWeight=weight, HeavyAtomMolWt=heavy_weight, ExactMass=exact)
    for form in (smiles, canonicalize(smiles)):
        assert Molecule(form).descriptors(expected) == expected


def test_attachment_points_are_vertices_but_do_not_inflate_element_counts():
    fragment = "[3*]C[12*]"
    expected = dict(GraphVertexCount=3, GraphEdgeCount=2, CarbonCount=1, HydrogenCount=2,
                    HeavyAtomCount=1, CarbonHeavyRatio=1, HeteroHeavyRatio=0)
    assert Molecule(fragment).descriptors(expected) == expected
    for parts in (fragment + ".CC", "CC." + fragment):
        assert sanitize(parts, operations="unsalt") == "CC"


@pytest.mark.parametrize("smiles,h,fragments,components,radicals,charge,heavy_mass,weight,exact", [
    ("[H][H].O", 4, 2, 1, 0, 0, 15.999, 20.031, 20.026214748),
    ("[H].[2H]", 2, 2, 0, 2, 0, 0, 3.022101778, 3.021926810),
    ("[2H][3H]", 2, 1, 0, 0, 0, 0, 5.030151056, 5.030151056),
    ("[H+].[Cl-]", 1, 2, 1, 0, 0, 35.453, 36.461, 35.976677712),
    ("[Na+].[H-]", 1, 2, 1, 0, 0, 22.99, 23.998, 23.997594312),
    ("[H+].C.[H+]", 6, 3, 1, 0, 2, 12.011, 18.059, 18.046950192 - 2*0.000548579909),
    ("[H-].[H-]", 2, 2, 0, 0, -2, 0, 2.016, 2.015650064 + 2*0.000548579909),
])
def test_detached_hydrogens(smiles, h, fragments, components, radicals, charge, heavy_mass, weight, exact):
    # All fragments in this panel have at most one heavy atom.
    expected = dict(HydrogenCount=h, HeavyAtomCount=components, FragmentCount=fragments,
                    ComponentCount=components, GraphVertexCount=components, GraphEdgeCount=0,
                    TotalBondCount=0, RingCount=0, UnsaturationCount=0, NumRadicalElectrons=radicals,
                    NetCharge=charge, MolecularWeight=weight, HeavyAtomMolWt=heavy_mass, ExactMass=exact)
    for form in (smiles, canonicalize(smiles), sanitize(smiles, operations="remove_h")):
        assert Molecule(form).descriptors(expected) == expected


@pytest.mark.parametrize("smiles,formula,charge,components,weight,exact", [
    ("C", {"Carbon": 1, "Hydrogen": 4}, 0, 1, 16.043, 16.031300128),
    ("O", {"Oxygen": 1, "Hydrogen": 2}, 0, 1, 18.015, 18.010564684),
    ("CCO", {"Carbon": 2, "Hydrogen": 6, "Oxygen": 1}, 0, 1, 46.069, 46.041864812),
    ("C1=CC=CC=C1", {"Carbon": 6, "Hydrogen": 6}, 0, 1, 78.114, 78.046950192),
    ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", {"Carbon": 8, "Hydrogen": 10, "Nitrogen": 4, "Oxygen": 2},
     0, 1, 194.194, 194.08037556),
    ("[Na+].[Cl-]", {"Sodium": 1, "Chlorine": 1}, 0, 2, 58.443, 57.95862196),
    ("[NH3+]CC(=O)[O-]", {"Carbon": 2, "Hydrogen": 5, "Nitrogen": 1, "Oxygen": 2},
     0, 1, 75.067, 75.0320284),
    ("CC(=O)[O-]", {"Carbon": 2, "Hydrogen": 3, "Oxygen": 2}, -1, 1, 59.044, 59.013852916),
    ("[O-]S(=O)(=O)[O-]", {"Oxygen": 4, "Sulfur": 1}, -2, 1, 96.063, 95.95282664),
    ("[13CH3]CO", {"Carbon": 2, "Hydrogen": 6, "Oxygen": 1}, 0, 1, 47.06135484, 47.045219652),
    ("[2H]O[2H]", {"Oxygen": 1, "Hydrogen": 2}, 0, 1, 20.027203556, 20.023118176),
    ("[HH]", {"Hydrogen": 2}, 0, 1, 2.016, 2.015650064),
    ("[2HH]", {"Hydrogen": 2}, 0, 1, 3.022101778, 3.021926810),
    ("[H+]", {"Hydrogen": 1}, 1, 1, 1.008, 1.007276452),
])
def test_composition(smiles, formula, charge, components, weight, exact):
    expected = {symbol + "Count": n for symbol, n in formula.items()}
    heavy = sum(formula.values()) - formula.get("Hydrogen", 0)
    expected.update(AtomCount=heavy, HeavyAtomCount=heavy, NetCharge=charge,
                    HeteroatomCount=heavy-formula.get("Carbon", 0), FragmentCount=components,
                    MolecularWeight=weight, ExactMass=exact)
    molecule = Molecule(smiles)
    batch = molecule.descriptors(expected)
    all_values = molecule.descriptors()
    for name, value in expected.items():
        assert batch[name] == pytest.approx(value, rel=0, abs=1e-8), name
        assert batch[name] == all_values[name] == molecule.descriptor(name)
    assert Molecule(canonicalize(smiles)).descriptors(expected) == pytest.approx(batch, rel=0, abs=1e-8)


@pytest.mark.parametrize("smiles,donors,acceptors,rotors,tpsa,extended", [
    ("O", 0, 0, 0, 31.50, 31.50),
    ("CCO", 1, 1, 0, 20.23, 20.23),
    ("CC(=O)O", 1, 1, 0, 37.30, 37.30),
    ("CC(=O)[O-]", 0, 2, 0, 40.13, 40.13),
    ("CC(=O)NC", 1, 1, 0, 29.10, 29.10),
    ("CCOC(=O)C", 0, 2, 1, 26.30, 26.30),
    ("CC#N", 0, 1, 0, 23.79, 23.79),
    ("C[N+]#[C-]", 0, 0, 0, 4.36, 4.36),
    ("[NH3+]CC(=O)[O-]", 1, 2, 1, 67.77, 67.77),
    ("[O-]S(=O)(=O)[O-]", 0, 4, 0, 80.26, 88.64),
    ("OP(=O)(O)O", 3, 1, 0, 77.76, 87.57),
])
def test_lipinski_and_ertl(smiles, donors, acceptors, rotors, tpsa, extended):
    targets = dict(HBondDonorCount=donors, HBondAcceptorCount=acceptors,
                   RotatableBondCount=rotors, TPSA=tpsa, ClassicalTPSA=extended)
    assert Molecule(smiles).descriptors(targets) == pytest.approx(targets, abs=1e-10, rel=0)


@pytest.mark.parametrize("smiles,values", [
    ("CC(C)(C)C", dict(QuaternaryCarbonCount=1, Degree4AtomCount=1, BranchPointCount=1)),
    ("CC(C)(C)O", dict(QuaternaryCarbonCount=0, Degree4AtomCount=1, MethylCount=3)),
    ("FC(F)(F)F", dict(QuaternaryCarbonCount=0, Degree4AtomCount=1, HalogenCount=4)),
    ("N#CC#N", dict(NitrileCount=2, TripleBondCount=2, SPCarbonCount=2, UnsaturationCount=4)),
    ("C[N+]#[C-]", dict(NitrileCount=0, TripleBondCount=1, FormalChargeCount=2, NetCharge=0)),
    ("[Na+].[C-]#N", dict(NitrileCount=0, FragmentCount=2, UnsaturationCount=2)),
    ("C=C(O)O", dict(EnolCount=2, HydroxylCount=2, DoubleBondCount=1)),
    ("CC(=O)OC(C)=O", dict(AnhydrideCount=1, EsterCount=0, EtherCount=0, CarbonylCount=2)),
    ("CC(=O)NC", dict(AmideCount=1, SecondaryAmineCount=0, KetoneCount=0)),
    ("CC(C)=O", dict(KetoneCount=1, AldehydeCount=0, AmideCount=0, CarbonylCount=1)),
    ("NC(=O)N", dict(UreaCount=1, AmideCount=1, PrimaryAmineCount=0)),
    ("C1OS1", dict(HeterocycleCount=1, Ring3Count=1, RingAtomCount=3, RingBondCount=3)),
    ("c1ccccc1", dict(AromaticBondCount=6, SingleBondCount=0, DoubleBondCount=0, UnsaturationCount=4)),
    ("C12C3C4C1C1C2C3C41", dict(RingCount=6, Ring4Count=6, UnsaturationCount=5)),
    ("[CH3]", dict(NumRadicalElectrons=1, NumValenceElectrons=7, FractionCSP3=0)),
    ("[H+].[Cl-]", dict(NumValenceElectrons=8, ValenceDensity=8, FormalChargeCount=2)),
    ("[HH]", dict(WCLogP=.246, MolarRefractivity=2.114, ExplicitHCount=1)),
    ("[H][H]", dict(WCLogP=.246, MolarRefractivity=2.114, ExplicitHCount=2)),
    ("CC(=[OH+])O", dict(WCLogP=.0667, MolarRefractivity=15.2456)),
    ("[OH+]=N", dict(WCLogP=.12127, MolarRefractivity=4.6555)),
    ("C=[C+]C", dict(WCLogP=.99549, MolarRefractivity=14.544)),
    ("C=C(n1cccc1)n1cccc1", dict(WCLogP=2.08339, MolarRefractivity=48.53)),
    ("[CH2]C=C", dict(NumRadicalElectrons=1, ConjugatedAtomCount=0, SP3CarbonCount=1)),
    ("[CH2-]C=C", dict(NumRadicalElectrons=0, ConjugatedAtomCount=3, SP2CarbonCount=3)),
    ("C[OH+]S(=O)(=O)C", dict(SulfonateEsterCount=0)),
])
def test_counterexamples(smiles, values):
    assert Molecule(smiles).descriptors(values) == pytest.approx(values, abs=1e-10, rel=0)


@pytest.mark.parametrize("left,right", [
    ("CCO", "[H]OC([H])([H])C([H])([H])[H]"),
    ("[NH4+]", "[H][N+]([H])([H])[H]"),
    ("[HH]", "[H][H]"),
    ("[2HH]", "[2H][H]"),
    ("c1ccccc1", "C1=CC=CC=C1"),
    ("[C@H](F)(C)C(O)[C@@H](F)C", "F[C@@H](C)C(O)[C@@H](F)C"),
])
def test_alternate_smiles(left, right):
    cols = """HydrogenCount HeavyAtomCount TotalBondCount RingCount SingleBondCount
        DoubleBondCount AromaticBondCount MolecularWeight ExactMass HeavyAtomMolWt
        NumValenceElectrons NumRadicalElectrons FractionCSP3 NetCharge TPSA
        HBondDonorCount HBondAcceptorCount RotatableBondCount UnsaturationCount
        StereocenterCount ChiralCenterCount WCLogP MolarRefractivity LabuteASA""".split()
    a, b = [Molecule(s).descriptors(cols) for s in (left, right)]
    assert a == pytest.approx(b, rel=0, abs=1e-9)

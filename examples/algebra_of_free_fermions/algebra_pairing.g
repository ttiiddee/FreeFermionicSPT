# Algebra of free fermions, Sec. IV E: the two spin-half S2 superconductors.
# The trivial and odd pairings change the mixed cocycle with particle-hole C.
# C^2 = +1, and the three-dimensional spatial action is retained in both cases.
# ReadPackage("freefermionicSPT", "examples/algebra_of_free_fermions/algebra_pairing.g");
if LoadPackage("freefermionicSPT") <> true then
    Error("Load freefermionicSPT and its required GAP packages first");
fi;

s2Point := CrystallinePointGroupSn(2);;
s2OddCharacter := GroupHomomorphismByImages(s2Point, Group([[-1]]),
    GeneratorsOfGroup(s2Point), List(GeneratorsOfGroup(s2Point), g -> [[-1]]));;
s2EvenInfo := TenfoldSymmetryInfo(s2Point, [0,1,0], 1);;
s2OddInfo := TenfoldSymmetryInfo(s2Point, [0,1,0], 1, s2OddCharacter);;
s2Even := TwistedGroupCliffordAlgebra(s2EvenInfo);;
s2Odd := TwistedGroupCliffordAlgebra(s2OddInfo);;

# 0 denotes Z and 1 denotes a trivial coordinate in ClassificationInfo.
Print("S2 spin-half, trivial pairing: ", ClassificationInfo(s2Even), "\n");
Print("S2 spin-half, odd pairing:     ", ClassificationInfo(s2Odd), "\n");
Print("Clifford generators (negative, positive): ", WhichCliffordAlgebra(s2Odd), "\n");
Print("Real/complex Bott factors, even: ", ClassificationSymmetryClass(s2Even), "\n");
Print("Real/complex Bott factors, odd:  ", ClassificationSymmetryClass(s2Odd), "\n");

# Full graded WA decomposition and an actual generator representation.
# A canonical basis may differ from the tensor-product basis printed in the paper.
s2Decomposition := Z2WedderburnDecomposition(s2Odd);;
s2Rep := Hamiltonians(s2Odd)[1];;
Print("Odd-pairing WA components: ", Length(s2Decomposition), "\n");
Print("Dirac internal dimension: ", Length(s2Rep.M), "\n");
Print("Mass grading M (the reference for the relative reader):\n");
Display(s2Rep.M);
# The reference-flip convention reads -M relative to M as the positive generator.
s2ReferenceClass := RSClassifyMass(s2Odd, s2Rep, s2Rep.M);;
s2FlippedClass := RSClassifyMass(s2Odd, s2Rep, -s2Rep.M);;
Print("Reference class: ", s2ReferenceClass.coordinates, "\n");
Print("Flipped mass class: ", s2FlippedClass.coordinates, "\n");
# Inspect s2Rep.gensCl and s2Rep.gensG for the full Dirac/symmetry matrices.

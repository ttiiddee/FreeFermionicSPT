# Boundary-state paper: mobile and constrained point anomalies.
# Sources: main-text eqs. S6 mobile subgroups and S4 constrained subgroups;
# SM, Examples with Mobile 0-Dimensional Anomaly and Similar Examples ... .
# ReadPackage("freefermionicSPT", "examples/anomaly_patterns/boundary_s4_s6.g");
if LoadPackage("freefermionicSPT") <> true then
    Error("Load freefermionicSPT and its required GAP packages first");
fi;

# A spinless S4 superconductor with trivial pairing, class D.
s4Spec := rec(template:="point", group:="S4", lift:="spinless", azClass:="D");;
s4Patterns := AnomalyPatterns(s4Spec);;
s4Data := AnomalyPatternData(s4Patterns);;
Print("S4 bulk coordinate moduli: ", s4Data.classification, "\n");
Print("S4 pattern generators (computed here):\n");
for boundaryRow in s4Data.patterns do
    if boundaryRow.computed then Print(boundaryRow.name, ": ", boundaryRow.generators, "\n");
    else Print(boundaryRow.name, ": unresolved\n"); fi;
od;

# Test joint gapping on the pole-connecting graph, rather than just its endpoints.
s4Path := AnomalyPatternMassTest(s4Patterns, "X5", [1]);;
Print("S4 generator [1], X5 status: ", s4Path.status, "\n");
if s4Path.status="computed" then
    Print("Path exists after stable branch changes: ", s4Path.exists, "\n");
    Print("Equation delta + a*D = 0: delta=", s4Path.delta,
          ", D=", s4Path.equationRows, "\n");
fi;

# Spin-half S6 with the nontrivial sign pairing. Full physical symmetry is retained.
s6Point := CrystallinePointGroupSn(6);;
s6Pairing := GroupHomomorphismByImages(s6Point, Group([[-1]]),
    GeneratorsOfGroup(s6Point), List(GeneratorsOfGroup(s6Point), g -> [[-1]]));;
s6Info := TenfoldSymmetryInfo(s6Point, [0,1,0], 1, s6Pairing);;
s6Patterns := AnomalyPatterns(TwistedGroupCliffordAlgebra(s6Info));;
s6Data := AnomalyPatternData(s6Patterns);;
Print("S6 bulk coordinate moduli: ", s6Data.classification, "\n");
Print("S6 pattern generators (computed here):\n");
for boundaryRow in s6Data.patterns do
    if boundaryRow.computed then Print(boundaryRow.name, ": ", boundaryRow.generators, "\n");
    else Print(boundaryRow.name, ": unresolved\n"); fi;
od;
s6Path := AnomalyPatternMassTest(s6Patterns, "X5", [2,0]);;
Print("S6 class [2,0], X5 status: ", s6Path.status, "\n");
if s6Path.status="computed" then
    Print("Path exists after stable branch changes: ", s6Path.exists, "\n");
    Print("Equation delta + a*D = 0: delta=", s6Path.delta,
          ", D=", s6Path.equationRows, "\n");
fi;
# This decides stable graph compatibility; it does not construct a mass field.

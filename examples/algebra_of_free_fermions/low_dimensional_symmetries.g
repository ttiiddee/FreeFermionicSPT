# User-run walkthrough of low-dimensional symmetry input, without a batch calculation.
# ReadPackage("freefermionicSPT", "examples/algebra_of_free_fermions/low_dimensional_symmetries.g");
# Catalog and invariant-subspace conventions are explained in the GAP manual.
if LoadPackage("freefermionicSPT") <> true then
    Error("Load freefermionicSPT and its required GAP packages first");
fi;

Print("1D ordinary point groups: ", PointGroupNames(1), "\n");
Print("2D ordinary point groups (HM): ",
      PointGroupNames(2 : notation := "Hermann-Mauguin"), "\n");
Print("2D ordinary point groups (Schoenflies): ",
      PointGroupNames(2 : notation := "Schoenflies"), "\n");
Print("1D magnetic point groups (HM): ", MagneticPointGroupNames(1), "\n");
Print("2D magnetic point-group count: ", Length(MagneticPointGroupNames(2)), "\n");

# Both naming systems select the same matrices in the chosen dimension.
Print("Planar 4mm / C4v names: ", PointGroupData("4mm",2).catalog.names, "\n");

# A native planar point group with the usual class-AII electron input.
# C4v is the Schoenflies name of the embedding with a trivial normal direction;
# its real-space matrices here are 2-by-2. The HM input "4mm" works identically.
lowDimPlane := BuildSymmetryInfo(rec(
    template := "point", group := "C4v", catalogDimension := 2,
    lift := "spin-half", azClass := "AII"
));;

# Only the combined antiunitary reflection is present in this native line group.
lowDimMagnet := BuildSymmetryInfo(rec(
    template := "magnetic-point", group := "m'", catalogDimension := 1,
    lift := "spin-half"
));;

# The xy plane of this parent retains a pure-spin reflection as a group element.
# Its spatial image is trivial, but the full group has order two.
lowDimSpin := BuildSymmetryInfo(rec(
    template := "spin-point", group := "1.1.1.P@xy", catalogDimension := 2,
    lift := "spin-half"
));;

# Compare a three-dimensional mirror restricted to its fixed xy plane.
# This differs from a native 2D mirror, which reflects points within the plane.
lowDimAmbient := BuildSymmetryInfo(rec(
    template := "point", group := "Cs", dimension := 2,
    lift := "spin-half"
));;

lowDimInputs := [
    ["native planar C4v / 4mm, AII", lowDimPlane],
    ["native magnetic line m'", lowDimMagnet],
    ["finite spin parent on xy", lowDimSpin],
    ["ambient Cs on its fixed plane", lowDimAmbient]
];;
for lowDimRow in lowDimInputs do
    lowDimInfo := lowDimRow[2];;
    lowDimReport := ValidateSymmetryInfo(lowDimInfo);;
    Print(lowDimRow[1], ": dimension=", Dimension(lowDimInfo.V),
          ", normal group order=", Size(lowDimInfo.construction.normalGroup),
          ", spatial image order=", Size(Group(lowDimInfo.construction.realSpace)),
          ", valid=", lowDimReport.valid, "\n");
    if not lowDimReport.valid then Error(lowDimReport.errors); fi;
od;
# The resulting records are ready for TwistedGroupCliffordAlgebra.
# They specify allowed symmetry data; no particular Hamiltonian was supplied.

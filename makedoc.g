# Compile the native GAP manual from maintained sources in doc/autodoc/ and lib/.
if fail = LoadPackage("AutoDoc", "2018.02.14") then
    Error("AutoDoc version 2018.02.14 or newer is required.");
fi;

AutoDoc(rec(
    scaffold := true,
    autodoc := rec(
        files := ["doc/autodoc/manual.autodoc", "doc/autodoc/anomaly_data.autodoc",
                  "doc/autodoc/symmetry_templates.autodoc", "doc/autodoc/symmetry_catalogs.autodoc",
                  "doc/autodoc/real_space.autodoc",
                  "examples/real_space_computation/tutorial_chain_with_onsite_defect.g",
                  "python/real_space/examples/tutorial_chain_with_onsite_defect.py"],
        scan_dirs := ["lib"]
    ),
    gapdoc := rec(
        scan_dirs := ["lib"],
        LaTeXOptions := rec(LateExtraPreamble := "\\usepackage{fvextra}\n\\fvset{breaklines=true,breakanywhere=true}")
    )
));
QUIT;

# Compile the native GAP manual from maintained sources in doc/ and lib/.
if fail = LoadPackage("AutoDoc", "2018.02.14") then
    Error("AutoDoc version 2018.02.14 or newer is required.");
fi;

AutoDoc(rec(
    scaffold := true,
    autodoc := rec(
        files := ["doc/manual.autodoc", "doc/symmetry_templates.autodoc",
                  "doc/symmetry_catalogs.autodoc", "doc/real_space.autodoc",
                  "doc/anomaly_patterns.autodoc", "doc/anomaly_data.autodoc"],
        scan_dirs := ["lib"]
    ),
    gapdoc := rec(
        scan_dirs := ["lib"],
        LaTeXOptions := rec(LateExtraPreamble := "\\usepackage{fvextra}\n\\fvset{breaklines=true,breakanywhere=true}")
    )
));
QUIT;

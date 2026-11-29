# Native 2D C4v, spin-half, class AII: one complete anomaly calculation.
# Catalog/export functions are loaded with the package; this file is an example.
if LoadPackage("freefermionicSPT") <> true then
    Error("Load freefermionicSPT and its required GAP packages first");
fi;

lowDimJobs := LowDimensionalAnomalyInputs(2, "point");;
lowDimJob := First(lowDimJobs,
    job -> job.Gcry="C4v" and job.spin=1 and job.azClass="AII");;
lowDimResult := CalculateLowDimensionalAnomalyInput(lowDimJob);;
Print(lowDimResult.id, " complete=", lowDimResult.complete, "\n");
Print(List(lowDimResult.anomalypatterns, pattern ->
    [pattern.name, pattern.KGroup]), "\n");

# Optional explicit export (the directory must already exist):
# FileString("my-result.json", LowDimensionalAnomalyJSON(lowDimResult));
# CalculateLowDimensionalAnomalyCatalog(1, "all", "my-results");

# Native one- and two-dimensional symmetry catalog declarations.

# Internal data. Installation preserves the existing explicit immutability rules.
DeclareGlobalVariable("FFSPTSTLowDimCatalogSource");
DeclareGlobalVariable("FFSPTSTLowDimPointCatalogData");
DeclareGlobalVariable("FFSPTSTLowDimMagneticCatalogData");

# Internal helpers; these names are not part of the public package API.
DeclareGlobalFunction("FFSPTSTLowDimEntry");
DeclareGlobalFunction("FFSPTSTLowDimPointEntry");
DeclareGlobalFunction("FFSPTSTLowDimMagneticEntry");
DeclareGlobalFunction("FFSPTSTLowDimPointGroup");

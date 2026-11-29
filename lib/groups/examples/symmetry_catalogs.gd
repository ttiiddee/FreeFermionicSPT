# Offline ordinary, magnetic, and finite-spin catalog interfaces.

#! @ChapterInfo Symmetry catalogs, Ordinary point groups
#! @Arguments [dimension]
#! @Returns a list of ordinary crystallographic point-group names
#! @Description List the catalog keys in the chosen spatial dimension.
#! @InsertChunk catalog point names usage
DeclareGlobalFunction("PointGroupNames");

#! @ChapterInfo Symmetry catalogs, Ordinary point groups
#! @Arguments name[, dimension]
#! @Returns a record with the group, exact spatial action and catalog entry
#! @Description Look up the ordinary point group specified by <A>name</A>.
#! @InsertChunk catalog point data usage
DeclareGlobalFunction("PointGroupData");

#! @ChapterInfo Symmetry catalogs, Magnetic point groups
#! @Arguments [dimension]
#! @Returns a list of magnetic Hermann–Mauguin names
#! @Description List the conventional magnetic point-group symbols for the chosen spatial dimension.
#! @InsertChunk catalog magnetic names usage
DeclareGlobalFunction("MagneticPointGroupNames");

#! @ChapterInfo Symmetry catalogs, Magnetic point groups
#! @Arguments name[, dimension]
#! @Returns a record with the group, spatial action, antiunitary grading and catalog entry
#! @Description Look up the magnetic point group specified by <A>name</A>.
#! @InsertChunk catalog magnetic data usage
DeclareGlobalFunction("MagneticPointGroupData");

#! @ChapterInfo Symmetry catalogs, Finite spin point groups
#! @Arguments [dimension]
#! @Returns a list of spin point-group metadata records
#! @Description Find finite spin point groups by their identifiers or their spatial parents.
#! @InsertChunk catalog spin list usage
DeclareGlobalFunction("FiniteSpinPointGroupCatalog");

#! @ChapterInfo Symmetry catalogs, Finite spin point groups
#! @Arguments id[, dimension]
#! @Returns a record with the group, spatial and spin actions, antiunitary grading and catalog entry
#! @Description Construct the finite spin point group for <A>id</A>.
#! @InsertChunk catalog spin data usage
DeclareGlobalFunction("FiniteSpinPointGroupData");

# Internal data. Installation preserves the existing explicit immutability rules.
DeclareGlobalVariable("FFSPTSTMagneticCatalogSource");
DeclareGlobalVariable("FFSPTSTMagneticCatalogData");
DeclareGlobalVariable("FFSPTSTSpinCatalogData");
DeclareGlobalVariable("FFSPTSTSpinContinuousIds");

# Internal helpers; these names are not part of the public package API.
DeclareGlobalFunction("FFSPTSTCatalogKey");
DeclareGlobalFunction("FFSPTSTCatalogMetadata");
DeclareGlobalFunction("FFSPTSTCatalogBlock");
DeclareGlobalFunction("FFSPTSTCatalogGroup");
DeclareGlobalFunction("FFSPTSTCatalogDimension");

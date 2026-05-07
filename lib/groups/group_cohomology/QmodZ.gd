# Q/Z elements
DeclareCategory( "IsQmodZElement", IsAdditiveElementWithInverse and IsAdditiveElementWithZero );

DeclareCategoryCollections( "IsQmodZElement" );

DeclareCategoryCollections( "IsQmodZElementCollection" );

# Any family with filter IsQmodZElement lies in IsQmodZElementFamily.
DeclareCategoryFamily( "IsQmodZElement" );

DeclareRepresentation( "IsQmodZElementRep", IsPositionalObjectRep, [ 1 ] );

#############################################################################
##
#V  QmodZ . . . . . . . . . . . . . . . . . .  additive group of Q/Z
##

DeclareCategory( "IsQmodZ", IsAdditiveGroup and IsQmodZElementCollection );

# QmodZObj( x )
# x is a rational number, it returns an element of QmodZ with x mod 1.
DeclareOperation( "QmodZObj", [ IsRat ] );

# QmodZObj( x )
# x is a ZmodnZObj, it returns an element of QmodZ with x/n mod 1.
DeclareOperation( "QmodZObj", [ IsZmodnZObjNonprime and IsModulusRep ] );

# QmodZObj( x )
# x is a finite field element Z/n, it returns an element of QmodZ with x/n mod 1.
DeclareOperation( "QmodZObj", [ IsFFE and IsInternalRep ] );

# AsCyclotomic( x )
# It returns a cyclotomic e^(i2pi * x). It works for elements of QmodZ, ZmodnZ and finte field. 
DeclareOperation( "AsCyclotomic", [ IsQmodZElement and IsQmodZElementRep ] );

DeclareOperation( "AsCyclotomic", [ IsZmodnZObjNonprime and IsModulusRep ] );

DeclareOperation( "AsCyclotomic", [ IsFFE and IsInternalRep ] );
# Elements
BIND_GLOBAL( "QmodZElementsFamily",
    NewFamily( "QmodZElementsFamily",
    IsQmodZElement,CanEasilySortElements,
    CanEasilySortElements ) );

QmodZElementsFamily!.typeOfQmodZObj := NewType( QmodZElementsFamily, IsQmodZElement and IsQmodZElementRep );

# QmodZObj( x )
# x is a rational number, it returns an element of QmodZ with x mod 1.
InstallMethod( QmodZObj, "for a rational number", [ IsRat ],
    function(x)
        return ObjByExtRep( QmodZElementsFamily, x );
    end 
);

# QmodZObj( x )
# x is a ZmodnZObj, it returns an element of QmodZ with x/n mod 1.
InstallMethod( QmodZObj, "for a ZmodnZ nonprime element", [ IsZmodnZObjNonprime and IsModulusRep ],
    function(x)
        return ObjByExtRep( QmodZElementsFamily, x![1]/Characteristic(x) );
    end 
);

# QmodZObj( x )
# x is a finite field element Z/n, it returns an element of QmodZ with x/n mod 1.
InstallMethod( QmodZObj, "for a FFE element", [ IsFFE and IsInternalRep ],
    function(x)
        return ObjByExtRep( QmodZElementsFamily, IntFFE(x)/Characteristic(x) );
    end 
);

InstallMethod( ObjByExtRep, "for a rational number", [ IsQmodZElementFamily, IsRat ],
    function(fam, x)
        local num, deno, rst;

        num := NumeratorRat(x);
        deno := DenominatorRat(x);
        rst := ( num mod deno )/deno;

        return Objectify( fam!.typeOfQmodZObj, [ rst ] );
    end 
);

InstallMethod( ExtRepOfObj, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ],
    function(x)
        return x![1];
    end 
);

InstallMethod( PrintObj, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ], 
    function(x)
        Print("QmodZObj", "(", x![1], ")");
    end 
);

InstallMethod( String, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ], 
    function(x)
        return Concatenation("QmodZObj", "(", String(x![1]), ")");
    end 
);

InstallMethod( \=,
    "for two QmodZ elements",
    IsIdenticalObj,
    [ IsQmodZElement and IsQmodZElementRep, IsQmodZElement and IsQmodZElementRep ],
    function( x, y ) return x![1] = y![1]; end );

InstallMethod( \<,
    "for two QmodZ elements",
    IsIdenticalObj,
    [ IsQmodZElement and IsQmodZElementRep, IsQmodZElement and IsQmodZElementRep ],
    function( x, y ) return x![1] < y![1]; end );

InstallMethod( \+,
    "for two QmodZ elements",
    IsIdenticalObj,
    [ IsQmodZElement and IsQmodZElementRep, IsQmodZElement and IsQmodZElementRep ],
    function( x, y )
    return QmodZObj( x![1] + y![1] ); end );

InstallMethod( \-,
    "for two QmodZ elements",
    IsIdenticalObj,
    [ IsQmodZElement and IsQmodZElementRep, IsQmodZElement and IsQmodZElementRep ],
    function( x, y )
    return QmodZObj( x![1] - y![1] ); end );

InstallMethod( ZeroOp, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ], 
    function(x)
        return QmodZObj(0);
    end 
);

InstallMethod( AdditiveInverseOp, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ], 
    function(x)
        return QmodZObj(-x![1]);
    end 
);

# AsCyclotomic( x )
# It returns a cyclotomic e^(i2pi * x). It works for elements of QmodZ, ZmodnZ and finte field. 
InstallMethod( AsCyclotomic, "for a QmodZ element", [ IsQmodZElement and IsQmodZElementRep ], 
    function(x)
        local p, q;

        x := x![1];
        p := NumeratorRat(x);
        q := DenominatorRat(x);
        return E(q)^p;
    end 
);

InstallMethod( AsCyclotomic, "for a ZmodnZ element", [ IsZmodnZObjNonprime and IsModulusRep ], 
    function(x)
        return AsCyclotomic(QmodZObj(x));
    end 
);

InstallMethod( AsCyclotomic, "for a finte field element", [ IsFFE and IsInternalRep ], 
    function(x)
        return AsCyclotomic(QmodZObj(x));
    end 
);

# Additive Group
BindGlobal( "QmodZ", Objectify( NewType(
    CollectionsFamily( QmodZElementsFamily ),
    IsQmodZ and IsAttributeStoringRep ),
    rec() ) );
SetName( QmodZ, "QmodZ" );
SetIsFinite( QmodZ, false );
SetIsWholeFamily( QmodZ, true );
SetRepresentative( QmodZ, QmodZObj(0) );
SetZero( QmodZ, QmodZObj(0) );

InstallMethod( \mod,
    "for `Rationals', and `Integers`",
    [ IsRationals, IsIntegers ],
    function( Q, Z ) return QmodZ; end );
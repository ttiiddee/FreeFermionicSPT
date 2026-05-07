################################################################
# AlgebraModuleHomomorphism

#R  IsAlgebraModuleGeneralMappingByImagesDefaultRep
##
##  is a default representation of algebra module general mappings between two
##  algebra modules $M$ and $N$ where $F$ is equal to the left acting
##  domain of $M$ and of $N$.
##
##  Algebra module generators of $M$ and $N$ images are stored in the attribute
##  `MappingGeneratorsImages'.
##
##  The general mapping is defined as the closure of the relation that joins
##  the $i$-th generator of $M$ and the $i$-th generator of $N$
##  w.r.t. linearity and multiplication.
##
##  It is handled using the attribute `AsLeftModuleGeneralMappingByImages'.
##

DeclareRepresentation( "IsAlgebraModuleGeneralMappingByImagesDefaultRep",
    IsAlgebraModuleGeneralMapping and IsAdditiveElementWithInverse
    and IsAttributeStoringRep, [] );

# AlgebraModuleGeneralMappingByImages( <M>, <N>, <gens>, <imgs> )
# This is copied from AlgebraGeneralMappingByImages.
InstallMethod( AlgebraModuleGeneralMappingByImages,
    "for two algebra modules and two homogeneous lists",
    [ IsAlgebraModule, IsAlgebraModule, IsHomogeneousList, IsHomogeneousList ],
    function(M, N, gens, imgs)
        local map, filter;

        # Handle the case that `gens' is a basis or empty.
        # We can form a left module general mapping directly.
        if IsBasis( gens ) or IsEmpty( gens ) then
            map:= LeftModuleGeneralMappingByImages( M, N, gens, imgs );
            SetIsAlgebraModuleGeneralMapping( map, true );
            
            return map;
        fi;
        # Check the arguments.
        if   Length( gens ) <> Length( imgs )  then
            Error( "<gens> and <imgs> must have the same length" );
        elif not IsSubset( M, gens ) then
            Error( "<gens> must lie in <M>" );
        elif not IsSubset( N, imgs ) then
            Error( "<imgs> must lie in <N>" );
        elif LeftActingDomain( M ) <> LeftActingDomain( N ) then
            Error( "<M> and <N> must have same left acting domain" );
        fi;

        # type setting
        filter:=IsSPGeneralMapping
            and IsAlgebraModuleGeneralMapping
            and IsAlgebraModuleGeneralMappingByImagesDefaultRep;

        # Make the general mapping.
        map:= Objectify( TypeOfDefaultGeneralMapping( M, N,filter),
                    rec(
                        # generators := gens,
                        # genimages := imgs
                    ) );
        SetMappingGeneratorsImages(map,[Immutable(gens),Immutable(imgs)]);

        # return the general mapping
        return map;
    end 
);

# LeftAlgebraModuleHomomorphismByImagesNC( <M>, <N>, <gens>, <imgs> )
InstallMethod( LeftAlgebraModuleHomomorphismByImagesNC, 
    "for two left algebra modules and two homogeneous lists",
    [ IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ],
    function(M, N, gens, imgs)
        local map;

        map := AlgebraModuleGeneralMappingByImages( M, N, gens, imgs );
        SetIsSingleValued( map, true );
        SetIsTotal( map, true );
        SetIsLeftAlgebraModuleHomomorphism( map, true );

        return map;
    end 
);

# LeftAlgebraModuleHomomorphismByImages( <M>, <N>, <gens>, <imgs> )
InstallMethod( LeftAlgebraModuleHomomorphismByImages, 
    "for two left algebra modules and two homogeneous lists",
    [ IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ],
    function(M, N, gens, imgs)
        local hom;

        hom := AlgebraModuleGeneralMappingByImages( M, N, gens, imgs );
        # IsMapping is IsGeneralMapping and IsTotal and IsSingleValued.
        # IsSingleValued automatically checks if hom is an algebra module homomorphism.
        if IsMapping( hom ) then
            return LeftAlgebraModuleHomomorphismByImagesNC( M, N, gens, imgs );
        else
            return fail;
        fi;
    end 
);

# AsLeftModuleGeneralMappingByImages( <alg_mod_gen_map> )
# This copied from AsLeftModuleGeneralMappingByImages for algebra.
# This can actually used determine whether the mapping is an algebra module homomorphism.
# AsLeftModuleGeneralMappingByImages can be used to apply the following proof strategy. If the map is not an alg hom, there exists a and m such that af(m) is not equal to f(am), so there exists a basis element b and n such that bf(n) is not equal to f(bn). The function first constructs a linear map by basis and images, then it extend the basis and images by bn for all basis vectors of A and M. Now the mapping maps bn both to bf(n) and f(bn), so it is not single valued as a linear map by images.
InstallMethod( AsLeftModuleGeneralMappingByImages,
    "for an algebra module general mapping by images",
    [ IsAlgebraModuleGeneralMapping and IsAlgebraModuleGeneralMappingByImagesDefaultRep ],
    function( alg_mod_gen_map )
        local 
            origgenerators,  # list of algebra generators of the preimage
            origgenimages,   # list of images of `origgenerators'
            generators,      # list of left module generators of the preimage
            genimages,       # list of images of `generators'
            M,               # source of the general mapping
            A,               # The acting algebra
            basisA,          # Basis of A
            action,          # left or right action of A
            maxdim,          # upper bound on the dimension
            MB,              # mutable basis of the preimage
            dim,             # dimension of the actual left module
            len,             # number of algebra generators
            i, j,            # loop variables
            gen,             # loop over generators
            prod,            #
            result;
        
        if IsLeftAlgebraModuleElementCollection(Source( alg_mod_gen_map )) then
                action := function(a, m)
                    return a^m;
                end;
        elif IsRightAlgebraModuleElementCollection(Source( alg_mod_gen_map )) then
                action := function(a, m)
                    return m^a;
                end;
        fi;

        M := MappingGeneratorsImages(alg_mod_gen_map);
        origgenerators := M[1];
        origgenimages := M[2];

        # Construct a basis and the image of the basis
        if IsBasis( origgenerators ) then
            generators := origgenerators;
            genimages  := origgenimages;
        else
            generators := ShallowCopy( origgenerators );
            genimages  := ShallowCopy( origgenimages );

            M := Source( alg_mod_gen_map );
            A := ActingAlgebra(M);
            basisA := Basis(A);

            if HasDimension( M ) then
                maxdim:= Dimension( M );
            else
                maxdim:= infinity;
            fi;

            MB:= MutableBasis( LeftActingDomain( M ), generators, Zero( M ) );
            dim:= 0;
            len:= Length( origgenerators );

            while dim < NrBasisVectors( MB ) and NrBasisVectors( MB ) < maxdim do
                # `MB' is a mutable basis of $A_i$.
                dim := NrBasisVectors( MB );

                for i in [1..len] do
                    gen := origgenerators[i];
                    for j in [1..Length(basisA)] do
                        prod := action(basisA[j], gen);
                        if not IsContainedInSpan( MB, prod ) then
                            Add( generators, prod );
                            Add( genimages, action(basisA[j], origgenimages[i]) );
                            CloseMutableBasis( MB, prod );
                        fi;
                    od;
                od;
            od;

        fi;

        # This part is used to check if the map is an algebra module homomorphism.
        if not (HasIsSingleValued( alg_mod_gen_map ) and IsSingleValued( alg_mod_gen_map )) then
            # TODO: This code below is far from optimal. Indeed, it would suffice to
            # loop over a basis; and we don't need to record all generator / image
            # pairs we obtain below, but rather only those that are not linearly
            # dependent on the already known pairs.
            len := Length( generators );
            for i in [ 1 .. Length(basisA) ] do
                for j in [ 1 .. len ] do
                Add( generators, action(basisA[i], generators[j]) );
                Add( genimages, action(basisA[i], genimages[j]) );
                od;
            od;
        fi;
        # Construct the left module (general) mapping.
        result := LeftModuleGeneralMappingByImages( M, Range( alg_mod_gen_map ), generators, genimages );

        # Transfer properties of alg_mod_gen_map to result (in particular whether this is
        # a homomorphism).
        if HasIsSingleValued( alg_mod_gen_map ) then
            SetIsSingleValued( result, IsSingleValued( alg_mod_gen_map ) );
        fi;
        if HasIsTotal( alg_mod_gen_map ) then
            SetIsTotal( result, IsTotal( alg_mod_gen_map ) );
        fi;

        return result;
    end 
);

# IsSingleValued( map )
# This can actually used determine whether the mapping is an algebra module homomorphism. See AsLeftModuleGeneralMappingByImages.
InstallMethod( IsSingleValued,
    "for algebra module general mapping by images",
    [ IsGeneralMapping and IsAlgebraModuleGeneralMappingByImagesDefaultRep ],
    function(map)
        local S;

        S:=Source(map);
        # rewriting to left modules is not feasible for infinite dimensional
        # domains
        if not IsFiniteDimensional(S) then
            TryNextMethod();
        fi;

        return IsSingleValued( AsLeftModuleGeneralMappingByImages( map ) );
    end 
);

# PreImagesRange( map )
InstallMethod( PreImagesRange,
    "for an algebra module by images",
    [ IsGeneralMapping and IsAlgebraModuleGeneralMappingByImagesDefaultRep ],
    function( map )
        local asmap;
        if HasAsLeftModuleGeneralMappingByImages( map ) then
            asmap:= AsLeftModuleGeneralMappingByImages( map );
            if IsLinearGeneralMappingByImagesDefaultRep( asmap )
                and IsBound( asmap!.basispreimage ) then
                return SubAlgebraModule( Source( map ),
                                    asmap!.basispreimage, "basis" );
            fi;
        fi;

        return SubAlgebraModule( Source( map ), MappingGeneratorsImages(map)[1]);
    end 
);

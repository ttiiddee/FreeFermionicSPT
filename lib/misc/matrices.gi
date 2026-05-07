InstallValue( GetHTensorHCache, [] );

# GetHTensorH( )
# Get the isomorphism from H\otimes H to M_4(R)
InstallGlobalFunction( GetHTensorH,
    function()
        local one, zero, I2, sX, isY, sZ, H, gensH, I, J, HH, gens, imgs, matalg, iso, iso_inv;

        if IsBound(GetHTensorHCache[1]) then
            return GetHTensorHCache[1];
        fi;

        # Pauli matrices
        one := 1;
        zero := 0;
        I2 := [[one,zero],[zero,one]]; sX := [[zero,one],[one,zero]]; isY := [[zero,one],[-one,zero]]; sZ := [[one,zero],[zero,-one]];

        H := RealZ2NDivisionAlgebra(3, [], []);
        gensH := GeneratorsOfD0(H);
        I := gensH[1];
        J := gensH[2];
        HH := TensorProductOfAlgebraWithOne(H, H);
        gens := [];
        imgs := [];
        Add(gens, AlgebraTensorElement(HH, [I, One(H)]));
        Add(imgs, KroneckerProduct(isY, sZ));
        Add(gens, AlgebraTensorElement(HH, [J, One(H)]));
        Add(imgs, KroneckerProduct(isY, sX));
        Add(gens, AlgebraTensorElement(HH, [One(H), I]));
        Add(imgs, KroneckerProduct(sZ, isY));
        Add(gens, AlgebraTensorElement(HH, [One(H), J]));
        Add(imgs, KroneckerProduct(sX, isY));

        matalg := RealCyclotomics^[4,4];
        iso := AlgebraWithOneHomomorphismByImages(HH, matalg, gens, imgs);
        iso_inv := AlgebraWithOneHomomorphismByImages(matalg, HH, imgs, gens);
        SetInverseGeneralMapping(iso, iso_inv);

        GetHTensorHCache[1] := iso;

        return iso;
    end 
);
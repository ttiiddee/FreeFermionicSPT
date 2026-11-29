# Dixon's construction from a multiplicity-one linear constituent.
# The matrix coefficient and Gram formula follow GAP 4.14.0, lib/ctblgrp.gi
# (GAP developers, including Alexander Hulpke; GPL-2.0-or-later).
# The choices below are made in the order of words in the input generators.

BindGlobal("FFSPTDixonGroupOrder", function(G, generators)
    local elements, index, element, generator, product;
    elements := [One(G)];
    index := NewDictionary(One(G), true);
    AddDictionary(index, One(G), 1);
    for element in elements do
        for generator in generators do
            product := element * generator;
            if LookupDictionary(index, product) = fail then
                Add(elements, product);
                AddDictionary(index, product, Length(elements));
            fi;
        od;
    od;
    return rec(elements := elements, index := index);
end);

# A cyclic subgroup suffices when a generator has a simple eigenvalue.
# Try larger orders first, then earlier words and smaller root exponents.
BindGlobal("FFSPTDixonLine", function(G, chi, ordered)
    local elements, orders, order, k, g, powers, values, root, exponent,
          theta, classes, class, keys, subgroups, H, key, indices, members,
          characters, linear, weights, best, bestKey;
    elements := ordered.elements;
    orders := List(elements, Order);
    for order in Reversed(Set(orders)) do
        if order = 1 then break; fi;
        root := E(order);
        for k in Positions(orders, order) do
            g := elements[k];
            powers := List([0..order-1], i -> g^i);
            values := List(powers, h -> h^chi);
            for exponent in [0..order-1] do
                theta := List([0..order-1], i -> root^(i*exponent));
                if Sum([1..order], i -> values[i] * ComplexConjugate(theta[i])) = order then
                    return rec(members := powers, weights := theta);
                fi;
            od;
        od;
    od;

    # A noncyclic subgroup can have a multiplicity-one linear character even
    # when no single element has a simple eigenvalue. Name a subgroup by the
    # sorted word positions of its elements, independently of GAP's ordering
    # of conjugacy classes of subgroups and their representatives.
    classes := ConjugacyClassesSubgroups(G);
    subgroups := [];
    for class in classes do
        H := Representative(class);
        # A subgroup line generates the representation, so its index is at
        # least the degree. Cyclic subgroups were exhausted above.
        if Size(H) * chi[1] <= Size(G) and not IsCyclic(H) then
            keys := List(AsList(class), U ->
                Set(AsList(U), h -> LookupDictionary(ordered.index, h)));
            Add(subgroups, Minimum(keys));
        fi;
    od;
    Sort(subgroups);
    for indices in subgroups do
        members := elements{indices};
        H := Subgroup(G, members);
        characters := Filtered(Irr(H), ch -> ch[1] = 1);
        values := List(members, h -> h^chi);
        best := fail;
        bestKey := fail;
        for linear in characters do
            weights := List(members, h -> h^linear);
            if Sum([1..Length(members)], i -> values[i] * ComplexConjugate(weights[i])) = Size(H) then
                key := List(weights, DescriptionOfRootOfUnity);
                if best = fail or key < bestKey then
                    best := weights;
                    bestKey := key;
                fi;
            fi;
        od;
        if best <> fail then return rec(members := members, weights := best); fi;
    od;
    return fail;
end);

BindGlobal("FFSPTDeterministicDixon", function(chi)
    local G, generators, images, ordered, line, values, coefficient, basis,
          frame, gram, trial, candidate, visited, h, inverseGram, change, hom;
    G := UnderlyingGroup(chi);
    generators := GeneratorsOfGroup(G);
    if IsEmpty(generators) then generators := [One(G)]; fi;
    if chi[1] = 1 then
        images := List(generators, g -> [[g^chi]]);
    else
        ordered := FFSPTDixonGroupOrder(G, generators);
        line := FFSPTDixonLine(G, chi, ordered);
        if line = fail then
            Error("FreeFermionicSPT: Dixon found no multiplicity-one linear constituent on a subgroup of ", G, " for ", chi);
        fi;
        # alpha(t) = sum_h theta(h) chi(h^-1 t^-1), evaluated exactly.
        values := [];
        coefficient := function(t)
            local i, inverse;
            i := LookupDictionary(ordered.index, t);
            if not IsBound(values[i]) then
                inverse := t^-1;
                values[i] := Sum([1..Length(line.members)], j ->
                    line.weights[j] * (LeftQuotient(line.members[j], inverse)^chi));
            fi;
            return values[i];
        end;
        basis := [];
        visited := BlistList([1..Length(ordered.elements)], []);
        for candidate in ordered.elements do
            if visited[LookupDictionary(ordered.index, candidate)] then continue; fi;
            # One vector per right coset suffices: multiplying its representative
            # on the left by h only multiplies the vector by theta(h).
            for h in line.members do
                visited[LookupDictionary(ordered.index, h*candidate)] := true;
            od;
            frame := Concatenation(basis, [candidate]);
            trial := List(frame, x -> List(frame, y -> coefficient(y/x)));
            if RankMat(trial) = Length(frame) then
                basis := frame;
                gram := trial;
                if Length(basis) = chi[1] then break; fi;
            fi;
        od;
        if Length(basis) <> chi[1] then Error("FreeFermionicSPT: incomplete Dixon basis"); fi;
        inverseGram := gram^-1;
        images := List(generators, g ->
            List(basis, x -> List(basis, y -> coefficient(y*g^-1/x))) * inverseGram);
        if ValueOption("unitary") = true then
            change := CholeskyDecomp(gram);
            if change = fail then Error("FreeFermionicSPT: cannot realize a unitary Dixon basis"); fi;
            images := List(images, m -> m^change);
        fi;
    fi;
    hom := GroupHomomorphismByImagesNC(G, Group(images), generators, images);
    SetIsSurjective(hom, true);
    return hom;
end);

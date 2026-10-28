# It returns a subposet Y of X that for each y in Y, we have y < x for some x in X. 
# Handle x given as a list (subset).
InstallMethod(ElementsBelow,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_below_lists;
    subset_S := Set(S); # Deduplicate and sort with Set.
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    # Take the union of the element sets of the lower sets for each element.
    elements_below_lists := List(subset_S, y -> Set(ElementsBelow(X, y)));
    return SubPoset(X, Union(elements_below_lists));
end);

# Handle x given as a subposet.
InstallMethod(ElementsBelow,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    # Extract the subposet elements and call the IsList method above.
    return ElementsBelow(X, Set(Y));
end);

# Handle x given as a list (subset).
InstallMethod(ElementsStrictlyBelow,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_strictly_below_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_strictly_below_lists := List(subset_S, y -> Set(ElementsStrictlyBelow(X, y)));
    return SubPoset(X, Union(elements_strictly_below_lists));
end);

# Handle x given as a subposet.
InstallMethod(ElementsStrictlyBelow,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsStrictlyBelow(X, Set(Y));
end);

# Handle x given as a list (subset).
InstallMethod(ElementsAbove,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_above_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_above_lists := List(subset_S, y -> Set(ElementsAbove(X, y)));
    return SubPoset(X, Union(elements_above_lists));
end);

# Handle x given as a subposet.
InstallMethod(ElementsAbove,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsAbove(X, Set(Y));
end);

# Handle x given as a list (subset).
InstallMethod(ElementsStrictlyAbove,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_strictly_above_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_strictly_above_lists := List(subset_S, y -> Set(ElementsStrictlyAbove(X, y)));
    return SubPoset(X, Union(elements_strictly_above_lists));
end);

# Handle x given as a subposet.
InstallMethod(ElementsStrictlyAbove,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsStrictlyAbove(X, Set(Y));
end);
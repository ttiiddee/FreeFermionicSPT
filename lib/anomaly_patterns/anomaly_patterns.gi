# AnomalyPatterns( set, rel )
# set is a list of anomaly patterns.
# Each element of rel must be a pair [x,y] representing a covering relation x > y, where x and y are elements in set.
InstallMethod( AnomalyPatterns, "for a TwistedGroupCliffordAlgebra", [ IsList, IsList ],
    function(set, rel)
        local rst;

        if not IsAnomalyPatternCollection(set) then
            Error("AnomalyPatterns: set must be a collection of anomaly pattern.");
        fi;
        rst := PosetByCoveringRelations(set, rel);
        SetFilterObj(rst, IsAnomalyPatterns);

        return rst;
    end 
);

# AnomalyPattern( fam, name )
InstallMethod( AnomalyPattern, "for a String", [ IsFamily, IsString ],
    function(fam, name)
        local rst;
        
		rst := Objectify( 
			NewType(fam, IsAnomalyPattern and IsAnomalyPatternRep),
			rec()
		);

        SetName(rst, name);

        return rst;
    end 
);

# GetAnomalyPatternByName( aps, name )
InstallMethod( GetAnomalyPatternByName, "for a AnomalyPatterns and a string", [ IsAnomalyPatterns, IsString ], 
    function(aps, name)
        local aps_set, ap;

        aps_set := Set(aps);
        ap := First(aps_set, x -> Name(x) = name);

        return ap;
    end 
);

InstallMethod( String, "for a anomaly pattern", [ IsAnomalyPattern ], 
    function(ap)
        local str;

        str := Name(ap);
        if HasKGroup(ap) then
            str := Concatenation(str, "done");
        fi;

        return str;
    end 
);

InstallMethod( \<, "for two anomaly patterns", [ IsAnomalyPattern, IsAnomalyPattern ], 
    function(ap1, ap2)
        return Name(ap1) < Name(ap2);
    end 
);

InstallMethod( \=, "for two anomaly patterns", [ IsAnomalyPattern, IsAnomalyPattern ], 
    function(ap1, ap2)
        # Two anomaly patterns are equal iff they are the same object.
        return IsIdenticalObj(ap1, ap2);
    end 
);

# KGroup( ap )
# It returns GetKGroup(ap)().
InstallMethod( KGroup, "for a anomaly pattern", [ IsAnomalyPattern ], 
    function(ap)
        return GetKGroup(ap)();
    end 
);

# CalculationOfAnomalyPatterns( aps )
# It calculates the anomaly patterns.
InstallMethod( CalculationOfAnomalyPatterns, "for a AnomalyPatterns", [ IsAnomalyPatterns ], 
    function(aps)
        CalculationProcessOfAnomalyPatterns(aps)();
        ClosureOfAnomalyPatterns(aps);
        if ValueOption("massRefinement") <> false and
           HasAnomalyPatternAlgebra(aps) and HasAnomalyPatternGeometry(aps) and
           not ForAll(Set(aps),HasKGroup) then
            RefineAnomalyPatternsByMasses(aps);
        fi;
        # Always propagate the final exact results, even after an unresolved
        # reference search or when every expensive method was skipped.
        ClosureOfAnomalyPatterns(aps);
        
        return ForAll(Set(aps), x -> HasKGroup(x));
    end 
);

# ClosureOfAnomalyPatterns( aps )
# It calculates the classification from the poset structure.
InstallMethod( ClosureOfAnomalyPatterns, "for a AnomalyPatterns", [ IsAnomalyPatterns ],
    function(aps)
        # aps is the AnomalyPatterns, which is a poset of AnomalyPattern.
        # Each element in the poset aps is a AnomalyPattern.
        # AnomalyPattern has an attribute called KGroup.
        # For two anomaly patterns with X < Y, the group of them has K_X > K_Y. All KGroups are subgroup of a total group, the poset relation < of the KGroup is just the subgroup.
        # KGroup has been calculated for several anomaly patterns. Our task is to determine part of the remaining KGroup from the poset relation.
        
        # About AnomalyPattern
        # It has an attribute called KGroup. This an finitely generated additive group defined by myself, it is not the usual group. You can use "=" to determine whether two subgroups are equal.
        # About AnomalyPatterns
        # This is a poset. Poset comes from a package which is not very well-written. So Poset is not a collection, you need to use Set(P) to get underlying lists of elements.
        # Ordering(P)(x, y) gives a function, if x > y, it returns true, otherwise false.
        # SubPoset(P, x) can be used to construct a subposet. But Parent doesn't work.

        # About the algorithm
        # Step 1: Start with an anomaly pattern x that doesn't HasKGroup.
        # Step 2: Find the upper covers of x, then calculate the addition of their KGroups. Find the lower covers of x, then calculate the intersection of their KGroups. The upper and lower covers could be empty. In that cases, we should use the trivial KGroup and the total KGroup.
        # Notes on Step 2: UpperCovers( X, x ). Returns the upper covers of the element x in the poset X. LowerCovers( X, x ). Returns the lower covers of the element x in the poset X. You can use A1 + A2 to get the addition of the KGroups. You can use Intersection(A1, A2) to get the intersection of KGroups. The Parent(A) of any KGroup A is the total KGroup, each KGroup is the subgroup of that group. The trivial KGroup can be obtained by SubFGAb(A, []), A must be the total KGroup.
        # Step 3: The addition and intersection forms a lower and upper bound of the KGroup of x, if they are equal, then the value of the KGroup of x is determined.
        # Notes on Step 2: You can use A1 = A2 to determine whether A1 and A2 are the same.
        # You only need to imply above algorithm for each anomaly pattern x that doesn't HasKGroup once, here is the reason: The question is a extension problem, S is a subposet of X, S->Y is a poset map, we want to extend it to X. If you add a new element x that has the same lower and upper bounds to S, then you can easily prove it will not affect the bound of other elements, since the intersection and addition of lower and upper covers are just colimit and limit in the subgroup poset of the total KGroup. They are equivalent to the colimit and limit of all elements below and above, therefore, adding x to S will not change the bound of other elements.
        local elements, known_elements, total_KGroup, trivial_KGroup, 
              x, S_x, u_covers, l_covers, lower_bound, upper_bound, u, l;
        
        # Poset is not a collection, use Set to get the underlying list of elements
        elements := Set(aps);
        
        # Find all elements that already have a KGroup assigned
        known_elements := Filtered(elements, HasKGroup);
        
        # If no elements have a KGroup, we cannot deduce anything, so we exit
        if IsEmpty(known_elements) then
            return;
        fi;
        
        # The Parent of any KGroup is the total KGroup
        total_KGroup := Parent(KGroup(known_elements[1]));
        
        # The trivial KGroup is obtained by passing an empty list of generators
        trivial_KGroup := SubFGAb(total_KGroup, []);
        
        # Step 1: Iterate through each anomaly pattern x that doesn't HasKGroup
        for x in elements do
            if not HasKGroup(x) then
                
                # Construct a subposet S_x containing all known elements and x.
                # This ensures UpperCovers and LowerCovers return the closest 
                # elements that actually have a KGroup.
                S_x := SubPoset(aps, Set(Concatenation(known_elements, [x])));
                
                # Step 2: Find the upper and lower covers of x in this subposet
                u_covers := UpperCovers(S_x, x);
                l_covers := LowerCovers(S_x, x);
                
                # Calculate the addition of the KGroups of upper covers (Lower Bound)
                # If u_covers is empty, it naturally defaults to the trivial_KGroup
                lower_bound := trivial_KGroup;
                for u in u_covers do
                    lower_bound := lower_bound + KGroup(u);
                od;
                
                # Calculate the intersection of the KGroups of lower covers (Upper Bound)
                # If l_covers is empty, it naturally defaults to the total_KGroup
                upper_bound := total_KGroup;
                for l in l_covers do
                    upper_bound := Intersection(upper_bound, KGroup(l));
                od;

                SetLowerBoundKGroup( x, lower_bound );
                SetUpperBoundKGroup( x, upper_bound );

                # Step 3: If the lower and upper bounds are equal, the KGroup is determined
                if lower_bound = upper_bound then
                    # In GAP, attributes are assigned using their automatic setter Set<AttributeName>
                    SetKGroup(x, lower_bound);
                fi;
                
            fi;
        od;

        return aps;
    end 
);

# ClosureOfAnomalyPatterns( aps )
# It calculates the classification from the poset structure.
InstallMethod( ClosureOfAnomalyPatterns, "for a AnomalyPatterns", [ IsAnomalyPatterns ], -1,
    function(aps)
        # aps is the AnomalyPatterns, which is a poset of AnomalyPattern.
        # Each element in the poset aps is a AnomalyPattern.
        # AnomalyPattern has an attribute called KGroup.
        # For two anomaly patterns with X < Y, the group of them has K_X > K_Y. All KGroups are subgroup of a total group, the poset relation < of the KGroup is just the subgroup.
        # KGroup has been calculated for several anomaly patterns. Our task is to determine part of the remaining KGroup from the poset relation.
        # If there are two two anomaly pattern X and Y with the same KGroup K_X = K_Y, then any elements between X and Y have KGroup to be K_X (or K_Y). 
        
        # About AnomalyPattern
        # It has an attribute called KGroup. This an finitely generated additive group defined by myself, it is not the usual group. You can use "=" to determine whether two subgroups are equal.
        # About AnomalyPatterns
        # This is a poset. Poset comes from a package which is not very well-written. So Poset is not a collection, you need to use Set(P) to get underlying lists of elements.
        # Ordering(P)(x, y) gives a function, if x > y, it returns true, otherwise false.
        # SubPoset(P, x) can be used to construct a subposet. But Parent doesn't work.

        # About the algorithm
        # Step 1: Find out all anomaly patterns that HasKGroup. And we partition them by whether they have the same KGroup.
        # Step 2: For one such partition S, we calculate the $U(S) = \{x \in aps \mid \exists x_0 \in S, x_0 \le x\}$ and $L(S) = \{x \in aps \mid \exists x_1 \in S, x \le x_1\}$. 
        # Step 3: The subset we want to find is just $U(S) \cap L(S)$, we set their KGroup to be the same as the KGroup of anomaly patterns in S.
        # Notes on Step 2: We have ElementsBelow ElementsAbove ElementsStrictlyBelow and ElementsStrictlyAbove to get $U$ and $L$. The input is a poset and a subposet (or a list).
        # Notes on Step 3: To get the intersection of P1 and P2, we need to use the its := Intersection( Set(P1), Set(P2)), then we use SubPoset(aps, its).
        # There is a special requirement that the KGroup always has a lower bound of zero group. So if there is an anomaly pattern X that K_X = 0, then all Y > X should have K_Y < K_X = 0, so K_Y = 0. You can use IsTrivial to determine whether the additive group is zero group.
        # Similarly, the KGroup has an upper bound, which is the Parent of the subgroup.

        local elements, has_kgroup_elems, trivial_elems, parent_elems, 
              U_trivial, L_parent, partitions, part, x, y, k_val, 
              S, U_S, L_S, its, its_poset;
        
        elements := Set(aps);
        has_kgroup_elems := Filtered(elements, HasKGroup);
        
        # --- SPECIAL REQUIREMENT 1: Lower bound (Zero group) ---
        # If K_X = 0, then for all Y > X, K_Y <= K_X = 0, so K_Y = 0.
        trivial_elems := Filtered(has_kgroup_elems, x -> IsTrivial(KGroup(x)));
        if Length(trivial_elems) > 0 then
            # ElementsAbove gets all Y >= X
            U_trivial := ElementsAbove(aps, trivial_elems);
            k_val := KGroup(trivial_elems[1]);
            for y in Set(U_trivial) do
                if not HasKGroup(y) then
                    SetKGroup(y, k_val);
                fi;
            od;
        fi;
     
        # --- SPECIAL REQUIREMENT 2: Upper bound (Parent group) ---
        # If K_X = Parent(K_X), then for all Y < X, K_Y >= K_X = Parent, so K_Y = Parent.
        parent_elems := Filtered(has_kgroup_elems, x -> KGroup(x) = Parent(KGroup(x)));
        if Length(parent_elems) > 0 then
            # ElementsBelow gets all Y <= X
            L_parent := ElementsBelow(aps, parent_elems);
            k_val := KGroup(parent_elems[1]);
            for y in Set(L_parent) do
                if not HasKGroup(y) then
                    SetKGroup(y, k_val);
                fi;
            od;
        fi;
    
        # --- ORIGINAL ALGORITHM ---
        # Re-fetch elements that have KGroup since the special requirements likely added new ones
        has_kgroup_elems := Filtered(elements, HasKGroup);
        
        # Step 1: Partition by KGroup
        partitions := [];
        for x in has_kgroup_elems do
            k_val := KGroup(x);
            part := First(partitions, p -> p.kgroup = k_val);
            
            if part = fail then
                Add(partitions, rec(kgroup := k_val, elems := [x]));
            else
                Add(part.elems, x);
            fi;
        od;
        
        # Step 2 & 3: Process each partition S
        for part in partitions do
            S := part.elems;
            
            # Step 2: Calculate U(S) and L(S)
            U_S := ElementsAbove(aps, S);
            L_S := ElementsBelow(aps, S);
            
            # Step 3: The subset we want to find is U(S) \cap L(S)
            its := Intersection( Set(U_S), Set(L_S) );
            its_poset := SubPoset(aps, its);
            
            # Set their KGroup to be the same as the KGroup of anomaly patterns in S
            for x in Set(its_poset) do
                if not HasKGroup(x) then
                    SetKGroup(x, part.kgroup);
                fi;
            od;
        od;
        
        return aps;
    end 
);

# Symmetry templates

`BuildSymmetryInfo(spec)` converts a physical symmetry specification into the existing `rec(G,s,h,omega,V)` format, ready for `TwistedGroupCliffordAlgebra`. The template layer handles the group, antiunitary operations, spin lift, and superconducting pairing; the algebra interface is unchanged.

```gap
LoadPackage("freefermionicSPT");
info := BuildSymmetryInfo(rec(
    template := "point",
    group := "C4v",
    lift := "spin-half",
    azClass := "AII"
));
check := ValidateSymmetryInfo(info);
if not check.valid then Error(check.errors); fi;
A := TwistedGroupCliffordAlgebra(info);
```

## Templates and inputs

| `template` | Required input | Meaning |
| --- | --- | --- |
| `"point"` | `group` | A point-group name or an existing `CrystallinePointGroup...` object; `azClass` selects an existing tenfold-way preset |
| `"magnetic-point"` | A catalog `group` name, or explicit `group`, `realSpace`, `antiunitary` | A finite magnetic point group, its real-space action, and its unitary/antiunitary grading |
| `"spin-point"` | A catalog `group` ID, or explicit `group`, `realSpace`, `spinSpace` | A finite spin point group with independently specified real-space and magnetic-moment actions |
| `"custom"` | `data` | Validate complete existing symmetry data without adding symmetry operations |

Ordinary point groups accept all 32 crystallographic Schoenflies names and common Hermann-Mauguin aliases, such as `"C4v"`, as well as existing group objects. Magnetic and spin point groups can be selected from the bundled catalogs or supplied explicitly. Catalog selections determine their ambient actions, so direct action overrides are rejected. Use `dimension` and `spatialBasis` to restrict these actions to an invariant spatial subspace.

The supported Schoenflies names are listed below. Names are case-insensitive, and `C3i` is an alias for `S6`.

```text
C1 Ci C2 Cs C2h D2 C2v D2h
C4 S4 C4h D4 C4v D2d D4h
C3 S6 D3 C3v D3d C6 C3h C6h D6 C6v D3h D6h
T Th O Td Oh
```

### Catalog lookup

```gap
MagneticPointGroupNames();       # 122 conventional magnetic point-group names
FiniteSpinPointGroupCatalog();   # Metadata with the official finite-group IDs

magneticData := MagneticPointGroupData("2'");
spinData := FiniteSpinPointGroupData("1.1.1.P");
```

`MagneticPointGroupData` returns `group`, `realSpace`, `antiunitary`, and `catalog`. `FiniteSpinPointGroupData` also returns `spinSpace`. These records expose the finite groups and their exact matrix actions for inspection or explicit construction. Named template calls resolve the same data automatically, and record the selected entry in `info.construction.catalog`.

Use names and official string IDs for reproducible specifications. Magnetic integer inputs select this package's catalog index from 1 to 122, rather than a standard BNS number. Spin integer inputs select the 598 noncoplanar reference groups by Litvin number; use full string IDs for coplanar or time-reversal-augmented entries. Catalog coordinate settings may differ from the existing ordinary-point-group constructors; inspect the returned actions before using a representation that assumes a particular axis convention.

The spin catalog is the finite part of the Bilbao SPGENPOS tabulation: 598 noncoplanar entries, 162 noncoplanar entries with added time reversal, 253 coplanar entries, and 114 coplanar entries with added time reversal, for 1127 entries. The 90 collinear entries and 32 collinear entries with added time reversal have continuous spin-only symmetry and are excluded. For example, `"1.1.1.L"` is not accepted as a finite catalog entry.

These are the finite groups in that particular crystallographic tabulation, not an enumeration of every possible finite spin group. Explicit finite groups and actions remain available for cases outside it. Source conventions and provenance are documented in [the catalog README](../data/symmetry/README.md).

`realSpace` is the orthogonal action on real space. It differs from the output momentum representation `V`: the constructor includes momentum reversal for antiunitary elements. `spinSpace` is a three-dimensional real orthogonal action on magnetic moments, including the effect of time reversal. Its determinant is `-1` exactly for antiunitary elements. Do not supply two-dimensional electron spin matrices as `spinSpace`.

An action may be a group homomorphism, a function of group elements, or a list of generator images in the order returned by `GeneratorsOfGroup(group)`. Generator images must satisfy the group relations. The antiunitary grading also accepts generator lists containing `0/1` or `false/true`. Pairing generator lists refer to the normal-state group: if a preset adds normal-state `T`, its generator must also be included.

Keep the full abstract group. Distinct elements are not identified merely because their `realSpace` matrices agree; pure-spin operations may carry nontrivial group structure.

Central fermion parity in an electron double group is encoded by `omega` at this interface. When starting from an electron double group, use its quotient by central fermion parity together with the corresponding extension cocycle. Passing the double group directly as `group` does not restrict its central element to act as `-1`. Other pure-spin elements in the kernel of the spatial action must still be retained.

### Electron lift

`lift` accepts `"spinless"`, `"spin-half"`, or `"custom"`; its default is `"spin-half"`.

- `"spinless"` uses the standard trivial electron multiplier.
- `"spin-half"` constructs the half-integer-spin multiplier from the actual spin operations. For spin point groups it uses `spinSpace`, rather than the real-space point-group multiplier.
- `"custom"` requires `omega`, an additive `StandardGCochain` with `ZmodnZ` or `QmodZ` coefficients.

These are the multipliers of the original electron symmetries. The existing algebra algorithm still handles the Clifford separation correction associated with `V`; do not add that correction a second time.

## Spatial dimension and invariant subspaces

The `"point"`, `"magnetic-point"`, and `"spin-point"` templates accept `dimension := d`, including `d = 0, 1, 2`. The default is the dimension of the supplied ambient real-space action, which is 3 for named point groups and catalog entries. For explicit `realSpace` input, keep the original ambient matrices: `dimension` selects the target subspace and need not equal the input matrix size. The `"custom"` template instead uses the dimension already encoded in its complete input data.

An optional `spatialBasis` selects the spatial subspace and its coordinates. It is a list of `d` exact, real, orthonormal row vectors, each of length `ambientDimension`. Its rows are basis vectors in the ambient coordinates, even though action matrices act on column vectors. With neither option, the full ambient space is used. With only `dimension`, the basis is the first `d` coordinate vectors. With only `spatialBasis`, `d` is inferred from the number of rows. If both are supplied, their dimensions must agree, and `0 <= d <= ambientDimension`.

The selected subspace must be invariant under every input spatial operation. A noninvariant choice raises an error; the constructor does not replace the group by a subgroup that preserves it. For example, the default x axis is not an invariant one-dimensional subspace of `C4v`, while its z axis and xy plane are invariant.

Dimension selection preserves the full abstract group, antiunitary grading, and electron multiplier. It restricts only the coordinate action used to construct `V`. Elements that act trivially on the selected space remain internal symmetries. In particular, `spinSpace` is still a three-dimensional magnetic-moment action, and the spin-half lift is computed from the original spin operations. Spatial dimension does not set the dimension of spin space. Subsequent pairing applies its usual residual-symmetry restriction.

An explicit magnetic-point input with native `d`-by-`d` matrices keeps the existing Pin-lift convention in that ambient dimension. Such matrices alone do not specify a physical three-dimensional spin operation. To retain that information, supply the ambient three-dimensional action and restrict it with these options, or use `"spin-point"` with an independent `spinSpace` action.

### Zero-dimensional class D

```gap
info0 := BuildSymmetryInfo(rec(
    template := "point",
    group := "C1",
    dimension := 0,
    lift := "spinless",
    azClass := "D"
));
Dimension(info0.V);  # 0
A0 := TwistedGroupCliffordAlgebra(info0);
```

In zero dimensions, `spatialBasis` is `[]` and every restricted real-space matrix is the empty matrix `[]`. The group and its internal symmetry relations remain present, including particle-hole symmetry in this class-D example. Dimension changes the Clifford classification problem; the standard tenfold-way reference is Ryu, Schnyder, Furusaki, and Ludwig, [Topological insulators and superconductors: ten-fold way and dimensional hierarchy](https://arxiv.org/abs/0912.2157).

### One-dimensional reflection

The ordinary point-group constructor `"Cs"` (also named `"m"`) reflects the ambient z coordinate. Select that axis to obtain a spatial reflection in one dimension:

```gap
info1 := BuildSymmetryInfo(rec(
    template := "point",
    group := "Cs",
    spatialBasis := [[0,0,1]],
    lift := "spin-half"
));
Dimension(info1.V);  # 1, inferred from spatialBasis
```

By contrast, `dimension := 2` with the default xy basis makes this same ordinary `Cs` operation internal: its restricted real-space action is the identity. Its spin action and electron multiplier are retained. Catalog groups can use different ambient axis conventions, so inspect their actions before selecting a basis.

### Two dimensions with pairing and catalog groups

The xy plane is invariant under the ordinary `C4v` constructor, so it supports the default two-dimensional restriction, including superconducting pairing:

```gap
info2 := BuildSymmetryInfo(rec(
    template := "point",
    group := "C4v",
    dimension := 2,
    lift := "spin-half",
    system := "bdg",
    pairing := rec(kind := "trivial")
));
Dimension(info2.V);  # 2
```

The same options work for named magnetic and finite spin point groups:

```gap
magnetic0 := BuildSymmetryInfo(rec(
    template := "magnetic-point",
    group := "2'",
    dimension := 0,
    lift := "spin-half"
));
spin2 := BuildSymmetryInfo(rec(
    template := "spin-point",
    group := "1.1.1.P",
    dimension := 2,
    lift := "spin-half"
));
```

The first example keeps the combined antiunitary operation as an internal symmetry. The second retains its pure-spin reflection with its original three-dimensional spin action. These options select finite point-group actions in lower spatial dimensions; they do not introduce translations, layer groups, or rod groups. Lower-dimensional support covers the unified symmetry-data constructor and the general `Classification` interface; specialized helpers such as `AnomalyPatternsCn` still assume three dimensions.

## Magnetic point group with a combined antiunitary operation

This group is generated by a single `C2T` element. It does not automatically contain independent `C2` and `T` operations:

```gap
info := BuildSymmetryInfo(rec(
    template := "magnetic-point",
    group := "2'",
    lift := "spin-half"
));
```

An explicit specification of the same type of operation is also supported:

```gap
G := Group((1,2));
info := BuildSymmetryInfo(rec(
    template := "magnetic-point",
    group := G,
    realSpace := [DiagonalMat([-1,-1,1])],
    antiunitary := [1],
    lift := "spin-half",
    system := "normal"
));
```

`system := "normal"` is the default. Without additional tenfold-way constraints, the physical group elements have `h=0`.

The ordinary point-group template accepts `timeReversalSquare := 1` or `-1` to add normal-state time reversal. This option does not require pairing to preserve that operation, whereas a superconducting `azClass` specifies the final target preset. For magnetic and spin point groups, include any required internal time reversal in the input group itself; `azClass` and `timeReversalSquare` do not add it there.

## Finite spin point group with pure-spin operations

The finite coplanar catalog entry below has two elements: the identity and a pure-spin reflection `diag(1,1,-1)`. Both act trivially on real space. The reflection is antiunitary and its spin-half lift squares to `+1`:

```gap
info := BuildSymmetryInfo(rec(
    template := "spin-point",
    group := "1.1.1.P",
    lift := "spin-half"
));
```

The catalog ID `"1.1.1'"` instead selects pure time reversal, whose magnetic-moment action is `-IdentityMat(3)` and whose spin-half lift squares to `-1`.

Both generators below act trivially on real space, but rotate spin space by half-turns around different axes:

```gap
G := Group((1,2), (3,4));
info := BuildSymmetryInfo(rec(
    template := "spin-point",
    group := G,
    realSpace := [IdentityMat(3), IdentityMat(3)],
    spinSpace := [
        DiagonalMat([1,-1,-1]),
        DiagonalMat([-1,1,-1])
    ],
    lift := "spin-half"
));
```

The spatial action need not be faithful. Continuous `SO(2)` or `SU(2)` spin symmetry is outside this finite-group interface.

## Superconducting pairing

Ordinary, magnetic, and finite spin point groups share the same pairing layer. With `system := "bdg"`, supply `pairing` explicitly, even for trivial pairing.

| `pairing.kind` | Data | Interpretation |
| --- | --- | --- |
| `"trivial"` | None | Trivial pairing that preserves the normal-state group |
| `"character"` | `representation` | One-dimensional pairing phases, including sign representations and complex phases |
| `"order-parameter"` | `representation`, `vector` | Pairing matrices and a nonzero condensate direction; compute its residual subgroup |

For one-dimensional pairing, `representation` may return exact phases or one-by-one matrices. Higher-dimensional pairing requires matrices; a character table alone does not specify a condensate direction. For antiunitary elements the constructor multiplies the complex-conjugated input vector by the supplied matrix. Do not apply conjugation again inside the matrix function.

### General one-dimensional pairing

```gap
info := BuildSymmetryInfo(rec(
    template := "point",
    group := "C3",
    lift := "spinless",
    system := "bdg",
    pairing := rec(
        kind := "character",
        representation := [E(3)]
    )
));
```

The list gives pairing phases in generator order. Use `rec(kind := "trivial")` for trivial pairing.

### Multidimensional pairing and a condensate direction

This example uses the real two-dimensional pairing representation of `C4v` with a complex condensate direction in a two-dimensional system. The ambient point-group elements remain three-by-three matrices; their first two coordinates form the rotation plane:

```gap
D := g -> List([1,2], i -> g[i]{[1,2]});
info := BuildSymmetryInfo(rec(
    template := "point",
    group := "C4v",
    dimension := 2,
    lift := "spinless",
    system := "bdg",
    pairing := rec(
        kind := "order-parameter",
        representation := D,
        vector := [1,E(4)]
    )
));
```

Let `M` be the input normal-state group and `eta` the condensate direction. The constructor finds the subgroup `H` preserving the complex line through `eta`, rather than requiring each element to fix the vector exactly. For each retained element,

\[
D(g)K^{s(g)}\eta=\chi_\eta(g)\eta.
\]

It then restricts the normal-state data to `H`, uses `chi_eta` in the mixed BdG multiplier, and adds particle-hole symmetry. Different condensate directions may have different residual groups. Higher-dimensional pairing therefore involves more than replacing a cocycle on the original full group.

Pairing may break normal-state time reversal. Only elements satisfying the pairing condition survive. In an explicit ordinary-point-group BdG specification, `azClass` is the target superconducting AZ preset: the constructor first adds normal-state `T` if required, then checks that pairing preserves it. An incompatible pairing raises an error rather than restoring a broken `T`.

Calls with `azClass` but without explicit `system` or `pairing` preserve the old tenfold-way behavior, with implicit trivial pairing. Explicit `system := "bdg"` always requires `pairing`.

The default particle-hole square is `+1`, as in an ordinary full Nambu space. Setting `particleHoleSquare := -1` explicitly selects an effective or abstract algebraic convention; it does not make the intrinsic particle-hole square of an arbitrary unreduced Nambu Hamiltonian freely selectable.

## Output and validation

The core output fields remain `G,s,h,omega,V`. Here `G` is the final full group. In a BdG construction it includes the residual group after pairing and particle-hole symmetry, so it need not equal the input normal-state group.

`info.construction` records the construction:

| Field | Meaning |
| --- | --- |
| `normalGroup` | Normal-state group before pairing |
| `residualGroup` | Subgroup preserving the condensate line |
| `residualEmbedding` | Embedding of the residual group into the normal-state group |
| `physicalEmbedding` | Embedding of the residual group into the final full group |
| `particleHole` | Particle-hole element supplied by BdG input or a superconducting AZ preset |
| `particleHoleSquare` | Square phase of particle-hole symmetry |
| `pairingPhase` | Gauge-normalized pairing phase function on the residual group |
| `inputPairingPhase` | Raw pairing phase from the input condensate direction in a BdG construction |
| `antiunitaryPairingGauge` | Common antiunitary phase factor used by the BdG construction |
| `normalTimeReversal` | Normal-state time-reversal element added by the point-group template, when present |
| `brokenElements` | Normal-state elements removed by BdG pairing |
| `catalog` | Metadata for the resolved magnetic or finite spin catalog entry, when selected by name or ID |
| `dimension` | Dimension of the selected spatial subspace and output `V` |
| `ambientDimension` | Dimension of the original real-space action |
| `spatialBasis` | Orthonormal row basis used for the spatial restriction |
| `ambientRealSpace` | Original real-space action before the spatial restriction |

For example, `Size(info.construction.residualGroup)` gives the group order after pairing. Applying `pairingPhase` to a residual-group element returns an exact cyclotomic number.

If the residual group contains antiunitary elements, the constructor chooses a reference antiunitary element and divides all antiunitary pairing phases by its raw phase. Unitary phases are unchanged. `inputPairingPhase` retains the raw phases from the input direction; `pairingPhase` contains the normalized phases used in the multiplier. They need not agree on antiunitary elements.

The compatibility branch for old tenfold-way calls has `construction.legacyAZ`. It preserves the existing `G,s,h,omega`, while `V` reflects the selected spatial subspace. Without `dimension` or `spatialBasis`, the existing three-dimensional point-group behavior is unchanged. It records `normalGroup` and `residualGroup` as `Kernel(h)`, with `physicalEmbedding` its inclusion into the full `G`. For superconducting presets this subgroup excludes particle-hole symmetry; for AIII it excludes the chiral operation. Superconducting presets also provide `particleHole` and `particleHoleSquare`; presets with `T` provide `normalTimeReversal`.

```gap
report := ValidateSymmetryInfo(info);
report.valid;
report.errors;
```

Validation checks finiteness, homomorphism and representation relations, the metric and antiunitary grading, and the twisted cocycle condition. Use exact integers, rationals, and cyclotomic numbers such as `E(4)`, rather than floating-point approximations. A custom electron multiplier must also be compatible with the pairing representation.

The constructor may use `QmodZ` internally, but converts output multipliers to finite `ZmodnZ` coefficients with a common denominator. It also performs this conversion for `QmodZ` multipliers in complete custom data. Unknown fields and fields unused by a template are rejected. For example, `omega` requires `lift := "custom"`; ordinary point groups do not accept direct `realSpace` or `spinSpace` overrides; and `data` belongs only to the `"custom"` template. Select an invariant spatial subspace with `dimension` and `spatialBasis` rather than overriding a named group's ambient action. Invalid dimensions, nonorthonormal bases, and noninvariant subspaces are rejected. Explicit square options that conflict with an AZ preset are rejected: `azClass := "AII"` cannot be combined with `timeReversalSquare := 0` or `1`.

The pairing-phase convention is `U_g C = chi(g) C U_g`. For a general complex electron multiplier `alpha(g,h)`, the pairing representation obeys a semilinear multiplication law with multiplier `alpha(g,h)^2`; it need not be an ordinary group homomorphism. The standard spinless and spin-half electron multipliers are signs, whose squares are trivial.

Existing complete data can be validated and passed through directly:

```gap
info := BuildSymmetryInfo(rec(template := "custom", data := existingInfo));
A := TwistedGroupCliffordAlgebra(info);
```

This interface constructs symmetry data. It does not establish that a microscopic Hamiltonian is gapped from an order-parameter label, or identify deformations constrained to a chosen pairing channel with stable topological classification under the residual symmetry. Existing `TenfoldSymmetryInfo` calls remain compatible.

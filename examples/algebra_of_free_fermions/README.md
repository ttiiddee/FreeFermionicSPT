# Algebra of free fermions: Classifying spaces, Hamiltonians, and computation

- [algebra_pairing.g](algebra_pairing.g) reproduces the two spin-half $S_2$ pairing examples in Sec. IV E, including their classification groups and representative Dirac masses.
- [low_dimensional_symmetries.g](low_dimensional_symmetries.g) demonstrates how to enter ordinary, magnetic and spin symmetry data in one and two dimensions.

To run the pairing example in GAP:

```gap
LoadPackage("freefermionicSPT");;
ReadPackage("freefermionicSPT", "examples/algebra_of_free_fermions/algebra_pairing.g");;
```

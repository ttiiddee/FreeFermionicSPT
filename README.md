# The GAP package freefermionicSPT

FreeFermionicSPT implements the calculations in three papers on free fermions. Its GAP and Python interfaces classify real-space Hamiltonians using the same symmetry algebra and finite Hamiltonian construction.

## Tutorial

On GitHub, open Chapter 1 of the [PDF manual](doc/manual.pdf). After downloading the repository, you can also open the [HTML tutorial](doc/chap1_mj.html) in a browser.

| Paper | What you can compute | Where to start |
| --- | --- | --- |
| *Algebra of free fermions: Classifying spaces, Hamiltonians, and computation* ([Phys. Rev. B](https://doi.org/10.1103/llyv-nn5q)) | Use a symmetry template to build an algebra, obtain the classification group, and construct Dirac Hamiltonians for its generators. | [§1.2, p. 4](doc/manual.pdf#page=4) · [GAP examples](examples/algebra_of_free_fermions/README.md) |
| *Computing free-fermion topology in real space* | Compute indices of a lattice Hamiltonian relative to a reference. | [Run the paper models, §1.3](doc/manual.pdf#page=7) · [GAP and Python sources for all eight inputs](examples/real_space_computation/README.md) · [Enter your own Hamiltonian, §1.3-3](doc/manual.pdf#page=8) |
| *Anomaly Patterns and Higher-Order boundary Anomalies of Topological Crystalline States* | Determine which bulk classes admit a gapped boundary on a chosen symmetry-invariant region. | [Test a bulk phase on two boundary regions, §1.4](doc/manual.pdf#page=12) · [GAP examples](examples/anomaly_patterns/README.md) |

The manual is generated from [AutoDoc sources](doc/autodoc/) and API comments in `lib/`. Run `gap -q makedoc.g` from the package root to rebuild it.

## Dependency

The functions related to anomaly patterns need unofficial packages `FGAb` and `poset`. `FGAb` is a package for finitely generated abelian groups developed by myself, see the [homepage](https://github.com/ttiiddee/FGAb). `poset` is a package for poset, see their [homepage](https://github.com/isadofschi/posets).

## Use of AI

This project has been under development since 2024. At the beginning, I wrote all the code by hand. Since then, AI has become increasingly powerful, so recent code has all been written by AI. I can't clearly distinguish which parts were written by AI and which parts were written by hand. The code for the first and third papers was largely written by hand (though not entirely), while the code for the second paper was almost entirely written by AI.

Anyway, I think using AI is a good idea if you want to work through an example yourself—entering the data is tedious.

## Contact

My email is: ttiiddee@foxmail.com or tyuan19@fudan.edu.cn

## License

GNU GENERAL PUBLIC LICENSE Version 3

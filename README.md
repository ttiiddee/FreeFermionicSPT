# The GAP package freefermionicSPT

This package is developed for computation problems in free fermionic SPT systems. This package is based on our papers $\color{red}{\textrm{(add this later)}}$.

## Dependency

The functions related to anomaly patterns need unofficial packages `FGAb` and `poset`. `FGAb` is a package for finitely generated abelian groups developed by myself, see the [homepage](https://github.com/ttiiddee/FGAb). `poset` is a package for poset, see their [homepage](https://github.com/isadofschi/posets).

## Tutorial

See the manual, you can open the html file `doc/chap0_mj.html` in your browser.

For finite symmetry templates and superconducting pairing, see [the symmetry-template guide](doc/symmetry_templates.md).

## Contact

My email is: ttiiddee@foxmail.com

## License

GNU GENERAL PUBLIC LICENSE Version 3

## Real-space Hamiltonians

The `lib/real_space` module uses the uniform upper-hemisphere construction and computes the complete finite class with ordinary numerical linear algebra. Certification and historical profile experiments are archived separately. See [the algorithm and usage guide](lib/real_space/README.md) for the single-radius entry, full point-group conventions, examples, and tests.

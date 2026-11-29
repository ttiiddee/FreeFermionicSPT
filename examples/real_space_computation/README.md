# Computing free-fermion topology in real space

Open the GAP or Python file for the subsection you are reading. Each file defines the sites and hopping blocks, the reference and how symmetry acts on sites and orbitals, then runs the classification. The radii in the scripts are small enough for the default numerical solver.

| Paper | GAP file | Python file | Indices at the last radius in the file |
| --- | --- | --- | --- |
| §4.1 · SSH and Majorana chains | [ssh_and_majorana_chains.g](ssh_and_majorana_chains.g) | [ssh_and_majorana_chains.py](../../python/real_space/examples/ssh_and_majorana_chains.py) | At $R=2$, SSH gives $-1$ in $\mathbb Z$ and Majorana gives $1$ in $\mathbb Z/2$. |
| §4.2 · Bismuth $H_1$, $H_3$ and their direct sum | [bismuth_d3d_h1_h3.g](bismuth_d3d_h1_h3.g) | [bismuth_d3d_h1_h3.py](../../python/real_space/examples/bismuth_d3d_h1_h3.py) | At $R=3$, $(0,1,0)$, $(0,-1,1)$ and $(0,0,1)$, respectively. |
| §4.3 · Nonperiodic cubic AII and DIII models | [nonperiodic_cubic_aii_diii.g](nonperiodic_cubic_aii_diii.g) | [nonperiodic_cubic_aii_diii.py](../../python/real_space/examples/nonperiodic_cubic_aii_diii.py) | At $R=3$, $1$ in $\mathbb Z/2$ and $-1$ in $\mathbb Z$. |
| §4.4 · Magnetic spin group 8.87 superconductor | [magnetic_spin_8_87_bdg.g](magnetic_spin_8_87_bdg.g) | [magnetic_spin_8_87_bdg.py](../../python/real_space/examples/magnetic_spin_8_87_bdg.py) | At $R=3$, $(1,0)$ in $(\mathbb Z/2)^2$. |

For example, run the two chains in a GAP session:

```gap
LoadPackage("freefermionicSPT");;
ReadPackage("freefermionicSPT", "examples/real_space_computation/ssh_and_majorana_chains.g");;
```

Or run the Python file from the package root:

```sh
python python/real_space/examples/ssh_and_majorana_chains.py
```

All four sections use GAP's built-in symmetry data through `BuildSymmetryInfo`. The chains and cubic models select `C1` with the appropriate AZ class. The bismuth files select `D3d` in the paper's Cartesian axes and use one symmetry algebra for all three calculations. The superconducting files select spin group `8.87`, give the pairing character, and express the paper's orbital operators in catalog generator order.

For bismuth, the package's deterministic Dixon construction fixes the representation bases used in the graded decomposition. The eight-band Dirac model of Eqs. (7)–(8) has coordinates $(0,0,1)$ in this basis. Both scripts print the classifier's coordinates and independently classify the direct sum. [Earlier bismuth paper](https://arxiv.org/pdf/2502.07533v2#page=26) · [Tutorial and radius scan](../../doc/chap1_mj.html)

## Enter your own Hamiltonian

[Section 1.3-3](../../doc/chap1_mj.html#X8436C06978DACE80) builds a chain with an onsite defect. Copy the editable [GAP model](tutorial_chain_with_onsite_defect.g) or [Python model](../../python/real_space/examples/tutorial_chain_with_onsite_defect.py) and follow the block-by-block instructions.

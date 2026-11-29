# Runtime symmetry catalogs

`read.g` loads the exact offline data:

- `lowdim_catalog_data.g`: native 1D/2D ordinary and magnetic point groups.
- `magnetic_catalog_data.g`: 122 three-dimensional magnetic point groups.
- `spin_catalog_data.gi`: 1,127 finite SPGENPOS entries, also used for named invariant-axis and invariant-plane inputs.

Keep these files when installing the package. Loading requires neither Python
nor network access. The [GAP manual](../../doc/chap0_mj.html) documents catalog
dimensions, constructors, low-dimensional embeddings, and their scope.

Coordinate conventions and attribution are retained in
[magnetic provenance](magnetic_catalog_PROVENANCE.md) and
[spin provenance](spin_catalog_provenance.txt).
The PythMPG-derived catalog retains its [upstream license](PythMPG-LICENSE).

# Magnetic point group catalogue

This offline catalogue is derived from **PythMPG** by Andrea Urru, Turan Birol,
Trey Cole and David Vanderbilt, distributed under **GPL-3.0-or-later**.
Retain this attribution and the full accompanying upstream GPL licence.

- Repository: https://github.com/pythmpg/pythmpg
- Pinned revision: `bebfdc05af6d7843d1640c7baa40ec2952bb8cf8`
- Upstream citation metadata: version 1.1.0, released 2026-10-11.
- Archived project: https://doi.org/10.5281/zenodo.18672613
- Article: https://arxiv.org/abs/2610.10024
- Upstream files: `pythmpg/mpg_dicts.py`, `pythmpg/pg_elements.py`, `CITATION.cff`,
  and `LICENSE` at the pinned upstream revision. The complete upstream license
  is retained as [PythMPG-LICENSE](PythMPG-LICENSE).
- API documentation:
  https://pythmpg.readthedocs.io/en/stable/generated/pythmpg.mpg_dicts.html

## Data and coordinate convention

The 122 entries comprise 32 type-I, 32 type-II (gray) and 58 type-III groups.
`name` is the canonical ASCII Hermann-Mauguin symbol; `number` is the serial
index from 1 through 122. `bns` preserves the upstream three-part `c.p.m`
identifier. This is a magnetic **point** group identifier, not one of the
two-part BNS magnetic **space** group identifiers.

Each generator is stored as an exact orthogonal 3-by-3 matrix `realSpace` and
an `antiunitary` bit. The matrix acts on a Cartesian column vector. It already
includes spatial inversion when present; time reversal is kept as a separate
bit. The upstream tuple `(rotation, spaceParity, timeParity)` is retained in
`sourceOperation` for traceability. No unit-cell metric or fractional-coordinate
basis conversion is needed. The matrices are in Q(sqrt(3)); sqrt(3) is written
as `E(12)+E(12)^-1` in GAP.

PythMPG chooses x for a single monoclinic 2 or m axis, z for the principal
tetragonal/hexagonal axis, and x/y/z for orthorhombic positions. The `frame`
field identifies its cubic (`cub`) or hexagonal (`hex`) rotation dictionary,
both expressed in orthonormal Cartesian axes. These coordinate choices need
not match a separate Schoenflies constructor's chosen orientation.

The canonical symbol `1'` denotes the gray trivial point group. An empty
generator list occurs for the ordinary trivial group `1`; constructors should
use the identity matrix when a nonempty GAP generator list is required.

The upstream alternative-name dictionary is deliberately not copied into the
catalogue. Some alternatives correspond to axis changes (for example `2mm`
versus `mm2`, and `312` versus `32`). Treating these as identical matrices would
hide a change in setting. Equivalent Unicode minus/prime typography and
whitespace normalization do not require a setting transformation.

The generated matrices were checked with exact arithmetic for orthogonality,
closure, order, spatial projection and magnetic type. This package distributes
the resulting runtime catalog; development converters and validation batches
are maintained separately.

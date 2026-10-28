# Symmetry catalogs

These offline catalogs support `MagneticPointGroupData`, `FiniteSpinPointGroupData`, and named selections in `BuildSymmetryInfo`. See [the symmetry-template guide](../../doc/symmetry_templates.md) for the public API and pairing examples. Catalog loading requires no network access or Python runtime.

## Magnetic point groups

`magnetic_catalog_data.g` contains all 122 crystallographic magnetic point groups: 32 type I, 32 type II (gray), and 58 type III. Names are conventional ASCII Hermann-Mauguin symbols. The integer `number` is the package catalog index, while `bns` retains the upstream three-part magnetic point-group identifier; neither should be confused with a magnetic space-group identifier.

The source is [PythMPG](https://github.com/pythmpg/pythmpg), revision `bebfdc05af6d7843d1640c7baa40ec2952bb8cf8`, whose citation metadata identifies version 1.1.0. PythMPG is distributed under GPL-3.0-or-later. Attribution, coordinate settings, regeneration instructions, and validation details are in [magnetic_catalog_PROVENANCE.md](magnetic_catalog_PROVENANCE.md). The bundled upstream license and source copies accompany the converter.

Each generator has a Cartesian real-space matrix and a separate antiunitary bit. Source rotation entries are reconstructed exactly in `Q(sqrt(3))`. The converter checks all source rotation products, every group closure, spatial projection, order, and magnetic type. `magnetic_catalog_validation.json` records the results. Some upstream aliases imply a change of coordinate setting, so they are not silently identified with the canonical matrices.

## Finite spin point groups

`spin_catalog_data.gi` contains the finite entries of the [Bilbao SPGENPOS database](https://cryst.ehu.es/cgi-bin/cryst/programs/spingroups/spgenpos.pl), retrieved on 2026-10-28. Its reference is Elcoro, Etxebarria, Perez-Mato, and Tasci, [arXiv:2606.19254v1](https://arxiv.org/abs/2606.19254v1), submitted on 17 June 2026.

| SPGENPOS family | Included finite entries |
| --- | ---: |
| Noncoplanar | 598 |
| Noncoplanar with added time reversal | 162 |
| Coplanar | 253 |
| Coplanar with added time reversal | 114 |
| Total | 1127 |

The 90 collinear entries and 32 collinear entries with added time reversal have continuous spin-only factors. Their IDs are recorded as excluded entries; they are not replaced by finite subgroups. The source tabulation uses specific restrictions on the spin-only factor and is not a classification of every possible finite spin group. Explicit groups and actions remain supported outside the catalog.

Official SPGENPOS IDs are preserved, including the coplanar `P` and added-time-reversal suffixes. The source uses independently chosen real-space and spin-space bases. The converter checks their metrics, then changes any hexagonal basis to Cartesian coordinates with `B M B^-1` separately in each space. All exported matrices are exact and orthogonal. Metadata `realBasis` and `spinBasis` describe the source bases; `matrixBasis` describes the exported matrices.

The operation pairs are retained as distinct group elements, including pure-spin operations with identical real-space matrices. Antiunitarity is determined by the determinant of the magnetic-moment action. Generator closure is checked against all 25,475 source operation pairs, and `spin_catalog_validation.json` records the entry IDs, orders, source hashes, and checks. The compressed `spin_catalog_raw.json.gz` snapshot and `spin_catalog_export.py` support offline regeneration.

The cited arXiv paper is licensed CC-BY-4.0. The SPGENPOS pages do not state a separate license for the database; the paper's license is not asserted as a blanket database license. The snapshot records factual operation data and retains source attribution. See [spin_catalog_provenance.txt](spin_catalog_provenance.txt) for the detailed snapshot and reproduction notes.

## Conventions shared by the constructors

Matrices act on column vectors in orthonormal Cartesian coordinates. A catalog setting need not match the orientation chosen by an existing ordinary-point-group constructor. Inspect the returned actions before supplying pairing matrices defined in another setting.

Catalog groups are realized with a faithful permutation action on their complete operation pairs, preserving internal and pure-spin elements. Electron spin lifts and superconducting pairing are applied by the template layer after catalog resolution; the stored operation data do not already include a fermion-parity extension or a chosen condensate.

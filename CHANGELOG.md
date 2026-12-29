# Changelog

All notable changes to this repository are documented here. Versions follow the
releases archived on Zenodo.

## [1.0.1] — 2026-12-29

The release that accompanies the submission of the manuscript. From this version
on, the Zenodo record holds **both the code and the derived data**, so a single
DOI covers everything needed to check the results.

The code is unchanged from 1.0.0, which is why this is a patch release and not a
major one: no script was modified and no analysis was re-run. What changed is the
documentation and the contents of the archived record.

### Added
- `data/DEPOSIT_MANIFEST.md`: the 32 deposited data files, numbered 01-32 in
  analysis order, each mapped to the table or figure it supports and to its
  internal (Portuguese) file name. It also records what is deliberately not
  deposited and how to regenerate it.
- `.zenodo.json`: deposit metadata (title, authors, licence, related
  identifiers), so a release does not inherit stale metadata.
- `CHANGELOG.md` (this file).

### Changed
- `README.md`: the "Data" section now describes the deposit as it exists instead
  of announcing a future one, and points at the manifest.
- `CITATION.cff`: version, release date, and title and abstract widened to cover
  the data as well as the code.

### Fixed
- `README.md`, "Key design decisions": the contig-edge fraction below the
  13-contig breakpoint was given as ~0.6%. Recomputed from
  `tabela_mestre_genomas.tsv`, it is 0.8% (41 of 4,958 regions across the 230
  high-contiguity genomes), which is the figure reported in the manuscript. The
  related figures reconcile: 0.3% in the 142 closed genomes (10 regions in 7
  genomes), 1.6% in the 88 highly contiguous drafts, 38.8% across all 1,308
  genomes.

### Notes
- The antiSMASH region GenBank archive (~1.04 GB) is **not** deposited. It is
  regenerable from the assemblies in `01_genome_master_table.tsv` with the
  antiSMASH settings in Supplementary Methods S1, and everything the article
  reports about those regions is already in the deposited region tables
  (`05` and `06`). It is listed under "Not deposited" in the manifest.
- The archived record is typed as a dataset and released under CC BY 4.0, since
  its bulk is now derived data and it is the deposit the article points to for
  its research data. The MIT licence continues to apply to the code inside it.

## [1.0.0] — 2026-12-08

First archived release: scripts and notebooks for the genus-wide survey of
biosynthetic gene clusters in 1,308 *Micromonospora* genomes.
Archived at https://doi.org/10.5281/zenodo.25013528 (code only).

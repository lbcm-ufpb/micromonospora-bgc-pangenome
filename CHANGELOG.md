# Changelog

All notable changes to this repository are documented here. Versions follow the
releases archived on Zenodo.

## [1.0.2] — 2026-12-29

A documentation-only release. No script was modified and no analysis was re-run.

The antiSMASH region GenBank archive (~1.04 GB) was dropped from the Zenodo
record, because uploading it proved impractical and everything the article
reports about those regions is already in the deposited region tables. The
remaining data files were renumbered to a continuous 01–32, so the deposit has
no gap where that file used to sit.

### Changed
- `data/DEPOSIT_MANIFEST.md`: renumbered to 01–32, with every internal
  cross-reference updated. The GenBank archive moved from the file table to
  "Not deposited", alongside the BiG-SCAPE run directory, with the note that it
  is regenerable from the assemblies in `01`. A short "Code" section records the
  repository snapshot that ships in the same record.
- `README.md`, "Data": the deposit holds 32 data files, and the region GenBank
  archive is no longer listed among them.
- `CITATION.cff`: version and release date.

## [1.0.1] — 2026-12-29

The release that accompanies the submission of the manuscript. From this version
on, the Zenodo record holds **both the code and the derived data**, so a single
DOI covers everything needed to check the results.

The code is unchanged from 1.0.0, which is why this is a patch release and not a
major one: no script was modified and no analysis was re-run. What changed is the
documentation and the contents of the archived record.

### Added
- `data/DEPOSIT_MANIFEST.md`: the 33 deposited data files, each mapped to the
  table or figure it supports and to its internal (Portuguese) file name.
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
- The archived record is typed as a dataset and released under CC BY 4.0, since
  its bulk is now derived data and it is the deposit the article points to for
  its research data. The MIT licence continues to apply to the code inside it.

## [1.0.0] — 2026-12-08

First archived release: scripts and notebooks for the genus-wide survey of
biosynthetic gene clusters in 1,308 *Micromonospora* genomes.
Archived at https://doi.org/10.5281/zenodo.25013528 (code only).

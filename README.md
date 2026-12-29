# Genus-wide genome mining of *Micromonospora*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25013528.svg)](https://doi.org/10.5281/zenodo.25013528)

Code and analysis workflow for a genus-wide survey of biosynthetic gene clusters (BGCs) in 1,308 *Micromonospora* genomes (CheckM2 completeness ≥ 90% and contamination ≤ 5%), with BGC-level quality control that accounts for assembly fragmentation.

> **Status:** analyses complete; the scripts reproduce the results reported in the manuscript. Tool versions used are given in the Methods and pinned in the install cells where the package manager allows it.
> Code comments and messages are in English. Folder names are in English; file and column names are kept in Portuguese because the scripts read each other's outputs by these names. `data/README.md` has the folder layout and a Portuguese → English glossary.

## Workflow

```mermaid
flowchart TD
    A["NCBI: 1,793 Micromonosporaceae genomes<br/>1 assembly per genome (RefSeq preferred)"] --> B["CheckM2 + GTDB-Tk<br/>quality and taxonomy"]
    B --> C["g__Micromonospora, completeness ≥ 90%, contamination ≤ 5%<br/>1,308 genomes"]
    C --> D["dRep + skani<br/>1,003 lineages (99.5% ANI)<br/>286 working species (95% ANI)"]
    C --> E["Bakta<br/>standardised annotation, rRNA/tRNA inventory"]
    E --> F["antiSMASH 8<br/>31,623 BGC regions"]
    G["NCBI assembly metadata<br/>assembly level, BioSample"] --> H
    F --> H["BGC-level quality control<br/>contig-edge vs. assembly contiguity"]
    D --> H
    H --> I["Analysis sets<br/>closed, highly contiguous and fragmented"]
    F --> J["MIBiG similarity (KnownClusterBlast, ClusterCompare)<br/>region GenBank files for BiG-SCAPE / BiG-SLiCE"]
```

## Steps and scripts

All scripts are written for Google Colab (Pro, High-RAM, 8 vCPUs) and use `# %%` cell markers; each cell can be pasted into a notebook in order. Long-running steps resume from where they stopped and can be split across parallel sessions (`N_BATCHES` / `BATCH`).

| # | Script | What it does | Main output |
|---|---|---|---|
| 1 | `scripts/01_select_assemblies.py` | Keeps one FASTA per genome from the NCBI download: RefSeq (GCF) when available, otherwise GenBank (GCA); highest version; files named by accession | `micromonosporaceae_fasta_dataset.zip` |
| 2 | `scripts/02_checkm2.py` | CheckM2 1.1.0 (`checkm2 predict`, default database) on one FASTA per assembly | `quality_report.tsv` |
| 3 | `scripts/03_gtdbtk.py` | GTDB-Tk 2.8.0 `classify_wf` against GTDB R232 (skani 0.3.1 installed in the environment) | `gtdbtk.bac120.summary.tsv`, `gtdbtk_R232/` |
| 4 | `scripts/04_fig_taxonomy_sankey.py` | Supplementary figure of the NCBI → GTDB R232 reclassification of the Micromonosporaceae genomes (Sankey; Fig. S1); run after GTDB-Tk (script 3) | `01_GTDB/FigS_taxonomy_sankey.png/.pdf`, flow table |
| 5 | `scripts/05_filter_micromonospora_quality.py` | Keeps GTDB `g__Micromonospora` genomes with completeness ≥ 90% and contamination ≤ 5% | `micromonospora_HQ_fasta_dataset.zip` |
| 6 | `scripts/06_drep_lineages_species.py` | dRep with skani: lineage clusters at 99.5% ANI (representative + weight 1/n per genome) and species clusters at 95% ANI; no genome is discarded | `drep_micromonospora_genomas.tsv` |
| 7 | `scripts/07_bakta_annotation.py` | Bakta annotation; counts 16S/23S/5S rRNA and tRNA amino acids per genome | one `.tar.gz` per genome, `resumo_bakta.tsv` |
| 8 | `scripts/08_antismash.py` | antiSMASH on the Bakta GenBank files (no re-prediction of genes); records contig-edge status of every region | one `.tar.gz` per genome, region and genome summaries |
| 9 | `scripts/09_ncbi_assembly_metadata.py` | Assembly level, sequencing technology, assembler and BioSample metadata (isolation source, location, host) | `info_assemblies_ncbi.tsv` |
| 10 | `scripts/10_extract_antismash_results.py` | Top MIBiG hits per region (KnownClusterBlast similarity and ClusterCompare score), antiSMASH protocluster categories, and one archive with all region GenBank files | `regioes_antismash_mibig.tsv`, `regioes_antismash_gbk.tar.gz` |
| 11 | `scripts/11_gcf_bigslice_bigscape.py` | BiG-SLiCE 2 on all regions (genus-wide GCF catalogue) and BiG-SCAPE 2 on the high-contiguity set (closed genomes and highly contiguous drafts) with MIBiG 4.0; includes the compatibility fixes listed below | `06_GCFs/` (databases, exported tables) |
| 12 | `scripts/12_extract_gcf_tables.py` | Compact tables from both databases: GCF membership per cutoff and closest MIBiG BGC per region | `bigscape_familias.tsv`, `bigscape_mibig_mais_proximo.tsv` |
| 13 | `scripts/13_phylogenomics.py` | GToTree (138 Actinobacteria single-copy genes): FastTree tree of all genomes and IQ-TREE 3 maximum-likelihood species tree (one representative per species; ModelFinder; SH-aLRT and 1000 UFBoot), rooted on three *Actinoplanes* | `07_Phylogeny/*.tre`, `representantes_especies.tsv` |
| 14 | `scripts/14_phylogenetic_signal.py` | Phylogenetic signal of each GCF (parsimony vs. permutation null), distance-decay of shared GCFs (Mantel) and isolation vs. exclusive GCFs; robustness to collapsed low-support nodes, tree method and choice of representative genome | `sinal_filogenetico_*.tsv` |
| 15 | `scripts/15_gcf_network.py` | BiG-SCAPE similarity network for Cytoscape (GraphML + node/edge tables with class, species, MIBiG and phylogenetic-signal attributes) and network figures with the core components numbered (Fig. S6) | `08_Network/` |
| 16 | `scripts/16_sensitivity_drep_weights.py` | Per-genome statistics without weights, with dRep 1/n weights (99.5% clusters) and as species means | `sensibilidade_pesos_drep.tsv` |
| 17 | `scripts/17_oric_position.py` | Position of each BGC relative to oriC (Bakta) in complete genomes; tests by GCF phylogenetic signal and exclusivity with within-genome permutations | `09_Chromosome/` |
| 18 | `scripts/18_bgc_prioritization.py` | Ranked GCFs for bioprospecting: complete, structurally predictable (type I/II PKS, NRPS, precursor-encoded RiPPs) and novel (KnownClusterBlast < 50%, MIBiG distance ≥ 0.7), split into lineage-exclusive, clade-conserved and scattered families; positive controls (KnownClusterBlast ≥ 80%) | `10_Bioprospecting/` |
| 19 | `scripts/19_fig_chromosome.py` | Figure 4: BGC positions in 142 complete genomes ordered by phylogeny, density along the oriC–terminus axis and per-genome mean position by GCF group | `Fig_chromosome_architecture` |
| 20 | `scripts/20_known_chemistry.py` | Known chemistry in the genus: every MIBiG compound detected by KnownClusterBlast (1st or 2nd hit of a region ≥ 70%), with the genomes and species that carry it, its BiG-SCAPE GCFs (cutoff 0.3), their phylogenetic signal and the chromosomal position in closed genomes; activity classes are added by script 23 | `11_KnownChemistry/compostos_mibig_detectados.tsv` |
| 21 | `scripts/21_chemical_exploration.py` | Chemical exploration vs. genetic potential: NP Atlas compounds from *Micromonospora*, *Salinispora* and *Verrucosispora* linked to working species; the exploratory test of whether species without described compounds carry more exclusive GCFs (controlling for sequencing effort) is not reported in the article; the NP Atlas download and the per-species table (Table S7) are used by scripts 29 and 30 | `11_KnownChemistry/`, `Fig_chemical_exploration` |
| 22 | `scripts/22_chemical_exploration_phylo.py` | Phylogenetically corrected test of chemical exploration vs. biosynthetic repertoire measured in one representative genome per species: PGLS with Pagel's λ (Python) and phylogenetic logistic regression (R `phylolm::phyloglm`), controlling for number of genomes (exploratory, not reported in the article; its PGLS and `phylolm` outputs are the cross-check shown in Table S8) | `11_KnownChemistry/exploracao_filogenetica_*` |
| 23 | `scripts/23_bioactivity_position.py` | Bioactivity of all known chemistry (KnownClusterBlast 1st and 2nd hits ≥ 70%, as in script 20; regions classed by their highest-priority compound) from MIBiG activity annotations, classified a priori as inhibitory (antibacterial, antifungal, cytotoxic or other), physiological or other; chromosomal position by class vs. the network core (within-genome permutations) and prevalence across species (Fig. S7); summary of the compounds with inhibitory activity (the compounds of biotechnological interest) | `11_KnownChemistry/bioatividade_*`, `compostos_inibitorios.tsv`, `FigS_bioactivity_position` |
| 24 | `scripts/24_synteny_biotech_bgcs.py` | Synteny of the BGCs of compounds with inhibitory activity detected in ≥ 2 species (compound set read from the output of script 23): BGC ± 20 kb from Bakta GenBank files, flanking-gene homology (protein 5-mer Jaccard) between genomes, same-locus vs different-locus classification, overview figure and clinker comparisons | `11_KnownChemistry/synteny/` |
| 25 | `scripts/25_synteny_summary.py` | Summary of the synteny comparisons without double counting (each pair of BGCs counted once even when several MIBiG compounds hit the same region): classes of the pairs of different species and one row per compound; reads the outputs of script 24, no re-run needed | `11_KnownChemistry/synteny/sintenia_resumo_*.tsv` |
| 26 | `scripts/26_statistical_robustness.py` | Statistical robustness: isolation vs. exclusive GCFs with PGLS (Pagel's λ) and sampling-effort covariates; phylogenetic signal with presence measured in a single genome per species (tree representative and 20 random draws); Heaps' exponents with 95% intervals for six versions of the accumulation curve (fragments, complete BGCs, one genome per species, same species set; Fig. S4) | `12_Robustness/`, `FigS_statistical_robustness` |
| 27 | `scripts/27_validate_statistics.py` | Validation of the in-house procedures (standard tests use SciPy and statsmodels): vectorised Sankoff parsimony vs. exhaustive enumeration, Mantel statistic vs. scikit-bio, and calibration of permutation p-values under the null; PGLS is cross-checked with R phylolm in script 22 | `12_Robustness/validacao_estatistica.tsv` |
| 28 | `scripts/28_provisional_species_table.py` | Supplementary table of the provisional species (95% ANI clusters without a GTDB species): genomes, representative, assembly class and genome statistics, closest GTDB reference with ANI/AF (GTDB-Tk), closest species in the dataset with ANI (dRep/skani), nearest species in the tree, isolation source and location | `01_dRep/Table_S_provisional_species.tsv` (compact), `Table_S_provisional_species_full.tsv` |
| 29 | `scripts/29_mibig_coverage_npatlas.py` | Coverage of the genus' described chemistry by reference BGCs: compounds attributed to *Micromonospora*, *Salinispora* and *Verrucosispora* in the NP Atlas, how many have a characterised BGC in MIBiG, and how many were detected here by KnownClusterBlast (script 20). Quantifies the ceiling of similarity-based detection | `11_KnownChemistry/cobertura_mibig_npatlas.tsv` |
| 30 | `scripts/30_supplementary_tables.py` | Tables S1–S9 in one Excel workbook, one sheet per table, English headers and values (titles and legends are in the manuscript): S1 genomes (master table + NCBI organism name), S2 provisional species (script 28), S3 NCBI assembly level × assembly class, S4 lineage-weighting sensitivity (script 16), S5 prioritised GCFs (script 18), S6 compounds detected by KnownClusterBlast with their MIBiG activity class (scripts 20 and 23), S7 chemical exploration per species (script 21), S8 validation of in-house statistics (script 27, plus PGLS vs. R phylolm from script 22), S9 synteny pairs, marking the pairs of BGCs counted once in the text (scripts 24 and 25). Tables with missing inputs are skipped | `13_Supplementary/Supplementary_Tables.xlsx` (+ one TSV per table) |
| — | `notebooks/fig_assembly_quality_bgcs.ipynb` | Figure 1 (data-driven contig threshold: segmented regression + bootstrap) and Fig. S2 (A contig-edge fraction vs. N50; B completeness; C rRNA genes in the quasi-Poisson model; D within-species comparison; E contig-edge fraction by antiSMASH category), NCBI level × assembly class table, statistics reported in the text, and the master genome table | `04_Quality/figures/Fig_assembly_quality_BGCs`, `04_Quality/figures/FigS_assembly_quality`, `tabela_nivel_ncbi_conjunto.tsv`, `tabela_mestre_genomas.tsv` |
| — | `notebooks/fig_phylogenetic_signal.ipynb` | Figure 3 (A species tree with provisional species, % species-exclusive GCFs and known compounds; B network-core components C1–C9: species prevalence and signal of each GCF) and Fig. S5 (A signal by GCF prevalence; B by BGC class; C shared GCFs vs. patristic distance, Mantel ρ; D species isolation vs. exclusive GCFs, PGLS); reads outputs of scripts 13, 14, 15, 22 and 26, re-runs no analysis | `07_Phylogeny/figures/Fig_phylogenetic_signal`, `07_Phylogeny/figures/FigS_phylogenetic_signal` |
| — | `notebooks/itol_species_tree.ipynb` | Species tree for iTOL: ML tree with UFBoot node support (and a copy with SH-aLRT/UFBoot), species-name labels, and annotation datasets (assembly class, GCFs per species, % exclusive GCFs, network-core components C1–C9, well-supported nodes, genome size, GC content, isolation source, genomes per species, known compounds) | `07_Phylogeny/iTOL/` |
| — | `notebooks/fig_characterised_references.ipynb` | Figure 5 (A the 15 most widespread MIBiG reference descriptions associated with antiSMASH regions, by number of species, KnownClusterBlast similarity ≥ 70%; B regions of the high-contiguity genomes by KnownClusterBlast status and by whether their GCF contains a MIBiG reference entry, BiG-SCAPE cutoff 0.3); audit tables and a methods text for the analysis; reads the master table, the antiSMASH/MIBiG region table and the BiG-SCAPE family and distance tables | `11_KnownChemistry/CharacterisedReferences/<date>/Fig_characterised_references` |
| — | `notebooks/fig_synteny.ipynb` | Figure 6 and Fig. S8 in clinker style, drawn from the clinker sessions of script 24: main figure (compounds in `MAIN_COMPOUNDS` + locus conservation between species for the compounds with the most species pairs) and Fig. S8 (six selected compounds, `S8_COMPOUNDS`); one genome per species, rows flipped and aligned on homologous BGC genes | `11_KnownChemistry/synteny/Fig_synteny`, `Fig_synteny_clinker`, `FigS8_synteny_p1` |
| — | `notebooks/fig_gcf_catalogue.ipynb` | Figure 2 (A distance from each BGC to the closest MIBiG BGC; B GCF accumulation curves, γ read from script 26 so that figure and text agree) and Fig. S3 (A fragment-only GCFs by class; B species per GCF); statistics cited in the text | `04_Quality/figures/Fig_gcf_catalogue`, `04_Quality/figures/FigS_gcf_catalogue`, `gcf_resumo.tsv` |

## Software and databases

| Tool | Version | Database / key parameters |
|---|---|---|
| CheckM2 | 1.1.0 | default model |
| GTDB-Tk | 2.8.0 | GTDB R232, `classify_wf` |
| dRep | 4.0.0 | `-pa 0.90 -sa 0.995 -nc 0.1`, `--genomeInfo` from CheckM2; species clusters with `dRep compare -sa 0.95` |
| skani | 0.3.1 | both primary (90% ANI, single linkage) and secondary clustering in dRep 4.0.0, the dRep 4 default (Mash not used); version as printed by `skani --version` in script 6 |
| Bakta | 1.12.2 | light DB v6.0 (Pfam 37.2, Rfam 15, RefSeq 228); `--genus Micromonospora --keep-contig-headers --skip-plot`; locus tags derived from the accession |
| antiSMASH | 8.0.4 | `--genefinding-tool none --cb-knownclusters --cb-subclusters --cc-mibig --rre --clusterhmmer --asf` |
| BiG-SLiCE | 2.0.2 | all regions; default threshold (0.4); HMM models bigslice-models-2022-11-30; pyhmmer pinned to 0.10.15 |
| BiG-SCAPE | 2.0.3 | high-contiguity set; MIBiG 4.0; glocal alignment, legacy extension; category classification; cutoffs 0.3 and 0.5; singletons included; Pfam from the antiSMASH database; SQLAlchemy pinned to 2.0 |
| NCBI Datasets CLI | v2 | `datasets summary genome accession` (only for accessions missing from the original download) |

## Key design decisions

These choices are tested in the data rather than assumed; the notebook reproduces the numbers.

- **No MIMAG rRNA/tRNA filter.** 1,255 of 1,308 genomes (96%) carry all three rRNA genes, and their absence does not change the number of complete BGCs once contiguity is accounted for (quasi-Poisson model, z = −0.7). rRNA presence is kept as a descriptive variable.
- **Redundancy is handled, not removed.** Species-level analyses count each working species (95% ANI) once. Per-genome statistics were recomputed with dRep weights (1/n per 99.5% ANI cluster) and as species means: weights change them by ≤ 5.6%, and in the high-contiguity set (230 genomes, 220 lineages) by < 2%.
- **Assembly quality is handled at the BGC level.** 38.8% of all regions sit on a contig edge. That fraction falls continuously with N50 and only reaches ~0 in complete assemblies, so no N50 threshold makes a fragmented genome safe for per-genome BGC counts. Within the same species (59 species), fragmented genomes (> 100 contigs) report more regions (26.2 vs. 22.2; 53/59 species) but far fewer complete ones (8.7 vs. 22.0; 59/59 species) than highly contiguous drafts (≤ 13 contigs); sign tests p < 10⁻⁹.
- **The contig threshold is estimated from the data.** A segmented (hinge) regression of the per-genome contig-edge fraction on log10(contigs) places the breakpoint at 13 contigs (95% bootstrap CI 12–14): at or below it, 0.8% of regions sit on contig edges (41 of 4,958 in the 230 high-contiguity genomes, and none at all in 204 of them); above it, the fraction rises steeply. Results are insensitive to thresholds between 5 and 15 contigs.
- **Analysis sets are defined by assembly level.** *Closed* (NCBI Complete Genome or Chromosome; 142 genomes, 86 species) for chromosomal position; the *high-contiguity set* (closed genomes plus drafts with ≤ 13 contigs; 230 genomes, 121 species; 1.6% contig-edge regions in the highly contiguous drafts alone, 0.3% in the closed genomes) for per-genome BGC counts and class-level statements; all genomes for the GCF catalogue, with fragment-only families reported separately.
- **The GCF catalogue is inflated by fragments.** Of 3,868 BiG-SLiCE GCFs, 1,425 (37%) contain only contig-edge fragments; the share reaches 54–56% for NRPS and PKS. Only GCFs with at least one complete BGC are counted as supported families.
- **The biosynthetic pangenome is open and largely uncharacterised.** In the high-contiguity set (BiG-SCAPE, cutoff 0.3), 1,640 GCFs were found, 78% of them in a single species and only 2.3% linked to a MIBiG BGC; accumulation curves give Heaps' exponents of 0.74–0.81, also when only complete BGCs or a single genome per species are counted (script 26).
- **Sampling effort is controlled.** Species with more genomes accumulate more GCFs (ρ ≈ 0.5), so phylogenetic signal was re-tested with presence measured in one genome per species, and the isolation–novelty relationship was fitted by PGLS with the number of genomes as a covariate (script 26).
- **Novelty is estimated on complete BGCs only.** Fragmented BGCs can make known clusters look novel: in GCF_007827635.1 the quinolidomicin BGC is split across two contigs, with 47% and 50% similarity to MIBiG.

## Data

The accessions of the 1,308 genomes analysed are in `data/micromonospora_genome_accessions.txt`, so the dataset can be downloaded again from NCBI. Large intermediate files are not kept in this repository: from release 1.0.1 they are archived on Zenodo **in the same record as this code**, so a single DOI covers both.

The deposit holds 33 data files, numbered in analysis order:

- genome, taxonomy and assembly-quality tables (CheckM2, GTDB-Tk, dRep, master genome table with the analysis-set flags);
- antiSMASH region tables and the archive of region GenBank files;
- BiG-SCAPE gene cluster families, closest MIBiG references, and the similarity network as node/edge tables and GraphML;
- the concatenated alignment of the 138 single-copy genes and the phylogenomic trees;
- phylogenetic-signal and robustness tables;
- chromosomal positions relative to the origin of replication;
- synteny comparisons between species;
- the prioritised gene cluster families.

`data/DEPOSIT_MANIFEST.md` maps every deposited file to the table or figure it supports and to the internal name the scripts use. `data/README.md` has the expected folder layout and the glossary of Portuguese file and column names.

## Reproducing the figures

1. Place the input tables in the Google Drive folder `micromonospora_genome_mining/` with the layout described in `data/README.md`. They can be downloaded from the Zenodo record; `data/DEPOSIT_MANIFEST.md` gives the internal file name each deposited file should be restored to.
2. Open `notebooks/fig_assembly_quality_bgcs.ipynb` in Colab and run all cells.
3. Figure 1 (`Fig_assembly_quality_BGCs`) and Fig. S2 (`FigS_assembly_quality`, panels A–E), English labels, are written to `04_Quality/figures/` as PNG (300 dpi) and PDF.

## Citation

If you use this code or the deposited data, please cite the archived record (see also `CITATION.cff`) and the tools listed above. Cite the concept DOI, which always resolves to the most recent version:

<!-- TODO before release: replace with the concept ("all versions") DOI shown in the Versions box of the Zenodo record, here and in the badge above. -->

- Concept DOI (all versions): `10.5281/zenodo.CONCEPT`
- Version 1.0.0, code only: https://doi.org/10.5281/zenodo.25013528

The associated article will be linked here once published.

## License

Code: MIT (see `LICENSE`). The archived record as a whole, including the deposited data files, is released under CC BY 4.0; the MIT licence continues to apply to the code inside it. Genome assemblies are from NCBI and remain subject to their original terms, as do the MIBiG and Natural Products Atlas records used as references.

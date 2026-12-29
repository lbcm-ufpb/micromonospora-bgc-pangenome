# Deposited data: file manifest

The Zenodo record for this project holds the derived data underlying the figures,
tables and reported statistics, alongside the code. This file lists those data
files, maps each one to what it lets you check, and gives the internal file name
the scripts use, so the deposit and the repository can be read against each other.

Input genomes are public NCBI assemblies and are **not** redeposited. Their
accessions are in `data/micromonospora_genome_accessions.txt` and in
Supplementary Table S1.

Files in the deposit are numbered in analysis order and named in English. Inside
the tables, column names are in Portuguese; `data/README.md` has the glossary.

## Genomes, taxonomy and assembly quality

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `01_genome_master_table.tsv` | notebook `fig_assembly_quality_bgcs` | `tabela_mestre_genomas.tsv` | Fig. 1B, Tables S1, S3, S4, Fig. S2; the per-genome BGC counts and analysis-set flags |
| `02_checkm2_quality_report.tsv` | script 2 | `quality_report.tsv` | The 19 genomes dropped by the completeness and contamination thresholds |
| `03_gtdbtk_classification_summary.tsv` | script 3 | `gtdbtk.bac120.summary.tsv` | Fig. S1 and the 1,793 → 1,327 → 1,308 selection |
| `04_drep_species_and_lineage_clusters.tsv` | script 6 | `drep_micromonospora_genomas.tsv` | The 286 working species and 1,003 lineage clusters |

## BGC regions

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `05_antismash_regions_per_genome_summary.tsv` | script 8 | `resumo_antismash_regioes.tsv` | Per-genome region counts behind Fig. 1 and Fig. S2 |
| `06_antismash_regions_with_knownclusterblast_hits.tsv` | script 10 | `regioes_antismash_mibig.tsv` | The 31,623 regions, the 38.8% contig-edge fraction, the per-class fractions, the 12.44% with qualifying hits, Fig. 5A, Table S6 |

## Gene cluster families and similarity network

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `07_bigscape_gene_cluster_families.tsv` | script 12 | `bigscape_familias.tsv` | The 1,640 GCFs, the 78% found in a single species, the accumulation curves |
| `08_bigscape_closest_mibig_reference.tsv` | script 12 | `bigscape_mibig_mais_proximo.tsv` | Fig. 2A, the 10.3% and 33.9% figures, the 2.3% of GCFs containing a MIBiG entry |
| `09_bgc_network_nodes_cutoff030.tsv` | script 15 | `rede_bgcs_c030_nos.tsv` | Fig. S6 node attributes |
| `10_bgc_network_edges_cutoff030.tsv` | script 15 | `rede_bgcs_c030_arestas.tsv` | Fig. S6 and the component counts |
| `11_bgc_similarity_network_cutoff030.graphml` | script 15 | `rede_bgcs_c030.graphml` | The same network in Cytoscape or Gephi |
| `12_network_core_components.tsv` | script 15 | `rede_nucleo_componentes.tsv` | The nine core components C1–C9 and their prevalence |

## Phylogenomics

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `13_concatenated_alignment_138_single_copy_genes.faa` | script 13 | `alinhamento_representantes.faa` | The 30,561-site alignment behind the species tree |
| `14_iqtree_species_tree_report.iqtree` | script 13 | `especies_mfp.iqtree` | Model selection and support summaries (Supplementary Methods S4) |
| `15_species_tree_iqtree_ufboot.tre` | script 13 | `arvore_especies_iqtree_ufboot.tre` | Fig. 3A |
| `16_species_tree_iqtree_consensus.tre` | script 13 | `arvore_especies_iqtree_consenso.tre` | The Robinson–Foulds distance of 6 reported in S4 |
| `17_all_genomes_tree_fasttree.tre` | script 13 | `arvore_todos_fasttree.tre` | The robustness checks in S5 |

## Phylogenetic signal of GCF distribution

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `18_gcf_phylogenetic_signal.tsv` | script 14 | `sinal_filogenetico_gcfs.tsv` | The 219 of 364 conserved GCFs, Fig. 3, Fig. S5A and S5B |
| `19_species_pair_gcf_repertoire_similarity.tsv` | script 14 | `sinal_filogenetico_pares_especies.tsv` | The Mantel test and Fig. S5C |
| `20_species_exclusive_gcfs_and_isolation.tsv` | script 14 | `sinal_filogenetico_novidade_especies.tsv` | Fig. S4A, Fig. S5D, Table S7 |
| `21_phylogenetic_signal_robustness_summary.tsv` | script 26 | `sinal_filogenetico_robustez.tsv` | Fig. S4B and Supplementary Methods S5 |
| `22_phylogenetic_signal_robustness_replicates.tsv` | script 26 | `sinal_filogenetico_robustez_replicas.tsv` | The per-replicate resampling results in Fig. S4B |

## Chromosomal architecture

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `23_bgc_relative_position_from_oric.tsv` | script 17 | `bgcs_posicao_oriC.tsv` | Fig. 4, the Kolmogorov–Smirnov test, the within-genome positional comparisons, Fig. S7 |
| `24_network_core_genomic_context.tsv` | script 17 | `nucleo_contexto_sintenia.tsv` | The fixed positions of components C1–C9 |

## Synteny of BGCs shared between species

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `25_synteny_genome_pairs.tsv` | script 24 | `sintenia_pares.tsv` | Table S9, the 169 counted pairs and the 60 / 31 / 20 / 58 classification |
| `26_synteny_bgc_and_flank_extracts.tsv` | script 24 | `sintenia_recortes.tsv` | The extracts behind Fig. 6 and Fig. S8 |
| `27_synteny_class_summary.tsv` | script 25 | `sintenia_resumo_classes.tsv` | The synteny percentages given in the Results |
| `28_synteny_summary_per_compound.tsv` | script 25 | `sintenia_resumo_compostos.tsv` | The per-compound synteny counts |

## Prioritised GCFs and known chemistry

| Deposited as | Produced by | Internal name | Lets you check |
|---|---|---|---|
| `29_prioritised_gcf_candidates.tsv` | script 18 | `candidatos_gcfs.tsv` | Table S5: the 389 prioritised GCFs with list, structural type and chromosomal position |
| `30_prioritised_gcf_candidates_with_mibig_distance.tsv` | script 18 | `candidatos_com_distancia.tsv` | The maximum KnownClusterBlast similarity of 48% and the minimum MIBiG distance of 0.70 |
| `31_mibig_npatlas_coverage_summary.tsv` | script 29 | `cobertura_mibig_npatlas.tsv` | The NP Atlas → MIBiG → detected funnel quoted in the Discussion |
| `32_reference_compound_coverage_summary.tsv` | script 29 | `cobertura_referencias.tsv` | Coverage of reference compounds by the detected BGCs |

## Code

The deposit also carries `micromonospora-bgc-pangenome-1.0.1.zip`, a snapshot of
this repository at tag `v1.0.1`.

## Reading the tables

- In `29` and `30`, a KnownClusterBlast similarity of `0` means **no hit was
  returned**, and a BiG-SCAPE distance of `1.0` means **no MIBiG neighbour was
  found**. These are sentinel values, not measurements.
- Relative positions in `23` are defined only for closed chromosomes; draft
  assemblies have no meaningful origin–terminus coordinate.
- Compound-name matching against the NP Atlas is approximate (case, Greek letters
  and punctuation are normalised) and NP Atlas → MIBiG links are incomplete, so
  the counts in `31` are approximate. This is stated in Supplementary Methods S6.
- Results depend on the reference database versions: **MIBiG 4.0** and
  **NP Atlas 2024_09** (accessed 26 October 2026). Later releases of either will
  give different counts.

## Not deposited

These intermediates are large and can be regenerated from what is deposited, so
the record does not carry them:

- The antiSMASH region GenBank files (~1.04 GB), internal name
  `regioes_antismash_gbk.tar.gz`, produced by script 10. Regenerable from the
  assemblies in `01` with the antiSMASH settings in Supplementary Methods S1.
  Everything the article reports about those regions is tabulated in `05` and
  `06`.
- The full BiG-SCAPE run directory (~420 MB). It can be regenerated from the
  region GenBank files with the parameters in Supplementary Methods S1; the
  network itself is in files `09`–`11`.
- Per-genome Bakta and antiSMASH archives. Regenerable from the public
  assemblies with scripts 7 and 8.
- The GTDB-Tk reference MSA, which is an intermediate of the taxonomic
  assignment and is not the alignment used for the trees in this work.

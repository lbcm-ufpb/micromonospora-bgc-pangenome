# Data layout and glossary

The scripts expect this folder structure (Google Drive: `MyDrive/micromonospora_genome_mining/`). Folders are produced in order by the scripts; large files are deposited on Zenodo, not in this repository.

Code comments, messages and documentation are in English. Folder names are in English. **File and column names, and some category values, are in Portuguese** because every script reads the outputs of the previous ones by these names; the glossary below translates them.

```
micromonospora_genome_mining/
├── 00_Dataset/          # NCBI download, curated FASTA archives, CheckM2 and GTDB-Tk summaries, NCBI assembly metadata (scripts 1-3, 5, 9)
├── 01_GTDB/             # GTDB-Tk output; taxonomy Sankey (script 4)
├── 01_dRep/             # dRep clusters, representatives, weights; provisional species table (scripts 6, 28)
├── 02_Bakta/            # one .tar.gz per genome (gbff, gff3, faa) + resumo_bakta.tsv (script 7)
├── 03_antiSMASH/        # one .tar.gz per genome + region/genome summaries (script 8)
├── 04_Quality/          # assembly-quality notebook: master genome table, Figure 1, dRep-weight sensitivity (script 16)
├── 05_BGCs/             # region table with MIBiG hits and region GenBank archive (script 10)
├── 06_GCFs/             # BiG-SLiCE and BiG-SCAPE outputs and compact tables (scripts 11-12)
├── 07_Phylogeny/        # alignments, trees, phylogenetic-signal tables (scripts 13-14)
├── 08_Network/          # BiG-SCAPE network (GraphML, node/edge tables, figures) (script 15)
├── 09_Chromosome/       # oriC and BGC positions in closed genomes (scripts 17, 19)
├── 10_Bioprospecting/   # prioritised GCFs and positive controls (script 18)
├── 11_KnownChemistry/   # known chemistry, NP Atlas exploration, synteny (scripts 20-25, 29)
├── 12_Robustness/       # statistical robustness (scripts 26, 27)
├── 13_Supplementary/    # supplementary tables for the manuscript (script 30)
└── db/                  # Bakta and antiSMASH databases (downloaded once)
```

## Genome list in this repository

`data/micromonospora_genome_accessions.txt` — the NCBI assembly accessions of the 1,308 *Micromonospora* genomes analysed (CheckM2 completeness ≥ 90%, contamination ≤ 5%) (one per line; 1,305 RefSeq GCF and 3 GenBank GCA records), i.e. the output of script 5. With it the dataset can be downloaded again from NCBI (for example with `datasets download genome accession --inputfile micromonospora_genome_accessions.txt`). The same accessions are in Table S1.

## Main tables

| File | One row per | Key columns |
|---|---|---|
| `04_Quality/tabela_mestre_genomas.tsv` | genome | `especie_trabalho`, `cluster_99.5`, `peso`, `conjunto_montagem`, CheckM2 metrics, rRNA counts, BGC counts, BioSample metadata |
| `05_BGCs/regioes_antismash_mibig.tsv` | BGC region | `contig_edge`, `produtos`, `classe_antismash`, `kcb_composto`, `kcb_similaridade`, `cc_mibig`, `conhecimento` |
| `06_GCFs/bigscape_familias.tsv` | BGC × cutoff | `family_id`, `cutoff`, `bin_label`, `mibig`, `accession` |
| `07_Phylogeny/sinal_filogenetico_gcfs.tsv` | GCF × cutoff | `especies_com`, `mudancas_obs`, `conservacao`, `p`, `q`, `conservada` |
| `09_Chromosome/bgcs_posicao_oriC.tsv` | BGC in a closed genome | `pos_rel`, `braco`, `grupo`, `componente_nucleo` |
| `10_Bioprospecting/candidatos_gcfs.tsv` | prioritised GCF | `tipo_estrutura`, `lista`, `representante_*` |
| `11_KnownChemistry/exploracao_quimica_por_especie.tsv` | working species | `genomas`, `compounds`, `exclusivas`, `explorada` |

## Glossary (Portuguese → English)

**File names**

| Portuguese | English |
|---|---|
| tabela_mestre_genomas | master genome table |
| resumo_* | summary of * |
| regioes_* | regions (BGC regions) |
| sinal_filogenetico_* | phylogenetic signal |
| candidatos_gcfs / controles_positivos | candidate GCFs / positive controls |
| exploracao_quimica / sintenia_* | chemical exploration / synteny |
| sensibilidade_pesos_drep | sensitivity to dRep weights |
| arvore_especies / arvore_todos | species tree / all-genome tree |
| representantes_especies | species representatives |

**Columns**

| Portuguese | English |
|---|---|
| especie_trabalho, especie_gtdb | working species, GTDB species |
| conjunto_montagem | assembly class |
| nivel_montagem, tecnologia_sequenciamento | NCBI assembly level, sequencing technology |
| peso, eh_representante | dRep weight (1/n), is representative |
| usar_contagem_BGCs, usar_sintenia | use for BGC counts, use for positional analyses |
| tres_rRNA | all three rRNA genes present |
| n_regioes, n_completas, n_borda_contig, frac_borda | regions, complete regions, contig-edge regions, contig-edge fraction |
| fonte_isolamento, local, hospedeiro, data_coleta, data_publicacao | isolation source, location, host, collection date, release date |
| produtos, inicio, fim, tamanho_pb, hibrido | products, start, end, length (bp), hybrid |
| classe_antismash, categorias_antismash | antiSMASH category (class) |
| kcb_composto, kcb_similaridade, kcb_2_* | best KnownClusterBlast compound and similarity (%), second-best hit |
| conhecimento | knowledge class (known / partially known / possibly novel) |
| especies_com, mudancas_obs, mudancas_nulo_media | species carrying the GCF, observed changes, mean null changes |
| conservacao, conservada, padrao | conservation index, conserved (q < 0.05), pattern |
| pos_rel, braco, grupo, componente_nucleo | relative position (0 = oriC, 1 = terminus), replichore, GCF group, network-core component |
| tipo_estrutura, lista, isolamento_max | structural type, list (exclusive / clade / scattered), maximum isolation |
| genomas, compostos, exclusivas, fracao_exclusivas, explorada | genomes, compounds, exclusive GCFs, exclusive fraction, explored (≥ 1 compound) |
| analise, sorteio, concordancia_com_principal | analysis, random draw, agreement with main analysis |

**Category values**

| Portuguese | English |
|---|---|
| completo | closed genome (NCBI Complete Genome or Chromosome) |
| quase_completo | highly contiguous draft (≤ 13 contigs) |
| fragmentado | fragmented draft |
| conservada / sem sinal / exclusiva (1 espécie) | clade-conserved / no phylogenetic signal / species-exclusive |
| de clado / espalhada / exclusiva | clade-conserved / scattered / exclusive (prioritisation lists) |
| híbrido | hybrid |
| PKS tipo I, II, III | type I, II, III PKS |
| RiPP com precursor | RiPP with encoded precursor peptide |
| conhecido / parcialmente conhecido / possivelmente novo | known / partially known / possibly novel |
| mesmo locus / locus diferente / parcial / inconclusivo | same locus / different locus / partial / inconclusive (synteny) |
| principal / união dos genomas / um genoma | main analysis / union of genomes / single genome |

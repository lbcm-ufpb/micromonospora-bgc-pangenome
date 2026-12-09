# =============================================================================
# Known chemistry across the genus: which MIBiG compounds are detected, and in how many species?
#   1) KnownClusterBlast hits: 1st or 2nd best hit per region at >= THRESHOLD; presence uses all genomes.
#   2) Every detected MIBiG compound, with prevalence, GCF (0.3), phylogenetic signal of the GCF and
#      chromosomal position -> compostos_mibig_detectados.tsv
#   Activity classes of the detected compounds (MIBiG 4.0) are assigned in script 23.
# Outputs in 11_KnownChemistry/
# =============================================================================

# %% 1) Data
import os, re, sys
import numpy as np
import pandas as pd
sys.setrecursionlimit(20000)

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

OUTPUT = os.path.join(PROJECT, "11_KnownChemistry"); os.makedirs(OUTPUT, exist_ok=True)
THRESHOLD, CUTOFF = 70, 0.3

master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reg = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
fams = pd.read_csv(os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv"), sep="\t")
signal = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_gcfs.tsv"), sep="\t")
file_pos = os.path.join(PROJECT, "09_Chromosome", "bgcs_posicao_oriC.tsv")
pos = pd.read_csv(file_pos, sep="\t")[["accession", "arquivo_regiao", "pos_rel", "componente_nucleo"]] \
      if os.path.exists(file_pos) else None
reg["contig_edge"] = reg["contig_edge"].astype(str).str.lower().eq("true")
reg = reg.merge(master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession")
n_species_genus = master["especie_trabalho"].nunique()

# KnownClusterBlast hits in long format (1st and 2nd best hit of each region)
base = ["accession", "arquivo_regiao", "especie_trabalho", "conjunto_montagem", "contig_edge"]
hits = pd.concat([
    reg[base + ["kcb_composto", "kcb_similaridade"]].assign(posto=1),
    reg[base + ["kcb_2_composto", "kcb_2_similaridade"]]
       .rename(columns={"kcb_2_composto": "kcb_composto", "kcb_2_similaridade": "kcb_similaridade"}).assign(posto=2),
]).dropna(subset=["kcb_composto"])

# GCF, signal and position of each region
f = fams[np.isclose(fams["cutoff"], CUTOFF) & ~fams["mibig"]][["accession", "arquivo_regiao", "family_id"]]
s = signal[np.isclose(signal["cutoff"], CUTOFF)][["family_id", "padrao", "conservacao"]]
gcf_species = f.merge(master[["accession", "especie_trabalho"]], on="accession").groupby("family_id")["especie_trabalho"].nunique()
hits = hits.merge(f, on=["accession", "arquivo_regiao"], how="left").merge(s, on="family_id", how="left")
hits["gcf_n_especies"] = hits["family_id"].map(gcf_species)
if pos is not None:
    hits = hits.merge(pos, on=["accession", "arquivo_regiao"], how="left")

# %% 2) Detection: every MIBiG compound detected at ≥ THRESHOLD (prevalence and chromosomal position)
all_items = hits[hits["kcb_similaridade"] >= THRESHOLD].sort_values("kcb_similaridade", ascending=False) \
            .drop_duplicates(["accession", "arquivo_regiao", "kcb_composto"])
comp = all_items.groupby("kcb_composto").agg(genomas=("accession", "nunique"), especies=("especie_trabalho", "nunique"))
# chromosomal position only exists once script 17 has run; otherwise the column is left empty
comp["pos_rel_mediana"] = all_items.groupby("kcb_composto")["pos_rel"].median() if "pos_rel" in all_items else np.nan
comp["frac_especies"] = comp["especies"] / n_species_genus
def _summary(g):
    patterns = g["padrao"].dropna().str.split(" ").str[0].value_counts()
    return pd.Series({
        "gcfs": ";".join(map(str, sorted(g["family_id"].dropna().astype(int).unique()))),
        "gcf_n_especies_max": g["gcf_n_especies"].max(),
        "sinal_gcf": "; ".join(f"{k} {v}" for k, v in patterns.items()),
        "no_nucleo_da_rede": bool(g["componente_nucleo"].notna().any()) if "componente_nucleo" in g else False})
comp = comp.join(all_items.groupby("kcb_composto")[["family_id", "gcf_n_especies", "padrao"] +
                                               (["componente_nucleo"] if "componente_nucleo" in all_items else [])]
                 .apply(_summary))
comp = comp.sort_values("especies", ascending=False)
comp.to_csv(os.path.join(OUTPUT, "compostos_mibig_detectados.tsv"), sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
print(f"\nMIBiG compounds detected (≥ {THRESHOLD}%): {len(comp)} | in 1 species: {(comp['especies'] == 1).sum()} | "
      f"in ≤ 5 species: {(comp['especies'] <= 5).sum()} | in ≥ 50% of species: {(comp['frac_especies'] >= 0.5).sum()}")
print("The 10 most widespread:"); print(comp.head(10).round(2).to_string())

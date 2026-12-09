# =============================================================================
# Prioritization of BGC families (GCFs) for bioprospecting and case studies
#   Criteria (BiG-SCAPE tables cover only the high-contiguity set):
#     - complete BGC (not on a contig edge)
#     - class whose structure is predictable from the genome: type I PKS, NRPS, hybrids,
#       RiPPs with a precursor peptide (lanthipeptides, lasso, thiopeptides...) and type II PKS
#     - novelty: KnownClusterBlast < 50%, nearest MIBiG entry at BiG-SCAPE distance
#       ≥ 0.7 (or no edge) and no MIBiG entry in the GCF
#   For each GCF: number of species and BGCs, phylogenetic signal (script 14), isolation of the
#   carrier species (distance to the nearest species), size and a representative BGC.
#   Three lists:
#     exclusive — GCF from a single species (lineage novelty)
#     de clado   — GCF in ≥ 2 species with phylogenetic signal (inherited variant, several strains)
#     espalhadas — GCF in ≥ 2 species without signal (mobility candidate)
#   plus a list of positive controls (complete BGCs with KnownClusterBlast ≥ 80%).
# Outputs in 10_Bioprospecting/
# =============================================================================

# %% 1) Data
import os
import numpy as np
import pandas as pd

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

OUTPUT = os.path.join(PROJECT, "10_Bioprospecting"); os.makedirs(OUTPUT, exist_ok=True)
CUTOFF, MIN_MIBIG_DIST, KCB_MAX = 0.3, 0.7, 50

master  = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reg     = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
fams    = pd.read_csv(os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv"), sep="\t")
next_    = pd.read_csv(os.path.join(PROJECT, "06_GCFs", "bigscape_mibig_mais_proximo.tsv"), sep="\t")
signal   = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_gcfs.tsv"), sep="\t")
novelty   = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_novidade_especies.tsv"), sep="\t")
file_pos = os.path.join(PROJECT, "09_Chromosome", "bgcs_posicao_oriC.tsv")

reg["contig_edge"] = reg["contig_edge"].astype(str).str.lower().eq("true")
prod = reg["produtos"].fillna("")
NRPS = r"(?:^|;)NRPS(?:;|$)"          # NRPS proper, not NRPS-like
RIPP = "lanthipeptide|lassopeptide|thiopeptide|sactipeptide|lipolanthine|ranthipeptide|linaridin"
reg["previsivel"] = prod.str.contains(f"T1PKS|{NRPS}|T2PKS|{RIPP}|transAT-PKS")
pks1, nrps = prod.str.contains("T1PKS|transAT"), prod.str.contains(NRPS)
reg["tipo_estrutura"] = np.select(
    [pks1 & nrps, pks1, nrps, prod.str.contains("T2PKS"), prod.str.contains(RIPP)],
    ["NRPS–PKS tipo I", "PKS tipo I", "NRPS", "PKS tipo II", "RiPP com precursor"], "outro")

# %% 2) Per-BGC table (complete and near-complete genomes)
f = fams[np.isclose(fams["cutoff"], CUTOFF)]
gcf_with_mibig = set(f.loc[f["mibig"], "family_id"])
f = f[~f["mibig"]][["accession", "arquivo_regiao", "family_id"]]
b = reg.merge(f, on=["accession", "arquivo_regiao"]) \
       .merge(master[["accession", "especie_trabalho", "nivel_montagem"]], on="accession") \
       .merge(next_[["accession", "arquivo_regiao", "distance", "mibig_arquivo"]], on=["accession", "arquivo_regiao"], how="left")
b["dist_mibig"] = b["distance"].fillna(1.0)
b["kcb_similaridade"] = b["kcb_similaridade"].fillna(0)
iso = novelty[np.isclose(novelty["cutoff"], CUTOFF)].set_index("especie_trabalho")["dist_especie_mais_proxima"]
b["isolamento_especie"] = b["especie_trabalho"].map(iso)
if os.path.exists(file_pos):
    pos = pd.read_csv(file_pos, sep="\t")[["accession", "arquivo_regiao", "pos_rel"]]
    b = b.merge(pos, on=["accession", "arquivo_regiao"], how="left")
else:
    b["pos_rel"] = np.nan
print(f"BGCs in complete/near-complete genomes with a GCF: {len(b)}")

# %% 3) Positive controls: complete, predictable BGCs with KnownClusterBlast ≥ 80%
ctrl = b[~b["contig_edge"] & b["previsivel"] & (b["kcb_similaridade"] >= 80)]
ctrl = ctrl.sort_values(["kcb_similaridade", "tamanho_pb"], ascending=False) \
           .drop_duplicates("kcb_composto")[["kcb_composto", "kcb_mibig", "kcb_similaridade", "tipo_estrutura",
                                            "produtos", "especie_trabalho", "accession", "arquivo_regiao",
                                            "tamanho_pb", "family_id"]]
ctrl.to_csv(os.path.join(OUTPUT, "controles_positivos.tsv"), sep="\t", index=False)

# %% 4) Novel and predictable GCFs
novel = b[~b["contig_edge"] & b["previsivel"] & (b["kcb_similaridade"] < KCB_MAX)
        & (b["dist_mibig"] >= MIN_MIBIG_DIST) & ~b["family_id"].isin(gcf_with_mibig)]
s = signal[np.isclose(signal["cutoff"], CUTOFF)].set_index("family_id")
all_ = b.groupby("family_id").agg(gcf_bgcs=("arquivo_regiao", "size"), gcf_especies=("especie_trabalho", "nunique"),
                                   gcf_frac_completos=("contig_edge", lambda x: 1 - x.mean()))
def summarise(g):
    g = g.sort_values(["nivel_montagem", "tamanho_pb"], key=lambda c: c.map(
        {"Complete Genome": 0, "Chromosome": 1}).fillna(2) if c.name == "nivel_montagem" else -c)
    rep = g.iloc[0]
    return pd.Series({
        "tipo_estrutura": g["tipo_estrutura"].mode().iloc[0], "produtos": rep["produtos"],
        "bgcs_novos_completos": len(g), "especies": "; ".join(sorted(g["especie_trabalho"].unique())),
        "tamanho_mediano_kb": round(g["tamanho_pb"].median() / 1000, 1),
        "kcb_max": g["kcb_similaridade"].max(), "kcb_composto_mais_proximo": rep["kcb_composto"],
        "dist_mibig_min": round(g["dist_mibig"].min(), 3),
        "isolamento_max": round(g["isolamento_especie"].max(), 3),
        "pos_rel_mediana": round(g["pos_rel"].median(), 2) if g["pos_rel"].notna().any() else np.nan,
        "representante_accession": rep["accession"], "representante_regiao": rep["arquivo_regiao"],
        "representante_especie": rep["especie_trabalho"], "representante_nivel": rep["nivel_montagem"]})
cand = novel.groupby("family_id").apply(summarise, include_groups=False).join(all_)
cand["padrao"] = cand.index.map(lambda i: s["padrao"].get(i, "")).fillna("")
cand["conservacao"] = cand.index.map(lambda i: s["conservacao"].get(i, np.nan))
cand["lista"] = np.select([cand["gcf_especies"] == 1, cand["padrao"].str.startswith("conservada"),
                           cand["padrao"].str.startswith("sem sinal")],
                          ["exclusiva", "de clado", "espalhada"], "outra")
cand = cand.reset_index().sort_values(["lista", "isolamento_max", "tamanho_mediano_kb"], ascending=[True, False, False])
cand.to_csv(os.path.join(OUTPUT, "candidatos_gcfs.tsv"), sep="\t", index=False)

# %% 5) Summary
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 45)
print(f"\nNovel GCFs with predictable structure: {len(cand)} (of {b['family_id'].nunique()} GCFs)")
print(cand.groupby(["lista", "tipo_estrutura"]).size().unstack(fill_value=0).to_string())
cols = ["family_id", "tipo_estrutura", "gcf_especies", "gcf_bgcs", "tamanho_mediano_kb", "kcb_max", "dist_mibig_min",
        "isolamento_max", "pos_rel_mediana", "representante_especie"]
for lst, order in [("exclusiva", ["isolamento_max", "tamanho_mediano_kb"]),
                   ("de clado", ["gcf_especies", "tamanho_mediano_kb"]),
                   ("espalhada", ["gcf_especies", "tamanho_mediano_kb"])]:
    x = cand[cand["lista"] == lst].sort_values(order, ascending=False)
    print(f"\n=== {lst}: {len(x)} GCFs (first 10) ===")
    print(x[cols].head(10).to_string(index=False))
print(f"\n=== Positive controls (KCB ≥ 80%): {len(ctrl)} compounds ===")
print(ctrl.head(15)[["kcb_composto", "kcb_similaridade", "tipo_estrutura", "especie_trabalho", "tamanho_pb"]]
      .to_string(index=False))

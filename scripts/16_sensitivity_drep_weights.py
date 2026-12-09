# =============================================================================
# Sensitivity of per-genome statistics to lineage redundancy (dRep)
#   Heavily sequenced lineages (e.g. M. arenicola, 162 genomes) can skew per-genome
#   means. Each statistic is computed in three ways:
#     sem_peso      — each genome counts 1
#     peso_dRep     — each genome counts 1/n, n = genomes in its 99.5% ANI cluster
#                     (recomputed within each analysed genome set)
#     media_especie — mean within each working species (95% ANI), then across species
#   in two sets: all genomes and only complete + near-complete ones.
# Output: 04_Quality/sensibilidade_pesos_drep.tsv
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

master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reg = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
reg["contig_edge"] = reg["contig_edge"].astype(str).str.lower().eq("true")
reg["conhecido"] = reg["conhecimento"].str.startswith("conhecido")
reg["novo"] = reg["conhecimento"].str.startswith("possivelmente novo")

# %% 2) Per-genome statistics
def by_genome(m, r):
    g = m[["accession", "especie_trabalho", "cluster_99.5"]].copy()
    g["peso"] = 1 / g.groupby("cluster_99.5")["accession"].transform("size")
    rr = r[r["accession"].isin(g["accession"])]
    comp = rr[~rr["contig_edge"]]
    agg = pd.DataFrame({
        "regioes": rr.groupby("accession").size(),
        "regioes_completas": comp.groupby("accession").size(),
        "frac_borda": rr.groupby("accession")["contig_edge"].mean(),
        "frac_conhecidos_completos": comp.groupby("accession")["conhecido"].mean(),
        "frac_novos_completos": comp.groupby("accession")["novo"].mean(),
    })
    for cl in ["PKS", "NRPS", "RiPP", "terpene"]:      # composition by class (antiSMASH category)
        agg[f"frac_{cl}"] = rr.assign(x=rr["categorias_antismash"].fillna("").str.split(";").map(lambda c: cl in c)) \
                              .groupby("accession")["x"].mean()
    g = g.merge(agg, left_on="accession", right_index=True, how="left")
    g[["regioes", "regioes_completas"]] = g[["regioes", "regioes_completas"]].fillna(0)
    return g

def summarise(g, label):
    metr = [c for c in g.columns if c not in ("accession", "especie_trabalho", "cluster_99.5", "peso")]
    out = []
    for c in metr:
        v = g[["especie_trabalho", "peso", c]].dropna()
        without = v[c].mean()
        weights = np.average(v[c], weights=v["peso"])
        sp = v.groupby("especie_trabalho")[c].mean().mean()
        out.append({"conjunto": label, "estatistica": c, "genomas": len(v),
                    "linhagens_99.5": g.loc[v.index, "cluster_99.5"].nunique(),
                    "especies": v["especie_trabalho"].nunique(),
                    "sem_peso": without, "peso_dRep": weights, "media_especie": sp,
                    "dif_rel_peso_%": 100 * (weights - without) / without if without else np.nan,
                    "dif_rel_especie_%": 100 * (sp - without) / without if without else np.nan})
    return out

rows = []
rows += summarise(by_genome(master, reg), "todos os genomas")
ok = master[master["conjunto_montagem"].isin(["completo", "quase_completo"])]
rows += summarise(by_genome(ok, reg), "completos + quase completos")
res = pd.DataFrame(rows)
res.to_csv(os.path.join(PROJECT, "04_Quality", "sensibilidade_pesos_drep.tsv"), sep="\t", index=False)

# %% 3) Summary
pd.set_option("display.width", 200)
for set_, r in res.groupby("conjunto", sort=False):
    print(f"\n=== {set_}: {r['genomas'].max()} genomes, {r['linhagens_99.5'].max()} lineages (99.5%), "
          f"{r['especies'].max()} species ===")
    print(r.set_index("estatistica")[["sem_peso", "peso_dRep", "media_especie", "dif_rel_peso_%",
                                      "dif_rel_especie_%"]].round(3).to_string())
print("\nLargest relative difference (|%|):",
      res[["dif_rel_peso_%", "dif_rel_especie_%"]].abs().max().round(1).to_dict())

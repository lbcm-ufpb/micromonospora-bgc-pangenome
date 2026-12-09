# =============================================================================
# Summary of the synteny comparisons (script 24) without double counting
#   Several MIBiG entries can be hit by the same antiSMASH region (e.g. everninomicin A and D), so the same pair of
#   BGCs would be counted once per compound. Here each pair of BGCs (genome + region) is counted once.
# Inputs : 11_KnownChemistry/synteny/sintenia_pares.tsv, sintenia_recortes.tsv
# Outputs: sintenia_resumo_classes.tsv (pairs of different species by class) and
#          sintenia_resumo_compostos.tsv (one row per compound); no re-run of script 24 is needed
# =============================================================================

# %% 1) Data
import os
import pandas as pd

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")

SYNTENY_DIR = os.path.join(PROJECT, "11_KnownChemistry", "synteny")
pairs = pd.read_csv(os.path.join(SYNTENY_DIR, "sintenia_pares.tsv"), sep="\t")
rec = pd.read_csv(os.path.join(SYNTENY_DIR, "sintenia_recortes.tsv"), sep="\t")
INTERPRETABLE = ["mesmo locus", "locus diferente", "parcial"]

# %% 2) Region of each genome in each pair, then one row per pair of BGCs
region = rec.set_index(["composto", "accession"])["regiao"]
pairs["regiao_a"] = [region[(c, g)] for c, g in zip(pairs["composto"], pairs["genoma_a"])]
pairs["regiao_b"] = [region[(c, g)] for c, g in zip(pairs["composto"], pairs["genoma_b"])]
pairs["par_bgc"] = [tuple(sorted([(a, x), (b, y)])) for a, x, b, y in
                    zip(pairs["genoma_a"], pairs["regiao_a"], pairs["genoma_b"], pairs["regiao_b"])]
between = pairs[~pairs["mesma_especie"]]
unique = between.drop_duplicates("par_bgc")
print(f"BGCs compared: {rec.drop_duplicates(['accession', 'regiao']).shape[0]} (recortes: {len(rec)}, "
      f"compounds: {rec['composto'].nunique()})")
print(f"Pairs of different species: {len(between)} counted per compound; {len(unique)} counted once per pair of BGCs")

# %% 3) Summary by class
tab = pd.DataFrame({"per compound": between["classe"].value_counts(), "unique BGC pairs": unique["classe"].value_counts()}).fillna(0).astype(int)
tab["% of unique BGC pairs"] = (100 * tab["unique BGC pairs"] / tab["unique BGC pairs"].sum()).round(1)
tab.index.name = "classe"
tab.to_csv(os.path.join(SYNTENY_DIR, "sintenia_resumo_classes.tsv"), sep="\t")
print("\nClass of the pairs of different species:"); print(tab.to_string())
interp = unique[unique["classe"].isin(INTERPRETABLE)]
print(f"Interpretable pairs (same locus, different locus or partial): {len(interp)} of {len(unique)}")

# %% 4) Summary per compound (pairs of different species)
by = between.groupby("composto")["classe"].value_counts().unstack(fill_value=0)
for c in INTERPRETABLE + ["inconclusivo (clusters divergentes)"]:
    if c not in by: by[c] = 0
by["pares_entre_especies"] = by.sum(axis=1)
by["especies"] = between.groupby("composto")[["especie_a", "especie_b"]].apply(lambda g: len(set(g["especie_a"]) | set(g["especie_b"])))
by.to_csv(os.path.join(SYNTENY_DIR, "sintenia_resumo_compostos.tsv"), sep="\t")
print(f"\nCompounds with pairs of different species: {len(by)}")
print(f"  with ≥ 1 pair in the same locus: {(by['mesmo locus'] > 0).sum()}")
print(f"  with ≥ 1 pair in different loci: {(by['locus diferente'] > 0).sum()}")
print(f"  with both: {((by['mesmo locus'] > 0) & (by['locus diferente'] > 0)).sum()}")
print(f"  only divergent clusters: {(by[INTERPRETABLE].sum(axis=1) == 0).sum()}")
print("\nSame BGC, different locus (cluster conservation ≥ 0.8, neighbourhood ≤ 0.2):")
print(unique[(unique["conservacao_cluster"] >= 0.8) & (unique["conservacao_vizinhanca"] <= 0.2)]
      [["composto", "especie_a", "especie_b", "conservacao_cluster", "conservacao_vizinhanca"]].to_string(index=False))

# =============================================================================
# Position of BGCs relative to the origin of replication (oriC) in the 142 complete genomes
#   oriC from the Bakta gff3 on the largest replicon (closest to dnaA if several; dnaA centre if no oriC).
#   Regions that span the sequence origin are unwrapped with the replicon length.
#   Relative position = circular distance from the BGC centre to oriC / (chromosome length / 2): 0 = oriC, 1 = terminus.
#   A) positions vs uniform (Kolmogorov-Smirnov); B) position by GCF group (conserved, no signal, exclusive): mean
#   within-genome difference with label permutations; C) position vs species per GCF (Spearman) and by class;
#   D) network core components (C1-C9).
# Uses the GCF phylogenetic signal from script 14. Outputs in 09_Chromosome/
# =============================================================================

# %% 1) Settings
import os, re, tarfile, io
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

BAKTA  = os.path.join(PROJECT, "02_Bakta")
OUTPUT  = os.path.join(PROJECT, "09_Chromosome"); os.makedirs(OUTPUT, exist_ok=True)
CACHE  = os.path.join(OUTPUT, "oriC_genomas_completos.tsv")
CUTOFF  = 0.3
N_PERM, SEED = 9999, 0

master  = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
regions = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
fams    = pd.read_csv(os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv"), sep="\t")
signal   = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_gcfs.tsv"), sep="\t")
core_file = os.path.join(PROJECT, "08_Network", "rede_nucleo_componentes.tsv")
complete = master.loc[master["usar_sintenia"], "accession"].tolist()
print(f"Complete genomes: {len(complete)}")

# %% 2) oriC of each complete genome (reads only the header and annotations of the Bakta gff3)
def read_oric(acc):
    file = os.path.join(BAKTA, acc + ".tar.gz")
    if not os.path.exists(file):
        return {"accession": acc, "fonte": "sem arquivo do Bakta"}
    size, oric, dnaa = {}, [], []
    with tarfile.open(file) as t:
        for m in t:
            if not m.name.endswith(".gff3"): continue
            for row in io.TextIOWrapper(t.extractfile(m), encoding="utf-8"):
                if row.startswith("##FASTA"): break
                if row.startswith("##sequence-region"):
                    _, sid, begin, end_ = row.split()[:4]; size[sid] = int(end_)
                    continue
                if row.startswith("#"): continue
                c = row.rstrip("\n").split("\t")
                if len(c) < 9: continue
                if c[2] == "oriC":
                    oric.append((c[0], int(c[3]), int(c[4])))
                elif c[2] == "CDS" and re.search(r"(^|;)gene=dnaA(;|$)", c[8]):
                    dnaa.append((c[0], int(c[3]), int(c[4])))
            break
    if not size:
        return {"accession": acc, "fonte": "gff3 sem sequence-region"}
    chrom = max(size, key=size.get); L = size[chrom]
    oric = [o for o in oric if o[0] == chrom]; dnaa = [d for d in dnaa if d[0] == chrom]
    circ = lambda a, b: min(abs(a - b), L - abs(a - b))
    if oric:
        if dnaa and len(oric) > 1:
            ref = (dnaa[0][1] + dnaa[0][2]) / 2
            oric.sort(key=lambda o: circ((o[1] + o[2]) / 2, ref))
        _, i, f = oric[0]; source_ = "oriC"
    elif dnaa:
        _, i, f = dnaa[0]; source_ = "dnaA (sem oriC)"
    else:
        return {"accession": acc, "contig": chrom, "comprimento": L, "fonte": "sem oriC nem dnaA"}
    return {"accession": acc, "contig": chrom, "comprimento": L, "oric_centro": (i + f) / 2,
            "n_oric_no_cromossomo": len(oric), "dnaA_distancia_pb": circ((i + f) / 2, (dnaa[0][1] + dnaa[0][2]) / 2)
            if dnaa else np.nan, "replicons": len(size), "fonte": source_}

if os.path.exists(CACHE):
    ori = pd.read_csv(CACHE, sep="\t")
    already = set(ori["accession"])
    missing = [a for a in complete if a not in already]
else:
    ori, missing = pd.DataFrame(), complete
if missing:
    print(f"Reading the Bakta gff3 of {len(missing)} genomes (a few minutes)...")
    with ThreadPoolExecutor(8) as ex:
        new_ones = pd.DataFrame(list(ex.map(read_oric, missing)))
    ori = pd.concat([ori, new_ones], ignore_index=True)
    ori.to_csv(CACHE, sep="\t", index=False)
print(ori["fonte"].value_counts().to_string())
print(f"oriC–dnaA distance (median): {ori['dnaA_distancia_pb'].median():,.0f} bp")
ori = ori.dropna(subset=["oric_centro"])

# %% 3) Relative position of each BGC and GCF attributes
r = regions[regions["accession"].isin(ori["accession"])].rename(columns={"contig": "contig_bgc"}) \
        .merge(ori.rename(columns={"contig": "contig_crom"}), on="accession")
outside = (r["contig_bgc"] != r["contig_crom"]).sum()
r = r[r["contig_bgc"] == r["contig_crom"]].copy()
# Regions that span the start/end of a circular replicon sequence have fim < inicio (antiSMASH).
# Unwrap them by adding the replicon length to fim, so size and centre are computed on the real region
# (without this, the size is negative and the centre falls in the middle of the chromosome).
crosses = r["fim"] < r["inicio"]
end_adj = np.where(crosses, r["fim"] + r["comprimento"], r["fim"])
r["tamanho_pb"] = end_adj - r["inicio"]
centre = ((r["inicio"] + end_adj) / 2) % r["comprimento"]
print(f"Regions spanning the sequence origin (unwrapped): {int(crosses.sum())}")
d = (centre - r["oric_centro"]) % r["comprimento"]
r["pos_rel"] = np.minimum(d, r["comprimento"] - d) / (r["comprimento"] / 2)   # 0 = oriC, 1 = terminus
r["braco"] = np.where(d <= r["comprimento"] / 2, "direito", "esquerdo")
print(f"\nBGCs on the chromosome of complete genomes: {len(r)} (off the chromosome: {outside})")

f = fams[np.isclose(fams["cutoff"], CUTOFF) & ~fams["mibig"]][["accession", "arquivo_regiao", "family_id", "bin_label"]]
f = f.merge(master[["accession", "especie_trabalho"]], on="accession")
n_species = f.groupby("family_id")["especie_trabalho"].nunique().rename("gcf_n_especies")
s = signal[np.isclose(signal["cutoff"], CUTOFF)][["family_id", "padrao", "conservacao"]]
r = r.merge(f[["accession", "arquivo_regiao", "family_id", "bin_label"]], on=["accession", "arquivo_regiao"], how="left")
r = r.merge(n_species, left_on="family_id", right_index=True, how="left").merge(s, on="family_id", how="left")
r["grupo"] = np.select([r["padrao"].fillna("").str.startswith("conservada"),
                        r["padrao"].fillna("").str.startswith("sem sinal"),
                        r["gcf_n_especies"] == 1],
                       ["conservada", "sem sinal", "exclusiva (1 espécie)"], "outra (não testada)")
r.loc[r["family_id"].isna(), "grupo"] = "sem GCF"
if os.path.exists(core_file):
    nuc = pd.read_csv(core_file, sep="\t")
    comp = {int(g): c for c, gs in zip(nuc["componente"], nuc["gcfs"]) for g in str(gs).split(";")}
    r["componente_nucleo"] = r["family_id"].map(lambda x: comp.get(int(x)) if pd.notna(x) else None)
r.to_csv(os.path.join(OUTPUT, "bgcs_posicao_oriC.tsv"), sep="\t", index=False)

# %% 4) Tests
rng = np.random.default_rng(SEED)
print("\n=== A) Distribution of positions (0 = oriC, 1 = terminus) ===")
ks = stats.kstest(r["pos_rel"], "uniform")
print(f"KS vs. uniform: D = {ks.statistic:.3f}, p = {ks.pvalue:.2e}; median = {r['pos_rel'].median():.2f}")
dens = pd.cut(r["pos_rel"], np.linspace(0, 1, 11), include_lowest=True).value_counts(sort=False, normalize=True)
print((dens * 10).round(2).rename("densidade relativa (1 = uniforme)").to_string())

PAIRS = [("conservada", "sem sinal"), ("conservada", "exclusiva (1 espécie)"), ("sem sinal", "exclusiva (1 espécie)")]
print("\n=== B) Position by GCF group ===")
print(r.groupby("grupo")["pos_rel"].agg(BGCs="size", mediana="median", media="mean").round(3).to_string())

def within_genome_diff(df, a, b):
    """Mean, across genomes that contain both groups, of (mean of b − mean of a), with p from permuting
    the labels within each genome."""
    sub = df[df["grupo"].isin([a, b])]
    blocks = [(x["pos_rel"].to_numpy(), (x["grupo"] == b).to_numpy())
              for _, x in sub.groupby("accession") if x["grupo"].nunique() == 2]
    def stat(bl): return np.mean([v[m].mean() - v[~m].mean() for v, m in bl])
    obs = stat(blocks)
    null_ = np.array([stat([(v, rng.permutation(m)) for v, m in blocks]) for _ in range(N_PERM)])
    p = (1 + (np.abs(null_) >= abs(obs)).sum()) / (N_PERM + 1)
    return len(blocks), obs, p

tests = []
for a, b in PAIRS:
    n, dlt, p = within_genome_diff(r, a, b)
    tests.append({"comparacao": f"{b} − {a}", "genomas": n, "diferenca_media_pos_rel": round(dlt, 3), "p_perm": p})
    print(f"{b} − {a}: mean within-genome difference = {dlt:+.3f} ({n} genomes), p = {p:.4f}")

print("\n=== C) Position × number of species per GCF and by class ===")
x = r.dropna(subset=["gcf_n_especies"])
rho, p = stats.spearmanr(x["gcf_n_especies"], x["pos_rel"])
print(f"Spearman (number of species per GCF × position): rho = {rho:.3f}, p = {p:.2e} ({len(x)} BGCs)")
tests.append({"comparacao": "Spearman n_especies × pos_rel", "genomas": r["accession"].nunique(),
               "diferenca_media_pos_rel": round(rho, 3), "p_perm": p})
band = pd.cut(x["gcf_n_especies"], [0, 1, 5, 20, 60, 500], labels=["1", "2–5", "6–20", "21–60", "> 60"])
print(x.groupby(band, observed=True)["pos_rel"].agg(BGCs="size", mediana="median").round(3).to_string())
cls = r["categorias_antismash"].fillna("").str.split(";")
for c in ["PKS", "NRPS", "RiPP", "terpene", "other"]:
    v = r.loc[cls.map(lambda l: c in l), "pos_rel"]
    print(f"  {c:8s} BGCs = {len(v):4d}  median = {v.median():.2f}")

if "componente_nucleo" in r:
    print("\n=== D) Network core components ===")
    nd = r.dropna(subset=["componente_nucleo"]).groupby("componente_nucleo")["pos_rel"].agg(
        BGCs="size", mediana="median", q1=lambda v: v.quantile(.25), q3=lambda v: v.quantile(.75))
    print(nd.round(2).to_string())
    nd.to_csv(os.path.join(OUTPUT, "nucleo_posicao_oriC.tsv"), sep="\t")
pd.DataFrame(tests).to_csv(os.path.join(OUTPUT, "testes_posicao_oriC.tsv"), sep="\t", index=False)
print("\nSaved to 09_Chromosome: oriC_genomas_completos.tsv, bgcs_posicao_oriC.tsv, testes_posicao_oriC.tsv, "
      "nucleo_posicao_oriC.tsv")

# %% 5) Sensitivity: without the network core components
# Core superfamilies (C1–C9) are split into several GCFs, some "sem sinal" despite a fixed inherited
# locus; B and C are repeated without these BGCs.
if "componente_nucleo" in r:
    outside_core = r[r["componente_nucleo"].isna()]
    print(f"\n=== Sensitivity: without the core BGCs ({len(r) - len(outside_core)} BGCs removed) ===")
    print(outside_core.groupby("grupo")["pos_rel"].agg(BGCs="size", mediana="median", media="mean").round(3).to_string())
    for a, b in PAIRS:
        n, dlt, p = within_genome_diff(outside_core, a, b)
        tests.append({"comparacao": f"[sem núcleo] {b} − {a}", "genomas": n,
                       "diferenca_media_pos_rel": round(dlt, 3), "p_perm": p})
        print(f"{b} − {a}: mean within-genome difference = {dlt:+.3f} ({n} genomes), p = {p:.4f}")
    x = outside_core.dropna(subset=["gcf_n_especies"])
    rho, p = stats.spearmanr(x["gcf_n_especies"], x["pos_rel"])
    tests.append({"comparacao": "[sem núcleo] Spearman n_especies × pos_rel", "genomas": x["accession"].nunique(),
                   "diferenca_media_pos_rel": round(rho, 3), "p_perm": p})
    print(f"Spearman (number of species × position), without the core: rho = {rho:.3f}, p = {p:.2e}")
    print("\nFraction of BGCs in the terminal half (position > 0.5):")
    print(pd.DataFrame({"todos": r.groupby("grupo")["pos_rel"].apply(lambda v: (v > 0.5).mean()),
                        "sem núcleo": outside_core.groupby("grupo")["pos_rel"].apply(lambda v: (v > 0.5).mean())})
          .round(3).to_string())
    pd.DataFrame(tests).to_csv(os.path.join(OUTPUT, "testes_posicao_oriC.tsv"), sep="\t", index=False)

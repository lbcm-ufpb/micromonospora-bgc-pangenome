# =============================================================================
# Known chemistry × genetic potential, species by species (NPAtlas)
#   - Downloads the NP Atlas (natural products with source organism) and keeps the compounds from
#     Micromonospora, Salinispora and Verrucosispora (genera merged into Micromonospora in GTDB).
#   - Links each compound to a working species (95% ANI): via the NCBI names of the genomes
#     of that species and, failing that, via the GTDB species epithet. "sp." is left without a species.
#   - Per species: no. of described compounds, no. with a BGC in MIBiG, year of the first compound.
#   - Tests (121 species with a reliable repertoire): are species with no described compound
#     richer in exclusive families and more isolated in the tree? Does sequencing effort
#     (no. of genomes) explain chemical exploration?
#   - Figure: species tree + described compounds + fraction of exclusive families.
# Outputs in 11_KnownChemistry/
# =============================================================================

# %% 1) NP Atlas
import os, re, sys, urllib.request
import numpy as np
import pandas as pd
from scipy import stats
sys.setrecursionlimit(20000)

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

OUTPUT = os.path.join(PROJECT, "11_KnownChemistry"); os.makedirs(OUTPUT, exist_ok=True)
URL_NPA = "https://www.npatlas.org/static/downloads/NPAtlas_download.tsv"
NPA_FILE = os.path.join(OUTPUT, "NPAtlas_download.tsv")
GENERA = ["Micromonospora", "Salinispora", "Verrucosispora"]
CUTOFF = 0.3

if not os.path.exists(NPA_FILE):
    # the site rejects (403) Python's default client: download identifying as a browser
    print("Downloading the NP Atlas...")
    req = urllib.request.Request(URL_NPA, headers={
        "User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36",
        "Accept": "text/tab-separated-values,text/plain,*/*", "Referer": "https://www.npatlas.org/download"})
    try:
        with urllib.request.urlopen(req, timeout=300) as r, open(NPA_FILE + ".part", "wb") as out:
            out.write(r.read())
        os.replace(NPA_FILE + ".part", NPA_FILE)
    except Exception as e:
        raise SystemExit(f"Download refused ({e}). Download the TSV manually from https://www.npatlas.org/download "
                         f"and place it at {NPA_FILE}; then run this cell again.")
npa = pd.read_csv(NPA_FILE, sep="\t", low_memory=False)
print(f"NP Atlas: {len(npa)} compounds")

def column(*cands):
    low = {c.lower(): c for c in npa.columns}
    for c in cands:
        if c in low: return low[c]
    raise KeyError(f"none of these columns in the NP Atlas: {cands}")
C_ID   = column("npaid", "npa_id")
C_NAME = column("compound_names", "compound_name", "name")
C_GENUS  = column("genus", "origin_genus")
C_SPECIES  = column("origin_species", "species")
try:    C_MIB = column("mibig_ids", "mibig_id", "mibig")
except KeyError: C_MIB = None
try:    C_YEAR = column("original_reference_year", "reference_year", "year")
except KeyError: C_YEAR = None

npa = npa[npa[C_GENUS].isin(GENERA)].copy()
# the NP Atlas species field often includes the strain ("pacifica CNS863"): keep only the epithet
SYNONYMS = {  # old spellings and synonyms → epithet used in the genomes (check against the literature)
    "purpurea": "echinospora",          # M. purpurea, later synonym of M. echinospora
    "inyoensis": "inyonensis", "olivoasterospora": "olivasterospora", "carbonaceae": "carbonacea",
    "matsumotoense": "matsumotoensis", "peucetica": "peucetia"}
raw = npa[C_SPECIES].fillna("").astype(str).str.strip().str.lower()
raw = raw.str.replace(r"^(micromonospora|salinispora|verrucosispora)\s+", "", regex=True)
first = raw.str.split().str[0].fillna("")
npa["sem_especie"] = first.isin(["", "sp", "sp.", "spp.", "nan", "strain"]) | first.str.contains(r"\d") \
                     | ~first.str.fullmatch(r"[a-z]+")
npa["epiteto"] = first.map(lambda e: SYNONYMS.get(e, e))
npa["cepa_ou_nota"] = raw
npa["tem_mibig"] = npa[C_MIB].fillna("").astype(str).str.contains("BGC") if C_MIB else False
print("\nCompounds per source genus in the NP Atlas:")
print(npa.groupby(C_GENUS).agg(compostos=(C_ID, "nunique"), sem_especie=("sem_especie", "sum"),
                              com_BGC_no_MIBiG=("tem_mibig", "sum")).to_string())

# %% 2) Link each compound to a working species
master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
ncbi = pd.read_csv(os.path.join(PROJECT, "00_Dataset", "info_assemblies_ncbi.tsv"), sep="\t")[["accession", "organismo_ncbi"]]
g = master[["accession", "especie_trabalho", "especie_gtdb"]].merge(ncbi, on="accession", how="left")
g["binomio_ncbi"] = g["organismo_ncbi"].fillna("").str.split().str[:2].str.join(" ")
g = g[~g["binomio_ncbi"].str.endswith(" sp.")]
# NCBI name (genus + epithet) → most frequent working species
ncbi_map = g.groupby("binomio_ncbi")["especie_trabalho"].agg(lambda s: s.value_counts().index[0]).to_dict()
# epithet → working species (via the NCBI name of any genus and via the GTDB name)
ep_map = {}
for name_, sp in ncbi_map.items():
    ep_map.setdefault(name_.split()[-1].lower(), sp)
for sp in master["especie_trabalho"].unique():
    ep = sp.split()[-1].lower()
    ep_map.setdefault(re.sub(r"_[a-z]$", "", ep), sp)

def link(r):
    if r["sem_especie"]: return None, "sem espécie (sp.)"
    name_ = f"{r[C_GENUS]} {r['epiteto']}"
    if name_ in ncbi_map: return ncbi_map[name_], "nome NCBI"
    if r["epiteto"] in ep_map: return ep_map[r["epiteto"]], "epíteto"
    return None, "espécie sem genoma no dataset"
lig = npa.apply(link, axis=1, result_type="expand"); npa["especie_trabalho"], npa["ligacao"] = lig[0], lig[1]
print("\nLinking of compounds to working species:")
print(npa["ligacao"].value_counts().to_string())
no_genus = npa[npa["ligacao"] == "espécie sem genoma no dataset"].groupby([C_GENUS, "epiteto"])[C_ID].nunique() \
              .sort_values(ascending=False)
no_genus.rename("compostos").to_csv(os.path.join(OUTPUT, "npatlas_especies_sem_genoma.tsv"), sep="\t")
print("Species with compounds but no genome in the dataset (check synonyms):")
print(no_genus.head(20).to_string())
npa.to_csv(os.path.join(OUTPUT, "npatlas_micromonospora.tsv"), sep="\t", index=False)

# %% 3) Per species: chemical exploration × genetic potential
by_species = npa.dropna(subset=["especie_trabalho"]).groupby("especie_trabalho").agg(
    compostos=(C_ID, "nunique"), compostos_com_BGC=("tem_mibig", "sum"),
    **({"primeiro_ano": (C_YEAR, "min")} if C_YEAR else {}))
sp = pd.DataFrame({"genomas": master.groupby("especie_trabalho").size(),
                    "genomas_completos_ou_quase": master[master["conjunto_montagem"].isin(["completo", "quase_completo"])]
                                                  .groupby("especie_trabalho").size()}).fillna(0)
sp = sp.join(by_species).fillna({"compostos": 0, "compostos_com_BGC": 0})
novel = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_novidade_especies.tsv"), sep="\t")
novel = novel[np.isclose(novel["cutoff"], CUTOFF)].set_index("especie_trabalho")
sp = sp.join(novel[["total", "exclusivas", "fracao_exclusivas", "dist_especie_mais_proxima"]])
sp["explorada"] = sp["compostos"] > 0
sp.to_csv(os.path.join(OUTPUT, "exploracao_quimica_por_especie.tsv"), sep="\t")

n_comp = npa[C_ID].nunique()
print(f"\n=== Overview ===\nCompounds described in {'/'.join(GENERA)}: {n_comp} "
      f"(with a linked BGC in MIBiG: {int(npa['tem_mibig'].sum())}; without species: {int(npa['sem_especie'].sum())})")
print(f"Working species with ≥ 1 compound: {int(sp['explorada'].sum())} of {len(sp)} "
      f"({sp['explorada'].mean():.0%})")
print(f"Concentrated compounds: the 5 most studied species account for "
      f"{sp['compostos'].nlargest(5).sum():.0f} of the {sp['compostos'].sum():.0f} compounds linked to species")
print(sp.sort_values("compostos", ascending=False).head(10)[["genomas", "compostos", "compostos_com_BGC"]].to_string())

f = sp.dropna(subset=["fracao_exclusivas"])
print(f"\n=== Species with a reliable repertoire (n = {len(f)}) ===")
print(f.groupby("explorada")[["fracao_exclusivas", "exclusivas", "total", "dist_especie_mais_proxima", "genomas"]]
      .median().round(3).rename(index={True: "with compounds", False: "without compounds"}).to_string())
tests = []
for v in ["fracao_exclusivas", "exclusivas", "dist_especie_mais_proxima", "total", "genomas"]:
    a, b = f.loc[f["explorada"], v].dropna(), f.loc[~f["explorada"], v].dropna()
    if len(a) > 2 and len(b) > 2:
        u = stats.mannwhitneyu(a, b); tests.append({"variavel": v, "mediana_com": a.median(), "mediana_sem": b.median(),
                                                     "p_mannwhitney": u.pvalue})
for v in ["fracao_exclusivas", "dist_especie_mais_proxima", "genomas"]:
    rho, p = stats.spearmanr(f["compostos"], f[v], nan_policy="omit")
    tests.append({"variavel": f"Spearman compostos × {v}", "mediana_com": rho, "mediana_sem": np.nan, "p_mannwhitney": p})
# control for sequencing effort: partial (rank) correlation compounds × exclusives | genomes
r = f[["compostos", "fracao_exclusivas", "genomas"]].rank()
res = lambda y, x: y - np.polyval(np.polyfit(x, y, 1), x)
rp, pp = stats.pearsonr(res(r["compostos"], r["genomas"]), res(r["fracao_exclusivas"], r["genomas"]))
tests.append({"variavel": "parcial compostos × fracao_exclusivas | genomas", "mediana_com": rp, "mediana_sem": np.nan,
               "p_mannwhitney": pp})
tt = pd.DataFrame(tests); tt.to_csv(os.path.join(OUTPUT, "exploracao_quimica_testes.tsv"), sep="\t", index=False)
print(tt.round(4).to_string(index=False))

# %% 4) Figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

class No:
    __slots__ = ("filhos", "nome", "comp")
    def __init__(self): self.filhos, self.nome, self.comp = [], None, 0.0
def read_newick(text_):
    stack, root = [], No(); node = root
    for t in re.findall(r"\(|\)|,|:[^,();]+|[^,():;]+", text_.strip().rstrip(";")):
        if t == "(": f_ = No(); node.filhos.append(f_); stack.append(node); node = f_
        elif t == ",": f_ = No(); stack[-1].filhos.append(f_); node = f_
        elif t == ")": node = stack.pop()
        elif t.startswith(":"): node.comp = float(t[1:])
        elif not node.filhos: node.nome = t
    return root
def leaves(n): return [n.nome] if not n.filhos else [x for f_ in n.filhos for x in leaves(f_)]
def reroot(root, leaf):
    neighbourhood = {}
    def link_(n):
        for f_ in n.filhos:
            neighbourhood.setdefault(id(n), (n, []))[1].append((f_, f_.comp)); neighbourhood.setdefault(id(f_), (f_, []))[1].append((n, f_.comp)); link_(f_)
    link_(root)
    target = next(v[0] for v in neighbourhood.values() if v[0].nome == leaf)
    def build(old, prev, c):
        new_one = No(); new_one.nome, new_one.comp = old.nome, c
        for nb, l in neighbourhood[id(old)][1]:
            if nb is not prev: new_one.filhos.append(build(nb, old, l))
        if new_one.filhos: new_one.nome = None
        return new_one
    parent, l = neighbourhood[id(target)][1][0]
    new_ = No(); new_.filhos = [build(target, parent, l / 2), build(parent, target, l / 2)]; return new_
def prune(n, keep):
    if not n.filhos:
        if n.nome not in keep: return None
        c = No(); c.nome, c.comp = n.nome, n.comp; return c
    fs = [c for c in (prune(f_, keep) for f_ in n.filhos) if c is not None]
    if not fs: return None
    if len(fs) == 1: fs[0].comp += n.comp; return fs[0]
    c = No(); c.filhos, c.comp = fs, n.comp; return c

reps = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "representantes_especies.tsv"), sep="\t")
acc_species = dict(zip(reps["accession"], reps["especie_trabalho"]))
GE = {"GCF_000284295.1", "GCF_000494755.1", "GCF_000237145.1"}
tree = read_newick(open(os.path.join(PROJECT, "07_Phylogeny", "arvore_especies_iqtree_ufboot.tre")).read())
tree = prune(reroot(tree, next(x for x in leaves(tree) if x in GE)), set(acc_species))
order = leaves(tree); species_order = [acc_species[a] for a in order]; y_de = {a: i for i, a in enumerate(order)}
segs = []
def rec(n, x):
    x1 = x + n.comp
    if not n.filhos:
        y = y_de[n.nome]; segs.append(((x, y), (x1, y))); return y
    ys = [rec(f_, x1) for f_ in n.filhos]; y = (min(ys) + max(ys)) / 2
    segs.extend([((x, y), (x1, y)), ((x1, min(ys)), (x1, max(ys)))]); return y
rec(tree, 0.0)

plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.6})
fig = plt.figure(figsize=(7.2, 8.2))
gs = fig.add_gridspec(2, 5, width_ratios=[1.0, 0.7, 0.35, 0.32, 1.5], height_ratios=[1, 1], wspace=0.08, hspace=0.35)
ax_t = fig.add_subplot(gs[:, 0]); ax_c = fig.add_subplot(gs[:, 1], sharey=ax_t); ax_x = fig.add_subplot(gs[:, 2], sharey=ax_t)
ax_t.add_collection(LineCollection(segs, colors="black", linewidths=0.35)); ax_t.autoscale()
ax_t.set_ylim(len(order) - 0.5, -0.5); ax_t.axis("off")
ax_t.set_title("A", loc="left", fontsize=9, fontweight="bold")
yy = np.arange(len(order))
comp = sp.reindex(species_order)["compostos"].fillna(0).to_numpy()
ax_c.barh(yy, np.log10(comp + 1), color=np.where(comp > 0, "#2166ac", "white"), height=1.0, lw=0)
ax_c.set_xlabel("Described compounds\n(log10 n + 1)"); ax_c.set_yticks([]); ax_c.spines[["left", "right", "top"]].set_visible(False)
fx = sp.reindex(species_order)["fracao_exclusivas"].to_numpy()
ax_x.barh(yy, np.nan_to_num(fx), color="#e08214", height=1.0, lw=0)
ax_x.scatter(np.zeros(np.isnan(fx).sum()) + 0.02, yy[np.isnan(fx)], s=0.3, color="#cccccc")
ax_x.set_xlim(0, 1); ax_x.set_xlabel("Exclusive\nGCF fraction"); ax_x.set_yticks([])
ax_x.spines[["left", "right", "top"]].set_visible(False)
# B) exclusive fraction: species with × without compounds
ax_b = fig.add_subplot(gs[0, 4]); ax_s = fig.add_subplot(gs[1, 4])
content = [f.loc[~f["explorada"], "fracao_exclusivas"], f.loc[f["explorada"], "fracao_exclusivas"]]
ax_b.boxplot(content, widths=0.5, showfliers=False, medianprops={"color": "black"})
for i, d in enumerate(content, 1):
    ax_b.scatter(i + np.random.default_rng(1).uniform(-0.15, 0.15, len(d)), d, s=6, alpha=0.6, lw=0,
                 color=["#e08214", "#2166ac"][i - 1])
ax_b.set_xticks([1, 2]); ax_b.set_xticklabels([f"No compounds\n(n = {len(content[0])})", f"≥ 1 compound\n(n = {len(content[1])})"])
ax_b.set_ylabel("Exclusive GCF fraction"); ax_b.spines[["right", "top"]].set_visible(False)
pb = next((t["p_mannwhitney"] for t in tests if t["variavel"] == "fracao_exclusivas"), np.nan)
ax_b.set_title(f"B   Mann–Whitney p = {pb:.2g}", loc="left", fontsize=8, fontweight="bold")
# C) isolation × compounds
ax_s.scatter(f["dist_especie_mais_proxima"], np.log10(f["compostos"] + 1), s=8, alpha=0.7, lw=0,
             c=np.where(f["explorada"], "#2166ac", "#e08214"))
ax_s.set_xlabel("Distance to the closest species (subst./site)"); ax_s.set_ylabel("Described compounds (log10 n + 1)")
ax_s.spines[["right", "top"]].set_visible(False)
ax_s.set_title("C   Isolation × chemical exploration", loc="left", fontsize=8, fontweight="bold")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"Fig_chemical_exploration.{ext}"), dpi=600, bbox_inches="tight")
plt.close(fig)
print("\nFigure:", os.path.join(OUTPUT, "Fig_chemical_exploration.png"))

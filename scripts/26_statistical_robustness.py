# =============================================================================
# Statistical robustness checks
#   A) Isolation x novelty with phylogenetic non-independence: PGLS (Pagel's lambda by ML) of the
#      fraction of species-exclusive GCFs on log10(distance to the nearest species), with sampling
#      effort (log no. of genomes) as covariate; repeated with the repertoire of one genome per species.
#   B) Sampling effort in the phylogenetic signal: script 14 scores a GCF as present if it occurs in ANY
#      high-contiguity genome of the species. Here presence is scored in ONE genome per species: the tree
#      representative and N_DRAWS random draws; compared by fraction conserved, Mantel rho and
#      per-GCF agreement with the main analysis.
#   C) Open pangenome vs. fragmentation/sampling: GCF accumulation curves and Heaps' gamma (95% interval
#      from permutations) in six versions (BiG-SCAPE union / one genome per species; BiG-SLiCE all BGCs,
#      complete BGCs only, same 121 species, complete BGCs of high-contiguity genomes).
# Inputs: tables from scripts 6, 11, 13 and 14
# Outputs: 12_Robustness/robustez_*.tsv and FigS_statistical_robustness (PNG and PDF)
# =============================================================================

# %% 1) Settings and functions (trees, parsimony and PGLS; same implementations as scripts 14 and 22)
import os, re, sys, textwrap
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
sys.setrecursionlimit(20000)

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")

TREE = os.path.join(PROJECT, "07_Phylogeny", "arvore_especies_iqtree_ufboot.tre")
REPS   = os.path.join(PROJECT, "07_Phylogeny", "representantes_especies.tsv")
MASTER = os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv")
FAMS   = os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv")
SLICE  = os.path.join(PROJECT, "06_GCFs", "bigslice_tsv")
MAIN  = os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_gcfs.tsv")   # output of script 14
OUTPUT  = os.path.join(PROJECT, "12_Robustness")
os.makedirs(OUTPUT, exist_ok=True)
OUTGROUP = {"GCF_000284295.1", "GCF_000494755.1", "GCF_000237145.1"}
SET_OK = ["completo", "quase_completo"]        # high-contiguity set (closed + highly contiguous)
N_PERM, N_DRAWS, N_PERM_DRAW, N_CURVES = 999, 20, 499, 100
SEED, FDR = 0, 0.05

class No:
    __slots__ = ("filhos", "nome", "pai", "comp", "sup")
    def __init__(self):
        self.filhos, self.nome, self.pai, self.comp, self.sup = [], None, None, 0.0, None

def read_newick(text_):
    tokens = re.findall(r"\(|\)|,|:[^,();]+|[^,():;]+", text_.strip().rstrip(";"))
    root = No(); node = root
    for t in tokens:
        if t == "(":
            f = No(); f.pai = node; node.filhos.append(f); node = f
        elif t == ",":
            f = No(); f.pai = node.pai; node.pai.filhos.append(f); node = f
        elif t == ")":
            node = node.pai
        elif t.startswith(":"):
            node.comp = float(t[1:])
        elif not node.filhos:
            node.nome = t
    return root

def leaves(node):
    return [node.nome] if not node.filhos else [x for f in node.filhos for x in leaves(f)]

def reroot(root, leaf):
    neighbourhood = {}
    def link_(n):
        for f in n.filhos:
            neighbourhood.setdefault(id(n), (n, []))[1].append((f, f.comp))
            neighbourhood.setdefault(id(f), (f, []))[1].append((n, f.comp))
            link_(f)
    link_(root)
    target = next(v[0] for v in neighbourhood.values() if v[0].nome == leaf)
    def build(old, previous, comp):
        new_one = No(); new_one.nome, new_one.comp = old.nome, comp
        for nb, l in neighbourhood[id(old)][1]:
            if nb is not previous:
                c = build(nb, old, l); c.pai = new_one; new_one.filhos.append(c)
        if new_one.filhos: new_one.nome = None
        return new_one
    target_parent, l = neighbourhood[id(target)][1][0]
    new_ = No()
    a, b = build(target, target_parent, l / 2), build(target_parent, target, l / 2)
    a.pai = b.pai = new_; new_.filhos = [a, b]
    return new_

def prune(node, keep):
    """Pruned copy (the input tree is not modified)."""
    if not node.filhos:
        if node.nome not in keep: return None
        new_one = No(); new_one.nome, new_one.comp = node.nome, node.comp
        return new_one
    children = [c for c in (prune(f, keep) for f in node.filhos) if c is not None]
    if not children: return None
    if len(children) == 1:
        children[0].comp += node.comp
        return children[0]
    new_one = No(); new_one.filhos, new_one.comp = children, node.comp
    for f in children: f.pai = new_one
    return new_one

def ingroup(root):
    fol = leaves(root)
    r = reroot(root, next(x for x in fol if x in OUTGROUP))
    return prune(r, set(fol) - OUTGROUP)

def distances(root):
    names_ = leaves(root); idx = {n: i for i, n in enumerate(names_)}
    D = np.zeros((len(names_), len(names_)))
    def descending(n, depth):
        if not n.filhos: return [(idx[n.nome], depth)]
        groups = [descending(f, depth + f.comp) for f in n.filhos]
        for a in range(len(groups)):
            ia = np.array([i for i, _ in groups[a]]); pa = np.array([p for _, p in groups[a]])
            for b in range(a + 1, len(groups)):
                ib = np.array([i for i, _ in groups[b]]); pb = np.array([p for _, p in groups[b]])
                d = pa[:, None] + pb[None, :] - 2 * depth
                D[np.ix_(ia, ib)] = d; D[np.ix_(ib, ia)] = d.T
        return [t for g in groups for t in g]
    descending(root, 0.0)
    return names_, D

def covariance(root):
    """Brownian covariance matrix: shared branch length from the root to the MRCA."""
    names_ = leaves(root); idx = {n: i for i, n in enumerate(names_)}
    V = np.zeros((len(names_), len(names_)))
    def descending(n, depth):
        if not n.filhos:
            i = idx[n.nome]; V[i, i] = depth; return [i]
        groups = [descending(c, depth + c.comp) for c in n.filhos]
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                V[np.ix_(groups[a], groups[b])] = depth; V[np.ix_(groups[b], groups[a])] = depth
        return [i for g in groups for i in g]
    descending(root, 0.0)
    return names_, V

def parsimony(node, states, ix):
    def cost(n):
        if not n.filhos:
            s = states[:, ix[n.nome]]
            return np.stack([np.where(s == 0, 0, 10**6), np.where(s == 1, 0, 10**6)], axis=1)
        c = np.zeros((states.shape[0], 2))
        for f in n.filhos:
            cf = cost(f)
            c[:, 0] += np.minimum(cf[:, 0], cf[:, 1] + 1)
            c[:, 1] += np.minimum(cf[:, 1], cf[:, 0] + 1)
        return c
    return cost(node).min(axis=1)

def spearman(a, b):
    return stats.spearmanr(np.asarray(a, float), np.asarray(b, float)).statistic

def bh(p):
    return stats.false_discovery_control(np.asarray(p, float), method="bh")

def pgls(y, X, V, lam):
    Vl = V * lam; np.fill_diagonal(Vl, np.diag(V))
    L = np.linalg.cholesky(Vl); Li = np.linalg.inv(L)
    ys, Xs = Li @ y, Li @ X
    b, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
    r = ys - Xs @ b; n, p = X.shape
    ll = -0.5 * (n * np.log(2 * np.pi * (r @ r / n)) + 2 * np.log(np.diag(L)).sum() + n)
    cov = (r @ r / (n - p)) * np.linalg.inv(Xs.T @ Xs)
    return b, np.sqrt(np.diag(cov)), ll

def fit_pgls(d, response, preds, V, label):
    y = d[response].to_numpy(float)
    X = np.column_stack([np.ones(len(d))] + [d[c].to_numpy(float) for c in preds])
    grid = np.linspace(0, 1, 101)                      # grid[0] == 0: the model without phylogeny
    fits = [pgls(y, X, V, l) for l in grid]
    i = int(np.argmax([a[2] for a in fits]))
    lam, (b, se, ll), (b0, se0, ll0) = grid[i], fits[i], fits[0]
    gl = len(y) - X.shape[1]
    p_lam = stats.chi2.sf(2 * (ll - ll0), 1) / 2 if lam > 0 else 1.0
    return pd.DataFrame([{"analise": label, "modelo": f"{response} ~ {' + '.join(preds)}", "termo": t,
                          "lambda": lam, "p_lambda_0": p_lam, "coef": bb, "ep": ss,
                          "p": 2 * stats.t.sf(abs(bb / ss), gl),
                          "coef_sem_filogenia": bb0, "p_sem_filogenia": 2 * stats.t.sf(abs(bb0 / ss0), gl)}
                         for t, bb, ss, bb0, ss0 in zip(["intercepto"] + preds, b, se, b0, se0)])

# %% 2) Data
master = pd.read_csv(MASTER, sep="\t")
reps = pd.read_csv(REPS, sep="\t")
acc_species = dict(zip(master["accession"], master["especie_trabalho"]))
reps_ok = reps[reps["conjunto_montagem"].isin(SET_OK)]
species_ok = set(reps_ok["especie_trabalho"])
tip_of = dict(zip(reps_ok["especie_trabalho"], reps_ok["accession"]))          # species → tree tip
n_genomes = master.groupby("especie_trabalho").size()
hc = master[master["conjunto_montagem"].isin(SET_OK) & master["especie_trabalho"].isin(species_ok)]
n_hc_genomes = hc.groupby("especie_trabalho").size()
hc_genomes = hc.groupby("especie_trabalho")["accession"].apply(list)

fams_all = pd.read_csv(FAMS, sep="\t")
fams_all = fams_all[~fams_all["mibig"]].merge(
    master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession")
CUTOFFS = sorted(fams_all["cutoff"].unique())
fams = fams_all[fams_all["conjunto_montagem"].isin(SET_OK)]

tree_all = ingroup(read_newick(open(TREE).read()))
tree = prune(tree_all, set(tip_of.values()))
fol = leaves(tree); sp = [acc_species[a] for a in fol]; ix = {a: i for i, a in enumerate(fol)}   # leaf order of tree
f_by_cutoff = {c: fams[(fams["cutoff"] == c) & fams["especie_trabalho"].isin(sp)] for c in CUTOFFS}
print(f"Species in the tree: {len(leaves(tree_all))} | focal (high contiguity): {len(sp)} | "
      f"high-contiguity genomes: {len(hc)}; species with ≥ 2: {(n_hc_genomes >= 2).sum()}")

# %% 3) A — Isolation × fraction of exclusive GCFs, with PGLS
names_t, D_t = distances(tree_all)
np.fill_diagonal(D_t, np.inf)
isolation = {acc_species[a]: D_t[i].min() for i, a in enumerate(names_t)}
V = covariance(tree)[1]                                 # rows/columns in the order of sp

def count(f, excl, suf):
    """Per species: no. of GCFs and no. of species-exclusive GCFs."""
    return f.groupby("especie_trabalho")["family_id"].agg(
        **{"total" + suf: "nunique", "exclusivas" + suf: lambda s: len(set(s) & excl)})

res_iso, iso_data = [], []
for c in CUTOFFS:
    n = fams_all[fams_all["cutoff"] == c].groupby("family_id")["especie_trabalho"].nunique()
    excl = set(n[n == 1].index)                         # exclusivity assessed with all genomes
    f = f_by_cutoff[c]
    d = pd.DataFrame(index=pd.Index(sp, name="especie_trabalho")) \
          .join(count(f, excl, "")).join(count(f[f["accession"].isin(tip_of.values())], excl, "_rep")).fillna(0)
    for suf in ("", "_rep"):
        d["frac_exclusivas" + suf] = d["exclusivas" + suf] / d["total" + suf].where(d["total" + suf] > 0)
    d["isolamento"] = d.index.map(isolation)
    d["log10_isolamento"] = np.log10(d["isolamento"])
    for col, n in (("log_genomas", n_genomes), ("log_genomas_hc", n_hc_genomes)):
        d[col] = np.log(d.index.map(n).astype(float))
    ok = d[["frac_exclusivas", "frac_exclusivas_rep"]].notna().all(axis=1).to_numpy()
    dd, VV = d[ok], V[np.ix_(ok, ok)]
    print(f"\n=== A) Isolation, cutoff {c}: {len(dd)} species ===")
    print(f"Spearman (no phylogeny, as in script 14): ρ = {spearman(dd['isolamento'], dd['frac_exclusivas']):.3f}; "
          f"no. of genomes × exclusive fraction: ρ = {spearman(dd['log_genomas'], dd['frac_exclusivas']):.3f}; "
          f"no. of genomes × isolation: ρ = {spearman(dd['log_genomas'], dd['isolamento']):.3f}")
    for resp, preds, label_ in [
            ("frac_exclusivas", ["log10_isolamento"], "união, sem covariável"),
            ("frac_exclusivas", ["log10_isolamento", "log_genomas_hc"], "união + esforço (genomas de alta contiguidade)"),
            ("frac_exclusivas", ["log10_isolamento", "log_genomas"], "união + esforço (todos os genomas)"),
            ("frac_exclusivas_rep", ["log10_isolamento", "log_genomas"], "um genoma por espécie + esforço"),
            ("total", ["log10_isolamento", "log_genomas_hc"], "controle: total de GCFs")]:
        t = fit_pgls(dd, resp, preds, VV, label_).assign(cutoff=c)
        res_iso.append(t)
        ti = t[t["termo"] == "log10_isolamento"].iloc[0]
        print(f"  {label_:48s} λ = {ti['lambda']:.2f} | isolation: coef = {ti['coef']:+.3f} ± {ti['ep']:.3f}, "
              f"p = {ti['p']:.2g} (no phylogeny p = {ti['p_sem_filogenia']:.2g})")
    iso_data.append(dd.assign(cutoff=c).reset_index())
res_iso = pd.concat(res_iso)
res_iso.to_csv(os.path.join(OUTPUT, "robustez_isolamento_pgls.tsv"), sep="\t", index=False)
pd.concat(iso_data).to_csv(os.path.join(OUTPUT, "robustez_isolamento_dados.tsv"), sep="\t", index=False)

# %% 4) B — Phylogenetic signal with presence measured in a single genome per species
D = distances(tree)[1]                                  # rows/columns in the order of sp
iu = np.triu_indices(len(sp), 1)

def signal(f_cutoff, n_perm, seed):
    """f_corte: rows (family_id, especie_trabalho) that define presence."""
    rng = np.random.default_rng(seed)
    pres = (f_cutoff.groupby(["family_id", "especie_trabalho"]).size().unstack(fill_value=0) > 0) \
             .reindex(columns=sp, fill_value=False).astype(int)
    n_pres = pres.sum(axis=1)
    info = pres[(n_pres >= 2) & (n_pres <= len(sp) - 2)]
    rows = []
    for fam_id, x in info.iterrows():
        x = x.to_numpy()
        costs = parsimony(tree, np.vstack([x] + [rng.permutation(x) for _ in range(n_perm)]), ix)
        obs, nulls = costs[0], costs[1:]; mn = nulls.mean()
        rows.append({"family_id": fam_id, "especies_com": int(x.sum()),
                       "conservacao": (mn - obs) / (mn - 1) if mn > 1 else np.nan,
                       "p": (1 + (nulls <= obs).sum()) / (n_perm + 1)})
    r = pd.DataFrame(rows); r["q"] = bh(r["p"]); r["conservada"] = r["q"] < FDR
    M = pres.to_numpy().T                                # species (order of sp) × GCFs
    inter = M @ M.T; un = M.sum(1)[:, None] + M.sum(1)[None, :] - inter
    J = 1 - np.divide(inter, un, out=np.zeros(inter.shape), where=un > 0)
    return r, spearman(D[iu], J[iu]), pres.sum(axis=0)

main = pd.read_csv(MAIN, sep="\t") if os.path.exists(MAIN) else None
res_sin, by_gcf = [], []
for c in CUTOFFS:
    f = f_by_cutoff[c]; res_c = []
    r_u, rho_u, gcfs_u = signal(f, N_PERM, SEED)
    if main is not None:                           # use exactly the published classification from script 14
        ref = main[np.isclose(main["cutoff"], c)][["family_id", "conservada"]]
    else:
        ref = r_u[["family_id", "conservada"]]
    gu = gcfs_u.reindex(sp)
    print(f"\n=== B) Phylogenetic signal, cutoff {c} ===")
    print(f"Effort: no. of high-contiguity genomes × no. of GCFs of the species (union): "
          f"ρ = {spearman(np.log(n_hc_genomes.reindex(sp)), gu):.2f}")
    def log_(label, r, rho, k=None):
        m = ref.merge(r[["family_id", "conservada"]], on="family_id", suffixes=("", "_alt"))
        res_c.append({"cutoff": c, "analise": label, "sorteio": k, "gcfs_testadas": len(r),
                      "frac_conservadas": r["conservada"].mean(), "conservacao_mediana": r["conservacao"].median(),
                      "mantel_rho": rho, "gcfs_em_comum_com_principal": len(m),
                      "concordancia_com_principal": (m["conservada"] == m["conservada_alt"]).mean(),
                      "conservadas_principal_que_continuam": m.loc[m["conservada"], "conservada_alt"].mean()})
    log_("união dos genomas (principal)", r_u, rho_u)
    r_r, rho_r, _ = signal(f[f["accession"].isin(tip_of.values())], N_PERM, SEED)
    log_("um genoma: representante da árvore", r_r, rho_r)
    by_gcf.append(r_r.assign(cutoff=c, analise="representante"))
    rng = np.random.default_rng(SEED + 100)
    for k in range(N_DRAWS):
        chosen = {lst[rng.integers(len(lst))] for lst in hc_genomes.reindex(sp)}
        r_s, rho_s, _ = signal(f[f["accession"].isin(chosen)], N_PERM_DRAW, SEED + 10 + k)
        log_("um genoma: sorteado", r_s, rho_s, k + 1)
        print(f"  draw {k + 1}/{N_DRAWS} ok", flush=True)
    res_sin += res_c
    t = pd.DataFrame(res_c)
    fixed = t[t["sorteio"].isna()].set_index("analise").drop(columns=["cutoff", "sorteio"])
    sort_ = t[t["sorteio"].notna()].drop(columns=["cutoff", "analise", "sorteio"])
    print(fixed.round(3).T.to_string())
    print("Draws (median [min–max]):")
    for col in sort_.columns:
        print(f"  {col}: {sort_[col].median():.3g} [{sort_[col].min():.3g}–{sort_[col].max():.3g}]")
res_sin = pd.DataFrame(res_sin)
res_sin.to_csv(os.path.join(OUTPUT, "robustez_sinal_um_genoma.tsv"), sep="\t", index=False)
pd.concat(by_gcf).to_csv(os.path.join(OUTPUT, "robustez_sinal_representante_gcfs.tsv"), sep="\t", index=False)

# %% 5) C — Accumulation curves and Heaps' exponent
meta = pd.read_csv(os.path.join(SLICE, "bgc_metadata.tsv"), sep="\t",
                   usecols=lambda col: not col.startswith(("class-", "taxon-")))
meta = meta.rename(columns={meta.columns[0]: "bgc_id", "genome": "accession"})
memb = pd.read_csv(os.path.join(SLICE, "gcf_membership.tsv"), sep="\t"); memb.columns = ["bgc_id", "gcf"]
sl = meta.merge(memb, on="bgc_id").merge(master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession")
sc = fams_all[np.isclose(fams_all["cutoff"], 0.3)]

rng_c = np.random.default_rng(SEED)
def accumulation(df, col):
    sets_ = df.groupby("especie_trabalho")[col].apply(set).tolist()
    curves = np.zeros((N_CURVES, len(sets_)))
    for p in range(N_CURVES):
        seen = set()
        for i, j in enumerate(rng_c.permutation(len(sets_))):
            seen |= sets_[j]; curves[p, i] = len(seen)
    return curves

def heaps(y):
    x = np.arange(1, len(y) + 1); k = len(y) // 10
    return np.polyfit(np.log(x[k:]), np.log(y[k:]), 1)[0]

complete = sl[sl["contig_edge"] == 0]
versions = {
    "BiG-SCAPE 0.3, high-contiguity set (all genomes per species)": (sc[sc["conjunto_montagem"].isin(SET_OK)], "family_id"),
    "BiG-SCAPE 0.3, one genome per species (tree representative)": (sc[sc["accession"].isin(tip_of.values())], "family_id"),
    "BiG-SLiCE, all BGCs, all species": (sl, "gcf"),
    "BiG-SLiCE, complete BGCs only, all species": (complete, "gcf"),
    "BiG-SLiCE, all BGCs, same 121 species": (sl[sl["especie_trabalho"].isin(species_ok)], "gcf"),
    "BiG-SLiCE, complete BGCs, high-contiguity genomes": (complete[complete["conjunto_montagem"].isin(SET_OK)], "gcf"),
}
res_heaps, curves_fig = [], {}
print("\n=== C) GCF accumulation per species (Heaps' law, γ > 0 = open) ===")
for name_, (df, col) in versions.items():
    cv = accumulation(df, col)
    g = np.array([heaps(c_) for c_ in cv])
    m = cv.mean(0)
    row = {"versao": name_, "especies": cv.shape[1], "gcfs": int(m[-1]), "gamma": heaps(m),
             "gamma_ic95_inf": np.percentile(g, 2.5), "gamma_ic95_sup": np.percentile(g, 97.5),
             "gcfs_novas_ultima_especie": m[-1] - m[-2]}
    res_heaps.append(row); curves_fig[name_] = cv
    print(f"  {name_:60s} {cv.shape[1]:3d} species | {int(m[-1]):5d} GCFs | γ = {row['gamma']:.2f} "
          f"[{row['gamma_ic95_inf']:.2f}–{row['gamma_ic95_sup']:.2f}] | new in the last: {row['gcfs_novas_ultima_especie']:.1f}")
res_heaps = pd.DataFrame(res_heaps)
res_heaps.to_csv(os.path.join(OUTPUT, "robustez_heaps.tsv"), sep="\t", index=False)

# %% 6) Supplementary figure
BLUE, ORANGE, GREEN, PURPLE = "#2a78d6", "#eb6834", "#1baf7a", "#6a3d9a"
INK, SECONDARY, GRID, GREY = "#0b0b0b", "#52514e", "#e4e3df", "#9c9b95"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": SECONDARY,
                     "xtick.color": SECONDARY, "ytick.color": SECONDARY,
                     "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(11, 7.2))
gs = fig.add_gridspec(1, 3, wspace=0.38, top=0.95, bottom=0.60)
gs2 = fig.add_gridspec(1, 2, width_ratios=[1, 1.9], wspace=1.15, top=0.42, bottom=0.07)
axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]

# A — isolation
c0 = CUTOFFS[0]
dd = iso_data[0]                                      # data of cutoff c0
ax = axs[0]
ax.scatter(dd["isolamento"], dd["frac_exclusivas"], s=8 + 10 * np.exp(dd["log_genomas_hc"]) ** 0.5,
           color=BLUE, alpha=0.55, lw=0, zorder=2)
t = res_iso[np.isclose(res_iso["cutoff"], c0) & (res_iso["analise"] == "união + esforço (genomas de alta contiguidade)")]
t = t.set_index("termo")
b0, b1, b2 = t.loc[["intercepto", "log10_isolamento", "log_genomas_hc"], "coef"]
xs = np.logspace(np.log10(dd["isolamento"].min()), np.log10(dd["isolamento"].max()), 50)
ax.plot(xs, b0 + b1 * np.log10(xs) + b2 * dd["log_genomas_hc"].median(), color=INK, lw=1.2)
ti = t.loc["log10_isolamento"]
ax.set_xscale("log"); ax.set_xlabel("Distance to nearest species (subst./site)")
marks = [v for v in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5) if dd["isolamento"].min() / 1.2 <= v <= dd["isolamento"].max() * 1.2]
ax.xaxis.set_major_locator(FixedLocator(marks)); ax.xaxis.set_major_formatter(FixedFormatter([f"{v:g}" for v in marks]))
ax.xaxis.set_minor_locator(NullLocator())
ax.set_ylabel("Fraction of species-exclusive GCFs")
ax.text(0.03, 0.97, f"PGLS λ = {ti['lambda']:.2f}\nslope p = {ti['p']:.2g}\n(+ log no. genomes)",
        transform=ax.transAxes, va="top", fontsize=7.5, color=SECONDARY)
ax.set_title("A   Isolation vs. novelty", loc="left", fontweight="bold", fontsize=9)
ax.grid(color=GRID, lw=0.5, zorder=0)

# B — phylogenetic signal, one genome per species
ax = axs[1]
s = res_sin[np.isclose(res_sin["cutoff"], c0)]
u, rr = s.set_index("analise").loc[["união dos genomas (principal)", "um genoma: representante da árvore"], "frac_conservadas"]
only = s[s["analise"] == "um genoma: sorteado"]["frac_conservadas"]
ax.bar([0, 1], [u, rr], color=[BLUE, GREEN], width=0.55, zorder=2)
ax.boxplot([only], positions=[2], widths=0.45, patch_artist=True,
           boxprops=dict(facecolor=ORANGE, alpha=0.5, lw=0.8), medianprops=dict(color=INK), zorder=2)
ax.scatter(np.full(len(only), 2) + np.random.default_rng(1).uniform(-0.12, 0.12, len(only)), only, s=8, color=ORANGE, zorder=3)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["All genomes\n(main)", "Tree\nrepresentative", f"Random genome\n({N_DRAWS} draws)"], fontsize=7.5)
ax.set_ylabel("Fraction of GCFs with phylogenetic signal"); ax.set_ylim(0, 1)
conc = s[s["analise"] == "um genoma: sorteado"]["concordancia_com_principal"].median()
ax.text(0.97, 0.97, f"agreement with main\nanalysis: {conc:.0%} (median)", transform=ax.transAxes,
        ha="right", va="top", fontsize=7.5, color=SECONDARY)
ax.set_title("B   One genome per species", loc="left", fontweight="bold", fontsize=9)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)

# C — accumulation curves
ax = axs[2]
show_ = [("BiG-SLiCE, all BGCs, all species", GREY, "BiG-SLiCE, all BGCs"),
           ("BiG-SLiCE, complete BGCs only, all species", PURPLE, "BiG-SLiCE, complete BGCs"),
           ("BiG-SCAPE 0.3, high-contiguity set (all genomes per species)", BLUE, "BiG-SCAPE, high-contiguity"),
           ("BiG-SCAPE 0.3, one genome per species (tree representative)", GREEN, "BiG-SCAPE, one genome/species")]
for name_, colour, label_ in show_:
    cv = curves_fig[name_]; m, sd = cv.mean(0), cv.std(0); x = np.arange(1, len(m) + 1)
    line = res_heaps.set_index("versao").loc[name_]
    ax.fill_between(x, m - sd, m + sd, color=colour, alpha=0.15, lw=0)
    ax.plot(x, m, color=colour, lw=1.6, label=f"{label_} (γ = {line['gamma']:.2f})")
ax.set_xlabel("Species sampled"); ax.set_ylabel("Distinct GCFs")
ax.legend(frameon=False, fontsize=6.8, loc="upper left")
ax.set_title("C   Accumulation (Heaps' law)", loc="left", fontweight="bold", fontsize=9)
ax.grid(color=GRID, lw=0.5, zorder=0)


# D — isolation x sampling effort (number of genomes per species, all genomes)
ax = fig.add_subplot(gs2[0, 0])
n_gen = np.exp(dd["log_genomas"])
rho_d, p_d = stats.spearmanr(dd["log_genomas"], dd["isolamento"])
ax.scatter(n_gen, dd["isolamento"], s=14, color=BLUE, alpha=0.55, lw=0, zorder=2)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Genomes per species"); ax.set_ylabel("Distance to nearest species (subst./site)")
ax.text(0.97, 0.97, f"Spearman ρ = {rho_d:.2f}\np = {p_d:.2g}\n({len(dd)} species)", transform=ax.transAxes,
        ha="right", va="top", fontsize=7.5, color=SECONDARY)
ax.set_title("D   Isolation vs. sampling effort", loc="left", fontweight="bold", fontsize=9)
ax.grid(color=GRID, lw=0.5, zorder=0)

# E — Heaps' gamma with 95% intervals, six versions of the accumulation curve
ax = fig.add_subplot(gs2[0, 1])
DISPLAY_LABELS = {"BiG-SCAPE 0.3, high-contiguity set (all genomes per species)": ("BiG-SCAPE, high-contiguity", BLUE),
       "BiG-SCAPE 0.3, one genome per species (tree representative)": ("BiG-SCAPE, one genome/species", GREEN),
       "BiG-SLiCE, all BGCs, all species": ("BiG-SLiCE, all BGCs", GREY),
       "BiG-SLiCE, complete BGCs only, all species": ("BiG-SLiCE, complete BGCs", PURPLE),
       "BiG-SLiCE, all BGCs, same 121 species": ("BiG-SLiCE, all BGCs, 121 species", SECONDARY),
       "BiG-SLiCE, complete BGCs, high-contiguity genomes": ("BiG-SLiCE, complete BGCs, high-contiguity genomes", SECONDARY)}
hp = res_heaps.set_index("versao")
for k, (name_, (label_, colour)) in enumerate(DISPLAY_LABELS.items()):
    r_ = hp.loc[name_]; yk = len(DISPLAY_LABELS) - 1 - k
    ax.errorbar(r_["gamma"], yk, xerr=[[r_["gamma"] - r_["gamma_ic95_inf"]], [r_["gamma_ic95_sup"] - r_["gamma"]]],
                fmt="o", color=colour, ecolor=colour, elinewidth=1.6, capsize=3, ms=6, zorder=3)
    ax.text(r_["gamma_ic95_sup"] + 0.012, yk, f"{r_['gamma']:.2f} ({r_['gamma_ic95_inf']:.2f}–{r_['gamma_ic95_sup']:.2f})",
            va="center", fontsize=7.5, color=SECONDARY)
ax.set_yticks(range(len(DISPLAY_LABELS))); ax.set_yticklabels([textwrap.fill(v[0], 30) for v in list(DISPLAY_LABELS.values())[::-1]], fontsize=7.5)
ax.set_xlabel("Heaps' exponent γ (95% interval over random orders of species)")
ax.set_xlim(min(0.5, hp["gamma_ic95_inf"].min() - 0.05), max(1.0, hp["gamma_ic95_sup"].max() + 0.12))
ax.axvline(1, color=GRID, lw=1, ls=(0, (3, 3)), zorder=1)
ax.set_title("E   Openness of the pangenome (γ > 0 = open)", loc="left", fontweight="bold", fontsize=9)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"FigS_statistical_robustness.{ext}"), dpi=300, bbox_inches="tight")
plt.show()
print("\nSaved to 12_Robustness: robustez_isolamento_pgls.tsv, robustez_isolamento_dados.tsv, "
      "robustez_sinal_um_genoma.tsv, robustez_sinal_representante_gcfs.tsv, robustez_heaps.tsv, "
      "FigS_statistical_robustness.png/.pdf")

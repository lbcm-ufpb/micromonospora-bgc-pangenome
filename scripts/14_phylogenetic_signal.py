# =============================================================================
# Phylogenetic signal of BGC families (GCFs): vertical inheritance or scattered distribution?
#
# Main analysis (IQ-TREE species tree, rooted on Actinoplanes):
#   - Only species represented by complete or near-complete genomes (where the absence of
#     a family is reliable); presence/absence of BiG-SCAPE GCFs in those genomes.
#   A) Per-GCF test (present in ≥ 2 and absent in ≥ 2 species): minimum number of changes on
#      the tree (Sankoff parsimony, accepts polytomies) × 999 permutations of the states among
#      species; Benjamini–Hochberg correction. Conservation index:
#      (null mean − observed) / (null mean − 1); 1 = a single clade; ≈ 0 = random.
#   B) Distance decay: patristic distance × Jaccard dissimilarity of the
#      repertoires (Mantel, Spearman, 999 permutations).
#   C) Isolation × novelty: distance from each species to its nearest species × fraction of
#      GCFs exclusive to it (exclusivity assessed across all BiG-SCAPE genomes, not only reps).
#
# Robustness:
#   1) nodes with UFBoot < 95 collapsed into polytomies;
#   2) FastTree tree with all genomes (another method), same representatives;
#   3) FastTree tree with representatives drawn at random among the complete or near-complete
#      genomes of each species (N_REPLICATES draws).
# Outputs (07_Phylogeny/): sinal_filogenetico_{gcfs,pares_especies,novidade_especies,robustez,
#   robustez_replicas}.tsv. Runs on Colab or locally; no tree libraries required.
# =============================================================================

# %% 1) Settings
import os, re, sys
import numpy as np
from scipy import stats
import pandas as pd
sys.setrecursionlimit(20000)

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

TREE    = os.path.join(PROJECT, "07_Phylogeny", "arvore_especies_iqtree_ufboot.tre")
TREE_FT = os.path.join(PROJECT, "07_Phylogeny", "arvore_todos_fasttree.tre")
REPS      = os.path.join(PROJECT, "07_Phylogeny", "representantes_especies.tsv")
MASTER    = os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv")
FAMS      = os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv")
OUTPUT     = os.path.join(PROJECT, "07_Phylogeny")
OUTGROUP = {"GCF_000284295.1", "GCF_000494755.1", "GCF_000237145.1"}
N_PERM, SEED, FDR = 999, 0, 0.05
UFBOOT_MIN = 95                     # robustness 1
N_REPLICATES, N_PERM_REP = 20, 499    # robustness 3 (fewer permutations per replicate to save time)
SET_OK = ["completo", "quase_completo"]

# %% 2) Trees: reading, rerooting, pruning, collapsing, distances and parsimony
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
        elif node.filhos:                              # internal label = support (e.g. 99 or 95.2/99)
            try: node.sup = float(t.split("/")[-1])
            except ValueError: pass
        else:
            node.nome = t
    return root

def leaves(node):
    return [node.nome] if not node.filhos else [x for f in node.filhos for x in leaves(f)]

def reroot(root, leaf):
    """Reroots on the branch of the given leaf (support and length follow each branch)."""
    def neighbours(n):                                 # (neighbour, length, support) of each branch
        return ([(n.pai, n.comp, n.sup)] if n.pai else []) + [(f, f.comp, f.sup) for f in n.filhos]
    def find_(n):
        return n if n.nome == leaf else next((x for f in n.filhos if (x := find_(f))), None)
    def build(old, previous, comp, sup):
        new_one = No(); new_one.nome, new_one.comp, new_one.sup = old.nome, comp, sup
        for nb, l, s in neighbours(old):
            if nb is not previous:
                c = build(nb, old, l, s); c.pai = new_one; new_one.filhos.append(c)
        return new_one
    target = find_(root)
    new_ = No()
    a = build(target, target.pai, target.comp / 2, target.sup); b = build(target.pai, target, target.comp / 2, target.sup)
    a.pai = b.pai = new_; new_.filhos = [a, b]
    return new_

def prune(node, keep):
    """Returns a pruned COPY (the input tree is not modified): keeps only the leaves in
    `manter`; single-child nodes are removed and their branch lengths are summed."""
    if not node.filhos:
        if node.nome not in keep: return None
        new_one = No(); new_one.nome, new_one.comp = node.nome, node.comp
        return new_one
    children = [c for c in (prune(f, keep) for f in node.filhos) if c is not None]
    if not children: return None
    if len(children) == 1:
        children[0].comp += node.comp             # children[0] is already a copy
        return children[0]
    new_one = No(); new_one.filhos, new_one.comp, new_one.sup = children, node.comp, node.sup
    for f in children: f.pai = new_one
    return new_one

def collapse(node, minimum):
    """Turns every internal node with support < minimo into a polytomy."""
    new_ones = []
    for f in node.filhos:
        collapse(f, minimum)
        if f.filhos and f.sup is not None and f.sup < minimum:
            for g in f.filhos:
                g.comp += f.comp; g.pai = node; new_ones.append(g)
        else:
            new_ones.append(f)
    node.filhos = new_ones
    return node

def ingroup(root):
    """Roots on the outgroup and returns only the Micromonospora clade."""
    fol = leaves(root)
    r = reroot(root, next(x for x in fol if x in OUTGROUP))
    return prune(r, set(fol) - OUTGROUP)

def distances(root):
    """Patristic distances: for each pair of leaves in different child subtrees of a node,
    depth(a) + depth(b) − 2·depth(node)."""
    names_ = leaves(root); idx = {n: i for i, n in enumerate(names_)}
    D = np.zeros((len(names_), len(names_)))
    def descending(n, depth):                              # -> (leaf indices, leaf depths) below n
        if not n.filhos: return [idx[n.nome]], [depth]
        groups = [descending(f, depth + f.comp) for f in n.filhos]
        for a, (ia, pa) in enumerate(groups):
            for ib, pb in groups[a + 1:]:
                d = np.add.outer(pa, pb) - 2 * depth
                D[np.ix_(ia, ib)] = d; D[np.ix_(ib, ia)] = d.T
        return [i for g in groups for i in g[0]], [p for g in groups for p in g[1]]
    descending(root, 0.0)
    return names_, D

def parsimony(node, states, ix):
    """Sankoff, cost 1 per change; estados: (permutations × leaves) of 0/1."""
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

# %% 3) Data
master = pd.read_csv(MASTER, sep="\t")
reps = pd.read_csv(REPS, sep="\t")
acc_species = dict(zip(master["accession"], master["especie_trabalho"]))
species_ok = set(reps.loc[reps["conjunto_montagem"].isin(SET_OK), "especie_trabalho"])

fams_all = pd.read_csv(FAMS, sep="\t")
fams_all = fams_all[~fams_all["mibig"]].merge(
    master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession")
fams = fams_all[fams_all["conjunto_montagem"].isin(SET_OK)]
CUTOFFS = sorted(fams["cutoff"].unique())
category = fams.groupby(["cutoff", "family_id"])["bin_label"].first()
n_species = fams_all.groupby(["cutoff", "family_id"])["especie_trabalho"].nunique()
exclusive = {c: set(n_species.loc[c][n_species.loc[c] == 1].index) for c in CUTOFFS}   # GCFs present in a single species (all genomes)

# %% 4) Analysis function (A, B and C)
def analyse(tree_all, label, n_perm=N_PERM, verbose=True, seed=SEED):
    """arv_todas: Micromonospora clade with one genome per species (all species).
    Species with a reliable repertoire (complete/near-complete) form the focal set."""
    rng = np.random.default_rng(seed)
    focal = [a for a in leaves(tree_all) if acc_species.get(a) in species_ok]
    tree = prune(tree_all, set(focal))
    names_t, D_t = distances(tree_all)             # isolation: distance to the nearest species
    np.fill_diagonal(D_t, np.inf)
    neighbour = {acc_species[a]: D_t[i].min() for i, a in enumerate(names_t)}
    names_, D = distances(tree)                       # names_ = leaves of arv, in tree order
    sp = [acc_species[a] for a in names_]
    ix = {a: i for i, a in enumerate(names_)}
    iu = np.triu_indices(len(names_), 1)
    p_perm = lambda extremes: (1 + extremes.sum()) / (n_perm + 1)
    by_gcf, summary, curves, novelty = [], [], [], []
    for c in CUTOFFS:
        f = fams[(fams["cutoff"] == c) & fams["especie_trabalho"].isin(sp)]
        pres = (f.groupby(["family_id", "especie_trabalho"]).size().unstack(fill_value=0) > 0) \
                 .reindex(columns=sp, fill_value=False).astype(int)
        n_pres = pres.sum(axis=1)
        info = pres[(n_pres >= 2) & (n_pres <= len(sp) - 2)]
        # A) parsimony × permutation
        rows = []
        for fam_id, x in info.iterrows():
            x = x.to_numpy()
            perm = np.vstack([x] + [rng.permutation(x) for _ in range(n_perm)])
            costs = parsimony(tree, perm, ix)
            obs, nulls = costs[0], costs[1:]
            mean = nulls.mean()
            rows.append({"cutoff": c, "family_id": fam_id, "categoria": category.get((c, fam_id), ""),
                           "especies_com": int(x.sum()), "mudancas_obs": int(obs),
                           "mudancas_nulo_media": round(mean, 2),
                           "conservacao": round((mean - obs) / (mean - 1), 3) if mean > 1 else np.nan,
                           "p": p_perm(nulls <= obs)})
        r = pd.DataFrame(rows)
        r["q"] = bh(r["p"]); r["conservada"] = r["q"] < FDR
        by_gcf.append(r)
        # B) Mantel
        M = pres.T.to_numpy()                        # species (tree order) × GCFs
        inter = M @ M.T; n_m = M.sum(1); union = np.add.outer(n_m, n_m) - inter
        J = 1 - np.divide(inter, union, out=np.zeros(inter.shape), where=union > 0)
        rho = spearman(D[iu], J[iu])
        nulls = [spearman(D[iu], J[np.ix_(o, o)][iu]) for o in (rng.permutation(len(names_)) for _ in range(n_perm))]
        p_mantel = p_perm(np.array(nulls) >= rho)
        curves.append(pd.DataFrame({"cutoff": c, "especie_a": np.array(sp)[iu[0]],
                                    "especie_b": np.array(sp)[iu[1]],
                                    "distancia_patristica": D[iu], "jaccard_dissimilaridade": J[iu]}))
        # C) isolation × exclusive GCFs
        pe = f.groupby("especie_trabalho")["family_id"].agg(
                total="nunique", exclusivas=lambda s: len(set(s) & exclusive[c]))
        pe["fracao_exclusivas"] = pe["exclusivas"] / pe["total"]
        pe["dist_especie_mais_proxima"] = dist = pe.index.map(neighbour).to_numpy()
        rho_iso = spearman(dist, pe["fracao_exclusivas"])
        nulls = [spearman(rng.permutation(dist), pe["fracao_exclusivas"]) for _ in range(n_perm)]
        p_iso = p_perm(np.array(nulls) >= rho_iso)
        rho_tot = spearman(dist, pe["total"])
        novelty.append(pe.assign(cutoff=c).reset_index())

        summary.append({"analise": label, "cutoff": c, "especies": len(sp), "gcfs_testadas": len(r),
                       "frac_conservadas": r["conservada"].mean(),
                       "conservacao_mediana": r["conservacao"].median(),
                       "frac_conservadas_>10esp": r.loc[r["especies_com"] > 10, "conservada"].mean(),
                       "frac_conservadas_2esp": r.loc[r["especies_com"] == 2, "conservada"].mean(),
                       "frac_conservadas_RiPP": r.loc[r["categoria"] == "RiPP", "conservada"].mean(),
                       "mantel_rho": rho, "mantel_p": p_mantel,
                       "isolamento_rho_fracao_exclusivas": rho_iso, "isolamento_p": p_iso,
                       "isolamento_rho_total_gcfs": rho_tot})
        if verbose:
            print(f"\n=== {label} | cutoff {c}: {len(sp)} species, {len(r)} GCFs tested ===")
            print(f"Conserved (q < {FDR}): {r['conservada'].sum()} ({r['conservada'].mean():.0%}); "
                  f"median conservation index {r['conservacao'].median():.2f}")
            rr = r.assign(faixa=pd.cut(r["especies_com"], [1, 2, 5, 10, 500], labels=["2", "3–5", "6–10", "> 10"]))
            print(rr.groupby("faixa", observed=True).agg(gcfs=("family_id", "size"),
                  conservadas=("conservada", "mean"), conservacao_mediana=("conservacao", "median"))
                  .round(2).to_string())
            print(r.groupby("categoria").agg(gcfs=("family_id", "size"), conservadas=("conservada", "mean"))
                  .sort_values("gcfs", ascending=False).head(8).round(2).to_string())
            bands = pd.qcut(D[iu], 5)
            print(f"Mantel rho = {rho:.3f} (p = {p_mantel:.3f}); mean Jaccard per distance quintile:")
            print(pd.Series(1 - J[iu]).groupby(bands, observed=True).mean().round(3).to_string())
            print(f"Isolation × fraction of exclusive GCFs: rho = {rho_iso:.3f} (p = {p_iso:.3f}); "
                  f"× total GCFs (control): rho = {rho_tot:.3f}")
            qq = pd.qcut(pe["dist_especie_mais_proxima"], 4,
                         labels=["Q1 (closest)", "Q2", "Q3", "Q4 (most isolated)"])
            print(pe.groupby(qq, observed=True)[["total", "exclusivas", "fracao_exclusivas"]]
                  .median().round(2).to_string())
    return pd.DataFrame(summary), pd.concat(by_gcf), pd.concat(curves), pd.concat(novelty)

# %% 5) Main analysis: IQ-TREE species tree
raw_iq = read_newick(open(TREE).read())
iq_tree = ingroup(raw_iq)                           # ingroup() builds a new tree; raw_iq is untouched
res_iq, gcf_iq, pairs_iq, novel_iq = analyse(iq_tree, "principal (IQ-TREE)")
gcf_iq["padrao"] = np.where(gcf_iq["conservada"], "conservada (sinal filogenético)", "sem sinal (espalhada)")
gcf_iq.to_csv(os.path.join(OUTPUT, "sinal_filogenetico_gcfs.tsv"), sep="\t", index=False)
pairs_iq.to_csv(os.path.join(OUTPUT, "sinal_filogenetico_pares_especies.tsv"), sep="\t", index=False)
novel_iq.to_csv(os.path.join(OUTPUT, "sinal_filogenetico_novidade_especies.tsv"), sep="\t", index=False)

# %% 6) Robustness 1: nodes with UFBoot < 95 collapsed
tree_col = ingroup(collapse(raw_iq, UFBOOT_MIN))
n_int = lambda n: (1 if n.filhos else 0) + sum(n_int(f) for f in n.filhos)
print(f"\nInternal nodes: {n_int(iq_tree)} → {n_int(tree_col)} after collapsing UFBoot < {UFBOOT_MIN}")
res_col, gcf_col, _, _ = analyse(tree_col, f"UFBoot < {UFBOOT_MIN} colapsados", verbose=False)

# %% 7) Robustness 2: FastTree tree (all genomes), same representatives
ft = ingroup(read_newick(open(TREE_FT).read()))
reps_orig = set(reps["accession"])
res_ft, gcf_ft, _, _ = analyse(prune(ft, reps_orig), "FastTree, mesmos representantes", verbose=False)

# %% 8) Robustness 3: FastTree with randomly drawn representatives
options = (master[master["conjunto_montagem"].isin(SET_OK) & master["accession"].isin(leaves(ft))
                 & master["especie_trabalho"].isin(species_ok)]
          .groupby("especie_trabalho")["accession"].apply(list))
print(f"\nFocal species with ≥ 2 complete/near-complete genomes to draw from: {(options.str.len() >= 2).sum()}")
rng_rep = np.random.default_rng(SEED + 1)
fixed = {acc_species[a]: a for a in reps_orig}           # non-focal species keep their representative
res_rep, gcf_rep = [], []
for k in range(N_REPLICATES):
    choice = fixed | {e: items_[rng_rep.integers(len(items_))] for e, items_ in options.items()}
    rr, gg, _, _ = analyse(prune(ft, set(choice.values())), f"sorteio {k + 1}",
                            n_perm=N_PERM_REP, verbose=False, seed=SEED + 10 + k)
    res_rep.append(rr); gcf_rep.append(gg)
    print(f"  draw {k + 1}/{N_REPLICATES} ok", flush=True)
res_rep = pd.concat(res_rep)

# %% 9) Robustness summary
def agrees(g):
    m = gcf_iq.merge(g, on=["cutoff", "family_id"], suffixes=("", "_alt"))
    return (m["conservada"] == m["conservada_alt"]).groupby(m["cutoff"]).mean()

tab = pd.concat([res_iq, res_col, res_ft], ignore_index=True)
tab["concordancia_por_gcf"] = [v for g in (gcf_iq, gcf_col, gcf_ft) for v in agrees(g)]
res_rep["concordancia_por_gcf"] = [v for g in gcf_rep for v in agrees(g)]
metrics = [c for c in tab.columns if c not in ("analise", "cutoff")]
output = tab.copy()
for m in metrics: output[m] = output[m].map(lambda v: f"{v:.3g}")
draws = [{"analise": f"FastTree, representantes sorteados ({N_REPLICATES}×)", "cutoff": c,
             **{m: f"{rc[m].median():.3g} [{rc[m].min():.3g}–{rc[m].max():.3g}]" for m in metrics}}
            for c, rc in res_rep.groupby("cutoff")]          # every replicate has one row per cutoff
output = pd.concat([output, pd.DataFrame(draws)], ignore_index=True)
output.to_csv(os.path.join(OUTPUT, "sinal_filogenetico_robustez.tsv"), sep="\t", index=False)
res_rep.to_csv(os.path.join(OUTPUT, "sinal_filogenetico_robustez_replicas.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
for c in CUTOFFS:
    print(f"\n=== Robustness, cutoff {c} (draws: median [min–max]) ===")
    print(output[output["cutoff"] == c].drop(columns="cutoff").set_index("analise").T.to_string())
print("\nSaved to 07_Phylogeny: sinal_filogenetico_gcfs.tsv, _pares_especies.tsv, _novidade_especies.tsv, "
      "_robustez.tsv, _robustez_replicas.tsv")

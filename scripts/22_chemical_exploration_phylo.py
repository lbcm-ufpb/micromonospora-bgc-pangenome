# =============================================================================
# Chemical exploration × exclusive repertoire, with phylogenetic correction and no sampling bias
#   Corrections relative to the simple test (script 21):
#   1) repertoire measured in a single genome per species (the complete/near-complete
#      tree representative), so that species with more genomes do not gain families through sampling;
#   2) species are not independent: phylogenetic models on the species tree (IQ-TREE)
#        a) PGLS (Python): log(compounds + 1) ~ exclusive fraction + log(no. of genomes),
#           Pagel's λ estimated by maximum likelihood
#        b) phylogenetic logistic regression (R, phylolm::phyloglm): explored (≥ 1 compound)
#           ~ exclusive fraction + log(no. of genomes), with parametric bootstrap
#   3) the no. of genomes enters as a covariate (popularity / research effort).
# Inputs: scripts 13, 14 and 21 (tables in 07_Phylogeny and 11_KnownChemistry)
# Outputs: 11_KnownChemistry/exploracao_filogenetica_*.tsv / .txt
# =============================================================================

# %% 1) Data: repertoire in the representative genome
import os, re, sys, subprocess, shutil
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

OUTPUT = os.path.join(PROJECT, "11_KnownChemistry")
CUTOFF = 0.3
GE = {"GCF_000284295.1", "GCF_000494755.1", "GCF_000237145.1"}

master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reps = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "representantes_especies.tsv"), sep="\t")
fams = pd.read_csv(os.path.join(PROJECT, "06_GCFs", "bigscape_familias.tsv"), sep="\t")
expl = pd.read_csv(os.path.join(OUTPUT, "exploracao_quimica_por_especie.tsv"), sep="\t", index_col=0)

f = fams[np.isclose(fams["cutoff"], CUTOFF) & ~fams["mibig"]].merge(
        master[["accession", "especie_trabalho"]], on="accession")
n_species = f.groupby("family_id")["especie_trabalho"].nunique()
excl_ids = set(n_species[n_species == 1].index)
reps_ok = reps[reps["conjunto_montagem"].isin(["completo", "quase_completo"])]
g = f[f["accession"].isin(reps_ok["accession"])].groupby("accession")["family_id"].agg(
        gcfs_rep="nunique", exclusivas_rep=lambda s: len(set(s) & excl_ids))
d = reps_ok[["accession", "especie_trabalho"]].merge(g, left_on="accession", right_index=True)
d["frac_exclusivas_rep"] = d["exclusivas_rep"] / d["gcfs_rep"]
d = d.merge(expl[["genomas", "compostos"]], left_on="especie_trabalho", right_index=True)
d["log_genomas"] = np.log(d["genomas"])
d["log_compostos"] = np.log1p(d["compostos"])
d["explorada"] = (d["compostos"] > 0).astype(int)
d = d.set_index("accession")
print(f"Species: {len(d)} | explored: {d['explorada'].sum()}")
print(d.groupby("explorada")[["gcfs_rep", "exclusivas_rep", "frac_exclusivas_rep", "genomas"]].median()
      .rename(index={0: "without compounds", 1: "with compounds"}).round(3).to_string())
u = stats.mannwhitneyu(d.loc[d["explorada"] == 1, "frac_exclusivas_rep"], d.loc[d["explorada"] == 0, "frac_exclusivas_rep"])
print(f"Mann–Whitney (descriptive, representative genome): p = {u.pvalue:.3g}")

# %% 2) Species tree pruned to these species
class No:
    __slots__ = ("filhos", "nome", "comp")
    def __init__(self): self.filhos, self.nome, self.comp = [], None, 0.0
def read_newick(text_):
    stack, root = [], No(); node = root
    for t in re.findall(r"\(|\)|,|:[^,();]+|[^,():;]+", text_.strip().rstrip(";")):
        if t == "(": c = No(); node.filhos.append(c); stack.append(node); node = c
        elif t == ",": c = No(); stack[-1].filhos.append(c); node = c
        elif t == ")": node = stack.pop()
        elif t.startswith(":"): node.comp = float(t[1:])
        elif not node.filhos: node.nome = t
    return root
def leaves(n): return [n.nome] if not n.filhos else [x for c in n.filhos for x in leaves(c)]
def reroot(root, leaf):
    neighbourhood = {}
    def link_(n):
        for c in n.filhos:
            neighbourhood.setdefault(id(n), (n, []))[1].append((c, c.comp)); neighbourhood.setdefault(id(c), (c, []))[1].append((n, c.comp)); link_(c)
    link_(root)
    target = next(v[0] for v in neighbourhood.values() if v[0].nome == leaf)
    def build(old, prev, l):
        new_one = No(); new_one.nome, new_one.comp = old.nome, l
        for nb, ll in neighbourhood[id(old)][1]:
            if nb is not prev: new_one.filhos.append(build(nb, old, ll))
        if new_one.filhos: new_one.nome = None
        return new_one
    parent, l = neighbourhood[id(target)][1][0]
    new_ = No(); new_.filhos = [build(target, parent, l / 2), build(parent, target, l / 2)]; return new_
def prune(n, keep):
    if not n.filhos:
        if n.nome not in keep: return None
        c = No(); c.nome, c.comp = n.nome, n.comp; return c
    fs = [c for c in (prune(x, keep) for x in n.filhos) if c is not None]
    if not fs: return None
    if len(fs) == 1: fs[0].comp += n.comp; return fs[0]
    c = No(); c.filhos, c.comp = fs, n.comp; return c
def newick(n):
    if not n.filhos: return f"{n.nome}:{n.comp:.10f}"
    return "(" + ",".join(newick(c) for c in n.filhos) + f"):{n.comp:.10f}"

tree = read_newick(open(os.path.join(PROJECT, "07_Phylogeny", "arvore_especies_iqtree_ufboot.tre")).read())
tree = prune(reroot(tree, next(x for x in leaves(tree) if x in GE)), set(d.index))
tree.comp = 0.0
order = leaves(tree); d = d.loc[order]
tre_file = os.path.join(OUTPUT, "arvore_especies_exploracao.tre")
open(tre_file, "w").write(newick(tree) + ";\n")

# phylogenetic covariance matrix (Brownian motion): shared branch length from the root to the MRCA
idx = {a: i for i, a in enumerate(order)}
V = np.zeros((len(order), len(order)))
def descending(n, depth):
    if not n.filhos:
        i = idx[n.nome]; V[i, i] = depth; return [i]
    groups = [descending(c, depth + c.comp) for c in n.filhos]
    for a in range(len(groups)):
        for b in range(a + 1, len(groups)):
            V[np.ix_(groups[a], groups[b])] = depth; V[np.ix_(groups[b], groups[a])] = depth
    return [i for gg in groups for i in gg]
descending(tree, 0.0)

# %% 3) PGLS with Pagel's λ (maximum likelihood)
def pgls(y, X, V, lam):
    Vl = V * lam; np.fill_diagonal(Vl, np.diag(V))
    L = np.linalg.cholesky(Vl); Li = np.linalg.inv(L)
    ys, Xs = Li @ y, Li @ X
    b, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
    r = ys - Xs @ b; n, p = X.shape
    s2_ml = r @ r / n
    ll = -0.5 * (n * np.log(2 * np.pi * s2_ml) + 2 * np.log(np.diag(L)).sum() + n)
    s2 = r @ r / (n - p); cov = s2 * np.linalg.inv(Xs.T @ Xs)
    return b, np.sqrt(np.diag(cov)), ll

def fit(form_y, preds):
    y = d[form_y].to_numpy(float)
    X = np.column_stack([np.ones(len(d))] + [d[c].to_numpy(float) for c in preds])
    grid = np.linspace(0, 1, 101)
    lls = [pgls(y, X, V, l)[2] for l in grid]
    lam = grid[int(np.argmax(lls))]
    b, se, ll = pgls(y, X, V, lam)
    b0, se0, ll0 = pgls(y, X, V, 0.0)                       # λ = 0 is equivalent to ordinary regression
    df = len(y) - X.shape[1]
    rows = []
    for name_, bb, ss, bb0, ss0 in zip(["intercepto"] + preds, b, se, b0, se0):
        rows.append({"modelo": f"{form_y} ~ {' + '.join(preds)}", "termo": name_, "lambda": lam,
                       "coef": bb, "ep": ss, "p": 2 * stats.t.sf(abs(bb / ss), df),
                       "coef_sem_filogenia": bb0, "p_sem_filogenia": 2 * stats.t.sf(abs(bb0 / ss0), df)})
    lrt = 2 * (ll - ll0); p_lam = stats.chi2.sf(lrt, 1) / 2 if lam > 0 else 1.0
    return pd.DataFrame(rows), lam, p_lam

res = []
for preds in (["frac_exclusivas_rep", "log_genomas"], ["exclusivas_rep", "log_genomas"], ["gcfs_rep", "log_genomas"],
              ["frac_exclusivas_rep", "log_genomas", "gcfs_rep"]):
    t, lam, p_lam = fit("log_compostos", preds)
    res.append(t)
    print(f"\nPGLS: log(compounds + 1) ~ {' + '.join(preds)} | λ = {lam:.2f} (test λ = 0: p = {p_lam:.3g})")
    print(t[["termo", "coef", "ep", "p", "coef_sem_filogenia", "p_sem_filogenia"]].round(4).to_string(index=False))
pd.concat(res).to_csv(os.path.join(OUTPUT, "exploracao_filogenetica_pgls.tsv"), sep="\t", index=False)
d.reset_index().to_csv(os.path.join(OUTPUT, "exploracao_filogenetica_dados.tsv"), sep="\t", index=False)

# %% 4) Phylogenetic logistic regression (R, phylolm::phyloglm)
R_SCRIPT = f'''
suppressMessages({{
  if (!requireNamespace("phylolm", quietly = TRUE)) install.packages("phylolm", repos = "https://cloud.r-project.org")
  library(ape); library(phylolm)
}})
d <- read.delim("{os.path.join(OUTPUT, 'exploracao_filogenetica_dados.tsv')}")
rownames(d) <- d$accession
tr <- read.tree("{tre_file}")
d <- d[tr$tip.label, ]
d$frac_z <- as.numeric(scale(d$frac_exclusivas_rep)); d$logg_z <- as.numeric(scale(d$log_genomas))
set.seed(1)
m1 <- phyloglm(explorada ~ frac_z + logg_z, data = d, phy = tr, method = "logistic_MPLE", btol = 30, boot = 1000)
cat("\\n=== phyloglm: explored ~ exclusive fraction (z) + log(genomes) (z) ===\\n"); print(summary(m1))
m0 <- glm(explorada ~ frac_z + logg_z, data = d, family = binomial)
cat("\\n=== Logistic GLM without phylogeny (comparison) ===\\n"); print(summary(m0)$coefficients)
m3 <- phyloglm(explorada ~ scale(gcfs_rep) + logg_z, data = d, phy = tr, method = "logistic_MPLE", btol = 30, boot = 1000)
cat("\\n=== phyloglm: explored ~ no. of GCFs in the representative genome (z) + log(genomes) (z) ===\\n"); print(summary(m3))
m2 <- phylolm(log1p(compostos) ~ frac_exclusivas_rep + log_genomas, data = d, phy = tr, model = "lambda", boot = 1000)
cat("\\n=== phylolm (lambda): log(compounds + 1) ~ exclusive fraction + log(genomes) ===\\n"); print(summary(m2))
'''
file_r = os.path.join(OUTPUT, "exploracao_filogenetica.R")
open(file_r, "w").write(R_SCRIPT)
if shutil.which("Rscript") is None and os.path.exists("/content"):
    print("\nInstalling R (a few minutes)...")
    subprocess.run("apt-get -qq install -y r-base > /dev/null", shell=True)
if shutil.which("Rscript"):
    print("\nRunning phylolm in R (the first run installs the package; the bootstrap takes a few minutes)...")
    out = subprocess.run(["Rscript", file_r], capture_output=True, text=True)
    text_ = out.stdout + ("\n" + out.stderr[-3000:] if out.returncode else "")
    open(os.path.join(OUTPUT, "exploracao_filogenetica_phyloglm.txt"), "w").write(text_)
    print(text_)
else:
    print("\nR not available here: run in Colab or with Rscript", file_r)

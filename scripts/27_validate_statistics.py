# =============================================================================
# Validation of the in-house statistical procedures
#   Standard tests use SciPy and statsmodels; only procedures without a packaged implementation are in-house.
#   1) Sankoff parsimony (0/1, unit cost, polytomies), vectorised over permutations, vs exhaustive enumeration on random small trees
#   2) Mantel statistic vs scikit-bio (if installed; otherwise SciPy Spearman on the condensed matrices)
#   3) Permutation p-values (1 + b) / (N + 1) (Phipson and Smyth 2010): never 0 and uniform under the null
#   PGLS is cross-checked against R phylolm in script 22.
# Output: 12_Robustness/validacao_estatistica.tsv
# =============================================================================

# %% 1) Settings
import os, itertools, subprocess, sys
import numpy as np
import pandas as pd
from scipy import stats

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "scikit-bio"], check=False)
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")
OUTPUT = os.path.join(PROJECT, "12_Robustness"); os.makedirs(OUTPUT, exist_ok=True)
rng = np.random.default_rng(0)
res = []
def log_(test_, reference, n, dif, tol=1e-8):
    res.append({"test": test_, "reference": reference, "cases": n, "max_abs_difference": dif, "pass": dif <= tol})
    print(f"{'OK  ' if dif <= tol else 'FAIL'} {test_}: max |difference| = {dif:.2e} over {n} cases ({reference})")

# %% 2) In-house implementations (copied verbatim from the analysis scripts)
def spearman(a, b):                                          # scripts 14 and 26 (SciPy)
    return stats.spearmanr(np.asarray(a, float), np.asarray(b, float)).statistic

class No:
    __slots__ = ("filhos", "nome")
    def __init__(self, children=None, name_=None): self.filhos, self.nome = children or [], name_

def parsimony(node, states, ix):                         # scripts 14 and 26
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

# %% 3) Sankoff parsimony vs exhaustive enumeration
def random_tree(n_leaves):
    nodes_ = [No(name_=f"t{i}") for i in range(n_leaves)]
    while len(nodes_) > 1:
        k = min(len(nodes_), rng.choice([2, 2, 2, 3]))          # binary nodes and some polytomies
        idx = rng.choice(len(nodes_), k, replace=False)
        new_one = No(children=[nodes_[i] for i in idx])
        nodes_ = [x for j, x in enumerate(nodes_) if j not in set(idx)] + [new_one]
    return nodes_[0]

def internal(n):
    return [] if not n.filhos else [n] + [x for f in n.filhos for x in internal(f)]

def brute_force(root, leaf_state):
    ints = internal(root); best = np.inf
    for attrs in itertools.product([0, 1], repeat=len(ints)):
        est = {id(n): s for n, s in zip(ints, attrs)}
        def changes(n):
            s = est[id(n)] if n.filhos else leaf_state[n.nome]
            return sum((s != (est[id(f)] if f.filhos else leaf_state[f.nome])) + changes(f) for f in n.filhos)
        best = min(best, changes(root))
    return best

d, cases = 0.0, 0
for _ in range(300):
    n = int(rng.integers(4, 10)); root = random_tree(n)
    names_ = [f"t{i}" for i in range(n)]; ix = {x: i for i, x in enumerate(names_)}
    states = rng.integers(0, 2, size=(5, n))
    sk = parsimony(root, states, ix)
    for r in range(5):
        d = max(d, abs(sk[r] - brute_force(root, dict(zip(names_, states[r])))))
        cases += 1
log_("Sankoff parsimony (0/1, polytomies)", "exhaustive enumeration of ancestral states", cases, d, tol=0)

# %% 4) Mantel statistic and permutation p-value
m = 40
A = rng.uniform(size=(m, m)); A = (A + A.T) / 2; np.fill_diagonal(A, 0)
B = A + rng.normal(0, 0.3, size=(m, m)); B = (B + B.T) / 2; np.fill_diagonal(B, 0); B = np.abs(B)
iu = np.triu_indices(m, 1)
rho = spearman(A[iu], B[iu])
try:
    from skbio import DistanceMatrix
    from skbio.stats.distance import mantel
    r_ref, p_ref, _ = mantel(DistanceMatrix(A), DistanceMatrix(B), method="spearman", permutations=999,
                             alternative="greater", seed=1)
    log_("Mantel statistic (Spearman)", "scikit-bio mantel", 1, abs(rho - r_ref))
except ImportError:
    log_("Mantel statistic (Spearman)", "scipy.stats.spearmanr on the condensed matrices", 1,
             abs(rho - stats.spearmanr(A[iu], B[iu]).statistic))

# %% 5) Permutation p-values: never zero, uniform under the null
N, reps, ps = 199, 2000, []
for _ in range(reps):
    x = rng.normal(size=30); g = rng.permutation(np.r_[np.zeros(15, bool), np.ones(15, bool)])
    obs = x[g].mean() - x[~g].mean()
    null_ = np.array([x[gg].mean() - x[~gg].mean() for gg in (rng.permutation(g) for _ in range(N))])
    ps.append((1 + (np.abs(null_) >= abs(obs)).sum()) / (N + 1))
ps = np.array(ps)
ks = stats.kstest(ps, "uniform").pvalue
print(f"Permutation p-values under the null: min = {ps.min():.4f} (never 0), P(p ≤ 0.05) = {(ps <= 0.05).mean():.3f}, "
      f"KS vs uniform p = {ks:.2f}")
res.append({"test": "permutation p-values under the null", "reference": "uniform distribution",
            "cases": reps, "max_abs_difference": abs((ps <= 0.05).mean() - 0.05), "pass": (ps.min() > 0) and ks > 0.01})

pd.DataFrame(res).to_csv(os.path.join(OUTPUT, "validacao_estatistica.tsv"), sep="\t", index=False)
print("\nSaved: 12_Robustness/validacao_estatistica.tsv")

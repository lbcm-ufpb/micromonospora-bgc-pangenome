# =============================================================================
# Figure: chromosomal architecture of BGCs in complete genomes
#   A) each row = one complete genome, in tree order (FastTree, all genomes, pruned);
#      axis = position on the chromosome with oriC at the centre and the terminus at the edges (left
#      arm negative, right arm positive); network core BGCs (C1–C9) coloured,
#      other BGCs in grey
#   B) BGC density along the oriC → terminus axis, by group
#   C) mean position per genome for each group (each point = one genome)
# Inputs: 09_Chromosome/bgcs_posicao_oriC.tsv (script 17), 07_Phylogeny/arvore_todos_fasttree.tre
# Output: 09_Chromosome/Fig_chromosome_architecture.png/.pdf
# =============================================================================

# %% 1) Data
import os, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
sys.setrecursionlimit(20000)

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

OUTPUT = os.path.join(PROJECT, "09_Chromosome")
r = pd.read_csv(os.path.join(OUTPUT, "bgcs_posicao_oriC.tsv"), sep="\t")
master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
OUTGROUP = {"GCF_000284295.1", "GCF_000494755.1", "GCF_000237145.1"}
r["pos_assinada"] = np.where(r["braco"] == "direito", r["pos_rel"], -r["pos_rel"])
core = r["componente_nucleo"].notna()
r["grupo_fig"] = np.select(
    [core, r["grupo"].eq("conservada"), r["grupo"].eq("sem sinal"), r["grupo"].str.startswith("exclusiva")],
    ["Network core (C1–C9)", "Clade-conserved GCF", "GCF without phylogenetic signal", "Species-exclusive GCF"], "outro")

# %% 2) Tree (same functions as script 14, compact version)
class No:
    __slots__ = ("filhos", "nome", "comp")
    def __init__(self): self.filhos, self.nome, self.comp = [], None, 0.0
def read_newick(text_):
    stack, root = [], No(); node = root
    for t in re.findall(r"\(|\)|,|:[^,();]+|[^,():;]+", text_.strip().rstrip(";")):
        if t == "(": f = No(); node.filhos.append(f); stack.append(node); node = f
        elif t == ",": f = No(); stack[-1].filhos.append(f); node = f
        elif t == ")": node = stack.pop()
        elif t.startswith(":"): node.comp = float(t[1:])
        elif not node.filhos: node.nome = t
    return root
def leaves(n): return [n.nome] if not n.filhos else [x for f in n.filhos for x in leaves(f)]
def reroot(root, leaf):
    neighbourhood = {}
    def link_(n):
        for f in n.filhos:
            neighbourhood.setdefault(id(n), (n, []))[1].append((f, f.comp)); neighbourhood.setdefault(id(f), (f, []))[1].append((n, f.comp)); link_(f)
    link_(root)
    target = next(v[0] for v in neighbourhood.values() if v[0].nome == leaf)
    def build(old, prev, comp):
        new_one = No(); new_one.nome, new_one.comp = old.nome, comp
        for nb, l in neighbourhood[id(old)][1]:
            if nb is not prev: new_one.filhos.append(build(nb, old, l))
        if new_one.filhos: new_one.nome = None
        return new_one
    parent, l = neighbourhood[id(target)][1][0]
    new_ = No(); new_.filhos = [build(target, parent, l / 2), build(parent, target, l / 2)]
    return new_
def prune(n, keep):
    if not n.filhos:
        if n.nome not in keep: return None
        c = No(); c.nome, c.comp = n.nome, n.comp; return c
    fs = [c for c in (prune(f, keep) for f in n.filhos) if c is not None]
    if not fs: return None
    if len(fs) == 1: fs[0].comp += n.comp; return fs[0]
    c = No(); c.filhos, c.comp = fs, n.comp; return c

tree = read_newick(open(os.path.join(PROJECT, "07_Phylogeny", "arvore_todos_fasttree.tre")).read())
ext = next(x for x in leaves(tree) if x in OUTGROUP)
tree = prune(reroot(tree, ext), set(r["accession"]))
order = leaves(tree)                                  # top to bottom
y_de = {a: i for i, a in enumerate(order)}
missing = set(r["accession"]) - set(order)
if missing: print("Genomes missing from the tree (omitted):", missing)
print(f"Genomes in the figure: {len(order)}")

def coords(n, x0=0.0):
    """Returns the dendrogram segments and the y of each node."""
    segs = []
    def rec(n, x):
        x1 = x + n.comp
        if not n.filhos:
            y = y_de[n.nome]; segs.append(((x, y), (x1, y))); return y
        ys = [rec(f, x1) for f in n.filhos]
        y = (min(ys) + max(ys)) / 2
        segs.append(((x, y), (x1, y))); segs.append(((x1, min(ys)), (x1, max(ys))))
        return y
    rec(n, x0); return segs

# %% 3) Figure
CORE_COLOURS = dict(zip([f"C{i}" for i in range(1, 10)],
                     ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#bcbd22", "#17becf"]))
DESCR = {"C1": "T3PKS (loseolamycin)", "C2": "terpene precursor", "C3": "terpene", "C4": "terpene",
         "C5": "RiPP-like + terpene", "C6": "terpene", "C7": "NI-siderophore (desferrioxamine)",
         "C8": "terpene precursor", "C9": "NAGGN"}
GROUP_COLOURS = {"Network core (C1–C9)": "#333333", "Clade-conserved GCF": "#1b7837",
               "GCF without phylogenetic signal": "#c51b7d", "Species-exclusive GCF": "#e08214"}
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.6})
fig = plt.figure(figsize=(7.2, 8.6))
gs = fig.add_gridspec(2, 3, height_ratios=[3.2, 1], width_ratios=[0.5, 2.4, 0.01], hspace=0.52, wspace=0.02)
ax_t = fig.add_subplot(gs[0, 0]); ax_c = fig.add_subplot(gs[0, 1], sharey=ax_t)
n = len(order)

# A) tree + chromosomes
ax_t.add_collection(LineCollection(coords(tree), colors="black", linewidths=0.4))
ax_t.autoscale(); ax_t.set_ylim(n - 0.5, -0.5); ax_t.axis("off")
ax_t.set_title(f"$\\bf{{A}}$   BGC positions in {n} closed genomes", loc="left", fontsize=9, fontweight="normal")
x = r[r["accession"].isin(y_de)]
others = x[x["componente_nucleo"].isna()]
segs = [((p, y_de[a] - 0.38), (p, y_de[a] + 0.38)) for p, a in zip(others["pos_assinada"], others["accession"])]
ax_c.add_collection(LineCollection(segs, colors="#9e9e9e", linewidths=0.5))
for comp, g in x[x["componente_nucleo"].notna()].groupby("componente_nucleo"):
    ax_c.scatter(g["pos_assinada"], g["accession"].map(y_de), s=5, marker="s", c=CORE_COLOURS[comp], lw=0, zorder=3,
                 label=f"{comp}: {DESCR[comp]}")
ax_c.axvline(0, color="black", lw=0.5, ls=":")
ax_c.set_xlim(-1.02, 1.02); ax_c.set_yticks([])
ax_c.set_xticks([-1, -0.5, 0, 0.5, 1]); ax_c.set_xticklabels(["ter", "", "oriC", "", "ter"])
ax_c.spines[["left", "right", "top"]].set_visible(False)
ax_c.set_xlabel("Position on the chromosome (left replichore ← oriC → right replichore)")
ax_c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, fontsize=6, frameon=False,
            handletextpad=0.2, columnspacing=0.8, markerscale=1.6)

# B) density along the oriC → terminus axis
ax_b = fig.add_subplot(gs[1, :2]); ax_b.axis("off")
ax_d = ax_b.inset_axes([0.0, 0.0, 0.55, 1.0]); ax_p = ax_b.inset_axes([0.71, 0.0, 0.29, 1.0])
bins = np.linspace(0, 1, 21); centres = (bins[:-1] + bins[1:]) / 2
SHORT_LABEL = {"Network core (C1–C9)": "Core (C1–C9)", "GCF without phylogenetic signal": "No signal", "Species-exclusive GCF": "Species-exclusive",
                "Clade-conserved GCF": "Clade-conserved"}            # short legend: does not overlap panel C
for gname, colour in GROUP_COLOURS.items():
    v = x.loc[x["grupo_fig"] == gname, "pos_rel"]
    h, _ = np.histogram(v, bins=bins, density=True)
    h = np.convolve(np.pad(h, 1, mode="edge"), np.ones(3) / 3, mode="valid")   # edge padding: no artificial drop at oriC/terminus
    ax_d.plot(centres, h, color=colour, lw=1.2, label=f"{SHORT_LABEL.get(gname, gname)} ({len(v):,})")
ax_d.axhline(1, color="black", lw=0.5, ls=":")
ax_d.set_xlim(0, 1); ax_d.set_xlabel("Distance from oriC (0 = oriC, 1 = terminus)")
ax_d.set_ylabel("BGC density (1 = uniform)"); ax_d.spines[["right", "top"]].set_visible(False)
ax_d.set_title("$\\bf{B}$   BGC density along the chromosome", loc="left", fontsize=9, fontweight="normal")
ax_d.set_ylim(0, 3.9)
ax_d.legend(fontsize=5.8, frameon=False, loc="upper left", ncol=2, columnspacing=1.0, handlelength=1.4,
            title="BGCs (n)", title_fontsize=5.8, alignment="left")

# C) mean position per genome, by group
med = x[x["grupo_fig"] != "outro"].groupby(["accession", "grupo_fig"])["pos_rel"].mean().unstack()
groups = list(GROUP_COLOURS)
rng = np.random.default_rng(0)
for i, gname in enumerate(groups):
    v = med[gname].dropna()
    ax_p.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=GROUP_COLOURS[gname], alpha=0.55, lw=0)
    ax_p.hlines(v.median(), i - 0.3, i + 0.3, color="black", lw=1.2)
ax_p.set_xticks(range(len(groups))); ax_p.set_xticklabels(["Core", "Clade-\nconserved", "No\nsignal", "Species-\nexclusive"],
                                                          fontsize=6)
ax_p.set_ylim(0, 1); ax_p.set_ylabel("Mean distance from oriC\n(per genome; line = median)")
ax_p.spines[["right", "top"]].set_visible(False)
ax_p.set_title("$\\bf{C}$   Mean position per genome", loc="left", fontsize=9, fontweight="normal")

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"Fig_chromosome_architecture.{ext}"), dpi=600, bbox_inches="tight")
plt.close(fig)
print("Figure:", os.path.join(OUTPUT, "Fig_chromosome_architecture.png"))
print("\nMedian across genomes (mean position of each group):")
print(med.median().round(3).to_string())

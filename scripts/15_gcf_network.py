# =============================================================================
# BGC similarity network (BiG-SCAPE 2) for Cytoscape + ready-made figure in Python
#   - Nodes: Micromonospora BGCs and MIBiG entries; edges: BiG-SCAPE distance < CUTOFF
#   - Node attributes: class, species, assembly, contig edge, GCF (0.3 and 0.5),
#     no. of species in the GCF, MIBiG in the GCF, KnownClusterBlast, phylogenetic signal of the GCF
#   Outputs in 08_Network/:
#     rede_bgcs_c030.graphml                  → Cytoscape: File > Import > Network from File
#     rede_bgcs_c030_nos.tsv / _arestas.tsv   (same network as tables; nodes with "componente")
#     rede_nucleo_componentes.tsv             core components (≥ 50% of species), C1, C2...
#     Fig_gcf_network.png/.pdf                components with ≥ 10 nodes (A class, B signal)
#     FigS_gcf_network_full.png/.pdf          all components with ≥ 2 nodes
# Requires the BiG-SCAPE database (06_GCFs/bigscape_output.tar.gz) and tables from scripts 10, 12, 14.
# =============================================================================

# %% 1) Settings and BiG-SCAPE database
import os, glob, sqlite3, tarfile
import numpy as np
import pandas as pd
import networkx as nx

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
    LOCAL = "/content/gcf_work"
except ImportError:
    PROJECT, LOCAL = "micromonospora_genome_mining", "gcf_work"

GCFS   = os.path.join(PROJECT, "06_GCFs")
OUTPUT  = os.path.join(PROJECT, "08_Network"); os.makedirs(OUTPUT, exist_ok=True)
CUTOFF  = 0.3                     # edges with distance < CUTOFF (same as for the main families)

def find_db(default_, package):
    found = glob.glob(default_, recursive=True)
    if not found and os.path.exists(os.path.join(GCFS, package)):
        print("Recovering", package, "from Drive (may take a few minutes)...")
        with tarfile.open(os.path.join(GCFS, package)) as t:
            t.extractall(LOCAL, filter="data")
        found = glob.glob(default_, recursive=True)
    if not found:
        raise FileNotFoundError(f"BiG-SCAPE database not found: {default_}")
    return found[0]

DB = find_db(os.path.join(LOCAL, "bigscape_output", "*.db"), "bigscape_output.tar.gz")
print("Database:", DB)

# %% 2) Node table
fam = pd.read_csv(os.path.join(GCFS, "bigscape_familias.tsv"), sep="\t")
master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
regions = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
signal_file = os.path.join(PROJECT, "07_Phylogeny", "sinal_filogenetico_gcfs.tsv")

c_ref = fam.loc[fam["cutoff"].sub(CUTOFF).abs().idxmin(), "cutoff"]       # cutoff closest to CUTOFF
nodes_ = fam[fam["cutoff"] == c_ref].drop_duplicates("record_id").rename(
        columns={"family_id": f"gcf_{c_ref}", "bin_label": "categoria"})
for c in sorted(set(fam["cutoff"]) - {c_ref}):
    m = fam[fam["cutoff"] == c].drop_duplicates("record_id")[["record_id", "family_id"]]
    nodes_ = nodes_.merge(m.rename(columns={"family_id": f"gcf_{c}"}), on="record_id", how="left")
nodes_ = nodes_.merge(master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession", how="left")
nodes_ = nodes_.merge(regions[["accession", "arquivo_regiao", "kcb_composto", "kcb_similaridade", "conhecimento"]],
                on=["accession", "arquivo_regiao"], how="left")

# compound name of the MIBiG entries (from the KnownClusterBlast hits)
mibig_name = (regions.dropna(subset=["kcb_mibig"])
              .assign(bgc=lambda d: d["kcb_mibig"].str.split(".").str[0])
              .drop_duplicates("bgc").set_index("bgc")["kcb_composto"])
nodes_["mibig_id"] = np.where(nodes_["mibig"], nodes_["arquivo_regiao"].str.extract(r"(BGC\d{7})")[0], "")
nodes_["mibig_composto"] = nodes_["mibig_id"].map(mibig_name).fillna("")
nodes_["tipo"] = np.where(nodes_["mibig"], "MIBiG", "Micromonospora")

g = f"gcf_{c_ref}"
by_gcf = nodes_.groupby(g).agg(gcf_n_especies=("especie_trabalho", "nunique"),
                             gcf_n_bgcs=("tipo", lambda s: (s == "Micromonospora").sum()),
                             gcf_tem_mibig=("mibig", "any"))
nodes_ = nodes_.merge(by_gcf, left_on=g, right_index=True, how="left")
if not os.path.exists(signal_file):
    raise FileNotFoundError("Missing 07_Phylogeny/sinal_filogenetico_gcfs.tsv: run script 14 on Colab before 13 "
                            "(without it, panel B is entirely grey).")
s = pd.read_csv(signal_file, sep="\t")
s = s[np.isclose(s["cutoff"], c_ref)][["family_id", "padrao", "conservacao"]]
s["family_id"] = s["family_id"].astype(int); nodes_[g] = nodes_[g].astype(int)
nodes_ = nodes_.merge(s.rename(columns={"family_id": g, "padrao": "gcf_sinal_filogenetico",
                                  "conservacao": "gcf_conservacao"}), on=g, how="left")
n_ok = nodes_["gcf_sinal_filogenetico"].notna().sum()
print(f"BGCs with a family phylogenetic signal: {n_ok}")
if n_ok == 0:
    raise ValueError("No network family matched sinal_filogenetico_gcfs.tsv: check that script 14 "
                     "was run with the same bigscape_familias.tsv.")
nodes_["gcf_sinal_filogenetico"] = nodes_["gcf_sinal_filogenetico"].fillna("não testada (1 espécie ou incompleta)")
nodes_["contig_edge"] = nodes_["contig_edge"].astype(bool)
nodes_["id"] = nodes_["record_id"].astype(str)
nodes_["rotulo"] = np.where(nodes_["mibig"], nodes_["mibig_composto"].where(nodes_["mibig_composto"] != "", nodes_["mibig_id"]),
                         nodes_["especie_trabalho"].fillna("") + " | " + nodes_["arquivo_regiao"])
print(f"Nodes: {len(nodes_)} ({(~nodes_['mibig']).sum()} Micromonospora BGCs, {nodes_['mibig'].sum()} from MIBiG)")

# %% 3) Edges (distance < CUTOFF) — read directly from the database
con = sqlite3.connect(DB)
are = pd.read_sql(f"select record_a_id, record_b_id, min(distance) as distance from distance "
                  f"where distance < {CUTOFF} and record_a_id != record_b_id "
                  f"group by record_a_id, record_b_id", con)
con.close()
ids = set(nodes_["record_id"])
are = are[are["record_a_id"].isin(ids) & are["record_b_id"].isin(ids)]
a, b = are[["record_a_id", "record_b_id"]].min(axis=1), are[["record_a_id", "record_b_id"]].max(axis=1)
are = are.assign(record_a_id=a, record_b_id=b).groupby(["record_a_id", "record_b_id"], as_index=False)["distance"].min()
are["similaridade"] = 1 - are["distance"]
print(f"Edges with distance < {CUTOFF}: {len(are)}")
# MIBiG entries are kept only if they have an edge to some Micromonospora BGC
mib = set(nodes_.loc[nodes_["mibig"], "record_id"])
a_m, b_m = are["record_a_id"].isin(mib), are["record_b_id"].isin(mib)
mibig_useful = set(are.loc[a_m & ~b_m, "record_a_id"]) | set(are.loc[b_m & ~a_m, "record_b_id"])
nodes_ = nodes_[~nodes_["mibig"] | nodes_["record_id"].isin(mibig_useful)]
are = are[are["record_a_id"].isin(nodes_["record_id"]) & are["record_b_id"].isin(nodes_["record_id"])]
print(f"After removing MIBiG entries not linked to Micromonospora: {len(nodes_)} nodes, {len(are)} edges")

# %% 4) Files for Cytoscape
columns = ["id", "rotulo", "tipo", "categoria", "product", "especie_trabalho", "accession", "arquivo_regiao",
           "conjunto_montagem", "contig_edge", "mibig_id", "mibig_composto", "kcb_composto", "kcb_similaridade",
           "conhecimento"] + [c for c in nodes_.columns if c.startswith("gcf_")]
nodes_out = nodes_[columns].copy()
base = os.path.join(OUTPUT, f"rede_bgcs_c{int(round(CUTOFF * 100)):03d}")
previous_labels = {}                      # core labels (C1, C2...) of a previous run, kept so figures stay consistent
if os.path.exists(base + "_nos.tsv"):
    _prev = pd.read_csv(base + "_nos.tsv", sep="\t", dtype={"id": str})
    if "componente" in _prev: previous_labels = dict(zip(_prev["id"], _prev["componente"]))
nodes_out.to_csv(base + "_nos.tsv", sep="\t", index=False)
are_out = are.rename(columns={"record_a_id": "source", "record_b_id": "target"})
are_out[["source", "target"]] = are_out[["source", "target"]].astype(str)
are_out.to_csv(base + "_arestas.tsv", sep="\t", index=False)

def attribute(v, text_=False):                # GraphML value: bool -> int, number -> float (NaN -> -1), text -> str ("" if NaN)
    if text_: return "" if pd.isna(v) else str(v)
    if isinstance(v, (bool, np.bool_)): return int(v)
    if isinstance(v, (int, float, np.integer, np.floating)): return float(v) if pd.notna(v) else -1.0
    return "" if pd.isna(v) else str(v)
TEXT = set(nodes_out.select_dtypes(include=["object", "string"]).columns)   # one GraphML type per attribute
G = nx.Graph()
G.add_nodes_from((r["id"], {c: attribute(r[c], c in TEXT) for c in columns[1:]}) for _, r in nodes_out.iterrows())
G.add_edges_from((s_, t_, {"distance": float(d), "similaridade": float(1 - d)})
                 for s_, t_, d in are_out[["source", "target", "distance"]].itertuples(index=False))
nx.write_graphml(G, base + ".graphml")
print("Cytoscape:", base + ".graphml")

# %% 4b) ALTERNATIVE to cells 1-4: rebuild the network from the tables saved by cell 4 (no BiG-SCAPE database)
#   Run only this cell (and then 5 and 6) to redraw the figures; skip it after a full run of cells 1-4.
import os, numpy as np, pandas as pd, networkx as nx
try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")
OUTPUT, CUTOFF = os.path.join(PROJECT, "08_Network"), 0.3
base = os.path.join(OUTPUT, f"rede_bgcs_c{int(round(CUTOFF * 100)):03d}")
nodes_out = pd.read_csv(base + "_nos.tsv", sep="\t", dtype={"id": str})
previous_labels = dict(zip(nodes_out["id"], nodes_out["componente"])) if "componente" in nodes_out else {}
nodes_out = nodes_out.drop(columns="componente", errors="ignore")
are_out = pd.read_csv(base + "_arestas.tsv", sep="\t", dtype={"source": str, "target": str})
txt = nodes_out.select_dtypes(include="object").columns
nodes_out[txt] = nodes_out[txt].fillna("")                                 # text attributes: empty, not NaN
g = [c for c in nodes_out.columns if c.startswith("gcf_0.")][0]          # GCF column at the network cutoff
nodes_ = nodes_out.assign(mibig=nodes_out["tipo"].eq("MIBiG"))
def attribute(v):                             # GraphML value: bool -> int, number -> float (NaN -> -1), else str
    if isinstance(v, (bool, np.bool_)): return int(v)
    if isinstance(v, (int, float, np.integer, np.floating)): return float(v) if pd.notna(v) else -1.0
    return "" if pd.isna(v) else str(v)
G = nx.Graph()
for _, r in nodes_out.iterrows():
    at = {c: attribute(r[c]) for c in nodes_out.columns[1:]}
    if isinstance(r["contig_edge"], str): at["contig_edge"] = int(r["contig_edge"] == "True")
    G.add_node(r["id"], **at)
G.add_edges_from((s_, t_, {"distance": float(d), "similaridade": float(1 - d)})
                 for s_, t_, d in are_out[["source", "target", "distance"]].itertuples(index=False))
print(f"Network loaded from tables: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# %% 5) Figures
#   Fig_gcf_network       — components with ≥ MIN_MAIN nodes; A = class, B = GCF phylogenetic signal;
#                           core components (≥ CORE_FRAC of species) numbered C1, C2...
#   FigS_gcf_network_full — all components with ≥ 2 nodes, colour = class
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from functools import lru_cache
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

MIN_MAIN, CORE_FRAC, WIDTH = 10, 0.5, 60.0
COLOURS = {"PKS": "#1f77b4", "NRPS": "#d62728", "NRPS.PKS": "#9467bd", "RiPP": "#2ca02c",
         "terpene": "#ff7f0e", "other": "#8c8c8c", "saccharide": "#e377c2"}
HYBRID_COLOUR = "#17becf"
NAMES = {"PKS": "PKS", "NRPS": "NRPS", "NRPS.PKS": "NRPS–PKS", "RiPP": "RiPP", "terpene": "Terpene",
         "other": "Other", "saccharide": "Saccharide"}
SIGNAL = {"conservada": ("#1b7837", "Phylogenetically conserved GCF"),
         "sem sinal":  ("#c51b7d", "GCF without phylogenetic signal"),
         "não testada": ("#cfcfcf", "Not tested (GCF in < 2 species)")}

n_species_total = nodes_.loc[~nodes_["mibig"], "especie_trabalho"].replace("", np.nan).nunique()   # "" = no species (cell 4b)
def species(c): return {G.nodes[v]["especie_trabalho"] for v in c if G.nodes[v]["tipo"] != "MIBiG"} - {""}
def key(c):                                 # core components first (by no. of species), then by size
    n = len(species(c)); core = n >= CORE_FRAC * n_species_total
    return core, n if core else 0, len(c)
all_items = sorted((sorted(c) for c in nx.connected_components(G)), key=key, reverse=True)
n_core = sum(key(c)[0] for c in all_items)
# keep the core numbering of a previous run (ties in species number would otherwise swap labels between runs)
def _prev_label(c):
    r = pd.Series([previous_labels.get(v) for v in c]).dropna()
    r = r[r.astype(str).str.fullmatch(r"C\d+")]
    return int(r.mode()[0][1:]) if len(r) else None
if previous_labels:
    prev = [_prev_label(c) for c in all_items[:n_core]]
    if None not in prev and len(set(prev)) == n_core:
        all_items[:n_core] = [c for _, c in sorted(zip(prev, all_items[:n_core]), key=lambda t: t[0])]
        print("Core numbering kept from the previous run")
isolated = sum(len(c) == 1 and G.nodes[c[0]]["tipo"] != "MIBiG" for c in all_items)
pairs = sum(1 for c in all_items if len(c) == 2)

@lru_cache(maxsize=None)                      # components of the main figure are reused in the supplementary
def layout(comp):
    if len(comp) == 2: xy = np.array([[0, 0], [1, 0]], float)
    else:
        H = nx.Graph(); H.add_nodes_from(sorted(comp)); H.add_edges_from(G.subgraph(comp).edges(data=True))
        lay = nx.spring_layout(H, weight="similaridade", seed=1, iterations=200)   # sorted nodes: same layout in every run
        xy = np.array([lay[v] for v in comp])
    xy -= xy.min(0)
    if xy.max() > 0: xy *= np.sqrt(len(comp)) / xy.max()
    return xy

def pack(comps):
    pos, corners = {}, []; x0 = y0 = 0.0; alt = 0.0
    for comp in comps:
        xy = layout(tuple(comp))
        w, h = xy[:, 0].max() + 1.2, xy[:, 1].max() + 1.2
        if x0 + w > WIDTH: x0, y0, alt = 0.0, y0 - alt, 0.0
        for v, p in zip(comp, xy + [x0, y0 - h + 1.2]): pos[v] = p
        corners.append((x0, y0)); x0 += w; alt = max(alt, h)
    return pos, corners, abs(y0 - alt)

def class_colour(v): return COLOURS.get(G.nodes[v]["categoria"], HYBRID_COLOUR)
def signal_key(v):
    t = G.nodes[v].get("gcf_sinal_filogenetico", "")
    return "conservada" if t.startswith("conservada") else "sem sinal" if t.startswith("sem sinal") else "não testada"
def signal_colour(v): return SIGNAL[signal_key(v)][0]

def draw(ax, comps, pos, corners, colour_fn, legend, title, ncol_leg=4):
    vs = [v for c in comps for v in c]
    P = np.array([pos[v] for v in vs]); colour = np.array([colour_fn(v) for v in vs])
    mib = np.array([G.nodes[v]["tipo"] == "MIBiG" for v in vs])
    edge = np.array([G.nodes[v]["contig_edge"] == 1 for v in vs])
    segs = [(pos[u], pos[v]) for u, v in G.edges() if u in pos and v in pos]
    ax.add_collection(LineCollection(segs, colors="#b8b8b8", linewidths=0.2, zorder=1))
    ax.scatter(*P[~mib & ~edge].T, s=3.5, c=colour[~mib & ~edge], edgecolors="none", zorder=2)
    ax.scatter(*P[~mib & edge].T, s=3.5, c=colour[~mib & edge], edgecolors="none", alpha=0.45, zorder=2)
    ax.scatter(*P[mib].T, s=11, c=colour[mib], marker="D", edgecolors="black", linewidths=0.5, zorder=3)
    for i, (x, y) in enumerate(corners[:n_core]):
        ax.text(x + 0.1, y + 0.3, f"C{i + 1}", fontsize=7, fontweight="bold", va="bottom", ha="left")
    ax.set_aspect("equal"); ax.axis("off"); ax.autoscale()
    ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0.01), ncol=ncol_leg, fontsize=6.5,
              frameon=False, handletextpad=0.3, columnspacing=1.0)
    ax.set_title(title, loc="left", fontsize=9, fontweight="normal")      # only the panel letter in bold (mathtext)

class_legend = [Line2D([], [], marker="o", ls="", color=COLOURS[k], label=NAMES[k], ms=4.5) for k in COLOURS] + \
             [Line2D([], [], marker="o", ls="", color=HYBRID_COLOUR, label="Other hybrids", ms=4.5),
              Line2D([], [], marker="o", ls="", color="#555555", alpha=0.45, label="On contig edge", ms=4.5),
              Line2D([], [], marker="D", ls="", mfc="white", mec="black", label="MIBiG reference", ms=4.5)]
signal_legend = [Line2D([], [], marker="o", ls="", color=c, label=n, ms=4.5) for c, n in SIGNAL.values()] + \
            [Line2D([], [], marker="D", ls="", mfc="white", mec="black", label="MIBiG reference", ms=4.5)]

# main
main_ones = [c for c in all_items if len(c) >= MIN_MAIN]
pos, corners, height = pack(main_ones)
panel_h = 3.6 * (height + 3) / (WIDTH + 2)              # A and B side by side, one page wide
fig, axs = plt.subplots(1, 2, figsize=(7.2, panel_h + 1.0))
draw(axs[0], main_ones, pos, corners, class_colour, class_legend, "$\\bf{A}$   BGC class", ncol_leg=3)
draw(axs[1], main_ones, pos, corners, signal_colour, signal_legend, "$\\bf{B}$   Phylogenetic signal of the GCF", ncol_leg=1)
_smaller = [c for c in all_items if 2 <= len(c) < MIN_MAIN]
print(f"For the legend: {len(main_ones)} components with ≥ {MIN_MAIN} nodes shown ({sum(len(c) for c in main_ones)} nodes); "
      f"not shown: {len(_smaller)} components with 2–{MIN_MAIN - 1} nodes ({sum(len(c) for c in _smaller)} nodes) "
      f"and {isolated} singleton BGCs")
fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.10, wspace=0.04)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"Fig_gcf_network.{ext}"), dpi=600, bbox_inches="tight")
plt.close(fig)

# supplementary
complete = [c for c in all_items if len(c) >= 2]
pos_s, corners_s, height_s = pack(complete)
fig, ax = plt.subplots(figsize=(7.2, 7.2 * (height_s + 3) / (WIDTH + 2) + 0.6))
draw(ax, complete, pos_s, corners_s, class_colour, class_legend,
         f"BiG-SCAPE similarity network, all components with ≥ 2 nodes (distance < {CUTOFF}); "
         f"{isolated} singletons not shown")
ax.title.set_fontsize(7.5); ax.title.set_fontweight("normal")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"FigS_gcf_network_full.{ext}"), dpi=600, bbox_inches="tight")
plt.close(fig)
print("Figures:", os.path.join(OUTPUT, "Fig_gcf_network.png"), "|", os.path.join(OUTPUT, "FigS_gcf_network_full.png"))

# %% 6) Core components and summary
rows = []
for i, c in enumerate(all_items[:n_core]):
    at = [G.nodes[v] for v in c]; nodes_c = [x for x in at if x["tipo"] != "MIBiG"]
    gcfs = sorted({int(x[g]) for x in nodes_c if x[g] >= 0})
    signal_gcf = {int(x[g]): x.get("gcf_sinal_filogenetico", "") for x in nodes_c}
    n_species = len(species(c))
    cons = [x.get("gcf_conservacao", -1) for x in nodes_c if x.get("gcf_conservacao", -1) != -1]
    mib_n = sorted({x["mibig_composto"] or x["mibig_id"] for x in at if x["tipo"] == "MIBiG"})
    rows.append({"componente": f"C{i + 1}", "bgcs": len(nodes_c), "especies": n_species,
                   "frac_especies": round(n_species / n_species_total, 2),
                   "classe_principal": pd.Series([x["categoria"] for x in nodes_c]).value_counts().index[0],
                   "gcfs": ";".join(map(str, gcfs)), "n_gcfs": len(gcfs),
                   "gcfs_conservadas": sum(v.startswith("conservada") for v in signal_gcf.values()),
                   "gcfs_sem_sinal": sum(v.startswith("sem sinal") for v in signal_gcf.values()),
                   "conservacao_mediana": round(float(np.median(cons)), 2) if cons else np.nan,
                   "frac_em_borda": round(np.mean([x["contig_edge"] for x in nodes_c]), 3),
                   "mibig": "; ".join(mib_n) or "—"})
core = pd.DataFrame(rows)
core.to_csv(os.path.join(OUTPUT, "rede_nucleo_componentes.tsv"), sep="\t", index=False)
nodes_out["componente"] = nodes_out["id"].map({v: f"C{i + 1}" if i < n_core else f"comp{i + 1}"
                                           for i, c in enumerate(all_items) for v in c})
nodes_out.to_csv(base + "_nos.tsv", sep="\t", index=False)

with_mibig = sum(any(G.nodes[v]["tipo"] == "MIBiG" for v in c) for c in complete)
print(f"\nNodes: {G.number_of_nodes()} | edges: {G.number_of_edges()} | species: {n_species_total}")
print(f"Components with ≥ 2 nodes: {len(complete)} (with MIBiG: {with_mibig}) | with ≥ {MIN_MAIN}: {len(main_ones)} "
      f"| pairs: {pairs} | singleton BGCs: {isolated}")
print(f"Core (components in ≥ {CORE_FRAC:.0%} of species): {n_core}")
pd.set_option("display.width", 220)
print(core.drop(columns="gcfs").to_string(index=False) if len(core) else "no component reaches the threshold")

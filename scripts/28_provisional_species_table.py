# =============================================================================
# Supplementary table: provisional species defined in this study
#   Provisional species = 95% ANI clusters (dRep, script 6) without a GTDB species, named "Micromonospora sp. [ANI95_<cluster>]".
#   Per species: genomes, representative (script 13), assembly class and statistics; closest GTDB reference with ANI/AF
#   (GTDB-Tk); closest species in the dataset with ANI (dRep/skani); nearest species in the tree; isolation source and location.
#   Missing inputs are skipped and reported.
# Inputs: 04_Quality/tabela_mestre_genomas.tsv, 07_Phylogeny/representantes_especies.tsv,
#         07_Phylogeny/arvore_especies_iqtree_ufboot.tre, 01_dRep/drep_95_data_tables/Ndb.csv,
#         01_GTDB/gtdbtk_output/gtdbtk.bac120.summary.tsv
# Output: 01_dRep/Table_S_provisional_species.tsv (compact) and Table_S_provisional_species_full.tsv (all columns)
# =============================================================================

# %% 1) Settings and data
import os, re
import numpy as np
import pandas as pd

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")

NDB_FILE  = os.path.join(PROJECT, "01_dRep", "drep_95_data_tables", "Ndb.csv")
GTDB_FILE = os.path.join(PROJECT, "01_GTDB", "gtdbtk_output", "gtdbtk.bac120.summary.tsv")
TREE_FILE = os.path.join(PROJECT, "07_Phylogeny", "arvore_especies_iqtree_ufboot.tre")
OUTPUT    = os.path.join(PROJECT, "01_dRep", "Table_S_provisional_species.tsv")

master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reps = pd.read_csv(os.path.join(PROJECT, "07_Phylogeny", "representantes_especies.tsv"), sep="\t")
prov = master[master["especie_trabalho"].str.contains(r"\[ANI95_", regex=True)]
provisional_species = sorted(prov["especie_trabalho"].unique(),
                       key=lambda e: [int(x) for x in re.findall(r"\d+", e)])
print(f"Provisional species: {len(provisional_species)} ({len(prov)} genomes)")
acc_of = lambda s: (m := re.search(r"GC[AF]_\d{9}\.\d+", str(s))) and m.group(0)
species_of = dict(zip(master["accession"], master["especie_trabalho"]))
rep_of = dict(zip(reps["especie_trabalho"], reps["accession"]))

# %% 2) Genome statistics, representative and metadata per provisional species
CLASS = {"completo": "Closed", "quase_completo": "Highly contiguous draft", "fragmentado": "Fragmented draft"}
def first(s):
    v = s.dropna().astype(str).str.strip()
    v = v[~v.str.lower().isin(["", "missing", "not applicable", "not collected", "unknown", "nan"])]
    return "; ".join(sorted(set(v)))[:120] if len(v) else "—"

rows = []
for e in provisional_species:
    g = prov[prov["especie_trabalho"] == e]
    rep = rep_of.get(e, g.sort_values(["Completeness", "Contig_N50"], ascending=False)["accession"].iloc[0])
    r = g.set_index("accession").loc[rep]
    rows.append({
        "Provisional species": e.replace("Micromonospora", "M."),
        "Genomes": len(g),
        "Representative genome": rep,
        "Assembly class (representative)": CLASS.get(r["conjunto_montagem"], r["conjunto_montagem"]),
        "Genome size (Mb)": round(r["Genome_Size"] / 1e6, 2),
        "GC (%)": round(r["GC_Content"] * (100 if r["GC_Content"] <= 1 else 1), 1),
        "Completeness (%)": r["Completeness"],
        "Contamination (%)": r["Contamination"],
        "Isolation source": first(g["fonte_isolamento"]) if "fonte_isolamento" in g else "—",
        "Location": first(g["local"]) if "local" in g else "—",
        "_especie": e, "_genomas": set(g["accession"]),
    })
tab = pd.DataFrame(rows)

# %% 3) Closest GTDB reference reported by GTDB-Tk
if os.path.exists(GTDB_FILE):
    gt = pd.read_csv(GTDB_FILE, sep="\t")
    gt["accession"] = gt["user_genome"].map(acc_of)
    def closest(row):
        """Closest GTDB species reference: the assigned one if any, else the best of other_related_references."""
        cand = []
        if str(row.get("closest_genome_ani", "N/A")) not in ("N/A", "nan"):
            cand.append((float(row["closest_genome_ani"]), str(row["closest_genome_taxonomy"]),
                         row.get("closest_genome_af", np.nan)))
        for item in str(row.get("other_related_references", "")).split(";"):
            parts = [x.strip() for x in item.split(",")]
            if len(parts) >= 5:
                try: cand.append((float(parts[3]), parts[1], float(parts[4])))
                except ValueError: pass
        if not cand: return pd.Series({"ani": np.nan, "sp": "—", "af": np.nan})
        ani, tax, af = max(cand)
        return pd.Series({"ani": ani, "sp": tax.split("s__")[-1], "af": af})
    gt = pd.concat([gt, gt.apply(closest, axis=1)], axis=1).set_index("accession")
    def best_gtdb(genomes):
        sub = gt.loc[[a for a in genomes if a in gt.index]]
        if sub.empty or sub["ani"].isna().all(): return pd.Series({"sp": "—", "ani": np.nan, "af": np.nan})
        return sub.sort_values("ani", ascending=False).iloc[0][["sp", "ani", "af"]]
    res = tab["_genomas"].apply(best_gtdb)
    tab["Closest GTDB species reference (GTDB-Tk)"] = res["sp"].values
    tab["ANI to GTDB reference (%)"] = pd.to_numeric(res["ani"], errors="coerce").round(2).values
    tab["AF to GTDB reference"] = pd.to_numeric(res["af"], errors="coerce").round(2).values
else:
    print("GTDB-Tk summary not found: GTDB columns skipped ->", GTDB_FILE)

# %% 4) Closest GTDB species among the genomes of this dataset (dRep 95% run, skani ANI)
if os.path.exists(NDB_FILE):
    nd = pd.read_csv(NDB_FILE)
    q = "querry" if "querry" in nd else "query"
    nd["a"], nd["b"] = nd[q].map(acc_of), nd["reference"].map(acc_of)
    nd["ea"], nd["eb"] = nd["a"].map(species_of), nd["b"].map(species_of)
    nd = nd[(nd["a"] != nd["b"]) & nd["ea"].notna() & nd["eb"].notna()]
    def best_drep(e):
        sub = nd[(nd["ea"] == e) & (nd["eb"] != e) & ~nd["eb"].str.contains(r"\[ANI95_", regex=True)]
        if sub.empty: return pd.Series({"sp": "none ≥ 90% ANI", "ani": np.nan, "cov": np.nan})
        m = sub.sort_values("ani", ascending=False).iloc[0]
        ani = m["ani"] * (100 if m["ani"] <= 1 else 1)
        return pd.Series({"sp": m["eb"], "ani": ani, "cov": m.get("alignment_coverage", np.nan)})
    res = tab["_especie"].apply(best_drep)
    tab["Closest species in this dataset"] = res["sp"].str.replace("Micromonospora", "M.").values
    tab["ANI to closest species in dataset (%)"] = pd.to_numeric(res["ani"], errors="coerce").round(2).values
    print("Pairs with ANI ≥ 95% to another species (should be none):",
          int((tab["ANI to closest species in dataset (%)"] >= 95).sum()))
else:
    print("dRep Ndb.csv not found: dataset-ANI columns skipped ->", NDB_FILE)

# %% 5) Nearest GTDB species in the species tree (patristic distance)
def read_newick(s):
    pos = 0
    def node(parent):
        nonlocal pos
        d = {"filhos": [], "nome": None, "comp": 0.0, "pai": parent}
        if s[pos] == "(":
            pos += 1
            while True:
                d["filhos"].append(node(d))
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        txt = re.match(r"[^:,();]*", s[pos:]).group(0); pos += len(txt)
        if not d["filhos"]: d["nome"] = txt
        if pos < len(s) and s[pos] == ":":
            m = re.match(r":([0-9.eE+-]+)", s[pos:]); d["comp"] = float(m.group(1)); pos += len(m.group(0))
        return d
    return node(None)

if os.path.exists(TREE_FILE):
    root = read_newick(open(TREE_FILE).read().strip().rstrip(";"))
    leaves, stack = {}, [root]
    while stack:
        n = stack.pop()
        if n["filhos"]: stack.extend(n["filhos"])
        else: leaves[n["nome"]] = n
    def path(n):                      # node -> (ancestor id -> distance from the tip)
        d, out = 0.0, {}
        while n is not None:
            out[id(n)] = d; d += n["comp"]; n = n["pai"]
        return out
    paths = {f: path(n) for f, n in leaves.items()}
    def patristic(a, b):
        ca, cb = paths[a], paths[b]
        return min(ca[k] + cb[k] for k in ca.keys() & cb.keys())
    species_of_rep = reps.set_index("accession")["especie_trabalho"]
    tip_species = {a: species_of_rep.get(a) for a in leaves}
    named = [a for a, e in tip_species.items() if isinstance(e, str) and "[ANI95_" not in e]
    neighbourhood, dist = [], []
    for e in tab["_especie"]:
        a = rep_of.get(e)
        if a not in leaves: neighbourhood.append("—"); dist.append(np.nan); continue
        d = {b: patristic(a, b) for b in named}
        b = min(d, key=d.get)
        neighbourhood.append(tip_species[b].replace("Micromonospora", "M.")); dist.append(round(d[b], 3))
    tab["Nearest species in the tree"] = neighbourhood
    tab["Patristic distance"] = dist
else:
    print("Species tree not found: tree columns skipped ->", TREE_FILE)

# %% 6) Save: full table (all columns) and compact table for the manuscript
tab = tab.drop(columns=["_especie", "_genomas"])
tab.to_csv(OUTPUT.replace(".tsv", "_full.tsv"), sep="\t", index=False)
if "Closest species in this dataset" in tab:
    ani = tab["ANI to closest species in dataset (%)"]
    tab["Closest species (ANI, %)"] = [f"{e} ({a:.2f})" if pd.notna(a) else "< 90% to all species" for e, a in
                                       zip(tab["Closest species in this dataset"], ani)]
cols = [c for c in ["Provisional species", "Genomes", "Representative genome", "Closest species (ANI, %)",
                    "Isolation source", "Location"] if c in tab]
compact = tab[cols].copy()
compact["Location"] = compact["Location"].str.split(";").str[0].str.strip()
compact.to_csv(OUTPUT, sep="\t", index=False)
for c in ["Completeness (%)", "Contamination (%)", "Genome size (Mb)"]:
    if c in tab: print(f"{c}: {tab[c].min()}–{tab[c].max()}")      # ranges for the table legend
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(compact.to_string(index=False))
print("\nSaved:", OUTPUT)

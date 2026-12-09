# =============================================================================
# Synteny of BGCs of compounds of biotechnological interest: same inherited locus or independent insertions?
#   - BGCs of compounds with inhibitory activity detected in >= 2 species (KnownClusterBlast 1st or 2nd hit >= 70%,
#     as in scripts 20 and 23; the compound set is read from 11_KnownChemistry/bioatividade_compostos.tsv),
#     not on a contig edge, in complete and near-complete genomes
#   - For each BGC: the cluster + FLANK kb on each side, cut from the Bakta GenBank
#     (only included in the comparison if there is ≥ FLANK_MIN kb of neighbourhood on both sides in the contig)
#   - Protein homology from amino-acid k-mers (5-mer Jaccard ≥ KMER_THRESHOLD),
#     suitable for genes within the same genus; no external tool is needed
#   - For each genome pair: fraction of flanking genes (outside the cluster) with a homologue in
#     the other's neighbourhood → same locus (≥ 0.5), different locus (≤ 0.2) or partial;
#     the fraction of the cluster's own genes with a homologue serves as a control
#   - Outputs in 11_KnownChemistry/synteny/: sintenia_pares.tsv, sintenia_recortes.tsv,
#     FigS_synteny_biotech_bgcs.png/.pdf (quick overview) and, per compound, <compound>/*.gbk (cut regions),
#     clinker.html and clinker_session.json
#   - Inputs: bioatividade_compostos.tsv (script 23), regioes_antismash_mibig.tsv (script 10),
#     tabela_mestre_genomas.tsv, Bakta annotations (02_Bakta/<accession>.tar.gz)
#   - Re-running is safe: the cut GenBank files of the current compounds are rewritten, and the clinker step is skipped
#     for folders whose session is already up to date (delete clinker_session.json to force it)
#   - Publication figures (Fig. 6, Fig. S8) are drawn from these outputs by notebooks/fig_synteny.ipynb;
#     script 25 summarises the pair classes (one count per pair of BGCs)
# =============================================================================

# %% 1) Settings
import os, re, io, sys, glob, json, tarfile, subprocess, itertools
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "biopython", "clinker"], check=False)
import numpy as np
import pandas as pd
from Bio import SeqIO

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = "micromonospora_genome_mining"

BAKTA  = os.path.join(PROJECT, "02_Bakta")
OUTPUT  = os.path.join(PROJECT, "11_KnownChemistry", "synteny"); os.makedirs(OUTPUT, exist_ok=True)
KCB_THRESHOLD, FLANK, FLANK_MIN = 70, 20_000, 10_000
K, KMER_THRESHOLD, MAX_GENOMES = 5, 0.2, 6
MIN_SPECIES = 2                                   # compounds detected in at least this many species
# Compounds of biotechnological interest: detected compounds with inhibitory activity in MIBiG 4.0 (script 23)
bio = pd.read_csv(os.path.join(PROJECT, "11_KnownChemistry", "bioatividade_compostos.tsv"), sep="\t", index_col=0)
bio = bio[(bio["classe"] == "inhibitory") & (bio["especies"] >= MIN_SPECIES)]
COMPOUNDS = {}                                     # KnownClusterBlast description -> short label
for desc in bio.index:
    names_ = [n.strip() for n in desc.split("/")]
    label = (names_[0][:1].upper() if names_[0][:1].isascii() else names_[0][:1]) + names_[0][1:] + (f" (+{len(names_) - 1})" if len(names_) > 1 else "")
    COMPOUNDS[desc] = label if label not in COMPOUNDS.values() else f"{label} [{len(COMPOUNDS)}]"
print(f"{len(COMPOUNDS)} inhibitory compounds detected in >= {MIN_SPECIES} species")

master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reg = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
reg["contig_edge"] = reg["contig_edge"].astype(str).str.lower().eq("true")
reg = reg.merge(master[["accession", "especie_trabalho", "conjunto_montagem"]], on="accession")
reg = reg[reg["conjunto_montagem"].isin(["completo", "quase_completo"]) & ~reg["contig_edge"]]

# %% 2) BGCs for each compound and genome selection (prioritises different species)
rows = []
for key, name_ in COMPOUNDS.items():
    for col, sim in [("kcb_composto", "kcb_similaridade"), ("kcb_2_composto", "kcb_2_similaridade")]:
        x = reg[(reg[col] == key) & (reg[sim] >= KCB_THRESHOLD)]
        rows.append(x.assign(composto=name_, similaridade=x[sim]))
hits = pd.concat(rows).sort_values("similaridade", ascending=False) \
         .drop_duplicates(["composto", "accession", "arquivo_regiao"])
level = {"completo": 0, "quase_completo": 1}
chosen = []
for comp, g in hits.groupby("composto"):
    g = g.assign(n=g["conjunto_montagem"].map(level)).sort_values(["n", "similaridade"], ascending=[True, False])
    one_per_species = g.drop_duplicates("especie_trabalho")
    rest = g.drop(one_per_species.index)
    chosen.append(pd.concat([one_per_species, rest]).drop_duplicates("accession").head(MAX_GENOMES))
chosen_ = pd.concat(chosen)
print("Available BGCs per compound (complete and near-complete genomes, not on contig edges):")
print(hits.groupby("composto").agg(BGCs=("accession", "size"), especies=("especie_trabalho", "nunique")).to_string())

# %% 3) Cut cluster + neighbourhood from the Bakta GenBank
def kmers(seq):
    return {seq[i:i + K] for i in range(len(seq) - K + 1)}

def crop(acc, contig, begin, end_):
    base = contig.split(".")[0]
    with tarfile.open(os.path.join(BAKTA, acc + ".tar.gz")) as t:
        m = next(m for m in t.getmembers() if m.name.endswith(".gbff"))
        for rec in SeqIO.parse(io.TextIOWrapper(t.extractfile(m), encoding="utf-8"), "genbank"):
            if not (contig in (rec.id, rec.name) or rec.id.split(".")[0] == base
                    or rec.name.split(".")[0] == base or contig in rec.description): continue
            a, b = max(0, begin - FLANK), min(len(rec), end_ + FLANK)
            sub = rec[a:b]
            genes = []
            for f in sub.features:
                if f.type != "CDS" or "translation" not in f.qualifiers: continue
                s, e = int(f.location.start) + a, int(f.location.end) + a
                place = "cluster" if (e > begin and s < end_) else ("esquerda" if e <= begin else "direita")
                genes.append({"inicio": s, "fim": e, "fita": f.location.strand or 1, "lugar": place,
                              "produto": f.qualifiers.get("product", [""])[0],
                              "kmers": kmers(f.qualifiers["translation"][0])})
            return sub, genes, begin - a, b - end_
    return None, [], 0, 0

# remove cut files from earlier runs so that clinker only sees the genomes selected now
for comp in chosen_["composto"].unique():
    for old in glob.glob(os.path.join(OUTPUT, re.sub(r"\W+", "_", comp), "*.gbk")):
        os.remove(old)
content = {}
for _, r in chosen_.iterrows():
    sub, genes, flank_left, flank_right = crop(r["accession"], r["contig"], int(r["inicio"]), int(r["fim"]))
    if sub is None:
        print(f"  contig {r['contig']} not found in {r['accession']}"); continue
    folder = os.path.join(OUTPUT, re.sub(r"\W+", "_", r["composto"]))
    os.makedirs(folder, exist_ok=True)
    name_ = f"{r['especie_trabalho'].replace(' ', '_')}__{r['accession']}"
    SeqIO.write(sub, os.path.join(folder, name_ + ".gbk"), "genbank")
    content[(r["composto"], r["accession"])] = {"especie": r["especie_trabalho"], "genes": genes,
                                              "flanco_ok": min(flank_left, flank_right) >= FLANK_MIN,
                                              "inicio": int(r["inicio"]), "fim": int(r["fim"]),
                                              "nivel": r["conjunto_montagem"], "arquivo": name_ + ".gbk",
                                              "cluster_ini_rel": flank_left, "cluster_fim_rel": flank_left + int(r["fim"]) - int(r["inicio"]),
                                              "regiao": r["arquivo_regiao"], "similaridade": r["similaridade"]}

# %% 4) Neighbourhood conservation between genome pairs
def homologue(g, others):
    return any(len(g["kmers"] & o["kmers"]) / max(1, len(g["kmers"] | o["kmers"])) >= KMER_THRESHOLD for o in others)

def fraction(ga, gb, places):
    a = [g for g in ga if g["lugar"] in places]; b = [g for g in gb if g["lugar"] in places]
    if not a or not b: return np.nan
    return (np.mean([homologue(g, b) for g in a]) + np.mean([homologue(g, a) for g in b])) / 2

pairs = []
for comp in sorted({c for c, _ in content}):
    accs = [a for c, a in content if c == comp]
    for a, b in itertools.combinations(accs, 2):
        A, B = content[(comp, a)], content[(comp, b)]
        neighbourhood = fraction(A["genes"], B["genes"], {"esquerda", "direita"})
        nuc = fraction(A["genes"], B["genes"], {"cluster"})
        ok = A["flanco_ok"] and B["flanco_ok"]
        # if the clusters themselves are dissimilar (< 0.5), the KnownClusterBlast hit may come from
        # part of the cluster (e.g. sugar genes) and the neighbourhood comparison is not interpretable
        cls = ("vizinhança insuficiente" if not ok
               else "inconclusivo (clusters divergentes)" if (pd.isna(nuc) or nuc < 0.5)
               else "mesmo locus" if neighbourhood >= 0.5 else "locus diferente" if neighbourhood <= 0.2 else "parcial")
        pairs.append({"composto": comp, "genoma_a": a, "especie_a": A["especie"], "genoma_b": b,
                      "especie_b": B["especie"], "mesma_especie": A["especie"] == B["especie"],
                      "conservacao_vizinhanca": round(neighbourhood, 2) if pd.notna(neighbourhood) else np.nan,
                      "conservacao_cluster": round(nuc, 2) if pd.notna(nuc) else np.nan, "classe": cls})
pairs = pd.DataFrame(pairs)
# cut regions (for the clinker-style figure): BGC boundaries inside each cut GenBank
pd.DataFrame([{"composto": c, "accession": a, "especie": D["especie"], "arquivo": D["arquivo"], "regiao": D["regiao"],
               "conjunto_montagem": D["nivel"], "kcb_similaridade": D["similaridade"], "flanco_ok": D["flanco_ok"],
               "cluster_ini_rel": D["cluster_ini_rel"], "cluster_fim_rel": D["cluster_fim_rel"]}
              for (c, a), D in content.items()]).to_csv(os.path.join(OUTPUT, "sintenia_recortes.tsv"), sep="\t", index=False)
pairs.to_csv(os.path.join(OUTPUT, "sintenia_pares.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
print("\nCompared pairs:")
print(pairs.drop(columns=["genoma_a", "genoma_b"]).to_string(index=False))
if len(pairs):
    print("\nSummary per compound (pairs between different species):")
    print(pairs[~pairs["mesma_especie"]].groupby("composto")["classe"].value_counts().unstack(fill_value=0).to_string())

# %% 5) Figure: maps of the cut regions, aligned at the cluster start
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon, Rectangle

comps = [c for c in sorted({c for c, _ in content}) if sum(1 for cc, _ in content if cc == c) >= 2]
if comps:
    n_lineages = sum(sum(1 for cc, _ in content if cc == c) for c in comps) + len(comps)
    fig, ax = plt.subplots(figsize=(7.2, 0.32 * n_lineages + 0.8))
    y = 0
    for comp in comps:
        ax.text(-FLANK / 1000 - 1, y, comp, fontsize=8, fontweight="bold", va="center", ha="right")
        y -= 1
        accs = [a for c, a in content if c == comp]
        for acc in accs:
            D = content[(comp, acc)]
            others = [g for a2 in accs if a2 != acc for g in content[(comp, a2)]["genes"] if g["lugar"] != "cluster"]
            ax.add_patch(Rectangle((0, y - 0.4), (D["fim"] - D["inicio"]) / 1000, 0.8, color="#eeeeee", zorder=0))
            for g in D["genes"]:
                a_, b_ = (g["inicio"] - D["inicio"]) / 1000, (g["fim"] - D["inicio"]) / 1000
                if g["lugar"] == "cluster": colour = "#c0392b"
                else: colour = "#2e86c1" if homologue(g, others) else "#d0d0d0"
                p = min(0.3 * (b_ - a_), 0.8); h = 0.28
                pts = ([(a_, y - h), (b_ - p, y - h), (b_, y), (b_ - p, y + h), (a_, y + h)] if g["fita"] >= 0 else
                       [(b_, y - h), (a_ + p, y - h), (a_, y), (a_ + p, y + h), (b_, y + h)])
                ax.add_patch(Polygon(pts, closed=True, fc=colour, ec="black", lw=0.2))
            ax.text(-FLANK / 1000 - 1, y, f"{D['especie'].replace('Micromonospora', 'M.')} ({acc})",
                    fontsize=6, style="italic", va="center", ha="right")
            y -= 1
        y -= 0.4
    ax.set_ylim(y, 1); ax.set_xlim(-FLANK / 1000 - 0.5, None); ax.autoscale(axis="x")
    ax.set_yticks([]); ax.spines[["left", "top", "right"]].set_visible(False)
    ax.set_xlabel("kb from the start of the BGC (grey band = BGC)")
    ax.legend(handles=[Patch(color="#c0392b", label="BGC gene"), Patch(color="#2e86c1", label="Flanking gene with homologue in another genome"),
                       Patch(color="#d0d0d0", label="Flanking gene without homologue")],
              loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=6.5, frameon=False)
    for ext in ("png", "pdf"):                      # quick overview; the publication figures come from the notebook
        fig.savefig(os.path.join(OUTPUT, f"FigS_synteny_biotech_bgcs.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)

# %% 6) clinker per compound (interactive comparison)
for folder in sorted(glob.glob(os.path.join(OUTPUT, "*/"))):
    gbks = glob.glob(os.path.join(folder, "*.gbk"))
    if len(gbks) < 2: continue
    session, html = os.path.join(folder, "clinker_session.json"), os.path.join(folder, "clinker.html")
    if os.path.exists(session) and os.path.exists(html):
        try:
            current = len(json.load(open(session))["clusters"]) == len(gbks) and \
                    os.path.getmtime(session) > max(os.path.getmtime(g) for g in gbks)
        except Exception:
            current = False
        if current:
            print(f"clinker up to date, skipped: {os.path.basename(folder.rstrip('/'))}"); continue
    for old in (html, session):                    # a session left by an earlier run would accumulate clusters
        if os.path.exists(old): os.remove(old)
    try:
        subprocess.run(["clinker", *gbks, "-p", os.path.join(folder, "clinker.html"),
                        "-s", os.path.join(folder, "clinker_session.json")], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except Exception as e:
        print(f"clinker failed in {folder}: {e}")
print("\nSaved to", OUTPUT, "\nNext: scripts/25_synteny_summary.py (class summary) and notebooks/fig_synteny.ipynb (Fig. 6, Fig. S8)")

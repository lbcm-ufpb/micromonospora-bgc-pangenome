# =============================================================================
# Bioactivity of known chemistry vs chromosomal position and prevalence
#   Extends script 20 to every compound detected by KnownClusterBlast (1st and 2nd hit >= 70%), annotated with MIBiG activities.
#   Compounds with inhibitory activity are the compounds of biotechnological interest (summary in section 6).
#   Question: is inhibitory chemistry concentrated in the terminal half of the chromosome and physiological chemistry in the core?
#   Activity terms are mapped a priori (INHIBITORY / PHYSIOLOGICAL below); a region takes the class of its highest-priority
#   compound (inhibitory > physiological > other bioactivity > none). Network-core BGCs (C1-C9) form their own group.
#   Tests: within-genome mean difference in position with permuted labels (as in script 17); prevalence by class, descriptive.
# Inputs: 05_BGCs/regioes_antismash_mibig.tsv, 09_Chromosome/bgcs_posicao_oriC.tsv,
#         04_Quality/tabela_mestre_genomas.tsv, MIBiG JSON files
#         11_KnownChemistry/compostos_mibig_detectados.tsv (script 20)
# Outputs: 11_KnownChemistry/bioatividade_*.tsv, compostos_inibitorios.tsv and FigS_bioactivity_position (PNG/PDF)
# =============================================================================

# %% 1) Settings and MIBiG download
import os, glob, json, tarfile, subprocess, urllib.request
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
    MIBIG_DIR = "/content/mibig_json"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")
    MIBIG_DIR = os.environ.get("MIBIG_DIR", "mibig_json")      # expects v4/ (or v3/) inside

OUTPUT = os.path.join(PROJECT, "11_KnownChemistry"); os.makedirs(OUTPUT, exist_ok=True)
THRESHOLD = 70                       # KnownClusterBlast similarity (%) for detection, as in script 20
N_PERM, SEED = 9999, 0
MIBIG_URL = "https://dl.secondarymetabolites.org/mibig/mibig_json_4.0.tar.gz"
MIBIG_GIT = "https://github.com/mibig-secmet/mibig-json.git"   # MIBiG 3.x, fallback only
MIBIG_DRIVE = os.path.join(PROJECT, "db", "mibig_json_4.0.tar.gz")   # kept on Drive after the first download

def _extract(file, dest):
    os.makedirs(dest, exist_ok=True)
    with tarfile.open(file) as t:
        try:
            t.extractall(dest, filter="data")
        except TypeError:              # Python < 3.12
            t.extractall(dest)

def download_mibig():
    """Returns (folder, version). MIBiG 4.0 JSON (same release as the antiSMASH 8 database), taken from Drive
    (db/mibig_json_4.0.tar.gz) or downloaded and saved there; the 3.x GitHub copy is a last resort only."""
    v4, v3 = os.path.join(MIBIG_DIR, "v4"), os.path.join(MIBIG_DIR, "v3")
    has_ = lambda d: bool(glob.glob(os.path.join(d, "**", "BGC*.json"), recursive=True))
    if has_(v4): return v4, "4.0"
    if os.path.exists(MIBIG_DRIVE):
        _extract(MIBIG_DRIVE, v4); print("MIBiG 4.0 JSON extracted from Drive:", MIBIG_DRIVE); return v4, "4.0"
    try:
        os.makedirs(os.path.dirname(MIBIG_DRIVE), exist_ok=True)
        urllib.request.urlretrieve(MIBIG_URL, MIBIG_DRIVE)
        _extract(MIBIG_DRIVE, v4); print("MIBiG 4.0 JSON downloaded and saved to Drive:", MIBIG_DRIVE)
        return v4, "4.0"
    except Exception as e:
        if os.path.exists(MIBIG_DRIVE): os.remove(MIBIG_DRIVE)
        print("\n" + "!" * 100 + f"\nMIBiG 4.0 download failed ({e}).\nUsing the MIBiG 3.x copy on GitHub: results are "
              "PROVISIONAL. For the final analysis, download mibig_json_4.0.tar.gz from\n" + MIBIG_URL +
              "\n(or https://mibig.secondarymetabolites.org/download) and put it on Drive as " + MIBIG_DRIVE +
              "\n" + "!" * 100 + "\n")
        if not has_(v3):
            subprocess.run(["git", "clone", "-q", "--depth", "1", MIBIG_GIT, v3], check=True)
        return v3, "3.x"

MIBIG_USED, MIBIG_VERSION = download_mibig()
print("MIBiG version used:", MIBIG_VERSION)

# %% 2) Activities per compound (reads the MIBiG 4.0 and 3.x schemas)
def _term(x):
    """Activity term from a string or from a (possibly nested) dict, e.g. {"name": {"activity": "antibacterial"}}."""
    if isinstance(x, str):
        return x
    if isinstance(x, dict):
        for k in ("activity", "name", "term", "value"):
            if k in x:
                t = _term(x[k])
                if t:
                    return t
    return None

def compound_activities(c):
    """Activity terms of one compound entry (MIBiG 4.0 or 3.x); skips activities flagged as not observed."""
    terms = []
    for key in ("bioactivities", "chem_acts", "activities", "activity"):
        for a in c.get(key, []) or []:
            if isinstance(a, dict) and a.get("observed") is False:
                continue
            t = _term(a)
            if t:
                terms.append(t.strip().lower())
    return terms

activities_by_name, inputs = {}, 0
for f in glob.glob(os.path.join(MIBIG_USED, "**", "BGC*.json"), recursive=True):
    try:
        d = json.load(open(f))
    except Exception:
        continue
    inputs += 1
    cl = d.get("cluster", d)                        # 3.x: {"cluster": {...}}; 4.0: top level
    for c in cl.get("compounds", []) or []:
        name_ = c.get("name") or c.get("compound")
        if name_:
            activities_by_name.setdefault(str(name_).strip().lower(), set()).update(compound_activities(c))
print(f"MIBiG entries read: {inputs} | compound names: {len(activities_by_name)} | "
      f"with at least one activity: {sum(bool(v) for v in activities_by_name.values())}")

# Activity term -> class, defined a priori. Terms not listed are reported at the end of the script.
INHIBITORY = {   # inhibitory activity terms -> subclass
    "antibacterial": "antibacterial", "antibacterial (gram-positive)": "antibacterial", "antibiotic": "antibacterial",
    "antimicrobial": "antibacterial", "antimycobacterial": "antibacterial",
    "anti-gram-positive": "antibacterial", "anti-gram-negative": "antibacterial",
    "antifungal": "antifungal", "antioomycete": "antifungal",
    "cytotoxic": "cytotoxic", "antitumor": "cytotoxic", "antitumour": "cytotoxic", "anticancer": "cytotoxic",
    "antineoplastic": "cytotoxic", "antiproliferative": "cytotoxic", "antitubulin": "cytotoxic",
    "dna-interfering": "cytotoxic",
    "antiviral": "other inhibitory", "antiprotozoal": "other inhibitory", "antimalarial": "other inhibitory",
    "antiplasmodial": "other inhibitory", "antiparasidal": "other inhibitory", "antiparasitic": "other inhibitory",
    "anthelmintic": "other inhibitory", "anticoccidial": "other inhibitory", "insecticidal": "other inhibitory",
    "phytotoxic": "other inhibitory", "herbicidal": "other inhibitory", "neurotoxic": "other inhibitory",
    "toxic": "other inhibitory", "antialgal": "other inhibitory", "ionophore": "other inhibitory",
    "vesicant": "other inhibitory", "irritant": "other inhibitory", "virulence factor": "other inhibitory",
}
PHYSIOLOGICAL = {"siderophore", "metallophore", "surfactant", "signalling", "signaling", "biofilm", "pigment",
               "uv protective", "morphogen", "cell envelope", "exopolysaccharide", "emulsifier", "osmolytic",
               "osmolyte", "cold stress", "carbon storage", "adhesion", "swarming motility", "regulatory",
               "inducer", "odorous metabolite", "flavor", "cell differentiation", "antioxidant",
               "radical scavenging", "extracelluar capsule", "extracellular capsule", "nitrogen reduction",
               "denitrificative"}
# "inhibitor", "immunosuppressive", "immunomodulatory", "neuroprotective", "antiinflammatory", "other":
# bioactive but without a clear ecological role -> "other bioactivity" (not used in the main contrast)

def classify(compounds_str):
    """Compound string of a KnownClusterBlast hit (names separated by '/') -> (class, set of subclasses, terms)."""
    terms = set()
    for n in str(compounds_str).split("/"):
        terms |= activities_by_name.get(n.strip().lower(), set())
    sub = {INHIBITORY[t] for t in terms if t in INHIBITORY}
    if sub:
        return "inhibitory", sub, terms
    if terms & PHYSIOLOGICAL:
        return "physiological", set(), terms
    if terms:
        return "other bioactivity", set(), terms
    return "no annotated activity", set(), terms

def matches(df):
    """Detected compounds per region: first AND second KnownClusterBlast hits >= LIMIAR (same rule as script 20).
    antiSMASH often merges neighbouring BGCs into one region, so the second hit can be a second, real BGC."""
    hits = zip(df["kcb_composto"], df["kcb_similaridade"].fillna(0),
               df["kcb_2_composto"], df["kcb_2_similaridade"].fillna(0))
    return [list(dict.fromkeys(c for c, v in ((c1, v1), (c2, v2)) if v >= THRESHOLD and isinstance(c, str)))
            for c1, v1, c2, v2 in hits]

PRIORITY = ["inhibitory", "physiological", "other bioactivity", "no annotated activity"]
def region_class(compounds):
    """Region class from all its detected compounds: inhibitory > physiological > other > no annotated activity."""
    if not compounds: return "no known hit", []
    cl = [classify(c) for c in compounds]
    cls_name = min((x[0] for x in cl), key=PRIORITY.index)
    return cls_name, sorted(set().union(*(x[1] for x in cl)))

# %% 3) Compound level: activity class and prevalence across all genomes
master = pd.read_csv(os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv"), sep="\t")
reg = pd.read_csv(os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv"), sep="\t")
reg["compostos"] = matches(reg)
reg = reg.explode("compostos").rename(columns={"compostos": "composto"})
reg = reg[reg["composto"].notna()].merge(master[["accession", "especie_trabalho"]], on="accession")
n_species_total_all = master["especie_trabalho"].nunique()

comp = reg.groupby("composto").agg(genomas=("accession", "nunique"), especies=("especie_trabalho", "nunique"))
cls = {c: classify(c) for c in comp.index}
comp["classe"] = [cls[c][0] for c in comp.index]
for i, col in ((1, "subclasses"), (2, "atividades_mibig")):
    comp[col] = ["; ".join(sorted(cls[c][i])) for c in comp.index]
comp["frac_especies"] = comp["especies"] / n_species_total_all

# %% 4) BGC level in closed genomes: groups and positions
pos = pd.read_csv(os.path.join(PROJECT, "09_Chromosome", "bgcs_posicao_oriC.tsv"), sep="\t")
pos["compostos"] = matches(pos)
cr = [region_class(l) for l in pos["compostos"]]
pos["classe"], pos["subclasses"] = [x[0] for x in cr], [x[1] for x in cr]
pos["composto"] = [" + ".join(l) if l else None for l in pos["compostos"]]       # label for the summaries
core = pos["componente_nucleo"].notna()
pos["grupo_bio"] = np.where(core, "network core (C1-C9)", pos["classe"])

pc = pos[~core].explode("compostos").dropna(subset=["compostos"])
med_comp = pc.groupby("compostos").agg(bgcs_fechados=("pos_rel", "size"), pos_rel_mediana=("pos_rel", "median"))
comp = comp.join(med_comp)
comp.sort_values(["classe", "especies"], ascending=[True, False]).to_csv(
    os.path.join(OUTPUT, "bioatividade_compostos.tsv"), sep="\t")

print(f"\n=== Compounds detected (KnownClusterBlast 1st and 2nd hits >= {THRESHOLD}%, as in script 20): {len(comp)} ===")
print(comp.groupby("classe").agg(compostos=("especies", "size"),
                                 especies_mediana=("especies", "median"),
                                 em_ate_5_especies=("especies", lambda s: (s <= 5).mean()),
                                 com_posicao=("pos_rel_mediana", "count"),
                                 pos_mediana_dos_compostos=("pos_rel_mediana", "median")).round(2).to_string())
print("\nBGCs in closed genomes by group (position 0 = oriC, 1 = terminus):")
print(pos.groupby("grupo_bio")["pos_rel"].agg(BGCs="size", mediana="median", media="mean",
                                              metade_terminal=lambda v: (v > 0.5).mean()).round(3).to_string())

print("\nMost frequent compounds behind each group (non-core BGCs in closed genomes):")
for g in ["physiological", "inhibitory", "no annotated activity"]:
    top = pos.loc[pos["grupo_bio"] == g, "composto"].value_counts().head(5)
    print(f"  {g}: " + "; ".join(f"{str(c)[:40]} ({n})" for c, n in top.items()))
print("Known compounds inside the network core:",
      "; ".join(f"{str(c)[:40]} ({n})" for c, n in pos.loc[core, "composto"].value_counts().head(5).items()))

# %% 5) Tests: within-genome differences in position (labels permuted within genomes)
rng = np.random.default_rng(SEED)
def within_genome_diff(df, a, b, col="grupo_bio"):
    blocks = [(x["pos_rel"].to_numpy(), (x[col] == b).to_numpy())
              for _, x in df[df[col].isin([a, b])].groupby("accession") if x[col].nunique() == 2]
    if not blocks:
        return 0, np.nan, np.nan
    stat = lambda bl: np.mean([v[m].mean() - v[~m].mean() for v, m in bl])
    obs = stat(blocks)
    null_ = np.array([stat([(v, rng.permutation(m)) for v, m in blocks]) for _ in range(N_PERM)])
    return len(blocks), obs, (1 + (np.abs(null_) >= abs(obs)).sum()) / (N_PERM + 1)

comparisons = [("physiological", "inhibitory"),
               ("network core (C1-C9)", "inhibitory"),
               ("network core (C1-C9)", "physiological"),
               ("no known hit", "inhibitory"),
               ("network core (C1-C9)", "no known hit")]
tests = []
print("\n=== Within-genome differences in position (b − a; positive = b closer to the terminus) ===")
for a, b in comparisons:
    n, d, p = within_genome_diff(pos, a, b)
    tests.append({"comparacao": f"{b} − {a}", "genomas": n, "diferenca_media_pos_rel": d, "p_perm": p})
    print(f"  {b} − {a}: {d:+.3f} ({n} genomes), p = {p:.4f}" if n else f"  {b} − {a}: no genome with both groups")

# inhibitory subclasses (a BGC may belong to more than one) vs. the network core
SUBCLASSES = ["antibacterial", "antifungal", "cytotoxic", "other inhibitory"]
core_pos = pos[core]                                                      # same rows as grupo_bio == core
sub_long = pos[pos["grupo_bio"] == "inhibitory"].explode("subclasses")      # non-core BGCs only
for s in SUBCLASSES:
    x = pd.concat([core_pos.assign(g="core"), sub_long[sub_long["subclasses"] == s].assign(g=s)])
    n, d, p = within_genome_diff(x, "core", s, col="g")
    tests.append({"comparacao": f"{s} − network core", "genomas": n, "diferenca_media_pos_rel": d, "p_perm": p})
    print(f"  {s} − network core: {d:+.3f} ({n} genomes), p = {p:.4f}" if n else f"  {s}: too few BGCs")

# prevalence by class: descriptive only (few physiological compounds, many ties, compounds not independent)
print("\nSpecies per compound by class (descriptive):")
print(comp.groupby("classe")["especies"].agg(compostos="size", mediana="median",
      em_ate_5_especies=lambda v: (v <= 5).mean(), maximo="max").round(2).to_string())
pd.DataFrame(tests).to_csv(os.path.join(OUTPUT, "bioatividade_testes_posicao.tsv"), sep="\t", index=False)

unmapped = sorted(set().union(*(x[2] for x in cls.values())) - set(INHIBITORY) - PHYSIOLOGICAL)
print("\nActivity terms not assigned to the inhibitory or physiological class:", unmapped or "none")

# %% 6) Supplementary figure
ORDER = ["network core (C1-C9)", "physiological", "inhibitory", "other bioactivity",
         "no annotated activity", "no known hit"]
LABEL = {"network core (C1-C9)": "Core\n(C1–C9)", "physiological": "Known\nphysiol.",
          "inhibitory": "Known\ninhib.", "other bioactivity": "Known\nother",
          "no annotated activity": "Known\nno activity", "no known hit": "No known\nhit"}
COLOUR = {"network core (C1-C9)": "#333333", "physiological": "#1b9e77", "inhibitory": "#d95f02",
       "other bioactivity": "#7570b3", "no annotated activity": "#a6a6a6", "no known hit": "#cfcfcf"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False})
fig, axs = plt.subplots(1, 3, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1.5, 1.05, 1], "wspace": 0.32})
rj = np.random.default_rng(1)

ax = axs[0]
groups = [g for g in ORDER if (pos["grupo_bio"] == g).any()]
for i, g in enumerate(groups):
    v = pos.loc[pos["grupo_bio"] == g, "pos_rel"]
    ax.scatter(i + rj.uniform(-0.25, 0.25, len(v)), v, s=4, color=COLOUR[g], alpha=0.5, lw=0)
    ax.boxplot([v], positions=[i], widths=0.5, showfliers=False, medianprops=dict(color="black", lw=1.4),
               boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
    ax.text(i, 1.04, f"{len(v):,}", ha="center", fontsize=6.3, color="#52514e")
ax.set_xticks(range(len(groups))); ax.set_xticklabels([LABEL[g] for g in groups], fontsize=6.8)
ax.set_ylim(0, 1.09); ax.axhline(0.5, color="#bdbdbd", lw=0.6, ls=":")
ax.set_ylabel("Distance from oriC (0 = oriC, 1 = terminus)")
ax.set_title("$\\bf{A}$   BGC position by known chemistry", loc="left", fontweight="normal", fontsize=9)

ax = axs[1]
subs = [s for s in SUBCLASSES if (sub_long["subclasses"] == s).any()]
content = [core_pos["pos_rel"]] + [sub_long.loc[sub_long["subclasses"] == s, "pos_rel"] for s in subs]
SHORT = {"antibacterial": "Anti-\nbacterial", "antifungal": "Anti-\nfungal", "cytotoxic": "Cyto-\ntoxic",
         "other inhibitory": "Other\ninhib."}
names_ = ["Core\n(C1–C9)"] + [SHORT[s] for s in subs]
for i, v in enumerate(content):
    ax.scatter(i + rj.uniform(-0.22, 0.22, len(v)), v, s=4, color="#333333" if i == 0 else "#d95f02", alpha=0.5, lw=0)
    ax.hlines(np.median(v) if len(v) else np.nan, i - 0.3, i + 0.3, color="black", lw=1.4)
    ax.text(i, 1.04, f"{len(v):,}", ha="center", fontsize=6.3, color="#52514e")
ax.set_xticks(range(len(names_))); ax.set_xticklabels(names_, fontsize=6.8)
ax.set_ylim(0, 1.09); ax.axhline(0.5, color="#bdbdbd", lw=0.6, ls=":")
ax.set_title("$\\bf{B}$   BGC position by inhibitory activity", loc="left", fontweight="normal", fontsize=9)

ax = axs[2]
cl_prev = [c for c in ORDER[1:5] if (comp["classe"] == c).any()]
for i, c in enumerate(cl_prev):
    v = comp.loc[comp["classe"] == c, "especies"]
    ax.scatter(i + rj.uniform(-0.22, 0.22, len(v)), v, s=9, color=COLOUR[c], alpha=0.7, lw=0)
    ax.hlines(v.median(), i - 0.3, i + 0.3, color="black", lw=1.4)
    ax.text(i, n_species_total_all * 1.25, f"{len(v)}", ha="center", fontsize=6.5, color="#52514e")
ax.set_yscale("log"); ax.set_ylim(0.8, n_species_total_all * 1.6)
ax.set_xticks(range(len(cl_prev))); ax.set_xticklabels([LABEL[c] for c in cl_prev], fontsize=6.8)
ax.set_ylabel(f"Species carrying the BGC (of {n_species_total_all})")
ax.set_title("$\\bf{C}$   Prevalence of known compounds", loc="left", fontweight="normal", fontsize=9)

print(f"Figure note for the legend: KnownClusterBlast first and second hits >= {THRESHOLD}%; activities from MIBiG {MIBIG_VERSION}.")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUTPUT, f"FigS_bioactivity_position.{ext}"), dpi=300, bbox_inches="tight")
plt.show()
print("\nSaved to 11_KnownChemistry: bioatividade_compostos.tsv, bioatividade_testes_posicao.tsv, "
      "FigS_bioactivity_position.png/.pdf")

# %% 6) Compounds with inhibitory activity (compounds of biotechnological interest)
det_arq = os.path.join(OUTPUT, "compostos_mibig_detectados.tsv")
if os.path.exists(det_arq):                       # GCF, phylogenetic signal and network-core membership (script 20)
    det = pd.read_csv(det_arq, sep="\t", index_col=0)
    extra = [c for c in ("gcfs", "gcf_n_especies_max", "sinal_gcf", "no_nucleo_da_rede") if c in det]
    comp = comp.join(det[extra])
inhibitory = comp[comp["classe"] == "inhibitory"].sort_values("especies", ascending=False)
inhibitory.to_csv(os.path.join(OUTPUT, "compostos_inibitorios.tsv"), sep="\t")
print(f"\n=== Compounds with inhibitory activity: {len(inhibitory)} of {len(comp)} detected ===")
print(f"Species per compound: median {inhibitory['especies'].median():.0f} (IQR {inhibitory['especies'].quantile(.25):.0f}-"
      f"{inhibitory['especies'].quantile(.75):.0f}), maximum {inhibitory['especies'].max()} of {n_species_total_all}")
print(f"In 1 species: {(inhibitory['especies'] == 1).sum()} | in <= 5 species: {(inhibitory['especies'] <= 5).sum()} | "
      f"in >= 2 species (synteny set, script 24): {(inhibitory['especies'] >= 2).sum()}")
print("Subclasses (a compound may have several):")
print(inhibitory["subclasses"].str.get_dummies(sep="; ").sum().to_string())
if "gcf_n_especies_max" in inhibitory:
    print(f"Compounds whose GCFs are restricted to <= 3 species: {(inhibitory['gcf_n_especies_max'] <= 3).sum()} "
          f"of {inhibitory['gcf_n_especies_max'].notna().sum()} with a GCF; in the network core: "
          f"{int(inhibitory['no_nucleo_da_rede'].sum())}")
    print("Phylogenetic pattern of the GCFs (compound level):"); print(inhibitory["sinal_gcf"].replace("", np.nan).dropna().value_counts().head(10).to_string())
pi = pos[(pos["grupo_bio"] == "inhibitory")]["pos_rel"]; pn_ = pos[core]["pos_rel"]
print(f"Closed genomes: BGCs of inhibitory compounds (non-core) median {pi.median():.2f} (n = {len(pi)}) "
      f"vs network core {pn_.median():.2f} (n = {len(pn_)})")

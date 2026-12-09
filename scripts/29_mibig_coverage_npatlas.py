# =============================================================================
# How much of the described chemistry of the genus can a similarity-based search recover?
#   Three-step funnel, from the literature to our genomes:
#     1) compounds attributed to Micromonospora, Salinispora or Verrucosispora in the NP Atlas;
#     2) of those, how many have a characterised BGC in MIBiG (NP Atlas "mibig_ids" field);
#     3) of those, how many were detected in our genomes by KnownClusterBlast (script 20).
#   Step 2 is the ceiling of any similarity-based detection: a compound without a reference BGC
#   cannot be matched, however many genomes are analysed. Step 3 is what we actually recovered.
#   Compound names are also matched the other way round (detected name -> NP Atlas), so that
#   compounds detected here but attributed to other genera in the NP Atlas are reported separately.
# Inputs : 11_KnownChemistry/NPAtlas_download.tsv (cached by script 21),
#          11_KnownChemistry/compostos_mibig_detectados.tsv (script 20)
# Output : 11_KnownChemistry/cobertura_mibig_npatlas.tsv (+ numbers printed for the text)
# =============================================================================

# %% 1) Settings and NP Atlas
import os, re
import pandas as pd

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")

OUTPUT = os.path.join(PROJECT, "11_KnownChemistry")
GENERA = ["Micromonospora", "Salinispora", "Verrucosispora"]      # Verrucosispora is a synonym of
# Micromonospora under the ICNP; Salinispora is a valid genus that GTDB places within Micromonospora

npa_file = os.path.join(OUTPUT, "NPAtlas_download.tsv")
assert os.path.exists(npa_file), f"run script 21 first (it caches the NP Atlas at {npa_file})"
npa = pd.read_csv(npa_file, sep="\t", low_memory=False)

def column(*cands):
    low = {c.lower(): c for c in npa.columns}
    for c in cands:
        if c in low: return low[c]
    raise KeyError(f"none of these columns in the NP Atlas: {cands}")
C_ID, C_NAME = column("npaid", "npa_id"), column("compound_names", "compound_name", "name")
C_GENUS, C_MIB = column("genus", "origin_genus"), column("mibig_ids", "mibig_id", "mibig")

npa["tem_mibig"] = npa[C_MIB].fillna("").astype(str).str.contains("BGC")
ours = npa[npa[C_GENUS].isin(GENERA)].copy()
print(f"NP Atlas: {npa[C_ID].nunique()} compounds in total, {npa['tem_mibig'].sum()} with a BGC in MIBiG "
      f"({npa['tem_mibig'].mean():.1%})")

# %% 2) Step 1 and 2: described compounds of the genus and how many have a reference BGC
by_genus = ours.groupby(C_GENUS).agg(compostos=(C_ID, "nunique"), com_BGC_MIBiG=("tem_mibig", "sum"))
by_genus.loc["Total"] = [ours[C_ID].nunique(), int(ours["tem_mibig"].sum())]
by_genus = by_genus.astype(int)
by_genus["fracao"] = (by_genus["com_BGC_MIBiG"] / by_genus["compostos"]).round(3)
print("\n=== Steps 1-2: described chemistry of the genus and reference BGCs ===")
print(by_genus.to_string())

# %% 3) Step 3: of the compounds with a reference BGC, how many did we detect?
def normalise(s):                                   # names differ in case, punctuation and Greek letters
    s = str(s).lower().strip()
    for a, b in [("α", "alpha"), ("β", "beta"), ("γ", "gamma"), ("δ", "delta"), ("ε", "epsilon"), ("ω", "omega")]:
        s = s.replace(a, b)
    return re.sub(r"[^a-z0-9]", "", s)

# an NP Atlas entry can list several synonyms in one field
npa_names = {}                                      # normalised name -> (NPAID, has MIBiG)
for _, r in ours.iterrows():
    for name_ in str(r[C_NAME]).split("|"):
        if name_.strip(): npa_names.setdefault(normalise(name_), (r[C_ID], bool(r["tem_mibig"])))

det_file = os.path.join(OUTPUT, "compostos_mibig_detectados.tsv")
assert os.path.exists(det_file), f"run script 20 first ({det_file})"
det = pd.read_csv(det_file, sep="\t")
def parts(name_):            # a MIBiG entry lists every name of the compound family in one field
    return [p for p in re.split(r"[/|]", str(name_)) if p.strip()]

det["npaids"] = det["kcb_composto"].map(
    lambda n: sorted({npa_names[k][0] for k in map(normalise, parts(n)) if k in npa_names}))
det["no_npatlas"] = det["npaids"].map(lambda v: ";".join(v) if v else None)
print(f"\n=== Step 3: compounds detected in our genomes (script 20) ===")
print(f"Detected MIBiG compounds: {len(det)} | attributed to the genus in the NP Atlas: "
      f"{det['no_npatlas'].notna().sum()} | attributed to other genera or absent from the NP Atlas: "
      f"{det['no_npatlas'].isna().sum()}")

detected_ids = {i for v in det["npaids"] for i in v}
with_ref = ours[ours["tem_mibig"]]
n_det_ref = with_ref[C_ID].isin(detected_ids).sum()
print(f"Of the {len(with_ref)} genus compounds with a reference BGC, {n_det_ref} were detected "
      f"({n_det_ref / max(1, len(with_ref)):.1%})")

# %% 4) Funnel table and the sentence for the manuscript
n1, n2 = ours[C_ID].nunique(), int(ours["tem_mibig"].sum())
funnel = pd.DataFrame([
    {"Step": "Compounds attributed to the genus (NP Atlas)", "Compounds": n1, "Fraction of step 1": 1.0},
    {"Step": "With a characterised BGC in MIBiG", "Compounds": n2, "Fraction of step 1": round(n2 / n1, 3)},
    {"Step": "Detected in our genomes (KnownClusterBlast)", "Compounds": int(n_det_ref),
     "Fraction of step 1": round(n_det_ref / n1, 3)}])
funnel.to_csv(os.path.join(OUTPUT, "cobertura_mibig_npatlas.tsv"), sep="\t", index=False)
print("\n=== Funnel ===")
print(funnel.to_string(index=False))
print(f"\nFor the manuscript: of the {n1} compounds attributed to Micromonospora, Salinispora and "
      f"Verrucosispora in the Natural Products Atlas, only {n2} ({n2 / n1:.0%}) have a characterised BGC in "
      f"MIBiG, which bounds what any similarity-based detection can recover.")
print("Caveat for the text: NP Atlas MIBiG links and compound-name matching are incomplete, "
      "so these counts are approximate (and the ceiling is, if anything, optimistic).")

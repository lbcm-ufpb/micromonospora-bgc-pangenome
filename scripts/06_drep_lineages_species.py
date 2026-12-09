# =============================================================================
# dRep v4 (skani) on the high-quality Micromonospora genomes; no genome is discarded
#   - 99.5% ANI clusters -> lineages (representative + weight 1/n)
#   - 95% ANI clusters   -> provisional species for genomes without a GTDB species
# Input : 00_Dataset/micromonospora_HQ_fasta_dataset.zip
# Output: 01_dRep/ (drep_micromonospora_genomas.tsv, drep_micromonospora_resultados.xlsx,
#         representantes_99.5.txt, representatives zip, dRep data tables/figures)
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Installation (dRep 4.0.0 + skani)  ~1-2 min
!pip install -q drep==4.0.0
# The analysis used skani v0.3.1 (check the version printed below; replace 'latest' by that release to reproduce exactly)
!wget -q https://github.com/bluenote-1577/skani/releases/download/latest/skani -O /usr/local/bin/skani
!chmod +x /usr/local/bin/skani
!skani --version
!dRep check_dependencies

# %% 2) Mount Drive and configure
from google.colab import drive
drive.mount('/content/drive')

import os, glob, shutil, zipfile, subprocess
import pandas as pd

PROJECT   = "/content/drive/MyDrive/micromonospora_genome_mining"
ZIP_FILTERED    = os.path.join(PROJECT, "00_Dataset", "micromonospora_HQ_fasta_dataset.zip")
DRIVE_OUTPUT = os.path.join(PROJECT, "01_dRep")

ANI_STRAIN    = 0.995   # near-clonal lineages (dereplication)
ANI_SPECIES = 0.95    # species clusters
CPUS        = os.cpu_count()

WORK    = "/content/drep_work"
GENOMES = os.path.join(WORK, "genomas")
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(GENOMES); os.makedirs(DRIVE_OUTPUT, exist_ok=True)

# %% 3) Unzip the genomes and prepare the quality table (CheckM2)
with zipfile.ZipFile(ZIP_FILTERED) as z:
    for m in z.namelist():
        name_ = os.path.basename(m)
        if name_.endswith(".fasta"):
            with z.open(m) as fi, open(os.path.join(GENOMES, name_), "wb") as fo:
                shutil.copyfileobj(fi, fo)
        elif name_ == "genomas_selecionados.tsv":
            with z.open(m) as fi:
                meta = pd.read_csv(fi, sep="\t")

fastas = sorted(glob.glob(os.path.join(GENOMES, "*.fasta")))
print(f"Genomes: {len(fastas)} | rows in the metadata table: {len(meta)}")

items_ = os.path.join(WORK, "lista_genomas.txt")
with open(items_, "w") as f:
    f.write("\n".join(fastas) + "\n")

ginfo = pd.DataFrame({
    "genome": meta["accession"] + ".fasta",
    "completeness": meta["Completeness"],
    "contamination": meta["Contamination"],
})
ginfo_csv = os.path.join(WORK, "genomeInfo_checkm2.csv")
ginfo.to_csv(ginfo_csv, index=False)

def run_(cmd):
    print("$", " ".join(cmd))
    r = subprocess.run(cmd)
    if r.returncode != 0:
        raise RuntimeError("dRep failed - see the message above and the log in <folder>/log/")

# %% 4) dRep dereplicate at 99.5% ANI
DIR_995 = os.path.join(WORK, "drep_995")
run_(["dRep", "dereplicate", DIR_995,
       "-g", items_,
       "--genomeInfo", ginfo_csv,
       "-comp", "90", "-con", "5",          # same criteria as script 5 (nothing removed)
       "-pa", "0.90",
       "-sa", str(ANI_STRAIN),
       "-p", str(CPUS)])
shutil.copytree(os.path.join(DIR_995, "data_tables"),
                os.path.join(DRIVE_OUTPUT, "drep_995_data_tables"), dirs_exist_ok=True)
shutil.copytree(os.path.join(DIR_995, "figures"),
                os.path.join(DRIVE_OUTPUT, "drep_995_figures"), dirs_exist_ok=True)

# %% 5) dRep compare at 95% ANI (species clusters, no representative chosen)
DIR_95 = os.path.join(WORK, "drep_95")
run_(["dRep", "compare", DIR_95,
       "-g", items_,
       "-pa", "0.90",
       "-sa", str(ANI_SPECIES),
       "-p", str(CPUS)])
shutil.copytree(os.path.join(DIR_95, "data_tables"),
                os.path.join(DRIVE_OUTPUT, "drep_95_data_tables"), dirs_exist_ok=True)

# %% 6) Final table: one genome per row, none discarded
c995 = pd.read_csv(os.path.join(DIR_995, "data_tables", "Cdb.csv"))
w995 = pd.read_csv(os.path.join(DIR_995, "data_tables", "Wdb.csv"))
c95  = pd.read_csv(os.path.join(DIR_95,  "data_tables", "Cdb.csv"))

c995 = c995[["genome", "secondary_cluster"]].rename(columns={"secondary_cluster": "cluster_99.5"})
rep  = w995[["genome", "cluster"]].rename(columns={"genome": "representante_99.5",
                                                   "cluster": "cluster_99.5"})
c95  = c95[["genome", "secondary_cluster"]].rename(columns={"secondary_cluster": "cluster_95"})

tab = c995.merge(rep, on="cluster_99.5", how="left").merge(c95, on="genome", how="left")
tab["accession"] = tab["genome"].str.replace(".fasta", "", regex=False)
tab["representante_99.5"] = tab["representante_99.5"].str.replace(".fasta", "", regex=False)
tab["eh_representante"] = tab["accession"] == tab["representante_99.5"]
tab["tamanho_cluster_99.5"] = tab.groupby("cluster_99.5")["accession"].transform("size")
tab["peso"] = 1 / tab["tamanho_cluster_99.5"]     # each lineage sums to 1

tab = meta.merge(tab.drop(columns="genome"), on="accession", how="left")

# Working species: GTDB species; if empty, provisional species from the 95% cluster
def no_species(t):
    return t["especie_gtdb"].isna() | (t["especie_gtdb"].astype(str).str.strip() == "")
no_sp = no_species(tab)
tab["especie_trabalho"] = tab["especie_gtdb"]
tab.loc[no_sp, "especie_trabalho"] = "Micromonospora sp. [ANI95_" + tab.loc[no_sp, "cluster_95"].astype(str) + "]"

start_cols = ["accession", "especie_gtdb", "especie_trabalho", "cluster_95", "cluster_99.5",
               "representante_99.5", "eh_representante", "tamanho_cluster_99.5", "peso"]
tab = tab[start_cols + [c for c in tab.columns if c not in start_cols]].sort_values(
    ["especie_trabalho", "cluster_99.5", "accession"]).reset_index(drop=True)
no_sp = no_species(tab)   # recomputed: index changed

missing_now = tab["cluster_99.5"].isna().sum()
assert missing_now == 0, f"{missing_now} genomes without a cluster - check the dRep log."
assert abs(tab["peso"].sum() - tab["cluster_99.5"].nunique()) < 1e-6

summary = (tab.groupby("especie_trabalho")
             .agg(n_genomas=("accession", "size"),
                  n_linhagens_99_5=("cluster_99.5", "nunique"),
                  clusters_95=("cluster_95", lambda s: ", ".join(map(str, sorted(s.unique())))))
             .sort_values("n_genomas", ascending=False).reset_index())

# GTDB species split across more than one 95% cluster (or clusters with several species)
sp_x_95 = tab[~no_sp].groupby("especie_gtdb")["cluster_95"].nunique()
c95_x_sp = tab[~no_sp].groupby("cluster_95")["especie_gtdb"].nunique()

print("\n================ SUMMARY ================")
print(f"Genomes: {len(tab)}")
print(f"Lineages (99.5% clusters): {tab['cluster_99.5'].nunique()}")
print(f"Species clusters (95%): {tab['cluster_95'].nunique()}")
print(f"GTDB species: {tab.loc[~no_sp, 'especie_gtdb'].nunique()} | "
      f"genomes without GTDB species: {no_sp.sum()} -> "
      f"{tab.loc[no_sp, 'cluster_95'].nunique()} provisional species")
print(f"GTDB species split across >1 95% cluster: {(sp_x_95 > 1).sum()}")
print(f"95% clusters with >1 GTDB species: {(c95_x_sp > 1).sum()}")
print("\nSpecies with the most genomes:")
print(summary.head(10).to_string(index=False))

# %% 7) Save to Drive
xlsx = os.path.join(DRIVE_OUTPUT, "drep_micromonospora_resultados.xlsx")
with pd.ExcelWriter(xlsx) as w:
    tab.to_excel(w, sheet_name="genomas", index=False)
    summary.to_excel(w, sheet_name="resumo_por_especie", index=False)
tab.to_csv(os.path.join(DRIVE_OUTPUT, "drep_micromonospora_genomas.tsv"), sep="\t", index=False)

reps = tab.loc[tab["eh_representante"], "accession"].sort_values()
reps.to_csv(os.path.join(DRIVE_OUTPUT, "representantes_99.5.txt"), index=False, header=False)

d = os.path.join(WORK, "micromonospora_representantes_995")   # zip with the 99.5% representatives
os.makedirs(d, exist_ok=True)
for a in reps:
    shutil.copy(os.path.join(GENOMES, a + ".fasta"), d)
shutil.copy(shutil.make_archive(d, "zip", root_dir=WORK, base_dir=os.path.basename(d)), DRIVE_OUTPUT)

print(f"\nDone! Results in: {DRIVE_OUTPUT}")

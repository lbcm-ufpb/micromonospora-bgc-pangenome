# =============================================================================
# Keep GTDB g__Micromonospora genomes with CheckM2 completeness >= 90% and
# contamination <= 5%.
# Inputs : 00_Dataset/micromonosporaceae_fasta_dataset.zip + CheckM2 and GTDB-Tk tables (uploaded)
# Output : 00_Dataset/micromonospora_HQ_fasta_dataset.zip
#          (FASTAs + genomas_selecionados.tsv + genomas_reprovados_qualidade.tsv)
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Mount Drive and upload the CheckM2 and GTDB-Tk tables
from google.colab import drive, files
drive.mount('/content/drive')

print("Select the CheckM2 and GTDB-Tk files (you can select both at once).")
uploaded = files.upload()

# %% 2) Settings
import os, re, zipfile, shutil
import pandas as pd

BASE_DIR   = "/content/drive/MyDrive/micromonospora_genome_mining/00_Dataset"
ZIP_FASTA  = os.path.join(BASE_DIR, "micromonosporaceae_fasta_dataset.zip")
OUTPUT_NAME = "micromonospora_HQ_fasta_dataset"

GENERA = ["Micromonospora"]   # GTDB genera kept (exact name after "g__"; suffixed genera excluded)

MIN_COMPLETENESS  = 90.0   # >=
MAX_CONTAMINATION = 5.0    # <=

WORK_DIR  = "/content/work_filtro"
OUTPUT_DIR = os.path.join(WORK_DIR, OUTPUT_NAME)
shutil.rmtree(WORK_DIR, ignore_errors=True)
os.makedirs(OUTPUT_DIR)

ACC_RE = re.compile(r"GC[AF]_\d{9}\.\d+")
def acc(name_):
    m = ACC_RE.search(str(name_))
    return m.group(0) if m else None

# %% 3) Read the tables (identified automatically by their columns)
gtdb = ck = None
for name_ in uploaded:
    cab = pd.read_csv(name_, sep="\t", nrows=0).columns
    if "user_genome" in cab:
        gtdb = pd.read_csv(name_, sep="\t")
    elif "Completeness" in cab and "Contamination" in cab:
        ck = pd.read_csv(name_, sep="\t")
assert gtdb is not None and ck is not None, "Upload both tables: GTDB-Tk and CheckM2."

gtdb["accession"] = gtdb["user_genome"].map(acc)
gtdb["genero_gtdb"] = gtdb["classification"].str.extract(r"g__([^;]*)")[0]
gtdb["especie_gtdb"] = gtdb["classification"].str.extract(r"s__([^;]*)")[0]
ck["accession"] = ck["Name"].map(acc)

tab = gtdb[["accession", "genero_gtdb", "especie_gtdb", "classification"]].merge(
    ck.drop(columns=["Name"]), on="accession", how="inner")
print(f"Genomes with GTDB-Tk and CheckM2: {len(tab)}")

# %% 4) Filters
is_genus = tab["genero_gtdb"].isin(GENERA)
passes_qc   = (tab["Completeness"] >= MIN_COMPLETENESS) & (tab["Contamination"] <= MAX_CONTAMINATION)

tab["status"] = "outro gênero"
tab.loc[is_genus & ~passes_qc, "status"] = "reprovado na qualidade"
tab.loc[is_genus & passes_qc, "status"] = "selecionado"

sel = tab[tab["status"] == "selecionado"].sort_values("accession")
failed = tab[tab["status"] == "reprovado na qualidade"].sort_values("accession")

print(f"\nGenera kept: {GENERA}")
print(f"Genomes of these genera: {is_genus.sum()}")
print(f"  failed (Completeness < {MIN_COMPLETENESS}): {(is_genus & (tab['Completeness'] < MIN_COMPLETENESS)).sum()}")
print(f"  failed (Contamination > {MAX_CONTAMINATION}): {(is_genus & (tab['Contamination'] > MAX_CONTAMINATION)).sum()}")
print(f"  SELECTED: {len(sel)}")

others = tab.loc[tab["genero_gtdb"].str.contains("Micromonospora", na=False) & ~is_genus, "genero_gtdb"]
if len(others):
    print("\nNote: these GTDB genera have 'Micromonospora' in the name and were NOT included:")
    print(others.value_counts().to_string())

# %% 5) Extract the selected FASTAs from the zip
selected = set(sel["accession"])
found = set()
with zipfile.ZipFile(ZIP_FASTA) as z:
    for member in z.namelist():
        a = acc(os.path.basename(member))
        if a in selected and member.lower().endswith((".fasta", ".fna", ".fa")):
            with z.open(member) as fi, open(os.path.join(OUTPUT_DIR, f"{a}.fasta"), "wb") as fo:
                shutil.copyfileobj(fi, fo)
            found.add(a)

missing_now = selected - found
print(f"\nFASTAs copied: {len(found)} of {len(selected)}")
if missing_now:
    print("WARNING, not found in zip:", sorted(missing_now)[:20])

cols = ["accession", "genero_gtdb", "especie_gtdb", "Completeness", "Contamination",
        "Genome_Size", "GC_Content", "Total_Contigs", "Contig_N50", "classification"]
cols = [c for c in cols if c in tab.columns]
sel[cols].to_csv(os.path.join(OUTPUT_DIR, "genomas_selecionados.tsv"), sep="\t", index=False)
failed[cols].to_csv(os.path.join(OUTPUT_DIR, "genomas_reprovados_qualidade.tsv"), sep="\t", index=False)

# %% 6) Compress and save to Drive
zip_local = shutil.make_archive(os.path.join(WORK_DIR, OUTPUT_NAME), "zip",
                                root_dir=WORK_DIR, base_dir=OUTPUT_NAME)
dest = os.path.join(BASE_DIR, OUTPUT_NAME + ".zip")
shutil.copy(zip_local, dest)
print(f"\nDone! {dest} ({os.path.getsize(dest)/1e6:.1f} MB)")

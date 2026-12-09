# =============================================================================
# CheckM2 v1.1.0 completeness and contamination for all Micromonosporaceae assemblies
# Input : 00_Dataset/micromonosporaceae_dataset.zip (NCBI Datasets download)
# Output: 00_Dataset/quality_report.tsv (CheckM2 report; used by script 5)
# One FASTA per assembly number, RefSeq (GCF) preferred, as in the curated dataset of script 1.
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Mount Google Drive
from google.colab import drive
drive.mount('/content/drive')

# %% 2) Settings
import os, shutil, subprocess, zipfile

BASE_DIR = "/content/drive/MyDrive/micromonospora_genome_mining/00_Dataset"
ZIP_INPUT = os.path.join(BASE_DIR, "micromonosporaceae_dataset.zip")
REPORT   = os.path.join(BASE_DIR, "quality_report.tsv")

FASTA_DIR = "/content/Genomas_Fasta"
OUTPUT     = "/content/CheckM2_Resultados"
DB_PATH   = "/content/checkm2_db"
DB_FILE   = f"{DB_PATH}/CheckM2_database/uniref100.KO.1.dmnd"
THREADS   = 8

shutil.rmtree(FASTA_DIR, ignore_errors=True)
os.makedirs(FASTA_DIR)

# %% 3) One FASTA per assembly (GCF preferred over GCA)
with zipfile.ZipFile(ZIP_INPUT) as zf:
    fna = [i.filename for i in zf.infolist()
           if i.filename.endswith(".fna")
           and "_cds_from_" not in i.filename and "_rna_from_" not in i.filename]
    selecionados = {}
    for entry in fna:
        acc_full = os.path.basename(os.path.dirname(entry))     # e.g. GCF_000123456.1
        key = acc_full[4:]
        if key not in selecionados or acc_full.startswith("GCF_"):
            selecionados[key] = (acc_full, entry)
    for acc_full, entry in selecionados.values():
        with zf.open(entry) as origin, open(os.path.join(FASTA_DIR, f"{acc_full}.fasta"), "wb") as output:
            shutil.copyfileobj(origin, output)
print("Assemblies:", len(os.listdir(FASTA_DIR)))

# %% 4) Install CheckM2 and download its database
def sh(cmd): subprocess.run(cmd, shell=True, check=True)

if not os.path.exists("/usr/local/bin/micromamba"):
    sh("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba && sudo mv bin/micromamba /usr/local/bin/")
if not os.path.exists("/root/.local/share/mamba/envs/checkm2_env"):
    sh("micromamba create -y -n checkm2_env -c conda-forge -c bioconda checkm2=1.1.0")
if not os.path.exists(DB_FILE):
    sh(f"micromamba run -n checkm2_env checkm2 database --download --path {DB_PATH}")

# %% 5) Run CheckM2 and copy the report to Drive
os.environ["CHECKM2DB"] = DB_FILE
sh(f"micromamba run -n checkm2_env checkm2 predict --threads {THREADS} --input {FASTA_DIR} "
   f"--output-directory {OUTPUT} --extension fasta --force")
shutil.copy(f"{OUTPUT}/quality_report.tsv", REPORT)
print("CheckM2 report:", REPORT)

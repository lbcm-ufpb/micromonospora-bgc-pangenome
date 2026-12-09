# =============================================================================
# GTDB-Tk v2.8.0 classification (GTDB R232) of all Micromonosporaceae assemblies
# Input : 00_Dataset/micromonosporaceae_dataset.zip (NCBI Datasets download)
# Output: 00_Dataset/gtdbtk.bac120.summary.tsv (used by script 5)
#         00_Dataset/gtdbtk_R232/ (full output, log, batch file, tool versions)
# One FASTA per assembly number, RefSeq (GCF) preferred, as in the curated dataset of script 1.
# Google Colab (many CPUs); each "# %%" is a cell. Cell 1 restarts the runtime: run from cell 2.
# =============================================================================

# %% 1) Install GTDB-Tk and skani with condacolab (the runtime restarts afterwards)
!pip install -q condacolab
import condacolab
condacolab.install()

# %% 2) Environment
!mamba create -y -n gtdbtk -c conda-forge -c bioconda gtdbtk=2.8.0
!mamba install -y -n gtdbtk -c conda-forge -c bioconda skani=0.3.1

# %% 3) GTDB R232 reference package (the md5 of the download is kept)
import os, subprocess
ENV  = "/usr/local/envs/gtdbtk/bin"
DB   = "/content/gtdbtk_db"
URL  = "https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz"
os.makedirs(DB, exist_ok=True)
subprocess.run(f'wget -q -O - "{URL}" | tee >(md5sum > /content/gtdbtk_r232.md5) | tar xz -C {DB} --strip 1',
               shell=True, check=True, executable="/bin/bash")
os.environ["GTDBTK_DATA_PATH"] = DB
os.environ["PATH"] = ENV + ":" + os.environ["PATH"]
subprocess.run("gtdbtk check_install", shell=True, check=True)
subprocess.run("{ gtdbtk --version | head -1; echo 'Database: GTDB R232'; skani --version; "
               "pplacer --version; prodigal -v 2>&1 | head -2; } > /content/versoes_ferramentas.txt",
               shell=True, check=True, executable="/bin/bash")

# %% 4) One FASTA per assembly (GCF preferred over GCA) and batch file
import glob, shutil, zipfile
from google.colab import drive
drive.mount('/content/drive')

BASE_DIR  = "/content/drive/MyDrive/micromonospora_genome_mining/00_Dataset"
ZIP_INPUT = os.path.join(BASE_DIR, "micromonosporaceae_dataset.zip")
FASTA_DIR = "/content/Genomas_Fasta"
shutil.rmtree(FASTA_DIR, ignore_errors=True)
os.makedirs(FASTA_DIR)

with zipfile.ZipFile(ZIP_INPUT) as zf:
    fna = [i.filename for i in zf.infolist()
           if i.filename.endswith(".fna")
           and "_cds_from_" not in i.filename and "_rna_from_" not in i.filename]
    selecionados = {}
    for entry in fna:
        acc_full = os.path.basename(os.path.dirname(entry))     # e.g. GCF_000123456.1
        base = acc_full[4:].split(".")[0]                       # assembly number without version
        current = selecionados.get(base)
        if current is None or (acc_full.startswith("GCF_") and not current[0].startswith("GCF_")):
            selecionados[base] = (acc_full, entry)
    for acc_full, entry in sorted(selecionados.values()):
        with zf.open(entry) as origin, open(os.path.join(FASTA_DIR, f"{acc_full}.fna"), "wb") as output:
            shutil.copyfileobj(origin, output)

files = sorted(glob.glob(f"{FASTA_DIR}/*.fna"))
with open("/content/gtdbtk_batchfile.tsv", "w") as f:
    for path in files:
        f.write(f"{path}\tuser_{os.path.basename(path)[:-4]}\n")
print("Assemblies:", len(files))

# %% 5) Classify (long run)
CPUS = 48            # pplacer is run with one CPU to limit memory
shutil.rmtree("/content/gtdbtk_out", ignore_errors=True)
os.makedirs("/content/tmp", exist_ok=True)
subprocess.run(f"gtdbtk classify_wf --batchfile /content/gtdbtk_batchfile.tsv --out_dir /content/gtdbtk_out "
               f"--cpus {CPUS} --pplacer_cpus 1 --tmpdir /content/tmp 2>&1 | tee -a /content/gtdbtk.log",
               shell=True, check=True, executable="/bin/bash")

# %% 6) Copy the results to Drive
DEST_DIR = os.path.join(BASE_DIR, "gtdbtk_R232")
os.makedirs(DEST_DIR, exist_ok=True)
shutil.copytree("/content/gtdbtk_out", f"{DEST_DIR}/gtdbtk_out", dirs_exist_ok=True)
for name in ["gtdbtk.log", "gtdbtk_batchfile.tsv", "versoes_ferramentas.txt", "gtdbtk_r232.md5"]:
    shutil.copy(f"/content/{name}", DEST_DIR)
shutil.copy("/content/gtdbtk_out/classify/gtdbtk.bac120.summary.tsv", BASE_DIR)

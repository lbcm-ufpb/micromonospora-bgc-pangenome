# =============================================================================
# Gene cluster families (GCFs) in Micromonospora
#   Part A — BiG-SLiCE 2: all 31,623 regions (genus-wide catalogue)
#   Part B — BiG-SCAPE 2 + MIBiG: regions of the 230 complete + near-complete genomes
# Outputs (06_GCFs/): bigslice_tsv/, bigslice_output.tar.gz, bigscape_output.tar.gz, *.log
# Colab Pro (High-RAM); each "# %%" is a cell. Parts A and B can run in separate sessions.
# =============================================================================

# %% 1) Settings and Drive
from google.colab import drive
drive.mount('/content/drive')

import os, re, glob, shutil, tarfile, sqlite3, subprocess
import pandas as pd

PROJECT   = "/content/drive/MyDrive/micromonospora_genome_mining"
PACKAGE    = os.path.join(PROJECT, "05_BGCs", "regioes_antismash_gbk.tar.gz")
MIBIG_TSV = os.path.join(PROJECT, "05_BGCs", "regioes_antismash_mibig.tsv")
MASTER    = os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv")
OUTPUT     = os.path.join(PROJECT, "06_GCFs")
DB_DRIVE  = os.path.join(PROJECT, "db")
os.makedirs(OUTPUT, exist_ok=True)

LOCAL = "/content/gcf_work"
GBK   = os.path.join(LOCAL, "regioes_gbk")       # one subdirectory per genome
CPUS  = os.cpu_count()
os.makedirs(LOCAL, exist_ok=True)
os.environ["MPLBACKEND"] = "Agg"   # Colab's "inline" backend breaks matplotlib in the environments

def run_(cmd, log):
    """Runs a command, showing its output and saving a log to Drive."""
    print("$", " ".join(cmd))
    with open(log, "w") as f:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for row in p.stdout:
            f.write(row)
            if any(k in row.lower() for k in ("error", "warning", "done", "finished", "%")):
                print(row.rstrip())
        p.wait()
    shutil.copy(log, OUTPUT)
    if p.returncode != 0:
        print("".join(open(log).readlines()[-40:]))
        raise RuntimeError(f"Failed (exit code {p.returncode}). See {os.path.basename(log)} in 06_GCFs.")

def show_db(path):
    """Prints each table of a SQLite database with its row count and columns."""
    con = sqlite3.connect(path)
    for (tab,) in con.execute("select name from sqlite_master where type='table' order by name"):
        cols = [c[1] for c in con.execute(f"pragma table_info({tab})")]
        n = con.execute(f"select count(*) from {tab}").fetchone()[0]
        print(f"{tab} ({n} rows): {', '.join(cols)}")
    con.close()

# %% 2) Unpack the regions and build the auxiliary tables  (~5 min)
if not os.path.isdir(GBK):
    shutil.copy(PACKAGE, LOCAL)
    with tarfile.open(os.path.join(LOCAL, os.path.basename(PACKAGE))) as t:
        t.extractall(LOCAL, filter="data")
    os.remove(os.path.join(LOCAL, os.path.basename(PACKAGE)))

master = pd.read_csv(MASTER, sep="\t")
regs = pd.read_csv(MIBIG_TSV, sep="\t")
genomes = sorted(os.listdir(GBK))
n_gbk = sum(len(fs) for _, _, fs in os.walk(GBK))
print(f"Genomes: {len(genomes)} | region files: {n_gbk} | regions in table: {len(regs)}")
assert n_gbk == len(regs), "the number of .gbk files does not match the region table"

# %% ===================== PART A — BiG-SLiCE 2 (all regions) =====================
# %% A1) Install BiG-SLiCE 2.0.2 in a dedicated environment  (~5 min)
!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
!micromamba create -y -q -p /content/bigslice_env -c conda-forge -c bioconda python=3.11 hmmer
# pyhmmer pinned to 0.10.15: BiG-SLiCE 2.0.2 uses the 0.10-series API (names as bytes and
# TopHits.query_accession). In 0.11 query_accession was removed; in 0.12 names became str.
!/content/bigslice_env/bin/pip install -q bigslice==2.0.2
!/content/bigslice_env/bin/pip install -q --force-reinstall --no-deps "pyhmmer==0.10.15"
!/content/bigslice_env/bin/python -c "import pyhmmer; print('pyhmmer', pyhmmer.__version__)"
!/content/bigslice_env/bin/pip show bigslice | grep -i "^version"

# %% A1b) Safeguard: makes BiG-SLiCE's ".decode()" calls work with both bytes and str
#        (no-op with pyhmmer 0.10.15; protects against other versions).
targets = ["/content/bigslice_env/bin/bigslice"] + \
        glob.glob("/content/bigslice_env/lib/python3.11/site-packages/bigslice/**/*.py", recursive=True)
default_ = re.compile(r"([\w\.\[\]]+\.\w*(?:name|accession|description))\.decode\(\)")
safe = r"(lambda _v: _v.decode() if isinstance(_v, (bytes, bytearray)) else _v)(\1)"
total = 0
for file in targets:
    txt = open(file).read()
    new_one, n = default_.subn(safe, txt)
    if n:
        open(file, "w").write(new_one)
        total += n
        print(f"{file}: {n} snippet(s) patched")
print("Total patches:", total)

# scikit-learn removed Birch's "copy" parameter (memory only; results unchanged).
birch_file = glob.glob("/content/bigslice_env/lib/python3.11/site-packages/bigslice/modules/clustering/birch.py")[0]
txt = open(birch_file).read()
new_one, n = re.subn(r"\bcopy\s*=\s*(True|False)\s*,?\s*", "", txt)
open(birch_file, "w").write(new_one)
print("Birch (copy parameter) patched:", n)

# %% A2) BiG-SLiCE HMM models (downloaded once and stored on Drive)
SL_ENV = "/content/bigslice_env/bin"
SL_DB_DRIVE = os.path.join(DB_DRIVE, "bigslice_models")
SL_DB = "/content/bigslice_models"
if os.path.isdir(SL_DB_DRIVE) and os.listdir(SL_DB_DRIVE):
    shutil.copytree(SL_DB_DRIVE, SL_DB, dirs_exist_ok=True)
else:
    # downloads to <environment>/bin/bigslice-models
    subprocess.run([f"{SL_ENV}/download_bigslice_hmmdb"], check=True)
    default_ = os.path.join(SL_ENV, "bigslice-models")
    assert os.path.isdir(default_), "models not found; see the output of download_bigslice_hmmdb"
    shutil.copytree(default_, SL_DB, dirs_exist_ok=True)
    shutil.copytree(SL_DB, SL_DB_DRIVE, dirs_exist_ok=True)
print("Models:", SL_DB)

# %% A3) Input folder in BiG-SLiCE format (datasets.tsv + taxonomy)
SL_IN = os.path.join(LOCAL, "bigslice_input")
os.makedirs(os.path.join(SL_IN, "taxonomy"), exist_ok=True)
ds = os.path.join(SL_IN, "micromonospora")
if not os.path.exists(ds):
    os.symlink(GBK, ds)                               # each genome is already a subfolder
with open(os.path.join(SL_IN, "datasets.tsv"), "w") as f:
    f.write("#Dataset name\tPath to dataset folder\tPath to taxonomy file\tDescription\n")
    f.write("micromonospora\tmicromonospora\ttaxonomy/taxonomy_micromonospora.tsv\t1308 Micromonospora genomes (antiSMASH 8.0.4 regions)\n")
sp = master.set_index("accession")["especie_trabalho"].to_dict()
with open(os.path.join(SL_IN, "taxonomy", "taxonomy_micromonospora.tsv"), "w") as f:
    f.write("#Genome folder\tKingdom\tClass\tOrder\tFamily\tGenus\tSpecies\tOrganism\n")
    for g in genomes:
        f.write(f"{g}/\tBacteria\tActinomycetes\tMycobacteriales\tMicromonosporaceae\t"
                f"Micromonospora\t{sp.get(g, '')}\t{g}\n")

# %% A4) Run BiG-SLiCE (all regions; default threshold)  — a few hours
SL_OUT = os.path.join(LOCAL, "bigslice_output")
shutil.rmtree(SL_OUT, ignore_errors=True)          # clears previous attempts
for sub in ["biosynthetic_pfams", "sub_pfams"]:
    path = os.path.join(SL_DB, sub)
    print(sub, "->", "ok" if os.path.isdir(path) else "NOT FOUND", path)
os.environ["PATH"] = SL_ENV + ":" + os.environ["PATH"]
cmd = [f"{SL_ENV}/bigslice", "-i", SL_IN, SL_OUT, "-t", str(CPUS), "--program_db_folder", SL_DB]
run_(cmd, os.path.join(LOCAL, "bigslice.log"))

# %% A4b) ONLY IF A4 STOPS HALFWAY: resume from the database (--scratch: the database is too large for memory)
# cmd = [f"{SL_ENV}/bigslice", "--resume", "--scratch", "-t", str(CPUS), "--program_db_folder", SL_DB, SL_OUT]
# run_(cmd, os.path.join(LOCAL, "bigslice_resume.log"))

# %% A5) Export the results as tables (.tsv) from the completed analysis
SL_TSV = os.path.join(LOCAL, "bigslice_tsv")
shutil.rmtree(SL_TSV, ignore_errors=True)
r = subprocess.run([f"{SL_ENV}/bigslice", "--export-tsv", SL_TSV, SL_OUT], capture_output=True, text=True)
print(r.stdout[-2000:], r.stderr[-2000:])
if os.path.isdir(SL_TSV):
    print("Exported tables:", sorted(os.listdir(SL_TSV)))
    shutil.copytree(SL_TSV, os.path.join(OUTPUT, "bigslice_tsv"), dirs_exist_ok=True)

# %% A6) Save to Drive and show the database structure (for the next analysis)
shutil.make_archive(os.path.join(LOCAL, "bigslice_output"), "gztar", root_dir=LOCAL, base_dir="bigslice_output")
shutil.copy(os.path.join(LOCAL, "bigslice_output.tar.gz"), OUTPUT)
db = glob.glob(os.path.join(SL_OUT, "result", "*.db"))
print("SQLite database(s):", db)
if db:
    show_db(db[0])

# %% ===================== PART B — BiG-SCAPE 2 (complete + near-complete genomes) =====================
# %% B1) Install BiG-SCAPE 2.0.3 in a dedicated environment  (~5 min)
!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
# sqlalchemy pinned to 2.0: 2.1 breaks BiG-SCAPE 2.0.3 ("Not an executable object")
!micromamba create -y -q -p /content/bigscape_env -c conda-forge -c bioconda bigscape=2.0.3 hmmer "sqlalchemy=2.0"
!/content/bigscape_env/bin/python -c "import sqlalchemy; print('sqlalchemy', sqlalchemy.__version__)"
!MPLBACKEND=Agg /content/bigscape_env/bin/bigscape --version

# %% B2) Pfam: uses the same Pfam-A.hmm as the antiSMASH database (consistent versions)
SC_ENV = "/content/bigscape_env/bin"
pfam_as = sorted(glob.glob(os.path.join(DB_DRIVE, "antismash_db", "pfam", "*", "Pfam-A.hmm")))
PFAM_DIR = "/content/pfam"; os.makedirs(PFAM_DIR, exist_ok=True)
PFAM = os.path.join(PFAM_DIR, "Pfam-A.hmm")
if not os.path.exists(PFAM):
    if pfam_as:
        print("Using the antiSMASH Pfam:", pfam_as[-1])
        shutil.copy(pfam_as[-1], PFAM)
    else:
        print("antiSMASH Pfam not found; downloading Pfam 35.0 from EBI...")
        subprocess.run(["wget", "-q", "-O", PFAM + ".gz",
                        "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz"], check=True)
        subprocess.run(["gunzip", "-f", PFAM + ".gz"], check=True)
    subprocess.run([f"{SC_ENV}/hmmpress", "-f", PFAM], check=True)

# %% B3) Input: only regions from complete + near-complete genomes
SC_IN = os.path.join(LOCAL, "bigscape_input")
selected = set(master.loc[master["usar_contagem_BGCs"].astype(str).str.lower() == "true", "accession"])
os.makedirs(SC_IN, exist_ok=True)
for g in selected:
    target = os.path.join(SC_IN, g)
    if not os.path.exists(target):
        os.symlink(os.path.join(GBK, g), target)
n_sc = sum(len(os.listdir(os.path.join(GBK, g))) for g in selected)
print(f"Genomes in BiG-SCAPE: {len(selected)} | regions: {n_sc}")

# %% B4) Run BiG-SCAPE  — a few hours
# --mibig-version: BiG-SCAPE downloads MIBiG and includes it in the network
MIBIG = "4.0"
SC_OUT = os.path.join(LOCAL, "bigscape_output")
shutil.rmtree(SC_OUT, ignore_errors=True)          # clears previous attempts
cmd = [f"{SC_ENV}/bigscape", "cluster",
       "-i", SC_IN, "-o", SC_OUT, "-p", PFAM,
       "-c", str(CPUS),
       "--mibig-version", MIBIG,
       "--gcf-cutoffs", "0.3,0.5",         # 0.3 is the default; 0.5 gives broader families
       "--include-singletons",
       "--classify", "category",           # antiSMASH categories (PKS, NRPS, RiPP...)
       "--label", "micromonospora_completos"]
os.environ["PATH"] = SC_ENV + ":" + os.environ["PATH"]
run_(cmd, os.path.join(LOCAL, "bigscape.log"))

# %% B5) Save to Drive and show the output structure
shutil.make_archive(os.path.join(LOCAL, "bigscape_output"), "gztar", root_dir=LOCAL, base_dir="bigscape_output")
shutil.copy(os.path.join(LOCAL, "bigscape_output.tar.gz"), OUTPUT)
dbs = glob.glob(os.path.join(SC_OUT, "**", "*.db"), recursive=True)
print("SQLite database(s):", dbs)
if dbs:
    show_db(dbs[0])
tsvs = glob.glob(os.path.join(SC_OUT, "**", "*.tsv"), recursive=True)
print(f"\n.tsv files ({len(tsvs)}), examples:")
for t in tsvs[:25]: print("  ", os.path.relpath(t, SC_OUT))

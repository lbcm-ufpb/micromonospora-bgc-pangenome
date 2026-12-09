# =============================================================================
# Bakta annotation (light database) of the Micromonospora genomes
#   - resumable (genomes already on Drive are skipped); dRep representatives first
#   - can be split across parallel sessions (BATCH / N_BATCHES)
#   - rRNA/tRNA counts per genome (MIMAG criteria, descriptive only)
# Inputs : 00_Dataset/micromonospora_HQ_fasta_dataset.zip, 01_dRep/drep_micromonospora_genomas.tsv
# Outputs: 02_Bakta/<acc>.tar.gz, progresso_bakta_lote<N>.tsv, resumo_bakta.tsv
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Install Bakta in its own environment (micromamba)  ~5 min per session
!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
!micromamba create -y -q -p /content/bakta_env -c conda-forge -c bioconda bakta=1.12.2
!MPLBACKEND=Agg /content/bakta_env/bin/bakta --version

# %% 2) Settings
from google.colab import drive
drive.mount('/content/drive')

import os, re, glob, time, shutil, tarfile, zipfile, subprocess, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

PROJECT   = "/content/drive/MyDrive/micromonospora_genome_mining"
ZIP_FILTERED    = os.path.join(PROJECT, "00_Dataset", "micromonospora_HQ_fasta_dataset.zip")
DREP_TSV  = os.path.join(PROJECT, "01_dRep", "drep_micromonospora_genomas.tsv")
OUTPUT     = os.path.join(PROJECT, "02_Bakta")              # one .tar.gz per genome
DB_DRIVE  = os.path.join(PROJECT, "db", "bakta_db_light")

# Parallel sessions: e.g. BATCH=0,1,2 with N_BATCHES=3
N_BATCHES = 1
BATCH    = 0
LIMIT  = None   # e.g. 8 for a quick timing test; None = all
PROGRESS = os.path.join(OUTPUT, f"progresso_bakta_lote{BATCH}.tsv")  # 1 row per annotated genome

ENV   = "/content/bakta_env/bin"
BAKTA = f"{ENV}/bakta"
CPUS  = os.cpu_count()
# Several genomes x few threads use the cores better (8 cores: 4 genomes x 2 threads)
N_PARALLEL = max(1, CPUS // 2)
THREADS    = max(1, CPUS // N_PARALLEL)
print(f"CPUs: {CPUS} | genomes in parallel: {N_PARALLEL} | threads per genome: {THREADS}")
LOCAL = "/content/bakta_work"
DB_LOCAL = "/content/bakta_db"

os.makedirs(OUTPUT, exist_ok=True)
os.makedirs(LOCAL, exist_ok=True)
os.environ["PATH"] = ENV + ":" + os.environ["PATH"]   # Bakta dependencies on PATH
os.environ["MPLBACKEND"] = "Agg"   # Colab's "inline" backend breaks Bakta's matplotlib

# %% 3) Database (light, ~1.3 GB): downloaded once and stored on Drive
def find_db(root):
    for cand in [os.path.join(root, "db-light"), os.path.join(root, "db"), root]:
        if os.path.isfile(os.path.join(cand, "version.json")):
            return cand
    return None

if find_db(DB_DRIVE) is None:
    print("Downloading the Bakta database (first time only)...")
    os.makedirs(DB_LOCAL, exist_ok=True)
    subprocess.run([f"{ENV}/bakta_db", "download", "--output", DB_LOCAL, "--type", "light"], check=True)
    db = find_db(DB_LOCAL)
    subprocess.run([f"{ENV}/amrfinder_update", "--force_update",
                    "--database", os.path.join(db, "amrfinderplus-db")], check=False)
    print("Copying the database to Drive (for future sessions)...")
    shutil.copytree(db, os.path.join(DB_DRIVE, os.path.basename(db)), dirs_exist_ok=True)
else:
    print("Copying the database from Drive to local disk (faster)...")
    shutil.copytree(find_db(DB_DRIVE), os.path.join(DB_LOCAL, "db-light"), dirs_exist_ok=True)
DB = find_db(DB_LOCAL)
print("Database:", DB)

# %% 4) Genomes and execution order (dRep representatives first)
GENOMES = os.path.join(LOCAL, "genomas")
if not os.path.isdir(GENOMES):
    os.makedirs(GENOMES)
    with zipfile.ZipFile(ZIP_FILTERED) as z:
        for m in z.namelist():
            if m.endswith(".fasta"):
                with z.open(m) as fi, open(os.path.join(GENOMES, os.path.basename(m)), "wb") as fo:
                    shutil.copyfileobj(fi, fo)

accs = sorted(os.path.basename(f)[:-6] for f in glob.glob(os.path.join(GENOMES, "*.fasta")))
if os.path.exists(DREP_TSV):
    reps = set(pd.read_csv(DREP_TSV, sep="\t").query("eh_representante")["accession"])
    accs = sorted(accs, key=lambda a: (a not in reps, a))
    print(f"dRep representatives first: {len(reps)}")

mine = [a for i, a in enumerate(accs) if i % N_BATCHES == BATCH]
done = {os.path.basename(f)[:-7] for f in glob.glob(os.path.join(OUTPUT, "*.tar.gz"))}
queue = [a for a in mine if a not in done]
if LIMIT: queue = queue[:LIMIT]
print(f"Total: {len(accs)} | in this batch: {len(mine)} | already done: {len(done)} | queued: {len(queue)}")

# %% 5) Functions: run Bakta and summarise rRNA/tRNA
AA20 = {"Ala","Arg","Asn","Asp","Cys","Gln","Glu","Gly","His","Ile",
        "Leu","Lys","Met","Phe","Pro","Ser","Thr","Trp","Tyr","Val"}
KEEP = (".gbff", ".gff3", ".faa", ".tsv", ".txt")   # archived (gbff for antiSMASH, gff3 for oriC)

def summarise(acc, tsv):
    rows = [l.rstrip("\n").split("\t") for l in open(tsv) if l.strip() and not l.startswith("#")]
    df = pd.DataFrame({"tipo": [l[1].lower() if len(l) > 1 else "" for l in rows],
                       "produto": [l[7] if len(l) > 7 else "" for l in rows]})
    r = {"accession": acc, "CDS": int((df.tipo == "cds").sum()), "sORF": int((df.tipo == "sorf").sum())}
    rrna = df[df.tipo == "rrna"]
    for name_ in ("16S", "23S", "5S"):
        sub = rrna[rrna.produto.fillna("").str.contains(name_)]
        r[f"rRNA_{name_}"] = len(sub)
        r[f"rRNA_{name_}_completo"] = (~sub.produto.str.contains("partial", case=False)).sum()
    trna = df[df.tipo == "trna"]
    aas = set(trna.produto.fillna("").str.extract(r"tRNA-([A-Z][a-z]{2})")[0].dropna()) & AA20
    r["tRNA_total"] = len(trna)
    r["tRNA_aminoacidos"] = len(aas)
    r["MIMAG_rRNA_tRNA_ok"] = bool(r["rRNA_16S"] and r["rRNA_23S"] and r["rRNA_5S"] and len(aas) >= 18)
    return r

PROCESSES = set()           # running Bakta processes
STOP = threading.Event()   # interruption signal

def annotate(acc):
    t0 = time.time()
    out = os.path.join(LOCAL, "out", acc)
    shutil.rmtree(out, ignore_errors=True)
    tag = re.sub(r"[^A-Za-z0-9]", "", acc.split(".")[0])          # e.g. GCF006489195
    cmd = [BAKTA, "--db", DB, "--output", out, "--prefix", acc,
           "--locus-tag", tag, "--genus", "Micromonospora",
           "--keep-contig-headers", "--skip-plot",
           "--threads", str(THREADS), "--force",
           os.path.join(GENOMES, acc + ".fasta")]
    if STOP.is_set():
        raise RuntimeError("cancelled")
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         start_new_session=True)   # own process group: everything can be killed
    PROCESSES.add(p)
    stdout, stderr = p.communicate()
    PROCESSES.discard(p)
    if STOP.is_set():
        raise RuntimeError("cancelled")
    log = os.path.join(OUTPUT, f"ERRO_{acc}.log")
    if p.returncode != 0:
        with open(log, "w") as f:
            f.write(stdout + "\n" + stderr)
        raise RuntimeError(stderr[-1500:])
    summary = summarise(acc, os.path.join(out, acc + ".tsv"))
    if os.path.exists(log): os.remove(log)
    tmp_tar = os.path.join(LOCAL, acc + ".tar.gz")
    with tarfile.open(tmp_tar, "w:gz") as t:
        for f in os.listdir(out):
            if f.endswith(KEEP):
                t.add(os.path.join(out, f), arcname=os.path.join(acc, f))
    shutil.copy(tmp_tar, os.path.join(OUTPUT, acc + ".tar.gz.part"))
    os.replace(os.path.join(OUTPUT, acc + ".tar.gz.part"), os.path.join(OUTPUT, acc + ".tar.gz"))
    os.remove(tmp_tar); shutil.rmtree(out, ignore_errors=True)
    summary["minutos"] = round((time.time() - t0) / 60, 1)
    return summary

# %% 6) Run (can be interrupted with the "stop" button and re-run later)
STOP.clear()
begin_ = time.time()
finished = 0
ex = ThreadPoolExecutor(max_workers=N_PARALLEL)
futures = {ex.submit(annotate, a): a for a in queue}
try:
    for fut in as_completed(futures):
        acc = futures[fut]
        try:
            summary = fut.result()
        except Exception as e:
            if not STOP.is_set():
                print(f"{acc}  ERROR: {str(e)[-300:]}")
            continue
        pd.DataFrame([summary]).to_csv(PROGRESS, sep="\t", index=False, mode="a",
                                      header=not os.path.exists(PROGRESS))
        finished += 1
        per_hour = finished / ((time.time() - begin_) / 3600)
        missing_h = (len(queue) - finished) / per_hour
        print(f"[{finished}/{len(queue)}] {acc}  {summary['minutos']} min | CDS {summary['CDS']} | "
              f"rRNA 16S/23S/5S {summary['rRNA_16S']}/{summary['rRNA_23S']}/{summary['rRNA_5S']} | "
              f"tRNA aa {summary['tRNA_aminoacidos']} | {per_hour:.1f} genomes/h | ~{missing_h:.0f} h remaining")
except KeyboardInterrupt:
    print("\nInterrupting: cancelling the queue and terminating running Bakta jobs...")
    STOP.set()
    for f in futures: f.cancel()
    for p in list(PROCESSES):
        try: os.killpg(p.pid, 9)
        except ProcessLookupError: pass
finally:
    ex.shutdown(wait=True, cancel_futures=True)
    print(f"Stopped. Genomes completed in this session: {finished}. "
          "Those still in progress will be redone on the next run.")

# %% 7) Overall summary (any time); also covers finished .tar.gz missing from the progress files
progress_files = glob.glob(os.path.join(OUTPUT, "progresso_bakta*.tsv"))   # all batches
progress = (pd.concat([pd.read_csv(a, sep="\t") for a in progress_files], ignore_index=True)
        if progress_files else pd.DataFrame(columns=["accession"]))
ready = {os.path.basename(f)[:-7] for f in glob.glob(os.path.join(OUTPUT, "*.tar.gz"))}
for acc in sorted(ready - set(progress["accession"])):
    with tarfile.open(os.path.join(OUTPUT, acc + ".tar.gz")) as t:
        t.extract(f"{acc}/{acc}.tsv", LOCAL, filter="data")
    progress = pd.concat([progress, pd.DataFrame([summarise(acc, os.path.join(LOCAL, acc, acc + ".tsv"))])])
progress = progress.drop_duplicates("accession", keep="last")
if "minutos" not in progress: progress["minutos"] = float("nan")
progress.to_csv(os.path.join(OUTPUT, "resumo_bakta.tsv"), sep="\t", index=False)
print(f"Genomes annotated: {len(progress)} of {len(accs)}")
print(f"Mean time per genome: {progress['minutos'].mean():.1f} min")
print(f"With 16S, 23S and 5S: {(progress[['rRNA_16S','rRNA_23S','rRNA_5S']] > 0).all(axis=1).sum()}")
print(f"With tRNAs for >=18 amino acids: {(progress['tRNA_aminoacidos'] >= 18).sum()}")
print(f"Meet MIMAG rRNA+tRNA: {progress['MIMAG_rRNA_tRNA_ok'].sum()}")
errors = glob.glob(os.path.join(OUTPUT, "ERRO_*.log"))
if errors: print(f"Genomes with errors (see the .log files in 02_Bakta): {len(errors)}")

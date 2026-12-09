# =============================================================================
# antiSMASH 8.0.4 on the Bakta GenBank files (no gene re-prediction)
#   - KnownClusterBlast, SubClusterBlast, ClusterCompare (MIBiG), RRE, clusterhmmer, ASF
#   - resumable; dRep representatives first; parallel batches (BATCH / N_BATCHES)
# Inputs : 02_Bakta/<acc>.tar.gz, 01_dRep/drep_micromonospora_genomas.tsv
# Outputs: 03_antiSMASH/<acc>.tar.gz (full output), progresso/regioes_antismash_lote<N>.tsv,
#          resumo_antismash_genomas.tsv, resumo_antismash_regioes.tsv (with contig_edge)
# Google Colab Pro (High-RAM); each "# %%" is a cell.
# =============================================================================

# %% 1) Install antiSMASH 8.0.4 in its own environment (micromamba)  ~5-10 min
!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
!micromamba create -y -q -p /content/antismash_env -c conda-forge -c bioconda antismash=8.0.4
!MPLBACKEND=Agg /content/antismash_env/bin/antismash --version

# %% 2) Settings
from google.colab import drive
drive.mount('/content/drive')

import os, re, glob, time, shutil, tarfile, subprocess, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

PROJECT   = "/content/drive/MyDrive/micromonospora_genome_mining"
BAKTA_DIR = os.path.join(PROJECT, "02_Bakta")
DREP_TSV  = os.path.join(PROJECT, "01_dRep", "drep_micromonospora_genomas.tsv")
OUTPUT     = os.path.join(PROJECT, "03_antiSMASH")
DB_DRIVE  = os.path.join(PROJECT, "db", "antismash_db")

# Parallel sessions: e.g. BATCH=0,1 with N_BATCHES=2
N_BATCHES = 1
BATCH    = 0
LIMIT  = None   # e.g. 4 for a quick timing test; None = all
PROGRESS = os.path.join(OUTPUT, f"progresso_antismash_lote{BATCH}.tsv")
REGIONS   = os.path.join(OUTPUT, f"regioes_antismash_lote{BATCH}.tsv")

ENV  = "/content/antismash_env/bin"
CPUS = os.cpu_count()
# Several antiSMASH steps are single-core: 4 genomes x 2 CPUs uses 8 cores better
N_PARALLEL   = max(1, CPUS // 2)
CPUS_PER_GENOME  = max(1, CPUS // N_PARALLEL)
LOCAL    = "/content/antismash_work"
DB_LOCAL = "/content/antismash_db"

os.makedirs(OUTPUT, exist_ok=True)
os.makedirs(LOCAL, exist_ok=True)
os.environ["PATH"] = ENV + ":" + os.environ["PATH"]
os.environ["MPLBACKEND"] = "Agg"
print(f"CPUs: {CPUS} | genomes in parallel: {N_PARALLEL} | CPUs per genome: {CPUS_PER_GENOME}")

# %% 3) antiSMASH databases (~10 GB): downloaded once and stored on Drive
MARKER_STYLE = "db_pronto.txt"
if not os.path.exists(os.path.join(DB_DRIVE, MARKER_STYLE)):
    print("Downloading the antiSMASH databases (first time only, may take ~30 min)...")
    os.makedirs(DB_LOCAL, exist_ok=True)
    subprocess.run([f"{ENV}/download-antismash-databases", "--database-dir", DB_LOCAL], check=True)
    print("Copying the databases to Drive (for future sessions)...")
    shutil.copytree(DB_LOCAL, DB_DRIVE, dirs_exist_ok=True)
    open(os.path.join(DB_DRIVE, MARKER_STYLE), "w").write("ok\n")
else:
    print("Copying the databases from Drive to local disk...")
    shutil.copytree(DB_DRIVE, DB_LOCAL, dirs_exist_ok=True)
subprocess.run([f"{ENV}/antismash", "--check-prereqs", "--databases", DB_LOCAL], check=True)

# %% 4) Queue: Bakta-annotated genomes, dRep representatives first
accs = sorted(os.path.basename(f)[:-7] for f in glob.glob(os.path.join(BAKTA_DIR, "*.tar.gz")))
if os.path.exists(DREP_TSV):
    reps = set(pd.read_csv(DREP_TSV, sep="\t").query("eh_representante")["accession"])
    accs = sorted(accs, key=lambda a: (a not in reps, a))
mine   = [a for i, a in enumerate(accs) if i % N_BATCHES == BATCH]
done = {os.path.basename(f)[:-7] for f in glob.glob(os.path.join(OUTPUT, "*.tar.gz"))}
queue   = [a for a in mine if a not in done]
if LIMIT: queue = queue[:LIMIT]
print(f"Bakta genomes: {len(accs)} | in this batch: {len(mine)} | already done: {len(done)} | queued: {len(queue)}")

# %% 5) Functions
PROCESSES = set()
STOP = threading.Event()

def read_region(path):
    """Read an antiSMASH region .gbk: original coordinates, contig edge and products."""
    txt = open(path).read()
    loc = re.search(r"^LOCUS\s+(\S+)", txt, re.M)
    begin = re.search(r"Orig\. start\s+::\s+[<>]?(\d+)", txt)
    end_ = re.search(r"Orig\. end\s+::\s+[<>]?(\d+)", txt)
    block = re.search(r"^     region\s+\S+\n((?:                     .*\n)+)", txt, re.M)
    quals = block.group(1) if block else ""
    num = re.search(r'/region_number="?(\d+)', quals)
    edge = re.search(r'/contig_edge="?(\w+)', quals)
    products = re.findall(r'/product="([^"]+)"', quals)
    return {
        "arquivo_regiao": os.path.basename(path),
        "contig": loc.group(1) if loc else "",
        "regiao": int(num.group(1)) if num else None,
        "inicio": int(begin.group(1)) if begin else None,
        "fim": int(end_.group(1)) if end_ else None,
        "contig_edge": (edge.group(1).lower() == "true") if edge else None,
        "produtos": ";".join(products),
        "hibrido": len(products) > 1,
    }

def summarise(acc, folder):
    gbks = sorted(glob.glob(os.path.join(folder, "*.region*.gbk")))
    regs = [dict(accession=acc, **read_region(g)) for g in gbks]
    for r in regs:
        if r["inicio"] is not None and r["fim"] is not None:
            r["tamanho_pb"] = r["fim"] - r["inicio"]
    n_edge = sum(bool(r["contig_edge"]) for r in regs)
    summary = {"accession": acc, "n_regioes": len(regs), "n_borda_contig": n_edge,
              "n_completas": len(regs) - n_edge}
    return summary, regs

def analyse(acc):
    t0 = time.time()
    if STOP.is_set(): raise RuntimeError("cancelled")
    working = os.path.join(LOCAL, acc)
    shutil.rmtree(working, ignore_errors=True); os.makedirs(working)
    # extract only the .gbff from the Bakta archive
    with tarfile.open(os.path.join(BAKTA_DIR, acc + ".tar.gz")) as t:
        t.extract(f"{acc}/{acc}.gbff", working, filter="data")
    gbff = os.path.join(working, acc, acc + ".gbff")
    out = os.path.join(working, "out")
    cmd = ["antismash", gbff,
           "--taxon", "bacteria",
           "--genefinding-tool", "none",          # use the Bakta genes
           "--databases", DB_LOCAL,
           "--cpus", str(CPUS_PER_GENOME),
           "--output-dir", out, "--output-basename", acc, "--html-title", acc,
           "--cb-knownclusters", "--cb-subclusters", "--cc-mibig",
           "--rre", "--clusterhmmer", "--asf"]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         start_new_session=True)
    PROCESSES.add(p)
    stdout, stderr = p.communicate()
    PROCESSES.discard(p)
    if STOP.is_set(): raise RuntimeError("cancelled")
    log = os.path.join(OUTPUT, f"ERRO_{acc}.log")
    if p.returncode != 0:
        with open(log, "w") as f:
            f.write(stdout + "\n" + stderr)
        raise RuntimeError(stderr[-1500:])
    summary, regs = summarise(acc, out)
    if os.path.exists(log): os.remove(log)
    # archive the full output (HTML, JSON, region .gbk files); the antiSMASH .zip is redundant
    for z in glob.glob(os.path.join(out, "*.zip")): os.remove(z)
    tmp_tar = os.path.join(LOCAL, acc + ".tar.gz")
    with tarfile.open(tmp_tar, "w:gz") as t:
        t.add(out, arcname=acc)
    shutil.copy(tmp_tar, os.path.join(OUTPUT, acc + ".tar.gz.part"))
    os.replace(os.path.join(OUTPUT, acc + ".tar.gz.part"), os.path.join(OUTPUT, acc + ".tar.gz"))
    os.remove(tmp_tar); shutil.rmtree(working, ignore_errors=True)
    summary["minutos"] = round((time.time() - t0) / 60, 1)
    return summary, regs

# %% 6) Run (can be interrupted with the "stop" button and re-run later)
STOP.clear()
begin_ = time.time()
finished = 0
ex = ThreadPoolExecutor(max_workers=N_PARALLEL)
futures = {ex.submit(analyse, a): a for a in queue}
try:
    for fut in as_completed(futures):
        acc = futures[fut]
        try:
            summary, regs = fut.result()
        except Exception as e:
            if not STOP.is_set():
                print(f"{acc}  ERROR: {str(e)[-300:]}")
            continue
        pd.DataFrame([summary]).to_csv(PROGRESS, sep="\t", index=False, mode="a",
                                      header=not os.path.exists(PROGRESS))
        if regs:
            pd.DataFrame(regs).to_csv(REGIONS, sep="\t", index=False, mode="a",
                                      header=not os.path.exists(REGIONS))
        finished += 1
        per_hour = finished / ((time.time() - begin_) / 3600)
        missing_h = (len(queue) - finished) / per_hour
        print(f"[{finished}/{len(queue)}] {acc}  {summary['minutos']} min | regions {summary['n_regioes']} "
              f"(on contig edge: {summary['n_borda_contig']}) | {per_hour:.1f} genomes/h | ~{missing_h:.0f} h remaining")
except KeyboardInterrupt:
    print("\nInterrupting: cancelling the queue and terminating running antiSMASH jobs...")
    STOP.set()
    for f in futures: f.cancel()
    for p in list(PROCESSES):
        try: os.killpg(p.pid, 9)
        except ProcessLookupError: pass
finally:
    ex.shutdown(wait=True, cancel_futures=True)
    print(f"Stopped. Genomes completed in this session: {finished}. "
          "Those still in progress will be redone on the next run.")

# %% 7) Overall summary (merges all batches; rebuilds from the .tar.gz files if anything is missing)
def join_(default_):
    files = glob.glob(os.path.join(OUTPUT, default_))
    return pd.concat([pd.read_csv(a, sep="\t") for a in files], ignore_index=True) if files else pd.DataFrame()

progress = join_("progresso_antismash_lote*.tsv")
regs_df = join_("regioes_antismash_lote*.tsv")
ready = {os.path.basename(f)[:-7] for f in glob.glob(os.path.join(OUTPUT, "*.tar.gz"))}
already = set(progress["accession"]) if len(progress) else set()
missing = sorted(ready - already)
if missing: print(f"Rebuilding the summary of {len(missing)} genome(s) from the .tar.gz files...")
for acc in missing:
    tmp = os.path.join(LOCAL, "reconstruir", acc)
    shutil.rmtree(tmp, ignore_errors=True); os.makedirs(tmp)
    with tarfile.open(os.path.join(OUTPUT, acc + ".tar.gz")) as t:
        members = [m for m in t.getmembers() if re.search(r"\.region\d+\.gbk$", m.name)
                   and m.name.count("/") == 1]
        t.extractall(tmp, members=members, filter="data")
    r, g = summarise(acc, os.path.join(tmp, acc))
    progress = pd.concat([progress, pd.DataFrame([r])], ignore_index=True)
    regs_df = pd.concat([regs_df, pd.DataFrame(g)], ignore_index=True)

progress = progress.drop_duplicates("accession", keep="last")
if len(regs_df):
    regs_df["contig_edge"] = regs_df["contig_edge"].astype(str).str.lower().eq("true")
regs_df = regs_df.drop_duplicates(["accession", "arquivo_regiao"], keep="last")
progress.to_csv(os.path.join(OUTPUT, "resumo_antismash_genomas.tsv"), sep="\t", index=False)
regs_df.to_csv(os.path.join(OUTPUT, "resumo_antismash_regioes.tsv"), sep="\t", index=False)

print(f"Genomes analysed: {len(progress)} of {len(accs)}")
if len(regs_df):
    print(f"Regions (BGCs): {len(regs_df)} | on contig edge: {int(regs_df['contig_edge'].sum())} "
          f"({100 * regs_df['contig_edge'].mean():.1f}%)")
    print(f"Regions per genome: mean {progress['n_regioes'].mean():.1f} | "
          f"complete per genome: mean {progress['n_completas'].mean():.1f}")
    print("\nMost frequent BGC types (counting each product of hybrid regions):")
    print(regs_df["produtos"].str.split(";").explode().value_counts().head(15).to_string())
errors = glob.glob(os.path.join(OUTPUT, "ERRO_*.log"))
if errors: print(f"\nGenomes with errors (see the .log files in 03_antiSMASH): {len(errors)}")

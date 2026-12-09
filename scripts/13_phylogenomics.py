# =============================================================================
# Micromonospora phylogenomics with GToTree (138 Actinobacteria single-copy genes)
#   Tree 1 — all 1,308 genomes (FastTree)                 → arvore_todos_fasttree.tre
#   Tree 2 — 1 representative per working species (IQ-TREE, ModelFinder, 1,000 SH-aLRT +
#            1,000 UFBoot): the reference ML tree        → arvore_especies_iqtree_ufboot.tre
#   Outgroup: 3 complete Actinoplanes genomes. Proteins from Bakta. Outputs in 07_Phylogeny/.
# Colab Pro (High-RAM); each "# %%" is a cell.
# =============================================================================

# %% 1) Settings
from google.colab import drive
drive.mount('/content/drive')

import os, re, glob, shutil, tarfile, zipfile, subprocess
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

PROJECT  = "/content/drive/MyDrive/micromonospora_genome_mining"
BAKTA    = os.path.join(PROJECT, "02_Bakta")
MASTER   = os.path.join(PROJECT, "04_Quality", "tabela_mestre_genomas.tsv")
ZIP_FAM  = os.path.join(PROJECT, "00_Dataset", "micromonosporaceae_fasta_dataset.zip")
OUTPUT    = os.path.join(PROJECT, "07_Phylogeny")
os.makedirs(OUTPUT, exist_ok=True)

OUTGROUP = ["GCF_000284295.1",   # Actinoplanes missouriensis
                 "GCF_000494755.1",   # Actinoplanes friuliensis
                 "GCF_000237145.1"]   # Actinoplanes sp900119315
LOCAL = "/content/filo_work"
FAA   = os.path.join(LOCAL, "proteinas")
FNA   = os.path.join(LOCAL, "grupo_externo")
CPUS  = os.cpu_count()
os.makedirs(FAA, exist_ok=True); os.makedirs(FNA, exist_ok=True)
os.environ["MPLBACKEND"] = "Agg"

# Tree labels cannot contain dots: GCF_000123456.1 -> GCF_000123456_1
label = lambda acc: acc.replace(".", "_")

def run_(cmd, log):
    print("$", " ".join(cmd))
    with open(log, "w") as f:
        p = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    shutil.copy(log, OUTPUT)
    if p.returncode != 0:
        print("".join(open(log).readlines()[-40:]))
        raise RuntimeError(f"Failed (exit code {p.returncode}). See {os.path.basename(log)} in 07_Phylogeny.")

# %% 2) Install GToTree and IQ-TREE in a dedicated environment  (~5–10 min)
!curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
!micromamba create -y -q -p /content/filo_env -c conda-forge -c bioconda gtotree=1.8.10 iqtree=3.1.4
ENV = "/content/filo_env/bin"
os.environ["PATH"] = ENV + ":" + os.environ["PATH"]
# GToTree (1.8+) downloads the marker gene sets here
os.makedirs("/content/gtotree_hmms", exist_ok=True)
os.environ["GToTree_HMM_dir"] = "/content/gtotree_hmms/"
!gtt-data-locations check
!GToTree -v
!iqtree2 --version | head -1 || iqtree --version | head -1

# %% 3) Bakta proteins (.faa) for the 1,308 genomes  (~20–40 min; resumes if interrupted)
master = pd.read_csv(MASTER, sep="\t")
accs = master["accession"].tolist()

def extract_faa(acc):
    dest = os.path.join(FAA, label(acc) + ".faa")
    if os.path.exists(dest):
        return
    with tarfile.open(os.path.join(BAKTA, acc + ".tar.gz"), "r:gz") as t:
        for m in t:
            if m.name.endswith(f"/{acc}.faa"):
                with t.extractfile(m) as fi, open(dest + ".part", "wb") as fo:
                    shutil.copyfileobj(fi, fo)
                os.replace(dest + ".part", dest)
                return
    raise RuntimeError(f"{acc}: .faa not found in the Bakta archive")

with ThreadPoolExecutor(max_workers=8) as ex:
    list(ex.map(extract_faa, accs))
print("Proteins extracted:", len(glob.glob(os.path.join(FAA, "*.faa"))))

# Outgroup: genomes (FASTA) from the family dataset; GToTree predicts genes with Prodigal
with zipfile.ZipFile(ZIP_FAM) as z:
    for m in z.namelist():
        a = os.path.basename(m).replace(".fasta", "")
        if a in OUTGROUP:
            with z.open(m) as fi, open(os.path.join(FNA, label(a) + ".fasta"), "wb") as fo:
                shutil.copyfileobj(fi, fo)
print("Outgroup:", sorted(os.listdir(FNA)))
assert len(os.listdir(FNA)) == len(OUTGROUP)

faa_list = os.path.join(LOCAL, "lista_faa.txt")
fna_list = os.path.join(LOCAL, "lista_fna.txt")
open(faa_list, "w").write("\n".join(sorted(glob.glob(os.path.join(FAA, "*.faa")))) + "\n")
open(fna_list, "w").write("\n".join(sorted(glob.glob(os.path.join(FNA, "*.fasta")))) + "\n")

# %% 4) GToTree: single-copy genes, alignment and tree of all genomes (FastTree)  — a few hours
GT_OUT = os.path.join(LOCAL, "gtotree_all")
shutil.rmtree(GT_OUT, ignore_errors=True)
run_(["GToTree", "-A", faa_list, "-f", fna_list, "-H", "Actinobacteria",
       "-j", str(CPUS), "-o", GT_OUT], os.path.join(LOCAL, "gtotree.log"))

if not os.path.isdir(GT_OUT):     # GToTree sometimes exits without an error code
    print("".join(open(os.path.join(LOCAL, "gtotree.log")).readlines()[-40:]))
    raise RuntimeError("GToTree did not create the output folder; see the message above.")
shutil.copytree(GT_OUT, os.path.join(OUTPUT, "gtotree_all"), dirs_exist_ok=True)
ALN = (glob.glob(os.path.join(GT_OUT, "Aligned_SCGs*.faa")) + glob.glob(os.path.join(GT_OUT, "*.faa")))[0]
TREE_ALL = glob.glob(os.path.join(GT_OUT, "*.tre"))[0]
print("Alignment:", ALN); print("Tree (all):", TREE_ALL)
for f in glob.glob(os.path.join(GT_OUT, "*removed*")):
    print("Genomes removed by GToTree (too few genes found):", open(f).read()[:1500])

# %% 5) Representatives per working species (priority: complete > near-complete > fragmented)
order = {"completo": 0, "quase_completo": 1, "fragmentado": 2}
master["_ordem"] = master["conjunto_montagem"].map(order)
master["_qual"] = master["Completeness"] - 5 * master["Contamination"]
alignment_node = set()
with open(ALN) as f:
    for row in f:
        if row.startswith(">"):
            alignment_node.add(row[1:].strip())
cand = master[master["accession"].map(label).isin(alignment_node)]
reps = (cand.sort_values(["especie_trabalho", "_ordem", "_qual", "Contig_N50"],
                         ascending=[True, True, False, False])
            .groupby("especie_trabalho").head(1))
reps[["especie_trabalho", "accession", "conjunto_montagem", "Completeness", "Contamination", "Contig_N50"]] \
    .to_csv(os.path.join(OUTPUT, "representantes_especies.tsv"), sep="\t", index=False)
print(f"Species: {master['especie_trabalho'].nunique()} | representatives in the alignment: {len(reps)}")
print(reps["conjunto_montagem"].value_counts().to_string())

# Alignment with only the representatives + outgroup
keep = set(reps["accession"].map(label)) | {label(a) for a in OUTGROUP}
ALN_REPS = os.path.join(LOCAL, "alinhamento_representantes.faa")
with open(ALN) as fi, open(ALN_REPS, "w") as fo:
    write_ = False
    for row in fi:
        if row.startswith(">"):
            write_ = row[1:].strip() in keep
        if write_:
            fo.write(row)
print("Sequences in the representatives' alignment:", sum(1 for l in open(ALN_REPS) if l.startswith(">")))

# %% 6) IQ-TREE on the representatives: ModelFinder (BIC) + ML tree  — several hours
# Can run alone after cells 1–2 (uses the alignment stored on Drive). -bnni reduces UFBoot
# overestimation under model violation. Runs on Drive: rerunning resumes from the checkpoint.
IQ_DIR = os.path.join(OUTPUT, "iqtree_representatives"); os.makedirs(IQ_DIR, exist_ok=True)
ALN_DRIVE = os.path.join(IQ_DIR, "alinhamento_representantes.faa")
if "ALN_REPS" in globals() and os.path.exists(ALN_REPS):
    shutil.copy(ALN_REPS, ALN_DRIVE)
if not os.path.exists(ALN_DRIVE):
    raise FileNotFoundError("Representatives' alignment not found: run cells 3–5 first.")
iq = shutil.which("iqtree3") or shutil.which("iqtree2") or shutil.which("iqtree")
outgroup_ = ",".join(label(a) for a in OUTGROUP)
PREFIX = os.path.join(IQ_DIR, "especies_mfp")
cmd = [iq, "-s", ALN_DRIVE, "-m", "MFP", "-mset", "LG,WAG,JTT,Q.pfam,Q.yeast,Q.insect",
       "-mrate", "E,I,G,I+G,R", "-B", "1000", "-bnni", "-alrt", "1000",
       "-T", str(CPUS), "-o", outgroup_, "--prefix", PREFIX, "--seed", "12345"]
if os.path.exists(PREFIX + ".ckp.gz"):
    print("Checkpoint found: resuming.")
else:
    cmd.append("-redo")
run_(cmd, os.path.join(LOCAL if os.path.isdir(LOCAL) else IQ_DIR, "iqtree_mfp.log"))

# %% 7) Final trees with the original accessions (dots restored) and summary
# Reference = ML tree (.treefile, SH-aLRT/UFBoot labels); UFBoot consensus kept for the RF comparison.
def restore(path_in, path_out):
    txt = open(path_in).read()
    txt = re.sub(r"(GC[AF]_\d{9})_(\d+)", r"\1.\2", txt)
    open(path_out, "w").write(txt)

TREE_SPECIES = os.path.join(OUTPUT, "arvore_especies_iqtree_ufboot.tre")   # name kept: scripts 14–22 read this file
if os.path.exists(TREE_SPECIES) and not os.path.exists(os.path.join(OUTPUT, "arvore_especies_LGFG4_consenso_antiga.tre")):
    shutil.copy(TREE_SPECIES, os.path.join(OUTPUT, "arvore_especies_LGFG4_consenso_antiga.tre"))   # previous version
if "TREE_ALL" in globals():
    restore(TREE_ALL, os.path.join(OUTPUT, "arvore_todos_fasttree.tre"))
restore(PREFIX + ".treefile", TREE_SPECIES)
restore(PREFIX + ".contree", os.path.join(OUTPUT, "arvore_especies_iqtree_consenso.tre"))

rel = open(PREFIX + ".iqtree").read()
model = re.search(r"Best-fit model according to BIC:\s*(\S+)", rel)
print("Selected model (BIC):", model.group(1) if model else "see especies_mfp.iqtree")
subprocess.run([iq, "-rf", PREFIX + ".treefile", PREFIX + ".contree", "--prefix", PREFIX + "_rf", "-redo"],
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
if os.path.exists(PREFIX + "_rf.rfdist"):
    print("Robinson–Foulds, maximum likelihood vs. consensus:", open(PREFIX + "_rf.rfdist").read().split()[-1])

# node support in the ML tree (labels "SH-aLRT/UFBoot")
sup = [tuple(map(float, m.split("/"))) for m in re.findall(r"\)(\d+(?:\.\d+)?/\d+(?:\.\d+)?)", open(TREE_SPECIES).read())]
if sup:
    sh = pd.Series([a for a, b in sup]); uf = pd.Series([b for a, b in sup])
    print(f"Internal nodes: {len(sup)} | UFBoot ≥ 95: {(uf >= 95).mean():.0%} | SH-aLRT ≥ 80: {(sh >= 80).mean():.0%} | "
          f"both: {((uf >= 95) & (sh >= 80)).mean():.0%}")
print("Saved in 07_Phylogeny: arvore_especies_iqtree_ufboot.tre (ML), arvore_especies_iqtree_consenso.tre, "
      "arvore_especies_LGFG4_consenso_antiga.tre (previous version)")

# =============================================================================
# One FASTA per genome from the NCBI Datasets Micromonosporaceae download
# (GCF preferred, GCA as fallback; highest version).
# Input : 00_Dataset/micromonosporaceae_dataset.zip
# Output: 00_Dataset/micromonosporaceae_fasta_dataset.zip (+ selecao_genomas.csv inside)
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Mount Google Drive
from google.colab import drive
drive.mount('/content/drive')

# %% 2) Settings
import os, re, gzip, json, shutil, zipfile, csv
from collections import defaultdict

BASE_DIR    = "/content/drive/MyDrive/micromonospora_genome_mining/00_Dataset"
ZIP_INPUT = os.path.join(BASE_DIR, "micromonosporaceae_dataset.zip")
OUTPUT_NAME  = "micromonosporaceae_fasta_dataset"

WORK_DIR    = "/content/work"                       # local (faster than Drive)
EXTRACT_DIR = os.path.join(WORK_DIR, "extraido")
OUTPUT_DIR   = os.path.join(WORK_DIR, OUTPUT_NAME)

FASTA_EXT = (".fna", ".fa", ".fasta", ".fas", ".fna.gz", ".fa.gz", ".fasta.gz", ".fas.gz")
ACC_RE    = re.compile(r"(GC[AF])_(\d{9})\.(\d+)")

IGNORE = ("cds_from_genomic", "rna_from_genomic", "protein", "rna.fna", "cds.fna")  # non-genome FASTAs

shutil.rmtree(WORK_DIR, ignore_errors=True)
os.makedirs(EXTRACT_DIR); os.makedirs(OUTPUT_DIR)

# %% 3) Copy and unzip the archive
zip_local = os.path.join(WORK_DIR, "dataset.zip")
shutil.copy(ZIP_INPUT, zip_local)
with zipfile.ZipFile(zip_local) as z:
    z.extractall(EXTRACT_DIR)
os.remove(zip_local)

# %% 4) Locate the FASTAs and identify the accession of each
def is_genomic_fasta(name_):
    n = name_.lower()
    return n.endswith(FASTA_EXT) and not any(x in n for x in IGNORE)

def acc_from_file(path):
    """Look for the accession in the file name; if absent, in the parent folders."""
    for part in [os.path.basename(path)] + path.split(os.sep)[::-1]:
        m = ACC_RE.search(part)
        if m:
            return m.group(0), m.group(1), m.group(2), int(m.group(3))
    return None

fastas = []   # (path, accession, GCF/GCA prefix, number, version, genome folder)
no_acc = []
for root, _, files in os.walk(EXTRACT_DIR):
    for file in files:
        if is_genomic_fasta(file):
            path_ = os.path.join(root, file)
            info = acc_from_file(path_)
            if info:
                fastas.append((path_, *info, root))
            else:
                no_acc.append(path_)

print(f"Genomic FASTAs found: {len(fastas)}")
if no_acc:
    print(f"WARNING: {len(no_acc)} FASTA(s) without an accession in the name/path were ignored:")
    for s in no_acc[:10]: print("  ", s)

# %% 5) GCA <-> GCF pairing
# a) pairs listed in the NCBI Datasets report (assembly_data_report.jsonl)
pairs = {}
for root, _, files in os.walk(EXTRACT_DIR):
    for file in files:
        if file.endswith("assembly_data_report.jsonl"):
            with open(os.path.join(root, file)) as f:
                for row in f:
                    try:
                        d = json.loads(row)
                    except json.JSONDecodeError:
                        continue
                    a = d.get("accession")
                    p = d.get("pairedAccession") or d.get("assemblyInfo", {}).get("pairedAssembly", {}).get("accession")
                    if a and p:
                        pairs[a] = p; pairs[p] = a

# b) union-find: same genome folder, same 9-digit number (GCA_006489195 = GCF_006489195) or paired
parent = {}
def find(x):
    parent.setdefault(x, x)
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
def merge(a, b): parent[find(a)] = find(b)

by_folder = defaultdict(list)
for path_, acc, pref, num, ver, folder in fastas:
    merge(acc, "NUM_" + num)
    by_folder[folder].append(acc)
for folder, accs in by_folder.items():
    for a in accs[1:]:
        merge(accs[0], a)
for a, p in pairs.items():
    if a in parent or p in parent:
        merge(a, p)

groups = defaultdict(list)
for item in fastas:
    groups[find(item[1])].append(item)

# %% 6) Choose 1 file per genome: GCF (highest version) > GCA (highest version)
report = []
for _, items in groups.items():
    gcf = sorted([i for i in items if i[2] == "GCF"], key=lambda i: i[4], reverse=True)
    gca = sorted([i for i in items if i[2] == "GCA"], key=lambda i: i[4], reverse=True)
    path_, acc, pref = (gcf[0] if gcf else gca[0])[:3]

    dest = os.path.join(OUTPUT_DIR, f"{acc}.fasta")
    if path_.lower().endswith(".gz"):
        with gzip.open(path_, "rb") as fi, open(dest, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    else:
        shutil.copy(path_, dest)

    report.append({
        "arquivo_final": os.path.basename(dest),
        "fonte": pref,
        "GCF_disponiveis": ";".join(i[1] for i in gcf),
        "GCA_disponiveis": ";".join(i[1] for i in gca),
        "arquivo_original": os.path.relpath(path_, EXTRACT_DIR),
    })

report.sort(key=lambda r: r["arquivo_final"])
with open(os.path.join(OUTPUT_DIR, "selecao_genomas.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=report[0].keys())
    w.writeheader(); w.writerows(report)

n_gcf = sum(r["fonte"] == "GCF" for r in report)
print(f"\nGenomes: {len(report)} | using GCF: {n_gcf} | using GCA (no GCF): {len(report) - n_gcf}")

# %% 7) Build the final zip and upload it to the same Drive folder
zip_final_local = shutil.make_archive(os.path.join(WORK_DIR, OUTPUT_NAME), "zip",
                                      root_dir=WORK_DIR, base_dir=OUTPUT_NAME)
drive_dest = os.path.join(BASE_DIR, OUTPUT_NAME + ".zip")
shutil.copy(zip_final_local, drive_dest)
print(f"Done! {drive_dest} ({os.path.getsize(drive_dest)/1e6:.1f} MB)")

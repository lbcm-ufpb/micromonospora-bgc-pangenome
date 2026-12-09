# =============================================================================
# NCBI assembly metadata for the 1,308 Micromonospora genomes: assembly level,
# sequencing technology, assembler, dates, strain and BioSample attributes.
# Source: assembly_data_report.jsonl in the original zip; anything missing is
# fetched with the NCBI Datasets CLI.
# Inputs : 00_Dataset/micromonosporaceae_dataset.zip, 01_dRep/drep_micromonospora_genomas.tsv
# Output : 00_Dataset/info_assemblies_ncbi.tsv
# Google Colab; each "# %%" is a cell.
# =============================================================================

# %% 1) Mount Drive and configure
from google.colab import drive
drive.mount('/content/drive')

import os, io, json, zipfile, subprocess
import pandas as pd

PROJECT  = "/content/drive/MyDrive/micromonospora_genome_mining"
ZIP_ORIGINAL = os.path.join(PROJECT, "00_Dataset", "micromonosporaceae_dataset.zip")
DREP_TSV = os.path.join(PROJECT, "01_dRep", "drep_micromonospora_genomas.tsv")
OUTPUT    = os.path.join(PROJECT, "00_Dataset", "info_assemblies_ncbi.tsv")

targets = set(pd.read_csv(DREP_TSV, sep="\t")["accession"])
print(f"Genomes of interest: {len(targets)}")

# %% 2) Read the .jsonl reports present inside the original zip
records = {}
with zipfile.ZipFile(ZIP_ORIGINAL) as z:
    for n in [n for n in z.namelist() if n.endswith("assembly_data_report.jsonl")]:
        for row in io.TextIOWrapper(z.open(n), encoding="utf-8"):
            try:
                d = json.loads(row)
            except json.JSONDecodeError:
                continue
            for acc in (d.get("accession"), d.get("pairedAccession")):
                if acc:
                    records.setdefault(acc, d)

missing = sorted(a for a in targets if a not in records)
print(f"Found in zip: {len(targets) - len(missing)} | missing: {len(missing)}")

# %% 3) Fetch anything missing with the NCBI Datasets CLI
if missing:
    !wget -q https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets -O /usr/local/bin/datasets
    !chmod +x /usr/local/bin/datasets
    items_ = "/content/faltam.txt"
    open(items_, "w").write("\n".join(missing) + "\n")
    r = subprocess.run(["datasets", "summary", "genome", "accession", "--inputfile", items_,
                        "--as-json-lines"], capture_output=True, text=True)
    if r.returncode != 0:
        print("datasets warning:", r.stderr[-1000:])
    for row in r.stdout.splitlines():
        try:
            d = json.loads(row)
        except json.JSONDecodeError:
            continue
        for acc in (d.get("accession"), d.get("pairedAccession")):
            if acc:
                records.setdefault(acc, d)
    missing = sorted(a for a in targets if a not in records)
    print(f"Still missing after datasets: {len(missing)}", missing[:10])

# %% 4) Build the table
def attribute(bs, *names_):
    for a in bs.get("attributes", []):
        if a.get("name") in names_ and a.get("value"):
            return a["value"]
    return ""

rows = []
for acc in sorted(targets):
    d = records.get(acc)
    if d is None:
        rows.append({"accession": acc}); continue
    ai = d.get("assemblyInfo", {})
    bs = ai.get("biosample", {})
    st = d.get("assemblyStats", {})
    org = d.get("organism", {})
    rows.append({
        "accession": acc,
        "accession_no_relatorio": d.get("accession", ""),
        "nivel_montagem": ai.get("assemblyLevel", ""),
        "status": ai.get("assemblyStatus", ""),
        "tecnologia_sequenciamento": ai.get("sequencingTech", ""),
        "metodo_montagem": ai.get("assemblyMethod", ""),
        "data_publicacao": ai.get("releaseDate", ""),
        "submissor": ai.get("submitter", ""),
        "organismo_ncbi": org.get("organismName", ""),
        "linhagem": org.get("infraspecificNames", {}).get("strain", "") or attribute(bs, "strain"),
        "contigs_ncbi": st.get("numberOfContigs", ""),
        "N50_contig_ncbi": st.get("contigN50", ""),
        "biosample": bs.get("accession", ""),
        "fonte_isolamento": attribute(bs, "isolation_source", "isolation source"),
        "local": attribute(bs, "geo_loc_name", "geographic location", "country"),
        "hospedeiro": attribute(bs, "host"),
        "data_coleta": attribute(bs, "collection_date", "collection date"),
        "tipo_amostra": attribute(bs, "sample_type", "env_broad_scale", "env_medium"),
    })

tab = pd.DataFrame(rows)
tab.to_csv(OUTPUT, sep="\t", index=False)
print(f"\nSaved to: {OUTPUT}")
print(tab["nivel_montagem"].value_counts(dropna=False).to_string())
print("\nMost common technologies:")
print(tab["tecnologia_sequenciamento"].fillna("").replace("", "not reported").value_counts().head(8).to_string())

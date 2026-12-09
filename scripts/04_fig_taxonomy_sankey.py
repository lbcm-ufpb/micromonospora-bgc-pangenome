# =============================================================================
# Supplementary figure: reclassification of Micromonosporaceae genomes (NCBI → GTDB R232)
#   - Flows reaching Micromonospora (GTDB) in purple; NCBI "Micromonospora" genomes that
#     GTDB places in other genera (excluded from the study) in orange; the rest in grey
#   - Small genera (< MIN_GENOMES) with no link to Micromonospora become "Other genera"
#   - Outputs in 01_GTDB/: FigS_taxonomy_sankey.png and .pdf (vector) + flow table
# =============================================================================

# %% 1) Settings
import subprocess, sys
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "kaleido==0.2.1.post1"], check=False)

import zipfile, json, io, os
import pandas as pd
import plotly.graph_objects as go

PROJECT     = "/content/drive/MyDrive/micromonospora_genome_mining"
ZIP_NCBI    = os.path.join(PROJECT, "00_Dataset", "micromonosporaceae_dataset.zip")
GTDB_TSV    = os.path.join(PROJECT, "01_GTDB", "gtdbtk_output", "gtdbtk.bac120.summary.tsv")
OUTPUT       = os.path.join(PROJECT, "01_GTDB")
MIN_GENOMES = 5                       # genera smaller than this (and with no link to Micromonospora) are grouped
FOCUS        = "Micromonospora"

# %% 2) NCBI genus of each genome (report inside the NCBI Datasets zip)
with zipfile.ZipFile(ZIP_NCBI) as z:
    names_ = z.namelist()
    jsonl = next((f for f in names_ if f.endswith("assembly_data_report.jsonl")), None)
    tsv = next((f for f in names_ if f.endswith("data_summary.tsv")), None)
    if jsonl:
        with z.open(jsonl) as f:
            ncbi = pd.DataFrame([{"accession": (r := json.loads(l)).get("accession", ""),
                                  "organismo": r.get("organism", {}).get("organismName", "")} for l in f])
    elif tsv:
        with z.open(tsv) as f:
            ncbi = pd.read_csv(io.TextIOWrapper(f), sep="\t").rename(
                columns={"Assembly Accession": "accession", "Organism Name": "organismo"})
    else:
        raise FileNotFoundError("NCBI report not found in the zip")
ncbi["genero_ncbi"] = (ncbi["organismo"].astype(str).str.split().str[0]
                       .replace({"Micromonosporaceae": "Unclassified Micromonosporaceae"}))

# %% 3) GTDB genus of each genome
gtdb = pd.read_csv(GTDB_TSV, sep="\t")
gtdb["accession"] = gtdb["user_genome"].astype(str).str.replace(r"^user_", "", regex=True)
gtdb["genero_gtdb"] = gtdb["classification"].astype(str).str.extract(r"g__([^;]*)")[0].fillna("").replace("", "Unclassified")

d = gtdb[["accession", "genero_gtdb"]].merge(ncbi[["accession", "genero_ncbi"]], on="accession")
print(f"Genomes with both classifications: {len(d)}")
if d.empty:
    raise SystemExit("No genomes in common: check the identifiers")

# %% 4) Group small genera with no link to Micromonospora
n_ncbi, n_gtdb = d["genero_ncbi"].value_counts(), d["genero_gtdb"].value_counts()
link_ncbi = set(d.loc[d["genero_gtdb"] == FOCUS, "genero_ncbi"])      # sources that reach GTDB Micromonospora
link_gtdb = set(d.loc[d["genero_ncbi"] == FOCUS, "genero_gtdb"])      # destinations of NCBI "Micromonospora"
d["no_ncbi"] = [g if (n_ncbi[g] >= MIN_GENOMES or g in link_ncbi) else "Other genera" for g in d["genero_ncbi"]]
d["no_gtdb"] = [g if (n_gtdb[g] >= MIN_GENOMES or g in link_gtdb) else "Other genera" for g in d["genero_gtdb"]]
flow = d.groupby(["no_ncbi", "no_gtdb"]).size().reset_index(name="genomas")
flow.to_csv(os.path.join(OUTPUT, "FigS_taxonomy_sankey_fluxos.tsv"), sep="\t", index=False)
print("\nGenomes reaching Micromonospora in GTDB, by NCBI genus:")
print(d[d["genero_gtdb"] == FOCUS]["genero_ncbi"].value_counts().to_string())
outside = d[(d["genero_ncbi"] == FOCUS) & (d["genero_gtdb"] != FOCUS)]
print(f"\nNCBI 'Micromonospora' genomes outside g__Micromonospora in GTDB: {len(outside)}")
print(outside["genero_gtdb"].value_counts().to_string())

# %% 5) Diagram
def order(col):   # largest first, "Other genera" last
    v = d[col].value_counts()
    return [g for g in v.index if g != "Other genera"] + (["Other genera"] if "Other genera" in v.index else [])
left_, dir_ = order("no_ncbi"), order("no_gtdb")
ids = {("L", g): i for i, g in enumerate(left_)}
ids.update({("R", g): len(left_) + i for i, g in enumerate(dir_)})
n_left, n_right = d["no_ncbi"].value_counts(), d["no_gtdb"].value_counts()
labels = [f"{g} ({n_left[g]})" for g in left_] + [f"{g} ({n_right[g]})" for g in dir_]

PURPLE, LIGHT_PURPLE, ORANGE, GREY = "#6a3d9a", "#b39ddb", "#e6550d", "#bdbdbd"
node_colour = [LIGHT_PURPLE if g in link_ncbi else GREY for g in left_] + \
         [PURPLE if g == FOCUS else (ORANGE if g in link_gtdb else GREY) for g in dir_]
def flow_colour(o, t):
    if t == FOCUS: return "rgba(106, 61, 154, 0.45)"                # reaches Micromonospora (GTDB)
    if o == FOCUS: return "rgba(230, 85, 13, 0.55)"                 # excluded NCBI "Micromonospora"
    return "rgba(190, 190, 190, 0.35)"

fig = go.Figure(go.Sankey(
    arrangement="snap",
    node=dict(pad=18, thickness=16, line=dict(color="black", width=0.4), label=labels, color=node_colour),
    link=dict(source=[ids[("L", o)] for o in flow["no_ncbi"]], target=[ids[("R", t)] for t in flow["no_gtdb"]],
              value=flow["genomas"], color=[flow_colour(o, t) for o, t in zip(flow["no_ncbi"], flow["no_gtdb"])])))
fig.update_layout(
    title=dict(text="Reclassification of Micromonosporaceae genomes from NCBI to GTDB R232 taxonomy", x=0.5),
    font=dict(family="Arial", size=12), width=1000, height=1050, margin=dict(l=20, r=20, t=90, b=20),
    annotations=[dict(x=0, y=1.035, xref="paper", yref="paper", text="<b>NCBI genus</b>", showarrow=False, xanchor="left"),
                 dict(x=1, y=1.035, xref="paper", yref="paper", text="<b>GTDB R232 genus</b>", showarrow=False, xanchor="right")])
fig.show()
for ext in ("png", "pdf"):
    fig.write_image(os.path.join(OUTPUT, f"FigS_taxonomy_sankey.{ext}"), scale=3 if ext == "png" else 1)
print("\nSaved:", os.path.join(OUTPUT, "FigS_taxonomy_sankey.png"), "and .pdf")

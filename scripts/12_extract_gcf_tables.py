# =============================================================================
# Extracts compact tables from the BiG-SCAPE 2 and BiG-SLiCE 2 databases (script 11):
#   06_GCFs/bigscape_familias.tsv           — each BGC (and MIBiG entry) with its family, per cutoff
#   06_GCFs/bigscape_mibig_mais_proximo.tsv — for each of our BGCs, the closest MIBiG entry
#   06_GCFs/bigslice_tsv/*.tsv              — exported by BiG-SLiCE itself (script 11, cell A5)
# Uses /content/gcf_work; if absent, cell 1 recovers the databases from the .tar.gz in 06_GCFs.
# =============================================================================

# %% 1) Locate the databases (or recover them from Drive)
import os, glob, sqlite3, tarfile
import pandas as pd

PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
OUTPUT   = os.path.join(PROJECT, "06_GCFs")
LOCAL   = "/content/gcf_work"

def find_db(default_, package, required=True):
    found = glob.glob(default_, recursive=True)
    if not found and os.path.exists(os.path.join(OUTPUT, package)):
        print("Recovering", package, "from Drive...")
        with tarfile.open(os.path.join(OUTPUT, package)) as t:
            t.extractall(LOCAL, filter="data")
        found = glob.glob(default_, recursive=True)
    if not found:
        if required:
            raise FileNotFoundError(f"database not found: {default_}")
        print(f"Warning: {package} not found; continuing with the exported tables only.")
        return None
    return found[0]

DB_SC = find_db(os.path.join(LOCAL, "bigscape_output", "*.db"), "bigscape_output.tar.gz")
# the BiG-SLiCE database is optional: the exported tables (cell A5) already contain what is needed
DB_SL = find_db(os.path.join(LOCAL, "bigslice_output", "result", "data.db"), "bigslice_output.tar.gz",
                 required=False)
print("BiG-SCAPE:", DB_SC); print("BiG-SLiCE:", DB_SL)

# %% 2) BiG-SCAPE: families of each record, per cutoff
con = sqlite3.connect(DB_SC)
run = pd.read_sql("select * from run", con)
input_dir = run["input_dir"].iloc[0]
print(run[["label", "mibig_version", "record_type", "classify", "alignment_mode",
           "extend_strategy", "cutoffs"]].T.to_string())

fam = pd.read_sql("""
    select g.path, g.organism, r.id as record_id, r.record_number, r.record_type,
           r.category, r.product, r.contig_edge, r.merged,
           f.id as family_id, f.cutoff, f.bin_label, f.center_id
    from bgc_record r
    join gbk g                on g.id = r.gbk_id
    join bgc_record_family rf on rf.record_id = r.id
    join family f             on f.id = rf.family_id
""", con)
# MIBiG entries are named "BGC0000001..."; ours are "<contig>.regionNNN.gbk"
fam["mibig"] = fam["path"].map(os.path.basename).str.match(r"^BGC\d{7}")
fam["arquivo_regiao"] = fam["path"].map(os.path.basename)
fam["accession"] = fam["path"].map(lambda p: os.path.basename(os.path.dirname(p))).where(~fam["mibig"], "")
fam = fam.drop(columns="path")
fam.to_csv(os.path.join(OUTPUT, "bigscape_familias.tsv"), sep="\t", index=False)
print(f"\nbigscape_familias.tsv: {len(fam)} rows | our records: {(~fam['mibig']).sum()} | MIBiG: {fam['mibig'].sum()}")
print(fam.groupby(["cutoff", "mibig"])["family_id"].nunique().rename("families").to_string())

# %% 3) BiG-SCAPE: closest MIBiG entry for each of our BGCs (smallest distance)
rec_mibig = set(fam.loc[fam["mibig"], "record_id"])
rec_nosso = set(fam.loc[~fam["mibig"], "record_id"])
dist = pd.read_sql("select record_a_id, record_b_id, distance from distance", con)
a_m = dist["record_a_id"].isin(rec_mibig); b_m = dist["record_b_id"].isin(rec_mibig)
x = pd.concat([
    dist[~a_m & b_m].rename(columns={"record_a_id": "record_id", "record_b_id": "mibig_record_id"}),
    dist[a_m & ~b_m].rename(columns={"record_b_id": "record_id", "record_a_id": "mibig_record_id"}),
])
x = x[x["record_id"].isin(rec_nosso)]
next_ = x.loc[x.groupby("record_id")["distance"].idxmin()]
names_ = fam.loc[fam["mibig"], ["record_id", "arquivo_regiao"]].drop_duplicates("record_id") \
           .rename(columns={"record_id": "mibig_record_id", "arquivo_regiao": "mibig_arquivo"})
next_ = next_.merge(names_, on="mibig_record_id", how="left")
info = fam.loc[~fam["mibig"], ["record_id", "accession", "arquivo_regiao"]].drop_duplicates("record_id")
next_ = info.merge(next_, on="record_id", how="left")      # BGCs with no edge to MIBiG are left empty
next_.to_csv(os.path.join(OUTPUT, "bigscape_mibig_mais_proximo.tsv"), sep="\t", index=False)
print(f"\nbigscape_mibig_mais_proximo.tsv: {len(next_)} BGCs | with at least one edge to MIBiG: {next_['distance'].notna().sum()}")
con.close()

# %% 4) BiG-SLiCE: check the exported tables and the threshold used
tsv = os.path.join(OUTPUT, "bigslice_tsv")
print("\nBiG-SLiCE tables on Drive:", sorted(os.listdir(tsv)) if os.path.isdir(tsv) else "not found")
rm = os.path.join(tsv, "run_metadata.tsv")
if os.path.exists(rm):
    print(open(rm).read()[:1500])
if DB_SL:
    con = sqlite3.connect(DB_SL)
    print(pd.read_sql("select * from clustering", con).T.to_string())
    print(pd.read_sql("select rank, count(*) n, avg(membership_value) media, max(membership_value) maximo "
                      "from gcf_membership group by rank", con).to_string(index=False))
    con.close()

# %% 5) Sizes of the files to send
for f in ["bigscape_familias.tsv", "bigscape_mibig_mais_proximo.tsv",
          "bigslice_tsv/bgc_metadata.tsv", "bigslice_tsv/gcf_membership.tsv", "bigslice_tsv/run_metadata.tsv"]:
    p = os.path.join(OUTPUT, f)
    print(f"{f}: {os.path.getsize(p)/1e6:.1f} MB" if os.path.exists(p) else f"{f}: not found")

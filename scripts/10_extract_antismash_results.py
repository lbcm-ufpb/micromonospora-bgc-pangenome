# =============================================================================
# From the 1,308 antiSMASH results:
#   1) per region: best and second KnownClusterBlast MIBiG hits (HTML % similarity),
#      best ClusterCompare hit, antiSMASH categories and similarity class
#   2) one archive with all region .gbk files (input for BiG-SCAPE / BiG-SLiCE)
# Inputs : 03_antiSMASH/<acc>.tar.gz, 03_antiSMASH/resumo_antismash_regioes.tsv
# Outputs: 05_BGCs/regioes_antismash_mibig.tsv, 05_BGCs/regioes_antismash_gbk.tar.gz
# Google Colab; each "# %%" is a cell (~1-2 h, Drive reads are the bottleneck).
# =============================================================================

# %% 1) Settings
from google.colab import drive
drive.mount('/content/drive')

import os, re, glob, json, shutil, tarfile
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

PROJECT   = "/content/drive/MyDrive/micromonospora_genome_mining"
AS_DIR    = os.path.join(PROJECT, "03_antiSMASH")
OUTPUT     = os.path.join(PROJECT, "05_BGCs")
os.makedirs(OUTPUT, exist_ok=True)

LOCAL     = "/content/extrair_as"
GBK_DIR   = os.path.join(LOCAL, "regioes_gbk")      # one subdirectory per genome
CACHE     = os.path.join(LOCAL, "cache")            # 1 table per genome (allows resuming)
os.makedirs(GBK_DIR, exist_ok=True); os.makedirs(CACHE, exist_ok=True)
N_THREADS = 8

# KnownClusterBlast similarity bins (the same as Mohite et al., 2025)
HIGH, MEAN = 80, 50

# %% 2) Function that reads one antiSMASH result
def best_cc(region_cc):
    """Best ClusterCompare (MIBiG) hit for a region: (accession, score)."""
    if not region_cc:
        return "", None
    tab = region_cc.get("RegionToRegion_RiQ") or next(iter(region_cc.values()), {})
    scores = tab.get("scores_by_region", {})
    if not scores:
        return "", None
    key, value_ = max(scores.items(), key=lambda kv: kv[1])
    return key.split(":")[0], round(float(value_), 3)

def to_process(acc):
    cache = os.path.join(CACHE, acc + ".tsv")
    if os.path.exists(cache):
        return pd.read_csv(cache, sep="\t")
    dest = os.path.join(GBK_DIR, acc)
    os.makedirs(dest, exist_ok=True)
    content = None
    with tarfile.open(os.path.join(AS_DIR, acc + ".tar.gz"), "r:gz") as t:
        for m in t:                                   # sequential read
            name_ = os.path.basename(m.name)
            if m.name.count("/") != 1 or not m.isfile():
                continue
            if re.search(r"\.region\d+\.gbk$", name_):
                with t.extractfile(m) as fi, open(os.path.join(dest, name_), "wb") as fo:
                    shutil.copyfileobj(fi, fo)
            elif name_ == acc + ".json":
                content = json.load(t.extractfile(m))
    if content is None:
        raise RuntimeError(f"{acc}: .json not found")
    rows = []
    for rec in content["records"]:
        if not rec.get("areas"):
            continue
        mods = rec.get("modules", {})
        kc = (mods.get("antismash.modules.clusterblast") or {}).get("knowncluster") or {}
        kcb = {str(x["region_number"]): x for x in kc.get("results", [])}
        cc = ((mods.get("antismash.modules.cluster_compare") or {})
              .get("db_results", {}).get("MIBiG", {}).get("by_region", {}))
        for i, area in enumerate(rec["areas"], 1):
            num = str(i)
            rank = kcb.get(num, {}).get("ranking") or []
            top = rank[0] if rank else None
            seg = rank[1] if len(rank) > 1 else None
            cc_acc, cc_score = best_cc(cc.get(num))
            protos = list((area.get("protoclusters") or {}).values())
            cats = sorted({p.get("category", "") for p in protos if p.get("category")})
            rows.append({
                "accession": acc,
                "arquivo_regiao": f"{rec['id']}.region{i:03d}.gbk",
                # antiSMASH's own categories (PKS, NRPS, RiPP, terpene, other...)
                "categorias_antismash": ";".join(cats),
                "classe_antismash": cats[0] if len(cats) == 1 else ("híbrido: " + "+".join(cats) if cats else ""),
                "n_protoclusters": len(protos),
                "kcb_mibig": top[0]["accession"] if top else "",
                "kcb_composto": top[0]["description"] if top else "",
                "kcb_tipo": top[0]["cluster_type"] if top else "",
                "kcb_similaridade": int(top[1]["similarity"]) if top else 0,
                "kcb_genes_core": int(top[1]["core_gene_hits"]) if top else 0,
                "kcb_2_composto": seg[0]["description"] if seg else "",
                "kcb_2_similaridade": int(seg[1]["similarity"]) if seg else None,
                "cc_mibig": cc_acc,
                "cc_score": cc_score,
            })
    df = pd.DataFrame(rows)
    df.to_csv(cache, sep="\t", index=False)
    return df

# %% 3) Run on all genomes (can be interrupted and rerun: resumes from the cache)
accs = sorted(os.path.basename(f)[:-7] for f in glob.glob(os.path.join(AS_DIR, "*.tar.gz")))
print(f"antiSMASH results: {len(accs)}")
tables, errors = [], []
with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
    futures = {ex.submit(to_process, a): a for a in accs}
    for i, fut in enumerate(as_completed(futures), 1):
        try:
            tables.append(fut.result())
        except Exception as e:
            errors.append(futures[fut]); print("ERROR", futures[fut], str(e)[:200])
        if i % 100 == 0:
            print(f"{i}/{len(accs)}")
kcb = pd.concat(tables, ignore_index=True)
print(f"Regions extracted: {len(kcb)} | genomes with errors: {len(errors)}")

# %% 4) Merge with the region table and classify
reg = pd.read_csv(os.path.join(AS_DIR, "resumo_antismash_regioes.tsv"), sep="\t")
tab = reg.merge(kcb, on=["accession", "arquivo_regiao"], how="left")
missing_now = tab["kcb_similaridade"].isna().sum()
print(f"Regions without a match in the .json: {missing_now}")
if missing_now: print("WARNING: these regions would be classed as possibly novel (similarity filled with 0); check them")

def knowledge_class(s):
    if s >= HIGH:  return "conhecido (≥80%)"
    if s >= MEAN: return "parcialmente conhecido (50–79%)"
    return "possivelmente novo (<50%)"
tab["conhecimento"] = tab["kcb_similaridade"].fillna(0).map(knowledge_class)
tab.to_csv(os.path.join(OUTPUT, "regioes_antismash_mibig.tsv"), sep="\t", index=False)

print("\nRegion classification by KnownClusterBlast:")
print(tab["conhecimento"].value_counts().to_string())
print("\nComplete regions only (not on a contig edge):")
print(tab.loc[~tab["contig_edge"], "conhecimento"].value_counts().to_string())
print("\nantiSMASH categories per region:")
print(tab["classe_antismash"].value_counts().head(15).to_string())
print("\nMost frequent known compounds (≥80%):")
print(tab.loc[tab["kcb_similaridade"] >= HIGH, "kcb_composto"].value_counts().head(20).to_string())

# %% 5) Single archive with the region .gbk files (input for BiG-SCAPE / BiG-SLiCE)
n_gbk = sum(len(fs) for _, _, fs in os.walk(GBK_DIR))
print(f"\nRegion .gbk files: {n_gbk} (expected: {len(reg)})")
package = shutil.make_archive(os.path.join(LOCAL, "regioes_antismash_gbk"), "gztar",
                             root_dir=LOCAL, base_dir="regioes_gbk")
shutil.copy(package, OUTPUT)
print(f"Done! Files in {OUTPUT}:")
print("  regioes_antismash_mibig.tsv  (one row per BGC, with MIBiG and contig edge)")
print(f"  regioes_antismash_gbk.tar.gz ({os.path.getsize(package)/1e9:.2f} GB)")

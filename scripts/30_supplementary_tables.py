# =============================================================================
# Supplementary tables S1-S9 for the manuscript (one Excel workbook, one sheet per table, English headers and values)
#   S1 Genomes                : the 1,308 genomes with taxonomy, quality, assembly class, BGC counts and BioSample data
#   S2 Provisional species    : provisional species (script 28)
#   S3 Assembly level x class : NCBI assembly level vs. assembly class defined here
#   S4 Lineage weighting      : per-genome statistics unweighted, weighted 1/n by 99.5% ANI cluster, species means (script 16)
#   S5 Prioritised GCFs       : the prioritised GCFs (script 18)
#   S6 Detected compounds     : compounds detected by KnownClusterBlast with MIBiG activity class (scripts 20 and 23)
#   S7 Chemical exploration   : one row per working species (script 21)
#   S8 Validation             : in-house statistical procedures vs. independent references (scripts 27 and 22)
#   S9 Synteny pairs          : pairs of genomes compared in the synteny analysis (scripts 24 and 25)
# Titles and legends are in the manuscript; the workbook holds only the tables. A table whose input is missing is
# skipped and reported.
# Inputs : 04_Quality/tabela_mestre_genomas.tsv, 00_Dataset/micromonospora_HQ_fasta_dataset.zip (GC content),
#          00_Dataset/info_assemblies_ncbi.tsv (optional), 01_dRep/Table_S_provisional_species.tsv,
#          10_Bioprospecting/candidatos_gcfs.tsv, 11_KnownChemistry/ (exploracao_quimica_por_especie.tsv, bioatividade_compostos.tsv,
#          compostos_mibig_detectados.tsv, exploracao_filogenetica_*), 12_Robustness/validacao_estatistica.tsv,
#          04_Quality/sensibilidade_pesos_drep.tsv, 11_KnownChemistry/synteny/ (sintenia_pares.tsv, sintenia_recortes.tsv)
# Output : 13_Supplementary/Supplementary_Tables.xlsx (+ one TSV per table)
# =============================================================================

# %% 1) Settings
import os, re, zipfile
import pandas as pd

try:
    from google.colab import drive
    drive.mount('/content/drive')
    PROJECT = "/content/drive/MyDrive/micromonospora_genome_mining"
except ImportError:
    PROJECT = os.environ.get("PROJETO", "micromonospora_genome_mining")

OUTPUT = os.path.join(PROJECT, "13_Supplementary"); os.makedirs(OUTPUT, exist_ok=True)
NUMBERS = {"genomes": "S1", "provisional": "S2", "levels": "S3", "weighting": "S4", "priority": "S5",
           "status": "S6", "exploration": "S7", "validation": "S8", "synteny": "S9"}       # order of first citation; edit if it changes
CLASS = {"completo": "Closed", "quase_completo": "Highly contiguous draft", "fragmentado": "Fragmented draft"}
def read_(*parts):
    file = os.path.join(PROJECT, *parts)
    if os.path.exists(file): return pd.read_csv(file, sep="\t")
    print("  not found:", file); return None
yes_no = lambda x: x.map({True: "yes", False: "no", "True": "yes", "False": "no"}).fillna(x)
master = read_("04_Quality", "tabela_mestre_genomas.tsv")

# %% 1b) Table S1 - genomes
tab_g = None
if master is not None:
    m = master.copy()
    ncbi = read_("00_Dataset", "info_assemblies_ncbi.tsv")
    if ncbi is not None and "organismo_ncbi" in ncbi:
        m = m.merge(ncbi[["accession", "organismo_ncbi"]].drop_duplicates("accession"), on="accession", how="left")
    def col(c, f=lambda x: x):
        return f(m[c]) if c in m else pd.Series(pd.NA, index=m.index)
    # GC content computed from the genome FASTA (CheckM2 rounds it to two decimals of a fraction, i.e. whole %);
    # cached in 04_Quality/gc_fasta.tsv after the first run (reading the 1,308 genomes takes a few minutes)
    gc_file = os.path.join(PROJECT, "04_Quality", "gc_fasta.tsv")
    zip_filtered = os.path.join(PROJECT, "00_Dataset", "micromonospora_HQ_fasta_dataset.zip")
    if not os.path.exists(gc_file) and os.path.exists(zip_filtered):
        gc_lines = []
        with zipfile.ZipFile(zip_filtered) as z:
            for name__ in z.namelist():
                if not name__.endswith(".fasta"): continue
                gcn = at = 0
                with z.open(name__) as fh:
                    for line in fh:
                        if line.startswith(b">"): continue
                        line = line.strip().upper()
                        gcn += line.count(b"G") + line.count(b"C"); at += line.count(b"A") + line.count(b"T")
                gc_lines.append({"accession": os.path.basename(name__)[:-6], "gc_fasta": 100 * gcn / max(1, gcn + at)})
        pd.DataFrame(gc_lines).to_csv(gc_file, sep="\t", index=False)
        print(f"GC content computed from {len(gc_lines)} FASTA files")
    if os.path.exists(gc_file):
        m = m.merge(pd.read_csv(gc_file, sep="\t"), on="accession", how="left")
        gc = m["gc_fasta"]
    else:
        print("  GC from FASTA not available: using CheckM2 (whole %)")
        gc = pd.to_numeric(col("GC_Content"), errors="coerce")
        gc = gc * 100 if gc.dropna().median() < 1 else gc                 # CheckM2 reports a fraction
    NULLS = r"(?i)^\s*(|missing|not applicable|not collected|not provided|not available|unknown|n/?a|none|null|-|restricted access)\s*$"
    text_ = lambda x: x.astype(object).where(x.notna(), "—").astype(str).replace(NULLS, "—", regex=True)
    tab_g = pd.DataFrame({
        "Accession": m["accession"],
        "NCBI organism name": text_(col("organismo_ncbi")),
        "GTDB species (R232)": text_(col("especie_gtdb")),
        "Working species": m["especie_trabalho"],
        "Species cluster (95% ANI)": col("cluster_95"),
        "Lineage cluster (99.5% ANI)": col("cluster_99.5"),
        "Lineage representative": yes_no(col("eh_representante")),
        "Strain": text_(col("linhagem")),
        "NCBI assembly level": col("nivel_montagem"),
        "Assembly class": col("conjunto_montagem").map(CLASS),
        "High-contiguity set": yes_no(col("usar_contagem_BGCs")),
        "Sequencing technology": text_(col("tecnologia_sequenciamento")),
        "CheckM2 completeness (%)": pd.to_numeric(col("Completeness"), errors="coerce").round(2),
        "CheckM2 contamination (%)": pd.to_numeric(col("Contamination"), errors="coerce").round(2),
        "Genome size (Mb)": (pd.to_numeric(col("Genome_Size"), errors="coerce") / 1e6).round(2),
        "GC content (%)": gc.round(1),
        "Contigs": pd.to_numeric(col("Total_Contigs"), errors="coerce").astype("Int64"),
        "Contig N50 (bp)": pd.to_numeric(col("Contig_N50"), errors="coerce").astype("Int64"),
        "16S rRNA genes": pd.to_numeric(col("rRNA_16S"), errors="coerce").astype("Int64"),
        "23S rRNA genes": pd.to_numeric(col("rRNA_23S"), errors="coerce").astype("Int64"),
        "5S rRNA genes": pd.to_numeric(col("rRNA_5S"), errors="coerce").astype("Int64"),
        "BGC regions": pd.to_numeric(col("n_regioes"), errors="coerce").astype("Int64"),
        "Complete BGC regions": pd.to_numeric(col("n_completas"), errors="coerce").astype("Int64"),
        "Contig-edge BGC regions": pd.to_numeric(col("n_borda_contig"), errors="coerce").astype("Int64"),
        "Contig-edge fraction": pd.to_numeric(col("frac_borda"), errors="coerce").round(3),
        "BioSample": text_(col("biosample")),
        "Isolation source": text_(col("fonte_isolamento")),
        "Geographic location": text_(col("local")),
        "Host": text_(col("hospedeiro")),
        "Collection date": text_(col("data_coleta")),
        "NCBI release date": text_(col("data_publicacao")),
    })
    if tab_g["NCBI organism name"].eq("—").all(): tab_g = tab_g.drop(columns="NCBI organism name")
    tab_g = tab_g.sort_values(["Working species", "Accession"]).reset_index(drop=True)
    print(f"Genomes: {len(tab_g)} | species: {tab_g['Working species'].nunique()} | "
          f"{tab_g['Assembly class'].value_counts().to_dict()}")

# %% 1c) Table S3 - NCBI assembly level x assembly class
tab_n = None
if master is not None:
    level_order = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
    cls_order = ["Closed", "Highly contiguous draft", "Fragmented draft"]
    x = pd.crosstab(master["nivel_montagem"], master["conjunto_montagem"].map(CLASS))
    x = x.reindex(index=[n for n in level_order if n in x.index] + [n for n in x.index if n not in level_order],
                  columns=[c for c in cls_order if c in x.columns], fill_value=0)
    x.loc["Total"] = x.sum(); x["Total"] = x.sum(axis=1)
    tab_n = x.rename_axis(index="NCBI assembly level", columns=None).reset_index()
    print(tab_n.to_string(index=False))

# %% 2) Chemical exploration per species
e = pd.read_csv(os.path.join(PROJECT, "11_KnownChemistry", "exploracao_quimica_por_especie.tsv"), sep="\t")
e = e.rename(columns={e.columns[0]: "especie_trabalho"}) if "especie_trabalho" not in e else e
hc = e["total"].notna()
tab_e = pd.DataFrame({
    "Species": e["especie_trabalho"],
    "Genomes": e["genomas"].astype(int),
    "Highly contiguous genomes": e["genomas_completos_ou_quase"].fillna(0).astype(int),
    "Described compounds (NP Atlas)": e["compostos"].fillna(0).astype(int),
    "Compounds with a MIBiG BGC": e["compostos_com_BGC"].fillna(0).astype(int),
    "First compound described (year)": pd.to_numeric(e.get("primeiro_ano"), errors="coerce").astype("Int64"),
    "GCFs (all genomes)": pd.to_numeric(e["total"], errors="coerce").astype("Int64"),
    "Species-exclusive GCFs": pd.to_numeric(e["exclusivas"], errors="coerce").astype("Int64"),
    "Species-exclusive fraction": e["fracao_exclusivas"].round(3),
    "Distance to nearest species": e["dist_especie_mais_proxima"].round(4),
})
tab_e = tab_e.sort_values(["Described compounds (NP Atlas)", "GCFs (all genomes)", "Species"],
                          ascending=[False, False, True], na_position="last").reset_index(drop=True)
for c_ in ["First compound described (year)", "GCFs (all genomes)", "Species-exclusive GCFs",
           "Species-exclusive fraction", "Distance to nearest species"]:      # explicit dash instead of empty cells
    tab_e[c_] = tab_e[c_].astype(object).where(tab_e[c_].notna(), "—")
print(f"Chemical exploration: {len(tab_e)} species | with compounds: {(tab_e['Described compounds (NP Atlas)'] > 0).sum()} "
      f"| with GCF data (high-contiguity set): {hc.sum()}")

# %% 3) Prioritised GCFs
c = pd.read_csv(os.path.join(PROJECT, "10_Bioprospecting", "candidatos_gcfs.tsv"), sep="\t")
ITEMS_LIST = {"exclusiva": "Species-exclusive", "de clado": "Clade-conserved", "espalhada": "Scattered", "outra": "Other"}
STRUCTURE_TYPE = {"NRPS–PKS tipo I": "NRPS–type I PKS", "PKS tipo I": "Type I PKS", "PKS tipo II": "Type II PKS",
        "PKS tipo III": "Type III PKS", "RiPP com precursor": "RiPP with encoded precursor", "NRPS": "NRPS", "outro": "Other"}
tab_c = pd.DataFrame({
    "GCF (BiG-SCAPE family)": c["family_id"],
    "Priority list": c["lista"].map(ITEMS_LIST).fillna(c["lista"]),
    "Structural type": c["tipo_estrutura"].map(STRUCTURE_TYPE).fillna(c["tipo_estrutura"]),
    "antiSMASH products (representative)": c["produtos"].str.replace(";", "; "),
    "Species carrying the GCF": c["gcf_especies"],
    "Species": c["especies"],
    "BGCs in the GCF": c["gcf_bgcs"],
    "Complete novel BGCs": c["bgcs_novos_completos"],
    "Complete BGCs (fraction)": c["gcf_frac_completos"].round(2),
    "Median BGC size (kb)": c["tamanho_mediano_kb"].round(1),
    "Closest KnownClusterBlast compound": c["kcb_composto_mais_proximo"].fillna("—"),
    "KnownClusterBlast similarity (%)": c["kcb_max"],
    "Minimum BiG-SCAPE distance to MIBiG": c["dist_mibig_min"].round(3),
    "Maximum isolation of carrier species": c["isolamento_max"].round(4),
    "Phylogenetic conservation index": c["conservacao"].round(3),
    "Representative genome": c["representante_accession"],
    "Representative region (antiSMASH)": c["representante_regiao"].astype(str).str.replace(r"\.gbk$", "", regex=True),
    "Representative species": c["representante_especie"],
    "Representative NCBI assembly level": c["representante_nivel"],
})
if c["pos_rel_mediana"].notna().any():               # explicit text instead of empty cells
    pr = c["pos_rel_mediana"].round(2)
    tab_c["Median position (0 = oriC, 1 = terminus)"] = pr.astype(object).where(pr.notna(), "—")
ci = tab_c["Phylogenetic conservation index"]
tab_c["Phylogenetic conservation index"] = ci.astype(object).where(ci.notna(), "not testable (1 species)")
order = {"Species-exclusive": 0, "Clade-conserved": 1, "Scattered": 2}
tab_c = tab_c.sort_values(["Priority list", "Minimum BiG-SCAPE distance to MIBiG", "Species carrying the GCF"],
                          key=lambda s: s.map(order) if s.name == "Priority list" else s,
                          ascending=[True, False, False]).reset_index(drop=True)
print("Prioritised GCFs:", len(tab_c), "|", tab_c["Priority list"].value_counts().to_dict())

# %% 4) Provisional species (optional)
file_p = os.path.join(PROJECT, "01_dRep", "Table_S_provisional_species.tsv")
tab_p = pd.read_csv(file_p, sep="\t") if os.path.exists(file_p) else None
if tab_p is not None and "Isolation source" in tab_p:      # BioSample free text: lower-case first letter only
    tab_p["Isolation source"] = tab_p["Isolation source"].astype(str).map(
        lambda t: t if t == "—" else t[:1].lower() + t[1:])
print("Provisional species table:", "found" if tab_p is not None else "not found (run script 28)")

# %% 4b) Compounds detected by KnownClusterBlast (>= 70%) with MIBiG activity class (scripts 20 and 23)
file_b = os.path.join(PROJECT, "11_KnownChemistry", "bioatividade_compostos.tsv")
file_d = os.path.join(PROJECT, "11_KnownChemistry", "compostos_mibig_detectados.tsv")
tab_s = None
if os.path.exists(file_b):
    tab_s = pd.read_csv(file_b, sep="\t", index_col=0)
    if os.path.exists(file_d):
        det = pd.read_csv(file_d, sep="\t", index_col=0)
        tab_s = tab_s.join(det[[c_ for c_ in ("gcfs", "gcf_n_especies_max", "sinal_gcf", "no_nucleo_da_rede") if c_ in det]])
    ORDER = {"inhibitory": 0, "physiological": 1, "other bioactivity": 2, "no annotated activity": 3}
    tab_s = tab_s.reset_index().rename(columns={tab_s.index.name or "index": "composto"})
    tab_s = tab_s.sort_values(["classe", "especies"], key=lambda c_: c_.map(ORDER) if c_.name == "classe" else -c_)
    tab_s = tab_s.rename(columns={
        "composto": "Compound (KnownClusterBlast reference description)", "classe": "Activity class (MIBiG 4.0)",
        "subclasses": "Inhibitory subclasses", "atividades_mibig": "MIBiG activity terms",
        "genomas": "Genomes", "especies": "Species (of 286)", "frac_especies": "Fraction of species",
        "gcfs": "GCFs (cutoff 0.3)", "gcf_n_especies_max": "Maximum species per GCF",
        "sinal_gcf": "Phylogenetic signal of the GCFs (number of BGCs)", "no_nucleo_da_rede": "In the network core",
        "bgcs_fechados": "BGCs in closed genomes", "pos_rel_mediana": "Median relative position (closed genomes)"})
    tab_s = tab_s.reset_index(drop=True)
    signal_col = "Phylogenetic signal of the GCFs (number of BGCs)"
    if signal_col in tab_s:                       # "conservada 5; sem 4" -> "clade-conserved 5; no signal 4"
        tab_s[signal_col] = (tab_s[signal_col].astype(object).where(tab_s[signal_col].notna(), "not testable")
                            .astype(str).str.replace("conservada", "clade-conserved").str.replace(r"\bsem\b", "no signal", regex=True))
    tab_s["Fraction of species"] = tab_s["Fraction of species"].round(3)
print("Detected compounds table:", "found" if tab_s is not None else "not found (run scripts 20 and 23)")

# %% 5) Table S8 - validation of the in-house statistical procedures
tab_v = read_("12_Robustness", "validacao_estatistica.tsv")
if tab_v is not None:
    tab_v = tab_v.rename(columns={"test": "Procedure", "reference": "Reference", "cases": "Cases",
                                  "max_abs_difference": "Maximum absolute difference", "pass": "Agreement"})
    tab_v["Procedure"] = tab_v["Procedure"].astype(str).map(lambda t: t[:1].upper() + t[1:])
    if "Agreement" in tab_v:
        tab_v["Agreement"] = yes_no(tab_v["Agreement"])
    # PGLS (NumPy, script 22) vs. R phylolm: same model, read from the outputs of script 22
    pg = read_("11_KnownChemistry", "exploracao_filogenetica_pgls.tsv")
    file_r = os.path.join(PROJECT, "11_KnownChemistry", "exploracao_filogenetica_phyloglm.txt")
    if pg is not None and os.path.exists(file_r):
        txt = open(file_r).read()
        block = txt.split("phylolm (lambda)")[-1] if "phylolm (lambda)" in txt else ""
        lam_r = re.search(r"lambda\s*:\s*([-\d.eE]+)", block)
        coefs_r = {}                                  # first occurrence = Estimate (R wraps the p-values onto later lines)
        for t, v in re.findall(r"^\s*(\(Intercept\)|frac_exclusivas_rep|log_genomas)\s+([-\d.eE]+)",
                               block.split("Coefficients:")[-1], flags=re.M):
            coefs_r.setdefault(t, float(v))
        mod = pg[pg["modelo"] == "log_compostos ~ frac_exclusivas_rep + log_genomas"]
        if lam_r and len(coefs_r) == 3 and len(mod) == 3:
            name_ = {"intercepto": "(Intercept)"}
            dif_b = max(abs(r_["coef"] - coefs_r[name_.get(r_["termo"], r_["termo"])]) for _, r_ in mod.iterrows())
            dif_l = abs(mod["lambda"].iloc[0] - float(lam_r.group(1)))
            extra = pd.DataFrame([
                {"Procedure": "PGLS with Pagel's λ: λ estimate", "Reference": "R phylolm (model = \"lambda\")",
                 "Cases": 1, "Maximum absolute difference": dif_l, "Agreement": "yes" if dif_l <= 0.005 else "no"},
                {"Procedure": "PGLS with Pagel's λ: regression coefficients", "Reference": "R phylolm (model = \"lambda\")",
                 "Cases": 3, "Maximum absolute difference": dif_b,
                 "Agreement": "yes" if dif_b <= 0.01 * max(1, mod["coef"].abs().max()) else "no"}])
            tab_v = pd.concat([tab_v, extra], ignore_index=True)
        else:
            print("  PGLS vs. phylolm: could not read the phylolm output of script 22 (row not added)")
    tab_v["Maximum absolute difference"] = pd.to_numeric(tab_v["Maximum absolute difference"], errors="coerce") \
                                             .map(lambda v: f"{v:.2e}" if pd.notna(v) else "—")
    print(tab_v.to_string(index=False))

# %% 6) Table S4 - sensitivity to lineage redundancy
tab_w = read_("04_Quality", "sensibilidade_pesos_drep.tsv")
if tab_w is not None:
    SET = {"todos os genomas": "All genomes", "completos + quase completos": "High-contiguity set"}
    EST = {"regioes": "BGC regions per genome", "regioes_completas": "Complete BGC regions per genome",
           "frac_borda": "Fraction of regions on a contig edge",
           "frac_conhecidos_completos": "Fraction of complete regions similar to a known BGC",
           "frac_novos_completos": "Fraction of complete regions possibly novel",
           "frac_PKS": "Fraction of PKS regions", "frac_NRPS": "Fraction of NRPS regions",
           "frac_RiPP": "Fraction of RiPP regions", "frac_terpene": "Fraction of terpene regions"}
    tab_w = pd.DataFrame({
        "Genome set": tab_w["conjunto"].map(SET).fillna(tab_w["conjunto"]),
        "Statistic": tab_w["estatistica"].map(EST).fillna(tab_w["estatistica"]),
        "Genomes": tab_w["genomas"], "Lineages (99.5% ANI)": tab_w["linhagens_99.5"], "Species": tab_w["especies"],
        "Unweighted mean": tab_w["sem_peso"].round(4),
        "Weighted mean (1/n per lineage)": tab_w["peso_dRep"].round(4),
        "Mean of species means": tab_w["media_especie"].round(4),
        "Difference, weighted vs. unweighted (%)": tab_w["dif_rel_peso_%"].round(2),
        "Difference, species means vs. unweighted (%)": tab_w["dif_rel_especie_%"].round(2),
    })
    print(tab_w.to_string(index=False))

# %% 6b) Table S9 - synteny of BGCs of compounds of biotechnological interest (pairs of genomes)
pairs_s = read_("11_KnownChemistry", "synteny", "sintenia_pares.tsv")
cuts_s = read_("11_KnownChemistry", "synteny", "sintenia_recortes.tsv")
tab_y = None
if pairs_s is not None and cuts_s is not None:
    CLS = {"mesmo locus": "Same locus", "parcial": "Partial", "locus diferente": "Different locus",
           "inconclusivo (clusters divergentes)": "Divergent BGCs", "vizinhança insuficiente": "Short flanks"}
    reg_ = cuts_s.set_index(["composto", "accession"])["regiao"]
    y = pairs_s.copy()
    y["regiao_a"] = [reg_.get((c, a)) for c, a in zip(y["composto"], y["genoma_a"])]
    y["regiao_b"] = [reg_.get((c, b)) for c, b in zip(y["composto"], y["genoma_b"])]
    key = [" | ".join(sorted([f"{a}:{ra}", f"{b}:{rb}"])) for a, ra, b, rb in
             zip(y["genoma_a"], y["regiao_a"], y["genoma_b"], y["regiao_b"])]
    y["unico"] = ~pd.Series(key, index=y.index).where(~y["mesma_especie"]).duplicated() & ~y["mesma_especie"]
    tab_y = pd.DataFrame({
        "Reference compound (KnownClusterBlast entry)": y["composto"],
        "Genome A": y["genoma_a"], "Species A": y["especie_a"], "Genome B": y["genoma_b"], "Species B": y["especie_b"],
        "Same species": y["mesma_especie"].map({True: "yes", False: "no"}),
        "Flank conservation (0-1)": y["conservacao_vizinhanca"], "BGC conservation (0-1)": y["conservacao_cluster"],
        "Class": y["classe"].map(CLS).fillna(y["classe"]),
        "Counted once per pair of BGCs (text)": y["unico"].map({True: "yes", False: "no"}),
    }).sort_values(["Reference compound (KnownClusterBlast entry)", "Species A", "Species B"]).reset_index(drop=True)
    print("Synteny pairs:", len(tab_y), "| different-species pairs counted once:", int((tab_y["Counted once per pair of BGCs (text)"] == "yes").sum()))

# %% 7) Write the workbook (one sheet per table, in the order of the table numbers) and one TSV per table
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
NAMES = {"genomes": "Genomes", "provisional": "Provisional species", "levels": "Assembly level x class",
         "priority": "Prioritised GCFs", "status": "Detected compounds", "exploration": "Chemical exploration",
         "validation": "Validation", "weighting": "Lineage weighting", "synteny": "Synteny pairs"}
TABLES = {"genomes": tab_g, "provisional": tab_p, "levels": tab_n, "priority": tab_c, "status": tab_s,
           "exploration": tab_e, "validation": tab_v, "weighting": tab_w, "synteny": tab_y}
num = lambda k: int(NUMBERS[k][1:])
file = os.path.join(OUTPUT, "Supplementary_Tables.xlsx")
with pd.ExcelWriter(file, engine="openpyxl") as xw:
    for k in sorted(TABLES, key=num):
        df = TABLES[k]
        if df is None:
            print(f"Table {NUMBERS[k]} ({NAMES[k]}): input missing, skipped"); continue
        name_ = f"{NUMBERS[k]} {NAMES[k]}"[:31]
        df.to_excel(xw, sheet_name=name_, index=False)
        ws = xw.sheets[name_]
        for cel in ws[1]:
            cel.font = Font(bold=True); cel.alignment = Alignment(wrap_text=True, vertical="top")
        ws.freeze_panes = "B2"
        for i, c_ in enumerate(df.columns, start=1):
            width = max([len(str(c_))] + [len(str(v)) for v in df[c_].head(200)])
            ws.column_dimensions[get_column_letter(i)].width = min(max(10, width * 0.9), 60)
        df.to_csv(os.path.join(OUTPUT, f"Table_{NUMBERS[k]}_{NAMES[k].replace(' ', '_')}.tsv"), sep="\t", index=False)
        print(f"Table {NUMBERS[k]} ({NAMES[k]}): {len(df)} rows")
print("Saved:", file)

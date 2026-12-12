#!/usr/bin/env python
"""Assemble wgs/report_data.json from phase-5 outputs. Every number in report_v3.html comes from here."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from wgsconfig import *  # noqa: F401,F403 -- P, W, REF, TOOLS, SAMPLE, THREADS ...
from report_fields import parse_y_path, copies_from_depth_ratio, abo_summary, rhd_summary, as_bool

import gzip, json, re, subprocess
import pandas as pd, numpy as np
W = P/"wgs"; D = {}
_ch = pd.read_csv(pathlib.Path(__file__).resolve().parents[1]/"panel"/"chrom_grch37.tsv", sep="\t", dtype={"chrom": str})
D["chrlen"] = {r.chrom: int(r.length) for r in _ch.itertuples()}
D["cen"] = {r.chrom: float(r.centromere_mb) for r in _ch.itertuples() if pd.notna(r.centromere_mb)}
# --- QC / KPI
ms = pd.read_csv(W/"01_qc/depth.mosdepth.summary.txt", sep="\t"); ms = ms[~ms.chrom.str.contains("_region|^GL")]
dep = {r.chrom: r["mean"] for r in ms.itertuples(index=False).__iter__()} if False else dict(zip(ms.chrom, ms["mean"]))
idx = subprocess.run(["bcftools", "index", "-s", str(W/f"00_input/{SAMPLE}.pass.vcf.gz")], capture_output=True, text=True).stdout
nvar = {l.split("\t")[0]: int(l.split("\t")[2]) for l in idx.splitlines()}
CHR = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
D["chrom"] = [{"chrom": c, "depth": round(dep.get(c, 0), 1), "n_pass": nvar.get(c, 0), "len": D["chrlen"].get(c, 16569 if c == "MT" else 0)} for c in CHR]
def sn(f, key):
    for l in open(f):
        if l.startswith("SN") and key in l: return int(l.rstrip().split("\t")[-1])
sp = W/"01_qc/stats.pass.txt"
tstv = [l for l in open(sp) if l.startswith("TSTV")][0].split("\t")
psc = [l for l in open(sp) if l.startswith("PSC")][0].split("\t")
call_bp = sum(int(l.split()[2]) - int(l.split()[1]) for l in open(W/"00_input/callable.bed"))
D["kpi"] = {"depth_auto": round(dep["total"], 1), "depth_x": round(dep["X"], 1), "depth_y": round(dep["Y"], 1), "depth_mt": int(dep["MT"]),
            "callable_gb": round(call_bp/1e9, 2), "pass_records": sn(sp, "number of records"), "snv": sn(sp, "number of SNPs"), "indel": sn(sp, "number of indels"),
            "titv": float(tstv[4]), "het": int(psc[5]), "homalt": int(psc[4]), "all_records": sn(W/"01_qc/stats.norm.txt", "number of records"),
            "platform": (str(CFG.get("platform") or "").strip() or "not recorded")}
# --- chip-versus-WGS. Only numbers present in the summary file are reported.
chip_path = W/"01_qc/chip_vs_wgs_summary.tsv"
if chip_path.exists():
    cs = pd.read_csv(chip_path, sep="\t", index_col=0)
    def _col(name):
        if name not in cs.columns:
            return None
        return int(pd.to_numeric(cs[name], errors="coerce").fillna(0).sum())
    D["chip"] = {"status": "called", "compared": _col("concordant"), "discordant": _col("discordant"),
                 "nocall": _col("chip_nocall"), "nocall_nopass": _col("nocall_nopass"),
                 "uncallable": _col("uncallable"), "in_deletion": _col("in_deletion")}
else:
    D["chip"] = {"status": "not_assessed", "reason": "no array export was compared with this genome",
                 "compared": None, "discordant": None, "nocall": None, "nocall_nopass": None,
                 "uncallable": None, "in_deletion": None}
# --- Y. The path is whatever 05 wrote; an unplaced sample is not assessed, not an O haplogroup.
y_txt = (W/"03_haplo/y_haplogroup_yfull.txt").read_text() if (W/"03_haplo/y_haplogroup_yfull.txt").exists() else "not assessed"
ypath = parse_y_path(y_txt)
D["ypath"] = ypath
D["y_upstream"] = ypath[:-1]
D["y_terminal"] = ypath[-1]["snp"] if ypath else None
D["y_status"] = "called" if ypath else "not_assessed"
ysn_path = W/"03_haplo/y_terminal_snps.tsv"
if ysn_path.exists() and ypath:
    ysn = pd.read_csv(ysn_path, sep="\t")
    keep = [c for c in ["branch", "snp", "depth", "n_der"] if c in ysn.columns]
    D["y_snps"] = ysn[keep].to_dict("records") if keep else []
else:
    D["y_snps"] = []
# --- mt
hg = pd.read_csv(W/"03_haplo/haplogrep3.txt", sep="\t")
row = hg.iloc[0]; found = str(row["Found_Polys"]).split(); rem = [x.split(" ")[0] for x in str(row["Remaining_Polys"]).split(") ")]
rem = re.findall(r"(\d+(?:\.\d+)?[ACGTd])", str(row["Remaining_Polys"]))
D["mt"] = {"hg": row["Haplogroup"], "quality": float(row["Quality"]), "found": found, "private": rem, "notfound": str(row["Not_Found_Polys"]).split()}
het = pd.read_csv(W/"03_haplo/mt_heteroplasmy.tsv", sep="\t"); D["mt_het"] = het.to_dict("records")
# --- ancestry
ps = pd.read_csv(P/"data/ref/all_phase3.psam", sep="\t").rename(columns={"#IID": "IID"})
kg = pd.read_csv(W/"04_ancestry/kg.proj.sscore", sep="\t"); me = pd.read_csv(W/"04_ancestry/target.proj.sscore", sep="\t")
D["pca_global"] = {"pts": [[r.SuperPop, r.Population, round(r.PC1_AVG, 4), round(r.PC2_AVG, 4)] for r in kg.itertuples()], "me": [round(me.PC1_AVG[0], 4), round(me.PC2_AVG[0], 4)]}
ke = pd.read_csv(W/"04_ancestry/eas.proj.sscore", sep="\t"); mee = pd.read_csv(W/"04_ancestry/eas.target.proj.sscore", sep="\t")
D["pca_eas"] = {"pts": [[r.Population, round(r.PC1_AVG, 4), round(r.PC2_AVG, 4)] for r in ke.itertuples()], "me": [round(mee.PC1_AVG[0], 4), round(mee.PC2_AVG[0], 4)]}
D["anc"] = {"n_global": sum(1 for _ in open(W/"04_ancestry/prune.prune.in")), "n_eas": sum(1 for _ in open(W/"04_ancestry/prune.eas.prune.in")), "summary": open(W/"04_ancestry/summary.txt").read()}
def near(k, m, pcs):
    cen = k.groupby("Population")[pcs].mean(); d = np.sqrt(((cen - m)**2).sum(axis=1)).sort_values()
    k = k.copy(); k["d"] = np.sqrt(((k[pcs].values - m)**2).sum(1)); return d.head(5).round(4).to_dict(), k.nsmallest(15, "d").Population.value_counts().to_dict()
pcs = ["PC1_AVG", "PC2_AVG", "PC3_AVG", "PC4_AVG"]
D["near_global"], D["knn_global"] = near(kg, me[pcs].values[0], pcs); D["near_eas"], D["knn_eas"] = near(ke, mee[pcs].values[0], pcs)
# --- ClinVar
cv = pd.read_csv(W/"05_clinvar/clinvar_all_hits.tsv", sep="\t", header=None, dtype=str, keep_default_na=False,
                 names=["chrom","pos","id","ref","alt","qual","geneinfo","clnsig","revstat","clndn","sigconf","eas_af","all_af","bcsq","gt","dp","gq","ad"])
cls = cv.clnsig.str.extract(r"^([A-Za-z_/]+)")[0].value_counts()
def _clinvar_date():
    p = pathlib.Path(str(CLINVAR))
    if not p.exists():
        return "not recorded"
    opener = gzip.open if str(p).endswith(".gz") else open
    with opener(p, "rt", errors="replace") as handle:
        for i, line in enumerate(handle):
            if line.startswith("##fileDate="):
                return line.split("=", 1)[1].strip()
            if i > 40 or not line.startswith("#"):
                break
    return "not recorded"
D["clinvar"] = {k: int(v) for k, v in cls.items()}; D["clinvar_total"] = len(cv); D["clinvar_date"] = _clinvar_date()
lof = pd.read_csv(W/"05_clinvar/lof_table.tsv", sep="\t"); rare = pd.read_csv(W/"05_clinvar/lof_rare_final.tsv", sep="\t")
D["lof"] = {"all": len(lof), "rare": len(rare), "rare_hom": int((rare.zyg == "hom/hemi").sum()), "rare_constrained": int((rare.oe_lof_upper < 0.6).sum())}
# --- PGx
pc = pd.read_csv(W/"06_pgx/pharmcat/pharmcat_summary.tsv", sep="\t").fillna("")
D["pgx_pharmcat"] = pc.to_dict("records")
cy_path = W/"06_pgx/cyrius/target.tsv"
if cy_path.exists():
    cy = pd.read_csv(cy_path, sep="\t")
    geno = str(cy.iloc[0].get("Genotype", "")).strip()
    filt = str(cy.iloc[0].get("Filter", "PASS")).strip()
    if geno and geno.lower() != "none" and filt == "PASS":
        D["cyp2d6"] = geno
        D["cyp2d6_status"] = "called"
    else:
        D["cyp2d6"] = None
        D["cyp2d6_status"] = "not_assessed"
else:
    D["cyp2d6"] = None
    D["cyp2d6_status"] = "not_assessed"
hla_path = W/"06_pgx/t1k/hla_genotype.tsv"
if not hla_path.exists():
    hla_path = W/"06_pgx/t1k/dayu_genotype.tsv"
if hla_path.exists():
    hla = pd.read_csv(hla_path, sep=r"\s+", header=None, engine="python")
    D["hla"] = {r[0]: [str(r[2]).replace("HLA-", ""), str(r[5]).replace("HLA-", "") if str(r[5]) != "." else "-", int(float(r[4])) if str(r[4]) not in (".", "nan") else 0, int(float(r[7])) if len(r) > 7 and str(r[7]) not in (".", "nan") else 0] for r in hla.itertuples(index=False) if str(r[0]).startswith("HLA-") and float(r[1]) > 0}
    D["hla_status"] = "called"
else:
    D["hla"] = {}
    D["hla_status"] = "not_assessed"
# --- PRS
pr = pd.read_csv(W/"07_prs/prs_wgs.tsv", sep="\t"); D["prs"] = pr.round(1).fillna(-1).to_dict("records")
# --- CNV panel (depth ratios measured above) and SV counts
sv = pd.read_csv(W/"08_sv/sv_filtered.tsv", sep="\t", dtype={"chrom": str})
D["sv_counts"] = {str(k): int(v) for k, v in sv.svtype.value_counts().to_dict().items()}; D["sv_total"] = len(sv)
def _region_median(chrom, start, end):
    bed = W/"01_qc/depth.regions.bed.gz"
    if not bed.exists():
        return None
    out = subprocess.run(["tabix", str(bed), f"{chrom}:{int(start)}-{int(end)}"], capture_output=True, text=True)
    vals = [float(line.split("\t")[3]) for line in out.stdout.splitlines() if len(line.split("\t")) >= 4]
    return float(np.median(vals)) if vals else None
def _sv_overlaps(chrom, start, end):
    hit = sv[(sv.chrom.astype(str) == str(chrom)) & (sv.svtype.isin(["DEL", "DUP"]))]
    return any(not (r.end < start or r.pos > end) for r in hit.itertuples())
auto_mean = float(dep.get("total") or 0)
cnv = []
loci = pd.read_csv(pathlib.Path(__file__).resolve().parents[1]/"panel"/"cnv_loci.tsv", sep="\t", comment="#", dtype={"chrom": str})
for locus in loci.itertuples():
    if auto_mean <= 0:
        break
    med = _region_median(locus.chrom, locus.start, locus.end)
    if med is None:
        continue
    ratio = round(med / auto_mean, 2)
    copies = copies_from_depth_ratio(ratio)
    evidence = "depth + structural variant" if _sv_overlaps(locus.chrom, locus.start, locus.end) else "depth"
    cnv.append({"locus": locus.locus, "ratio": ratio, "copies": copies, "evidence": evidence})
rhd_copies = next((row["copies"] for row in cnv if row["locus"] == "RHD"), None)
smn_path = W/"08_sv/smn/target.tsv"
if smn_path.exists():
    smn = pd.read_csv(smn_path, sep="\t").iloc[0]
    def _cn(value):
        text = str(value).strip()
        if text.lower() in ("", "none", "nan"):
            return None
        return int(float(text))
    smn1, smn2 = _cn(smn.get("SMN1_CN")), _cn(smn.get("SMN2_CN"))
    D["smn"] = {"status": "called" if smn1 is not None else "not_assessed", "SMN1": smn1, "SMN2": smn2,
                "carrier": as_bool(smn.get("isCarrier")) if smn1 is not None else None,
                "sma": as_bool(smn.get("isSMA")) if smn1 is not None else None}
    for locus, cn in (("SMN1", smn1), ("SMN2", smn2)):
        if cn is None:
            continue
        cnv.append({"locus": locus, "ratio": round(cn / 2, 2), "copies": cn, "evidence": "SMNCopyNumberCaller"})
else:
    D["smn"] = {"status": "not_assessed", "SMN1": None, "SMN2": None, "carrier": None, "sma": None}
D["cnv"] = cnv
D["cnv_status"] = "called" if cnv else "not_assessed"
# --- STR
eh = pd.read_csv(W/"08_sv/eh/eh_summary.tsv", sep="\t")
thr = dict(pd.read_csv(pathlib.Path(__file__).resolve().parents[1] / "panel" / "str_thresholds.tsv", sep="\t").values)
eh = eh.drop_duplicates("locus", keep="first"); eh["thr"] = eh.locus.map(thr)
D["str"] = [{"locus": r.locus, "unit": r.unit, "gt": str(r.genotype), "max": int(r.max_allele), "thr": int(r.thr) if pd.notna(r.thr) else None} for r in eh.itertuples()]
# --- ROH
roh = [l.split() for l in open(W/"09_misc/roh_1mb_nocen.bed")]
D["roh"] = [{"chrom": r[0], "start": int(r[1]), "end": int(r[2]), "mb": round(int(r[3])/1e6, 2), "q": float(r[4])} for r in roh]
D["roh_stats"] = {"n": len(D["roh"]), "total_mb": round(sum(r["mb"] for r in D["roh"]), 1),
                  "max_mb": round(max((r["mb"] for r in D["roh"]), default=0), 2),
                  "n_gt5": sum(1 for r in D["roh"] if r["mb"] > 5)}
bg_path = W/"16_panels/bloodgroups.tsv"
if bg_path.exists():
    bg = pd.read_csv(bg_path, sep="\t").fillna("")
    D["blood"] = {"status": "called", "abo": abo_summary(bg.to_dict("records")), "rhd": rhd_summary(rhd_copies)}
else:
    D["blood"] = {"status": "not_assessed", "abo": "not_assessed", "rhd": "not_assessed"}
def _first_line(cmd):
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
        line = (proc.stdout or proc.stderr).strip().splitlines()
        return line[0][:120] if line else "not recorded"
    except (OSError, subprocess.TimeoutExpired):
        return "not recorded"
yfull_ver = pathlib.Path(str(YTREE)) / "current_version.txt"
jars = list(pathlib.Path(str(PHARMCAT_DIR)).glob("pharmcat-*-all.jar")) if pathlib.Path(str(PHARMCAT_DIR)).exists() else []
D["versions"] = {
    "yfull": yfull_ver.read_text().strip() if yfull_ver.exists() else "not recorded",
    "phylotree": "not recorded",
    "pharmcat": jars[0].name.replace("pharmcat-", "").replace("-all.jar", "") if jars else "not recorded",
    "clinvar": D["clinvar_date"],
    "gnomad": "v2.1.1" if "v2.1.1" in str(GNOMAD_CONSTRAINT) else "not recorded",
    "bcftools": _first_line(["bcftools", "--version"]),
    "delly": _first_line(["delly", "--version"]),
    "t1k": _first_line(["run-t1k", "--version"]),
    "cyrius": "installed" if pathlib.Path(str(CYRIUS), "star_caller.py").exists() else "not recorded",
    "beagle": "not recorded",
}
# ---- HLA disease associations, archaic gene families, behaviour scores, candidate genes
def _kv(path):
    path = pathlib.Path(path)
    if not path.exists():
        return {}
    out = {}
    for line in path.read_text().splitlines():
        if "\t" in line:
            k, v = line.split("\t", 1)
            out[k] = v
    return out
def _num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None
phase = _kv(W/"10_phase/summary.txt")
D["phase"] = {k: _num(phase.get(k)) for k in ("het", "phased", "blocks", "n50_kb", "max_mb")} if phase else None
som = {}
som_path = W/"13_somatic/summary.tsv"
if som_path.exists():
    for row in pd.read_csv(som_path, sep="\t").itertuples(index=False):
        som[row.metric] = _num(row.value) if str(row.value) != "" else None
D["somatic"] = som or None
hot_path = W/"13_somatic/chip_hotspots.tsv"
if hot_path.exists():
    hot = pd.read_csv(hot_path, sep="\t")
    D["chip_hotspots"] = {"n": int(len(hot)), "alt": int(hot["alt_reads"].sum()) if "alt_reads" in hot.columns else None,
                          "median_depth": float(hot["depth"].median()) if "depth" in hot.columns and len(hot) else None}
tel = _kv(W/"14_telomere/counts.tsv")
if tel.get("total_reads"):
    total_reads = int(float(tel["total_reads"]))
    k7 = int(float(tel.get("tel_reads_k7") or 0))
    frac = (k7 / total_reads) if total_reads else None
    D["telomere"] = {"total_reads": total_reads, "k7": k7, "frac": frac, "usable": bool(frac is not None and frac >= 1e-4)}
else:
    D["telomere"] = None
spec_path = W/"17_mutspec/spectrum96.tsv"
if spec_path.exists():
    spec = pd.read_csv(spec_path, sep="\t").rename(columns={"context": "ctx"})
    D["spectrum"] = spec.to_dict("records")
else:
    D["spectrum"] = []
D["archaic_summary"] = _kv(W/"15_archaic/summary.txt") or None
glob_path = W/"12_localanc/target_global.tsv"
if not glob_path.exists():
    glob_path = W/"12_localanc/dayu_global.tsv"
if glob_path.exists():
    g = pd.read_csv(glob_path, sep="\t", header=None, names=["k", "v"])
    D["la_global"] = {str(r.k): float(r.v) for r in g.itertuples()}
else:
    D["la_global"] = None
cal_path = W/"12_localanc/calibration.tsv"
D["la_calib"] = pd.read_csv(cal_path, sep="\t").to_dict("records") if cal_path.exists() else []
per_path = W/"12_localanc/per_chrom.tsv"
if per_path.exists():
    per = pd.read_csv(per_path, sep="\t")
    need = ["NorthEA", "SouthEA", "European", "SouthAsian"]
    if "chrom" in per.columns and all(c in per.columns for c in need):
        D["la_per_chrom"] = per.groupby(per.chrom.astype(str), as_index=False)[need].mean().to_dict("records")
    else:
        D["la_per_chrom"] = []
else:
    D["la_per_chrom"] = []
seg_path = W/"12_localanc/segments.tsv"
D["la_segments"] = pd.read_csv(seg_path, sep="\t").to_dict("records") if seg_path.exists() else []
D["prs_rho"] = {"imputed": None, "subset": None}
for key, default in (("ho_modern", []), ("ho_ancient_pts", []), ("ho_near_ancient", []), ("ho_near_modern", []),
                     ("ho_prov", []), ("density", []), ("archaic", []), ("kir", []), ("behaviour", []), ("candidate", [])):
    D.setdefault(key, default)
hd_status = W/"19_hla_disease/status.txt"
hd = W/"19_hla_disease/hla_disease.tsv"
if hd.exists() and not (hd_status.exists() and "not_assessed" in hd_status.read_text()):
    D["hla_disease"] = pd.read_csv(hd, sep="\t").fillna("").to_dict("records")
gf = W/"15_archaic/gene_families.tsv"
if gf.exists(): D["archaic_families"] = pd.read_csv(gf, sep="\t").fillna("").to_dict("records")
gs = W/"15_archaic/gene_summary.txt"
if gs.exists(): D["archaic_genes"] = dict(l.split("\t") for l in open(gs).read().strip().split("\n"))
sg = W/"15_archaic/segments_genes.tsv"
if sg.exists():
    t = pd.read_csv(sg, sep="\t", dtype={"chrom": str}).nlargest(8, "n_genes")
    D["archaic_top"] = t[["seg","mb","src","n_genes","genes"]].assign(genes=lambda x: x.genes.str.split(",").str[:14].str.join(", ")).to_dict("records")
bp = W/"20_behaviour/behaviour_prs.tsv"
if bp.exists(): D["behaviour"] = pd.read_csv(bp, sep="\t").fillna("").to_dict("records")
cg = W/"20_behaviour/candidate_genes.tsv"
if cg.exists(): D["candidate"] = pd.read_csv(cg, sep="\t").fillna("").to_dict("records")
D["name_zh"] = NAME_ZH; D["name_en"] = NAME_EN; D["sample"] = SAMPLE
D["title_zh"] = NAME_ZH; D["title_en"] = NAME_EN
json.dump(D, open(W/"report_data.json", "w"), ensure_ascii=False)
print("wrote", W/"report_data.json", (W/"report_data.json").stat().st_size//1024, "KB"); print({k: (len(v) if isinstance(v, (list, dict)) else v) for k, v in D.items() if k not in ("chrlen", "cen")})

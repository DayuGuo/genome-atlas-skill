#!/usr/bin/env python
"""KIR gene content from T1K plus the HLA class I ligand groups (C1/C2, Bw4/Bw6) that pair with them."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from wgsconfig import *  # noqa: F401,F403 -- P, W, REF, TOOLS, SAMPLE, THREADS ...

import re, sys
import pandas as pd
P=str(P); W=f"{P}/wgs/16_panels"; pathlib.Path(W).mkdir(parents=True, exist_ok=True)
kir_path = pathlib.Path(f"{P}/wgs/06_pgx/t1k/kir_genotype.tsv")
hla_path = pathlib.Path(f"{P}/wgs/06_pgx/t1k/hla_genotype.tsv")
if not hla_path.exists():
    hla_path = pathlib.Path(f"{P}/wgs/06_pgx/t1k/dayu_genotype.tsv")
if not kir_path.exists():
    print("KIR not assessed: T1K did not write kir_genotype.tsv")
    open(f"{W}/kir_summary.txt","w").write("status\tnot_assessed\n")
    sys.exit(0)
k=pd.read_csv(kir_path,sep=r"\s+",header=None,engine="python",
              names=["gene","n","a1","ab1","q1","a2","ab2","q2","other"])
k["present"]=(k.n>0)&(k.ab1>=5)
k["call"]=[(f"{r.a1}" + (f" / {r.a2}" if r.n>1 and r.ab2>=5 else "")) if r.present else "absent" for r in k.itertuples()]
k[["gene","present","call","ab1","ab2"]].to_csv(f"{W}/kir.tsv",sep="\t",index=False)
pres=set(k[k.present].gene)
Ahap={"KIR3DL3","KIR2DL3","KIR2DP1","KIR2DL1","KIR3DP1","KIR2DL4","KIR3DL1","KIR2DS4","KIR3DL2"}
Bonly={"KIR2DL2","KIR2DL5A","KIR2DL5B","KIR2DS1","KIR2DS2","KIR2DS3","KIR2DS5","KIR3DS1"}
hap="AA (two A haplotypes)" if not (pres & Bonly) else "Bx (at least one B haplotype)"
print("KIR genes present:", ", ".join(sorted(pres)))
print("B-haplotype-specific genes present:", ", ".join(sorted(pres & Bonly)) or "none")
print("KIR haplotype:", hap)
# HLA-C ligands and HLA-B epitopes from this sample's T1K call, not from a stored example.
def two(a):
    m=re.match(r"(?:HLA-)?[A-Z0-9]+\*(\d+:\d+)", str(a))
    return m.group(1) if m else None
called={}
if hla_path.exists():
    t=pd.read_csv(hla_path,sep=r"\s+",header=None,engine="python",
                  names=["gene","n","a1","ab1","q1","a2","ab2","q2","other"])
    for r in t.itertuples():
        if r.n < 1: continue
        als=[]
        if r.q1 is None or float(r.q1) > 0:
            hit=two(r.a1)
            if hit: als.append(hit)
        if r.n > 1 and (r.q2 is None or float(r.q2) > 0):
            hit=two(r.a2)
            if hit: als.append(hit)
        if als: called[str(r.gene).replace("HLA-","")] = als
C1={"01","03","07","08","12","14","16"}; C2={"02","04","05","06","15","17","18"}
BW4={"13:01","27:05","44:02","44:03","51:01","52:01","53:01","57:01","58:01","38:01","37:01","47:01","49:01","57:03","59:01","63:01","77:01"}
if "C" in called and called["C"]:
    cg=[("C1" if a.split(":")[0] in C1 else "C2" if a.split(":")[0] in C2 else "?") for a in called["C"]]
    c_lig="/".join(cg)
else:
    c_lig="not_assessed"
if "B" in called and called["B"]:
    bw=["Bw4" if a in BW4 else "Bw6" for a in called["B"]]
    b_epi="/".join(bw)
else:
    b_epi="not_assessed"
print("HLA-C ligands:", c_lig)
print("HLA-B epitopes:", b_epi)
open(f"{W}/kir_summary.txt","w").write(f"haplotype\t{hap}\npresent\t{','.join(sorted(pres))}\nC_ligands\t{c_lig}\nB_epitopes\t{b_epi}\n")

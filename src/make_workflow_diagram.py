import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BG="#0d0a1a"; VIOLET="#8b5cf6"; TEAL="#2dd4bf"; CARD="#1a1430"; TXT="#f3f0ff"; MUT="#b8b0d8"
fig, ax = plt.subplots(figsize=(16,9))
fig.patch.set_facecolor(BG); ax.set_facecolor(BG)
ax.set_xlim(0,16); ax.set_ylim(0,9); ax.axis("off")

def box(x,y,w,h,title,lines,edge=VIOLET,fill=CARD,tcol=TXT):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.08,rounding_size=0.18",fc=fill,ec=edge,lw=1.6))
    ax.text(x+w/2,y+h-0.32,title,ha="center",va="top",color=tcol,fontsize=11.5,weight="bold")
    step = 0.34 if len(lines) <= 3 else 0.27
    fs = 8.6 if len(lines) <= 3 else 8.0
    for i,l in enumerate(lines):
        ax.text(x+w/2,y+h-0.72-i*step,l,ha="center",va="top",color=MUT,fontsize=fs)

def arrow(x1,y1,x2,y2,color=TEAL):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=16,color=color,lw=1.8,shrinkA=2,shrinkB=2))

ax.text(8,8.75,"TBI Biomarker Structural Reanalysis — Workflow",ha="center",color=TXT,fontsize=17,weight="bold")
ax.text(8,8.32,"Recomputing a published structural study in code: GFAP · S100B · UCHL-1",ha="center",color=MUT,fontsize=10.5)

# Inputs row
box(0.4,6.2,3.4,1.7,"INPUTS — PUBLIC",["NCBI RefSeq sequences","AlphaFold DB v6 models","InterPro · PROSITE · STRING"],edge=TEAL)
box(4.3,6.2,3.4,1.7,"INPUTS — THESIS ARCHIVE",["447 thesis-era PDB models","MEGA alignments (42 seqs)","Evaluation + result tables"],edge=TEAL)
box(8.2,6.2,3.4,1.7,"THESIS CLAIMS",["BioTechnologia 2025","Tables 7–9 · SS % · burial %","Model ranking · STRING 0.925"],edge=TEAL)
box(12.1,6.2,3.4,1.7,"ONE COMMAND",["run_all.py","20 modules · pinned env","26 pytest tests · CI green"],edge=VIOLET)

# Middle stages
box(0.4,3.9,3.4,1.9,"STRUCTURE",["Secondary structure (DSSP-lite)","SASA burial (Shrake–Rupley)","Ramachandran validation"])
box(4.3,3.9,3.4,1.9,"MODEL COMPARISON",["TM-score / RMSD matrices","447 models vs AlphaFold v6","Predictor × refiner ranking","ESMFold vs AlphaFold (TM)"])
box(8.2,3.9,3.4,1.9,"SEQUENCE & FUNCTION",["Conservation entropy (MEGA)","Domains · motifs · triad","PTM sites (curated + patterns)","SCOP/CATH classification","STRING network + enrichment"])
box(12.1,3.9,3.4,1.9,"QUALITY GATES",["Golden-file tests","Provenance + checksums","Method-difference notes"])

# Outputs
box(2.2,1.2,5.2,1.9,"COMPARISON TABLE — 44 CLAIMS",["Thesis value × recomputed value","Verdict: match / close / discrepant","Every discrepancy explained"],edge=TEAL)
box(8.6,1.2,5.2,1.9,"DELIVERABLES",["Case-study report (3D figures)","Predictor ranking · CSV results","Public repo + CI badge"],edge=TEAL)

for x in (2.1,6.0,9.9,13.8): arrow(x,6.2,x,5.85)
arrow(2.1,3.9,4.2,3.15); arrow(6.0,3.9,5.4,3.15); arrow(9.9,3.9,9.6,3.15); arrow(13.8,3.9,12.2,3.15)
arrow(7.4,2.15,8.6,2.15)
ax.text(8,0.55,"Domains, catalytic triad and conservation entropies reproduce exactly · GFAP burial inference reframed · model ranking half-supported",ha="center",color=MUT,fontsize=9.5,style="italic")
plt.tight_layout()
from pathlib import Path as _P
out = _P(__file__).resolve().parent.parent / "results" / "figures" / "workflow.png"
out.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(out, dpi=200, facecolor=BG, bbox_inches="tight")
print("saved")

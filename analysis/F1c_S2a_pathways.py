#!/usr/bin/env python
"""Two figures for the ALDOA story:
   (1) classic metabolic-pathway line schematic showing Glycolysis / Fructose-mannose /
       Pentose-phosphate converging at the fructose-1,6-bisphosphate (F1,6BP) node;
   (2) 3-set Venn of the pathways' genes, highlighting the 8 shared backbone enzymes.
   Editable-text vector PDF (pdf.fonttype 42) for Illustrator.
"""
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"]  = 42
matplotlib.rcParams["font.family"]  = "DejaVu Sans"
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
import numpy as np, os

from pathlib import Path
output = Path(os.environ.get("ALDOA_OUT", "outputs")) / "figures"
output.mkdir(parents=True, exist_ok=True)

GLY = "#1F4E79"   # Glycolysis  (dark blue)
FRU = "#C8651B"   # Fructose/mannose (orange)
PPP = "#2E7D46"   # Pentose phosphate (green)
NODE= "#D1352B"   # shared node / ALDOA (red)

# ============================================================
# Figure 1 — pathway convergence schematic
# ============================================================
fig, ax = plt.subplots(figsize=(8.6, 9.2))
ax.set_xlim(-5.2, 6.2); ax.set_ylim(0, 10); ax.axis("off")

def metab(x, y, txt, color="black", bold=False, fs=11, box=None):
    bb = dict(boxstyle="round,pad=0.28", fc=box, ec=color, lw=1.3) if box else None
    ax.text(x, y, txt, ha="center", va="center", fontsize=fs,
            color=color, fontweight=("bold" if bold else "normal"),
            bbox=bb, zorder=5)

def arrow(x1, y1, x2, y2, color="black", lw=1.4, style="-|>", ls="-",
          shrinkA=12, shrinkB=12):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), zorder=2,
        arrowprops=dict(arrowstyle=style, color=color, lw=lw, linestyle=ls,
                        shrinkA=shrinkA, shrinkB=shrinkB,
                        mutation_scale=18))

def enz(x, y, txt, color="#444444", fs=9, bold=False, ha="center"):
    ax.text(x, y, txt, ha=ha, va="center", fontsize=fs, style="italic",
            color=color, fontweight=("bold" if bold else "normal"), zorder=6)

# ---- central glycolysis backbone (x=0) ----
gx = 0.0
y_glc, y_g6p, y_f6p, y_fbp, y_tri, y_pyr = 9.3, 7.7, 6.1, 4.4, 2.6, 0.8
metab(gx, y_glc, "Glucose", GLY)
metab(gx, y_g6p, "Glucose-6-P", GLY)
metab(gx, y_f6p, "Fructose-6-P", GLY, bold=True)
metab(gx, y_fbp, "Fructose-1,6-BP", NODE, bold=True, fs=12, box="#FBE3E1")
metab(gx, y_tri, "DHAP  ⇌  G3P", GLY)
metab(gx, y_pyr, "Pyruvate", GLY)

arrow(gx, y_glc, gx, y_g6p, GLY);  enz(-0.95, (y_glc+y_g6p)/2, "HK1/2/3", GLY)
arrow(gx, y_g6p, gx, y_f6p, GLY);  enz(-0.7,  (y_g6p+y_f6p)/2, "GPI", GLY)
# F6P <-> F1,6BP : PFK (down) and FBPase (up) — both shared, red
arrow(gx-0.12, y_f6p, gx-0.12, y_fbp, NODE, lw=1.8)                 # PFK forward
arrow(gx+0.12, y_fbp, gx+0.12, y_f6p, NODE, lw=1.2, ls=(0,(3,2)))  # FBPase reverse
enz(1.55, (y_f6p+y_fbp)/2+0.18, "PFK (PFKL/M/P)", NODE, bold=True)
enz(1.45, (y_f6p+y_fbp)/2-0.30, "FBP1/2", NODE)
# F1,6BP <-> trioses : aldolase — THE node enzyme  (labels on the LEFT of the arrow)
arrow(gx, y_fbp, gx, y_tri, NODE, lw=2.0, style="<|-|>")
enz(-0.95, (y_fbp+y_tri)/2+0.18, "Aldolase", NODE, bold=True)
ax.text(-0.95, (y_fbp+y_tri)/2-0.22, "ALDOA / B / C", ha="center", va="center",
        fontsize=9.5, style="italic", color=NODE, fontweight="bold", zorder=6)
# trioses -> pyruvate (multi-step)
arrow(gx, y_tri, gx, y_pyr, GLY, lw=1.3, ls=(0,(1,1.5)))
enz(0.95, (y_tri+y_pyr)/2, "GAPDH…PKM", GLY, fs=8.5)

# ---- Pentose phosphate pathway (left) ----
px = -3.6
metab(px, y_g6p, "6-P-gluconate", PPP)
metab(px, y_f6p, "Ribulose-5-P", PPP)
metab(px, y_fbp-0.1, "Ribose-5-P /\nXylulose-5-P", PPP, fs=10)
arrow(gx, y_g6p, px+1.05, y_g6p, PPP, shrinkA=34); enz(-1.95, y_g6p+0.28, "G6PD", PPP)  # oxidative
arrow(px, y_g6p, px, y_f6p, PPP)
arrow(px, y_f6p, px, y_fbp+0.15, PPP)
# non-oxidative return to glycolysis at F6P and G3P
arrow(px+0.9, y_fbp-0.1, gx-1.35, y_f6p-0.05, PPP, lw=1.3, ls=(0,(4,2)))
arrow(px+0.9, y_fbp-0.3, gx-1.0, y_tri+0.1, PPP, lw=1.3, ls=(0,(4,2)))
enz(-2.7, 3.95, "TKT / TALDO", PPP, fs=8.8)
ax.text(px, y_glc, "Pentose phosphate pathway", ha="center", va="center",
        fontsize=11, color=PPP, fontweight="bold")

# ---- Fructose & mannose metabolism (right) ----
# mannose -> M6P -> F6P
mx = 4.5
metab(mx, y_glc-0.2, "Mannose", FRU)
metab(mx, y_g6p, "Mannose-6-P", FRU)
arrow(mx, y_glc-0.2, mx, y_g6p, FRU)
arrow(mx-1.0, y_g6p, gx+1.45, y_f6p+0.05, FRU); enz(2.7, 6.95, "MPI", FRU)
# fructose -> F1P -> trioses
fx = 3.1
metab(fx, y_f6p-0.05, "Fructose", FRU)
metab(fx, y_fbp, "Fructose-1-P", FRU)
arrow(fx, y_f6p-0.05, fx, y_fbp, FRU); enz(fx+0.85, (y_f6p+y_fbp)/2, "KHK", FRU)
arrow(fx-0.55, y_fbp-0.15, gx+1.1, y_tri+0.12, FRU); enz(2.85, 3.55, "(aldolase B)", FRU, fs=8.8)
ax.text(mx-0.3, y_glc+0.55, "Fructose & mannose metabolism", ha="center", va="center",
        fontsize=11, color=FRU, fontweight="bold")

# ---- shared-enzyme key (lower-left, clear of nodes) ----
ax.text(-4.9, 2.35, "Shared node enzymes", ha="left", va="center",
        fontsize=9.5, color=NODE, fontweight="bold")
ax.text(-4.9, 2.0, "ALDOA/B/C · PFKL/M/P · FBP1/2", ha="left", va="center",
        fontsize=9, color="#333333")
ax.text(-4.9, 1.68, "shared by all three pathways", ha="left", va="center",
        fontsize=8.3, color="#777777", style="italic")

ax.set_title("Glycolysis, fructose/mannose & pentose-phosphate metabolism\nconverge at the fructose-1,6-bisphosphate node",
             fontsize=13, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(output / "Fig1Bnode_FBP_convergence_schematic.pdf", bbox_inches="tight")
plt.savefig(output / "fbp_schematic.png", dpi=130, bbox_inches="tight")
plt.close()
print("wrote Fig1Bnode_FBP_convergence_schematic.pdf")

# ============================================================
# Figure 2 — 3-set Venn (manual)
# ============================================================
# region counts (computed from KEGG_metabolism_nc.gmt)
cnt = dict(G=52, F=20, P=19, GF=5, GP=3, FP=0, GFP=8)
shared = ["ALDOA", "ALDOB", "ALDOC", "FBP1", "FBP2", "PFKL", "PFKM", "PFKP"]

fig, ax = plt.subplots(figsize=(7.4, 6.6))
ax.set_xlim(-2.2, 2.6); ax.set_ylim(-2.3, 2.2); ax.axis("off"); ax.set_aspect("equal")

r = 1.15
cA = (-0.52, 0.34)   # Glycolysis
cB = ( 0.52, 0.34)   # Fructose/mannose
cC = ( 0.0, -0.54)   # PPP
for c, col in [(cA, GLY), (cB, FRU), (cC, PPP)]:
    ax.add_patch(Circle(c, r, facecolor=col, edgecolor=col, alpha=0.22, lw=2))
    ax.add_patch(Circle(c, r, facecolor="none", edgecolor=col, lw=2, alpha=0.9))

def rlab(x, y, n, fs=13, bold=False, color="black"):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=fs,
            fontweight=("bold" if bold else "normal"), color=color)

rlab(-1.15, 0.78, cnt["G"]); rlab(1.15, 0.78, cnt["F"]); rlab(0.0, -1.32, cnt["P"])
rlab(0.0, 0.86, cnt["GF"]); rlab(-0.66, -0.42, cnt["GP"]); rlab(0.66, -0.42, cnt["FP"])
rlab(0.0, 0.02, cnt["GFP"], fs=15, bold=True, color=NODE)

# set titles + sizes
ax.text(-1.5, 1.62, "Glycolysis /\nGluconeogenesis (68)", ha="center", va="center",
        fontsize=11, color=GLY, fontweight="bold")
ax.text(1.5, 1.62, "Fructose &\nmannose (33)", ha="center", va="center",
        fontsize=11, color=FRU, fontweight="bold")
ax.text(0.0, -1.95, "Pentose phosphate (30)", ha="center", va="center",
        fontsize=11, color=PPP, fontweight="bold")

# callout box listing the 8 shared genes, ALDOA highlighted
ax.annotate("", xy=(0.12, 0.05), xytext=(1.65, 0.95),
            arrowprops=dict(arrowstyle="-", color=NODE, lw=1.1))
bx, by = 1.72, 1.06
ax.add_patch(FancyBboxPatch((bx-0.06, by-1.18), 0.92, 1.28,
            boxstyle="round,pad=0.04", fc="#FBE3E1", ec=NODE, lw=1.3))
ax.text(bx+0.4, by-0.05, "8 shared", ha="center", va="top", fontsize=9.5,
        color=NODE, fontweight="bold")
genes_txt = []
for g in shared:
    genes_txt.append(g)
for i, g in enumerate(shared):
    col = NODE if g == "ALDOA" else "#333333"
    fw = "bold" if g == "ALDOA" else "normal"
    ax.text(bx+0.4, by-0.30-0.118*i, g, ha="center", va="top",
            fontsize=9.2, color=col, fontweight=fw)

ax.set_title("Genes shared by the three glucose-catabolism pathways",
             fontsize=13, fontweight="bold", pad=10)
plt.savefig(output / "Fig1Bvenn_3pathway_shared_genes.pdf", bbox_inches="tight")
plt.savefig(output / "fbp_venn.png", dpi=130, bbox_inches="tight")
plt.close()
print("wrote Fig1Bvenn_3pathway_shared_genes.pdf")

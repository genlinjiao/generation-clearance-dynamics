#!/usr/bin/env python3
"""Graphical abstract for the MaSIF audit paper — unified academic style.

Design system (Nature/Cell GA conventions):
- white background, thin 0.8 spines, no panel background fills
- bold panel letters (a)(b)(c) top-left, 9 pt bold panel titles
- single hue family (academic blue) + one warm accent (collapse red)
- golden_layout: equal-width panels, uniform gaps, center-axis symmetry
"""
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SCENE = os.path.join(HERE, "..", "..", "scene_mathematics", "extended", "molecular_scene")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "figure.dpi": 300,
})
INK = "#2B2B2B"
BLUE = "#4472C4"        # 主蓝 (统一色系)
BLUE_LT = "#A9BBD9"     # 浅蓝 (阶梯浅端)
GREEN = "#6A9E76"       # 绿 (true contacts)
RED = "#B94A48"         # 红 (collapse 对照, 唯一暖色强调)
GREY = "#9A9A9A"        # 灰 (baseline)


def load(name):
    with open(os.path.join(SCENE, name)) as f:
        return json.load(f)


def jnum(path):
    fname, _, rest = path.partition(":")
    d = load(os.path.join(SCENE, fname))
    cur = d
    for k in rest.split("/"):
        cur = cur[k]
    return float(cur)


def golden_layout(n_panels=3, x0=0.03, x1=0.99, y0=0.10, h=0.68,
                  gap_ratio=0.18):
    """Golden-ratio grid: equal-width panels, uniform gaps, symmetric."""
    total = x1 - x0
    w = total / (n_panels + (n_panels - 1) * gap_ratio)
    g = gap_ratio * w
    return [(x0 + i * (w + g), y0, w, h) for i in range(n_panels)]


fig = plt.figure(figsize=(7.2, 4.2))

(p1, p2, p3) = golden_layout(3, x0=0.10, x1=0.99, y0=0.13, h=0.64,
                             gap_ratio=0.22)
(ax1, ax2, ax3) = (fig.add_axes(list(p1)), fig.add_axes(list(p2)),
                   fig.add_axes(list(p3)))

for ax in (ax1, ax2, ax3):
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
    ax.tick_params(labelsize=7.5, width=0.8, length=3)

# ---- (a) negative-design ladder ----
r_easy = jnum("ppi_mvp_result.json:auroc_test")
r_far = jnum("masif_retrain_result.json:best_test_auroc")
r_mid = jnum("masif_full_midneg_result.json:best_test_auroc")
r_wp = jnum("masif_wrongpartner_result.json:best_test_auroc")
r_same = jnum("masif_v4_result.json:results/contrastive_same_neg")
ladder = [("easy", r_easy, BLUE_LT), ("far", r_far, "#8FA8CC"),
          ("mid", r_mid, "#7192BC"), ("wrong partner", r_wp, BLUE),
          ("same-struct", r_same, "#2F5597")]
for i, (lab, v, c) in enumerate(ladder):
    ax1.barh(i, v, height=0.62, color=c)
    ax1.text(v + 0.015, i, f"{v:.3f}", va="center", fontsize=7, color=INK)
ax1.axvline(0.5, color="k", lw=0.8)
ax1.set_yticks(range(len(ladder)))
ax1.set_yticklabels(["easy", "far", "mid", "wrong\npartner", "same-\nstruct"], fontsize=7.5)
ax1.set_xlim(0, 1.14)
ax1.set_xlabel("Test AUROC", fontsize=8)
ax1.set_title("(a) Negative-design ladder", fontsize=9, weight="bold",
              loc="left")

# ---- (b) collapse caught by gates ----
g3 = load(os.path.join(SCENE, "masif_v3_gate3_result.json"))
dots = g3["dots"]
gate_same = g3["auroc"]["pos_vs_neg_same"]
names = ["true\ncontacts", "same-struct\nnon-contacts", "cross-struct\nnegatives"]
vals = [dots["pos"], dots["neg_same"], dots["neg_cross"]]
cols3 = ["#4472C4", "#E8965A", "#B8BDB8"]
for i, (n, v, c) in enumerate(zip(names, vals, cols3)):
    ax2.bar(i, v, width=0.55, color=c)
    ax2.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=7.5, color=INK)
ax2.set_xticks(range(3))
ax2.set_xticklabels(names, fontsize=7)
ax2.set_ylim(0, 1.08)
ax2.set_title("(b) Collapse caught by gates\n"
              f"(neg-same gate AUROC {gate_same:.3f})",
              fontsize=9, weight="bold", loc="left")

# ---- (c) controlled comparison + two-stage ----
v4 = load(os.path.join(SCENE, "masif_v4_result.json"))["results"]["contrastive_same_neg"]
v5 = load(os.path.join(SCENE, "masif_v5_result.json"))["results"]["pos_vs_neg_same"]
rank = load(os.path.join(SCENE, "masif_bm55_full_result.json"))["aug_on_auroc"]
ax3.bar([0], [v4], width=0.5, color=GREY)
ax3.bar([1], [v5], width=0.5, color=BLUE)
ax3.text(0, v4 + 0.02, f"{v4:.3f}", ha="center", fontsize=7.5, color=INK)
ax3.text(1, v5 + 0.02, f"{v5:.3f}", ha="center", fontsize=7.5, color=INK)
ax3.annotate(f"+{v5 - v4:.2f}", xy=(0.5, (v4 + v5) / 2), ha="center",
             fontsize=8, color=INK)
ax3.set_xticks([0, 1])
ax3.set_xticklabels(["centroid\nresidues", "surface\ndescriptors"], fontsize=7.5)
ax3.set_ylim(0, 1.08)
ax3.set_title("(c) Controlled comparison\n"
              f"+ two-stage pipeline (rank {rank:.3f})",
              fontsize=9, weight="bold", loc="left")

# ---- banner ----
fig.text(0.5, 0.965, "Auditable protein-surface learning",
         ha="center", fontsize=13, weight="bold", color=INK)
fig.text(0.5, 0.918,
         "predictive performance  !=  construct validity   |   "
         "negative design is part of the task   |   "
         "every large number passes the gates first",
         ha="center", fontsize=7.5, color="#8A8A8A")

fig.savefig(os.path.join(OUT, "graphical_abstract.png"), dpi=300,
            facecolor="white")
print("graphical abstract written:",
      os.path.join(OUT, "graphical_abstract.png"))

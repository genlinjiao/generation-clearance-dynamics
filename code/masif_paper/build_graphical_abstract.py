#!/usr/bin/env python3
"""Graphical abstract for the MaSIF audit paper.

Three-panel layout: negative-design ladder (left) -> collapse caught by
gates (center) -> controlled representation comparison + two-stage
pipeline (right). All numbers read live from result JSON artifacts.

Aesthetic rules (plan-design + landscape principles):
- center-axis symmetry, golden-ratio panel widths, uniform gutters
- low-saturation palette, single accent color per panel
- no explanatory prose inside panels (numbers + short labels only)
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


def load(name):
    with open(os.path.join(SCENE, name)) as f:
        return json.load(f)


def jnum(path):
    """Read a dotted path like 'results/pos_vs_neg_same' from a JSON file."""
    fname, _, rest = path.partition(":")
    d = load(os.path.join(SCENE, fname))
    cur = d
    for k in rest.split("/"):
        cur = cur[k]
    return float(cur)


def golden_layout(n_panels=3, x0=0.135, x1=0.985, y0=0.10, h=0.68,
                  gap_ratio=0.18):
    """Golden-ratio grid layout (plan-design + landscape aesthetics).

    Panel width w and column gap g: g = gap_ratio * w;
    n*w + (n-1)*g = x1 - x0  ->  w = (x1-x0) / (n + (n-1)*gap_ratio).
    Returns [(x, y, w, h), ...] — equal-width, evenly-spaced panels.
    """
    total = x1 - x0
    w = total / (n_panels + (n_panels - 1) * gap_ratio)
    g = gap_ratio * w
    panels = []
    for i in range(n_panels):
        x = x0 + i * (w + g)
        panels.append((x, y0, w, h))
    return panels

fig = plt.figure(figsize=(7.2, 4.6))
# golden-ratio panel split: left 0.30-0.46, center 0.50-0.68, right 0.72-0.98
(p1, p2, p3) = golden_layout(3)
ax1 = fig.add_axes(list(p1))
ax2 = fig.add_axes(list(p2))
ax3 = fig.add_axes(list(p3))

# ---- Panel 1: negative-design ladder ----
r_easy = jnum("ppi_mvp_result.json:auroc_test")
r_far = jnum("masif_retrain_result.json:best_test_auroc")
r_mid = jnum("masif_full_midneg_result.json:best_test_auroc")
r_wp = jnum("masif_wrongpartner_result.json:best_test_auroc")
r_same = jnum("masif_v4_result.json:results/contrastive_same_neg")
ladder = [("easy", r_easy), ("far", r_far), ("mid", r_mid),
          ("wrong partner", r_wp), ("same-struct", r_same)]
cols = ["#B9C6DE", "#9FB3D1", "#85A0C4", "#6B8DB7", "#4C6EA8"]
for i, ((lab, v), c) in enumerate(zip(ladder, cols)):
    ax1.barh(i, v, height=0.62, color=c)
    ax1.text(v + 0.012, i, f"{v:.3f}", va="center", fontsize=7.5, color=INK)
ax1.axvline(0.5, color="k", lw=0.8)
ax1.set_yticks(range(len(ladder)))
ax1.set_yticklabels(["easy", "far", "mid", "wrong\npartner", "same-\nstruct"], fontsize=8)
ax1.set_xlim(0, 1.14)
ax1.set_xlabel("Test AUROC", fontsize=8.5)
ax1.set_title("(1) Negative-design ladder\nsame encoder, five schemes",
              fontsize=8.5)

# ---- Panel 2: collapse caught by gates ----
g = load(os.path.join(SCENE, "masif_v3_gate3_result.json"))
dots = g["dots"]
gate_same = g["auroc"]["pos_vs_neg_same"]
names = ["true\ncontacts", "same-struct\nnon-contacts", "cross-struct\nnegatives"]
vals = [dots["pos"], dots["neg_same"], dots["neg_cross"]]
cols2 = ["#5B9B7B", "#C2504B", "#8A8A8A"]
for i, (n, v, c) in enumerate(zip(names, vals, cols2)):
    ax2.bar(i, v, width=0.6, color=c)
    ax2.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=7.5, color=INK)
ax2.set_xticks(range(3))
ax2.set_xticklabels(names, fontsize=7)
ax2.set_ylim(0, 1.05)
ax2.set_title(f"(2) Collapse caught by gates\ngate AUROC {gate_same:.3f}",
              fontsize=8.5)

# ---- Panel 3: controlled comparison ----
v4 = load(os.path.join(SCENE, "masif_v4_result.json"))["results"]["contrastive_same_neg"]
v5 = load(os.path.join(SCENE, "masif_v5_result.json"))["results"]["pos_vs_neg_same"]
rank = load(os.path.join(SCENE, "masif_bm55_full_result.json"))["aug_on_auroc"]
ax3.bar([0], [v4], width=0.5, color="#8A8A8A")
ax3.bar([1], [v5], width=0.5, color="#4C6EA8")
ax3.text(0, v4 + 0.02, f"{v4:.3f}", ha="center", fontsize=7.5, color=INK)
ax3.text(1, v5 + 0.02, f"{v5:.3f}", ha="center", fontsize=7.5, color=INK)
ax3.annotate(f"+{v5 - v4:.2f}", xy=(0.5, (v4 + v5) / 2), ha="center",
             fontsize=8, color=INK)
ax3.set_xticks([0, 1])
ax3.set_xticklabels(["centroid\nresidues", "surface\ndescriptors"], fontsize=8)
ax3.set_ylim(0, 1.05)
ax3.set_title("(3) Controlled comparison\n+ two-stage pipeline", fontsize=8.5)

# ---- banner strip ----
fig.text(0.5, 0.945, "Auditable protein-surface learning",
         ha="center", fontsize=12, weight="bold", color=INK)
fig.text(0.5, 0.905,
         "predictive performance  !=  construct validity   |   "
         "negative design is part of the task   |   "
         "every large number passes the gates first",
         ha="center", fontsize=7.5, color="#8A8A8A")

fig.savefig(os.path.join(OUT, "graphical_abstract.png"), dpi=300,
            facecolor="white")
print("graphical abstract written:",
      os.path.join(OUT, "graphical_abstract.png"))

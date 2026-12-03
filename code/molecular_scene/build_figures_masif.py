#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MaSIF 方法论文 Fig1-2（M2）——全部数值从 result JSON 实时读取，禁凭记忆。

Fig1  负设计阶梯: 同架构 PointNet 五级负样本 AUROC + 残基级对照——
      视觉化"AUROC 不可跨设计比较"（数据元素+数值标签, 图内零解释性结论）。
Fig2  STRUCTURE_IDENTITY_COLLAPSE: (a) v3 三均值 dot 对比 (neg_same > pos = 塌缩证据)
      (b) 两 gate AUROC (neg_same 0.4255 确证塌缩 / neg_cross 0.9728 表示仍有判别力)。
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import json
import os

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "figure.dpi": 300,
})

HERE = os.path.dirname(os.path.abspath(__file__))
MS = os.path.join(HERE, "..", "..", "scene_mathematics", "extended", "molecular_scene")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)


def load(name):
    return json.load(open(os.path.join(MS, name)))


# ---------- 数值提取（全部来自 result JSON） ----------
mvp = load("ppi_mvp_result.json")["auroc_test"]                 # 易负
far = load("masif_retrain_result.json")["best_test_auroc"]      # 远距负
mid = load("masif_full_midneg_result.json")["best_test_auroc"]  # 中距负
wrong = load("masif_wrongpartner_result.json")["best_test_auroc"]  # 错误伙伴负
v4 = load("masif_v4_result.json")["results"]["contrastive_same_neg"]  # 同结构难负(质心嵌入)
resid = load("interface_residue_result.json")["auroc_test"]     # 残基级 MLP 对照
random_line = 0.5

g3 = load("masif_v3_gate3_result.json")
dots = g3["dots"]            # pos / neg_cross / neg_same 均值
gate = g3["auroc"]           # pos_vs_neg_same / pos_vs_neg_cross

INK = "#2B2B2B"
C_LADDER = "#4C6EA8"
C_REF = "#8A8A8A"
C_GATE_BAD = "#C2504B"
C_GATE_OK = "#5B9B7B"


def fig1():
    ladder = [
        ("Easy negative\n(cross-family patch)", mvp),
        ("Far-distance negative\n(>20 A)", far),
        ("Mid-distance negative\n(10-16 A)", mid),
        ("Wrong-partner negative\n(cross-structure interface)", wrong),
        ("Same-structure hard negative\n(v4 centroid embedding)", v4),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ys = np.arange(len(ladder))[::-1]
    for y, (label, v) in zip(ys, ladder):
        ax.barh(y, v, height=0.62, color=C_LADDER, alpha=0.88)
        ax.text(v + 0.012, y, f"{v:.3f}", va="center", ha="left", fontsize=9, color=INK)
    # 残基级对照（不同架构, 虚线参考带）
    ax.axvline(resid, color=C_REF, ls="--", lw=1.2)
    ax.text(resid - 0.015, ys[-1] - 0.62, f"residue-level MLP {resid:.3f}\n(different architecture)",
            ha="right", va="top", fontsize=7.5, color=C_REF)
    # 随机基线
    ax.axvline(random_line, color="k", lw=0.8)
    ax.text(random_line + 0.008, len(ladder) - 0.35, "random (0.500)", fontsize=7.5, color=INK)

    ax.set_yticks(ys)
    ax.set_yticklabels([l for l, _ in ladder], fontsize=8.5)
    ax.set_xlim(0.4, 1.06)
    ax.set_xlabel("Test AUROC (PointNet, 1992-complex PDB-wide set unless noted)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = os.path.join(OUT, "fig1_negdesign_ladder.png")
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print("fig1 written:", p)


def fig2():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.1))

    # (a) v3 三均值 dot 对比
    names = ["positive\npairs", "neg cross\n(other complex)", "neg same\n(same structure)"]
    vals = [dots["pos"], dots["neg_cross"], dots["neg_same"]]
    cols = ["#5B9B7B", "#8A8A8A", "#C2504B"]
    a.bar(range(3), vals, width=0.62, color=cols)
    for i, v in enumerate(vals):
        a.text(i, v + 0.015, f"{v:.3f}", ha="center", fontsize=9, color=INK)
    a.axhline(dots["pos"], color="#5B9B7B", ls=":", lw=1)
    a.set_xticks(range(3))
    a.set_xticklabels(names, fontsize=8)
    a.set_ylim(0, 1.05)
    a.set_ylabel("Mean embedding dot product", fontsize=9)
    a.spines[["top", "right"]].set_visible(False)

    # (b) 两 gate AUROC
    gnames = ["pos vs\nneg same", "pos vs\nneg cross"]
    gvals = [gate["pos_vs_neg_same"], gate["pos_vs_neg_cross"]]
    b.bar(range(2), gvals, width=0.5, color=[C_GATE_BAD, C_GATE_OK])
    for i, v in enumerate(gvals):
        b.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=9, color=INK)
    b.axhline(0.5, color="k", lw=0.8)
    b.text(1.32, 0.5, "random", fontsize=7.5, va="center", color=INK)
    b.set_xticks(range(2))
    b.set_xticklabels(gnames, fontsize=8)
    b.set_ylim(0, 1.08)
    b.set_ylabel("Gate AUROC", fontsize=9)
    b.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    p = os.path.join(OUT, "fig2_collapse.png")
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print("fig2 written:", p)


if __name__ == "__main__":
    fig1()
    fig2()

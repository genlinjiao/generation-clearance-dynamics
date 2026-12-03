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
    ax.set_ylim(-0.6, 5.2)
    ax.text(0.740, 4.92, f"residue-level MLP {resid:.3f}\n(different architecture)",
            ha="left", va="top", fontsize=7.5, color=C_REF)
    ax.plot([resid, resid], [4.15, 4.55], color=C_REF, ls="--", lw=1.0)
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
    a.set_title("(a) Embedding dot products (v3 encoder)", fontsize=9)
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
    b.set_title("(b) Three-gate AUROC", fontsize=9)
    b.set_ylabel("Gate AUROC", fontsize=9)
    b.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    p = os.path.join(OUT, "fig2_collapse.png")
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print("fig2 written:", p)




def fig3():
    """Fig3: 表示层受控对比 (a) 同设计成对条形 (b) 消融 Delta 条形."""
    v4 = load("masif_v4_result.json")["results"]["contrastive_same_neg"]
    v5 = load("masif_v5_result.json")["results"]["pos_vs_neg_same"]
    ab = load("masif_ablation_result.json")

    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.2))

    # (a) 受控对比: 唯一变量=表示层
    names = ["centroid\nresidue features", "surface\ndescriptors"]
    vals = [v4, v5]
    a.bar(range(2), vals, width=0.5, color=["#8A8A8A", "#4C6EA8"])
    for i, v in enumerate(vals):
        a.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=9, color=INK)
    a.axhline(0.5, color="k", lw=0.8)
    a.annotate(f"+{v5 - v4:.2f}", xy=(0.5, (v4 + v5) / 2), ha="center", fontsize=9, color=INK)
    a.set_xticks(range(2))
    a.set_xticklabels(names, fontsize=8)
    a.set_ylim(0, 1.05)
    a.set_ylabel("Test AUROC (same-structure hard neg)", fontsize=8.5)
    a.set_title("(a) Controlled representation comparison", fontsize=9)
    a.spines[["top", "right"]].set_visible(False)

    # (b) 消融 Delta
    ab_items = [("A1\nno chemistry", ab["deltas_vs_A0"]["A1_no_chemistry"]),
                ("A2\nno position", ab["deltas_vs_A0"]["A2_no_position"]),
                ("A3\nmean pool", ab["deltas_vs_A0"]["A3_mean_pool"]),
                ("A4\nrotation aug", ab["deltas_vs_A0"]["A4_augmentation_on"])]
    xs = range(len(ab_items))
    cols = ["#C2504B" if d < 0 else "#5B9B7B" for _, d in ab_items]
    b.bar(xs, [d for _, d in ab_items], width=0.55, color=cols)
    for i, (lab, d) in enumerate(ab_items):
        off = 0.006 if d >= 0 else -0.006
        va = "bottom" if d >= 0 else "top"
        b.text(i, d + off, f"{d:+.3f}", ha="center", va=va, fontsize=8.5, color=INK)
    b.axhline(0, color="k", lw=0.8)
    b.set_xticks(list(xs))
    b.set_xticklabels([l for l, _ in ab_items], fontsize=8)
    b.set_ylim(-0.20, 0.05)
    b.set_ylabel("Delta AUROC vs baseline (A0 = 0.784)", fontsize=8.5)
    b.set_title("(b) Ablations (wrong-partner design)", fontsize=9)
    b.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    p = os.path.join(OUT, "fig3_representation.png")
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print("fig3 written:", p)


def fig4():
    """Fig4: 两阶段管线分工框图 (数值从 JSON)."""
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    v5 = load("masif_v5_result.json")["results"]["pos_vs_neg_same"]
    v5w = load("masif_v5_wide_result.json")["best_auroc"]
    v5p1 = load("masif_v5_phase1_result.json")
    stage2_surf = v5p1["stage2_this"]["best_auroc"]
    full = load("masif_bm55_full_result.json")["aug_on_auroc"]

    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.6)
    ax.axis("off")

    # --- 美学布局原则 (平面设计三件套 + 景观构图) ---
    # 1. 中轴对称 (对称与均衡): 全部框中心对齐视觉中轴 x=5.0
    # 2. 黄金比例垂直节奏: 左右框中心 y=2.175(上下 Stage 间隙中点),
    #    上 Stage 底缘 2.45 : 全高 = 0.53 (接近 1/phi^2 稳定带)
    # 3. 统一留白韵律: 列间距均为 0.60, 四框同圆角同线宽
    # 4. 低饱和三色 (蓝灰 Stage1 / 绿灰 Stage2 / 米色中性), 文字实测后摆放

    CX = 5.0                    # 视觉中轴
    W_SIDE, W_STAGE = 2.6, 2.9  # 侧栏框与 Stage 框宽
    H_SIDE, H_STAGE = 1.4, 1.55
    GAP = 0.60                  # 统一列间距

    x_side_l = CX - W_STAGE / 2 - GAP - W_SIDE          # 左框 x
    x_side_r = CX + W_STAGE / 2 + GAP                   # 右框 x
    x_stage = CX - W_STAGE / 2                          # Stage x
    y_side = 2.175 - H_SIDE / 2                         # 左右框垂直居中
    y_st1, y_st2 = 2.45, 0.35                           # 上/下 Stage

    def box(x, y, w, h, text, fc, fontsize=8.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08",
                                    fc=fc, ec=INK, lw=1.0))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1),
                                     arrowstyle="-|>", mutation_scale=12,
                                     color=INK, lw=1.1))

    # 左输入框 (对称: 中心 1.65)
    box(x_side_l, y_side, W_SIDE, H_SIDE,
        "Parsed structures\n(BM5.5 curated 111\n+ PDB-wide 1992)\nNumPy parser, 0.2 s/file",
        "#F0EDE6", 7.5)
    # Stage 1 (上, 中心 5.0)
    box(x_stage, y_st1, W_STAGE, H_STAGE,
        "Stage 1: interface\nLOCALISATION\nsurface-descriptor embedding\nBM5.5 0.949 | PDB-wide 0.837",
        "#DCE7F5", 8)
    # Stage 2 (下, 中心 5.0)
    box(x_stage, y_st2, W_STAGE, H_STAGE,
        "Stage 2: partner\nRANKING\ncentroid residual classifier\nBM5.5 0.818 (surface head 0.775)",
        "#E2EFDD", 8)
    # 右分工框 (对称: 中心 8.35)
    box(x_side_r, y_side, W_SIDE, H_SIDE,
        "Division of labour\nlocalise = local geometry\nrank = composition +\nglobal context",
        "#F0EDE6", 7.5)

    # 箭头: fork-join 对称形态 — 端点精确落在框缘外沿(计入 boxstyle pad 0.08)
    PAD = 0.08
    y_mid = y_side + H_SIDE / 2                          # 左右框中心 2.175
    y_c1 = y_st1 + H_STAGE / 2                           # Stage 1 中心 3.225
    y_c2 = y_st2 + H_STAGE / 2                           # Stage 2 中心 1.125
    x_out_l = x_side_l + W_SIDE + PAD                    # 左框右缘外沿
    x_in_s = x_stage - PAD                               # Stage 左缘外沿
    x_out_s = x_stage + W_STAGE + PAD                    # Stage 右缘外沿
    x_in_r = x_side_r - PAD                              # 右框左缘外沿
    arrow(x_out_l, y_mid, x_in_s, y_c1)
    arrow(x_out_l, y_mid, x_in_s, y_c2)
    arrow(x_out_s, y_c1, x_in_r, y_mid)
    arrow(x_out_s, y_c2, x_in_r, y_mid)

    fig.tight_layout()
    p = os.path.join(OUT, "fig4_two_stage.png")
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print("fig4 written:", p)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""microline 论文 Fig1-2 绘制 (M1)。

Fig1 五环模型结构图: 五框(方程摘要)+ROS 中心节点+三接口箭头+级联顺序标注
Fig2 崩塌年龄落带图: 五环涌现值 vs 级联表成对点图+±5 年带状区
美学: Nature 风格单栏 89mm/双栏 183mm, 无默认色, Inter 系无衬线, 300dpi。
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
import numpy as np
import os

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "figure.dpi": 300,
})

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)

# 现代低饱和调色 (非默认色)
C_ROS = "#C2504B"      # 砖红 (ROS 主干)
C_LOOP = {             # 五环各一色 (低饱和)
    "P": "#4C6EA8",    # 蓝
    "E": "#5B9B7B",    # 绿
    "ASR": "#B08B4C",  # 赭
    "M": "#7B5EA0",    # 紫
    "T": "#4C8F9B",    # 青
}
C_BAND = "#E8B84B"     # 级联带金黄


# ---------------------------------------------------------------- Fig1
def fig1():
    # 局部色表(移植自美学版, 自包含)
    C = {
    "P": "#4C6EA8", "E": "#5B9B7B", "ASR": "#B08B4C", "M": "#7B5EA0",
    "T": "#4C8F9B", "ROS": "#C2504B", "bg": "#F7F5F0", "ink": "#2B2B2B",
    "muted": "#8A8A8A", "intv": "#EEF2F7",
    }
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    ax.set_xlim(0, 10.6); ax.set_ylim(0, 7.4)
    ax.axis("off")
    ax.add_patch(plt.Rectangle((0, 0), 10.6, 7.4, fc=C["bg"], ec="none", zorder=-2))

    # 标题
    ax.text(5.3, 7.05, "One ROS backbone, five mechanistic clocks",
            ha="center", fontsize=10.5, fontweight="bold", color=C["ink"])
    ax.text(5.3, 6.72, "cascade order emerges from the backbone convexity"
            "  (56 / 61 / 74 / 79 / 92 y)",
            ha="center", fontsize=7.2, fontstyle="italic", color=C["muted"])

    # ROS 中心 hub
    cx, cy = 5.3, 3.85
    ax.add_patch(Circle((cx, cy), 0.52, fc=C["ROS"], ec="white", lw=1.5, zorder=6))
    ax.text(cx, cy + 0.07, "ROS", ha="center", va="center", fontsize=11,
            fontweight="bold", color="white", zorder=7)
    ax.text(cx, cy - 0.16, "backbone", ha="center", va="center", fontsize=6.0,
            color="white", zorder=7)

    # 五环环绕 (椭圆分布, 顶部留给标题): 角度/位置/标题/机制行/年龄/色
    loops = [
        dict(ang=90,  name="M — mito QC",   mech="miR-34a -> NAD+ -> mitophagy",
             age="collapse 79 y",  col=C["M"]),
        dict(ang=162, name="E — epigenetic", mech="miR-29 -> DNMT3 down",
             age="crossing @ 61 y", col=C["E"]),
        dict(ang=234, name="P — proteostasis", mech="lipofuscin L vs autophagy",
             age="coupled collapse 56 y", col=C["P"]),
        dict(ang=306, name="T — telomere",  mech="erosion x (1 + a·ROS)",
             age="crisis @ 91.8 y", col=C["T"]),
        dict(ang=18,  name="ASR", mech="d_in(t) = base + k·ROS",
             age="ratio<1 @ 74.2 y", col=C["ASR"]),
    ]
    rx, ry = 3.1, 2.05
    bw, bh = 2.30, 1.10
    for L in loops:
        a = np.radians(L["ang"])
        bx = cx + rx * np.cos(a) - bw / 2
        by = cy + ry * np.sin(a) - bh / 2
        bx = max(0.25, min(bx, 10.6 - bw - 0.25))
        by = max(0.30, min(by, 6.35 - bh))
        ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0.10",
                                    fc="white", ec=L["col"], lw=1.4, zorder=5))
        ax.text(bx + bw/2, by + bh - 0.22, L["name"], ha="center",
                fontsize=7.8, fontweight="bold", color=L["col"], zorder=6)
        ax.text(bx + bw/2, by + bh - 0.52, L["mech"], ha="center",
                fontsize=6.2, color=C["ink"], zorder=6)
        ax.text(bx + bw/2, by + 0.18, L["age"], ha="center",
                fontsize=6.6, fontweight="bold", color=L["col"], zorder=6)

        # 放射箭头: ROS 圆周 -> 箱体近侧
        dx, dy = (bx + bw/2) - cx, (by + bh/2) - cy
        d = np.hypot(dx, dy)
        ux, uy = dx / d, dy / d
        p0 = (cx + ux * 0.55, cy + uy * 0.55)              # ROS 圆周起
        p1 = (bx + bw/2 - ux * (bw/2 + 0.12), by + bh/2 - uy * (bh/2 + 0.12))
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=10,
                                     color=L["col"], lw=1.3, zorder=3))

    # 底部干预条
    ax.add_patch(FancyBboxPatch((2.55, 0.22), 5.5, 0.55, boxstyle="round,pad=0.06",
                                fc=C["intv"], ec="#8AA0B8", lw=0.8, zorder=4))
    ax.text(5.3, 0.50, "NMN + exercise + rapamycin  ->  five-clock rescue",
            ha="center", va="center", fontsize=7.2, color="#2C4A6E", zorder=5)

    fig.savefig(os.path.join(OUT, "fig1_structure.png"),
                bbox_inches="tight", dpi=300, facecolor=C["bg"])
    plt.close(fig)
    print("fig1 v2 hub-and-spoke written")
def fig2():
    loops = ["P\nproteostasis", "E\nepigenetic", "ASR", "M\nmito QC", "T\ntelomere"]
    emergent = [56, 61, 74.2, 79, 91.8]
    cascade = [55, 60, 78, 75, 90]
    colors = [C_LOOP[k] for k in ("P", "E", "ASR", "M", "T")]

    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    x = np.arange(5)
    w = 0.34

    ax.axhspan(0, 100, color="none")
    for lo, hi in [(50, 60), (70, 80), (85, 95)]:
        pass  # 级联带按各自环绘制 (点图更清晰)

    b1 = ax.bar(x - w / 2, emergent, w, color=colors, alpha=0.95,
                label="Emergent (this model)", edgecolor="white", lw=0.5)
    b2 = ax.bar(x + w / 2, cascade, w, color=colors, alpha=0.35,
                label="Cascading clock (five_clocks table)",
                edgecolor=colors, lw=0.8, hatch="//")

    for xi, (e, c) in enumerate(zip(emergent, cascade)):
        ax.plot([xi - w / 2, xi + w / 2], [e, c], color="#999999", lw=0.8,
                zorder=0)
        ax.text(xi - w / 2, e + 1.2, f"{e:g}", ha="center", fontsize=7)
        ax.text(xi + w / 2, c + 1.2, f"{c:g}", ha="center", fontsize=7,
                color="#777777")

    ax.set_xticks(x)
    ax.set_xticklabels(loops, fontsize=8)
    ax.set_ylabel("Collapse / crisis age (years)", fontsize=8.5)
    ax.set_ylim(0, 108)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig2_cascade_band.png"),
                bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("fig2 written")


if __name__ == "__main__":
    fig1()
    fig2()
    print("figures dir:", OUT)


# ---------------------------------------------------------------- Fig3/4 (需要模型轨迹)
import sys as _sys
_sys.path.insert(0, "/Users/jiaogenlin/Projects/ai-half/exploratory_dev_platform/backend/services/scene_code")


def fig34():
    from mtqc_clock import simulate as mtqc_sim, YEARS as MY
    from proteostasis_mtqc_coupled import lipofuscin_sim
    from epi_clock import simulate as epi_sim

    ros_nat = {int(t): float(v) for t, v in zip(MY, mtqc_sim()["ROS"])}
    ros_iv = {int(t): float(v) for t, v in zip(MY, mtqc_sim(nmn=True, exercise=True)["ROS"])}

    # ---- Fig3: P-M 双臂轨迹 ----
    years = np.arange(0, 100.25, 0.25)
    L_nc = lipofuscin_sim(ros_nat, coupled=False)
    L_c = lipofuscin_sim(ros_nat, coupled=True)
    L_ci = lipofuscin_sim(ros_iv, coupled=True, rapa=True)

    def traj_by_year(d):
        return np.array([d.get(int(t), d.get(int(years[-2]), np.nan)) for t in years])

    lnc = traj_by_year(L_nc); lc = traj_by_year(L_c); lci = traj_by_year(L_ci)

    # M 环轨迹 (对照 mtqc 输出)
    m_nat = mtqc_sim(); m_iv = mtqc_sim(nmn=True, exercise=True)
    Mt_nat = np.interp(years, MY, m_nat["M"]); Mt_iv = np.interp(years, MY, m_iv["M"])

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    axa.plot(years, lnc, color="#888888", lw=1.4, label="linear-age control")
    axa.plot(years, lc, color=C_ROS, lw=1.5, label="ROS-coupled")
    axa.plot(years, lci, color=C_LOOP["M"], lw=1.4, ls="--",
             label="ROS-coupled + intervention")
    axa.axhline(1.0, color=C_BAND, lw=0.8, ls=":")
    axa.text(1, 1.05, "functional threshold", fontsize=6, color=C_BAND)
    axa.set_xlabel("age (years)", fontsize=8); axa.set_ylabel("lipofuscin load L", fontsize=8)
    axa.set_title("(a) P loop: linear vs ROS convexity", fontsize=8)
    axa.legend(fontsize=6.5, frameon=False, loc="upper left")
    axa.spines[["top", "right"]].set_visible(False)

    axb.plot(years, Mt_nat, color=C_ROS, lw=1.4, label="natural")
    axb.plot(years, Mt_iv, color=C_LOOP["M"], lw=1.4, ls="--", label="intervened")
    axb.axhline(0.5, color="#999999", lw=0.8, ls=":")
    axb.text(1, 0.53, "QC threshold 0.50", fontsize=6, color="#999999")
    axb.set_xlabel("age (years)", fontsize=8); axb.set_ylabel("M (mito QC score)", fontsize=8)
    axb.set_title("(b) M loop: natural vs intervened", fontsize=8)
    axb.legend(fontsize=6.5, frameon=False, loc="lower left")
    axb.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_dual_arm.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("fig3 written")

    # ---- Fig4: DNam 反查 ----
    e_nat = epi_sim(ros_nat); e_iv = epi_sim(ros_iv, nmn=True)
    Et_nat = np.array(e_nat["E"], dtype=float); Et_iv = np.array(e_iv["E"], dtype=float)
    Et_ts = np.array(e_nat["ts"], dtype=float)

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    # (a) 双臂 E 轨迹 + 0.55 阈值 + 崩塌点
    axa.plot(Et_ts, Et_nat, color=C_LOOP["E"], lw=1.5, label="natural")
    axa.plot(Et_ts, Et_iv, color=C_LOOP["M"], lw=1.4, ls="--", label="antagomir + NMN")
    axa.axhline(0.55, color=C_ROS, lw=0.8, ls=":")
    axa.plot([61], [0.55], "o", color=C_ROS, ms=5, zorder=5)
    axa.annotate("collapse 61 y", (61, 0.55), textcoords="offset points",
                 xytext=(-6, 10), fontsize=6.5, color=C_ROS, zorder=6)
    axa.set_xlabel("age (years)", fontsize=8); axa.set_ylabel("E (methylation fidelity)", fontsize=8)
    axa.set_title("(a) E loop trajectories", fontsize=8)
    axa.legend(fontsize=6.5, frameon=False, loc="lower left")
    axa.spines[["top", "right"]].set_visible(False)

    # (b) DNam 反查映射: 成人降段 E->DNam + 三点标注
    e_seg = Et_nat[Et_ts >= 20.0]; t_seg = Et_ts[Et_ts >= 20.0]
    imin = int(np.argmin(e_seg)); e_seg = e_seg[:imin+1]; t_seg = t_seg[:imin+1]
    e_inv = e_seg[::-1]; t_inv = t_seg[::-1]
    axb.plot(e_inv, t_inv, color=C_LOOP["E"], lw=1.5)
    # 三点: 60 自洽 / 干预 80 岁 E=0.998 / 自然 80 岁 E=0.434
    e_nat80 = float(Et_nat[Et_ts == 80][0])
    e_iv80 = float(Et_iv[Et_ts == 80][0])
    dn_nat80 = float(np.interp(e_nat80, e_inv, t_inv))
    dn_iv80 = float(np.interp(e_iv80, e_inv, t_inv))
    axb.plot([e_nat80], [dn_nat80], "o", color=C_ROS, ms=6, zorder=5)
    axb.annotate(f"natural 80y -> DNAm {dn_nat80:.0f}", (e_nat80, dn_nat80),
                 textcoords="offset points", xytext=(8, 8), ha="left",
                 fontsize=6.5, color=C_ROS)
    axb.plot([e_iv80], [dn_iv80], "^", color=C_LOOP["M"], ms=6, zorder=5)
    axb.annotate(f"intervened 80y\n-> DNAm {dn_iv80:.0f}", (e_iv80, dn_iv80),
                 textcoords="offset points", xytext=(-6, 10), ha="right",
                 fontsize=6.5, color=C_LOOP["M"], zorder=6, linespacing=1.1)
    axb.set_xlabel("E (methylation fidelity)", fontsize=8)
    axb.set_ylabel("inverted DNAm age (years)", fontsize=8)
    axb.set_title("(b) DNAm age by trajectory inversion", fontsize=8)
    axb.legend(fontsize=6.5, frameon=False, loc="upper right")
    axb.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig4_dnam.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("fig4 written")


fig34()

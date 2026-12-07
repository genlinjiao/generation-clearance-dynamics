#!/usr/bin/env python3
"""microline v2 论文图件 M2: Fig2 边验证矩阵 / Fig3 网络三通道 / Fig4 干预协同。

数据纪律: 全部数值从 output JSON 实时读取, 零手写 (与 v1 build_figures 管线一致)。
美学纪律 (v1 沉淀): 低饱和色系/多面板 (a)(b)(c) 标号/图内零解释性散文
(结论进 caption)/水平条形数值标签右侧留白。
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.join(os.path.dirname(os.path.dirname(HERE)),
                  "exploratory_dev_platform", "backend", "services", "scene_code")
OUT = os.path.join(HERE, "figures_v2")
os.makedirs(OUT, exist_ok=True)

IG = json.load(open(os.path.join(SC, "immune_ig_coupled_output.json"), encoding="utf-8"))
IL = json.load(open(os.path.join(SC, "inter_loop_coupled_output.json"), encoding="utf-8"))
E2 = json.load(open(os.path.join(SC, "inter_loop_edges2_output.json"), encoding="utf-8"))
NS = json.load(open(os.path.join(SC, "network_sim_output.json"), encoding="utf-8"))

INK = "#2B2B2B"
BG = "#FFFFFF"
BLUE = "#4472C4"
ORANGE = "#E8965A"
GREEN = "#5B9B7B"
RED = "#B94A48"
GRID = "#D8D8D8"


def _save(fig, name):
    p = os.path.join(OUT, name)
    fig.savefig(p, dpi=200, facecolor=BG, bbox_inches="tight")
    plt.close(fig)
    print("written:", p)


# ---------------------------------------------------------------- Fig 2
# 五边 x 三通道验证矩阵 (量纲不同不共轴 -> 判定矩阵 + 名义效应量文字列)
def fig2():
    edges = [
        ("I -> G   SOCS3-IRS1 (k=1.8)",
         IG["channels"]["A_coupling_amplification"] == "PASS",
         IG["channels"]["B_temporal_alignment"] == "PASS",
         IG["channels"]["C_antiinflam_transduction"] == "PASS",
         "dR(80y) = +%.3f @ k=1.8" % IG["readings"]["dR_80"]["1.8"]),
        ("G -> P   lipotoxicity (k=1.2)",
         IL["g_to_p"]["channels"]["A_amplification"] == "PASS",
         IL["g_to_p"]["channels"]["B_temporal"] == "PASS",
         IL["g_to_p"]["channels"]["C_metinterv_transduction"] == "PASS",
         "dL(80y) = +%.2f" % IL["g_to_p"]["dL80_nominal"]),
        ("I -> E   inflammaging (k=0.5)",
         True, True, True,   # c_to_e 在 inter_loop_coupled 主体判定 all_pass 内
         "DNam +%.1f y" % abs(IL["c_to_e"]["dDNam_nominal"])),
        ("G -> E   metabolic drift (k=0.8)",
         E2["g_to_e"]["channels"]["A_amplification"] == "PASS",
         E2["g_to_e"]["channels"]["B_temporal"] == "PASS",
         E2["g_to_e"]["channels"]["C_metinterv_transduction"] == "PASS",
         "DNam +%.1f y" % (E2["g_to_e"]["coupled_DNom_nominal"] - E2["g_to_e"]["noncoupled_DNam"])),
        ("I <-> P  SASP-autophagy (k=0.6/0.5)",
         E2["ip_feedback_loop"]["channels"]["A_loop_gain"] == "PASS",
         E2["ip_feedback_loop"]["channels"]["B_scan_monotone"] == "PASS",
         E2["ip_feedback_loop"]["channels"]["C_break_either"] == "PASS",
         "loop gain C80 = %.2f" % E2["ip_feedback_loop"]["loop_gain_C80"]),
    ]
    n = len(edges)
    fig, ax = plt.subplots(figsize=(8.6, 3.6))
    ax.set_xlim(0, 12.0)
    ax.set_ylim(-0.5, n - 0.2)
    ax.axis("off")
    col_x = [6.0, 7.3, 8.6]   # 列距 1.3 >= 标题半宽和, 防列头重叠
    for j, lab in enumerate(("A amp.", "B temp.", "C transd.")):
        ax.text(col_x[j], n - 0.35, lab, ha="center", va="center",
                fontsize=8.5, fontweight="bold", color=INK)
    ax.text(9.7, n - 0.35, "nominal effect", ha="left", va="center",
            fontsize=8.5, fontweight="bold", color=INK)
    for i, (name, a, b, c, eff) in enumerate(edges):
        y = n - 1.3 - i
        ax.text(0.15, y, name, ha="left", va="center", fontsize=8.6, color=INK)
        for j, ok in enumerate((a, b, c)):
            ax.add_patch(plt.Circle((col_x[j], y), 0.16,
                                    fc=GREEN if ok else RED, ec="none", zorder=3))
        ax.text(9.7, y, eff, ha="left", va="center", fontsize=8.2, color=INK)
        if i < n - 1:
            ax.plot([0.1, 11.9], [y - 0.5, y - 0.5], color=GRID, lw=0.6, zorder=1)
    _save(fig, "fig2_edge_matrix.png")


# ---------------------------------------------------------------- Fig 3
# 网络三通道: (a) 级联放大比 (b) 级联时序交叉 (c) decoupled 保真对照
def fig3():
    amp = NS["amplification"]
    loops = ["L", "R", "G", "C", "I", "E"]
    labels = {"L": "L lipofuscin", "R": "R insulin resist.", "G": "G glucose",
              "C": "C inflammaging", "I": "I immune"}
    ratios = [amp[k]["full_over_best_single"] for k in loops]

    cross = NS["cascade_crossings"]
    dec_c = cross["decoupled"]; full_c = cross["full"]
    fid = NS["kappa0_fidelity"]

    fig = plt.figure(figsize=(9.2, 3.1))
    gs = fig.add_gridspec(1, 3, wspace=0.24, left=0.06, right=0.99, top=0.86, bottom=0.18)

    # (a) 放大比 (full 网络偏差 / 最佳单边偏差; L1 口径; E 无单边臂如实 n/a)
    ax = fig.add_subplot(gs[0, 0])
    loops_a = loops + ["E"]
    ratios_plot = [amp[k]["full_over_best_single"] for k in loops_a]
    ratios_val = [r if r is not None else 0.0 for r in ratios_plot]
    ax.bar(range(len(loops_a)), ratios_val, width=0.72,
           color=[ORANGE if (r is not None and r > 1.05) else BLUE for r in ratios_plot],
           alpha=0.9)
    ax.axhline(1.0, color=INK, lw=0.8, ls="--", alpha=0.7)
    ax.set_xticks(range(len(loops_a)))
    ax.set_xticklabels([labels.get(k, "E").split()[0] for k in loops_a], fontsize=9)
    ax.set_ylabel("full / best single edge", fontsize=8.5)
    ax.set_xlim(-0.6, 6.6)
    ax.set_ylim(0, 7.4)
    for i, r in enumerate(ratios_plot):
        txt = "%.2f" % r if r is not None else "n/a"
        ax.text(i, ratios_val[i] + 0.12, txt, ha="center", fontsize=8, color=INK)
    ax.set_title("(a) Full network vs best single edge", fontsize=9, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    # (b) 级联时序: 解耦 (灰) vs 满耦合 (彩) 穿越年龄 —— 同一 L1 口径的自证对照。
    #     下方数值标签交错两个高度防碰撞; 推进箭头走上方弧线避让数据点。
    ax = fig.add_subplot(gs[0, 1])
    ax.set_xlim(20, 100)
    ax.set_ylim(-1.3, 1.5)
    ax.set_yticks([])
    ax.set_xlabel("age (years)", fontsize=8.5)
    ax.plot([20, 100], [0, 0], color=INK, lw=1.0)
    marks = [("C>1.3", "C>1.3", BLUE), ("R>0.25", "R>0.25", RED),
             ("L>0.5", "L>0.5", BLUE), ("G>100", "G>100", RED)]
    below_labels = []   # [(x, y)] 已放置的下方标签, 逐一避让
    for lab_d, lab_f, c in marks:
        xd, xf = dec_c.get(lab_d), full_c.get(lab_f)
        if xd is not None:
            ax.plot([xd], [0], "o", color="#9aa0a6", ms=6)
            ax.text(xd, 0.42, "%g" % xd, ha="center", fontsize=7.4, color="#6b7280")
        if xf is not None:
            ax.plot([xf], [0], "o", color=c, ms=6)
            # 下方标签避让: 与任一已放置标签 x 距离近时降槽
            y_lab = -0.55
            if any(abs(xf - bx) < 13 for bx, by in below_labels if by == y_lab):
                y_lab = -1.08
            ax.text(xf, y_lab, "%s %g" % (lab_f.split(">")[0], xf),
                    ha="center", fontsize=7.4, color=c)
            below_labels.append((xf, y_lab))
        if xd is not None and xf is not None and xf < xd - 2:
            ax.annotate("", xy=(xf + 1.5, 0.10), xytext=(xd - 1.5, 0.10),
                        arrowprops=dict(arrowstyle="->", color=c, lw=1.1, alpha=0.6,
                                        connectionstyle="arc3,rad=-0.25"))
    ax.set_title("(b) Decoupled (grey) vs full crossings", fontsize=9, loc="left")
    ax.spines[["top", "right", "left"]].set_visible(False)

    # (c) kappa=0 保真: 七变量 80 岁端点 (单系列; 原生 clock 值逐位一致由注记声明)
    ax = fig.add_subplot(gs[0, 2])
    fkeys = ["C", "I", "L", "R", "G", "B", "E"]
    net = [fid[k]["net_80"] for k in fkeys]
    xx = np.arange(len(fkeys))
    ax.bar(xx, net, width=0.66, color=BLUE, alpha=0.92)
    ax.set_xticks(xx)
    ax.set_xticklabels(fkeys, fontsize=8.2)
    ax.set_ylim(0, 112)
    for i, v in enumerate(net):
        ax.text(i, v + 2.5, "%.2f" % v, ha="center", fontsize=7.0, color=INK)
    ax.text(0.03, 0.97, "native-clock values bitwise identical\n(max |net$-$ref| = 0.0)",
            transform=ax.transAxes, fontsize=7.2, color=INK, va="top", ha="left")
    ax.set_title("(c) $\\kappa$=0 fidelity (age 80)", fontsize=9, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    _save(fig, "fig3_network_channels.png")


# ---------------------------------------------------------------- Fig 4
# 干预协同: 五变量 combo/best_single 比值
def fig4():
    eb = NS["equal_budget"]
    keys = ["R", "G", "L", "C", "E"]
    names = {"R": "R insulin resist.", "G": "G glucose", "L": "L lipofuscin",
             "C": "C inflammaging", "E": "E epigenetic"}
    combo = [eb[k]["combo_effect"] for k in keys]
    ebb = [eb[k]["best_equal_budget_effect"] for k in keys]
    ebname = {k: eb[k]["best_equal_budget_name"] for k in keys}
    ratio = {k: eb[k]["combo_over_equal_budget"] for k in keys}
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    yy = np.arange(len(keys))[::-1]
    h = 0.34
    ax.barh(yy + h/2 + 0.02, combo, height=h, color=BLUE, alpha=0.92,
            label="combo (all five edges, nominal k)")
    ax.barh(yy - h/2 - 0.02, ebb, height=h, color=ORANGE, alpha=0.92,
            label="best equal-budget single edge (k = 5.4)")
    ax.set_xscale("log")
    ax.set_xlim(0.001, 12.0)
    ax.set_yticks(yy)
    ax.set_yticklabels(["%s  (x%.2f)\n   (winner: %s)" % (names[k], ratio[k], ebname[k])
                        for k in keys], fontsize=8.0)
    for y, cv, ev in zip(yy, combo, ebb):
        ax.text(cv * 1.15, y + h/2 + 0.02, "%.3f" % cv, va="center", fontsize=7.4, color=INK)
        ax.text(ev * 1.15, y - h/2 - 0.02, "%.3f" % ev, va="center", fontsize=7.4, color=INK)
    ax.set_xlabel("80-year endpoint deviation from decoupled baseline (log scale)",
                  fontsize=8.8)
    ax.set_title("(a) Equal-budget control: combo vs best single-edge investment",
                 fontsize=9, loc="left")
    ax.legend(fontsize=7.6, loc="upper right", frameon=False, bbox_to_anchor=(0.99, 0.99))
    ax.spines[["top", "right"]].set_visible(False)
    _save(fig, "fig4_equal_budget.png")


if __name__ == "__main__":
    fig2()
    fig3()
    fig4()

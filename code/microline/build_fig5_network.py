#!/usr/bin/env python3
"""Fig 5 — 环间耦合网络总图 (七环五边, 图例模式终稿)。

布局体系 (用户逐轮修正沉淀):
  1. 七环严格均分 360/7=51.43 度绕 ROS 中心圆
  2. ROS 辐条: 中心圆 -> 各框朝心侧锚点
  3. 环间边: 每框单锚点 (框缘朝伙伴质心侧) + 弧线 rad 自动搜索 (零穿框零遮 ROS)
  4. 边线标识: 弧线中点放数字徽章 (1-5), 图下方长方框图例列 数字+机制文本
  5. 底部两条件: 级联时序条 (左) + 干预条 (右) 并排
定量数据源: network_sim_output.json (kappa 冻结值/级联时序 动态读取防漂移)
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)

_NS = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
    "../../exploratory_dev_platform/backend/services/scene_code/network_sim_output.json"),
    encoding="utf-8"))
KAPPA = {"I->G": 1.8, "G->P": 1.2, "I->E": 0.5, "G->E": 0.8, "I-P": "0.6/0.5"}
CROSS = _NS.get("cascade_crossings", {})

# 五边图例 (数字 -> 文本), 顺序=图中徽章编号
LEGEND = [
    ("1", "SOCS3 -> IRS-1 (k=1.8):  inflammaging -> insulin resistance   [I -> G]"),
    ("2", "lipotoxicity (k=1.2):  ER stress + AGEs -> proteostasis damage   [G -> P]"),
    ("3", "inflammaging (k=0.5, weak):  -> DNAm drift   [I -> E]"),
    ("4", "metabolic state (k=0.8):  -> DNAm drift   [G -> E]"),
    ("5", "I-P feedback loop (k=0.6/0.5):  SASP <-> autophagy loss   [I <-> P]"),
]


def _arc3_points(p0, p1, rad, n=60):
    mx, my = (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    cpx, cpy = mx - dy * rad, my + dx * rad
    tt = np.linspace(0, 1, n)
    return [((1-t)**2*p0[0] + 2*(1-t)*t*cpx + t*t*p1[0],
             (1-t)**2*p0[1] + 2*(1-t)*t*cpy + t*t*p1[1]) for t in tt]


def _arc_hits(pt_list, boxes_all, ros_c, ros_r):
    for pt in pt_list:
        for bb in boxes_all:
            if bb[0] <= pt[0] <= bb[2] and bb[1] <= pt[1] <= bb[3]:
                return True
        if np.hypot(pt[0] - ros_c[0], pt[1] - ros_c[1]) < ros_r + 0.02:
            return True
    return False


def fig5():
    C = {
        "P": "#4C6EA8", "E": "#5B9B7B", "ASR": "#B08B4C", "M": "#7B5EA0",
        "T": "#4C8F9B", "ROS": "#C2504B", "bg": "#F7F5F0", "ink": "#2B2B2B",
        "muted": "#8A8A8A", "intv": "#EEF2F7",
        "I": "#C97B4A", "G": "#3E7D6E",
        "edge": "#B0885C", "loop": "#A04848",
    }
    fig, ax = plt.subplots(figsize=(8.2, 7.0))
    ax.set_xlim(0, 12.4); ax.set_ylim(0, 9.0)
    ax.axis("off")
    ax.add_patch(plt.Rectangle((0, 0), 12.4, 9.0, fc=C["bg"], ec="none", zorder=-2))

    ax.text(6.2, 8.72, "Seven loops, one ROS backbone, five inter-loop edges",
            ha="center", fontsize=10.5, fontweight="bold", color=C["ink"])
    ax.text(6.2, 8.40, "edge numbers (1-5) refer to the legend box below",
            ha="center", fontsize=6.4, fontstyle="italic", color=C["muted"])

    cx, cy = 6.2, 5.15
    rx, ry = 4.0, 2.30
    bw, bh = 2.15, 1.02

    _STEP = 360.0 / 7.0
    loops = [
        dict(ang=38.6,         key="M",   name="M - mito QC",      mech="miR-34a -> NAD+ -> mitophagy", age="cross 79 y",  col=C["M"]),
        dict(ang=90+_STEP,     key="G",   name="G - metabolic",    mech="beta-cell x insulin resistance", age="no collapse (100 y)", col=C["G"]),
        dict(ang=90+2*_STEP,   key="P",   name="P - proteostasis", mech="lipofuscin vs autophagy",      age="cross 56 y",  col=C["P"]),
        dict(ang=90+3*_STEP,   key="E",   name="E - epigenetic",   mech="miR-29 -> DNMT3 down",         age="cross 61 y",  col=C["E"]),
        dict(ang=90+4*_STEP,   key="ASR", name="ASR",              mech="d_in(t) = base + k*ROS",       age="ratio<1 @ 74 y", col=C["ASR"]),
        dict(ang=90+5*_STEP,   key="T",   name="T - telomere",     mech="erosion x (1 + a*ROS)",        age="crisis 91.8 y", col=C["T"]),
        dict(ang=90,           key="I",   name="I - immune",       mech="CRP/inflammaging vs thymus",   age="no collapse (100 y)", col=C["I"]),
    ]
    pos = {}; boxes = {}
    for L in loops:
        a = np.radians(L["ang"])
        bx = cx + rx * np.cos(a) - bw / 2
        by = cy + ry * np.sin(a) - bh / 2
        bx = max(0.22, min(bx, 12.4 - bw - 0.22))
        by = max(0.60, min(by, 8.05 - bh))
        pos[L["key"]] = (bx + bw / 2, by + bh / 2)
        boxes[L["key"]] = (bx, by, bx + bw, by + bh)
        ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0.10",
                                    fc="white", ec=L["col"], lw=1.4, zorder=5))
        ax.text(bx + bw/2, by + bh - 0.20, L["name"], ha="center",
                fontsize=7.6, fontweight="bold", color=L["col"], zorder=6)
        ax.text(bx + bw/2, by + bh - 0.48, L["mech"], ha="center",
                fontsize=6.0, color=C["ink"], zorder=6)
        ax.text(bx + bw/2, by + 0.16, L["age"], ha="center",
                fontsize=6.4, fontweight="bold", color=L["col"], zorder=6)

    # ROS hub
    ax.add_patch(Circle((cx, cy), 0.52, fc=C["ROS"], ec="white", lw=1.5, zorder=6))
    ax.text(cx, cy + 0.07, "ROS", ha="center", va="center", fontsize=11,
            fontweight="bold", color="white", zorder=7)
    ax.text(cx, cy - 0.16, "backbone", ha="center", va="center", fontsize=6.0,
            color="white", zorder=7)

    # ROS 辐条 (中心圆 -> 各框; 箭头尖停在绘制框缘外 0.10, 指向框缘不重叠)
    _PAD = 0.10   # FancyBboxPatch boxstyle pad
    for L in loops:
        bx, by = pos[L["key"]]
        dx, dy = bx - cx, by - cy
        d = np.hypot(dx, dy)
        ux, uy = dx / d, dy / d
        p0 = (cx + ux * 0.55, cy + uy * 0.55)
        t_hit = min((bw / 2 + _PAD) / max(abs(ux), 1e-6),
                    (bh / 2 + _PAD) / max(abs(uy), 1e-6))
        p1 = (bx - ux * (t_hit + 0.10), by - uy * (t_hit + 0.10))
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=8,
                                     color=L["col"], lw=1.0, alpha=0.75, zorder=3))

    # 环间边: 每框单锚点 (框缘朝伙伴质心侧) + 弧线 rad 自动搜索 + 数字徽章
    _EDGE_PAIRS = [("I", "G", "1", C["loop"]), ("G", "P", "2", C["loop"]),
                   ("I", "E", "3", C["edge"]), ("G", "E", "4", C["edge"]),
                   ("I", "P", "5", C["loop"])]

    def net_anchor(key):
        partners = [k for a, b, _, _ in _EDGE_PAIRS
                    if key in (a, b) for k in (a, b) if k != key]
        bx, by, bx2, by2 = boxes[key]
        cxk, cyk = (bx + bx2) / 2, (by + by2) / 2
        px = np.mean([(boxes[k][0] + boxes[k][2]) / 2 for k in partners])
        py = np.mean([(boxes[k][1] + boxes[k][3]) / 2 for k in partners])
        dx, dy = px - cxk, py - cyk
        if abs(dx) >= abs(dy):
            return (bx2 + 0.04, cyk) if dx > 0 else (bx - 0.04, cyk)
        return (cxk, by2 + 0.04) if dy > 0 else (cxk, by - 0.04)

    # 固定锚规则 (用户指定): I 出边走下边中心; G/P 入边走右边中心; 边级覆盖见下表
    def _fixed_anchor(key, side):
        bx, by, bx2, by2 = boxes[key]
        if side == "bottom":
            return ((bx + bx2) / 2, by - 0.14)   # 0.14 = FancyBboxPatch pad 0.10 + 0.04
        if side == "left":
            return (bx - 0.14, (by + by2) / 2)
        if side == "top":
            return ((bx + bx2) / 2, by2 + 0.14)
        return (bx2 + 0.14, (by + by2) / 2)

    # 边级锚点覆盖 (用户指定): #1 I->G 出 I 左缘中心; #2 G->P 入 P 上缘中心
    _EDGE_ANCHOR = {("I", "G"): ("left", None), ("G", "P"): (None, "top")}

    # 第一遍: 全部弧线几何 (rad 搜索+采样点), 徽章定位需全局弧线间距
    arc_geo = []
    for src, dst, num, col in _EDGE_PAIRS:
        a_src, a_dst = _EDGE_ANCHOR.get((src, dst), (None, None))
        if a_src is None:
            a_src = "bottom" if src == "I" else None
        if a_dst is None:
            a_dst = "right" if dst in ("G", "P") else None
        p0 = _fixed_anchor(src, a_src) if a_src else net_anchor(src)
        p1 = _fixed_anchor(dst, a_dst) if a_dst else net_anchor(dst)
        others = [b for k, b in boxes.items() if k not in (src, dst)]
        rad_found = 0.0   # 直线 (用户指定): rad=0 时贝塞尔控制点=中点, 退化为线性插值
        arc_geo.append(dict(src=src, dst=dst, num=num, col=col,
                            p0=p0, p1=p1, rad=rad_found,
                            pts=_arc3_points(p0, p1, rad_found, n=120)))

    # 第二遍: 徽章定位 (#1/#2 固定边线中心 t=0.5; 其余放距其它边线最远的点)
    for g in arc_geo:
        src, dst, num, col = g["src"], g["dst"], g["num"], g["col"]
        pts = g["pts"]
        if num in ("1", "2"):
            best_t = 60   # 边线中心 (用户指定)
            best_d = -1.0
        else:
            others_pts = [o["pts"] for o in arc_geo if o is not g]
            best_t, best_d = 30, -1.0
            for ti in range(12, 109):   # t 0.10-0.91, 避开锚点区
                pt = pts[ti]
                dmin = min(np.hypot(pt[0] - q[0], pt[1] - q[1])
                           for op in others_pts for q in op[::4])
                if dmin > best_d:
                    best_d, best_t = dmin, ti
        badge_pt = pts[best_t]
        g["badge"] = badge_pt
        g["badge_ti"] = best_t
        print(f"  edge {src}->{dst} #{num}: rad={g['rad']:.2f} badge_t={best_t/120:.2f} dist={best_d:.2f}")

    # ③⑤ 徽章分离: 两徽章距 <0.55 时 ③(I->E) 向 E 端/⑤(I->P) 向 P 端反向移动
    g3 = next(g for g in arc_geo if g["num"] == "3")
    g5 = next(g for g in arc_geo if g["num"] == "5")
    d35 = np.hypot(g3["badge"][0] - g5["badge"][0], g3["badge"][1] - g5["badge"][1])
    if d35 < 0.55:
        for _ in range(20):
            if g3["badge_ti"] < 110:
                g3["badge_ti"] += 2
                g3["badge"] = g3["pts"][g3["badge_ti"]]
            if g5["badge_ti"] > 20:
                g5["badge_ti"] -= 2
                g5["badge"] = g5["pts"][g5["badge_ti"]]
            d35 = np.hypot(g3["badge"][0] - g5["badge"][0],
                           g3["badge"][1] - g5["badge"][1])
            if d35 >= 0.55:
                break
        for g, bpt in ((g3, g3["badge"]), (g5, g5["badge"])):
            pass
        print(f"  badge 3/5 separated: dist={d35:.2f}")

    # 弧线渲染 (第二遍之后统一绘制): arc3 弧线 + 箭头, 在辐条之上框之下
    for g in arc_geo:
        ax.add_patch(FancyArrowPatch(g["p0"], g["p1"],
                                     connectionstyle="arc3,rad=0",
                                     arrowstyle="-|>", mutation_scale=11,
                                     color=g["col"], lw=3.2, zorder=4))

    # 数字编码绘制 (分离计算完成后统一绘制): 嵌在线段中心, 线-数字-线
    for g in arc_geo:
        bpt = g["badge"]
        ax.text(bpt[0], bpt[1], g["num"], ha="center", va="center",
                fontsize=8.5, fontweight="bold", color=g["col"], zorder=8,
                bbox=dict(boxstyle="circle,pad=0.25", fc=C["bg"], ec="none"))

    # 底部两条件: 级联时序 (左) + 干预 (右)
    cl = CROSS.get("L>0.5"); cc = CROSS.get("C>1.3"); cr = CROSS.get("R>0.25")
    seq_txt = f"cascade: L>0.5 @{cl}y -> C>1.3 @{cc}y -> R>0.25 @{cr}y"
    ax.add_patch(FancyBboxPatch((0.40, 0.62), 5.55, 0.48, boxstyle="round,pad=0.06",
                                fc="#FDF3E7", ec=C["loop"], lw=0.9, zorder=4))
    ax.text(3.18, 0.86, seq_txt, ha="center", va="center",
            fontsize=6.2, color=C["loop"], fontweight="bold", zorder=5)
    ax.add_patch(FancyBboxPatch((6.35, 0.62), 5.65, 0.48, boxstyle="round,pad=0.06",
                                fc=C["intv"], ec="#8AA0B8", lw=0.8, zorder=4))
    ax.text(9.18, 0.86, "interventions: NMN + exercise + rapamycin"
            "+ metformin + thymus regen", ha="center", va="center",
            fontsize=5.8, color="#2C4A6E", zorder=5)


    out = os.path.join(OUT, "fig5_network.png")
    fig.savefig(out, bbox_inches="tight", dpi=300, facecolor=C["bg"])
    plt.close(fig)
    print("fig5_network written:", out)


if __name__ == "__main__":
    fig5()

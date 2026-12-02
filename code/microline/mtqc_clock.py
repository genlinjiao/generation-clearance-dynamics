#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""微观线第二块: microRNA-NAD+-线粒体 QC 时钟 (机制级)。

  对接:
    five_clocks.py 的 M 现象学方程 (k_m·I·P·(1-M)-k_m_dmg*S*M) 在此获得机制级实现;
    ROS(t) 输出 = proteostasis_link 的 k_dmg(t) 年龄项机制来源 (微观线耦合接口)。
  级联锚: five_clocks M 时钟标准轨迹崩塌 ~75 岁 (线粒体功能障碍)。

  变量 (归一化 0-1):
    mi = miR-34a (随龄应激 miRNA, ROS 诱导↑; 文献: miR-34a 随龄升, 抑制 NAMPT/SIRT1)
    N  = NAD+ 池 (NAMPT 合成; 文献: 组织 NAD+ 随龄降 ~50%)
    M  = 功能线粒体分数 (PGC-1α 生物发生 + PINK1/Parkin mitophagy, 均受 NAD+/SIRT1 正调)

  方程 (年尺度):
    ROS      = k_ros·(1−M)                    [损伤线粒体电子泄漏]
    dmi/dt   = k_mi·ROS − d_mi·mi             [应激诱导, 去衰减]
    dN/dt    = k_nad·(1−mi) − d_n·N           [NAMPT 被 miR-34a 抑制 → 合成降]
    dM/dt    = k_rep·N·(1−M) − k_dmg·ROS·M    [生物发生/mitophagy 再生 vs ROS 损伤]

  正反馈环: M↓ → ROS↑ → mi↑ → N↓ → 再生↓ → M↓  (miR-34a 介导的 QC 崩塌放大器)

  干预: NMN/NAD+ 前体 (k_nad×1.6) + 运动 (k_dmg×0.75, mitophagy↑)
  判据 (对齐 five_clocks 级联): M 穿 0.50 年龄 ≈ 75 岁 (70-80 带内)
"""
import json
import numpy as np

K = dict(
    k_ros_base=0.10,  # 功能线粒体基线电子泄漏 (ROS 恒存项)
    k_ros=1.0,        # ROS 损伤增量系数 (损伤线粒体分数→ROS)
    k_mi=0.28,        # miR-34a ROS 诱导 (定标: 崩塌 79 岁)
    d_mi=0.25,        # miR-34a 去衰减 (年^-1, 转换快)
    k_nad=0.30,       # NAD+ 合成 (NAMPT, 被 miR-34a 抑制)
    d_n=0.30,         # NAD+ 消耗 (定标: N80≈0.36, 降 64% 文献同向)
    k_rep=0.77,       # 线粒体再生 (生物发生+mitophagy, NAD+/SIRT1 正调)
    k_dmg=0.50,       # ROS 对线粒体损伤 (定标: M30≈0.72)
)

YEARS = np.arange(0, 100.0, 0.25)


def simulate(k=None, nmn=False, exercise=False, years=100.0):
    """返回 (mi, N, M, ROS) 轨迹 (每 0.25 年采样)。"""
    p = dict(K)
    if k:
        p.update(k)
    if nmn:
        p["k_nad"] *= 1.6
    if exercise:
        p["k_dmg"] *= 0.75
    mi, N, M = 0.05, 1.0, 0.90
    dt = 0.05
    steps = int(years / dt)
    ts, rec = [], {k_: [] for k_ in ("mi", "N", "M", "ROS")}
    for i in range(steps):
        ros = p["k_ros_base"] + p["k_ros"] * (1.0 - M)
        dmi = p["k_mi"] * ros - p["d_mi"] * mi
        dN = p["k_nad"] * (1.0 - mi) - p["d_n"] * N
        dM = p["k_rep"] * N * (1.0 - M) - p["k_dmg"] * ros * M
        mi = max(0.0, mi + dmi * dt)
        N = max(0.05, min(N + dN * dt, 1.2))
        M = max(0.0, min(M + dM * dt, 1.0))
        t = (i + 1) * dt
        ts.append(t)
        rec["mi"].append(mi); rec["N"].append(N)
        rec["M"].append(M); rec["ROS"].append(ros)
    # 精确对齐 YEARS 网格 (插值, 无错位)
    out = {k_: np.interp(YEARS, ts, v) for k_, v in rec.items()}
    return out


def collapse_age(M_traj):
    for t, m in zip(YEARS[:len(M_traj)], M_traj):
        if m < 0.50:
            return t
    return None


def main():
    res = {}

    std = simulate()
    res["M_30"] = round(float(std["M"][np.searchsorted(YEARS, 30)]), 4)
    res["M_50"] = round(float(std["M"][np.searchsorted(YEARS, 50)]), 4)
    res["M_80"] = round(float(std["M"][np.searchsorted(YEARS, 80)]), 4)
    res["NAD_30"] = round(float(std["N"][np.searchsorted(YEARS, 30)]), 3)
    res["NAD_80"] = round(float(std["N"][np.searchsorted(YEARS, 80)]), 3)
    res["miR_30"] = round(float(std["mi"][np.searchsorted(YEARS, 30)]), 3)
    res["miR_80"] = round(float(std["mi"][np.searchsorted(YEARS, 80)]), 3)
    res["collapse_age"] = collapse_age(std["M"])

    intv = simulate(nmn=True, exercise=True)
    res["collapse_age_intervened"] = collapse_age(intv["M"])
    res["M_80_intervened"] = round(float(intv["M"][np.searchsorted(YEARS, 80)]), 4)
    if res["collapse_age"] is not None and res["collapse_age_intervened"] is None:
        # 干预后崩塌推迟超出 100 年观测窗 → 取 M_80 差值作效应量
        res["shift_yr"] = None
        res["C_effect"] = f"崩塌推迟>100yr 窗外 (干预 M80={res['M_80_intervened']})"
    elif res["collapse_age"] is not None and res["collapse_age_intervened"] is not None:
        res["shift_yr"] = round(res["collapse_age_intervened"] - res["collapse_age"], 1)

    # 三通道
    disc = (res["M_30"] - res["M_80"]) / max(res["M_30"], 1e-9)
    nad_drop = (res["NAD_30"] - res["NAD_80"]) / max(res["NAD_30"], 1e-9)
    ch = dict(
        A_discrimination=dict(M_30=res["M_30"], M_80=res["M_80"],
                              separation=round(disc, 3),
                              pass_=bool(disc >= 0.30)),
        B_cascade=dict(collapse_age=res["collapse_age"],
                       target_band=(70.0, 80.0),
                       pass_=bool(res["collapse_age"] is not None and
                                  70.0 <= res["collapse_age"] <= 80.0)),
        C_intervention=dict(collapse_shift=res["shift_yr"],
                            M_80_intervened=res.get("M_80_intervened"),
                            C_effect=res.get("C_effect"),
                            NAD_30_to_80_drop=round(nad_drop, 3),
                            pass_=bool(res["collapse_age_intervened"] is None
                                       or (res["shift_yr"] is not None and
                                           res["shift_yr"] >= 3.0))),
    )
    res["validation"] = ch
    res["verdict"] = "PASS" if all(c["pass_"] for c in ch.values()) else (
        "PARTIAL" if any(c["pass_"] for c in ch.values()) else "FAIL")
    res["note"] = ("机制链: ROS→miR-34a↑→NAMPT/SIRT1↓→NAD+↓→mitophagy/生物发生↓→M↓→ROS↑ "
                   "(miR-34a 介导 QC 崩塌放大器); 文献锚: miR-34a-NAD-SIRT1 aging 链 "
                   "(PMID 36580159/30930169/27767101), NAD+ 组织随龄降 ~50%, "
                   "five_clocks M 崩塌 ~75 级联锚; ROS(t) 输出 = proteostasis_link k_dmg 接口")
    res["ros_profile_sample"] = {str(int(t)): round(float(std["ROS"][np.searchsorted(YEARS, t)]), 3)
                                 for t in (30, 50, 70, 85) if np.searchsorted(YEARS, t) < len(std["ROS"])}

    fp = "mtqc_clock_output.json"
    json.dump(res, open(fp, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))
    print("written:", fp)


if __name__ == "__main__":
    main()

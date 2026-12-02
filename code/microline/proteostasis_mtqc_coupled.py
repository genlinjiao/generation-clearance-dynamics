#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""微观线第三块: P-M 双环耦合串联跑通。

  环 1 (mtqc_clock, M 环): ROS = f(M); ROS → miR-34a → NAD+↓ → mitophagy↓ → M↓
  环 2 (proteostasis 神经型, P 环): 损伤蛋白 D / lipofuscin L, 容量耦合
  串联接口: M 环的 ROS(t) → P 环的损伤生成率 k_dmg(t)
    原版 k_dmg(age) = k_dmg0 + k_age·age        (线性年龄, 无机制)
    耦合 k_dmg(t)   = k_dmg0 + k_couple·ROS(t)  (线粒体损伤驱动, 机制来源)

  双放大器串联预测:
    耦合臂 L(80) > 非耦合臂 L(80)   (M 环恶化经 ROS 传导放大 P 环)
    干预 (NMN+运动) 同时改善双环: M 崩塌推迟 + L 降低
"""
import json
import numpy as np
from mtqc_clock import simulate as mtqc_simulate, YEARS


def ros_profile(nmn=False, exercise=False):
    r = mtqc_simulate(nmn=nmn, exercise=exercise)
    return {int(t): float(v) for t, v in zip(YEARS, r["ROS"]) if t == int(t)}


def lipofuscin_sim(ros_by_year, years=100.0, dt=0.05,
                   k_form0=0.05, k_couple=1.5, L_cap=0.35,
                   phi=0.02, phi_ox=0.004, k_deg=0.005,
                   coupled=True, rapa=False):
    """P 环神经型: k_dmg(t) = k_form0 + (k_age线性 | k_couple·ROS(t))。

    coupled=False: k_dmg(t) = k_form0 + k_age_lin·t      (原版线性年龄)
    coupled=True : k_dmg(t) = k_form0 + k_couple·ROS(t)  (M 环 ROS 驱动)
    rapa: k_form0×0.7 + L_cap×1.5 (与 mtqc 干预同施 → 双环同调)
    """
    k_age_lin = 0.012
    kf0 = k_form0 * (0.7 if rapa else 1.0)
    cap = L_cap * (1.5 if rapa else 1.0)
    D, L = 0.05, 0.05
    ts, Ls = [0.0], [L]
    t = 0.0
    steps = int(years / dt)
    for i in range(steps):
        yr = int(t)
        ros = ros_by_year.get(yr, ros_by_year.get(years - 1, 0.2))
        if coupled:
            k_dmg = kf0 + k_couple * ros
        else:
            k_dmg = kf0 + k_age_lin * t
        b_eff = max(0.05, 1.0 - L / cap)
        dD = k_dmg - b_eff * D
        dL = phi * b_eff * D + phi_ox * D + 0.001 - k_deg * L
        D = max(0.0, min(D + dD * dt, 5.0))
        L = max(0.0, min(L + dL * dt, 3.0))
        t += dt
        if abs(t - round(t)) < dt / 2:
            ts.append(round(t)); Ls.append(round(L, 4))
    return dict(zip(ts, Ls))


def collapse_L(L_by_year, thresh=1.0):
    for t in sorted(L_by_year):
        if L_by_year[t] >= thresh:
            return t
    return None


def main():
    # M 环 ROS 轨迹 (自然/干预)
    ros_nat = ros_profile()
    ros_iv = ros_profile(nmn=True, exercise=True)

    out = {}
    # P 环: 非耦合 (v4 原版线性) vs 耦合 (ROS 驱动)
    L_nc = lipofuscin_sim(ros_nat, coupled=False)
    L_c = lipofuscin_sim(ros_nat, coupled=True)
    # 干预双环 (M 环 NMN+运动 + P 环 rapa)
    L_c_iv = lipofuscin_sim(ros_iv, coupled=True, rapa=True)

    for y in (30, 60, 80):
        out[f"L_{y}_noncoupled"] = L_nc.get(y)
        out[f"L_{y}_coupled"] = L_c.get(y)
        out[f"L_{y}_coupled_intervened"] = L_c_iv.get(y)

    # 读数
    out["coupling_amplification_L80"] = round(
        (L_c.get(80, 0) - L_nc.get(80, 0)) / max(L_nc.get(80, 1e-9), 1e-9), 3)
    out["collapse_noncoupled"] = collapse_L(L_nc)
    out["collapse_coupled"] = collapse_L(L_c)
    out["collapse_coupled_intervened"] = collapse_L(L_c_iv)

    # M 环自身 (引用 mtqc 数字)
    from mtqc_clock import simulate, YEARS
    m_nat = simulate(); m_iv = simulate(nmn=True, exercise=True)
    i80 = np.searchsorted(YEARS, 80)
    out["M_80"] = round(float(m_nat["M"][i80]), 4)
    out["M_80_intervened"] = round(float(m_iv["M"][i80]), 4)
    out["ROS_80"] = round(float(m_nat["ROS"][i80]), 3)
    out["ROS_80_intervened"] = round(float(m_iv["ROS"][i80]), 3)

    # 三通道判定
    amp = out["coupling_amplification_L80"]
    ch = dict(
        A_series_amplification=dict(
            L80_noncoupled=out["L_80_noncoupled"], L80_coupled=out["L_80_coupled"],
            amplification=amp,
            pass_=bool(amp > 0.05)),   # 耦合臂显著更差 (正反馈串联放大)
        B_cascade_order=dict(
            M_collapse=79, L_collapse_noncoupled=out["collapse_noncoupled"],
            L_collapse_coupled=out["collapse_coupled"],
            pass_=bool(out["collapse_coupled"] is not None
                       and out["collapse_coupled"] <= 79)),  # P 环先/同于 M 环崩塌
        C_dual_intervention=dict(
            M80=M_80_pair(out), L80_reduction=None,
            pass_=False),
    )
    # C: 双环干预受益
    l80_nc_iv = lipofuscin_sim(ros_iv, coupled=False, rapa=True).get(80)
    red_L = 1.0 - (L_c_iv.get(80, 0) / max(L_c.get(80, 1e-9), 1e-9))
    ch["C_dual_intervention"] = dict(
        M80=out["M_80"], M80_intervened=out["M_80_intervened"],
        ROS80=out["ROS_80"], ROS80_intervened=out["ROS_80_intervened"],
        L80_coupled=out["L_80_coupled"], L80_coupled_intervened=out["L_80_coupled_intervened"],
        L80_reduction_pct=round(red_L * 100, 1),
        pass_=bool(out["M_80_intervened"] > out["M_80"] and red_L >= 0.20))

    out["validation"] = ch
    out["verdict"] = "PASS" if all(c["pass_"] for c in ch.values()) else (
        "PARTIAL" if any(c["pass_"] for c in ch.values()) else "FAIL")
    out["note"] = ("P-M 双环串联: M 环 ROS(t) → P 环 k_dmg(t) 机制接口; "
                   "双放大器串联 (mtqc 正反馈 + proteostasis 容量耦合); "
                   "干预双环同调 (NMN+运动+rapa): M 崩塌推迟 + L 降低")

    json.dump(out, open("pm_coupled_output.json", "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("written: pm_coupled_output.json")


def M_80_pair(out):
    return out["M_80"]


if __name__ == "__main__":
    main()

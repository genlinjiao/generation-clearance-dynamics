#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""微观线第六块: T 端粒环机制级 (五维时钟第五环, 级联 ~90 端粒危机)。

  生物学:
    端粒随细胞复制线性缩短 (体细胞 telomerase 沉默, Hayflick)
    氧化应激加速端粒侵蚀 (G 富集序列对 ROS 损伤敏感, 文献: 氧化条件下缩短加速数十倍)
    telomerase 低水平补偿 (干细胞活跃/体细胞微弱; 运动与热量限制报告活性↑)

  变量: T = 端粒长度归一化 (1=新生儿 11kb, 0.3=危机阈值 ~4.5kb, 0=完全耗竭)
  方程 (年尺度, five_clocks 线性+floor 结构 + ROS 接口):
    dT/dt = −k_tel·(1 + α·ROS(t))·T + k_rec·(1−T)·κ
            [复制性侵蚀 (ROS 加速)]   [telomerase 低水平补偿]
    ROS(t): M 环 (mtqc_clock) 接口 — 氧化加速侵蚀
  危机判定: T 穿 0.30 (端粒危机, five_clocks 级联表 ~90)。
  干预: NMN+运动 (经 M 环 ROS↓) + telomerase 激活假设 (k_rec×1.4, 研究级)。
"""
import json
import numpy as np
from mtqc_clock import simulate as mtqc_simulate, YEARS

K = dict(
    k_tel=0.011,     # 复制性侵蚀基线 (1/yr, 定标: T 穿 0.30 ≈ 90 岁)
    alpha=0.9,       # ROS 加速侵蚀系数 (氧化端粒损伤倍增)
    k_rec=0.008,     # telomerase 补偿速率 (体细胞低水平)
    kappa=0.30,      # 补偿效率 (five_clocks 同构 0.3)
)
YEARS_T = np.arange(0, 100.0, 0.25)


def simulate(ros_by_year, years=100.0, telomerase_boost=False):
    k_tel = K["k_tel"]
    alpha = K["alpha"]
    k_rec = K["k_rec"] * (1.4 if telomerase_boost else 1.0)
    kappa = K["kappa"]
    T = 1.0
    dt = 0.05
    ts, Ts = [0.0], [T]
    t = 0.0
    for i in range(int(years / dt)):
        yr = int(t)
        ros = ros_by_year.get(yr, ros_by_year.get(max(ros_by_year), 0.35))
        dT = -k_tel * (1.0 + alpha * ros) * T + k_rec * (1.0 - T) * kappa
        T = max(0.0, min(T + dT * dt, 1.0))
        t += dt
        ts.append(t); Ts.append(T)
    out = {k_: np.interp(YEARS_T, ts, v) for k_, v in
           {"T": Ts}.items()}
    out["T"] = np.interp(YEARS_T, ts, Ts)
    return out


def crisis_age(T_traj):
    for t, v in zip(YEARS_T, T_traj):
        if v < 0.30:
            return round(float(t), 1)
    return None


def main():
    ros_nat = {int(t): float(v) for t, v in zip(YEARS_T, mtqc_simulate()["ROS"])}
    ros_iv = {int(t): float(v) for t, v in zip(YEARS_T, mtqc_simulate(nmn=True, exercise=True)["ROS"])}

    nat = simulate(ros_nat)
    iv = simulate(ros_iv, telomerase_boost=True)   # NMN/运动 → ROS↓ + telomerase↑

    def at(tr, y):
        return round(float(tr["T"][np.searchsorted(YEARS_T, y)]), 4)

    out = dict(
        T_30=at(nat, 30), T_50=at(nat, 50), T_70=at(nat, 70), T_90=at(nat, 90),
        T_90_intervened=at(iv, 90),
        crisis_age=crisis_age(nat["T"]), crisis_age_intervened=crisis_age(iv["T"]),
    )
    disc = (out["T_30"] - out["T_90"]) / max(out["T_30"], 1e-9)
    ch = dict(
        A_discrimination=dict(T_30=out["T_30"], T_90=out["T_90"],
                              separation=round(disc, 3),
                              pass_=bool(disc >= 0.40)),
        B_cascade=dict(crisis_age=out["crisis_age"], target_band=(85.0, 95.0),
                       pass_=bool(out["crisis_age"] is not None and
                                  85.0 <= out["crisis_age"] <= 95.0)),
        C_intervention=dict(crisis_age_intervened=out["crisis_age_intervened"],
                            T_90_intervened=out["T_90_intervened"],
                            pass_=bool(out["crisis_age_intervened"] is None or
                                       out["crisis_age_intervened"] >
                                       (out["crisis_age"] or 0) + 3.0)),
    )
    out["validation"] = ch
    out["verdict"] = "PASS" if all(c["pass_"] for c in ch.values()) else (
        "PARTIAL" if any(c["pass_"] for c in ch.values()) else "FAIL")
    out["note"] = ("T 环机制: 复制性侵蚀 (ROS 加速, 文献: 氧化应激端粒缩短加速) + "
                   "telomerase 低水平补偿; ROS(t) = M 环接口; 级联锚: T 穿 0.30 ~90 "
                   "(five_clocks 级联表端粒危机); 干预: NMN/运动 (ROS↓) + telomerase 激活 (研究级)")

    json.dump(out, open("telomere_clock_output.json", "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("written: telomere_clock_output.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""老年性黄斑变性机制层 — drusen 积累 + CNV 新生血管事件(第二十一条件)。

  A: RPE/光感受器功能(不可逆) / B: drusen/新生血管负荷 / R: CNV 活动(VEGF)
  视力代数: va = clamp(A*1.1, 0.02, 1.2) (小数视力)
  新生血管事件: R>0.5 且 B 高 → 湿性 AMD(急速视力下降)——抗 VEGF
  注射可压活动(R 清除)但损伤不可逆(止损语义同青光眼)。
  干预: AREDS2 营养素(干转湿风险-25%) / 戒烟(强危险因素) /
  抗 VEGF(活动期控制) [处方]。

锚点: AREDS2 报告 / 抗 VEGF 月注射方案 / 50+ 致盲首因。
"""
from bone_mechanistic import ag_from_age


class AMDMechanistic:
    def __init__(self, params=None, A0=0.95, B0=0.35, R0=0.10,
                 intervention=None):
        p = {"k_B0": 0.50, "d_B": 0.50, "B_max": 1.30, "B50": 0.80,
             "k_dmg": 0.10, "alpha_R": 1.10, "d_R": 1.40}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})

    def _va_of(self, A):
        return max(0.02, min(1.2, A * 1.1))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dR = p["alpha_R"] * (B / (B + 0.55)) * ag * self.intervention.get(
            "vegf", 0.0) + 0.0 - p["d_R"] * (1.0 + 4.0 * self.intervention.get(
                "vegf", 0.0)) * R
        dA = -p["k_dmg"] * self._hill(B, R) * A
        return dA, dB, dR

    def _hill(self, B, R):
        p = self.p
        x = B * (0.5 + R)
        return x * x / (0.55 ** 2 + x * x)

    def simulate(self, t_end=15.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._va_of(A), 2), R)]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._va_of(A), 2), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.90, B0=0.60, ag=2.2, years=10.0):
    IVS = {
        "none":    {},
        "AREDS2":  {"k_B0_mult": 0.75},
        "戒烟":     {"k_B0_mult": 0.70},
        "抗VEGF活动期": {"vegf": 1.0},
    }
    rows = []
    for phase, B0_ in (("早期 drusen", 0.45), ("进展期", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = AMDMechanistic(A0=A0, B0=B0_, intervention=iv)
            tr = m.simulate(t_end=years, dt=0.05)
            row["effects"][name] = {"VA_inf": round(tr[-1][3], 2),
                                    "needs_rx": name == "抗VEGF活动期"}
        rows.append(row)
    return rows


def phase_advice(va, age=None):
    ag = ag_from_age(age) if age else 1.0
    va = float(va)
    A0 = max(0.05, min(1.0, va / 1.1))
    IVS = {"AREDS2": {"k_B0_mult": 0.75}, "戒烟": {"k_B0_mult": 0.70},
           "抗VEGF活动期": {"vegf": 1.0}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = AMDMechanistic(A0=A0, B0=0.60, intervention=iv)
        tr = m.simulate(t_end=10.0, dt=0.05)
        measures.append({"name": name, "VA_inf": round(tr[-1][3], 2),
                         "needs_rx": name == "抗VEGF活动期",
                         "verdict": ("活动期控制(月注射, 止损)" if name == "抗VEGF活动期"
                                     else "延缓(危险因素管理)")})
    stage = ("晚期" if va < 0.3 else "中期" if va < 0.5 else "早期")
    headline = (f"AMD {stage}: 抗 VEGF 控制新生血管活动但损伤不可逆(止损)——"
                "AREDS2+戒烟管理危险因素(需眼科处方)")
    return {"phase": stage, "A0": round(A0, 3), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(止损语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=55, end_age=90, frailty=1.0, intervention=None):
    A, B = 0.97, 0.30
    adv_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = AMDMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        va, _, _, _ = m.attractor(t_end=1.0)
        A = va / 1.1
        if adv_age is None and va < 0.5:
            adv_age = age
        out.append((age, round(va, 2)))
        age += 1
    return out, adv_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: e["VA_inf"] for n, e in row["effects"].items()})
    traj, adv = aging_trajectory(55, 90)
    print(f"进展年龄: {adv}")


if __name__ == "__main__":
    _demo()

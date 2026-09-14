#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""糖尿病视网膜病变机制层 — 微血管损伤 + 增殖期事件(第二十四条件泛化)。

  A: 视网膜微血管功能(不可逆) / B: 高血糖微血管损伤负荷 / R: 增殖信号
  DR 分期代数: 由 A/R 推 0-4 级(无/轻/中/重背景/增殖)。
  增殖期事件(PDR): 玻璃体出血/脱离风险——激光/抗 VEGF 止损(同青光眼)。
  干预: 血糖控制(B x0.4, DCCT 风险降 76%) / 每年眼底筛查(沉默进展) /
  激光光凝(增殖期止损) [处方] / 抗 VEGF [处方]。

锚点: DCCT(强化血糖控制 DR 风险-76%) / DR 分期 0-4 / 1 型 20 年几乎 100%。
"""
from bone_mechanistic import ag_from_age


class DRMechanistic:
    def __init__(self, params=None, A0=0.95, B0=0.30, R0=0.0,
                 intervention=None):
        p = {"k_B0": 0.65, "d_B": 0.50, "B_max": 1.30, "B50": 0.70,
             "k_dmg": 0.055, "alpha_R": 1.00, "d_R": 1.20, "A_pdr": 0.55}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})

    def _stage_of(self, A, R):
        if R > 0.55:
            return 4
        if A > 0.85:
            return 0
        if A > 0.70:
            return 1
        if A > 0.55:
            return 2
        return 3

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dA = -p["k_dmg"] * self._hill(B) * A
        dR = (p["alpha_R"] * self._hill(B) * ag
              - p["d_R"] * (1.0 + 3.0 * self.intervention.get("vegf", 0.0)) * R)
        return dA, dB, dR

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=15.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, self._stage_of(A, R), R)]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         self._stage_of(A, R), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.75, B0=0.75, ag=2.0, years=10.0):
    IVS = {"none": {}, "血糖控制": {"k_B0_mult": 0.40},
           "激光(增殖后)": {"vegf": 0.6}, "筛查+血糖": {"k_B0_mult": 0.40}}
    rows = []
    for phase, B0_ in (("背景期", 0.55), ("重背景/高风险", 0.95)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = DRMechanistic(A0=A0, B0=B0_, intervention=iv)
            tr = m.simulate(t_end=years, dt=0.05)
            row["effects"][name] = {"stage_inf": tr[-1][3],
                                    "needs_rx": "激光" in name}
        rows.append(row)
    return rows


def phase_advice(dr_stage, dm_years=None, age=None):
    """dr_stage: DR 分期 (0-4)。dm_years 可选(糖尿病病程)。"""
    ag = ag_from_age(age) if age else 1.0
    stage = int(max(0, min(4, float(dr_stage))))
    A0 = max(0.20, min(0.95, 0.95 - stage * 0.12))
    IVS = {"血糖控制": {"k_B0_mult": 0.40}, "激光(增殖后)": {"vegf": 0.6},
           "筛查+血糖": {"k_B0_mult": 0.40}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = DRMechanistic(A0=A0, B0=0.70, intervention=iv)
        tr = m.simulate(t_end=10.0, dt=0.05)
        measures.append({"name": name, "stage_inf": tr[-1][3],
                         "needs_rx": "激光" in name,
                         "verdict": ("止损(增殖期)" if "激光" in name
                                     else "进展延缓(DCCT)")})
    labels = ["无 DR", "轻度", "中度", "重背景", "增殖期(PDR)"]
    headline = (f"DR {labels[stage]}: 血糖控制是根(B 防慢速累积)——"
                "增殖期激光止损; 每年眼底筛查(沉默进展)")
    return {"phase": labels[stage], "stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(止损语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.95, 0.35
    pdr_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = DRMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        st, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B = A2, B2
        if pdr_age is None and st >= 4:
            pdr_age = age
        out.append((age, st, round(A, 2)))
        age += 1
    return out, pdr_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: e["stage_inf"] for n, e in row["effects"].items()})
    traj, pdr = aging_trajectory(40, 85)
    print(f"PDR 年龄: {pdr}")


if __name__ == "__main__":
    _demo()

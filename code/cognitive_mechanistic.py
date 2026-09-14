#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""认知衰退机制层 — 认知储备沉默期 + MCI→痴呆事件(第二十条件泛化)。

生物学骨架(阿尔茨海默谱系):
  状态: A 认知储备(神经元+突触, 不可逆丢失, **沉默储备 ~35%**) /
        B 病理负荷(Aβ/tau 扩散) / R 转化风险信号(MCI→痴呆)
  - MMSE 代数快变量: mmse = clamp((A-0.25)*38, 0, 30)
      (A=0.95 -> 26.6 正常 / 0.65 -> 15.2 中度)
  - 双重事件: MCI(A<0.72, MMSE<18 轻) / 痴呆(A<0.50)——沉默进展同帕金森。
  - 干预语义: 胆碱酯酶抑制剂=**症状控制不改病程**(L-dopa 同族, 如实);
    运动+认知训练(FINGER RCT)=唯一延缓证据; 社交活动。
  - 衰老连接: ag -> 病理清除下降 + 储备丢失加速。

临床锚点: MMSE 分期(27-30 正常/18-26 可疑-MCI/<18 痴呆) /
胆碱酯酶抑制剂症状改善不改病程 / FINGER 多域干预 RCT。
"""
from bone_mechanistic import ag_from_age


class CognitiveMechanistic:
    def __init__(self, params=None, A0=0.95, B0=0.30, R0=0.10,
                 intervention=None):
        p = {"k_B0": 0.50, "d_B": 0.50, "B_max": 1.30, "B50": 0.75,
             "k_neuro": 0.045, "mmse0": 6.0, "mmse_a": 38.0, "A_mci": 0.72,
             "A_dem": 0.50}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})

    def _mmse_of(self, A):
        p = self.p
        a_eff = A + 0.055 * self.intervention.get("che_i", 0.0)
        return max(0.0, min(30.0, p["mmse0"] + (a_eff - 0.25) * p["mmse_a"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dA = -p["k_neuro"] * self._hill(B) * A
        return dA, dB, dR if (dR := -0.10 * R) is not None else dR

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=20.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._mmse_of(A), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB, _ = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._mmse_of(A), 1)))
        return traj

    def attractor(self, t_end=10.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4] if len(tr[0]) > 4 else 0.0, tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.70, B0=0.80, ag=2.2, years=10.0):
    IVS = {
        "none":      {},
        "胆碱酯酶抑制剂": {"che_i": 1.0},
        "运动+认知训练": {"k_B0_mult": 0.82},
        "社交+多域":   {"k_B0_mult": 0.88, "che_i": 0.6},
    }
    rows = []
    for phase, A0_, B0_ in (("主观下降", 0.85, 0.55), ("MCI(A=0.62)", 0.62, 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = CognitiveMechanistic(A0=A0_, B0=B0_, intervention=iv)
            tr = m.simulate(t_end=years, dt=0.05)
            row["effects"][name] = {
                "mmse_10yr": round(tr[-1][3], 1),
                "mci": bool(tr[-1][1] < 0.72),
                "dementia": bool(tr[-1][1] < 0.50),
                "needs_rx": name == "胆碱酯酶抑制剂",
            }
        rows.append(row)
    return rows


def phase_advice(mmse, age=None):
    """MMSE 相期判定 + 干预排序(机制层)。mmse: MMSE 评分(0-30)。"""
    ag = ag_from_age(age) if age else 1.0
    mmse = float(mmse)
    A0 = max(0.05, min(1.0, 0.25 + mmse / 38.0))
    base_m = CognitiveMechanistic(A0=A0, B0=0.75)
    base_m.intervention["ag_mult"] = ag
    IVS = {
        "胆碱酯酶抑制剂": {"che_i": 1.0},
        "运动+认知训练":  {"k_B0_mult": 0.82},
        "社交+多域":      {"k_B0_mult": 0.88, "che_i": 0.6},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = CognitiveMechanistic(A0=A0, B0=0.75, intervention=iv)
        tr = m.simulate(t_end=10.0, dt=0.05)
        measures.append({"name": name, "mmse_10yr": round(tr[-1][3], 1),
                         "needs_rx": name == "胆碱酯酶抑制剂",
                         "verdict": ("症状控制(不改病程)" if name == "胆碱酯酶抑制剂"
                                     else "延缓(多域干预)")})
    stage = ("痴呆" if mmse < 18 else "MCI" if mmse < 26 else
             "正常(储备充足)" if mmse >= 27 else "主观下降")
    headline = (f"认知{stage}: 胆碱酯酶抑制剂控制症状不改病程——"
                "运动+认知训练+社交是唯一延缓证据组合(需医生处方项遵医嘱)")
    return {"phase": stage, "A0": round(A0, 3), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(沉默储备), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=50, end_age=90, frailty=1.0, intervention=None):
    A, B = 0.97, 0.25
    mci_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = CognitiveMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        tr = m.simulate(t_end=1.0, dt=0.02)
        A, B = tr[-1][1], tr[-1][2]
        mmse = tr[-1][3]
        if mci_age is None and A < 0.72:
            mci_age = age
        out.append((age, round(mmse, 1), round(A, 3)))
        age += 1
    return out, mci_age


def _demo():
    print("== 相位×干预矩阵(10 年) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}]")
        for n, e in row["effects"].items():
            print(f"    {n:<10} MMSE={e['mmse_10yr']} MCI={e['mci']} "
                  f"痴呆={e['dementia']}")
    traj, mci = aging_trajectory(50, 90)
    print(f"\n== 衰老链 MCI 年龄: {mci} ==")
    for age, mmse, a in traj:
        if age % 10 == 0 or (mci and age == mci):
            print(f"    {age}岁: MMSE={mmse} A={a}")


if __name__ == "__main__":
    _demo()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""复发性尿路感染机制层 — 泌尿防御-菌群定植 + 发作事件(第三十八条件)。

  A: 泌尿道防御(排尿冲刷+黏膜免疫+局部雌激素) /
  B: 菌群定植负荷(E.coli 反复黏附)
  年发作次数代数: attacks = clamp(B*6*(1.15-A), 0, 8) 次/年
  发作事件: B 高峰触发 attack 标志(肺炎级联入口同构——
  老年 UTI 可诱发谵妄/脓毒症)。
  干预: 行为(多饮水+按时排尿, A↑ 冲刷) / 蔓越莓/甘露糖(B↓ 黏附) /
  局部雌激素(绝经后 A↑) / 预防性抗菌(B↓ 但耐药依赖)。

锚点: 女性复发性 UTI 定义 ≥2 次/6 月或 ≥3 次/年 /
行为干预一线 / 预防性抗菌 耐药+艰难梭菌风险 / 局部雌激素 绝经后有效。
"""
from bone_mechanistic import ag_from_age


class RutIMechanistic:
    def __init__(self, params=None, A0=0.60, B0=0.62, intervention=None,
                 attack=False):
        p = {"regen": 0.28, "k_B0": 0.42, "d_B": 0.28, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.07, "atk_b": 6.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.attack = bool(attack)

    def _attacks_of(self, A, B):
        p = self.p
        return max(0.0, min(8.0, B * p["atk_b"] * max(0.05, 1.15 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        dB = (p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]) - p["d_B"] * B)
        return dA, dB

    def simulate(self, t_end=12.0, dt=0.02):
        """t 单位=月。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._attacks_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            if not self.attack and self._attacks_of(A, B) >= 3.0:
                self.attack = True   # 复发标准(≥3 次/年)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._attacks_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.50, B0=0.72, ag=1.5):
    IVS = {"none": {}, "行为(饮水+排尿)": {"regen_mult": 1.5},
           "蔓越莓/甘露糖": {"k_B0_mult": 0.70},
           "局部雌激素": {"regen_mult": 1.4},
           "预防性抗菌": {"k_B0_mult": 0.40}}
    rows = []
    for phase, B0_ in (("低复发(<3/年)", 0.50), ("高复发(≥3/年)", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = RutIMechanistic(A0=A0, B0=B0_, intervention=iv)
            atk, _, _ = m.attractor()
            row["effects"][name] = {"attacks_inf": round(atk, 1)}
        rows.append(row)
    return rows


def phase_advice(attacks_yr, age=None):
    """attacks_yr: 年发作次数。"""
    ag = ag_from_age(age) if age else 1.0
    n = float(attacks_yr)
    A0 = max(0.15, min(1.0, 1.15 - n / 6.0 / 1.0))
    IVS = {"行为(饮水+排尿)": {"regen_mult": 1.5},
           "蔓越莓/甘露糖": {"k_B0_mult": 0.70},
           "局部雌激素": {"regen_mult": 1.4},
           "预防性抗菌": {"k_B0_mult": 0.40}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = RutIMechanistic(A0=A0, B0=0.72, intervention=iv)
        atk, _, _ = m.attractor()
        measures.append({"name": name, "attacks_inf": round(atk, 1),
                         "needs_rx": name == "预防性抗菌",
                         "verdict": ("低于复发标准(<3/年)" if atk < 3 else
                                     "改善" if atk < n else "有限")})
    stage = ("高复发" if n >= 3 else "偶发" if n >= 1 else "无复发")
    if n >= 3:
        headline = (f"复发性尿路感染({n:.0f} 次/年): 行为干预一线(饮水 2L+"
                    "按时排尿)+蔓越莓/甘露糖; 绝经后局部雌激素有效; "
                    "预防性抗菌耐药风险高须慎用(需医生处方)")
    elif n >= 1:
        headline = (f"尿路感染偶发({n:.0f} 次/年): 行为干预+发作时及时治疗, "
                    "排尿后清洁, 避免憋尿")
    else:
        headline = "无复发: 保持饮水+排尿习惯"
    phase = f"尿路感染{stage}" if n >= 1 else "尿路感染无复发"
    return {"phase": phase, "attack_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(复发事件语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.85, 0.35
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = RutIMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        atk, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and atk >= 3.0:
            chronic_age = age
        out.append((age, round(atk, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["attacks_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"高复发年龄: {ch}")


if __name__ == "__main__":
    _demo()

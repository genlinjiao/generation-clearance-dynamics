#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""哮喘机制层 — 气道炎症-高反应性 + 急性发作事件(第二十六条件)。

  A: 气道上皮完整性(部分可恢复) / B: 2 型炎症负荷(嗜酸/IgE) /
  R: 支气管高反应性(BHR, 平滑肌, 随炎症缓慢可逆)
  ACT 评分代数: act = clamp(25 - 18*B*(1.05-A) - 6*R, 5, 25) (哮喘控制测试)
  急性发作事件: 未控制暴露积分超阈 → 发作风险标志(发作级联入口)——
  哮喘可完全控制(与 COPD 不可逆气流受限对照)。
  干预: ICS(炎症 x0.35) / ICS+LABA(x0.25) / 生物制剂(重度 2 型 x0.15) /
  避免触发原(x0.70)。

锚点: ICS+LABA 控制 ACT≥20 占~80% / 未控制发作 1-2 次/年 /
重度嗜酸 生物制剂 年加重 -50%。
"""
from bone_mechanistic import ag_from_age


class AsthmaMechanistic:
    def __init__(self, params=None, A0=0.85, B0=0.55, R0=0.30,
                 intervention=None, exacer_risk=False):
        p = {"regen": 0.45, "k_B0": 0.80, "d_B": 0.55, "B_max": 1.25,
             "B50": 0.60, "k_dmg": 0.10, "alpha_R": 0.30, "d_R": 0.20}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.exacer_risk = bool(exacer_risk)

    def _act_of(self, A, B, R):
        p = self.p
        return max(5.0, min(25.0,
                            25.0 - 18.0 * B * max(0.05, 1.05 - A) - 6.0 * R))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / (max(ag, 0.5) * (1.0 + self._hill(B) * 2.0))
              - p["k_dmg"] * self._hill(B) * A)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dR = (p["alpha_R"] * self._hill(B) * (1.0 - R)
              * self.intervention.get("dR_mult", 1.0) - p["d_R"] * R)
        return dA, dB, dR

    def simulate(self, t_end=24.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._act_of(A, B, R), 1), R)]
        expo = 0.0
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            expo += (25.0 - self._act_of(A, B, R)) * dt / 52.0
            if expo > 8.0:
                self.exacer_risk = True   # 急性发作风险事件(未控制级联)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._act_of(A, B, R), 1), R))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]

    def exacer_rate(self, act_inf):
        """年发作率估计: 未控制程度线性映射, 0.1-4 次/年。"""
        return round(max(0.1, min(4.0, (20.0 - act_inf) / 20.0 * 3.0)), 2)


def intervention_matrix(A0=0.70, B0=0.80, ag=1.5):
    IVS = {"none": {}, "ICS": {"k_B0_mult": 0.35},
           "ICS+LABA": {"k_B0_mult": 0.25},
           "生物制剂": {"k_B0_mult": 0.15},
           "避免触发原": {"k_B0_mult": 0.70}}
    rows = []
    for phase, B0_ in (("间歇发作(低炎症)", 0.45), ("未控制(高炎症)", 0.90)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = AsthmaMechanistic(A0=A0, B0=B0_, intervention=iv)
            act, _, _, _ = m.attractor()
            row["effects"][name] = {"act_inf": round(act, 1),
                                    "needs_rx": name in ("ICS", "ICS+LABA",
                                                         "生物制剂")}
        rows.append(row)
    return rows


def phase_advice(act_score, exacer_yr=None, age=None):
    """act_score: ACT 评分 (5-25)。exacer_yr 可选(年发作次数)。"""
    ag = ag_from_age(age) if age else 1.0
    act = float(act_score)
    A0 = max(0.15, min(1.0, 1.05 - (25.0 - act) / 18.0 / 1.0))
    IVS = {"ICS": {"k_B0_mult": 0.35}, "ICS+LABA": {"k_B0_mult": 0.25},
           "生物制剂": {"k_B0_mult": 0.15}, "避免触发原": {"k_B0_mult": 0.70}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = AsthmaMechanistic(A0=A0, B0=0.80, intervention=iv)
        act_inf, _, _, _ = m.attractor()
        measures.append({"name": name, "act_inf": round(act_inf, 1),
                         "needs_rx": name in ("ICS", "ICS+LABA", "生物制剂"),
                         "verdict": ("控制(≥20 分)" if act_inf >= 20
                                     else "部分控制")})
    stage = ("控制" if act >= 20 else "部分控制" if act >= 16 else "未控制")
    if exacer_yr is not None and exacer_yr >= 2:
        headline = (f"哮喘{stage}且年发作 {exacer_yr} 次: 升级治疗(ICS+LABA, "
                    "重度 2 型评估生物制剂)——发作级联需阻断(需医生处方)")
    else:
        headline = (f"哮喘{stage}: 气道可逆——ICS 规律吸入+避免触发原, "
                    "可达成完全控制(需医生处方)")
    phase = f"哮喘{stage}"
    return {"phase": phase, "act_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(哮喘可控制语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.90, 0.35, 0.20
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = AsthmaMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        act, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and act < 20.0:
            chronic_age = age   # 失控制年龄(老年炎症清除下降)
        out.append((age, round(act, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["act_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"失控制年龄: {ch}")


if __name__ == "__main__":
    _demo()

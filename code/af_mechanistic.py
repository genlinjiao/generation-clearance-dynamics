#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""心房颤动机制层 — 电重构正环 + 演进单向性(第四十条件)。

  A: 窦性节律维持力(窦房结+心房肌电稳定, 消融/药物可助) /
  B: 电重构负荷(心房扩大+纤维化——"AF begets AF"发作正环)
  AF 负荷代数: burden = clamp(B*45*(1.15-A), 0, 100) % 天数
  演进单向性: 阵发性 → 持续性 → 长期持续性(Stage I→IV, 单向)
  ——每阵发作重塑心房(B↑), 正环自驱(stage 单调不回退)。
  抗凝事件层: CHA₂DS₂-VASc≥2(男)/≥3(女) → 抗凝推荐
  (卒中风险降 64%, 与节律控制独立)。
  干预: 导管消融(B↓ 强, 阵发性 70-80% 有效) / 抗心律失常药(A↑) /
  心率控制(症状缓解不改病程) / 抗凝(事件层)。

锚点: 65+ 患病率 2-4% / 消融阵发性单次成功率 70-80% /
抗凝(Warfarin)卒中 RR 0.36 / AFFIRM 节律vs心率控制死亡率无差。
"""
from bone_mechanistic import ag_from_age


class AFMechanistic:
    def __init__(self, params=None, A0=0.65, B0=0.50, intervention=None,
                 anticoag=False):
        p = {"regen": 0.22, "k_B0": 0.30, "d_B": 0.20, "B_max": 1.30,
             "B50": 0.55, "k_dmg": 0.09, "burden_b": 45.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.anticoag = bool(anticoag)

    def _burden_of(self, A, B):
        p = self.p
        return max(0.0, min(100.0, B * p["burden_b"] * max(0.05, 1.15 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # AF begets AF: 发作负荷自促电重构(B 自催化项)
        dB = ((p["k_B0"] + 0.05 * self._hill(B))
              * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]))
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        return dA, dB

    def simulate(self, t_end=24.0, dt=0.02):
        """t 单位=月。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._burden_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._burden_of(A, B), 1)))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def stage_of(burden):
    """AF 负荷 → 演进分期。"""
    if burden > 60:
        return "长期持续性"
    if burden > 25:
        return "持续性"
    if burden > 3:
        return "阵发性"
    return "无/窦性"


def intervention_matrix(A0=0.55, B0=0.65, ag=1.5):
    IVS = {"none": {}, "导管消融": {"k_B0_mult": 0.28, "regen_mult": 1.6},
           "抗心律失常药": {"regen_mult": 1.5},
           "心率控制": {"regen_mult": 1.0},
           "消融+抗凝": {"k_B0_mult": 0.28, "regen_mult": 1.6}}
    rows = []
    for phase, B0_ in (("阵发性", 0.45), ("持续性", 0.80)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = AFMechanistic(A0=A0, B0=B0_, intervention=iv)
            bur, _, _ = m.attractor()
            row["effects"][name] = {"burden_inf": round(bur, 1),
                                    "needs_rx": name != "none"}
        rows.append(row)
    return rows


def phase_advice(burden_pct, chads=None, age=None):
    """burden_pct: AF 负荷 (%天数 0-100)。chads 可选(CHA₂DS₂-VASc)。"""
    ag = ag_from_age(age) if age else 1.0
    q = float(burden_pct)
    A0 = max(0.15, min(1.0, 1.15 - q / 45.0 / 1.0))
    IVS = {"导管消融": {"k_B0_mult": 0.28, "regen_mult": 1.6},
           "抗心律失常药": {"regen_mult": 1.5},
           "心率控制": {},
           "消融+抗凝": {"k_B0_mult": 0.28, "regen_mult": 1.6}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = AFMechanistic(A0=A0, B0=0.65, intervention=iv)
        bur, _, _ = m.attractor()
        measures.append({"name": name, "burden_inf": round(bur, 1),
                         "needs_rx": name != "心率控制",
                         "verdict": ("负荷<5%" if bur < 5 else
                                     "负荷减半" if bur < q * 0.5 else "有限")})
    st = stage_of(q)
    if q > 25:
        headline = (f"房颤{st}: 节律控制窗口收紧——消融+抗凝双轨, "
                    "抗凝看 CHA₂DS₂-VASc(卒中降 64%)与节律控制独立(需心内科)")
    elif q > 3:
        headline = (f"房颤{st}: 演进单向(阵发→持续)——早期消融/药物干预"
                    "打断'AF begets AF'正环+抗凝评估(需心内科)")
    else:
        headline = "窦性/极低负荷: 年度心电图筛查+危险因素管理(血压/睡眠呼吸暂停)"
    phase = f"房颤{st}"
    return {"phase": phase, "af_stage": st, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(演进单向/抗凝事件语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.85, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = AFMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        bur, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and bur >= 25.0:
            chronic_age = age
        out.append((age, round(bur, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["burden_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"持续性化年龄: {ch}")


if __name__ == "__main__":
    _demo()

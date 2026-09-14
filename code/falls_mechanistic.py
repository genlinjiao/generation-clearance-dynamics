#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""跌倒风险机制层 — 稳态力-风险负荷 + 跌倒事件层(第三十二条件)。

  A: 稳态保持力(下肢肌力+平衡+视力复合, 训练可恢复) /
  B: 跌倒风险负荷(环境危害+体位性低血压+镇静药物)
  TUG 读出代数: tug = clamp(8 + 14*B*(1.15-A), 6, 40) 秒
  (计时起立行走测试; ≥13.5s 跌倒风险显著升高)
  跌倒事件: 年跌倒概率随 TUG 阶跃——一次跌倒即骨折级联入口
  (接 fracture_risk 条件), 事件层语义。
  干预: 抗阻+平衡训练(A↑) / 家居改造(B↓) / 视力矫正(B↓) /
  药物审查(B↓, 镇静/降压撤减)。

锚点: 65+ 年跌倒率 ~30% / TUG≥13.5s 跌倒 OR ~5 (Shumway-Cook) /
训练干预 TUG 改善 10-20% / 跌倒为老人伤死首因。
"""
from bone_mechanistic import ag_from_age


class FallsMechanistic:
    def __init__(self, params=None, A0=0.70, B0=0.55, intervention=None,
                 fell=False):
        p = {"regen": 0.40, "k_B0": 0.55, "d_B": 0.40, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.06}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.fell = bool(fell)

    def _tug_of(self, A, B):
        p = self.p
        return max(6.0, min(40.0, 8.0 + 14.0 * B * max(0.05, 1.15 - A)))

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
        traj = [(0.0, A, B, round(self._tug_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            if not self.fell and self._tug_of(A, B) > 20.0:
                self.fell = True   # 跌倒事件(TUG 极高阈, 骨折级联入口)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._tug_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]

    def fall_prob_yr(self, tug):
        """年跌倒概率: TUG 阶跃映射(基线 30%, ≥13.5s 拉升, ≤20 封顶)。"""
        x = float(tug)
        return round(max(0.10, min(0.85, 0.10 + (x - 8.0) / 12.0 * 0.45)), 2)


def intervention_matrix(A0=0.50, B0=0.75, ag=1.5):
    IVS = {"none": {}, "抗阻+平衡训练": {"regen_mult": 1.8},
           "家居改造": {"k_B0_mult": 0.55},
           "视力矫正": {"k_B0_mult": 0.75},
           "药物审查": {"k_B0_mult": 0.60},
           "训练+改造": {"regen_mult": 1.8, "k_B0_mult": 0.55}}
    rows = []
    for phase, B0_ in (("衰弱前期", 0.55), ("高跌倒风险", 0.90)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = FallsMechanistic(A0=A0, B0=B0_, intervention=iv)
            tug, _, _ = m.attractor()
            row["effects"][name] = {"tug_inf": round(tug, 1)}
        rows.append(row)
    return rows


def phase_advice(tug_sec, age=None):
    """tug_sec: TUG 计时起立行走 (秒)。"""
    ag = ag_from_age(age) if age else 1.0
    t = float(tug_sec)
    A0 = max(0.15, min(1.0, 1.15 - (t - 8.0) / 14.0 / 1.0))
    IVS = {"抗阻+平衡训练": {"regen_mult": 1.8},
           "家居改造": {"k_B0_mult": 0.55},
           "视力矫正": {"k_B0_mult": 0.75},
           "药物审查": {"k_B0_mult": 0.60},
           "训练+改造": {"regen_mult": 1.8, "k_B0_mult": 0.55}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = FallsMechanistic(A0=A0, B0=0.75, intervention=iv)
        tug_inf, _, _ = m.attractor()
        measures.append({"name": name, "tug_inf": round(tug_inf, 1),
                         "fall_prob": FallsMechanistic.fall_prob_yr(
                             None, tug_inf) if False else
                             round(max(0.10, min(0.85,
                                 0.10 + (tug_inf - 8.0) / 12.0 * 0.45)), 2),
                         "verdict": ("低风险(<10s)" if tug_inf < 10 else
                                     "警戒(10-14s)" if tug_inf < 14 else
                                     "高风险(≥14s)")})
    stage = ("极高" if t >= 20 else "高风险" if t >= 14 else
             "警戒" if t >= 10 else "正常")
    if t >= 14:
        headline = (f"跌倒风险{stage}(TUG {t:.0f}s): 训练+环境双管——抗阻平衡"
                    "训练+家居改造+药物审查; 一次跌倒即骨折级联入口(建议"
                    "跌倒门诊评估)")
    elif t >= 10:
        headline = (f"跌倒风险{stage}: 开始抗阻+平衡训练(太极拳证据良好), "
                    "排查镇静药/血压药, 家居防滑照明")
    else:
        headline = f"跌倒风险{stage}: 维持活动+年度视力听力检查+家居常规防滑"
    phase = f"跌倒风险{stage}"
    return {"phase": phase, "tug_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(跌倒事件层语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.85, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = FallsMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        tug, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and tug >= 14.0:
            chronic_age = age
        out.append((age, round(tug, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["tug_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"高风险年龄: {ch}")


if __name__ == "__main__":
    _demo()

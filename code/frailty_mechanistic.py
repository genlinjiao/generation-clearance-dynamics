#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""老年衰弱机制层 — 生理储备-衰弱负荷 + 干预敏感窗(第三十九条件)。

  A: 生理储备(肌力+营养+认知+活动, CGA 干预可部分恢复) /
  B: 衰弱负荷(疲乏+低活动+多重用药+慢病累积)
  CFS 读出代数: cfs = clamp(1 + 6*B*(1.2-A), 1, 9)
  (Clinical Frailty Scale; 1-3 健康 / 4 脆弱前期 / 5-6 轻中度衰弱 /
   7-9 重度衰弱)
  干预敏感窗: CFS 4(脆弱前期)是干预窗口——此段 A regen 增益最强
  (窗口因子), CFS≥7 后干预收益骤减(窗尾)——**干预敏感窗语义**。
  干预: 综合老年评估 CGA(A↑ 多维) / 抗阻+营养(A↑ 核心) /
  用药审查(B↓ 多重用药) / 运动(A↑)。

锚点: 65+ 衰弱 10%, 衰弱前期 40%+ / CGA 多维干预可逆部分 /
衰弱者跌倒/住院/死亡风险 2-5 倍 / 抗阻训练+蛋白补充最有效。
"""
from bone_mechanistic import ag_from_age


class FrailtyMechanistic:
    def __init__(self, params=None, A0=0.62, B0=0.58, intervention=None):
        p = {"regen": 0.22, "k_B0": 0.38, "d_B": 0.26, "B_max": 1.30,
             "B50": 0.55, "k_dmg": 0.06, "win_b": 4.0, "win_boost": 1.8,
             "win_hi": 7.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})

    def _cfs_of(self, A, B):
        p = self.p
        return max(1.0, min(9.0, 1.0 + 6.0 * B * max(0.05, 1.20 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def _window(self, cfs):
        """干预敏感窗因子: CFS 4 附近增益最大(1.8x), ≥7 衰减到 0.3x。"""
        p = self.p
        b = abs(cfs - p["win_b"])
        gain = max(0.3, p["win_boost"] - 0.5 * b)
        if cfs >= p["win_hi"]:
            gain = min(gain, 0.3)
        return gain

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        win = self._window(self._cfs_of(A, B))
        dA = (p["regen"] * win * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        dB = (p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]) - p["d_B"] * B)
        return dA, dB

    def simulate(self, t_end=24.0, dt=0.02):
        """t 单位=月。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._cfs_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._cfs_of(A, B), 1)))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.45, B0=0.72, ag=1.5):
    IVS = {"none": {}, "抗阻+营养": {"regen_mult": 1.8},
           "用药审查": {"k_B0_mult": 0.70},
           "运动": {"regen_mult": 1.5},
           "CGA 综合": {"regen_mult": 2.2, "k_B0_mult": 0.70}}
    rows = []
    for phase, B0_ in (("脆弱前期(CFS 4)", 0.65), ("衰弱(CFS 6)", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = FrailtyMechanistic(A0=A0, B0=B0_, intervention=iv)
            cfs, _, _ = m.attractor()
            row["effects"][name] = {"cfs_inf": round(cfs, 1)}
        rows.append(row)
    return rows


def phase_advice(cfs, age=None):
    """cfs: Clinical Frailty Scale (1-9)。"""
    ag = ag_from_age(age) if age else 1.0
    c = float(cfs)
    A0 = max(0.15, min(1.0, 1.20 - (c - 1.0) / 6.0 / 1.0))
    IVS = {"抗阻+营养": {"regen_mult": 1.8},
           "用药审查": {"k_B0_mult": 0.70},
           "运动": {"regen_mult": 1.5},
           "CGA 综合": {"regen_mult": 2.2, "k_B0_mult": 0.70}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = FrailtyMechanistic(A0=A0, B0=0.72, intervention=iv)
        c_inf, _, _ = m.attractor()
        measures.append({"name": name, "cfs_inf": round(c_inf, 1),
                         "verdict": ("回健康带(≤3)" if c_inf <= 3 else
                                     "降衰弱(<5)" if c_inf < 5 else
                                     "延缓")})
    stage = ("重度衰弱" if c >= 7 else "中度衰弱" if c >= 5 else
             "脆弱前期" if c >= 4 else "健康")
    if 4 <= c < 5:
        headline = (f"老年衰弱{stage}: **干预敏感窗**——此阶段干预收益最大,"
                    "抗阻训练+蛋白补充+CGA 多维评估可逆部分(错过窗口收益骤减)")
    elif c >= 7:
        headline = (f"老年衰弱{stage}: 干预收益有限——以照护与舒适为目标,"
                    "防跌倒/压疮/误吸并发症(需老年科综合管理)")
    elif c >= 5:
        headline = (f"老年衰弱{stage}: CGA 综合干预+抗阻营养仍可延缓, "
                    "重点防跌倒与并发症")
    else:
        headline = "健康带: 保持运动+营养+年度 CGA 筛查"
    phase = f"老年衰弱{stage}"
    return {"phase": phase, "cfs_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(干预敏感窗语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.90, 0.25
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = FrailtyMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        cfs, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and cfs >= 5.0:
            chronic_age = age
        out.append((age, round(cfs, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["cfs_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"衰弱化年龄: {ch}")


if __name__ == "__main__":
    _demo()

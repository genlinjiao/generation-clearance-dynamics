#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""龋齿机制层 — 脱矿-再矿化平衡 + 龋洞不可逆分界(第四十四条件)。

  A: 再矿化保护力(氟+刷牙+唾液, 可增强) /
  B: 致龋负荷(糖摄入频率+变异链球菌菌斑)
  dmft 读出代数: dmft = clamp(B*4.5*(1.15-A), 0, 16) 龋失补牙数
  (乳牙 dmft / 恒牙 DMFT; 儿童乳牙龋 50%+ 常见)
  不可逆分界: 白斑期(脱矿)可再矿化逆转; 成洞(龋洞)后不可逆,
  只能充填阻断——**脱矿→成洞不可逆分界**(同真性近视族)。
  干预: 含氟牙膏+涂氟(A↑, 龋齿降 ~25%) / 窝沟封闭(B 侵入↓, 磨牙 -80%) /
  减糖频率(B↓, 频率>总量是关键) / 补牙充填(阻断进展)。

锚点: 儿童乳牙龋患率 50%+ / 含氟牙膏 龋降 ~25% / 窝沟封闭 磨牙
龋 -80% / 糖摄入频率比总量更致龋 / WHO 减糖目标 <10% 能量。
"""
from bone_mechanistic import ag_from_age


class CariesMechanistic:
    def __init__(self, params=None, A0=0.60, B0=0.58, intervention=None,
                 cavity=False):
        p = {"regen": 0.30, "k_B0": 0.38, "d_B": 0.26, "B_max": 1.30,
             "B50": 0.55, "k_dmg": 0.09, "dmft_b": 4.5}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.cavity = bool(cavity)

    def _dmft_of(self, A, B):
        p = self.p
        return max(0.0, min(16.0, B * p["dmft_b"] * max(0.05, 1.15 - A)))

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
        traj = [(0.0, A, B, round(self._dmft_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            if not self.cavity and self._dmft_of(A, B) >= 1.5:
                self.cavity = True   # 成洞(不可逆分界, 需充填)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._dmft_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.50, B0=0.65, ag=1.5):
    IVS = {"none": {}, "含氟牙膏+涂氟": {"regen_mult": 1.7},
           "窝沟封闭": {"k_B0_mult": 0.50},
           "减糖频率": {"k_B0_mult": 0.65},
           "氟+封闭+减糖": {"regen_mult": 1.7, "k_B0_mult": 0.45}}
    rows = []
    for phase, B0_ in (("白斑期(可逆)", 0.45), ("成洞期", 0.80)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = CariesMechanistic(A0=A0, B0=B0_, intervention=iv)
            dm, _, _ = m.attractor()
            row["effects"][name] = {"dmft_inf": round(dm, 1)}
        rows.append(row)
    return rows


def phase_advice(dmft, age=None):
    """dmft: 龋失补牙数 (0-16)。"""
    ag = ag_from_age(age) if age else 1.0
    d = float(dmft)
    A0 = max(0.15, min(1.0, 1.15 - d / 4.5 / 1.0))
    IVS = {"含氟牙膏+涂氟": {"regen_mult": 1.7},
           "窝沟封闭": {"k_B0_mult": 0.50},
           "减糖频率": {"k_B0_mult": 0.65},
           "氟+封闭+减糖": {"regen_mult": 1.7, "k_B0_mult": 0.45}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = CariesMechanistic(A0=A0, B0=0.65, intervention=iv)
        dm, _, _ = m.attractor()
        measures.append({"name": name, "dmft_inf": round(dm, 1),
                         "verdict": ("无新龋" if dm <= d else
                                     "改善" if dm < d else "进展")})
    stage = ("多发龋" if d >= 5 else "中度龋" if d >= 2 else
             "早期龋" if d >= 0.5 else "无龋")
    if d >= 2:
        headline = (f"龋齿{stage}: 充填阻断+含氟牙膏+窝沟封闭+减糖频率四件套"
                    "——成洞不可逆, 阻断是唯一路径(需牙科)")
    elif d >= 0.5:
        headline = (f"龋齿{stage}: 白斑期可再矿化逆转——含氟牙膏+涂氟+减糖"
                    "频率(频率比总量更致龋), 3 月复查")
    else:
        headline = "无龋: 含氟牙膏早晚刷+窝沟封闭评估+定期涂氟+控糖频率"
    phase = f"龋齿{stage}" if d >= 0.5 else "无龋"
    return {"phase": phase, "dmft_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(脱矿-成洞分界语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=3, end_age=12, frailty=1.0, intervention=None):
    A, B = 0.85, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = CariesMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = 1.0   # 儿童无衰老链
        dm, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and dm >= 2.0:
            chronic_age = age
        out.append((age, round(dm, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["dmft_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(3, 12)
    print(f"多发龋年龄: {ch}")


if __name__ == "__main__":
    _demo()

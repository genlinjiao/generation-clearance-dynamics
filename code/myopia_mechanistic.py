#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""儿童近视机制层 — 眼轴增长-远视储备 + 真性近视不可逆(第四十三条件)。

  A: 远视储备保护力(户外光照+脉络膜供血, 可增强) /
  B: 近距用眼负荷(屏幕/阅读时长+遗传倾向)
  等效球镜(SE)读出代数: se = clamp(2.0 - 6.0*B*(1.2-A), -10, 2) 屈光度 D
  (8 岁正常远视储备 +1~+1.5D; SE<-0.5D 确诊近视; <-6D 高度近视)
  真性近视不可逆: SE 穿越零点(眼轴>23.5mm)→myopic=True——
  眼轴增长不可回退, 之后只能控度数增长速度(同压疮 3 期分界族)。
  干预: 户外 2h/天(A↑ 一线, 发生率减半) / 低浓度阿托品 0.01%
  (A↑ 进展减缓 60%, 需处方) / OK 镜(控制, 需验配) / 屏幕限时(B↓)。

锚点: 户外 2h/天 近视发生率减半 / 0.01% 阿托品 进展-60% /
OK 镜 眼轴增长减缓 30-50% / 中国高中生近视率 80%+。
"""
from bone_mechanistic import ag_from_age


class MyopiaMechanistic:
    def __init__(self, params=None, A0=0.65, B0=0.60, intervention=None,
                 myopic=False):
        p = {"regen": 0.35, "k_B0": 0.40, "d_B": 0.24, "B_max": 1.30,
             "B50": 0.55, "k_dmg": 0.10, "se_b": 6.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.myopic = bool(myopic)

    def _se_of(self, A, B):
        p = self.p
        return max(-10.0, min(2.0, 2.0 - p["se_b"] * B * max(0.05, 1.20 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 户外光照强保护: regen 主通道
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        # 近距负荷: 屏幕限时 B↓; 随龄眼轴自然增长 B 缓升
        dB = ((p["k_B0"] * ag + 0.008)
              * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]))
        return dA, dB

    def simulate(self, t_end=24.0, dt=0.05):
        """t 单位=月(建议 6-18 岁随访窗)。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._se_of(A, B), 2))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            se = self._se_of(A, B)
            if not self.myopic and se < -0.5:
                self.myopic = True   # 真性近视(眼轴增长不可逆分界)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(se, 2)))
        return traj

    def attractor(self, t_end=24.0, dt=0.05):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.55, B0=0.60, ag=1.5):
    IVS = {"none": {}, "户外 2h/天": {"regen_mult": 1.9, "k_B0_mult": 0.75},
           "低浓度阿托品": {"regen_mult": 1.8},
           "OK 镜": {"k_B0_mult": 0.60},
           "屏幕限时": {"k_B0_mult": 0.70},
           "户外+阿托品": {"regen_mult": 2.2, "k_B0_mult": 0.70}}
    rows = []
    for phase, B0_ in (("远视储备期", 0.50), ("近视进展期", 0.80)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = MyopiaMechanistic(A0=A0, B0=B0_, intervention=iv)
            se, _, _ = m.attractor()
            row["effects"][name] = {"se_inf": round(se, 2)}
        rows.append(row)
    return rows


def phase_advice(se_d, age=None):
    """se_d: 等效球镜屈光度 (D, -10~+2)。"""
    ag = ag_from_age(age) if age else 1.0
    s = float(se_d)
    A0 = max(0.15, min(1.0, 1.20 - (2.0 - s) / 6.0 / 1.0))
    IVS = {"户外 2h/天": {"regen_mult": 1.9, "k_B0_mult": 0.75},
           "低浓度阿托品": {"regen_mult": 1.8},
           "OK 镜": {"k_B0_mult": 0.60},
           "屏幕限时": {"k_B0_mult": 0.70},
           "户外+阿托品": {"regen_mult": 2.2, "k_B0_mult": 0.70}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = MyopiaMechanistic(A0=A0, B0=0.60, intervention=iv)
        se_inf, _, _ = m.attractor()
        measures.append({"name": name, "se_inf": round(se_inf, 2),
                         "needs_rx": "阿托品" in name,
                         "verdict": ("储备保持(SE≥0)" if se_inf >= 0 else
                                     "控制良好" if se_inf > -3 else "仍进展")})
    stage = ("高度近视" if s <= -6 else "中度近视" if s <= -3 else
             "低度近视" if s < -0.5 else "远视储备" if s < 0.5 else "安全")
    myopic = s < -0.5
    if myopic:
        headline = (f"儿童近视{stage}: 真性近视不可逆——控度数增长是核心"
                    "(户外+阿托品/OK 镜, 需眼科处方验配), 半年验光随访")
    else:
        headline = (f"儿童{stage}: 远视储备是本金——户外 2h/天是唯一"
                    "强证据一线(发生率减半), 近距用眼 20-20-20 法则")
    phase = f"儿童近视{stage}" if myopic else f"儿童{stage}"
    return {"phase": phase, "se_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(真性近视不可逆语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=6, end_age=18, frailty=1.0, intervention=None):
    A, B = 0.85, 0.35
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = MyopiaMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(max(age, 50) - 40, frailty)
        se, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and se < -0.5:
            chronic_age = age
        out.append((age, round(se, 2), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["se_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(6, 18)
    print(f"近视化年龄: {ch}")


if __name__ == "__main__":
    _demo()

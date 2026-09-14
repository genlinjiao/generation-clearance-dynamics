#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""胃食管反流机制层 — 括约肌屏障-反流侵蚀 + Barrett 事件(第二十五条件)。

  A: 下食管括约肌+食管屏障(部分可恢复) / B: 反流侵蚀负荷(酸/内容物) /
  R: 食管炎活动
  烧心频率代数: freq = clamp(B*5*(1.05-A), 0, 7) 次/周
  Barrett 事件(长期反流→肠化生, 癌前): 反流暴露积分超阈→不可逆,
  需终身内镜监测——慢性化+监测语义(同慢性化家族)。
  干预: PPI(酸 x0.30) / 生活方式(减重/床头/睡前 3h) / 手术(Nissen)。

锚点: PPI 8 周食管炎愈合 ~90% / GERD 人群 10-20% / Barrett 年癌变 0.1-0.5%。
"""
from bone_mechanistic import ag_from_age


class GERDMechanistic:
    def __init__(self, params=None, A0=0.90, B0=0.45, R0=0.15,
                 intervention=None, barrett=False):
        p = {"regen": 0.42, "k_B0": 0.85, "d_B": 0.60, "B_max": 1.30,
             "B50": 0.70, "k_dmg": 0.11, "alpha_R": 1.00, "d_R": 1.50,
             "f_b": 5.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.barrett = bool(barrett)

    def _freq_of(self, A, B):
        p = self.p
        return max(0.0, min(7.0, B * p["f_b"] * max(0.05, 1.05 - A)))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / (max(ag, 0.5) * (1.0 + self._hill(R) * 2.0))
              - p["k_dmg"] * 0.55 * self._hill(B) * A)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dR = p["alpha_R"] * (self._freq_of(A, B) / 7.0) - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=24.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._freq_of(A, B), 1), R)]
        expo = 0.0
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            expo += self._freq_of(A, B) * dt / 52.0
            if expo > 12.0:
                self.barrett = True   # Barrett 事件(不可逆, 需监测)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._freq_of(A, B), 1), R))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.75, B0=0.80, ag=1.5):
    IVS = {"none": {}, "PPI": {"k_B0_mult": 0.30},
           "生活方式": {"k_B0_mult": 0.70}, "PPI+生活方式": {"k_B0_mult": 0.25},
           "手术(Nissen)": {"k_B0_mult": 0.20}}
    rows = []
    for phase, B0_ in (("间歇性(低暴露)", 0.50), ("糜烂性食管炎(高暴露)", 0.90)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = GERDMechanistic(A0=A0, B0=B0_, intervention=iv)
            fr, _, _, _ = m.attractor()
            row["effects"][name] = {"freq_inf": round(fr, 1),
                                    "needs_rx": name in ("PPI", "PPI+生活方式",
                                                         "手术(Nissen)")}
        rows.append(row)
    return rows


def phase_advice(freq_wk, barrett=None, age=None):
    """freq_wk: 烧心频率 (次/周)。barrett 可选(Barrett 食管 0/1)。"""
    ag = ag_from_age(age) if age else 1.0
    freq = float(freq_wk)
    A0 = max(0.15, min(1.0, 1.05 - freq / 5.0 / 1.0))
    IVS = {"PPI": {"k_B0_mult": 0.30}, "生活方式": {"k_B0_mult": 0.70},
           "PPI+生活方式": {"k_B0_mult": 0.25}, "手术(Nissen)": {"k_B0_mult": 0.20}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = GERDMechanistic(A0=A0, B0=0.80, intervention=iv)
        fr_inf, _, _, _ = m.attractor()
        measures.append({"name": name, "freq_inf": round(fr_inf, 1),
                         "needs_rx": name in ("PPI", "PPI+生活方式",
                                              "手术(Nissen)"),
                         "verdict": ("控制(频率<1/周)" if fr_inf < 1
                                     else "部分控制")})
    stage = ("重度" if freq >= 5 else "中度" if freq >= 2 else
             "轻度" if freq > 0 else "无")
    if barrett:
        headline = ("Barrett 食管(肠化生, 癌前): 不可逆——PPI 控制反流+"
                    "终身内镜监测(年癌变 0.1-0.5%, 需医生处方与随访)")
    else:
        headline = (f"反流{stage}: 屏障部分可恢复——PPI+生活方式控制暴露, "
                    "防 Barrett 演变(需医生评估)")
    phase = "Barrett(监测)" if barrett else f"反流{stage}"
    return {"phase": phase, "freq_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(Barrett 监测语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.92, 0.35, 0.10
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = GERDMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        fr, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and fr >= 2.0:
            chronic_age = age
        out.append((age, round(fr, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: e["freq_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"慢性化年龄: {ch}")


if __name__ == "__main__":
    _demo()

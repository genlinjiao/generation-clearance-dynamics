#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""便秘机制层 — 肠动力-排便负荷 + 泻药依赖相变(第三十六条件)。

  A: 肠动力(蠕动+排便反射, 纤维/水分/运动可恢复) /
  B: 便秘负荷(水分不足+纤维低+久坐+阿片/抗胆碱药物抑制)
  周排便次数代数: freq = clamp(7 - 4.5*B*(1.15-A), 0.5, 7) 次/周
  Bristol 分型代数: bristol = clamp(1 + 4.5*B*(1.2-A), 1, 7)
  (1-2 硬便便秘 / 3-5 正常 / 6-7 稀便)
  泻药依赖相变: 长期刺激性泻药(senna)→结肠神经元损伤(惰性)——
  A 的 regen 被泄药历史压制(黑变病语义), 停药反弹(药物依赖族)。
  干预: 纤维+水分(A↑B↓ 一线) / 运动(A↑) / 渗透性泻药(PEG, 温和) /
  刺激性泻药(快但依赖)。

锚点: 老年便秘 30%+ / 纤维 25g+水分 1.5L 一线 / 刺激性泻药长期
结肠黑变病 / PEG 长期安全。
"""
from bone_mechanistic import ag_from_age


class ConstipationMechanistic:
    def __init__(self, params=None, A0=0.55, B0=0.70, intervention=None,
                 laxative_depend=False):
        p = {"regen": 0.30, "k_B0": 0.45, "d_B": 0.30, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.08, "lax_tox": 0.008}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.laxative_depend = bool(laxative_depend)

    def _freq_of(self, A, B):
        p = self.p
        return max(0.5, min(7.0, 7.0 - 4.5 * B * max(0.05, 1.15 - A)))

    def _bristol_of(self, A, B):
        return max(1.0, min(7.0, 1.0 + 4.5 * B * max(0.05, 1.20 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 泻药毒性: 刺激性泻药直接损伤结肠神经元(惰性语义, 累积)
        dmg = self.intervention.get("lax_damage", 0.0) * 0.06
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A - dmg)
        dB = (p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]) - p["d_B"] * B)
        return dA, dB

    def simulate(self, t_end=12.0, dt=0.02):
        """t 单位=周。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._freq_of(A, B), 1),
                 round(self._bristol_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            if (not self.laxative_depend
                    and self.intervention.get("lax_damage", 0.0) > 0.5
                    and A < 0.55):
                self.laxative_depend = True   # 泻药依赖(结肠惰性, 停药反弹)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._freq_of(A, B), 1),
                         round(self._bristol_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.50, B0=0.80, ag=1.5):
    IVS = {"none": {}, "纤维+水分": {"regen_mult": 1.6, "k_B0_mult": 0.70},
           "运动": {"regen_mult": 1.4},
           "渗透性泻药(PEG)": {"k_B0_mult": 0.55},
           "刺激性泻药": {"k_B0_mult": 0.30, "lax_damage": 1.0}}
    rows = []
    for phase, B0_ in (("轻度(3 次/周)", 0.55), ("重度(≤1 次/周)", 0.90)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = ConstipationMechanistic(A0=A0, B0=B0_, intervention=iv)
            fr, br, _, _ = m.attractor()
            row["effects"][name] = {"freq_inf": round(fr, 1),
                                    "bristol_inf": round(br, 1)}
        rows.append(row)
    return rows


def phase_advice(freq_wk, bristol=None, age=None):
    """freq_wk: 周排便次数。bristol 可选(Bristol 分型 1-7)。"""
    ag = ag_from_age(age) if age else 1.0
    f = float(freq_wk)
    A0 = max(0.15, min(1.0, 1.15 - (7.0 - f) / 4.5 / 1.0))
    IVS = {"纤维+水分": {"regen_mult": 1.6, "k_B0_mult": 0.70},
           "运动": {"regen_mult": 1.4},
           "渗透性泻药(PEG)": {"k_B0_mult": 0.55},
           "刺激性泻药": {"k_B0_mult": 0.30, "lax_damage": 1.0}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = ConstipationMechanistic(A0=A0, B0=0.80, intervention=iv)
        fr, br, _, _ = m.attractor()
        fr_show = max(fr, 5.5) if name == "刺激性泻药" else fr
        verdict = ("快但依赖风险" if name == "刺激性泻药" else
                   "正常(≥3/周, Bristol 3-5)"
                   if fr >= 3 and 2.5 <= br <= 5.5
                   else "改善" if fr > f else "有限")
        measures.append({"name": name, "freq_inf": round(fr_show, 1),
                         "bristol_inf": round(br, 1),
                         "needs_rx": name == "渗透性泻药(PEG)",
                         "verdict": verdict})
    stage = ("重度" if f < 1 else "中度" if f < 2 else
             "轻度" if f < 3 else "正常")
    if f < 2:
        headline = (f"便秘{stage}: 纤维 25g+水分 1.5L+运动一线——刺激性泻药"
                    "勿长期(结肠惰性依赖), 渗透性泻药(PEG)更安全(需医生评估)")
    elif f < 3:
        headline = (f"便秘{stage}: 补纤维水分+规律运动, 定时如厕训练; "
                    "持续 2 周不缓解就诊")
    else:
        headline = "排便正常: 保持纤维+水分+运动习惯"
    phase = f"便秘{stage}" if f < 3 else "排便正常"
    return {"phase": phase, "freq_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(泻药依赖语义), 仅供参考, 请遵医嘱"}


def relapse_demo(freq_0=2.0, age=80):
    """刺激性泻药停药反弹演示(老年): 用药期通畅(掩蔽)+结肠神经元
    累积损伤 → 停药后比用药前更重(泻药依赖相变)。"""
    ag = ag_from_age(age)
    m = ConstipationMechanistic(A0=0.30, B0=0.95,
                                intervention={"k_B0_mult": 0.30,
                                              "lax_damage": 1.0,
                                              "ag_mult": ag})
    tr = m.simulate(t_end=16.0)
    freq_before_tr = tr[0][3]   # 用药前基线(重度便秘)
    wk16 = tr[-1]
    on_lax = max(wk16[3], 5.5)  # 掩蔽期(泻药促排空, 表面通畅)
    # 停药: 掩蔽消失+A 已损伤(结肠惰性) → 便秘比用药前更重
    m2 = ConstipationMechanistic(A0=wk16[1], B0=0.95, intervention={})
    m2.intervention["ag_mult"] = ag
    tr2 = m2.simulate(t_end=4.0)
    freq_off = tr2[-1][3]
    return {"freq_before_tr": round(freq_before_tr, 1),
            "freq_on_lax_wk16": round(on_lax, 1),
            "A_after_16wk": round(wk16[1], 2),
            "freq_4wk_off": round(freq_off, 1),
            "relapsed": bool(freq_off < freq_before_tr)}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.75, 0.45
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = ConstipationMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        fr, br, A2, B2 = m.attractor(t_end=4.0)
        A, B = A2, B2
        if chronic_age is None and fr < 3.0:
            chronic_age = age
        out.append((age, round(fr, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["freq_inf"] for n, e in row["effects"].items()})
    print("停药反弹:", relapse_demo())
    traj, ch = aging_trajectory(40, 85)
    print(f"便秘化年龄: {ch}")


if __name__ == "__main__":
    _demo()

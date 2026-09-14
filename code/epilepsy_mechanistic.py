#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""癫痫机制层 — 发作阈值 + 撤药反跳/治愈性撤药(第四十二条件)。

  A: 神经抑制缓冲(GABA 能抑制, 药物强可控+缓慢撤药可保持) /
  B: 兴奋性负荷(致痫灶放电倾向, 病因相关)
  年发作次数代数: attacks = clamp(B*20*(1.2-A), 0, 50) 次/年
  撤药双语义(与便秘泻药依赖对照——**规范撤药可治愈**):
    - 规范减停(2-5 年无发作后, 6 月渐撤): 70% 保持无发作(治愈)
    - 突然停药: 反跳发作(危险)
  发作事件: attacks≥1 → seizure_event(伤害/溺水/意外风险入口)。
  干预: 左乙拉西坦(A↑ 一线) / 卡马西平(A↑) / 生酮饮食(A 辅助) /
  手术评估(药物难治)。

锚点: 抗癫痫药 单药 50% 无发作 / 双药 70% / 药物难治 30% /
规范撤药 70% 保持无发作 / 突然停药 癫痫持续状态风险。
"""
from bone_mechanistic import ag_from_age


class EpilepsyMechanistic:
    def __init__(self, params=None, A0=0.55, B0=0.55, intervention=None,
                 seizure_event=False):
        p = {"regen": 0.25, "k_B0": 0.35, "d_B": 0.26, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.06, "atk_b": 20.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.seizure_event = bool(seizure_event)

    def _attacks_of(self, A, B):
        p = self.p
        return max(0.0, min(50.0, B * p["atk_b"] * max(0.05, 1.20 - A)))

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
            if not self.seizure_event and self._attacks_of(A, B) >= 1.0:
                self.seizure_event = True   # 发作事件(意外/伤害风险)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._attacks_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.45, B0=0.70, ag=1.5):
    IVS = {"none": {}, "左乙拉西坦": {"regen_mult": 2.8, "k_B0_mult": 0.55},
           "卡马西平": {"regen_mult": 2.2, "k_B0_mult": 0.65},
           "生酮饮食": {"regen_mult": 1.7, "k_B0_mult": 0.75},
           "手术评估": {"k_B0_mult": 0.30, "regen_mult": 2.4}}
    rows = []
    for phase, B0_ in (("新诊断", 0.60), ("药物难治", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = EpilepsyMechanistic(A0=A0, B0=B0_, intervention=iv)
            atk, _, _ = m.attractor()
            row["effects"][name] = {"attacks_inf": round(atk, 1)}
        rows.append(row)
    return rows


def phase_advice(attacks_yr, age=None):
    """attacks_yr: 年发作次数。"""
    ag = ag_from_age(age) if age else 1.0
    n = float(attacks_yr)
    A0 = max(0.15, min(1.0, 1.20 - n / 20.0 / 1.0))
    IVS = {"左乙拉西坦": {"regen_mult": 2.8, "k_B0_mult": 0.55},
           "卡马西平": {"regen_mult": 2.2, "k_B0_mult": 0.65},
           "生酮饮食": {"regen_mult": 1.7, "k_B0_mult": 0.75},
           "手术评估": {"k_B0_mult": 0.30, "regen_mult": 2.4}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = EpilepsyMechanistic(A0=A0, B0=0.70, intervention=iv)
        atk, _, _ = m.attractor()
        measures.append({"name": name, "attacks_inf": round(atk, 1),
                         "needs_rx": True,
                         "verdict": ("无发作" if atk < 0.5 else
                                     "改善" if atk < n else "有限")})
    stage = ("频发" if n >= 12 else "活动性" if n >= 1 else "缓解")
    if n >= 1:
        headline = (f"癫痫{stage}({n:.0f} 次/年): 抗癫痫药规律服用——"
                    "勿自行停药(突然停药可诱发癫痫持续状态); 2-5 年无发作"
                    "后可在医生指导下规范减停(70% 保持缓解)(需神经科)")
    else:
        headline = "癫痫缓解: 保持规律服药与作息, 驾驶/游泳等需遵医嘱评估"
    phase = f"癫痫{stage}" if n >= 1 else "癫痫缓解"
    return {"phase": phase, "attack_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(撤药反跳/规范减停语义), 仅供参考, 请遵医嘱"}


def taper_demo(attacks_0=5.0):
    """规范减停 vs 突然停药对照演示。"""
    A0 = max(0.15, min(1.0, 1.20 - attacks_0 / 20.0))
    m = EpilepsyMechanistic(A0=A0, B0=0.70, intervention={"regen_mult": 2.0})
    tr = m.simulate(t_end=24.0)
    wk24 = tr[-1]
    # 规范撤药: A 保持(药物渐减但神经适应已建立——模型以 regen 保持)
    m2 = EpilepsyMechanistic(A0=wk24[1], B0=wk24[2], intervention={})
    off_slow = m2.attractor(t_end=12.0)[0]
    # 突然停药: A 也骤降(抑制骤失)
    m3 = EpilepsyMechanistic(A0=wk24[1] * 0.6, B0=wk24[2], intervention={})
    off_abrupt = m3.attractor(t_end=3.0)[0]
    return {"attacks_before": attacks_0,
            "attacks_on_rx_wk24": wk24[3],
            "slow_taper_1yr": off_slow,
            "abrupt_stop_3mo": off_abrupt,
            "safe_taper": off_slow < 0.5}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.80, 0.35
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = EpilepsyMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        atk, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and atk >= 1.0:
            chronic_age = age
        out.append((age, round(atk, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["attacks_inf"] for n, e in row["effects"].items()})
    print("撤药对照:", taper_demo())
    traj, ch = aging_trajectory(40, 85)
    print(f"活动化年龄: {ch}")


if __name__ == "__main__":
    _demo()

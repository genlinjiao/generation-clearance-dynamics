#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""肝硬化机制层 — 肝细胞储备-纤维化 + 失代偿事件(第二十九条件)。

  A: 肝细胞功能储备(再生, 慢) / B: 纤维化负荷(不可逆沉积) /
  R: 门脉压力梯度 HVPG(kPa)
  Child-Pugh 代数: ctp = clamp(5 + 8*B*(1.15-A) + 1.2*R, 5, 15)
  失代偿事件(腹水/出血/脑病): HVPG>10(临床门脉高压阈) → decomp=True
  ——不可逆分水岭(死亡风险阶跃, 5 年生存 80%→30%)。
  干预: 病因治疗(抗病毒/戒酒, 纤维化进展 x0.30) / 病因+NSBB(x0.25) /
  利尿对症(x0.85) / 肝移植评估。
  注: 纤维化 B 沉积不可逆(dB 无清除项), 但 A 储备可部分恢复——
  "纤维化可逆性有限, 功能可代偿"诚实语义。

锚点: 慢肝 纤维化年进展 0.1-0.2 期 / 失代偿后 5 年生存 ~30% /
抗病毒 逆转可至 3-4 期 / NSBB 预防首次出血。
"""
from bone_mechanistic import ag_from_age


class CirrhosisMechanistic:
    def __init__(self, params=None, A0=0.70, B0=0.55, R0=0.45,
                 intervention=None, decomp=False):
        p = {"regen": 0.30, "k_B0": 0.028, "b_base": 0.004, "B50": 0.55,
             "k_dmg": 0.05, "alpha_R": 0.50, "r_dec": 10.0, "r50": 0.62}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.decomp = bool(decomp)

    def _ctp_of(self, A, B, R):
        p = self.p
        return max(5.0, min(15.0,
                            5.0 + 8.0 * B * max(0.05, 1.15 - A) + 1.2 * R))

    def _hill(self, B):
        p = self.p
        b4 = B ** 4
        return b4 / (p["B50"] ** 4 + b4)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) * (1.0 - 0.55 * self._hill(B)) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        # 纤维化: 基础沉积+自催化(晚期加速), 单向不可逆, 病因治疗降速率
        dB = ((p["b_base"] + p["k_B0"] * self._hill(B))
              * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B))
        # HVPG 随纤维化+储备, 快变量
        dR = p["alpha_R"] * ((B * 1.4 - 0.25 * A) - R)
        return dA, dB, dR

    def simulate(self, t_end=240.0, dt=0.05):
        """t 单位=月。"""
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._ctp_of(A, B, R), 1), R)]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if (not self.decomp and R > self.p["r_dec"] / 10.0
                    and B > self.p["r50"]):
                self.decomp = True   # 失代偿事件(腹水/出血/脑病分水岭)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._ctp_of(A, B, R), 1), R))
        return traj

    def attractor(self, t_end=240.0, dt=0.05):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.55, B0=0.70, ag=1.5):
    IVS = {"none": {}, "病因治疗": {"k_B0_mult": 0.30, "regen_mult": 1.4},
           "病因+NSBB": {"k_B0_mult": 0.25, "regen_mult": 1.4},
           "利尿对症": {"k_B0_mult": 0.85},
           "移植评估": {"regen_mult": 1.0}}
    rows = []
    for phase, B0_ in (("代偿期", 0.55), ("失代偿期", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = CirrhosisMechanistic(A0=A0, B0=B0_, R0=0.45,
                                     intervention=iv)
            ctp, R2, A2, B2 = m.attractor(t_end=60.0)
            row["effects"][name] = {
                "ctp_5yr": round(ctp, 1),
                "decomp": m.decomp,
                "needs_rx": name in ("病因治疗", "病因+NSBB", "利尿对症")}
        rows.append(row)
    return rows


def phase_advice(ctp_score, decomp=None, age=None):
    """ctp_score: Child-Pugh (5-15)。decomp 可选(失代偿 0/1)。"""
    ag = ag_from_age(age) if age else 1.0
    c = float(ctp_score)
    A0 = max(0.15, min(1.0, 1.15 - (c - 5.0) / 8.0 / 1.0))
    IVS = {"病因治疗": {"k_B0_mult": 0.30, "regen_mult": 1.4},
           "病因+NSBB": {"k_B0_mult": 0.25, "regen_mult": 1.4},
           "利尿对症": {"k_B0_mult": 0.85},
           "移植评估": {}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = CirrhosisMechanistic(A0=A0, B0=0.70, R0=0.45,
                                 intervention=iv)
        c5, _, _, _ = m.attractor(t_end=60.0)
        measures.append({"name": name, "ctp_5yr": round(c5, 1),
                         "needs_rx": name in ("病因治疗", "病因+NSBB",
                                              "利尿对症"),
                         "verdict": ("功能维持" if c5 < 7 else
                                     "延缓进展" if c5 < 10 else "进展仍风险")})
    stage = ("C(失代偿)" if c >= 10 else "B" if c >= 7 else "A(代偿)")
    if decomp or c >= 10:
        headline = (f"肝硬化{stage}: 失代偿分水岭已越过——病因治疗仍核心"
                    "+并发症管理+移植评估(5 年生存 ~30%, 需专科管理)")
    else:
        headline = (f"肝硬化{stage}: 代偿期——病因治疗(抗病毒/戒酒)可延缓"
                    "甚至部分逆转, 防止跨越失代偿分水岭(需专科处方)")
    phase = f"肝硬化{stage}"
    return {"phase": phase, "ctp_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(失代偿分水岭语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.80, 0.30, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = CirrhosisMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        ctp, R2, A2, B2 = m.attractor(t_end=12.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and (ctp >= 10.0 or m.decomp):
            chronic_age = age
        out.append((age, round(ctp, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: (e["ctp_5yr"], e["decomp"])
                                    for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"失代偿年龄: {ch}")


if __name__ == "__main__":
    _demo()

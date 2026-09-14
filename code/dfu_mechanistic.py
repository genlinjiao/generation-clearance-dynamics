#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""糖尿病足溃疡机制层 — 愈合-感染-缺血三角 + 截肢级联(第三十一条件)。

  A: 愈合力(灌注+营养+免疫, 血糖门控) / B: 感染+缺血负荷 /
  R: 溃疡面积 mm²
  Wagner 分期代数(面积+感染联合): wagner 由面积与 B 共同定
  愈合动力学: dR = -k_heal*A + k_wor*B — A 受血糖门控
  (HbA1c 门控因子 g = clip(2.2 - HbA1c/5, 0.35, 1.4), 7%→0.8)
  截肢级联事件: 感染 B 高且 R 扩大且 A 低 → amputation_risk=True
  (Wagner 4-5 级, 不可逆事件层, 压疮同构)。
  干预: 血糖控制+清创 / +减压鞋(Off-loading) / +血管评估(缺血) /
  截肢评估。

锚点: DFU 年发病率 2-3% 糖尿病 / 标准治疗愈合 6-12 周 ~60-75% /
血糖控制差 HbA1c>9 愈合率减半 / 截肢 5 年死亡率 ~50-70%。
"""
from bone_mechanistic import ag_from_age


class DFUMechanistic:
    def __init__(self, params=None, A0=0.65, B0=0.50, R0=120.0,
                 intervention=None, amputation_risk=False, hba1c=None):
        p = {"k_heal": 0.10, "k_wor": 6.0, "B50": 0.60, "r_amp": 0.55,
             "a_floor": 0.40}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.amputation_risk = bool(amputation_risk)
        self.hba1c = hba1c

    def _gate_of(self):
        """血糖门控: HbA1c(%) → 愈合力乘子。7%→0.8, 9%→0.4, 6.5%→0.9。"""
        if self.hba1c is None:
            return 1.0
        g = 2.2 - self.hba1c / 5.0
        return max(0.35, min(1.4, g))

    def _wagner_of(self, R, B):
        if B > 0.85 and R > 300:
            return 4
        if R > 200:
            return 3
        if R > 80:
            return 2
        if R > 5:
            return 1
        return 0

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        gate = self._gate_of()
        # 愈合力: 灌注/营养/免疫, 血糖门控 x 感染压制
        dA = (0.10 * gate * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - 0.08 * self._hill(B) * A)
        # 感染负荷: 清创/抗生素压制
        dB = (0.06 * (1.0 + 0.4 * (1.0 - A))
              * self.intervention.get("k_B0_mult", 1.0)
              - 0.05 * B)
        # 面积: 愈合(基底肉芽恒定收缩+边缘收缩) vs 感染扩大
        dR = -p["k_heal"] * A * (R + 40.0) + p["k_wor"] * self._hill(B)
        return dA, dB, dR

    def simulate(self, t_end=24.0, dt=0.02):
        """t 单位=周。"""
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(R, 0), self._wagner_of(R, B))]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if (not self.amputation_risk and B > self.p["r_amp"]
                    and R > 250.0 and A < self.p["a_floor"]):
                self.amputation_risk = True   # 截肢级联(不可逆事件)
            traj.append((round((len(traj)) * dt, 1), A, B, round(R, 0),
                         self._wagner_of(R, B)))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.55, B0=0.60, ag=1.5, hba1c=None):
    IVS = {"清创+敷料": {"k_B0_mult": 0.85},
           "血糖控制+清创": {"k_B0_mult": 0.70, "regen_mult": 1.35},
           "+减压鞋": {"k_B0_mult": 0.55, "regen_mult": 1.45},
           "+血管评估": {"k_B0_mult": 0.50, "regen_mult": 1.6}}
    rows = []
    for phase, B0_ in (("浅溃疡(W1-2)", 0.45), ("深部感染(W3+)", 0.80)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = DFUMechanistic(A0=A0, B0=B0_, R0=120.0, intervention=iv,
                               hba1c=hba1c)
            R24, _, _, _ = m.attractor(t_end=24.0)
            row["effects"][name] = {"area_wk24": round(R24, 0),
                                    "healed": R24 <= 5.0,
                                    "needs_rx": name != "清创+敷料"}
        rows.append(row)
    return rows


def phase_advice(area_mm2, hba1c=None, infection=None, age=None):
    """area_mm2: 溃疡面积。hba1c 可选(%), infection 可选(0/1)。"""
    ag = ag_from_age(age) if age else 1.0
    R = float(area_mm2)
    h = float(hba1c) if hba1c is not None else 7.5
    A0 = max(0.15, min(1.0, 1.05 - R / 300.0))
    IVS = {"清创+敷料": {"k_B0_mult": 0.85},
           "血糖控制+清创": {"k_B0_mult": 0.70, "regen_mult": 1.35},
           "+减压鞋": {"k_B0_mult": 0.55, "regen_mult": 1.45},
           "+血管评估": {"k_B0_mult": 0.50, "regen_mult": 1.6}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = DFUMechanistic(A0=A0, B0=0.60, R0=R, intervention=iv,
                           hba1c=h)
        R24, _, _, _ = m.attractor(t_end=24.0)
        measures.append({"name": name, "area_wk24": round(R24, 0),
                         "healed": R24 <= 5.0,
                         "needs_rx": name != "清创+敷料",
                         "verdict": ("愈合" if R24 <= 5 else
                                     "缩小>50%" if R24 < R * 0.5 else
                                     "缩小" if R24 < R else "难愈")})
    inf = infection if infection is not None else (R > 200)
    stage = ("W3+" if R > 200 else "W1-2" if R > 5 else "已愈合")
    if R > 300 and inf:
        headline = (f"糖尿病足{stage}伴感染: 截肢级联风险——清创+抗感染+"
                    "血管评估三联, 血糖控制是愈合前提(需专科, 建议尽快就诊)")
    elif R > 5:
        headline = (f"糖尿病足{stage}: 减压鞋(Off-loading)+血糖控制+清创"
                    "——愈合三支柱, HbA1c<7 显著提升愈合率(需专科)")
    else:
        headline = "足溃疡已愈合: 二级预防——年度足部筛查+减压鞋+血糖管理"
    phase = f"糖尿病足{stage}"
    return {"phase": phase, "stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(愈合三支柱语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.70, 0.30, 5.0
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = DFUMechanistic(A0=A, B0=B, R0=R, intervention=intervention,
                           hba1c=7.5)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        R2, w2, A2, B2 = m.attractor(t_end=4.0)
        A, B, R = A2, B2, max(R2, 5.0)
        if chronic_age is None and R > 80.0:
            chronic_age = age
        out.append((age, round(R, 0), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: e["area_wk24"]
                                    for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"难愈年龄: {ch}")


if __name__ == "__main__":
    _demo()

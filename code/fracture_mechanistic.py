#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""脆性骨折风险事件相变层 —— 统一机制层骨架第九条件(bone 续作)。

生物学骨架(事件相变, 第八种变体):
  骨质疏松的终点不是 BMD 数字而是**脆性骨折事件**——渐进的骨量丢失
  跨过"骨强度阈值"后, 日常载荷即可引发骨折(事件相变: 突发、不可逆、
  且状态转移——**一次脆性骨折后 再骨折风险×2-5**(Klotzbuefer 2020
  meta: 后续骨折 RR≈1.9-2.7), 临床上"骨折后再骨折"是照护核心痛点)。

结构(与 bone_mechanistic 联动):
  输入: BMD 轨迹(来自 BoneMechanistic 或 DXA 实测) + 年龄
  风险: 年骨折概率 = 基线(年龄) × BMD 乘子(每 −0.1 g/cm² ×1.3,
        FRAX/FIT 量级) × 已骨折乘子(×2.0)
  相位: 低危(<10% 10yr) / 中危(10-20%) / 高危(≥20% FRAX 治疗阈) /
        骨折后(状态转移, 不可逆)
  事件: 年概率 ≥3%(即将危及 = imminent risk, Lindsay/JAFTER 语义)

干预(通路作用点):
  双膦酸盐/RANKL 轴  → BMD 改善 → 风险乘子↓(FIT/HORIZON: 椎体
                      骨折 −70%/−55%)
  运动+平衡训练      → 跌倒风险↓(独立于 BMD: 跌倒是事件触发器)
  髋部保护器         → 事件拦截(依从性差, 诚实标注)
  钙+维D             → 基础(单独不足, 与"补钙无效"语义一致)

锚点: FRAX 治疗阈 20%(主要骨折)/3%(髋部); FIT(阿仑膦酸钠椎体
骨折 RR 0.45); Klotzbuefer 2020(再骨折 RR 1.9-2.7); Sääksjärvi
2023(芬兰全国队列: 骨折后 10 年再骨折累计显著升高)。

CLI: python3 fracture_mechanistic.py  (跑四节 demo)
"""
import math


class FractureRiskModel:
    """BMD 轨迹 → 脆性骨折事件相变模型。"""

    def __init__(self, params=None, bmd=0.95, age=65, prior_fracture=False,
                 intervention=None):
        p = {
            # 基线年骨折概率(65 岁女性无既往骨折, FRAX 量级 1-2%/yr)
            "base_50": 0.012,          # 50 岁基线
            "age_growth": 0.045,       # 年龄倍增系数(每 10 年 ×~1.6)
            "bmd_mult_per_01": 1.30,   # BMD 每降 0.1 g/cm² 风险×1.3
            "prior_mult": 2.00,        # 已骨折后再骨折乘子
            "fall_prevent": 0.30,      # 运动+平衡训练对跌倒相关成分削减
            "treatment_bmd_gain": 0.05,  # 抗骨吸收治疗 3yr BMD 增益
        }
        if params:
            p.update(params)
        self.p = p
        self.bmd = bmd
        self.age = age
        self.prior_fracture = prior_fracture
        self.intervention = dict(intervention or {})

    def _annual_risk(self, bmd, age):
        p = self.p
        r = p["base_50"] * math.exp(p["age_growth"] * (age - 50) / 10.0)
        # BMD 乘子: 相对 T=0(1.0 g/cm²) 的偏离
        r *= p["bmd_mult_per_01"] ** ((1.0 - bmd) / 0.1)
        if self.prior_fracture:
            r *= p["prior_mult"]
        # 运动+平衡训练: 跌倒触发成分独立削减(上限 30% 削减)
        if self.intervention.get("exercise"):
            r *= (1.0 - p.get("fall_prevent_eff", 0.30))
        # 抗骨吸收治疗: BMD 增益已在 bmd 传入侧体现, 此处额外直接效应
        if self.intervention.get("antiresorptive"):
            r *= 0.55   # FIT 量级: 椎体骨折 RR≈0.45
        return r

    def ten_year_probability(self, t_end=10.0, dt=0.5):
        """沿 BMD 轨迹的累计骨折概率(Kaplan-Meier 近似)。"""
        surv = 1.0
        age = self.age
        bmd = self.bmd
        steps = int(t_end / dt)
        for _ in range(steps):
            r = self._annual_risk(bmd, age)
            surv *= math.exp(-r * dt)
            age += dt
            # BMD 轨迹: 无干预时老化缓降; 有抗骨吸收治疗时回升
            if self.intervention.get("antiresorptive"):
                bmd = min(bmd + 0.003 * dt, 1.05)
            else:
                bmd = max(bmd - 0.005 * dt, 0.55)   # 老化年降 ~0.5%
        return round(1.0 - surv, 4)

    def phase(self, ten_year=None):
        """FRAX 相位判定(治疗阈语义)。"""
        p10 = ten_year if ten_year is not None else self.ten_year_probability()
        if self.prior_fracture and p10 >= 0.20:
            return "骨折后·极高危(再骨折相位)"
        if p10 >= 0.20:
            return "高危(达 FRAX 治疗阈)"
        if p10 >= 0.10:
            return "中危"
        return "低危"

    def imminent_risk(self):
        """年化概率 ≥3% = 即将危及(imminent risk, 骨折后 1-2 年）。"""
        return self._annual_risk(self.bmd, self.age) >= 0.03


# ============ 事件相变: 骨折状态转移 ============
def fracture_event_transition(bmd, age, intervention=None, years=10.0):
    """事件模拟: 逐年抽样风险(确定性近似: 累计概率跨 20% 即标记)。

    返回 {ten_year, phase, fractured_imminent, prior_state}。
    事件相变语义: prior_fracture False→True 是**不可逆状态转移**,
    转移后风险乘子永久×2(照护等级应上调)。
    """
    m = FractureRiskModel(bmd=bmd, age=age, intervention=intervention)
    p10 = m.ten_year_probability(years)
    phase = m.phase(p10)
    imminent = m.imminent_risk()
    return {"ten_year": round(p10, 4), "phase": phase,
            "imminent": imminent,
            "prior_fracture": False}


def prior_fractured_risk(bmd, age, intervention=None):
    """骨折后个体: 风险×2 状态转移(照护等级上调的模型依据)。"""
    m = FractureRiskModel(bmd=bmd, age=age, prior_fracture=True,
                          intervention=intervention)
    p10 = m.ten_year_probability()
    return {"ten_year": round(p10, 4), "phase": m.phase(p10),
            "prior_fracture": True}


# ============ 相位×干预效应矩阵 ============
IVS = {
    "none":          {},
    "双膦酸盐":       {"antiresorptive": True},
    "运动+平衡训练":   {"exercise": True},
    "双膦酸盐+运动":   {"antiresorptive": True, "exercise": True},
}


def intervention_matrix(bmd=0.70, age=72, prior=False):
    """相位×干预效应矩阵(10yr 累计骨折概率)。"""
    rows = []
    for phase, prior in (("未骨折·骨量丢失", False),
                         ("骨折后(再骨折高危)", True)):
        base_m = FractureRiskModel(bmd=bmd, age=age, prior_fracture=prior)
        base = base_m.ten_year_probability()
        row = {"phase": phase, "prior_fracture": prior,
               "baseline_10yr": round(base, 4), "effects": {}}
        for name, iv in IVS.items():
            m = FractureRiskModel(bmd=bmd, age=age, prior_fracture=prior,
                                  intervention=iv)
            p10 = m.ten_year_probability()
            row["effects"][name] = {
                "ten_year": round(p10, 4),
                "delta": round(p10 - base, 4),
                "risk_reduction": round((1 - p10 / base) * 100, 1)
                if base > 0 else 0.0}
        rows.append(row)
    return rows


# ============ ASR 衰老时钟轨迹 ============
try:
    from bone_mechanistic import ag_from_age
except ImportError:
    def ag_from_age(age, frailty=1.0):
        from naturals_asr import calc_asr
        return (calc_asr(50.0) / calc_asr(age)) * frailty


def aging_trajectory(start_age=50, end_age=90, bmd0=1.0, frailty=1.0,
                     intervention=None, dt_years=5.0):
    """衰老驱动风险定量链: BMD 缓降 × 年龄倍增 → 10yr 概率演化。

    返回 [(age, bmd, ten_year_prob, phase), ...] 与高危越过年龄。
    """
    out = []
    high_age = None
    age = start_age
    bmd = bmd0
    while age <= end_age:
        m = FractureRiskModel(bmd=bmd, age=age, intervention=intervention)
        p10 = m.ten_year_probability(dt_years)
        phase = m.phase(p10)
        if high_age is None and p10 >= 0.20:
            high_age = age
        out.append((age, round(bmd, 3), round(p10, 4), phase))
        age += dt_years
        # BMD 老化轨迹(干预影响)
        if intervention and intervention.get("antiresorptive"):
            bmd = min(bmd + 0.015 * dt_years, 1.05)
        else:
            bmd = max(bmd - 0.025 * dt_years, 0.55)
    return out, high_age


# ============ 相位依赖建议(接建议链) ============
def phase_advice(frax_major_pct=None, bmd=None, age=None,
                 prior_fracture=False):
    """相位判定 + 干预排序(事件相变的通路推导建议)。

    frax_major_pct: FRAX 10 年主要骨折概率(%)——临床现成读出。
    bmd+age: 无 FRAX 时用 BMD+年龄推算。
    prior_fracture: 已发生脆性骨折(状态转移→再骨折高危)。
    """
    if frax_major_pct is not None:
        base = frax_major_pct / 100.0
        p10 = base
        p = FractureRiskModel().p
        if prior_fracture:
            p10 = min(p10 * p["prior_mult"], 0.95)
        age_eff = age or 65
    elif bmd is not None:
        age_eff = age or 65
        m = FractureRiskModel(bmd=bmd, age=age_eff,
                              prior_fracture=prior_fracture)
        p10 = m.ten_year_probability()
    else:
        return {"phase": "信息不足", "measures": [],
                "headline": "需 FRAX 概率或 BMD 之一做相位判定",
                "note": "仅供参考, 请遵医嘱"}

    if p10 >= 0.20:
        phase = "高危(达 FRAX 治疗阈)"
        headline = ("10 年骨折概率达治疗阈: 建议启动药物干预(需医生处方); "
                    "已有脆性骨折者再骨折风险倍增, 照护等级应上调")
    elif p10 >= 0.10:
        phase = "中危"
        headline = ("10 年骨折概率中危: 强化运动+营养, "
                    "评估药物干预(需医生评估)")
    else:
        phase = "低危"
        headline = "10 年骨折概率低危: 运动+营养维持"

    measures = []
    for name, note, rx in (("双膦酸盐/RANKL 轴", "椎体骨折 RR≈0.45-0.55", True),
                           ("运动+平衡训练", "跌倒触发成分独立削减", False),
                           ("钙+维D 基础", "单独不足(补钙无效语义)", False)):
        measures.append({"name": name, "note": note, "needs_rx": rx})

    return {"phase": phase, "ten_year": round(p10, 4),
            "prior_fracture": prior_fracture, "measures": measures,
            "headline": headline,
            "note": ("事件相变: 骨折为突发不可逆事件且状态转移(再骨折"
                     "风险倍增); 仅供参考, 请遵医嘱")}


# ============ demo ============
def _demo():
    print("== 1) 风险演化(BMD 缓降 × 年龄倍增, 50→90 岁) ==")
    traj, high = aging_trajectory(50, 90, bmd0=1.0)
    for age, bmd, p10, phase in traj:
        mark = "  ◀达治疗阈" if high == age else ""
        print(f"  {age}岁: BMD={bmd:.2f} 10yr={p10*100:.1f}% "
              f"[{phase}]{mark}")
    print(f"  高危越过年龄: {high}")

    print("\n== 2) 事件相变: 未骨折 vs 骨折后(状态转移) ==")
    m_no = FractureRiskModel(bmd=0.70, age=72)
    p_no = m_no.ten_year_probability()
    print(f"  [未骨折] 10yr={p_no*100:.1f}% [{m_no.phase(p_no)}]")
    r_yes = prior_fractured_risk(bmd=0.70, age=72)
    print(f"  [骨折后] 10yr={r_yes['ten_year']*100:.1f}% "
          f"[{r_yes['phase']}]  ← 状态转移(风险倍增)")

    print("\n== 3) 相位×干预效应矩阵 (10yr 累计骨折概率) ==")
    for row in intervention_matrix(bmd=0.70, age=72):
        print(f"  [{row['phase']}] 基线={row['baseline_10yr']*100:.1f}%")
        for name, e in row["effects"].items():
            print(f"    {name:<10} 10yr={e['ten_year']*100:.1f}% "
                  f"风险降低={e['risk_reduction']}%")

    print("\n== 4) 相位依赖建议 ==")
    for kwargs in ({"frax_major_pct": 25, "prior_fracture": False},
                   {"frax_major_pct": 25, "prior_fracture": True},
                   {"bmd": 0.85, "age": 60}):
        r = phase_advice(**kwargs)
        print(f"  {r['phase']} | {r['headline'][:55]}")
        for m in r["measures"]:
            print(f"    {m['name']} ({m['note']}"
                  f"{', 需处方' if m.get('needs_rx') else ''})")


if __name__ == "__main__":
    _demo()

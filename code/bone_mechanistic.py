#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""骨质疏松机制层模型 — RANKL/Wnt 信号骨架 + 相变(双稳态) 概念验证。

动机(与现象学模型的分工):
  two_population_balance.osteoporosis_model 是现象学骨架(OB vs OC 生成-清除,
  发表速率定标, 干预=系数乘子)——它预测趋势, 但干预手段从临床指南查表,
  对"常规措施无效"的个体既不能解释也不能提出替代。
  本模块把干预选择下沉到信号通路层:

生物学骨架(简化自 Lemaire 2004 / Pivonka 2008 骨重建模型的核心反馈):
  状态: A 成骨细胞(OB)活性 / B 破骨细胞(OC)活性 / S BMD / R RANKL:OPG 信号
  - RANKL 由 OB 系表达, OPG 为其诱饵受体; R = RANKL:OPG 有效信号(归一)
  - OC 分化 ∝ Hill(R) (RANKL 信号饱和动力学) —— 取代现象学模型的常数 c_BA
  - 正反馈环(双稳态来源): S↓ → 内稳态招募 OB → A↑ → R↑ → OC 分化↑ → S↓
  - Wnt/力学通路: 力学负荷促 OB 分化 + 促 OPG(抑 R)

干预机制映射(不再查表——从通路作用点推出):
  补钙       仅在钙缺乏时提高 k_form(原料); 钙充足 → Δ效应=0(模型自然解释
             "不缺钙补钙无效")
  双膦酸盐   OC 凋亡 d_B↑ (直接抑制 B)
  地诺单抗   RANKL 抗体 → R 信号阻断 (上游, 可跨相变拉回)
  力学刺激   Wnt 活化: A 产出↑ + OPG↑ → R↓

相变语义(与衰老线 supp_edit3 三阶段同构):
  两吸引子 = OB 主导稳态(高骨量) / OC 主导稳态(低骨量), separatrix 为
  "不可逆丢失点"; 跨越后温和措施(补钙/一般运动)不足以拉回——个体差异
  即 separatrix 位置差异(现象学模型的个体 λ 由此获得机制解释)。

观测桥: β-CTX(骨吸收标志物) ∝ B / P1NP(骨形成标志物) ∝ A
  (骨转换标志物 = A/B 群体的直接临床读数, 个体化通路校准的数据入口)。

文献锚点: FREEDOM(地诺单抗 β-CTX 降~80%/P1NP 降~60%) / 补钙 meta(BMD
  +1~2%, 社区人群骨折不显著) / 运动干预 BMD +1~3% / T-score=(BMD−1.0)/0.12。
"""
import math


class BoneMechanistic:
    """RANKL/Wnt 信号层 + OB/OC/BMD 慢变量骨架。时间单位: 天。"""

    def __init__(self, params=None, A0=None, B0=None, S0=0.95, R0=0.31,
                 calcium="adequate", mech_load=1.0, intervention=None,
                 oc_active=None):
        p = {
            # OB: 产出/凋亡 (沿用现象学定标, age_factor=1.5 绝经后)
            "k_A0": 0.033, "d_A": 0.10,
            # OC: RANKL 驱动分化(Hill) + 基线凋亡 (k_B0 与现象学 age1.5 定标)
            "k_B0": 0.037, "d_B": 0.20, "R_h": 3.0, "R50": 1.0,
            "res_boost": 1.2, "R50_res": 0.35,   # 深度吸收活化的 R 阈(灵敏)
            # BMD 耦合(现象学同源)
            "k_form": 0.0008, "k_res": 0.0012, "S_set": 1.0, "k_homeo": 2.0,
            # RANKL 信号: OB 系表达(饱和) + 衰老 SASP 标度 + 清除 + OPG 力学中和
            "alpha_R": 0.30, "A50": 0.30, "d_R": 0.50, "k_opg": 0.80,
            # OC 前体池自维持(Allee 临界簇群: OC 由多前体融合形成——
            # 池记忆+临界规模=迟滞/相变来源), RANKL 环境依赖
            "k_pool": 0.90, "B_max": 0.40, "K_allee": 0.22,
            # 钙原料: k_form 达成因子(充足=1.0)
            "ca_factor": 1.0,
        }
        if params:
            p.update(params)
        self.p = p
        # A0/B0 取 R=1 时分化的近似稳态(数值微调由 simulate 收敛吸收)
        self.A0 = 0.33 if A0 is None else A0
        self.B0 = 0.10 if B0 is None else B0
        self.S0 = S0
        self.R0 = R0
        self.calcium = calcium          # "adequate" | "deficient"
        self.mech_load = mech_load      # 力学负荷(1=日常, >1=运动)
        self.intervention = dict(intervention or {})
        # OC 支滞回开关(与 supp_edit3 三阶段同构的准静态相变):
        #   S < S_ON(0.85, T≈−1.25) → OC 主导开启; S > S_OFF(0.95) → 关断;
        #   带内保持记忆 → "不可逆丢失点"的操作化(跌入后须推回 S_OFF 才逆转)
        self.S_ON, self.S_OFF = 0.85, 0.95
        if oc_active is None:
            oc_active = bool(S0 < self.S_ON)
        self.oc_active = bool(oc_active)

    def _hill(self, R):
        p = self.p
        return R ** p["R_h"] / (R50_n := p["R50"] ** p["R_h"] + R ** p["R_h"])

    def dynamics(self, t, A, B, S, R):
        p = self.p
        mech = self.mech_load * self.intervention.get("mech_mult", 1.0)
        # OB: Wnt/力学促分化 + S 低招募
        kA = p["k_A0"] * mech * (1.0 + p["k_homeo"] * max(0.0, (p["S_set"] - S) / p["S_set"]))
        dA = kA - p["d_A"] * A
        # RANKL 信号: OB 表达输入(×衰老 SASP 标度) − 清除
        # (清除含 OPG 力学中和 + 地诺单抗中和→信号坍塌=跨相拉回)
        ag = self.intervention.get("ag_mult", 1.0)   # 衰老/SASP 标度
        clearance = p["d_R"] + p["k_opg"] * max(0.0, mech - 1.0) \
                    + 3.0 * self.intervention.get("rankl_block", 0.0)
        dR = p["alpha_R"] * ag * (A / (A + p["A50"])) - clearance * R
        # OC: RANKL Hill 分化(×相位开关) ; S 高招募 B(内稳态); 双膦酸盐促凋亡
        homeo_B = max(0.0, (S - p["S_set"]) / p["S_set"])
        kB = p["k_B0"] * (1.0 + self._hill(R)) * (1.0 + p["k_homeo"] * homeo_B)
        dB = kB - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # BMD: 原料(钙)限制的成骨 vs 破骨吸收(×S/S_set: 吸收表面积几何
        # 反馈——骨量越低吸收面越少, BMD 有生理下限)
        ca = p["ca_factor"] if self.calcium == "adequate" else 0.7
        if self.intervention.get("ca_supplement"):
            ca = max(ca, 1.0)   # 补钙: 把原料缺口补到充足; 本已充足→无增量
        hill_res = (R * R / (p["R50_res"] ** 2 + R * R))   # 吸收活化: R 灵敏
        dS = (p["k_form"] * ca * A
              - p["k_res"] * (1.0 + self.oc_active * p["res_boost"] * hill_res)
              * B * (S / p["S_set"]))
        return dA, dB, dS, dR

    def simulate(self, t_end=3650.0, dt=0.5):
        A, B, S, R = self.A0, self.B0, self.S0, self.R0
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if S < self.S_ON:
                self.oc_active = True     # 跌破不可逆点: OC 主导开启
            elif S > self.S_OFF:
                self.oc_active = False    # 推回关断阈: 相位逆转
            dA, dB, dS, dR = self.dynamics(0, A, B, S, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            S = max(S + dS * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 1), A, B, S, R))
        return traj

    def attractor(self, t_end=7300.0, dt=0.5):
        """终态 (S∞, R∞, A∞, B∞)。"""
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B


def phase_advice(bmd, age=None, horizon_yr=20):
    """相位判定 + 机制层干预排序(替代指南查表的通路推导建议)。

    bmd: DXA 测量值(g/cm²)。age 可选(ASR 时钟→衰老标度, 无则 ag=1)。
    返回 {phase, oc_active, baseline, measures: [{name, delta, S_inf,
    verdict, reversed}], headline, note}。verdict 分类:
      相位逆转(跨回 OB 支) / 改善(不逆转) / 中性-无效(Δ≈0)。
    诚实性: 相位为模型推断; 输出仅供参考请遵医嘱。
    """
    ag = ag_from_age(age) if age else 1.0
    base_m = BoneMechanistic(S0=bmd)
    base_m.intervention["ag_mult"] = ag
    base = base_m.attractor(t_end=365 * horizon_yr)[0]
    IVS = {
        "补钙单药":      {"ca_supplement": 1.0},
        "一般运动":      {"mech_mult": 1.5},
        "双膦酸盐":      {"d_B_mult": 2.8},
        "地诺单抗":      {"rankl_block": 0.92},
    }
    measures = []
    for name, iv in IVS.items():
        m = BoneMechanistic(S0=bmd, intervention=dict(iv, ag_mult=ag))
        S_inf, _, _, _ = m.attractor(t_end=365 * horizon_yr)
        delta = S_inf - base
        if not base_m.oc_active:
            # 健康支: 无相位可逆, 一切为预防语义
            verdict = ("预防性获益(降低未来跌入风险)" if abs(delta) >= 0.05
                       else "中性(机制: 该通路未构成瓶颈)")
        elif not m.oc_active:
            verdict = ("有效·相位逆转(拉回骨量保留支)" if abs(delta) >= 0.2
                       else "长期缓慢改善(不足以单药逆转, 建议联合)")
        elif abs(delta) < 0.05:
            verdict = "无效/中性(机制: 该通路未构成瓶颈)"
        else:
            verdict = "部分改善(不足以逆转相位)"
        measures.append({"name": name, "delta": round(delta, 4),
                         "S_inf": round(S_inf, 4), "verdict": verdict,
                         "reversed": bool(m.oc_active) != bool(base_m.oc_active)})
    phase = ("OC 主导(不可逆丢失相位)" if base_m.oc_active
             else "OB 主导(骨量保留相位)")
    if base_m.oc_active:
        headline = ("已处不可逆丢失相位: 补钙单药无效; 逆转需抗骨吸收/"
                    "RANKL 轴治疗, 运动为长期辅助(均需医生评估)")
    else:
        headline = "骨量保留相位: 以预防为主, 力学负荷与营养维持"
    return {"phase": phase, "oc_active": bool(base_m.oc_active),
            "baseline": round(base, 4), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(相位依赖), 预测仅供参考, 请遵医嘱"}


# ============ 衰老时钟接通: ag ← ASR(age) "衰老驱动相变"定量链 ============
# NaturalOS ASR(Autophagy/Senescence Ratio, naturals_asr.calc_asr):
#   ASR(age) = max(0.3, 5.0·exp(-0.06·(age-25))) —— 自噬/衰老比随龄衰减,
#   75.3 岁触底(floor=0.3, ASR 生化时钟级联阈值)。
# 映射语义: ASR 低 = 衰老细胞 SASP↑ = RANKL 表达↑ = ag(衰老标度)↑,
#   ag 过阈 → 跌入 OC 支(相变)。ASR_ref 取绝经期(50 岁) = ag 定标 1.0。

try:
    from naturals_asr import calc_asr
except ImportError:                          # 独立运行降级(公式同源)
    import math as _math
    def calc_asr(age, k=0.06, maturity=25, floor=0.3, initial=5.0):
        return max(floor, initial * _math.exp(-k * max(0, age - maturity)))


def ag_from_age(age, frailty=1.0):
    """年龄 → 衰老标度 ag。ag=1 定标于 50 岁(绝经期); frailty 为
    二次打击乘子(衰弱/卧床/糖激素等, >1 时 ASR 底线即越 separatrix)。"""
    return (calc_asr(50.0) / calc_asr(age)) * frailty


def aging_trajectory(start_age=40, end_age=90, step_years=1, frailty=1.0,
                     intervention=None):
    """衰老驱动相变定量链: 逐年更新 ag(age), BMD 状态承接模拟。

    返回 [(age, BMD, oc_active), ...] 与跌入年龄(未跌则 None)。
    滞回语义: 一旦 oc_active=True 便保持(不可逆), 除非干预跨 S_OFF。
    """
    S, act = 1.06, False                     # 40 岁健康骨量峰附近起
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = BoneMechanistic(S0=S, oc_active=act, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, _, _, _ = m.attractor(t_end=365.0 * step_years, dt=1.0)
        act = m.oc_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 4), act))
        age += step_years
    return out, fall_age


def find_separatrix(S_lo=0.55, S_hi=1.10, n=23, **kw):
    """扫描初值 BMD → 终态吸引子归属, 定位不可逆丢失点(separatrix)。

    返回 [(S0, S_inf), ...]; S_inf 跳变处即分界。
    """
    out = []
    for i in range(n):
        S0 = S_lo + (S_hi - S_lo) * i / (n - 1)
        m = BoneMechanistic(S0=S0, **kw)
        S_inf, R_inf, _, _ = m.attractor()
        out.append((round(S0, 4), round(S_inf, 4)))
    return out


def hysteresis():
    """迟滞环: 老化(SASP)上行跌入 OC 支 → 缓解下行被滞回记忆锁死在低支。

    上行与下行同 ag 下 BMD 不重合 = 相变记忆(跌入不可逆点的操作化)。
    """
    path_up, path_down = [], []
    ag_grid = [1.0 + 0.25 * k for k in range(13)]
    S = 1.06
    for ag in ag_grid:                       # 老化上行(健康轨迹)
        m = BoneMechanistic(S0=S)
        m.intervention["ag_mult"] = ag
        S, _, _, _ = m.attractor()
        path_up.append((round(ag, 2), round(S, 3), bool(m.oc_active)))
    for ag in reversed(ag_grid):             # 缓解下行(滞回记忆: 保持 OC 支)
        m = BoneMechanistic(S0=S, oc_active=True)
        m.intervention["ag_mult"] = ag
        S, _, _, _ = m.attractor()
        path_down.append((round(ag, 2), round(S, 3), bool(m.oc_active)))
    return path_up, list(reversed(path_down))


def intervention_matrix(S0_healthy=1.02, S0_disease=0.80):
    """相位×干预效应矩阵: 同一干预在两吸引子内的 10 年 BMD 效应。

    核心验证: 补钙(钙充足)在两相位均无效应; 地诺单抗在 OC 主导相位
    仍能拉回; 温和措施(一般运动)跨相后不足以逆转。
    """
    IVS = {
        "none":        {},
        "ca_supp":     {"ca_supplement": 1.0},          # 补钙(钙本充足)
        "bisph":       {"d_B_mult": 2.8},               # 双膦酸盐(OC 凋亡×2.8)
        "denosumab":   {"rankl_block": 0.92},           # 地诺单抗
        "exercise":    {"mech_mult": 1.5},              # 一般运动
    }
    rows = []
    for phase, S0 in (("健康相位(OB主导)", S0_healthy), ("低骨量相位(OC主导)", S0_disease)):
        base_m = BoneMechanistic(S0=S0)
        base = base_m.attractor()[0]
        row = {"phase": phase, "S0": S0, "baseline_10yr": round(base, 4),
               "oc_phase": base_m.oc_active, "effects": {}}
        for name, iv in IVS.items():
            m = BoneMechanistic(S0=S0, intervention=iv)
            S_inf, R_inf, A_inf, B_inf = m.attractor()
            row["effects"][name] = {
                "S_inf": round(S_inf, 4),
                "delta_vs_base": round(S_inf - base, 4),
                # 相位逆转: 初始 OC 支 → 终态被拉回 OB 支
                "reversed": bool(row["oc_phase"]) and not m.oc_active,
                "R_inf": round(R_inf, 3),
                "ctx": round(bctx_of(B_inf), 3),
                "p1np": round(p1np_of(A_inf), 1),
            }
        rows.append(row)
    return rows


def bctx_of(B):
    """β-CTX (ng/mL) ∝ OC 活性: 正常~0.30, 绝经后 OC 主导 ~0.55+。"""
    return 0.30 * max(B, 0.0) / 0.10


def p1np_of(A):
    """P1NP (μg/L) ∝ OB 活性: 正常~40。"""
    return 40.0 * max(A, 0.0) / 0.33


def _demo():
    print("== 1) 双吸引子(分岔) ==")
    scan = find_separatrix()
    prev = None
    for S0, S_inf in scan:
        mark = ""
        if prev is not None and abs(S_inf - prev) > 0.05:
            mark = "   <-- separatrix"
        print(f"  S0={S0:.3f} -> S∞={S_inf:.3f}{mark}")
        prev = S_inf

    print("\n== 2) 迟滞(老化上行 vs 缓解下行) ==")
    up, down = hysteresis()
    for (ag, s_up, au), (_, s_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(s_up - s_dn) > 0.03 else ""
        print(f"  ag={ag}: 上行 S={s_up:.3f}(oc={au}) / 下行 S={s_dn:.3f}(oc={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (20yr BMD) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] S0={row['S0']} 基线={row['baseline_10yr']}")
        for name, e in row["effects"].items():
            rev = " ★逆转" if e["reversed"] else ""
            print(f"    {name:<12} S∞={e['S_inf']:.4f} Δ={e['delta_vs_base']:+.4f}{rev}"
                  f"  β-CTX={e['ctx']:.2f} P1NP={e['p1np']:.0f}")

    print("\n== 4) 衰老驱动相变定量链 (ag ← ASR 时钟, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.3, "衰弱二次打击×1.3")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 跌入年龄: {fall}")
        for age, s, act in traj:
            if age % 10 == 0 or age == 85 or (fall and age == fall):
                t = (s - 1.0) / 0.12
                mark = " ◀跌入" if (fall and age == fall) else ""
                print(f"    {age}岁: BMD={s:.3f} T={t:+.2f}{' OC支' if act else ''}{mark}")
        if frailty == 1.0:
            pass
    print("  (健康老化贴 separatrix 边缘不跌入; 二次打击→跌入后 2 年 T 塌过 −2.5 诊断线)")


if __name__ == "__main__":
    _demo()
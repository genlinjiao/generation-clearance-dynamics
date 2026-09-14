#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""NASH 非酒精性脂肪性肝炎机制层 — 第二打击相变 + 衰老时钟接通(第五条件)。

模式同构第五条件(bone→diabetes→plaque→ckd→nash), 四要素不变:
3 状态 ODE(A/B/R) + S 代数快变量 + 滞回相位开关 + 相位×干预矩阵 + ASR 时钟。

生物学骨架(两次打击学说 + 肝再生特性):
  状态: A 肝细胞稳态(抗氧化/线粒体功能; 肝=再生器官, 有补偿再生) /
        B 脂肪变负荷(甘油三酯蓄积, IR 驱动) /
        R 炎症氧化信号(脂质过氧化+Kupffer 活化; ALT/CK-18 外周读出) /
        S 肝脂分数%(MRI-PDFF 可测, 代数快变量)
  - **第二打击相变(核心临床语义)**: 脂肪变(第一击, 可逆) + 氧化应激
    炎症(第二击) → NASH。**肝脂分数不含 NASH 信息**——MRI-PDFF 相同
    的肝, 炎症构成可完全不同(与 IMT/易损性完全同构)。
  - 炎症自维持: 肝细胞损伤 → Kupffer/炎症招募 → 更多氧化应激。
  - 衰老连接: ag(SASP/线粒体 QC 衰退, NaturalOS 线粒体时钟 80yr) →
    R 输入↑ + 修复 A↓(抗氧化能力随龄下降)。

干预机制映射:
  减重≥10%        负荷 B↓↓(脂肪变可逆; NAFL 期可完全消退, Vilar-Gomez
                  2015 减重量-效应: ≥10% → NASH 缓解 90%)
  维生素 E         抗氧化 → R 清除↑(PIVENS: NASH 改善 43% vs 19%)
  resmetirom      R 清除↑↑ + 负荷↓(甲状腺受体β激动剂, 首个获批 NASH 药)
  运动            A↑(线粒体生物发生) + B↓

临床锚点: MRI-PDFF 正常<5% / PIVENS(vit E) / MAESTRO-NASH(resmetirom) /
Vilar-Gomez 2015(减重-缓解梯度) / ALT 正常上限 ~40 U/L。
"""
import bone_mechanistic as _bone
from bone_mechanistic import ag_from_age, calc_asr   # 共享 ASR 衰老时钟


class NASHMechanistic:
    """脂肪变→NASH 第二打击相变模型。时间单位: 年(肝脂慢变量)。"""

    def __init__(self, params=None, A0=1.0, B0=0.35, R0=0.25,
                 intervention=None, nash_active=None):
        p = {
            # 肝细胞稳态: 再生维持(肝=再生器官) − 氧化损伤(nash 相增强)
            "k_A0": 0.85, "d_A": 0.70, "k_inj": 0.45, "R_h": 2.0, "R50": 0.70,
            # 脂肪变负荷: IR 驱动蓄积(ag 放大) + 氧化输出清除
            "k_B0": 0.85, "d_B": 0.70, "B_max": 1.35,
            # 炎症氧化信号: 脂肪量饱和输入(×衰老) + 清除(抗氧化药加成)
            "alpha_R": 2.60, "B50": 0.65, "d_R": 2.40, "k_anti": 9.0,
            "vuln_src": 1.60,
            # 肝脂分数代数映射(%; 两点定标: 健康 B=.35,A=1→4.6;
            #  重度 B=1.15,A=.75→30.0)
            "s_base": 15.68, "s_kB": 25.5, "s_kA": 20.0,
            "s_lo": 4.0, "s_hi": 45.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # NASH 滞回开关: R>1.1(第二击跨阈)开启; R<0.7 关断(带内记忆=
        # 脂肪消退后炎症可残留——NASH 缓解滞后于脂肪消退的临床语义)
        self.R_ON, self.R_OFF = 1.10, 0.70
        if nash_active is None:
            nash_active = bool(R0 > self.R_ON)
        self.nash_active = bool(nash_active)

    def _s_of(self, A, B):
        """肝脂分数代数映射(%, 快变量; clamp 4-45)。"""
        p = self.p
        s = p["s_base"] + p["s_kB"] * B - p["s_kA"] * min(A, 1.1)
        return max(p["s_lo"], min(p["s_hi"], s))

    def _hill(self, R):
        r2 = R * R
        return r2 / (self.p["R50"] ** 2 + r2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 肝细胞稳态: 再生维持 − 氧化损伤(nash 相增强); 运动 → 抗氧化↑
        inj = p["k_inj"] * self._hill(R) * (1.6 if self.nash_active else 0.5)
        dA = (p["k_A0"] * self.intervention.get("regen_mult", 1.0)
              - A * (p["d_A"] + inj * self.intervention.get("vite_mult", 1.0)))
        # 脂肪变负荷: IR 蓄积(×衰老; 减重/运动 → 产出降) + 氧化输出
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 炎症氧化: 脂肪量饱和输入(×衰老) + NASH 自维持源 − 清除(抗氧化药)
        sat = R * R / (1.0 + R * R)
        src = p["vuln_src"] * sat * self.nash_active
        clearance = p["d_R"] + p["k_anti"] * self.intervention.get("anti_mult", 0.0)
        dR = p["alpha_R"] * (B / (B + p["B50"])) * ag + src - clearance * R
        return dA, dB, dR

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A, B)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if R > self.R_ON:
                self.nash_active = True     # 第二击跨阈: NASH 相开启
            elif R < self.R_OFF:
                self.nash_active = False    # 炎症回落: NASH 缓解
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            S = self._s_of(A, B)
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=12.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B


def alt_of(R, A):
    """ALT (U/L) 外周读出: 炎症↑/修复↓ → 肝酶↑。正常 <40。"""
    return round(min(200.0, 18.0 + 34.0 * max(R, 0.0) + 18.0 * max(1.0 - A, 0.0)), 0)


# 衰老标度扫描 → NASH 跳变(同构 bone ag 扫描)
def find_separatrix(ag_lo=1.0, ag_hi=3.72, n=12, B0=0.55, **kw):
    out = []
    for i in range(n):
        ag = ag_lo + (ag_hi - ag_lo) * i / (n - 1)
        m = NASHMechanistic(B0=B0, **kw)
        m.intervention["ag_mult"] = ag
        S_inf, R_inf, A_inf, B_inf = m.attractor()
        out.append((round(ag, 3), round(R_inf, 3), round(S_inf, 3)))
    return out


def hysteresis():
    """迟滞环: 负荷上行跨 R_ON → 减重下行被 NASH 记忆锁死(缓解滞后)。"""
    up, down = [], []
    b_grid = [0.35 + 0.1 * k for k in range(9)]
    R, act = 0.25, False
    for b in b_grid:
        m = NASHMechanistic(B0=b, R0=R, nash_active=act)
        m.intervention["ag_mult"] = 2.5   # 老年场景(跳变在此轴)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生场景
        _, R, _, _ = m.attractor(t_end=8.0)
        act = m.nash_active
        up.append((round(b, 2), round(R, 3), bool(act)))
    for b in reversed(b_grid):
        m = NASHMechanistic(B0=b, R0=R, nash_active=True)
        m.intervention["ag_mult"] = 2.5
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        _, R, _, _ = m.attractor(t_end=8.0)
        down.append((round(b, 2), round(R, 3), bool(m.nash_active)))
    return up, list(reversed(down))


def intervention_matrix(B0_nafld=0.55, B0_nash=0.85):
    """相位×干预效应矩阵(10 年肝脂分数终态 + 炎症相位)。

    核心验证: NAFL 相减重可完全消退; NASH 相减重后脂肪消退但炎症
    滞后(缓解滞后语义)——抗氧化/药物直击炎症轴才退 NASH。
    """
    IVS = {
        "none":       {},
        "减重10%":     {"k_B0_mult": 0.50},
        "维生素E":      {"anti_mult": 0.38},
        "resmetirom":  {"anti_mult": 0.45, "k_B0_mult": 0.80},
        "运动":         {"k_B0_mult": 0.80, "regen_mult": 1.25,
                        "anti_mult": 0.10},
    }
    rows = []
    for phase, B0, R0, v0 in (("单纯脂肪变(NAFL)", B0_nafld, 0.25, False),
                              ("脂肪性肝炎(NASH)", B0_nash, 1.35, True)):
        base_m = NASHMechanistic(B0=B0, R0=R0, nash_active=v0)
        base = base_m.attractor()[0]
        row = {"phase": phase, "B0": B0, "baseline": round(base, 3),
               "nash": base_m.nash_active, "effects": {}}
        for name, iv in IVS.items():
            m = NASHMechanistic(B0=B0, R0=R0, nash_active=v0, intervention=iv)
            S_inf, R_inf, A_inf, B_inf = m.attractor()
            row["effects"][name] = {
                "fat_inf": round(S_inf, 3),
                "delta": round(S_inf - base, 3),
                "still_nash": bool(m.nash_active),
                "R_inf": round(R_inf, 3),
                "alt": alt_of(R_inf, A_inf),
            }
        rows.append(row)
    return rows


def phase_advice(liver_fat_pct, age=None, alt=None):
    """相位判定 + 干预排序(机制层建议, 替代肝脂查表)。

    liver_fat_pct: MRI-PDFF/超声脂肪分数(%)。alt 可选(ALT U/L):
    **肝脂分数不含 NASH 信息**——相同脂肪量的肝炎症构成可不同,
    ALT/CK-18 是炎症读出。无 alt 时相位如实"未定"并建议加测
    ALT/CK-18/FIB-4(机制层产出下一步检查建议)。
    """
    ag = ag_from_age(age) if age else 1.0
    p = NASHMechanistic().p
    B0 = max(0.10, min(p["B_max"],
            (liver_fat_pct - p["s_base"] + p["s_kA"] * 1.0) / p["s_kB"]))
    if alt is not None:
        r0 = 0.25 + max(0.0, float(alt) - 30.0) / 30.0 * 1.3  # ALT→炎症读出
        v0 = bool(r0 > 1.10)
    else:
        r0, v0 = 0.25, False
    base_m = NASHMechanistic(B0=B0, R0=r0, nash_active=v0)
    base = base_m.attractor()[0]
    base_nash = base_m.nash_active
    IVS = {
        "减重10%":   {"k_B0_mult": 0.50},
        "维生素E":    {"anti_mult": 0.38},
        "resmetirom": {"anti_mult": 0.45, "k_B0_mult": 0.80},
        "运动":       {"k_B0_mult": 0.80, "regen_mult": 1.25, "anti_mult": 0.10},
    }
    measures = []
    for name, iv in IVS.items():
        m = NASHMechanistic(B0=B0, R0=r0, nash_active=v0, intervention=iv)
        S_inf, R_inf, A_inf, _ = m.attractor()
        if base_nash:
            verdict = ("脂肪消退但炎症滞后(需持续抗氧化干预)"
                       if m.nash_active else "NASH 缓解(炎症+脂肪双退)")
        else:
            verdict = ("预防性获益(防第二击)" if S_inf < base
                       else "中性")
        measures.append({"name": name, "fat_inf": round(S_inf, 3),
                         "delta": round(S_inf - base, 3),
                         "still_nash": bool(m.nash_active),
                         "alt": alt_of(R_inf, A_inf), "verdict": verdict})
    kd = {"phase": None, "headline": None}
    if alt is None:
        kd["phase"] = "相位未定(缺炎症读出)"
        kd["headline"] = ("肝脂分数不含 NASH 信息: 建议加测 ALT/CK-18/FIB-4 "
                          "以判定脂肪性肝炎相位与纤维化(机制层需要炎症读出)")
    elif base_nash:
        kd["phase"] = "脂肪性肝炎(NASH 相)"
        kd["headline"] = ("模型推断: NASH 相(脂肪+炎症)——减重可消退脂肪但"
                          "炎症滞后, 建议减重+抗氧化/药物联合(需医生评估)")
    else:
        kd["phase"] = "单纯脂肪变(NAFL 相)"
        kd["headline"] = "单纯脂肪变相: 减重可完全消退, 目标是防止第二击"
    return {"phase": kd["phase"], "B0": round(B0, 3),
            "baseline_fat": round(base, 3), "ag": round(ag, 3),
            "measures": measures, "headline": kd["headline"],
            "note": "机制层模型推断(相位依赖), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动 NASH 定量链: ag ← ASR, 逐年承接(同前四条件)。"""
    A, B, R, act = 1.0, 0.35, 0.25, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = NASHMechanistic(A0=A, B0=B, R0=R, nash_active=act,
                            intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = m.nash_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 2), alt_of(R, A), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) NASH 跳变(衰老标度 ag 扫描, B0=0.55) ==")
    for ag, R_inf, S_inf in find_separatrix():
        m = NASHMechanistic(B0=0.55)
        m.intervention["ag_mult"] = ag
        m.attractor()
        print(f"  ag={ag:.2f} -> R∞={R_inf:.3f} 肝脂={S_inf:.1f}%"
              f"{'  [NASH]' if m.nash_active else ''}")

    print("\n== 2) 迟滞(负荷上行 vs 减重下行) ==")
    up, down = hysteresis()
    for (b, r_up, au), (_, r_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(r_up - r_dn) > 0.3 else ""
        print(f"  B={b:.2f}: 上行 R={r_up:.3f}(nash={au}) / "
              f"下行 R={r_dn:.3f}(nash={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr 肝脂%) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] B0={row['B0']} 基线={row['baseline']}"
              f" nash={row['nash']}")
        for name, e in row["effects"].items():
            nash = " 仍NASH" if e["still_nash"] else " 缓解"
            print(f"    {name:<11} 肝脂∞={e['fat_inf']:.1f} Δ={e['delta']:+.1f}{nash}"
                  f"  ALT={e['alt']:.0f}")

    print("\n== 4) 衰老驱动 NASH 定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] NASH 相年龄: {fall}")
        for age, s, alt, act in traj:
            if age % 10 == 0 or (fall and age == fall):
                mark = " ◀NASH" if (fall and age == fall) else ""
                print(f"    {age}岁: 肝脂={s}% ALT={alt}{' NASH' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨/β/斑块/肾/肝五器官相变)")


if __name__ == "__main__":
    _demo()


# ============ 纤维化分期层: F0-F4 不可逆累积(独立慢轴) ============
# 纤维化与脂肪变/炎症不同轴: 脂肪可消退(减重), 纤维化只能延缓——
# 不可逆累积: F3 桥接纤维化 = 抗纤维化治疗窗口关闭点。
# 读出: FIB-4(年龄/AST/ALT/血小板, 无创纤维化评分)。
FIB_STAGES = [
    {"stage": "F0", "label": "无纤维化", "lo": 0.0},
    {"stage": "F1", "label": "门脉周纤维化", "lo": 0.25},
    {"stage": "F2", "label": "间隔纤维化", "lo": 0.45},
    {"stage": "F3", "label": "桥接纤维化", "lo": 0.65},
    {"stage": "F4", "label": "肝硬化", "lo": 0.85},
]


def fib_stage_of(fib):
    """纤维化程度 fib(0-1 归一) → F 分期。"""
    for st in reversed(FIB_STAGES):
        if fib >= st["lo"]:
            return st["stage"], st["label"]
    return "F0", "无纤维化"


class FibrosisModel:
    """纤维化累积模型: NASH 相(炎症持续)驱动累积, NAFL 相缓慢。

    纤维化不可逆: 治疗只能延缓不能逆转(与抗纤维化临床试验现实一致)。
    """

    def __init__(self, fib0=0.0, params=None, intervention=None):
        p = {
            "k_nash_fib": 0.045,   # NASH 相年累积速率
            "k_nafl_fib": 0.008,   # NAFL 相年累积速率(基线低速)
        }
        if params:
            p.update(params)
        self.p = p
        self.fib = fib0
        self.intervention = dict(intervention or {})

    def step(self, nash_active, dt_years=1.0):
        p = self.p
        rate = p["k_nash_fib"] if nash_active else p["k_nafl_fib"]
        if self.intervention.get("weight_loss"):
            rate *= 0.5                       # 减重: 进展减半
        self.fib = min(self.fib + rate * dt_years, 1.0)
        return self.fib


def fibrosis_trajectory(nash_phases):
    """NASH 相序列(每年 bool) → [(year, fib, stage)]。"""
    fm = FibrosisModel()
    out = []
    for yr, nash in enumerate(nash_phases, start=1):
        fm.step(nash, dt_years=1.0)
        st, label = fib_stage_of(fm.fib)
        out.append((yr, round(fm.fib, 3), st))
    return out


def phase_advice_fibrosis(fib4_score, age=55):
    """FIB-4 读出 → 纤维化相位判定 + 建议(无创纤维化评分)。"""
    if fib4_score < 1.3:
        phase = "低纤维化风险(FIB-4<1.3)"
        headline = "FIB-4 低风险: 显著纤维化概率低, 以减重/运动控脂肪变为主"
    elif fib4_score < 2.67:
        phase = "中度风险(FIB-4 1.3-2.67)"
        headline = ("FIB-4 中度: 建议加测肝脏弹性(VCTE)或转诊专科, "
                    "评估是否存在 F2+ 纤维化")
    else:
        phase = "高风险(FIB-4>2.67)"
        headline = ("FIB-4 高风险: 显著纤维化概率高——F3 桥接纤维化为"
                    "抗纤维化治疗窗口关闭点, 需专科评估(需医生处方)")
    return {"phase": phase, "fib4": fib4_score, "headline": headline,
            "note": "纤维化不可逆: F3 后治疗只能延缓不能逆转; "
                    "仅供参考, 请遵医嘱"}


def nash_fibrosis_aging_trajectory(start_age=40, end_age=90, frailty=1.0):
    """纤维化 aging_trajectory 接口(organ_timeline 标准格式)。

    NASH 相持续 → 纤维化年累积 0.045×frailty；返回
    ([(age, fib_pct, fib_flag)], fall_age)。
    fib_flag = fib≥0.45(F2 间隔纤维化) → True。
    fall_age = 首次 fib≥0.45 的年龄。
    """
    import math as _m
    # frailty → 累积速率放大(同 urate/osteoporosis 模式)
    rate_nash = 0.045 * frailty
    rate_nafl = 0.008 * frailty
    # 假设: frailty>1.2 → 55 岁起 NASH 相(代谢衰弱); 否则 65 岁起
    nash_start = 55 if frailty > 1.2 else 65
    traj = []
    fall_age = None
    fib = 0.0
    for age in range(start_age, end_age + 1):
        nash = age >= nash_start
        rate = rate_nash if nash else rate_nafl
        fib = min(fib + rate, 1.0)
        flag = fib >= 0.45
        traj.append((age, round(fib, 3), flag))
        if fall_age is None and flag:
            fall_age = age
    return traj, fall_age

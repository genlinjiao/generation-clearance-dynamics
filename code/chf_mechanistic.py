#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CHF 心衰机制层 — 重构螺旋正反馈 + 衰老时钟接通(第十条件泛化)。

模式同构 ckd(3 状态 ODE + 代数快变量 + 滞回 + 相位×干预矩阵 + ASR 时钟)。

生物学骨架(重构螺旋, Braunwald 心衰进展经典模型):
  状态: A 心肌收缩储备(EF 代理, 归一, ×65=EF%) / B 神经内分泌激活
        负荷(SNS/RAAS, NT-proBNP 外周读出) / R 重构损伤信号
        (容量超负荷+心肌纤维化)
  - **重构螺旋(CHF 特有)**: EF↓ → 心输出不足 → 神经内分泌代偿性激活↑
    → 容量/压力超负荷 → 心肌重构(纤维化/扩张) → EF↓↓。正环源=低 EF
    本身驱动激活(与 CKD 的"稀缺放大"同构: 越衰竭越加速)。
  - 失代偿滞回: EF<40 开启重构加速通道(decomp_active); EF>50 关断。
    **CHF 语义=不可逆但可延缓**(心肌重构不可逆, GDMT 延缓进展)——
    相变语义第三变体(同 CKD)。
  - 衰老连接: ag(SASP/血管老化) → 负荷 B↑ + 自然收缩储备丢失加速。

干预机制映射(PARADIGM-HF/DAPA-HF/GDMT 四支柱):
  ARNI(沙库巴曲缬沙坦)   神经内分泌负荷↓×0.65        [PARADIGM-HF]
  β阻滞剂                神经内分泌负荷↓×0.75
  SGLT2i(达格列净)       重构信号清除×2.0            [DAPA-HF]
  MRA(螺内酯)            重构清除×1.5 + 抗纤维化
  GDMT综合               负荷×0.50 + 重构清除×2.2

临床锚点: NT-proBNP 分期(<125 正常/125-300 可能/300-900 风险/>900 急性)
/ EF 分期(HFrEF≤40/HFmrEF 41-49/HFpEF≥50) / PARADIGM-HF(ARNI 死亡↓20%)
/ DAPA-HF(SGLT2i 复合终点↓26%)。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class CHFMechanistic:
    """重构螺旋模型。时间单位: 年(EF 慢变量)。"""

    def __init__(self, params=None, A0=0.90, B0=0.12, R0=0.25,
                 intervention=None, decomp_active=None):
        p = {
            # 心肌收缩储备(重构不可逆, A 单调下降): 自然老化丢失(×ag)
            # + 重构丢失(失代偿相位门控)
            "k_age": 0.004, "k_remodel": 0.28, "R_h": 1.8, "R50": 1.10,
            "k_remodel_low": 0.02,
            # 神经内分泌负荷: 低EF驱动输入(正环核) + 药物抑制清除
            "k_B0": 0.95, "d_B": 12.0, "B_max": 1.60,
            # 重构信号: 负荷驱动输入 + 自维持(失代偿门控) + 清除(SGLT2i/MRA)
            "alpha_R": 1.60, "d_R": 1.90, "k_anti": 6.0,
            "ef_scale": 65.0,   # EF% = A × 65 (正常 55-70)
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 失代偿滞回: EF<40 开启重构加速; EF>50 关断(HFrEF 边界)
        self.EF_ON, self.EF_OFF = 40.0, 50.0
        if decomp_active is None:
            decomp_active = bool(self._ef_of(A0) < self.EF_ON)
        self.decomp_active = bool(decomp_active)

    def _ef_of(self, A):
        """EF% 代数映射: 收缩储备 × 65。"""
        return max(10.0, min(75.0, A * self.p["ef_scale"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 收缩储备(重构不可逆, 单调下降): 自然老化 + 重构丢失
        #   (失代偿相位门控; GDMT → remodel_mult↓=延缓)
        hill = self._hill(R)
        remodel = ((p["k_remodel_low"] + p["k_remodel"] * self.decomp_active)
                   * hill * self.intervention.get("remodel_mult", 1.0))
        dA = -(p["k_age"] * ag + remodel) * A
        # 神经内分泌负荷(核心正环): 低 EF 驱动激活(A 越低激活越强)
        #   − 药物抑制(ARNI/β阻滞剂)
        low_ef_drive = 1.0 + 0.75 / max(A, 0.10)
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * low_ef_drive * (1.0 - B / p["B_max"]) \
             - p["d_B"] * B
        # 重构信号: 负荷驱动 + 自维持(失代偿门控) − 清除(SGLT2i/MRA)
        clearance = p["d_R"] + p["k_anti"] * self.intervention.get("anti_mult", 0.0)
        dR = p["alpha_R"] * (B / (B + 0.55)) * ag \
             + (0.50 * (R * R / (1.0 + R * R)) * self.decomp_active) \
             - clearance * R
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        EF = self._ef_of(A)
        traj = [(0.0, A, B, EF, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            EF = self._ef_of(A)
            if EF < self.EF_ON:
                self.decomp_active = True    # HFrEF: 重构加速通道开启
            elif EF > self.EF_OFF:
                self.decomp_active = False   # 回 HFmrEF 上: 脱离加速通道
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 2), A, B, EF, R))
        return traj

    def attractor(self, t_end=8.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, EF, R = tr[-1]
        return EF, R, A, B


def ntb_of(B, R=None):
    """NT-proBNP 外周读出 (pg/mL): 神经内分泌 B + 室壁应力 R 联合。

    BNP 由心室壁应力释放——急性期 B 主导(时-天级), 慢性重构期 R 贡献
    (蛋白尿式的慢读出)。125/300/900 = 临床分期阈。"""
    v = 25.0 + 400.0 * max(B, 0.0)
    if R is not None:
        v += 360.0 * max(R, 0.0)
    return round(v, 0)


def find_separatrix(A_lo=0.15, A_hi=0.90, n=17, ag=2.5, years=5.0, **kw):
    """衰竭深度扫描: EF 起点越低 → 神经内分泌激活越强 → 重构斜率越陡。

    返回 [(ef_start, ef_end, slope_per_year), ...]——斜率陡增处即
    "重构加速通道"入口(CHF 相变的临床操作化: 斜率而非单点)。
    """
    out = []
    for i in range(n):
        A0 = A_lo + (A_hi - A_lo) * i / (n - 1)
        m = CHFMechanistic(A0=A0, B0=0.55, **kw)
        m.intervention["ag_mult"] = ag
        m.EF_ON = -1.0           # 扫描: 强制开启重构通道(测斜率响应)
        m.decomp_active = True
        tr = m.simulate(t_end=years, dt=0.05)
        e0, e1 = tr[0][3], tr[-1][3]
        out.append((round(A0 * 65, 1), round(e1, 1),
                    round((e1 - e0) / years, 2)))
    return out


def hysteresis():
    """迟滞环: 负荷上行跌入失代偿相 → 缓解下行被重构记忆锁死。"""
    up, down = [], []
    b_grid = [0.12 + 0.09 * k for k in range(9)]
    EF, act = 65.0, False
    for b in b_grid:                          # 负荷上行
        m = CHFMechanistic(A0=max(EF, 10.0) / 65.0, B0=b, decomp_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生场景
        EF, _, _, _ = m.attractor()
        act = m.decomp_active
        up.append((round(b, 2), round(EF, 2), bool(act)))
    for b in reversed(b_grid):                # 缓解下行(重构记忆)
        m = CHFMechanistic(A0=max(EF, 10.0) / 65.0, B0=b, decomp_active=True)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        EF, _, _, _ = m.attractor()
        down.append((round(b, 2), round(EF, 2), bool(m.decomp_active)))
    return up, list(reversed(down))


def intervention_matrix(A0_stable=0.80, A0_fail=0.50):
    """相位×干预效应矩阵(10 年 EF 终态): 代偿期 vs 重构加速期。

    CHF 语义变体: 不可逆但可延缓——失代偿相干预不能"逆转"回正常,
    但能显著减缓重构速度(GDMT=临床获益)。
    """
    IVS = {
        "none":    {},
        "ARNI":    {"k_B0_mult": 0.65},                    # PARADIGM-HF
        "β阻滞剂":  {"k_B0_mult": 0.75},
        "SGLT2i":  {"anti_mult": 0.50 * 6.0 / 6.0 * 0.35},  # DAPA-HF
        "MRA":     {"anti_mult": 0.25},
        "GDMT综合": {"k_B0_mult": 0.50, "anti_mult": 0.37},
    }
    rows = []
    for phase, A0 in (("代偿期(EF>50)", A0_stable), ("重构加速期(EF<40)", A0_fail)):
        base_m = CHFMechanistic(A0=A0, B0=0.55)
        base_m.intervention["ag_mult"] = 2.5
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "baseline_10yr": round(base, 2),
               "decomp": base_m.decomp_active, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = 2.5
            m = CHFMechanistic(A0=A0, B0=0.55, intervention=iv)
            EF_inf, R_inf, _, B_inf = m.attractor()
            slope = (EF_inf - A0 * 65) / 10.0
            # 代偿相获益操作化: 延缓穿越 EF<40 的年数(30 年窗)
            tr = m.simulate(t_end=30.0, dt=0.1)
            cross_yr = next((t for t, _, _, ef, _ in tr if ef < 40.0), None)
            row["effects"][name] = {
                "EF_inf": round(EF_inf, 2),
                "slope": round(slope, 2),
                "still_decomp": bool(m.decomp_active),
                "ntb": ntb_of(B_inf, R_inf),
                "cross_yr": (round(cross_yr, 1) if cross_yr is not None
                             else ">30"),
            }
        rows.append(row)
    return rows


def phase_advice(ntb, age=None, ef=None):
    """NT-proBNP 相期判定 + 干预排序(机制层建议, 替代指南查表)。

    ntb: NT-proBNP 测量值 (pg/mL)。ef 可选(EF%): **NT-proBNP 不含
    收缩功能信息**——失代偿相由 EF 判定, NT-proBNP 是神经内分泌激活
    的外周读出。无 ef 时相位如实"未定"并建议做超声心动(机制层产出
    下一步检查建议)。
    """
    ag = ag_from_age(age) if age else 1.0
    if ef is not None:
        A0 = max(0.15, min(1.1, float(ef) / 65.0))
        d0 = bool(A0 * 65 < 40.0)
    else:
        A0, d0 = 0.80, False
    B0 = max(0.02, (float(ntb) - 25.0) / 400.0)          # NTB→B 读出
    base_m = CHFMechanistic(A0=A0, B0=min(B0, 1.5), decomp_active=d0)
    base = base_m.attractor()[0]
    base_dec = base_m.decomp_active
    IVS = {
        "ARNI":     {"k_B0_mult": 0.65},
        "β阻滞剂":   {"k_B0_mult": 0.75},
        "SGLT2i":   {"anti_mult": 0.35},
        "MRA":      {"anti_mult": 0.25},
        "GDMT综合":  {"k_B0_mult": 0.50, "anti_mult": 0.37},
    }
    measures = []
    for name, iv in IVS.items():
        m = CHFMechanistic(A0=A0, B0=min(B0, 1.5), decomp_active=d0,
                           intervention=iv)
        EF_inf, R_inf, _, B_inf = m.attractor()
        slope = (EF_inf - A0 * 65) / 10.0
        if slope > -0.3:
            verdict = "延缓显著(重构放缓, 接近稳定)"
        elif slope > -1.0:
            verdict = "延缓(重构速度下降)"
        else:
            verdict = "延缓不足(仍加速重构)"
        measures.append({"name": name, "EF_inf": round(EF_inf, 2),
                         "slope": round(slope, 2),
                         "still_decomp": bool(m.decomp_active),
                         "ntb": ntb_of(B_inf, R_inf), "verdict": verdict})
    ntb_stage = ("急性" if ntb > 900 else "风险" if ntb > 300 else
                 "可能" if ntb > 125 else "正常")
    if ef is None and ntb > 125:
        headline = ("NT-proBNP 不含收缩功能信息: 建议做超声心动(EF) "
                    "以判定失代偿相(机制层需要读出)")
    elif base_dec:
        headline = (f"重构加速相(NT-proBNP {ntb_stage}): 心肌重构不可逆但可延缓——"
                    "GDMT 四支柱显著放缓重构(需医生评估)")
    else:
        headline = f"代偿相(NT-proBNP {ntb_stage}): 干预目标是延缓进入重构通道"
    phase = ("重构加速相(EF<40)" if base_dec else
             "代偿相(EF≥50)" if ef is not None else "相位未定(缺 EF)")
    return {"phase": phase, "ntb_stage": ntb_stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(不可逆但可延缓), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动心衰定量链: ag ← ASR, 逐年承接(同前九条件)。"""
    A, B, R, act = 0.95, 0.10, 0.20, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = CHFMechanistic(A0=A, B0=B, R0=R, decomp_active=act,
                           intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        EF, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = m.decomp_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(EF, 1), round(ntb_of(B), 0), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) 重构加速通道(EF 分期斜率扫描, ag=2.5, 5yr) ==")
    prev = None
    for ef0, ef1, slope in find_separatrix():
        mark = ""
        if prev is not None and slope < prev - 0.8:
            mark = "   <-- 进入加速通道"
        print(f"  EF起点={ef0:.0f}% -> 5yr={ef1:.1f}% 斜率={slope:+.2f}/yr{mark}")
        prev = slope

    print("\n== 2) 迟滞(负荷上行 vs 缓解下行) ==")
    up, down = hysteresis()
    for (b, e_up, au), (_, e_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(e_up - e_dn) > 3 else ""
        print(f"  B={b:.2f}: 上行 EF={e_up:.1f}%(dec={au}) / "
              f"下行 EF={e_dn:.1f}%(dec={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr EF) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] A0={row['A0']} 基线={row['baseline_10yr']}"
              f" dec={row['decomp']}")
        for name, e in row["effects"].items():
            print(f"    {name:<8} EF∞={e['EF_inf']:.1f}% 斜率={e['slope']:+.2f}/yr"
                  f"  NT-proBNP={e['ntb']:.0f} 穿越EF40={e['cross_yr']}yr")

    print("\n== 4) 衰老驱动心衰定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 进入重构通道年龄: {fall}")
        for age, ef, ntb, act in traj:
            if age % 10 == 0 or (fall and age == fall):
                mark = " ◀EF<40" if (fall and age == fall) else ""
                print(f"    {age}岁: EF={ef}% NT-proBNP={ntb}{' 失代偿' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨/β细胞/斑块/肾/肝/心六器官相变)")


if __name__ == "__main__":
    _demo()

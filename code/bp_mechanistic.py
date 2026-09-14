#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""高血压机制层 — 血管重构正环 + 顺应性丧失(第十二条件泛化)。

模式同构 chf(3 状态 ODE + 代数快变量 + 滞回 + 相位x干预矩阵 + ASR 时钟)。

生物学骨架(血管重构正环, arterial stiffening 经典模型):
  状态: A 血管顺应性(弹性纤维占比, 归一) / B 升压驱动负荷
        (RAAS/交感/容量) / R 重构信号(壁平滑肌增生/胶原沉积)
  - 血压代数快变量: SBP = 104 + (1-A)*60 + B*30 —— A(顺应性) 直接
    进入 SBP(缓冲丧失即升压), 这是**正环核**: 压力↑ -> 重构 -> A↓ ->
    缓冲↓ -> 压力↑↑。与 chf(低EF驱动激活)/copd(酶负荷)不同, 高血压
    正环由读出量本身闭环。
  - 僵化滞回: SBP>150 开启重构加速; SBP<130 关断。语义变体: 顺应性
    丧失**不可逆**(弹性纤维无再生)——k_homeo=0 同 CHF/CKD/COPD。
  - 衰老连接: ag -> 弹性纤维自然丢失 + RAAS 活性随龄上升。

干预机制映射(SPRINT/ALLHAT):
  ACEI/ARB(RAAS 抑制)   升压负荷x0.65              [ALLHAT]
  CCB(地平类)           重构延缓(血管平滑肌松弛) destr x0.70
  利尿剂(噻嗪类)         容量负荷x0.75
  限盐+运动+减重         升压负荷x0.70(生活方式, 无处方)
  强化综合(SPRINT)       负荷x0.55 + 重构延缓x0.60  [SPRINT]

临床锚点: SBP 分期(正常<120/升高 120-129/1 级 130-139/2 级 140-159/
3 级>=160) / SPRINT(强化降压 <120 复合终点-25%) / 动脉僵化不可逆 /
PWV(脉搏波速度)>=10 m/s = 僵化读出(机制层建议加测)。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class BPMechanistic:
    """血管重构正环模型。时间单位: 年(SBP 慢变量)。"""

    def __init__(self, params=None, A0=0.93, B0=0.15, R0=0.15,
                 intervention=None, stiff_active=None):
        p = {
            # 顺应性(弹性纤维无再生, A 单调下降): 自然老化 + 重构僵化
            # (压力门控)
            "k_age": 0.005, "k_stiff": 0.045, "R50": 0.95,
            # 升压驱动负荷: RAAS/交感/容量输入(随龄放大) + 药物清除
            "k_B0": 1.60, "d_B": 3.0, "B_max": 1.60,
            # 重构信号: 压力驱动(SBP 正环核) + 清除
            "alpha_R": 0.85, "d_R": 2.2, "k_anti": 4.0,
            "sbp0": 104.0, "sbp_a": 60.0, "sbp_b": 30.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 僵化滞回: SBP>150 开启重构加速; SBP<130 关断
        self.SBP_ON, self.SBP_OFF = 150.0, 130.0
        if stiff_active is None:
            stiff_active = bool(self._sbp_of(A0, B0) > self.SBP_ON)
        self.stiff_active = bool(stiff_active)

    def _sbp_of(self, A, B):
        """SBP 代数映射: 顺应性丧失 + 升压负荷共同决定(正环核)。"""
        p = self.p
        return p["sbp0"] + (1.0 - A) * p["sbp_a"] + B * p["sbp_b"]

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 顺应性(不可逆, 单调下降): 自然老化 + 压力驱动僵化(门控;
        # CCB/强化降压 -> stiff_mult↓=延缓)
        stiff = (p["k_stiff"] * self._hill(R)
                 * self.intervention.get("stiff_mult", 1.0)
                 * self.stiff_active)
        dA = -(p["k_age"] * ag + stiff) * A
        # 升压负荷: RAAS/交感/容量输入(随龄放大; 药物/限盐 -> k_B0_mult↓)
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 重构信号: 压力驱动(读出闭环正环核) - 清除
        sbp = self._sbp_of(A, B)
        drive = max(0.0, (sbp - 118.0) / 60.0)
        dR = p["alpha_R"] * drive * ag - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        SBP = self._sbp_of(A, B)
        traj = [(0.0, A, B, SBP, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            SBP = self._sbp_of(A, B)
            if SBP > self.SBP_ON:
                self.stiff_active = True    # 重构加速通道开启
            elif SBP < self.SBP_OFF:
                self.stiff_active = False   # 强化降压达标: 脱离加速通道
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 2), A, B, SBP, R))
        return traj

    def attractor(self, t_end=8.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, SBP, R = tr[-1]
        return SBP, R, A, B


def find_separatrix(A_lo=0.25, A_hi=0.92, n=17, ag=2.5, years=5.0, **kw):
    """顺应性深度扫描: A 越低 -> SBP 越高 -> 僵化正环越强。"""
    out = []
    for i in range(n):
        A0 = A_lo + (A_hi - A_lo) * i / (n - 1)
        m = BPMechanistic(A0=A0, B0=0.55, **kw)
        m.intervention["ag_mult"] = ag
        m.SBP_ON = -1.0          # 扫描: 强制开启僵化通道(测斜率响应)
        m.stiff_active = True
        tr = m.simulate(t_end=years, dt=0.05)
        s0, s1 = tr[0][3], tr[-1][3]
        out.append((round(A0 * 100, 1), round(s1, 1),
                    round((s1 - s0) / years, 2)))
    return out


def hysteresis():
    """僵化滞回: 负荷上行 SBP>150 -> 强化降压下行 <130 才脱离。"""
    up, down = [], []
    b_grid = [0.20 + 0.125 * k for k in range(9)]
    A = 0.72
    for b in b_grid:                          # 上行
        m = BPMechanistic(A0=A, B0=b)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生
        SBP, _, _, _ = m.attractor()
        act = SBP > m.SBP_ON
        up.append((round(b, 2), round(SBP, 1), bool(act)))
    for b in reversed(b_grid):                # 下行
        m = BPMechanistic(A0=A, B0=b)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        SBP, _, _, _ = m.attractor()
        down.append((round(b, 2), round(SBP, 1), bool(SBP > m.SBP_OFF)))
    return up, list(reversed(down))


def intervention_matrix(A0_stable=0.75, A0_fail=0.50):
    """相位x干预效应矩阵(10 年 SBP 终态): 正常高值 vs 已高血压。"""
    IVS = {
        "none":      {},
        "ACEI/ARB":  {"k_B0_mult": 0.65},                  # ALLHAT
        "CCB":       {"k_B0_mult": 0.85, "stiff_mult": 0.70},
        "利尿剂":     {"k_B0_mult": 0.75},
        "限盐+运动":   {"k_B0_mult": 0.70},
        "强化综合":    {"k_B0_mult": 0.55, "stiff_mult": 0.60},  # SPRINT
    }
    rows = []
    for phase, A0 in (("正常高值(A=0.75)", A0_stable),
                      ("已高血压(A=0.50)", A0_fail)):
        base_m = BPMechanistic(A0=A0, B0=0.55)
        base_m.intervention["ag_mult"] = 2.5
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "baseline_10yr": round(base, 1),
               "stiff": base_m.stiff_active, "effects": {}}
        none_inf = None
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = 2.5
            m = BPMechanistic(A0=A0, B0=0.55, intervention=iv)
            SBP_inf, R_inf, _, _ = m.attractor()
            if name == "none":
                none_inf = SBP_inf
            row["effects"][name] = {
                "SBP_inf": round(SBP_inf, 1),
                "delta_vs_none": round(SBP_inf - none_inf, 1)
                                 if none_inf is not None else 0.0,
                "still_stiff": bool(m.stiff_active),
            }
        rows.append(row)
    return rows


def phase_advice(sbp, age=None, pwv=None):
    """SBP 相期判定 + 干预排序(机制层建议, 替代指南查表)。

    sbp: 收缩压 mmHg。pwv 可选(脉搏波速度 m/s): **SBP 不含顺应性
    信息**——重构相由血管僵硬度判定, PWV 是其直接读出。无 pwv 时
    A 按健康随龄默认, 相位如实标注"顺应性未测"并建议加测 PWV。
    """
    ag = ag_from_age(age) if age else 1.0
    if pwv is not None:
        A0 = max(0.20, min(0.95, 1.05 - float(pwv) / 24.0))
    else:
        # 健康随龄默认: A 随 ag 缓降(未测时的诚实近似)
        A0 = max(0.50, 0.93 - 0.06 * max(0.0, ag - 1.0))
    B0 = max(0.0, (float(sbp) - 104.0 - (1.0 - A0) * 60.0) / 30.0)
    base_m = BPMechanistic(A0=A0, B0=min(B0, 1.5))
    base = base_m.attractor()[0]
    IVS = {
        "ACEI/ARB":  {"k_B0_mult": 0.65},
        "CCB":       {"k_B0_mult": 0.85, "stiff_mult": 0.70},
        "利尿剂":     {"k_B0_mult": 0.75},
        "限盐+运动":   {"k_B0_mult": 0.70},
        "强化综合":    {"k_B0_mult": 0.55, "stiff_mult": 0.60},
    }
    none_m = BPMechanistic(A0=A0, B0=min(B0, 1.5))
    none_inf = none_m.attractor()[0]   # 无干预基准(自然史)
    measures = []
    for name, iv in IVS.items():
        m = BPMechanistic(A0=A0, B0=min(B0, 1.5), intervention=iv)
        SBP_inf, _, _, _ = m.attractor()
        if name == "none":
            none_inf = SBP_inf
        measures.append({"name": name, "SBP_inf": round(SBP_inf, 1),
                         "still_stiff": bool(m.stiff_active),
                         "_inf": SBP_inf})
    for me in measures:
        d = me["_inf"] - none_inf
        if d < -6:
            me["verdict"] = "显著降压(接近 SPRINT 目标)"
        elif d < -3:
            me["verdict"] = "降压(负荷下降)"
        else:
            me["verdict"] = "降压作用有限"
        me["delta_vs_none"] = round(d, 1)
        del me["_inf"]
    stage = ("3 级" if sbp >= 160 else "2 级" if sbp >= 140 else
             "1 级" if sbp >= 130 else "升高" if sbp >= 120 else "正常")
    # 相期判定基于当前测量态(SBP>150 即在重构带), 干预臂另看脱离可能
    base_stiff0 = bool(float(sbp) > 150.0) or base_m.stiff_active
    if base_stiff0:
        headline = (f"重构加速相(SBP {stage}): 血管僵化不可逆但可延缓——"
                    "强化降压关闭正环(需医生评估)")
    else:
        headline = f"血压 {stage}: 干预目标是防止进入僵化正环"
    if pwv is None and sbp >= 130:
        headline += "; 建议加测 PWV(脉搏波速度)以判定顺应性"
    phase = (f"重构加速相({stage})" if base_stiff0
             else f"代偿相({stage})")
    return {"phase": phase, "sbp_stage": stage, "A0": round(A0, 3),
            "pwv_measured": pwv is not None,
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(僵化不可逆但可延缓), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动高血压定量链: ag <- ASR, 逐年承接(同前十一条件)。"""
    A, B, R, act = 0.93, 0.10, 0.10, False
    hyper_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = BPMechanistic(A0=A, B0=B, R0=R, stiff_active=act,
                          intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        SBP, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = m.stiff_active
        if hyper_age is None and act:
            hyper_age = age
        out.append((age, round(SBP, 0), act))
        age += 1
    return out, hyper_age


def _demo():
    print("== 1) 僵化正环通道(顺应性斜率扫描, ag=2.5, 5yr) ==")
    prev = None
    for a0, s1, slope in find_separatrix():
        mark = ""
        if prev is not None and slope > prev + 0.5:
            mark = "   <-- 进入正环"
        print(f"  A起点={a0:.0f} -> SBP5yr={s1:.1f} 斜率={slope:+.2f}/yr{mark}")
        prev = slope

    print("\n== 2) 僵化滞回(负荷上行 vs 强化降压下行) ==")
    up, down = hysteresis()
    for (b, s_up, au), (_, s_dn, ad) in zip(up, down):
        gap = "  <== 滞回" if au != ad else ""
        print(f"  B={b:.2f}: 上行 SBP={s_up:.0f}(stiff={au}) / "
              f"下行 SBP={s_dn:.0f}(stiff={ad}){gap}")

    print("\n== 3) 相位x干预效应矩阵 (10yr SBP, ag=2.5) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线={row['baseline_10yr']} stiff={row['stiff']}")
        for name, e in row["effects"].items():
            print(f"    {name:<8} SBPinf={e['SBP_inf']:.0f} "
                  f"Δvs={e['delta_vs_none']:+.0f} 仍僵化={e['still_stiff']}")

    print("\n== 4) 衰老驱动定量链 (ag <- ASR, 40->90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.30, "代谢衰弱x1.30")):
        traj, hp = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 进入重构通道年龄: {hp}")
        for age, sbp, act in traj:
            if age % 10 == 0 or (hp and age == hp):
                mark = " <-SBP>150" if (hp and age == hp) else ""
                print(f"    {age}岁: SBP={sbp:.0f}{' 重构' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动十二器官相变)")


if __name__ == "__main__":
    _demo()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""COPD 慢阻肺机制层 — 急性加重级联 + 频繁加重者表型(第十一条件泛化)。

模式同构 chf(3 状态 ODE + 代数快变量 + 滞回 + 相位×干预矩阵 + ASR 时钟)。

生物学骨架(加重级联, Fletcher-Peto 改良 + 频繁加重者表型):
  状态: A 肺实质弹性储备(FEV1% 代理, 归一, x95=FEV1%预测) /
        B 蛋白酶负荷(中性粒细胞弹性蛋白酶/MMP, 烟雾驱动) /
        R 加重-炎症信号(气道炎症放大环)
  - 加重级联(COPD 特有): 每次急性加重 -> 炎症放大 -> 组织破坏加速 ->
    FEV1 下降加速 -> 更易加重。频繁加重者表型(年加重>=2)一旦建立
    便自我维持(表型滞回)——相变语义第二变体(同 sarcopenia 合成抵抗)。
  - 语义变体: 不可逆且戒烟是唯一改变病程的干预(肺实质无再生)——
    k_homeo=0 同 CHF/CKD; 但戒烟可关闭酶负荷源头(下游不可逆上游可断)。
  - 衰老连接: ag -> 蛋白酶负荷上升 + 自然弹性丢失加速。

干预机制映射(Lung Health Study/UPLIFT/FLAME):
  戒烟            酶负荷源头x0.35(唯一改变病程)     [Lung Health Study]
  LAMA/LABA       加重信号清除x1.8(延缓+减加重)     [UPLIFT]
  ICS(嗜酸粒高)    加重信号清除x1.5
  疫苗+防呼吸道感染  加重信号清除x1.3
  肺康复           症状改善(不改变结构进程, 同 OA NSAID 模式)

临床锚点: GOLD 分期(G1>=80/G2 50-79/G3 30-49/G4<30) /
吸烟者自然 -1.2~-1.6 FEV1%/yr(Lung Health Study) / 戒烟后降至 ~-0.3 /
频繁加重者表型(>=2 次/yr) FEV1 下降加速 ~2 倍 / 加重后不完全恢复累积。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class COPDMechanistic:
    """加重级联模型。时间单位: 年(FEV1 慢变量)。"""

    def __init__(self, params=None, A0=0.90, B0=0.30, R0=0.22,
                 intervention=None, exacer_active=None):
        p = {
            # 肺实质弹性储备(无再生, A 单调下降): 自然老化 + 酶解破坏 +
            # 加重级联(表型门控)
            "k_age": 0.0022, "k_destr": 0.13, "B50": 0.85,
            "k_exacer": 0.035,
            # 蛋白酶负荷: 烟雾/老化输入(戒烟断源) + 清除(中速, 周-月级)
            "k_B0": 0.80, "d_B": 4.0, "B_max": 1.50,
            # 加重-炎症信号: 酶负荷驱动 + 自维持(频繁加重者门控) + 清除
            "alpha_R": 1.45, "d_R": 2.6, "k_anti": 5.0,
            "fev_scale": 95.0,   # FEV1%预测 = A x 95
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 频繁加重者表型滞回: 年加重>=2(R>=0.486) 开启级联; <1(R<=0.2) 关断
        self.R_ON, self.R_OFF = 0.50, 0.25
        if exacer_active is None:
            exacer_active = bool(R0 >= self.R_ON)
        self.exacer_active = bool(exacer_active)

    def _fev_of(self, A):
        """FEV1%预测 代数映射: 弹性储备 x 95。"""
        return max(8.0, min(110.0, A * self.p["fev_scale"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 弹性储备(不可逆, 单调下降): 自然老化 + 酶解 + 加重级联(门控;
        # 支扩/ICS -> destr_mult↓=延缓)
        destr = (p["k_destr"] * self._hillB(B)
                 * self.intervention.get("destr_mult", 1.0)
                 + p["k_exacer"] * R * self.exacer_active
                 * self.intervention.get("exacer_mult", 1.0))
        dA = -(p["k_age"] * ag + destr) * A
        # 蛋白酶负荷: 烟雾/老化输入(戒烟 -> k_B0_mult↓断源) - 清除
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 加重-炎症信号: 酶负荷驱动 + 自维持(表型门控) - 清除(支扩/疫苗)
        clearance = p["d_R"] + p["k_anti"] * self.intervention.get("anti_mult", 0.0)
        dR = p["alpha_R"] * (B / (B + 0.50)) * ag \
             + (0.55 * (R * R / (1.0 + R * R)) * self.exacer_active) \
             - clearance * R
        return dA, dB, dR

    def _hillB(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        FEV = self._fev_of(A)
        traj = [(0.0, A, B, FEV, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            FEV = self._fev_of(A)
            if R >= self.R_ON:
                self.exacer_active = True    # 频繁加重者表型建立
            elif R <= self.R_OFF:
                self.exacer_active = False   # 加重频率降到 <1/yr: 脱离表型
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 2), A, B, FEV, R))
        return traj

    def attractor(self, t_end=8.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, FEV, R = tr[-1]
        return FEV, R, A, B


def exacer_of(R):
    """年急性加重次数读出: R <-> >=2/yr 表型阈(临床 GOLD 组别依据)。

    定标: 吸烟平衡 R~0.62 -> 2.5 次/yr; 戒烟后 R~0.33 -> 1.2 次/yr
    (戒烟降低加重频率但不归零, 符合 GOLD E 语义)。"""
    return round(max(0.0, 4.4 * max(R, 0.0) - 0.2), 1)


def find_separatrix(A_lo=0.20, A_hi=0.95, n=17, ag=2.5, years=5.0, **kw):
    """储备深度扫描: FEV1 起点越低 -> 加重信号越强 -> 下降斜率越陡。"""
    out = []
    for i in range(n):
        A0 = A_lo + (A_hi - A_lo) * i / (n - 1)
        m = COPDMechanistic(A0=A0, B0=0.40, **kw)
        m.intervention["ag_mult"] = ag
        m.R_ON = -1.0            # 扫描: 强制开启加重级联(测斜率响应)
        m.exacer_active = True
        tr = m.simulate(t_end=years, dt=0.05)
        f0, f1 = tr[0][3], tr[-1][3]
        out.append((round(A0 * 95, 1), round(f1, 1),
                    round((f1 - f0) / years, 2)))
    return out


def hysteresis():
    """表型滞回: 炎症上行建立频繁加重者表型 -> 下行被表型记忆锁死。"""
    up, down = [], []
    b_grid = [0.30 + 0.09 * k for k in range(8)]
    FEV, act = 85.0, False
    for b in b_grid:                          # 上行
        m = COPDMechanistic(A0=max(FEV, 8.0) / 95.0, B0=b, R0=0.05,
                            exacer_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生: R 随 B 平衡
        FEV, R_inf, _, _ = m.attractor()
        act = R_inf >= m.R_ON
        up.append((round(b, 2), round(FEV, 2), bool(act)))
    for b in reversed(b_grid):                # 下行(表型记忆: 从频繁态出发)
        m = COPDMechanistic(A0=max(FEV, 8.0) / 95.0, B0=b, R0=0.55,
                            exacer_active=True)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        FEV, R_inf, _, _ = m.attractor()
        down.append((round(b, 2), round(FEV, 2), bool(R_inf >= m.R_OFF)))
    return up, list(reversed(down))


def intervention_matrix(A0_stable=0.85, A0_fail=0.45, smoke=True):
    """相位x干预效应矩阵(10 年 FEV1 终态): GOLD2 早期 vs GOLD3 频繁加重。"""
    IVS = {
        "none":      {},
        "戒烟":       {"k_B0_mult": 0.35},                    # Lung Health
        "LAMA/LABA": {"anti_mult": 0.36, "exacer_mult": 0.75},   # UPLIFT
        "ICS":       {"anti_mult": 0.30},
        "疫苗+防感染": {"anti_mult": 0.26},
        "综合戒烟+支扩": {"k_B0_mult": 0.35, "anti_mult": 0.36,
                        "exacer_mult": 0.75},
    }
    quit_state = {} if smoke else {"k_B0_mult": 0.35}   # 已戒烟断源
    if not smoke:
        IVS.pop("戒烟")
    rows = []
    for phase, A0 in (("GOLD2 早期", A0_stable),
                      ("GOLD3 频繁加重", A0_fail)):
        base_m = COPDMechanistic(A0=A0, B0=0.40 if smoke else 0.16,
                                 intervention=dict(quit_state))
        base_m.intervention["ag_mult"] = 2.5
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "baseline_10yr": round(base, 2),
               "exacer_phenotype": base_m.exacer_active, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(quit_state)
            iv.update(IVS[name]); iv["ag_mult"] = 2.5
            m = COPDMechanistic(A0=A0, B0=0.40 if smoke else 0.16,
                                intervention=iv)
            FEV_inf, R_inf, _, B_inf = m.attractor()
            slope = (FEV_inf - A0 * 95) / 10.0
            row["effects"][name] = {
                "FEV1_inf": round(FEV_inf, 1),
                "slope": round(slope, 2),
                "exacer_per_yr": exacer_of(R_inf),
                "still_frequent": bool(m.exacer_active),
            }
        rows.append(row)
    return rows


def phase_advice(fev1_pct, age=None, exacer_per_yr=None, smoking=None):
    """GOLD 相期判定 + 干预排序(机制层建议, 替代指南查表)。

    fev1_pct: FEV1 占预测值 %。exacer_per_yr 可选(年加重次数):
    FEV1 不含加重频率信息——频繁加重者表型由加重史判定, 是 FEV1
    之外的独立维度(GOLD 组别依据)。无加重史时相位如实"未定"。
    """
    ag = ag_from_age(age) if age else 1.0
    A0 = max(0.08, min(1.05, float(fev1_pct) / 95.0))
    if exacer_per_yr is not None:
        R0 = max(0.0, (float(exacer_per_yr) + 0.2) / 4.4)
        act0 = bool(float(exacer_per_yr) >= 2.0)
    else:
        R0, act0 = 0.22, False
    base_m = COPDMechanistic(A0=A0, B0=0.45, R0=R0, exacer_active=act0)
    base = base_m.attractor()[0]
    IVS = {
        "戒烟":        {"k_B0_mult": 0.35},
        "LAMA/LABA":  {"anti_mult": 0.36, "exacer_mult": 0.75},
        "ICS":        {"anti_mult": 0.30},
        "疫苗+防感染":  {"anti_mult": 0.26},
        "综合戒烟+支扩": {"k_B0_mult": 0.35, "anti_mult": 0.36,
                         "exacer_mult": 0.75},
    }
    measures = []
    for name, iv in IVS.items():
        m = COPDMechanistic(A0=A0, B0=0.45, R0=R0, exacer_active=act0,
                            intervention=iv)
        FEV_inf, R_inf, _, _ = m.attractor()
        slope = (FEV_inf - fev1_pct) / 10.0
        if slope > -1.6:
            verdict = "显著延缓(接近戒烟后自然速率)"
        elif slope > -3.0:
            verdict = "延缓(下降速率下降)"
        else:
            verdict = "延缓不足(仍加速下降)"
        measures.append({"name": name, "FEV1_inf": round(FEV_inf, 1),
                         "slope": round(slope, 2),
                         "exacer_per_yr": exacer_of(R_inf),
                         "still_frequent": bool(m.exacer_active),
                         "verdict": verdict})
    gold = ("GOLD4" if fev1_pct < 30 else "GOLD3" if fev1_pct < 50 else
            "GOLD2" if fev1_pct < 80 else "GOLD1")
    if exacer_per_yr is None:
        headline = (f"{gold}: FEV1 不含加重频率信息——建议记录年急性加重次数"
                    "以判定频繁加重者表型(机制层需要读出)")
    elif act0:
        headline = (f"频繁加重者表型({gold}, {exacer_per_yr}次/yr): 加重级联自我维持"
                    "——戒烟+支扩剂+疫苗联合是关键(需医生评估)")
    else:
        headline = f"{gold} 非频繁加重表型: 干预目标是防止进入加重级联"
    phase = (f"频繁加重者表型({gold})" if act0 else
             f"非频繁加重({gold})" if exacer_per_yr is not None
             else "表型未定(缺加重史)")
    return {"phase": phase, "gold": gold, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(不可逆但戒烟可断源), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, smoking=True,
                     intervention=None):
    """衰老驱动 COPD 定量链: ag <- ASR, 逐年承接(同前十条件)。"""
    A, B, R, act = 0.95, 0.15, 0.10, False
    gold3_age = None
    out = []
    age = start_age
    iv = dict(intervention or {})
    if not smoking:
        iv.setdefault("k_B0_mult", 0.35)
    while age <= end_age:
        m = COPDMechanistic(A0=A, B0=B, R0=R, exacer_active=act,
                            intervention=iv)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        FEV, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = m.exacer_active
        if gold3_age is None and FEV < 50.0:
            gold3_age = age
        out.append((age, round(FEV, 1), exacer_of(R), act))
        age += 1
    return out, gold3_age


def _demo():
    print("== 1) 加重级联通道(FEV1 斜率扫描, ag=2.5, 吸烟, 5yr) ==")
    prev = None
    for f0, f1, slope in find_separatrix():
        mark = ""
        if prev is not None and slope < prev - 0.8:
            mark = "   <-- 进入加速通道"
        print(f"  FEV1起点={f0:.0f}% -> 5yr={f1:.1f}% 斜率={slope:+.2f}/yr{mark}")
        prev = slope

    print("\n== 2) 表型滞回(炎症上行 vs 下行) ==")
    up, down = hysteresis()
    for (b, f_up, au), (_, f_dn, ad) in zip(up, down):
        gap = "  <== 表型记忆" if au != ad else ""
        print(f"  B={b:.2f}: 上行 FEV1={f_up:.1f}%(freq={au}) / "
              f"下行 FEV1={f_dn:.1f}%(freq={ad}){gap}")

    print("\n== 3) 相位x干预效应矩阵 (10yr FEV1, 持续吸烟 vs 已戒烟) ==")
    for smoke in (True, False):
        for row in intervention_matrix(smoke=smoke):
            print(f"  [{'吸烟' if smoke else '已戒烟'}|{row['phase']}] "
                  f"基线={row['baseline_10yr']}")
            for name, e in row["effects"].items():
                print(f"    {name:<10} FEV1inf={e['FEV1_inf']:.1f}% "
                      f"斜率={e['slope']:+.2f}/yr 加重={e['exacer_per_yr']}次/yr")

    print("\n== 4) 衰老驱动定量链 (ag <- ASR, 40->90 岁) ==")
    for smoking, label in ((True, "持续吸烟"), (False, "40 岁戒烟")):
        traj, g3 = aging_trajectory(40, 90, smoking=smoking)
        print(f"  [{label}] 进入 GOLD3 年龄: {g3}")
        for age, fev, ex, act in traj:
            if age % 10 == 0 or (g3 and age == g3):
                mark = " <-GOLD3" if (g3 and age == g3) else ""
                print(f"    {age}岁: FEV1={fev}% 加重={ex}次/yr"
                      f"{' 频繁表型' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动十一器官相变)")


if __name__ == "__main__":
    _demo()

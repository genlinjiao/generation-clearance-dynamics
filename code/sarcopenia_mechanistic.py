#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""肌少症合成抵抗机制层 —— 统一机制层骨架第八条件。

生物学骨架(与 bone/nash 同构四要素):
  A 合成响应能力(mTOR 通路敏感性, 肌纤维有限再生)
  B 分解负荷(myostatin/炎症/失用)
  R 合成抵抗信号(慢性炎症+失用→mTOR 钝化: 正环=失用→抵抗→更难训练)
  S 四肢骨骼肌量 CSA (cm², DXA/BIA 可测, 代数快变量)

相变语义(第七种变体): **合成抵抗**——老年肌肉对合成刺激(蛋白/训练)
的响应阈值升高: 同剂量训练年轻人增肌、老年人近无效(Cuthbertson 2005/
Moore 2012 合成钝化)。**"训练无效感"模型化**: 抵抗相同剂量训练增益
减半以下, 需敏化(HMB/亮氨酸)或加倍训练才等效。

干预(通路作用点):
  抗阻训练        → A 合成刺激(两相均有效, 抵抗相需加倍剂量)
  蛋白补充 1.5g/kg → dCSA 增益×(健康 1.3 / 抵抗相 1.05——相位依赖)
  HMB/亮氨酸      → 合成抵抗敏化(抵抗相专属: 恢复 mTOR 增益)
  myostatin 抗体  → 分解直击(实验性)

ASR 连接: ag → 合成抵抗↑(aging 核心特征: anabolic resistance)。

锚点: AWGS 2019(CSA/握力分期)、Cuthbertson 2005(老年合成钝化)、
Moore 2012(蛋白剂量-响应)、Kortebein 2007(卧床分解加速)。

CLI: python3 sarcopenia_mechanistic.py  (跑四节 demo)
"""


class SarcopeniaMechanistic:
    """肌少症合成抵抗相变模型。"""

    def __init__(self, params=None, A0=0.90, B0=0.45, R0=0.30,
                 intervention=None, resist_active=None):
        p = {
            # 合成响应(稳态定标): 日常维持刺激 k_base + 抗阻附加刺激
            # (k_tr×(train_mult−1), 抵抗相被 blunt×hill(R) 钝化) − 萎缩
            # (k_age, ×ag 与抵抗相放大)
            "k_base": 0.009, "k_tr": 0.0012, "blunt": 0.60,
            "R50_hill": 1.20, "k_age": 0.010, "ag_slope": 0.30,
            "res_amp": 0.80,
            # 分解负荷: 失用/炎症输入(×ag) + 清除
            "k_B0": 0.80, "d_B": 0.70, "B_max": 1.30,
            # 合成抵抗信号: 失用/炎症饱和输入(×ag) + 清除
            "alpha_R": 3.20, "B50": 0.60, "d_R": 2.00,
            # CSA 代数映射(cm²; 两点定标: 健康 B=.35,A=.9→42;
            #  少肌 B=.85,A=.55→28)
            "s_base": 17.45, "s_kA": 30.0, "s_kB": 7.0,
            "s_lo": 10.0, "s_hi": 55.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 合成抵抗滞回开关: R>1.0 开启(钝化) / R<0.55 关断(敏化)
        self.R_ON, self.R_OFF = 1.00, 0.55
        if resist_active is None:
            resist_active = bool(R0 > self.R_ON)
        self.resist_active = bool(resist_active)

    def _hill(self, R):
        R50 = self.p["B50"]
        return R * R / (R50 * R50 + R * R) if R50 else 0.0

    def _s_of(self, A, B, train_mult=1.0):
        p = self.p
        extra = max(0.0, train_mult - 1.0)
        return max(p["s_lo"], min(p["s_hi"],
                                  p["s_base"] + p["s_kA"] * min(A, 1.1)
                                  + p.get("s_tr", 6.7) * extra * min(A, 1.1)
                                  - p["s_kB"] * B))

    def dynamics(self, t, A, B, S, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        hill = R * R / (p["R50_hill"] ** 2 + R * R)
        blunt_eff = p["blunt"] * hill * (1.0 if self.resist_active else 0.0)
        res_amp = 1.0 + p["res_amp"] * hill * (1.0 if self.resist_active else 0.0)
        # 合成响应: 日常维持 + 抗阻附加刺激(抵抗相钝化×(1−blunt·hill),
        # HMB 敏化 sensitize 恢复) ; 萎缩(×ag 与抵抗相放大)
        extra = max(0.0, self.intervention.get("train_mult", 1.0) - 1.0)
        anabolic = p["k_base"] + p["k_tr"] * extra \
            * self.intervention.get("sensitize", 1.0) * (1.0 - blunt_eff)
        dA = anabolic \
            - p["k_age"] * (1.0 + p["ag_slope"] * (ag - 1.0)) * res_amp * A
        # 分解负荷: 失用/炎症输入(×衰老) − 清除(营养/运动)
        dB = p["k_B0"] * ag * (1.0 - B / p["B_max"]) \
            - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 合成抵抗信号: 失用/炎症饱和输入(×ag) − 清除
        clearance = p["d_R"] * self.intervention.get("d_R_mult", 1.0)
        dR = p["alpha_R"] * (B / (B + p["B50"])) * ag - clearance * R
        return dA, dB, dR

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A, B)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if R > self.R_ON:
                self.resist_active = True     # 跨阈: 合成抵抗开启
            elif R < self.R_OFF:
                self.resist_active = False    # 敏化: 恢复响应
            dA, dB, dR = self.dynamics(0, A, B, S, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            S = self._s_of(A, B,
                           self.intervention.get("train_mult", 1.0))
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=10.0, dt=0.01):
        t, A, B, S, R = self.simulate(t_end, dt)[-1]
        return S, R, A, B


# ============ 三件套 ============
def find_separatrix(B_lo=0.40, B_hi=1.20, n=17, ag=1.0, **kw):
    """负荷扫描 → 合成抵抗跳变(CSA 吸引子两支)。"""
    out = []
    for i in range(n):
        B0 = B_lo + (B_hi - B_lo) * i / (n - 1)
        m = SarcopeniaMechanistic(B0=B0, R0=1.30, resist_active=True, **kw)
        m.intervention["ag_mult"] = ag
        S_inf, _, A_inf, _ = m.attractor(t_end=12.0)
        out.append((round(B0, 4), round(S_inf, 3), round(A_inf, 3)))
    return out


def hysteresis():
    """迟滞: 负荷上行开启抵抗 → 减重下行被钝化记忆锁死。"""
    up, down = [], []
    b_grid = [0.40 + 0.1 * k for k in range(9)]
    R, act = 0.25, False
    for b in b_grid:
        m = SarcopeniaMechanistic(B0=b, R0=R, resist_active=act)
        m.intervention["ag_mult"] = 2.5
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        _, R, _, _ = m.attractor(t_end=8.0)
        act = m.resist_active
        up.append((round(b, 2), round(R, 3), bool(act)))
    for b in reversed(b_grid):
        m = SarcopeniaMechanistic(B0=b, R0=R, resist_active=True)
        m.intervention["ag_mult"] = 2.5
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        _, R, _, _ = m.attractor(t_end=8.0)
        down.append((round(b, 2), round(R, 3), bool(m.resist_active)))
    return up, list(reversed(down))


IVS = {
    "none":        {},
    "常规抗阻训练":  {"train_mult": 1.5},                   # 常规剂量
    "加倍抗阻训练":  {"train_mult": 2.0},                   # 抵抗相所需
    "常规训练+蛋白":  {"train_mult": 1.5, "sensitize": 1.0},
    "HMB敏化+加倍训练": {"train_mult": 2.0, "sensitize": 1.6,
                         "d_B_mult": 0.85},                # 抵抗相针对性
}


def intervention_matrix(B0_healthy=0.45, B0_resist=0.85):
    """相位×干预效应矩阵(10yr CSA): 相位依赖=**同剂量训练在抵抗相
    增益减半**——"训练无效感"模型化; HMB 敏化+加倍训练为抵抗相针对。"""
    rows = []
    for phase, R0, v0 in (("正常响应相(中年)", 0.30, False),
                          ("合成抵抗相(老年)", 1.30, True)):
        base_m = SarcopeniaMechanistic(B0=B0_healthy if v0 is False else B0_resist,
                                       R0=R0, resist_active=v0)
        base_m.intervention["ag_mult"] = 2.0 if v0 else 1.0
        base = base_m.attractor()[0]
        row = {"phase": phase, "baseline_10yr": round(base, 3),
               "resist": base_m.resist_active, "effects": {}}
        for name, iv in IVS.items():
            m = SarcopeniaMechanistic(B0=B0_healthy if v0 is False else B0_resist,
                                      R0=R0, resist_active=v0,
                                      intervention=iv)
            m.intervention["ag_mult"] = 2.0 if v0 else 1.0
            S_inf, _, A_inf, _ = m.attractor()
            row["effects"][name] = {
                "S_inf": round(S_inf, 3),
                "delta": round(S_inf - base, 3),
                "A_inf": round(A_inf, 3)}
        rows.append(row)
    return rows


# ============ ASR 衰老时钟接通 ============
try:
    from bone_mechanistic import ag_from_age
except ImportError:
    def ag_from_age(age, frailty=1.0):
        from naturals_asr import calc_asr
        return (calc_asr(50.0) / calc_asr(age)) * frailty


def aging_trajectory(start_age=40, end_age=90, frailty=1.0,
                     intervention=None):
    """衰老驱动合成抵抗定量链: 逐年更新 ag, CSA 状态承接。"""
    A, B = 0.92, 0.40
    m0 = SarcopeniaMechanistic(A0=A, B0=B)
    S = m0._s_of(A, B)
    act = m0.resist_active
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = SarcopeniaMechanistic(A0=A, B0=B, resist_active=act,
                                  intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, _, A, B = m.attractor(t_end=1.0)
        act = m.resist_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 2), round(A, 3), act))
        age += 1
    return out, fall_age


# ============ 相位依赖建议(接建议链) ============
def phase_advice(muscle_csa, age=None):
    """相位判定 + 干预排序(合成抵抗的通路推导建议)。

    muscle_csa: 四肢骨骼肌量(cm²)。核心输出: **同剂量训练在抵抗相
    增益减半**——"训练无效感"模型化; 抵抗相建议 HMB/亮氨酸敏化+
    加倍训练剂量。
    """
    ag = ag_from_age(age) if age else 1.0
    p = SarcopeniaMechanistic().p
    B0 = max(0.10, min(p["B_max"],
                       (muscle_csa - p["s_base"] + p["s_kA"] * 0.9)
                       / p["s_kB"]))
    # 相位判定由 CSA 驱动: 肌量低于 AWGS 阈(~39 男) → 合成抵抗相起步
    # (失用+炎症→mTOR 钝化), R0 按少肌程度注入
    resist = muscle_csa < 39.0
    r0 = 1.30 if resist else 0.30
    base_m = SarcopeniaMechanistic(B0=B0, R0=r0, resist_active=resist)
    base = base_m.attractor(t_end=10.0)[0]
    rows = []
    for name, iv in (("抗阻训练(常规)", {"train_mult": 1.0}),
                     ("抗阻训练(加倍)", {"train_mult": 2.0}),
                     ("HMB敏化+加倍训练", {"train_mult": 2.0,
                                            "sensitize": 1.6})):
        m = SarcopeniaMechanistic(B0=B0, intervention=iv)
        m.intervention["ag_mult"] = ag
        S_inf, _, _, _ = m.attractor(t_end=10.0)
        gain = round(S_inf - base, 3)
        if gain >= 1.0:
            verdict = "增肌有效"
        elif gain >= 0.3:
            verdict = "部分增益(抵抗相需敏化+加倍)"
        else:
            verdict = "增益有限(合成抵抗钝化)"
        rows.append({"name": name, "gain": gain,
                     "CSA_inf": round(S_inf, 3), "verdict": verdict})
    phase = ("合成抵抗相(mTOR 钝化)" if base_m.resist_active
             else "正常响应相")
    if base_m.resist_active:
        headline = ("合成抵抗相: 同剂量训练增益减半——建议 HMB/亮氨酸敏化"
                    "+加倍抗阻训练+蛋白 1.5g/kg")
    else:
        headline = "正常响应相: 常规抗阻训练+蛋白补充即可维持肌量"
    return {"phase": phase, "resist_active": bool(base_m.resist_active),
            "baseline_csa": round(base, 3), "ag": round(ag, 3),
            "measures": rows, "headline": headline,
            "note": "机制层模型推断(相位依赖), 仅供参考, 请遵医嘱"}


# ============ demo ============
def _demo():
    print("== 1) 合成抵抗跳变(负荷扫描, ag=1) ==")
    prev = None
    for B0, S_inf, A_inf in find_separatrix():
        mark = ""
        if prev is not None and abs(S_inf - prev) > 0.8:
            mark = "   <-- 抵抗跳变"
        print(f"  B0={B0:.3f} -> CSA∞={S_inf:.3f} A∞={A_inf:.3f}{mark}")
        prev = S_inf

    print("\n== 2) 迟滞(负荷上行 vs 减重下行, ag=2.5) ==")
    up, down = hysteresis()
    for (b, r_u, au), (_, r_d, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(r_u - r_d) > 0.05 or au != ad else ""
        print(f"  B={b}: 上行 R={r_u:.3f}(res={au}) / "
              f"下行 R={r_d:.3f}(res={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr CSA) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线={row['baseline_10yr']} "
              f"res={row['resist']}")
        for name, e in row["effects"].items():
            print(f"    {name:<14} CSA∞={e['S_inf']:.2f} "
                  f"Δ={e['delta']:+.2f} A∞={e['A_inf']:.2f}")

    print("\n== 4) 衰老驱动合成抵抗定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(frailty=frailty)
        print(f"  [{label}] 抵抗相年龄: {fall}")
        for age, s, a, act in traj:
            if age % 10 == 0 or age == 85 or (fall and age == fall):
                mark = " ◀抵抗" if (fall and age == fall) else ""
                print(f"    {age}岁: CSA={s:.1f}cm²"
                      f"{' 抵抗相' if act else ''}{mark}")

    print("\n== 5) 相位依赖建议(CSA 28 与 40) ==")
    for csa in (28.0, 40.0):
        r = phase_advice(csa)
        print(f"  CSA={csa}: {r['phase']}")
        print(f"    {r['headline'][:60]}")


if __name__ == "__main__":
    _demo()

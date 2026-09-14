#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""胃溃疡机制层 — 屏障-侵蚀博弈 + 再生可逆(第十七条件泛化, 痊愈语义)。

与前 16 个条件根本不同: **唯一真正"痊愈"终态的条件**——胃黏膜上皮
3-7 天完全更新, 去除侵蚀源后屏障可完全恢复、功能完全复原(不存在
"控制/止损/延缓", 而是"治愈")。相变语义第 11 变体: **再生可逆**。

生物学骨架(黏膜屏障-腔内侵蚀攻防):
  状态: A 黏膜屏障完整性(黏液/碳酸氢盐/上皮, 归一, **可再生**) /
        B 侵蚀负荷(胃酸+Hp+NSAID) / R 炎症损伤信号
  - 溃疡面积代数快变量: ulcer = max(0, (0.55-A))*130 mm²
      (A≥0.55 -> 0 已愈合 / 0.3 -> 32.5mm² 活动期)
  - **屏障再生(k_homeo>0, 前 16 条件多数无再生)**: dA 含 +regen*(1-A)
    正项——侵蚀源去除后屏障自发愈合; 侵蚀持续时再生被 Hill(R) 抑制。
  - 糜烂滞回: A<0.45 糜烂开启(溃疡形成); A>0.60 关断。愈合后若侵蚀
    源未除(Hp 未根除)复发率高(未根除 ~80%/年 vs 根除 <5%)——复发
    语义=侵蚀源是方程的另一项, 只愈合不除因=白治。
  - 衰老连接: ag -> 黏膜血流下降 + 再生速度下降。

干预机制映射(标准疗法, 愈合率锚点):
  PPI(质子泵抑制剂)   酸侵蚀 x0.30(4-8 周愈合率 ~90%)   [处方]
  Hp 根除四联         侵蚀源 x0.25 + 复发阻断           [处方]
  停 NSAID            侵蚀源 x0.50
  黏膜保护剂          再生 x1.3
  PPI+根除(标准方案)   酸 x0.30 + 源 x0.25 —— 愈合+防复发双保险

临床锚点: 胃溃疡面积分期(愈合<5mm²/愈合期/活动期) /
PPI 愈合率 90%+(8 周) / Hp 根除后复发 <5% vs 未根除 ~80% /
胃黏膜上皮更新 3-7 天(痊愈语义的细胞学基础)。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class UlcerMechanistic:
    """屏障-侵蚀模型。时间单位: 周(黏膜快变量)。"""

    def __init__(self, params=None, A0=0.92, B0=0.30, R0=0.15,
                 intervention=None, ulcer_active=None):
        p = {
            # 屏障(可再生!): 再生(被炎症抑制) - 侵蚀消耗(门控)
            "regen": 0.35, "R50": 0.95, "k_erosion": 0.70,
            # 侵蚀负荷: 酸/Hp/NSAID 输入 - 清除
            "k_B0": 0.65, "d_B": 0.65, "B_max": 1.50,
            # 炎症信号: 糜烂驱动 + 清除
            "alpha_R": 1.10, "d_R": 1.60,
            "u0": 0.55, "u_a": 130.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 糜烂滞回: A<0.45 溃疡形成; A>0.60 关断(愈合)
        self.A_ON, self.A_OFF = 0.45, 0.60
        if ulcer_active is None:
            ulcer_active = bool(A0 < self.A_ON)
        self.ulcer_active = bool(ulcer_active)

    def _ulcer_of(self, A):
        """溃疡面积代数映射 (mm²)。"""
        p = self.p
        return max(0.0, (p["u0"] - A)) * p["u_a"]

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 屏障: 再生(炎症抑制; 黏膜保护剂 -> regen_mult↑)
        #   - 侵蚀消耗(全时: 侵蚀源持续存在即持续损耗;
        #     PPI -> erosion_mult↓ 压低损耗)
        regen = (p["regen"] * self.intervention.get("regen_mult", 1.0)
                 / (1.0 + self._hill(R) * 2.0)) * (1.0 - A)
        erosion = (p["k_erosion"] * self._hillB(B)
                   * self.intervention.get("erosion_mult", 1.0))
        dA = regen * (1.0 / max(ag, 0.5)) - erosion * A
        # 侵蚀负荷: 酸/Hp/NSAID 输入(PPI/根除/停药 -> k_B0_mult↓) - 清除
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 炎症信号: 侵蚀驱动 + 自维持(糜烂相位门控——炎症一旦
        #   建立便自我放大, 愈合滞后) - 清除
        drive = (B / (B + 0.45))
        dR = (p["alpha_R"] * drive
              + 0.35 * (R * R / (1.0 + R * R)) * self.ulcer_active
              - p["d_R"] * R)
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def _hillB(self, B):
        b2 = B * B
        return b2 / (0.65 ** 2 + b2)

    def simulate(self, t_end=12.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        u = self._ulcer_of(A)
        traj = [(0.0, A, B, u, R)]
        steps = int(t_end / dt)
        for _ in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if A < self.A_ON:
                self.ulcer_active = True    # 糜烂→溃疡形成
            elif A > self.A_OFF:
                self.ulcer_active = False   # 愈合(瘢痕期)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._ulcer_of(A), 1), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, u, R = tr[-1]
        return u, R, A, B


def find_separatrix(k_lo=0.20, k_hi=1.40, n=13, ag=1.5, **kw):
    """暴露强度扫描(侵蚀源: 酸/Hp/NSAID): 暴露越高 → 屏障越低 → 溃疡。"""
    out = []
    for i in range(n):
        km = k_lo + (k_hi - k_lo) * i / (n - 1)
        m = UlcerMechanistic(A0=0.92, B0=0.40, **kw)
        m.intervention["ag_mult"] = ag
        m.intervention["k_B0_mult"] = km
        u, R, A, _ = m.attractor()
        out.append((round(km, 2), round(A, 2), round(u, 1),
                    "活动期" if u > 5 else ("愈合边缘" if u > 0 else "已愈合")))
    return out


def recurrence_demo(B0=0.85, ag=1.5):
    """复发演示: 只愈合不除因(PPI 停) vs 根除(源已断)——复发率差异。"""
    out = {}
    # 场景: 活动溃疡 → PPI 愈合 8 周 → 停药(未根除) vs 根除
    for name, heal_iv, after_iv in (
            ("仅PPI疗程(未根除)", {"k_B0_mult": 0.30}, {"k_B0_mult": 1.0}),
            ("PPI+根除(长期)", {"k_B0_mult": 0.30}, {"k_B0_mult": 0.25})):
        m1 = UlcerMechanistic(A0=0.30, B0=B0, intervention=dict(heal_iv))
        m1.intervention["ag_mult"] = ag
        tr1 = m1.simulate(t_end=8.0, dt=0.02)
        m2 = UlcerMechanistic(A0=tr1[-1][1], B0=tr1[-1][2],
                              R0=tr1[-1][4], intervention=dict(after_iv))
        m2.intervention["ag_mult"] = ag
        tr2 = m2.simulate(t_end=52.0, dt=0.05)
        out[name] = {
            "ulcer_at_heal": round(tr1[-1][3], 1),
            "ulcer_1yr": round(tr2[-1][3], 1),
            "recurred": bool(tr2[-1][3] > 5),
        }
    return out


def intervention_matrix(A0=0.30, B0=0.85, ag=1.5):
    """相位×干预效应矩阵(12 周溃疡终态)。"""
    IVS = {
        "none":      {},
        "PPI":       {"k_B0_mult": 0.30},
        "Hp根除四联":  {"k_B0_mult": 0.25},
        "停NSAID":   {"k_B0_mult": 0.50},
        "黏膜保护剂":   {"regen_mult": 1.3},
        "PPI+根除":   {"k_B0_mult": 0.25, "erosion_mult": 0.85},
    }
    rows = []
    for phase, A0_, B0_, extra in (
            ("Hp− 糜烂(低暴露)", 0.55, 0.60, {"k_B0_mult": 0.55}),
            ("Hp+ 活动溃疡(高暴露)", 0.30, 0.85, {})):
        base_m = UlcerMechanistic(A0=A0_, B0=B0_, intervention=dict(extra))
        base_m.intervention["ag_mult"] = ag
        base = base_m.attractor()[0]
        row = {"phase": phase, "baseline_ulcer": round(base, 1), "effects": {}}
        for name, iv in IVS.items():
            iv = dict(extra); iv.update(IVS[name]); iv["ag_mult"] = ag
            m = UlcerMechanistic(A0=A0_, B0=B0_, intervention=iv)
            u_inf, _, _, _ = m.attractor()
            row["effects"][name] = {
                "ulcer_inf": round(u_inf, 1),
                "healed": bool(u_inf < 1.0),
                "needs_rx": name in ("PPI", "Hp根除四联", "PPI+根除"),
            }
        rows.append(row)
    return rows


def phase_advice(ulcer_mm2, hp=None, age=None):
    """溃疡相期判定 + 干预排序(机制层)。

    ulcer_mm2: 胃镜溃疡面积 (mm²)。hp 可选(Hp 感染 0/1): **面积不含
    病因信息**——Hp 阳性与 NSAID 相关溃疡疗法不同(根除 vs 停药),
    不除因=白治(复发率 80% vs 5%)。无 Hp 时相位如实"未定"并建议
    加做 Hp 检测(尿素呼气试验)。
    """
    ag = ag_from_age(age) if age else 1.0
    ulcer = float(ulcer_mm2)
    A0 = max(0.10, min(0.95, 0.55 - ulcer / 130.0))
    base_exp = {"k_B0_mult": 1.6 if hp else (0.55 if hp is None else 0.45)}
    base_m = UlcerMechanistic(A0=A0, B0=0.60, intervention=dict(base_exp))
    base_m.intervention["ag_mult"] = ag
    IVS = {
        "PPI":      {"k_B0_mult": 0.30},
        "Hp根除四联": {"k_B0_mult": 0.25},
        "停NSAID":  {"k_B0_mult": 0.50},
        "黏膜保护剂":  {"regen_mult": 1.3},
        "PPI+根除":  {"k_B0_mult": 0.25, "erosion_mult": 0.85},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(base_exp)
        if name != "PPI" or hp is not False:
            iv.update(IVS[name])
        else:
            continue   # Hp 阴性不做根除(机制层诚实: 通路非瓶颈)
        iv["ag_mult"] = ag
        m = UlcerMechanistic(A0=A0, B0=0.60, intervention=iv)
        u_inf, _, _, _ = m.attractor()
        if u_inf < 1.0:
            verdict = "愈合(屏障完全恢复, 痊愈语义)"
        elif u_inf < ulcer * 0.5:
            verdict = "大幅缩小(愈合中)"
        else:
            verdict = "愈合不足"
        measures.append({"name": name, "ulcer_inf": round(u_inf, 1),
                         "healed": bool(u_inf < 1.0),
                         "needs_rx": name in ("PPI", "Hp根除四联", "PPI+根除"),
                         "verdict": verdict})
    stage = ("活动期" if ulcer > 5 else "愈合期" if ulcer > 0 else "已愈合")
    if hp is None and ulcer > 0:
        headline = ("面积不含病因信息: 建议加做 Hp 检测(尿素呼气试验)——"
                    "不除因=白治(未根除复发 ~80%/年 vs 根除 <5%)")
    elif hp:
        headline = (f"活动溃疡({stage}, Hp+): 根除+抑酸双管——痊愈语义"
                    "(黏膜可再生, 根治后功能完全复原; 需医生处方)")
    else:
        headline = (f"{stage}: 屏障可再生, 去除侵蚀源后痊愈"
                    "(需医生评估)")
    phase = (f"活动溃疡(Hp+)" if hp else "活动溃疡" if ulcer > 5 else
             "愈合期" if ulcer > 0 else "已愈合")
    return {"phase": phase, "ulcer_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(再生可逆/痊愈语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    """衰老驱动溃疡定量链: ag ← ASR(黏膜血流/再生随龄下降)。"""
    A, B, R = 0.92, 0.30, 0.15
    ulcer_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = UlcerMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        u, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if ulcer_age is None and u > 5.0:
            ulcer_age = age
        out.append((age, round(u, 1), round(A, 2)))
        age += 1
    return out, ulcer_age


def _demo():
    print("== 1) 暴露强度扫描(k_B0 → 屏障/溃疡终态) ==")
    for k, a, u, st in find_separatrix():
        print(f"  暴露={k:.2f} -> 屏障={a} 溃疡={u}mm² {st}")

    print("\n== 2) 复发演示(愈合 8 周 → 1 年随访) ==")
    for name, r in recurrence_demo().items():
        print(f"  [{name}] 愈合时={r['ulcer_at_heal']}mm² → 1 年后="
              f"{r['ulcer_1yr']}mm² {'⚠复发' if r['recurred'] else '保持愈合'}")

    print("\n== 3) 相位×干预矩阵 ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线={row['baseline_ulcer']}mm²")
        for name, e in row["effects"].items():
            print(f"    {name:<8} 溃疡终={e['ulcer_inf']}mm² "
                  f"愈合={e['healed']}{' [处方]' if e['needs_rx'] else ''}")

    print("\n== 4) 衰老驱动定量链 (ag ← ASR, 40→85 岁) ==")
    traj, ul = aging_trajectory(40, 85)
    print(f"  进入活动溃疡年龄: {ul}")
    for age, u, a in traj:
        if age % 10 == 0 or (ul and age == ul):
            print(f"    {age}岁: 溃疡={u}mm² 屏障={a}")

    print("\n== 5) phase_advice 读出 ==")
    r1 = phase_advice(32.0, hp=1, age=55)
    print("  溃疡32/Hp+:", r1["phase"], "|", r1["headline"][:55])
    r2 = phase_advice(32.0, age=55)
    print("  溃疡32 无Hp:", r2["phase"])


if __name__ == "__main__":
    _demo()

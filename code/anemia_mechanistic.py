#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""贫血机制层 — EPO 代偿环 + 铁耗竭失效(第十四条件泛化)。

生物学骨架(红细胞生成素的负反馈补偿环):
  状态: A 红系生成能力(骨髓祖细胞 x 铁利用, 归一) / B 铁储备耗竭
        (失血/摄入不足驱动, 铁蛋白反向代理) / R EPO 反馈信号(肾缺氧)
  - Hb 代数快变量: Hb = 4.5 + A*11
      (A=1 -> 15.5 正常 / 0.55 -> 10.5 中度 / 0.38 -> 8.7 重度)
  - **代偿依赖性稳定(贫血特有相变语义)**: Hb 稳定依赖 EPO 补偿环
    (Hb↓ -> 肾缺氧 -> EPO↑ -> 红系代偿)。**铁耗竭时代偿失效**——
    原料断供, EPO 再高也造不出 Hb(iron_ok 抑制项)——补偿环断裂处
    Hb 加速下滑。与慢退化(不可逆)不同: 补铁后环恢复(可逆!), 但有
    治疗延迟(网织红应答 1-2 周, d_B 慢时间常数)。
  - 衰老连接: ag -> 摄入/吸收能力下降 -> 铁储备渐进耗竭。

干预机制映射(缺铁性贫血标准疗法):
  口服铁剂        原料补充(清除 x3.5)     ——一线
  治疗原发病      失血源头 x0.35(月经/消化道)
  维生素C 促吸收   清除 x1.3
  输血            Hb 直接抬升(临时桥接, 不治本)
  EPO 药物        仅肾性贫血有效——**缺铁时该通路非瓶颈**(机制层诚实标注)

临床锚点: WHO 分期(Hb <12 女/<13 男 轻度; <10 中度; <8 重度) /
铁蛋白 <30 ug/L 缺铁 / 网织红应答 7-10 天 / 口服铁剂 3-6 个月补足储备。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class AnemiaMechanistic:
    """EPO 代偿环模型。时间单位: 月(Hb 快变量)。"""

    def __init__(self, params=None, A0=0.98, B0=0.15, R0=0.10,
                 intervention=None):
        p = {
            # 红系生成: 基础生成 + EPO 驱动生成, 双双被铁耗竭抑制
            "k_prod": 1.6, "k_base": 0.55, "d_A": 0.50,
            "R50": 0.60,
            # 铁储备耗竭: 失血/摄入不足输入 + 肠道恢复清除(月级)
            "k_B0": 0.55, "d_B": 0.40, "B_max": 1.20, "B_iron50": 0.55,
            # EPO 反馈: 肾缺氧驱动(Hb<12 起) + 清除
            "alpha_R": 1.80, "d_R": 2.50,
            "hb0": 4.5, "hb_a": 11.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 代偿失效阈: 铁耗竭 B>0.55 后 EPO 环断裂(Hb 加速下滑)
        self.B_IRON = 0.55

    def _hb_of(self, A):
        """Hb 代数映射。"""
        return self.p["hb0"] + A * self.p["hb_a"]

    def _iron_ok(self, B):
        """铁可用性: B 越高压抑越强(原料断供)。"""
        p = self.p
        return 1.0 / (1.0 + (B / p["B_iron50"]) ** 2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        ok = self._iron_ok(B)
        # 红系生成: (基础 + EPO 驱动) x 铁可用性 - 衰减
        # EPO 药物效应双重受铁抑制(ok^2): 原料不足时促红素徒劳
        #   (缺铁时"该通路非瓶颈"的机制实现)
        epo_eff = self.intervention.get("epo", 0.0) * (ok ** 2)
        epo_drive = self._hill(R) + epo_eff
        dA = (p["k_prod"] * (p["k_base"] + epo_drive) * ok
              * self.intervention.get("prod_mult", 1.0)
              - p["d_A"] * A)
        # 铁储备: 失血/摄入不足输入(治原发病 -> k_B0_mult↓)
        #   - 肠道恢复(铁剂 -> d_B_mult↑ 加速补足)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # EPO 反馈: 肾缺氧驱动(Hb<12 起) - 清除
        hb = self._hb_of(A)
        drive = max(0.0, (12.0 - hb) / 12.0)
        dR = p["alpha_R"] * drive - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def simulate(self, t_end=12.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        hb = self._hb_of(A)
        traj = [(0.0, A, B, hb, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 2), A, B,
                         round(self._hb_of(A), 2), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, hb, R = tr[-1]
        return hb, R, A, B


def find_separatrix(kB_lo=0.1, kB_hi=1.4, n=13, ag=2.0, **kw):
    """失血/摄入输入扫描: k_B0 越大 -> 铁耗竭越深 -> 代偿失效越重。"""
    out = []
    for i in range(n):
        k0 = kB_lo + (kB_hi - kB_lo) * i / (n - 1)
        m = AnemiaMechanistic(B0=0.15, **kw)
        m.p["k_B0"] = k0
        m.intervention["ag_mult"] = ag
        hb, R, A, B = m.attractor()
        out.append((round(k0, 2), round(B, 2), round(hb, 1),
                    round(R, 2)))
    return out


def recovery_trajectory(B0=0.90, t_end=10.0):
    """补铁恢复轨迹: 治疗延迟语义(d_B 慢时间常数 -> 网织红 1-2 周量级)。"""
    m = AnemiaMechanistic(A0=0.45, B0=B0, R0=1.1,
                          intervention={"d_B_mult": 3.5})   # 口服铁剂
    tr = m.simulate(t_end=t_end, dt=0.05)
    return [(round(t, 1), hb) for t, _, _, hb, _ in tr[::8]]


def intervention_matrix(B0=0.80, ag=2.0):
    """相位x干预效应矩阵(缺铁性贫血)。EPO 药诚实标注'通路非瓶颈'。"""
    IVS = {
        "none":     {},
        "口服铁剂":   {"d_B_mult": 3.5},
        "口服铁+维C": {"d_B_mult": 3.5 * 1.3},
        "治疗原发病":  {"k_B0_mult": 0.35},
        "铁剂+治原发": {"d_B_mult": 3.5, "k_B0_mult": 0.35},
        "EPO药物":    {"epo": 0.55},   # 诚实对照: 缺铁时无效
    }
    rows = []
    for phase, B0_, A0_ in (("铁储备临界", 0.45, 0.78),
                            ("铁耗竭(典型缺铁贫)", 0.85, 0.50)):
        base_m = AnemiaMechanistic(A0=A0_, B0=B0_)
        base_m.intervention["ag_mult"] = ag
        hb0_ = base_m._hb_of(A0_)          # 当前测量态
        row = {"phase": phase, "baseline_hb": round(hb0_, 1), "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = AnemiaMechanistic(A0=A0_, B0=B0_, intervention=iv)
            hb_inf, R_inf, _, _ = m.attractor()
            row["effects"][name] = {
                "Hb_inf": round(hb_inf, 1),
                "delta_vs_none": (round(hb_inf - row.get("_none", hb_inf), 1)
                                  if name != "none" else 0.0),
                "normal": bool(hb_inf >= 12.0),
            }
            if name == "none":
                row["_none"] = hb_inf
        for k in list(row["effects"]):
            row["effects"][k].pop("_none", None)
        row.pop("_none", None)
        rows.append(row)
    return rows


def phase_advice(hb, ferritin=None, age=None):
    """贫血相期判定 + 干预排序(机制层)。

    hb: Hb (g/dL)。ferritin 可选(铁蛋白 ug/L): **Hb 不含铁代谢信息**——
    缺铁性(EPO 环因原料断裂失效)与非缺铁性(肾性/慢性病)疗法完全不同。
    无 ferritin 时相位如实"未定"并建议加测铁蛋白(机制层产出下一步检查)。
    """
    ag = ag_from_age(age) if age else 1.0
    hb = float(hb)
    if ferritin is not None:
        # 铁蛋白 -> B 反向映射: <30 缺铁(高 B), >100 充足
        B0 = max(0.05, min(1.15, 1.05 - float(ferritin) / 110.0))
    else:
        B0 = 0.80   # 未测时的保守近似
    base_m = AnemiaMechanistic(A0=max(0.05, (hb - 4.5) / 11.0), B0=B0)
    base_m.intervention["ag_mult"] = ag
    base = base_m.attractor()[0]
    IVS = {
        "口服铁剂":    {"d_B_mult": 3.5},
        "口服铁+维C":  {"d_B_mult": 3.5 * 1.3},
        "治疗原发病":   {"k_B0_mult": 0.35},
        "铁剂+治原发":  {"d_B_mult": 3.5, "k_B0_mult": 0.35},
        "EPO药物":     {"epo": 0.55},
    }
    m_none = AnemiaMechanistic(A0=base_m.A0, B0=B0)
    m_none.intervention["ag_mult"] = ag
    none_inf = m_none.attractor()[0]     # 无干预基准(自然史)
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = AnemiaMechanistic(A0=base_m.A0, B0=B0, intervention=iv)
        hb_inf, _, _, _ = m.attractor()
        measures.append({"name": name, "Hb_inf": round(hb_inf, 1),
                         "normal": bool(hb_inf >= 12.0), "_inf": hb_inf})
    for me in measures:
        d = me["_inf"] - none_inf
        if name_is_epo := (me["name"] == "EPO药物"):
            me["verdict"] = ("有效(肾性贫血)" if d > 1.0
                             else "该通路非瓶颈(缺铁性贫血 EPO 无效, 需先补铁)")
        elif d > 1.5:
            me["verdict"] = "显著纠正(原料补充)"
        elif d > 0.5:
            me["verdict"] = "改善"
        else:
            me["verdict"] = "作用有限"
        me["delta_vs_none"] = round(d, 1)
        del me["_inf"]
    stage = ("重度贫血" if hb < 8 else "中度贫血" if hb < 10 else
             "轻度贫血" if hb < 12 else "正常")
    if ferritin is None and hb < 12:
        headline = ("Hb 不含铁代谢信息: 建议加测铁蛋白以区分缺铁性/"
                    "非缺铁性(机制层需要读出)")
    elif ferritin is not None and ferritin < 30:
        headline = (f"缺铁性贫血({stage}): EPO 代偿环因原料断裂失效——"
                    "补铁恢复原料后环自愈(需医生评估; 网织红应答 1-2 周)")
    elif hb < 12:
        headline = f"非缺铁性贫血({stage}): 建议排查肾性/慢性病病因"
    else:
        headline = f"Hb {stage}"
    phase = ("缺铁性(代偿失效)" if (ferritin is not None and ferritin < 30)
             else "非缺铁性" if ferritin is not None else "缺铁状态未定(缺铁蛋白)")
    return {"phase": phase, "hb_stage": stage, "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断, 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=30, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动贫血定量链: ag <- ASR(摄入/吸收下降 -> 铁耗竭)。"""
    A, B, R = 0.98, 0.15, 0.10
    anemia_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = AnemiaMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        hb, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if anemia_age is None and hb < 12.0:
            anemia_age = age
        out.append((age, round(hb, 1), round(B, 2)))
        age += 1
    return out, anemia_age


def _demo():
    print("== 1) 失血输入扫描(k_B0 -> 铁耗竭/代偿失效) ==")
    for k0, B, hb, R in find_separatrix():
        mark = ""
        if B > 0.55 and hb < 12:
            mark = "  <- 代偿失效(缺铁)"
        print(f"  k_B0={k0:.2f} -> B={B} Hb={hb} EPO代理={R}{mark}")

    print("\n== 2) 补铁恢复轨迹(治疗延迟语义) ==")
    for t, hb in recovery_trajectory()[:8]:
        print(f"  月{t:>5}: Hb={hb}")

    print("\n== 3) 相位x干预矩阵(缺铁性贫血) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线 Hb={row['baseline_hb']}")
        for name, e in row["effects"].items():
            print(f"    {name:<10} Hbinf={e['Hb_inf']} dvs={e['delta_vs_none']:+} "
                  f"正常={e['normal']}")

    print("\n== 4) 衰老驱动定量链 (ag <- ASR, 30->90 岁) ==")
    traj, an = aging_trajectory(30, 90)
    print(f"  进入贫血年龄: {an}")
    for age, hb, B in traj:
        if age % 10 == 0 or (an and age == an):
            print(f"    {age}岁: Hb={hb} 铁耗竭B={B}")

    print("\n== 5) phase_advice 读出 ==")
    r1 = phase_advice(9.5, ferritin=12, age=65)
    print("  Hb=9.5/铁蛋白12:", r1["phase"], "|", r1["headline"][:60])
    r2 = phase_advice(9.5, age=65)
    print("  Hb=9.5 无铁蛋白:", r2["phase"])


if __name__ == "__main__":
    _demo()

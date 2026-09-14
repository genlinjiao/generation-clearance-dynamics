#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""青光眼机制层 — IOP 驱动视神经不可逆丢失 + 视野事件层(第十五条件泛化)。

生物学骨架(房水动力学 x 神经损伤):
  状态: A 视神经存活功能(RNFL 神经纤维层, 归一, **不可再生**) /
        B 房水生成-流出失衡(小梁网阻力代理) / R 眼压损伤信号
  - IOP 代数快变量: IOP = 10 + B*22
      (B=0.3 -> 16.6 正常 / 0.6 -> 23.2 高眼压 / 0.9 -> 29.8)
  - **沉默进展**: 视神经损伤全程无症状——视野缺损出现时通常已丢失
    30-50% RNFL。事件层(同骨折): A<0.55 -> 视野缺损事件(不可逆,
    一旦 True 永久保持)——**早筛的意义=在事件前干预**。
  - 滞回: IOP>21 开启损伤通道; 目标眼压 <18 关断(治疗后)。
    A 丢失不随 IOP 控制而恢复——控制=止损, 非治愈。
  - 衰老连接: ag -> 小梁网功能自然退化 + RNFL 自然稀疏。

干预机制映射(降眼压阶梯):
  拉坦前列素(前列腺素)   流出 x1.5(一线)       [需处方]
  噻吗洛尔(β阻滞剂)      生成 x0.70            [需处方]
  激光小梁成形术         流出 x1.4
  滤过手术              流出 x2.0(难治性)
  综合目标眼压           生成 x0.70 + 流出 x1.5 (目标 IOP<18)

临床锚点: IOP 10-21 mmHg 正常 / 目标眼压 = 基线 -25% 或 <18 /
视野缺损不可逆 / 青光眼是全球首位不可逆致盲眼病。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class GlaucomaMechanistic:
    """IOP-视神经模型。时间单位: 年(RNFL 慢变量)。"""

    def __init__(self, params=None, A0=0.95, B0=0.30, R0=0.10,
                 intervention=None, field_defect=False):
        p = {
            # RNFL(不可再生, A 单调下降): 自然稀疏 + 眼压损伤(门控)
            "k_age": 0.002, "k_glaucoma": 0.35, "R50": 0.75,
            # 房水失衡: 生成输入(随龄) - 流出清除(药物双向调节)
            "k_B0": 0.36, "d_out": 0.55, "B_max": 1.30,
            # 损伤信号: IOP 驱动 - 清除
            "alpha_R": 1.30, "d_R": 2.20,
            "iop0": 10.0, "iop_b": 20.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 损伤滞回: IOP>21 开启; 目标眼压 <18 关断
        self.IOP_ON, self.IOP_OFF = 21.0, 18.0
        # 视野事件(不可逆): A<0.55 -> 缺损事件
        self.A_EVENT = 0.55
        self.field_defect = bool(field_defect or A0 < self.A_EVENT)

    def _iop_of(self, B):
        """IOP 代数映射。"""
        return self.p["iop0"] + B * self.p["iop_b"]

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # RNFL(不可逆): 自然稀疏 + 眼压损伤(门控; 降眼压 -> glau_mult↓)
        dmg = (p["k_glaucoma"] * self._hill(R)
               * self.intervention.get("glau_mult", 1.0)
               * (self._iop_of(B) > self.IOP_OFF))
        dA = -(p["k_age"] * ag * 0.3 + dmg) * A
        # 房水失衡: 生成输入(beta 阻滞剂 -> k_B0_mult↓) - 流出
        #   (前列腺素/激光/手术 -> d_out_mult↑)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) \
             - p["d_out"] * self.intervention.get("d_out_mult", 1.0) * B
        # 损伤信号: IOP 驱动 - 清除
        iop = self._iop_of(B)
        drive = max(0.0, (iop - 21.0) / 10.0)
        dR = p["alpha_R"] * drive - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        iop = self._iop_of(B)
        traj = [(0.0, A, B, iop, R)]
        steps = int(t_end / dt)
        for _ in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if A < self.A_EVENT:
                self.field_defect = True    # 事件相变: 不可逆
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._iop_of(B), 1), R))
        return traj

    def attractor(self, t_end=8.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, iop, R = tr[-1]
        return iop, R, A, B


def find_separatrix(B_lo=0.10, B_hi=1.20, n=13, ag=2.0, years=10.0, **kw):
    """眼压深度扫描: B 越高 -> IOP 越高 -> RNFL 丢失越快。"""
    out = []
    for i in range(n):
        B0 = B_lo + (B_hi - B_lo) * i / (n - 1)
        m = GlaucomaMechanistic(A0=0.95, B0=B0, **kw)
        m.intervention["ag_mult"] = ag
        tr = m.simulate(t_end=years, dt=0.05)
        iop0, iop1 = tr[0][3], tr[-1][3]
        a1 = tr[-1][1]
        out.append((round(iop0, 1), round(a1, 2),
                    "事件" if a1 < 0.55 else ""))
    return out


def intervention_matrix(A0=0.75, B0=0.55, ag=2.0):
    """相位x干预效应矩阵(10 年 RNFL 终态 + 事件风险)。"""
    IVS = {
        "none":      {},
        "拉坦前列素":  {"d_out_mult": 1.6},              # 一线[处方]
        "噻吗洛尔":    {"k_B0_mult": 0.65},              # [处方]
        "激光小梁":    {"d_out_mult": 1.5},
        "综合目标眼压":  {"k_B0_mult": 0.65, "d_out_mult": 1.7},
    }
    rows = []
    for phase, A0_, B0_ in (("高眼压(RNFL 完好)", 0.85, 0.55),
                            ("早期青光眼(RNFL 部分丢失)", 0.65, 0.70)):
        base_m = GlaucomaMechanistic(A0=A0_, B0=B0_)
        base_m.intervention["ag_mult"] = ag
        row = {"phase": phase,
               "baseline_iop": round(base_m._iop_of(B0_), 1),
               "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = GlaucomaMechanistic(A0=A0_, B0=B0_, intervention=iv)
            iop_inf, _, a_inf, _ = m.attractor()
            row["effects"][name] = {
                "IOP_inf": round(iop_inf, 1),
                "RNFL_inf": round(a_inf * 100, 0),   # % 残余
                "defect": bool(m.field_defect),
                "controlled": bool(iop_inf < 18.0),
            }
        rows.append(row)
    return rows


def phase_advice(iop, vf_defect=None, age=None):
    """青光眼相期判定 + 干预排序(机制层)。

    iop: 眼压 (mmHg)。vf_defect 可选(视野缺损有无): **眼压不含视神经
    信息**——部分正常眼压青光眼 IOP<21 仍损伤; 高眼压症 IOP 高但神经
    完好。无视野检查时相位如实"未定"并建议做视野计+OCT(机制层产出
    下一步检查; '沉默的视小偷'——早筛的意义=事件前干预)。
    """
    ag = ag_from_age(age) if age else 1.0
    iop = float(iop)
    B0 = max(0.05, min(1.25, (iop - 10.0) / 22.0))
    A0 = 0.60 if vf_defect else 0.85
    base_m = GlaucomaMechanistic(A0=A0, B0=B0)
    base_m.intervention["ag_mult"] = ag
    IVS = {
        "拉坦前列素":  {"d_out_mult": 1.6},
        "噻吗洛尔":    {"k_B0_mult": 0.65},
        "激光小梁":    {"d_out_mult": 1.5},
        "综合目标眼压":  {"k_B0_mult": 0.65, "d_out_mult": 1.7},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = GlaucomaMechanistic(A0=A0, B0=B0, intervention=iv)
        iop_inf, _, a_inf, _ = m.attractor()
        if iop_inf < 18:
            verdict = "达标(目标眼压<18, 止损生效)"
        elif iop_inf < 21:
            verdict = "部分控制(未达目标眼压)"
        else:
            verdict = "控制不足(仍高眼压)"
        measures.append({"name": name, "IOP_inf": round(iop_inf, 1),
                         "RNFL_inf": round(a_inf * 100, 0),
                         "controlled": bool(iop_inf < 18.0),
                         "needs_rx": name in ("拉坦前列素", "噻吗洛尔"),
                         "verdict": verdict})
    stage = ("急性" if iop > 40 else "高眼压" if iop > 25 else
             "临界" if iop > 21 else "正常")
    if vf_defect is None:
        headline = ("眼压不含视神经信息(部分青光眼 IOP 正常): 建议做视野计"
                    "+OCT RNFL(沉默进展——缺损出现即不可逆, 早筛是唯一窗口)")
    elif vf_defect:
        headline = (f"视野缺损已发生({stage}): 神经损伤不可逆——目标眼压止损"
                    "防进一步丢失(需眼科处方)")
    else:
        headline = f"{stage}: 视神经尚完好, 干预目标是防止进入损伤通道"
    phase = ("视野缺损事件(不可逆)" if vf_defect else
             "神经状态未定(缺视野检查)" if vf_defect is None
             else "神经完好")
    return {"phase": phase, "iop_stage": stage, "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断, 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动青光眼定量链: ag <- ASR, 逐年承接。"""
    A, B, R = 0.95, 0.28, 0.10
    defect_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = GlaucomaMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        iop, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if defect_age is None and A < 0.55:
            defect_age = age
        out.append((age, round(iop, 1), round(A * 100, 0)))
        age += 1
    return out, defect_age


def _demo():
    print("== 1) 眼压深度扫描(B -> 10yr RNFL 残余) ==")
    for iop, a1, ev in find_separatrix():
        print(f"  IOP={iop} -> RNFL残余={a1 * 100:.0f}% {ev}")

    print("\n== 2) 相位x干预矩阵 ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线 IOP={row['baseline_iop']}")
        for name, e in row["effects"].items():
            print(f"    {name:<8} IOPinf={e['IOP_inf']} "
                  f"RNFL={e['RNFL_inf']}% 缺损={e['defect']} "
                  f"达标={e['controlled']}")

    print("\n== 3) 衰老驱动定量链 (ag <- ASR, 40->90 岁) ==")
    traj, dv = aging_trajectory(40, 90)
    print(f"  视野缺损事件年龄: {dv}")
    for age, iop, rnfl in traj:
        if age % 10 == 0 or (dv and age == dv):
            print(f"    {age}岁: IOP={iop} RNFL={rnfl}%")

    print("\n== 4) phase_advice 读出 ==")
    r1 = phase_advice(26.5, vf_defect=False, age=60)
    print("  IOP=26.5 神经完好:", r1["phase"], "|", r1["headline"][:50])
    r2 = phase_advice(20, age=60)
    print("  IOP=20 无视野:", r2["phase"])


if __name__ == "__main__":
    _demo()

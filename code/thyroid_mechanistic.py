#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""甲状腺机制层 — TSH-FT4 负反馈轴 + 双向疾病(第十三条件泛化)。

与前十二个"退化类"条件根本不同: 这是第一个**轴反馈类+双向**条件。

生物学骨架(下丘脑-垂体-甲状腺轴):
  状态: A 甲状腺功能储备(滤泡细胞, 归一) / B 抗体/刺激负荷
        (桥本=TPOAb 破坏性 / Graves=TRAb 刺激性, disorder 区分) /
        R 轴失调信号(TSH 偏离整合)
  - FT4 代数快变量(双向):
      hashimoto: FT4 = 0.55 + A*1.15 + replace*0.90 (替代=外源项)
      graves:    FT4 = 1.00 + B*0.85 * (1-anti_k)   (抗甲药抑制合成)
  - TSH 负反馈: TSH = 2.4*exp(-4.5*(FT4-1.2))
      (FT4 1.2 -> 2.4 正常 / 0.7 -> 23 临床甲减 / 1.8 -> 0.19 抑制)
  - 桥本语义: A 被自身免疫单调破坏(不可逆), 替代后 FT4 正常但破坏
    继续——**治标不治本, 终身监测**(相变语义: 替代可逆+病程不可逆)。
  - Graves 语义: **治疗性相变**(第九变体)——放射碘/手术治愈甲亢但
    不可逆转化为甲减, 需终身替代。
  - 衰老连接: ag -> 自身免疫负荷随龄上升(桥本患病率随龄升)。

临床锚点: FT4 0.8-1.8 ng/dL / TSH 0.45-4.5 mIU/L /
亚临床甲减(TSH>10 且 FT4 正常) / 桥本(TPOAb+) / Graves(TRAb+) /
左甲状腺素替代 / 甲巯咪唑 / 放射碘后甲减转化率 >50%(10 年)。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class ThyroidMechanistic:
    """TSH-FT4 轴模型。时间单位: 年(激素轴快-中速变量)。"""

    def __init__(self, params=None, disorder="hashimoto",
                 A0=None, B0=None, R0=0.10,
                 intervention=None, replace=0.0):
        p = {
            # 桥本: 免疫破坏(A 单调降) ; k_auto 为破坏率
            "k_auto": 0.45, "B50": 0.80,
            # 抗体/TRAb 负荷: 自身免疫输入(随龄) + 清除
            "k_B0": 1.10, "d_B": 2.5, "B_max": 1.50,
            # 轴失调: TSH 偏离驱动 + 清除(替代/抗甲药纠正后消退)
            "alpha_R": 1.20, "d_R": 3.0,
            "ft4_a": 0.95, "ft4_b": 0.85, "ft4_c": 0.45,
            "tsh_slope": 4.5, "tsh0": 2.4,
        }
        if params:
            p.update(params)
        self.p = p
        self.disorder = disorder   # "hashimoto" | "graves"
        if A0 is None:
            A0 = 0.95 if disorder == "hashimoto" else 0.90
        if B0 is None:
            B0 = 0.45 if disorder == "hashimoto" else 0.35
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.replace = float(replace)   # 左甲状腺素替代强度(0-1)
        # 临床相变阈(桥本): TSH>10 且 FT4<0.8 = 临床甲减(替代起点)
        self.TSH_ON, self.FT4_ON = 10.0, 0.80

    def _ft4_of(self, A, B):
        """FT4 代数映射(双向)。"""
        p = self.p
        if self.disorder == "graves":
            if self.intervention.get("ablate", 0.0) > 0:
                # 放射碘后: 腺体破坏, FT4 由残余 A 决定(甲减向相变)
                return p["ft4_c"] + A * p["ft4_a"] + self.replace * 0.55
            anti = self.intervention.get("anti_k", 0.0)   # 抗甲药抑制
            return max(0.10, 1.00 + B * p["ft4_b"] * (1.0 - anti)
                       - self.replace * 0.6)
        # hashimoto: A 决定 + 替代外源
        return p["ft4_c"] + A * p["ft4_a"] + self.replace * 0.55

    def _tsh_of(self, ft4):
        """TSH 负反馈(对数轴)。"""
        p = self.p
        return min(90.0, p["tsh0"] * pow(2.718281828,
                   -p["tsh_slope"] * (ft4 - 1.2)))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        if self.disorder == "graves":
            # A 不破坏(Graves 是刺激性); 放射碘 ablate=True 直接破坏
            dA = -p["k_auto"] * 1.2 * self.intervention.get("ablate", 0.0) * A
            dB = kB0 * ag * (1.0 - B / p["B_max"]) - p["d_B"] * B
        else:
            # 桥本: A 被抗体单调破坏(不可逆; 替代不阻止破坏)
            dA = -p["k_auto"] * self._hill(B) * A
            dB = kB0 * ag * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 轴失调: TSH 偏离正常带(0.45-4.5)驱动 + 纠正后消退
        tsh = self._tsh_of(self._ft4_of(A, B))
        dev = max(0.0, tsh / 4.5 - 1.0) + max(0.0, 0.45 / max(tsh, 0.01) - 1.0)
        dR = p["alpha_R"] * dev - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=8.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        ft4, tsh = self._ft4_of(A, B), self._tsh_of(self._ft4_of(A, B))
        traj = [(0.0, A, B, ft4, tsh, R)]
        steps = int(t_end / dt)
        for _ in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.05), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            ft4 = self._ft4_of(A, B)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(ft4, 3), round(self._tsh_of(ft4), 2), R))
        return traj

    def attractor(self, t_end=6.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, ft4, tsh, R = tr[-1]
        return ft4, tsh, R, A, B


def find_separatrix(disorder="hashimoto", A_lo=0.10, A_hi=0.95, n=13,
                    ag=2.0, years=8.0, **kw):
    """轴响应曲线: 残余功能 A 扫描 -> FT4/TSH(负反馈轴的定量形状)。"""
    out = []
    for i in range(n):
        A0 = A_lo + (A_hi - A_lo) * i / (n - 1)
        m = ThyroidMechanistic(disorder=disorder, A0=A0, B0=0.45, **kw)
        m.intervention["ag_mult"] = ag
        ft4, tsh, _, _, _ = m.attractor(t_end=years)
        out.append((round(A0, 2), round(ft4, 2), round(tsh, 1)))
    return out


def hysteresis_disorder(disorder="hashimoto", ag=2.0):
    """轴迟滞: 抗体上行 FT4 跌破临床阈 -> 替代纠正 FT4 但破坏不可逆
    (撤替代即回落)——替代可逆 + 病程不可逆的双轨。"""
    up, down = [], []
    b_grid = [0.10 + 0.13 * k for k in range(9)]
    for b in b_grid:                          # 上行(无替代)
        m = ThyroidMechanistic(disorder=disorder, B0=b, ag=ag
                               ) if False else None
        m = ThyroidMechanistic(disorder=disorder, B0=b)
        m.intervention["ag_mult"] = ag
        ft4, tsh, _, _, _ = m.attractor()
        up.append((round(b, 2), round(ft4, 2), round(tsh, 1)))
    for b in b_grid:                          # 下行: 替代替代(病理仍在)
        m = ThyroidMechanistic(disorder=disorder, B0=b, replace=0.55)
        m.intervention["ag_mult"] = ag
        ft4, tsh, _, _, _ = m.attractor()
        down.append((round(b, 2), round(ft4, 2), round(tsh, 1)))
    return up, down


def intervention_matrix(disorder="hashimoto", B0=None):
    """相位x干预效应矩阵。Graves 含治疗性相变(放射碘->甲减转化)。"""
    if disorder == "graves":
        IVS = {
            "none":    {},
            "甲巯咪唑":  {"k_B0_mult": 0.40},
            "放射碘":    {"ablate": 1.0, "k_B0_mult": 0.10},   # 治疗性相变
            "β阻滞剂":   {"k_B0_mult": 0.92},   # 症状性(不改变轴)
        }
    else:
        IVS = {
            "none":     {},
            "左甲状腺素":  {"replace": 0.55},
            "足量替代":   {"replace": 0.80},
            "单纯监测":   {},
        }
    rows = []
    if disorder == "hashimoto":
        states = (("早期(抗体阳性)", dict(B0=0.45)),
                  ("显性(腺体已破坏)", dict(A0=0.18, B0=0.80)))
    else:
        states = (("早期(抗体阳性)", dict(B0=0.35)),
                  ("显性(激素显著升高)", dict(B0=1.15)))
    for phase, kw0 in states:
        base_m = ThyroidMechanistic(disorder=disorder, **kw0)
        base_ft4 = base_m._ft4_of(base_m.A0, base_m.B0)   # 当前测量态
        base_tsh = base_m._tsh_of(base_ft4)
        row = {"phase": phase, "baseline_ft4": round(base_ft4, 2),
               "baseline_tsh": round(base_tsh, 1), "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = 2.0
            rep = iv.pop("replace", 0.0)
            m = ThyroidMechanistic(disorder=disorder, **kw0,
                                   intervention=iv, replace=rep)
            ft4, tsh, _, _, _ = m.attractor()
            row["effects"][name] = {
                "FT4": round(ft4, 2), "TSH": round(tsh, 1),
                "euthyroid": bool(0.8 <= ft4 <= 1.8 and 0.45 <= tsh <= 4.5),
            }
        rows.append(row)
    return rows


def phase_advice(ft4, tsh=None, disorder=None, age=None):
    """甲状腺轴相期判定 + 干预排序(双向)。

    ft4: 游离 T4 (ng/dL)。tsh 可选——**FT4 单独不含轴方向信息**:
    FT4 低 + TSH 高 = 中枢性定位桥本向; FT4 高 + TSH 低 = Graves 向。
    无 tsh 时方向如实"未定"并建议加测 TSH(机制层产出下一步检查)。
    disorder 未给时按方向推断并建议抗体确认(TPOAb/TRAb)。
    """
    ag = ag_from_age(age) if age else 1.0
    ft4 = float(ft4)
    # 方向判定
    if tsh is not None:
        tsh = float(tsh)
        if tsh > 4.5 and ft4 < 0.9:
            direction = "甲减向"
        elif tsh < 0.45 and ft4 > 1.6:
            direction = "甲亢向"
        elif tsh > 4.5:
            direction = "亚临床甲减向"
        elif tsh < 0.45:
            direction = "亚临床甲亢向"
        else:
            direction = "正常"
        dis = disorder or ("hashimoto" if "甲减" in direction else
                           "graves" if "甲亢" in direction else "hashimoto")
    else:
        direction = "未定"
        dis = disorder or "hashimoto"
    m = ThyroidMechanistic(disorder=dis, B0=0.60)
    m.intervention["ag_mult"] = ag
    if dis == "hashimoto":
        IVS = {"左甲状腺素": {"replace": 0.55}, "足量替代": {"replace": 0.80}}
    else:
        IVS = {"甲巯咪唑": {"k_B0_mult": 0.40},
               "放射碘": {"ablate": 1.0, "k_B0_mult": 0.10}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv)
        rep = iv.pop("replace", 0.0)
        ablate = iv.pop("ablate", 0.0)
        mm = ThyroidMechanistic(disorder=dis, B0=0.60, intervention=iv,
                                replace=rep)
        if ablate:
            mm.intervention["ablate"] = ablate
        f_inf, t_inf, _, _, _ = mm.attractor()
        eu = bool(0.8 <= f_inf <= 1.8 and 0.45 <= t_inf <= 4.5)
        if dis == "graves" and ablate:
            verdict = ("治疗性相变: 甲亢治愈但转化为甲减, 需终身替代"
                       if f_inf < 0.8 else "未转化(个体差异)")
        elif eu:
            verdict = "恢复正 常(激素轴回到正常带)"
        else:
            verdict = "部分纠正(未完全正常)"
        measures.append({"name": name, "FT4_inf": round(f_inf, 2),
                         "TSH_inf": round(t_inf, 1),
                         "euthyroid": eu, "verdict": verdict})
    clinical = (tsh is not None and tsh > 10 and ft4 < 0.8)
    if direction == "未定":
        headline = ("FT4 单独不含轴方向信息: 建议加测 TSH 判定甲减/甲亢向"
                    "(机制层需要读出)")
    elif dis == "hashimoto" and clinical:
        headline = (f"临床甲减({direction}): 甲状腺破坏不可逆但替代可逆——"
                    "左甲状腺素替代后需终身随访 TSH(需医生处方)")
    elif dis == "graves" and "甲亢" in direction:
        headline = ("Graves 甲亢向: 抗甲药物可逆控制; 放射碘为治疗性相变"
                    "(治愈但转化甲减, 需知情选择)")
    else:
        headline = f"{direction}: 干预目标是恢复轴平衡"
    if disorder is None and tsh is not None and direction != "正常":
        headline += "; 建议加测抗体(TPOAb/TRAb)确认病因"
    phase = f"{direction}({dis})" if direction != "未定" else "方向未定(缺 TSH)"
    return {"phase": phase, "direction": direction, "disorder": dis,
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断, 仅供参专, 请遵医嘱"}


def aging_trajectory(start_age=30, end_age=90, frailty=1.0,
                     disorder="hashimoto", intervention=None):
    """衰老驱动甲状腺定量链: ag <- ASR, 逐年承接。"""
    A, B, R = (0.95, 0.15, 0.05) if disorder == "hashimoto" else (0.90, 0.12, 0.05)
    hypo_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = ThyroidMechanistic(disorder=disorder, A0=A, B0=B, R0=R,
                               intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        ft4, tsh, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if hypo_age is None and tsh > 10 and ft4 < 0.8:
            hypo_age = age
        out.append((age, round(ft4, 2), round(tsh, 1)))
        age += 1
    return out, hypo_age


def _demo():
    print("== 1) 轴响应曲线(残余功能 A -> FT4/TSH, 负反馈形状) ==")
    for a0, ft4, tsh in find_separatrix():
        mark = "  <- 临床甲减" if tsh > 10 and ft4 < 0.8 else ""
        print(f"  A={a0:.2f} -> FT4={ft4} TSH={tsh}{mark}")

    print("\n== 2) 替代双轨(无替代 vs 替代, 同抗体负荷) ==")
    up, down = hysteresis_disorder()
    for (b, f_up, t_up), (_, f_dn, t_dn) in zip(up, down):
        print(f"  B={b:.2f}: 无替代 FT4={f_up}/TSH={t_up} | "
              f"替代 FT4={f_dn}/TSH={t_dn}")

    print("\n== 3) 相位x干预矩阵 ==")
    for dis in ("hashimoto", "graves"):
        for row in intervention_matrix(dis):
            print(f"  [{dis}|{row['phase']}] 基线 FT4={row['baseline_ft4']}"
                  f"/TSH={row['baseline_tsh']}")
            for name, e in row["effects"].items():
                print(f"    {name:<8} FT4={e['FT4']} TSH={e['TSH']} "
                      f"正常带={e['euthyroid']}")

    print("\n== 4) 衰老驱动定量链 (桥本, ag <- ASR, 30->90 岁) ==")
    traj, hypo = aging_trajectory(30, 90)
    print(f"  进入临床甲减年龄: {hypo}")
    for age, ft4, tsh in traj:
        if age % 10 == 0 or (hypo and age == hypo):
            print(f"    {age}岁: FT4={ft4} TSH={tsh}")

    print("\n== 5) phase_advice 双向读出 ==")
    r1 = phase_advice(0.6, tsh=15.0, age=60)
    print("  FT4=0.6/TSH=15:", r1["phase"], "|", r1["headline"][:60])
    r2 = phase_advice(2.0, tsh=0.05, age=40)
    print("  FT4=2.0/TSH=0.05:", r2["phase"], "|", r2["headline"][:60])
    r3 = phase_advice(1.2)
    print("  FT4=1.2 单项:", r3["phase"])


if __name__ == "__main__":
    _demo()

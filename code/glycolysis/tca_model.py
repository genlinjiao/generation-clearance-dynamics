"""TCA 循环（三羧酸循环）— 连接糖酵解与氧化磷酸化。

8 步酶促反应: 乙酰CoA + 3NAD⁺ + FAD + GDP + Pi → 2CO₂ + 3NADH + FADH₂ + GTP + CoA
每轮 TCA: 1 个乙酰CoA 氧化 → 3 NADH + 1 FADH₂ + 1 GTP
氧化磷酸化: 3 NADH → ~7.5 ATP; 1 FADH₂ → ~1.5 ATP (P/O 比)

表面组映射: 每个酶 = 场景实体(底物结合面 + 别构调节面)
  限速步: 柠檬酸合酶(CS) + 异柠檬酸脱氢酶(IDH) + α-酮戊二酸脱氢酶(αKGDH)
  调控: ATP/ADP 比 + NADH/NAD⁺ 比 + 底物可用性
"""
import math

# ── 酶浓度 (μM, 线粒体基质典型值) ──
E_CONC = {
    "CS":   3.0,   # 柠檬酸合酶
    "ACO":  2.0,   # 顺乌头酸酶
    "IDH":  1.5,   # 异柠檬酸脱氢酶(限速)
    "AKGDH": 1.0,  # α-酮戊二酸脱氢酶复合体(限速)
    "SCS":  2.0,   # 琥珀酰CoA合成酶
    "SDH":  3.0,   # 琥珀酸脱氢酶(复合体II)
    "FH":   3.0,   # 延胡索酸酶
    "MDH":  4.0,   # 苹果酸脱氢酶
}

# ── 反应参数 ──
# KM: mM; kcat: s⁻¹; 文献 BRENDA/Stryer/Lehninger
REACTIONS = [
    {"step": 1, "enzyme": "CS",    "sub": "AcCoA",  "prod": ["CIT"],
     "km": 0.01, "kcat": 8,   "nad": 0, "atp_eq": -1,
     "surface": "CoA 结合凹穴 + 草酰乙酸袋(双底物有序机制)"},
    {"step": 2, "enzyme": "ACO",   "sub": "CIT",    "prod": ["ICIT"],
     "km": 0.15, "kcat": 40,  "nad": 0, "atp_eq": 0,
     "surface": "铁硫簇(4Fe-4S)活性面"},
    {"step": 3, "enzyme": "IDH",   "sub": "ICIT",   "prod": ["AKG"],
     "km": 0.05, "kcat": 30,  "nad": 1, "atp_eq": 0,
     "surface": "异柠檬酸识别面 + ADP 别构激活面 + NADH 抑制面(限速)"},
    {"step": 4, "enzyme": "AKGDH", "sub": "AKG",    "prod": ["SCoA"],
     "km": 0.02, "kcat": 15,  "nad": 1, "atp_eq": 0,
     "surface": "三酶复合体通道面(硫辛酰胺臂摆动, 限速)"},
    {"step": 5, "enzyme": "SCS",   "sub": "SCoA",   "prod": ["SUC"],
     "km": 0.10, "kcat": 45,  "nad": 0, "atp_eq": 1,
     "surface": "GDP 结合面 + CoA 释放面"},
    {"step": 6, "enzyme": "SDH",   "sub": "SUC",    "prod": ["FUM"],
     "km": 0.30, "kcat": 20,  "nad": 0, "atp_eq": 0, "fad": 1,
     "surface": "复合体II膜嵌入面 + FAD 辅基面"},
    {"step": 7, "enzyme": "FH",    "sub": "FUM",    "prod": ["MAL"],
     "km": 0.20, "kcat": 60,  "nad": 0, "atp_eq": 0,
     "surface": "延胡索酸/苹果酸双口袋"},
    {"step": 8, "enzyme": "MDH",   "sub": "MAL",    "prod": ["OAA"],
     "km": 0.50, "kcat": 30, "nad": 1, "atp_eq": 0,
     "surface": "苹果酸氧化面 + NAD⁺ 结合面(产物抑制强)"},
]

METABOLITES = ["AcCoA", "CIT", "ICIT", "AKG", "SCoA", "SUC",
               "FUM", "MAL", "OAA"]

# 初始浓度 (mM, 线粒体基质生理典型值)
INIT = {
    "AcCoA": 0.10,   # 来自丙酮酸脱氢酶
    "CIT": 0.30,     # 柠檬酸
    "ICIT": 0.02,    # 异柠檬酸
    "AKG": 0.05,     # α-酮戊二酸
    "SCoA": 0.10,    # 琥珀酰CoA
    "SUC": 0.50,     # 琥珀酸
    "FUM": 0.05,     # 延胡索酸
    "MAL": 0.20,     # 苹果酸
    "OAA": 0.005,    # 草酰乙酸(极低, TCA 限速底物)
}


def rate(step_idx, sub_conc):
    """Michaelis-Menten: v = kcat·E·[S]/(KM+[S])。"""
    r = REACTIONS[step_idx]
    km, kcat = r["km"], r["kcat"]
    e = E_CONC[r["enzyme"]]
    return kcat * e * sub_conc / (km + sub_conc)


def derivatives(concs, accoa_supply=0.05):
    """TCA ODE 右端项。"""
    d = {m: 0.0 for m in METABOLITES}
    # 乙酰CoA 供应(来自丙酮酸脱氢酶, 糖酵解耦合)
    d["AcCoA"] += accoa_supply

    for si, r in enumerate(REACTIONS):
        sub = r["sub"]
        s_conc = max(concs.get(sub, 0.0), 0.0)
        v = rate(si, s_conc)
        d[sub] -= v
        prods = r["prod"]
        n_yield = r.get("yield", 1)
        for pr in prods:
            d[pr] += v / len(prods) * n_yield

    # OAA 消耗(CS 步骤共底物) — 循环中 OAA 是催化中间体
    v_cs = rate(0, max(concs.get("AcCoA", 0.0), 0.0))
    d["OAA"] -= v_cs
    # OAA 回补: 丙酮酸羧化酶(极低)
    d["OAA"] += 0.0001
    # OAA 降解(转氨基) — 防跑飞
    d["OAA"] -= 0.5 * concs.get("OAA", 0.0)

    # 循环守恒: 每步消耗的底物由上一步的产物补充
    # TCA 是循环: OAA + AcCoA → CIT → ... → OAA
    # 最后一步 MDH 产物 OAA 回到 CS 步骤

    return d


def simulate(t_end=600.0, dt=0.01, accoa_supply=0.05):
    """Euler 积分。"""
    concs = dict(INIT)
    n_steps = int(t_end / dt)
    trajectory = []
    for step in range(n_steps):
        d = derivatives(concs, accoa_supply)
        for m in METABOLITES:
            concs[m] = max(concs[m] + d[m] * dt, 0.0)
        concs["OAA"] = min(concs["OAA"], 1.0)
        if (step + 1) % int(1.0 / dt) == 0:
            trajectory.append({"t": round((step + 1) * dt, 0),
                               **{m: round(concs[m], 4) for m in METABOLITES}})
    return trajectory, concs


def nadh_production_rate(concs):
    """NADH 产生速率: 3 个 NAD⁺ 还原步骤(IDH+AKGDH+MDH)。"""
    return sum(rate(si, concs) for si in (2, 3, 7))


def rate(step_idx, sub_conc):
    r = REACTIONS[step_idx]
    km, kcat = r["km"], r["kcat"]
    e = E_CONC[r["enzyme"]]
    return kcat * e * sub_conc / (km + sub_conc)

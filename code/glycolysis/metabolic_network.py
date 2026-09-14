"""统一代谢网络 — 糖酵解 + PDH + TCA + 回补 + 乳酸出口。

设计原则: 每条通路 = 一组带文献锚点的反应(ODE)，
回补反应(anaplerosis)维持 TCA 中间体稳态，
出口反应(lactate/TCA sink)防止无限积累。
"""
import math

# ── 代谢物 ──
MET = [
    # 糖酵解
    "GLC", "G6P", "F6P", "F16BP", "DHAP", "GAP",
    "13BPG", "3PG", "2PG", "PEP", "PYR",
    # PDH 桥 + TCA
    "AcCoA", "CIT", "ICIT", "AKG", "SCoA",
    "SUC", "FUM", "MAL", "OAA",
    # 出口
    "LAC",
]

# ── 初始浓度 (mM, 生理典型值) ──
INIT = {
    "GLC": 5.0, "G6P": 0.10, "F6P": 0.10, "F16BP": 0.05,
    "DHAP": 0.02, "GAP": 0.02, "13BPG": 0.001,
    "3PG": 0.05, "2PG": 0.01, "PEP": 0.02, "PYR": 0.10,
    "AcCoA": 0.10, "CIT": 0.30, "ICIT": 0.02, "AKG": 0.05,
    "SCoA": 0.10, "SUC": 0.50, "FUM": 0.05, "MAL": 0.20,
    "OAA": 0.005, "LAC": 1.0,
}

# ── 酶浓度 (μM) ──
E = {
    "HK": 0.5, "PGI": 2.0, "PFK": 0.3, "ALDO": 1.0, "TPI": 0.5,
    "GAPDH": 5.0, "PGK": 2.0, "PGM": 1.0, "ENO": 2.0, "PK": 1.0,
    "PDH": 3.0, "LDH": 1.5,
    "CS": 3.0, "ACO": 0.12, "IDH": 1.5, "AKGDH": 1.0,
    "SCS": 2.0, "SDH": 1.5, "FH": 0.08, "MDH": 4.0,
    "PC": 1.5,   # 丙酮酸羧化酶(回补)
    "GluDH": 1.0, # 谷氨酸脱氢酶(AKG 回补)
}

# ── 反应表 ──
RXN = [
    # === 糖酵解 (10 步) ===
    {"id": "HK",    "sub": "GLC",   "prod": ["G6P"],   "km": 0.05, "kcat": 117,  "e": "HK"},
    {"id": "PGI",   "sub": "G6P",   "prod": ["F6P"],   "km": 0.30, "kcat": 350,  "e": "PGI"},
    {"id": "PFK",   "sub": "F6P",   "prod": ["F16BP"], "km": 0.10, "kcat": 90,   "e": "PFK"},
    {"id": "ALDO",  "sub": "F16BP", "prod": ["DHAP", "GAP"], "km": 0.03, "kcat": 8, "e": "ALDO", "yield": 2},
    {"id": "TPI",   "sub": "DHAP",  "prod": ["GAP"],   "km": 0.50, "kcat": 8000, "e": "TPI"},
    {"id": "GAPDH", "sub": "GAP",   "prod": ["13BPG"], "km": 0.09, "kcat": 120,  "e": "GAPDH"},
    {"id": "PGK",   "sub": "13BPG", "prod": ["3PG"],   "km": 0.30, "kcat": 250,  "e": "PGK"},
    {"id": "PGM",   "sub": "3PG",   "prod": ["2PG"],   "km": 0.20, "kcat": 800,  "e": "PGM"},
    {"id": "ENO",   "sub": "2PG",   "prod": ["PEP"],   "km": 0.04, "kcat": 200,  "e": "ENO"},
    {"id": "PK",    "sub": "PEP",   "prod": ["PYR"],   "km": 0.20, "kcat": 400,  "e": "PK"},
    # === PDH 桥 ===
    {"id": "PDH",   "sub": "PYR",   "prod": ["AcCoA"], "km": 0.10, "kcat": 30,   "e": "PDH"},
    # === LDH 出口 ===
    {"id": "LDH",   "sub": "PYR",   "prod": ["LAC"],   "km": 0.20, "kcat": 500,  "e": "LDH"},
    # === TCA 循环 (8 步) ===
    {"id": "CS",    "sub": "AcCoA", "prod": ["CIT"],   "km": 0.01, "kcat": 8,    "e": "CS",
     "co_sub": ("OAA", 0.02)},
    {"id": "ACO",   "sub": "CIT",   "prod": ["ICIT"],  "km": 0.15, "kcat": 40,   "e": "ACO"},
    {"id": "IDH",   "sub": "ICIT",  "prod": ["AKG"],   "km": 0.05, "kcat": 30,   "e": "IDH"},
    {"id": "AKGDH", "sub": "AKG",   "prod": ["SCoA"],  "km": 0.02, "kcat": 15,   "e": "AKGDH"},
    {"id": "SCS",   "sub": "SCoA",  "prod": ["SUC"],   "km": 0.10, "kcat": 45,   "e": "SCS"},
    {"id": "SDH",   "sub": "SUC",   "prod": ["FUM"],   "km": 0.30, "kcat": 20,   "e": "SDH"},
    {"id": "FH",    "sub": "FUM",   "prod": ["MAL"],   "km": 0.20, "kcat": 60,   "e": "FH"},
    {"id": "MDH",   "sub": "MAL",   "prod": ["OAA"],   "km": 0.50, "kcat": 30,   "e": "MDH"},
    # === 回补反应(anaplerosis) ===
    {"id": "PC",    "sub": "PYR",   "prod": ["OAA"],   "km": 0.80, "kcat": 5,    "e": "PC",
     "surface": "生物素辅基 + 乙酰CoA 别构激活"},
    {"id": "GluDH", "sub": "AKG",   "prod": ["SUC"],   "km": 0.50, "kcat": 40,   "e": "GluDH",
     "surface": "NADH/NAD⁺ 别构 + GTP 抑制"},
    # === OAA 出口(转氨基→天冬氨酸) ===
]

# ── OAA 降解(防跑飞; 转氨基→天冬氨酸) ──
OAA_DEG = 0.1

# ── 丙酮酸出口(LDH) ──
PYR_EXPORT = 0.05


def compute_rates(concs):
    """计算各步反应速率 (mM/s)。

    E 单位是 μM, kcat×E 给 μM/s → 除以 1000 转为 mM/s。
    """
    rates = []
    for r in RXN:
        s = max(concs.get(r["sub"], 0.0), 0.0)
        km, kcat = r["km"], r["kcat"]
        e = E.get(r["e"], 0.5)
        v = kcat * e * s / (km + s) / 1000.0 if (km + s) > 0 else 0.0
        # CS 共底物(OAA)
        if r.get("co_sub"):
            co_name, co_km = r["co_sub"]
            co = max(concs.get(co_name, 0.0), 0.0)
            v *= co / (co_km + co)
        rates.append(v)
    return rates


def derivatives(concs):
    rates = compute_rates(concs)
    d = {m: 0.0 for m in MET}

    # 外源葡萄糖
    d["GLC"] += 0.01 * (5.0 - concs.get("GLC", 0.0))  # 血液葡萄糖恒定供应

    for si, r in enumerate(RXN):
        v = rates[si]
        d[r["sub"]] -= v
        prods = r["prod"]
        n_y = r.get("yield", 1)
        for p in prods:
            d[p] += v * n_y / len(prods)

    # 丙酮酸出口
    d["PYR"] -= PYR_EXPORT * concs.get("PYR", 0.0)
    # 乳酸出口(MCT 转运体)
    d["LAC"] -= 1.0 * concs.get("LAC", 0.0)  # MCT 转运体外排

    # OAA 降解(防跑飞)
    d["OAA"] -= OAA_DEG * concs.get("OAA", 0.0)

    return d


def simulate(t_end=3600.0, dt=0.01):
    concs = dict(INIT)
    n_steps = int(t_end / dt)
    traj = [{"t": 0, **{m: round(concs[m], 4) for m in MET}}]
    for step in range(n_steps):
        d = derivatives(concs)
        for m in MET:
            concs[m] = max(concs[m] + d[m] * dt, 0.0)
        concs["OAA"] = min(concs["OAA"], 1.0)
        # 生理范围钳制(防数值跑飞)
        CLAMP = {"GLC": 10, "G6P": 10, "F6P": 5, "F16BP": 10,
                 "DHAP": 5, "GAP": 5, "13BPG": 10, "3PG": 10,
                 "2PG": 10, "PEP": 10, "PYR": 5,
                 "AcCoA": 5, "CIT": 5, "ICIT": 5, "AKG": 5,
                 "SCoA": 5, "SUC": 10, "FUM": 5, "MAL": 10,
                 "LAC": 30}
        for m, mx in CLAMP.items():
            concs[m] = min(concs[m], mx)
        if (step + 1) % int(1.0 / dt) == 0:
            traj.append({"t": round((step + 1) * dt, 1),
                         **{m: round(concs[m], 4) for m in MET}})
    return traj, concs


def steady_fluxes(concs):
    return compute_rates(concs)

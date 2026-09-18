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
    # 脂肪酸 β 氧化
    "FFA",          # 游离脂肪酸(棕榈酸 C16 代表)
    # 氨基酸转氨
    "ALA", "GLU", "ASP",
    # 戊糖磷酸通路 (PPP)
    "Ru5P", "NADPH",
    # 酮体 (β-羟基丁酸/乙酰乙酸合计)
    "KB",
    # 脂质池(DNL 产物, 肝内甘油三酯 C16 等效——慢病跨层桥)
    "LIP",
    # 乙醇支路(酒精供能态——DDI 场景)
    "ETOH", "ACE",
]

# ── 初始浓度 (mM, 生理典型值) ──
INIT = {
    "GLC": 5.0, "G6P": 0.10, "F6P": 0.10, "F16BP": 0.05,
    "DHAP": 0.02, "GAP": 0.02, "13BPG": 0.001,
    "3PG": 0.05, "2PG": 0.01, "PEP": 0.02, "PYR": 0.10,
    "AcCoA": 0.10, "CIT": 0.30, "ICIT": 0.02, "AKG": 0.05,
    "SCoA": 0.10, "SUC": 0.50, "FUM": 0.05, "MAL": 0.20,
    "OAA": 0.005, "LAC": 1.0,
    "FFA": 0.30,
    "ALA": 0.30, "GLU": 3.0, "ASP": 0.10,
    "Ru5P": 0.05, "NADPH": 0.10,
    "KB": 0.05,
    "LIP": 1.0,   # 肝脂初始 ~1%(正常 <5%)
    "ETOH": 0.0,
    "ACE": 0.10,
}

# ── 酶浓度 (μM) ──
E = {
    "HK": 0.5, "PGI": 2.0, "PFK": 0.55, "ALDO": 15.0, "TPI": 0.5,
    "GAPDH": 5.0, "PGK": 2.0, "PGM": 1.0, "ENO": 2.0, "PK": 1.0,
    "PDH": 3.0, "LDH": 1.5,
    "CS": 3.0, "ACO": 0.65, "IDH": 1.5, "AKGDH": 2.5,
    "SCS": 2.0, "SDH": 3.0, "FH": 1.0, "MDH": 2.0,
    "PC": 7.0,   # 丙酮酸羧化酶(回补; 肿瘤 PC/TCA 文献 5-20%)
    "GluDH": 0.5, # 谷氨酸脱氢酶(AKG 回补)
    # 脂肪酸 β 氧化
    "BOX": 1.0,   # β 氧化酶复合体(棕榈酸→8 AcCoA)
    # 氨基酸转氨
    "ALT": 0.1,   # 丙氨酸转氨酶(Ala→PYR)
    "GDH": 0.3,   # 谷氨酸脱氢酶(GLU→AKG)
    "AST": 0.1,   # 天冬氨酸转氨酶(ASP→OAA)
    # 戊糖磷酸通路
    "G6PD": 0.25, # G6P 脱氢酶(G6P→Ru5P, 产 NADPH; 文献肿瘤 PPP 占糖流 5-30%)
    "TKT": 1.5,   # 转酮醇酶(Ru5P→F6P+GAP 回糖酵解)
    # 酮体生成
    "HMGCS": 6.0, # HMG-CoA 合成酶(AcCoA 溢出→酮体, fasting 主出口)
    # 脂肪酸合成(DNL——慢病跨层: 肝脂沉积机制来源)
    "FAS": 1.0,   # ACLY/ACC/FAS 复合体(8 AcCoA→棕榈酸 C16; SREBP-1c 胰岛素诱导)
    "ADH": 2.0,
    "EST": 1.0,   # 脂肪酸摄取酯化(DGAT)复合体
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
    # === 脂肪酸 β 氧化 ===
    {"id": "BOX",   "sub": "FFA",   "prod": ["AcCoA"], "km": 0.20, "kcat": 12,   "e": "BOX", "yield": 8,
     "surface": "线粒体内膜 + 肉碱穿梭限速"},
    # === 氨基酸转氨(TCA 入口) ===
    {"id": "ALT",   "sub": "ALA",   "prod": ["PYR"],   "km": 0.30, "kcat": 250,  "e": "ALT",
     "surface": "PLP 辅酶 + 丙氨酸-葡萄糖循环"},
    {"id": "GDH",   "sub": "GLU",   "prod": ["AKG"],   "km": 1.00, "kcat": 45,   "e": "GDH",
     "surface": "NAD⁺/NADH 双底物 + ADP 激活/GTP 抑制"},
    {"id": "AST",   "sub": "ASP",   "prod": ["OAA"],   "km": 0.20, "kcat": 300,  "e": "AST",
     "surface": "PLP 辅酶 + 苹果酸-天冬氨酸穿梭"},
    # === 戊糖磷酸通路 (PPP) ===
    {"id": "G6PD",  "sub": "G6P",   "prod": ["Ru5P", "NADPH"], "km": 0.10, "kcat": 300, "e": "G6PD",
     "surface": "NADP⁺/NADPH 比率调控 + 氧化应激诱导", "prod_mult": [1.0, 1.0]},
    {"id": "TKT",   "sub": "Ru5P",  "prod": ["F6P", "GAP"], "km": 0.15, "kcat": 180,  "e": "TKT",
     "surface": "TPP 辅酶 + 非氧化相可逆", "sub_n": 3, "prod_mult": [2.0, 1.0]},
    # === 酮体生成(AcCoA 溢出出口) ===
    {"id": "KET",   "sub": "AcCoA", "prod": ["KB"],    "km": 0.35, "kcat": 8,    "e": "HMGCS",
     "surface": "HMG-CoA 合成酶 + 胰高血糖素诱导/胰岛素抑制", "sub_n": 2},
    # === 脂肪酸合成 DNL(de novo lipogenesis——肝脂沉积机制来源) ===
    {"id": "DNL",   "sub": "AcCoA", "prod": ["LIP"],   "km": 0.15, "kcat": 25,   "e": "FAS", "sub_n": 8,
     "surface": "ACLY/ACC/FAS 复合体 + SREBP-1c 胰岛素诱导 + NADPH 依赖(PPP 耦合)"},
    {"id": "EST",   "sub": "FFA",   "prod": ["LIP"],   "km": 0.30, "kcat": 12,   "e": "EST", "sub_n": 1,
     "surface": "脂肪酸摄取酯化(DGAT)——NAFLD 肝脂主来源(~60%); IR 时肝脏摄取酯化增强"},
    # === OAA 出口(转氨基→天冬氨酸) ===
]

# ── OAA 降解(防跑飞; 转氨基→天冬氨酸) ──
OAA_DEG = 0.5

# 脂质池 VLDL 输出速率(1/s)——慢时间常数(肝脂不自发消退)
LIP_DEG = 0.005

# ── 丙酮酸出口(LDH) ──
PYR_EXPORT = 0.05


def compute_rates(concs, pdh_scale=1.0, box_scale=1.0, ket_scale=1.0, ir_scale=0.0,
                 fas_mult=1.0, etoh_dose=0.0, dt_scale=1.0):
    """计算各步反应速率 (mM/s)。

    E 单位是 μM, kcat×E 给 μM/s → 除以 1000 转为 mM/s。
    pdh_scale: PDH 活性倍数(PDK 磷酸化抑制的逆, HIF-1α/PDK 轴)。
    box_scale: β 氧化活性倍数(严格需氧——NAD⁺/FAD 再生依赖呼吸链)。
    ket_scale: 酮体生成活性倍数(胰岛素抑制/胰高血糖素诱导 HMGCS)。
    ir_scale: 胰岛素抵抗程度(0=正常 → 1=完全 IR)——FAS/DNL 经 SREBP-1c
              上调(高胰岛素血症), 慢病跨层桥(NAFLD 肝脂沉积机制来源)。
    """
    rates = []
    for r in RXN:
        s = max(concs.get(r["sub"], 0.0), 0.0)
        km, kcat = r["km"], r["kcat"]
        e = E.get(r["e"], 0.5)
        if r["id"] == "PDH":
            e *= pdh_scale
        elif r["id"] == "BOX":
            e *= box_scale
        elif r["id"] == "KET":
            e *= ket_scale
        elif r["id"] == "DNL":
            e *= (1.0 + ir_scale * 4.0)   # IR→高胰岛素血症→SREBP-1c 上调 DNL(通量 3-5x, 文献同位素实测)
        if r["id"] == "DNL":
            e *= fas_mult   # 糖负荷→ChREBP/SREBP-1c 转录响应(high_carb 1.4/keto 0.6)
        elif r["id"] == "EST":
            e *= (1.0 + ir_scale * 2.0)   # IR→肝脏 FFA 摄取酯化增强
            e *= fas_mult   # ChREBP 同上调整个脂肪合成程序(EST 为肝脂主来源 ~85%)
        v = kcat * e * s / (km + s) / 1000.0 if (km + s) > 0 else 0.0
        # CS 共底物(OAA)
        if r.get("co_sub"):
            co_name, co_km = r["co_sub"]
            co = max(concs.get(co_name, 0.0), 0.0)
            v *= co / (co_km + co)
        rates.append(v)
    return rates


def derivatives(concs, pdh_scale=1.0, box_scale=1.0, ket_scale=1.0,
                ffa_rate=0.02, ffa_target=0.30, glc_target=5.0, ir_scale=0.0,
                fas_mult=1.0, etoh_dose=0.0, dt_scale=1.0):
    rates = compute_rates(concs, pdh_scale, box_scale, ket_scale, ir_scale, fas_mult)
    d = {m: 0.0 for m in MET}

    # 外源葡萄糖
    # IR 态: 肝糖输出不受胰岛素抑制→血糖稳态上移; 脂库 IR→脂解不受抑→FFA 上移
    glc_eff = glc_target + ir_scale * 6.0      # 5→11 mM(IR 高血糖)
    ffa_eff = ffa_target + ir_scale * 0.5      # 0.30→0.80 mM(肥胖 IR 脂解)
    d["GLC"] += 0.01 * (glc_eff - concs.get("GLC", 0.0))  # 血糖恒定(两态均被维持)
    # 外源供应: 脂肪酸(脂库动员——胰岛素抑制/禁食激活) + 氨基酸(蛋白周转)
    ffa_rate_eff = ffa_rate + ir_scale * 0.05  # 脂解通量同步放大(0.02→0.07)
    d["FFA"] += ffa_rate_eff * (ffa_eff - concs.get("FFA", 0.0))
    d["ALA"] += 0.03 * (0.30 - concs.get("ALA", 0.0))
    d["GLU"] += 0.01 * (3.0 - concs.get("GLU", 0.0))
    d["ASP"] += 0.06 * (0.10 - concs.get("ASP", 0.0))
    # NADPH 消费(生物合成汇: 脂肪酸合成/谷胱甘肽还原)
    d["NADPH"] -= 0.06 * concs.get("NADPH", 0.0)

    for si, r in enumerate(RXN):
        v = rates[si]
        d[r["sub"]] -= v * r.get("sub_n", 1)
        prods = r["prod"]
        n_y = r.get("yield", 1)
        mult = r.get("prod_mult")
        if mult:
            for p, w in zip(prods, mult):
                d[p] += v * w
        else:
            for p in prods:
                d[p] += v * n_y / len(prods)

    # 丙酮酸出口
    d["PYR"] -= PYR_EXPORT * concs.get("PYR", 0.0)
    # 乳酸出口(MCT 转运体)
    d["LAC"] -= 1.0 * concs.get("LAC", 0.0)  # MCT 转运体外排
    # 酮体出口(入血循环供肝外组织)
    d["KB"] -= 0.5 * concs.get("KB", 0.0)

    # OAA 降解(防跑飞)
    d["OAA"] -= OAA_DEG * concs.get("OAA", 0.0)

    # 脂质池 VLDL 慢输出(肝脂唯一的生理出口——肝脂不会自发快速消退)
    d["LIP"] -= LIP_DEG * concs.get("LIP", 0.0)
    # 乙醇外源输入(饮酒场景: etoh_dose>0) + 乙酸出口(TCA/尿排)
    d["ETOH"] += etoh_dose * dt_scale - 0.30 * concs.get("ETOH", 0.0)
    d["ACE"] -= 0.20 * concs.get("ACE", 0.0)

    return d


def simulate(t_end=3600.0, dt=0.01, pdh_scale=1.0, box_scale=1.0,
             ket_scale=1.0, ffa_rate=0.02, ffa_target=0.30, glc_target=5.0,
             ir_scale=0.0, fas_mult=1.0, etoh_dose=0.0, dt_scale=1.0):
    concs = dict(INIT)
    n_steps = int(t_end / dt)
    traj = [{"t": 0, **{m: round(concs[m], 4) for m in MET}}]
    for step in range(n_steps):
        d = derivatives(concs, pdh_scale, box_scale, ket_scale,
                        ffa_rate, ffa_target, glc_target, ir_scale, fas_mult,
                        etoh_dose, dt_scale)
        for m in MET:
            concs[m] = max(concs[m] + d[m] * dt, 0.0)
        concs["OAA"] = min(concs["OAA"], 1.0)
        # 生理范围钳制(防数值跑飞)
        CLAMP = {"GLC": 10, "G6P": 10, "F6P": 5, "F16BP": 10,
                 "DHAP": 5, "GAP": 5, "13BPG": 10, "3PG": 10,
                 "2PG": 10, "PEP": 10, "PYR": 5,
                 "AcCoA": 5, "CIT": 5, "ICIT": 5, "AKG": 5,
                 "SCoA": 5, "SUC": 10, "FUM": 5, "MAL": 10,
                 "LAC": 30, "FFA": 2, "ALA": 5, "GLU": 10,
                 "ASP": 2, "Ru5P": 2, "NADPH": 2, "KB": 5, "LIP": 30}
        for m, mx in CLAMP.items():
            concs[m] = min(concs[m], mx)
        if (step + 1) % int(1.0 / dt) == 0:
            traj.append({"t": round((step + 1) * dt, 1),
                         **{m: round(concs[m], 4) for m in MET}})
    return traj, concs


def steady_fluxes(concs, pdh_scale=1.0, box_scale=1.0, ket_scale=1.0, ir_scale=0.0,
                  fas_mult=1.0, etoh_dose=0.0, dt_scale=1.0):
    return compute_rates(concs, pdh_scale, box_scale, ket_scale, ir_scale, fas_mult)


# ── 碳平衡审计(regression 防回归) ──
# 各代谢物碳原子数(酮体按乙酰乙酸 C4, β氧化底物 FFA 按棕榈酸 C16)
_CARBON = {"GLC": 6, "G6P": 6, "F6P": 6, "F16BP": 6, "DHAP": 3, "GAP": 3,
           "13BPG": 3, "3PG": 3, "2PG": 3, "PEP": 3, "PYR": 3,
           "AcCoA": 2, "CIT": 6, "ICIT": 6, "AKG": 5, "SCoA": 4,
           "SUC": 4, "FUM": 4, "MAL": 4, "OAA": 4,
           "LAC": 3, "FFA": 16, "ALA": 3, "GLU": 5, "ASP": 4,
           "Ru5P": 5, "NADPH": 0, "KB": 4, "LIP": 16}
# 合法 CO2 差额: 正=放碳(脱羧), 负=固碳(PC 羧化)
_CO2_DELTA = {"PDH": 1, "IDH": 1, "AKGDH": 1, "G6PD": 1, "GluDH": 1,
              "PC": -1}
# 生理范围关键项(校准判据)
_AUDIT_KEY = {"CIT": (0.1, 0.5), "FUM": (0.1, 0.5), "AcCoA": (0.01, 0.5),
              "KB": (0.005, 1.0), "NADPH": (0.05, 0.5), "FFA": (0.05, 0.5),
              "OAA": (0.001, 0.1), "GLU": (0.5, 5.0), "ALA": (0.05, 0.5),
              "ASP": (0.02, 0.2), "G6P": (0.001, 5), "F6P": (0.01, 5),
              "F16BP": (0.001, 5), "PYR": (0.001, 1)}


def carbon_audit(t_end=3000.0, dt=0.02):
    """零钳制 + 碳平衡审计 — 防回归检查。

    检查项:
    1. 稳态残差: 稳态时全部代谢物 |d[m]/dt| 低于容差
    2. 钳制: 无代谢物顶在生理上限(钳制被顶住 = 隐藏的碳汇/源)
    3. 化学计量碳守恒: 每个反应的底物碳 = 产物碳 + 合法 CO2 差额
       (曾在此项抓出 TKT 1×C5→C6+C3 凭空造碳)
    4. 生理范围: 关键代谢物稳态浓度落入文献区间

    返回 dict: passed 总判定 + 四项明细。
    """
    traj, c = simulate(t_end=t_end, dt=dt)
    fx = steady_fluxes(c)
    ids = [r["id"] for r in RXN]
    d = dict(zip(ids, fx))

    # 1. 稳态残差
    dv = derivatives(c)
    residual = max(abs(v) for v in dv.values())

    # 2. 钳制
    clamped = [m for m, mx in
               {"GLC": 10, "G6P": 10, "F6P": 5, "F16BP": 10, "DHAP": 5,
                "GAP": 5, "13BPG": 10, "3PG": 10, "2PG": 10, "PEP": 10,
                "PYR": 5, "AcCoA": 5, "CIT": 5, "ICIT": 5, "AKG": 5,
                "SCoA": 5, "SUC": 10, "FUM": 5, "MAL": 10, "LAC": 30,
                "FFA": 2, "ALA": 5, "GLU": 10, "ASP": 2, "Ru5P": 2,
                "NADPH": 2, "KB": 5, "LIP": 30}.items() if c[m] >= mx * 0.999]

    # 3. 化学计量碳守恒(静态)
    bad_stoich = []
    for r in RXN:
        sub_c = _CARBON.get(r["sub"], 0) * r.get("sub_n", 1)
        if r.get("co_sub"):
            sub_c += _CARBON.get(r["co_sub"][0], 0)
        prods = r["prod"]
        mult = r.get("prod_mult")
        if mult:
            prod_c = sum(_CARBON.get(p, 0) * w for p, w in zip(prods, mult))
        else:
            n_y = r.get("yield", 1)
            prod_c = sum(_CARBON.get(p, 0) * n_y / len(prods) for p in prods)
        # 底物碳 − 产物碳 = 合法 CO2 差额(脱羧正/固碳负, 见 _CO2_DELTA)
        delta = sub_c - prod_c
        allowed = _CO2_DELTA.get(r["id"], 0)
        if abs(delta - allowed) > 1e-9:
            bad_stoich.append((r["id"], round(delta, 3)))

    # 4. 生理范围
    out_of_range = [(m, c[m]) for m, (lo, hi) in _AUDIT_KEY.items()
                    if not lo <= c[m] <= hi]

    passed = (residual < 1e-3 and not clamped and not bad_stoich
              and not out_of_range)
    return {"passed": passed, "residual": residual,
            "clamped": clamped, "bad_stoich": bad_stoich,
            "out_of_range": out_of_range}


# Warburg 对比的状态表: (名称, pdh_scale, box_scale)
_WARBURG_STATES = [
    ("有氧氧化态(PDH满活)", 10.0, 1.0),
    ("Warburg基线",          1.0, 1.0),
    ("缺氧态(PDK抑制95%)",   0.05, 0.1),
]

_RXN_IDS = ["HK","PGI","PFK","ALDO","TPI","GAPDH","PGK","PGM","ENO","PK",
            "PDH","LDH","CS","ACO","IDH","AKGDH","SCS","SDH","FH","MDH",
            "PC","GluDH","BOX","ALT","GDH","AST","G6PD","TKT","KET","DNL","EST"]


def warburg_comparison(t_end=3000.0, dt=0.02):
    """Warburg 效应量化 — 有氧/缺氧态对比 (LDH vs PDH 通量)。

    基线酶参数(E_PDH=3/E_LDH=1.5)本身偏向糖酵解表型(Warburg)。
    有氧氧化态以 pdh_scale=10 对冲(PDK 完全抑制→PDH 满活);
    缺氧态 pdh_scale=0.05(PDK 抑制 95%)且 box_scale=0.1
    (β氧化严格需氧, 呼吸链受限时同步塌缩)。

    返回逐态 dict 列表: PDH/LDH 通量、LDH/PDH 比、葡萄糖摄入(HK)、
    TCA 通量(CS)、PYR/LAC/CIT 稳态浓度。
    """
    rows = []
    for name, ps, bs in _WARBURG_STATES:
        _, c = simulate(t_end=t_end, dt=dt, pdh_scale=ps, box_scale=bs)
        fx = steady_fluxes(c, ps, bs)
        d = dict(zip(_RXN_IDS, fx))
        rows.append({
            "state": name, "pdh_scale": ps, "box_scale": bs,
            "pdh": d["PDH"], "ldh": d["LDH"],
            "ldh_pdh": d["LDH"] / max(d["PDH"], 1e-9),
            "glucose_uptake": d["HK"], "tca": d["CS"], "box": d["BOX"],
            "pyr": c["PYR"], "lac": c["LAC"], "cit": c["CIT"], "kb": c["KB"],
        })
    return rows


# fed/fasting 两态: (名称, 状态参数)
_NUTRITIONAL_STATES = [
    ("Fed态(胰岛素主导)",
     dict(ket_scale=0.3, ffa_rate=0.005, ffa_target=0.15, pdh_scale=2.0)),
    ("Fasting态(胰高血糖素主导)",
     dict(ket_scale=2.0, ffa_rate=0.06, ffa_target=0.60, pdh_scale=0.5)),
]


def nutritional_comparison(t_end=3000.0, dt=0.02):
    """fed/fasting 两态对比 — 胰岛素/胰高血糖素轴量化。

    fed: 胰岛素抑制脂解(FFA 供应降)与酮体生成(HMGCS 压低),
         同时促进 PDH 活性(去磷酸化)——葡萄糖是主力燃料。
    fasting: 胰高血糖素激活脂解(FFA 供应升)与酮体生成,
         PDK 上调压制 PDH——脂肪酸成为主力燃料, 酮体输出。

    返回逐态 dict: GLC/FFA/KB 浓度, BOX/KET/PDH/CS 通量。
    """
    rows = []
    for name, kw in _NUTRITIONAL_STATES:
        _, c = simulate(t_end=t_end, dt=dt, **kw)
        fx = steady_fluxes(c, kw.get("pdh_scale", 1.0), 1.0,
                           kw.get("ket_scale", 1.0))
        d = dict(zip(_RXN_IDS, fx))
        rows.append({
            "state": name, "glc": c["GLC"], "ffa": c["FFA"], "kb": c["KB"],
            "box": d["BOX"], "ket": d["KET"], "pdh": d["PDH"], "cs": d["CS"],
        })
    return rows


# 状态开关矩阵: 两轴因子化(Warburg 轴×营养轴), 组合 pdh_scale = 两轴乘积
_WARBURG_AXIS = {
    "有氧":    dict(pdh=10.0, box=1.0),
    "Warburg": dict(pdh=1.0,  box=1.0),
    "缺氧":    dict(pdh=0.05, box=0.1),
}
_NUTRI_AXIS = {
    "Fed":     dict(ket=0.3, ffa_rate=0.005, ffa_target=0.15, pdh_n=2.0),
    "Fasting": dict(ket=2.0, ffa_rate=0.06,  ffa_target=0.60, pdh_n=0.5),
}


def state_matrix(t_end=3000.0, dt=0.02):
    """3×2=6 态全景 — Warburg 轴×营养轴组合。

    每态 = Warburg 因子(有氧/Warburg/缺氧) × 营养因子(Fed/Fasting)。
    典型语义: 有氧Fed=正常餐后; 有氧Fasting=正常禁食(酮体供能);
    WarburgFed=肿瘤细胞(Warburg 表型); 缺氧Fed=肿瘤缺氧区(乳酸最大);
    缺氧Fasting=缺血+禁食(极端态)。

    返回逐态 dict: PDH/LDH 通量与比, BOX/KET 通量, KB/LAC/CIT 浓度。
    """
    rows = []
    for wname, w in _WARBURG_AXIS.items():
        for nname, n in _NUTRI_AXIS.items():
            kw = dict(pdh_scale=w["pdh"] * n["pdh_n"], box_scale=w["box"],
                      ket_scale=n["ket"], ffa_rate=n["ffa_rate"],
                      ffa_target=n["ffa_target"])
            _, c = simulate(t_end=t_end, dt=dt, **kw)
            fx = steady_fluxes(c, kw["pdh_scale"], kw["box_scale"],
                               kw["ket_scale"])
            d = dict(zip(_RXN_IDS, fx))
            rows.append({
                "state": f"{wname}×{nname}",
                "pdh": d["PDH"], "ldh": d["LDH"],
                "ldh_pdh": d["LDH"] / max(d["PDH"], 1e-9),
                "box": d["BOX"], "ket": d["KET"],
                "kb": c["KB"], "lac": c["LAC"], "cit": c["CIT"],
            })
    return rows


# IR 慢病态: (名称, ir_scale)——胰岛素抵抗轴(跨层桥: NAFLD/糖尿病)
_IR_STATES = [
    ("正常态(ir=0)",        0.0),
    ("IR轻度(ir=0.5)",      0.5),
    ("IR完全(ir=1.0)",      1.0),
]


def ir_comparison(t_end=3000.0, dt=0.02):
    """胰岛素抵抗(IR)三态对比 — 慢病跨层桥(NAFLD/2型糖尿病机制来源)。

    IR 轴的三个机制效应(均有文献依据):
      1. 肝糖输出不受胰岛素抑制 → 血糖稳态上移(GLC_target 5→11 mM)
      2. 脂库脂解不受抑制 → FFA 供应上移(0.30→0.80 mM)
      3. 高胰岛素血症 → SREBP-1c 上调 DNL ~3x(肝脂沉积加速)

    跨层输出: LIP 稳态(肝脂分数等效) 与 DNL 通量——对接
    two_population_balance 的 NAFLD 实例(机制推导 vs 文献拟合的
    校准方向反转验证)。

    返回逐态 dict: GLC/FFA/LIP 浓度, DNL/BOX/KET/HK 通量。
    """
    rows = []
    for name, ir in _IR_STATES:
        _, c = simulate(t_end=t_end, dt=dt, ir_scale=ir)
        fx = steady_fluxes(c, ir_scale=ir)
        d = dict(zip(_RXN_IDS + ["DNL"], fx))
        rows.append({
            "state": name, "ir_scale": ir,
            "glc": c["GLC"], "ffa": c["FFA"], "lip": c["LIP"],
            "dnl": d["DNL"], "box": d["BOX"], "ket": d["KET"],
            "glucose_uptake": d["HK"],
        })
    return rows


def ketogenic_window(t_end=3000.0, dt=0.02):
    """生酮窗口实验 — Warburg 细胞在血糖递减下的通量再分配。

    干预语义: 生酮饮食(KD) = fasting 内分泌态(酮体生成激活/脂解动员)
    + 血糖供应目标递减(宿主糖异生防御被 KD 净压低的模型化)。
    核心问题: PDH 受压的 Warburg 细胞, 血糖剥夺能否将其饿死?

    返回逐档: GLC/HK/PDH/8×BOX/CS/CIT/KB 与葡萄糖依赖比
    (PDH 占 AcCoA 总输入的份额)。
    """
    rows = []
    base = dict(pdh_scale=0.5, box_scale=1.0, ket_scale=2.0,
                ffa_rate=0.06, ffa_target=0.60)  # Warburg×Fasting
    for name, gt in [("正常血糖(5.0)", 5.0), ("KD 中期(2.5)", 2.5),
                     ("KD 强化(1.0)", 1.0)]:
        _, c = simulate(t_end=t_end, dt=dt, glc_target=gt, **base)
        fx = steady_fluxes(c, base["pdh_scale"], base["box_scale"],
                           base["ket_scale"])
        d = dict(zip(_RXN_IDS, fx))
        g_in, f_in = d["PDH"], 8 * d["BOX"]
        rows.append({
            "state": name, "glc": c["GLC"], "hk": d["HK"],
            "ldh": d["LDH"], "box8": f_in, "cs": d["CS"],
            "cit": c["CIT"], "kb": c["KB"],
            "glc_frac": g_in / max(g_in + f_in, 1e-9),
        })
    return rows


if __name__ == "__main__":
    print("=== Warburg 三态(有氧/Warburg/缺氧) ===")
    hdr = f"{'状态':<16}{'PDH':>8}{'LDH':>8}{'LDH/PDH':>9}{'糖摄入':>8}{'TCA':>8}{'β氧化':>8}{'PYR':>8}{'LAC':>7}{'CIT':>7}"
    print(hdr)
    print("-" * len(hdr))
    for r in warburg_comparison():
        print(f"{r['state']:<16}{r['pdh']:>8.4f}{r['ldh']:>8.4f}{r['ldh_pdh']:>9.1f}"
              f"{r['glucose_uptake']:>8.4f}{r['tca']:>8.4f}{r['box']:>8.4f}"
              f"{r['pyr']:>8.4f}{r['lac']:>7.2f}{r['cit']:>7.3f}")
    print()
    print("=== fed/fasting 两态(胰岛素/胰高血糖素轴) ===")
    hdr2 = f"{'状态':<22}{'血糖GLC':>8}{'FFA':>8}{'酮体KB':>8}{'β氧化':>9}{'酮体生成':>9}{'PDH':>8}{'TCA':>8}"
    print(hdr2)
    print("-" * len(hdr2))
    for r in nutritional_comparison():
        print(f"{r['state']:<22}{r['glc']:>8.3f}{r['ffa']:>8.3f}{r['kb']:>8.4f}"
              f"{r['box']:>9.4f}{r['ket']:>9.4f}{r['pdh']:>8.4f}{r['cs']:>8.4f}")
    print()
    print("=== 状态矩阵 3×2=6 态全景(Warburg 轴×营养轴) ===")
    hdr3 = (f"{'状态':<16}{'PDH':>8}{'LDH/PDH':>9}{'β氧化':>9}"
            f"{'酮体生成':>9}{'酮体KB':>8}{'LAC':>7}{'CIT':>7}")
    print(hdr3)
    print("-" * len(hdr3))
    print("=== IR 慢病态对比(跨层桥: NAFLD/糖尿病) ===")
    for r in ir_comparison():
        print(r)
    print()
    for r in state_matrix():
        print(f"{r['state']:<16}{r['pdh']:>8.4f}{r['ldh_pdh']:>9.1f}"
              f"{r['box']:>9.4f}{r['ket']:>9.4f}{r['kb']:>8.4f}"
              f"{r['lac']:>7.2f}{r['cit']:>7.3f}")
    print()
    print("=== 生酮窗口(Warburg×Fasting 血糖递减) ===")
    hdr4 = (f"{'干预档':<14}{'血糖':>8}{'糖摄入HK':>9}{'8×β氧化':>9}"
            f"{'TCA':>8}{'酮体KB':>8}{'柠檬酸':>8}{'葡萄糖依赖':>10}")
    print(hdr4)
    print("-" * len(hdr4))
    for r in ketogenic_window():
        print(f"{r['state']:<14}{r['glc']:>8.3f}{r['hk']:>9.4f}{r['box8']:>9.4f}"
              f"{r['cs']:>8.4f}{r['kb']:>8.4f}{r['cit']:>8.3f}{r['glc_frac']:>10.1%}")

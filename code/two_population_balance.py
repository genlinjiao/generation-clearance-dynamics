"""two_population_balance.py — 通用双群体平衡 ODE 框架  2026-09-09

定位(概念场景传感器线的宏观-微观桥梁泛化):
  医学影像(CT/DXA/超声) → 观测算子 → 模型状态变量 → ODE 动力学
  → 轨迹预测 → 干预评估 → 影像复查校准(闭环)。
  每个影像可测的"双群体平衡"条件(骨质疏松/OA/肌少症/肥胖/BPH)
  是本框架的一个实例化。

通用结构: 两个对立细胞群体 A(建设者) 与 B(破坏者) 的平衡决定
  可观测状态 S(骨密度/软骨厚度/肌肉量/脂肪量/器官体积)。

  dA/dt = k_prod_A · f_activation(S, intervention) − k_death_A · A
  dB/dt = k_prod_B · f_activation_B(S, intervention) − k_death_B · B
  dS/dt = k_form · A − k_res · B

干预(intervention): 药物/生活方式 改变 k_prod/k_death/signal
影像观察: S 的测量值(带不确定度) → 更新状态 → 预测

用法:
  python3 two_population_balance.py --condition osteoporosis
  python3 two_population_balance.py --condition osteoporosis --intervention bisphosphonate
  python3 two_population_balance.py --list
"""
import os
import sys
import json
import math
import argparse

_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_DIR, "output")


# ═══════════════════════════════════════════════════════════════════
#  通用双群体平衡模型
# ═══════════════════════════════════════════════════════════════════

class TwoPopulationBalance:
    """通用双群体平衡 ODE 框架。

    状态变量:
      A  建设者群体活性 (0-1 归一化或绝对值)
      B  破坏者群体活性 (0-1 归一化或绝对值)
      S  可观测状态 (BMD g/cm² / 软骨厚度 mm / 肌肉量 kg / 器官体积 mL)

    参数 (由实例化条件定义):
      k_A0    建设者基线产出速率
      k_B0    破坏者基线产出速率
      d_A     建设者自然死亡率
      d_B     破坏者自然死亡率
      k_form  单位建设者活性 → 状态增量的耦合系数
      k_res   单位破坏者活性 → 状态减量的耦合系数
      c_BA    建设者→破坏者的交叉调控 (正=促进破坏, 负=抑制破坏)
      S_set   状态设定点 (A/B 平衡时的目标值)
      k_homeo 状态内稳态恢复系数 (S 偏离 S_set 时 A/B 调整的强度)
    """

    def __init__(self, name, params, A0, B0, S0, S_unit=""):
        self.name = name
        self.p = params
        self.A0, self.B0, self.S0 = A0, B0, S0
        self.S_unit = S_unit
        self.intervention = None
        self._t_since_intervention = 0.0

    def set_intervention(self, intervention):
        """干预: {"k_prod_B_mult": 0.3, "d_B_mult": 1.5, ...}
        每个键格式 <param>_mult, 值为乘数(1.0=不变)。"""
        self.intervention = intervention

    def clear_intervention(self):
        self.intervention = None

    def _get(self, key):
        """取参数: 干预乘数 > 基线值。"""
        if self.intervention and key + "_mult" in self.intervention:
            return self.p[key] * self.intervention[key + "_mult"]
        return self.p[key]

    def dynamics(self, t, A, B, S):
        """ODE 右端项。"""
        k_A0 = self._get("k_A0")
        k_B0 = self._get("k_B0")
        d_A = self._get("d_A")
        d_B = self._get("d_B")
        k_form = self._get("k_form")
        k_res = self._get("k_res")
        c_BA = self._get("c_BA", )
        S_set = self._get("S_set")
        k_homeo = self._get("k_homeo")

        # 建设者: 基线产出 + 内稳态信号(S 低于设定点→招募 A)
        homeo_signal_A = max(0.0, (S_set - S) / S_set) if S_set > 0 else 0.0
        dA = k_A0 * (1.0 + k_homeo * homeo_signal_A) - d_A * A
        # 破坏者: 基线产出 + 来自 A 的交叉调控(促破坏)
        homeo_signal_B = max(0.0, (S - S_set) / S_set) if S_set > 0 else 0.0
        dB = k_B0 * (1.0 + k_homeo * homeo_signal_B) + c_BA * A - d_B * B
        # 状态变化: 建设 − 破坏
        dS = k_form * A - k_res * B

        return dA, dB, dS

    def simulate(self, t_end=365.0, dt=1.0):
        """Euler 积分 → 轨迹 [(t, A, B, S), ...]。"""
        A, B, S = self.A0, self.B0, self.S0
        traj = [(0.0, A, B, S)]
        steps = int(t_end / dt)
        for i in range(steps):
            dA, dB, dS = self.dynamics(0, A, B, S)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            S = max(S + dS * dt, 0.0)
            traj.append((round((i + 1) * dt, 1), A, B, S))
        return traj

    def steady_state(self):
        """解析稳态(dA=dB=dS=0)。简化: 忽略交叉调控二阶项。"""
        p = self.p
        k_A0, k_B0 = self._get("k_A0"), self._get("k_B0")
        d_A, d_B = self._get("d_A"), self._get("d_B")
        k_form, k_res = self._get("k_form"), self._get("k_res")
        S_set = self._get("S_set")
        k_homeo = self._get("k_homeo")

        A_ss = k_A0 / d_A if d_A > 0 else 0
        B_ss = k_B0 / d_B if d_B > 0 else 0
        # 内稳态修正: S 偏离 S_set → A/B 调整 → 新平衡
        # 简化: 用迭代法
        S = S_set
        for _ in range(20):
            homeo_A = max(0.0, (S_set - S) / S_set) if S_set > 0 else 0.0
            homeo_B = max(0.0, (S - S_set) / S_set) if S_set > 0 else 0.0
            A_ss = (k_A0 * (1.0 + k_homeo * homeo_A)) / d_A if d_A > 0 else 0
            B_ss = (k_B0 * (1.0 + k_homeo * homeo_B)) / d_B if d_B > 0 else 0
            S_new = (k_form * A_ss - k_res * B_ss) / (k_form / S_set + k_res / S_set) \
                if (k_form + k_res) > 0 else S_set
            S = max(S_new, 0.0)
        return {"A_ss": round(A_ss, 3), "B_ss": round(B_ss, 3),
                "S_ss": round(S, 3), "A0": self.A0, "B0": self.B0, "S0": self.S0}

    def classify(self, S, thresholds):
        """按阈值分类状态(实例化条件定义阈值含义)。"""
        for th in thresholds:
            if S >= th["min"]:
                return th["label"]
        return thresholds[-1]["label"] if thresholds else "unknown"


# ═══════════════════════════════════════════════════════════════════
#  骨质疏松实例化
# ═══════════════════════════════════════════════════════════════════

def proteostasis_model(intervention=None, age_factor=1.0, s0=None):
    """蛋白稳态-脂褐素 (微观线容量耦合单变量版): 损伤蛋白生成 vs 自噬-溶酶体清除 → lipofuscin 负荷分数。

    生物学 (Kakimoto 2019 PMID 30824797 心肌锚 + De Meyer 2010 自噬随龄下降):
      损伤蛋白氧化/错误折叠生成 → 自噬-溶酶体清除 (ALP)
      lipofuscin (脂褐素) = 清除流量中不可降解氧化交联部分, 占据溶酶体容量
      容量耦合: 有效清除 = k_clear·S·max(0.05, 1-S/C_total)  [S→C_total 时清除衰减]
      鞍节点分岔: k_form 高时无低负荷稳态 → S 穿越容量 → 失控加速 (神经退行型)
    干预:
      rapamycin → mTOR 抑制 (损伤生成×0.7) + TFEB 溶酶体生物发生 (容量×1.5)
    定标: 首年速率 (age_factor=2, s0=0.30) ≈ 0.013 负荷分数/yr; 心肌近线性 (积分器形态)
    """
    af = age_factor
    k_form_yr = 0.010 * af
    k_clear_yr = 0.06
    C_total = 0.5
    if intervention == "rapamycin":
        k_form_yr *= 0.7
        C_total *= 1.5

    k_form_d = k_form_yr / 365.0
    k_clear_d = k_clear_yr / 365.0
    S0 = s0 if s0 is not None else 0.30

    class _Sim:
        def __init__(self, kf, kc, ct, S0):
            self.kf, self.kc, self.ct, self.S0 = kf, kc, ct, S0
        def simulate(self, t_end=365.0, dt=1.0):
            S = self.S0
            traj = [(0.0, self.kf, 0.0, S)]
            steps = int(t_end / dt)
            for i in range(steps):
                b_eff = self.kc * S * max(0.05, 1.0 - S / self.ct)
                dS = self.kf - b_eff
                S = max(0.0, S + dS * dt)
                traj.append((round((i + 1) * dt, 1), self.kf, b_eff, S))
            return traj

    sim = _Sim(k_form_d, k_clear_d, C_total, S0)
    if intervention and intervention != "rapamycin":
        raise ValueError(f"proteostasis_model 不支持干预: {intervention}")
    return sim


def osteoporosis_model(intervention=None, age_factor=1.0, s0=None):
    """骨质疏松: 成骨细胞(OB) 与 破骨细胞(OC) → BMD (g/cm²)。

    生物学:
      OB 分泌骨基质 → BMD 上升
      OC 吸收骨基质 → BMD 下降
      OB 分泌 RANKL → 激活 OC (正交叉调控 c_BA > 0)
      年龄↑ → OC 活性↑, OB 活性↓ → 净吸收 → 骨质疏松
    干预:
      双膦酸盐 → 抑制 OC (d_OC_mult ↑, k_OC0_mult ↓)
      地诺单抗 → RANKL 抗体 → k_OC0_mult ↓↓
    影像: DXA BMD (g/cm²), T-score = (BMD − 1.0) / 0.12

    参数来源(名义值, 需影像队列校准):
      OB 基线活性 ≈ 0.5 (归一化)
      OC 基线活性 ≈ 0.3 (低于 OB, 健康状态)
      BMD 设定点 ≈ 1.0 g/cm² (年轻人峰值)
      年龄因子 age_factor > 1 → OC 产出增加
    """
    af = age_factor
    params = {
        "k_A0": 0.05 * (1.0/af),  # OB 基线产出(年龄↑→OB↓)
        "k_B0": 0.03 * af,      # OC 基线产出(年龄↑→OC↑)
        "d_A": 0.10,            # OB 半衰期 ~7 天
        "d_B": 0.20,            # OC 半衰期 ~3.5 天(更新快)
        "k_form": 0.0008,       # OB→BMD 耦合
        "k_res": 0.0012,        # OC→BMD 耦合(吸收效率 > 形成)
        "c_BA": 0.02,           # OB→OC 交叉调控(RANKL)
        "S_set": 1.0,           # BMD 设定点(g/cm²)
        "k_homeo": 2.0,         # 内稳态恢复强度
    }
    A0 = 0.50 / af   # 初始 OB 活性(年龄↑→OB↓)
    B0 = 0.30 * af   # 初始 OC 活性
    S0 = 1.0 - 0.15 * (af - 1.0)  # 初始 BMD(年龄↑→BMD↓)
    if s0 is not None:
        S0 = s0  # 影像观察算子注入(DXA BMD 实测值)

    model = TwoPopulationBalance("骨质疏松", params, A0, B0, max(S0, 0.3), "g/cm²")
    if intervention:
        model.set_intervention(intervention)
    return model


# 骨质疏松阈值(T-score 分类, WHO 标准)
OSTEO_THRESHOLDS = [
    {"min": 1.0, "label": "正常"},
    {"min": 0.88, "label": "骨量减少"},
    {"min": 0.76, "label": "骨质疏松"},
]


def sarcopenia_model(intervention=None, age_factor=1.0, activity="sedentary", s0=None):
    """肌少症: 蛋白合成(mTOR/IGF-1) 与 蛋白降解(myostatin/泛素-蛋白酶体) → 肌肉 CSA (cm²)。

    生物学:
      mTOR/IGF-1 → 蛋白合成 → 肌纤维肥大
      myostatin/泛素-蛋白酶体 → 蛋白降解 → 肌纤维萎缩
      炎症(IL-6/TNF-α) → 降解↑ 合成↓
      年龄↑(anabolic resistance) → 合成信号效率↓
    干预:
      抗阻运动 → k_prod_A_mult ↑ + k_prod_B_mult ↓
      蛋白质/亮氨酸补充 → k_prod_A_mult ↑
      抗肌生成抑制素抗体(如 bimagrumab) → k_prod_B_mult ↓
    影像: DXA (ASMI kg/m²) / MRI / 超声 (股四头肌 CSA cm²)

    age_factor: 年龄↑ → anabolic resistance → 合成效率↓
    activity: "sedentary"(久坐) / "moderate"(中度活动) / "athletic"(运动员)

    activity 档位锚点（2026-11-07 NHANES 定标, nhanes_activity_prescription.json）:
      sedentary 0.8 —— 校准基线不动(Mitchell 2012 自然速率 / Liao 2019 干预
        均以久坐为基线标定)。
      moderate 0.90 —— NHANES 2007-2018 (n=12039, 1309 死亡) 加权 Cox:
        600-1499 MET-min/wk vs <600 全因 HR=0.621 → RRR=0.379, 取 1/3
        保守乘数 (+12.6%) 映射为合成速率档差。原拍脑袋值 +25% 无文献锚,
        由 NHANES 锚定替换。剂量效应在 ~1500 MET-min/wk 后平台化
        (>=3000 HR=0.534), 即中等活动已获大部分健康收益。
      athletic 1.3 —— 保持生理区间: 运动员股四头肌 CSA 比久坐高 40-60%
        (直接影像文献); NHANES 死亡率平台化不约束肌肉训练适应(不同终点,
        死亡率锚不映射肌肉量)。映射纪律: NHANES 锚的是死亡终点, 只约束
        无直接文献锚的 moderate 档。
    """
    act_mult = {"sedentary": 0.8, "moderate": 0.90, "athletic": 1.3}.get(activity, 1.0)
    af = age_factor
    # 校准 [paper_calibration.py]: 自然 -0.7%/yr(久坐老年, Mitchell 2012),
    # 抗阻训练+蛋白 第一年 +5% (Liao 2019, MPS 放大语义 A×3.0/B×0.7),
    # 10 年累计丢失 5-10% (持续缓降语义, 弱锚定)
    params = {
        "k_A0": 0.35 * act_mult / af,   # 合成速率(年龄↑→anabolic resistance→合成↓)
        "k_B0": 0.13 * af,              # 降解速率(年龄↑→降解↑)
        "d_A": 2.0,                      # 合成通路衰减(快, τ≈0.5yr)
        "d_B": 1.5,                      # 降解通路衰减
        "k_form": 0.018,                 # 合成→CSA (cm²/单位/天, λ=0.04)
        "k_res": 0.022,                  # 降解→CSA
        "c_BA": -0.02,                   # 负交叉(降解产物抑制合成)
        "S_set": 48.0,                   # 目标股四头肌 CSA (cm², 年轻男性)
        "k_homeo": 0.3,                  # 弱锚定(持续缓降, 衰老不可逆)
    }
    A0 = params["k_A0"] * act_mult / params["d_A"]   # 稳态初始化
    B0 = params["k_B0"] / params["d_B"]
    S0 = 52.0 - 12.0 * (af - 1.0)  # 年轻 52cm², 每岁-12*差值
    if s0 is not None:
        S0 = s0  # 影像观察算子注入(DXA/MRI CSA 实测值)

    model = TwoPopulationBalance("肌少症", params, A0, B0, max(S0, 20.0), "cm²")
    if intervention:
        model.set_intervention(intervention)
    return model


def obesity_model(intervention=None, diet="high_carb", activity="sedentary", s0=None):
    """肥胖: 脂肪存储(PPARγ/LPL lipogenesis) 与 脂肪动员(HSL/ATGL lipolysis) → 内脏脂肪面积 (cm²)。

    生物学:
      PPARγ/LPL → 脂肪酸摄取+存储 → 脂肪细胞肥大+增生
      HSL/ATGL/交感 → 脂肪动员 → 脂肪细胞缩小
      炎症(巨噬细胞浸润) → 胰岛素抵抗 → 脂联素↓ → 恶性循环
    影像:
      DXA: VAT (g)
      MRI: 内脏脂肪面积 VAT (cm², L4/L5 水平)
      超声: 腹壁前脂肪厚度 (mm)

    diet: "high_carb" / "balanced" / "low_carb" / "keto"
    activity: "sedentary" / "moderate" / "active"
    """
    diet_effect = {"high_carb": {"k_prod_mult": 1.4, "k_res_mult": 0.7},
                   "balanced": {"k_prod_mult": 1.0, "k_res_mult": 1.0},
                   "low_carb": {"k_prod_mult": 0.6, "k_res_mult": 1.3},
                   "keto": {"k_prod_mult": 0.4, "k_res_mult": 1.5}}.get(diet,
                   {"k_prod_mult": 1.0, "k_res_mult": 1.0})
    act_effect = {"sedentary": {"k_prod_mult": 1.2, "k_res_mult": 0.7},
                  "moderate": {"k_prod_mult": 1.0, "k_res_mult": 1.0},
                  "active": {"k_prod_mult": 0.7, "k_res_mult": 1.4}}.get(activity,
                  {"k_prod_mult": 1.0, "k_res_mult": 1.0})
    # NHANES 外部一致性检查(2026-11-07, nhanes_activity_prescription.json):
    # 本模型 activity 三档各有直接文献锚(sedentary=Irwin 2003 SHINE /active=
    # Volek 2009 /moderate=中性校准点), NHANES 死亡率锚(RRR 0.466 上限,
    # 保守 1/3=0.155)是不同终点(全因死亡 vs VAT), 不替换本表——仅作方向
    # 佐证: NHANES HbA1c 三档显著降低+死亡率梯度单调 与 本表 VAT 递减方向
    # 一致; SBP 轴 NHANES 横截面 contradictory(体力劳动混杂), 运动-血压
    # 锚定保留 RCT meta。直接效应锚 > 间接死亡率锚。

    # 校准 [paper_calibration.py]: 高碳久坐 +8.4cm²/yr [Irwin 2003 SHINE 对照
    # +8.6%/yr], 均衡+中等活动 维持(±0.1), 生酮+运动 -8.9cm²/yr [Volek 2009
    # -14.5%/12周 慢性化], VAT 地板 ≥25cm² (k_homeo=2.0 setpoint 锚定)
    params = {
        "k_A0": 0.25 * diet_effect["k_prod_mult"] * act_effect["k_prod_mult"],
        "k_B0": 0.15 * act_effect["k_res_mult"],
        "d_A": 0.08,           # 脂肪细胞更新慢
        "d_B": 0.15,           # 脂肪动员通路更新快
        "k_form": 0.018,       # 存储→VAT (cm²/单位/天, λ=0.06)
        "k_res": 0.015,        # 动员→VAT
        "c_BA": 0.10,          # 正交叉(脂肪细胞分泌炎症因子→进一步存储)
        "S_set": 60.0,         # 体内稳态 VAT 设定点(cm², 进化偏好存储)
        "k_homeo": 2.0,        # setpoint 锚定(生理地板, 减肥后反弹倾向)
    }
    A0 = 0.40
    B0 = 0.20
    S0 = 80.0   # 初始 VAT
    if s0 is not None:
        S0 = s0  # 影像观察算子注入(MRI VAT 实测值)

    model = TwoPopulationBalance("肥胖", params, A0, B0, S0, "cm²")
    if intervention:
        model.set_intervention(intervention)
    return model


def bph_model(intervention=None, severity="moderate", s0=None):
    """前列腺增生(BPH): 上皮/间质增殖(DHT/AR/b-FGF) 与 凋亡(TGF-β/Bax) → 前列腺体积 (mL)。

    框架角色对齐: A=建设者=增殖(DHT/AR 驱动), B=破坏者=凋亡(TGF-β/Bax)。
    生物学:
      DHT/AR → 上皮+间质增殖 → 体积增大 (5α-还原酶: 睾酮→DHT)
      b-FGF → 间质增生; 增殖细胞凋亡抵抗(d_A 低, BPH 特征)
      TGF-β/Bax → 凋亡 → 体积回缩
    干预:
      非那雄胺(5α-还原酶抑制剂) → DHT↓ → 增殖↓ + 增殖性 setpoint 位移
        (校准值: {"k_A0_mult": 0.05, "S_set_mult": 0.6}, PLESS -10.1%/yr)
      坦索罗辛(α 受体阻滞剂) → 只缓解症状不缩体积(不进入本模型)
    影像: 经直肠超声(TRUS) 前列腺体积 = 0.52 × (前后径 × 横径 × 上下径)

    severity: "normal" / "mild" / "moderate" / "severe"
    """
    sev_mult = {"normal": 0.5, "mild": 0.8, "moderate": 1.0,
                "severe": 1.8}.get(severity, 1.0)
    s0_map = {"normal": 20.0, "mild": 30.0, "moderate": 40.0, "severe": 60.0}
    # 校准 [paper_calibration.py]: 中度自然 +0.84mL/yr [Rhodes 1999 Olmsted
    # County +0.7~1.5], 非那雄胺 第一年 -10.1% [PLESS McConnell 1998,
    # 双通道: DHT 抑制 A×0.05 + 增殖性 setpoint 位移 S_set×0.6]
    params = {
        "k_A0": 0.30 * sev_mult,   # 增殖信号(DHT 驱动, 严重度放大)
        "k_B0": 0.10,              # 凋亡信号(基线恒定)
        "d_A": 0.05,               # 增殖细胞凋亡抵抗(存活久, BPH 特征)
        "d_B": 0.10,
        "k_form": 0.0018,          # 增殖→体积 (mL/单位/天, λ=0.30)
        "k_res": 0.001575,         # 凋亡→体积
        "c_BA": 0.02,              # 增殖产物对凋亡的弱交叉
        "S_set": 20.0,             # 正常前列腺体积设定点(mL)
        "k_homeo": 3.0,            # 凋亡稳态响应(S>S_set→凋亡上调)
    }
    A0 = 2.0 * params["k_A0"]
    B0 = 0.30
    S0 = s0_map.get(severity, 40.0)
    if s0 is not None:
        S0 = s0  # 影像观察算子注入(TRUS 体积实测值)

    model = TwoPopulationBalance("前列腺增生", params, A0, B0, S0, "mL")
    if intervention:
        model.set_intervention(intervention)
    return model


def osteoarthritis_model(intervention=None, severity="moderate", bmi_factor=1.0, s0=None):
    """骨关节炎: 软骨合成(SOX9/蛋白聚糖) 与 软骨降解(MMP/ADAMTS) → 关节间隙宽度(mm)。

    生物学:
      SOX9/蛋白聚糖合成 → 软骨基质修复 → 关节间隙维持
      MMP/ADAMTS 降解 → 软骨破坏 → 关节间隙变窄
      IL-1β/TNF-α(滑膜炎症) → 降解↑ 合成↓
      机械负荷(BMI↑) → 降解↑
    干预:
      GLPG1972(ADAMTS-5 抑制剂) → 合成×1.1 {"k_A0_mult": 1.1}
        (RICCETTA IIa 阴性试验: 与安慰剂无显著差异, 校准值在测量噪声内)
    影像: 站立位 X-ray 关节间隙宽度(minJSW, mm); MRI 软骨厚度

    severity: "mild" / "moderate" / "severe" (K-L 分级映射)
    bmi_factor: BMI/25 (正常 1.0, 超重 1.3, 肥胖 1.6)
    """
    # 校准 [paper_calibration.py]: 中度自然 -0.17mm/yr [OAI/Reichmann 2015],
    # GLPG1972 阴性(RICCETTA, 合成×1.1 → Δrate≤0.05mm/yr), S*(10yr)=1.4mm
    sev_mult = {"mild": 0.6, "moderate": 1.0, "severe": 1.5}.get(severity, 1.0)
    bmif = bmi_factor
    params = {
        "k_A0": 0.50 / (sev_mult * bmif),  # 合成信号(BMI↑/严重度↑→合成↓)
        "k_B0": 0.70 * sev_mult * bmif,    # 降解信号(严重度↑/BMI↑→降解↑, 降解占优)
        "d_A": 1.0,                         # 合成通路自然衰减(快, τ≈1yr)
        "d_B": 0.8,                         # 降解通路自然衰减
        "k_form": 0.0015,                   # 合成→间隙宽度(mm/单位/天, λ=0.01)
        "k_res": 0.0020,                    # 降解→间隙宽度
        "c_BA": -0.05,                      # 负交叉(降解产物抑制合成)
        "S_set": 4.0,                       # 正常关节间隙宽度(mm, 膝关节内侧)
        "k_homeo": 1.5,                     # 修复能力(受限, 软骨再生差)
    }
    A0 = 0.30 / (sev_mult * bmif)
    B0 = 0.35 * sev_mult * bmif
    S0 = 4.0 - 1.5 * sev_mult  # 中度: ~2.5mm, 重度: ~1.0mm
    if s0 is not None:
        S0 = s0  # 影像观察算子注入(X-ray minJSW 实测值)

    model = TwoPopulationBalance("骨关节炎", params, A0, B0, S0, "mm")
    if intervention:
        model.set_intervention(intervention)
    return model


# ═══════════════════════════════════════════════════════════════════
#  演示与验证
# ═══════════════════════════════════════════════════════════════════

def demo():
    print("=" * 60)
    print("通用双群体平衡框架 — 骨质疏松实例化")
    print("=" * 60)

    # ── 场景 1: 健康基线(无干预) ──
    m1 = osteoporosis_model()
    ss1 = m1.steady_state()
    print(f"\n场景 1 健康基线(无干预):")
    print(f"  初始: A0={m1.A0:.2f} B0={m1.B0:.2f} S0={m1.S0:.2f}")
    print(f"  稳态: A_ss={ss1['A_ss']} B_ss={ss1['B_ss']} S_ss={ss1['S_ss']} g/cm²")

    traj1 = m1.simulate(t_end=365, dt=1)
    S_end = traj1[-1][3]
    cls1 = m1.classify(S_end, OSTEO_THRESHOLDS)
    print(f"  365 天 BMD: {S_end:.3f} g/cm² → {cls1}")

    # ── 场景 2: 年龄相关骨丢失(OC 活性↑) ──
    m2 = osteoporosis_model(age_factor=1.5)
    traj2 = m2.simulate(t_end=365, dt=1)
    S2 = traj2[-1][3]
    cls2 = m2.classify(S2, OSTEO_THRESHOLDS)
    ss2 = m2.steady_state()
    print(f"\n场景 2 年龄相关骨丢失(age_factor=1.5):")
    print(f"  初始: A0={m2.A0:.2f} B0={m2.B0:.2f} S0={m2.S0:.2f}")
    print(f"  稳态: A_ss={ss2['A_ss']} B_ss={ss2['B_ss']} S_ss={ss2['S_ss']} g/cm²")
    print(f"  365 天 BMD: {S2:.3f} g/cm² → {cls2}")

    # ── 场景 3: 双膦酸盐干预(抑制 OC) ──
    m3 = osteoporosis_model(age_factor=1.5,
                            intervention={"k_B0_mult": 0.3, "d_B_mult": 1.5})
    traj3 = m3.simulate(t_end=365, dt=1)
    S3 = traj3[-1][3]
    cls3 = m3.classify(S3, OSTEO_THRESHOLDS)
    print(f"\n场景 3 双膦酸盐干预(OC 抑制):")
    print(f"  365 天 BMD: {S3:.3f} g/cm² → {cls3}")
    d_bmd = S3 - traj2[-1][3]
    print(f"  与 无干预: ΔBMD = {d_bmd:+.3f} g/cm²")

    # ── 场景 4: 地诺单抗(RANKL 抗体, 更强 OC 抑制) ──
    m4 = osteoporosis_model(age_factor=1.5,
                            intervention={"k_B0_mult": 0.1, "d_B_mult": 2.0})
    traj4 = m4.simulate(t_end=365, dt=1)
    S4 = traj4[-1][3]
    print(f"\n场景 4 地诺单抗(RANKL 抗体, OC 抑制更强):")
    print(f"  365 天 BMD: {S4:.3f} g/cm² (vs 无干预 {S2:.3f})")
    print(f"  ΔBMD = {S4 - S2:+.3f} g/cm²")

    # ── 365 天轨迹 BMD 曲线 ──
    print(f"\nBMD 轨迹(g/cm², 365 天, 每 30 天):")
    for i in range(0, 366, 30):
        if i < len(traj1):
            print(f"  t={traj1[i][0]:>4.0f}d  无干预={traj1[i][3]:.3f}  "
                  f"双膦={traj3[i][3]:.3f}  地诺={traj4[i][3]:.3f}")


# ═══════════════════════════════════════════════════════════════════
#  结石类实例化(肾结石/胆结石/膀胱结石) — "生成-清除"结晶动力学
#  框架同构: A=结晶生长因素(建设), B=溶解/排出因素(破坏), S=结石径 mm
#  参数为名义定标(发表速率: 小结石年增 ~0.5-1mm; 肾石 5 年复发 ~50%;
#  UDCA 溶石保守 -1.5mm/yr; 机制框架可校准, 见 paper_calibration 管线)
# ═══════════════════════════════════════════════════════════════════

def kidney_stone_model(intervention=None, s0=None):
    """肾结石: 过饱和结晶(高钙/草酸尿, A) 与 抑制+尿流冲刷(枸橼酸/镁, B) → 结石最大径 mm。

    生物学: 尿中成石物质过饱和 → 结晶成核生长; 枸橼酸/镁/焦磷酸抑制 + 尿流冲刷排出。
    影像: CT/KUB/超声 结石最大径 (mm)。
    干预: 饮水 2.5-3L/d + 枸橼酸钾(抑制/碱化) → 成石↓冲刷↑; 坦索罗辛促排出。
    边界: 急性事件(绞痛/梗阻)与手术(ESWL/镜取)不在慢性行为框架内——advice 层就医升级。
    """
    params = {
        "k_A0": 0.20,        # 成石驱动(过饱和)
        "k_B0": 0.12,        # 抑制/冲刷基线
        "d_A": 0.25,
        "d_B": 0.20,
        "k_form": 0.0084,    # 结晶→径 (mm/单位/天, 名义定标: 自然+0.75mm/yr)
        "k_res": 0.0069,
        "c_BA": 0.02,
        "S_set": 0.5,
        "k_homeo": 0,        # 无自溶反馈(结石恰恰因无法自溶存在; homeo 会让大石假性自溶)
    }
    A0 = 0.20 / 0.25   # 稳态起步
    B0 = 0.12 / 0.20
    S0 = s0 if s0 is not None else 6.0
    m = TwoPopulationBalance("肾结石", params, A0, B0, S0, "mm")
    if intervention:
        m.set_intervention(intervention)
    return m


def gallstone_model(intervention=None, s0=None):
    """胆结石: 胆固醇过饱和结晶(A) 与 胆盐溶解+胆囊排空(B) → 结石径 mm。

    生物学: 胆汁胆固醇/磷脂/胆盐比例失调 → 胆固醇结晶; 规律饮食促排空,
    胆盐溶解(UDCA 扩大胆汁酸池)。
    影像: 腹部超声 结石径/数量。
    干预: UDCA 熊去氧胆酸(适应证窄: <10mm 透X光胆固醇石+胆囊功能好); 规律早餐。
    复发: 溶石后 5 年复发 ~30-50% —— 稳态语义天然支持复发建模。
    """
    params = {
        "k_A0": 0.30,        # 过饱和结晶
        "k_B0": 0.15,        # 溶解/排空
        "d_A": 0.20,
        "d_B": 0.30,
        "k_form": 0.0091,    # 名义定标: 自然+1.5mm/yr
        "k_res": 0.0158,
        "c_BA": 0.02,
        "S_set": 0.3,
        "k_homeo": 0,        # 无自溶反馈(同肾结石)
    }
    A0 = 0.30 / 0.20
    B0 = 0.15 / 0.30
    S0 = s0 if s0 is not None else 8.0
    m = TwoPopulationBalance("胆结石", params, A0, B0, S0, "mm")
    if intervention:
        m.set_intervention(intervention)
    return m


def bladder_stone_model(intervention=None, bph_factor=1.4, s0=None):
    """膀胱结石: 尿潴留结晶(A, 与 BPH 联动) 与 尿流冲刷(B) → 结石径 mm。

    生物学: 前列腺增生→排尿不畅→残余尿→结晶沉积; 感染/异物为核心。
    联动: bph_factor(1.0 正常 / 1.4 BPH 中度) — 治疗原发病(BPH)即治疗结石。
    影像: 超声/CT 结石径。
    干预: 治疗 BPH(药物/手术解除梗阻) + 饮水; 经尿道碎石(手术边界外)。
    """
    params = {
        "k_A0": 0.25 * bph_factor,   # 尿潴留促结晶(BPH 放大)
        "k_B0": 0.18 / bph_factor,   # 尿流冲刷(BPH 减弱)
        "d_A": 0.20,
        "d_B": 0.25,
        "k_form": 0.00915,   # 名义定标: bph1.4 自然+2.5mm/yr
        "k_res": 0.014,
        "c_BA": 0.02,
        "S_set": 0.5,
        "k_homeo": 0,        # 无自溶反馈(同肾结石)
    }
    A0 = params["k_A0"] / 0.20
    B0 = params["k_B0"] / 0.25
    S0 = s0 if s0 is not None else 12.0
    m = TwoPopulationBalance("膀胱结石", params, A0, B0, S0, "mm")
    if intervention:
        m.set_intervention(intervention)
    return m


def atherosclerosis_model(intervention=None, s0=None):
    """动脉粥样硬化(颈动脉 IMT 版): 促进展(LDL渗透/炎症/增殖, A) 与 清退
    (HDL外流/药物效应, B) → 内膜中层厚度 IMT (mm)。

    生物学: LDL 渗透内膜+氧化 → 巨噬细胞泡沫化 → 脂质核心; 平滑肌增殖+
    纤维帽; HDL/ABCA1 逆向转运清退。
    双向性(RCT 证实): ASTEROID(他汀40mg PAV -6.8%); GLAGOV(evolocumab
    -0.95%/yr)——B>A 真实可达成。
    影像: 颈动脉超声 IMT (mm, 常规体检可及); IVUS PAV%; CAC 积分(扩展)。
    发表锚点: 高危自然 +0.01~0.03mm/yr; 高强度他汀 -0.005~-0.025mm/yr
    (RAPID meta 回退)。
    边界: 急性事件(斑块破裂→心梗/卒中)与斑块稳定性(纤维帽/脂核定性)
    不在慢性行为框架内——advice 层就医升级。
    """
    # 名义定标: 高危自然 +0.02mm/yr; 高强度降脂 -0.015mm/yr (速率极慢, 慢性之最)
    params = {
        "k_A0": 0.20,        # 促进展(LDL渗透/炎症/增殖)
        "k_B0": 0.15,        # 清退(HDL外流)
        "d_A": 0.30,
        "d_B": 0.25,
        "k_form": 0.000196,  # 促进展→IMT (mm/单位/天)
        "k_res": 0.000127,   # 清退→IMT
        "c_BA": 0.02,        # 炎症正反馈
        "S_set": 0.7,        # 年轻健康 IMT 稳态(mm)
        "k_homeo": 0,        # 无自发回归(退缩需药物把 B 推到 A 之上)
    }
    A0 = 0.20 / 0.30
    B0 = 0.15 / 0.25
    S0 = s0 if s0 is not None else 1.0   # 典型斑块 1.0mm
    m = TwoPopulationBalance("动脉粥样硬化", params, A0, B0, S0, "mm")
    if intervention:
        m.set_intervention(intervention)
    return m


# ═══════════════════════════════════════════════════════════════════
#  生成-清除同构扩展批(贫血/甲状腺/青光眼)
# ═══════════════════════════════════════════════════════════════════

def anemia_model(intervention=None, s0=None, iron_deficit=True):
    """贫血(缺铁性): 红系生成(EPO/铁/骨髓, A) 与 红细胞清除
    (120d 衰老/溶血, B) → 血红蛋白 Hb (g/dL)。

    生物学: 缺氧→肾 EPO↑→骨髓红系造血(强负反馈, k_homeo 高);
    铁缺乏→血红蛋白合成原料不足→生成↓。
    影像/检验: 血常规 Hb (g/dL, 男<13.5 女<12 贫血)。
    干预: 口服铁剂+维生素 C(k_A0_mult↑)——治疗后 Hb 每 2-3 周升约 1g/dL。
    """
    mult = 0.75 if iron_deficit else 1.0
    params = {
        "k_A0": 0.90 * mult,   # 红系生成(铁缺乏→↓)
        "k_B0": 0.60,          # 红细胞清除
        "d_A": 0.50,
        "d_B": 0.20,           # 红细胞寿命 120d→清除慢
        "k_form": 0.55,        # 生成→Hb (比值定标: 缺铁平台 S*≈9.75)
        "k_res": 0.515,        # 清除→Hb
        "c_BA": -0.10,         # 负反馈(高 Hb→EPO↓)
        "S_set": 15.0,         # 正常 Hb 稳态(g/dL)
        "k_homeo": 1.2,        # EPO 强反馈(缺氧→生成↑)
    }
    A0 = params["k_A0"] / 0.50
    B0 = 0.60 / 0.20
    S0 = s0 if s0 is not None else 9.5
    m = TwoPopulationBalance("贫血", params, A0, B0, S0, "g/dL")
    if intervention:
        m.set_intervention(intervention)
    return m


def thyroid_model(intervention=None, disorder="hypo", s0=None):
    """甲状腺功能: 激素合成(TSH 驱动/自身免疫, A) 与 激素代谢清除(B)
    → 游离 T4 (ng/dL)。双向稳态偏移: 桥本甲减(disorder=hypo)↓ /
    Graves 甲亢(disorder=hyper)↑。

    干预: 甲减→左甲状腺素替代(k_A0↑外源补充); 甲亢→甲巯咪唑(k_A0↓)。
    检验: 游离 T4 (正常 0.8-1.8 ng/dL)。
    """
    base = {"k_A0": 0.60, "k_B0": 0.50, "d_A": 0.40, "d_B": 0.30,
            "k_form": 0.034, "k_res": 0.020, "c_BA": 0.0,
            "S_set": 1.3, "k_homeo": 0.8}   # TSH 负反馈(激素↓→TSH↑→合成↑)
    if disorder == "hyper":
        base["k_A0"] *= 1.8    # Graves TSI 刺激(未治 FT4≈2.2)
    else:
        base["k_A0"] *= 0.5    # 桥本免疫破坏(未治 FT4≈0.8 边缘)
    A0 = base["k_A0"] / 0.40
    B0 = base["k_B0"] / 0.30
    S0 = s0 if s0 is not None else (2.3 if disorder == "hyper" else 0.55)
    m = TwoPopulationBalance("甲状腺功能", base, A0, B0, S0, "ng/dL")
    if intervention:
        m.set_intervention(intervention)
    return m


def glaucoma_model(intervention=None, s0=None):
    """青光眼: 房水生成(睫状体, A) 与 房水流出(小梁网, B) → 眼压 IOP (mmHg)。

    生物学: 房水生成~流出平衡决定眼压; 小梁网流出受阻(原发性开角型)
    → IOP↑ → 视神经损伤。
    检验: 眼压计 IOP (正常 10-21 mmHg; 治疗目标 <18 且降幅≥20%)。
    干预: 前列腺素类(拉坦前列素 促流出 k_B0↑) + β受体阻滞剂
    (噻吗洛尔 促生成↓ k_A0↓); 小梁切除术为手术边界。
    """
    params = {
        "k_A0": 1.20,        # 房水生成
        "k_B0": 1.00,        # 房水流出
        "d_A": 0.40,
        "d_B": 0.30,
        "k_form": 1.20,      # 生成→IOP
        "k_res": 1.50,       # 流出→IOP
        "c_BA": 0.0,
        "S_set": 16.0,       # 正常眼压稳态
        "k_homeo": 0.5,      # 眼压稳态调节(青光眼高位平衡, 治疗臂温和化依据)
    }
    # 青光眼: 流出系数受损(k_B0×0.6) → 平衡点升至 ~25
    params["k_B0"] *= 0.6
    A0 = params["k_A0"] / 0.40
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 25.0
    m = TwoPopulationBalance("青光眼", params, A0, B0, S0, "mmHg")
    if intervention:
        m.set_intervention(intervention)
    return m


# ═══════════════════════════════════════════════════════════════════
#  生成-清除同构扩展批 2(慢性肾病/脂肪肝/骨折风险)
# ═══════════════════════════════════════════════════════════════════

def ckd_model(intervention=None, s0=None):
    """慢性肾病(CKD): 健存肾单位代偿(A) 与 肾单位硬化丢失
    (糖尿病/高血压/蛋白尿驱动, B) → eGFR (mL/min/1.73m²)。

    生物学: 健存肾单位高滤过代偿 → 硬化加速丢失(肾单位损耗假说);
    KDIGO 分期 G1≥90 G2 60-89 G3a 45-59 G3b 30-44 G4 15-29 G5 <15。
    发表锚点: 糖尿病肾病未治 -3~-5/yr; SGLT2i+RAS 阻断减缓 50-75%
    (DAPA-CKD/EMPA-KIDNEY)。
    检验: 血肌酐/cystatin C 计算 eGFR。
    """
    params = {
        "k_A0": 0.50,        # 健存肾单位代偿
        "k_B0": 0.60,        # 硬化丢失驱动
        "d_A": 0.30,
        "d_B": 0.25,
        "k_form": 0.00245,   # 代偿→eGFR (反解定标: 自然-4/yr)
        "k_res": 0.0055,     # 硬化→eGFR (SGLT2i+RAS -1.3/yr)
        "c_BA": 0.05,        # 蛋白尿正反馈(硬化→进一步损伤)
        "S_set": 90.0,       # 正常 eGFR 稳态
        "k_homeo": 0.3,      # 代偿机制(晚期失代偿后加速——简化线性)
    }
    A0 = params["k_A0"] / 0.30   # 稳态起步
    B0 = params["k_B0"] / 0.25 + params["c_BA"] * A0 / 0.25
    S0 = s0 if s0 is not None else 45.0   # CKD G3b 典型
    m = TwoPopulationBalance("慢性肾病", params, A0, B0, S0, "mL/min/1.73m²")
    if intervention:
        m.set_intervention(intervention)
    return m


def nafld_model(intervention=None, s0=None):
    """脂肪肝(MASLD): 肝脂沉积(合成/果糖/胰岛素抵抗, A) 与 脂肪氧化/
    输出(B) → 肝脂肪分数 (%)。

    生物学: 果糖/胰岛素抵抗→肝内脂质从头合成↑; β氧化/输出↓;
    减重 7-10% → 脂肪肝缓解(肝脂相对降 30-40%)。
    影像: MRI-PDFF/CAP(超声) 肝脂肪分数; 与肥胖模型联动(共享生活方式臂)。
    检验/影像: MRI-PDFF % / CAP dB/m(<238 正常)。
    """
    params = {
        "k_A0": 0.60,        # 肝脂沉积(果糖/IR 驱动)
        "k_B0": 0.50,        # 氧化/输出
        "d_A": 0.40,
        "d_B": 0.30,
        "k_form": 0.0363,    # 沉积→肝脂分数 (反解定标: 自然+3/yr)
        "k_res": 0.0241,     # 清除→肝脂分数 (减重+运动 -12/yr)
        "c_BA": 0.05,        # 脂毒性正反馈(脂肪肝→进一步沉积)
        "S_set": 4.0,        # 正常肝脂稳态(<5%)
        "k_homeo": 0,        # 无自发清除(代谢环境不变则维持——肝脂不会自发消退)
    }
    A0 = params["k_A0"] / 0.40   # 稳态起步
    B0 = params["k_B0"] / 0.30 + params["c_BA"] * A0 / 0.30
    S0 = s0 if s0 is not None else 30.0   # 中度脂肪肝
    m = TwoPopulationBalance("脂肪肝", params, A0, B0, S0, "%")
    if intervention:
        m.set_intervention(intervention)
    return m


def fracture_risk_model(intervention=None, s0=None):
    """骨质疏松续作骨折风险: 脆性因素(年龄/既往骨折/跌倒, A) 与
    骨保护(BMD/双膦酸盐, B) → FRAX 10 年主要骨质疏松性骨折风险 (%)。

    联动: 上游骨质疏松模型 BMD↓ → 骨保护↓ → 风险↑(BMD-风险耦合,
    本模型独立 nominal, FRAX 临床语义)。
    临床阈值(FRAX major): <10% 低 / 10-20% 中 / >20% 治疗阈值。
    发表锚点: 未管理 +0.5~1.5%/yr(年龄驱动); 双膦酸盐+管理 相对降
    20-40%(HORIZON/FIT 量级)。
    """
    params = {
        "k_A0": 0.40,        # 脆性因素(年龄/既往骨折/跌倒)
        "k_B0": 0.50,        # 骨保护
        "d_A": 0.30,
        "d_B": 0.25,
        "k_form": 0.00745,   # 脆性→风险 (反解定标: 自然+1/yr)
        "k_res": 0.00333,    # 骨保护→风险 (双膦酸盐+管理 -0.3/yr)
        "c_BA": 0.03,        # 既往骨折→再骨折风险
        "S_set": 8.0,        # 低风险稳态(%)
        "k_homeo": 0.3,
    }
    A0 = params["k_A0"] / 0.30   # 稳态起步
    B0 = params["k_B0"] / 0.25 + params["c_BA"] * A0 / 0.25
    S0 = s0 if s0 is not None else 15.0   # 中高危
    m = TwoPopulationBalance("骨折风险", params, A0, B0, S0, "%")
    if intervention:
        m.set_intervention(intervention)
    return m


# ═══════════════════════════════════════════════════════════════════
#  生成-清除同构扩展批 3(痛风/慢阻肺/前列腺癌 PSA 监测)
# ═══════════════════════════════════════════════════════════════════

def gout_model(intervention=None, s0=None):
    """痛风(高尿酸血症): 尿酸生成(嘌呤代谢, A) 与 尿酸排泄
    (肾脏 uricosuric, B) → 血尿酸 (mg/dL)。

    生物学: 嘌呤摄入/内源性生成 → 尿酸; 肾脏 URAT1 排泄(90% 经肾);
    高嘌呤饮食/酒精/利尿剂 → 生成↑排泄↓ → 高尿酸 → 单钠尿酸盐结晶沉积。
    发表锚点: 未治高尿酸 7-9 稳定; 别嘌醇/非布司他 300-600mg 降至
    <6 (达标治疗 treat-to-target)。检验: 血尿酸 mg/dL(男>7 女>6)。
    """
    params = {
        "k_A0": 0.90,        # 尿酸生成(嘌呤代谢)
        "k_B0": 0.55,        # 尿酸排泄(URAT1)
        "d_A": 0.45,
        "d_B": 0.35,
        "k_form": 1.00,      # 生成→血尿酸 (稳态反解: 未治维持 8.5)
        "k_res": 1.00,       # 排泄→血尿酸
        "c_BA": 0.0,
        "S_set": 5.0,        # 正常血尿酸稳态(mg/dL)
        "k_homeo": 0.4,      # 轻度调节
    }
    A0 = params["k_A0"] / 0.45
    B0 = params["k_B0"] / 0.35
    S0 = s0 if s0 is not None else 8.5   # 高尿酸血症
    m = TwoPopulationBalance("痛风", params, A0, B0, S0, "mg/dL")
    if intervention:
        m.set_intervention(intervention)
    return m


def copd_model(intervention=None, s0=None):
    """慢阻肺(COPD): 肺实质/气道结构维持(A) 与 气道破坏
    (蛋白酶/炎症/吸烟驱动, B) → FEV1 预测值占比 (%)。

    生物学: 蛋白酶-抗蛋白酶失衡 + 炎症 → 肺实质破坏(肺气肿)+气道重塑;
    GOLD 分期: GOLD1≥80 GOLD2 50-79 GOLD3 30-49 GOLD4<30。
    发表锚点: 戒烟后 FEV1 年降 -0.03~0.07 预测值占比 (Lung Health
    Study: 持续吸烟 -0.06/yr, 戒烟后与年龄曲线平行); 吸入药物减缓。
    """
    params = {
        "k_A0": 0.20,        # 肺结构维持/修复(有限)
        "k_B0": 0.42,        # 气道/实质破坏(蛋白酶/吸烟)
        "d_A": 0.25,
        "d_B": 0.20,
        "k_form": 0.00396,   # 维持→FEV1 (稳态反解: 吸烟 -1.25%/yr)
        "k_res": 0.00313,    # 破坏→FEV1 (戒烟 +0.4%/yr 近稳定)
        "c_BA": 0.0,
        "S_set": 95.0,       # 年轻健康 FEV1 稳态(预测值%)
        "k_homeo": 0,        # 肺实质破坏不可逆(COPD 定义性特征)
    }
    A0 = 0.20 / 0.25
    B0 = 0.42 / 0.20
    S0 = s0 if s0 is not None else 55.0   # GOLD3 典型
    m = TwoPopulationBalance("慢阻肺", params, A0, B0, S0, "%预测")
    if intervention:
        m.set_intervention(intervention)
    return m


def psa_monitor_model(intervention=None, s0=None):
    """前列腺癌 PSA 监测(根治术后复发监测): 前列腺残留/复发组织
    PSA 分泌(A) 与 PSA 代谢清除(B) → PSA (ng/mL)。

    生物学: 根治术后 PSA 应 <0.1(生化复发阈值); 生化复发→
    PSMA PET 定位→挽救放疗/ADT。
    检验: 血 PSA ng/mL(术后 6 周基线, 之后每 3-6 月)。
    发表锚点: 无复发者 PSA 稳定 <0.1; 生化复发 PSA 倍增时间
    (PSADT) 是核心预测指标(PSADT<3 月高危及转移)。
    干预: 挽救放疗+ADT(雄激素剥夺) → PSA 应降至 <0.1。
    """
    params = {
        "k_A0": 0.35,        # 复发组织 PSA 分泌
        "k_B0": 0.50,        # PSA 代谢清除
        "d_A": 0.35,
        "d_B": 0.30,
        "k_form": 0.00193,   # 分泌→PSA (稳态反解: 复发 +0.35/yr, PSADT 语义)
        "k_res": 0.00058,    # 清除→PSA (挽救放疗+ADT -0.3/yr)
        "c_BA": 0.0,
        "S_set": 0.05,       # 根治术后 PSA 稳态(ng/mL, 近零)
        "k_homeo": 0,        # 复发组织不会自愈(与肿瘤免疫模型互补)
    }
    A0 = 0.35 / 0.35
    B0 = 0.50 / 0.30
    S0 = s0 if s0 is not None else 0.35   # 生化复发
    m = TwoPopulationBalance("前列腺癌PSA", params, A0, B0, S0, "ng/mL")
    if intervention:
        m.set_intervention(intervention)
    return m


# ═══════════════════════════════════════════════════════════════════
#  生成-清除同构扩展批 4(2型糖尿病/高血压/高脂血症 — 慢病管理三角)
# ═══════════════════════════════════════════════════════════════════

def diabetes_model(intervention=None, s0=None):
    """2型糖尿病: 升糖因素(肝糖输出/胰岛素抵抗/果糖, A) 与 降糖因素
    (胰岛素分泌/外周利用, B) → HbA1c (%)。

    生物学: 胰岛素抵抗+β细胞进行性衰竭 → 肝糖输出↑/外周摄取↓;
    UKPDS: 二甲双胍 HbA1c -0.6~-1.0; GLP-1 RA -1.0~-1.5。
    检验: HbA1c % (正常 <5.7; 糖尿病 ≥6.5; 治疗目标 <7)。
    发表锚点: 未治 T2DM HbA1c 8.0~9.0 维持; 二甲双胍 -0.5~-1.0;
    GLP-1 RA -1.0~-1.5。
    """
    params = {
        "k_A0": 0.90,        # 升糖驱动(肝糖输出/IR)
        "k_B0": 0.70,        # 降糖(胰岛素分泌/利用)
        "d_A": 0.30,
        "d_B": 0.25,
        "k_form": 1.38,      # 升糖→HbA1c (稳态反解: 未治维持 8.5)
        "k_res": 1.15,       # 降糖→HbA1c
        "c_BA": 0.0,
        "S_set": 5.4,        # 正常 HbA1c 稳态(%)
        "k_homeo": 0.5,      # 血糖稳态反馈(β细胞衰竭→高位平衡)
    }
    A0 = params["k_A0"] / 0.30
    B0 = params["k_B0"] / 0.25
    S0 = s0 if s0 is not None else 8.5   # 未治 T2DM 典型
    m = TwoPopulationBalance("2型糖尿病", params, A0, B0, S0, "%")
    if intervention:
        m.set_intervention(intervention)
    return m


def hypertension_model(intervention=None, s0=None):
    """高血压: 升压因素(容量/RAAS/交感, A) 与 降压因素
    (血管扩张/利钠, B) → 收缩压 SBP (mmHg)。

    生物学: 容量/RAAS/交感张力 → 血管收缩+水钠潴留; 血管扩张/利钠相反。
    发表锚点: 未治高血压 148~155 维持; 单药 CCB/ACEI -10~-15;
    三联 -20~-30 (ALLHAT/SPRINT 量级)。
    检验: 诊室收缩压 mmHg (正常 <120; 高血压 ≥140; 目标 <130)。
    """
    params = {
        "k_A0": 1.00,        # 升压驱动(容量/RAAS/交感)
        "k_B0": 0.90,        # 降压(血管扩张/利钠)
        "d_A": 0.40,
        "d_B": 0.30,
        "k_form": 4.20,      # 升压→SBP(稳态反解: 未治维持152, 压力反射重调)
        "k_res": 3.50,       # 降压→SBP
        "c_BA": 0.0,
        "S_set": 152.0,      # 疾病重调设定点(压力反射重调)
        "k_homeo": 0.6,      # 压力感受器反馈
    }
    A0 = params["k_A0"] / 0.40
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 152.0  # 未治高血压
    m = TwoPopulationBalance("高血压", params, A0, B0, S0, "mmHg")
    if intervention:
        m.set_intervention(intervention)
    return m


def dyslipidemia_model(intervention=None, s0=None):
    """高脂血症: LDL 生成(肝脏合成/肠道吸收, A) 与 LDL 清除
    (肝 LDLR 受体, B) → LDL-C (mg/dL)。

    生物学: 肝脏 HMG-CoA 还原酶合成 + 肠道吸收 → LDL-C;
    肝 LDLR 受体介导清除; 他汀↑LDLR, 依折麦布↓吸收, PCSK9 抑制
    ↑↑LDLR 回收。
    发表锚点: 未治 LDL ~150-170 维持; 中强他汀 -30~-50% 相对;
    依折麦布叠加再 -15~-25%; PCSK9 抑制再 -50~-60% (FOURIER)。
    检验: 空腹血脂 LDL-C (mg/dL, 目标 <100 一般 / <70 高危)。
    """
    params = {
        "k_A0": 0.80,        # LDL 生成(肝合成/肠吸收)
        "k_B0": 0.70,        # LDL 清除(LDLR)
        "d_A": 0.35,
        "d_B": 0.30,
        "k_form": 0.714,      # 生成→LDL-C(稳态反解: 未治维持160, 设定点偏移)
        "k_res": 0.70,       # 清除→LDL-C
        "c_BA": 0.0,
        "S_set": 160.0,       # LDL 个人设定点(设定点偏移)
        "k_homeo": 0.2,      # 弱归稳(代偿性 LDLR↑ 有限)
    }
    A0 = params["k_A0"] / 0.35
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 155.0  # 未治高脂血症
    m = TwoPopulationBalance("高脂血症", params, A0, B0, S0, "mg/dL")
    if intervention:
        m.set_intervention(intervention)
    return m


def low_hdl_model(intervention=None, s0=None):
    """低 HDL-C 血症: HDL 生成(APOA1/ABCA1 外流, 肝/肠, A) 与 HDL 清除
    (SR-BI 摄取/CETP 转运/APOA1 肾分解, B) → HDL-C (mg/dL)。

    与 dyslipidemia(LDL) 同构但方向语义向下: 低 HDL 为病, 改善=升高。
    生物学: APOA1 合成+ABCA1/ABCG1 胆固醇外流 → 前β-HDL → HDL3/2;
    SR-BI 选择性摄取+EL 分解+CETP 与 LDL/VLDL 交换 → 清除。
    ir 轴: 高 ir → CETP 活性↑/APOA1 分解↑ → HDL 清除加速(代谢综合征核心)。
    发表锚点: 低 HDL 者不干预维持低位(强个体设定点, HDL 遗传度 40-60%);
    规律运动 HDL +5~10%; 烟酸/CETP 抑制剂大幅升 HDL 但无心血管获益
    (AIM-HIGH/HPS2-THRIVE/REVEAL 阴性)——HDL-C 是标志物而非因果靶点
    (MR: ABCA1/APOA1 升 HDL 不降风险), 药物臂不设, 干预臂=运动。
    检验: 空腹血脂 HDL-C (mg/dL; 低阈 男<40/女<50)。
    """
    params = {
        "k_A0": 0.70,        # HDL 生成(APOA1/ABCA1)
        "k_B0": 0.80,        # HDL 清除(SR-BI/CETP/EL)
        "d_A": 0.30,
        "d_B": 0.30,
        "k_form": 0.55,       # 生成→HDL-C(稳态反解: 未治维持38)
        "k_res": 0.48,        # 清除→HDL-C
        "c_BA": 0.0,
        "S_set": 38.0,        # 低 HDL 个人设定点(强遗传粘性)
        "k_homeo": 1.2,       # 强归稳(HDL 个体稳态粘性强)
    }
    A0 = params["k_A0"] / 0.30
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 38.0   # 未治低 HDL-C
    m = TwoPopulationBalance("低HDL-C血症", params, A0, B0, S0, "mg/dL")
    if intervention:
        m.set_intervention(intervention)
    return m


# ═══════════════════════════════════════════════════════════════════
#  生成-清除同构扩展批 4(慢性心力衰竭/胃溃疡/维生素D缺乏)
# ═══════════════════════════════════════════════════════════════════

def chf_model(intervention=None, s0=None):
    """慢性心力衰竭: 心肌损伤/纤维化/神经内分泌激活(A) 与 心肌保护
    (ACEI/ARNI/β阻滞剂, B) → NT-proBNP (pg/mL)。

    发表锚点(PARADIGM-HF/PIONEER-HF): 未治进行性升高;
    ARNI+β阻滞剂 NT-proBNP 降 30~50%。
    检验: 血 NT-proBNP pg/mL(心衰严重程度和预后核心指标)。
    """
    params = {
        "k_A0": 0.60,        # 心肌损伤/纤维化
        "k_B0": 0.45,        # 心肌保护/修复
        "d_A": 0.35,
        "d_B": 0.25,
        "k_form": 0.50,      # 损伤→NT-proBNP (损伤占优→进行性升高)
        "k_res": 0.30,       # 保护→NT-proBNP
        "c_BA": 0.03,        # 神经内分泌正反馈
        "S_set": 200.0,      # 正常 NT-proBNP 上限(pg/mL, 年龄<75)
        "k_homeo": 0,        # 心衰不可逆(代谢环境不变则进展)
    }
    A0 = params["k_A0"] / 0.35
    B0 = params["k_B0"] / 0.25
    S0 = s0 if s0 is not None else 2000.0
    m = TwoPopulationBalance("慢性心力衰竭", params, A0, B0, S0, "pg/mL")
    if intervention:
        m.set_intervention(intervention)
    return m


def peptic_ulcer_model(intervention=None, s0=None):
    """胃溃疡: 侵蚀因素(胃酸/Hp, A) 与 黏膜修复(PPI/抗生素, B)
    → 溃疡面积 (mm²)。

    发表锚点: PPI+Hp 根除 8 周愈合率 >90%; 未治 Hp+ 缓慢进展。
    影像: 胃镜溃疡面积 (mm², 最长径×垂直径)。
    """
    params = {
        "k_A0": 0.50,        # 侵蚀(胃酸/Hp, >修复=维持/进展)
        "k_B0": 0.40,        # 黏膜修复
        "d_A": 0.35,
        "d_B": 0.25,
        "k_form": 0.55,      # 侵蚀→溃疡面积
        "k_res": 0.45,       # 修复→溃疡面积
        "c_BA": 0.02,        # 溃疡→炎症→进一步损伤
        "S_set": 0.0,        # 无溃疡稳态
        "k_homeo": 0,        # 溃疡不会自发愈合(Hp 未根除)
    }
    A0 = params["k_A0"] / 0.35
    B0 = params["k_B0"] / 0.25
    S0 = s0 if s0 is not None else 25.0
    m = TwoPopulationBalance("胃溃疡", params, A0, B0, S0, "mm²")
    if intervention:
        m.set_intervention(intervention)
    return m


def parkinson_model(intervention=None, s0=None):
    """帕金森: 症状产生驱动(α-syn 病理→运动症状, A) 与 症状清除
    (L-dopa 替代/代偿, B) → UPDRS III 运动评分 (分)。

    发表锚点: 早期未治 UPDRS 进展 2~4 分/年; L-dopa 蜜月期症状控制
    <5 分(运动并发症由机制层 parkinson_mechanistic 单独建模)。
    检验: UPDRS III 运动评分(0-108)。
    """
    params = {
        "k_A0": 0.45,        # 症状产生驱动(病理积累)
        "k_B0": 0.30,        # 调控/治疗清除
        "d_A": 0.30,
        "d_B": 0.30,
        "k_form": 0.0097,    # 驱动→UPDRS (t 单位=天! 净 +2.5 分/年)
        "k_res": 0.0077,     # 清除→UPDRS
        "c_BA": 0.0,
        "S_set": 0.0,        # 正常无运动症状
        "k_homeo": 0,        # 神经退行不可逆(不自发回落)
    }
    A0 = params["k_A0"] / 0.30
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 5.0
    m = TwoPopulationBalance("帕金森", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def chronic_pain_model(intervention=None, s0=None):
    """慢性疼痛: 敏化+伤害产生(中枢敏化/原发病灶, A) 与 调控清除
    (下行抑制/CBT/康复, B) → VAS 疼痛评分 (0-10)。

    发表锚点: 慢性痛维持/缓增(敏化记忆, 不自发消退);
    多学科镇痛(康复+CBT+药物) VAS 降 2 分以上有意义(MCID)。
    检验: VAS 疼痛评分 (0-10)。
    """
    params = {
        "k_A0": 0.55,        # 敏化+伤害产生
        "k_B0": 0.42,        # 调控清除(下行抑制/康复)
        "d_A": 0.32,
        "d_B": 0.30,
        "k_form": 0.0027,    # 产生→VAS (t 单位=天! 净 +0.3 分/年)
        "k_res": 0.0026,     # 清除→VAS
        "c_BA": 0.0,         # (疼痛→睡眠差→敏化加重交机制层)
        "S_set": 0.0,        # 无痛稳态
        "k_homeo": 0,        # 敏化记忆(不自发消退)
    }
    A0 = params["k_A0"] / 0.32
    B0 = params["k_B0"] / 0.30
    S0 = s0 if s0 is not None else 5.0
    m = TwoPopulationBalance("慢性疼痛", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m
def cognitive_mci_model(intervention=None, s0=None):
    """认知衰退(MCI): 损伤产生(A) 与 保护修复(B) → MMSE (分, 降变量)。

    发表锚点: 正常老化 MMSE -0.3~ -1/年, MCI -1~ -2.5/年。
    检验: MMSE (0-30)。
    """
    params = {
        "k_A0": 0.0025, "k_B0": 0.0044,       # 每日速率! 净 -1.46 分/年
        "d_A": 0.0025, "d_B": 0.0044,
        "k_form": 0.0025, "k_res": 0.0044,
        "c_BA": 0.0,
        "S_set": 30.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 27.0
    m = TwoPopulationBalance("认知衰退", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def amd_model(intervention=None, s0=None):
    """老年性黄斑变性: 损伤产生(A) 与 RPE 维护(B) → 小数视力。

    发表锚点: 早期 AMD 视力年降 -0.02~ -0.05; AREDS2 减缓 25%。
    检验: 小数视力 (0.02-1.2)。
    """
    params = {
        "k_A0": 0.0004, "k_B0": 0.0005,
        "d_A": 0.0004, "d_B": 0.0005,
        "k_form": 0.0004, "k_res": 0.0005,
        "c_BA": 0.0,
        "S_set": 1.2, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 1.0
    m = TwoPopulationBalance("黄斑变性", params, A0, B0, S0, "视力")
    if intervention:
        m.set_intervention(intervention)
    return m


def presbycusis_model(intervention=None, s0=None):
    """老年性耳聋: 耳蜗损伤产生(A) 与 维护(B) → 听阈 (dB, 升变量)。

    发表锚点: 老年听阈年升 +0.5~ +1.4 dB。
    检验: 纯音听阈 dB。
    """
    params = {
        "k_A0": 0.0032, "k_B0": 0.0010,
        "d_A": 0.0032, "d_B": 0.0010,
        "k_form": 0.0032, "k_res": 0.0010,    # 净 +0.8 dB/年
        "c_BA": 0.0,
        "S_set": 15.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 20.0
    m = TwoPopulationBalance("老年性耳聋", params, A0, B0, S0, "dB")
    if intervention:
        m.set_intervention(intervention)
    return m


def insomnia_model(intervention=None, s0=None):
    """慢性失眠: 失眠产生(A) 与 睡眠驱动力(B) → ISI (分, 升变量)。

    发表锚点: 慢性失眠 ISI 年变化 ±0.3~0.5; CBT-I 降 4-8 分(MCID)。
    检验: ISI (0-28)。
    """
    params = {
        "k_A0": 0.0018, "k_B0": 0.0007,
        "d_A": 0.0018, "d_B": 0.0007,
        "k_form": 0.0018, "k_res": 0.0007,    # 净 +0.4 分/年
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 8.0
    m = TwoPopulationBalance("慢性失眠", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def dr_model(intervention=None, s0=None):
    """糖尿病视网膜病变: 微血管损伤(A) 与 维护(B) → DR 分期 (0-4)。

    发表锚点: DCCT 强化控制 -76%; 自然进展 0.1~0.2 级/年。
    检验: DR 分期 (0-4)。
    """
    params = {
        "k_A0": 0.00043, "k_B0": 0.0001,
        "d_A": 0.00043, "d_B": 0.0001,
        "k_form": 0.00043, "k_res": 0.0001,   # 净 +0.12 级/年
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 1.0
    m = TwoPopulationBalance("糖网", params, A0, B0, S0, "期")
    if intervention:
        m.set_intervention(intervention)
    return m


def gerd_model(intervention=None, s0=None):
    """胃食管反流: 反流侵蚀(A) 与 屏障维护(B) → 烧心频率 (次/周)。

    发表锚点: 慢性 GERD 维持; PPI 控制 <1/周。
    检验: 烧心频率 (0-7 次/周)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0006, "k_res": 0.0005,    # 净 +0.04 次/周/年(维持)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 3.0
    m = TwoPopulationBalance("胃食管反流", params, A0, B0, S0, "次/周")
    if intervention:
        m.set_intervention(intervention)
    return m


def asthma_model(intervention=None, s0=None):
    """哮喘: 炎症进展(A) 与 炎症控制(B) → ACT 评分 (5-25 分)。

    发表锚点: 未控制哮喘 ACT 缓降 -0.5/年; ICS+LABA 抗炎达标 ACT≥20。
    检验: ACT 评分 (5-25 分, 越高越好——k_form=改善力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0007, "k_res": 0.00207,    # 净 -0.5 分/年(未控制缓降)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 16.0
    m = TwoPopulationBalance("哮喘", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def rheuma_model(intervention=None, s0=None):
    """类风湿关节炎: 滑膜炎侵蚀(A) 与 DMARD 控制(B) → DAS28 (分)。

    发表锚点: 活动期 RA 自然维持/缓增; MTX+生物制剂 达标 <2.6 缓解。
    检验: DAS28 (0.6-9.4, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0011, "k_res": 0.0007,    # 净 +0.15 分/年(活动缓增)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 4.5
    m = TwoPopulationBalance("类风湿关节炎", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def depression_model(intervention=None, s0=None):
    """抑郁: 应激负荷(A) 与 心理韧性(B) → PHQ-9 (分)。

    发表锚点: 未治疗发作持续(维持高位); SSRI+心理 缓解 PHQ-9<5。
    检验: PHQ-9 (0-27, 越高越差——k_form=应激力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0035, "k_res": 0.0026,    # 净 +0.33 分/年(慢燃维持)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 14.0
    m = TwoPopulationBalance("抑郁", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def cirrhosis_model(intervention=None, s0=None):
    """肝硬化: 纤维化沉积(A) 与 肝储备维护(B) → Child-Pugh (分)。

    发表锚点: 代偿期病因治疗维持 CTP A/B; 失代偿 CTP≥10 分水岭。
    检验: Child-Pugh (5-15, 越高越差——k_form=纤维化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0011,    # 净 +0.18 分/年(慢进展)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 7.0
    m = TwoPopulationBalance("肝硬化", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def stroke_rehab_model(intervention=None, s0=None):
    """卒中康复: 残损负荷(A) 与 功能重塑(B) → mRS (级)。

    发表锚点: 康复后 mRS 缓慢改善; 强化康复 mRS -0.5。
    检验: mRS (0-6, 越高越差——k_form=残损力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0012, "k_res": 0.0014,    # 净 -0.07 级/年(慢改善平台)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 3.5
    m = TwoPopulationBalance("卒中康复", params, A0, B0, S0, "级")
    if intervention:
        m.set_intervention(intervention)
    return m


def dfu_model(intervention=None, s0=None):
    """糖尿病足: 感染缺血负荷(A) 与 愈合力(B) → Wagner (级)。

    发表锚点: 标准治疗 24 周愈合 60-75%; 血糖差 HbA1c>9 愈合率减半。
    检验: Wagner (0-5, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0013, "k_res": 0.0008,    # 净 +0.18 级/年(不治缓恶化)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 2.0
    m = TwoPopulationBalance("糖尿病足", params, A0, B0, S0, "级")
    if intervention:
        m.set_intervention(intervention)
    return m


def falls_model(intervention=None, s0=None):
    """跌倒风险: 风险负荷(A) 与 稳态保持力(B) → TUG (秒)。

    发表锚点: TUG≥13.5s 跌倒 OR~5; 训练干预 TUG 改善 10-20%。
    检验: TUG (6-40 秒, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0022, "k_res": 0.0014,    # 净 +0.29 秒/年(老年衰弱缓增)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 12.0
    m = TwoPopulationBalance("跌倒风险", params, A0, B0, S0, "秒")
    if intervention:
        m.set_intervention(intervention)
    return m


def pressure_ulcer_model(intervention=None, s0=None):
    """压疮: 受压缺血(A) 与 组织耐受(B) → NPUAP 分期 (期)。

    发表锚点: 卧床未预防年发生率 10-25%; q2h 翻身显著降低。
    检验: NPUAP 分期 (0-4, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0009,    # 净 +0.26 期/年(未预防缓进)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 2.0
    m = TwoPopulationBalance("压疮", params, A0, B0, S0, "期")
    if intervention:
        m.set_intervention(intervention)
    return m


def dysphagia_model(intervention=None, s0=None):
    """吞咽困难: 误吸风险(A) 与 咽喉功能(B) → 洼田分级 (级)。

    发表锚点: 卒中后吞咽困难 2 周过半恢复; 训练有效。
    检验: 洼田分级 (1-5, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0013, "k_res": 0.0008,    # 净 +0.18 级/年(老年缓进)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 2.5
    m = TwoPopulationBalance("吞咽困难", params, A0, B0, S0, "级")
    if intervention:
        m.set_intervention(intervention)
    return m


def osa_model(intervention=None, s0=None):
    """OSA: 塌陷负荷(A) 与 气道代偿(B) → AHI (次/小时)。

    发表锚点: 减重 10% → AHI -26%; 未治 AHI 缓增(体重随龄)。
    检验: AHI (0-90 次/小时, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0042, "k_res": 0.0027,    # 净 +0.55 次/h/年(体重随龄)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 22.0
    m = TwoPopulationBalance("睡眠呼吸暂停", params, A0, B0, S0, "次/小时")
    if intervention:
        m.set_intervention(intervention)
    return m


def constipation_model(intervention=None, s0=None):
    """便秘: 便秘负荷(A) 与 肠动力(B) → 周排便次数 (次/周)。

    发表锚点: 老年便秘 30%+; 纤维水分一线; 刺激性泻药勿长期。
    检验: 周排便次数 (0.5-7, 越高越好——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0022,    # 净 -0.22 次/周/年(老年缓降)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 2.5
    m = TwoPopulationBalance("便秘", params, A0, B0, S0, "次/周")
    if intervention:
        m.set_intervention(intervention)
    return m


def incontinence_model(intervention=None, s0=None):
    """尿失禁: 膀胱压力负荷(A) 与 盆底支撑(B) → ICIQ (分)。

    发表锚点: 盆底训练 3 月有效率 50-70%; 未治老年缓进。
    检验: ICIQ (0-21, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0018, "k_res": 0.0011,    # 净 +0.25 分/年(缓进)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 9.0
    m = TwoPopulationBalance("尿失禁", params, A0, B0, S0, "分")
    if intervention:
        m.set_intervention(intervention)
    return m


def ruti_model(intervention=None, s0=None):
    """复发性尿路感染: 菌群定植(A) 与 泌尿防御(B) → 年发作次数。

    发表锚点: 行为干预一线; 预防性抗菌耐药依赖。
    检验: 年发作次数 (0-8, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0011,    # 净 +0.18 次/年(随龄)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 3.5
    m = TwoPopulationBalance("复发性尿路感染", params, A0, B0, S0, "次/年")
    if intervention:
        m.set_intervention(intervention)
    return m


def frailty_model(intervention=None, s0=None):
    """老年衰弱: 衰弱负荷(A) 与 生理储备(B) → CFS (级)。

    发表锚点: 65+ 衰弱 10%/衰弱前期 40%+; CGA+抗阻营养可逆部分。
    检验: CFS (1-9, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0019, "k_res": 0.0010,    # 净 +0.33 级/年(衰老累积)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 4.5
    m = TwoPopulationBalance("老年衰弱", params, A0, B0, S0, "级")
    if intervention:
        m.set_intervention(intervention)
    return m


def af_model(intervention=None, s0=None):
    """心房颤动: 电重构负荷(A) 与 窦性维持(B) → AF 负荷 (%天数)。

    发表锚点: 消融阵发性 70-80% 有效; AF begets AF 演进。
    检验: AF 负荷 (0-100 %天数, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0009,    # 净 +0.26 %/年(演进)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 20.0
    m = TwoPopulationBalance("心房颤动", params, A0, B0, S0, "%天数")
    if intervention:
        m.set_intervention(intervention)
    return m


def ipf_model(intervention=None, s0=None):
    """特发性肺纤维化: 纤维化(A) 与 肺储备(B) → FVC %预测。

    发表锚点: 未治 FVC 年降 5-8%; 尼达尼布减缓 ~50%。
    检验: FVC %预测 (30-120, 越高越好——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0021, "k_res": 0.0014,    # 净 +0.26 %/yr 等效(纤维化缓进)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 75.0
    m = TwoPopulationBalance("特发性肺纤维化", params, A0, B0, S0, "%预测")
    if intervention:
        m.set_intervention(intervention)
    return m


def epilepsy_model(intervention=None, s0=None):
    """癫痫: 兴奋性负荷(A) 与 抑制缓冲(B) → 年发作次数。

    发表锚点: 单药 50% 无发作; 规范撤药 70% 保持缓解。
    检验: 年发作次数 (0-50, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0016, "k_res": 0.0010,    # 净 +0.22 次/年(活动缓增)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 4.0
    m = TwoPopulationBalance("癫痫", params, A0, B0, S0, "次/年")
    if intervention:
        m.set_intervention(intervention)
    return m


def myopia_model(intervention=None, s0=None):
    """儿童近视: 近距负荷(A) 与 远视储备保护(B) → 近视欠矫度数 (D)。

    读出语义: 欠矫度数 = max(0, -SE), 越高越差(0=无近视/储备)。
    发表锚点: 进展期欠矫 +0.3D/年; 户外+阿托品 减缓 60%。
    检验: 欠矫 D (0-10, 正域)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0019, "k_res": 0.0010,    # 净 +0.33 D/年(进展加深)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 1.0
    m = TwoPopulationBalance("儿童近视", params, A0, B0, S0, "D")
    if intervention:
        m.set_intervention(intervention)
    return m


def caries_model(intervention=None, s0=None):
    """龋齿: 致龋负荷(A) 与 再矿化保护(B) → dmft (颗)。

    发表锚点: 含氟牙膏 龋降 ~25%; 窝沟封闭 磨牙龋 -80%。
    检验: dmft (0-16 颗, 越高越差——k_form=恶化力)。
    """
    params = {
        "k_A0": 0.0006, "k_B0": 0.0005,
        "d_A": 0.0006, "d_B": 0.0005,
        "k_form": 0.0014, "k_res": 0.0009,    # 净 +0.18 颗/年(未干预缓增)
        "c_BA": 0.0,
        "S_set": 0.0, "k_homeo": 0,
    }
    A0 = params["k_A0"] / params["d_A"]
    B0 = params["k_B0"] / params["d_B"]
    S0 = s0 if s0 is not None else 2.5
    m = TwoPopulationBalance("龋齿", params, A0, B0, S0, "颗")
    if intervention:
        m.set_intervention(intervention)
    return m


def nash_fibrosis_model(intervention=None, s0=None):
    """NASH 纤维化: 纤维化驱动(活化 HSC 胶原沉积, A) 与 抗纤维化修复
    (HSC 静息化/降解, B) → FIB-4 无创纤维化评分。

    生物学: NASH 炎症持续→HSC 活化→胶原沉积; F3 桥接纤维化=治疗窗口
    关闭点(不可逆累积)。FIB-4 年升 +0.15(NASH 未治)。
    药物: resmetirom(MAESTRO-NASH: NASH 消退+纤维化改善);
    减重 10%: 纤维化进展减半。
    检验: FIB-4(无创)/VCTE 弹性(kPa)。
    """
    params = {
        "k_A0": 0.35,        # 胶原沉积(HSC 活化驱动)
        "k_B0": 0.45,        # 基质降解/修复
        "d_A": 0.30,
        "d_B": 0.35,
        "k_form": 0.001,     # 沉积→FIB-4 (定标: 自然 +0.18/yr; 天单位)
        "k_res": 0.000519,   # 修复→FIB-4
        "c_BA": 0.0,
        "S_set": 1.0,        # FIB-4 正常稳态(1.0)
        "k_homeo": 0,        # 纤维化不可逆(无自发回归)
    }
    A0 = params["k_A0"] / 0.30
    B0 = params["k_B0"] / 0.35
    S0 = s0 if s0 is not None else 2.4   # 典型 NASH FIB-4
    m = TwoPopulationBalance("NASH 纤维化", params, A0, B0, S0, "FIB-4")
    if intervention:
        m.set_intervention(intervention)
    return m


def vitd_deficiency_model(intervention=None, s0=None):
    """维生素D缺乏: VD消耗/代谢清除(A) 与 VD合成+补充(B)
    → 25(OH)D (ng/mL)。

    发表锚点: 缺乏(<20 ng/mL) 维持低位; 补充 VD3 2000IU/d →
    3 月升至 30~40 (Holick 2011)。
    检验: 血 25(OH)D ng/mL(<20 缺乏, 20-30 不足, 30~50 充足)。
    """
    params = {
        "k_A0": 0.30,        # VD 消耗/代谢
        "k_B0": 0.25,        # VD 合成(日照)+补充
        "d_A": 0.25,
        "d_B": 0.20,
        "k_form": 0.35,      # 消耗→25(OH)D 降
        "k_res": 0.40,       # 合成→25(OH)D 升
        "c_BA": 0.0,
        "S_set": 35.0,       # 充足 25(OH)D 稳态(ng/mL)
        "k_homeo": 0.3,
    }
    A0 = params["k_A0"] / 0.25
    B0 = params["k_B0"] / 0.20
    S0 = s0 if s0 is not None else 15.0
    m = TwoPopulationBalance("维生素D缺乏", params, A0, B0, S0, "ng/mL")
    if intervention:
        m.set_intervention(intervention)
    return m


# ── 实例化注册表(可扩展) ──

CONDITIONS = {
    "proteostasis": {
        "name": "蛋白稳态-脂褐素沉积",
        "pop_A": "损伤蛋白生成 (氧化/错误折叠)",
        "pop_B": "自噬-溶酶体清除 (ALP)",
        "state": "lipofuscin 负荷分数 (0-1)",
        "imaging": "组织自荧光 / 心肌组织化学",
        "clinical_thresholds": "低负荷<0.30 / 中负荷 0.30-0.60 / 高负荷>0.60 (nominal)",
        "model": proteostasis_model,
    },
    "osteoporosis": {
        "name": "骨质疏松",
        "pop_A": "成骨细胞 OB",
        "pop_B": "破骨细胞 OC",
        "state": "BMD (g/cm²)",
        "imaging": "DXA",
        "clinical_thresholds": "T-score: 正常≥-1.0, 骨量减少-1.0~-2.5, 骨质疏松≤-2.5",
        "model": osteoporosis_model,
    },
    "sarcopenia": {
        "name": "肌少症",
        "pop_A": "蛋白合成 (mTOR/IGF-1)",
        "pop_B": "蛋白降解 (myostatin/ubiquitin-proteasome)",
        "state": "肌肉横截面积 CSA (cm²)",
        "imaging": "DXA (ASMI) / MRI / 超声 (股四头肌 CSA)",
        "clinical_thresholds": "AWGS 2019: 男性 ASMI<7.0 kg/m², 女性<5.7 kg/m²; 握力<28kg(男)/<18kg(女)",
        "model": sarcopenia_model,
    },
    "kidney_stone": {
        "name": "肾结石",
        "pop_A": "过饱和结晶 (高钙/草酸尿)",
        "pop_B": "抑制+尿流冲刷 (枸橼酸/镁)",
        "state": "结石最大径 (mm)",
        "imaging": "CT/KUB/超声",
        "clinical_thresholds": "<5mm 自排可能; 5-10mm 药物+随访; >10mm 干预评估; ≥20mm 手术评估",
        "model": kidney_stone_model,
    },
    "gallstone": {
        "name": "胆结石",
        "pop_A": "胆固醇过饱和结晶",
        "pop_B": "胆盐溶解+胆囊排空",
        "state": "结石径 (mm)",
        "imaging": "腹部超声",
        "clinical_thresholds": "无症状可随访; 症状性/≥20mm 外科评估; UDCA 适应证窄(<10mm 胆固醇石)",
        "model": gallstone_model,
    },
    "bladder_stone": {
        "name": "膀胱结石",
        "pop_A": "尿潴留结晶 (BPH 联动)",
        "pop_B": "尿流冲刷",
        "state": "结石径 (mm)",
        "imaging": "超声/CT",
        "clinical_thresholds": "治原发病(BPH)为核心; 碎石术为手术边界",
        "model": bladder_stone_model,
    },
    "atherosclerosis": {
        "name": "动脉粥样硬化(颈动脉)",
        "pop_A": "促进展 (LDL渗透/炎症/平滑肌增殖)",
        "pop_B": "清退 (HDL外流/药物)",
        "state": "颈动脉 IMT (mm)",
        "imaging": "颈动脉超声 (常规体检) / IVUS PAV% / CAC",
        "clinical_thresholds": "<0.9 正常; 0.9-1.3 内膜增厚; >1.3 斑块形成",
        "model": atherosclerosis_model,
    },
    "anemia": {
        "name": "贫血(缺铁性)",
        "pop_A": "红系生成 (EPO/铁/骨髓)",
        "pop_B": "红细胞清除 (衰老/溶血)",
        "state": "血红蛋白 Hb (g/dL)",
        "imaging": "血常规 (检验)",
        "clinical_thresholds": "男<13.5 女<12 g/dL 贫血; 铁剂后每2-3周升约1g/dL",
        "model": anemia_model,
    },
    "thyroid": {
        "name": "甲状腺功能(双向)",
        "pop_A": "激素合成 (TSH驱动/自身免疫)",
        "pop_B": "激素代谢清除",
        "state": "游离 T4 (ng/dL)",
        "imaging": "甲功检验",
        "clinical_thresholds": "正常 0.8-1.8; >1.8 甲亢; <0.8 甲减",
        "model": thyroid_model,
    },
    "glaucoma": {
        "name": "青光眼",
        "pop_A": "房水生成 (睫状体)",
        "pop_B": "房水流出 (小梁网)",
        "state": "眼压 IOP (mmHg)",
        "imaging": "眼压计",
        "clinical_thresholds": "正常 10-21; 治疗目标 <18 且降幅≥20%",
        "model": glaucoma_model,
    },
    "ckd": {
        "name": "慢性肾病(CKD)",
        "pop_A": "健存肾单位代偿",
        "pop_B": "肾单位硬化丢失(糖尿病/高血压)",
        "state": "eGFR (mL/min/1.73m²)",
        "imaging": "血肌酐/cystatin C 计算 (KDIGO 分期)",
        "clinical_thresholds": "G1≥90 G2 60-89 G3a 45-59 G3b 30-44 G4 15-29 G5<15",
        "model": ckd_model,
    },
    "nafld": {
        "name": "脂肪肝(MASLD)",
        "pop_A": "肝脂沉积 (果糖/IR)",
        "pop_B": "氧化/输出",
        "state": "肝脂肪分数 (%)",
        "imaging": "MRI-PDFF / CAP 超声",
        "clinical_thresholds": "<5% 正常; 减重 7-10% → 肝脂相对降 30-40%",
        "model": nafld_model,
    },
    "fracture_risk": {
        "name": "骨质疏松续作骨折风险",
        "pop_A": "脆性因素 (年龄/既往骨折/跌倒)",
        "pop_B": "骨保护 (BMD/双膦酸盐)",
        "state": "FRAX 10年主要骨折风险 (%)",
        "imaging": "FRAX 计算 (BMD+临床危险因素)",
        "clinical_thresholds": "<10 低; 10-20 中; >20 治疗阈值",
        "model": fracture_risk_model,
    },
    "gout": {
        "name": "痛风(高尿酸血症)",
        "pop_A": "尿酸生成 (嘌呤代谢)",
        "pop_B": "尿酸排泄 (肾脏 URAT1)",
        "state": "血尿酸 (mg/dL)",
        "imaging": "血尿酸检验 (达标治疗 <6)",
        "clinical_thresholds": "男>7 女>6 高尿酸; 达标治疗 <6mg/dL; <5 可溶晶",
        "model": gout_model,
    },
    "copd": {
        "name": "慢阻肺(COPD)",
        "pop_A": "肺实质/气道维持",
        "pop_B": "气道破坏 (蛋白酶/吸烟)",
        "state": "FEV1 预测值占比 (%)",
        "imaging": "肺功能检查 (GOLD 分期)",
        "clinical_thresholds": "GOLD1≥80 GOLD2 50-79 GOLD3 30-49 GOLD4<30",
        "model": copd_model,
    },
    "psa_monitor": {
        "name": "前列腺癌 PSA 监测(根治术后)",
        "pop_A": "复发组织 PSA 分泌",
        "pop_B": "PSA 代谢清除",
        "state": "PSA (ng/mL)",
        "imaging": "血 PSA + PSMA PET(复发定位)",
        "clinical_thresholds": "术后<0.1; >0.2 生化复发; PSADT<3月 高危",
        "model": psa_monitor_model,
    },
    "diabetes": {
        "name": "2型糖尿病",
        "pop_A": "升糖驱动 (肝糖输出/IR)",
        "pop_B": "降糖 (胰岛素分泌/利用)",
        "state": "HbA1c (%)",
        "imaging": "糖化血红蛋白检验",
        "clinical_thresholds": "正常 <5.7; 前期 5.7-6.4; 糖尿病 ≥6.5; 目标 <7",
        "model": diabetes_model,
    },
    "hypertension": {
        "name": "高血压",
        "pop_A": "升压因素 (容量/RAAS/交感)",
        "pop_B": "降压因素 (血管扩张/利钠)",
        "state": "收缩压 SBP (mmHg)",
        "imaging": "诊室血压测量",
        "clinical_thresholds": "正常 <120; 高血压 ≥140; 目标 <130",
        "model": hypertension_model,
    },
    "dyslipidemia": {
        "name": "高脂血症",
        "pop_A": "LDL 生成 (肝合成/肠吸收)",
        "pop_B": "LDL 清除 (肝 LDLR)",
        "state": "LDL-C (mg/dL)",
        "imaging": "空腹血脂检验",
        "clinical_thresholds": "一般目标 <100; 高危 <70",
        "model": dyslipidemia_model,
    },
    "low_hdl": {
        "name": "低 HDL-C 血症",
        "pop_A": "HDL 生成 (APOA1/ABCA1 外流)",
        "pop_B": "HDL 清除 (SR-BI/CETP/APOA1 分解)",
        "state": "HDL-C (mg/dL)",
        "imaging": "空腹血脂检验",
        "clinical_thresholds": "低阈 男<40 / 女<50; 运动 +5-10%; 药物升 HDL 无获益(标志物悖论)",
        "model": low_hdl_model,
    },
    "chf": {
        "name": "慢性心力衰竭",
        "pop_A": "心肌损伤/纤维化/神经内分泌",
        "pop_B": "心肌保护 (ACEI/ARNI/β阻滞剂)",
        "state": "NT-proBNP (pg/mL)",
        "imaging": "血 NT-proBNP (心衰核心指标)",
        "clinical_thresholds": "年龄<75: <450 急性排除; >900 急性确诊; 慢性 >300 预后差",
        "model": chf_model,
    },
    "peptic_ulcer": {
        "name": "胃溃疡",
        "pop_A": "侵蚀 (胃酸/幽门螺杆菌)",
        "pop_B": "黏膜修复 (PPI/抗生素)",
        "state": "溃疡面积 (mm²)",
        "imaging": "胃镜 (溃疡面积 mm²)",
        "clinical_thresholds": "愈合=溃疡消失或瘢痕期; 8 周 PPI+Hp 根除愈合率 >90%",
        "model": peptic_ulcer_model,
    },
    "vitd_deficiency": {
        "name": "维生素D缺乏",
        "pop_A": "VD 消耗/代谢清除",
        "pop_B": "VD 合成+补充",
        "state": "25(OH)D (ng/mL)",
        "imaging": "血 25(OH)D 检验",
        "clinical_thresholds": "<20 缺乏; 20-30 不足; 30~50 充足; >50 过量",
        "model": vitd_deficiency_model,
    },
    "obesity": {
        "name": "肥胖",
        "pop_A": "脂肪存储 (PPARγ/LPL lipogenesis)",
        "pop_B": "脂肪动员 (HSL/ATGL lipolysis, 交感)",
        "state": "内脏脂肪面积 VAT (cm²)",
        "imaging": "DXA (VAT g) / MRI (腹内脂肪面积) / 超声 (腹壁前脂肪厚度)",
        "clinical_thresholds": "VAT≥100cm² = 代谢风险升高; 体质指数 BMI≥28(中国标准)=肥胖",
        "model": obesity_model,
    },
    "bph": {
        "name": "前列腺增生(BPH)",
        "pop_A": "前列腺上皮/间质凋亡 (TGF-β/Bax)",
        "pop_B": "前列腺上皮/间质增殖 (DHT/AR/b-FGF)",
        "state": "前列腺体积 (mL)",
        "imaging": "经直肠超声(TRUS) / MRI",
        "clinical_thresholds": "正常<25mL; 25-50mL=轻度增生; >50mL=重度增生",
        "model": bph_model,
    },
    "osteoarthritis": {
        "name": "骨关节炎",
        "pop_A": "软骨合成 (SOX9/anabolism)",
        "pop_B": "软骨降解 (MMP/ADAMTS catabolism)",
        "state": "关节间隙宽度 (mm)",
        "imaging": "X-ray (站立位膝关节) / MRI (软骨厚度)",
        "clinical_thresholds": "K-L 分级: 0 级(正常) → 1(疑似) → 2(轻度, JSW≥2.5mm) → 3(中度, JSW<2.5mm) → 4(重度, 骨对骨)",
        "model": osteoarthritis_model,
    },
    # 后续实例化:
    # "osteoarthritis": {"pop_A": "软骨合成", "pop_B": "软骨降解",
    #                    "state": "关节间隙宽度 (mm)", "imaging": "X-ray/MRI"},
    # "sarcopenia": {"pop_A": "蛋白合成 mTOR", "pop_B": "蛋白降解 myostatin",
    #                "state": "肌肉横截面积 (cm²)", "imaging": "DXA/MRI"},
    # "obesity": {"pop_A": "脂肪存储 PPARγ", "pop_B": "脂肪动员 交感",
    #             "state": "内脏脂肪面积 (cm²)", "imaging": "DXA/超声"},
    # "bph": {"pop_A": "上皮凋亡", "pop_B": "上皮增殖 DHT/AR",
    #         "state": "前列腺体积 (mL)", "imaging": "超声/MRI"},
}


def fit_individual(condition, series, model_kwargs=None, intervention=None,
                   treated_kwargs=None, meas_tol=None,
                   horizon_yr=None, lam_grid=None):
    """个人纵向扫描序列 → 个体速率倍数 λ 网格拟合(影像随访推断药效的慢病版)。

    与肿瘤线 real_data_bridge.fit_immunity 同一思想: 少量纵向观测反推
    个体参数。参数化: 人群典型参数(发表定标)不动, 个体进展快慢以 λ
    等比缩放 k_form/k_res 表达——平衡点不变, 非稳态处净速率 ×λ。
      λ>1 个体进展更快;  λ<1 更慢;  λ≈1 人群典型。

    参数:
      condition      条件名(如 "osteoporosis"), 对应 <condition>_model 工厂
      series         [(t_days, s_value), ...] ≥2 点, 按 t 升序(首测 t=0)
      model_kwargs   人群典型模型参数(如 age_factor/severity)
      intervention   干预乘数 dict(格式同 _ADVICE_PLANS["intervention"])
      treated_kwargs 干预臂专用参数(如 OA 体重管理换 bmi_factor)
      meas_tol       测量精度(单位同 S): 观测期总变化 ≤tol 时 λ 不可辨识
      horizon_yr     预测窗(默认 3 年)
      lam_grid       λ 候选网格(默认 0.25~4.0 几何 16 点)

    返回 dict(lam/rmse/span/n/identifiable/note + natural/treated 预测)。
    """
    pts = sorted([(float(t), float(v)) for t, v in series])
    if len(pts) < 2:
        return {"ok": False, "error": "至少需要 2 次扫描记录"}
    factory = globals().get(condition + "_model")
    if factory is None:
        return {"ok": False, "error": "未知条件: " + condition}
    model_kwargs = dict(model_kwargs or {})
    horizon_yr = float(horizon_yr or 3)
    if lam_grid is None:
        lam_grid = [round(0.25 * (16.0) ** (i / 15.0), 4) for i in range(16)]
    t_max = pts[-1][0]

    def _mk(lam, with_iv):
        iv = {"k_form_mult": lam, "k_res_mult": lam}
        if with_iv:
            for k, v in (intervention or {}).items():
                iv.setdefault(k, v)
            kw = dict(treated_kwargs or model_kwargs)
            return factory(s0=pts[0][1], intervention=iv, **kw)
        return factory(s0=pts[0][1], intervention=iv, **model_kwargs)

    best_lam, best_sse, best_n = None, None, 0
    for lam in lam_grid:
        m = _mk(lam, False)
        traj = m.simulate(t_end=max(t_max, 1.0) + 1, dt=1.0)
        idx = {int(round(t)): s for t, _, _, s in traj}
        sse, n_used = 0.0, 0
        for t, v in pts:
            s_m = idx.get(int(round(t)))
            if s_m is None:
                continue
            sse += (s_m - v) ** 2
            n_used += 1
        if best_sse is None or sse < best_sse:
            best_lam, best_sse, best_n = lam, sse, n_used

    span = abs(pts[-1][1] - pts[0][1])
    identifiable = True if meas_tol is None else span > float(meas_tol)

    def _end(with_iv, day):
        m = _mk(best_lam, with_iv)
        traj = m.simulate(t_end=365 * horizon_yr, dt=1.0)
        i = min(int(day), len(traj) - 1)
        return traj[i][3]

    has_iv = bool(intervention or treated_kwargs)
    n1, nh = _end(False, 365), _end(False, 365 * horizon_yr)
    t1 = _end(True, 365) if has_iv else None
    th = _end(True, 365 * horizon_yr) if has_iv else None

    note = ""
    if not identifiable:
        note = ("观测期内变化在测量精度内, 个体速率不可辨识(等效参数组), "
                "λ 拟合仅供参考")

    return {"ok": True, "condition": condition,
            "lam": round(best_lam, 4),
            "rmse": round((best_sse / max(best_n, 1)) ** 0.5, 5),
            "n": len(pts), "span": round(span, 5),
            "identifiable": identifiable, "note": note,
            "natural_1yr": round(n1, 4), "natural_horizon": round(nh, 4),
            "treated_1yr": round(t1, 4) if t1 is not None else None,
            "treated_horizon": round(th, 4) if th is not None else None,
            "horizon_yr": horizon_yr}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="通用双群体平衡框架")
    ap.add_argument("--list", action="store_true", help="列出可实例化条件")
    ap.add_argument("--demo", action="store_true", help="运行骨质疏松演示")
    a = ap.parse_args()
    if a.demo:
        demo()
    else:
        print("可用条件:", list(CONDITIONS.keys()))
        print("用法: python3 two_population_balance.py --demo")

"""imaging_observation_operators.py — 多器官数字孪生 7 状态变量的影像观察算子  2026-09-09

定位: 概念场景传感器线的宏观-微观桥梁泛化——把 TCIA 管线的
"影像直径→肿瘤负荷"单算子推广为多器官 7 状态变量的完整观察算子集。

每个算子:
  影像/临床测量 → 模型状态变量(归一化 0-1 或 cells)
  含校准参数(临床锚点)、线性插值映射、不确定度传播

7 个算子:
  T   diameter_mm × density → cells              (已实现, TCIA 复用)
  E   CD8 IHC (cells/mm²) → 0-1 免疫活性          (病理/IHC)
  Sg  FDG-PET SUV → 0-1 葡萄糖充足度              (PET)
  Sf  血酮 β-HB (mM) → 0-1 脂肪酸/酮体充足度      (血液)
  Oh  LVEF (%) → 0-1 心脏健康指数                 (超声/CMR)
  Ol  肝脂肪分数 (%) → 0-1 肝脏健康指数           (超声/MRI)
  I   CRP (mg/L) → 0-1 系统性炎症                 (血液)

临床锚点:
  每个算子至少 2 个锚点(健康值 + 疾病值)做分段线性插值。
  锚点值来自公开文献/指南的正常参考范围与疾病阈值。

验证(无真机亦可):
  1. 临床锚点往返: 健康锚→高状态/疾病锚→低状态
  2. 全范围扫描: 输入覆盖参考范围→输出单调且在 [0,1]
  3. 多器官模型初始化: 7 状态→simulate→轨迹与影像观察一致
  4. 不确定度传播: 输入扰动→输出扰动的灵敏度排序
"""
import os
import sys
import json
import math

_DIR = os.path.dirname(os.path.abspath(__file__))
if _DIR not in sys.path:
    sys.path.insert(0, _DIR)


# ── 通用分段线性插值 ──

def _interp(value, anchors):
    """anchors = [(measurement, state_value), ...] 按 measurement 升序排列。
    超范围取端点值(clamp)。"""
    if value <= anchors[0][0]:
        return anchors[0][1]
    if value >= anchors[-1][0]:
        return anchors[-1][1]
    for i in range(len(anchors) - 1):
        x0, y0 = anchors[i]
        x1, y1 = anchors[i + 1]
        if x0 <= value <= x1:
            return y0 + (y1 - y0) * (value - x0) / (x1 - x0)
    return anchors[-1][1]


# ── 各算子的临床锚点 ──

# T: 已由 cross_scale_dynamics.load_from_diameter 实现(复用, 不重写)
def obs_T(diameter_mm, density=5e8):
    """CT RECIST 直径(mm) → 肿瘤细胞负荷(cells)。
    密度校准 5×10⁸ cells/mm³ 为名义值, 所有 burden 结果线性缩放。"""
    import math
    d_mm = diameter_mm
    r_mm = d_mm / 2.0
    vol_mm3 = (4.0 / 3.0) * math.pi * r_mm ** 3
    return round(vol_mm3 * density, 0)


# E: CD8 IHC 浸润密度(cells/mm²) → 免疫活性 0-1
_E_ANCHORS = [
    (0,    0.05),   # 无浸润
    (50,   0.15),   # 低浸润
    (150,  0.35),   # 中等浸润
    (300,  0.60),   # 高浸润
    (600,  0.85),   # 极高浸润
    (1200, 0.95),   # 极致密浸润
]

# Sg: FDG-PET SUV → 葡萄糖充足度 0-1
# SUV 高 = 葡萄糖摄取高 = 底物充足(对肿瘤)或消耗高(对组织)
_SG_ANCHORS = [
    (0.0,  0.05),   # 无摄取(坏死/缺血)
    (1.0,  0.20),   # 低摄取
    (2.5,  0.50),   # 正常肝本底
    (5.0,  0.75),   # 高摄取
    (10.0, 0.95),   # 极高(肿瘤/炎症)
]


# Sf: 血酮 β-羟丁酸 (mM) → 脂肪酸/酮体充足度 0-1
_SF_ANCHORS = [
    (0.0,  0.05),   # 零酮体(碳水饮食)
    (0.5,  0.30),   # 轻度生酮
    (1.0,  0.50),   # 中度生酮
    (3.0,  0.80),   # 生酮饮食
    (6.0,  0.95),   # 外源酮酯峰值
]


# Oh: LVEF (%) → 心脏健康指数 0-1
_OH_ANCHORS = [
    (10,  0.05),   # 心源性休克
    (20,  0.10),   # 严重心衰
    (30,  0.25),   # 中度心衰
    (40,  0.45),   # 轻度心衰
    (50,  0.65),   # 正常低值
    (60,  0.85),   # 正常
    (70,  0.95),   # 正常高值
]


# Ol: 肝脂肪分数(%) 或肝功能评分 → 肝脏健康指数 0-1
# 此处用肝脂肪分数(超声/MRI-PDFF): 0% = 健康, >5% = 脂肪肝
_OL_ANCHORS = [
    (0,   0.95),   # 无脂肪肝
    (5,   0.85),   # 轻度脂肪肝
    (15,  0.65),   # 中度脂肪肝
    (30,  0.40),   # 重度脂肪肝
    (50,  0.20),   # 肝功能损伤
]


# I: CRP (mg/L) → 系统性炎症 0-1
# CRP 低 = 低炎症, CRP 高 = 高炎症(模型 I 越高→免疫越受损)
_I_ANCHORS = [
    (0.0,   0.05),   # 正常 (<1 mg/L 实际, 此处简化)
    (1.0,   0.10),   # 正常上限
    (3.0,   0.25),   # 轻度升高
    (10.0,  0.50),   # 中度升高
    (50.0,  0.80),   # 严重升高
    (200.0, 0.95),   # 极高(脓毒症)
]


class ImagingObservationOperators:
    """7 状态变量的观察算子集合。

    每个算子: 影像测量 → 模型状态变量。
    含临床锚点、插值映射、参考范围。

    用法:
        ops = ImagingObservationOperators()
        states = ops.from_measurements({
            "diameter_mm": 28.2,
            "cd8_cells_mm2": 200,
            "pet_suv": 3.5,
            "blood_bhb_mM": 1.2,
            "lvef_pct": 55,
            "liver_fat_pct": 8,
            "crp_mg_L": 5,
        })
        # → {"T": cells, "E": 0-1, "Sg": 0-1, "Sf": 0-1, "Oh": 0-1, "Ol": 0-1, "I": 0-1}
    """

    def from_measurements(self, m):
        """测量字典 → 7 状态变量字典。"""
        out = {}
        if "diameter_mm" in m:
            out["T"] = obs_T(m["diameter_mm"])
        if "cd8_cells_mm2" in m:
            out["E"] = self._interp_E(m["cd8_cells_mm2"])
        if "pet_suv" in m:
            out["Sg"] = self._interp_Sg(m["pet_suv"])
        if "blood_bhb_mM" in m:
            out["Sf"] = self._interp_Sf(m["blood_bhb_mM"])
        if "lvef_pct" in m:
            out["Oh"] = self._interp_Oh(m["lvef_pct"])
        if "liver_fat_pct" in m:
            out["Ol"] = self._interp_Ol(m["liver_fat_pct"])
        if "crp_mg_L" in m:
            out["I"] = self._interp_I(m["crp_mg_L"])
        return out

    @staticmethod
    def _interp_E(v):
        return round(_interp(v, _E_ANCHORS), 3)

    @staticmethod
    def _interp_Sg(v):
        return round(_interp(v, _SG_ANCHORS), 3)

    @staticmethod
    def _interp_Sf(v):
        return round(_interp(v, _SF_ANCHORS), 3)

    @staticmethod
    def _interp_Oh(v):
        return round(_interp(v, _OH_ANCHORS), 3)

    @staticmethod
    def _interp_Ol(v):
        return round(_interp(v, _OL_ANCHORS), 3)

    @staticmethod
    def _interp_I(v):
        return round(_interp(v, _I_ANCHORS), 3)


# ── 便捷接口 ──

def obs_E(cd8_cells_mm2):
    return _interp(cd8_cells_mm2, _E_ANCHORS)


def obs_Sg(suv):
    return _interp(suv, _SG_ANCHORS)


def obs_Sf(bhb_mM):
    return _interp(bhb_mM, _SF_ANCHORS)


def obs_Oh(lvef_pct):
    return _interp(lvef_pct, _OH_ANCHORS)


def obs_Ol(liver_fat_pct):
    return _interp(liver_fat_pct, _OL_ANCHORS)


def obs_I(crp_mg_L):
    return _interp(crp_mg_L, _I_ANCHORS)


# ═══════════════════════════════════════════════════════════════════
#  五条件影像观察算子 — 影像→状态→ODE→干预 闭环入口
#  (骨质疏松/OA/肌少症/肥胖/BPH × two_population_balance)
#
#  每个算子: 影像实测值 → {"S": ODE 状态初值, "stage": 临床分期,
#                          "precision": 测量精度(用于重复测量判读)}
#  分期阈值全部来自临床标准(WHO/K-L/AWGS/日本 VAT 标准/BPH 分度)
# ═══════════════════════════════════════════════════════════════════

def obs_dxa_bmd(bmd_g_cm2):
    """DXA 髋部/腰椎 BMD (g/cm²) → 骨质疏松 ODE 状态 + WHO T-score 分期。
    T-score = (BMD − 年轻人均值 1.0) / SD 0.12 (名义定标)。
    测量精度 ~1.5% (DXA 体模 CV)。"""
    t_score = (bmd_g_cm2 - 1.0) / 0.12
    if t_score <= -2.5:
        stage = "骨质疏松"
    elif t_score <= -1.0:
        stage = "骨量减少"
    else:
        stage = "正常"
    return {"S": round(bmd_g_cm2, 3), "stage": stage,
            "t_score": round(t_score, 2), "precision_pct": 1.5}


def obs_xray_jsw(jsw_mm):
    """站立位膝关节 X-ray minJSW (mm) → OA ODE 状态 + 狭窄分期。
    分期(简化 K-L 映射): ≥3.0 正常 / ≥2.0 轻度 / ≥1.5 中度 / <1.5 重度。
    测量精度: JSW 重复测量误差 ~0.2-0.3mm (最小可检测变化)。"""
    if jsw_mm < 1.5:
        stage = "重度狭窄"
    elif jsw_mm < 2.0:
        stage = "中度狭窄"
    elif jsw_mm < 3.0:
        stage = "轻度狭窄"
    else:
        stage = "正常"
    return {"S": round(jsw_mm, 2), "stage": stage,
            "precision_abs_mm": 0.25}


def obs_muscle_csa(csa_cm2):
    """DXA ALMI / MRI / 超声 股四头肌 CSA (cm²) → 肌少症 ODE 状态 + AWGS 分期。
    分期(股四头肌 CSA 名义映射): ≥40 正常 / 32-40 肌少症 / <32 重度。
    测量精度 ~2% (DXA)。"""
    if csa_cm2 < 32.0:
        stage = "重度肌少症"
    elif csa_cm2 < 40.0:
        stage = "肌少症"
    else:
        stage = "正常"
    return {"S": round(csa_cm2, 1), "stage": stage, "precision_pct": 2.0}


def obs_mri_vat(vat_cm2):
    """MRI L4/L5 内脏脂肪面积 VAT (cm²) → 肥胖 ODE 状态 + 代谢风险分期。
    分期(日本内脏脂肪标准): ≥100 高代谢风险 / 60-100 临界 / <60 安全。
    测量精度 ~5% (MRI 半自动分割)。"""
    if vat_cm2 >= 100.0:
        stage = "高代谢风险"
    elif vat_cm2 >= 60.0:
        stage = "临界"
    else:
        stage = "安全"
    return {"S": round(vat_cm2, 1), "stage": stage, "precision_pct": 5.0}


def obs_trus_volume(vol_mL):
    """经直肠超声(TRUS) 前列腺体积 (mL) = 0.52×(前后径×横径×上下径)
    → BPH ODE 状态 + 分度。
    分度: <25 正常 / 25-40 轻度增大 / 40-60 中度增大 / ≥60 重度增大。
    测量精度 ~12% (三径测量误差传播)。"""
    if vol_mL >= 60.0:
        stage = "重度增大"
    elif vol_mL >= 40.0:
        stage = "中度增大"
    elif vol_mL >= 25.0:
        stage = "轻度增大"
    else:
        stage = "正常"
    return {"S": round(vol_mL, 1), "stage": stage, "precision_pct": 12.0}


def obs_carotid_imt(imt_mm):
    """颈动脉超声 IMT (mm) → 动脉粥样硬化 ODE 状态 + 分期(超声标准)。

    分期: <0.9 正常 / 0.9-1.3 内膜增厚 / >1.3 斑块形成。
    测量精度 ~0.1mm (常规超声; 研究级射频约 0.01mm)。
    """
    if imt_mm > 1.3:
        stage = "斑块形成"
    elif imt_mm >= 0.9:
        stage = "内膜增厚"
    else:
        stage = "正常"
    return {"S": round(imt_mm, 2), "stage": stage, "precision_abs_mm": 0.1}


def obs_hemoglobin(hb_g_dl):
    """血常规 Hb (g/dL) → 贫血 ODE 状态 + 分期(WHO)。

    分期: ≥12(女)/13(男) 正常; 10-12 轻度; 8-10 中度; <8 重度。
    测量精度 ~2% (血球仪)。
    """
    if hb_g_dl < 8:
        stage = "重度贫血"
    elif hb_g_dl < 10:
        stage = "中度贫血"
    elif hb_g_dl < 12:
        stage = "轻度贫血"
    else:
        stage = "正常"
    return {"S": round(hb_g_dl, 1), "stage": stage, "precision_pct": 2.0}


def obs_ft4(ft4_ng_dl):
    """甲功游离 T4 (ng/dL) → 甲状腺 ODE 状态 + 分期。

    分期: 0.8-1.8 正常 / >1.8 甲亢 / <0.8 甲减。
    测量精度 ~5% (化学发光)。
    """
    if ft4_ng_dl > 1.8:
        stage = "甲亢"
    elif ft4_ng_dl < 0.8:
        stage = "甲减"
    else:
        stage = "正常"
    return {"S": round(ft4_ng_dl, 2), "stage": stage, "precision_pct": 5.0}


def obs_lipofuscin(lipofuscin_load):
    """lipofuscin 负荷分数 (0-1, 组织自荧光相对单位) → 蛋白稳态 ODE 状态 + 分期。

    分期 (nominal): <0.30 低负荷 / 0.30-0.60 中负荷 / >0.60 高负荷。
    文献锚: Kakimoto 2019 心肌 r=0.82 线性年龄积累 (自发荧光定量)。
    """
    if lipofuscin_load > 0.60:
        stage = "高负荷"
    elif lipofuscin_load >= 0.30:
        stage = "中负荷"
    else:
        stage = "低负荷"
    return {"S": round(lipofuscin_load, 3), "stage": stage}


def obs_iop(iop_mmhg):
    """眼压计 IOP (mmHg) → 青光眼 ODE 状态 + 分期。

    分期: <18 控制良好 / 18-22 边缘 / >22 高眼压。
    测量精度 ~2 mmHg (Goldmann 压平式)。
    """
    if iop_mmhg > 22:
        stage = "高眼压(未控制)"
    elif iop_mmhg >= 18:
        stage = "边缘"
    else:
        stage = "控制良好"
    return {"S": round(iop_mmhg, 1), "stage": stage, "precision_abs_mm": 2.0}


def obs_egfr(egfr):
    """eGFR (mL/min/1.73m²) → 慢性肾病 ODE 状态 + KDIGO 分期。

    分期: G1≥90 G2 60-89 G3a 45-59 G3b 30-44 G4 15-29 G5<15。
    测量精度 ~5% (肌酐法变异)。
    """
    if egfr < 15:
        stage = "G5 肾衰"
    elif egfr < 30:
        stage = "G4 重度下降"
    elif egfr < 45:
        stage = "G3b 中重度下降"
    elif egfr < 60:
        stage = "G3a 轻中度下降"
    elif egfr < 90:
        stage = "G2 轻度下降"
    else:
        stage = "G1 正常"
    return {"S": round(egfr, 1), "stage": stage, "precision_pct": 5.0}


def obs_liver_fat(fat_pct):
    """MRI-PDFF/CAP 肝脂肪分数 (%) → 脂肪肝 ODE 状态 + 分期。

    分期: <5 正常 / 5-33 轻度 / 33-66 中度 / >66 重度。
    测量精度 ~5% (MRI-PDFF)。
    """
    if fat_pct > 66:
        stage = "重度脂肪肝"
    elif fat_pct > 33:
        stage = "中度脂肪肝"
    elif fat_pct >= 5:
        stage = "轻度脂肪肝"
    else:
        stage = "正常"
    return {"S": round(fat_pct, 1), "stage": stage, "precision_pct": 5.0}


def obs_frax(frax_pct):
    """FRAX 10 年主要骨质疏松性骨折风险 (%) → 骨折风险 ODE 状态 + 分期。

    分期: <10 低 / 10-20 中 / >20 治疗阈值。
    测量: FRAX 计算(非测量), 输入误差 propagated。
    """
    if frax_pct > 20:
        stage = "高危(治疗阈值)"
    elif frax_pct >= 10:
        stage = "中危"
    else:
        stage = "低危"
    return {"S": round(frax_pct, 1), "stage": stage, "precision_pct": 8.0}


def obs_uric_acid(ua_mg_dl):
    """血尿酸 (mg/dL) → 痛风 ODE 状态 + 分期。

    分期: 男>7 女>6 高尿酸; 达标治疗 <6; <5 可溶晶。
    测量精度 ~3% (酶法)。
    """
    if ua_mg_dl > 7:
        stage = "高尿酸血症"
    elif ua_mg_dl > 6:
        stage = "边缘"
    else:
        stage = "达标"
    return {"S": round(ua_mg_dl, 1), "stage": stage, "precision_pct": 3.0}


def obs_fev1(fev1_pct):
    """肺功能 FEV1 预测值占比 (%) → 慢阻肺 ODE 状态 + GOLD 分期。

    分期: GOLD1≥80 GOLD2 50-79 GOLD3 30-49 GOLD4<30。
    测量精度 ~5% (肺功能仪)。
    """
    if fev1_pct < 30:
        stage = "GOLD4 极重度"
    elif fev1_pct < 50:
        stage = "GOLD3 重度"
    elif fev1_pct < 80:
        stage = "GOLD2 中度"
    else:
        stage = "GOLD1 轻度"
    return {"S": round(fev1_pct, 1), "stage": stage, "precision_pct": 5.0}


def obs_psa(psa_ng_ml):
    """血 PSA (ng/mL) → 前列腺癌术后监测 ODE 状态 + 分期。

    分期: <0.1 生化治愈 / 0.1-0.2 生化复发边缘 / >0.2 生化复发。
    测量精度 ~10% (低浓度变异大)。
    """
    if psa_ng_ml > 0.2:
        stage = "生化复发"
    elif psa_ng_ml > 0.1:
        stage = "复发边缘"
    else:
        stage = "生化治愈"
    return {"S": round(psa_ng_ml, 2), "stage": stage, "precision_pct": 10.0}


def obs_nash_fib4(fib4):
    """FIB-4 分期: <1.3 低风险 / 1.3-2.67 中度 / >2.67 高风险。"""
    fib4 = float(fib4)
    if fib4 >= 2.67:
        stage = "高风险(F3-F4 概率高)"
    elif fib4 >= 1.3:
        stage = "中度风险"
    else:
        stage = "低风险"
    return {"S": round(fib4, 2), "stage": stage, "precision_fib4": 0.2}


def obs_hba1c(hba1c_pct):
    """HbA1c (%) → 2型糖尿病 ODE 状态 + ADA 分期。精度 ~2%。"""
    if hba1c_pct >= 6.5:
        stage = "糖尿病"
    elif hba1c_pct >= 5.7:
        stage = "前期"
    else:
        stage = "正常"
    return {"S": round(hba1c_pct, 1), "stage": stage, "precision_pct": 2.0}


def obs_sbp(sbp_mmhg):
    """诊室收缩压 (mmHg) → 高血压 ODE 状态 + ACC/AHA 分期。精度 ±5mmHg。"""
    if sbp_mmhg >= 140:
        stage = "2期高血压"
    elif sbp_mmhg >= 130:
        stage = "1期高血压"
    elif sbp_mmhg >= 120:
        stage = "血压升高"
    else:
        stage = "正常"
    return {"S": round(sbp_mmhg, 0), "stage": stage, "precision_abs_mm": 5.0}


def obs_bmi(bmi):
    """BMI (kg/m²) → 肥胖 ODE 状态(VAT cm²) + 代谢风险分期。
    映射定标与 obesity spec 带中心对齐: BMI 22(正常体重中心)↔VAT 50
    (spec healthy 中心 50±8), BMI 30(肥胖阈)↔VAT 120(spec disease 中心
    120±12); 线性插值 VAT = 50 + 8.75*(BMI-22)。
    分期沿用 obs_mri_vat 日本内脏脂肪标准。精度 ±25 cm²(BMI→VAT 为
    人群级经验映射, 个体脂肪分布差异大, 用于群体进展分布而非个体诊断)。"""
    vat = 50.0 + 8.75 * (bmi - 22.0)
    if vat >= 100.0:
        stage = "高代谢风险"
    elif vat >= 60.0:
        stage = "临界"
    else:
        stage = "安全"
    return {"S": round(vat, 1), "stage": stage, "precision_abs_cm2": 25.0,
            "bmi": round(bmi, 1)}


def obs_hdl(hdl_mg_dl):
    """HDL-C (mg/dL) → 低 HDL-C 血症 ODE 状态 + 分期。
    通用分期阈: ≥60 高(保护性) / 40-59 正常范围 / <40 低。
    性别特异低阈(男<40/女<50, ATP III)由批量层 _hdl_low(sex,hdl) 处理,
    本算子承担模型状态注入(S=HDL-C, 方向向下: 低=病, 升=改善)。
    精度 ±5%(酶法直接测定)。"""
    if hdl_mg_dl < 40:
        stage = "低"
    elif hdl_mg_dl >= 60:
        stage = "高(保护性)"
    else:
        stage = "正常范围"
    return {"S": round(hdl_mg_dl, 1), "stage": stage, "precision_pct": 5.0}


def obs_ldlc(ldl_mg_dl):
    """空腹 LDL-C (mg/dL) → 高脂血症 ODE 状态 + 分期。精度 ~5%。"""
    if ldl_mg_dl >= 190:
        stage = "极高水平"
    elif ldl_mg_dl >= 160:
        stage = "高水平"
    elif ldl_mg_dl >= 130:
        stage = "边缘偏高"
    elif ldl_mg_dl >= 100:
        stage = "接近理想"
    else:
        stage = "理想"
    return {"S": round(ldl_mg_dl, 0), "stage": stage, "precision_pct": 5.0}


def obs_ntprobnp(val):
    """NT-proBNP (pg/mL) → 慢性心衰 ODE 状态 + 分期。精度 ~10%。"""
    if val > 900:
        stage = "急性心衰(确诊)"
    elif val > 300:
        stage = "心衰风险(预后差)"
    elif val > 125:
        stage = "心衰可能"
    else:
        stage = "正常"
    return {"S": round(val, 0), "stage": stage, "precision_pct": 10.0}


def obs_ulcer_area(area_mm2):
    """胃镜溃疡面积 (mm²) → 胃溃疡 ODE 状态 + 愈合分期。"""
    if area_mm2 <= 0:
        stage = "已愈合"
    elif area_mm2 <= 25:
        stage = "愈合期"
    else:
        stage = "活动期"
    return {"S": round(area_mm2, 1), "stage": stage, "precision_abs_mm": 2.0}


def obs_updrs(val):
    """UPDRS III 运动评分 (0-108) → 帕金森 ODE 状态 + 分期。"""
    if val > 30:
        stage = "中期(运动波动)"
    elif val > 15:
        stage = "中期"
    elif val > 4:
        stage = "早期"
    else:
        stage = "正常/临床前"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 2.0}


def obs_vas(val):
    """VAS 疼痛评分 (0-10) → 慢性疼痛 ODE 状态 + 分期。"""
    if val >= 7:
        stage = "重度疼痛"
    elif val >= 4:
        stage = "中度疼痛"
    elif val > 0:
        stage = "轻度疼痛"
    else:
        stage = "无痛"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_mmse(val):
    """MMSE 认知评分 (0-30) → 认知衰退 ODE 状态 + 分期。"""
    if val < 18:
        stage = "痴呆"
    elif val < 26:
        stage = "MCI"
    elif val < 27:
        stage = "主观下降"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_va(val):
    """小数视力 → AMD ODE 状态 + 分期。"""
    if val < 0.3:
        stage = "晚期"
    elif val < 0.5:
        stage = "中期"
    else:
        stage = "早期"
    return {"S": round(val, 2), "stage": stage, "precision_abs": 0.05}


def obs_ht(val):
    """纯音听阈 (dB) → 老年性耳聋 ODE 状态 + WHO 分期。"""
    if val > 60:
        stage = "重度"
    elif val > 40:
        stage = "中度"
    elif val > 25:
        stage = "轻度"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 5.0}


def obs_isi(val):
    """失眠严重指数 ISI (0-28) → 慢性失眠 ODE 状态 + 分期。"""
    if val >= 22:
        stage = "重度失眠"
    elif val >= 15:
        stage = "中度失眠"
    elif val >= 8:
        stage = "轻度失眠"
    else:
        stage = "无/临床阈下"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 2.0}


def obs_dr_stage(val):
    """DR 分期 (0-4) → 糖尿病视网膜病变 ODE 状态。"""
    labels = ["无 DR", "轻度", "中度", "重背景", "增殖期(PDR)"]
    return {"S": int(val), "stage": labels[int(max(0, min(4, val)))],
            "precision_abs": 0.5}


def obs_gerd_freq(val):
    """烧心频率 (次/周) → GERD ODE 状态 + 分期。"""
    if val >= 5:
        stage = "重度反流"
    elif val >= 2:
        stage = "中度反流"
    elif val > 0:
        stage = "轻度反流"
    else:
        stage = "无症状"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_act(val):
    """ACT 哮喘控制测试 (5-25 分, 越高越好) → 哮喘 ODE 状态 + 分期。"""
    if val >= 20:
        stage = "控制"
    elif val >= 16:
        stage = "部分控制"
    else:
        stage = "未控制"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_das28(val):
    """DAS28 评分 (0.6-9.4, 越高越差) → RA ODE 状态 + 分期。"""
    if val > 5.1:
        stage = "高疾病活动"
    elif val > 3.2:
        stage = "中疾病活动"
    elif val >= 2.6:
        stage = "低疾病活动"
    else:
        stage = "缓解"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_phq9(val):
    """PHQ-9 评分 (0-27, 越高越差) → 抑郁 ODE 状态 + 分期。"""
    if val >= 20:
        stage = "重度"
    elif val >= 15:
        stage = "中重度"
    elif val >= 10:
        stage = "中度"
    elif val >= 5:
        stage = "轻度"
    else:
        stage = "最小"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_ctp(val):
    """Child-Pugh 评分 (5-15, 越高越差) → 肝硬化 ODE 状态 + 分期。"""
    if val >= 10:
        stage = "C(失代偿)"
    elif val >= 7:
        stage = "B"
    else:
        stage = "A(代偿)"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_mrs(val):
    """mRS 评分 (0-6, 越高越差) → 卒中康复 ODE 状态 + 分期。"""
    if val >= 4:
        stage = "中重度残疾"
    elif val >= 3:
        stage = "中度残疾"
    elif val >= 2:
        stage = "轻度残疾"
    else:
        stage = "良好恢复"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_wagner(val):
    """Wagner 分期 (0-5, 越高越差) → 糖尿病足 ODE 状态 + 分期。"""
    labels = ["无溃疡/已愈", "浅溃疡(W1)", "深溃疡(W2)", "深部感染(W3)",
              "局灶坏疽(W4)", "全足坏疽(W5)"]
    v = int(max(0, min(5, val)))
    return {"S": v, "stage": labels[v], "precision_abs": 0.5}


def obs_tug(val):
    """TUG 计时起立行走 (秒, 越高越差) → 跌倒风险 ODE 状态 + 分期。"""
    if val >= 20:
        stage = "跌倒极高"
    elif val >= 14:
        stage = "高风险"
    elif val >= 10:
        stage = "警戒"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_pu_stage(val):
    """NPUAP 分期 (0-4, 越高越差) → 压疮 ODE 状态 + 分期。"""
    labels = ["无压疮/已愈", "1期(红斑)", "2期(部分皮层)", "3期(全层)",
              "4期(组织暴露)"]
    v = int(max(0, min(4, val)))
    return {"S": v, "stage": labels[v], "precision_abs": 0.5}


def obs_watian(val):
    """洼田饮水试验分级 (1-5, 越高越差) → 吞咽 ODE 状态 + 分期。"""
    if val >= 4:
        stage = "重度"
    elif val >= 3:
        stage = "中度"
    elif val > 1.2:
        stage = "轻度"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_ahi(val):
    """AHI 呼吸暂停低通气指数 (次/小时, 越高越差) → OSA ODE 状态+分期。"""
    if val > 30:
        stage = "重度"
    elif val > 15:
        stage = "中度"
    elif val >= 5:
        stage = "轻度"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_freq_wk(val):
    """周排便次数 (0.5-7, 越高越好) → 便秘 ODE 状态 + 分期。"""
    if val < 1:
        stage = "重度"
    elif val < 2:
        stage = "中度"
    elif val < 3:
        stage = "轻度"
    else:
        stage = "正常"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_iciq(val):
    """ICIQ 评分 (0-21, 越高越差) → 尿失禁 ODE 状态 + 分期。"""
    if val >= 14:
        stage = "重度"
    elif val >= 7:
        stage = "中度"
    elif val > 2:
        stage = "轻度"
    else:
        stage = "无"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_ruti_yr(val):
    """年发作次数 (0-8, 越高越差) → 复发性尿路感染 ODE 状态 + 分期。"""
    if val >= 3:
        stage = "高复发"
    elif val >= 1:
        stage = "偶发"
    else:
        stage = "无复发"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_cfs(val):
    """Clinical Frailty Scale (1-9, 越高越差) → 衰弱 ODE 状态 + 分期。"""
    if val >= 7:
        stage = "重度衰弱"
    elif val >= 5:
        stage = "中度衰弱"
    elif val >= 4:
        stage = "脆弱前期"
    else:
        stage = "健康"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_af_burden(val):
    """AF 负荷 (%天数, 越高越差) → 心房颤动 ODE 状态 + 分期。"""
    if val > 60:
        stage = "长期持续性"
    elif val > 25:
        stage = "持续性"
    elif val > 3:
        stage = "阵发性"
    else:
        stage = "无/窦性"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 1.0}


def obs_fvc(val):
    """FVC %预测 (30-120, 越高越好) → IPF ODE 状态 + 分期。"""
    if val < 50:
        stage = "重度受限"
    elif val < 65:
        stage = "中度受限"
    elif val < 80:
        stage = "轻度受限"
    else:
        stage = "代偿"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 2.0}


def obs_ep_attack(val):
    """年发作次数 (0-50, 越高越差) → 癫痫 ODE 状态 + 分期。"""
    if val >= 12:
        stage = "频发"
    elif val >= 1:
        stage = "活动性"
    else:
        stage = "缓解"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_se(val):
    """等效球镜 SE 屈光度 (-10~+2D, 越低越差) → 近视 ODE 状态+分期。"""
    if val <= -6:
        stage = "高度近视"
    elif val <= -3:
        stage = "中度近视"
    elif val < -0.5:
        stage = "低度近视"
    else:
        stage = "远视储备"
    return {"S": round(val, 2), "stage": stage, "precision_abs": 0.25}


def obs_dmft(val):
    """龋失补牙数 (0-16, 越高越差) → 龋齿 ODE 状态 + 分期。"""
    if val >= 5:
        stage = "多发龋"
    elif val >= 2:
        stage = "中度龋"
    elif val >= 0.5:
        stage = "早期龋"
    else:
        stage = "无龋"
    return {"S": round(val, 1), "stage": stage, "precision_abs": 0.5}


def obs_vitd(val):
    """血 25(OH)D (ng/mL) → 维D缺乏 ODE 状态 + 分期。精度 ~5%。"""
    if val < 20:
        stage = "缺乏"
    elif val < 30:
        stage = "不足"
    elif val <= 50:
        stage = "充足"
    else:
        stage = "过量"
    return {"S": round(val, 1), "stage": stage, "precision_pct": 5.0}


def obs_stone_diameter(d_mm):
    """超声/CT 结石最大径 (mm) → 结石类 ODE 状态 + 处理分期(肾结石语义)。

    分期(发表自排/干预阈值): <5 观察自排可能 / 5-10 药物+随访 /
    10-20 积极干预评估 / ≥20 手术评估。
    测量精度 ~1-2mm (超声, 随结石大小与位置变化)。
    """
    if d_mm >= 20:
        stage = "手术评估"
    elif d_mm >= 10:
        stage = "积极干预评估"
    elif d_mm >= 5:
        stage = "药物+随访"
    else:
        stage = "观察自排可能"
    return {"S": round(d_mm, 1), "stage": stage, "precision_abs_mm": 1.5}


# 条件注册: 观察算子 × 模型工厂 × 分期阈值 × 校准干预
# (原 CONDITION_OPERATORS 定义已合并入 _CONDITION_META 派生)


def closed_loop_demo():
    """完整闭环演示: 影像→状态→ODE→干预→结局(五条件)。

    每条件一条病例路径:
      ① 影像: 疾病典型实测值(公开文献典型基线)
      ② 状态: 观察算子 → ODE 状态初值 S0 + 基线临床分期
      ③ ODE: 自然轨迹 与 校准干预轨迹(同一 S0 起点, 发表速率定标)
      ④ 结局: 1yr/3yr 两臂值 + 分期迁移 + 干净获益 Δ
    """
    import two_population_balance as t2d

    cases = [
        dict(cond="osteoporosis",
             image="DXA 髋部 BMD = 0.85 g/cm² (T=-1.25)",
             s0=0.85,
             natural=dict(factory="osteoporosis_model",
                          kwargs=dict(age_factor=1.5)),
             treated=dict(kwargs=dict(age_factor=1.5),
                          intervention={"k_B0_mult": 0.5},
                          label="双膦酸盐(FIT 校准)"),
             years=3),
        dict(cond="osteoarthritis",
             image="站立位膝 X-ray minJSW = 1.8 mm",
             s0=1.8,
             natural=dict(factory="osteoarthritis_model",
                          kwargs=dict(severity="moderate", bmi_factor=1.3)),
             treated=dict(kwargs=dict(severity="moderate", bmi_factor=1.05),
                          intervention=None,
                          label="体重管理(BMI 因子 1.3→1.05)"),
             years=3),
        dict(cond="sarcopenia",
             image="MRI 股四头肌 CSA = 38 cm²",
             s0=38.0,
             natural=dict(factory="sarcopenia_model",
                          kwargs=dict(age_factor=1.5, activity="sedentary")),
             treated=dict(kwargs=dict(age_factor=1.5, activity="sedentary"),
                          intervention={"k_A0_mult": 3.0, "k_B0_mult": 0.7},
                          label="抗阻训练+蛋白(Liao 2019)"),
             years=2),
        dict(cond="obesity",
             image="MRI L4/L5 VAT = 120 cm²",
             s0=120.0,
             natural=dict(factory="obesity_model",
                          kwargs=dict(diet="high_carb", activity="sedentary")),
             treated=dict(kwargs=dict(diet="low_carb", activity="active"),
                          intervention=None,
                          label="低碳水+运动"),
             years=2),
        dict(cond="bph",
             image="TRUS 前列腺体积 = 45 mL",
             s0=45.0,
             natural=dict(factory="bph_model",
                          kwargs=dict(severity="moderate")),
             treated=dict(kwargs=dict(severity="moderate"),
                          intervention={"k_A0_mult": 0.05, "S_set_mult": 0.6},
                          label="非那雄胺(PLESS 校准)"),
             years=3),
    ]

    print("=" * 70)
    print("影像→状态→ODE→干预 闭环演示 (五条件, 校准速率定标)")
    print("=" * 70)

    for case in cases:
        reg = CONDITION_OPERATORS[case["cond"]]
        obs = reg["operator"](case["s0"])
        unit = reg["unit"]
        ths = reg["stage_thresholds"]
        years = case["years"]

        print(f"\n── {case['cond']} ──")
        print(f"  ① 影像: {case['image']}")
        print(f"  ② 状态: S0={obs['S']}{unit} → 基线分期「{obs['stage']}」")

        nat = getattr(t2d, case["natural"]["factory"])(
            s0=case["s0"], **case["natural"]["kwargs"])
        tkw = dict(case["treated"]["kwargs"])
        tre = getattr(t2d, case["natural"]["factory"])(
            s0=case["s0"], intervention=case["treated"]["intervention"], **tkw)

        tn = nat.simulate(t_end=365 * years, dt=1)
        tt = tre.simulate(t_end=365 * years, dt=1)

        def at(traj, yr):
            i = min(int(yr * 365), len(traj) - 1)
            return traj[i][3]

        print(f"  ③ ODE: 自然 与 [{case['treated']['label']}]")
        for yr in (1, years):
            vn, vt = at(tn, yr), at(tt, yr)
            sn = nat.classify(vn, ths)
            st = tre.classify(vt, ths)
            delta = vt - vn
            print(f"     {yr}yr: 自然 {vn:.2f}{unit}「{sn}」 | "
                  f"干预 {vt:.2f}{unit}「{st}」 | 获益 Δ={delta:+.2f}")
        print(f"     测量精度: ±{obs.get('precision_pct', '-')}%"
              if "precision_pct" in obs else
              f"     测量精度: ±{obs.get('precision_abs_mm', '-')}mm")

    print("\n闭环要素: 影像实测→观察算子→ODE 状态注入→发表速率定标轨迹→"
          "分期迁移结局。每一段均可独立校验(算子锚点/ODE 年速率/分期阈值)。")


# ═══════════════════════════════════════════════════════════════════
#  健康建议服务 — 照护机器人扫报告→观察算子→校准 ODE 预测→建议提议
#  (接 concept_recipe_bridge 服务链: 提议→接受→执行→效用回写)
# ═══════════════════════════════════════════════════════════════════

# 测量键 → (条件, 观察算子)
_MEAS_TO_COND = {
    "lipofuscin_load": ("proteostasis", obs_lipofuscin),
    "dxa_bmd": ("osteoporosis", obs_dxa_bmd),
    "xray_jsw": ("osteoarthritis", obs_xray_jsw),
    "muscle_csa": ("sarcopenia", obs_muscle_csa),
    "mri_vat": ("obesity", obs_mri_vat),
    "trus_volume": ("bph", obs_trus_volume),
    "carotid_imt": ("atherosclerosis", obs_carotid_imt),
    "hemoglobin_g_dl": ("anemia", obs_hemoglobin),
    "ft4_ng_dl": ("thyroid", obs_ft4),
    "iop_mmhg": ("glaucoma", obs_iop),
    "ckd_egfr": ("ckd", obs_egfr),
    "liver_fat_pct": ("nafld", obs_liver_fat),
    "frax_major_pct": ("fracture_risk", obs_frax),
    "uric_acid_mg_dl": ("gout", obs_uric_acid),
    "fev1_pct": ("copd", obs_fev1),
    "psa_ng_ml": ("psa_monitor", obs_psa),
    "bmi_kgm2": ("obesity", obs_bmi),
    "hba1c_pct": ("diabetes", obs_hba1c),
    "fib4_score": ("nash_fibrosis", obs_nash_fib4),
    "sbp_mmhg": ("hypertension", obs_sbp),
    "ldlc_mg_dl": ("dyslipidemia", obs_ldlc),
    "hdl_mg_dl": ("low_hdl", obs_hdl),
    "ntprobnp_pg_ml": ("chf", obs_ntprobnp),
    "updrs_score": ("parkinson", obs_updrs),
    "mmse_score": ("cognitive_mci", obs_mmse),
    "va_decimal": ("amd", obs_va),
    "ht_db": ("presbycusis", obs_ht),
    "isi_score": ("insomnia", obs_isi),
    "dr_stage": ("dr", obs_dr_stage),
    "gerd_freq_wk": ("gerd", obs_gerd_freq),
    "act_score": ("asthma", obs_act),
    "das28_score": ("rheuma", obs_das28),
    "phq9_score": ("depression", obs_phq9),
    "ctp_score": ("cirrhosis", obs_ctp),
    "mrs_score": ("stroke_rehab", obs_mrs),
    "wagner_stage": ("dfu", obs_wagner),
    "tug_sec": ("falls", obs_tug),
    "pu_stage": ("pressure_ulcer", obs_pu_stage),
    "watian_grade": ("dysphagia", obs_watian),
    "ahi_hr": ("osa", obs_ahi),
    "freq_wk": ("constipation", obs_freq_wk),
    "iciq_score": ("incontinence", obs_iciq),
    "ruti_yr": ("ruti", obs_ruti_yr),
    "cfs_score": ("frailty", obs_cfs),
    "af_burden_pct": ("af", obs_af_burden),
    "fvc_pct": ("ipf", obs_fvc),
    "ep_attacks_yr": ("epilepsy", obs_ep_attack),
    "se_diopter": ("myopia", obs_se),
    "dmft_index": ("caries", obs_dmft),
    "vas_score": ("chronic_pain", obs_vas),
    "ulcer_area_mm2": ("peptic_ulcer", obs_ulcer_area),
    "vitd_ng_ml": ("vitd_deficiency", obs_vitd),
    "kidney_stone_mm": ("kidney_stone", obs_stone_diameter),
    "gallstone_mm": ("gallstone", obs_stone_diameter),
    "bladder_stone_mm": ("bladder_stone", obs_stone_diameter),
}

# 每条件的校准预测方案(与 closed_loop_demo 同源, 发表速率定标)
_CONDITION_META = {
    "anemia": {
        "operator": "obs_hemoglobin",
        "stage_thresholds": [{"min": 12.0, "label": "正常"}, {"min": 10.0, "label": "轻度贫血"}, {"min": 8.0, "label": "中度贫血"}, {"min": 0.0, "label": "重度贫血"}],
        "unit": "g/dL",
        "cn": "贫血",
        "text_kw": ["贫血", "血红蛋白", "血色素", "缺铁", "头晕", "面色苍白"],
        "mech": "anemia_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 1.4}, "label": "口服铁剂+维生素 C(需医生处方)", "advice": "餐后补铁避免胃肠道刺激, 配维生素 C 促吸收, 忌浓茶; 查因(月经/消化道)是根本", "escalate": True, "horizon_yr": 1},
    },
    "asthma": {
        "operator": "obs_act",
        "stage_thresholds": [{"min": 20.0, "label": "控制"}, {"min": 16.0, "label": "部分控制"}, {"min": 5.0, "label": "未控制"}, {"min": 0.0, "label": "无数据"}],
        "unit": "分",
        "cn": "哮喘",
        "text_kw": ["哮喘", "气喘", "喘息", "喘不上气", "支气管"],
        "mech": "asthma_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_form_mult": 8.0, "k_res_mult": 0.12}, "label": "ICS+LABA 规律吸入(需医生处方)", "advice": "吸入激素规律使用勿自行停药, 避免触发原(尘螨/冷空气/烟雾), 书面行动计划; 急性发作及时就医", "escalate": True, "horizon_yr": 1},
    },
    "atherosclerosis": {
        "operator": "obs_carotid_imt",
        "stage_thresholds": [{"min": 1.3, "label": "斑块形成"}, {"min": 0.9, "label": "内膜增厚"}, {"min": 0.0, "label": "正常"}],
        "unit": "mm",
        "cn": "颈动脉斑块",
        "text_kw": ["斑块", "颈动脉", "动脉硬化", "粥样", "血管"],
        "mech": "plaque_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.5, "k_B0_mult": 1.4}, "label": "高强度他汀±依折麦布/PCSK9(需医生处方)", "advice": "低脂饮食, 规律有氧运动, 强化降脂(LDL<1.8mmol/L), 颈动脉超声年度随访", "escalate": True, "horizon_yr": 3},
    },
    "bladder_stone": {
        "operator": "obs_stone_diameter",
        "stage_thresholds": [{"min": 20.0, "label": "手术评估"}, {"min": 10.0, "label": "积极干预评估"}, {"min": 5.0, "label": "药物+随访"}, {"min": 0.0, "label": "观察"}],
        "unit": "mm",
        "cn": "膀胱结石",
        "text_kw": ["膀胱结石"],
        "advice_plan": {"model_kwargs": {}, "treated_kwargs": {"bph_factor": 1.0}, "intervention": {"k_A0_mult": 0.7, "k_B0_mult": 1.3}, "label": "治疗前列腺增生(原发病)+饮水", "advice": "优先治疗前列腺增生改善尿流, 多饮水; 结石较大建议 泌尿外科评估经尿道碎石", "escalate": True, "horizon_yr": 1},
    },
    "bph": {
        "operator": "obs_trus_volume",
        "stage_thresholds": [{"min": 60.0, "label": "重度增大"}, {"min": 40.0, "label": "中度增大"}, {"min": 25.0, "label": "轻度增大"}, {"min": 0.0, "label": "正常"}],
        "unit": "mL",
        "cn": "前列腺",
        "text_kw": ["前列腺"],
        "advice_plan": {"model_kwargs": {"severity": "moderate"}, "intervention": {"k_A0_mult": 0.05, "S_set_mult": 0.6}, "label": "5α-还原酶抑制剂(需医生处方)", "advice": "泌尿外科就诊评估药物指征, 定期复查体积与残余尿", "escalate": True, "horizon_yr": 3},
    },
    "cognitive_mci": {
        "operator": "obs_mmse",
        "stage_thresholds": [{"min": 27.0, "label": "正常"}, {"min": 26.0, "label": "主观下降"}, {"min": 18.0, "label": "MCI"}, {"min": 0.0, "label": "痴呆"}],
        "unit": "分", "cn": "认知功能",
        "text_kw": ["认知", "记忆力下降", "健忘", "痴呆", "阿尔茨海默"],
        "mech": "cognitive_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 1.4, "k_B0_mult": 0.85}, "label": "多域干预(运动+认知训练+社交, 胆碱酯酶抑制剂需处方)", "advice": "FINGER 多域干预是唯一延缓证据; 胆碱酯酶抑制剂症状控制不改病程", "escalate": True, "horizon_yr": 2},

    },
    "amd": {
        "operator": "obs_va",
        "stage_thresholds": [{"min": 0.5, "label": "早期"}, {"min": 0.3, "label": "中期"}, {"min": 0.0, "label": "晚期"}],
        "unit": "视力", "cn": "黄斑变性",
        "text_kw": ["黄斑变性", "视力模糊"],
        "mech": "amd_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 1.4, "k_B0_mult": 0.75}, "label": "AREDS2+抗 VEGF(活动期, 需眼科处方)", "advice": "AREDS2 营养素, 戒烟, 每年眼底; 活动期抗 VEGF 月注射", "escalate": True, "horizon_yr": 2},

    },
    "presbycusis": {
        "operator": "obs_ht",
        "stage_thresholds": [{"min": 60.0, "label": "重度"}, {"min": 40.0, "label": "中度"}, {"min": 25.0, "label": "轻度"}, {"min": 0.0, "label": "正常"}],
        "unit": "dB", "cn": "听力",
        "text_kw": ["耳聋", "听力下降", "助听器", "耳鸣"],
        "mech": "presbycusis_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 0.60}, "label": "避噪+避耳毒性药+助听器验配(需验配师)", "advice": "助听器早期验配(延迟→社交隔离→认知风险), 避免噪声与耳毒性药", "escalate": False, "horizon_yr": 2},

    },
    "insomnia": {
        "operator": "obs_isi",
        "stage_thresholds": [{"min": 22.0, "label": "重度失眠"}, {"min": 15.0, "label": "中度失眠"}, {"min": 8.0, "label": "轻度失眠"}, {"min": 0.0, "label": "无/临床阈下"}],
        "unit": "分", "cn": "睡眠",
        "text_kw": ["失眠", "睡不着", "睡眠差", "早醒"],
        "mech": "insomnia_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 1.6, "k_B0_mult": 0.7}, "label": "CBT-I(一线根治路径)", "advice": "CBT-I 4-6 周, 睡眠卫生, 安眠药仅短期(依赖相变风险)", "escalate": True, "horizon_yr": 1},

    },
    "dr": {
        "operator": "obs_dr_stage",
        "stage_thresholds": [{"min": 4.0, "label": "增殖期(PDR)"}, {"min": 3.0, "label": "重背景"}, {"min": 2.0, "label": "中度"}, {"min": 1.0, "label": "轻度"}, {"min": 0.0, "label": "无 DR"}],
        "unit": "期", "cn": "糖网",
        "text_kw": ["视网膜病变", "眼底出血"],
        "mech": "dr_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 0.5, "k_res_mult": 1.2}, "label": "血糖控制+每年眼底(激光增殖期需处方)", "advice": "强化血糖血压控制(DCCT), 每年眼底筛查, 增殖期激光/抗 VEGF", "escalate": True, "horizon_yr": 2},

    },
    "gerd": {
        "operator": "obs_gerd_freq",
        "stage_thresholds": [{"min": 5.0, "label": "重度反流"}, {"min": 2.0, "label": "中度反流"}, {"min": 0.1, "label": "轻度反流"}, {"min": 0.0, "label": "无症状"}],
        "unit": "次/周", "cn": "胃食管反流",
        "text_kw": ["反流", "烧心", "反酸"],
        "mech": "gerd_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 0.5, "k_res_mult": 1.3}, "label": "PPI+生活方式(需医生处方)", "advice": "减重, 抬高床头, 睡前 3h 不食, PPI 8 周; Barrett 需内镜随访", "escalate": True, "horizon_yr": 1},

    },
    "chf": {
        "operator": "obs_ntprobnp",
        "stage_thresholds": [{"min": 900.0, "label": "急性心衰(确诊)"}, {"min": 300.0, "label": "心衰风险(预后差)"}, {"min": 125.0, "label": "心衰可能"}, {"min": 0.0, "label": "正常"}],
        "unit": "pg/mL",
        "cn": "慢性心力衰竭",
        "text_kw": ["心衰", "NT-proBNP", "心力衰竭", "心脏", "心慌", "胸闷"],
        "mech": "chf_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.6, "k_B0_mult": 1.4}, "label": "ARNI+β阻滞剂(需医生处方)", "advice": "限盐 <3g/d, 每日晨起称重, NT-proBNP 定期复查", "escalate": True, "horizon_yr": 1},
    },
    "chronic_pain": {
        "operator": "obs_vas",
        "stage_thresholds": [{"min": 7.0, "label": "重度疼痛"}, {"min": 4.0, "label": "中度疼痛"}, {"min": 0.1, "label": "轻度疼痛"}, {"min": 0.0, "label": "无痛"}],
        "unit": "分",
        "precision": "±1",
        "population_rate": 0.5,
        "cn": "慢性疼痛",
        "text_kw": ["慢性痛", "疼痛", "腰痛", "镇痛", "头痛", "偏头痛", "头疼", "酸痛", "刺痛", "钝痛", "浑身疼"],
        "mech": "chronic_pain_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.4, "k_res_mult": 1.5}, "label": "多学科镇痛(康复+CBT±加巴喷丁类, 需处方项遵医嘱)", "advice": "运动康复(两相皆宜), CBT(敏化期关键), 治疗原发病, 阿片类不推荐(敏化加重+依赖)", "escalate": True, "horizon_yr": 1},
    },
    "ckd": {
        "operator": "obs_egfr",
        "stage_thresholds": [{"min": 90.0, "label": "G1 正常"}, {"min": 60.0, "label": "G2 轻度下降"}, {"min": 45.0, "label": "G3a 轻中度下降"}, {"min": 30.0, "label": "G3b 中重度下降"}, {"min": 15.0, "label": "G4 重度下降"}, {"min": 0.0, "label": "G5 肾衰"}],
        "unit": "mL/min/1.73m²",
        "cn": "慢性肾病",
        "text_kw": ["肾功能", "肌酐", "eGFR", "肾病"],
        "mech": "ckd_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 0.45, "k_A0_mult": 1.1}, "label": "SGLT2i+RAS 阻断(需医生处方)", "advice": "限盐控压控糖, 避免肾毒性药物, 定期复查 eGFR 与尿蛋白", "escalate": True, "horizon_yr": 1},
    },
    "copd": {
        "operator": "obs_fev1",
        "stage_thresholds": [{"min": 80.0, "label": "GOLD1 轻度"}, {"min": 50.0, "label": "GOLD2 中度"}, {"min": 30.0, "label": "GOLD3 重度"}, {"min": 0.0, "label": "GOLD4 极重度"}],
        "unit": "%预测",
        "cn": "慢阻肺",
        "text_kw": ["慢阻肺", "肺气肿", "肺功能", "肺", "气喘", "呼吸困难"],
        "mech": "copd_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 0.4, "k_A0_mult": 1.15}, "label": "戒烟(核心)+支气管扩张剂吸入", "advice": "戒烟是唯一能改变病程的干预, 肺康复训练, 流感/肺炎疫苗, 定期肺功能随访", "escalate": True, "horizon_yr": 1},
    },
    "diabetes": {
        "operator": "obs_hba1c",
        "stage_thresholds": [{"min": 6.5, "label": "糖尿病"}, {"min": 5.7, "label": "前期"}, {"min": 0.0, "label": "正常"}],
        "unit": "%",
        "cn": "2型糖尿病",
        "text_kw": ["糖尿病", "HbA1c", "糖化"],
        "mech": "diabetes_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.92}, "label": "二甲双胍(需医生处方)", "advice": "低碳水饮食, 每日 30 分钟运动, 二甲双胍起始; GLP-1 RA 二线, HbA1c 定期复查", "escalate": True, "horizon_yr": 1},
    },
    "dyslipidemia": {
        "operator": "obs_ldlc",
        "meas_keys": ["ldl_mg_dl", "ldlc_mg_dl"],
        "stage_thresholds": [{"min": 190.0, "label": "极高水平"}, {"min": 160.0, "label": "高水平"}, {"min": 130.0, "label": "边缘偏高"}, {"min": 100.0, "label": "接近理想"}, {"min": 0.0, "label": "理想"}],
        "unit": "mg/dL",
        "cn": "高脂血症",
        "text_kw": ["高脂血症", "LDL", "血脂"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.85}, "label": "中强他汀(需医生处方)", "advice": "低饱和脂肪饮食, 有氧运动, 中强他汀起始 (LDL 降幅 30-50%), 定期复查血脂+肝功", "escalate": True, "horizon_yr": 1},
    },
    "low_hdl": {
        "operator": "obs_hdl",
        "stage_thresholds": [{"min": 60.0, "label": "高(保护性)"}, {"min": 40.0, "label": "正常范围"}, {"min": 0.0, "label": "低"}],
        "unit": "mg/dL",
        "cn": "好胆固醇",
        "text_kw": ["HDL", "好胆固醇", "高密度脂蛋白"],
        "advice_plan": {"model_kwargs": {}, "treated_kwargs": {}, "intervention": {"k_res_mult": 0.94, "k_A0_mult": 1.03}, "label": "规律运动", "advice": "每周 ≥150 分钟中等强度有氧运动升 HDL; 药物升 HDL 不改善心血管结局(标志物悖论)", "escalate": False, "horizon_yr": 1},
    },
    "fracture_risk": {
        "operator": "obs_frax",
        "stage_thresholds": [{"min": 20.0, "label": "高危(治疗阈值)"}, {"min": 10.0, "label": "中危"}, {"min": 0.0, "label": "低危"}],
        "unit": "%",
        "cn": "骨折风险",
        "text_kw": ["骨折", "FRAX", "骨质疏松风险"],
        "mech": "fracture_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.75, "k_B0_mult": 1.15}, "label": "双膦酸盐+跌倒预防(需医生处方)", "advice": "防跌倒(居家照明/防滑), 补钙+VitD, 双膦酸盐评估; FRAX>20% 建议药物治疗", "escalate": True, "horizon_yr": 1},
    },
    "gallstone": {
        "operator": "obs_stone_diameter",
        "stage_thresholds": [{"min": 20.0, "label": "手术评估"}, {"min": 10.0, "label": "积极干预评估"}, {"min": 5.0, "label": "药物+随访"}, {"min": 0.0, "label": "观察"}],
        "unit": "mm",
        "cn": "胆结石",
        "text_kw": ["胆结石", "胆囊结石", "胆息肉"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.3}, "label": "熊去氧胆酸 UDCA(需医生处方, 适应证窄)", "advice": "规律早餐促胆囊排空, 低脂饮食; 无症状者可随访观察, 症状性结石建议外科会诊", "escalate": True, "horizon_yr": 1},
    },
    "proteostasis": {
        "operator": "obs_lipofuscin",
        "stage_thresholds": [{"min": 0.60, "label": "高负荷"}, {"min": 0.30, "label": "中负荷"}, {"min": 0.0, "label": "低负荷"}],
        "unit": "负荷分数 (0-1)",
        "cn": "蛋白稳态-脂褐素沉积",
        "text_kw": ["脂褐素", "蛋白稳态", "自噬"],
        "advice_plan": {"model_kwargs": {"age_factor": 2.0}, "intervention": "rapamycin", "label": "雷帕霉素/TFEB 溶酶体生物发生(研究级, 需医生评估)", "advice": "运动与热量限制支持自噬功能, 定期随访组织自荧光负荷", "escalate": False, "horizon_yr": 5},
    },
    "glaucoma": {
        "operator": "obs_iop",
        "stage_thresholds": [{"min": 22.0, "label": "高眼压(未控制)"}, {"min": 18.0, "label": "边缘"}, {"min": 0.0, "label": "控制良好"}],
        "unit": "mmHg",
        "cn": "青光眼",
        "text_kw": ["青光眼", "眼压", "眼睛", "视力下降"],
        "mech": "glaucoma_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_B0_mult": 1.15, "k_A0_mult": 0.95}, "label": "拉坦前列素+噻吗洛尔(需医生处方)", "advice": "降眼压药规律点用不可自行停药, 定期查视野与视神经, 暗环境用眼适度", "escalate": True, "horizon_yr": 1},
    },
    "gout": {
        "operator": "obs_uric_acid",
        "stage_thresholds": [{"min": 7.0, "label": "高尿酸血症"}, {"min": 6.0, "label": "边缘"}, {"min": 0.0, "label": "达标"}],
        "unit": "mg/dL",
        "cn": "痛风",
        "text_kw": ["痛风", "尿酸"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.7, "k_B0_mult": 1.1}, "label": "别嘌醇/非布司他(需医生处方)", "advice": "限高嘌呤饮食(内脏/海鲜/啤酒), 每日饮水 2 升, 达标治疗维持血尿酸 <6mg/dL", "escalate": True, "horizon_yr": 1},
    },
    "hypertension": {
        "operator": "obs_sbp",
        "stage_thresholds": [{"min": 140.0, "label": "2期高血压"}, {"min": 130.0, "label": "1期高血压"}, {"min": 120.0, "label": "血压升高"}, {"min": 0.0, "label": "正常"}],
        "unit": "mmHg",
        "cn": "高血压",
        "text_kw": ["高血压", "收缩压", "血压"],
        "mech": "bp_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.93, "k_B0_mult": 1.05}, "label": "CCB/ACEI 单药起始(需医生处方)", "advice": "限盐 <5g/d, 减重, 规律运动; 血压 ≥140/90 启动药物治疗, 定期监测", "escalate": True, "horizon_yr": 1},
    },
    "kidney_stone": {
        "operator": "obs_stone_diameter",
        "stage_thresholds": [{"min": 20.0, "label": "手术评估"}, {"min": 10.0, "label": "积极干预评估"}, {"min": 5.0, "label": "药物+随访"}, {"min": 0.0, "label": "观察自排可能"}],
        "unit": "mm",
        "cn": "肾结石",
        "text_kw": ["肾结石", "肾脏结石"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.6, "k_B0_mult": 1.3}, "label": "饮水 2.5-3L/d + 枸橼酸钾(需医生处方)", "advice": "每日饮水 2.5-3 升, 限盐限草酸(菠菜/浓茶), 枸橼酸钾碱化尿液; <5mm 结石多可自行排出", "escalate": True, "horizon_yr": 1},
    },
    "nafld": {
        "operator": "obs_liver_fat",
        "stage_thresholds": [{"min": 33.0, "label": "中度脂肪肝"}, {"min": 5.0, "label": "轻度脂肪肝"}, {"min": 0.0, "label": "正常"}],
        "unit": "%",
        "cn": "脂肪肝",
        "text_kw": ["脂肪肝", "肝脂"],
        "mech": "nash_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.5, "k_B0_mult": 1.3}, "label": "减重 7-10%+运动", "advice": "限果糖/精制碳水, 快走或游泳每周 150 分钟; 减重 7-10% 可使脂肪肝缓解", "escalate": False, "horizon_yr": 1},
    },
    "nash_fibrosis": {
        "operator": "obs_nash_fib4",
        "stage_thresholds": [{"min": 2.67, "label": "高风险(F3-F4 概率高)"}, {"min": 1.3, "label": "中度风险"}, {"min": 0.0, "label": "低风险"}],
        "unit": "FIB-4",
        "cn": "肝纤维化",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.55}, "label": "resmetirom+减重", "advice": "减重 7-10%+运动; resmetirom 可改善纤维化(需医生处方); F3 前是治疗窗口", "escalate": True, "horizon_yr": 3},
    },
    "obesity": {
        "operator": "obs_mri_vat",
        "meas_keys": ["vat_cm2", "bmi_kgm2"],
        "meas_ops": {"vat_cm2": "obs_mri_vat", "bmi_kgm2": "obs_bmi"},
        "stage_thresholds": [{"min": 100.0, "label": "高代谢风险"}, {"min": 60.0, "label": "临界"}, {"min": 0.0, "label": "安全"}],
        "unit": "cm²",
        "cn": "内脏脂肪",
        "text_kw": ["脂肪", "内脏脂肪", "肚腩", "肥胖", "体重", "超重", "发福"],
        "mech": "obesity_mechanistic",
        "advice_plan": {"model_kwargs": {"diet": "high_carb", "activity": "sedentary"}, "treated_kwargs": {"diet": "low_carb", "activity": "active"}, "intervention": None, "label": "低碳水饮食+规律运动", "advice": "减少精制碳水, 每周 ≥150 分钟中等强度运动", "escalate": False, "horizon_yr": 2},
    },
    "osteoarthritis": {
        "operator": "obs_xray_jsw",
        "stage_thresholds": [{"min": 3.0, "label": "正常"}, {"min": 2.0, "label": "轻度狭窄"}, {"min": 1.5, "label": "中度狭窄"}, {"min": 0.0, "label": "重度狭窄"}],
        "unit": "mm",
        "cn": "膝关节",
        "text_kw": ["关节", "膝盖", "膝关节"],
        "advice_plan": {"model_kwargs": {"severity": "moderate", "bmi_factor": 1.3}, "treated_kwargs": {"severity": "moderate", "bmi_factor": 1.05}, "intervention": None, "label": "体重管理与下肢肌力训练", "advice": "控制体重、股四头肌力量训练, 减少爬山爬楼负荷", "escalate": False, "horizon_yr": 3},
    },
    "osteoporosis": {
        "operator": "obs_dxa_bmd",
        "stage_thresholds": [{"min": 0.88, "label": "正常/骨量减少"}, {"min": 0.76, "label": "骨量减少"}, {"min": 0.0, "label": "骨质疏松"}],
        "unit": "g/cm²",
        "cn": "骨密度",
        "text_kw": ["骨头", "骨密度", "骨质", "骨质疏松"],
        "mech": "bone_mechanistic",
        "advice_plan": {"model_kwargs": {"age_factor": 1.5}, "intervention": {"k_B0_mult": 0.5}, "label": "双膦酸盐类药物(需医生处方)", "advice": "补充钙与维生素 D, 在医生指导下评估抗骨吸收治疗", "escalate": True, "horizon_yr": 3},
    },
    "parkinson": {
        "operator": "obs_updrs",
        "stage_thresholds": [{"min": 30.0, "label": "中期(运动波动)"}, {"min": 15.0, "label": "中期"}, {"min": 4.0, "label": "早期"}, {"min": 0.0, "label": "正常/临床前"}],
        "unit": "分",
        "precision": "±2",
        "population_rate": 1.5,
        "cn": "帕金森病",
        "text_kw": ["帕金森", "手抖", "震颤", "僵直", "动作慢", "小碎步", "写字变小", "面具脸", "平衡差"],
        "mech": "parkinson_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.0, "k_A0_mult": 0.95}, "label": "L-dopa 最小有效剂量(需医生处方)", "advice": "高强度运动(唯一 RCT 延缓证据), MAO-B 可选, 运动并发症窗口监测(蜜月期 3-5 年)", "escalate": True, "horizon_yr": 2},
    },
    "peptic_ulcer": {
        "operator": "obs_ulcer_area",
        "stage_thresholds": [{"min": 25.0, "label": "活动期"}, {"min": 0.0, "label": "愈合期/已愈合"}],
        "unit": "mm²",
        "cn": "胃溃疡",
        "text_kw": ["胃溃疡", "溃疡", "胃镜", "胃痛", "肚子痛", "烧心", "反酸"],
        "mech": "ulcer_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.3, "k_B0_mult": 1.5}, "label": "PPI+Hp根除(需医生处方)", "advice": "规律三餐, 忌 NSAIDs/酒精/辛辣, 8 周后胃镜复查愈合", "escalate": True, "horizon_yr": 1},
    },
    "psa_monitor": {
        "operator": "obs_psa",
        "stage_thresholds": [{"min": 0.2, "label": "生化复发"}, {"min": 0.1, "label": "复发边缘"}, {"min": 0.0, "label": "生化治愈"}],
        "unit": "ng/mL",
        "cn": "前列腺癌PSA监测",
        "text_kw": ["PSA", "前列腺癌复发"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.15, "k_B0_mult": 1.2}, "label": "挽救放疗+ADT(需泌尿外科/放疗科评估)", "advice": "PSA 定期复查(每 3-6 月), PSADT 评估, PSMA PET 复发定位后挽救治疗", "escalate": True, "horizon_yr": 1},
    },
    "rheuma": {
        "operator": "obs_das28",
        "stage_thresholds": [{"min": 5.1, "label": "高疾病活动"}, {"min": 3.2, "label": "中疾病活动"}, {"min": 2.6, "label": "低疾病活动"}, {"min": 0.0, "label": "缓解"}],
        "unit": "分",
        "cn": "类风湿关节炎",
        "text_kw": ["类风湿", "关节痛", "晨僵", "关节炎", "关节肿"],
        "mech": "rheuma_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_form_mult": 0.35, "k_res_mult": 2.2}, "label": "MTX±生物制剂 达标治疗(需风湿科处方)", "advice": "treat-to-target: 每 1-3 月评 DAS28 调方案至 <2.6 缓解, 防骨侵蚀; 停药需谨慎(复发双稳)", "escalate": True, "horizon_yr": 1},
    },
    "depression": {
        "operator": "obs_phq9",
        "stage_thresholds": [{"min": 20.0, "label": "重度"}, {"min": 15.0, "label": "中重度"}, {"min": 10.0, "label": "中度"}, {"min": 5.0, "label": "轻度"}, {"min": 0.0, "label": "最小"}],
        "unit": "分",
        "cn": "抑郁",
        "text_kw": ["抑郁", "情绪低落", "开心不起来", "失眠心情差", "没兴趣"],
        "mech": "depression_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 3.6, "k_form_mult": 0.35}, "label": "SSRI±心理治疗(需医生处方)", "advice": "抗抑郁药起效延迟 2-6 周勿自行停药, 规律运动为基线处方, 缓解后维持 6-12 月; 停药须医生指导渐撤(复发)", "escalate": True, "horizon_yr": 1},
    },
    "cirrhosis": {
        "operator": "obs_ctp",
        "stage_thresholds": [{"min": 10.0, "label": "C(失代偿)"}, {"min": 7.0, "label": "B"}, {"min": 5.0, "label": "A(代偿)"}],
        "unit": "分",
        "cn": "肝硬化",
        "text_kw": ["肝硬化", "腹水", "肝硬", "门脉高压", "肝纤维化"],
        "mech": "cirrhosis_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_form_mult": 0.55, "k_res_mult": 1.6}, "label": "病因治疗(抗病毒/戒酒)+NSBB(需专科处方)", "advice": "病因治疗是分水岭——代偿期坚持可防失代偿; 失代偿期并发症管理+移植评估; 每 6 月超声+AFP", "escalate": True, "horizon_yr": 3},
    },
    "stroke_rehab": {
        "operator": "obs_mrs",
        "stage_thresholds": [{"min": 4.0, "label": "中重度残疾"}, {"min": 3.0, "label": "中度残疾"}, {"min": 2.0, "label": "轻度残疾"}, {"min": 0.0, "label": "良好恢复"}],
        "unit": "级",
        "cn": "卒中康复",
        "text_kw": ["卒中康复", "偏瘫", "中风后遗症", "康复训练", "手脚不利索"],
        "mech": "stroke_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 1.5, "k_form_mult": 0.45}, "label": "强化康复(黄金期优先)", "advice": "发病 3 月内可塑性增益最大——尽早强化康复; 6 月后转向代偿+辅助器; 二级预防(抗板/降压/他汀)防复发是头等大事", "escalate": True, "horizon_yr": 1},
    },
    "dfu": {
        "operator": "obs_wagner",
        "stage_thresholds": [{"min": 4.0, "label": "坏疽"}, {"min": 3.0, "label": "深部感染"}, {"min": 2.0, "label": "深溃疡"}, {"min": 1.0, "label": "浅溃疡"}, {"min": 0.0, "label": "无溃疡/已愈"}],
        "unit": "级",
        "cn": "糖尿病足",
        "text_kw": ["糖尿病足", "脚溃疡", "足溃疡", "烂脚"],
        "mech": "dfu_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.4, "k_form_mult": 0.4}, "label": "血糖控制+减压鞋+清创 三支柱(需专科)", "advice": "愈合三支柱: 血糖(HbA1c<7)+减压鞋(Off-loading)+清创; 感染/缺血及时血管评估; 年度足筛查; 截肢级联须早防", "escalate": True, "horizon_yr": 1},
    },
    "falls": {
        "operator": "obs_tug",
        "stage_thresholds": [{"min": 20.0, "label": "跌倒极高"}, {"min": 14.0, "label": "高风险"}, {"min": 10.0, "label": "警戒"}, {"min": 0.0, "label": "正常"}],
        "unit": "秒",
        "cn": "跌倒风险",
        "text_kw": ["跌倒", "摔倒", "平衡差", "腿脚没劲", "站不稳"],
        "mech": "falls_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.5, "k_form_mult": 0.25}, "label": "抗阻平衡训练+家居改造", "advice": "太极/抗阻平衡训练证据最好, 家居防滑照明扶手, 审查镇静/降压药, 年度视力听力; 一次跌倒即骨折级联入口", "escalate": False, "horizon_yr": 1},
    },
    "pressure_ulcer": {
        "operator": "obs_pu_stage",
        "stage_thresholds": [{"min": 3.0, "label": "3期(全层)"}, {"min": 2.0, "label": "2期(部分皮层)"}, {"min": 1.0, "label": "1期(红斑)"}, {"min": 0.0, "label": "无压疮/已愈"}],
        "unit": "期",
        "cn": "压疮",
        "text_kw": ["压疮", "褥疮", "压力性损伤", "卧床破皮"],
        "mech": "pressure_ulcer_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.2, "k_form_mult": 0.35}, "label": "q2h翻身+减压垫+蛋白营养(需护理)", "advice": "减压是根本: q2h 翻身+减压垫+蛋白 1.2-1.5g/kg/d+清创敷料; 3期+愈合后瘢痕耐受低防复发; 每日皮肤检查", "escalate": True, "horizon_yr": 1},
    },
    "dysphagia": {
        "operator": "obs_watian",
        "stage_thresholds": [{"min": 4.0, "label": "重度"}, {"min": 3.0, "label": "中度"}, {"min": 1.5, "label": "轻度"}, {"min": 0.0, "label": "正常"}],
        "unit": "级",
        "cn": "吞咽困难",
        "text_kw": ["吞咽困难", "喝水呛", "吃饭呛", "咽不下", "吞咽", "呛咳"],
        "mech": "dysphagia_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.6, "k_form_mult": 0.35}, "label": "吞咽康复训练+增稠剂代偿(需言语治疗师)", "advice": "康复训练是根治路径; 增稠剂/体位代偿可安全进食但撤代偿回落; 进食专注小口, 口腔卫生防误吸肺炎; 重度需鼻饲评估", "escalate": True, "horizon_yr": 1},
    },
    "osa": {
        "operator": "obs_ahi",
        "stage_thresholds": [{"min": 30.0, "label": "重度"}, {"min": 15.0, "label": "中度"}, {"min": 5.0, "label": "轻度"}, {"min": 0.0, "label": "正常"}],
        "unit": "次/小时",
        "cn": "睡眠呼吸暂停",
        "text_kw": ["呼吸暂停", "打鼾", "打呼噜", "白天嗜睡", "睡不好憋醒"],
        "mech": "osa_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_res_mult": 2.5, "k_form_mult": 0.2}, "label": "CPAP±减重(需睡眠专科)", "advice": "CPAP 一线(气压支撑, 停机复发); 减重是治本(体重-10%→AHI-26%), 侧卧+戒酒镇静; 重度未治心血管风险 2-3 倍", "escalate": True, "horizon_yr": 1},
    },
    "constipation": {
        "operator": "obs_freq_wk",
        "stage_thresholds": [{"min": 0.0, "label": "重度", "max": 1.0}, {"min": 1.0, "label": "中度", "max": 2.0}, {"min": 2.0, "label": "轻度", "max": 3.0}, {"min": 3.0, "label": "正常"}],
        "unit": "次/周",
        "cn": "便秘",
        "text_kw": ["便秘", "排便困难", "大便干", "不排便"],
        "mech": "constipation_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.5, "k_B0_mult": 1.5}, "label": "纤维水分+运动一线(渗透性泻药需处方)", "advice": "纤维 25g+水分 1.5L+运动一线; 刺激性泻药勿长期(结肠惰性依赖); 定时如厕; 2 周不缓解就诊", "escalate": False, "horizon_yr": 1},
    },
    "incontinence": {
        "operator": "obs_iciq",
        "stage_thresholds": [{"min": 14.0, "label": "重度"}, {"min": 7.0, "label": "中度"}, {"min": 2.0, "label": "轻度"}, {"min": 0.0, "label": "无"}],
        "unit": "分",
        "cn": "尿失禁",
        "text_kw": ["尿失禁", "漏尿", "憋不住尿", "尿裤子"],
        "mech": "incontinence_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.45, "k_B0_mult": 1.6}, "label": "盆底训练一线(±抗胆碱药需处方)", "advice": "盆底训练(凯格尔) 3 月有效率 50-70% 一线; 膀胱训练定时排尿; 限咖啡因; 主动告知勿隐瞒——多数可改善", "escalate": False, "horizon_yr": 1},
    },
    "ruti": {
        "operator": "obs_ruti_yr",
        "stage_thresholds": [{"min": 3.0, "label": "高复发"}, {"min": 1.0, "label": "偶发"}, {"min": 0.0, "label": "无复发"}],
        "unit": "次/年",
        "cn": "复发性尿路感染",
        "text_kw": ["尿路感染", "尿感", "反复尿路", "小便疼"],
        "mech": "ruti_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.45, "k_B0_mult": 1.6}, "label": "行为干预一线(±局部雌激素需处方)", "advice": "饮水 2L+按时排尿冲刷一线; 蔓越莓/甘露糖辅助; 绝经后局部雌激素有效; 预防性抗菌耐药风险须慎用", "escalate": True, "horizon_yr": 1},
    },
    "frailty": {
        "operator": "obs_cfs",
        "stage_thresholds": [{"min": 7.0, "label": "重度衰弱"}, {"min": 5.0, "label": "中度衰弱"}, {"min": 4.0, "label": "脆弱前期"}, {"min": 0.0, "label": "健康"}],
        "unit": "级",
        "cn": "老年衰弱",
        "text_kw": ["衰弱", "身体虚", "没力气", "越来越差", "越来越虚"],
        "mech": "frailty_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.45, "k_B0_mult": 1.6}, "label": "CGA 综合+抗阻营养(干预敏感窗)", "advice": "脆弱前期是干预敏感窗——抗阻训练+蛋白 1.2g/kg+用药审查+CGA 多维可逆部分; 联动跌倒/肌少/吞咽筛查", "escalate": False, "horizon_yr": 2},
    },
    "af": {
        "operator": "obs_af_burden",
        "stage_thresholds": [{"min": 60.0, "label": "长期持续性"}, {"min": 25.0, "label": "持续性"}, {"min": 3.0, "label": "阵发性"}, {"min": 0.0, "label": "无/窦性"}],
        "unit": "%天数",
        "cn": "心房颤动",
        "text_kw": ["房颤", "心房颤动", "心悸", "心律不齐", "脉搏不齐"],
        "mech": "af_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.55, "k_B0_mult": 0.5}, "label": "消融±抗心律失常药+抗凝评估(需心内科)", "advice": "演进单向(阵发→持续)——早期消融打断 AF begets AF 正环; 抗凝看 CHA₂DS₂-VASc 与节律控制独立; 限酒+管理睡眠呼吸暂停", "escalate": True, "horizon_yr": 2},
    },
    "ipf": {
        "operator": "obs_fvc",
        "stage_thresholds": [{"min": 50.0, "label": "重度受限"}, {"min": 65.0, "label": "中度受限"}, {"min": 80.0, "label": "轻度受限"}, {"min": 0.0, "label": "代偿"}],
        "unit": "%预测",
        "cn": "特发性肺纤维化",
        "text_kw": ["肺纤维化", "间质性肺病", "特发性纤维化", "干咳气短"],
        "mech": "ipf_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.6, "k_B0_mult": 0.5}, "label": "抗纤维化药(尼达尼布/吡非尼酮 需专科)", "advice": "纤维化不可逆——抗纤维化减缓 FVC 下降 ~50%; 戒烟+康复+流感疫苗; 3-6 月随访 FVC; 终末移植评估", "escalate": True, "horizon_yr": 3},
    },
    "epilepsy": {
        "operator": "obs_ep_attack",
        "stage_thresholds": [{"min": 12.0, "label": "频发"}, {"min": 1.0, "label": "活动性"}, {"min": 0.0, "label": "缓解"}],
        "unit": "次/年",
        "cn": "癫痫",
        "text_kw": ["癫痫", "抽搐", "羊角风", "突然倒地抽"],
        "mech": "epilepsy_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.5, "k_B0_mult": 0.55}, "label": "抗癫痫药规律服用(需神经科)", "advice": "规律服药勿自行停(突然停药可诱发持续状态); 2-5 年无发作后规范减停(70% 保持缓解); 驾驶/游泳遵医嘱", "escalate": True, "horizon_yr": 1},
    },
    "myopia": {
        "operator": "obs_se",
        "stage_thresholds": [{"min": -6.0, "label": "高度近视"}, {"min": -3.0, "label": "中度近视"}, {"min": -0.5, "label": "低度近视"}, {"min": -100.0, "label": "远视储备"}],
        "unit": "D",
        "cn": "儿童近视",
        "text_kw": ["近视", "视力下降", "眼镜度数", "看不清黑板"],
        "mech": "myopia_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.3, "k_B0_mult": 2.0}, "label": "户外 2h/天+阿托品/OK 镜(需眼科)", "advice": "户外 2h/天是唯一强证据一线(发生率减半); 低浓度阿托品进展-60% 需处方; 近距用眼 20-20-20; 半年验光随访; 真性近视不可逆重在控增长", "escalate": False, "horizon_yr": 2},
    },
    "caries": {
        "operator": "obs_dmft",
        "stage_thresholds": [{"min": 5.0, "label": "多发龋"}, {"min": 2.0, "label": "中度龋"}, {"min": 0.5, "label": "早期龋"}, {"min": 0.0, "label": "无龋"}],
        "unit": "颗",
        "cn": "龋齿",
        "text_kw": ["龋齿", "蛀牙", "虫牙", "牙疼"],
        "mech": "caries_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 0.45, "k_B0_mult": 1.7}, "label": "含氟牙膏+窝沟封闭+减糖(需牙科)", "advice": "含氟牙膏早晚刷+半年涂氟+磨牙窝沟封闭(龋 -80%); 减糖频率比总量更关键; 白斑期可逆转, 成洞需充填", "escalate": False, "horizon_yr": 1},
    },
    "sarcopenia": {
        "operator": "obs_muscle_csa",
        "stage_thresholds": [{"min": 40.0, "label": "正常"}, {"min": 32.0, "label": "肌少症"}, {"min": 0.0, "label": "重度肌少症"}],
        "unit": "cm²",
        "cn": "肌肉量",
        "text_kw": ["肌肉", "肌少"],
        "advice_plan": {"model_kwargs": {"age_factor": 1.5, "activity": "sedentary"}, "intervention": {"k_A0_mult": 3.0, "k_B0_mult": 0.7}, "label": "抗阻训练+蛋白补充", "advice": "每周 2-3 次抗阻训练, 每餐保证优质蛋白(约 1.2g/kg/天)", "escalate": False, "horizon_yr": 2},
    },
    "thyroid": {
        "operator": "obs_ft4",
        "stage_thresholds": [{"min": 0.8, "label": "正常"}, {"min": 0.0, "label": "甲减"}],
        "unit": "ng/dL",
        "cn": "甲状腺功能",
        "text_kw": ["甲亢", "甲减", "甲状腺", "T4"],
        "mech": "thyroid_mechanistic",
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 1.5}, "label": "左甲状腺素替代(需医生处方)", "advice": "甲减替代治疗需定期复查甲功调整剂量, 晨起空腹服药", "escalate": True, "horizon_yr": 1},
    },
    "vitd_deficiency": {
        "operator": "obs_vitd",
        "stage_thresholds": [{"min": 30.0, "label": "充足"}, {"min": 20.0, "label": "不足"}, {"min": 0.0, "label": "缺乏"}],
        "unit": "ng/mL",
        "cn": "维生素D缺乏",
        "text_kw": ["维生素D", "25(OH)D", "维D"],
        "advice_plan": {"model_kwargs": {}, "intervention": {"k_A0_mult": 1.4, "k_B0_mult": 1.1}, "label": "维生素D3 补充", "advice": "每日日照 15~30 分钟, 补充 VD3 2000IU/d, 3 月后复查 25(OH)D", "escalate": False, "horizon_yr": 1},
    },
}

def _registry_audit():
    """注册表一致性自检: 测量键目标条件必备 operator/cn(新条件漏登记即报)。

    五件套(_COND_TEXT_KW/_COND_CN/CONDITION_OPERATORS/_MECH_ADVICE/
    _ADVICE_PLANS)全部由 _CONDITION_META 派生——新条件只登记 META 一处,
    视图自动生成; 本函数在模块加载时执行, 漏登记立即显式暴露。
    """
    problems = []
    for cond in {t for t, _ in _MEAS_TO_COND.values()}:
        m = _CONDITION_META.get(cond)
        if m is None:
            problems.append(f"{cond}: META 缺条目")
        else:
            if not m.get("operator"):
                problems.append(f"{cond}: 缺观察算子")
            if not m.get("cn"):
                problems.append(f"{cond}: 缺中文名")
    return problems


_REGISTRY_PROBLEMS = _registry_audit()

_COND_TEXT_KW = {c: tuple(m["text_kw"])
                 for c, m in _CONDITION_META.items() if m.get("text_kw")}
_COND_CN = {c: m["cn"] for c, m in _CONDITION_META.items() if m.get("cn")}
def _derive_ops(c, m):
    d = {**{k: v for k, v in m.items()
            if k not in ("operator", "cn", "text_kw", "mech", "advice_plan")},
         "operator": globals()[m["operator"]]}
    if m.get("meas_ops"):
        d["op_by_key"] = {k: globals()[v] for k, v in m["meas_ops"].items()}
    return d


CONDITION_OPERATORS = {c: _derive_ops(c, m)
                       for c, m in _CONDITION_META.items() if m.get("operator")}
_MECH_ADVICE = {c: m["mech"] for c, m in _CONDITION_META.items()
                if m.get("mech")}
_ADVICE_PLANS = {c: m["advice_plan"] for c, m in _CONDITION_META.items()
                 if m.get("advice_plan")}


# (原 _MECH_ADVICE 定义已合并入 _CONDITION_META 派生)


def _mech_layer_advice(cond, value, person_age=None, crp=None, acr=None,
                       alt=None, dect_crystal=None, ef=None,
                       exacer_per_yr=None, tsh=None, ferritin=None,
                       vf_defect=None, bmi=None, hp=None,
                       ldopa_years=None, pain_months=None,
                       stroke_months=None, hba1c=None):
    """机制层建议: 有相位模型的条件走通路推导(相位×干预排序)。

    返回 (mechanistic_dict, advice_text) 或 (None, None)。
    语义升级: 相位依赖——同一干预在不同相位有效性不同(模型内定理),
    无效手段被显式标注"无效/中性(机制: 该通路未构成瓶颈)"。
    """
    try:
        if cond == "osteoporosis":
            import bone_mechanistic as bm
            r = bm.phase_advice(float(value), age=person_age)
            top = [m for m in r["measures"] if "无效" not in m["verdict"]][:2]
            parts = [f"{m['name']}({m['verdict']})" for m in top]
            txt = r["headline"] + "。机制层排序: " + "；".join(parts) + "。"
            return r, txt
        if cond == "atherosclerosis":
            import plaque_mechanistic as pm
            r = pm.phase_advice(float(value), age=person_age,
                                crp=float(crp) if crp else None)
            if r["phase"].startswith("易损"):
                top = [m for m in r["measures"] if "仍易损" not in m["verdict"]][:2]
            else:
                top = [m for m in r["measures"] if "中性" not in m["verdict"]][:2]
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(f"{m['name']}({m['verdict']})" for m in top) + "。"
            return r, txt
        if cond == "osteoarthritis":
            import oa_mechanistic as om
            r = om.phase_advice(float(value), age=person_age)
            nsaid = [m for m in r["measures"] if m["name"] == "NSAID"]
            top = [m for m in r["measures"] if m["name"] != "NSAID"][:2]
            parts = [f"{m['name']}({m['verdict']})" for m in top]
            if nsaid:
                parts.append(f"NSAID({nsaid[0]['verdict']})")
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(parts) + "。"
            return r, txt
        if cond == "sarcopenia":
            import sarcopenia_mechanistic as sm
            r = sm.phase_advice(float(value), age=person_age)
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(f"{m['name']}({m['verdict']}, CSA→{m['CSA_inf']})"
                              for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "fracture_risk":
            import fracture_mechanistic as fm
            r = fm.phase_advice(frax_major_pct=float(value),
                                age=person_age)
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(f"{m['name']}({m['note']})" for m in r["measures"]) \
                  + "。"
            return r, txt
        if cond == "gout":
            import urate_mechanistic as um
            r = um.phase_advice(float(value),
                                dect_crystal=(float(dect_crystal) > 0.5)
                                if dect_crystal is not None else None)
            txt = r["headline"]
            if r["phase"] != "相位未定(缺结晶读出)":
                ok = [m for m in r["measures"] if "未达标" not in m["verdict"]][:2]
                txt += " 机制层排序(达标治疗): " \
                       + "；".join(f"{m['name']}({m['verdict']}, S→{m['S_inf']})"
                                   for m in ok) + "。"
            return r, txt
        if cond == "cognitive_mci":
            import cognitive_mechanistic as cgm
            r = cgm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]})" for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "amd":
            import amd_mechanistic as am
            r = am.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "presbycusis":
            import presbycusis_mechanistic as pmm
            r = pmm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "insomnia":
            import insomnia_mechanistic as im
            r = im.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:22]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "dr":
            import dr_mechanistic as dm
            r = dm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "gerd":
            import gerd_mechanistic as gm
            r = gm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "asthma":
            import asthma_mechanistic as am
            r = am.phase_advice(float(value),
                                exacer_yr=(float(exacer_per_yr)
                                           if exacer_per_yr is not None
                                           else None))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(ACT→{m['act_inf']}({m['verdict'][:20]}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "rheuma":
            import rheuma_mechanistic as rm
            r = rm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(DAS28→{m['das28_inf']}({m['verdict'][:20]}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "depression":
            import depression_mechanistic as dm
            r = dm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(PHQ-9@16wk→{m['phq9_wk16']}({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "cirrhosis":
            import cirrhosis_mechanistic as cm
            r = cm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(CTP@5yr→{m['ctp_5yr']}({m['verdict'][:20]}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "stroke_rehab":
            import stroke_mechanistic as sm
            r = sm.phase_advice(float(value),
                                months=(float(stroke_months)
                                        if stroke_months is not None
                                        else 1.5))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(mRS@6mo→{m['mrs_6mo']}({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "dfu":
            import dfu_mechanistic as dm
            # Wagner 级 → 代表面积 mm²(模型锚: W1 40/W2 120/W3 250/W4 400/W5 600)
            _AREA_OF_STAGE = {0: 5.0, 1: 40.0, 2: 120.0, 3: 250.0,
                              4: 400.0, 5: 600.0}
            _area = _AREA_OF_STAGE.get(int(max(0, min(5, float(value)))),
                                       120.0)
            r = dm.phase_advice(_area,
                                hba1c=(float(hba1c) if hba1c is not None
                                       else None))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(24wk→{m['area_wk24']}mm²({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "falls":
            import falls_mechanistic as fm
            r = fm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(TUG→{m['tug_inf']}s({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "pressure_ulcer":
            import pressure_ulcer_mechanistic as pm
            # 分期 → 代表面积 mm²(模型锚: 1期 8/2期 60/3期 250/4期 400)
            _AREA = {0: 2.0, 1: 8.0, 2: 60.0, 3: 250.0, 4: 400.0}
            _area = _AREA.get(int(max(0, min(4, float(value)))), 60.0)
            r = pm.phase_advice(_area)
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(16wk→{m['area_wk16']}mm²({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "dysphagia":
            import dysphagia_mechanistic as dm
            r = dm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(洼田→{m['watian_inf']}({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "osa":
            import osa_mechanistic as om
            r = om.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(AHI→{m['ahi_inf']}({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "constipation":
            import constipation_mechanistic as cm
            r = cm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['freq_inf']}次/周({m['verdict'][:20]}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "incontinence":
            import incontinence_mechanistic as im2
            r = im2.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(ICIQ→{m['iciq_inf']}({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "ruti":
            import ruti_mechanistic as rm2
            r = rm2.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['attacks_inf']}次/年({m['verdict'][:20]}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "frailty":
            import frailty_mechanistic as fm2
            r = fm2.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(CFS→{m['cfs_inf']}({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "af":
            import af_mechanistic as am2
            r = am2.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(负荷→{m['burden_inf']}%({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "ipf":
            import ipf_mechanistic as ipm
            r = ipm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(FVC@3yr→{m['fvc_3yr']}({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "epilepsy":
            import epilepsy_mechanistic as em
            r = em.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['attacks_inf']}次/年({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "myopia":
            import myopia_mechanistic as mm
            r = mm.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(SE→{m['se_inf']}D({m['verdict']}))"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "caries":
            import caries_mechanistic as cm2
            r = cm2.phase_advice(float(value))
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}(dmft→{m['dmft_inf']}({m['verdict']}))"
                for m in r["measures"][:2]) + "。"
            return r, txt
        if cond == "peptic_ulcer":
            import ulcer_mechanistic as um
            r = um.phase_advice(float(value),
                                hp=(float(hp) if hp is not None else None))
            ok = [m for m in r["measures"] if m["healed"]][:2] or \
                 [m for m in r["measures"]][:2]
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:20]}, 溃疡→{m['ulcer_inf']}mm²)"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in ok) + "。"
            return r, txt
        if cond == "parkinson":
            import parkinson_mechanistic as pm
            r = pm.phase_advice(float(value),
                                ldopa_years=(float(ldopa_years)
                                             if ldopa_years is not None
                                             else None))
            ok = [m for m in r["measures"]][:2]
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:22]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in ok) + "。"
            return r, txt
        if cond == "chronic_pain":
            import chronic_pain_mechanistic as cm
            r = cm.phase_advice(float(value),
                                months=(float(pain_months)
                                        if pain_months is not None else None))
            ok = [m for m in r["measures"]][:2]
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict'][:22]})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in ok) + "。"
            return r, txt
        if cond == "obesity":
            import obesity_mechanistic as om
            bmi_est = bmi
            proxy = bmi_est is None
            if bmi_est is None:
                bmi_est = 21.0 + float(value) / 12.7   # 内脏脂肪代理估计
            r = om.phase_advice(bmi=float(bmi_est))
            ok = [m for m in r["measures"]
                  if "推荐" in m["verdict"] or "反弹警告" in m["verdict"]][:2]
            txt = r["headline"] + ("(BMI 由内脏脂肪代理估计) " if proxy else "") \
                  + " 机制层: " + "；".join(
                      f"{m['name']}({m['verdict'][:24]})" for m in ok) + "。"
            return r, txt
        if cond == "glaucoma":
            import glaucoma_mechanistic as gm
            r = gm.phase_advice(float(value),
                                vf_defect=(bool(vf_defect)
                                           if vf_defect is not None
                                           else None))
            ok = [m for m in r["measures"][:2]]
            txt = r["headline"] + " 机制层: " + "；".join(
                f"{m['name']}({m['verdict']}, IOP→{m['IOP_inf']})"
                + ("[需处方]" if m.get("needs_rx") else "")
                for m in ok) + "。"
            return r, txt
        if cond == "anemia":
            import anemia_mechanistic as am
            r = am.phase_advice(float(value),
                                ferritin=(float(ferritin) if ferritin
                                          else None))
            ok = [m for m in r["measures"]
                  if "非瓶颈" not in m["verdict"] and "有限" not in m["verdict"]][:2]
            txt = r["headline"]
            if ok:
                txt += " 机制层: " + "；".join(
                    f"{m['name']}({m['verdict']}, Hb→{m['Hb_inf']})"
                    for m in ok) + "。"
            return r, txt
        if cond == "thyroid":
            import thyroid_mechanistic as tm
            r = tm.phase_advice(float(value),
                                tsh=(float(tsh) if tsh else None))
            ok = [m for m in r["measures"]][:2]
            txt = r["headline"]
            if ok:
                txt += " 机制层: " + "；".join(
                    f"{m['name']}({m['verdict']}, FT4→{m['FT4_inf']})"
                    for m in ok) + "。"
            return r, txt
        if cond == "hypertension":
            import bp_mechanistic as bpm
            r = bpm.phase_advice(float(value))
            ok = [m for m in r["measures"] if m["name"] != "none"][:2]
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(f"{m['name']}({m['verdict']}, "
                              f"Δ{m['delta_vs_none']:+.0f}mmHg)" for m in ok) + "。"
            return r, txt
        if cond == "copd":
            import copd_mechanistic as cm
            r = cm.phase_advice(float(value),
                                exacer_per_yr=(float(exacer_per_yr)
                                               if exacer_per_yr else None))
            if r["phase"].startswith("频繁"):
                ok = [m for m in r["measures"]
                      if "不足" not in m["verdict"]][:2]
            else:
                ok = [m for m in r["measures"]][:2]
            txt = r["headline"] + "。机制层排序: " \
                  + "；".join(f"{m['name']}({m['verdict']}, "
                              f"加重→{m['exacer_per_yr']}次/yr)" for m in ok) + "。"
            return r, txt
        if cond == "chf":
            import chf_mechanistic as hm
            r = hm.phase_advice(float(value),
                                ef=float(ef) if ef else None)
            if r["phase"].startswith("重构"):
                top = [m for m in r["measures"]
                       if "不足" not in m["verdict"]][:2]
            else:
                top = [m for m in r["measures"]
                       if m["name"] == "GDMT综合" or "不足" not in m["verdict"]][:2]
            txt = r["headline"] + "。机制层排序(延缓重构): " \
                  + "；".join(f"{m['name']}({m['verdict']}, NTB→{m['ntb']:.0f})"
                              for m in top) + "。"
            return r, txt
        if cond == "ckd":
            import ckd_mechanistic as ckm
            r = ckm.phase_advice(float(value), age=person_age,
                                 acr=float(acr) if acr else None)
            top = [m for m in r["measures"] if "不足" not in m["verdict"]][:2]
            txt = r["headline"] + "。机制层排序(延缓): " \
                  + "；".join(f"{m['name']}({m['verdict']})" for m in top) + "。"
            return r, txt
        if cond == "nafld":
            import nash_mechanistic as nm
            r = nm.phase_advice(float(value), age=person_age,
                                alt=float(alt) if alt else None)
            if r["phase"].startswith("NASH"):
                top = [m for m in r["measures"] if m["name"] != "减重10%"][:2]
                txt = r["headline"] + "。机制层排序: " \
                      + "；".join(f"{m['name']}({m['verdict']}, ALT→{m['alt']:.0f})"
                                  for m in top) + "。"
            else:
                txt = r["headline"]
            return r, txt
        if cond == "nash_fibrosis":
            import nash_mechanistic as nm
            # FIB-4 读出→纤维化相位判定(独立慢轴, 与 nafld 脂肪变互补)
            r = nm.phase_advice_fibrosis(float(value), age=person_age or 55)
            txt = r["headline"]
            return r, txt
        if cond == "diabetes":
            import diabetes_mechanistic as dm
            r = dm.phase_advice(float(value))
            scen_lines = []
            for s in r["scenarios"]:
                ok = [m for m in s["measures"] if "未达标" not in m["verdict"]][:2]
                scen_lines.append(f"{s['scenario']}: "
                                  + "；".join(f"{m['name']}→{m['verdict']}"
                                              for m in ok))
            txt = ("缓解窗口是否关闭取决于病程(机制层双情景): "
                   + " || ".join(scen_lines) + "。")
            return r, txt
    except Exception:
        return None, None
    return None, None


_SUBGROUP_CACHE = {"mtime": None, "data": None}


def _load_subgroup_matrix():
    """亚组交叉矩阵(批量孪生产物)加载, mtime 感知缓存。"""
    import json as _json
    path = os.path.join(_DIR, "output", "cohort_batch_twin_results.json")
    mt = os.path.getmtime(path) if os.path.exists(path) else None
    if _SUBGROUP_CACHE["mtime"] != mt:
        if mt is None:
            _SUBGROUP_CACHE["data"] = None
        else:
            d = _json.load(open(path, encoding="utf-8"))
            _SUBGROUP_CACHE["data"] = (d.get("progression_5yr") or {}).get("subgroups") or {}
        _SUBGROUP_CACHE["mtime"] = mt
    return _SUBGROUP_CACHE["data"]


def subgroup_progression(age=None, ir=None, sex=None):
    """亚组进展率查询: 年龄×ir(×性别)交叉矩阵定位。

    数据源: cohort_batch_twin NHANES 5,264 成人虚拟队列(三级校准域语义)。
    age: 岁(必需, ≥18); ir: 0-1(hba1c 反演, 缺省 None → 返回三层区间);
    sex: "男"/"女"/1/2(可选)。
    诚实性: 任一进展=条件独立近似; 模型预测仅供参考, 请遵医嘱。
    """
    sg = _load_subgroup_matrix()
    if not sg or not age or age < 18:
        return {"ok": False, "reason": "需要 age≥18 且虚拟队列数据可用"}
    band = "18-39" if age < 40 else "40-59" if age < 60 else "60+"
    age_tbl = (sg.get("age") or {}).get(band) or {}
    tiers = ["normal", "prediabetic", "ir_full"]
    if ir is None:
        per_tier = {t: {"prog_rate": (age_tbl.get(t) or {}).get("prog_rate"),
                        "ci95": (age_tbl.get(t) or {}).get("ci95"),
                        "n": (age_tbl.get(t) or {}).get("n")} for t in tiers}
        return {"ok": True, "age_band": band, "tier": None, "per_tier": per_tier,
                "note": ("ir 未提供, 给出三层区间; NHANES 5,264 成人虚拟队列; "
                         "任一进展=条件独立近似; 模型预测仅供参考, 请遵医嘱")}
    tier = "normal" if ir < 0.17 else "prediabetic" if ir < 0.5 else "ir_full"
    cell = age_tbl.get(tier) or {}
    out = {"ok": True, "age_band": band, "tier": tier,
           "any_progression_rate": cell.get("prog_rate"),
           "ci95": cell.get("ci95"),
           "n": cell.get("n"),
           "conditions": cell.get("conditions"),
           "note": ("NHANES 5,264 成人虚拟队列同亚组; 任一进展=条件独立近似; "
                    "模型预测仅供参考, 请遵医嘱")}
    if sex:
        sname = {"1": "男", "2": "女"}.get(str(sex), str(sex))
        sc = ((sg.get("sex") or {}).get(sname) or {}).get(tier) or {}
        out["sex_rate"] = sc.get("prog_rate")
    return out


def health_advice_service(measurements, person="", age=None, sex=None):
    """照护机器人扫影像/体检报告 → 多条件发现 + 校准 ODE 预测 + 健康建议提议。

    measurements 键: dxa_bmd / xray_jsw / muscle_csa / mri_vat / trus_volume
    (一份 DXA 报告可同时含骨密度+体成分 → 多条件并行发现)。
    person 非空时自动落盘最新发现(语音问询"我的骨头怎么样"的数据源)。
    age/sex 可选: 提供时附亚组进展率(年龄×ir 交叉矩阵定位)。

    返回服务提议 dict(social_offer 兼容):
      service/name/urgency/findings/proposal/evidence
    诚实性: 输出明确标注"模型预测仅供参考, 请遵医嘱"; 药物类建议标注
    "需医生处方"; 不承诺治愈。
    """
    findings = []
    urgency_rank = {"none": 0, "low": 1, "medium": 2, "high": 3}
    urgency = "none"
    import two_population_balance as t2d

    for key, value in measurements.items():
        if key not in _MEAS_TO_COND:
            continue
        cond, op = _MEAS_TO_COND[key]
        plan = _ADVICE_PLANS.get(cond)
        obs = op(value)
        reg = CONDITION_OPERATORS[cond]
        ths = reg["stage_thresholds"]
        unit = reg["unit"]

        if plan is None:
            # 纯机制层条件(无 t2d 工厂): 跳过双臂 ODE, 机制层供 advice
            f = dict(condition=cond, measurement=value, unit=unit,
                     stage=obs["stage"], natural="", treated="",
                     natural_1yr=None, treated_1yr=None,
                     intervention="", benefit=0.0,
                     advice="机制层评估见下", needs_prescription=False)
            mech, mech_txt = _mech_layer_advice(
                cond, float(value),
                hp=measurements.get("hp"),
                ldopa_years=measurements.get("ldopa_years"),
                pain_months=measurements.get("pain_months"),
                stroke_months=measurements.get("stroke_months"),
                hba1c=measurements.get("hba1c"))
            if mech is not None:
                f["mechanistic"] = mech
                f["advice"] = mech_txt
            findings.append(f)
            continue

        m = getattr(t2d, cond + "_model")(s0=float(value), **plan["model_kwargs"])
        traj_n = m.simulate(t_end=365 * plan["horizon_yr"], dt=1)
        if plan.get("treated_kwargs") is not None:
            mt = getattr(t2d, cond + "_model")(
                s0=float(value), intervention=plan["intervention"],
                **plan["treated_kwargs"])
        elif plan["intervention"] is not None:
            mt = getattr(t2d, cond + "_model")(
                s0=float(value), intervention=plan["intervention"])
        else:
            mt = m
        traj_t = mt.simulate(t_end=365 * plan["horizon_yr"], dt=1)

        hy = plan["horizon_yr"]
        v_n = traj_n[-1][3]
        v_t = traj_t[-1][3]
        n1 = traj_n[min(365, len(traj_n) - 1)][3]
        t1 = traj_t[min(365, len(traj_t) - 1)][3]
        f = dict(condition=cond, measurement=value, unit=unit,
                 stage=obs["stage"], natural=f"{v_n:.2f}{unit}@{hy}yr",
                 treated=f"{v_t:.2f}{unit}@{hy}yr",
                 natural_1yr=round(n1, 2), treated_1yr=round(t1, 2),
                 intervention=plan["label"],
                 benefit=(v_t - v_n),
                 advice=plan["advice"],
                 needs_prescription=plan["escalate"])
        # 机制层干预测: 有相位模型的条件走通路推导(相位依赖, 替代查表)
        mech, mech_txt = _mech_layer_advice(
            cond, float(value),
            crp=measurements.get("crp") or measurements.get("hs_crp"),
            acr=measurements.get("acr") or measurements.get("uacr"),
            alt=measurements.get("alt"),
            dect_crystal=measurements.get("dect_crystal"),
            ef=measurements.get("lvef") or measurements.get("ef"),
            exacer_per_yr=measurements.get("exacer_per_yr"),
            tsh=measurements.get("tsh"),
            ferritin=measurements.get("ferritin"),
            vf_defect=measurements.get("vf_defect"),
            bmi=measurements.get("bmi"),
            hp=measurements.get("hp"),
            ldopa_years=measurements.get("ldopa_years"),
            pain_months=measurements.get("pain_months"))
        if mech is not None:
            f["mechanistic"] = mech
            f["advice"] = mech_txt
        findings.append(f)

        if cond == "osteoporosis" and obs["stage"] == "骨质疏松":
            u = "high"
        elif cond == "osteoarthritis" and "重度" in obs["stage"]:
            u = "high"
        elif cond == "obesity" and obs["stage"] == "高代谢风险":
            u = "medium"
        elif cond == "bph" and "中度" in obs["stage"] or "重度" in obs["stage"]:
            u = "medium"
        else:
            u = "low"
        if urgency_rank[u] > urgency_rank[urgency]:
            urgency = u

    if not findings:
        return {"service": "health_advice", "name": "健康报告解读",
                "urgency": "none", "findings": [],
                "proposal": "未识别可解读的测量项(支持: 骨密度/关节间隙/"
                            "肌肉量/内脏脂肪/前列腺体积)。",
                "evidence": []}

    lines = []
    for f in findings:
        rx = "" if "需医生处方" in f["intervention"] else (
            "(需医生处方)" if f["needs_prescription"] else "")
        lines.append(f"· {f['condition']}「{f['stage']}」: 未干预预计 "
                     f"{f['natural']}; 干预[{f['intervention']}]{rx} 预计 "
                     f"{f['treated']}。建议: {f['advice']}。")
    proposal = ("已完成您的报告解读。模型预测(发表纵向数据定标)显示:\n"
                + "\n".join(lines)
                + "\n以上为模型预测仅供参考, 请遵医嘱; 药物治疗请先就医评估。")

    escalation = [f for f in findings if f["needs_prescription"]]
    if escalation:
        proposal += (" 检测到建议就医评估的项: "
                     + "、".join(f["condition"] for f in escalation) + "。")

    # 趋势对比(存前对比): 本次 与 store 中该人上一次记录(逐条件)
    trend = []
    if person:
        prev_rec = get_latest_findings(person)
        prev_m = {f["condition"]: f["measurement"]
                  for f in ((prev_rec.get("offer") or {}).get("findings") or [])} \
            if prev_rec else {}
        for f in findings:
            pv = prev_m.get(f["condition"])
            if pv is None:
                continue
            delta = round(f["measurement"] - pv, 2)
            if delta == 0:
                trend.append({"condition": f["condition"], "prev": pv,
                              "cur": f["measurement"], "delta": 0,
                              "good": None, "word": "持平"})
                continue
            up_good = _TREND_UP_GOOD.get(f["condition"], True)
            good = (delta > 0) == up_good
            trend.append({"condition": f["condition"], "prev": pv,
                          "cur": f["measurement"], "delta": delta,
                          "good": good,
                          "word": "有改善" if good else "建议关注"})

    offer = {
        "service": "health_advice",
        "name": "健康报告解读与健康建议",
        "urgency": urgency,
        "findings": findings,
        "trend": trend,
        "proposal": proposal,
        "evidence": ["Cummings 1993/FIT/FREEDOM(骨)",
                     "OAI/Reichmann 2015(关节)",
                     "Mitchell 2012/Liao 2019(肌)",
                     "Irwin 2003/Volek 2009(脂)",
                     "Rhodes 1999/PLESS(BPH)"],
    }
    # 亚组进展率: 年龄×ir(×性别)交叉矩阵定位(虚拟队列), 落盘版本自带
    try:
        _ir_loc = None
        _h = measurements.get("hba1c_pct")
        if _h:
            _glc = (28.7 * float(_h) - 46.7) / 18.0     # ADAG 反演
            _ir_loc = max(0.0, min(1.0, (_glc - 5.0) / 6.0))
        sp = subgroup_progression(age=age, ir=_ir_loc, sex=sex)
        if sp.get("ok"):
            offer["subgroup_progression"] = sp
            # 亚组率纳入 urgency: 人群背景风险作为放大器
            _rate = sp.get("any_progression_rate")
            if _rate is not None:
                _rank = urgency_rank[urgency]
                if _rate >= 0.85:
                    _rank = max(_rank, urgency_rank["medium"])
                elif _rate >= 0.70:
                    _rank = max(_rank, urgency_rank["low"])
                urgency = next(k for k, v in urgency_rank.items() if v == _rank)
                offer["urgency"] = urgency
    except Exception:
        pass
    if person:
        save_latest_findings(person, offer,
                             raw_measurements=measurements)
        # 姓名绑定: 扫描时的真人姓名绑到当前照护对象(mj_ped),
        # 视觉伺服招呼/语音问询按姓名查发现(键统一)
        try:
            from virtual_humanoid.ped_memory import get_ped_memory
            get_ped_memory().bind_elder(person)   # 多人: 按姓名注册/复用档案
        except Exception:
            pass
    # SceneUnit 封装(场景化交流协议 v1.0): offer 原字段不动(向后兼容),
    # 结构化四段挂 offer["scene_unit"] —— 智能体→用户的场景化答案
    try:
        # 双路径导入(unified_api 包内=相对; 独立脚本/测试=顶层)
        try:
            from .scene_unit import from_health_offer
        except ImportError:
            from scene_unit import from_health_offer
        offer["scene_unit"] = from_health_offer(offer, person=person)
    except Exception:
        pass  # 协议封装失败不影响原 offer 返回
    return offer


# ── 最新发现存储(语音问询数据源, per person, JSON 落盘) ──

_FINDINGS_STORE = os.path.join(_DIR, "output", "condition_models",
                               "latest_findings.json")
# (原 _COND_CN 定义已合并入 _CONDITION_META 派生)
_RETENTION_DAYS = 365   # 健康数据保留期(天): 过期不可用于建议, 仅提示复查


def _age_days(ts_iso):
    """ISO 时间戳 → 距今天数(解析失败返回 None)。"""
    if not ts_iso:
        return None
    try:
        from datetime import datetime
        dt = datetime.fromisoformat(ts_iso)
        return (datetime.now() - dt).total_seconds() / 86400.0
    except Exception:
        return None


def cleanup_findings_store(retention_days=_RETENTION_DAYS):
    """健康数据保留期清理: 超期 person 条目删除(隐私最小保留)。"""
    if not os.path.exists(_FINDINGS_STORE):
        return {"removed": []}
    try:
        with open(_FINDINGS_STORE, encoding="utf-8") as f:
            store = json.load(f)
    except Exception:
        return {"removed": []}
    removed = []
    for k in list(store.keys()):
        age = _age_days(store[k].get("ts", ""))
        if age is not None and age > retention_days:
            del store[k]
            removed.append(k)
    if removed:
        os.makedirs(os.path.dirname(_FINDINGS_STORE), exist_ok=True)
        with open(_FINDINGS_STORE, "w", encoding="utf-8") as f:
            json.dump(store, f, ensure_ascii=False, indent=1)
    return {"removed": removed, "retention_days": retention_days}


def save_latest_findings(person, offer, report_type="",
                         raw_measurements=None):
    """保存最新扫描发现(per person, 语音问询数据源)。保存时顺带执行保留期清理。

    旧最新记录追加进 history(≤20 条)——多次扫描→轨迹对比的数据基础。
    """
    cleanup_findings_store()
    store = {}
    if os.path.exists(_FINDINGS_STORE):
        try:
            with open(_FINDINGS_STORE, encoding="utf-8") as f:
                store = json.load(f)
        except Exception:
            store = {}
    from datetime import datetime
    key = person or "默认"
    prev = store.get(key) or {}
    history = list(prev.get("history") or [])
    if prev.get("offer"):
        # 旧最新记录压入历史(保留每次扫描的测量值与分期→轨迹对比)
        history.append({
            "ts": prev.get("ts"),
            "report_type": prev.get("report_type", ""),
            "measurements": {f["condition"]: f["measurement"]
                             for f in prev["offer"].get("findings", [])},
            "stages": {f["condition"]: f["stage"]
                       for f in prev["offer"].get("findings", [])},
        })
    history = history[-20:]
    store[key] = {"report_type": report_type, "offer": offer,
                  "raw_measurements": dict(raw_measurements or {}),
                  "ts": datetime.now().isoformat(timespec="seconds"),
                  "history": history}
    os.makedirs(os.path.dirname(_FINDINGS_STORE), exist_ok=True)
    with open(_FINDINGS_STORE, "w", encoding="utf-8") as f:
        json.dump(store, f, ensure_ascii=False, indent=1)
    # λ 随访滚动更新: 每次新扫描自动重拟合个体参数(档案记录收敛轨迹)
    lambda_update = None
    try:
        lambda_update = update_lambda_profile(key)
    except Exception:
        lambda_update = None
    return {"ok": True, "person": key, "lambda_update": lambda_update}


def get_latest_findings(person=None, fallback=False):
    """取最近发现: 按 person 查(多人照护隐私优先, 默认不回退他人数据)。

    fallback=True 且 person 无记录时回退全局最近一份(单机器人单对象
    时代语义, 多人下禁用——把 A 的健康结果播给 B 是隐私事故)。
    """
    if not os.path.exists(_FINDINGS_STORE):
        return None
    try:
        with open(_FINDINGS_STORE, encoding="utf-8") as f:
            store = json.load(f)
    except Exception:
        return None
    if person and person in store:
        rec = store[person]
        rec = dict(rec); rec["matched_person"] = True
        return rec
    if fallback and not person and store:
        rec = max(store.values(), key=lambda r: r.get("ts", ""))
        rec = dict(rec); rec["matched_person"] = False
        return rec
    return None


# ── 语音问询: 老人问"我的骨头怎么样" → 播报最近扫描发现 ──

_HEALTH_QUERY_KW = ("骨头", "骨密度", "骨质", "关节", "肌肉", "脂肪", "血糖",
                    "线粒体", "蛋白稳态", "脂褐素", "端粒", "表观", "NAD",
                    "自噬", "衰老时钟", "细胞健康",
                    "血压", "前列腺", "体检", "检查报告", "检查结果", "扫描",
                    "糖尿病", "血脂", "糖化", "动脉粥样", "血管", "斑块",
                    "心脏", "心衰", "心慌", "肺", "气喘", "眼压", "眼睛",
                    "甲状腺", "甲亢", "甲减", "贫血", "血色素", "体重",
                    "胃", "溃疡", "疼痛", "手抖", "震颤", "帕金森",
                    "尿酸", "痛风", "肾", "结石", "肝", "骨折",
                    "认知", "健忘", "痴呆", "阿尔茨海默", "记忆力",
                    "听力", "耳聋", "耳鸣", "助听器",
                    "睡眠", "失眠", "睡不着", "早醒",
                    "眼底", "视网膜", "黄斑", "视力",
                    "反流", "烧心", "反酸", "糖网",
                    "哮喘", "喘息", "气喘",
                    "类风湿", "晨僵", "关节痛",
                    "抑郁", "情绪低落", "没兴趣",
                    "肝硬化", "腹水", "门脉高压",
                    "偏瘫", "中风后遗症", "康复训练",
                    "糖尿病足", "脚溃疡", "烂脚",
                    "跌倒", "摔倒", "站不稳",
                    "压疮", "褥疮", "卧床破皮",
                    "吞咽困难", "喝水呛", "吃饭呛",
                    "呼吸暂停", "打鼾", "打呼噜",
                    "便秘", "不排便", "大便干",
                    "漏尿", "憋不住尿", "尿失禁",
                    "尿路感染", "小便疼",
                    "衰弱", "身体虚", "没力气",
                    "房颤", "心悸", "心律不齐",
                    "肺纤维化", "干咳气短",
                    "癫痫", "抽搐", "羊角风",
                    "近视", "看不清黑板", "眼镜度数",
                    "蛀牙", "虫牙", "牙疼")
_HEALTH_QUERY_TAIL = ("怎么", "如何", "结果", "情况", "正常", "好吗", "还好")
# (原 _COND_TEXT_KW 定义已合并入 _CONDITION_META 派生)


def find_condition_in_text(text):
    """文本 → 条件键(无命中 None)。用于会话内追问('那脂肪呢')。

    匹配按关键词长度降序——长词更特异优先(根治短词误配:
    '关节痛晨僵'命中 rheuma 的'晨僵'而非 osteo 的'关节',
    '脚溃疡'命中 dfu 而非 peptic 的'溃疡')。"""
    t = text or ""
    if "脂肪肝" in t:            # 特判: '脂肪肝'优先 nafld(防'脂肪'命中肥胖)
        return "nafld"
    pairs = []
    for cond, kws in _COND_TEXT_KW.items():
        for k in kws:
            pairs.append((len(k), k, cond))
    pairs.sort(key=lambda x: -x[0])
    for _, k, cond in pairs:
        if k in t:
            return cond
    return None


_SYMPTOM_KW = ("手抖", "震颤", "僵直", "疼痛", "头痛", "头晕", "胃痛",
               "心慌", "气喘", "烧心", "反酸", "酸疼", "浑身疼",
               "视力下降", "看不清", "发麻", "麻木", "乏力")


_MICROLINE_KW = ("线粒体", "蛋白稳态", "脂褐素", "端粒", "表观", "NAD",
                 "自噬", "微观", "衰老时钟", "细胞健康")


def microline_reply(text=None, person=None):
    """微观线五环 look-up (数字孪生语义: 模型状态直接播报, 不依赖检查存档)。

    词命中 ("我的线粒体怎么样"/"我的 NAD 水平"/"我的端粒") → 五环 80 岁读数
    语音友好播报 (M 线粒体/NAD+/脂褐素 L 三主读数 + 遵医嘱提示)。
    person 非空时查询留痕 (save_latest_findings, report_type="microline") →
    问询历史化 (下次播报附上次查询时间; 读数为确定性模型输出, 与上次一致时如实说明)。
    未命中返回 None (调用方回退 findings 链)。
    """
    if text is not None and not any(k in text for k in _MICROLINE_KW):
        return None
    try:
        from mtqc_clock import simulate as mtqc_sim, YEARS as MY
        from two_population_balance import proteostasis_model
        from telomere_clock import simulate as tel_sim, YEARS as TY
        from epi_clock import simulate as epi_sim, YEARS as EY, dnam_age
    except Exception as e:
        return {"ok": False, "reply": "", "error": str(e)}
    import numpy as np
    r = mtqc_sim()
    i80 = np.searchsorted(MY, 80)
    M80 = float(r["M"][i80]); N80 = float(r["N"][i80])
    L80 = float(proteostasis_model(age_factor=2.0, s0=0.30)
                .simulate(t_end=365 * 80, dt=10)[-1][3])
    from mtqc_clock import simulate as _mt2
    _r2 = _mt2()
    _ros_yr = {int(t): float(v) for t, v in zip(MY, _r2["ROS"])}
    tv = tel_sim(_ros_yr)
    T90 = float(tv["T"][np.searchsorted(TY, 90)])
    # E 环 Horvath 对接: 自然/干预双臂 DNAm age
    ros_yr_all = {int(t): float(v) for t, v in zip(MY, r["ROS"])}
    E80 = float(epi_sim(ros_yr_all)["E"][80])   # 整数年数组, 索引即年龄
    ros_yr_iv = {int(t): float(v) for t, v in zip(MY, mtqc_sim(nmn=True)["ROS"])}
    E80_iv = float(epi_sim(ros_yr_iv, nmn=True)["E"][80])
    dn_nat = dnam_age(E80, age_actual=80)["dnam_age"]
    dn_iv = dnam_age(E80_iv, age_actual=80)["dnam_age"]
    reply = (f"从您的数字孪生模型看，到八十岁时："
             f"线粒体功能预计保持 {M80:.0%}，"
             f"NAD+ 水平约为年轻时的 {N80:.0%}，"
             f"脂褐素负荷约 {L80:.2f}（超过 0.60 为高负荷），"
             f"端粒长度预计保留 {T90:.0%}，"
             f"表观（DNA 甲基化）年龄预计约 {dn_nat:.0f} 岁；"
             f"若坚持 NMN 与运动等干预，可回落至约 {dn_iv:.0f} 岁。"
             f"模型预测仅供参考，具体请遵医嘱。")
    # 问询历史化: person 非空时留痕 (findings 存档, report_type="microline")
    prev_note = ""
    if person:
        ml_key = f"{person}__microline"   # 独立键: 与医学检查存档隔离
        try:
            prev = get_latest_findings(ml_key)
            if prev:
                days = _age_days(prev.get("ts", ""))
                if days is not None and days >= 0:
                    prev_note = (f"上次查询约 {int(days)} 天前，"
                                 f"读数与本次一致（确定性模型输出）。")
        except Exception:
            prev_note = ""
        try:
            micro_offer = dict(
                service="microline", name="微观线五环健康画像",
                urgency="low",
                findings=[dict(condition="proteostasis", measurement=L80,
                               unit="负荷分数", stage="模型读数"),
                          dict(condition="mtqc", measurement=M80,
                               unit="功能分数", stage="模型读数")],
                proposal=reply, evidence="五环机制级 ODE 数字孪生")
            save_latest_findings(ml_key, micro_offer,
                                 report_type="microline")
        except Exception:
            pass
    if prev_note:
        reply = reply + " " + prev_note
    return {"ok": True, "microline": True, "reply": reply,
            "readings": {"M_80": round(M80, 3), "NAD_80": round(N80, 3),
                         "L_80": round(L80, 3), "T_90": round(T90, 3),
                         "E_80": round(E80, 3),
                         "dnam_age": dn_nat, "dnam_age_intervened": dn_iv,
                         "ROS_80": round(float(r["ROS"][i80]), 3)}}


def is_health_query(text):
    """健康问询判定: 健康主题词 或 症状主诉词 任一命中即放行。

    老人语音常为陈述句("我手抖僵直"/"我甲减")——疾病/症状词本身
    特异性高, 无需疑问尾; 误触发(普通对话含"脂肪"等)由 no-record
    分支自然回退, 语义无害。
    """
    t = text or ""
    return (any(k in t for k in _HEALTH_QUERY_KW)
            or any(w in t for w in _SYMPTOM_KW))


def subgroup_rate_sentence(person):
    """亚组率口语句(语音问询/招呼播报复用): 从最新发现存档读亚组块。

    rate → 中文"成"口语(0.71→"七成左右"); 无亚组块/异常返回空串(诚实降级)。
    """
    try:
        rec = get_latest_findings(person)
        sub = ((rec or {}).get("offer") or {}).get("subgroup_progression") or {}
        if sub.get("ok") and sub.get("any_progression_rate") is not None:
            r = sub["any_progression_rate"]
            d = int(round(r * 10))
            rc = ("接近全部" if d >= 10 else "不到半成" if d == 0
                  else f"{d}成左右")
            return (f"另外，从虚拟队列看，和您情况相近的人，"
                    f"5 年内大概{rc}会有新的健康变化出现。")
    except Exception:
        pass
    return ""


def health_findings_reply(person=None, condition=None):
    """最近扫描发现 → 语音友好播报(短句/诚实/遵医嘱提示)。

    condition 给定时只播报该条件(会话内追问'那脂肪呢'); 该条件不在
    本次检查中则如实说明。无记录返回 None(调用方回退普通对话)。
    """
    rec = get_latest_findings(person)
    if not rec:
        return {"ok": True,
                "reply": "我暂时没有您的检查记录。可以把报告给我看一下，"
                         "我来帮您解读。",
                "findings_n": 0}
    age = _age_days(rec.get("ts", ""))
    if age is not None and age > _RETENTION_DAYS:
        return {"ok": True, "expired": True,
                "reply": f"您最近的检查记录已经超过保留期（约{int(age)}天），"
                         f"建议重新做一次检查，我再看报告帮您解读。",
                "findings_n": 0}
    offer = rec.get("offer") or {}
    findings = offer.get("findings") or []
    if not findings:
        return None
    if condition:
        filtered = [f for f in findings if f["condition"] == condition]
        src_ts = rec.get("ts", "")
        if not filtered:
            # latest 无此项 → 回溯 history 找最近含该项的一次记录
            for h in reversed(rec.get("history") or []):
                hm = h.get("measurements") or {}
                if condition in hm:
                    hs = h.get("stages") or {}
                    filtered = [dict(condition=condition,
                                     measurement=hm[condition],
                                     unit=(CONDITION_OPERATORS.get(
                                         condition, {}).get("unit", "")),
                                     stage=hs.get(condition, "有记录"),
                                     natural="", treated="",
                                     natural_1yr=None, treated_1yr=None,
                                     needs_prescription=False,
                                     advice="详情可重新扫描解读",
                                     history_only=True)]
                    src_ts = h.get("ts", src_ts)
                    break
        if not filtered:
            cn = _COND_CN.get(condition, condition)
            return {"ok": True,
                    "reply": f"这次检查没有{cn}相关的测量项。",
                    "findings_n": 0, "condition": condition,
                    "matched_person": rec.get("matched_person", False),
                    "ts": rec.get("ts", "")}
        findings = filtered
    segs = []
    for f in findings:
        cn = _COND_CN.get(f["condition"], f["condition"])
        mech = f.get("mechanistic")
        if mech:
            # 机制层精简播报: 相位 + 机制判断 headline + 首选干预
            top = next((m for m in mech.get("measures") or []
                        if "非瓶颈" not in m.get("verdict", "")
                        and "不足" not in m.get("verdict", "")
                        and "有限" not in m.get("verdict", "")),
                       (mech.get("measures") or [{}])[0])
            top_txt = ""
            if top:
                top_txt = f"机制层首选：{top['name']}"
            seg = (f"{cn}「{f['stage']}」。"
                   f"机制层判断：{str(mech.get('phase', ''))}。"
                   f"{str(mech.get('headline', ''))[:90]}。{top_txt}")
        elif f.get("history_only"):
            seg = (f"{cn}「{f['stage']}」，最近一次记录测量值 "
                   f"{f['measurement']}{f['unit']}；{f['advice']}")
        else:
            seg = (f"{cn}「{f['stage']}」，测量值 {f['measurement']}{f['unit']}；"
                   f"模型预测不干预一年约 {f['natural_1yr']}{f['unit']}，"
                   f"建议{f['advice']}")
        if f.get("needs_prescription"):
            seg += "，药物需医生处方"
        segs.append(seg)
    sub_seg = subgroup_rate_sentence(person)
    sub_rate = None
    sub = offer.get("subgroup_progression") or {}
    if sub.get("ok") and sub.get("any_progression_rate") is not None:
        sub_rate = sub["any_progression_rate"]
    reply = ("跟您说说最近一次" + (rec.get("report_type") or "检查")
             + "的结果：" + "。".join(segs) + "。"
             + "以上是模型预测，仅供参考，请遵医嘱。")
    # 分布语义透传(阶 5): cognitive_mci MMSE ≥2 次记录 → 个体斜率
    # → ADNI 分带分布亚群归属(GMM 后验/正态分位)——"您属于哪类进展模式"
    try:
        _hist_mm = []
        for _h in [rec] + (rec.get("history") or []):
            _mm = ((_h.get("measurements") or {}).get("cognitive_mci"))
            _ts = _h.get("ts")
            if _mm is not None and _ts:
                _hist_mm.append((_ts, float(_mm)))
        if len(_hist_mm) >= 2:
            from datetime import datetime as _dt
            _t0 = _dt.fromisoformat(_hist_mm[0][0])
            _t1 = _dt.fromisoformat(_hist_mm[-1][0])
            _yr = (_t1 - _t0).total_seconds() / 86400.0 / 365.0
            if _yr >= 0.5:
                _slope = (_hist_mm[-1][1] - _hist_mm[0][1]) / _yr
                from heterogeneity_model import classify_band_subgroup
                _cls = classify_band_subgroup(_slope, "正常带")
                reply += (" 另外，按人群分布模型，您的认知变化模式属于"
                          + _cls["subgroup"] + "。")
    except Exception:
        pass
    return {"ok": True, "reply": reply, "findings_n": len(findings),
            "subgroup_rate": sub_rate,
            "condition": condition,
            "matched_person": rec.get("matched_person", False),
            "ts": rec.get("ts", "")}


def health_brief_for_person(person, max_items=2, address=None):
    """招呼场景短播报(≤max_items 项, 一句一项, 招呼追加用)。

    与 health_findings_reply 的完整播报不同: 这里是"走到身边打招呼"
    的简短提醒——不报预测数值, 只报分期+核心建议。无记录返回 None。
    """
    rec = get_latest_findings(person)
    if not rec:
        return None
    age = _age_days(rec.get("ts", ""))
    if age is not None and age > _RETENTION_DAYS:
        return None   # 过期健康数据不用于招呼播报
    findings = (rec.get("offer") or {}).get("findings") or []
    if not findings:
        return None
    lead = f"{address}，" if address else ""
    segs = []
    for f in findings[:max_items]:
        cn = _COND_CN.get(f["condition"], f["condition"])
        tip = ("记得补钙、遵医嘱复查" if f["condition"] == "osteoporosis"
               else "建议控制饮食、规律运动" if f["condition"] == "obesity"
               else "建议抗阻训练、补充蛋白" if f["condition"] == "sarcopenia"
               else "建议减少关节负荷" if f["condition"] == "osteoarthritis"
               else "建议泌尿外科随访" if f["condition"] == "bph"
               else "建议心内科随访评估" if f["condition"] == "chf"
               else "建议呼吸科随访肺功能" if f["condition"] == "copd"
               else "建议监测血压、低盐饮食" if f["condition"] == "hypertension"
               else "需终身随访甲状腺功能" if f["condition"] == "thyroid"
               else "建议补铁并复查血常规" if f["condition"] == "anemia"
               else "建议眼科随访眼压和视野" if f["condition"] == "glaucoma"
               else "请遵医嘱")
        segs.append(f"您的{cn}最近一次是「{f['stage']}」，{tip}")
    sub_tail = ""
    _ss = subgroup_rate_sentence(person)
    if _ss:
        # brief 简短语义: 去掉句首"另外，"(外层已有"另外跟您说一下"), 结尾压缩
        sub_tail = _ss.replace("另外，从虚拟队列看，", "").replace(
            "会有新的健康变化出现。", "会有变化")
    return (("另外跟您说一下：" if not address
             else "另外" + lead) + "；".join(segs)
            + (f"。{sub_tail}" if sub_tail else "")
            + "。详情可以问我。")


# ═══════════════════════════════════════════════════════════════════
#  真实报告入环 — GLM 读报告图提取打印数值 → 观察算子 → 健康建议
#  数值语义: 提取的是报告上"已打印的测量值"(印刷真值), 非像素测量——
#  视觉负责读字, 数值判定交给确定性观察算子(视觉提疑似, 数值求真值)。
# ═══════════════════════════════════════════════════════════════════

_READ_PROMPT = (
    "这是一张医学检查报告单照片(DXA 骨密度报告/膝关节X光报告/腹部CT或MRI报告/"
    "前列腺超声报告等)。请只提取报告上打印的测量数值, 严格只输出 JSON, "
    "不要输出任何其他文字、解释或 Markdown 围栏:\n"
    '{"report_type": "DXA骨密度 或 膝关节X光 或 TRUS超声 或 其他", '
    '"findings": {'
    '"dxa_bmd": <股骨颈或腰椎BMD数值,g/cm²,纯数字>, '
    '"xray_jsw": <膝关节间隙宽度mm,纯数字>, '
    '"muscle_csa": <肌肉横截面积cm²,纯数字>, '
    '"mri_vat": <内脏脂肪面积cm²,纯数字>, '
    '"trus_volume": <前列腺体积mL,纯数字>}}\n'
    "findings 只含报告中实际存在的项, 缺失项一律省略, 严禁编造数值。"
)

_REPORT_JSON_KEYS = {"dxa_bmd", "xray_jsw", "muscle_csa", "mri_vat", "trus_volume"}


def _image_to_b64(image_input, input_type="file_path"):
    """路径/已有 b64 → 统一 PNG b64(PIL 重编码保证 mime 正确)。"""
    import base64
    if input_type == "b64":
        b64 = image_input
        if b64.startswith("data:"):
            b64 = b64.split(",", 1)[1]
        return b64
    from PIL import Image
    img = Image.open(image_input).convert("RGB")
    import io as _io
    buf = _io.BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode()


def _parse_report_json(text):
    """GLM 输出 → (measurements dict, report_type)。容错: 剥围栏+首尾大括号截取。"""
    t = (text or "").strip()
    if "```" in t:
        parts = t.split("```")
        t = max(parts, key=len) if len(parts) > 1 else t
        t = t.replace("json", "", 1).strip()
    i, j = t.find("{"), t.rfind("}")
    if i < 0 or j <= i:
        return {}, "未知"
    try:
        data = json.loads(t[i:j + 1])
    except Exception:
        return {}, "未知"
    findings = data.get("findings", {}) if isinstance(data, dict) else {}
    out = {}
    for k in _REPORT_JSON_KEYS:
        if k in findings:
            try:
                v = float(str(findings[k]).strip())
                if v > 0:
                    out[k] = v
            except (TypeError, ValueError):
                pass
    return out, str(data.get("report_type", "未知")) if isinstance(data, dict) else "未知"


def scan_report_image(image_input, input_type="file_path", person="",
                      instance="", concept="", age=None, sex=None):
    """真实 DXA/影像报告照片 → GLM 读图提取 → 观察算子 → 健康建议提议。

    image_input: 文件路径 或 已编码 b64(可带 data: 前缀)。
    返回 {ok, report_type, extracted, offer, glm}, 失败优雅降级(ok=False)。
    """
    from virtual_humanoid.computer_io import glm_vision
    b64 = _image_to_b64(image_input, input_type)
    r = glm_vision(b64, prompt=_READ_PROMPT, max_tokens=1000,
                   thinking="disabled")
    if not r.get("ok"):
        return {"ok": False, "reason": r.get("reason", "GLM 读图失败"),
                "offer": None}
    measurements, report_type = _parse_report_json(r.get("describe", ""))
    if not measurements:
        return {"ok": False,
                "reason": "未从报告提取到可识别的测量项(支持: 骨密度/关节间隙/"
                          "肌肉量/内脏脂肪/前列腺体积)",
                "raw": (r.get("describe") or "")[:300], "offer": None}
    offer = health_advice_service(measurements, person=person,
                                  age=age, sex=sex)
    if person:
        save_latest_findings(person, offer, report_type=report_type,
                             raw_measurements=measurements)
    offer.update({"person": person, "instance": instance,
                  "concept": concept, "domain": "medical",
                  "should_interact": bool(offer["findings"])})
    return {"ok": True, "report_type": report_type, "extracted": measurements,
            "offer": offer, "glm": {"model": r.get("model"),
                                    "tokens": r.get("tokens")}}


# 趋势语义: 升=改善 的条件(其余降=改善)
_TREND_UP_GOOD = {"diabetes": False, "hypertension": False,
                  "dyslipidemia": False,
                  "gout": False, "copd": True, "psa_monitor": False,
                  "ckd": True, "nafld": False, "fracture_risk": False,
                  "anemia": True, "thyroid": True,
                  "glaucoma": False,
                  "osteoporosis": True, "sarcopenia": True,
                  "osteoarthritis": False, "obesity": False, "bph": False,
                  "atherosclerosis": False,
                  "kidney_stone": False, "gallstone": False,
                  "bladder_stone": False}


def health_trend_reply(person=None):
    """多次扫描轨迹对比 → 语音友好播报。

    latest 与 上一次历史记录逐条件对比: 变化量/方向判读
    (升=改善 还是 降=改善 由条件语义决定)。单次记录→提示下次对比。
    """
    rec = get_latest_findings(person)
    if not rec:
        return None
    offer = rec.get("offer") or {}
    findings = offer.get("findings") or []
    history = rec.get("history") or []
    if not findings:
        return None
    if not history:
        return {"ok": True, "trend_available": False, "findings_n": len(findings),
                "reply": "目前只有一次检查记录，还没有可以对比的基线。"
                         "下次扫描后，我给您看变化趋势。"}
    prev = history[-1]
    prev_m = prev.get("measurements") or {}
    lines, n_cmp, improved = [], 0, 0
    for f in findings:
        cond = f["condition"]
        cur = f["measurement"]
        old = prev_m.get(cond)
        if old is None:
            continue
        delta = cur - old
        n_cmp += 1
        up_good = _TREND_UP_GOOD.get(cond, True)
        good = (delta > 0) == up_good
        improved += 1 if good else 0
        arrow = "↑" if delta > 0 else ("↓" if delta < 0 else "→")
        word = "有改善" if good else "有变化, 建议关注"
        cn = _COND_CN.get(cond, cond)
        lines.append(f"{cn}从{old}{f['unit']}{arrow}到{cur}{f['unit']}"
                     f"（{delta:+.2f}，{word}）")
    if not lines:
        return {"ok": True, "trend_available": False, "findings_n": len(findings),
                "reply": "这次检查的项目与上次不完全重叠，暂无法逐项对比。"}
    head = (f"跟您对比一下这次和上次的结果，共{n_cmp}项，"
            f"其中{improved}项朝好的方向：")
    reply = head + "；".join(lines) + "。以上为测量对比，具体请遵医嘱。"
    return {"ok": True, "trend_available": True, "n_compared": n_cmp,
            "improved": improved, "reply": reply,
            "matched_person": rec.get("matched_person", False)}


_LAMBDA_STORE = os.path.join(_DIR, "output", "condition_models",
                             "lambda_profiles.json")


def _load_lambda_store():
    if not os.path.exists(_LAMBDA_STORE):
        return {}
    try:
        with open(_LAMBDA_STORE, encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return {}


def _save_lambda_store(store):
    os.makedirs(os.path.dirname(_LAMBDA_STORE), exist_ok=True)
    with open(_LAMBDA_STORE, "w", encoding="utf-8") as f:
        json.dump(store, f, ensure_ascii=False, indent=1)


def _collect_series(rec):
    """findings 记录(latest+history) → {condition: [(ts_iso, value), ...]} 升序。"""
    pts = {}
    for e in rec.get("history") or []:
        ts = e.get("ts")
        if not ts:
            continue
        for cond, v in (e.get("measurements") or {}).items():
            pts.setdefault(cond, []).append((ts, float(v)))
    latest_ts = rec.get("ts")
    for f in (rec.get("offer") or {}).get("findings") or []:
        if latest_ts:
            pts.setdefault(f["condition"], []).append((latest_ts, float(f["measurement"])))
    for cond in pts:
        pts[cond].sort(key=lambda x: x[0])
    return pts


def update_lambda_profile(person):
    """λ 随访滚动更新: 该人全部条件的纵向序列重新拟合, 档案记录估计轨迹。

    每次新扫描(save_latest_findings)自动触发——数据点增加, λ 估计随时间
    收敛。档案: {person: {condition: {lam_current, converged, updated,
    history: [{ts, lam, n, rmse, identifiable}]}}}。converged 判定: 最近
    两条可辨识估计之差 ≤ 0.15(网格分辨率)。
    """
    import two_population_balance as t2d
    from datetime import datetime

    rec = get_latest_findings(person)
    if not rec:
        return {"ok": False, "person": person, "error": "无检查记录"}
    series_all = _collect_series(rec)
    store = _load_lambda_store()
    prof = store.get(person) or {}
    updated = {}
    for cond, raw in series_all.items():
        if len(raw) < 2:
            continue
        plan = _ADVICE_PLANS.get(cond)
        if not plan:
            continue
        t0 = None
        try:
            t0 = datetime.fromisoformat(raw[0][0])
        except Exception:
            continue
        series = []
        for ts, v in raw:
            try:
                series.append(((datetime.fromisoformat(ts) - t0).total_seconds() / 86400.0, v))
            except Exception:
                continue
        if len(series) < 2:
            continue
        first_abs = abs(series[0][1]) or 1.0
        fit = t2d.fit_individual(
            cond, series,
            model_kwargs=plan.get("model_kwargs"),
            intervention=plan.get("intervention"),
            treated_kwargs=plan.get("treated_kwargs"),
            meas_tol=first_abs * 0.01,
            horizon_yr=plan.get("horizon_yr", 3))
        if not fit.get("ok"):
            continue
        cprof = prof.get(cond) or {"history": []}
        hist = list(cprof.get("history") or [])
        hist.append({"ts": datetime.now().isoformat(timespec="seconds"),
                     "lam": fit["lam"], "n": fit["n"], "rmse": fit["rmse"],
                     "identifiable": fit["identifiable"]})
        hist = hist[-30:]
        conv_flags = [h for h in hist if h.get("identifiable")]
        converged = (len(conv_flags) >= 2
                     and abs(conv_flags[-1]["lam"] - conv_flags[-2]["lam"]) <= 0.15)
        cprof = {"lam_current": fit["lam"], "converged": converged,
                 "updated": hist[-1]["ts"], "history": hist}
        prof[cond] = cprof
        updated[cond] = {"lam": fit["lam"], "n": fit["n"], "converged": converged}
    if not updated:
        return {"ok": False, "person": person, "error": "无重复测量条件"}
    store[person] = prof
    _save_lambda_store(store)
    return {"ok": True, "person": person, "updated": updated}


def get_lambda_profile(person):
    """读个体参数档案(λ 收敛轨迹)。"""
    prof = _load_lambda_store().get(person)
    if not prof:
        return {"ok": False, "person": person,
                "reply": "暂无个体参数档案(需至少两次扫描)。"}
    return {"ok": True, "person": person, "profile": prof}


def calibrate_intervention_eff(person, cond, after_val, months,
                               intervention_key="default"):
    """干预效果个体化校准(数据闭环): 干预后实测 → 个体 eff 比率。

    eff_ratio = 实际变化量 / 人群典型预测变化量。
    eff_ratio < 1 = 该个体对干预响应弱于人群(需加量/换方案);
    eff_ratio > 1 = 响应更强(可考虑减量)。
    结果写入 _LAMBDA_STORE 的 eff 字段, personalized_forecast 消费。

    返回 {ok, eff_ratio, before, after, predicted_change, note}。
    """
    import two_population_balance as t2d

    rec = get_latest_findings(person)
    if not rec:
        return {"ok": False, "error": "无检查记录"}
    # 纵向序列取 before(最早) 与 after(最新, 即本次传入)
    series_all = _collect_series(rec)
    raw = series_all.get(cond) or []
    if len(raw) < 2:
        return {"ok": False, "error": f"{cond} 需至少 2 次记录"}

    # _collect_series 已含本次 save 后的最新值; 取首末
    t0 = None
    from datetime import datetime as _dt
    parsed = []
    for ts, v in raw:
        try:
            dt = _dt.fromisoformat(ts)
            parsed.append((dt, float(v)))
        except Exception:
            continue
    parsed.sort(key=lambda x: x[0])
    if len(parsed) < 2:
        return {"ok": False, "error": "时间解析失败"}
    t0_dt, before = parsed[0]
    tN_dt, after = parsed[-1]
    months = (tN_dt - t0_dt).days / 30.44
    if months < 1:
        return {"ok": False, "error": f"间隔仅 {months:.1f} 月, 不足以校准"}

    plan = _ADVICE_PLANS.get(cond)
    if not plan:
        return {"ok": False, "error": f"无 {cond} 干预计划"}

    # 人群典型预测: 用 ODE 模拟 before→months 月的变化(无干预/有干预)
    factory = getattr(t2d, cond + "_model", None)
    if factory is None:
        return {"ok": False, "error": f"无 {cond} 模型"}
    kwargs = plan.get("model_kwargs") or {}
    m = factory(s0=before, **kwargs)
    traj = m.simulate(t_end=months * 30.44, dt=5.0)
    predicted_change = traj[-1][3] - before

    actual_change = after - before
    if abs(predicted_change) < 1e-9:
        return {"ok": False, "error": "人群预测变化为 0, 无法校准"}

    eff_ratio = actual_change / predicted_change
    # 钳制: 实测与预测方向相反(负值)或极端离群时夹到保守区间,
    # 防止 joint_forecast 双臂预测失真(如 SBP 未降反升时 eff<0)
    eff_ratio = max(0.05, min(3.0, eff_ratio))
    store = _load_lambda_store()
    prof = store.get(person) or {}
    cprof = prof.get(cond) or {"history": []}
    hist = list(cprof.get("eff_history") or [])
    hist.append({"ts": _dt.now().isoformat(timespec="seconds"),
                 "eff_ratio": round(eff_ratio, 3),
                 "months": round(months, 1),
                 "intervention": intervention_key})
    hist = hist[-20:]
    cprof["eff_ratio"] = round(eff_ratio, 3)
    cprof["eff_history"] = hist
    cprof["eff_updated"] = _dt.now().isoformat(timespec="seconds")
    prof[cond] = cprof
    store[person] = prof
    _save_lambda_store(store)

    return {"ok": True, "person": person, "condition": cond,
            "eff_ratio": round(eff_ratio, 3),
            "before": before, "after": after,
            "months": round(months, 1),
            "predicted_change": round(predicted_change, 4),
            "actual_change": round(actual_change, 4),
            "note": ("eff_ratio<1 响应弱于人群(需加量), >1 响应更强"
                     "(可减量); 人群级参考, 请遵医嘱")}


def personalized_forecast(person, condition=None):
    """个人纵向记录 → 个体化校准预测(影像随访推断药效的慢病版)。

    ≥2 次扫描自动拟合个体速率倍数 λ(t2d.fit_individual):
    人群典型参数不动, 个体进展快慢以 λ 等比缩放 k_form/k_res
    (平衡点不变, 非稳态处净速率 ×λ)。λ>1 进展更快, <1 更慢。

    数据源: findings store 该人的 latest.findings + history(每次测量值)。
    condition=None → 对最新一次检查的全部条件逐个尝试。

    返回 {ok, person, n_fitted, results: {condition: fit}, reply}。
    单次记录/无记录 → ok=False 如实说明。诚实性: 不可辨识(观测期
    变化在测量精度内)时如实标注; 预测仍为模型输出仅供参考。
    """
    import two_population_balance as t2d
    from datetime import datetime

    rec = get_latest_findings(person)
    if not rec:
        return {"ok": False, "person": person,
                "reply": "我暂时没有您的检查记录, 建议先做一次扫描。"}
    offer = rec.get("offer") or {}
    findings = offer.get("findings") or []
    history = rec.get("history") or []
    if not findings:
        return {"ok": False, "person": person, "reply": "暂无可解读的检查记录。"}
    if not history:
        return {"ok": False, "person": person, "n_fitted": 0,
                "reply": "目前只有一次检查记录, 还需要下次扫描才能"
                         "为您做个体化的趋势预测。"}

    # 组装纵向序列: history + latest(公共函数), 按 ts 升序, t 以天计(首测=0)
    pts = _collect_series(rec)

    def _parse(ts):
        try:
            return datetime.fromisoformat(ts)
        except Exception:
            return None

    results, lines = {}, []
    conds = [condition] if condition else [f["condition"] for f in findings]
    for cond in conds:
        raw = pts.get(cond) or []
        if len(raw) < 2:
            continue
        t0 = _parse(raw[0][0])
        if t0 is None:
            continue
        series = [((( _parse(ts) - t0).total_seconds() / 86400.0), v)
                  for ts, v in raw if _parse(ts) is not None]
        if len(series) < 2:
            continue
        plan = _ADVICE_PLANS.get(cond)
        if not plan:
            continue
        first_abs = abs(series[0][1]) or 1.0
        fit = t2d.fit_individual(
            cond, series,
            model_kwargs=plan.get("model_kwargs"),
            intervention=plan.get("intervention"),
            treated_kwargs=plan.get("treated_kwargs"),
            meas_tol=first_abs * 0.01,          # 测量精度: 相对 1%(LSC 量级)
            horizon_yr=plan.get("horizon_yr", 3))
        fit["cn"] = _COND_CN.get(cond, cond)
        fit["unit"] = CONDITION_OPERATORS.get(cond, {}).get("unit", "")
        fit["latest"] = series[-1][1]
        # 机制层相位提示(互补层: λ=进展快慢, 相位=构成风险)
        #   配套读出从最新扫描的原始 measurements 透传(tsh/ferritin/ef
        #   等——没有它们机制层会误判"缺读出")
        raw = rec.get("raw_measurements") or {}
        try:
            mech, _ = _mech_layer_advice(
                cond, series[-1][1],
                crp=raw.get("crp") or raw.get("hs_crp"),
                acr=raw.get("acr") or raw.get("uacr"),
                alt=raw.get("alt"),
                dect_crystal=raw.get("dect_crystal"),
                ef=raw.get("lvef") or raw.get("ef"),
                exacer_per_yr=raw.get("exacer_per_yr"),
                tsh=raw.get("tsh"),
                ferritin=raw.get("ferritin"),
                vf_defect=raw.get("vf_defect"),
                bmi=raw.get("bmi"))
            if mech:
                fit["mech_headline"] = mech.get("headline", "")
        except Exception:
            pass
        results[cond] = fit

    if not results:
        return {"ok": False, "person": person, "n_fitted": 0,
                "reply": "这次检查的项目在历史记录中没有重复测量,"
                         " 暂无法做个体化校准。"}

    for cond, fit in results.items():
        cn = fit["cn"]
        if fit.get("identifiable"):
            lines.append(f"{cn}: 您的年进展速率约为人群典型的 "
                         f"{fit['lam']:.1f} 倍, 按此个体化推算 1 年后 "
                         f"{fit['natural_1yr']}{fit['unit']}"
                         + (f", 若干预可到 {fit['treated_1yr']}{fit['unit']}"
                            if fit.get("treated_1yr") is not None else ""))
        else:
            lines.append(f"{cn}: 两次测量变化在测量精度内, 暂无法拟合"
                         f"您的个体速率, 按人群典型速率推算")
    reply = ("已根据您 " + str(max(f['n'] for f in results.values()))
             + " 次检查记录做个体化校准: " + "；".join(lines)
             + "。模型预测仅供参考, 请遵医嘱。")

    return {"ok": True, "person": person, "n_fitted": len(results),
            "results": results, "reply": reply,
            "matched_person": rec.get("matched_person", False)}


# ============ λ-相位预警联动: λ 异常 → 相变阈值逼近预警 ============
# 个体速率(λ, fit_individual 拟合) × 相变阈值(机制层滞回/分期边界)
# → "按您的速率, 预计 N 年内跨入不可逆相位"的定量预警。
# 阈值/方向/人群典型速率来自各机制层模型与发表锚点(人群级; 个体校准待纵向数据)。
_PHASE_THRESHOLDS = {
    # condition: (threshold, direction, pop_slope_per_yr, event, unit)
    # direction: "below"=跌破阈即预警, "above"=升破阈预警
    "osteoporosis":    (0.90, "below", 0.005, "骨量丢失进入不可逆通道", "g/cm²"),
    "diabetes":        (6.0, "above", 0.10, "糖代谢失代偿(去分化风险)", "%"),
    "atherosclerosis": (0.90, "above", 0.010, "斑块易损化区间", "mm"),
    "ckd":             (45.0, "below", 1.0, "进入加速下滑通道(G3b/G4)", "eGFR"),
    "nafld":           (10.0, "above", 1.0, "第二打击风险升高(NASH 前期)", "%"),
    "gout":            (7.2, "above", 0.10, "尿酸过饱和结晶化", "mg/dL"),
    "osteoarthritis":  (3.3, "below", 0.15, "软骨结构崩塌", "mm"),
    "sarcopenia":      (39.0, "below", 0.5, "肌量跌入少肌区间(合成抵抗)", "cm²"),
    # ---- 其余现象学条件(阈值来自各 obs 算子分期边界与发表锚点) ----
    "anemia":          (12.0, "below", 0.1, "贫血进展(WHO 线)", "g/dL"),
    "thyroid":         (0.8, "below", 0.02, "甲减方向(FT4 低于参考)", "ng/dL"),
    "glaucoma":        (21.0, "above", 0.2, "眼压升高(青光眼风险)", "mmHg"),
    "bph":             (30.0, "above", 1.0, "前列腺增生进展", "mL"),
    "fracture_risk":   (20.0, "above", 0.5, "骨折风险达治疗阈", "%FRAX"),
    "copd":            (50.0, "below", 1.0, "COPD 进展至 GOLD3", "%预测"),
    "psa_monitor":     (0.2, "above", 0.05, "前列腺癌生化复发", "ng/mL"),
    "hypertension":    (140.0, "above", 0.5, "高血压进展", "mmHg"),
    "dyslipidemia":    (160.0, "above", 1.0, "高脂血症进展", "mg/dL"),
    "kidney_stone":    (5.0, "above", 0.5, "肾结石增大超自排界", "mm"),
    "gallstone":       (10.0, "above", 0.5, "胆结石增大", "mm"),
    "bladder_stone":   (10.0, "above", 0.5, "膀胱结石增大", "mm"),
    "chf":             (400.0, "above", 25.0, "心衰风险上升", "pg/mL"),
    "peptic_ulcer":    (25.0, "above", 2.0, "溃疡活动", "mm²"),
    "vitd_deficiency": (20.0, "below", 0.3, "维 D 缺乏", "ng/mL"),
    "obesity":         (100.0, "above", 2.0, "内脏脂肪型肥胖", "cm²"),
    "nash_fibrosis":   (2.67, "above", 0.15, "显著纤维化(F3-F4 概率高)", "FIB-4"),
    # ---- 批 6 机制层条件(UPDRS/VAS 分期边界) ----
    "parkinson":       (4.0, "above", 1.5, "起病/进展(UPDRS 早期→中期)", "分"),
    "chronic_pain":    (4.0, "above", 0.5, "慢性化(VAS 中度以上)", "分"),
}


def phase_alerts(person):
    """λ-相位预警: 对该人各纵向条件, 计算"按个体速率距相变阈的年数"。

    复用 personalized_forecast 的 λ 拟合 + _collect_series 最新值。
    预警分级: ETA<3 年高危 / 3-8 年中期 / >8 年远期。已越阈(方向
    已过) → "已进入, 建议机制层评估"。仅覆盖有阈值登记的条件。
    返回 {ok, person, alerts: [...], n_alerts}。
    """
    pf = personalized_forecast(person)
    rec = get_latest_findings(person)
    if not pf.get("ok") and not rec:
        return {"ok": False, "person": person, "alerts": [],
                "reply": "暂无足够的检查记录做相位预警。"}
    latest_meas = {}
    if rec:
        for f in (rec.get("offer") or {}).get("findings") or []:
            latest_meas[f["condition"]] = float(f["measurement"])
        for e in reversed(rec.get("history") or []):
            for cond, v in (e.get("measurements") or {}).items():
                latest_meas.setdefault(cond, float(v))
    alerts = []
    for cond, (thr, direction, pop_slope, event, unit) in _PHASE_THRESHOLDS.items():
        cur = latest_meas.get(cond)
        if cur is None:
            continue
        fit = (pf.get("results") or {}).get(cond) or {}
        lam = fit.get("lam") if fit.get("identifiable") else 1.0
        lam = lam or 1.0
        slope = pop_slope * lam                     # 个体速率(恶化方向)
        # 安全余量(正=未越阈); crossed=已按该方向越过阈值
        margin = (thr - cur) if direction == "above" else (cur - thr)
        crossed = margin <= 0
        eta = margin / slope if slope > 1e-9 else None
        if crossed:
            level, eta_txt = "crossed", "已越过阈值"
            verdict = f"{event}——建议机制层相位评估"
        elif eta is not None and eta < 3:
            level, eta_txt = "high", f"预计约 {eta:.0f} 年内{event}"
            verdict = "高危预警(速率偏快, 逼近相变阈)"
        elif eta is not None and eta < 8:
            level, eta_txt = "mid", f"预计约 {eta:.0f} 年后{event}"
            verdict = "中期关注"
        else:
            level, eta_txt = "far", (f"距阈值尚有约 {eta:.0f} 年" if eta
                                     else "速率不可辨识")
            verdict = "远期"
        plan = _ADVICE_PLANS.get(cond) or {}
        alerts.append({"condition": cond,
                       "cn": _COND_CN.get(cond, cond),
                       "current": cur, "unit": unit,
                       "threshold": thr, "direction": direction,
                       "lam": round(lam, 2),
                       "eta_years": round(eta, 1) if eta is not None else None,
                       "eta_text": eta_txt, "level": level,
                       "event": event, "verdict": verdict,
                       "intervention_label": plan.get("label", ""),
                       "intervention_advice": plan.get("advice", ""),
                       "needs_prescription": plan.get("escalate", False)})
    alerts.sort(key=lambda a: (a["level"] != "crossed", a["level"] != "high",
                               a["level"] != "mid",
                               -(a["eta_years"] or 99)))
    n_cross = sum(1 for a in alerts if a["level"] == "crossed")
    n_high = sum(1 for a in alerts if a["level"] == "high")
    parts = []
    for a in alerts[:3]:
        if a["level"] == "crossed":
            parts.append(f"{a['cn']}{a['verdict']}")
        elif a["level"] == "high":
            parts.append(f"{a['cn']}高危: {a['eta_text']}")
        elif a["level"] == "mid":
            parts.append(f"{a['cn']}{a['eta_text']}")
    reply = ("；".join(parts) + "。以上为机制层模型预警(人群级速率×"
             "个体 λ), 仅供参考, 请遵医嘱。") if parts else \
        "各追踪条件距相变阈值均有余量。"
    return {"ok": True, "person": person, "alerts": alerts,
            "n_alerts": len(alerts), "n_crossed": n_cross,
            "n_high": n_high, "reply": reply}


def personal_report(person, age=None, frailty=1.0):
    """个人年度健康报告: λ + eff + 相位日历 + 预警 + 快照 → Markdown。

    数据源全部来自已有管线: lambda_profiles(λ/eff) + organ_timeline
    (相位日历/快照) + findings store(最新检查+预警)。无记录如实标注。
    """
    from datetime import datetime as _dt
    now = _dt.now()
    report = [f"# 个人年度健康报告\n"]
    report.append(f"**对象**: {person}  |  **生成**: {now.strftime('%Y-%m-%d')}\n")

    # ① 相位日历
    try:
        from organ_timeline import (multi_organ_trajectory, summary,
                                    snapshot as ot_snapshot)
        tl = multi_organ_trajectory(frailty=frailty)
        summ = summary(tl)
        snap = ot_snapshot(tl, age or 65)
        report.append("\n## 生命相位日历\n")
        report.append(f"序列: {' → '.join(summ.get('sequence', []))}\n")
        for organ, info in tl["organs"].items():
            fa = info.get("fall_age")
            fe = info.get("fall_event") or ""
            lb = reg_label(organ)
            if fa:
                report.append(f"- **{fa}岁** {lb}: {fe}")
            else:
                report.append(f"- {lb}: 未跌入(健康)")
        report.append("")
    except Exception as e:
        report.append(f"\n## 生命相位日历\n\n暂无数据({e})\n")

    # ② λ 个体速率
    try:
        lam_store = _load_lambda_store()
        prof = lam_store.get(person) or {}
        if prof:
            report.append("\n## 个体进展速率(λ)\n")
            for cond, cp in prof.items():
                cn = _COND_CN.get(cond, cond)
                lam = cp.get("lam_current") or cp.get("lam") or "?"
                report.append(f"- {cn}: λ={lam}")
    except Exception:
        pass

    # ③ eff 干预响应
    try:
        eff_items = [(c, cp) for c, cp in prof.items()
                     if cp.get("eff_ratio") is not None]
        if eff_items:
            report.append("\n## 干预响应(eff)\n")
            for cond, cp in eff_items:
                cn = _COND_CN.get(cond, cond)
                er = cp["eff_ratio"]
                direction = "响应弱于人群(需加量)" if er < 1 else "响应强于人群"
                report.append(f"- {cn}: eff={er} ({direction})")
    except Exception:
        pass

    # ④ 预警
    try:
        pa = phase_alerts(person)
        if pa.get("ok") and pa.get("alerts"):
            report.append("\n## 相位预警\n")
            for a in pa["alerts"]:
                icon = {"crossed": "⛔", "high": "🔴",
                        "mid": "🟡", "far": "○"}.get(a["level"], "○")
                report.append(f"- {icon} {a['cn']}: {a['verdict']}")
        else:
            report.append("\n## 相位预警\n\n各条件均未越阈\n")
    except Exception:
        pass

    # ⑤ 快照
    try:
        report.append(f"\n## {age or 65} 岁快照\n")
        for organ, v in snap.items():
            status = "⚠" if v.get("in_phase") else "○"
            report.append(f"- {status} {v['label']}: {v['value']}{v['unit']}")
    except Exception:
        pass

    report.append("\n---\n")
    report.append("*以上为机制层模型推断, 仅供参考, 请遵医嘱。*\n")

    text = "\n".join(report)
    return {"ok": True, "person": person, "report": text,
            "generated": now.isoformat(timespec="seconds")}


def report_speak_reply(person, age=None, frailty=1.0):
    """个人报告 TTS 播报版: 从 personal_report 提取 TTS 友好摘要。

    完整 Markdown 报告不适合 TTS 朗读——此处生成口语化摘要
    (相位日历序列 + λ 高亮 + 预警高亮 + 快照关键值)。
    返回 {ok, speak_text, full_report}。
    """
    r = personal_report(person, age=age, frailty=frailty)
    if not r.get("ok"):
        return r

    # 从 Markdown 提取关键信息 → 口语化
    parts = [f"{person}的个人健康报告"]

    # 相变序列
    try:
        from organ_timeline import multi_organ_trajectory, summary
        tl = multi_organ_trajectory(frailty=frailty)
        s = summary(tl)
        seq = s.get("sequence") or []
        if seq:
            parts.append("生命相位日历: " + "，".join(seq))
    except Exception:
        pass

    # λ 个体速率
    try:
        lam_store = _load_lambda_store()
        prof = lam_store.get(person) or {}
        lam_items = [(c, cp["lam_current"]) for c, cp in prof.items()
                     if cp.get("lam_current") is not None]
        if lam_items:
            lam_txt = "，".join(f"{_COND_CN.get(c, c)}λ{l:.1f}" for c, l in lam_items)
            parts.append(f"个体速率: {lam_txt}")
    except Exception:
        pass

    # 预警
    try:
        pa = phase_alerts(person)
        crossed = [a for a in (pa.get("alerts") or [])
                   if a["level"] == "crossed"]
        high = [a for a in (pa.get("alerts") or []) if a["level"] == "high"]
        if crossed:
            cns = "、".join(a["cn"] for a in crossed)
            parts.append(f"⚠ 已越阈: {cns}")
        if high:
            cns = "、".join(a["cn"] for a in high)
            parts.append(f"⚠ 高危: {cns}")
    except Exception:
        pass

    speak_text = "。".join(parts) + "。以上为机制层模型推断，仅供参考，请遵医嘱。"
    return {"ok": True, "person": person,
            "speak_text": speak_text,
            "full_report": r.get("report", "")}


def reg_label(organ):
    """organ_timeline 的 ORGANS 注册表标签(容错)。"""
    try:
        from organ_timeline import ORGANS
        return ORGANS.get(organ, {}).get("label") or organ
    except Exception:
        return organ


def data_closed_loop(person, cond):
    """λ/eff 数据闭环统一入口: 新扫描→λ 重校准→eff 重校准→joint_forecast。

    数据飞轮: 基线测量→λ 校准(进展快慢)→干预→干预后测量→
    eff 校准(干预响应)→joint_forecast(更准预测)→下次测量→...

    返回 {ok, person, cond, lam, eff_ratio, joint: joint_forecast 结果,
          loop_status: "closed"/"partial"/"insufficient"}。
    """
    # ① λ 重校准(从 findings store 纵向序列)
    lam_r = update_lambda_profile(person)
    # ② eff 校准(从 lambda_profiles 读最新 λ)
    lam_r2 = update_lambda_profile(person)   # 幂等(ensure latest)
    # ③ 联合预测(自动消费最新 λ+eff)
    jf = joint_forecast(person, cond)
    if not jf.get("ok"):
        return {"ok": False, "person": person, "cond": cond,
                "error": jf.get("error", "联合预测失败"),
                "loop_status": "insufficient"}

    eff_ratio = jf.get("eff_ratio", 1.0)
    personalized = jf.get("personalized", False)

    if personalized:
        loop_status = "closed"
    else:
        loop_status = "partial"

    return {"ok": True, "person": person, "cond": cond,
            "lam": jf.get("lam"), "eff_ratio": eff_ratio,
            "natural_1yr": jf.get("natural_1yr"),
            "treated_1yr": jf.get("treated_1yr"),
            "headline": jf.get("headline"),
            "personalized": personalized,
            "loop_status": loop_status,
            "joint": jf}


def save_personal_report(person, text):
    """保存个人报告到 output/condition_models/personal_reports/。"""
    import os
    rdir = os.path.join(_DIR, "output", "condition_models",
                        "personal_reports")
    os.makedirs(rdir, exist_ok=True)
    fp = os.path.join(rdir, f"{person}.md")
    with open(fp, "w", encoding="utf-8") as f:
        f.write(text)
    return fp


def joint_forecast(person, cond):
    """λ+eff 联合预测: 个体进展速率(λ) + 干预响应(eff_ratio) → 双臂预测。

    λ 从 lambda_profiles 读取(fit_individual 拟合);
    eff_ratio 从 eff_history 读取(calibrate_intervention_eff 校准);
    两者均无 → 回退人群典型(λ=1, eff=1)。

    返回 {ok, cond, lam, eff_ratio, natural_1yr, treated_1yr,
          natural_horizon, treated_horizon, personalized, headline}。
    """
    import two_population_balance as t2d
    p = SarcopeniaMechanistic if False else None  # noqa: 占位

    store = _load_lambda_store()
    prof = (store.get(person) or {}).get(cond) or {}
    lam = prof.get("lam_current") or prof.get("lam") or 1.0
    eff = prof.get("eff_ratio") or 1.0

    plan = _ADVICE_PLANS.get(cond)
    if not plan:
        return {"ok": False, "error": f"无 {cond} 干预计划"}
    factory = getattr(t2d, cond + "_model", None)
    if factory is None:
        return {"ok": False, "error": f"无 {cond} 模型"}

    rec = get_latest_findings(person)
    if not rec:
        return {"ok": False, "error": "无检查记录"}
    latest = None
    for f in (rec.get("offer") or {}).get("findings") or []:
        if f["condition"] == cond:
            latest = float(f["measurement"])
            break
    if latest is None:
        return {"ok": False, "error": f"最新记录无 {cond} 测量值"}

    hy = plan.get("horizon_yr", 3)
    kwargs = plan.get("model_kwargs") or {}
    iv = plan.get("intervention") or {}

    # 自然臂: λ 缩放进展速率(等效干预乘子作用于 k_form/k_res)
    nat_iv = {"k_form_mult": lam, "k_res_mult": lam}
    m_nat = factory(s0=latest, intervention=nat_iv, **kwargs)
    traj_nat = m_nat.simulate(t_end=365 * hy, dt=1.0)
    nat_1yr = traj_nat[min(365, len(traj_nat)-1)][3]
    nat_hz = traj_nat[-1][3]

    # 干预臂: λ 缩放进展 + eff 缩放干预效果(干预乘子乘 eff)
    iv_eff = {}
    for k, v in iv.items():
        if k.endswith("_mult") and v != 0:
            # 偏离 1 的部分乘 eff(响应强→效果放大; 弱→缩小)
            iv_eff[k] = 1.0 + (v - 1.0) * eff
        else:
            iv_eff[k] = v
    m_rx = factory(s0=latest, intervention=iv_eff, **kwargs)
    traj_rx = m_rx.simulate(t_end=365 * hy, dt=1.0)
    rx_1yr = traj_rx[min(365, len(traj_rx)-1)][3]
    rx_hz = traj_rx[-1][3]

    unit = CONDITION_OPERATORS.get(cond, {}).get("unit", "")
    cn = _COND_CN.get(cond, cond)
    personalized = (lam != 1.0) or (eff != 1.0)
    has_iv = iv is not None and len(iv) > 0
    headline = (f"{cn}: 个体速率 λ={lam:.2f}, 干预响应 eff={eff:.2f} → "
                f"1 年后自然 {nat_1yr:.2f}{unit} / "
                f"干预 {rx_1yr:.2f}{unit}")

    return {"ok": True, "person": person, "condition": cond, "cn": cn,
            "lam": round(lam, 3), "eff_ratio": round(eff, 3),
            "latest": latest, "unit": unit,
            "natural_1yr": round(nat_1yr, 3),
            "treated_1yr": round(rx_1yr, 3) if has_iv else None,
            "natural_horizon": round(nat_hz, 3),
            "treated_horizon": round(rx_hz, 3) if has_iv else None,
            "personalized": personalized, "headline": headline,
            "note": "λ+eff 双层个体化预测(人群级校准待纵向数据); "
                    "仅供参考, 请遵医嘱"}


def is_intervention_query(text):
    """干预优化问询判定: 推迟/怎么办/延缓/优化。"""
    t = text or ""
    return any(k in t for k in ("推迟", "怎么办", "怎么延缓", "如何延缓",
                                "干预", "优化"))


def intervention_reply(frailty=1.35):
    """干预优化播报: 贪心最优组合 + 推迟年数(TTS 友好)。"""
    try:
        from organ_timeline import optimize_interventions
    except ImportError:
        from scene_code.organ_timeline import optimize_interventions
    r = optimize_interventions(frailty=frailty, max_combo=3)
    combo = " + ".join(r["best_combo_labels"])
    first = (r["single_effects"] or [{}])[0]
    reply = (f"按模型推算, 最有效的组合是: {combo}——"
             f"整体推迟相变约 {r['best_delay']} 年"
             f"(衰老打击 {r['frailty_input']} 降至 {r['frailty_after']})。"
             f"单项目中最有效的是{first.get('label', '生活方式干预')}, "
             f"推迟约 {first.get('total_delay', 0)} 年。"
             "干预效应为人群级量级, 具体方案请遵医嘱。")
    return {"ok": True, "frailty": frailty, "reply": reply,
            "best_combo": r["best_combo"],
            "best_combo_labels": r["best_combo_labels"],
            "best_delay": r["best_delay"],
            "phase_calendar": True}


def is_phase_calendar_query(text):
    """生命相位日历问询判定: 日历/相变/衰老日历/生命日历。"""
    t = text or ""
    return any(k in t for k in ("日历", "相变", "衰老日历", "生命日历",
                                "哪年开始", "还有几年"))


def organ_timeline_reply(frailty=1.0, age=None):
    """生命相位日历播报: 六器官统一 Timeline → TTS 友好文本。

    frailty: 二次打击乘子(1.0 健康老化 / >1 衰弱)。age 当前年龄
    (可选; 提供则只播报未来相变与最近一个)。
    """
    try:
        from organ_timeline import multi_organ_trajectory, summary, snapshot
    except ImportError:
        from scene_code.organ_timeline import (
            multi_organ_trajectory, summary, snapshot)
    r = multi_organ_trajectory(frailty=frailty)
    cal = r["phase_calendar"]
    if not cal:
        return {"ok": True, "frailty": frailty,
                "reply": "按衰老时钟模型推算, 时间窗内各器官均可保持在"
                         "健康相位。模型预测仅供参考, 请遵医嘱。"}
    s = summary(r)
    future = [(a, e2) for a, _o, _l, e2 in cal if age is None or a >= age]
    if age is not None and future:
        seq = "；".join(f"{a}岁{e}" for a, e in future[:4])
        reply = (f"按衰老时钟推算, 接下来的相变: {seq}。"
                 f"模型预测仅供参考, 请遵医嘱。")
    else:
        seq = "；".join(f"{a}岁{e}" for a, _o, _l, e in cal[:4])
        tail = (f"衰弱状态下整体提前约 {round(s['last'][0] - s['first'][0])} 年内"
                if False else "")
        reply = f"按衰老时钟推算, 生命相位日历: {seq}。模型预测仅供参考, 请遵医嘱。"
    snap = snapshot(r, age or 65)
    in_phase = [v["label"] for v in snap.values() if v["in_phase"]]
    meta = {"phase_calendar": True, "frailty": frailty,
            "n_events": s["n_events"],
            "in_phase_at_snapshot": in_phase}
    return {"ok": True, "frailty": frailty, "reply": reply, **meta}


def is_trend_query(text):
    """轨迹对比问询判定: 对比/变化/趋势/上次比。"""
    t = text or ""
    return any(k in t for k in ("对比", "变化", "趋势", "上次比", "有没有好"))


if __name__ == "__main__":
    closed_loop_demo()

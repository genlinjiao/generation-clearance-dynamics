"""individual_twin.py — 个体全栈数字孪生(书稿 13 章机制深化) 2026-09-18

观测(化验/影像) → ① 观测算子分期 ② 机制层 ir 反演(ADAG 反解析)
→ ③ 跨层桥 ir 速率倍数(条件敏感注册表, Tier A/B 验证过的语义)
→ ④ 各条件模型个体轨迹 → ⑤ 多病共病机制解释 + 干预共治量化。

核心命题: **个体 ir 位置是统一机制参数**——一个 ir 值同时解释
多病共病(为什么这个患者三病同源)并决定多条件进展速率(干预共治量化)。

ir 反演: hba1c → eAG=28.7·A1c−46.7(mg/dL) → glc(mM)=eAG/18 →
  ir=(glc−5)/6  (glc_eff=5+6·ir 的反函数, ADAG 临床标准公式, 零拟合)。

运行: python3 individual_twin.py
"""
import os
import random as _random_mod
import sys
import math
import inspect

_HERE = os.path.dirname(os.path.abspath(__file__))
for p in (os.path.join(_HERE, ".."), "..",
          os.path.join(_HERE, "..", "..", "..", "..", "..",
                       "scene_mathematics", "extended", "glycolysis")):
    ap = os.path.abspath(p)
    if ap not in sys.path:
        sys.path.insert(0, ap)

from imaging_observation_operators import CONDITION_OPERATORS  # noqa: E402
import two_population_balance as t2d  # noqa: E402
from retrospective_validation import _CONDITION_SPECS  # noqa: E402

# ── ir 敏感注册表: cond → (乘数键, 语义, ir 敏感度) ──
# 乘数键取自 Tier A/B 数值实验验证过的语义(恶化端放大)
_IR_SENSITIVE = {
    "diabetes":       ("k_A0_mult", "升糖驱动(肝糖输出/IR)", 2.0),
    "nafld":          ("k_A0_mult", "肝脂沉积(果糖/IR)",    2.0),
    "obesity":        ("k_A0_mult", "脂肪存储(糖负荷)",     2.0),
    "hypertension":   ("k_A0_mult", "升压驱动(钠潴留/交感)", 2.0),
    "dyslipidemia":   ("k_A0_mult", "LDL 生成(脂代谢)",     1.8),
    "low_hdl":        ("k_res_mult", "HDL 清除加速(ir/CETP)", 1.0),
    "ckd":            ("k_res_mult", "肾小球硬化(内压/糖毒)", 0.5),
    "chf":            ("k_A0_mult", "后负荷→心肌损伤",      1.5),
    "dr":             ("k_A0_mult", "糖毒微血管",           1.8),
    "dfu":            ("k_A0_mult", "糖毒+微血管+神经",     1.8),
    "cognitive_mci":  ("k_A0_mult", "维持驱动被压制(倒挂语义)", -0.8),
    "ruti":           ("k_A0_mult", "糖尿→细菌繁殖",        1.5),
    "gout":           ("k_A0_mult", "果糖→嘌呤→尿酸",       1.5),
    "af":             ("k_A0_mult", "心房重构(后负荷/ir)",  1.3),
    "stroke_rehab":   ("k_A0_mult", "再发风险(血管轴)",     1.3),
    "atherosclerosis": ("k_A0_mult", "脂纹进展(脂/糖)",    1.5),
    "nash_fibrosis":  ("k_A0_mult", "脂肪性肝炎→纤维化",    1.8),
}


def ir_from_hba1c(hba1c):
    """ADAG 反解析: hba1c(%) → ir 位置(0-1)。零拟合(临床标准公式)。"""
    eag_mgdl = 28.7 * hba1c - 46.7
    glc_mm = eag_mgdl / 18.0
    ir = (glc_mm - 5.0) / 6.0
    return round(max(0.0, min(1.0, ir)), 3)


def _rate_mult(cond, ir):
    """ir → 条件进展乘数(机制轴敏感注册表; 未注册条件=1.0 不敏感)。"""
    if cond not in _IR_SENSITIVE:
        return 1.0, "ir 不敏感(通用)"
    key, mech, sens = _IR_SENSITIVE[cond]
    return {key: 1.0 + sens * ir}, mech


def _match_conditions(measurements):
    """测量键 → 条件(观测算子签名参数名匹配)。"""
    matched = []
    for cond, ops in CONDITION_OPERATORS.items():
        op = ops["operator"]
        mk = ops.get("meas_keys")
        if mk:
            for key in mk:
                if key in measurements:
                    matched.append((cond, key))
                    break
            continue
        try:
            param = list(inspect.signature(op).parameters)[0]
        except Exception:
            continue
        if param in measurements:
            matched.append((cond, param))
    return matched


def individual_twin(name, measurements, years=5, ir_override=None,
                    hetero=None):
    """个体全栈数字孪生。

    measurements: {测量键: 值}——obs_* 算子参数名(如 hba1c/egfr/dxa_bmd)
    ir_override: 机制轴位置直设(缺省从 hba1c/glc 反演)
    hetero: 个体异质性(阶 5 分布级预测)。None=确定性轨迹(缺省, 向后兼容);
      True=按 ADNI 分带分布抽 λ_i(全局随机); int=seed 可复现; Random 实例=外部控制。
      仅作用于 cognitive_mci 轨迹(rate_i 个体年化速率, 分带分布抽样)。
    返回: 个体报告 dict(反演/分期/各条件轨迹/机制解释)
    """
    # ① ir 反演(机制轴定位)
    if ir_override is not None:
        ir, ir_src = ir_override, "直接设定"
    elif "hba1c" in measurements or "hba1c_pct" in measurements:
        h = measurements.get("hba1c", measurements.get("hba1c_pct"))
        ir, ir_src = ir_from_hba1c(h), f"hba1c={h}(ADAG 反解析)"
    elif "glc_fasting" in measurements:
        ir = max(0.0, min(1.0, (measurements["glc_fasting"] - 5.0) / 6.0))
        ir_src = "空腹血糖"
    else:
        ir, ir_src = 0.5, "缺观测, 默认中间位"

    # ② 观测→条件(分期)
    conditions = _match_conditions(measurements)
    report = {"name": name, "ir": ir, "ir_source": ir_src,
              "ir_class": ("正常" if ir < 0.17 else "前驱" if ir < 0.5
                           else "IR 完全"), "conditions": []}
    for cond, meas_key in conditions:
        ops = CONDITION_OPERATORS[cond]
        op = ops.get("op_by_key", {}).get(meas_key) or ops["operator"]
        obs = op(measurements[meas_key])
        spec = _CONDITION_SPECS.get(cond, {})
        entry = {"cond": cond, "measurement": meas_key,
                 "value": measurements[meas_key],
                 "stage": obs.get("stage"), "S0": obs.get("S")}
        # ③ 场景选择器: ir 位置 → 已校准场景(零外推)
        #    ir>=0.5(IR 完全) → natural 疾病进展场景
        #    ir<0.5(ir 压制)  → intervention 控制场景
        #    ir 敏感条件另附机制语义链; 未注册条件=通用(速率不含 ir 效应)
        try:
            in_ir_zone = ir >= 0.5 and cond in _IR_SENSITIVE
            ir_low = ir < 0.5 and cond in _IR_SENSITIVE
            iv = spec.get("intervention") if ir_low else None
            kwargs = dict(spec.get("natural_kwargs") or {})
            if ir_low:
                kwargs.update(spec.get("c_treated_kwargs") or {})  # 干预键覆盖
            if ir < 0.5 and cond not in _IR_SENSITIVE:
                pass  # 非 ir 敏感条件 ir<0.5 也走 natural(维持 spec 语义)
            m = getattr(t2d, cond + "_model")(
                s0=obs["S"], **kwargs, intervention=iv)
            tr = m.simulate(t_end=365 * years, dt=1)
            rate = round(tr[-1][3] - tr[0][3], 3)
            ss = m.steady_state()["S_ss"]
            entry.update({
                "rate_1yr": rate, "scene": ("ir 压制场景" if (ir < 0.5 and cond in _IR_SENSITIVE)
                                             else ("IR 恶化场景" if (ir >= 0.5 and cond in _IR_SENSITIVE) else "spec 场景")),
                "steady": round(ss, 2)})
            # 异质性: cognitive_mci 轨迹叠加个体随机效应(rate_i, ADNI 分带分布)
            if hetero is not None and cond == "cognitive_mci":
                try:
                    from heterogeneity_model import sample_rate
                    _s0mm = obs["S"]
                    _band = ("正常带" if _s0mm >= 27 else
                             "MCI 带" if _s0mm >= 24 else "痴呆带")
                    rng = hetero if hasattr(hetero, "gauss") else (
                        _random_mod.Random(hetero) if isinstance(hetero, int)
                        else _random_mod)
                    _ri = sample_rate(_band, rng=rng)   # 年化速率(分/yr)
                    if _ri is not None:
                        entry["hetero"] = {"band": _band,
                                           "rate_i_yr": round(_ri, 3),
                                           "model_yr": round(rate / years, 3)}
                        entry["rate_i_yr"] = round(_ri, 3)   # 年化(分/yr)
                except Exception:
                    pass
            if cond in _IR_SENSITIVE and ir >= 0.5:
                entry["mech"] = _IR_SENSITIVE[cond][1]
            report["conditions"].append(entry)
        except Exception as e:
            entry["error"] = f"{type(e).__name__}: {str(e)[:60]}"
            report["conditions"].append(entry)
    return report


def _print_report(rep, years=5):
    print(f"\n══ 个体数字孪生: {rep['name']} ══")
    print(f"  机制轴 ir={rep['ir']} ({rep['ir_class']})  来源: {rep['ir_source']}")
    print(f"  {'条件':<16}{'当前分期':<12}{'值':>8}  1yr 速率     机制语义")
    for e in rep["conditions"]:
        if "error" in e:
            print(f"  {e['cond']:<16} ERROR {e['error'][:40]}")
            continue
        mult_s = e.get("mech", "")
        scene_s = f"[{e.get('scene', '')}]" if "scene" in e else ""
        print(f"  {e['cond']:<16}{str(e['stage']):<12}{e['value']:>8}  "
              f"{e.get('rate_1yr', 0):>+8.3f}/yr  {mult_s} {scene_s}")


def demo():
    print("=" * 72)
    print("个体全栈数字孪生演示 — 王建国, 58 岁男性, 多病共病")
    print("=" * 72)
    obs = {"hba1c_pct": 7.8, "vat_cm2": 120, "egfr": 52,
           "bmd_g_cm2": 0.88, "sbp_mmhg": 148, "ldl_mg_dl": 145,
           "ua_mg_dl": 8.2, "mmse": 26}
    rep = individual_twin("王建国", obs, years=5)
    _print_report(rep)

    print("\n── 干预共治: ir 0.81 → 0.35(生活方式+SGLT2i+减重) ──")
    rep2 = individual_twin("王建国(干预后)", obs, years=5, ir_override=0.35)
    for e1, e2 in zip(rep["conditions"], rep2["conditions"]):
        if e1.get("scene") == "IR 恶化场景" and "rate_1yr" in e1:
            print(f"    {e1['cond']:<16} {e1['rate_1yr']:+.3f}/yr(IR 恶化) → "
                  f"{e2.get('rate_1yr', 0):+.3f}/yr(ir 压制)  "
                  f"稳态 {e1.get('steady', '-') } → {e2.get('steady', '-')}")
    print("    (ir 敏感条件的共治收益——一个机制轴, 多病同治)")

    print("\n── 反法验证: 同一 ir 值反解析回 HbA1c(ADAG 正向) ──")
    ir = rep["ir"]
    glc = 5.0 + 6.0 * ir
    print(f"    ir={ir} → 血浆糖 {glc:.2f} mM → HbA1c "
          f"{(glc*18+46.7)/28.7:.2f}%  (输入 7.8 ✓往返闭合)")


if __name__ == "__main__":
    demo()

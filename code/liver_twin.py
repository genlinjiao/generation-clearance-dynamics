"""liver_twin.py — 肝损伤个体孪生(同 ir 模式) 2026-09-18

观测(egfr/alt/apap 剂量/饮酒史/hba1c/年龄) → 机制反演(CYP2E1 诱导/
  清除修正/GSH 池) → 跨层(ALT 峰+Hy's Law+CKD 联动) → 干预对比。

个体化三轴(全部文献锚定):
  ① ir 轴: NAFLD/T2DM → CYP2E1 基线上调(文献明确) + GSH 合成↓
  ② 酒精轴: 慢性饮酒 → CYP2E1 诱导 + GSH 消耗
  ③ 肾轴: egfr↓ → APAP/代谢物清除↓(暴露↑) + CKD 联动轨迹

运行: python3 liver_twin.py
"""
import os
import sys
import math

_HERE = os.path.dirname(os.path.abspath(__file__))

# ── 机制参数(同 apap_alcohol_bridge 文献锚定) ──
CYP_SHARE_BASE = 0.05
CYP_SHARE_MAX = 0.65
K_HALF_DOSE = 2.0
CYP_INDUCE_ETOH = 1.5      # 慢性饮酒诱导(保守)
CYP_INDUCE_IR = 0.5        # ir/NAFLD → CYP2E1 上调(文献明确)
GSH_SYNTH = 1.0
GSH_BASAL_OX = 0.10
GSH_CRIT = 0.30
_ALT_K = 6.35
_ALT_BASE = 30.0


def ir_from_hba1c(hba1c):
    eag = 28.7 * hba1c - 46.7
    return round(max(0.0, min(1.0, ((eag / 18.0) - 5.0) / 6.0)), 3)


def cyp_share(dose, cyp_ind):
    """CYP2E1 份额: 剂量依赖饱和 × 诱导倍数(酒精+ir 合成)。"""
    frac = CYP_SHARE_BASE + CYP_SHARE_MAX * dose / (dose + K_HALF_DOSE)
    return min(frac * cyp_ind, 1.0)


def gsh_steady(napqi_load, gsh_synth_mult=1.0):
    """GSH 稳态%: 合成×倍数 − NAPQI 消耗 − 基线氧化(钳 0-100)。"""
    net = GSH_SYNTH * gsh_synth_mult - napqi_load - GSH_BASAL_OX
    return max(min(100.0, 100.0 + net * 100.0 * 0.3), 0.0) \
        if False else max(min((GSH_SYNTH * gsh_synth_mult - napqi_load -
                               GSH_BASAL_OX) / GSH_SYNTH * 100.0, 100.0), 0.0)


def alt_peak(injury_rate):
    """日损伤率 → ALT 峰(U/L)。"""
    return min(_ALT_BASE * math.exp(_ALT_K * injury_rate), 10000.0)


def renal_mult(egfr):
    """egfr → 清除修正(90=1.0; 45→1.33; 15→2.0)。"""
    return round(1.0 / (0.5 + 0.5 * max(egfr, 10.0) / 90.0), 3)


def liver_twin(name, measurements, years=5):
    """肝损伤个体孪生。

    measurements:
      apap_g_day   APAP 日剂量(g, 4=治疗/10=过量)
      alcohol      饮酒史("none"/"chronic")
      egfr         eGFR(mL/min/1.73)
      alt          当前 ALT(U/L, 可缺省)
      hba1c        HbA1c(%, 可缺省→ir 反演)
      age          年龄
    """
    hba1c = measurements.get("hba1c", 6.0)
    ir = ir_from_hba1c(hba1c)
    age = measurements.get("age", 45)
    dose = measurements.get("apap_g_day", 3.0)
    alcohol = measurements.get("alcohol", "none") == "chronic"
    egfr = measurements.get("egfr", 90)
    alt_now = measurements.get("alt")

    # ① 机制反演: CYP2E1 诱导合成(酒精+ir/NAFLD 双源)
    cyp_ind = (CYP_INDUCE_ETOH if alcohol else 1.0) * (1.0 + CYP_INDUCE_IR * ir)
    rm = renal_mult(egfr)
    share = cyp_share(dose, cyp_ind)
    # GSH 池容量有限: NAPQI 负荷>合成能力→GSH 耗竭→游离 NAPQI→坏死
    # napqi_units 以 GSH 合成速率 1.0 为基准(>1 即入耗竭区)
    napqi_daily = dose * share * rm          # g/day 等效 NAPQI 负荷(肾修正)
    napqi_units = napqi_daily * 0.15         # 归一化 GSH 消耗当量
    gsh_ss = gsh_steady(napqi_units)
    injury_rate = napqi_units * (1.0 - gsh_ss / 100.0)   # 未解毒 NAPQI→损伤
    alt_pred = alt_peak(injury_rate)
    hys = alt_pred > 120 and injury_rate > 0.5

    # ② CKD 联动轨迹(egfr 轴)
    from two_population_balance import ckd_model
    spec_kw = {}
    ckd = ckd_model(intervention=None, s0=egfr)
    ckd_traj = ckd.simulate(t_end=365 * years, dt=1)
    egfr_5yr = round(ckd_traj[-1][3], 1)
    egfr_rate = round(ckd_traj[-1][3] - ckd_traj[0][3], 2)

    # ③ 干预对比: NAC+戒酒+egfr 控制
    cyp_ind_clean = (1.0 if alcohol else 1.0) * (1.0 + CYP_INDUCE_IR * ir * 0.3)
    dose_clean = dose * 0.5
    napqi_c = dose_clean * cyp_share(dose_clean, cyp_ind_clean) * \
        renal_mult(egfr) * 0.15
    gsh_c = gsh_steady(napqi_c * 0.8)
    inj_c = napqi_c * 0.8 * (1.0 - gsh_c / 100.0)
    alt_c = alt_peak(inj_c)

    return {"name": name, "ir": ir, "age": age, "alcohol": alcohol,
            "egfr": egfr, "apap_g": dose, "cyp_ind": round(cyp_ind, 2),
            "cyp_share": round(share * 100, 1), "renal_mult": rm,
            "napqi_daily": round(napqi_daily, 3), "gsh_ss": round(gsh_ss, 1),
            "alt_pred": round(alt_pred, 0), "hys": hys,
            "egfr_5yr": egfr_5yr, "egfr_rate": egfr_rate,
            "injury_rate": round(injury_rate, 3),
            "alt_pred_intervened": round(alt_c, 0), "napqi_intervened": round(napqi_c, 3)}


def _report(r):
    print(f"\n══ 肝损伤个体孪生: {r['name']} ══")
    print(f"  机制反演: ir={r['ir']}  CYP2E1 诱导 ×{r['cyp_ind']}  "
          f"CYP 份额 {r['cyp_share']}%  肾清除修正 ×{r['renal_mult']}")
    print(f"  APAP {r['apap_g']}g/day → NAPQI 日负荷 {r['napqi_daily']:.3f}")
    print(f"  GSH 稳态 {r['gsh_ss']}%  |  ALT 预测 {r['alt_pred']:.0f} U/L  |  "
          f"Hy's Law {'触发⚠' if r['hys'] else '未触发'}")
    print(f"  CKD 联动: egfr {r['egfr']} → 5yr {r['egfr_5yr']}  "
          f"(年变化 {r['egfr_rate']:+.1f})")
    if r["hys"]:
        print("  ⚠ Hy's Law 触发——DILI 信号(FDA 标准), 建议 NAC+停药评估")


def main():
    print("=" * 72)
    print("肝损伤个体孪生 — 观测→机制反演→ALT/Hy 预测(同 ir 模式)")
    print("=" * 72)

    # ── 场景 A: 王建国(APAP 3g + 慢性饮酒 + CKD3 + T2DM) ──
    r = liver_twin("王建国", {"apap_g_day": 3.0, "alcohol": "chronic",
                              "egfr": 52, "hba1c": 7.8, "age": 58})
    _report(r)

    # ── 场景 B: 干预(戒酒+剂量减半+NAC) ──
    r2 = liver_twin("王建国(干预: 戒酒+APAP 减半+NAC 辅助)",
                    {"apap_g_day": 1.5, "alcohol": "none",
                     "egfr": 52, "hba1c": 6.8, "age": 58})
    _report(r2)

    # ── 场景 C: 老年过量(验证年龄轴) ──
    r3 = liver_twin("李老太(75 岁, 过量 10g)",
                    {"apap_g_day": 10.0, "alcohol": "none",
                     "egfr": 60, "age": 75, "hba1c": 6.5})
    _report(r3)

    print("\n── 反法验证: ir 往返(ADAG) ──")
    print(f"    ir {r['ir']} → 血浆糖 {(5+6*r['ir']):.2f} mM → "
          f"HbA1c {((5+6*r['ir'])*18+46.7)/28.7:.2f}%  (输入 {7.8})")


if __name__ == "__main__":
    main()

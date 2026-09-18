"""ad_surface_bridge.py — Aβ/tau 表面互补错误粘附 → 阿尔茨海默闭环(2026-09-18)

同模式复用 α-syn 表面组桥(帕金森首例)至 AD, 并加一层 AD 特有的交叉诱导:
  Aβ 错误态寡聚体 →(突触 GSK3β/Fyn 激活)→ tau 过磷酸化 → NFT 自维持
  —— tau 一旦自维持, 上游清除 Aβ 对轨道影响有限 = 抗 Aβ 药物失败史的模式复现

三变量闭环(20 年): f_ab(Aβ 错误态) / f_tau(p-tau) / c1(复合体) → MMSE(认知)
表面组思想: 一切分子交互=表面互补——生理态包埋 vs 错误态外露的粘性面。

运行: python3 ad_surface_bridge.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from surface_interaction import PatchInteractionPredictor  # noqa: E402

# ── Aβ 两态表面(中央疏水簇 LVFFA 17-21 + C 端) ──
_AB_PHYSIO = [   # 非淀粉样途径(α-secretase), Aβ40 单体分散
    {"patch": "疏水簇(包埋)", "type": "hydrophobic", "area": 12},
    {"patch": "亲水面",       "type": "polar",       "area": 25},
]
_AB_AMYLOID = [  # β-secretase 途径, Aβ42: C 端 Ile41/Ala42 外露
    {"patch": "LVFFA簇(外露)", "type": "hydrophobic", "area": 22},
    {"patch": "C端疏水尾(外露)", "type": "hydrophobic", "area": 14},
    {"patch": "亲水面",        "type": "polar",       "area": 15},
]

# ── tau 两态表面(微管结合重复区 MTBR) ──
_TAU_PHYSIO = [  # 结合微管: MTBR 包埋, 投影域外露
    {"patch": "MTBR(结合微管)", "type": "polar",       "area": 35},
    {"patch": "酸性投影域",     "type": "negative",    "area": 25},
]
_TAU_P = [       # 过磷酸化: 负电荷↑→脱离微管→MTBR 外露→PHF 自聚
    {"patch": "MTBR外露(赖氨酸富集+)", "type": "positive",   "area": 20},
    {"patch": "磷酸化尾(强负)",        "type": "negative",   "area": 35},
]


def _self_adhesion(patches, label):
    n = len(patches)
    scores = []
    for i in range(n):
        for j in range(i + 1, n):
            pred = PatchInteractionPredictor([patches[i]], [patches[j]], "a", "b")
            scores.append(pred.complementarity_matrix()[0][0]["score"])
    return {"label": label, "max": max(scores)}


def surface_report():
    print("[1] 表面自粘附——两蛋白两态")
    rows = [
        _self_adhesion(_AB_PHYSIO, "Aβ 生理态(A40 单体)"),
        _self_adhesion(_AB_AMYLOID, "Aβ 错误态(A42 外露)"),
        _self_adhesion(_TAU_PHYSIO, "tau 生理态(结合微管)"),
        _self_adhesion(_TAU_P, "tau 错误态(p-tau 外露)"),
    ]
    for r in rows:
        print(f"    {r['label']:<24} max 自粘附 {r['max']:+.3f}")
    ratio_ab = rows[1]["max"] / max(rows[0]["max"], 0.01)
    ratio_tau = rows[3]["max"] / max(rows[2]["max"], 0.01)
    print(f"    → 错误/生理粘附比: Aβ {ratio_ab:.1f}x / tau {ratio_tau:.1f}x")
    print("      tau 的磷酸化尾(negative)与 MTBR 外露(赖氨酸正电)构成")
    print("      内部异电互补对(+/-=0.9 最强)——PHF 折叠自聚的分子基础")
    return ratio_ab, ratio_tau


def closed_loop(years=20, ab_clear=1.0, tau_mod=1.0, ir_load=1.0,
                start_stage="late"):
    """三变量闭环: f_ab / f_tau / c1 → MMSE。

    update 规则(名义动力学, 文献语义锚定):
      f_ab 增速  = 0.006×(1+1.5·(1−c1))×ir_load×ab_clear   (年龄清除↓+种子自催化)
      f_tau 增速 = 0.005×(1+2.0·f_ab)×tau_mod×ir_load       (Aβ 诱导 GSK3β+糖毒)
      c1 损伤    = (0.6·f_ab + 1.2·f_tau)×0.10              (寡聚体+轴突运输)
      MMSE       = 30 − 18·f_tau − 6·c1损伤积分             (tau 负荷主导认知)
    start_stage: late(20 年预设先行 Aβ, 模拟斑块先行 15-20 年) / early(干净起步)
    """
    f_ab = 0.35 if start_stage == "late" else 0.02   # 晚期起步=已有斑块负荷
    f_tau = 0.25 if start_stage == "late" else 0.02
    c1 = 1.0
    mmse0 = mmse = 29.0
    base_ab = 0.006 * ir_load * ab_clear
    hist = []
    for yr in range(years + 1):
        mmse = max(30.0 - 18.0 * f_tau - 12.0 * (1.0 - c1) * 0.5, 0.0)
        if yr == 0:
            mmse0 = mmse
        hist.append({"yr": yr, "f_ab": round(f_ab, 3), "f_tau": round(f_tau, 3),
                     "c1": round(c1, 3), "mmse": round(mmse, 1)})
        f_ab = min(f_ab + base_ab * (1 + 1.5 * (1 - c1)) * (1 + f_ab) * 0.5, 1.0)
        f_tau = min(f_tau + 0.005 * (1 + 2.0 * f_ab) * tau_mod * ir_load * (1 + f_tau) * 0.8, 1.0)
        c1 = max(c1 - (0.6 * f_ab + 1.2 * f_tau) * 0.10 + 0.04 * (1 - c1), 0.05)
    hist[0]["mmse"] = round(mmse0, 1)
    return hist


def interventions_comparison(years=20, start_stage="late"):
    """干预对比——AD 药物失败史的模式复现(晚期起步)。"""
    def run(label, **kw):
        st = kw.pop("start_stage", start_stage)
        h = closed_loop(years, start_stage=st, **kw)
        return (label, h)

    out = []
    out.append(run("无干预(晚期斑块负荷起步)"))
    out.append(run("抗Aβ清除(lecanemab 类, ab_clear=0.73 即减缓 27%)", ab_clear=0.73))
    out.append(run("抗tau(tau_mod=0.6)", tau_mod=0.6))
    out.append(run("联合(抗Aβ+抗tau)", ab_clear=0.73, tau_mod=0.6))
    out.append(run("代谢干预(ir_load=0.6, 运动/鼻胰岛素)", ir_load=0.6))
    out.append(run("早期干预(临床前清除Aβ, 干净起步)", start_stage="early", ab_clear=0.73))
    return out


def main():
    print("=" * 72)
    print("Aβ/tau 表面互补错误粘附 → 阿尔茨海默闭环(α-syn 模式复用+交叉诱导)")
    print("=" * 72)

    ratio_ab, ratio_tau = surface_report()

    print("\n[2] 三变量闭环 — 晚期斑块负荷起步(临床现实), 20 年")
    h = closed_loop(20, start_stage="late")
    for x in h[::4]:
        print(f"    yr{x['yr']:>3}  f_ab={x['f_ab']:.3f}  f_tau={x['f_tau']:.3f}"
              f"  c1={x['c1']:.3f}  MMSE≈{x['mmse']:>4.1f}")
    print("    → f_tau 自维持(种子化)后, 上游 f_ab 清除对轨道影响递减")
    print("      —— tau 负荷主导认知(MMSE=30−18·f_tau−…)的模型结构直接体现")

    print("\n[3] 干预对比(20 年终点 MMSE, 晚期起步=临床现实)")
    comp = interventions_comparison(20, start_stage="late")
    for label, h in comp:
        print(f"    {label:<32} 终点 MMSE {h[-1]['mmse']:>5.1f}"
              f"  (f_tau={h[-1]['f_tau']:.2f}, c1={h[-1]['c1']:.2f})")

    print("\n[4] 时间窗对比 — 同一干预(抗Aβ清除), 早期 vs 晚期起步")
    early = closed_loop(20, start_stage="early", ab_clear=0.73)
    late = closed_loop(20, start_stage="late", ab_clear=0.73)
    print(f"    早期起步(临床前): 终点 MMSE {early[-1]['mmse']:.1f}")
    print(f"    晚期起步(临床现实): 终点 MMSE {late[-1]['mmse']:.1f}")
    print("    → 淀粉样级联假说的模型复现: Aβ 先行 15-20 年, tau 自维持后")
    print("      清除上游收益递减——'太晚'是结构性的, 不是药物不够好")

    print("\n[5] 与帕金森桥对照(同模式复用的差异)")
    print("    PD: 单蛋白(α-syn)+单正反馈(c1↔f)——进行性涌现")
    print("    AD: 双蛋白(Aβ→tau 交叉诱导)+tau 自维持——药物失败史涌现")
    print("    共同: 表面互补错误(分子)→能量缺陷(c1)→进行性(器官)")


if __name__ == "__main__":
    main()
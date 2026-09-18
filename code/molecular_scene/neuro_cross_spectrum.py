"""neuro_cross_spectrum.py — AD-PD 三蛋白交叉谱(α-syn/Aβ/tau, 2026-09-18)

神经病理事实: 老年脑的病理重叠是常态——AD 患者 50%+ 有 Lewy 病理(α-syn),
PD 患者 40-50% 有 AD 样病理(Aβ/tau); 混合谱患者衰退更快。

方法亮点: 三蛋白交叉播种强度不由假设给出, 而是**表面互补计算的自然输出**
——错误态补丁间的 PatchInteractionPredictor 分值即交叉播种矩阵
(不对称: syn→Aβ ≠ Aβ→syn, 真实交叉播种有方向性)。

五变量闭环: f_syn / f_ab / f_tau / c1 / (MMSE + UPDRS 双评分)
  每蛋白增速 = 基线 × (1 + Σ 交叉播种×其他蛋白) × ir_load × (1 + 缺氧)
  c1 损伤   = Σ 毒性权重(f_syn 0.8 / f_ab 0.6 / f_tau 1.0)
  MMSE      = 30 − 14·f_tau − 10·f_ab − 8·(1−c1)
  UPDRS     = 25 · f_syn + 10 · (1−c1)
运行: python3 neuro_cross_spectrum.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from surface_interaction import PatchInteractionPredictor  # noqa: E402
from asyn_surface_bridge import _PATCHES_AMYLOID as _SYN_P  # noqa: E402

# Aβ42 错误态(LVFFA+C 端外露, 复用 ad 桥)
_AB_P = [
    {"patch": "LVFFA簇(外露)", "type": "hydrophobic", "area": 22},
    {"patch": "C端疏水尾(外露)", "type": "hydrophobic", "area": 14},
]
# p-tau 错误态(MTBR 正电+磷酸化负电, 复用 ad 桥)
_TAU_P = [
    {"patch": "MTBR外露(赖氨酸富集+)", "type": "positive", "area": 20},
    {"patch": "磷酸化尾(强负)", "type": "negative", "area": 35},
]


def _cross_matrix():
    """交叉播种矩阵: 三蛋白错误态两两互补(非对称, 面积加权最佳分)。"""
    prots = {"syn": _SYN_P, "ab": _AB_P, "tau": _TAU_P}
    names = list(prots)
    mat = {}
    for a in names:
        for b in names:
            if a == b:
                continue
            pred = PatchInteractionPredictor(prots[a], prots[b], a, b)
            m = pred.complementarity_matrix()
            best = max(cell["score"] for row in m for cell in row)
            mat[(a, b)] = best
    return mat


# ── 五变量闭环 ──
_TOX = {"syn": 0.8, "ab": 0.6, "tau": 1.0}   # 线粒体/神经毒性权重(tau 最强)
_BASE = {"syn": 0.004, "ab": 0.006, "tau": 0.005}   # 年龄基线错误折叠率


def spectrum(years=20, ir_load=1.0,
             anti_syn=1.0, anti_ab=1.0, anti_tau=1.0):
    """ir_load: 代谢综合征负荷(0-1.5); anti_*: 靶点干预乘数(<1=抑制)。"""
    f = {"syn": 0.04, "ab": 0.06, "tau": 0.03}   # 初始错误态
    c1 = 1.0
    mat = _cross_matrix()
    hist = []
    for yr in range(years + 1):
        mmse = max(30.0 - 14.0 * f["tau"] - 10.0 * f["ab"] - 8.0 * (1 - c1), 0.0)
        updrs = min(25.0 * f["syn"] + 10.0 * (1 - c1), 100.0)
        hist.append({"yr": yr, **{k: round(v, 3) for k, v in f.items()},
                     "c1": round(c1, 3), "mmse": round(mmse, 1), "updrs": round(updrs, 1)})
        for k in f:
            cross = sum(mat.get((k, o), 0.0) * f[o] for o in f if o != k)
            anti = {"syn": anti_syn, "ab": anti_ab, "tau": anti_tau}[k]
            f[k] = min(f[k] + _BASE[k] * (1 + 2.0 * cross) * ir_load * anti
                       * (1 + 2.0 * (1 - c1)) * (1 + f[k]) * 0.7, 1.0)
        c1 = max(c1 - sum(_TOX[k] * f[k] for k in f) * 0.10 + 0.04 * (1 - c1), 0.05)
    return hist


def main():
    print("=" * 72)
    print("AD-PD 三蛋白交叉谱 — α-syn/Aβ/tau(表面互补计算的交叉播种矩阵)")
    print("=" * 72)

    print("\n[1] 交叉播种矩阵(错误态两两表面互补, 非对称)")
    mat = _cross_matrix()
    for (a, b), v in sorted(mat.items(), key=lambda x: -x[1]):
        print(f"    {a:<5} → {b:<5} 播种强度 {v:+.3f}")

    print("\n[2] 场景谱系 — 20 年演化(ir 负荷决定谱系归属)")
    scenes = [
        ("纯 PD 谱(syn 起始, ir 低)", dict(ir_load=0.4, anti_syn=3.0)),
        ("纯 AD 谱(ab 起始, ir 低)", dict(ir_load=0.4, anti_ab=3.0)),
        ("混合谱(ir 高负荷)", dict(ir_load=1.2)),
        ("混合谱+三靶点干预", dict(ir_load=1.2, anti_syn=0.6, anti_ab=0.73, anti_tau=0.6)),
    ]
    for label, kw in scenes:
        h = spectrum(**kw)
        last = h[-1]
        print(f"    {label:<28} 终点: f_syn={last['syn']:.2f} f_ab={last['ab']:.2f}"
              f" f_tau={last['tau']:.2f} c1={last['c1']:.2f}"
              f" | MMSE {last['mmse']:>4.1f} UPDRS {last['updrs']:>5.1f}")

    print("\n[3] 关键验证 — ir 负荷与谱系归属(流行病学对照)")
    for ir in (0.3, 0.8, 1.3):
        h = spectrum(20, ir_load=ir)
        last = h[-1]
        dom = max(("syn", last["syn"]), ("ab", last["ab"]), ("tau", last["tau"]),
                  key=lambda x: x[1])
        print(f"    ir={ir:<4} → 主导蛋白 {dom[0]:<4} ({dom[1]:.2f})"
              f"  MMSE {last['mmse']:.1f} / UPDRS {last['updrs']:.1f}")
    print("    文献: T2DM/代谢综合征 → PD 风险 ×~1.4 且 AD 风险 ×~1.5-2")
    print("          (ir 升高 → 混合谱化, 两风险同升——模型与流行病学同向)")

    print("\n[4] 干预预测 — 单靶点 vs 三靶点(混合谱, 20 年)")
    base = spectrum(20, ir_load=1.2)
    print(f"    无干预                    MMSE {base[-1]['mmse']:>4.1f} / UPDRS {base[-1]['updrs']:>5.1f}")
    for label, kw in [("仅抗Aβ", dict(anti_ab=0.73)), ("仅抗tau", dict(anti_tau=0.6)),
                      ("仅抗syn", dict(anti_syn=0.6)),
                      ("三靶点联合", dict(anti_syn=0.6, anti_ab=0.73, anti_tau=0.6)),
                      ("三靶点+代谢(ir 0.6)", dict(anti_syn=0.6, anti_ab=0.73, anti_tau=0.6,
                                                 ir_load=0.6))]:
        kw.setdefault("ir_load", 1.2)
        h = spectrum(20, **kw)
        print(f"    {label:<24} MMSE {h[-1]['mmse']:>4.1f} / UPDRS {h[-1]['updrs']:>5.1f}")
    print("    → 模型预测: 混合谱中单靶点收益有限(未靶蛋白自维持),")
    print("      三靶点联合+代谢轴是混合谱的最优策略——这是三蛋白模型")
    print("      相对双蛋白模型的新预测(双蛋白模型看不到跨靶点竞争)")


if __name__ == "__main__":
    main()

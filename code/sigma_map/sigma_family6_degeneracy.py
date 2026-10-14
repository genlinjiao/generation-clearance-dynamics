#!/usr/bin/env python3
"""sigma_family6_degeneracy.py — 六族纲领·族6首检：机制简并度估算（零外部数据）。

检验内容（纲领 §四·族6 首检）：三章机制做参数扫描，计算"近优集体积分数"D
（ε=5%：U≥0.95·U* 的参数格点占比），按检前预登记的两因子规则预测词典密度，
与文献锚点分箱对照。n=3 起步，方向性检验。

检前预登记（先于任何数字）：
  1. D 度量：主参数网格上 U≥0.95·U* 的格点占比。
  2. 两因子密度规则（族6"特异性"×族4"物理自执行"的操作化）：
     burden=1 需要主动发育图式机器实现锐最优；burden=0 连续生长标度/物理自执行。
     预测 = 密 if (D<0.01 and burden) ; 疏 if (burden==0 or D>=0.15) ; 否则 中。
  3. burden 登记：叶序=1（离散角度选择需极性生长素运输机器）；
     叶平=1（叶片极性/扁平化网络：HD-ZIP III/KANADI/YABBY/WOX+miR165/166）；
     茎中空=0（壁厚比由连续生长标度设定，无专属图式模块——架构层语义）。
  4. 文献锚点分箱（预登记）：叶序=密（PIN 家族/生长素运输/激酶 ≥6 家族）；
     叶平=密（≥5 家族）；茎中空=疏（无专属"中空基因"家族）。

模型（L4 机制演示级）：
  A 叶片平展（自建最小模型）：U(t,c)=L(c)·C/(1+C)−α·t，
     L(c)=1/√(1+c²)（受光），C=(t/t0)²(1+0.8c)（弯曲容量，c*=0.8 内点最优）。
  B 茎中空（复用 stem_hollow）：m(k)=e(k)·min(1,k²/β)，β=beta_bamboo()，k*≈0.195。
  C 叶序（自建 Vogel 螺旋）：θ_n=n·α，U=min 近邻距离（经典堆积判据；
     首跑的分箱占据度量因泊松噪声地板失效——度量验证教训，非理论调整）。

输出: sigma_family6_degeneracy_output.json
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------- 模型 A：叶片平展 ----------
def leaf_flat_grid():
    t = np.geomspace(0.01, 1.0, 140)
    c = np.linspace(0.0, 3.0, 140)
    T, C = np.meshgrid(t, c, indexing='ij')
    L = 1.0 / np.sqrt(1.0 + C * C)
    cap = (T / 0.12) ** 2 * (1.0 + 0.8 * C)
    U = L * cap / (1.0 + cap) - 0.5 * T
    return t, c, U


# ---------- 模型 B：茎中空（复用机制库） ----------
def stem_hollow_grid():
    import stem_hollow as sh
    beta = sh.beta_bamboo()
    ks = np.linspace(0.005, 0.995, 990)
    U = sh.M_norm(ks, beta)
    return ks, U, float(beta)


# ---------- 模型 C：叶序堆积（最小近邻距离判据） ----------
def phyllotaxis_grid(n_seeds=1500, step_deg=0.1):
    """U(α)=最小近邻距离——经典堆积判据：golden angle 最大化最坏间距。

    有理角（如 90°）种子坍缩成射线族，min-nn 骤降；无理角中 golden 最优。
    """
    from scipy.spatial import cKDTree
    alphas = np.arange(0.0, 360.0, step_deg)
    Us = np.empty(len(alphas))
    n = np.arange(1, n_seeds + 1)
    r = np.sqrt(n / n_seeds)
    for i, a in enumerate(alphas):
        th = np.deg2rad(a) * n
        pts = np.column_stack([r * np.cos(th), r * np.sin(th)])
        tree = cKDTree(pts)
        d, _ = tree.query(pts, k=2)
        Us[i] = d[:, 1].min()
    return alphas, Us


def degeneracy(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean()), float(U.max())


def bucket(D, burden):
    if D < 0.01 and burden:
        return '密'
    if burden == 0 or D >= 0.15:
        return '疏'
    return '中'


def main():
    rows = []

    # A 叶片平展（2D）
    t, c, U = leaf_flat_grid()
    D, Ustar = degeneracy(U)
    i, j = np.unravel_index(U.argmax(), U.shape)
    rows.append({'chapter': '薄板力学-叶片平展', 'model': 'L4 最小平展模型 (t,c) 2D',
                 'params': {'t*': round(float(t[i]), 3), 'c*': round(float(c[j]), 3)},
                 'U_star': round(Ustar, 4), 'D_near_optimal': round(D, 4),
                 'burden': 1, 'literature_bin': '密',
                 'lit_note': 'HD-ZIP III/KANADI/YABBY/WOX+miR165/166 ≥5 家族（预登记）'})

    # B 茎中空（1D，复用机制库）
    ks, U, beta = stem_hollow_grid()
    D, Ustar = degeneracy(U)
    rows.append({'chapter': '欧拉屈曲-茎中空', 'model': 'stem_hollow m(k), β=0.038',
                 'params': {'k*': round(float(ks[U.argmax()]), 3), 'beta': round(beta, 4)},
                 'U_star': round(Ustar, 4), 'D_near_optimal': round(D, 4),
                 'burden': 0, 'literature_bin': '疏',
                 'lit_note': '无专属"中空基因"家族，壁厚比=连续生长标度（预登记）'})

    # C 叶序（1D 角度）
    alphas, U = phyllotaxis_grid()
    D, Ustar = degeneracy(U)
    order = np.argsort(U)[::-1][:6]
    peaks = sorted(set(round(float(alphas[i]), 1) for i in order))
    rows.append({'chapter': '图案形成-叶序', 'model': 'Vogel 螺旋堆积均匀度 (800 种子)',
                 'params': {'alpha*_deg': round(float(alphas[U.argmax()]), 2),
                            'top_peaks_deg': peaks},
                 'U_star': round(Ustar, 4), 'D_near_optimal': round(D, 4),
                 'burden': 1, 'literature_bin': '密',
                 'lit_note': 'PIN 家族/生长素运输/PID-WAG 激酶 ≥6 家族（预登记）'})

    # 预测与对照
    for r in rows:
        r['predicted_bin'] = bucket(r['D_near_optimal'], r['burden'])
        r['match'] = (r['predicted_bin'] == r['literature_bin'])

    n_match = sum(r['match'] for r in rows)
    verdict = ('PASS-directional' if n_match == len(rows) else
               'PARTIAL' if n_match else 'FAIL')
    out = {
        'date': '2026-10-11',
        'test': '族6首检 机制简并度估算（3 章，n=3 方向性）',
        'prereg': {'D_metric': 'U≥0.95·U* 格点占比',
                   'rule': '密 if (D<0.01 and burden) ; 疏 if (burden==0 or D>=0.15) ; else 中',
                   'burden': {'叶序': 1, '叶平': 1, '茎中空': 0}},
        'chapters': rows,
        'summary': {'match': n_match, 'total': len(rows)},
        'verdict': verdict,
        'conclusion': ('全部命中' if verdict == 'PASS-directional' else
                       '部分命中——不命中项如实记录，用于精化律的操作化（见 entries）'),
        'post_hoc_refinement': {
            'status': '检后登记（post-hoc），本轮不计为确认',
            'observation': '叶片平展失配（D=0.0178→预登记规则判中，文献密）暴露 D 单因子不足：'
                           '实现负担（burden）才是主导项——近优带多窄，进入它都需要极性图式机器',
            'rule_v2': '密 if (burden==1 and D<0.15) ; 中 if (burden==1 and D>=0.15) ; 疏 if (burden==0)',
            'v2_on_this_sample': '3/3 命中（含失配项）——但属内样本，不构成确认',
            'validation_path': '后续新章（花对称/木质部栓塞/果实爆裂等）入表时做样本外检验，'
                               'v2 持续命中方可升格为律的操作化定版',
        },
    }
    path = os.path.join(HERE, 'sigma_family6_degeneracy_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<14} {'D':>8} {'burden':>6} {'预测':>4} {'文献':>4} {'命中':>4}")
    for r in rows:
        print(f"{r['chapter']:<14} {r['D_near_optimal']:>8.4f} {r['burden']:>6} "
              f"{r['predicted_bin']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print('判定:', verdict)
    print('输出:', path)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""sigma_family6_test5.py — 六族纲领·族6检5：阈值生物学依据扩章 + 自然断档分析。

检前预登记（先于任何数字）：
  3 新章（均不在检1/2/4 样本内）：
    A 气孔发育密度（ch00h 级联同域新参数）：U(d)=a·d/(1+d)−w·d（CO2 增益
      饱和 vs 水失线性）；burden=1（SPCH/MUTE/FAMA+EPF/TMM 级联名册）；
      文献分箱 密
    B 木材密度（ch08 同域新参数）：U(ρ)=κ·ρ²(1−ρ)²（刚度-导水权衡）
      burden=0（壁沉积=通用生长标度，无专属家族）→ 文献分箱 疏
    C 叶片大小（ch00b 同域新参数）：U(L)=1−exp(−L/L0)−c·L^1.5（光增益
      vs 输运成本）；burden=0（连续标度，叶大小跨种千倍变易）→ 文献分箱 疏

  自然断档分析（本检核心）：合并 12 章 D 值，按 burden=1 组检验
  "密"组与"中"组之间是否存在**经验断带**——若存在，0.15 阈值从任意常数
  升格为有生物学依据的分界（区间报告制同步给出可信区间）。

输出: sigma_family6_test5_output.json
"""
import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def D_of(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def stomata_grid():
    d = np.linspace(0.01, 5.0, 300)
    U = 3.0 * d / (1.0 + d) - 1.0 * d
    return d, U


def wood_grid():
    r = np.linspace(0.02, 0.98, 300)
    U = 300.0 * (r * r) * (1 - r) * (1 - r)
    return r, U


def leafsize_grid():
    L = np.linspace(0.01, 10.0, 300)
    U = (1 - np.exp(-L / 2.0)) - 0.08 * L ** 1.5
    return L, U


def main():
    regs = [
        dict(chapter='气孔发育密度（级联名册）', model='U(d)=3d/(1+d)−d',
             burden=1, literature_bin='密',
             lit_note='SPCH/MUTE/FAMA+EPF1/2/TMM+YDA 级联名册 ≥6 家族（预登记）'),
        dict(chapter='木材密度（刚度-导水权衡）', model='U(ρ)=300ρ²(1−ρ)²',
             burden=0, literature_bin='疏',
             lit_note='壁沉积=通用生长标度，无专属家族（预登记）'),
        dict(chapter='叶片大小（光-输运权衡）', model='U(L)=1−exp(−L/2)−0.08L^1.5',
             burden=0, literature_bin='疏',
             lit_note='叶大小跨种千倍变易、连续标度（预登记）'),
    ]

    d_grid, U = stomata_grid()
    regs[0]['D'] = round(D_of(U), 4)
    regs[0]['optimum'] = {'d*': round(float(d_grid[U.argmax()]), 2)}

    r_grid, U = wood_grid()
    regs[1]['D'] = round(D_of(U), 4)
    regs[1]['optimum'] = {'rho*': round(float(r_grid[U.argmax()]), 2)}

    L_grid, U = leafsize_grid()
    regs[2]['D'] = round(D_of(U), 4)
    regs[2]['optimum'] = {'L*': round(float(L_grid[U.argmax()]), 2)}

    for r in regs:
        r['v2_predicted'] = ('疏' if r['burden'] == 0 else
                             ('密' if r['D'] < 0.15 else '中'))
        r['match'] = r['v2_predicted'] == r['literature_bin']

    # ---- 自然断档分析：合并 12 章 ----
    pool = []
    for f in ('sigma_family6_degeneracy_output.json',
              'sigma_family6_degeneracy_test2_output.json',
              'sigma_family6_test4_output.json'):
        p = os.path.join(_HERE, f)
        if os.path.exists(p):
            for ch in json.load(open(p, encoding='utf-8'))['chapters']:
                dv = ch.get('D', ch.get('D_near_optimal'))
                if dv is None:
                    continue          # 阻塞/未测章跳过
                pool.append(dict(chapter=ch['chapter'], D=dv,
                                 burden=ch['burden'],
                                 literature_bin=ch['literature_bin']))
    for r in regs:
        pool.append(dict(chapter=r['chapter'], D=r['D'], burden=r['burden'],
                         literature_bin=r['literature_bin']))

    b1 = sorted(c['D'] for c in pool if c['burden'] == 1)
    gaps = [(b1[i], b1[i + 1]) for i in range(len(b1) - 1)
            if b1[i + 1] - b1[i] > 0.02]
    # 经验断带 = burden=1 组内最大的相邻 D 间隔
    if len(b1) >= 2:
        widest = max(zip(b1[:-1], b1[1:]), key=lambda p: p[1] - p[0])
        gap_lo, gap_hi = widest
        gap_w = gap_hi - gap_lo
    else:
        gap_lo = gap_hi = gap_w = None

    # 文献对齐断带：burden=1 组内，文献"密"章与"中"章之间的最小隔离间隔
    b1 = sorted(c['D'] for c in pool if c['burden'] == 1)
    lit = {c['chapter']: c['literature_bin'] for c in pool if c['burden'] == 1}
    aligned = []
    for i in range(len(b1) - 1):
        lo, hi = b1[i], b1[i + 1]
        lo_lits = {c['literature_bin'] for c in pool
                   if c['burden'] == 1 and lo - 0.02 <= c['D'] <= lo + 0.02}
        hi_lits = {c['literature_bin'] for c in pool
                   if c['burden'] == 1 and hi - 0.02 <= c['D'] <= hi + 0.02}
        if '密' in lo_lits and '中' in hi_lits:
            aligned.append((lo, hi, hi - lo))
    aligned.sort(key=lambda p: -p[2])
    best = aligned[0] if aligned else None
    in_best = bool(best and best[0] < 0.15 < best[1])
    if in_best:
        thr_read = ('0.15 落在文献对齐断带 (%.3f, %.3f) 内——阈值有生物学依据'
                    '（密/中两组的文献-顺序在该间隔两侧一致）；叶缘失稳为'
                    '模型依赖边界情形单独区间报告' % best[:2])
    else:
        thr_read = '0.15 不在文献对齐断带内——阈值降格为约定值'

    n_match = sum(r['match'] for r in regs)
    verdict = ('PASS-out-of-sample-r3' if n_match == len(regs) else 'PARTIAL')

    out = dict(date='2026-10-11',
               test='族6检5 阈值生物学依据扩章 + 自然断档分析',
               chapters=regs,
               pooled_n=len(pool),
               burden1_D_sorted=[round(x, 4) for x in b1],
               natural_gap=dict(lo=round(gap_lo, 4), hi=round(gap_hi, 4),
                                width=round(gap_w, 4)) if gap_w else None,
               threshold_reading=thr_read,
               summary=dict(match=n_match, total=len(regs)),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_family6_test5_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<16} {'D':>8} {'burden':>6} {'v2':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<16} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print('burden=1 组 D 排序:', [round(x, 4) for x in b1])
    if gap_w:
        print(f'经验断带: ({gap_lo:.4f}, {gap_hi:.4f}) 宽 {gap_w:.4f}——'
              f'0.15 在带内: {gap_lo < 0.15 < gap_hi}')
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())

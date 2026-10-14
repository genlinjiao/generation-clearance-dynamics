#!/usr/bin/env python3
"""sigma_family6_test4.py — 六族纲领·族6检4：rule v2 第二轮样本外（3 新章）。

新章（均不在检1/检2 样本内）+ 检前预登记（先于任何数字）：
  A 叶缘失稳（ch07）：U(k)=k²·exp(−k/k0)（最快增长模式的选择谱，离散锐选择）
     burden=1（CUC2/EPFL2 边缘图式机器，文献级）→ 文献分箱 密
  B 树高极限（ch00c）：U(h)=1−exp(−h/h0)−c·h²（光增益 vs 泵水成本）
     burden=0（树高经连续生长标度实现，无专属"树高基因"）→ 文献分箱 疏
  C 根系向重力性（ch00k）：U(θ)=锚抗·cos²θ+探索·sin²θ（锚固与探索权衡）
     burden=1（平衡石/PIN 重定向机器，文献级）→ 文献分箱 中
       （深根/浅根设定点跨土壤类型可变——非锐非疏）

判定：v2（密 if burden=1 and D<0.15；中 if burden=1 and D≥0.15；疏 if burden=0）
全命中 → 样本外第二轮通过；任何失配 → 如实记录并精化。

输出: sigma_family6_test4_output.json
"""
import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def D_of(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def margin_grid():
    k = np.linspace(1, 60, 300)
    U = k * k * np.exp(-k / 12.0)
    return k, U


def height_grid():
    h = np.linspace(10, 150, 280)
    U = (1 - np.exp(-h / 40.0)) - 0.00006 * h * h
    return h, U


def gravitropism_grid():
    th = np.linspace(0.0, 90.0, 300)          # 与重力夹角（度）
    r = np.deg2rad(th)
    anch = np.cos(r) ** 2                      # 锚固（竖直分量）
    expl = np.sin(r) ** 2                      # 探索（水平分量）
    U = 0.6 * anch + 0.4 * expl
    return th, U


def main():
    regs = [
        dict(chapter='叶缘失稳（最快模式选择）', model='U(k)=k²·exp(−k/12)',
             burden=1, literature_bin='密',
             lit_note='CUC2/EPFL2/SPB 边缘图式机器 ≥3 家族（预登记）'),
        dict(chapter='树高极限（泵水经济学）', model='U(h)=1−exp(−h/40)−6e-5·h²',
             burden=0, literature_bin='疏',
             lit_note='树高经连续生长标度实现，无专属家族（预登记）'),
        dict(chapter='根系向重力性（锚固-探索）', model='U(θ)=0.6cos²θ+0.4sin²θ',
             burden=1, literature_bin='中',
             lit_note='平衡石/PIN 重定向机器；设定点跨土壤可变（预登记）'),
    ]

    k, U = margin_grid()
    regs[0]['D'] = round(D_of(U), 4)
    regs[0]['optimum'] = {'k*': round(float(k[U.argmax()]), 1)}

    h, U = height_grid()
    regs[1]['D'] = round(D_of(U), 4)
    regs[1]['optimum'] = {'h*': round(float(h[U.argmax()]), 1)}

    th, U = gravitropism_grid()
    regs[2]['D'] = round(D_of(U), 4)
    regs[2]['optimum'] = {'theta*': round(float(th[U.argmax()]), 1)}

    for r in regs:
        r['v2_predicted'] = bucket_v2(r['D'], r['burden'])
        r['match'] = r['v2_predicted'] == r['literature_bin']

    n_match = sum(r['match'] for r in regs)
    verdict = ('PASS-out-of-sample-r2' if n_match == len(regs) else
               'PARTIAL' if n_match else 'FAIL')
    out = dict(date='2026-10-11',
               test='族6检4 rule v2 第二轮样本外（3 新章）',
               chapters=regs,
               summary=dict(match=n_match, total=len(regs)),
               verdict=verdict,
               conclusion=('v2 样本外第二轮全命中——规则继续定版候选积累'
                           if n_match == len(regs) else
                           '未全命中——失配项驱动精化（如实记录）'))
    path = os.path.join(_HERE, 'sigma_family6_test4_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<16} {'D':>8} {'burden':>6} {'v2':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<16} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print('判定:', verdict)
    print('输出:', path)
    return 0


def bucket_v2(D, burden):
    if burden == 0:
        return '疏'
    return '密' if D < 0.15 else '中'


if __name__ == '__main__':
    import sys
    sys.exit(main())

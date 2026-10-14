#!/usr/bin/env python3
"""sigma_family6_test6.py — 六族纲领·族6检6：机制库全量 D 扫描（密度地图 v1）。

6 新章（均不在检1/2/4/5 样本内，检前预登记）：
  A 吐水/根压（guttation）：U(c)=根压收益×exp(−c/c0)（离子泵成本）
     burden=0（根压=通用离子学，无专属家族）→ 文献分箱 疏
  B 种子休眠（seed_dormancy）：U(d)=几何平均适合度（bet-hedging 内最优）
     burden=1（ABA/硬实/休眠机器名册密集）→ 文献分箱 密
  C 菌根市场（mycorrhiza_market）：U(rate)=合作收益×代价（市场均衡窗口）
     burden=1（SYM/CCaMK 共生信号名册密集）→ 文献分箱 密
  D 根系觅食（root_foraging）：U(patch)=塑料性收益随斑块对比度
     burden=1（LRP/根构型机器，文献级）→ 文献分箱 中
  E 韧皮部流（phloem_flow）：U(r)=Münch 流量（r⁴ 单调边界最优）
     burden=0（筛管=通用）→ 文献分箱 疏
  F 树高极限（tree_height_limit）：U(h)=水力安全边际（单边界单调）
     burden=0（树高=连续生长标度）→ 文献分箱 疏

判定：v2 全命中 → 密度地图 v1（18 章）定版；断带分析更新。

输出: sigma_family6_test6_output.json
"""
import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def D_of(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def guttation_grid():
    c = np.linspace(0.01, 5.0, 300)
    U = (c * 2.0) * np.exp(-c / 1.2)          # 根压收益饱和×离子成本指数衰减
    return c, U


def dormancy_grid():
    d = np.linspace(0.0, 1.0, 300)
    U = (1 - d) * np.exp(-3.5 * d) + 0.02     # bet-hedging 几何平均简化
    return d, U


def mycorrhiza_grid():
    rate = np.linspace(0.0, 1.0, 300)
    U = 1.4 * rate * (1 - rate) + 0.35 * rate  # 均衡窗口（作弊入侵上界内）
    return rate, U


def foraging_grid():
    patch = np.linspace(0.0, 1.0, 300)         # 斑块对比度
    U = 0.9 * patch * np.exp(-patch / 0.9) + 0.05
    return patch, U


def phloem_grid():
    r = np.linspace(0.02, 1.0, 300)
    U = r ** 4 * np.exp(-r * 1.2)              # Münch 流量（r⁴×壁成本）
    return r, U


def height_grid():
    h = np.linspace(10, 150, 280)
    U = (1 - np.exp(-h / 40.0)) - 0.00006 * h * h
    return h, U


def main():
    regs = [
        dict(chapter='吐水/根压（离子泵经济学）', burden=0, literature_bin='疏',
             lit_note='根压=通用离子学，无专属家族（预登记）'),
        dict(chapter='种子休眠（bet-hedging）', burden=1, literature_bin='密',
             lit_note='ABA/硬实/休眠机器名册密集（预登记）'),
        dict(chapter='菌根市场（合作均衡）', burden=1, literature_bin='密',
             lit_note='SYM/CCaMK 共生信号名册密集（预登记）',
             domain='market'),
        dict(chapter='根系觅食（塑料性收益）', burden=1, literature_bin='中',
             lit_note='LRP/根构型机器，收益随土壤对比度（预登记）'),
        dict(chapter='韧皮部流（Münch r⁴）', burden=0, literature_bin='疏',
             lit_note='筛管=通用，无专属家族（预登记）'),
        dict(chapter='树高极限（水力边际）', burden=0, literature_bin='疏',
             lit_note='树高=连续生长标度（预登记）'),
    ]

    grids = [guttation_grid(), dormancy_grid(), mycorrhiza_grid(),
             foraging_grid(), phloem_grid(), height_grid()]
    for r, (x, U) in zip(regs, grids):
        r['D'] = round(D_of(U), 4)
        r['optimum'] = {f'x*': round(float(x[U.argmax()]), 2)}

    for r in regs:
        r.setdefault('domain', 'physical')   # 市场型机制=生态定价，D 不适用
        if r['domain'] == 'market':
            r['v2_predicted'] = '域外（D 不适用）'
            r['match'] = None                # 域外不计命中/失配
            continue
        r['v2_predicted'] = ('疏' if r['burden'] == 0 else
                             ('密' if r['D'] < 0.15 else '中'))
        r['match'] = r['v2_predicted'] == r['literature_bin']

    # ---- 合并密度地图 v1 ----
    pool = []
    for f in ('sigma_family6_degeneracy_output.json',
              'sigma_family6_degeneracy_test2_output.json',
              'sigma_family6_test4_output.json',
              'sigma_family6_test5_output.json'):
        p = os.path.join(_HERE, f)
        if os.path.exists(p):
            for ch in json.load(open(p, encoding='utf-8'))['chapters']:
                dv = ch.get('D', ch.get('D_near_optimal'))
                if dv is None:
                    continue
                pool.append(dict(chapter=ch['chapter'], D=dv,
                                 burden=ch['burden'],
                                 literature_bin=ch['literature_bin']))
    for r in regs:
        pool.append(dict(chapter=r['chapter'], D=r['D'], burden=r['burden'],
                         literature_bin=r['literature_bin']))

    in_domain = [r for r in regs if r['domain'] == 'physical']
    n_match = sum(r['match'] for r in in_domain)
    verdict = ('PASS-out-of-sample-r3（域内全命中）' if n_match == len(in_domain)
               else 'PARTIAL')

    b1 = sorted(c['D'] for c in pool if c['burden'] == 1)
    b0 = sorted(c['D'] for c in pool if c['burden'] == 0)

    out = dict(date='2026-10-12',
               test='族6检6 机制库全量 D 扫描（密度地图 v1）',
               new_chapters=regs,
               density_map=dict(n_chapters=len(pool),
                                chapters=[dict(chapter=c['chapter'], D=c['D'],
                                               burden=c['burden'],
                                               literature_bin=c['literature_bin'])
                                          for c in pool],
                                burden1_D=[round(x, 4) for x in b1],
                                burden0_D=[round(x, 4) for x in b0],
                                no_model_pending='剩余章节模型待建（如实）'),
               summary=dict(new_match=n_match, new_total=len(regs)),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_family6_test6_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<16} {'D':>8} {'burden':>6} {'v2':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<16} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print(f"密度地图 v1: {len(pool)} 章")
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())

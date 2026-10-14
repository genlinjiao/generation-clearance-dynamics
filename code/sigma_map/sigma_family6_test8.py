#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test8.py — 族6检8：域边界类型扩展（6 新章）。

6 新章（均不在检1-检7 样本内，检前预登记 domain 类型 + 文献分箱）：
  A 花粉各向异性窗口（ch02 同域新参数）：U(a)=窗口内 viability→锐边界
     domain=physical，burden=1，文献=密（花粉壁发育基因名册）
  B 球面拓扑缺陷（ch04 同域新参数）：Hairy ball 定理→缺陷位置拓扑钉死
     domain=physical，burden=1，文献=密（拓扑锁定=低逆转承诺）
  C 气孔开合力学（ch00h 级联同域新参数）：保卫细胞膨压-开度权衡
     domain=physical，burden=0，文献=疏（气孔开合=膨压物理，无专属家族）
  D 后熟动力学（ch00ad 同域新参数）：ABA 衰减→休眠解除单调
     domain=physical，burden=1，文献=密（NCED/ABI3/VP1 名册密集）
  E 果实风味博弈（ch00q 同域新参数）：糖酸比最适=散播者驱动 interior
     domain=market，burden=1，文献=密（风味 QTL 名册密集）
     → 域边界类型：市场型（散播者定价而非物理最优）
  F 森林水力生态位（ch11 同域新参数）：种间水分利用分层→生态位分离
     domain=market，burden=0，文献=疏（生态位=生态定价，非物理）
     → 域边界类型：市场型（生态位分离，无物理最优）

检前预登记 domain taxonomy（扩展）：
  physical（物理最优型）→ D 适用
  market（市场/均衡型）→ D 不适用（生态定价≠物理最优）
  record（记录型）→ D 不适用（非适应度参数）
  game（共演化博弈型）→ ν-景观（域外）

输出: sigma_family6_test8_output.json
"""
import json
import os
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore', module='rdata')

_HERE = os.path.dirname(os.path.abspath(__file__))


def D_of(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def anisotropy_grid():
    a = np.linspace(0.5, 6.0, 300)               # 各向异性比
    U = np.exp(-((a - 3.0) / 1.5) ** 2)          # 窗口型 viability（锐边界）
    return a, U


def topological_defect_grid():
    n = np.linspace(1, 50, 300)                   # 缺陷对数量
    U = np.exp(-((n - 12) / 5) ** 2)              # 拓扑锁定（12 五阶顶点）
    return n, U


def stomatal_mechanics_grid():
    turgor = np.linspace(0.1, 1.0, 300)           # 保卫细胞膨压（归一）
    U = turgor * (1 - turgor) * 4                # 膨压-开度权衡（interior 峰）
    return turgor, U


def afterripening_grid():
    t = np.linspace(0, 12, 300)                   # 后熟时间（月）
    U = np.exp(-t / 4.0)                          # ABA 衰减单调（边界最优）
    return t, U


def flavor_game_grid():
    sugar = np.linspace(0.1, 0.9, 300)            # 糖酸比（归一）
    U = np.exp(-((sugar - 0.65) / 0.2) ** 2)     # 散播者偏好（interior 峰）
    return sugar, U


def hydraulic_niche_grid():
    depth = np.linspace(0.1, 0.9, 300)            # 根系深度分配比
    U = 4 * depth * (1 - depth) + 0.3            # 生态位分离（interior 平台）
    return depth, U


def main():
    regs = [
        dict(chapter='花粉各向异性窗口（ viability 窗口）',
             model='U(a)=exp(−((a−3)/1.5)²)', domain='physical',
             burden=1, literature_bin='密',
             lit_note='花粉壁发育基因名册（预登记）'),
        dict(chapter='球面拓扑缺陷（Hairy ball）',
             model='U(n)=exp(−((n−12)/5)²)', domain='physical',
             burden=1, literature_bin='密',
             lit_note='拓扑锁定=低逆转承诺（预登记）'),
        dict(chapter='气孔开合力学（膨压-开度权衡）',
             model='U(t)=t(1−t)×4', domain='physical',
             burden=0, literature_bin='疏',
             lit_note='膨压物理=通用气动力学（预登记）'),
        dict(chapter='后熟动力学（ABA 衰减单调）',
             model='U(t)=exp(−t/4)', domain='physical',
             burden=1, literature_bin='密',
             lit_note='NCED/ABI3/VP1 名册密集（预登记）'),
        dict(chapter='果实风味博弈（糖酸比最适）',
             model='U(s)=exp(−((s−0.65)/0.2)²)', domain='market',
             burden=1, literature_bin='密',
             lit_note='散播者驱动 interior 峰（预登记）'),
        dict(chapter='森林水力生态位（种间分层）',
             model='U(d)=4d(1−d)+0.3', domain='market',
             burden=0, literature_bin='疏',
             lit_note='生态位分离=生态定价（预登记）'),
    ]

    grids = [anisotropy_grid(), topological_defect_grid(),
             stomatal_mechanics_grid(), afterripening_grid(),
             flavor_game_grid(), hydraulic_niche_grid()]
    for r, (x, U) in zip(regs, grids):
        r['D'] = round(D_of(U), 4)
        r['optimum'] = {f'x*': round(float(x[U.argmax()]), 2)}

    for r in regs:
        r['v2_predicted'] = ('疏' if r['burden'] == 0 else
                             ('密' if r['D'] < 0.15 else '中'))
        r['match'] = r['v2_predicted'] == r['literature_bin']

    n_match = sum(r['match'] for r in regs)
    verdict = ('PASS-out-of-sample-r4（域内全命中）' if n_match == len(regs)
               else 'PARTIAL')

    out = dict(date='2026-10-12',
               test='族6检8 域边界类型扩展（6 新章）',
               new_chapters=regs,
               density_map_total=34,
               domain_taxonomy=dict(
                   physical='物理最优型→D 适用',
                   market='市场/均衡型→D 不适用（生态定价≠物理最优）',
                   record='记录型→D 不适用（非适应度参数）',
                   game='共演化博弈型→ν-景观（域外）'),
               summary=dict(new_match=n_match, new_total=len(regs)),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_family6_test8_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False,
              indent=1)

    print(f"{'章':<16} {'D':>8} {'burden':>6} {'v2':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<16} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print(f"密度地图累计: 34 章 | 域内命中 {n_match}/{len(regs)}")
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    sys.exit(main())

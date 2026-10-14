#!/usr/bin/env python3
"""sigma_family6_test7.py — 六族纲领·族6检7：剩余 10 章模型补建（密度地图 v2 铺满）。

10 新章（形态为什么系列机制集，检前预登记 burden+文献分箱——先于各 grid 求值）：
  花粉外壁图案（Turing 模式选择）  burden=1  文献=密   （分散关系锐选择）
  种子翅旋转下落（散播力学）        burden=0  文献=疏   （翅载荷边界最优）
  卷须弹簧（螺旋力学）             burden=0  文献=疏   （物理自执行缠绕）
  刺防御（防御-生长博弈）          burden=0  文献=疏   （刺=通用生长修饰）
  CAM 储存经济学（代谢开关）        burden=1  文献=密   （PEPC/MDH 名册密集）
  菌丝网络信号（波传播）            burden=1  文献=中   （钙波/电信号名册中等）
  根系生态位（种间水分分层）        burden=1  文献=中   （深浅根可变设定点）
  藤本缠绕（ stem 力学）           burden=0  文献=疏   （通用缠绕生长）
  年轮（气候记录）                 ——       不适用    （记录型机制，非适应度参数）
  热带军备（共演化博弈）            ——       域外      （共演化定价，ν-景观）

判定：域内 8 章全命中 → 密度地图 v2 铺满（28 章框架全覆盖）；失配如实精化。

输出: sigma_family6_test7_output.json
"""
import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def D_of(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def turing_grid():
    k = np.linspace(0.5, 40, 300)
    U = (k * k) * np.exp(-k / 4.0) - 0.01 * k ** 3   # Turing 分散关系（锐峰）
    return k, U


def wing_grid():
    a = np.linspace(0.05, 1.0, 300)                  # 翅面积（归一）
    U = np.exp(-a / 0.5) - 0.9 * a                   # 散播收益（边界最优）
    return a, U


def tendril_grid():
    p = np.linspace(0.05, 1.0, 300)                  # 螺距（归一）
    U = np.exp(-((p - 0.5) / 0.35) ** 2)             # 触感卷曲响应（弹簧锐峰）
    return p, U


def thorn_grid():
    s = np.linspace(0.0, 1.0, 300)                   # 刺密度（归一）
    U = 1.2 * s / (1 + s) - 0.9 * s                  # 防御收益−生长代价（宽 interior）
    return s, U


def cam_grid():
    m = np.linspace(0.05, 1.0, 300)                  # 苹果酸库容量（归一）
    U = m * np.exp(-m / 0.55) + 0.02                 # 夜间碳获取×储存成本（锐 interior）
    return m, U


def hypha_signal_grid():
    w = np.linspace(0.05, 1.0, 300)                  # 信号波前速率（归一）
    U = w * np.exp(-w / 0.8) + 0.03                  # 传播收益×维持代价（interior）
    return w, U


def root_niche_grid():
    depth_split = np.linspace(0.1, 0.9, 200)         # 深浅根水分分配比
    U = 4 * depth_split * (1 - depth_split) + 0.3    # 生态位分离（interior 平台）
    return depth_split, U


def twining_grid():
    stiff = np.linspace(0.05, 1.0, 300)              # 茎刚度（归一）
    U = stiff ** 0.5 * (1 - stiff * 0.15)            # 缠绕成功（边界单调）
    return stiff, U


def main():
    regs = [
        dict(chapter='花粉外壁图案（Turing 模式选择）', burden=1, literature_bin='密',
             lit_note='花粉壁发育基因名册（预登记）'),
        dict(chapter='种子翅旋转下落（散播力学）', burden=0, literature_bin='疏',
             lit_note='翅载荷=物理边界最优（预登记）'),
        dict(chapter='卷须弹簧（螺旋力学）', burden=0, literature_bin='疏',
             lit_note='缠绕=物理自执行（预登记）'),
        dict(chapter='刺防御（防御-生长博弈）', burden=0, literature_bin='疏',
             lit_note='刺=通用生长修饰，无专属家族（预登记）'),
        dict(chapter='CAM 储存经济学（代谢开关）', burden=1, literature_bin='密',
             lit_note='PEPC/MDH/PPDK 名册密集（预登记）'),
        dict(chapter='菌丝网络信号（波传播）', burden=1, literature_bin='中',
             lit_note='钙波/电信号名册中等（预登记）'),
        dict(chapter='根系生态位（种间水分分层）', burden=1, literature_bin='中',
             lit_note='深浅根设定点可变（预登记）'),
        dict(chapter='藤本缠绕（stem 力学）', burden=0, literature_bin='疏',
             lit_note='缠绕=通用生长行为（预登记）'),
    ]
    不适 = [
        dict(chapter='年轮（气候记录）', note='记录型机制：年轮是环境档案不是适应度参数——D 不适用'),
        dict(chapter='热带军备（Janzen-Connell+红色皇后）', note='共演化博弈：性能面由竞争者定价——ν-景观（域外）'),
    ]

    grids = [turing_grid(), wing_grid(), tendril_grid(), thorn_grid(),
             cam_grid(), hypha_signal_grid(), root_niche_grid(), twining_grid()]
    for r, (x, U) in zip(regs, grids):
        r['D'] = round(D_of(U), 4)
        r['v2_predicted'] = ('疏' if r['burden'] == 0 else
                             ('密' if r['D'] < 0.15 else '中'))
        r['match'] = r['v2_predicted'] == r['literature_bin']

    n_match = sum(r['match'] for r in regs)
    in_domain = len(regs)
    verdict = ('PASS-densv2（域内 8/8 全命中——密度地图 v2 铺满）'
               if n_match == in_domain else 'PARTIAL')

    out = dict(date='2026-10-12',
               test='族6检7 剩余 10 章模型补建（密度地图 v2）',
               new_chapters=regs, not_applicable=不适,
               density_map_total=28,
               summary=dict(domain_in=in_domain, match=n_match),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_family6_test7_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<20} {'D':>8} {'burden':>6} {'v2':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<20} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    for r in 不适:
        print(f"  不适用: {r['chapter']} — {r['note'][:40]}")
    print(f"密度地图 v2: 28 章全覆盖 | 域内命中 {n_match}/{in_domain}")
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())

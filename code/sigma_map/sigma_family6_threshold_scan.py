#!/usr/bin/env python3
"""sigma_family6_threshold_scan.py — 六族纲领·族6检3：阈值/ε 敏感性扫描。

检验内容：rule v2 的两个自由参数是否驱动结论——
  1. 阈值 t 扫描：D 分界 0.15 ∈ [0.05,0.30] 网格上，6 章判定翻转计数；
  2. ε 扫描：近优集定义 ε=5% 改为 2%/10% 重算 D，看判定稳定性。
稳定性判据（检前预登记）：t ∈ [0.10,0.20] 内零翻转 且 ε 三档下无章判定改变
→ ROBUST；仅 t 或仅 ε 敏感 → 列出敏感章；两者都敏感 → SENSITIVE。
数据：两轮检验脚本模型函数重算多 ε 的 D（U 取各模型返回元组指定索引）。

工程教训（本脚本自身）：U 在返回元组中的索引因模型而异（1D 三元组在 [1]，
2D 三元组在 [2]）——用显式 u_idx 字段，禁止 burden 槽复用。

输出: sigma_family6_threshold_scan_output.json
"""
import json
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def _load_models():
    """(名称, 网格函数, U 在返回元组中的索引, burden, 文献分箱)。"""
    import sigma_family6_degeneracy as t1
    import sigma_family6_degeneracy_test2 as t2
    return [
        ('图案形成-叶序', lambda: t1.phyllotaxis_grid(), 1, 1, '密'),
        ('欧拉屈曲-茎中空', lambda: t1.stem_hollow_grid(), 1, 0, '疏'),
        ('薄板力学-叶片平展', lambda: t1.leaf_flat_grid(), 2, 1, '密'),
        ('花对称（两侧化）', lambda: t2.flower_grid(), 1, 1, '中'),
        ('输运失稳-木质部栓塞', lambda: t2.embolism_grid(), 1, 0, '疏'),
        ('散播-果实爆裂', lambda: t2.ejection_grid(), 1, 0, '疏'),
    ]


def D_of(U, eps):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean())


def bucket_v2(D, burden, t):
    if burden == 0:
        return '疏'
    return '密' if D < t else '中'


def main():
    chapters = []
    for name, grid_fn, u_idx, burden, lit in _load_models():
        grids = grid_fn()
        U = grids[u_idx]
        chapters.append(dict(chapter=name, burden=burden, lit=lit,
                             D_e02=round(D_of(U, 0.02), 4),
                             D_e05=round(D_of(U, 0.05), 4),
                             D_e10=round(D_of(U, 0.10), 4)))

    thresholds = [round(0.05 + 0.01 * i, 2) for i in range(26)]
    scan = []
    for t in thresholds:
        flips = []
        for ch in chapters:
            pred = bucket_v2(ch['D_e05'], ch['burden'], t)
            base = bucket_v2(ch['D_e05'], ch['burden'], 0.15)
            if pred != base:
                flips.append(ch['chapter'])
        scan.append(dict(threshold=t, n_flip=len(flips), flipped=flips))

    stable_t = all(s['n_flip'] == 0 for s in scan if 0.10 <= s['threshold'] <= 0.20)

    eps_flip = []
    for ch in chapters:
        for e, key in ((0.02, 'D_e02'), (0.10, 'D_e10')):
            if bucket_v2(ch[key], ch['burden'], 0.15) != \
                    bucket_v2(ch['D_e05'], ch['burden'], 0.15):
                eps_flip.append(dict(chapter=ch['chapter'], eps=e,
                                     D=ch[key]))

    if stable_t and not eps_flip:
        verdict = 'ROBUST'
    elif stable_t:
        verdict = 'STABLE_T_ONLY'
    else:
        verdict = 'SENSITIVE'

    out = {
        'date': '2026-10-11',
        'test': '族6检3 rule v2 阈值/ε 敏感性扫描（6 章）',
        'chapters': chapters,
        'threshold_scan': scan,
        'eps_flip': eps_flip,
        'verdict': verdict,
        'conclusion': ('t∈[0.10,0.20] 零翻转且 ε 不敏感——v2 结论对参数稳健'
                       if verdict == 'ROBUST' else
                       '存在敏感章——边界情形如实列出（理论生长点）'),
    }
    path = os.path.join(_HERE, 'sigma_family6_threshold_scan_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    for ch in chapters:
        print(f"{ch['chapter']:<16} D(2%)={ch['D_e02']:<8} D(5%)={ch['D_e05']:<8} "
              f"D(10%)={ch['D_e10']:<8} burden={ch['burden']} 文献={ch['lit']}")
    flips_t = [(s['threshold'], s['flipped']) for s in scan if s['n_flip']]
    print('翻转点:', flips_t if flips_t else 't∈[0.05,0.30] 全程零翻转')
    print('ε 翻转:', eps_flip if eps_flip else '无')
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
#!/usr/bin/env python3
"""sigma_family5_migration.py — 六族纲领·族5检1：VND7 迁移剂量曲线（纯缓存重分析）。

检验内容（纲领 §四·族5 首检）：重复基因年龄×约束的"迁移-固结"时序，用跨物种
快照的剂量曲线代理——VND7 拷贝数（剂量层承载进度）× perc_id（编码分化程度）。

数据：phase_i_output.json（101 物种 VND7 copies + perc_id_max/mean，已缓存零新拉取）。

检前预登记（先于任何数字）：
  1. 剂量曲线：按拷贝数分桶（1 / 2 / 3 / ≥4），perc_id_mean 中位数应随拷贝数
     单调下降（拷贝越多→直系同源越分化=迁移进行中）；
  2. 均值-最大间隙：高拷贝类的 perc_id_max−perc_id_mean 间隙应更大
     （种内拷贝分化=亚功能化签名）；
  3. 判定：Mann-Whitney（1 拷贝 vs ≥3 拷贝，perc_id_mean）p<0.05 且方向负
     → PASS-directional；仅方向负 → 方向性一致（弱证据）；无差/反 → 未通过。

诚实边界：跨物种横截面代理，无逐种 WGD 定年——曲线是快照不是时间曲线；
perc_id 是对拟南芥参考的深时分歧（跨属 ~44-48%），拷贝效应是二阶量。

输出: sigma_family5_migration_output.json
"""
import json
import os

import numpy as np

try:
    from scipy import stats as sps
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

_HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    pi = json.load(open(os.path.join(_HERE, 'stomata_loop', 'phase_i_output.json'),
                        encoding='utf-8'))
    sp_list = pi['genes']['VND7']['species']
    copies = np.array([s['copies'] for s in sp_list])
    pid_mean = np.array([s['perc_id_mean'] for s in sp_list])
    pid_max = np.array([s['perc_id_max'] for s in sp_list])
    n = len(sp_list)

    # 1. 剂量曲线
    buckets = {'1': copies == 1, '2': copies == 2, '3': copies == 3,
               '≥4': copies >= 4}
    curve = {}
    for name, mask in buckets.items():
        if mask.sum() == 0:
            continue
        curve[name] = dict(
            n=int(mask.sum()),
            perc_id_mean_median=round(float(np.median(pid_mean[mask])), 2),
            perc_id_max_median=round(float(np.median(pid_max[mask])), 2),
            gap_median=round(float(np.median(pid_max[mask] - pid_mean[mask])), 2))

    # 2. 均值-最大间隙随拷贝数
    gap = pid_max - pid_mean
    rho_gap, p_gap = (sps.spearmanr(copies, gap) if HAVE_SCIPY else (None, None))

    # 3. MW 检验（1 拷贝 vs ≥3 拷贝）
    g1 = pid_mean[copies == 1]
    g3 = pid_mean[copies >= 3]
    if HAVE_SCIPY and len(g1) > 2 and len(g3) > 2:
        u, p_mw = sps.mannwhitneyu(g1, g3, alternative='greater')
        mw = dict(n1=int(len(g1)), n3=int(len(g3)), p=round(float(p_mw), 5),
                  median_1=round(float(np.median(g1)), 2),
                  median_3=round(float(np.median(g3)), 2),
                  direction='negative' if np.median(g1) > np.median(g3) else 'positive')
    else:
        mw = dict(note='样本不足')

    rho_mean, p_mean = (sps.spearmanr(copies, pid_mean) if HAVE_SCIPY else (None, None))

    trend_negative = (mw.get('direction') == 'negative')
    significant = isinstance(mw.get('p'), float) and mw.get('p', 1) < 0.05
    if trend_negative and significant:
        verdict = 'PASS-directional'
    elif trend_negative:
        verdict = '方向性一致（弱证据）'
    else:
        verdict = '未通过'

    out = {
        'date': '2026-10-11',
        'test': '族5检1 VND7 迁移剂量曲线（phase_i 缓存 101 物种重分析）',
        'prereg': {'dose_curve': 'perc_id_mean 中位数随拷贝数单调下降',
                   'gap_signature': 'perc_id_max−perc_id_mean 间隙随拷贝数增大',
                   'verdict_rule': 'MW p<0.05 且方向负→PASS；仅方向负→弱证据；否则未通过'},
        'n_species': n,
        'dose_curve': curve,
        'mw_1_vs_3plus': mw,
        'spearman_copies_vs_percid_mean': dict(rho=round(float(rho_mean), 3),
                                               p=round(float(p_mean), 4)),
        'spearman_copies_vs_gap': dict(rho=round(float(rho_gap), 3),
                                       p=round(float(p_gap), 4)),
        'verdict': verdict,
        'conclusion': ('拷贝数增加伴随直系同源分化加深——迁移进行中（快照代理）'
                       if verdict.startswith('PASS') else
                       '方向性支持或未通过——见 dose_curve/mw'),
        'honest_note': '横截面快照代理，无逐种 WGD 定年；perc_id 为对 AT 深时分歧，拷贝效应为二阶量',
    }
    path = os.path.join(_HERE, 'sigma_family5_migration_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print('剂量曲线（perc_id_mean 中位数）:')
    for name, c in curve.items():
        print(f"  copies={name:<3} n={c['n']:<3} mean中位={c['perc_id_mean_median']} "
              f"max中位={c['perc_id_max_median']} 间隙={c['gap_median']}")
    print('MW (1 vs ≥3):', mw)
    print('Spearman copies~perc_id_mean:', out['spearman_copies_vs_percid_mean'])
    print('Spearman copies~gap:', out['spearman_copies_vs_gap'])
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())

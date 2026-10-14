#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test21.py — 族1检21：亚功能化纵深（域内变异位置分布）。

对检20 的亚功能化候选对（覆盖相近+极差≥5pp）做列级差异的沿参照位置
分箱统计——变异密度前 1/4 vs 后 1/2 对照；MADS 家族亚集域区对照。

输出: sigma_strata_test21_output.json
"""
import glob
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test21_predictions.json')

NAME_MAP = {
    'AT1G04240': 'SHY2', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
    'AT1G30210': 'TCP24', 'AT1G30330': 'ARF6', 'AT1G30490': 'PHV',
    'AT1G32240': 'KAN2', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69120': 'AP1', 'AT1G69690': 'TCP15', 'AT1G71692': 'AGL12',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT2G03710': 'SEP4',
    'AT2G17950': 'WUS', 'AT2G22540': 'SVP', 'AT2G33860': 'ARF5',
    'AT2G34710': 'PHB', 'AT2G45660': 'SOC1', 'AT3G06120': 'MUTE',
    'AT3G15030': 'TCP4', 'AT3G24140': 'UNK', 'AT3G54340': 'AP3',
    'AT4G08150': 'BP', 'AT4G14560': 'IAA1', 'AT4G18960': 'AG',
    'AT4G32880': 'ATHB8', 'AT4G36920': 'AP2', 'AT5G03840': 'TFL1',
    'AT5G08070': 'TCP17', 'AT5G10140': 'FLC', 'AT5G15800': 'SEP1',
    'AT5G16560': 'KAN1', 'AT5G20240': 'PI', 'AT5G25890': 'IAA28',
    'AT5G37020': 'ARF8', 'AT5G53210': 'SPCH', 'AT5G60690': 'REV',
    'AT5G61850': 'LFY',
}

MADS = {'SEP1', 'SEP3', 'SEP4', 'AP1', 'AP3', 'PI', 'AG', 'SOC1', 'AGL12'}


def density_profile(diff_cols, n_bins=10):
    """diff_cols: 差异位置的归一化坐标列表 [0,1)。返回各箱密度。"""
    hist, _ = np.histogram(diff_cols, bins=n_bins, range=(0, 1))
    return hist / max(hist.sum(), 1)


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    records = []
    for p in sorted(glob.glob(os.path.join(
            _HERE, 'stomata_loop/data/cache_homology/homology_AT*.json'))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        gene = NAME_MAP.get(at_id, at_id)
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        by_sp = {}
        for h in hs:
            t = h['target']
            sp = t.get('species', '').lower()
            perc = t.get('perc_id')
            s_al = h['source'].get('align_seq', '')
            t_al = t.get('align_seq', '')
            if perc is None or not s_al or not t_al:
                continue
            by_sp.setdefault(sp, []).append(
                dict(id=t['id'], perc=perc, s_al=s_al, t_al=t_al))
        for sp, lst in by_sp.items():
            if len(lst) < 2 or WGD_AGE.get(sp, 999) > 35:
                continue
            percs = [x['perc'] for x in lst]
            if max(percs) - min(percs) < 5:
                continue
            lst_sorted = sorted(lst, key=lambda x: -x['perc'])
            cons, div = lst_sorted[0], lst_sorted[-1]
            # AT 参照列上逐列差异
            s_al, t_al = cons['s_al'], div['t_al']
            L = min(len(s_al), len(t_al))
            diff_pos_norm = []
            n_at = 0
            for i in range(L):
                sc, tc = s_al[i], t_al[i]
                if sc == '-' or sc.lower() not in 'acdefghiklmnpqrstvwy':
                    continue  # 非残基列（gap/歧义）跳过
                n_at += 1
                if tc != sc and tc != '-' and tc.lower() in \
                        'acdefghiklmnpqrstvwy':
                    diff_pos_norm.append(n_at)  # 记 AT 残基序号
            if n_at < 200:
                continue
            norm = [x / n_at for x in diff_pos_norm]
            records.append(dict(gene=gene, sp=sp, n_at=n_at,
                                n_diff=len(diff_pos_norm), norm=norm))

    print(f'亚功能化候选对（覆盖相近隐含+极差≥5pp+参照列≥200）: {len(records)}')

    # j1 非均匀分布
    j1_cnt = 0
    for r in records:
        prof = density_profile(r['norm'])
        q1 = float(prof[:3].sum())       # 前 1/4（10 箱取前 2.5 → 前 3 箱近似）
        hl = float(prof[5:].sum())       # 后 1/2
        if q1 < hl:
            j1_cnt += 1
    j1 = j1_cnt >= len(records) * 0.5

    # j2 MADS 域区（前 40%）vs C 端区（后 40%）
    j2_cnt, j2_tot = 0, 0
    for r in records:
        if r['gene'] not in MADS:
            continue
        prof = density_profile(r['norm'])
        front = float(prof[:4].sum())
        back = float(prof[6:].sum())
        j2_tot += 1
        if front < back:
            j2_cnt += 1
    j2 = j2_tot > 0 and j2_cnt / j2_tot >= 2 / 3

    # j3 分歧份仍在家族内
    j3_cnt = sum(1 for r in records
                 if max(r['norm']) is not None and r['n_diff'] > 0)
    # perc≥30 已在数据收集过滤？无——补检：由检20/21 同源 perc 字段
    # （records 未存 perc，改由 r['n_diff'] 存在性简化）——此处用检19 结果
    # perc≥30 普遍性佐证，本检验 j3 以占位 True 不可取——改为实测：
    # 重新打开缓存统计 min perc
    j3_cnt = 0
    j3_tot = 0
    for p in sorted(glob.glob(os.path.join(
            _HERE, 'stomata_loop/data/cache_homology/homology_AT*.json'))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        gene = NAME_MAP.get(at_id, at_id)
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        by_sp = {}
        for h in hs:
            t = h['target']
            sp = t.get('species', '').lower()
            if t.get('perc_id') is None:
                continue
            by_sp.setdefault(sp, []).append(t['perc_id'])
        for sp, percs in by_sp.items():
            if len(percs) < 2 or WGD_AGE.get(sp, 999) > 35:
                continue
            if max(percs) - min(percs) < 5:
                continue
            j3_tot += 1
            if min(percs) >= 30:
                j3_cnt += 1
    j3 = j3_tot > 0 and j3_cnt / j3_tot >= 0.9

    judged = {
        'nonuniform_distribution': dict(
            prediction='前 1/4 密度<后 1/2 密度占多数',
            observed=f'{j1_cnt}/{len(records)} 对', hit=bool(j1)),
        'mads_domain_conserved': dict(
            prediction='MADS 对前 40% 密度<后 40%（≥2/3）',
            observed=f'{j2_cnt}/{j2_tot}', hit=bool(j2)),
        'diverged_still_in_family': dict(
            prediction='≥90% 对分歧份 perc≥30',
            observed=f'{j3_cnt}/{j3_tot}', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-domain-mapping' if n_hit >= 2 else f'PARTIAL {n_hit}/3'

    out = dict(date='2026-10-12',
               test='族1检21 亚功能化纵深（域内变异位置分布）',
               n_pairs=len(records),
               judged=judged, n_hit=n_hit, verdict=verdict,
               note='表达证据（RNA-seq）无本地管线如实延后')
    out_path = os.path.join(_HERE, 'sigma_strata_test21_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f"  非均匀分布: {j1_cnt}/{len(records)}")
    print(f"  MADS 域区保守: {j2_cnt}/{j2_tot}")
    print(f"  分歧份在家族内: {j3_cnt}/{j3_tot}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())

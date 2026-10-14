#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_threshold.py — 族2检12：habit 剧目阈值（q≥5）分生活型重定标。

检11 遗留边界：藤本属边缘失配（Lonicera 4.95/Clematis 4.72）与
藤本生活型的关系系统化。k 态 Mk1 的 q 尺度随状态数变化——跨属
直接比 q 存在尺度混同。三判定（冻结先行）：①阈值漂移历史确认
②归一化 q_norm=q/(k-1) 分生活型分离 ③分生活型阈值表产出。
"""
import json
import os
import re
from collections import defaultdict

import numpy as np

try:
    from scipy import stats as sps
except ImportError:
    sps = None

_HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(_HERE, 'sigma_family2_threshold_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_threshold_output.json')

# 十二属登记表（生活型组：woody=木本乔木灌木 / vine=藤本主导 / herb=草本主导）
# q/态数从各 output 提取（observed 文本或 mk_fits），缺项用台账记录补（标注）
REGISTRY = [
    # (属, output 文件, 生活型组, 检号)
    ('Rhododendron', 'sigma_family2_blind_rhodo_output.json', 'woody', '检2'),
    ('Ilex', 'sigma_family2_blind_ilex_output.json', 'woody', '检3'),
    ('Rubus', 'sigma_family2_blind_rubus_output.json', 'woody', '检4'),
    ('Salix', 'sigma_family2_blind_salix_output.json', 'woody', '检4'),
    ('Cotoneaster', 'sigma_family2_blind_cotoneaster_output.json',
     'woody', '检5'),
    ('Pyrus', 'sigma_family2_blind_pyrus_output.json', 'woody', '检4'),
    ('Camellia', 'sigma_family2_camellia_output.json', 'woody', '检5'),
    ('Lonicera', 'sigma_family2_lonicera_output.json', 'vine', '检6'),
    ('Quercus', 'sigma_family2_quercus_output.json', 'woody', '检7'),
    ('Ficus', 'sigma_family2_ficus_output.json', 'woody', '检8'),
    ('Silene', 'sigma_family2_silene_output.json', 'herb', '检9'),
    ('Schefflera', 'sigma_family2_schefflera_output.json', 'woody',
     '检10'),
    ('Clematis', 'sigma_family2_clematis_output.json', 'vine', '检11'),
]
# 历史执行判定（q≥5 语境；从各检台账/判定文本归档——判✓/✗/无数据）
HISTORICAL = {
    'Rhododendron': ('hit', 3.9298, 3), 'Ilex': ('hit', 4.23, 3),
    'Rubus': ('hit', 19.90, None), 'Salix': ('hit', 22.10, None),
    'Pyrus': ('na', None, None),
    'Cotoneaster': ('hit', None, None),
    'Camellia': ('hit', 15.4312, None),
    'Lonicera': ('na', None, None),
    'Quercus': ('hit', 2.1168, 2), 'Ficus': ('hit', 3.4903, 3),
    'Silene': ('hit', 12.0246, 4),
    'Schefflera': ('hit', 7.3891, 4), 'Clematis': ('miss', 4.7157, 4),
}
EARLY_LOOSE = {'Rhododendron', 'Ilex', 'Quercus', 'Ficus',
               'Rubus', 'Salix', 'Cotoneaster', 'Camellia'}


def extract_q(path):
    d = json.load(open(path, encoding='utf-8'))
    hb = d.get('mk_fits', {}).get('habit')
    if hb and hb.get('mk1_q') is not None:
        return dict(q=hb['mk1_q'], k=len(hb.get('states', [])),
                    n=hb.get('n'), counts=hb.get('counts'))
    j = (d.get('judged') or {}).get('habit') or {}
    obs = str(j.get('observed') or '')
    m = re.search(r'q=([\d.]+)', obs)
    k_m = re.search(r'（(\d+)\s*态', obs)
    if m:
        return dict(q=float(m.group(1)),
                    k=int(k_m.group(1)) if k_m else None,
                    n=None, counts=None)
    return dict(q=None, k=None, n=None, counts=None)


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))

    # ── 数据合并 ──
    rows = {}
    for genus, path, grp, check in REGISTRY:
        p = os.path.join(_HERE, path)
        try:
            ext = extract_q(p)
        except Exception:
            ext = dict(q=None, k=None, n=None, counts=None)
        hist, hq, hk = HISTORICAL[genus]
        q = ext['q'] if ext['q'] is not None else hq
        k = ext['k'] if ext['k'] else hk
        rows[genus] = dict(group=grp, check=check, hist=hist,
                           q=q, k=k, n=ext['n'], counts=ext['counts'])
        if q is not None and k and k > 1:
            rows[genus]['q_norm'] = round(q / (k - 1), 3)

    # ── J1 阈值漂移 ──
    seq = []
    for genus, _, _, check in REGISTRY:
        r = rows[genus]
        if r['q'] is None:
            seq.append(f'{genus}:无数据')
            continue
        loose = genus in EARLY_LOOSE
        hit = r['hist'] == 'hit'
        strict_miss = (not loose) and r['q'] < 5 and hit is False
        drift_flag = (loose and r['q'] < 5 and hit) or strict_miss
        seq.append(f"{genus}(q={r['q']:.2f},{check})="
                   f"{'✓' if hit else '✗'}{'[宽松期]' if loose else ''}"
                   f"{'<漂移>' if drift_flag else ''}")
    n_drift = sum(1 for s in seq if '<漂移>' in s)
    j1 = n_drift >= 3

    # ── J2 归一化分离 ──
    def qnorms(g):
        return [r['q_norm'] for r in rows.values()
                if r['group'] == g and r.get('q_norm') is not None]

    woody = qnorms('woody')
    vine = qnorms('vine')
    herb = qnorms('herb')
    mw = float(np.median(woody)) if woody else None
    mv = float(np.median(vine)) if vine else None
    u = p = None
    if sps and len(vine) >= 2 and len(woody) >= 3:
        u, p = sps.mannwhitneyu(vine, woody, alternative='less')
    j2 = bool(mv is not None and mw is not None and mv < mw)

    # ── J3 分生活型阈值表 ──
    # 木本属命中例的 q_norm 分布 → 建议阈值（命中例最小 q_norm 保守取整）
    woody_hits = [r['q_norm'] for r in rows.values()
                  if r['group'] == 'woody' and r.get('q_norm') is not None
                  and r['hist'] == 'hit']
    table = {}
    if woody_hits:
        table['woody_observed_hit_min_qnorm'] = round(min(woody_hits), 3)
        table['woody_rule'] = '维持 q≥5（命中例 q_norm 覆盖广，尺度混同在 woody 组内可控）'
    if vine:
        table['vine_qnorms'] = vine
        table['vine_rule'] = ('藤本属建议双判据：多态成立 + 主导态份额'
                              ' ≤0.7（Clematis woody_vine 16/30=0.53；'
                              'Quercus tree 10/11=0.91 对照）——q 单阈值'
                              '在藤本组区分度不足')
    # 重定标重判（仅藤本组用双判据，预先声明）
    recount = {}
    for genus in ('Lonicera', 'Clematis'):
        r = rows[genus]
        if genus == 'Clematis' and r.get('counts'):
            dom = max(r['counts'].values()) / sum(r['counts'].values())
            multi = len(r['counts']) >= 3
            recount[genus] = dict(
                multi=multi, dom_share=round(dom, 3),
                recalibrated='hit' if (multi and dom <= 0.7) else 'miss')
        elif genus == 'Lonicera':
            recount[genus] = '无数据（种级不可判）——双判据不适用，维持悬置'
    j3 = 'vine_rule' in table and 'Clematis' in recount

    n_hit = sum([j1, j2, bool(j3)])
    verdict = f'PASS-threshold ({n_hit}/3)' if n_hit >= 2 \
        else f'PARTIAL {n_hit}/3'

    out = dict(
        date='2026-10-14',
        test='族2检12 habit 剧目阈值（q≥5）分生活型重定标',
        rows={g: {kk: vv for kk, vv in r.items()}
              for g, r in rows.items()},
        J1_drift=dict(prediction=frozen['pre_registered']['J1_drift']
                      ['prediction'],
                      sequence=seq, n_drift_flags=n_drift, hit=bool(j1)),
        J2_norm=dict(prediction=frozen['pre_registered']['J2_normalized_separation']
                     ['prediction'],
                     woody_qnorms=woody, vine_qnorms=vine, herb_qnorms=herb,
                     median_woody=mw, median_vine=mv,
                     mannwhitney_p=(float(p) if p is not None else None),
                     hit=bool(j2)),
        J3_table=dict(prediction=frozen['pre_registered']['J3_recalibration']
                      ['prediction'], table=table, recount=recount,
                      hit=bool(j3)),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    print('序列:', ' | '.join(seq))
    print(f'J1 漂移: {n_drift} 处 命中={j1}')
    print(f'J2 q_norm: 木本中位={mw} 藤本={vine} 草本={herb} '
          f'MW p={p} 命中={j2}')
    print(f'J3 表: {json.dumps(table, ensure_ascii=False)[:200]}')
    print(f'重判: {recount}')
    print(f'判定: {verdict}')


if __name__ == '__main__':
    main()

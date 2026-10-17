#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_panorama.py — 属级真盲评阶段性小结（卅八属全景聚合）。
三模式全景+守恒阵营+宪章化谱系+双集分歧点战绩+命中率序列。
纯本地聚合（读全部 *_output.json），零新查询。"""
import glob
import json
import os
import re

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family2_panorama_output.json')

SKIP = ('lambda_panorama', 'sensitivity', 'threshold', 'panorama')
EXCLUDE = {
    'gentiana': '检14 纲领记录 BLOCKED（树上 3/248）——output 文件为计划外产物不入台账',
    'blind_sorbus': 'Sorbus n=2 不计（检15 λ 全景口径）',
}
NAME_MAP = {
    'blind_rhodo': 'Rhododendron', 'blind_ilex': 'Ilex',
    'blind_rubus': 'Rubus', 'blind_salix': 'Salix',
    'blind_cotoneaster': 'Cotoneaster', 'blind_pyrus': 'Pyrus',
    'camellia': 'Camellia', 'sedum': 'Sedum', 'cynanchum': 'Cynanchum', 'dioscorea': 'Dioscorea',
    'carex': 'Carex', 'bupleurum': 'Bupleurum',
}
CONT = ('logL', 'logH')


def regime_class(tname, judged):
    v = judged.get(tname, {})
    r = v.get('regime') or ''
    if 'conserved' in r:
        return 'conserved'
    if 'white_noise' in r:
        return 'white_noise'
    if r.startswith('OU'):
        return 'OU'
    if r.startswith('BM'):
        return 'BM'
    return None  # 悬置/缺失


def main():
    rows = []
    for path in sorted(glob.glob(os.path.join(
            _HERE, 'sigma_family2_*_output.json'))):
        base = os.path.basename(path)
        if any(s in base for s in SKIP):
            continue
        d = json.load(open(path, encoding='utf-8'))
        verdict = d.get('verdict', '')
        if 'BLOCKED' in verdict.upper():
            rows.append(dict(file=base, genus=None,
                             status='BLOCKED', verdict=verdict))
            continue
        key = base.replace('sigma_family2_', '').replace(
            '_output.json', '')
        if key in EXCLUDE:
            rows.append(dict(file=base, genus=None, status='EXCLUDED',
                             verdict=EXCLUDE[key]))
            continue
        genus = NAME_MAP.get(key)
        if not genus:
            m = re.search(r'属\s+(\w+)\s', d.get('test', ''))
            genus = m.group(1) if m else key
        judged = d.get('judged', {})
        fits = d.get('fits', {})
        mk = d.get('mk_fits', {})

        ft_states = mk.get('fruit', {}).get('states', [])
        hb = mk.get('habit', {})
        ls = mk.get('leaf_shape', {})

        rec = dict(
            file=base, genus=genus,
            test=d.get('test', ''),
            verdict=verdict,
            generic=d.get('generic_score'),
            calibrated=d.get('calibrated_score'),
            fruit_singleton=(len(ft_states) == 1),
            fruit_dual=(len(ft_states) == 2),
            fruit_type=(ft_states[0] if len(ft_states) == 1 else
                        ('+'.join(ft_states) if ft_states else None)),
            fruit_default=('默认' in str(judged.get('fruit_type', {}).get(
                'regime', ''))),
            habit_states=hb.get('states'),
            habit_counts=hb.get('counts'),
            habit_q=hb.get('mk1_q'),
            habit_note=hb.get('note'),
            leaf_states=ls.get('states'),
            leaf_n=ls.get('n'),
            leaf_q=ls.get('mk1_q'),
            logL=dict(cls=regime_class('logL', judged),
                      n=fits.get('logL', {}).get('n'),
                      lam=fits.get('logL', {}).get('lambda_hat'),
                      alpha=fits.get('logL', {}).get('alpha_hat'),
                      skipped=fits.get('logL', {}).get('skipped')),
            logH=dict(cls=regime_class('logH', judged),
                      n=fits.get('logH', {}).get('n'),
                      lam=fits.get('logH', {}).get('lambda_hat'),
                      alpha=fits.get('logH', {}).get('alpha_hat'),
                      skipped=fits.get('logH', {}).get('skipped')),
        )
        rows.append(rec)

    ok = [r for r in rows if r.get('genus')]
    blocked = [r for r in rows if r.get('status') in ('BLOCKED',
                                                      'EXCLUDED')]

    # ---- 三模式全景（logL×logH）----
    tri = {}
    for r in ok:
        a, b = r['logL']['cls'], r['logH']['cls']
        if a and b:
            key = '双守恒' if a == b == 'conserved' else (
                '双松散' if a != 'conserved' and b != 'conserved'
                else '分离')
        elif a or b:
            key = '单侧悬置'
        else:
            key = '双侧悬置'
        tri.setdefault(key, []).append(r['genus'])

    # ---- 守恒阵营（所有 conserved 性状判定）----
    conserved = []
    for r in ok:
        for t in CONT:
            if r[t]['cls'] == 'conserved':
                conserved.append(dict(genus=r['genus'], trait=t,
                                      lam=r[t]['lam'],
                                      range_note=''))
    # ---- 命中率序列 ----
    tot_hit = tot_ev = 0
    cal_hit = 0
    series = []
    for r in ok:
        try:
            g, e = map(int, (r['generic'] or '0/0').split('/'))
            c, _ = map(int, (r['calibrated'] or '0/0').split('/'))
        except Exception:
            continue
        tot_hit += g
        tot_ev += e
        cal_hit += c
        series.append(dict(genus=r['genus'], hit=g, ev=e,
                           cum=round(tot_hit / tot_ev, 3)
                           if tot_ev else None))

    # ---- 果型宪章全集 ----
    fruits = {}
    fruits_dual = {}
    for r in ok:
        if r['fruit_singleton']:
            fruits.setdefault(r['fruit_type'], []).append(r['genus'])
        elif r.get('fruit_dual'):
            fruits_dual.setdefault(tuple(r['fruit_type'].split('+'))
                                   if isinstance(r['fruit_type'], str)
                                   else tuple(r['fruit_type']),
                                   []).append(r['genus'])

    # ---- 生活型宪章化谱系 ----
    habit_charterized = []
    habit_multi = []
    for r in ok:
        st = r['habit_states']
        if st and len(st) == 1:
            habit_charterized.append(
                dict(genus=r['genus'], state=st[0]))
        elif st and len(st) >= 2:
            habit_multi.append(dict(genus=r['genus'], k=len(st),
                                    q=r['habit_q']))

    # ---- 双集分歧点战绩（generic≠calibrated 或同分但双集设计）----
    divergent = []
    for r in ok:
        try:
            g, e = map(int, (r['generic'] or '0/0').split('/'))
            c, _ = map(int, (r['calibrated'] or '0/0').split('/'))
        except Exception:
            continue
        if g != c:
            divergent.append(dict(genus=r['genus'],
                                  winner=('generic' if g > c
                                          else 'calibrated'),
                                  g=f'{g}/{e}', c=f'{c}/{e}'))

    out = dict(
        date='2026-10-16',
        test='族2 属级真盲评阶段性小结（卅八属全景聚合）',
        n_genera=len(ok), n_blocked=len(blocked),
        blocked=[r['verdict'] for r in blocked],
        cumulative_generic=f'{tot_hit}/{tot_ev}',
        cumulative_rate=round(tot_hit / tot_ev, 3) if tot_ev else None,
        cumulative_calibrated=f'{cal_hit}/{tot_ev}',
        ledger_reference=dict(
            note='纲领台账口径（检2-检38 系列，悬置不计数项）',
            cumulative='67/95', rate=0.705,
            diff_note='文件口径 140 判定数大于台账 95：早期检文件分数'
                      '键缺失（检2-5 判定在 judged 内无总分）+两计划外'
                      '文件已排除；命中率以台账口径为准',
            genus_count_note='文件级聚合 39 属（含 Cynanchum 检16）——'
                             '纲领叙述口径"卅八属"为检号累计叙述（检4 '
                             '一条记录含四属），集合核对零缺失'),
        three_mode_panorama={k: len(v) for k, v in tri.items()},
        three_mode_members=tri,
        conserved_traits=conserved,
        n_conserved_traits=len(conserved),
        fruit_charter_catalog=fruits,
        fruit_dual_catalog={'|'.join(sorted(k)): v
                            for k, v in fruits_dual.items()},
        habit_charterized=habit_charterized,
        habit_multi=habit_multi,
        leaf_shape_charterized=[
            dict(genus=r['genus'], states=r['leaf_states'],
                 n=r['leaf_n']) for r in ok
            if r['leaf_states'] and len(r['leaf_states']) == 1
            and (r['leaf_n'] or 0) >= 8],
        divergent_pairs=divergent,
        per_genus=ok,
    )
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    print(f'属数: {len(ok)} | BLOCKED: {len(blocked)}')
    print(f"累计 generic: {tot_hit}/{tot_ev} = "
          f"{tot_hit / tot_ev:.3f} | calibrated: {cal_hit}/{tot_ev}")
    print('三模式全景:', {k: len(v) for k, v in tri.items()})
    for k, v in tri.items():
        print(f'  {k}: {v}')
    print(f'守恒性状判定: {len(conserved)} 例')
    for c in conserved:
        print(f"  {c['genus']}.{c['trait']} λ={c['lam']}")
    print('果型宪章目录:')
    for f, gs in sorted(fruits.items()):
        print(f'  {f}: {len(gs)} 属 {gs}')
    print('生活型宪章化:', habit_charterized)
    print('生活型多态剧目属数:', len(habit_multi))
    print('叶形宪章化:', out['leaf_shape_charterized'])
    print(f'双集分歧点（分差属）: {len(divergent)}')
    for dv in divergent:
        print(f"  {dv['genus']}: {dv['winner']} 胜 "
              f"(g {dv['g']} vs c {dv['c']})")
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()

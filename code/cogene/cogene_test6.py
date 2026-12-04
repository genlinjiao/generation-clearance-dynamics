#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test5（冻结字面执行）：BioGRID 全目录差分 20 互作 vs 18 零记录对照。

对集合 = output/biogrid_test5_design.json（BioGRID v5.0.262 抓取分类）。
判据 J1/J2/J3 同 test3 结构；对照剔 FLC-SVP + n>=30 守卫。
符号→AT ID 映射内置（全部经端点核实过的缓存基因）。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(HERE, 'cogene_test6_freeze.json')
DESIGN = os.path.join(HERE, 'output', 'biogrid_test5_design.json')
OUT = os.path.join(HERE, 'output', 'cogene_test6_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

SYM2AT = {
    'AG': 'AT4G18960', 'AP1': 'AT1G69120', 'AP3': 'AT3G54340',
    'PI': 'AT5G20240', 'SEP1': 'AT5G15800', 'SEP3': 'AT1G24260',
    'SEP4': 'AT2G03710', 'SVP': 'AT2G22540', 'FLC': 'AT5G10140',
    'SOC1': 'AT2G45660', 'AGL12': 'AT1G71692',
}

def main():
    dsg = json.load(open(DESIGN))
    pairs = [(tuple(SYM2AT[s] for s in p), 'interacting') for p in dsg['interacting']]
    pairs += [(tuple(SYM2AT[s] for s in p), 'control') for p in dsg['control']]
    sym_of = {v: k for k, v in SYM2AT.items()}

    seq_cache, results = {}, []
    for (g1, g2), grp in pairs:
        for g in (g1, g2):
            if g not in seq_cache:
                _seqs = t1.read_homology(g)
                # 补 AT 自身：homology 响应不含 source——取首个 align_seq source 行去 gap
                import json as _json
                _f = t1.CACHE + f'/homology_{g}.json'
                _da = _json.load(open(_f)).get('data', [])
                for _grp in _da:
                    for _h in _grp.get('homologies', []):
                        _as = _h.get('source', {}).get('align_seq')
                        if _as:
                            _seqs['arabidopsis_thaliana'] = _as.replace('-', '')
                            break
                    if 'arabidopsis_thaliana' in _seqs:
                        break
                seq_cache[g] = _seqs
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < t1.MIN_SP:
            results.append({'g1': g1, 'g2': g2, 'group': grp,
                            'skipped': f'n={len(common)}<15'})
            print(f'{g1}×{g2} 跳过 n={len(common)}')
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        M1 = t1.encode({k: a1[k] for k in common}, common)
        M2 = t1.encode({k: a2[k] for k in common}, common)
        # K 区裁剪：AT 参照 aa58-180 对应列（参照映射：AT 行非 gap 累计索引）
        at_row = M1[common.index('arabidopsis_thaliana')] if 'arabidopsis_thaliana' in common else None
        if at_row is None:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'skipped': 'no AT row'})
            continue
        aa = 0; lo = hi = None
        for c in range(at_row.shape[0]):
            if at_row[c] != t1.GAP_IDX:
                aa += 1
                if aa == 58: lo = c
                if aa == 180: hi = c; break
        if lo is None:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'skipped': 'AT<58aa'})
            continue
        hi = (hi + 1) if hi is not None else at_row.shape[0]
        M1k, M2k = M1[:, lo:hi], M2[:, lo:hi]
        if M1k.shape[1] < 20 or M2k.shape[1] < 20:
            results.append({'g1': g1, 'g2': g2, 'group': grp,
                            'skipped': f'L={min(M1k.shape[1], M2k.shape[1])}<20'})
            continue
        APC, _ = t1.cross_mi_apc(M1k, M2k)
        k = min(20, APC.size)
        obs = float(np.partition(APC.ravel(), -k)[-k:].mean())
        results.append({'g1': g1, 'g2': g2, 'group': grp,
                        'sym': f'{sym_of[g1]}×{sym_of[g2]}',
                        'n_species': len(common),
                        'obs_top50_apc': round(obs, 4)})
        print(f'{sym_of[g1]:>6s}×{sym_of[g2]:<6s} [{grp:11s}] n={len(common):3d} APC={obs:.4f}',
              flush=True)

    ctrl_all = [r for r in results if r['group'] == 'control' and 'obs_top50_apc' in r]
    ctrl_clean = [r for r in ctrl_all
                  if not {r['g1'], r['g2']} == {'AT5G10140', 'AT2G22540'}
                  and r['n_species'] >= 30]
    inter = [r for r in results if r['group'] == 'interacting' and 'obs_top50_apc' in r]
    inter_v = [r['obs_top50_apc'] for r in inter]
    ctrl_v = [r['obs_top50_apc'] for r in ctrl_clean]
    ctrl_med = float(np.median(ctrl_v))
    j1 = sum(1 for v in inter_v if v > ctrl_med)
    u, p_mw = sps.mannwhitneyu(inter_v, ctrl_v, alternative='greater')

    def anchor(anchor_g, interact_g, ctrl_gs):
        base = [apc.get(frozenset()) for apc in []]  # placeholder
        return None

    # J3 锚点差分族（符号级，对照取各锚的无记录组合）
    apc_of = {frozenset((r['g1'], r['g2'])): r['obs_domain_apc' if False else 'obs_top50_apc']
              for r in results if 'obs_top50_apc' in r}
    AT = SYM2AT
    anchors = {
        'AP3': (AT['PI'], ['AT2G22540', 'AT5G10140']),
        'PI': (AT['AP3'], ['AT2G22540', 'AT5G10140']),
        'AG': (AT['SEP3'], ['AT5G10140', 'AT1G69120']),
        'SEP3': (AT['AG'], ['AT5G10140']),
    }
    ds = {}
    for name, (inter_g, ctrl_gs) in anchors.items():
        a_g = AT[name]
        a = apc_of.get(frozenset((a_g, inter_g)))
        base = [apc_of.get(frozenset((a_g, c))) for c in ctrl_gs]
        base = [b for b in base if b is not None]
        ds[name] = (a - float(np.mean(base))) if (a is not None and base) else None
    j3_pos = sum(1 for v in ds.values() if v is not None and v > 0)
    j3_total = sum(1 for v in ds.values() if v is not None)

    verdict = ('SUPPORT' if (j1 >= 14 and p_mw < 0.05) else
               'REFUTED' if (j1 <= 8 and p_mw >= 0.05 and j3_pos <= 1) else
               'MIXED/PARTIAL')
    print(f'\nJ1 逐对超中位: {j1}/{len(inter_v)} (对照中位 {ctrl_med:.4f}, 对照 n对={len(ctrl_v)})')
    print(f'J2 Mann-Whitney 单侧: p={p_mw:.4f}')
    for kk, v in ds.items():
        print(f'J3 Δ({kk}) = {v:+.4f}' if v is not None else f'J3 Δ({kk}) = N/A')
    print(f'J3 族: {j3_pos}/{j3_total} 正向')
    print('判定:', verdict)

    json.dump({'meta': {'n_inter': len(inter_v), 'n_ctrl_clean': len(ctrl_v),
                        'ctrl_median': round(ctrl_med, 4)},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter_v)}',
                            'J2_p': round(float(p_mw), 4),
                            'J3': {kk: (round(v, 4) if v is not None else None)
                                   for kk, v in ds.items()},
                            'J3_pos': f'{j3_pos}/{j3_total}'},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()

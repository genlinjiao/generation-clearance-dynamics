#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test4 试点（冻结字面执行）：MADS domain 裁剪版差分。

同 test3 对集合，但交叉 APC 只在 AT 参照 aa1-57（MADS box domain）映射的 MSA 列上算。
域列定位：MSA 内 arabidopsis_thaliana 行的非 gap 累计索引 → 参照 aa 位置 → 列掩码。
top-K 缩小为 min(10, 交叉列对数)。判据=组间差分（J1/J2/J3 同 test3 结构）。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(HERE, 'cogene_test4_freeze.json')
OUT = os.path.join(HERE, 'output', 'cogene_test4_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

DOMAIN_AA = (1, 57)   # MADS box domain（AT 参照坐标）
TOPK = 10

def domain_cols(ali, ref_species='arabidopsis_thaliana'):
    """MSA 里参照行的 aa 累计索引在 [DOMAIN_AA] 的列掩码。返回列索引数组。"""
    s = ali.get(ref_species)
    if s is None:
        # 容错：找 *_thaliana 前缀
        for k in ali:
            if k.startswith('arabidopsis'):
                s = ali[k]
                break
    if s is None:
        raise RuntimeError('MSA 无拟南芥参照行')
    cols, aa = [], 0
    for c, ch in enumerate(s):
        if ch != '-':
            aa += 1
            if DOMAIN_AA[0] <= aa <= DOMAIN_AA[1]:
                cols.append(c)
    return np.array(cols, dtype=int)

def encode_cols(alis, names, colsel):
    """裁剪到指定列再编码。"""
    sub = {n: ''.join(alis[n][c] for c in colsel) for n in names}
    M = np.full((len(names), len(colsel)), t1.GAP_IDX, dtype=np.int64)
    for r, n in enumerate(names):
        for i, ch in enumerate(sub[n]):
            M[r, i] = t1.AAS.get(ch, t1.X_IDX if ch != '-' else t1.GAP_IDX)
    gap_frac = (M == t1.GAP_IDX).mean(axis=0)
    return M[:, gap_frac <= 0.90]

def pair_score_domain(a1, a2, keep):
    c1 = domain_cols(a1)
    c2 = domain_cols(a2)
    M1 = encode_cols(a1, keep, c1)
    M2 = encode_cols(a2, keep, c2)
    L = min(M1.shape[1], M2.shape[1])
    if L < 10:
        return None, L
    APC, _ = t1.cross_mi_apc(M1, M2)
    k = min(TOPK, APC.size)
    return float(np.partition(APC.ravel(), -k)[-k:].mean()), L

def main():
    fr = json.load(open(FREEZE))
    fr3 = json.load(open(os.path.join(HERE, 'cogene_test3_freeze.json')))
    pairs = [(tuple(p['pair']), 'interacting', p['label'])
             for p in fr3['design']['interacting']]
    pairs += [(tuple(p['pair']), 'control', p['label'])
              for p in fr3['design']['control']]

    seq_cache, results = {}, []
    for (g1, g2), grp, label in pairs:
        for g in (g1, g2):
            if g not in seq_cache:
                seq_cache[g] = t1.read_homology(g)
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < t1.MIN_SP:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'label': label,
                            'skipped': f'n={len(common)}<15'})
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        keep = list(common)  # REDUN=False（test1 试点决定）
        obs, L = pair_score_domain(a1, a2, keep)
        if obs is None:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'label': label,
                            'skipped': 'domain cols<10'})
            print(f'{g1}×{g2} 跳过域列不足')
            continue
        results.append({'g1': g1, 'g2': g2, 'group': grp, 'label': label,
                        'n_species': len(common), 'domain_L': int(L),
                        'obs_domain_apc': round(obs, 4)})
        print(f'{g1}×{g2} [{grp:11s}] n={len(common):3d} L={L:3d} APC={obs:.4f}  {label}',
              flush=True)

    apc_of = {}
    for r in results:
        if 'obs_domain_apc' in r:
            apc_of[frozenset((r['g1'], r['g2']))] = r['obs_domain_apc']

    ctrl_all = [r for r in results if r['group'] == 'control' and 'obs_domain_apc' in r]
    ctrl_clean = [r for r in ctrl_all
                  if not {r['g1'], r['g2']} == {'AT5G10140', 'AT2G22540'}
                  and r['n_species'] >= 30]
    inter = [r for r in results if r['group'] == 'interacting' and 'obs_domain_apc' in r]
    inter_v = [r['obs_domain_apc'] for r in inter]
    ctrl_v = [r['obs_domain_apc'] for r in ctrl_clean]
    ctrl_med = float(np.median(ctrl_v))
    j1 = sum(1 for v in inter_v if v > ctrl_med)
    u, p_mw = sps.mannwhitneyu(inter_v, ctrl_v, alternative='greater')

    def anchor(anchor_g, interact_g, ctrl_gs):
        base = [apc_of.get(frozenset((anchor_g, c))) for c in ctrl_gs]
        base = [b for b in base if b is not None]
        a = apc_of.get(frozenset((anchor_g, interact_g)))
        if a is None or not base:
            return None
        return a - float(np.mean(base))

    AP3, PI, AG, SEP3 = 'AT3G54340', 'AT5G20240', 'AT4G18960', 'AT1G24260'
    ds = {
        'AP3': anchor(AP3, PI, ['AT2G22540', 'AT5G10140']),
        'PI': anchor(PI, AP3, ['AT2G22540', 'AT5G10140']),
        'AG': anchor(AG, SEP3, ['AT5G10140', 'AT1G69120']),
        'SEP3': anchor(SEP3, AG, ['AT5G10140']),
    }
    j3_pos = sum(1 for v in ds.values() if v is not None and v > 0)
    j3_total = sum(1 for v in ds.values() if v is not None)

    verdict = ('SUPPORT' if (j1 >= 7 and p_mw < 0.05) else
               'REFUTED' if (j1 < 3 and p_mw >= 0.05 and j3_pos <= 1) else
               'MIXED/PARTIAL')
    print(f'\nJ1 逐对超中位: {j1}/{len(inter_v)} (对照中位 {ctrl_med:.4f}, 对照 n对={len(ctrl_v)})')
    print(f'J2 Mann-Whitney 单侧: p={p_mw:.4f}')
    for kk, v in ds.items():
        print(f'J3 Δ({kk}) = {v:+.4f}' if v is not None else f'J3 Δ({kk}) = N/A')
    print(f'J3 族: {j3_pos}/{j3_total} 正向')
    print('判定:', verdict)

    json.dump({'meta': {'n_inter': len(inter_v), 'n_ctrl_clean': len(ctrl_v),
                        'ctrl_median': round(ctrl_med, 4), 'domain': 'aa1-57',
                        'topk': TOPK},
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
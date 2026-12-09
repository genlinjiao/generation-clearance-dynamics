#!/usr/bin/env python3
"""cogene_auxarf_full.py — B3 功效升级：19 ARF × 29 IAA 全矩阵 552 对检验。

判据与 cogene_auxarf_freeze.json / v2 完全一致（C40/N40 切片 + cross_mi_apc top-20）。
新增：Cliff's delta 效应量 + hub 分层（Piya 正文 ARF4-8+19）。
输出: cogene_auxarf_full_output.json
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
R116 = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
PAIRS = json.load(open(os.path.join(HERE, 'output', 'cogene_auxarf',
                                    'piya_table6_pairs.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')

MAPPING = json.load(open(os.path.join(HERE, 'output', 'cogene_auxarf',
                                      'piya_agi_mapping.json'), encoding='utf-8'))
HUB = {'ARF4', 'ARF5', 'ARF6', 'ARF7', 'ARF8', 'ARF19'}

def read_r116(gene):
    fp = os.path.join(R116, f'homology_{gene}.json')
    if not os.path.exists(fp) or os.path.getsize(fp) < 10000:
        return None
    d = json.load(open(fp, encoding='utf-8'))
    by_sp = {}
    for grp in d.get('data', []):
        for h in grp.get('homologies', []):
            t = h['target']
            sp = t.get('species', '')
            seq = t.get('align_seq', '')
            if sp and seq:
                by_sp.setdefault(sp, seq)
    return by_sp

def slice_frac(seqs, lo_frac, hi_frac):
    ref = seqs.get('arabidopsis_thaliana') or next(iter(seqs.values()))
    total = sum(1 for c in ref if c != '-')
    lo_i = int(total * lo_frac); hi_i = max(lo_i + 1, int(total * hi_frac))
    aa = 0; lo = hi = None
    for c in range(len(ref)):
        if ref[c] != '-':
            aa += 1
            if aa == lo_i + 1: lo = c
            if aa == hi_i: hi = c; break
    if lo is None:
        return None
    hi = hi + 1 if hi is not None else len(ref)
    return {k: v[lo:hi] for k, v in seqs.items()}

def main():
    todo = []
    for p in PAIRS:
        arf, iaa = p['arf'], p['iaa']
        at1, at2 = MAPPING.get(arf), MAPPING.get(iaa)
        if not at1 or not at2:
            continue
        v, s = p['vernoux'], p['this_study']
        grp = 'YY' if (v == 'YES' and s == 'YES') else ('NN' if (v == 'NO' and s == 'NO') else 'mix')
        todo.append((at1, at2, arf, iaa, grp))
    print('全矩阵基因对:', len(todo), flush=True)

    seq_cache, rows = {}, []
    n_done = 0
    for i, (at1, at2, arf, iaa, grp) in enumerate(todo):
        for g in (at1, at2):
            if g not in seq_cache:
                seq_cache[g] = read_r116(g)
        s1, s2 = seq_cache.get(at1), seq_cache.get(at2)
        if not s1 or not s2:
            rows.append(dict(arf=arf, iaa=iaa, group=grp, skipped='no cache'))
            continue
        common = sorted(set(s1) & set(s2))
        if len(common) < 15:
            rows.append(dict(arf=arf, iaa=iaa, group=grp, skipped=f'n={len(common)}'))
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        row = dict(arf=arf, iaa=iaa, group=grp, n=len(common))
        for wname, lo, hi in (('C40', 0.60, 1.00), ('N40', 0.00, 0.40)):
            sl = slice_frac(a1, lo, hi)
            sl2 = slice_frac(a2, lo, hi)
            if sl is None or sl2 is None:
                row['skipped'] = f'empty {wname}'
                break
            M1 = t1.encode(sl, sorted(sl)); M2 = t1.encode(sl2, sorted(sl2))
            APC, _ = t1.cross_mi_apc(M1, M2)
            kk = min(20, APC.size)
            row[f'apc_{wname}'] = round(float(np.partition(APC.ravel(), -kk)[-kk:].mean()), 4)
        if 'apc_C40' in row:
            row['ratio_C_N'] = round(row['apc_C40'] / row['apc_N40'], 4) if row.get('apc_N40') else None
            row['hub'] = arf in HUB
            rows.append(row)
            n_done += 1
            if n_done % 20 == 0:
                print(f'  完成 {n_done} 对…', flush=True)
        else:
            rows.append(row)
    print(f'完成对: {n_done}/{len(todo)}', flush=True)

    def cliff_delta(g1, g2):
        # Cliff's delta：P(X>Y) - P(X<Y)
        n_gt = n_lt = 0
        for a in g1:
            for b in g2:
                if a > b: n_gt += 1
                elif a < b: n_lt += 1
        tot = len(g1) * len(g2)
        return round((n_gt - n_lt) / tot, 4) if tot else None

    def group_stats(key):
        out = {}
        for grp in ('YY', 'NN', 'mix'):
            vals = [r[f'apc_{key}'] for r in rows if r['group'] == grp and f'apc_{key}' in r]
            out[grp] = dict(n=len(vals), med=round(float(np.median(vals)), 4) if vals else None,
                            mean=round(float(np.mean(vals)), 4) if vals else None)
        yy = [r[f'apc_{key}'] for r in rows if r['group'] == 'YY' and f'apc_{key}' in r]
        nn = [r[f'apc_{key}'] for r in rows if r['group'] == 'NN' and f'apc_{key}' in r]
        if len(yy) >= 3 and len(nn) >= 3:
            u, p = sps.mannwhitneyu(yy, nn, alternative='greater')
            out['mwu_p_one_sided'] = float(p)
            out['cliffs_delta'] = cliff_delta(yy, nn)
        return out

    res = dict(date='2026-12-09',
               test='B3 功效升级：Aux/IAA-ARF 全矩阵 552 对（冻结 v2）',
               freeze_v2='cogene_auxarf_freeze_v2.json',
               n_todo=len(todo), n_computed=n_done,
               C40=group_stats('C40'), N40=group_stats('N40'),
               rows=rows)
    # hub 分层（J4）
    for hub_tag, sel in (('hub', True), ('non-hub', False)):
        yy = [r['apc_C40'] for r in rows if r['group'] == 'YY' and r.get('hub') == sel]
        nn = [r['apc_C40'] for r in rows if r['group'] == 'NN' and r.get('hub') == sel]
        if len(yy) >= 3 and len(nn) >= 3:
            u, p = sps.mannwhitneyu(yy, nn, alternative='greater')
            res[f'J4_{hub_tag}_C40'] = dict(n1=len(yy), n2=len(nn),
                                            med1=float(np.median(yy)), med2=float(np.median(nn)),
                                            p_one_sided=float(p))
    # 判定（v1 同判据）
    c = res['C40']
    j1 = c.get('mwu_p_one_sided', 1) < 0.05
    n40p = res['N40'].get('mwu_p_one_sided', 1)
    j2 = n40p >= 0.05
    res['judged'] = dict(J1=j1, J2=j2, N40_p=n40p)
    res['verdict'] = ('PASS-auxarf-full' if j1 and j2 else
                      'PARTIAL-J1-only' if j1 else
                      'NEGATIVE' if n40p < 0.05 else 'INCONCLUSIVE')
    out = os.path.join(HERE, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')
    json.dump(res, open(out, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    print('verdict:', res['verdict'])
    print('C40:', json.dumps(res['C40'], ensure_ascii=False)[:200])
    print('输出:', out)

if __name__ == '__main__':
    main()

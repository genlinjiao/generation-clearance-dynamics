#!/usr/bin/env python3
"""cogene_auxarf_test.py — B3: Aux/IAA-ARF 二部金标准检验（审计协议第二家族应用）。

对级金标准: Piya et al. 2015 Supplemental Table 6 双源 Y2H 标签
  双 YES(133)/双 NO(298)/混合(121)——本检验用缓存覆盖子集。
管线: cogene_test14 口径（cross_mi_apc top-20 均值），窗口改为 C40/N40
  （domain III/IV 界面粗界——冻结文件 cogene_auxarf_freeze.json）。
输出: cogene_auxarf_output.json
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
OUT = os.path.join(HERE, 'output', 'cogene_auxarf', 'cogene_auxarf_output.json')
FREEZE = json.load(open(os.path.join(HERE, 'cogene_auxarf_freeze.json'),
                        encoding='utf-8'))

TABLE1 = {  # Piya 2015 Supplemental Table 1 权威位点（副本 /tmp/piya_agi_mapping.json）
}
_t1map = os.path.join(HERE, 'output', 'cogene_auxarf', 'piya_agi_mapping.json')
if os.path.exists(_t1map):
    TABLE1.update(json.load(open(_t1map, encoding='utf-8')))

SYM2AT = {
    'ARF5': 'AT1G19850', 'ARF6': 'AT1G30330', 'ARF8': 'AT5G37020',
    'ARF1': 'AT1G59750', 'ARF11': 'AT2G46530', 'ARF12': 'AT1G34310',
    'IAA1': 'AT4G14560', 'IAA14': 'AT1G04240', 'IAA28': 'AT5G25890',
    'IAA12': 'AT1G04550', 'IAA8': 'AT2G22670', 'IAA11': 'AT4G28640',
    'IAA19': 'AT3G15540', 'IAA2': 'AT3G23030',
}
AT2SYM = {v: k for k, v in SYM2AT.items()}

def read_r116(gene):
    fp = os.path.join(R116, f'homology_{gene}.json')
    if not os.path.exists(fp):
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
    """每蛋白按自身长度分数切片（跨家族正确语义——各蛋白独立 mafft，
    列坐标不可迁移，必须用各自参照行定位自己的 C 端窗口）"""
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
    # 1) 组装 6×6 基因对与标签
    arf_g = {s: SYM2AT[s] for s in ('ARF5', 'ARF6', 'ARF8', 'ARF1', 'ARF11', 'ARF12') if s in SYM2AT}
    iaa_g = {s: SYM2AT[s] for s in ('IAA1', 'IAA14', 'IAA28', 'IAA8', 'IAA11', 'IAA19', 'IAA2') if s in SYM2AT}
    labels = {}
    for p in PAIRS:
        labels[(p['arf'], p['iaa'])] = (p['vernoux'], p['this_study'], p['interaction'])

    todo = []
    for as_, at in arf_g.items():
        for is_, it in iaa_g.items():
            if (as_, is_) not in labels:
                continue
            v, s, inter = labels[(as_, is_)]
            if v == 'YES' and s == 'YES':
                grp = 'YY'
            elif v == 'NO' and s == 'NO':
                grp = 'NN'
            else:
                grp = 'mix'
            todo.append((at, it, f'{as_}×{is_}', grp))
    from collections import Counter
    print('基因对分组:', Counter(g for _, _, _, g in todo))
    print('总基因对:', len(todo))

    # 2) 每对双窗口 APC
    seq_cache, rows = {}, []
    for i, (at1, at2, lab, grp) in enumerate(todo):
        for g in (at1, at2):
            if g not in seq_cache:
                seq_cache[g] = read_r116(g)
        s1, s2 = seq_cache.get(at1), seq_cache.get(at2)
        if not s1 or not s2:
            rows.append(dict(pair=lab, group=grp, skipped='no cache'))
            continue
        common = sorted(set(s1) & set(s2))
        if len(common) < 15:
            rows.append(dict(pair=lab, group=grp, skipped=f'n={len(common)}'))
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        at_row = a1.get('arabidopsis_thaliana')
        if at_row is None:
            rows.append(dict(pair=lab, group=grp, skipped='no AT row'))
            continue
        row = dict(pair=lab, group=grp, n=len(common))
        for wname, lo, hi in (('C40', 0.60, 1.00), ('N40', 0.00, 0.40)):
            sl = slice_frac(a1, lo, hi)
            sl2 = slice_frac(a2, lo, hi)
            if sl is None or sl2 is None:
                row[f'skipped_{wname}'] = True
                continue
            M1 = t1.encode(sl, sorted(sl)); M2 = t1.encode(sl2, sorted(sl2))
            APC, _ = t1.cross_mi_apc(M1, M2)
            kk = min(20, APC.size)
            row[f'apc_{wname}'] = round(float(np.partition(APC.ravel(), -kk)[-kk:].mean()), 4)
        if 'apc_C40' in row:
            row['ratio_C_N'] = round(row['apc_C40'] / row['apc_N40'], 4) if row.get('apc_N40') else None
        rows.append(row)
        print(f'[{i+1}/{len(todo)}] {lab} [{grp}] n={row.get("n")} '
              f'C40={row.get("apc_C40")} N40={row.get("apc_N40")}', flush=True)

    # 3) 分组统计
    def mwu(groups, key):
        vals = [r[key] for r in rows if r['group'] == groups[0] and key in r]
        vals2 = [r[key] for r in rows if r['group'] == groups[1] and key in r]
        if len(vals) < 3 or len(vals2) < 3:
            return dict(n1=len(vals), n2=len(vals2), skipped=True)
        u, p = sps.mannwhitneyu(vals, vals2, alternative='greater')
        return dict(n1=len(vals), n2=len(vals2),
                    med1=float(np.median(vals)), med2=float(np.median(vals2)),
                    u=float(u), p_one_sided=float(p))

    res = dict(date='2026-12-09',
               test='B3 Aux/IAA-ARF 二部金标准检验（审计协议第二家族）',
               freeze='cogene_auxarf_freeze.json',
               n_pairs_by_group=dict(Counter := __import__('collections').Counter(
                   r['group'] for r in rows if 'apc_C40' in r)),
               J1_C40=mwu(('YY', 'NN'), 'apc_C40'),
               J2_N40=mwu(('YY', 'NN'), 'apc_N40'),
               rows=rows)
    # 判定
    j1 = res['J1_C40'].get('p_one_sided', 1) < 0.05 and not res['J1_C40'].get('skipped')
    j2v = res['J2_N40'].get('p_one_sided', 1)
    j2 = (not res['J2_N40'].get('skipped')) and j2v >= 0.05
    res['judged'] = dict(J1=j1, J2=j2)
    res['verdict'] = ('PASS-auxarf' if j1 and j2 else
                      'PARTIAL-J1-only' if j1 else
                      'NEGATIVE-如实入账' if not j1 and j2v < 0.05 else
                      'INCONCLUSIVE')
    out = os.path.join(HERE, 'output', 'cogene_auxarf', 'cogene_auxarf_output.json')
    json.dump(res, open(out, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    print('verdict:', res['verdict'])
    print('输出:', out)

if __name__ == '__main__':
    main()

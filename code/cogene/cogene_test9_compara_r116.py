#!/usr/bin/env python3
"""cogene_test9 同通道扩样重判：Compara r116（test5 对集合 + K 区口径，基线 test6 p=0.0077）"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
R116 = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
DESIGN = os.path.join(HERE, 'output', 'biogrid_test5_design.json')
OUT = os.path.join(HERE, 'output', 'cogene_test9_r116.json')
SYM2AT = {
    'AG': 'AT4G18960', 'AP1': 'AT1G69120', 'AP3': 'AT3G54340',
    'PI': 'AT5G20240', 'SEP1': 'AT5G15800', 'SEP3': 'AT1G24260',
    'SEP4': 'AT2G03710', 'SVP': 'AT2G22540', 'FLC': 'AT5G10140',
    'SOC1': 'AT2G45660', 'AGL12': 'AT1G71692',
}
AT2SYM = {v: k for k, v in SYM2AT.items()}

def read_r116(gene):
    d = json.load(open(os.path.join(R116, f'homology_{gene}.json')))
    data = d.get('data', d)
    seqs = {}
    # AT 自身：source align_seq（target 不含 AT）
    for grp in data:
        for h in grp.get('homologies', []):
            s0 = h.get('source', {}).get('align_seq')
            if s0:
                seqs['arabidopsis_thaliana'] = (s0.replace('-', ''), 100.0)
                break
        if 'arabidopsis_thaliana' in seqs:
            break
    for grp in data:
        for h in grp.get('homologies', []):
            t = h.get('target', {})
            sp = t.get('species')
            al = t.get('align_seq')
            if not sp or not al:
                continue
            # 同 test5 口径：ortholog_* 类型，每物种取 perc_id 最高代表
            typ = h.get('type', '')
            if not typ.startswith('ortholog'):
                continue
            seq = al.replace('-', '')
            if sp not in seqs or t.get('perc_id', 0) > seqs[sp][1]:
                seqs[sp] = (seq, t.get('perc_id', 0))
    return {sp: s for sp, (s, _) in seqs.items()}

def main():
    dsg = json.load(open(DESIGN))
    seq_cache, results = {}, []
    inter_vals, ctrl_vals = [], []
    for grp_key, grp in (('interacting', 'interacting'), ('control', 'control')):
        for p in dsg[grp_key]:
            g1, g2 = SYM2AT[p[0]], SYM2AT[p[1]]
            for g in (g1, g2):
                if g not in seq_cache:
                    seq_cache[g] = read_r116(g)
            s1, s2 = seq_cache[g1], seq_cache[g2]
            common = sorted(set(s1) & set(s2))
            if len(common) < 15:
                results.append({'g1': g1, 'g2': g2, 'group': grp,
                                'skipped': f'n={len(common)}<15'})
                continue
            a1 = t1.mafft({sp: s1[sp] for sp in common})
            a2 = t1.mafft({sp: s2[sp] for sp in common})
            names1 = sorted(a1); names2 = sorted(a2)
            # K 区裁剪：AT 参照 aa58-180（test6 口径）
            at1 = a1.get('arabidopsis_thaliana')
            if at1 is None:
                results.append({'g1': g1, 'g2': g2, 'group': grp,
                                'skipped': 'no AT row in r116'})
                continue
            aa = 0; lo = hi = None
            for c in range(len(at1)):
                if at1[c] != '-':
                    aa += 1
                    if aa == 58: lo = c
                    if aa == 180: hi = c; break
            if lo is None:
                results.append({'g1': g1, 'g2': g2, 'group': grp,
                                'skipped': 'domain short'})
                continue
            hi = hi + 1 if hi is not None else len(at1)
            # K 区裁剪在字符串层做（encode 有 gap 列过滤——int 层坐标会错位，test6 教训）
            a1k = {k: v[lo:hi] for k, v in a1.items()}
            at2 = a2.get('arabidopsis_thaliana')
            if at2 is None:
                continue
            aa = 0; lo2 = hi2 = None
            for c in range(len(at2)):
                if at2[c] != '-':
                    aa += 1
                    if aa == 58: lo2 = c
                    if aa == 180: hi2 = c; break
            if lo2 is None:
                continue
            hi2 = hi2 + 1 if hi2 is not None else len(at2)
            a2k = {k: v[lo2:hi2] for k, v in a2.items()}
            M1k = t1.encode(a1k, names1)
            M2k = t1.encode(a2k, names2)
            APC, _ = t1.cross_mi_apc(M1k, M2k)
            k = min(20, APC.size)
            obs = float(np.partition(APC.ravel(), -k)[-k:].mean())
            r = {'g1': g1, 'g2': g2, 'group': grp,
                 'sym': f'{AT2SYM[g1]}×{AT2SYM[g2]}',
                 'n_species': len(common), 'obs_kapc': round(obs, 4)}
            results.append(r)
            (inter_vals if grp == 'interacting' else ctrl_vals).append(obs)
            print(f'{AT2SYM[g1]:>6s}×{AT2SYM[g2]:<6s} [{grp:11s}] n={len(common):3d} K-APC={obs:.4f}', flush=True)

    inter_clean = [v for v in inter_vals]
    u, p_mw = sps.mannwhitneyu(inter_clean, ctrl_vals, alternative='greater')
    med = float(np.median(ctrl_vals)) if ctrl_vals else float('nan')
    j1 = sum(1 for v in inter_clean if v > med)
    verdict = ('SUPPORTED' if (j1 >= 14 and p_mw < 0.05) else
               'MIXED/PARTIAL' if (j1 >= 10 or p_mw < 0.10) else
               'NOT-REPRODUCED')
    print(f'\nJ1 {j1}/{len(inter_clean)} | 对照中位 {med:.4f} | J2 p={p_mw:.4f} | 判定: {verdict}')
    json.dump({'meta': {'n_inter': len(inter_clean), 'n_ctrl': len(ctrl_vals),
                        'ctrl_median': round(med, 4), 'source': 'Compara r116'},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter_clean)}',
                            'J2_p': round(float(p_mw), 4)},
               'baseline': {'test6_r60_K': 0.0077, 'test5_r60_full': 0.0454},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()

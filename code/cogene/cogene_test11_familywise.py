#!/usr/bin/env python3
"""cogene_test11 家族分层差分：TCP 家族内差分 + HD-ZIP3 漏录量化（Compara r116，K 区口径）"""
import json, os, sys, itertools
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
R116 = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
OUT = os.path.join(HERE, 'output', 'cogene_test11_familywise.json')

TCP = ['AT1G30210','AT1G53230','AT1G67260','AT1G69690','AT3G15030','AT5G08070']
TCP_INTER = {frozenset(('AT1G30210','AT1G53230')), frozenset(('AT1G30210','AT1G67260')),
             frozenset(('AT1G67260','AT3G15030')), frozenset(('AT1G69690','AT5G53210')),
             frozenset(('AT3G15030','AT5G08070')), frozenset(('AT5G08070','AT1G53230'))}
# TCP 互作 6 对取自 BioGRID within_pairs（TCP×TCP 有记录组合）——上面先占位，实际从 within json 读
HDZIP3 = ['AT2G34710','AT1G30490','AT5G60690','AT4G32880']
MADS_INTER_AP = None  # 从 test9 results 读 MADS 互作组 K-APC 作参照

def read_r116(gene):
    fp = os.path.join(R116, f'homology_{gene}.json')
    if not os.path.exists(fp): return {}
    data = json.load(open(fp)).get('data', [])
    seqs = {}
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
            sp = t.get('species'); al = t.get('align_seq')
            if not sp or not al: continue
            if not h.get('type', '').startswith('ortholog'): continue
            seq = al.replace('-', '')
            if sp not in seqs or t.get('perc_id', 0) > seqs[sp][1]:
                seqs[sp] = (seq, t.get('perc_id', 0))
    return {sp: s for sp, (s, _) in seqs.items()}

def k_slice(a):
    at = a.get('arabidopsis_thaliana')
    if at is None: return None
    aa = 0; lo = hi = None
    for c in range(len(at)):
        if at[c] != '-':
            aa += 1
            if aa == 58: lo = c
            if aa == 180: hi = c; break
    if lo is None: return None
    hi = hi + 1 if hi is not None else len(at)
    return {k: v[lo:hi] for k, v in a.items()}

def main():
    seq_cache = {}
    def get(g):
        if g not in seq_cache:
            seq_cache[g] = read_r116(g)
        return seq_cache[g]

    def pair_apc(g1, g2):
        s1, s2 = get(g1), get(g2)
        common = sorted(set(s1) & set(s2))
        if len(common) < 15:
            return None, len(common)
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        k1 = k_slice(a1); k2 = k_slice(a2)
        if k1 is None or k2 is None:
            return None, len(common)
        M1k = t1.encode(k1, sorted(k1)); M2k = t1.encode(k2, sorted(k2))
        APC, _ = t1.cross_mi_apc(M1k, M2k)
        kk = min(20, APC.size)
        return float(np.partition(APC.ravel(), -kk)[-kk:].mean()), len(common)

    # TCP 家族内组合：互作 6（BioGRID within_pairs TCP×TCP）+ 零记录 9
    tcp_inter_pairs = []
    cat = json.load(open(os.path.join(HERE, 'output', 'biogrid_cache40_within_pairs.json')))
    for kstr in cat:
        a, b = (kstr.split(' × ') if ' × ' in kstr else kstr.split('; '))
        a, b = a.strip(), b.strip()
        if a.startswith('TCP') and b.startswith('TCP'):
            tcp_inter_pairs.append(tuple(sorted((a, b))))
    print('BioGRID TCP×TCP 互作对:', tcp_inter_pairs, flush=True)

    results = []
    tcp_inter_vals, tcp_ctrl_vals = [], []
    genes = sorted(TCP)
    for a, b in itertools.combinations(genes, 2):
        key = frozenset((a, b))
        obs, n = pair_apc(a, b)
        if obs is None:
            results.append({'pair': f'{a}×{b}', 'skipped': f'n={n}'}); continue
        AT2S = {'AT1G30210':'TCP24','AT1G53230':'TCP3','AT1G67260':'TCP1',
                'AT1G69690':'TCP15','AT3G15030':'TCP4','AT5G08070':'TCP17'}
        sym_key = frozenset(AT2S.get(x, x) for x in key)
        is_inter = sym_key in {frozenset(p) for p in tcp_inter_pairs}
        results.append({'pair': f'{a}×{b}', 'group': 'interacting' if is_inter else 'control',
                        'n': n, 'obs_kapc': round(obs, 4)})
        (tcp_inter_vals if is_inter else tcp_ctrl_vals).append(obs)
        print(f'{a}×{b} [{"inter" if is_inter else "ctrl"}] n={n} APC={obs:.4f}', flush=True)

    j1 = sum(1 for v in tcp_inter_vals if v > float(np.median(tcp_ctrl_vals)))
    u, p_mw = sps.mannwhitneyu(tcp_inter_vals, tcp_ctrl_vals, alternative='greater')
    print(f'\nTCP J1 {j1}/{len(tcp_inter_vals)} | 对照中位 {np.median(tcp_ctrl_vals):.4f} | J2 p={p_mw:.4f}')

    # HD-ZIP3 漏录量化
    hdzip_results = []
    HD = sorted(HDZIP3)
    for a, b in itertools.combinations(HD, 2):
        obs, n = pair_apc(a, b)
        hdzip_results.append({'pair': f'{a}×{b}', 'n': n, 'obs_kapc': round(obs, 4) if obs else None})
        print(f'HD {a}×{b} n={n} APC={obs}', flush=True)

    json.dump({'tcp_within': results, 'hdzip3': hdzip_results,
               'tcp_J1': f'{j1}/{len(tcp_inter_vals)}', 'tcp_J2_p': round(float(p_mw), 4)},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()

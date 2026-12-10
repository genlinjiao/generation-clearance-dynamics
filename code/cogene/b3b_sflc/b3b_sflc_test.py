#!/usr/bin/env python3
"""b3b_sflc_test.py — SFLC2011 closed-design 层内扩展检验（冻结 b3b_sflc_freeze.json 字面执行）。"""
import json, os, re, sys
import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cogene_auxarf_full as B3
import cogene_test1 as t1

MAPPING = json.load(open(os.path.join(HERE, 'output', 'cogene_auxarf', 'piya_agi_mapping.json')))
SFLC_TXT = os.path.join(HERE, 'output', 'cogene_auxarf', 'sflc2011', 's003.txt')
ARFS = ['ARF1', 'ARF4', 'ARF5', 'ARF6', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
IAAS = ['IAA1', 'IAA3', 'IAA6', 'IAA7', 'IAA9', 'IAA12', 'IAA13', 'IAA14', 'IAA17', 'IAA18', 'IAA19', 'IAA28']
NONHUB = ['ARF1', 'ARF9', 'ARF10', 'ARF12', 'ARF18']

def parse_s1():
    """s003.txt（textutil \x07 分隔）→ {(arf, iaa): mean}。
    全文替 \x07 为空格后按流解析：IAA\d+ 行标记开始新行，随后 8 个 mean±SD 按列序。"""
    raw = open(SFLC_TXT, encoding='utf-8', errors='replace').read()
    flat = raw.replace('\x07', ' ')
    toks = re.finditer(r'IAA\d+|([0-9]+\.[0-9]+)\s*(?:b\s*)?±\s*([0-9]+\.[0-9]+)', flat)
    mat, cur, vals = {}, None, []
    for m in toks:
        if m.group(0).startswith('IAA'):
            if cur is not None and len(vals) == 8:
                for c, v in zip(ARFS, vals):
                    mat[(c, cur)] = v
            cur = m.group(0)
            vals = []
        else:
            if cur is not None:
                vals.append(float(m.group(1)))
    if cur is not None and len(vals) == 8:
        for c, v in zip(ARFS, vals):
            mat[(c, cur)] = v
    return mat

def main():
    mat = parse_s1()
    print(f'Table S1 解析: {len(mat)} 对', flush=True)
    # C40 共进化
    seq_cache = {}
    def seqs(gene):
        agi = MAPPING[gene]
        if gene not in seq_cache:
            seq_cache[gene] = B3.read_r116(agi)
        return seq_cache[gene]
    coev = {}
    for arf in ARFS:
        s1 = seqs(arf)
        if not s1:
            print(f'{arf} 无缓存'); continue
        for iaa in IAAS:
            s2 = seqs(iaa)
            if not s2:
                continue
            common = sorted(set(s1) & set(s2))
            if len(common) < 15:
                continue
            a1 = t1.mafft({sp: s1[sp] for sp in common})
            a2 = t1.mafft({sp: s2[sp] for sp in common})
            sl = B3.slice_frac(a1, 0.60, 1.00)
            sl2 = B3.slice_frac(a2, 0.60, 1.00)
            if sl is None or sl2 is None:
                continue
            M1 = t1.encode(sl, sorted(sl)); M2 = t1.encode(sl2, sorted(sl2))
            APC, _ = t1.cross_mi_apc(M1, M2)
            kk = min(20, APC.size)
            coev[(arf, iaa)] = float(np.partition(APC.ravel(), -kk)[-kk:].mean())
    print(f'C40 计算: {len(coev)} 对', flush=True)

    rows = [dict(arf=a, iaa=i, sflc=mat[(a, i)], coev=coev[(a, i)])
            for (a, i) in coev if (a, i) in mat]
    # H1: non-hub 层内定量 Spearman
    nh = [r for r in rows if r['arf'] in NONHUB]
    rho, p = sps.spearmanr([r['sflc'] for r in nh], [r['coev'] for r in nh])
    h1 = dict(n=len(nh), spearman_rho=round(float(rho), 4), p=round(float(p), 6),
              direction='positive' if rho > 0 else 'negative',
              verdict=('CONFIRMED' if rho > 0 and p < 0.05 else 'NOT-CONFIRMED'))
    print('H1 non-hub 定量:', h1, flush=True)
    # H1b hub 对照（ARF4 12 对）
    hub = [r for r in rows if r['arf'] == 'ARF4']
    if len(hub) >= 10:
        rho_h, p_h = sps.spearmanr([r['sflc'] for r in hub], [r['coev'] for r in hub])
        h1b = dict(n=len(hub), rho=round(float(rho_h), 4), p=round(float(p_h), 6))
    else:
        h1b = dict(n=len(hub), note='n<10 悬置')
    print('H1b ARF4 对照:', h1b, flush=True)
    # H2: 二分辅助
    hi = [r['coev'] for r in nh if r['sflc'] >= 0.15]
    lo = [r['coev'] for r in nh if r['sflc'] <= 0.05]
    p2 = sps.mannwhitneyu(hi, lo, alternative='greater').pvalue if hi and lo else None
    h2 = dict(n_hi=len(hi), n_lo=len(lo),
              hi_med=round(float(np.median(hi)), 4) if hi else None,
              lo_med=round(float(np.median(lo)), 4) if lo else None,
              one_sided_p=round(float(p2), 6) if p2 is not None else None,
              verdict=('SUPPORT' if p2 is not None and p2 < 0.05 else 'NOT-SUPPORTED'))
    print('H2 二分辅助:', h2, flush=True)
    # H3: 跨研究方向一致性
    h3 = dict(direction_consistent=bool(np.median(hi) > np.median(lo)) if hi and lo else None)
    out = dict(freeze='b3b_sflc_freeze.json', n_pairs_computed=len(rows),
               evaluation=dict(nonhub=len(nh), hub4=len(hub)),
               H1=h1, H1b_ARF4_control=h1b, H2=h2, H3=h3,
               rows=rows)
    json.dump(out, open(os.path.join(HERE, 'output', 'cogene_auxarf', 'b3b_sflc_output.json'), 'w'),
              ensure_ascii=False, indent=1)
    print('OK b3b_sflc_output.json', flush=True)

if __name__ == '__main__':
    main()

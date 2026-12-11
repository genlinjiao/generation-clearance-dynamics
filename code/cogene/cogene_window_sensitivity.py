#!/usr/bin/env python3
"""cogene_window_sensitivity.py — C40 窗口宽度敏感性（notes r5 #4 处置）。

对 Y2H 全矩阵（550 对）重算 C30（0.70-1.00）/C40（0.60-1.00）/C50（0.50-1.00）
三窗口的 top-20 APC 分数，比较 Y2H δ 与 SFLC 60 对 ρ 随窗口的变化。
mafft 每对只跑一次（复用于三窗口）。输出 cogene_window_sensitivity.json。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cogene_test1 as t1
from cogene_auxarf_full import (read_r116, slice_frac, PAIRS, MAPPING)

WINDOWS = (('C30', 0.70, 1.00), ('C40', 0.60, 1.00), ('C50', 0.50, 1.00))
OUT = os.path.join(HERE, 'output', 'cogene_auxarf', 'cogene_window_sensitivity.json')
NONHUB = ['ARF1', 'ARF9', 'ARF10', 'ARF12', 'ARF18']


def cliffs(y, x):
    uy = np.concatenate([y, x])
    ranks = sps.rankdata(uy)
    U = ranks[:len(y)].sum() - len(y) * (len(y) + 1) / 2
    return 2 * U / (len(y) * len(x)) - 1


def main():
    import random
    rng = random.Random(20261211)
    todo = []
    for p in PAIRS:
        arf, iaa = p['arf'], p['iaa']
        at1, at2 = MAPPING.get(arf), MAPPING.get(iaa)
        if not at1 or not at2:
            continue
        v, s = p['vernoux'], p['this_study']
        grp = 'YY' if (v == 'YES' and s == 'YES') else ('NN' if (v == 'NO' and s == 'NO') else 'mix')
        todo.append((at1, at2, arf, iaa, grp))
    # 分层子集：全部 non-hub 对 + 每 IAA 块随机 ≤5 对（含 hub/ARF 全谱）
    by_iaa = {}
    subset = []
    for t in todo:
        if t[2] in NONHUB:
            subset.append(t)
        else:
            by_iaa.setdefault(t[3], []).append(t)
    for iaa, lst in by_iaa.items():
        subset.extend(rng.sample(lst, min(5, len(lst))))
    todo = subset
    print('窗口敏感性 分层子集对数:', len(todo), flush=True)

    seq_cache, rows = {}, []
    n_done = 0
    for i, (at1, at2, arf, iaa, grp) in enumerate(todo):
        for g in (at1, at2):
            if g not in seq_cache:
                seq_cache[g] = read_r116(g)
        s1, s2 = seq_cache.get(at1), seq_cache.get(at2)
        if not s1 or not s2:
            continue
        common = sorted(set(s1) & set(s2))
        if len(common) < 15:
            continue
        try:
            a1 = t1.mafft({sp: s1[sp] for sp in common})
            a2 = t1.mafft({sp: s2[sp] for sp in common})
        except Exception as e:
            print(f'mafft 失败 {arf}-{iaa}: {e}', flush=True)
            continue
        row = dict(arf=arf, iaa=iaa, group=grp, nonhub=arf in NONHUB)
        ok = True
        for wname, lo, hi in WINDOWS:
            sl = slice_frac(a1, lo, hi)
            sl2 = slice_frac(a2, lo, hi)
            if sl is None or sl2 is None:
                ok = False
                break
            M1 = t1.encode(sl, sorted(sl)); M2 = t1.encode(sl2, sorted(sl2))
            APC, _ = t1.cross_mi_apc(M1, M2)
            flat = np.sort(APC.ravel())[::-1]
            # top-k 敏感性（#3）：C40 窗口保存多 k 值
            if wname == 'C40':
                for kk in (5, 10, 20, 50):
                    row[f'apc_C40_top{kk}'] = float(flat[:min(kk, flat.size)].mean())
                row['apc_C40_full'] = float(flat.mean())
            kk = min(20, APC.size)
            row[f'apc_{wname}'] = float(flat[:kk].mean())
        if ok:
            rows.append(row)
            n_done += 1
            if n_done % 25 == 0:
                print(f'  完成 {n_done} 对…', flush=True)

    # ── 统计：Y2H δ 与（若有 SFLC 标签）60 对 ρ ──
    res = dict(n_pairs=len(rows), windows=[w[0] for w in WINDOWS], stats={}, topk={})
    for wname, _, _ in WINDOWS:
        yy = np.array([r[f'apc_{wname}'] for r in rows if r['group'] == 'YY'])
        nn = np.array([r[f'apc_{wname}'] for r in rows if r['group'] == 'NN'])
        d = cliffs(yy, nn)
        u = sps.mannwhitneyu(yy, nn, alternative='greater')
        res['stats'][wname] = dict(
            y2h_delta=round(float(d), 4), y2h_p_one_sided=float(u.pvalue),
            n_yy=len(yy), n_nn=len(nn))
        print(wname, res['stats'][wname], flush=True)
    # top-k 敏感性（C40 窗口）
    for key in ('apc_C40_top5', 'apc_C40_top10', 'apc_C40_top20', 'apc_C40_top50',
                'apc_C40_full'):
        yy = np.array([r[key] for r in rows if r['group'] == 'YY' and key in r])
        nn = np.array([r[key] for r in rows if r['group'] == 'NN' and key in r])
        if len(yy) > 10 and len(nn) > 10:
            d = cliffs(yy, nn)
            u = sps.mannwhitneyu(yy, nn, alternative='greater')
            res['topk'][key] = dict(delta=round(float(d), 4), p=float(u.pvalue))
            print(key, res['topk'][key], flush=True)
    json.dump(dict(summary=res, rows=rows), open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('OK', OUT, flush=True)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""cogene_auxarf_iaa17_fix.py — 修正 IAA17 mapping 错误：用 AT1G04250 缓存重算 19 对。

B3 fetch 用了 Piya Table1 拷贝的错误 AGI（AT1G04251，非蛋白编码基因），
缓存 homology_AT1G04251.json 无 AT 参照 → slice_frac 回退到非 AT 物种参照，
口径与其它 512 行不可比。本脚本用 homology_AT1G04250.json（正确 IAA17，
有 AT 序列 258aa）重算 19 对 apc_C40/N40 并更新 full_output。
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cogene_auxarf_full as B3
import cogene_test1 as t1

def main():
    cache = B3.read_r116('AT1G04250')
    if not cache or 'arabidopsis_thaliana' not in cache:
        print('AT1G04250 缓存缺 AT 序列，中止')
        return
    seqs_iaa17 = cache
    full = json.load(open(B3.OUT, encoding='utf-8'))
    rows = full['rows']
    n_fix, n_skip = 0, 0
    for r in rows:
        if r.get('iaa') != 'IAA17':
            continue
        arf = r['arf']
        at1 = B3.MAPPING.get(arf)
        if not at1:
            n_skip += 1; continue
        s1 = B3.read_r116(at1)
        if not s1:
            n_skip += 1; continue
        common = sorted(set(s1) & set(seqs_iaa17))
        if len(common) < 15:
            r.pop('apc_C40', None); r.pop('apc_N40', None)
            r['skipped'] = f'n={len(common)}'
            n_skip += 1; continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: seqs_iaa17[sp] for sp in common})
        r.pop('skipped', None)
        for wname, lo, hi in (('C40', 0.60, 1.00), ('N40', 0.00, 0.40)):
            sl = B3.slice_frac(a1, lo, hi)
            sl2 = B3.slice_frac(a2, lo, hi)
            if sl is None or sl2 is None:
                r.pop('apc_C40', None); r.pop('apc_N40', None)
                r['skipped'] = f'empty {wname}'
                break
            M1 = t1.encode(sl, sorted(sl)); M2 = t1.encode(sl2, sorted(sl2))
            APC, _ = t1.cross_mi_apc(M1, M2)
            kk = min(20, APC.size)
            r[f'apc_{wname}'] = round(float(np.partition(APC.ravel(), -kk)[-kk:].mean()), 4)
        if 'apc_C40' in r and r.get('apc_N40'):
            r['ratio_C_N'] = round(r['apc_C40'] / r['apc_N40'], 4)
        else:
            r.pop('ratio_C_N', None)
        n_fix += 1
        print(f'  {arf}×IAA17 重算: C40={r.get("apc_C40")} N40={r.get("apc_N40")}', flush=True)
    full['rows'] = rows
    full['iaa17_fix_note'] = ('IAA17 AGI 修正 AT1G04251(非蛋白编码)->AT1G04250(P93830)；'
                              '19 对用 AT1G04250 缓存重算（原行无 AT 参照口径不可比）')
    json.dump(full, open(B3.OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(f'重算 {n_fix} 对，跳过 {n_skip}', flush=True)

if __name__ == '__main__':
    main()

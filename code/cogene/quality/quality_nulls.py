#!/usr/bin/env python3
"""quality_nulls.py — 质量轮 Q2/Q4（冻结 quality_round_freeze_20261212.json 字面执行）。

Q4  物种配对行置换 null：431 个 concordant 对，C40 top-20 obs + N_perm 次行置换 null，
    逐对记录 obs/null_mean/null_sd/池大小/物种数；复现检查 obs 对存档 apc_C40。
Q2  无关伙伴对照：19 个 ARF × 6 个非 ARF 互作伙伴，同一管线，记录 top-20 与池大小。

分片并行（nohup 下 multiprocessing.Pool 会死锁，改用多进程分片）：
    python3 quality_nulls.py --mode q4 --shard 0 --nshard 8
    python3 quality_nulls.py --mode q4 --merge --nshard 8
    python3 quality_nulls.py --mode q2 --shard 0 --nshard 4
    python3 quality_nulls.py --mode q2 --merge --nshard 4
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1  # noqa: E402
import cogene_auxarf_full as full  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ODIR = os.path.join(HERE, 'output', 'cogene_auxarf')
N_PERM = 40
TOPK = 20
SEED = 20261212
PARTNERS = {'SEP3': 'AT1G24260', 'AG': 'AT4G18960', 'PHB': 'AT2G34710',
            'KAN': 'AT5G16560', 'LFY': 'AT5G61850', 'PIN1': 'AT1G73590'}
_seq_cache = {}


def seqs(g):
    if g not in _seq_cache:
        _seq_cache[g] = full.read_r116(g)
    return _seq_cache[g]


def top20(M1, M2):
    APC, _ = t1.cross_mi_apc(M1, M2)
    kk = min(TOPK, APC.size)
    return float(np.partition(APC.ravel(), -kk)[-kk:].mean()), APC.shape


def analyse(at1, at2, n_perm=0, seed=SEED):
    """主管线逐步相同；n_perm>0 时附加行置换 null。"""
    s1, s2 = seqs(at1), seqs(at2)
    if not s1 or not s2:
        return dict(skipped='no cache')
    common = sorted(set(s1) & set(s2))
    if len(common) < 15:
        return dict(skipped=f'n={len(common)}')
    a1 = t1.mafft({sp: s1[sp] for sp in common})
    a2 = t1.mafft({sp: s2[sp] for sp in common})
    sl, sl2 = full.slice_frac(a1, 0.60, 1.00), full.slice_frac(a2, 0.60, 1.00)
    if sl is None or sl2 is None:
        return dict(skipped='empty window')
    names = sorted(sl)
    M1, M2 = t1.encode(sl, names), t1.encode(sl2, names)
    obs, shape = top20(M1, M2)
    out = dict(n=len(common), obs=round(obs, 4), C1=int(shape[0]), C2=int(shape[1]),
               pool=int(shape[0] * shape[1]))
    if n_perm > 0:
        rng = np.random.default_rng(seed)
        null = np.empty(n_perm)
        for i in range(n_perm):
            null[i] = top20(M1, M2[rng.permutation(M2.shape[0])])[0]
        out.update(null_mean=round(float(null.mean()), 4), null_sd=round(float(null.std(ddof=1)), 4),
                   excess=round(obs - float(null.mean()), 4),
                   z=round(float((obs - null.mean()) / (null.std(ddof=1) + 1e-12)), 3))
    return out


def q4_pairs():
    d = json.load(open(os.path.join(ODIR, 'cogene_auxarf_full_output.json')))
    rows = [r for r in d['rows'] if r.get('group') in ('YY', 'NN') and 'apc_C40' in r]
    return [(r['arf'], r['iaa'], r['group'], r['apc_C40']) for r in rows]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['q2', 'q4'], required=True)
    ap.add_argument('--shard', type=int, default=-1)
    ap.add_argument('--nshard', type=int, default=1)
    ap.add_argument('--merge', action='store_true')
    a = ap.parse_args()
    tag = 'quality_q4' if a.mode == 'q4' else 'quality_q2'
    if a.merge:
        recs = []
        for i in range(a.nshard):
            p = os.path.join(ODIR, f'{tag}_shard_{i}.json')
            if os.path.exists(p):
                recs.extend(json.load(open(p)))
        json.dump(recs, open(os.path.join(ODIR, f'{tag}_rows.json'), 'w'), ensure_ascii=False, indent=1)
        print(f'{tag} merge: {len(recs)} 条 -> {tag}_rows.json', flush=True)
        return
    if a.mode == 'q4':
        todo = [('arf', arf, full.MAPPING[arf], iaa, full.MAPPING[iaa], g, ref)
                for arf, iaa, g, ref in q4_pairs()
                if full.MAPPING.get(arf) and full.MAPPING.get(iaa)]
    else:
        arfs = sorted({r[0] for r in q4_pairs()})
        todo = [('partner', arf, full.MAPPING[arf], pt, at, None, None)
                for arf in arfs for pt, at in PARTNERS.items()]
    mine = [x for i, x in enumerate(todo) if i % a.nshard == a.shard]
    outp = os.path.join(ODIR, f'{tag}_shard_{a.shard}.json')
    res = json.load(open(outp)) if os.path.exists(outp) else []
    done = {(x['left'], x['right']) for x in res}
    t0 = time.time()
    for k, (_, lname, at1, rname, at2, g, ref) in enumerate(mine):
        if (lname, rname) in done:
            continue
        try:
            r = analyse(at1, at2, n_perm=N_PERM if a.mode == 'q4' else 0)
        except Exception as e:  # noqa: BLE001
            r = dict(skipped=f'error: {str(e)[:80]}')
        r.update(left=lname, right=rname, group=g, ref_apc_C40=ref)
        res.append(r)
        if (k + 1) % 10 == 0:
            json.dump(res, open(outp, 'w'), ensure_ascii=False, indent=1)
            print(f'{tag} shard {a.shard}: {k + 1}/{len(mine)} ({time.time() - t0:.0f}s)', flush=True)
    json.dump(res, open(outp, 'w'), ensure_ascii=False, indent=1)
    print(f'{tag} shard {a.shard} DONE {len(res)}/{len(mine)} ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main()

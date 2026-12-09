#!/usr/bin/env python3
"""b4_direction_followup.py — B4 方向与逐维解读（无新自由度，只报告观测）。"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b4_hybrid as B
from scipy import stats as sps

def main():
    full = json.load(open(B.__dict__ if False else os.path.join(HERE, 'output', 'cogene_auxarf',
                                                                'cogene_auxarf_full_output.json')))
    rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
    genes = sorted({r['arf'] for r in rows} | {r['iaa'] for r in rows})
    fdir = os.path.join(HERE, 'output', 'cogene_auxarf', 'af_models')
    geo = {}
    for g in genes:
        p = os.path.join(fdir, f'AF-{g}.pdb')
        if os.path.exists(p):
            try:
                geo[g] = B.window_feats(p)
            except Exception:
                pass
    F = np.array([geo[g]['feats'] for g in geo])
    mu, sd = F.mean(0), F.std(0) + 1e-9
    zs = {g: ((np.array(geo[g]['feats']) - mu) / sd) for g in geo}

    data = []
    for r in rows:
        a, b = r['arf'], r['iaa']
        if a not in geo or b not in geo:
            continue
        d = zs[a] - zs[b]
        data.append(dict(y=1 if r['group'] == 'YY' else 0,
                         g3=float(np.linalg.norm(d)),
                         dims=[float(x) for x in np.abs(d)],
                         coev=r['apc_C40']))
    y = np.array([d['y'] for d in data])
    g3 = np.array([d['g3'] for d in data])
    yy, nn = g3[y == 1], g3[y == 0]
    out = dict(
        n=len(data), yy=int(y.sum()), nn=int((1 - y).sum()),
        G3_direction=dict(
            yy_median=round(float(np.median(yy)), 4), nn_median=round(float(np.median(nn)), 4),
            interpretation=('YY 对窗口特征距离更小（相似者互作偏好）' if np.median(yy) < np.median(nn)
                            else 'YY 对窗口特征距离更大（相异者互作偏好）'),
            mwu_p=round(float(sps.mannwhitneyu(yy, nn, alternative='two-sided').pvalue), 8)),
        dims_absmad=dict(),
        per_dim=dict(names=['kd', 'charge', 'donor', 'acceptor', 'shell']))
    names = ['kd', 'charge', 'donor', 'acceptor', 'shell']
    for k, nm in enumerate(names):
        dv = np.array([d['dims'][k] for d in data])
        yy_d, nn_d = dv[y == 1], dv[y == 0]
        out['per_dim'][f'yy_med_{nm}'] = round(float(np.median(yy_d)), 4)
        out['per_dim'][f'nn_med_{nm}'] = round(float(np.median(nn_d)), 4)
        out['per_dim'][f'mwu_p_{nm}'] = round(float(sps.mannwhitneyu(yy_d, nn_d, alternative='two-sided').pvalue), 6)
    # 共进化通道在 YY/NN 的方向（B3 已知：YY 更高）
    coev = np.array([d['coev'] for d in data])
    out['coev_direction'] = dict(yy_median=round(float(np.median(coev[y == 1])), 4),
                                 nn_median=round(float(np.median(coev[y == 0])), 4))
    json.dump(out, open(os.path.join(HERE, 'output', 'cogene_auxarf', 'b4_direction_output.json'), 'w'),
              ensure_ascii=False, indent=1)
    print(json.dumps({k: out[k] for k in ('G3_direction', 'coev_direction')}, ensure_ascii=False, indent=1))
    print('per_dim:', json.dumps(out['per_dim'], ensure_ascii=False)[:400])

if __name__ == '__main__':
    main()

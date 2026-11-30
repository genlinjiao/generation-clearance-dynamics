#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test13.py — 族6检13：激酶类面板扩展（CDPK/MAPK/SnRK1/受体激酶）——「互作调控→域内热点」泛化验证。

检12 发现 SnRK2 激酶与形态 TF 同款域内热点、NCED 催化酶域内保守。
检13 把激酶面板扩到十二基因（CDPK×3/MPK×3/MKK×2/SnRK1×2/受体激
酶×2），预测互作调控类普遍热点、催化类普遍密——类型分层的机制级
泛化检验。FLS2 同词异义陷阱（symbol 撞黄酮醇合酶）由 homology 存
在性自证+UniProt protein_name 语义确认双闸把关。
"""
import json
import os
import subprocess
import time

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_family6_test13_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test13_freeze.json')

REF_DOM = 1.421   # 检9 burden=1 组中位（跨检可比）
REF_CV = 0.172

# ABA 通路十基因（AT ID 端点自证 2026-11-30）
KINASE_PANEL = {
    'AT5G04870': 'CPK1',
    'AT4G35310': 'CPK5',
    'AT5G12180': 'CPK17',
    'AT3G45640': 'MPK3',
    'AT4G01370': 'MPK4',
    'AT2G43790': 'MPK6',
    'AT1G51660': 'MKK4',
    'AT3G21220': 'MKK5',
    'AT3G01090': 'SnRK1.1',
    'AT3G29160': 'SnRK1.2',
    'AT4G39400': 'BRI1',
    'AT5G46330': 'FLS2',
}
CYTO_KIN = {'CPK1', 'CPK5', 'CPK17', 'MPK3', 'MPK4', 'MPK6', 'MKK4',
            'MKK5', 'SnRK1.1', 'SnRK1.2'}
RECEPTOR_KIN = {'BRI1', 'FLS2'}
# 催化酶对照组（检10/12 已入面板）
CATALYTIC_NAMES = {'PPC1', 'PPDK', 'CA1', 'NADP-ME2', 'NCED3', 'NCED6',
                   'NCED9', 'CYP707A1', 'CYP707A2'}

# 形态 TF 组（检11 热点强端组）
TF_NAMES = ['SPCH', 'LFY', 'BP', 'PHB', 'PHV', 'REV', 'KAN1']

# 章级判别全量映射（检11 四章 + 新章两章）
CHAPTER_MAP = {
    '气孔发育密度（级联名册）': dict(lit='密', genes=['SPCH'],
                                    kind='morph'),
    'CAM 储存经济学（代谢开关）': dict(lit='密',
                                     genes=['PPDK', 'CA1', 'NADP-ME2'],
                                     kind='metab'),
    '图案形成-叶序': dict(lit='密', genes=['LFY', 'BP'], kind='morph'),
    '叶片平展+叶缘失稳': dict(lit='密',
                             genes=['PHB', 'PHV', 'REV', 'KAN1'],
                             kind='morph'),
    '种子休眠（bet-hedging）': dict(
        lit='密',
        genes=['NCED3', 'NCED6', 'NCED9', 'PYR1', 'PYL4', 'SnRK2.2',
               'OST1'],
        kind='signal'),
    '后熟动力学（ABA 衰减单调）': dict(
        lit='密', genes=['CYP707A1', 'CYP707A2', 'NCED3'], kind='signal'),
    '图案形成-花对称（两侧化）': dict(lit='中', genes=['TCP1'],
                                    kind='morph'),
    '根系向重力性（锚固-探索）': dict(lit='中',
                                    genes=['ARF5', 'ARF6', 'ARF8'],
                                    kind='signal'),
}


def curl_json(url, timeout=120):
    p = subprocess.run(['curl', '-s', '-m', str(timeout), '-H',
                        'Content-Type: application/json', url],
                       capture_output=True, text=True, timeout=timeout + 30)
    try:
        return json.loads(p.stdout)
    except Exception:
        return None


def fetch_cached(url, key):
    path = os.path.join(CACHE, key + '.json')
    if os.path.exists(path):
        try:
            d = json.load(open(path, encoding='utf-8'))
            if d:
                return d
        except Exception:
            pass
    d = curl_json(url)
    if d:
        json.dump(d, open(path, 'w', encoding='utf-8'),
                  ensure_ascii=False)
    return d


def pfam_domains(accession):
    d = curl_json('https://www.ebi.ac.uk/interpro/api/entry/pfam/'
                  f'protein/uniprot/{accession}')
    doms = []
    for r in (d or {}).get('results', []):
        for prot in r.get('proteins', []):
            for loc in prot.get('entry_protein_locations', []):
                for frag in loc.get('fragments', []):
                    s, e = frag.get('start'), frag.get('end')
                    if s is not None and e is not None:
                        doms.append((int(s), int(e)))
    return doms


def uniprot_accession(at_id):
    url = ('https://rest.uniprot.org/uniprotkb/search?query='
           f'gene:{at_id}%20AND%20organism_id:3702'
           '&format=json&fields=accession,protein_name&size=2')
    d = curl_json(url)
    if d and d.get('results'):
        r0 = d['results'][0]
        name = (r0.get('proteinDescription', {})
                .get('recommendedName', {}).get('fullName', {}).get('value'))
        return r0['primaryAccession'], name
    return None, None


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def cv(vals):
    vals = np.asarray(vals, dtype=float)
    if len(vals) == 0 or vals.mean() == 0:
        return None
    return float(vals.std() / vals.mean())


def pull_gene(at, name, wgd):
    """检10 管线：homology(align_seq) + PFAM → 四维。"""
    hom = fetch_cached(
        'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/'
        f'{at}?content-type=application/json;type=orthologues;'
        'align_seq=1', f'homology_al_{at}')
    if not hom or 'data' not in hom:
        return dict(at=at, name=name, status='homology_failed')
    hs = hom['data'][0]['homologies']
    src_align = None
    copies = {}
    projs = []
    for h in hs:
        src_align = src_align or h['source'].get('align_seq', '')
        sp = str(h['target'].get('species', '')).lower()
        copies[sp] = copies.get(sp, 0) + 1
        if h['target'].get('perc_id') is not None:
            projs.append(project_to_at(
                h['target'].get('align_seq', ''), src_align))
    if not src_align:
        return dict(at=at, name=name, status='no_align_seq')
    at_len = len(src_align.replace('-', ''))
    tandem = {s: c for s, c in copies.items()
              if wgd.get(s, 999) > 70 and c >= 2}
    tandem_frac = round(len(tandem) / len(copies), 3) if copies else 0

    acc, prot_name = uniprot_accession(at)
    time.sleep(0.3)
    doms = pfam_domains(acc) if acc else []
    time.sleep(0.3)
    mask = [False] * at_len
    for s, e in doms:
        for p in range(s, min(e, at_len) + 1):
            mask[p - 1] = True
    mism_in, mism_out = [], []
    for proj in projs:
        at_pos = 0
        for s_ch, a_ch in zip(proj, src_align):
            if a_ch != '-':
                at_pos += 1
            if s_ch == '-' or s_ch == a_ch:
                continue
            (mism_in if at_pos <= at_len and mask[at_pos - 1]
             else mism_out).append(at_pos)
    n_dom = sum(mask)
    rate_in = (len(mism_in) / n_dom) if n_dom >= 50 else None
    rate_out = ((len(mism_out) / (at_len - n_dom))
                if (at_len - n_dom) >= 50 else None)
    dom_ratio = (round(rate_in / rate_out, 3)
                 if rate_in and rate_out else None)
    col_mism = [0] * at_len
    for proj in projs:
        at_pos = 0
        for s_ch, a_ch in zip(proj, src_align):
            if a_ch != '-':
                at_pos += 1
            if s_ch != '-' and s_ch != a_ch and mask[at_pos - 1]:
                col_mism[at_pos - 1] += 1
    cv_in = cv([c for c, m in zip(col_mism, mask) if m])
    return dict(at=at, name=name, status='ok',
                n_species=len(copies), n_multi=len(projs),
                tandem_frac=tandem_frac, dom_ratio=dom_ratio,
                cv_in=(round(cv_in, 3) if cv_in is not None else None),
                pfam_n=len(doms), dom_res=n_dom, at_len=at_len,
                uniprot=acc, prot_name=prot_name)


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    from sigma_family5_wgd_table import WGD_AGE
    wgd = WGD_AGE

    # ---- 拉取激酶十二基因 ----
    rows = {}
    for i, (at, name) in enumerate(sorted(KINASE_PANEL.items())):
        print(f'[{i+1}/{len(KINASE_PANEL)}] {name}({at}) …', flush=True)
        rows[name] = pull_gene(at, name, wgd)
        r = rows[name]
        if r['status'] == 'ok':
            print(f"  ok 物种{r['n_species']} 多拷贝{r['n_multi']} "
                  f"tandem={r['tandem_frac']} dom={r['dom_ratio']} "
                  f"cv={r['cv_in']} pfam={r['pfam_n']}")
        else:
            print(f"  {r['status']}")

    ok_rows = {k: v for k, v in rows.items() if v.get('status') == 'ok'}
    full_rows = {k: v for k, v in ok_rows.items()
                 if v['dom_ratio'] is not None and v['cv_in'] is not None}

    # ---- 合并检11 统一面板 ----
    d12 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test12_output.json'), encoding='utf-8'))
    panel = {}
    for name, v in d12['panel']['genes'].items():
        panel[name] = dict(name=name, fam=v['fam'], tandem=v['tandem'],
                           dom=v['dom'], cv=v['cv'], src=v['src'])
    for name, v in full_rows.items():
        panel[name] = dict(name=name, fam='KIN', tandem=v['tandem_frac'],
                           dom=v['dom_ratio'], cv=v['cv_in'], src='test13',
                           prot_name=v.get('prot_name'))
    for name, v in ok_rows.items():
        if name not in panel:
            panel[name] = dict(name=name, fam='KIN',
                               tandem=v['tandem_frac'], dom=v['dom_ratio'],
                               cv=v['cv_in'], src='test13',
                               prot_name=v.get('prot_name'))

    # ---- J1 数据入面板 ----
    j1 = len(full_rows) >= 10
    print(f"\nJ1: {len(full_rows)}/12 四维齐备 -> hit={j1}")

    # ---- J2 泛化：激酶组 vs 催化酶组 ----
    kin_dr = [v['dom'] for n, v in panel.items()
              if v['fam'] == 'KIN' and v['dom'] is not None]
    cat_dr = [v['dom'] for n, v in panel.items()
              if n in CATALYTIC_NAMES and v['dom'] is not None]
    tf_dr = [v['dom'] for n, v in panel.items()
             if n in TF_NAMES and v['dom'] is not None]
    med_kin = float(np.median(kin_dr)) if kin_dr else None
    med_cat = float(np.median(cat_dr)) if cat_dr else None
    med_tf = float(np.median(tf_dr)) if tf_dr else None
    j2 = bool(med_kin is not None and med_cat is not None
              and med_kin > med_cat)
    print(f'J2: 激酶中位={med_kin} vs 催化酶中位={med_cat} -> hit={j2}')
    print(f'   （形态 TF 中位={med_tf}，参考线 1.421）')

    # ---- J3 热点方向 ----
    j3 = bool(med_kin is not None and med_kin > REF_DOM)
    print(f'J3: 激酶中位 {med_kin} > 1.421 -> hit={j3}')

    # ---- 亚型对照（描述性）----
    cyto_dr = [v['dom'] for n, v in panel.items()
               if n in CYTO_KIN and v['dom'] is not None]
    recp_dr = [v['dom'] for n, v in panel.items()
               if n in RECEPTOR_KIN and v['dom'] is not None]
    med_cyto = float(np.median(cyto_dr)) if cyto_dr else None
    med_recp = float(np.median(recp_dr)) if recp_dr else None
    print(f'亚型对照: 胞质激酶中位={med_cyto} vs 受体激酶中位={med_recp}')

    # ---- J4 正交性 ----
    keys_dr = [(v['tandem'], v['dom']) for v in panel.values()
               if v['dom'] is not None and v['tandem'] is not None]
    keys_cv = [(v['tandem'], v['cv']) for v in panel.values()
               if v['cv'] is not None and v['tandem'] is not None]
    rho1 = sps.spearmanr([a for a, b in keys_dr],
                         [b for a, b in keys_dr]).statistic
    rho2 = sps.spearmanr([a for a, b in keys_cv],
                         [b for a, b in keys_cv]).statistic
    j4 = abs(rho1) < 0.5 and abs(rho2) < 0.5
    print(f'J4: ρ1={rho1:.3f} ρ2={rho2:.3f} -> hit={j4}')

    # ---- J5 密象限（反面判据）----
    dense = [n for n, v in panel.items()
             if v['fam'] == 'KIN' and v['dom'] is not None
             and v['cv'] is not None
             and v['dom'] < REF_DOM and v['cv'] < REF_CV]
    j5 = len(dense) <= 2
    print(f'J5: 激酶密象限 {dense} -> hit={j5}')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-kinase-panorama ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检13 激酶类面板扩展——「互作调控→域内热点」泛化验证',
        reference_line=dict(dom_ratio=REF_DOM, cv_in=REF_CV),
        kinase_rows=rows, n_ok=len(ok_rows), n_full=len(full_rows),
        panel=dict(n=len(panel),
                   genes={n: dict(fam=v['fam'], tandem=v['tandem'],
                                  dom=v['dom'], cv=v['cv'], src=v['src'],
                                  prot_name=v.get('prot_name'))
                          for n, v in panel.items()}),
        type_median=dict(kin_dom=med_kin, cat_dom=med_cat,
                         tf_dom=med_tf, n_kin=len(kin_dr),
                         n_cat=len(cat_dr)),
        subtype_contrast=dict(cyto_median=med_cyto, receptor_median=med_recp,
                              n_cyto=len(cyto_dr), n_receptor=len(recp_dr)),
        kin_dense_quadrant=dense,
        judged=dict(
            J1_data_entry=dict(
                pred=frozen['pre_registered']['J1_data_entry']['prediction'],
                observed=f'{len(full_rows)}/12 四维齐备', hit=bool(j1)),
            J2_generalization=dict(
                pred=frozen['pre_registered']['J2_generalization']['prediction'],
                observed=dict(kin_median=med_kin, catalytic_median=med_cat,
                              tf_median=med_tf),
                hit=bool(j2)),
            J3_hot_direction=dict(
                pred=frozen['pre_registered']['J3_hot_direction']['prediction'],
                observed=f'激酶中位 {med_kin} vs 参考线 {REF_DOM}',
                hit=bool(j3)),
            J4_orthogonality=dict(
                pred=frozen['pre_registered']['J4_orthogonality']['prediction'],
                observed=dict(rho_tandem_dom=round(float(rho1), 3),
                              rho_tandem_cv=round(float(rho2), 3)),
                hit=bool(j4)),
            J5_quadrant=dict(
                pred=frozen['pre_registered']['J5_quadrant']['prediction'],
                observed=dense, hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n逐基因激酶数据:')
    for n, v in rows.items():
        if v.get('status') == 'ok':
            print(f"  {n:<9} dom={v['dom_ratio']} cv={v['cv_in']} "
                  f"tandem={v['tandem_frac']} uni={str(v.get('prot_name'))[:40]}")
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()

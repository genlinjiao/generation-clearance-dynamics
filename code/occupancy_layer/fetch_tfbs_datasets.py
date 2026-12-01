#!/usr/bin/env python3
"""抓取 BAUMGART 条件分辨 TFBS 峰集 (FNR/Fur/H-NS/Lrp/Fis 多条件门控 TF)"""
import json, os, subprocess, sys

URL = 'https://regulondb.ccg.unam.mx/graphql'
OUT = os.path.dirname(os.path.abspath(__file__))

DATASETS = {
    'RHTECOLIBSD00225': 'FNR',
    'RHTECOLIBSD00226': 'Fur',
    'RHTECOLIBSD00227': 'Fur',
    'RHTECOLIBSD00228': 'Fur',
    'RHTECOLIBSD00229': 'H-NS',
    'RHTECOLIBSD00230': 'H-NS',
    'RHTECOLIBSD00231': 'H-NS',
    'RHTECOLIBSD00232': 'H-NS',
    'RHTECOLIBSD00233': 'Fis',
    'RHTECOLIBSD00234': 'Fis',
    'RHTECOLIBSD00239': 'Lrp',
    'RHTECOLIBSD00240': 'Lrp',
    'RHTECOLIBSD00241': 'Lrp',
    'RHTECOLIBSD00242': 'Lrp',
    'RHTECOLIBSD00243': 'Lrp',
    'RHTECOLIBSD00244': 'Lrp',
    'RHTECOLIBSD00245': 'Lrp',
    'RHTECOLIBSD00246': 'Lrp',
    'RHTECOLIBSD00247': 'Lrp',
}


def post_curl(query, timeout=180):
    r = subprocess.run(['curl', '-s', '--max-time', str(timeout), '-x', 'http://127.0.0.1:7890',
                        '-X', 'POST', URL, '-H', 'Content-Type: application/json',
                        '-d', json.dumps({"query": query})], capture_output=True, text=True)
    try:
        return json.loads(r.stdout)
    except Exception:
        return {'_err': r.stdout[:300]}


def fetch_condition(dsid):
    q = ('{ A: getDatasetByID(datasetID: "%s") { experimentCondition objectsTested { name } } }' % dsid)
    r = post_curl(q)
    a = (r.get('data') or {}).get('A') or {}
    return a.get('experimentCondition') or '', [o.get('name') for o in (a.get('objectsTested') or [])]


def fetch_tfbs(dsid):
    """分页拉取 DatasetTFBinding 记录"""
    rows, page, page_size = [], 0, 100
    while True:
        q = ('{ getAllTFBindingOfDataset(datasetId: "%s", limit: %d, page: %d) '
             '{ _id chrLeftPosition chrRightPosition strand score sequence '
             'foundRIs { _id } } }' % (dsid, page_size, page))
        r = post_curl(q)
        data = (r.get('data') or {}).get('getAllTFBindingOfDataset')
        if data is None:
            err = json.dumps(r, default=str)[:200]
            print(f'    ERR page {page}: {err}', flush=True)
            return rows, err
        if not data:
            break
        rows.extend(data)
        if len(data) < page_size:
            break
        page += 1
    return rows, None


def main():
    catalog = {}
    out = {}
    for dsid, tf in DATASETS.items():
        cond, objs = fetch_condition(dsid)
        rows, err = fetch_tfbs(dsid)
        print(f'{dsid} [{tf}] rows={len(rows)} cond={cond[:60]} err={err}', flush=True)
        catalog[dsid] = {'tf': tf, 'condition': cond, 'objects': objs,
                         'n_rows': len(rows), 'error': err}
        out[dsid] = {'tf': tf, 'condition': cond, 'rows': rows}
    json.dump(catalog, open(os.path.join(OUT, 'tfdna_dataset_catalog.json'), 'w'),
              ensure_ascii=False, indent=1)
    json.dump(out, open(os.path.join(OUT, 'tfbs_peaks_raw.json'), 'w'), ensure_ascii=False)
    print('saved: tfbs_peaks_raw.json / tfdna_dataset_catalog.json', flush=True)


if __name__ == '__main__':
    main()

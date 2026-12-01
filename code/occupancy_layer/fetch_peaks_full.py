#!/usr/bin/env python3
"""抓取 BAUMGART 条件分辨完整峰集 (getAllPeaksOfDataset 语义: 全部峰, 非数据集特有子集)"""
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


def fetch_peaks(dsid):
    rows, page, page_size = [], 0, 200
    while True:
        q = ('{ getAllPeaksOfDataset(datasetId: "%s", limit: %d, page: %d) '
             '{ _id peakLeftPosition peakRightPosition score } }' % (dsid, page_size, page))
        r = post_curl(q)
        data = (r.get('data') or {}).get('getAllPeaksOfDataset')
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
    out = {}
    for dsid, tf in DATASETS.items():
        rows, err = fetch_peaks(dsid)
        print(f'{dsid} [{tf}] peaks={len(rows)} err={err}', flush=True)
        out[dsid] = {'tf': tf, 'rows': rows, 'error': err}
    json.dump(out, open(os.path.join(OUT, 'peaks_full_raw.json'), 'w'), ensure_ascii=False)
    print('saved: peaks_full_raw.json', flush=True)


if __name__ == '__main__':
    main()

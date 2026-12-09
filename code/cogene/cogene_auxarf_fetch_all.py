#!/usr/bin/env python3
"""Compara r116 全 48 基因拉取（B3 功效升级：20 ARF + 29 IAA 全缓存）"""
import json, os, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
os.makedirs(OUT, exist_ok=True)
BASE = 'https://rest.ensembl.org'
HDRS = {'Content-Type': 'application/json', 'User-Agent': 'cogene-r116-full'}

def fetch(gene):
    url = f'{BASE}/homology/id/arabidopsis_thaliana/{gene}?content-type=2;align_seq=1;species=plants'
    req = urllib.request.Request(url, headers=HDRS)
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)

GENES = ['AT2G28350','AT1G34170','AT4G30080','AT1G77850','AT3G61830','AT1G19220',
         'AT5G62000','AT1G35240','AT1G34390','AT5G60450','AT5G20730','AT4G23980',
         'AT1G04100','AT1G04550','AT2G33310','AT4G14550','AT1G80390','AT3G04730',
         'AT1G04251','AT1G51950','AT3G23030','AT2G46990','AT3G16500','AT4G29080',
         'AT4G32280','AT3G62100','AT3G17600','AT2G01200','AT5G57420','AT1G15050',
         'AT5G43700','AT1G15580','AT1G52830','AT3G23050','AT5G65670']
fail = []
for i, g in enumerate(GENES):
    fp = os.path.join(OUT, f'homology_{g}.json')
    if os.path.exists(fp) and os.path.getsize(fp) > 10000:
        print(f'[{i+1}/{len(GENES)}] {g}: cached', flush=True); continue
    ok = False
    for attempt in range(4):
        try:
            d = fetch(g)
            nhom = sum(len(grp.get('homologies', [])) for grp in d.get('data', []))
            json.dump(d, open(fp, 'w'))
            print(f'[{i+1}/{len(GENES)}] {g}: {nhom} homologies saved', flush=True)
            ok = True; break
        except Exception as e:
            print(f'[{i+1}/{len(GENES)}] {g} attempt {attempt+1} fail: {e}', flush=True)
            time.sleep(15 if attempt < 2 else 60)
    if not ok:
        fail.append(g)
    time.sleep(3)
print('FETCH DONE; failed:', fail or '无', flush=True)

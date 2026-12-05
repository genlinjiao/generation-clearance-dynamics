#!/usr/bin/env python3
"""合并 149 蛋白组 + 物种前缀改名 → diamond 建库"""
import gzip, os, glob, subprocess, sys

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'proteome_cache_267')
OUT_ALL = os.path.join(D, 'all149_named.fa')
DB = os.path.join(D, 'all149.dmnd')

fas = sorted(glob.glob(os.path.join(D, '*.pep.all.fa.gz')))
print(f'输入文件: {len(fas)}')
if os.path.exists(DB) and os.path.getsize(DB) > 1e9:
    print('diamond 库已存在，跳过建库'); sys.exit(0)

n_seq = 0
with open(OUT_ALL, 'w') as out:
    for fa in fas:
        sp = os.path.basename(fa).split('.pep.all.fa.gz')[0]
        op = gzip.open if fa.endswith('.gz') else open
        with op(fa, 'rt') as f:
            for line in f:
                if line.startswith('>'):
                    n_seq += 1
                    out.write(f'>{sp}|{line[1:].strip()}\n')
                else:
                    out.write(line)
        print(f'  {sp} done (累计 {n_seq})', flush=True)

print(f'总序列: {n_seq}，建库中...')
subprocess.run(['diamond', 'makedb', '--in', OUT_ALL, '-d', DB], check=True)
print('DONE')

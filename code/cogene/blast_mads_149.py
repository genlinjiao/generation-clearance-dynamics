#!/usr/bin/env python3
"""12 MADS AT 蛋白 vs all149 diamond blastp → 每基因-每物种 best hit"""
import os, sys, json, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'proteome_cache_267')
DB = os.path.join(D, 'all149.dmnd')
OUT = os.path.join(HERE, 'output', 'mads149_blastp.tsv')
MADS = ['AT1G24260','AT1G69120','AT2G03710','AT2G22540','AT2G45660','AT3G54340',
        'AT4G18960','AT5G10140','AT5G15800','AT5G20240','AT5G53210','AT1G71692']

# AT 蛋白序列：homology source align_seq 去 gap（test6 同款）
os.makedirs(os.path.dirname(OUT), exist_ok=True)
qfa = os.path.join(D, 'mads12_at.fa')
n = 0
with open(qfa, 'w') as out:
    for g in MADS:
        p = t1.CACHE + f'/homology_{g}.json'
        dd = json.load(open(p)).get('data', [])
        for grp in dd:
            for h in grp.get('homologies', []):
                s = h.get('source', {}).get('align_seq')
                if s:
                    out.write(f'>{g}\n{s.replace("-", "")}\n')
                    n += 1
                    break
            if f'>{g}' in open(qfa).read():
                break
print(f'查询序列: {n}/12')

# diamond blastp
subprocess.run(['diamond', 'blastp', '-q', qfa, '-d', DB, '-o', OUT,
                '--very-sensitive', '-k', '200', '-e', '1e-10',
                '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length',
                'bitscore', 'evalue', '--max-target-seqs', '200',
                '-b', '8', '-c', '1'], check=True)
print('blastp DONE →', OUT)

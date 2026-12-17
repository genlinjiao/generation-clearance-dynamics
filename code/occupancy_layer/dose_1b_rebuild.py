#!/usr/bin/env python3
"""1b 第 1 步: 从 SRA cache 重建 16 个 in vitro 样本的快速q 与连续覆盖度轨 (复用 continuous_dose_test.build_track)。

输入: /tmp/occ_corrected/sra_cache/SRR*/*.sra (16 个), /tmp/occ_corrected/srr2gsm.json, invitro_manifest.json
输出: /tmp/occ_corrected/fq/<SRR>.fastq.gz, /tmp/occ_corrected/bt2/ecoli*, /tmp/occ_corrected/tracks/<tf>_<conc>_<rep>.npy(+json)
"""
import gzip
import importlib.util
import json
import os
import re
import shutil
import subprocess
import time

BASE = os.path.dirname(os.path.abspath(__file__))
WORK = '/tmp/occ_corrected'
SRA = os.path.join(WORK, 'sra_cache')
FQ = os.path.join(WORK, 'fq')
TMP = os.path.join(WORK, 'fq_tmp')
FQTMP = os.path.join(WORK, 'fqtmp')
TRK = os.path.join(WORK, 'tracks')
IDX = os.path.join(WORK, 'bt2', 'ecoli')
GENOME_FA = os.path.join(BASE, 'NC_000913.3.fasta')
FASTERQ = os.path.join(WORK, 'sratoolkit.3.4.1-mac-arm64', 'bin', 'fasterq-dump')

_spec = importlib.util.spec_from_file_location('cdt', os.path.join(BASE, 'continuous_dose_test.py'))
_cdt = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_cdt)


def samples():
    man = json.load(open(os.path.join(BASE, 'invitro_manifest.json'), encoding='utf-8'))
    srr2gsm = json.load(open(os.path.join(WORK, 'srr2gsm.json')))
    gsm2srr = {v['gsm']: k for k, v in srr2gsm.items()}
    out = []
    for e in man:
        lab = e['label']
        m = re.match(r'^([A-Za-z]+) in vitro (1x|10x) (\d+)$', lab)
        if not m:
            continue
        tf, conc, rep = m.group(1), m.group(2), int(m.group(3))
        srr = gsm2srr.get(e['gsm'])
        if not srr:
            print('no srr for', e['gsm'], lab); continue
        gff = os.path.join(BASE, 'invitro_cache', '%s_invitro_%s_%s_rep%d_filtered_regions.gff.gz' % (
            e['gsm'], tf, '50' if conc == '1x' else '500', rep))
        out.append(dict(tf=tf, conc=conc, rep=rep, label=lab, gsm=e['gsm'], srr=srr, gff=gff,
                        fq=os.path.join(FQ, srr + '.fastq.gz')))
    return out


def make_fq(srr):
    out_gz = os.path.join(FQ, srr + '.fastq.gz')
    if os.path.exists(out_gz) and os.path.getsize(out_gz) > 1e6:
        return out_gz
    os.makedirs(FQ, exist_ok=True); os.makedirs(TMP, exist_ok=True); os.makedirs(FQTMP, exist_ok=True)
    sra = os.path.join(SRA, srr, srr + '.sra')
    if not os.path.exists(sra):
        print('missing sra', sra); return None
    subprocess.run([FASTERQ, '--force', '-e', '4', '--outdir', TMP, '--temp', FQTMP, sra],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    fq = os.path.join(TMP, srr + '.fastq')
    with open(fq, 'rb') as fi, gzip.open(out_gz, 'wb', compresslevel=1) as fo:
        shutil.copyfileobj(fi, fo, length=1 << 24)
    os.remove(fq)
    return out_gz


def main():
    G_seq = _cdt.genome()
    G = len(G_seq)
    print('genome', G, flush=True)
    ss = samples()
    print('samples', len(ss), flush=True)
    if not os.path.exists(IDX + '.1.bt2'):
        os.makedirs(os.path.dirname(IDX), exist_ok=True)
        subprocess.run(['bowtie2-build', '-q', GENOME_FA, IDX], check=True)
        print('index built', flush=True)
    for i, s in enumerate(ss):
        t0 = time.time()
        fq = make_fq(s['srr'])
        if not fq:
            continue
        print(f'[{i+1}/{len(ss)}] {s["tf"]} {s["conc"]} rep{s["rep"]} fq {os.path.getsize(fq)/1e6:.0f}MB '
              f'prep {time.time()-t0:.0f}s', flush=True)
        t0 = time.time()
        t, info = _cdt.build_track(s, G)
        print(f'    track {t} mapped={info["mapped_reads"]} frag={info["fragment_length"]:.1f} '
              f'aligned {time.time()-t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()

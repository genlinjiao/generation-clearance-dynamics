#!/usr/bin/env python3
"""matrix96_seed_sensitivity.py — ipTM 采样敏感性（notes r3 #8 处置，v2 修正版）。

v1 bug：boltz 结果目录名=boldz_results_{yaml stem}（不含 seed），同 pair 不同 seed
共用 out_dir 会互相覆盖——v2 改为每 seed 独立 out_dir（matrix96_seed_out/s{seed}/）。
v2 规模：8 对（ipTM low 4 + mid 2 + high 2）× 1 新 seed（20261212），
复用 v1 已完成的 2 个 s20261212 结果（ARF4__IAA7/ARF5__IAA1——迁移至 s20261212/）。
判读：within-pair seed spread vs 96 对带宽 0.35——低 ipTM 端的稳定性是关键
（ARF4__IAA7 初步：0.508→0.616，差 0.108=带宽 31%，带底可能是单 seed 涨落）。
用法: python3 matrix96_seed_sensitivity.py [N_PROC]
"""
import json, subprocess, sys, time, shutil
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
IN_DIR = HERE / "matrix96_input"
OUT_ROOT = HERE / "matrix96_seed_out"
IPTM_JSON = Path('/Users/jiaogenlin/Projects/ai-half/docs/audit_protocol_paper/'
                 'opensource_repo/reliability/matrix96_iptm.json')
BOLTZ = "/Users/jiaogenlin/Projects/ai-half/.venv_boltz/bin/boltz"
SEEDS = ["20261212"]
N_PROC = int(sys.argv[1]) if len(sys.argv) > 1 else 3


def conf_path(pair, seed):
    return OUT_ROOT / f"s{seed}" / f"boltz_results_{pair}" / "predictions" / pair / \
        f"confidence_{pair}_model_0.json"


def migrate_v1():
    """v1 结果（OUT_ROOT/boltz_results_{p}，实际为最后运行的 seed=20261212）迁移。"""
    for d in OUT_ROOT.glob("boltz_results_*"):
        if d.is_dir():
            dst = OUT_ROOT / "s20261212" / d.name
            if not dst.exists():
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(d), str(dst))
                print(f'migrate {d.name} -> s20261212/', flush=True)


def main():
    migrate_v1()
    iptm = json.load(open(IPTM_JSON))
    ranked = sorted(iptm.items(), key=lambda kv: kv[1])
    n = len(ranked)
    strata = ranked[:4] + ranked[n // 2 - 1:n // 2 + 1] + ranked[-2:]
    pairs = [k for k, _ in strata]
    print(f'分层 8 对: low={[k for k,_ in ranked[:4]]} mid={[k for k,_ in ranked[n//2-1:n//2+1]]} '
          f'high={[k for k,_ in ranked[-2:]]}', flush=True)
    todo = [(p, s) for p in pairs for s in SEEDS if not conf_path(p, s).exists()]
    print(f'total runs={len(pairs)*len(SEEDS)} todo={len(todo)} nproc={N_PROC}', flush=True)
    running = {}
    queue = list(todo)
    while queue or running:
        while queue and len(running) < N_PROC:
            p, s = queue.pop(0)
            y = IN_DIR / f"{p}.yaml"
            od = OUT_ROOT / f"s{s}"
            od.mkdir(parents=True, exist_ok=True)
            running[(p, s)] = subprocess.Popen(
                [BOLTZ, "predict", str(y), "--out_dir", str(od),
                 "--accelerator", "cpu", "--model", "boltz2",
                 "--recycling_steps", "3", "--sampling_steps", "200",
                 "--diffusion_samples", "1", "--seed", s,
                 "--output_format", "pdb", "--override"],
                stdout=open(HERE / f"seed_log_{p}_s{s}.txt", "w"),
                stderr=subprocess.STDOUT, cwd=HERE)
            print(f'launch {p} seed={s} (queue {len(queue)})', flush=True)
        time.sleep(60)
        for (p, s), pr in list(running.items()):
            rc = pr.poll()
            if rc is None:
                continue
            del running[(p, s)]
            print(f'done {p} seed={s} rc={rc} ok={conf_path(p, s).exists()}',
                  flush=True)

    # ── 汇总 ──
    res = {}
    for p in pairs:
        vals = {'20261210': iptm[p]}
        for s in SEEDS:
            cf = conf_path(p, s)
            if cf.exists():
                d = json.load(open(cf))
                vals[s] = float(d.get('iptm', float('nan')))
        res[p] = vals
    spreads = []
    for p, v in res.items():
        xs = [x for x in v.values() if x == x]
        if len(xs) >= 2:
            spreads.append(max(xs) - min(xs))
    orig_all = np.array(list(iptm.values()))
    band = orig_all.max() - orig_all.min()
    out = dict(
        design=dict(n_pairs=len(pairs), seeds=SEEDS, strata='ipTM low 4/mid 2/high 2',
                    v1_bug='v1 同 pair 多 seed 共目录互相覆盖，v2 每 seed 独立 out_dir'),
        per_pair=res,
        band_width_96=round(float(band), 4),
        spreads=sorted(round(float(x), 4) for x in spreads),
        median_seed_spread=round(float(np.median(spreads)), 4) if spreads else None,
        max_seed_spread=round(float(np.max(spreads)), 4) if spreads else None,
        note='within-pair seed spread vs 96-pair band width——动态范围论证的采样敏感性')
    json.dump(out, open(HERE / 'matrix96_seed_sensitivity.json', 'w'),
              ensure_ascii=False, indent=1)
    print('OK', json.dumps({k: v for k, v in out.items() if k != "per_pair"},
                           ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
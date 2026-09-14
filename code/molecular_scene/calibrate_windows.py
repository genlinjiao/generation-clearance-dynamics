"""真实队列窗口精校准: 训练半集爬山校准窗口, 验证半集盲测一致率。

定标/验证纪律与三通道同源: 校准队列与验证队列完全隔离,
先验声明一致率口径为逐残基一致率(CA-only 方法的合理边界 70-85%)。
"""
import glob
import re
import sys

from molecular_scene import MolecularScene

# ── 多链解析 ──

def parse_pdb_multichain(path):
    """PDB → 按链的 (chain, MolecularScene, gt_labels) 列表。"""
    ca = {}
    helix, sheet = [], []
    for ln in open(path, encoding="utf-8", errors="ignore"):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            chain = ln[21:22].strip() or "A"
            ca.setdefault(chain, []).append(
                (int(ln[22:26]),
                 (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
        elif ln.startswith(("HELIX", "SHEET")):
            m = re.search(
                r"([A-Z]{3})\s+([A-Z])\s+(-?\d+)\s+([A-Z]{3})\s+([A-Z])\s+(-?\d+)",
                ln)
            if m:
                rng = (int(m.group(3)), int(m.group(6)))
                (helix if ln.startswith("HELIX") else sheet).append(
                    (m.group(2), rng))
    out = []
    for chain in sorted(ca):
        recs = sorted(ca[chain])
        scene = MolecularScene([p for _, p in recs], name=chain)
        gt = {}
        for ch, (lo, hi) in helix:
            if ch == chain:
                for r in range(lo, hi + 1):
                    gt[r] = "H"
        for ch, (lo, hi) in sheet:
            if ch == chain:
                for r in range(lo, hi + 1):
                    gt[r] = "S"
        labels = [gt.get(r, "C") for r, _ in recs]
        if len(labels) >= 12 and sum(1 for x in labels if x != "C") >= 8:
            out.append((chain, scene, labels))
    return out


# ── 参数化判定 ──

def assign(scene, windows):
    return scene.secondary_structure(windows=windows)


def agreement(label_sets, gt_sets):
    tot = ok = 0
    for ours, gt in zip(label_sets, gt_sets):
        for a, b in zip(ours, gt):
            tot += 1
            ok += (a == b)
    return ok / max(tot, 1)


def queue_assign(entries, windows):
    ours_all, gt_all = [], []
    for _, scene, labels in entries:
        ours_all.append(assign(scene, windows))
        gt_all.append(labels)
    return ours_all, gt_all


def rate(entries, windows):
    ours, gt = queue_assign(entries, windows)
    return agreement(ours, gt)


# ── 爬山校准(仅训练半集) ──

def hillclimb(train, windows, passes=3, step=0.3):
    w = {k: {kk: list(vv) for kk, vv in v.items()} for k, v in windows.items()}
    best = rate(train, w)
    for _ in range(passes):
        improved = False
        for tag in ("H", "S"):
            for k in ("d2", "d3", "d4"):
                for idx in (0, 1):
                    for delta in (step, -step):
                        trial = {kk: list(vv) for kk, vv in w[tag].items()}
                        trial[k][idx] = round(trial[k][idx] + delta, 2)
                        if trial[k][idx] <= 0:
                            continue
                        cand = {t: dict(v) for t, v in w.items()}
                        cand[tag] = {kk: list(vv) for kk, vv in trial.items()}
                        r = rate(train, cand)
                        if r > best + 1e-6:
                            w[tag][k][idx] = trial[k][idx]
                            best = r
                            improved = True
        if not improved:
            break
    return w, best


def main(queue_dir="/tmp/pdb_queue"):
    ids = ["1CRN", "2GB1", "4HHB", "1TEN", "1FKB"]
    vids = ["1UBQ", "193L", "1MBO", "1AZU", "1HDD"]
    train, test = [], []
    for pid in ids:
        train += parse_pdb_multichain(f"{queue_dir}/{pid}.pdb")
    for pid in vids:
        test += parse_pdb_multichain(f"{queue_dir}/{pid}.pdb")

    nominal = {
        "H": {"d2": [4.8, 6.2], "d3": [4.5, 7.5], "d4": [5.5, 8.0]},
        "S": {"d2": [6.0, 7.6], "d3": [8.8, 11.0], "d4": [11.0, 14.0]},
    }
    before_train = rate(train, nominal)
    before_test = rate(test, nominal)
    print(f"名义窗口: 训练 {before_train:.1%} / 验证 {before_test:.1%}")

    w, tr = hillclimb(train, nominal)
    after_train = rate(train, w)
    after_test = rate(test, w)
    print(f"校准后:   训练 {after_train:.1%} / 验证 {after_test:.1%}")
    print("校准窗口:")
    for tag in ("H", "S"):
        for k in ("d2", "d3", "d4"):
            lo, hi = w[tag][k]
            print(f"  {tag}.{k}: [{lo}, {hi}]")
    print("PASS" if after_test >= before_test else "WARN 验证集未提升")
    return {"nominal": [before_train, before_test],
            "calibrated": [after_train, after_test], "windows": w}


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "/tmp/pdb_queue")

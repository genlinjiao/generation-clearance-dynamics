"""真实 PDB 结构验证: CA 距离窗口二级结构判定 vs PDB 自带 HELIX/SHEET 注释。

用法: python3 validate_real.py <pdb_file>
判定口径: 逐残基一致率(我们的 H/S/C vs PDB 记录的 H/S/C, 其余为 C)。
CA-only 方法的预期一致率 75-90%(无氢键信息, 末端/转角处有固有歧义)。
"""
import re
import sys

from molecular_scene import MolecularScene


def parse_pdb(path):
    ca, resseq, gt = [], [], {}
    helix_ranges, sheet_ranges = [], []
    for ln in open(path, encoding="utf-8", errors="ignore"):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            ca.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            resseq.append(int(ln[22:26]))
        elif ln.startswith(("HELIX", "SHEET")):
            m = re.search(
                r"([A-Z]{3})\s+([A-Z])\s+(-?\d+)\s+([A-Z]{3})\s+([A-Z])\s+(-?\d+)",
                ln)
            if m:
                rng = (int(m.group(3)), int(m.group(6)))
                (helix_ranges if ln.startswith("HELIX")
                 else sheet_ranges).append(rng)
    for lo, hi in helix_ranges:
        for r in range(lo, hi + 1):
            gt[r] = "H"
    for lo, hi in sheet_ranges:
        for r in range(lo, hi + 1):
            gt[r] = "S"
    order = sorted(range(len(ca)), key=lambda i: resseq[i])
    ca_sorted = [ca[i] for i in order]
    seq_sorted = [resseq[i] for i in order]
    gt_labels = [gt.get(r, "C") for r in seq_sorted]
    return MolecularScene(ca_sorted, name=path), seq_sorted, gt_labels


def main(path):
    scene, seq, gt = parse_pdb(path)
    ours = scene.secondary_structure()
    n = len(seq)
    match = sum(1 for a, b in zip(ours, gt) if a == b)
    rate = match / n

    def cls(labels):
        return {k: labels.count(k) for k in "HSC"}

    print(f"结构: {path}  残基: {n}")
    print(f"我们  H/S/C: {cls(ours)}")
    print(f"PDB   H/S/C: {cls(gt)}")
    print(f"逐残基一致率: {match}/{n} = {rate:.1%}")
    # 分歧明细(前后各 12 字符窗口)
    diffs = [(seq[i], gt[i], ours[i]) for i in range(n) if gt[i] != ours[i]]
    if diffs:
        print("分歧(残基号, PDB, 我们):", diffs[:12])
    ok = rate >= 0.70
    print("PASS" if ok else "FAIL", "(口径: 一致率 ≥ 70%)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "1crn.pdb"))

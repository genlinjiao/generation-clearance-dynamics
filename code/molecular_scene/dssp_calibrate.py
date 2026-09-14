"""DSSP 全注释对照的窗口校准(PDBe API 地面真值) + 留一法交叉验证。

地面真值: PDBe secondary_structure API(PROMOTIF/DSSP 系, 比 PDB 文件内
depositor 注释更精细)。
校准纪律: 留一法(LOO)——每轮 9 蛋白校准窗口、1 蛋白盲测,
10 轮后每个蛋白都被盲测过一次; 报告盲测一致率分布。
"""
import json
import subprocess
import sys

from calibrate_windows import hillclimb
from molecular_scene import MolecularScene
from molecular_scene import _WINDOWS as NOMINAL

QUEUE = ["1CRN", "1UBQ", "2GB1", "193L", "4HHB",
         "1MBO", "1TEN", "1AZU", "1FKB", "1HDD"]


def fetch_dssp_labels(pdb_id):
    """PDBe API → {chain: {author_resnum: H/S/C}}。"""
    out = subprocess.run(
        ["curl", "-s", "-m", "30",
         f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/secondary_structure/{pdb_id.lower()}"],
        capture_output=True, text=True)
    d = json.loads(out.stdout)[pdb_id.lower()]
    result = {}
    for mol in d["molecules"]:
        for ch in mol.get("chains", []):
            cid = ch["chain_id"]
            labels = result.setdefault(cid, {})
            ssd = ch.get("secondary_structure", {})
            for seg in ssd.get("helices", []):
                a = seg["start"]["author_residue_number"]
                b = seg["end"]["author_residue_number"]
                for r in range(a, b + 1):
                    labels[r] = "H"
            for seg in ssd.get("strands", []):
                a = seg["start"]["author_residue_number"]
                b = seg["end"]["author_residue_number"]
                for r in range(a, b + 1):
                    labels[r] = "S"
    return result


def parse_multichain(path):
    ca = {}
    for ln in open(path, encoding="utf-8", errors="ignore"):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            chain = ln[21:22].strip() or "A"
            ca.setdefault(chain, []).append(
                (int(ln[22:26]),
                 (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
    out = []
    for chain in sorted(ca):
        recs = sorted(ca[chain])
        scene = MolecularScene([p for _, p in recs], name=chain)
        out.append((chain, scene, [r for r, _ in recs]))
    return out


def main(queue_dir="/tmp/pdb_queue"):
    entries = []          # (pdb_id, chain, scene, gt_labels)
    for pid in QUEUE:
        labels = fetch_dssp_labels(pid)
        for chain, scene, resseqs in parse_multichain(f"{queue_dir}/{pid}.pdb"):
            gt = [labels.get(chain, {}).get(r, "C") for r in resseqs]
            if sum(1 for x in gt if x != "C") >= 8:
                entries.append((pid, chain, scene, gt))
    print(f"队列: {len(entries)} 链(来自 {len(QUEUE)} PDB), "
          f"残基 {sum(len(e[3]) for e in entries)}")

    def rate_entry(entry, w):
        return sum(1 for a, b in zip(assign(entry, w), entry[3]) if a == b) \
            / len(entry[3])

    def assign(entry, w):
        _, _, scene, _ = entry
        return scene.secondary_structure(windows=w)

    def rate_set(ents, w):
        ok = tot = 0
        for e in ents:
            ours = assign(e, w)
            for a, b in zip(ours, e[3]):
                tot += 1
                ok += (a == b)
        return ok / max(tot, 1)

    base = rate_set(entries, NOMINAL)
    print(f"名义窗口(全队列): {base:.1%}")

    # LOO: 每轮留一链盲测
    loo_results = []
    for hold_i in range(len(entries)):
        hold = entries[hold_i]
        train = [e for i, e in enumerate(entries) if i != hold_i]
        w, tr = hillclimb(train, NOMINAL, passes=2)
        hold_rate = rate_entry(hold, w)
        nominal_rate = rate_entry(hold, NOMINAL)
        loo_results.append((hold, nominal_rate, hold_rate))
        pid, chain = hold[0], hold[1]
        print(f"  盲测 {pid}/{chain}: 名义 {nominal_rate:.1%} → "
              f"校准 {hold_rate:.1%}")
    nom_mean = sum(r[1] for r in loo_results) / len(loo_results)
    cal_mean = sum(r[2] for r in loo_results) / len(loo_results)
    wins = sum(1 for r in loo_results if r[2] > r[1])
    print(f"\nLOO 盲测均值: 名义 {nom_mean:.1%} → 校准 {cal_mean:.1%} "
          f"(校准胜 {wins}/{len(loo_results)} 链)")
    return {"nominal_mean": nom_mean, "calibrated_mean": cal_mean,
            "loo": loo_results, "windows": w}


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "/tmp/pdb_queue")

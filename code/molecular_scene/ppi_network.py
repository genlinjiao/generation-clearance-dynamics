"""PPI 网络 — 全队列蛋白间结构兼容性互作网络。

节点: 蛋白链(CA 骨架+补丁基元)
边: 补丁互补性评分 > 阈值的链对
输出: 互作网络(JSON) + 排名 + 已知互作验证
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from surface_sasa import SurfaceSASA
from surface_patch import SurfacePatchAnalyzer
from surface_interaction import PatchInteractionPredictor, chain_patches
from dssp_calibrate import parse_multichain


def build_ppi_network(queue_dir, pdb_ids, sasa_threshold=0.25,
                      cutoff=8.0, min_score=0.05):
    """全队列 PPI 网络构建。

    Returns:
        nodes: [{id, chain, n_patches, largest_patch, ...}]
        edges: [{a, b, score, n_matches, best_type_pair}]
    """
    all_patches = {}
    nodes = []
    for pid in pdb_ids:
        path = os.path.join(queue_dir, f"{pid}.pdb")
        if not os.path.exists(path):
            continue
        chain_patches_dict = chain_patches(path, sasa_threshold, cutoff)
        for chain, patches in sorted(chain_patches_dict.items()):
            node_id = f"{pid}/{chain}"
            largest = max((p["area"] for p in patches), default=0)
            types = {}
            for p in patches:
                types[p["type"]] = types.get(p["type"], 0) + 1
            nodes.append({
                "id": node_id, "pdb_id": pid, "chain": chain,
                "n_patches": len(patches), "largest_patch": round(largest, 0),
                "types": types,
            })
            all_patches[node_id] = patches

    # 全对全互作预测
    ids = sorted(all_patches.keys())
    edges = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            id_a, id_b = ids[i], ids[j]
            pred = PatchInteractionPredictor(
                all_patches[id_a], all_patches[id_b], id_a, id_b)
            net = pred.interaction_network()
            if net["interaction"]:
                best = net["top_matches"][0] if net["top_matches"] else {}
                edges.append({
                    "a": id_a, "b": id_b,
                    "score": net["score"],
                    "n_matches": net["n_matches"],
                    "best_type": (f"{best.get('type_a', '?')}↔"
                                  f"{best.get('type_b', '?')}"),
                })
    edges.sort(key=lambda e: -e["score"])
    return nodes, edges


def network_summary(nodes, edges):
    """网络摘要: 节点度/最强边/互作覆盖。"""
    degree = {n["id"]: 0 for n in nodes}
    for e in edges:
        degree[e["a"]] = degree.get(e["a"], 0) + 1
        degree[e["b"]] = degree.get(e["b"], 0) + 1
    print(f"节点: {len(nodes)} | 边: {len(edges)}")
    print(f"边密度: {len(edges) / max(len(nodes) * (len(nodes)-1) / 2, 1):.1%}")
    print(f"\n节点度排名:")
    for nid in sorted(degree, key=lambda k: -degree[k]):
        print(f"  {nid:15s} degree={degree[nid]}")
    print(f"\n前 10 强边:")
    for e in edges[:10]:
        print(f"  {e['a']} ↔ {e['b']}  score={e['score']}  "
              f"matches={e['n_matches']}  type={e['best_type']}")


if __name__ == "__main__":
    queue_dir = sys.argv[1] if len(sys.argv) > 1 else "/tmp/pdb_queue"
    ids = ["1CRN", "1UBQ", "2GB1", "193L", "4HHB",
           "1MBO", "1TEN", "1AZU", "1FKB", "1HDD"]
    nodes, edges = build_ppi_network(queue_dir, ids)
    network_summary(nodes, edges)
    # JSON 导出
    out = {"nodes": nodes, "edges": edges}
    json_path = os.path.join(queue_dir, "ppi_network.json")
    json.dump(out, open(json_path, "w"), ensure_ascii=False, indent=1)
    print(f"\n网络 JSON: {json_path}")
"""蛋白质表面交互层 — 补丁互补性 → 互作预测 → 互作网络。

层 3(交互层)构建在层 2(补丁层)之上:
  补丁互补性评分 → 跨蛋白最佳匹配 → 互作预测 → 蛋白互作网络

互补性规则(基于生物物理):
  hydrophobic↔hydrophobic: 强(+0.8, 疏水效应)
  positive↔negative:       强(+0.9, 静电吸引)
  polar↔polar:             中(+0.5, 氢键潜力)
  hydrophobic↔polar:       弱(+0.2)
  同类带电:                排斥(−0.3)
  默认:                    0
"""
import math

# 互补性矩阵
_COMPLEMENT = {
    ("hydrophobic", "hydrophobic"): 0.8,
    ("hydrophobic", "polar"): 0.2,
    ("hydrophobic", "positive"): 0.1,
    ("hydrophobic", "negative"): 0.1,
    ("positive", "positive"): -0.3,
    ("positive", "negative"): 0.9,
    ("positive", "polar"): 0.3,
    ("negative", "negative"): -0.3,
    ("negative", "polar"): 0.3,
    ("polar", "polar"): 0.5,
}


def _complementarity(type_a, type_b):
    """对称互补性评分。"""
    key = (type_a, type_b) if (type_a, type_b) in _COMPLEMENT \
        else (type_b, type_a)
    return _COMPLEMENT.get(key, 0.0)


class PatchInteractionPredictor:
    """补丁交互预测器: 两组补丁 → 互补性矩阵 → 最佳匹配。"""

    def __init__(self, patches_A, patches_B, name_A="A", name_B="B"):
        self.patches_A = patches_A
        self.patches_B = patches_B
        self.name_A = name_A
        self.name_B = name_B

    def complementarity_matrix(self):
        """A × B 互补性评分矩阵。"""
        matrix = []
        for pa in self.patches_A:
            row = []
            for pb in self.patches_B:
                comp = _complementarity(pa["type"], pb["type"])
                # 面积加权: 小补丁对大补丁的贡献受限于小补丁
                area_factor = min(pa["area"], pb["area"]) / \
                    max(max(pa["area"], pb["area"]), 1)
                score = comp * area_factor
                row.append({"score": round(score, 3),
                            "type_a": pa["type"], "type_b": pb["type"],
                            "area_a": pa["area"], "area_b": pb["area"]})
            matrix.append(row)
        return matrix

    def best_matches(self, top_n=5, min_score=0.1):
        """最佳匹配补丁对(按得分降序)。"""
        matrix = self.complementarity_matrix()
        matches = []
        for ia, row in enumerate(matrix):
            for ib, cell in enumerate(row):
                if cell["score"] >= min_score:
                    matches.append({
                        "patch_a": ia, "patch_b": ib,
                        "score": cell["score"],
                        "type_a": cell["type_a"], "type_b": cell["type_b"],
                        "area_a": cell["area_a"], "area_b": cell["area_b"],
                    })
        matches.sort(key=lambda m: -m["score"])
        return matches[:top_n]

    def interaction_network(self):
        """蛋白级互作预测: 基于最佳匹配的综合评分。"""
        matches = self.best_matches(top_n=len(self.patches_A) *
                                    len(self.patches_B))
        if not matches:
            return {"interaction": False, "score": 0,
                    "n_matches": 0, "top_matches": []}
        total_score = sum(m["score"] for m in matches)
        max_possible = sum(max(pa["area"], pb["area"]) /
                           max(max(pa["area"], pb["area"]), 1) * 0.9
                           for pa in self.patches_A
                           for pb in self.patches_B)
        normalized = total_score / max(max_possible, 1)
        return {
            "interaction": normalized > 0.05,
            "score": round(normalized, 3),
            "n_matches": len([m for m in matches if m["score"] >= 0.1]),
            "top_matches": matches[:3],
        }


def chain_patches(pdb_path, sasa_threshold=0.25, cutoff=8.0):
    """从 PDB 提取按链的补丁列表。"""
    from surface_sasa import SurfaceSASA
    from surface_patch import SurfacePatchAnalyzer

    text = open(pdb_path, encoding="utf-8", errors="ignore").read()
    chains = {}
    for ln in text.splitlines():
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            chain = ln[21:22].strip() or "A"
            chains.setdefault(chain, []).append(ln)

    results = {}
    for chain_id, lines in sorted(chains.items()):
        s = SurfaceSASA.from_pdb_text("\n".join(lines), f"chain_{chain_id}")
        a = SurfacePatchAnalyzer(s, cutoff)
        patches = a.compute_patches(sasa_threshold)
        results[chain_id] = patches
    return results
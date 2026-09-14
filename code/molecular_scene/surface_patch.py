"""蛋白质表面补丁层 — 表面暴露残基的空间聚类 → 补丁基元。

层 2(补丁层)介于层 1(残基 SASA)与层 3(交互层)之间:
  残基(SASA>阈值) → 空间聚类(CA 距离 ≤ cutoff) → 补丁基元
  每补丁: {type, area, centroid, members}

补丁类型由成员残基化学分类多数投票决定:
  hydrophobic / positive / negative / polar / mixed
"""
import math

from surface_sasa import SurfaceSASA


class SurfacePatchAnalyzer:
    """表面补丁分析器: 暴露残基 → 空间聚类 → 补丁基元 → 场景状态。"""

    def __init__(self, sasa_obj, distance_cutoff=10.0):
        """
        sasa_obj: SurfaceSASA 实例(已加载原子)
        distance_cutoff: CA-CA 距离阈值(Å), ≤ 此值归入同一补丁
        """
        self.sasa = sasa_obj
        self.cutoff = distance_cutoff
        self._patches = None

    def exposed_with_coords(self, threshold=0.25):
        """表面暴露残基 + CA 坐标。"""
        exposed = self.sasa.exposed_residues(threshold)
        # 从 sasa_obj 的原子列表提取 CA 坐标(按 resnum 索引)
        ca_map = {}
        for (elem, resnum, resname, (x, y, z)) in self.sasa.atoms:
            if elem == "C" and (resnum, resname) not in ca_map:
                # 取第一个 C 原子作为 CA 代理(简化: C 与 CA 元素相同)
                ca_map[(resnum, resname)] = (x, y, z)
        result = []
        for (resnum, resname), rel_sasa in sorted(exposed.items()):
            coord = ca_map.get((resnum, resname), (0.0, 0.0, 0.0))
            result.append((resnum, resname, rel_sasa, coord))
        return result

    def compute_patches(self, sasa_threshold=0.25):
        """按化学类型分离 + 空间聚类 → 补丁列表。

        先按化学类型(疏水/正电/负电/极性)分组,
        再在每组内做空间单链聚类 —— 同类型且空间邻近的暴露残基
        构成一个补丁基元。
        """
        if self._patches is not None:
            return self._patches
        exposed = self.exposed_with_coords(sasa_threshold)
        if not exposed:
            self._patches = []
            return self._patches

        # 按化学类型分组
        by_class = {}
        for resnum, resname, rel, coord in exposed:
            cls = SurfaceSASA.classify(resname)
            by_class.setdefault(cls, []).append(
                (resnum, resname, rel, coord))

        def cluster(group, cutoff):
            """单链聚聚类。"""
            n = len(group)
            if n == 0:
                return []
            parent = list(range(n))

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            for i in range(n):
                for j in range(i + 1, n):
                    ci = group[i][3]
                    cj = group[j][3]
                    dist = math.sqrt(sum(
                        (ci[k] - cj[k]) ** 2 for k in range(3)))
                    if dist <= cutoff:
                        parent[find(i)] = find(j)

            groups = {}
            for i in range(n):
                groups.setdefault(find(i), []).append(group[i])
            return list(groups.values())

        patches = []
        for cls, group in sorted(by_class.items()):
            sub_clusters = cluster(group, self.cutoff)
            for members in sub_clusters:
                sasa_sum = sum(self.sasa.per_residue().get(
                    (m[0], m[1]), 0) for m in members)
                cx = sum(m[3][0] for m in members) / len(members)
                cy = sum(m[3][1] for m in members) / len(members)
                cz = sum(m[3][2] for m in members) / len(members)
                patches.append({
                    "type": cls,
                    "area": round(sasa_sum, 1),
                    "n_residues": len(members),
                    "centroid": (round(cx, 1), round(cy, 1), round(cz, 1)),
                    "members": sorted([(m[0], m[1]) for m in members]),
                })

        patches.sort(key=lambda p: -p["area"])
        self._patches = patches
        return self._patches

    # ── 场景状态 ──

    def patch_scene_state(self, sasa_threshold=0.25):
        """补丁层场景状态: 补丁数/最大补丁/类型分布/补丁密度。"""
        patches = self.compute_patches(sasa_threshold)
        if not patches:
            return {"n_patches": 0, "largest_area": 0,
                    "types": {}, "patch_density": 0}
        n = len(patches)
        types = {}
        for p in patches:
            types[p["type"]] = types.get(p["type"], 0) + 1
        total_sasa = sum(p["area"] for p in patches)
        return {
            "n_patches": n,
            "largest_area": max(p["area"] for p in patches),
            "types": types,
            "patch_density": round(n / max(total_sasa / 1000, 0.001), 2),
        }

    # ── 补丁列表格式化 ──

    def patch_summary(self, sasa_threshold=0.25):
        patches = self.compute_patches(sasa_threshold)
        lines = []
        for p in patches:
            members_str = ",".join(f"{r}{n}" for r, n in p["members"][:6])
            if len(p["members"]) > 6:
                members_str += f"...({len(p['members'])})"
            lines.append(
                f"  {p['type']:12s} area={p['area']:6.0f}Å² "
                f"n_res={p['n_residues']:2d} "
                f"centroid=({p['centroid'][0]:.0f},{p['centroid'][1]:.0f},"
                f"{p['centroid'][2]:.0f}) [{members_str}]")
        return lines

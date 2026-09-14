"""蛋白质表面几何 — SASA (溶剂可及表面积) 的确定性计算。

Shrake-Rupley 算法: 每原子球面均匀撒 N 探针点, 被邻近原子 vdW 球
(含水探针半径)遮挡的点不可及。纯确定性、零 LLM。

三层表示:
  层 1(原子层)  逐原子 SASA + 元素
  层 2(残基层)  逐残基 SASA + 相对 SASA + 化学分类 + 暴露/埋没
  层 3(表面层)  表面组成(疏水/带电/极性比例) + 表面粗糙度 + 场景状态

分工原则(与"几何求真值"同源): SASA 是纯几何计算, 不依赖力场或 LLM。
"""
import math

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.85}
PROBE = 1.4
N_POINTS = 256

HYDROPHOBIC = {"ALA", "VAL", "LEU", "ILE", "PHE", "MET", "TRP", "GLY"}
POSITIVE = {"LYS", "ARG"}
NEGATIVE = {"ASP", "GLU"}
POLAR = {"SER", "THR", "ASN", "GLN", "CYS", "TYR", "HIS"}

_MAX_ASA = {
    "ALA": 129, "ARG": 248, "ASN": 157, "ASP": 163, "CYS": 167,
    "GLN": 189, "GLU": 194, "GLY": 104, "HIS": 184, "ILE": 182,
    "LEU": 181, "LYS": 211, "MET": 204, "PHE": 218, "PRO": 159,
    "SER": 155, "THR": 169, "TRP": 264, "TYR": 229, "VAL": 165,
}

_EXPOSED_THRESHOLD = 0.25


def fibonacci_sphere(n):
    pts = []
    offset = 2.0 / n
    increment = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = ((i * offset) - 1) + (offset / 2)
        r = math.sqrt(max(1 - y * y, 0))
        phi = i * increment
        pts.append((math.cos(phi) * r, y, math.sin(phi) * r))
    return pts


class SurfaceSASA:
    """蛋白质表面几何: SASA 计算 + 化学分类 + 表面组成场景状态。"""

    def __init__(self, atoms, name="surface"):
        """atoms: [(element, resnum, resname, (x, y, z))] 全重原子列表。"""
        self.atoms = atoms
        self.name = name
        self.n = len(atoms)
        self._sasa = None

    @staticmethod
    def from_pdb_text(text, name="surface"):
        atoms = []
        for ln in text.splitlines():
            if not ln.startswith("ATOM"):
                continue
            elem = ln[76:78].strip() if len(ln) > 77 else ln[12:14].strip()
            if elem == "H" or not elem:
                continue
            resname = ln[17:20].strip()
            if resname in ("HOH", "WAT"):
                continue
            resnum = int(ln[22:26])
            x = float(ln[30:38])
            y = float(ln[38:46])
            z = float(ln[46:54])
            atoms.append((elem, resnum, resname, (x, y, z)))
        return SurfaceSASA(atoms, name=name)

    def compute(self, n_points=N_POINTS, probe=PROBE):
        """Shrake-Rupley + 空间网格邻居搜索(O(N·k) 而非 O(N²))。"""
        if self._sasa is not None:
            return self._sasa
        sphere_pts = fibonacci_sphere(n_points)
        coords = [a[3] for a in self.atoms]
        radii = [VDW.get(a[0], 1.7) + probe for a in self.atoms]

        # 空间网格: cell_size = 最大原子直径 × 2
        max_r = max(radii)
        cell_size = max_r * 2.0
        grid = {}
        for i, (x, y, z) in enumerate(coords):
            key = (int(x / cell_size), int(y / cell_size), int(z / cell_size))
            grid.setdefault(key, []).append(i)

        def neighbors(i):
            """原子 i 的空间网格 3×3×3 邻域内原子索引(不含自身)。"""
            x, y, z = coords[i]
            cx, cy, cz = int(x / cell_size), int(y / cell_size), int(z / cell_size)
            result = []
            for dcx in (-1, 0, 1):
                for dcy in (-1, 0, 1):
                    for dcz in (-1, 0, 1):
                        cell = grid.get((cx + dcx, cy + dcy, cz + dcz), [])
                        result.extend(cell)
            return [j for j in result if j != i]

        sasa = []
        for i in range(self.n):
            ci = coords[i]
            ri = radii[i]
            nbrs = neighbors(i)
            accessible = 0
            for pt in sphere_pts:
                px = ci[0] + ri * pt[0]
                py = ci[1] + ri * pt[1]
                pz = ci[2] + ri * pt[2]
                blocked = False
                for j in nbrs:
                    rj = radii[j]
                    dx = px - coords[j][0]
                    dy = py - coords[j][1]
                    dz = pz - coords[j][2]
                    if dx * dx + dy * dy + dz * dz < rj * rj:
                        blocked = True
                        break
                if not blocked:
                    accessible += 1
            area = 4.0 * math.pi * ri * ri * accessible / n_points
            sasa.append(round(area, 2))
        self._sasa = sasa
        return sasa

    def per_residue(self):
        self.compute()
        res_map = {}
        for i, (_, resnum, resname, _) in enumerate(self.atoms):
            key = (resnum, resname)
            res_map.setdefault(key, []).append(self._sasa[i])
        return {k: round(sum(v), 2) for k, v in sorted(res_map.items())}

    def relative_sasa(self):
        per_res = self.per_residue()
        return {(r, name): round(sasa / max(_MAX_ASA.get(name, 200), 1), 3)
                for (r, name), sasa in per_res.items()}

    def exposed_residues(self, threshold=_EXPOSED_THRESHOLD):
        rel = self.relative_sasa()
        return {(r, name): rel[(r, name)] for (r, name) in rel
                if rel[(r, name)] > threshold}

    def buried_residues(self, threshold=0.10):
        rel = self.relative_sasa()
        return {(r, name): rel[(r, name)] for (r, name) in rel
                if rel[(r, name)] < threshold}

    @staticmethod
    def classify(resname):
        if resname in HYDROPHOBIC:
            return "hydrophobic"
        if resname in POSITIVE:
            return "positive"
        if resname in NEGATIVE:
            return "negative"
        if resname in POLAR:
            return "polar"
        return "unknown"

    def surface_composition(self, threshold=_EXPOSED_THRESHOLD):
        exposed = self.exposed_residues(threshold)
        if not exposed:
            return {"total_sasa": 0, "exposed_n": 0,
                    "frac_hydrophobic": 0, "frac_positive": 0,
                    "frac_negative": 0, "frac_polar": 0, "roughness": 0}
        per_res = self.per_residue()
        total_sasa = sum(per_res.get(k, 0) for k in exposed)
        classes = [self.classify(name) for (_, name) in exposed]
        n_exp = len(exposed)
        frac = {cls: round(classes.count(cls) / n_exp, 3)
                for cls in ("hydrophobic", "positive", "negative", "polar")}
        rel_vals = list(exposed.values())
        mean_rel = sum(rel_vals) / n_exp
        roughness = round(math.sqrt(
            sum((v - mean_rel) ** 2 for v in rel_vals) / n_exp), 3)
        return {
            "total_sasa": round(total_sasa, 1),
            "exposed_n": n_exp,
            "frac_hydrophobic": frac["hydrophobic"],
            "frac_positive": frac["positive"],
            "frac_negative": frac["negative"],
            "frac_polar": frac["polar"],
            "roughness": roughness,
        }

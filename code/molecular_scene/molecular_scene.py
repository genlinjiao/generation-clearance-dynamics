"""
分子场景几何 — 大分子结构的确定性几何层
========================================
分工原则: 几何求结构真值, 动力学求系综分布。
- MD 轨迹(随机过程, 原子坐标系综) → 每帧一个结构场景状态(确定性几何谓词)
- 凝练表示: 少数符号承载同等信息(二级结构游程 + 回转半径 + 接触数)
- 状态迁移(如 H→S) = 构象转变事件, 由场景时间线一次性捕获

最小原型边界: CA 原子距离窗口判定二级结构(P-SEA 式, 针对理想坐标校准);
完整 DSSP 氢键判定与真实 PDB 校验为下一步。
"""
import math
import os
import sys

# 汉字窗口(P-SEA 式, 针对理想 α 螺旋 / β 折叠链的 CA 距离模式校准; nominal)
_WINDOWS = {
    # 覆盖理想与变形螺旋(P-SEA 语义放宽; nominal, 待真实队列精校准)
    "H": {"d2": (4.8, 6.2), "d3": (4.5, 7.5), "d4": (5.5, 8.0)},
    "S": {"d2": (6.0, 7.6), "d3": (8.8, 11.0), "d4": (11.0, 14.0)},
}


class MolecularScene:
    """以 CA 原子坐标为骨架的大分子结构场景。

    场景基元: 残素(CA 坐标); 场景谓词: 距离/接触/回转半径/二级结构。
    所有谓词为确定性数值计算 —— 结构层真值。
    """

    def __init__(self, ca, name="mol"):
        self.ca = [tuple(round(float(c), 3) for c in p) for p in ca]
        self.name = name

    # ── 构造 ──

    @staticmethod
    def ideal_helix_ca(n, r=2.3, rise=1.5, ang_deg=100.0):
        """理想 α 螺旋的 CA 坐标(每残基升 1.5Å, 每 100° 旋转)。"""
        pts = []
        for i in range(n):
            a = math.radians(i * ang_deg)
            pts.append((r * math.cos(a), r * math.sin(a), i * rise))
        return pts

    @staticmethod
    def ideal_strand_ca(n, a=0.5, rise=3.3):
        """理想 β 折叠链的 CA 坐标(锯齿形, 每残基升 3.3Å)。"""
        return [(a * (1 if i % 2 else -1), 0.0, i * rise) for i in range(n)]

    @staticmethod
    def from_pdb_text(text, name="pdb"):
        """最小 PDB 解析: 提取全部 CA 原子坐标。"""
        ca = []
        for ln in text.splitlines():
            if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
                ca.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
        return MolecularScene(ca, name=name)

    # ── 基础谓词 ──

    def d(self, i, j):
        """残基 i 与 j 的 CA 距离(Å)。"""
        (x1, y1, z1), (x2, y2, z2) = self.ca[i], self.ca[j]
        return math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)

    def dn(self, i, k):
        """残基 i 与 i+k 的 CA 距离。"""
        return self.d(i, i + k)

    def contacts(self, cutoff=8.0, min_sep=3):
        """接触图: CA 距离 ≤ cutoff 且序列间隔 ≥ min_sep 的残基对。"""
        n = len(self.ca)
        return [(i, j) for i in range(n) for j in range(i + min_sep, n)
                if self.d(i, j) <= cutoff]

    def rg(self):
        """回转半径: CA 分布相对质心的均方根距离。"""
        n = len(self.ca)
        cx = sum(p[0] for p in self.ca) / n
        cy = sum(p[1] for p in self.ca) / n
        cz = sum(p[2] for p in self.ca) / n
        return math.sqrt(sum((p[0] - cx) ** 2 + (p[1] - cy) ** 2 +
                             (p[2] - cz) ** 2 for p in self.ca) / n)

    # ── 二级结构判定(CA 距离窗口, nominal) ──

    def _d234(self, i):
        return self.dn(i, 2), self.dn(i, 3), self.dn(i, 4)

    def secondary_structure(self, windows=None, minvotes=2):
        """逐残基二级结构: 'H'(α 螺旋)/'S'(β 折叠)/'C'(卷曲)。

        残基 i 由 (i, i+2, i+3, i+4) 的 CA 距离窗口判定;
        末端 4 个残基诚实标注 C。
        windows: 可注入外部窗口(真实队列精校准), 缺省用名义窗口。
        """
        w = windows or _WINDOWS
        n = len(self.ca)
        ss = ["C"] * n
        for i in range(n - 4):
            ds = {"d2": self.dn(i, 2), "d3": self.dn(i, 3), "d4": self.dn(i, 4)}
            votes = {}
            for tag, ww in w.items():
                votes[tag] = sum(
                    1 for k in ("d2", "d3", "d4")
                    if ww[k][0] <= ds[k] <= ww[k][1])
            # P-SEA 式多数投票: 三个距离中两个落在窗口即判
            best = max(votes, key=lambda k: votes[k])
            if votes[best] >= minvotes:
                ss[i] = best
        # 末端 4 残基: 窗口数据不足, 诚实标注 C(不做继承)
        for i in range(max(0, n - 4), n):
            ss[i] = "C"
        return _smooth(ss)



    # ── 凝练场景状态 ──

    def scene_state(self):
        """凝练表示: 二级结构游程编码 + 回转半径 + 接触数。

        20 残基 × 3 坐标(60 个浮点)凝练为 ~10 字符 —— 少数符号
        承载同等信息, 这是 MD 轨迹可以按帧入时间线的原因。
        """
        ss = "".join(self.secondary_structure())
        runs, cur, cnt = [], None, 0
        for ch in ss:
            if ch == cur:
                cnt += 1
            else:
                if cur:
                    runs.append(f"{cur}{cnt}")
                cur, cnt = ch, 1
        if cur:
            runs.append(f"{cur}{cnt}")
        n_all = max(len(ss), 1)
        return {
            "ss": "-".join(runs) or "empty",
            "rg": round(self.rg(), 2),
            "contacts": len(self.contacts()),
            "h_frac": round(ss.count("H") / n_all, 3),
        }


# ── MD 轨迹 → 场景时间线 ──

def frames_to_timeline(frame_scenes, title="md_trajectory", time_unit="ps", bucket=10, min_persist=2):
    """MD 轨迹(逐帧 MolecularScene) → 场景时间线。

    每帧 = 一个 add_state(凝练结构状态); 二级结构组成变化 =
    一个 secondary_structure_transition 事件(构象转变捕获)。
    """
    sys.path.insert(0, os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "scene_timeline"))
    from scene_timeline import Timeline

    # 先逐帧算标签, 再做最短持续去抖(信号处理迟滞: 抖动段吸收进前段)
    labels = []
    for sc in frame_scenes:
        ss = "".join(sc.secondary_structure())
        n = max(len(ss), 1)
        labels.append(f"H{round(ss.count('H') / n * bucket)}-"
                      f"S{round(ss.count('S') / n * bucket)}-"
                      f"C{round(ss.count('C') / n * bucket)}")

    segments = []                       # (start, end_excl, label)
    i = 0
    while i < len(labels):
        j = i
        while j < len(labels) and labels[j] == labels[i]:
            j += 1
        segments.append([i, j, labels[i]])
        i = j
    merged = []
    for seg in segments:
        if merged and (seg[1] - seg[0]) < min_persist:
            merged[-1][1] = seg[1]      # 短噪声段吸收进前段
        else:
            merged.append(seg)

    tl = Timeline(title=title, time_unit=time_unit)
    prev = None
    for start, end, label in merged:
        st = frame_scenes[start].scene_state()
        st = dict(st, ss_bucket=label)
        tl.add_state("protein", start, st)
        if prev is not None and label != prev:
            tl.add_event(start, "protein", "secondary_structure_transition",
                         payload={"from": prev, "to": label})
        prev = label
    return tl


def _smooth(ss, min_helix=4, min_strand=3):
    """P-SEA 式游程平滑: 孤立残基吸收 + 最小段长(迭代到稳定)。"""
    ss = list(ss)
    n = len(ss)
    for _ in range(n):
        changed = False
        for i in range(1, n - 1):
            if ss[i] != "C" and ss[i] != ss[i - 1] and ss[i - 1] == ss[i + 1]:
                ss[i] = ss[i - 1]          # 孤立残基吸收
                changed = True
        for tag, minlen in (("H", min_helix), ("S", min_strand)):
            i = 0
            while i < n:
                if ss[i] == tag:
                    j = i
                    while j < n and ss[j] == tag:
                        j += 1
                    if j - i < minlen:
                        for k in range(i, j):
                            ss[k] = "C"    # 短段降级
                        changed = True
                    i = j
                else:
                    i += 1
        if not changed:
            break
    return ss

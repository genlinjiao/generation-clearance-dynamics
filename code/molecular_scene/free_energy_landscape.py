"""自由能景观的场景表示 — 从 MD 凝练状态确定性提取 F(x,y)。

F = -kT·ln(P): 景观是系综信息的确定性提取——同一条轨迹, 一次对数
变换, 无需重新采样。盆(稳定态)=场景实体, 跨盆迁移=场景事件,
能量网格=场景基元。凝练度: 10⁴ 坐标浮点 → 一个景观网格 + 数个盆。
"""
import math
from collections import deque

KT_300K = 2.494  # kJ/mol @ 300K


class FreeEnergyLandscape:
    """二维自由能景观: F(x,y) = -kT·ln(P(x,y))。

    states: 逐帧凝练状态字典列表(须含 x_key/y_key 两个数值键,
    如 rg/h_frac/contacts)。
    """

    def __init__(self, states, x_key="rg", y_key="h_frac",
                 bins=10, kT=KT_300K):
        self.states = states
        self.x_key, self.y_key = x_key, y_key
        self.bins = bins
        self.kT = kT
        xs = [s[x_key] for s in states]
        ys = [s[y_key] for s in states]
        self.x_lo, self.x_hi = min(xs), max(xs)
        self.y_lo, self.y_hi = min(ys), max(ys)
        self.dx = max((self.x_hi - self.x_lo) / bins, 1e-9)
        self.dy = max((self.y_hi - self.y_lo) / bins, 1e-9)
        self._count()
        self._energy()

    # ── 构建 ──

    def _bin(self, s):
        bx = min(int((s[self.x_key] - self.x_lo) / self.dx), self.bins - 1)
        by = min(int((s[self.y_key] - self.y_lo) / self.dy), self.bins - 1)
        return bx, by

    def _count(self):
        self.counts = [[0] * self.bins for _ in range(self.bins)]
        for s in self.states:
            bx, by = self._bin(s)
            self.counts[by][bx] += 1

    def _energy(self):
        cmax = max(max(row) for row in self.counts) or 1
        self.F = [[round(-self.kT * math.log(c / cmax), 2) if c else None
                   for c in row] for row in self.counts]

    # ── 盆识别: 极小值洪水填充(F ≤ F_min + cutoff) ──

    def basins(self, cutoff=8.0):
        """连通盆识别。返回 [(label, min_F, cells)], 按 population 降序。"""
        visited = [[False] * self.bins for _ in range(self.bins)]
        basins = []
        label_idx = 0
        for by in range(self.bins):
            for bx in range(self.bins):
                if visited[by][bx] or self.F[by][bx] is None:
                    continue
                # 该连通块的极小值与块
                queue = deque([(bx, by)])
                visited[by][bx] = True
                cells = []
                while queue:
                    cx, cy = queue.popleft()
                    cells.append((cx, cy))
                    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        nx, ny = cx + dx, cy + dy
                        if (0 <= nx < self.bins and 0 <= ny < self.bins
                                and not visited[ny][nx]
                                and self.F[ny][nx] is not None
                                and self.F[ny][nx] <= self.F[by][bx] + cutoff):
                            visited[ny][nx] = True
                            queue.append((nx, ny))
                cell_F = [self.F[y][x] for x, y in cells]
                pop = sum(self.counts[y][x] for x, y in cells)
                basins.append({
                    "label": f"B{label_idx + 1}",
                    "min_F": min(cell_F),
                    "population": pop,
                    "cells": cells,
                })
                label_idx += 1
        basins.sort(key=lambda b: -b["population"])
        for i, b in enumerate(basins):
            b["label"] = f"B{i + 1}"
        self._basins = basins
        return basins

    # ── 逐帧盆归属与转变 ──

    def bin_to_basin(self, bx, by, basins):
        for b in basins:
            if (bx, by) in b["cells"]:
                return b["label"]
        return None

    def frame_basins(self, basins=None):
        basins = basins or self._basins or self.basins()
        return [self.bin_to_basin(*self._bin(s), basins) for s in self.states]

    def transitions(self, basins=None):
        """跨盆迁移事件: [(t, from, to)]。"""
        seq = self.frame_basins(basins)
        out = []
        for t in range(1, len(seq)):
            if seq[t] != seq[t - 1] and seq[t] is not None and seq[t - 1] is not None:
                out.append((t, seq[t - 1], seq[t]))
        return out

    # ── 渲染 ──

    def render_ascii(self):
        chars = [(4.0, "@"), (8.0, "#"), (12.0, "+"), (1e9, ".")]
        lines = []
        for by in range(self.bins - 1, -1, -1):
            row = ""
            for bx in range(self.bins):
                f = self.F[by][bx]
                row += " " if f is None else next(
                    (c for th, c in chars if f < th), " ")
            lines.append(row)
        return "\n".join(lines)

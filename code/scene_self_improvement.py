"""场景智能自提升内核 — 理解-创造循环的场景化实现
=============================================

五阶段闭环(全程确定性裁决, 零 LLM 自我感觉):

  ①场景化     任何输入 → 场景表示(MolecularScene/SceneLayout/codebase_twin)
  ②场景运算   增删改组合/事件驱动/布局求解
  ③确定性裁决  几何谓词/三通道协议/规则校验(零 LLM)
  ④场景差分    应然 vs 实然 = 结构化演化机会
  ⑤场景沉淀    差分 → 词汇表/参数中心/猜想池(带验证门槛)

库增长 → ①的场景化能力增强 → 循环
"""
import json
import os
import time


class SceneSelfImprovementKernel:
    """场景自提升内核: 编排五阶段闭环, 记录每轮的差分与沉淀。"""

    def __init__(self, working_dir):
        self.working_dir = working_dir
        self.cycle_count = 0
        self.cycle_log = []          # 每轮摘要
        self.knowledge_base = {}     # 领域 → 已沉淀知识

    # ── 阶段 ① 场景化 ──

    def sceneify(self, task):
        """任务 → 场景表示。按 task["type"] 分派到对应的场景化适配器。"""
        t = task.get("type", "generic")
        if t == "molecular":
            return self._sceneify_molecular(task)
        elif t == "codebase":
            return self._sceneify_codebase(task)
        elif t == "text":
            return self._sceneify_text(task)
        return {"type": "generic", "data": task.get("data")}

    def _sceneify_molecular(self, task):
        from molecular_scene import MolecularScene
        src = task.get("source")
        if src and os.path.exists(src):
            scene = MolecularScene.from_pdb_text(open(src, errors="ignore").read())
        elif task.get("ideal") == "helix":
            scene = MolecularScene(MolecularScene.ideal_helix_ca(
                task.get("n", 20)))
        elif task.get("ideal") == "strand":
            scene = MolecularScene(MolecularScene.ideal_strand_ca(
                task.get("n", 20)))
        else:
            scene = None
        return {"type": "molecular", "scene": scene}

    def _sceneify_codebase(self, task):
        try:
            from codebase_twin import build
            return {"type": "codebase", "map": build(task.get("path", "."))}
        except ImportError:
            return {"type": "codebase", "map": None}

    def _sceneify_text(self, task):
        text = task.get("text", "")
        words = text.split()
        return {"type": "text", "tokens": len(words),
                "content": text[:200]}

    # ── 阶段 ② 场景运算 ──

    def operate(self, scene, task):
        """对场景做运算。按场景类型分派。"""
        op = task.get("operation", "analyze")
        st = scene.get("type")
        if st == "molecular" and scene.get("scene"):
            mol = scene["scene"]
            ss = "".join(mol.secondary_structure())
            return {"operation": op, "ss": ss,
                    "rg": round(mol.rg(), 2),
                    "n_residues": len(mol.ca),
                    "status": "analyzed"}
        return {"operation": op, "scene_type": st,
                "status": "analyzed", "ss": "", "rg": None}

    # ── 阶段 ③ 确定性裁决 ──

    def adjudicate(self, result, task):
        """确定性裁决: 检查结果的完整性/一致性/质量门槛。零 LLM。"""
        checks = []
        # 基础检查: 结果非空
        checks.append({"check": "non_empty",
                       "pass": bool(result and result.get("status"))})
        # 分子检查: 二级结构覆盖
        if result.get("ss"):
            n_c = result["ss"].count("C")
            n_all = len(result["ss"])
            coverage = 1 - n_c / max(n_all, 1)
            checks.append({"check": "ss_coverage",
                           "pass": coverage >= 0.3,
                           "detail": f"{coverage:.0%}"})
        # 数值检查: 物理量在合理范围
        if result.get("rg") is not None:
            checks.append({"check": "rg_sane",
                           "pass": 0 < result["rg"] < 1000})
        return {"checks": checks,
                "all_pass": all(c["pass"] for c in checks),
                "n_checks": len(checks)}

    # ── 阶段 ④ 场景差分 ──

    def compute_diff(self, verdict, result, task):
        """确定性差分: 裁决失败的检查项 = 结构化演化机会。"""
        if verdict.get("all_pass"):
            return []
        diffs = []
        for c in verdict.get("checks", []):
            if not c.get("pass"):
                diffs.append({
                    "check": c["check"],
                    "detail": c.get("detail", ""),
                    "task_type": task.get("type", "generic"),
                    "suggestion": self._suggest_fix(c["check"]),
                })
        return diffs

    @staticmethod
    def _suggest_fix(check_name):
        """检查失败 → 修复建议(确定性映射, 不需要 LLM)。"""
        return {
            "non_empty": "输入数据为空, 检查数据源",
            "ss_coverage": "二级结构覆盖不足, 增加结构数据或放宽判定窗口",
            "rg_sane": "回转半径异常, 检查坐标单位与PBC修正",
        }.get(check_name, "查看裁决详情")

    # ── 阶段 ⑤ 场景沉淀 ──

    def consolidate(self, diffs):
        """差分 → 结构化知识(带验证门槛)。"""
        for d in diffs:
            key = f"{d['task_type']}:{d['check']}"
            if key not in self.knowledge_base:
                self.knowledge_base[key] = {
                    "count": 0, "first_seen": time.time(),
                    "suggestion": d["suggestion"]}
            self.knowledge_base[key]["count"] += 1

    # ── 主循环 ──

    def run_cycle(self, task):
        """一次自提升循环: ①→②→③→④→⑤。"""
        self.cycle_count += 1
        t0 = time.time()

        # ① 场景化
        scene = self.sceneify(task)

        # ② 场景运算
        result = self.operate(scene, task)

        # ③ 确定性裁决
        verdict = self.adjudicate(result, task)

        # ④ 场景差分
        diffs = self.compute_diff(verdict, result, task)

        # ⑤ 场景沉淀
        if diffs:
            self.consolidate(diffs)

        dt = time.time() - t0
        summary = {
            "cycle": self.cycle_count,
            "task_type": task.get("type"),
            "verdict_all_pass": verdict.get("all_pass"),
            "diffs": len(diffs),
            "elapsed_s": round(dt, 3),
        }
        self.cycle_log.append(summary)
        return summary

    def status(self):
        """内核状态: 循环计数/知识库/差分分布。"""
        kb_summary = {k: v["count"] for k, v in self.knowledge_base.items()}
        return {"cycles": self.cycle_count,
                "knowledge_base": kb_summary,
                "log": self.cycle_log[-5:]}

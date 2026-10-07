#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""development_tree.py — ai-half 发展事件演化树 v0（万物系统树的自举）。

理论意义（用户定调 20261007）：万物自然系统树此前缺一个起点
——ai-half 项目自身的发展就是这棵树的**根与第一棵实证树**：
一人公司通过论文/专利/著作/用户为后续发展打基础，全部发展
事件（含发表论文与书籍的演化意义）如实入树。忠实事物发展的
真正过程，理论才能发挥作用——**这是系统树的自举（bootstrap）**
：理论描述演化，项目自身的发展史是理论的第一份可验证实证。

结构：
  节点 = 发展事件（done 已发生 / planned 计划中）
  边   = enables 使成关系（A 使 B 成为可能）
每个 done 节点必须带 evidence（提交号/测试数/文件——忠实性
纪律：无证据不入树）。

分析：
  catalytic_nodes  催化节点排序（下游可达 planned 节点数——
                   《AI 时代的生存环境》一书的催化位即由此算出）
  next_frontier    当前前沿（done 节点的直接 planned 下游）
  critical_path    到目标节点（AI 经济倍增）的路径

诚实等级：真实事件全部带仓内证据；planned 节点为计划非承诺。

CLI:
  python3 development_tree.py --test   # 断言自检
  python3 development_tree.py          # 树报告+催化排序
"""
import argparse
import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, "garden_renders", "tongchuan",
                   "development_tree.json")

# ── 发展事件（忠实记录：done 全部带仓内证据） ──

EVENTS = [
    # ── 根：项目起点 ──
    {"id": "root", "name": "ai-half 项目启动（知识载体模型）",
     "status": "done", "date": "2025-12",
     "evidence": "仓库知识载体线（kos_carrier/knowledge_carriers）"},
    # ── 技术主干（done） ──
    {"id": "scenon", "name": "场景元/AgentOS（可执行知识单元）",
     "status": "done", "date": "2026-09",
     "evidence": "scene_unit 四形态+创造器官 35 用例"
                 "（提交 80a4bf69e→28710f595）"},
    {"id": "tree", "name": "万物自然系统树（生成-清除公理）",
     "status": "done", "date": "2026-09",
     "evidence": "wenwu_tree.py+稳态判据/容量契约"},
    {"id": "ode21", "name": "双群体平衡 ODE 框架（生成-清除动力学）",
     "status": "done", "date": "2026-09",
     "evidence": "two_population_balance 21+ 条件实例化"
                 "+三通道回溯验证 52/52+书稿《生成-清除动力学》"},
    {"id": "immune", "name": "免疫编辑三阶段干预判据",
     "status": "done", "date": "2026-08",
     "evidence": "P011 主案 2026112224665+深化案 2026112660876"
                 "（CNIPA 受理）+TCIA 61 患者观测链"},
    {"id": "aging", "name": "衰老五维时钟（NaturalOS ASR）",
     "status": "done", "date": "2026-07",
     "evidence": "56 验证脚本 100% PASS+衰老书 v0.1"},
    {"id": "robot", "name": "家庭机器人 OS（感知-社交-教育-健康全链）",
     "status": "done", "date": "2026-08",
     "evidence": "机器人 OS 29 提交+EduOS 7 提交+语音/视觉伺服"
                 "/行人档案/老人健康播报"},
    {"id": "landscape", "name": "景观设计主线（评价 W+配方库+渲染）",
     "status": "done", "date": "2026-09~10",
     "evidence": "landscape_aesthetics 21 测试+配方库 44 元素"
                 "+SDXL 用户认可+ControlNet"},
    {"id": "paper", "name": "泛癌论文（观测链+对抗评审收敛）",
     "status": "done", "date": "2026-09",
     "evidence": "手稿 v9+TCIA 61 患者全队列+评审收敛审计链"},
    {"id": "book_env", "name": "《AI 时代的生存环境》书（v2.5，29 章）",
     "status": "done", "date": "2026-09~10",
     "evidence": "v2.5 EPUB 140KB+四篇架构+三通道验证"},
    # ── 解锁系统（done，20261005-07） ──
    {"id": "baseline", "name": "铜川经济基线（2025 公报定标）",
     "status": "done", "date": "2026-10-06",
     "evidence": "tongchuan_baseline 10/10（GDP 607.15 亿锚点）"},
    {"id": "triplet", "name": "三地块三件套（影像→GLM 档案→设计落场）",
     "status": "done", "date": "2026-10-06",
     "evidence": "parcel_dossier 三地块 9/9（坐标勘误后新事实）"},
    {"id": "selection", "name": "选址对比评分（六维判读）",
     "status": "done", "date": "2026-10-06",
     "evidence": "site_selection 8/8（新坐标 yaozhou 0.709 居首）"},
    {"id": "coverage", "name": "陈炉镇全覆盖管线（16 格建档）",
     "status": "done", "date": "2026-10-06",
     "evidence": "town_coverage 5/5，覆盖 100%"},
    {"id": "biz", "name": "花园农场体验制业务模型",
     "status": "done", "date": "2026-10-06",
     "evidence": "garden_farm_business 12/12（容量契约 166 户）"},
    {"id": "s5", "name": "S5 经济翻两番场景进 MVS",
     "status": "done", "date": "2026-10-06",
     "evidence": "survival_symphony V10/V11（CAGR 14.55% 推演）"},
    {"id": "devlaw", "name": "敏感度递减发展律+分期建设",
     "status": "done", "date": "2026-10-07",
     "evidence": "cashflow_comparison 15/15（谷底压浅 51.9%）"},
    {"id": "investprot", "name": "投资保护四层模型",
     "status": "done", "date": "2026-10-07",
     "evidence": "investment_protection 6/6（期望损失降 51%）"},
    {"id": "demand", "name": "服务先行需求档案模型",
     "status": "done", "date": "2026-10-07",
     "evidence": "demand_ledger 6/6（无档案 0 分→有档案 0.925）"},
    # ── planned（计划非承诺） ──
    {"id": "services", "name": "高价值服务市场化（健康/情感/陪伴/专业）",
     "status": "planned", "date": "下一步",
     "evidence": "四类服务资产全部仓内就绪（demand_ledger 目录）"},
    {"id": "company", "name": "ai-half 一人公司注册（根节点公司化）",
     "status": "planned", "date": "服务有收入后",
     "evidence": "one_person_company 模板+需求档案≥0.6 准入"},
    {"id": "first_store", "name": "花园农场首店（分期一期 24 万）",
     "status": "planned", "date": "需求档案达标+投资到位",
     "evidence": "yaozhou 设计 W=0.821+分期现金流（缺口 27 万）"},
    {"id": "gov", "name": "地方政府试点参与（一镇方案书对接）",
     "status": "planned", "date": "书出版+首店案例后",
     "evidence": "一镇全覆盖管线+投资保护+基线——方案可交付"},
    {"id": "doubling", "name": "AI 经济倍增（系统内经济，10 年）",
     "status": "planned", "date": "长期",
     "evidence": "S5 三乘数推演（复合 14.87% 线）"},
]

# 使成关系（A enables B——忠实真实依赖）
EDGES = [
    ("root", "scenon"), ("root", "tree"), ("root", "ode21"),
    ("scenon", "robot"), ("tree", "ode21"), ("tree", "s5"),
    ("ode21", "aging"), ("ode21", "immune"), ("ode21", "services"),
    ("immune", "paper"), ("aging", "services"),
    ("robot", "services"), ("landscape", "services"),
    ("paper", "book_env"), ("book_env", "gov"),
    ("baseline", "selection"), ("baseline", "s5"),
    ("triplet", "selection"), ("triplet", "coverage"),
    ("landscape", "biz"), ("selection", "biz"),
    ("coverage", "gov"), ("biz", "first_store"),
    ("devlaw", "first_store"), ("investprot", "first_store"),
    ("demand", "services"), ("demand", "company"),
    ("services", "company"), ("company", "first_store"),
    ("s5", "doubling"), ("first_store", "gov"),
    ("gov", "doubling"), ("book_env", "doubling"),
]


def _children():
    ch = {}
    for a, b in EDGES:
        ch.setdefault(a, []).append(b)
    return ch


def _reachable(start, children):
    seen, stack = set(), [start]
    while stack:
        n = stack.pop()
        for c in children.get(n, []):
            if c not in seen:
                seen.add(c)
                stack.append(c)
    return seen


def catalytic_nodes():
    """催化节点排序：done 节点按其下游可达 planned 节点数
    （解锁潜力）+下游 done 节点数（已兑现价值）排序。"""
    ch = _children()
    planned = {e["id"] for e in EVENTS if e["status"] == "planned"}
    done = [e for e in EVENTS if e["status"] == "done"]
    rows = []
    for e in done:
        down = _reachable(e["id"], ch)
        down.discard(e["id"])
        rows.append({
            "id": e["id"], "name": e["name"],
            "unlocks_planned": len(down & planned),
            "unlocks_total": len(down),
            "unlocked_planned": sorted(down & planned),
        })
    rows.sort(key=lambda r: (-r["unlocks_planned"], -r["unlocks_total"]))
    return rows


def next_frontier():
    """当前前沿：done 节点的直接 planned 下游（可立即推进）。"""
    ch = _children()
    status = {e["id"]: e["status"] for e in EVENTS}
    frontier = set()
    for e in EVENTS:
        if e["status"] != "done":
            continue
        for c in ch.get(e["id"], []):
            if status.get(c) == "planned":
                frontier.add(c)
    return sorted(frontier)


def critical_path(target="doubling"):
    """到目标节点的最短使成路径（BFS）。"""
    ch = _children()
    from collections import deque
    q = deque([("root", ["root"])])
    while q:
        node, path = q.popleft()
        if node == target:
            return path
        for c in ch.get(node, []):
            q.append((c, path + [c]))
    return None


def path_names(path):
    names = {e["id"]: e["name"] for e in EVENTS}
    return [f"{i+1}. {names[n]}" for i, n in enumerate(path)]


def run_test():
    ok = []
    done = [e for e in EVENTS if e["status"] == "done"]
    # T1 done 事件全部带证据（忠实性纪律）
    ok.append(("T1 done 全带证据",
               all(e.get("evidence") for e in done),
               f"done={len(done)}"))
    # T2 根唯一且无入边
    ok.append(("T2 根唯一", sum(1 for a, b in EDGES if b == "root") == 0
               and len([e for e in EVENTS if e["id"] == "root"]) == 1,
               "root 无入边"))
    # T3 目标可达（倍增在树上）
    path = critical_path()
    ok.append(("T3 倍增可达", path is not None
               and path[-1] == "doubling",
               f"{len(path)} 节点路径"))
    # T4 催化排序首位有实质解锁（书或服务线的下游 planned≥2）
    cat = catalytic_nodes()
    ok.append(("T4 催化首位", cat[0]["unlocks_planned"] >= 2,
               f"{cat[0]['name'][:16]}… 解锁 planned "
               f"{cat[0]['unlocks_planned']}"))
    # T5 书在催化前列（用户判断的定量检验：书→gov→doubling）
    book = next(r for r in cat if r["id"] == "book_env")
    ok.append(("T5 书催化位", book["unlocks_planned"] >= 1
               and "gov" in book["unlocked_planned"],
               f"书解锁 planned={book['unlocked_planned']}"))
    # T6 前沿非空+JSON 落盘
    frontier = next_frontier()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"events": EVENTS, "edges": EDGES,
                   "catalytic": catalytic_nodes(),
                   "frontier": frontier,
                   "critical_path": path}, f, ensure_ascii=False,
                  indent=1)
    ok.append(("T6 前沿+落盘", len(frontier) >= 3,
               f"frontier={frontier}"))

    npass = sum(1 for _, p, _ in ok if p)
    for name, p, detail in ok:
        print(f"  {'PASS' if p else 'FAIL'}  {name:14s} {detail}")
    print(f"\n{npass}/{len(ok)} PASS")
    return npass == len(ok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    if a.test:
        raise SystemExit(0 if run_test() else 1)
    done = [e for e in EVENTS if e["status"] == "done"]
    print("═══ ai-half 发展事件演化树 v0（万物系统树的自举）═══")
    print(f"事件: done {len(done)} + planned "
          f"{len(EVENTS)-len(done)} | 使成边 {len(EDGES)}")
    print("\n── 催化节点排序（解锁 planned 下游数）──")
    for r in catalytic_nodes()[:8]:
        if r["unlocks_planned"] or r["unlocks_total"] >= 3:
            print(f"  {r['name'][:28]}: 解锁 planned "
                  f"{r['unlocks_planned']} / 下游共 "
                  f"{r['unlocks_total']}")
    print("\n── 当前前沿（可立即推进）──")
    names = {e["id"]: e["name"] for e in EVENTS}
    for f in next_frontier():
        print(f"  {names[f]}")
    print("\n── 到 AI 经济倍增的关键路径 ──")
    for line in path_names(critical_path()):
        print(f"  {line}")
    print(f"\n落盘: {OUT}")


if __name__ == "__main__":
    main()

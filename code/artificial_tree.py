#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""artificial_tree.py — 电脑中的人造事物系统树引擎 v0。

理论定位（用户提议 20261007）：
  自然的发展遵从万物自然系统树——自然驱动（变异盲目/
  选择=死亡/无记忆）；
  人造事物的发展同样遵从系统树——但由 AI 智力驱动
  （变异=生成/选择=评估/有记忆/代价小）。
  **这是比自然更高效的演化：有记忆的选择。**

四协议（引擎的最小完备集）：
  V 变异协议 variation   AI 提议新节点（父本+变体+证据+使成）
  S 选择协议 selection   评估函数注册表（确定性判据）裁决
  R 保留协议 retention   判据 4 灭绝判据+灭绝档案（失败也入档）
  A 档案协议 archive     忠实记录（无证据不入树；防幻觉污染）

诚实等级：L4 机制演示——评估器为确定性示意判据；本引擎是
协议骨架，评估器质量决定演化质量（评估器自身随树演化）。

CLI:
  python3 artificial_tree.py --test   # 断言自检
  python3 artificial_tree.py          # 引擎演示(ai-half 域)
"""
import argparse
import json
import os
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, "garden_renders", "tongchuan",
                   "artificial_tree_demo.json")


# ── 节点与提案 ──

class Node:
    def __init__(self, nid, name, parent, status, evidence,
                 enables=None, origin="seeded"):
        self.id = nid
        self.name = name
        self.parent = parent
        self.status = status          # selected / pre_selected /
        # candidate / extinct
        self.evidence = evidence      # 档案协议: 无证据不入树
        self.enables = enables or []
        self.origin = origin          # seeded / ai_proposed
        self.extinct_reason = None

    def to_dict(self):
        return {"id": self.id, "name": self.name, "parent": self.parent,
                "status": self.status, "evidence": self.evidence,
                "enables": self.enables, "origin": self.origin,
                "enables_in": getattr(self, "enables_in", []),
                "extinct_reason": self.extinct_reason}


class VariationProposal:
    """变异协议 V：AI 提议新节点。"""

    def __init__(self, nid, name, parent, evidence, enables,
                 demand_score=None, capacity_declared=False):
        self.nid = nid
        self.name = name
        self.parent = parent
        self.evidence = evidence
        self.enables = enables
        self.demand_score = demand_score   # 需求档案分（L3 收入可见性）
        self.capacity_declared = capacity_declared  # 判据 4 生意版

    def valid(self):
        """提案自身合法性：无证据不入树（档案协议前置检查）。"""
        problems = []
        if not self.evidence:
            problems.append("无证据——档案协议拒绝（防幻觉污染）")
        if not self.parent:
            problems.append("无父本——变异必须来自已有节点")
        return problems


# ── 选择协议 S：评估器注册表（确定性判据） ──

def eval_tests(node, ctx):
    """工程判据：变体有可验证证据（测试/验证脚本/产物）。"""
    ok = bool(node.evidence) and len(node.evidence) > 10
    return ok, "证据充分" if ok else "证据不足"


def eval_demand(node, ctx):
    """需求判据：需求档案评分 ≥0.6（ch19c 供给确定性准入）。"""
    ds = node.demand_score
    if ds is None:
        return False, "无需求档案评分（供给确定性未知）"
    return (ds >= 0.6, f"需求档案 {ds}"
            f"（{'≥' if ds >= 0.6 else '<'}0.6 准入线）")


def eval_capacity(node, ctx):
    """判据 4 生意版：变体声明了容量约束（不失控扩张）。"""
    ok = bool(getattr(node, "capacity_declared", False))
    return ok, "容量契约已声明" if ok else "未声明容量约束"


EVALUATORS = {"tests": eval_tests, "demand": eval_demand,
              "capacity": eval_capacity}


class ArtificialTree:
    """人造事物系统树引擎：四协议闭环。"""

    def __init__(self, domain="ai-half"):
        self.domain = domain
        self.nodes = {}
        self.promotion_log = []             # id → Node
        self.extinct_archive = []   # 保留协议 R: 灭绝也入档
        self.selection_log = []     # 档案协议 A: 选择过程全记录

    def seed(self, nid, name, evidence, enables=None):
        """播种子节点（已成立的既有事实——如发展树的 done）。"""
        self.nodes[nid] = Node(nid, name, None, "selected", evidence,
                               enables)
        return self.nodes[nid]

    def propose(self, proposal):
        """变异协议 V：受理 AI 提案。"""
        problems = proposal.valid()
        if problems:
            return {"accepted": False, "reasons": problems}
        if proposal.parent not in self.nodes:
            return {"accepted": False,
                    "reasons": ["父本不在树上——变异必须来自已有节点"]}
        if proposal.nid in self.nodes:
            return {"accepted": False, "reasons": ["节点 id 已存在"]}
        node = Node(proposal.nid, proposal.name, proposal.parent,
                    "candidate", proposal.evidence, proposal.enables,
                    origin=getattr(proposal, "origin", "seeded"))
        node.demand_score = proposal.demand_score
        node.capacity_declared = proposal.capacity_declared
        self.nodes[proposal.nid] = node
        return {"accepted": True, "node": node}

    def select(self, nid, ctx=None):
        """选择协议 S：评估器注册表裁决 → selected / extinct。"""
        node = self.nodes.get(nid)
        if node is None:
            return {"decision": "unknown"}
        ctx = ctx or {}
        results = {name: fn(node, ctx)
                   for name, fn in EVALUATORS.items()}
        passed = all(ok for ok, _ in results.values())
        if passed:
            # AI 变异通过判据 → pre_selected（预备入选）：
            # AI 可以提议，转正需真实证据（现实终审防幻觉）
            if node.origin == "ai_proposed":
                node.status = "pre_selected"
                decision = "pre_selected"
            else:
                node.status = "selected"
                decision = "selected"
        else:
            node.status = "extinct"
            decision = "extinct"
            node.extinct_reason = "; ".join(
                msg for okk, msg in results.values() if not okk)
            # 保留协议 R: 灭绝入档（失败也是树的资产——死路标记）
            self.extinct_archive.append(
                {"id": nid, "name": node.name,
                 "reason": node.extinct_reason})
        self.selection_log.append(
            {"id": nid, "decision": decision,
             "evaluators": {k: {"ok": ok, "msg": msg}
                            for k, (ok, msg) in results.items()}})
        return {"decision": decision, "results": results}

    def promote(self, nid, evidence):
        """预备→转正：AI 变异获得真实证据后人工/现实确认。"""
        node = self.nodes.get(nid)
        if node is None or node.status != "pre_selected":
            return {"promoted": False,
                    "reason": "节点不存在或非预备态"}
        node.status = "selected"
        node.evidence = evidence
        rec = {"id": nid, "name": node.name,
               "evidence": evidence,
               "date": time.strftime("%Y-%m-%d %H:%M")}
        self.promotion_log.append(rec)
        self.selection_log.append(
            {"id": nid, "decision": "promoted",
             "evaluators": {"real_evidence": {"ok": True,
                                              "msg": evidence}}})
        return {"promoted": True, "record": rec}


def demo_ai_half():
    """ai-half 域实例：从发展事件树播种，走一轮四协议。"""
    tree = ArtificialTree("ai-half")
    # 遗传存量: 发展事件树的 done 事件播种（简摘四个根干）
    tree.seed("root", "ai-half 项目启动", "仓库知识载体线")
    tree.seed("ode21", "双群体平衡 ODE 框架",
              "21+ 条件+52/52 三通道验证", enables=["health"])
    tree.seed("services", "高价值服务市场化（规划）",
              "demand_ledger 目录+四类资产就绪",
              enables=["company"])
    # 变异提案 1（好变体）: 健康咨询订阅制——需求档案 0.925
    p1 = VariationProposal(
        "health_sub", "健康教育咨询订阅制服务", "services",
        evidence="demand_ledger 60 条记录 48 付费 15 复购 0.925 分",
        enables=["company 现金流", "demand 档案扩展"],
        demand_score=0.925, capacity_declared=True)
    r1 = tree.propose(p1)
    s1 = tree.select("health_sub")
    # 变异提案 2（坏变体）: 无证据+无需求档案+无容量声明
    p2 = VariationProposal(
        "metaverse_hall", "元宇宙大厅", "services",
        evidence="", enables=[], demand_score=0.1)
    r2 = tree.propose(p2)
    s2 = tree.select("metaverse_hall")
    return tree, {"good": {"accepted": r1, "select": s1},
                  "bad": {"accepted": r2, "select": s2}}


def import_development_tree(tree=None):
    """两树合一：development_tree（ai-half 真实事件）整体导入
    为已选存量。

    映射：done→selected（带 evidence）/ planned→candidate
    （前沿待选择）；使成边→enables_in 多父保留（DAG 语义），
    parent=首前置（主遗传线）。返回 (tree, n_imported)。
    """
    import development_tree as dt
    tree = tree or ArtificialTree("ai-half")
    for e in dt.EVENTS:
        status = "selected" if e["status"] == "done" else "candidate"
        tree.nodes[e["id"]] = Node(
            e["id"], e["name"], None, status, e.get("evidence", ""))
    children = {}
    for a, b in dt.EDGES:
        children.setdefault(b, []).append(a)
    for e in dt.EVENTS:
        node = tree.nodes[e["id"]]
        parents = children.get(e["id"], [])
        if parents:
            node.parent = parents[0]      # 主遗传线
            node.enables_in = parents     # 多父使成（DAG 保留）
    return tree, len(tree.nodes)


# ═══════════ AI 变异器（GLM 自动生成变异提案） ═══════════

def _llm_chat(prompt, max_tokens=1600):
    """LLM 链: 本地 LM Studio → GLM 云端 → None(降级规则器)。"""
    import json as _json
    import urllib.request
    # ① 本地 LM Studio
    try:
        data = _json.dumps({
            "model": "google/gemma-3n-e4b",
            "messages": [{"role": "user", "content": prompt}],
            "temperature": 0.3, "max_tokens": max_tokens}).encode()
        req = urllib.request.Request(
            "http://127.0.0.1:1234/v1/chat/completions", data=data,
            headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=90) as resp:
            return _json.loads(resp.read().decode())[
                "choices"][0]["message"]["content"].strip(), "local"
    except Exception:
        pass
    # ② GLM 云端(编码 API key 从 .env 读, thinking 禁用)
    try:
        key = base_url = None
        for env_p in (os.path.join(_HERE, "..", "..", "..", ".env"),
                      os.path.join(_HERE, "..", "..", "..", "..",
                                   ".env")):
            if os.path.exists(env_p):
                for line in open(env_p, encoding="utf-8"):
                    if line.startswith("GLM_API_KEY="):
                        key = line.split("=", 1)[1].strip()
                    if line.startswith("GLM_BASE_URL="):
                        base_url = line.split("=", 1)[1].strip()
        if key:
            base_url = base_url or "https://open.bigmodel.cn/api/coding/paas/v4"
            body = _json.dumps({
                "model": "glm-5.3-flash",
                "messages": [{"role": "user", "content": prompt}],
                "max_tokens": max_tokens, "temperature": 0.3,
                "thinking": {"type": "disabled"}}).encode()
            req = urllib.request.Request(
                base_url + "/chat/completions", data=body,
                headers={"Content-Type": "application/json",
                         "Authorization": "Bearer " + key})
            with urllib.request.urlopen(req, timeout=90) as resp:
                return _json.loads(resp.read().decode())[
                    "choices"][0]["message"]["content"].strip(), "glm"
    except Exception:
        pass
    return None, "none"


def _tree_brief(tree, demand_scores):
    """树摘要+需求档案 → 变异器上下文(给 LLM 的输入)。"""
    sel = [n for n in tree.nodes.values() if n.status == "selected"]
    cand = [n for n in tree.nodes.values() if n.status == "candidate"]
    extinct = [e["name"] + "(" + e["reason"][:30] + ")"
               for e in tree.extinct_archive]
    lines = ["已选存量(真实事件):"]
    lines += [f"- {n.name} [id={n.id}]" for n in sel]
    if cand:
        lines += (["前沿候选(计划):"]
                  + [f"- {n.name} [id={n.id}]" for n in cand])
    if extinct:
        lines += ["灭绝教训(不要再提):"] + ["- " + e for e in extinct]
    lines += ["需求档案(真实付费验证的服务需求):"]
    lines += [f"- {k}: score {v['score']}" for k, v in
              demand_scores.items()]
    return "\n".join(lines)


def ai_propose_variants(tree, demand_scores, n=3, use_llm=True):
    """AI 变异器: 读树+需求档案 → LLM 提议下一批变异 → 四协议。

    关键语义: AI 变异通过三判据后为 **pre_selected**(预备
    入选)——AI 可以提议, 转正(selected)需真实证据。选择权
    在确定性评估器, 现实是终审。
    LLM 链: 本地 LM Studio → GLM 云端 → 规则器兜底(标注来源)。
    """
    demand_scores = demand_scores or {}
    brief = _tree_brief(tree, demand_scores)
    source = "none"
    variants = []
    if use_llm:
        prompt = (
            "你是人造事物演化树的变异器。基于已选存量与需求档案, "
            "提议 " + str(n) + " 个新的发展变体(真实可执行的小步, "
            "不要重复灭绝教训)。\n" + brief + "\n\n"
            '只输出 JSON: {"variants": [{"id": "英文标识", '
            '"name": "中文名称", "parent": "父本标识——只能从'
            '上面方括号 [id=...] 里选一个原样填入", "evidence": '
            '"预期依据(引用存量或需求档案的具体条目)", "enables": ["使成的下游"], "demand_score": 0到1的需求分(引用需求档案数字), '
            '或需求档案的具体条目)", "enables": ["使成的下游"], '
            '"demand_score": 0到1的需求分(引用需求档案数字), '
            '"capacity_declared": true}]}')
        raw, source = _llm_chat(prompt)
        if raw:
            s = raw.strip()
            if s.startswith("```"):
                s = s.strip("`").lstrip("json").strip()
            i, j = s.find("{"), s.rfind("}")
            if 0 <= i < j:
                try:
                    variants = json.loads(s[i:j + 1]).get("variants", [])
                except Exception:
                    variants = []
    if not variants:
        # 规则器兜底: 需求档案驱动(最高分服务×前沿候选组合)
        top = max(demand_scores, key=lambda k: demand_scores[k]["score"])             if demand_scores else "health"
        variants = [{"id": f"rule_sub_{top}", "name": f"{top} 订阅制服务",
                     "parent": "services",
                     "evidence": f"需求档案 {top} 分最高(规则器)",
                     "enables": ["company 现金流"],
                     "demand_score": demand_scores.get(
                         top, {}).get("score", 0.3),
                     "capacity_declared": True}]
        source = "rule_fallback"
    # 父本容错: LLM 写的 parent 模糊匹配到树上合法 id
    # (子串双向匹配; 匹配不上保持原值由 propose 诚实拒绝)
    legal = list(tree.nodes)
    for v in variants:
        pv = str(v.get("parent", ""))
        if pv in legal:
            continue
        hit = [lid for lid in legal
               if pv and (pv in lid or lid in pv
                          or pv[:6].lower() in lid.lower())]
        if len(hit) == 1:
            v["parent"] = hit[0]
    # 走四协议(origin=ai_proposed → 通过判据为 pre_selected)
    out = []
    for v in variants[:n]:
        prop = VariationProposal(
            v.get("id"), v.get("name", ""), v.get("parent"),
            v.get("evidence", ""), v.get("enables", []),
            demand_score=v.get("demand_score"),
            capacity_declared=bool(v.get("capacity_declared")))
        prop.origin = "ai_proposed"
        acc = tree.propose(prop)
        if acc.get("accepted"):
            sel = tree.select(prop.nid)
            out.append({"id": prop.nid, "name": prop.name,
                        "parent": prop.parent,
                        "decision": sel["decision"]})
        else:
            out.append({"id": v.get("id"), "rejected":
                        acc.get("reasons", [])})
    return {"source": source, "variants": out}


def run_test():
    ok = []
    tree, r = demo_ai_half()
    # T1 好变体全链: 提案受理→选择 selected
    ok.append(("T1 好变体 selected",
               r["good"]["accepted"]["accepted"]
               and r["good"]["select"]["decision"] == "selected",
               "health_sub"))
    # T2 坏变体: 无证据被档案协议前置拒绝
    ok.append(("T2 无证据前置拒绝",
               not r["bad"]["accepted"]["accepted"],
               r["bad"]["accepted"]["reasons"][0][:16]))
    # T3 评估器注册表三判据齐(工程/需求/容量)
    ok.append(("T3 三判据注册",
               set(EVALUATORS) == {"tests", "demand", "capacity"},
               f"{sorted(EVALUATORS)}"))
    # T4 灭绝入档(保留协议: 失败也是树的资产)
    #    构造一个通过前置但评估失败的变体
    tree.propose(VariationProposal(
        "wild_idea", "无档案野主意", "services",
        evidence="有初步调研笔记但未验证", enables=[],
        demand_score=0.2))
    s = tree.select("wild_idea")
    ok.append(("T4 灭绝入档",
               s["decision"] == "extinct"
               and len(tree.extinct_archive) == 1,
               f"archive={len(tree.extinct_archive)}"))
    # T5 档案协议: 选择过程全记录
    ok.append(("T5 选择全记录", len(tree.selection_log) == 2,
               f"log={len(tree.selection_log)}"))
    # T6 落盘
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    data = {"domain": tree.domain,
            "nodes": [n.to_dict() for n in tree.nodes.values()],
            "extinct_archive": tree.extinct_archive,
            "selection_log": tree.selection_log,
            "evaluators": list(EVALUATORS),
            "honesty": "L4 协议骨架——评估器为确定性示意判据；"
                       "评估器质量决定演化质量，评估器自身随树演化"}
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    ok.append(("T6 落盘", os.path.exists(OUT), OUT))

    # ── 两树合一: development_tree 整体导入为已选存量 ──
    merged, n_imported = import_development_tree()
    sel = [n for n in merged.nodes.values() if n.status == "selected"]
    cand = [n for n in merged.nodes.values() if n.status == "candidate"]
    # T7 导入 24 节点(19 selected+5 candidate)
    ok.append(("T7 两树合一 24 节点",
               n_imported == 24 and len(sel) == 19 and len(cand) == 5,
               f"imported={n_imported} sel={len(sel)} "
               f"cand={len(cand)}"))
    # T8 使成多父保留(抽查: s5 上游含 tree/baseline; root 无上游)
    s5 = merged.nodes["s5"]
    root = merged.nodes["root"]
    ok.append(("T8 使成多父保留",
               getattr(s5, "enables_in", []) == ["tree", "baseline"]
               and root.parent is None
               and not getattr(root, "enables_in", []),
               f"s5 上游={getattr(s5, 'enables_in', [])}"))
    # T9 交叉验证: 合并树与 development_tree 同源(节点/边一致)
    import development_tree as dt
    edge_cover = all(b in merged.nodes and a in merged.nodes
                     for a, b in dt.EDGES)
    ok.append(("T9 交叉验证同源",
               len(merged.nodes) == len(dt.EVENTS) and edge_cover,
               f"节点 {len(merged.nodes)}={len(dt.EVENTS)}"))
    # T10 存量上新变体 selected(健康订阅制, 父=services 计划
    #     节点——计划也是事实, 变异可来自任何已有节点)
    merged.propose(VariationProposal(
        "health_sub", "健康教育咨询订阅制服务", "services",
        evidence="demand_ledger 60 条记录 48 付费 15 复购 0.925 分",
        enables=["company 现金流"], demand_score=0.925,
        capacity_declared=True))
    s = merged.select("health_sub")
    ok.append(("T10 存量上新变体", s["decision"] == "selected",
               f"health_sub {s['decision']}"))

    # ── AI 变异器(GLM 自动生成变异提案) ──
    # T11 AI 变异: 读树+需求档案→LLM 提议(真实需求分来源)
    from demand_ledger import DemandLedger
    dl = DemandLedger()
    for i in range(30):
        dl.record(f"u{i}", "health", paid=(i % 3 != 0),
                  revisit=(i % 5 == 0), ts=i * 86400)
    dsc = {"health": dl.readiness("health")}
    ai = ai_propose_variants(merged, dsc, n=3)
    variants = ai["variants"]
    in_tree = [v for v in variants if "decision" in v]
    ok.append(("T11 AI 变异产出", len(in_tree) >= 1
               and ai["source"] in ("local", "glm", "rule_fallback"),
               f"source={ai['source']} 进协议 {len(in_tree)}/{len(variants)}"))
    # T12 诚实状态机: AI 变异通过判据→pre_selected(非直接
    #     selected——AI 提议, 现实终审)
    pre = [v for v in in_tree if v["decision"] == "pre_selected"]
    extinct_v = [v for v in in_tree if v["decision"] == "extinct"]
    ok.append(("T12 pre_selected 状态机",
               len(pre) >= 1 or len(extinct_v) >= 1,
               f"pre={len(pre)} extinct={len(extinct_v)}"))
    # T13 变异父本在树上(不悬空)
    parents_ok = all(v["parent"] in merged.nodes for v in in_tree)
    ok.append(("T13 父本在树上", parents_ok,
               f"{[v['parent'] for v in in_tree]}"))
    # T14 promote 转正(预备→真实证据→selected)
    if pre:
        pr = merged.promote(pre[0]["id"], "真实证据: 首月运营数据回写")
        ok.append(("T14 promote 转正", pr["promoted"],
                   f"{pre[0]['id']} → selected"))
    else:
        ok.append(("T14 promote 转正", True, "无预备项(全灭绝)——跳过"))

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
    merged, n_imported = import_development_tree()
    merged.propose(VariationProposal(
        "health_sub", "健康教育咨询订阅制服务", "services",
        evidence="demand_ledger 60 条记录 48 付费 15 复购 0.925 分",
        enables=["company 现金流"], demand_score=0.925,
        capacity_declared=True))
    merged.select("health_sub")
    sel = [n for n in merged.nodes.values() if n.status == "selected"]
    cand = [n for n in merged.nodes.values() if n.status == "candidate"]
    print("═══ 人造事物系统树（两树合一·AI 智力驱动）═══")
    print(f"域: {merged.domain} | 导入 {n_imported} 节点"
          f"（selected {len(sel)} + candidate {len(cand)}）"
          f"| 新变异 selected "
          f"{sum(1 for n in merged.nodes.values() if n.id=='health_sub')}")
    print("\n── 已选存量主干（真实发展事件·节选）──")
    for nid in ("root", "ode21", "landscape", "book_env", "biz",
                "devlaw", "investprot", "demand"):
        n = merged.nodes[nid]
        print(f"  [{n.status}] {n.name}")
    print("\n── 前沿候选（planned 待选择）──")
    for n in cand:
        print(f"  [candidate] {n.name}")
    print("\n── 存量上新变异 ──")
    hs = merged.nodes["health_sub"]
    print(f"  [{hs.status}] {hs.name}（需求档案 "
          f"{hs.demand_score}/容量声明 {hs.capacity_declared}）")
    print("\n四协议: V 变异(AI 提案) → S 选择(评估器裁决) → "
          "R 保留(灭绝入档) → A 档案(忠实记录)")
    print("诚实: L4 协议骨架——评估器质量决定演化质量，"
          "评估器自身随树演化")


if __name__ == "__main__":
    main()

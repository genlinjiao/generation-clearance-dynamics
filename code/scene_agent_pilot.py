"""阶段 2 试点 — scene code agent 用 run_shell 跑真实回归任务。

流程: GLM 规划命令序列 → 逐条经 agent_tools.run_shell 执行
(coder_contract 三级门控; 挂起条目在试点模式下自动批准——生产环境
应由人在环上经 /api/robot/contract/approve 批准) → 结果核验 → 报告。

回归目标: glycolysis 模块(编译检查 / tracer13c 可辨识性 / carbon_audit)。
"""
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(_HERE, "services", "fusion"))
sys.path.insert(0, os.path.join(_HERE, "services", "scene_code"))
_GLY = "/Users/jiaogenlin/Projects/ai-half/scene_mathematics/extended/glycolysis"
sys.path.insert(0, _GLY)

from llm_client import call_cloud_llm
import agent_tools

SYSTEM = ("你是回归执行器。只输出一个 JSON 数组, 每项 "
          '{"cmd": "一条shell命令", "purpose": "简短目的"}。'
          "不要解释, 不要 markdown 围栏。")

# 兜底命令序列(GLM 不可用或输出异常时)
_FALLBACK = [
    {"cmd": "python3 -m py_compile metabolic_network.py tracer13c.py",
     "purpose": "语法编译检查"},
    {"cmd": "python3 tracer13c.py",
     "purpose": "13C 可辨识性回归(应四点零误差)"},
    {"cmd": ("python3 -c \"import sys; sys.path.insert(0,'.');"
             "from metabolic_network import carbon_audit;"
             "r=carbon_audit(); print('AUDIT_PASS' if r['passed'] else 'AUDIT_FAIL')\""),
     "purpose": "碳平衡四项审计"},
]


def plan_with_llm():
    """GLM 规划回归命令序列(失败抛异常, 由调用方兜底)。"""
    prompt = (f"为目录 {_GLY} 下的模块设计回归验证命令(3-4 条 shell 命令):\n"
              "- metabolic_network.py: 29 代谢物代谢网络, 含 carbon_audit() 四项检查\n"
              "  (carbon_audit() 返回 dict, 通过判据是 r['passed'] == True; "
              "禁止 all(r.values()); 禁止把 assert 写进三元表达式)\n"
              "- tracer13c.py: 13C 示踪模拟器, 直接运行会打印可辨识性验证\n"
              "硬性要求: 命令必须用 python3(禁止 python); 不得包含 cd(工作目录已设定);\n"
              "覆盖: 语法编译检查、tracer13c 运行、carbon_audit 内联断言。\n"
              "只输出 JSON 数组。")
    out = call_cloud_llm(prompt, system_prompt=SYSTEM,
                         max_tokens=1500, thinking="disabled")
    txt = out.strip()
    if txt.startswith("```"):
        txt = txt.strip("`").lstrip("json").strip()
    start, end = txt.find("["), txt.rfind("]")
    if start < 0 or end <= start:
        raise ValueError(f"GLM 输出无 JSON 数组: {out[:120]}")
    plan = json.loads(txt[start:end + 1])
    # 规范化安全网: python → python3(macOS 无 python); 去除 GLM 自加的 cd 前缀
    import re
    for item in plan:
        cmd = str(item.get("cmd", ""))
        cmd = re.sub(r"\bpython\b", "python3", cmd)
        cmd = re.sub(r"^\s*cd\s+\S+\s*&&\s*", "", cmd)
        item["cmd"] = cmd.strip()
    return plan


def run_pilot(auto_approve=True):
    print("=== 阶段 2 试点: scene code agent 回归任务 ===", flush=True)
    try:
        plan = plan_with_llm()
        print(f"[GLM 规划] {len(plan)} 条命令", flush=True)
    except Exception as e:
        print(f"[GLM 规划失败: {type(e).__name__}: {str(e)[:80]}] → 兜底命令序列",
              flush=True)
        plan = _FALLBACK
    if not plan:
        plan = _FALLBACK

    results = []
    for item in plan:
        cmd, purpose = item.get("cmd", ""), item.get("purpose", "")
        print(f"\n▶ {purpose}\n  $ {cmd[:110]}", flush=True)
        r = agent_tools.run_shell(cmd, cwd=_GLY, timeout=120)
        if r.get("pending"):
            if auto_approve:
                print("  [门控] 挂起待批 → 试点模式自动批准"
                      "(生产环境需人工经 /api/robot/contract/approve)", flush=True)
                from coder_contract import approve
                approve(r["task_id"], True)
                r = agent_tools.run_shell(cmd, cwd=_GLY, timeout=120,
                                          confirmed=True)
            else:
                print(f"  [门控] 挂起 task_id={r.get('task_id')}", flush=True)
                results.append({"cmd": cmd, "purpose": purpose, "ok": False,
                                "out": "pending"})
                continue
        print(f"  rc={r.get('returncode')} success={r.get('success')}", flush=True)
        results.append({"cmd": cmd, "purpose": purpose,
                        "ok": bool(r.get("success")),
                        "out": (r.get("stdout") or "")[-600:],
                        "err": (r.get("stderr") or "")[-400:]})

    passed = sum(1 for r in results if r["ok"])
    print(f"\n=== 试点结果: {passed}/{len(results)} 通过 ===", flush=True)
    for r in results:
        if not r["ok"] and r.get("err"):
            print(f"  ✗ [{r['purpose']}] stderr: {r['err'][:200]}", flush=True)
    for r in results:
        if ("tracer13c.py" in r["cmd"].replace("\\", "")
                and "py_compile" not in r["cmd"]):
            n = r["out"].count("误差 0.00%")
            print(f"  tracer13c 可辨识性: {n} 点零误差", flush=True)
    return results
    return results


if __name__ == "__main__":
    run_pilot()

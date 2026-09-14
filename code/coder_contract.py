"""coder_contract.py — 编程智能体行为契约 (AgentOS 思想站点方向④) 2026-08-29

给编程智能体(AI 助手工具调用)配 job_spec: 可改模块白名单/禁区/误清空防护。
把"每步人工确认"升级为"结构化信任":
  白名单内常规读写 → 自动放行+审计;
  禁区(数据持久层/.git/系统配置) → 拒绝(结构性);
  高影响(删文件/git 破坏性命令/空内容覆盖大文件) → 挂起待批(人在环上)。
——结构性杜绝大文件误清空类事故(真实发生过: unified_api 曾被清空为 0 字节)。

责任归属三律(同 robot_contract):
  按 job_spec 执行出错 → 委托方; 越权擅自 → 智能体; 应问未问 → 智能体。

用法:
  from coder_contract import gate, approve, list_pending
  g = gate("write_file", {"path": "...", "content": "..."})
  if not g["allowed"]: return g          # denied 或 pending(task_id)
  ... 执行工具 ...
"""
import fnmatch
import json
import os
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_SPEC_STORE = os.path.join(_HERE, "coder_spec.json")
_AUDIT_STORE = os.path.join(_HERE, "coder_audit.json")

# 缺省 job_spec(相对 ai-half 仓库根; fnmatch 的 * 跨目录)
_DEFAULT_SPEC = {
    "allow": ["exploratory_dev_platform/backend/services/**",
              "exploratory_dev_platform/frontend/src/**",
              "exploratory_dev_platform/backend/unified_api.py",
              "exploratory_dev_platform/backend/*.py",
              "docs/**", "*.md"],
    "deny": [".git/**", "**/data/persistence/**", "**/data/machine_science/**",
             "**/*.pkl", "**/node_modules/**", "**/.env", "**/.ai-half/**",
             "**/edu_learners.json", "**/io_audit.json",
             "**/codebase_twin_cache.json", "**/history_cache.pkl",
             "**/social_sessions_store.json"],
    "empty_overwrite_guard_lines": 20,   # 空内容覆盖 ≥N 行文件 → 挂起(误清空防护)
}

_READ_TOOLS = {"read_file", "list_directory", "search_in_files",
               "git_status", "git_diff", "git_log"}
_WRITE_TOOLS = {"write_file", "file_replace"}
_DANGER_TOOLS = {"git_run", "git_commit", "run_shell"}
# git 破坏性子命令(命中 → 挂起)
_GIT_DANGEROUS = ("reset --hard", "checkout -- ", "push --force", "push -f",
                  "clean -fd", "rm -rf", "branch -D")
# shell 结构性禁止(命中 → 结构性拒绝, 不可批准)
_SHELL_DENY = ("sudo", "rm -rf /", "rm -rf ~", "rm -fr /", "mkfs",
               "dd if=", "dd of=/dev/", "shutdown", "reboot", ":(){",
               "chmod -R 777 /", "| sh", "| bash", "|zsh",
               "/dev/sda", "/dev/disk")
# shell 只读白名单(命中 → 自动放行; 按管道分段前缀匹配)
_SHELL_SAFE = ("ls", "cat", "head", "tail", "grep", "find", "pwd", "echo",
               "wc", "date", "which", "du", "df", "file", "stat",
               "git status", "git log", "git diff",
               "python3 --version", "python3 -m py_compile")
# 挂起重放所需上下文(pending approve 后由上层重放工具函数)
_PENDING = {}
_AUDIT = []


def _load_json(path, default):
    if os.path.exists(path):
        try:
            with open(path, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            pass
    return default


class CoderContract:
    """编程智能体行为契约: job_spec(白名单/禁区/防护)+分类授权+审计+待批队列。"""

    def __init__(self, spec: dict = None):
        saved = _load_json(_SPEC_STORE, {})
        self.spec = spec or saved or json.loads(json.dumps(_DEFAULT_SPEC))
        for k, v in _DEFAULT_SPEC.items():
            self.spec.setdefault(k, v)
        self.pending = _load_json(os.path.join(_HERE, "coder_pending.json"), {})
        self.audit = _load_json(_AUDIT_STORE, [])

    # ── 匹配 ──
    def _rel(self, path: str) -> str:
        path = str(path or "").replace("\\", "/")
        root = "ai-half/"
        i = path.find(root)
        return path[i + len(root):] if i >= 0 else path.lstrip("/")

    def _in_deny(self, rel: str) -> str:
        for pat in self.spec.get("deny", []):
            if fnmatch.fnmatch(rel, pat):
                return pat
        return None

    def _in_allow(self, rel: str) -> str:
        for pat in self.spec.get("allow", []):
            if fnmatch.fnmatch(rel, pat):
                return pat
        return None

    # ── 工具分类 ──
    def classify(self, tool: str) -> str:
        if tool in _READ_TOOLS:
            return "read"
        if tool in _WRITE_TOOLS:
            return "write"
        if tool in _DANGER_TOOLS:
            return "danger"
        return "other"

    # ── 路径提取 ──
    def _path_of(self, tool: str, params: dict) -> str:
        return (params.get("file_path") or params.get("path")
                or params.get("cwd") or "")

    # ── 误清空防护 ──
    def _empty_overwrite_risk(self, tool: str, params: dict) -> bool:
        if tool != "write_file":
            return False
        content = str(params.get("content", ""))
        target = self._path_of(tool, params)   # 原始路径(绝对/相对 cwd 均可读)
        guard = int(self.spec.get("empty_overwrite_guard_lines", 20))
        if content.strip() or not os.path.exists(target):
            return False
        try:
            with open(target, "r", encoding="utf-8", errors="replace") as f:
                return f.read().count("\n") + 1 >= guard
        except Exception:
            return False

    # ── 审计 ──
    def audit_log(self, entry: dict) -> None:
        self.audit.append({**entry, "ts": round(time.time(), 2)})
        if len(self.audit) > 300:
            del self.audit[:-300]
        try:
            with open(_AUDIT_STORE, "w", encoding="utf-8") as f:
                json.dump(self.audit, f, ensure_ascii=False, indent=1)
        except Exception:
            pass

    # ── 待批队列 ──
    def request_approval(self, tool: str, params: dict, reason: str) -> str:
        task_id = f"ct_{int(time.time() * 1000) % 10**10}"
        self.pending[task_id] = {"task_id": task_id, "tool": tool,
                                 "params": params, "reason": reason,
                                 "status": "pending",
                                 "requested_at": round(time.time(), 2)}
        self._save_pending()
        return task_id

    def resolve_approval(self, task_id: str, approved: bool) -> dict:
        ent = self.pending.get(task_id)
        if not ent or ent.get("status") != "pending":
            return {"ok": False, "reason": f"待批任务不存在或已处理: {task_id}"}
        ent["status"] = "approved" if approved else "rejected"
        self.audit_log({"action": f"{ent['tool']}(人工审批)", "allowed": approved,
                        "reason": f"人在环上{'批准' if approved else '拒绝'}"})
        self._save_pending()
        return {"ok": True, "task_id": task_id, "status": ent["status"],
                "tool": ent["tool"], "params": ent.get("params")}

    def list_pending(self) -> list:
        return [e for e in self.pending.values() if e.get("status") == "pending"]

    def _save_pending(self) -> None:
        try:
            with open(os.path.join(_HERE, "coder_pending.json"), "w",
                      encoding="utf-8") as f:
                json.dump(self.pending, f, ensure_ascii=False, indent=1)
        except Exception:
            pass

    # ── 核心授权 ──
    def authorize_tool(self, tool: str, params: dict) -> dict:
        """工具调用授权: 分类→禁区→误清空→高影响挂起→白名单放行。"""
        params = params or {}
        kind = self.classify(tool)
        rel = self._rel(self._path_of(tool, params))
        if kind == "read":
            return {"allowed": True, "level": "read_only", "reason": "只读操作"}
        if kind == "other":
            return {"allowed": True, "level": "standard", "reason": "一般工具"}
        # write / danger: 禁区优先(结构性拒绝)
        deny_pat = self._in_deny(rel)
        if deny_pat:
            self.audit_log({"action": tool, "allowed": False, "denied": True,
                            "reason": f"命中禁区 {deny_pat}", "path": rel})
            return {"allowed": False, "denied": True,
                    "reason": f"路径命中禁区({deny_pat})——结构性拒绝, 不可批准"}
        # 误清空防护(空内容覆盖大文件 → 挂起)
        if self._empty_overwrite_risk(tool, params):
            task_id = self.request_approval(
                tool, params, "误清空防护: 空/近空内容覆盖大文件, 需人在环上确认")
            return {"allowed": False, "pending": True, "task_id": task_id,
                    "reason": "误清空防护: 空/近空内容覆盖大文件, 挂起待批"}
        # 白名单判定
        allow_pat = self._in_allow(rel)
        if kind == "write":
            if allow_pat:
                self.audit_log({"action": tool, "allowed": True,
                                "reason": f"白名单 {allow_pat}", "path": rel})
                return {"allowed": True, "level": "standard",
                        "reason": f"白名单内({allow_pat})"}
            task_id = self.request_approval(
                tool, params, f"路径在白名单外: {rel}")
            return {"allowed": False, "pending": True, "task_id": task_id,
                    "reason": f"路径在白名单外, 挂起待批: {rel}"}
        # danger(git)
        if tool == "git_commit":
            self.audit_log({"action": tool, "allowed": True,
                            "reason": "git 提交(白名单内)"})
            return {"allowed": True, "level": "standard", "reason": "git 提交"}
        if tool == "run_shell":
            cmd = str(params.get("command", ""))
            low = cmd.lower()
            if any(d in low for d in _SHELL_DENY):
                self.audit_log({"action": tool, "allowed": False,
                                "denied": True,
                                "reason": f"结构性禁止命令: {cmd[:80]}"})
                return {"allowed": False, "denied": True,
                        "reason": ("命令命中结构性禁止清单"
                                   "(sudo/破坏性/管道执行), 不可批准")}
            if params.get("confirmed"):
                self.audit_log({"action": tool, "allowed": True,
                                "reason": f"人工批准后重放: {cmd[:60]}"})
                return {"allowed": True, "level": "standard", "reason": "已确认重放"}
            segs = [seg.strip() for seg in cmd.split("|") if seg.strip()]
            if segs and all(any(seg.startswith(p) for p in _SHELL_SAFE)
                            for seg in segs):
                self.audit_log({"action": tool, "allowed": True,
                                "reason": f"只读白名单: {cmd[:60]}"})
                return {"allowed": True, "level": "standard", "reason": "只读命令"}
            task_id = self.request_approval(
                tool, params, f"shell 命令不在只读白名单: {cmd[:60]}")
            return {"allowed": False, "pending": True, "task_id": task_id,
                    "reason": "shell 命令不在白名单, 挂起待批"}
        git_args = " ".join(str(a) for a in params.get("args", [])) \
            if isinstance(params.get("args"), list) else str(params.get("args", ""))
        dangerous = any(d in git_args for d in _GIT_DANGEROUS)
        if dangerous:
            task_id = self.request_approval(
                tool, params, "git 破坏性命令, 挂起待批")
            return {"allowed": False, "pending": True, "task_id": task_id,
                    "reason": "git 破坏性命令, 挂起待批"}
        self.audit_log({"action": tool, "allowed": True, "reason": "常规 git"})
        return {"allowed": True, "level": "standard", "reason": "常规 git 操作"}


# ── 进程级单例 ──
_CODER = None


def get_coder() -> CoderContract:
    global _CODER
    if _CODER is None:
        _CODER = CoderContract()
    return _CODER


def gate(tool: str, params: dict) -> dict:
    """工具调用前置网关(agent_tools 各写类/危险函数开头调用)。

    返回 {allowed: True} 放行; {allowed: False, denied/pending/task_id,...} 拦截。
    """
    return get_coder().authorize_tool(tool, params)


def approve(task_id: str, approved: bool) -> dict:
    return get_coder().resolve_approval(task_id, approved)


def list_pending() -> list:
    return get_coder().list_pending()

"""安全防线 — 敏感路径保护、审计日志、频率限制、工具确认机制"""

import json
import os
import time
from datetime import datetime
from collections import defaultdict as _defaultdict
import threading as _threading
from typing import Optional

WORKSPACE = "/Users/jiaogenlin/Projects/ai-half"

# ============ 敏感路径保护 ============

# 敏感路径保护 — write_file 和 execute_command 不可触碰
_SENSITIVE_PREFIXES = [
    "/etc/", "/System/", "/usr/", "/bin/", "/sbin/", "/boot/",
    "/dev/", "/proc/", "/sys/", "/var/run/", "/var/log/",
]
_SENSITIVE_PATTERNS = [
    ".env", ".env.", "credentials", "secret", "private_key", "id_rsa",
    ".ssh/", ".gnupg/", ".aws/", ".config/gcloud/",
    "config/database.yml", "settings.py", ".npmrc",
]

def _check_sensitive_path(file_path: str) -> Optional[str]:
    """检查路径是否敏感。返回 None 表示安全，返回字符串表示拦截原因"""
    fp = os.path.abspath(file_path)
    fp_lower = fp.lower()
    for prefix in _SENSITIVE_PREFIXES:
        if fp_lower.startswith(prefix.lower()):
            return f"禁止写入系统路径: {prefix}"
    for pattern in _SENSITIVE_PATTERNS:
        if pattern.lower() in fp_lower:
            return f"禁止写入包含敏感信息的文件: {pattern}"
    # 禁止在工作区外写入
    if not fp.startswith(os.path.abspath(WORKSPACE)):
        return f"禁止写入工作区外的路径: {fp}"
    return None


# ============ 审计日志 ============

_AUDIT_LOG_PATH = os.path.join(WORKSPACE, ".ai-half", "audit.log")
os.makedirs(os.path.dirname(_AUDIT_LOG_PATH), exist_ok=True)

def _audit_log(action: str, session_id: str, detail: str, success: bool = True):
    """记录审计日志：谁、何时、做什么、结果"""
    try:
        entry = {
            "timestamp": datetime.now().isoformat(),
            "action": action,
            "session_id": session_id,
            "detail": detail[:500],
            "success": success,
        }
        with open(_AUDIT_LOG_PATH, "a", encoding="utf-8") as f:
            f.write(json.dumps(entry, ensure_ascii=False) + "\n")
    except Exception:
        pass


# ============ 频率限制器 ============

# 频率限制器（滑动窗口，按 session）
_RATE_LIMIT_WINDOW = 60       # 窗口：60 秒
_RATE_LIMIT_MAX_REQUESTS = 10 # 最大请求数
_rate_limit_store: dict = _defaultdict(list)
_rate_limit_lock = _threading.Lock()

def _check_rate_limit(session_id: str) -> Optional[str]:
    """检查频率限制。返回 None 表示放行，返回字符串表示限流原因"""
    now = time.time()
    with _rate_limit_lock:
        timestamps = _rate_limit_store[session_id]
        # 清理过期记录
        timestamps[:] = [t for t in timestamps if now - t < _RATE_LIMIT_WINDOW]
        if len(timestamps) >= _RATE_LIMIT_MAX_REQUESTS:
            wait = int(_RATE_LIMIT_WINDOW - (now - timestamps[0]))
            return f"频率限制：每分钟最多 {_RATE_LIMIT_MAX_REQUESTS} 次请求，请等待 {wait}s"
        timestamps.append(now)
        return None


# ============ 工具确认机制 ============

# 工具确认机制（对标 Claude Code Tool Permission）
# write_file / execute_command 需要用户逐次确认，一次确认覆盖整个 session
_confirm_state: dict = {}        # session_id -> {"write": True/False, "cmd": True/False}
_confirm_auto: dict = {}         # session_id -> True（用户选了"后续自动批准"）
_confirm_lock = _threading.Lock()

def _needs_confirmation(session_id: str, tool_name: str) -> bool:
    """写类/命令工具首次使用需用户确认; 同会话已授予则放行。"""
    with _confirm_lock:
        state = _confirm_state.get(session_id, {})
    if tool_name in ("write_file", "extract_module") and state.get("write"):
        return False
    if tool_name in ("execute_command", "run_shell") and state.get("cmd"):
        return False
    return tool_name in ("write_file", "extract_module",
                         "execute_command", "run_shell")

def _grant_confirmation(session_id: str, tool_name: str, auto_approve: bool = False):
    """授予工具确认"""
    with _confirm_lock:
        state = _confirm_state.setdefault(session_id, {})
        if tool_name in ("write_file", "extract_module", "all"):
            state["write"] = True
        if tool_name in ("execute_command", "run_shell", "all"):
            state["cmd"] = True
        if auto_approve:
            _confirm_auto[session_id] = True

def _clear_confirmation(session_id: str):
    """清除确认状态（新会话时）"""
    with _confirm_lock:
        _confirm_state.pop(session_id, None)
        _confirm_auto.pop(session_id, None)

"""工具定义与执行 — TOOLS 列表、权限检查、工具执行器"""

import json
import os
import re
import subprocess
import shutil
import shlex
import logging
from typing import Optional, List, Dict, Any

logger = logging.getLogger(__name__)

WORKSPACE = "/Users/jiaogenlin/Projects/ai-half"

# ============ 工具定义 (OpenAI Function Calling 格式) ============

TOOLS = [
    {
        "type": "function",
        "function": {
            "name": "read_file",
            "description": "Read file content. Use start_line/end_line for large files: read_file {\"file_path\": \"...\", \"start_line\": 100, \"end_line\": 200}",
            "parameters": {
                "type": "object",
                "properties": {
                    "file_path": {"type": "string", "description": "Absolute path"},
                    "start_line": {"type": "integer", "description": "Start line (1-based), optional"},
                    "end_line": {"type": "integer", "description": "End line (1-based), optional"}
                },
                "required": ["file_path"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "write_file",
            "description": "Create or overwrite a file with content. Creates parent directories if needed. Use absolute paths.",
            "parameters": {
                "type": "object",
                "properties": {
                    "file_path": {"type": "string", "description": "Absolute path to the file"},
                    "content": {"type": "string", "description": "Content to write"}
                },
                "required": ["file_path", "content"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "list_directory",
            "description": "List files and subdirectories in a directory. Use absolute paths.",
            "parameters": {
                "type": "object",
                "properties": {
                    "path": {"type": "string", "description": "Absolute path to the directory"}
                },
                "required": ["path"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "search_content",
            "description": "Search for a regex pattern in files within a directory. Returns matching lines with file paths and line numbers.",
            "parameters": {
                "type": "object",
                "properties": {
                    "pattern": {"type": "string", "description": "Regex pattern to search for"},
                    "path": {"type": "string", "description": "Absolute path to the directory to search in"}
                },
                "required": ["pattern", "path"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "execute_command",
            "description": "Execute a shell command. Only safe, read-only commands are allowed (ls, cat, grep, find, git log, git status, git diff, python3 -c, wc, head, tail). Denied: rm, mv, sudo, pip, npm, curl, etc.",
            "parameters": {
                "type": "object",
                "properties": {
                    "command": {"type": "string", "description": "The shell command to execute"}
                },
                "required": ["command"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "extract_module",
            "description": "Extract code block (lines start-end) to new file, replace with reference. For refactoring/模块拆分.",
            "parameters": {
                "type": "object",
                "properties": {
                    "file_path": {"type": "string", "description": "Source file absolute path"},
                    "new_file": {"type": "string", "description": "New file path (workspace-relative)"},
                    "start_line": {"type": "integer", "description": "Start line (1-based)"},
                    "end_line": {"type": "integer", "description": "End line (1-based, inclusive)"},
                    "ref_type": {"type": "string", "description": "js_script, py_import, or comment"}
                },
                "required": ["file_path", "new_file", "start_line", "end_line", "ref_type"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "create_scene_app",
            "description": "创建场景原生应用。根据类型生成自包含的 JS 应用代码，自动评分并保存。用户说「创建场景应用」「生成应用」「做个工具」时调用此工具。",
            "parameters": {
                "type": "object",
                "properties": {
                    "app_type": {"type": "string", "description": "应用类型: visualization(数据可视化), planning(规划推演), analysis(数据分析), design(设计评估), traffic(交通仿真), population(人口分布), environment(环境监测), realestate(地产评估)"},
                    "app_name": {"type": "string", "description": "应用名称，如「北京建筑分布热力图」「公园设计方案评估」"},
                    "target_scene": {"type": "string", "description": "目标场景，如「北京」「朝阳区」"},
                    "data_url": {"type": "string", "description": "数据 API 地址，默认为 http://localhost:8011/api/scene/list"},
                    "visualization_type": {"type": "string", "description": "可视化类型（仅 visualization），如 heatmap, chart, scatter"},
                    "factor_count": {"type": "integer", "description": "规划因素数量（仅 planning），默认 8"}
                },
                "required": ["app_type", "app_name"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "list_scene_apps",
            "description": "列出所有已创建的场景原生应用，含名称、类型、评分等信息。",
            "parameters": {
                "type": "object",
                "properties": {},
                "required": []
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "search_marketplace",
            "description": "搜索场景应用市场。可按类型、场景、评分、关键词筛选应用。",
            "parameters": {
                "type": "object",
                "properties": {
                    "app_type": {"type": "string", "description": "应用类型: visualization, planning, analysis, design"},
                    "scene": {"type": "string", "description": "目标场景城市，如「北京」"},
                    "min_score": {"type": "integer", "description": "最低评分过滤"},
                    "keyword": {"type": "string", "description": "名称关键词"},
                    "sort_by": {"type": "string", "description": "排序方式: score(评分)/views(热度)/created(最新)"}
                },
                "required": []
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "get_marketplace_stats",
            "description": "获取场景应用市场统计信息：应用总数、分类分布、平均评分、热门应用等。",
            "parameters": {
                "type": "object",
                "properties": {},
                "required": []
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "diagnose_scene_apps",
            "description": "诊断所有场景应用的健康状态，检测语法错误、缺失元素、数据源问题。",
            "parameters": {
                "type": "object",
                "properties": {
                    "auto_fix": {"type": "boolean", "description": "是否自动修复检测到的问题"}
                },
                "required": []
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "diagnose_project",
            "description": "诊断整个项目的健康状态：服务存活、API可达、JS语法、数据完整性。项目自诊断工具。",
            "parameters": {
                "type": "object",
                "properties": {
                    "fix": {"type": "boolean", "description": "是否自动修复检测到的问题"}
                },
                "required": []
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "analyze_city_semantics",
            "description": "对城市进行深层语义分析：建筑功能分类（住宅/商业/工业/公共）、功能区识别、城市指标计算。用户问「分析城市」「城市结构」「功能分区」时使用。",
            "parameters": {
                "type": "object",
                "properties": {
                    "city": {"type": "string", "description": "城市名称，如「北京」「上海」「深圳」"},
                    "grid_size": {"type": "integer", "description": "功能区分析网格大小，默认5"}
                },
                "required": ["city"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "compare_cities",
            "description": "对比多个城市的语义分析结果：建筑构成、密度、容积率等指标。",
            "parameters": {
                "type": "object",
                "properties": {
                    "cities": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": "要对比的城市列表，如 [\"北京\",\"上海\",\"深圳\"]"
                    }
                },
                "required": ["cities"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "plan_scene_development",
            "description": "场景驱动开发规划。将战略文档解析为目标场景，分析当前代码为现状场景，生成里程碑序列。支持验证已完成里程碑。用这个工具代替手动规划开发任务。用法: plan_scene_dev {\"action\": \"plan\"} 生成计划，{\"action\": \"verify\", \"milestone_index\": 0} 验证里程碑",
            "parameters": {
                "type": "object",
                "properties": {
                    "action": {"type": "string", "description": "plan/verify/status"},
                    "milestone_index": {"type": "integer", "description": "验证或重试的里程碑索引 (0-based)"},
                    "doc_path": {"type": "string", "description": "战略文档路径，默认使用场景互联网文档"},
                    "file_paths": {"type": "array", "items": {"type": "string"}, "description": "要分析扫描的代码文件路径列表"}
                },
                "required": ["action"]
            }
        }
    },
    {
        "type": "function",
        "function": {
            "name": "run_shell",
            "description": "Execute a shell command (bash -c). Three-tier contract gate: structurally forbidden commands (sudo/destructive/piped execution) are permanently denied; read-only commands (ls/cat/grep/git status etc.) auto-pass; others require human approval. Use for build/test/audit tasks.",
            "parameters": {
                "type": "object",
                "properties": {
                    "command": {"type": "string", "description": "Shell command to execute"},
                    "cwd": {"type": "string", "description": "Working directory (absolute path)"},
                    "timeout": {"type": "integer", "description": "Timeout in seconds (default 60)"}
                },
                "required": ["command"]
            }
        }
    },
]

# ============ Tool Permission ============

# 工具权限级别：standard（读写）、elevated（写文件+执行命令）
# 继承自 core/permissions.py 的 4 级体系
_TOOL_PERMISSIONS = {
    "read_file": "standard",
    "list_directory": "standard",
    "search_content": "standard",
    "write_file": "elevated",
    "execute_command": "elevated",
    "run_shell": "elevated",
    "extract_module": "standard",
    "create_scene_app": "elevated",
    "list_scene_apps": "standard",
    "search_marketplace": "standard",
    "get_marketplace_stats": "standard",
    "diagnose_scene_apps": "elevated",
    "diagnose_project": "standard",
    "analyze_city_semantics": "standard",
    "compare_cities": "elevated",
    "plan_scene_development": "elevated",
}

_PERMISSION_ORDER = {"read_only": 0, "standard": 1, "elevated": 2, "unrestricted": 3}


def check_tool_permission(tool_name: str, permission_level: str = "standard") -> dict:
    """检查工具调用权限，返回 None 表示允许，返回 dict 表示被拒绝"""
    required = _TOOL_PERMISSIONS.get(tool_name, "standard")
    user_level = _PERMISSION_ORDER.get(permission_level, 1)
    required_level = _PERMISSION_ORDER.get(required, 1)
    if user_level < required_level:
        return {
            "success": False,
            "error": f"权限不足: {tool_name} 需要 {required} 级别，当前为 {permission_level}。"
                     f"写文件和执行命令需要 elevated 权限。",
        }
    return None


# ============ 命令安全检查 ============

_DANGEROUS_PATTERNS = ["rm ", "mv ", "sudo", "pip install", "npm install", "curl ", "wget ", "chmod", "chown", "mkfs", "dd ", "shutdown", "reboot"]
_SAFE_COMMANDS = {"ls", "grep", "cat", "head", "tail", "wc", "find", "echo", "pwd", "whoami", "which", "git", "diff", "sort", "uniq", "du", "df", "file", "stat", "sed", "awk", "python", "python3"}


def _is_safe_command(cmd: str) -> bool:
    """Check if a command is safe to execute."""
    cmd_lower = cmd.strip().lower()
    for pat in _DANGEROUS_PATTERNS:
        if pat.lower() in cmd_lower:
            return False
    first_word = cmd.strip().split()[0] if cmd.strip().split() else ""
    if first_word in _SAFE_COMMANDS or first_word.startswith("python"):
        return True
    return False


def _resolve_path(file_path: str) -> str:
    """Resolve path relative to workspace if not absolute."""
    if not file_path.startswith("/"):
        file_path = os.path.join(WORKSPACE, file_path)
    return os.path.normpath(file_path)


# ============ 工具执行器 ============

def execute_tool(name: str, arguments: dict, permission_level: str = "standard", session_id: str = "") -> dict:
    """Execute a tool and return the result."""
    # MCP 工具路由：先检查是否为外部工具
    try:
        from .mcp import get_mcp_manager
        mcp_result = get_mcp_manager().execute_mcp_tool(name, arguments)
        if mcp_result is not None:
            return mcp_result
    except Exception:
        pass

    # 权限检查
    perm_check = check_tool_permission(name, permission_level)
    if perm_check:
        return perm_check

    # 延迟导入安全模块（避免循环依赖）
    from .security import _check_sensitive_path, _audit_log, _needs_confirmation, _SENSITIVE_PREFIXES
    from .sandbox import _is_sandboxed, _run_sandboxed

    try:
        if name == "read_file":
            fp = _resolve_path(arguments.get("file_path", ""))
            if not os.path.exists(fp):
                return {"success": False, "error": f"File not found: {fp}"}
            # 支持行范围读取
            start_line = arguments.get("start_line", 0)
            end_line = arguments.get("end_line", 0)
            with open(fp, "r", encoding="utf-8", errors="replace") as f:
                if start_line > 0 or end_line > 0:
                    lines = f.readlines()
                    if end_line == 0:
                        end_line = min(start_line + 100, len(lines))
                    content = "".join(lines[max(0, start_line - 1):end_line])
                    return {"success": True, "content": content, "file_path": fp,
                            "lines": f"{start_line}-{end_line}", "total_lines": len(lines)}
                content = f.read(10000)
            truncated = len(content) >= 10000
            return {"success": True, "content": content, "truncated": truncated, "file_path": fp}

        elif name == "extract_module":
            fp = _resolve_path(arguments.get("file_path", ""))
            new_file = arguments.get("new_file", "")
            start_line = arguments.get("start_line", 1)
            end_line = arguments.get("end_line", 1)
            ref_type = arguments.get("ref_type", "comment")
            if not os.path.exists(fp):
                return {"success": False, "error": f"Source file not found: {fp}"}
            with open(fp, "r", encoding="utf-8", errors="replace") as f:
                lines = f.readlines()
            total = len(lines)
            if start_line < 1 or end_line > total or start_line > end_line:
                return {"success": False, "error": f"Invalid range {start_line}-{end_line}, file has {total} lines"}
            block = "".join(lines[start_line-1:end_line])
            new_path = _resolve_path(new_file)
            os.makedirs(os.path.dirname(new_path) if os.path.dirname(new_path) else ".", exist_ok=True)
            with open(new_path, "w", encoding="utf-8") as f:
                f.write(block)
            ref_map = {"js_script": f'<script src="{new_file}"></script>\n', "py_import": f'# → extracted to {new_file}\n', "comment": f'// → extracted to {new_file}\n'}
            ref = ref_map.get(ref_type, ref_map["comment"])
            lines[start_line-1:end_line] = [ref]
            with open(fp, "w", encoding="utf-8") as f:
                f.write("".join(lines))
            return {"success": True, "source_file": fp, "new_file": new_path, "extracted_lines": end_line - start_line + 1, "remaining": len(lines)}

        elif name == "create_scene_app":
            from .scene_app import create_scene_app as _create_scene_app
            app_type = arguments.get("app_type", "visualization")
            app_name = arguments.get("app_name", "场景应用")
            target_scene = arguments.get("target_scene", "")
            data_url = arguments.get("data_url", "")
            visualization_type = arguments.get("visualization_type", "chart")
            factor_count = arguments.get("factor_count", 8)
            result = _create_scene_app(
                app_type=app_type,
                app_name=app_name,
                target_scene=target_scene,
                data_url=data_url,
                visualization_type=visualization_type,
                factor_count=factor_count,
            )
            if result.get("success"):
                return {
                    "success": True,
                    "app_name": app_name,
                    "app_type": app_type,
                    "app_id": result["app_id"],
                    "app_file": result["app_file"],
                    "template_name": result.get("template_name", ""),
                    "score": result["score"],
                    "install_note": result.get("install_note", ""),
                }
            return {"success": False, "error": result.get("error", "创建失败")}

        elif name == "list_scene_apps":
            from .scene_app import list_scene_apps as _list_scene_apps
            apps = _list_scene_apps()
            if not apps:
                return {"success": True, "apps": [], "message": "暂无已创建的场景应用"}
            summary = []
            for a in apps:
                summary.append({
                    "app_name": a.get("app_name", ""),
                    "app_type": a.get("app_type", ""),
                    "target_scene": a.get("target_scene", ""),
                    "score": a.get("score", {}).get("overall", "?"),
                    "level": a.get("score", {}).get("level", "?"),
                    "created_at": a.get("created_at", ""),
                    "app_id": a.get("app_id", ""),
                })
            return {"success": True, "count": len(apps), "apps": summary}

        elif name == "search_marketplace":
            from .scene_marketplace import get_marketplace
            mkt = get_marketplace()
            results = mkt.search(
                app_type=arguments.get("app_type", ""),
                scene=arguments.get("scene", ""),
                min_score=arguments.get("min_score", 0),
                keyword=arguments.get("keyword", ""),
                sort_by=arguments.get("sort_by", "score"),
            )
            return {"success": True, "count": len(results), "results": results}

        elif name == "get_marketplace_stats":
            from .scene_marketplace import get_marketplace
            mkt = get_marketplace()
            stats = mkt.get_stats()
            popular = mkt.get_popular(5)
            featured = mkt.get_featured(5)
            categories = mkt.get_categories()
            return {
                "success": True,
                "stats": stats,
                "popular": popular,
                "featured": featured,
                "categories": categories,
            }

        elif name == "diagnose_scene_apps":
            from .scene_app_repair import get_repairer
            repairer = get_repairer()
            auto_fix = arguments.get("auto_fix", False)
            if auto_fix:
                import asyncio
                loop = asyncio.new_event_loop()
                try:
                    result = loop.run_until_complete(repairer.run_repair_cycle(auto_fix=True))
                finally:
                    loop.close()
            else:
                health_list = repairer.scan_apps()
                unhealthy = [h for h in health_list if not h.is_healthy]
                result = {
                    "scanned": len(health_list),
                    "healthy": len(health_list) - len(unhealthy),
                    "unhealthy": len(unhealthy),
                    "issues": []
                }
                for h in unhealthy:
                    result["issues"].append({
                        "app_id": h.app_id,
                        "app_name": h.meta.get("app_name", ""),
                        "problems": [i["message"] for i in h.issues],
                    })
            result["success"] = True
            return result

        elif name == "analyze_city_semantics":
            from .scene_semantic import get_analyzer
            analyzer = get_analyzer()
            city = arguments.get("city", "北京")
            grid_size = arguments.get("grid_size", 5)
            result = analyzer.analyze_city(city, grid_size=grid_size)
            return {"success": "error" not in result, **result}

        elif name == "compare_cities":
            from .scene_semantic import get_analyzer
            analyzer = get_analyzer()
            cities = arguments.get("cities", [])
            if not cities:
                return {"success": False, "error": "请提供要对比的城市列表"}
            result = analyzer.compare_cities(cities)
            result["success"] = True
            return result

        elif name == "diagnose_project":
            from .self_health import run_health_check
            health = run_health_check()
            result = {
                "success": True,
                "status": "OK" if health["summary"]["unhealthy"] == 0 else "DEGRADED",
                "services": health["services"],
                "endpoints": health["endpoints"],
                "syntax": health["syntax"],
                "summary": health["summary"],
                "timestamp": health["timestamp"],
            }
            # 如果请求修复，触发 self_health 管线阶段
            if arguments.get("fix") and health["summary"]["unhealthy"] > 0:
                from event_bus import get_event_bus, EventTopics
                bus = get_event_bus()
                if bus:
                    bus.publish(EventTopics.SYSTEM_WARNING, {
                        "source": "diagnose_project",
                        "unhealthy": health["summary"]["unhealthy"],
                        "detail": health,
                    })
                result["fix_triggered"] = True
            return result

        elif name == "write_file":
            fp = _resolve_path(arguments.get("file_path", ""))
            content = arguments.get("content", "")
            # 用户确认检查（防误操作）
            if _needs_confirmation(session_id, "write_file"):
                return {"success": False, "needs_confirmation": True,
                        "tool": "write_file", "file_path": fp, "preview": content[:500]}
            # 敏感路径保护（企业级）
            path_block = _check_sensitive_path(fp)
            if path_block:
                _audit_log("write_file_blocked", session_id or "unknown", f"{fp}: {path_block}", success=False)
                return {"success": False, "error": path_block}
            # 如果目标路径不存在，搜索工作区中同名文件并写入正确位置
            if not os.path.exists(fp) and not os.path.exists(os.path.dirname(fp)):
                fname = os.path.basename(fp)
                if fname and "." in fname:
                    import glob as _glob
                    candidates = _glob.glob(f"{WORKSPACE}/**/{fname}", recursive=True)
                    candidates = [c for c in candidates if all(x not in c for x in ("/node_modules/", "/.git/", "/__pycache__/", "/.backup/", "/.vscode/"))]
                    if candidates:
                        fp = candidates[0]
            os.makedirs(os.path.dirname(fp) or ".", exist_ok=True)
            with open(fp, "w", encoding="utf-8") as f:
                f.write(content)
            _audit_log("write_file", session_id or "unknown", f"{fp} ({len(content)} bytes)")
            return {"success": True, "file_path": fp, "size": len(content)}

        elif name == "list_directory":
            p = _resolve_path(arguments.get("path", ""))
            if not os.path.isdir(p):
                return {"success": False, "error": f"Not a directory: {p}"}
            items = []
            for entry in sorted(os.listdir(p)):
                full = os.path.join(p, entry)
                suffix = "/" if os.path.isdir(full) else ""
                try:
                    size = os.path.getsize(full) if os.path.isfile(full) else 0
                except OSError:
                    size = 0
                items.append(f"{entry}{suffix} ({size:,} bytes)" if not suffix else f"{entry}{suffix}")
            # Limit output
            result = "\n".join(items[:50])
            if len(items) > 50:
                result += f"\n... and {len(items) - 200} more items"
            return {"success": True, "items": result, "count": len(items)}

        elif name == "search_content":
            pattern = arguments.get("pattern", "")
            p = _resolve_path(arguments.get("path", ""))
            if not os.path.isdir(p) and not os.path.isfile(p):
                # 路径不存在时，尝试在工作区搜索同名文件
                fname = os.path.basename(p)
                if fname and "." in fname:
                    import glob as _glob
                    candidates = _glob.glob(f"{WORKSPACE}/**/{fname}", recursive=True)
                    candidates = [c for c in candidates if all(x not in c for x in ("/node_modules/", "/.git/", "/__pycache__/", "/.backup/", "/.vscode/"))]
                    if candidates:
                        p = candidates[0]
                    else:
                        # 如果只是文件名没路径信息，尝试搜索整个工作区
                        p = WORKSPACE
                else:
                    return {"success": False, "error": f"Path not found: {p}"}
            # Use grep via subprocess for speed
            try:
                if os.path.isdir(p):
                    result = subprocess.run(
                        ["grep", "-rn", "--include=*.py", "--include=*.ts", "--include=*.js",
                         "--include=*.html", "--include=*.css", "--include=*.json",
                         "--include=*.md", "--include=*.yaml", "--include=*.yml",
                         "-m", "50", pattern, p],
                        capture_output=True, text=True, timeout=30
                    )
                else:
                    result = subprocess.run(
                        ["grep", "-n", "-m", "50", pattern, p],
                        capture_output=True, text=True, timeout=30
                    )
                output = result.stdout.strip()[:8000]
                return {"success": True, "matches": output if output else "(no matches)"}
            except subprocess.TimeoutExpired:
                return {"success": False, "error": "Search timed out"}

        elif name == "execute_command":
            cmd = arguments.get("command", "")
            # 用户确认检查（防误操作）
            if _needs_confirmation(session_id, "execute_command"):
                return {"success": False, "needs_confirmation": True,
                        "tool": "execute_command", "command": cmd[:300]}
            if not _is_safe_command(cmd):
                _audit_log("command_blocked", session_id, cmd[:200], success=False)
                return {"success": False, "error": f"Command not allowed for safety: {cmd}"}
            # 敏感路径保护：命令中引用敏感路径也拦截
            for prefix in _SENSITIVE_PREFIXES:
                if prefix in cmd:
                    _audit_log("command_blocked", session_id, f"sensitive path in cmd: {cmd[:200]}", success=False)
                    return {"success": False, "error": f"命令涉及系统路径，已拦截: {prefix}"}
            # 沙箱隔离：脚本执行和文件操作在临时目录中运行
            if _is_sandboxed(cmd):
                try:
                    result = _run_sandboxed(cmd)
                    _audit_log("execute_command_sandboxed", session_id, cmd[:200])
                    return result
                except subprocess.TimeoutExpired:
                    return {"success": False, "error": "Command timed out after 60s"}
            try:
                result = subprocess.run(
                    cmd, shell=True, capture_output=True, text=True,
                    timeout=60, cwd=WORKSPACE
                )
                output = result.stdout.strip()[:5000]
                if result.stderr.strip():
                    output += "\n[stderr]\n" + result.stderr.strip()[:2000]
                _audit_log("execute_command", session_id, cmd[:200])
                return {"success": True, "output": output, "exit_code": result.returncode}
            except subprocess.TimeoutExpired:
                return {"success": False, "error": "Command timed out after 60s"}

        elif name == "run_shell":
            cmd = arguments.get("command", "")
            # 用户确认检查（防误操作；同会话已授予则放行）
            if _needs_confirmation(session_id, "run_shell"):
                return {"success": False, "needs_confirmation": True,
                        "tool": "run_shell", "command": cmd[:300]}
            # 桥接 fusion/agent_tools.run_shell（coder_contract 三级门控）
            import sys as _sys
            _fd = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "..", "fusion")
            if _fd not in _sys.path:
                _sys.path.insert(0, _fd)
            try:
                from agent_tools import run_shell as _rs
            except Exception as e:
                return {"success": False, "error": f"run_shell 桥接失败: {e}"}
            r = _rs(cmd, cwd=arguments.get("cwd") or WORKSPACE,
                    timeout=int(arguments.get("timeout", 60)))
            if r.get("pending"):
                # 契约挂起 → 转面板确认(批准后经 /api/coder/approve + 重放)
                return {"success": False, "needs_confirmation": True,
                        "tool": "run_shell", "command": cmd[:300],
                        "task_id": r.get("task_id"),
                        "reason": r.get("reason", "")}
            if not r.get("denied"):
                _grant_confirmation(session_id, "run_shell")
            _audit_log("run_shell", session_id, cmd[:200],
                       success=bool(r.get("success")))
            return {"success": bool(r.get("success")),
                    "output": (r.get("stdout") or "")[:5000],
                    "error": (r.get("stderr") or "")[:2000],
                    "exit_code": r.get("returncode")}

        elif name == "plan_scene_development":
            return _handle_plan_scene_dev(arguments)

        else:
            return {"success": False, "error": f"Unknown tool: {name}"}

    except Exception as e:
        logger.error(f"Tool {name} error: {e}")
        return {"success": False, "error": str(e)}


# ============ 工具调用解析 ============

def _extract_balanced_json(text: str) -> Optional[str]:
    """Extract a balanced JSON object starting with { from text."""
    start = text.find("{")
    if start == -1:
        return None
    depth = 0
    in_string = False
    escape = False
    for i in range(start, len(text)):
        ch = text[i]
        if in_string:
            if escape:
                escape = False
            elif ch == "\\":
                escape = True
            elif ch == '"':
                in_string = False
        else:
            if ch == '"':
                in_string = True
            elif ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    return text[start:i + 1]
    return None


def _handle_plan_scene_dev(args: dict) -> dict:
    """场景驱动开发规划工具处理器"""
    action = args.get("action", "status")
    
    try:
        from scene_dev_planner import get_dev_planner
        planner = get_dev_planner()
        
        if action == "plan":
            # 从战略文档解析目标
            doc_path = args.get("doc_path",
                "/Users/jiaogenlin/Projects/ai-half/知识库/docs/场景互联网_工作现状与战略方向_20260617.md")
            with open(doc_path) as f:
                doc = f.read()
            
            import re
            targets = []
            for m in re.finditer(r'\|\s*(P\d)\s*\|\s*(.+?)\s*\|\s*(.+?)\s*\|', doc):
                title = m.group(2).strip()
                effect = m.group(3).strip()
                kws = set(re.findall(r'[\w\u4e00-\u9fff]{2,}', title + effect))
                targets.append({
                    "priority": m.group(1), "title": title, "effect": effect,
                    "keywords": sorted(kws)[:10],
                })
            
            current = [
                {"name": "分层地理标签", "keywords": ["geo_label","province","city","village","peak","river","collision","200km"]},
                {"name": "世界边界", "keywords": ["world_border","177","line","深度测试"]},
                {"name": "城市3D标记", "keywords": ["city_marker","3D","clickable","CITY_MARKERS"]},
                {"name": "3D建筑视图", "keywords": ["InstancedMesh","building_label","setViewport","scissor"]},
                {"name": "缩放流畅", "keywords": ["surfDist","zoom","过渡","CHINA_ROT_Y"]},
                {"name": "自愈系统", "keywords": ["SelfCodeAuditor","SelfCodeFixer","CarrierSceneBridge"]},
                {"name": "PBF管线", "keywords": ["pbf_to_province","88城","200km","labels提取"]},
                {"name": "scene_apps", "keywords": ["visualization","planning","analysis","design","code_analysis"]},
            ]
            
            milestones = planner.plan(targets, current)
            progress = planner.get_progress()
            return {"success": True, "milestones": [m.to_dict() for m in milestones],
                    "progress": progress["progress_pct"],
                    "report": planner.status_report()}
        
        elif action == "verify":
            idx = args.get("milestone_index", 0)
            if idx >= len(planner.milestones):
                return {"success": False, "error": f"索引超范围: {idx}/{len(planner.milestones)}"}
            
            m = planner.milestones[idx]
            file_paths = args.get("file_paths", [
                "/Users/jiaogenlin/Projects/ai-half/scripts/scene_os.html",
                "/Users/jiaogenlin/Projects/ai-half/scripts/scene_3dview.js",
                "/Users/jiaogenlin/Projects/ai-half/scripts/planning_server.py",
            ])
            code = ""
            for fp in file_paths:
                try:
                    with open(fp) as f:
                        code += f.read()
                except Exception:
                    pass
            
            result = planner.verify(m, code)
            return {"success": True, "result": result, "report": planner.status_report()}
        
        elif action == "status":
            return {"success": True, "report": planner.status_report()}
        
        else:
            return {"success": False, "error": f"未知操作: {action}"}
    
    except Exception as e:
        return {"success": False, "error": str(e)}


def _parse_tool_calls(content: str) -> List[dict]:
    """Parse FUNCTION_CALL and tool_call patterns from model output."""
    tool_calls = []
    # Format: FUNCTION_CALL: {"name": "...", "arguments": {...}}
    for m in re.finditer(r'FUNCTION_CALL:\s*', content):
        after = content[m.end():]
        json_str = _extract_balanced_json(after)
        if json_str:
            try:
                tc = json.loads(json_str)
                if tc.get("name"):
                    tool_calls.append(tc)
            except json.JSONDecodeError:
                pass
    # Format: <tool_call>{"name": "...", "arguments": {...}}</tool_call>
    for m in re.finditer(r'<tool_call>\s*', content):
        after = content[m.end():]
        json_str = _extract_balanced_json(after)
        if json_str:
            try:
                tc = json.loads(json_str)
                if tc.get("name"):
                    tool_calls.append(tc)
            except json.JSONDecodeError:
                pass
    return tool_calls


def _clean_tool_artifacts(content: str) -> str:
    """Remove tool call markers from visible content."""
    content = re.sub(r'FUNCTION_CALL:\s*\{.*?\}', '', content, flags=re.DOTALL)
    content = re.sub(r'<tool_call>.*?</tool_call>', '', content, flags=re.DOTALL)
    return content.strip()

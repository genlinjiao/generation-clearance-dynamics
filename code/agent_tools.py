"""
智能体工具集 (Agent Tools)

为 AGI 程序开发智能体提供文件操作、Git 操作、代码分析等工具。
每个工具是独立的函数，可以被 TaskExecutor 调用。

工具类型：
1. 文件工具：read/write/search/replace
2. Git 工具：commit/diff/log/status
3. 代码分析工具：AST 解析/复杂度/依赖
4. 测试工具：运行测试/解析结果
"""

import ast
import logging
import os
import re
import subprocess
import time
from typing import Dict, List, Optional, Any, Tuple

logger = logging.getLogger(__name__)

# ── AgentOS 行为契约网关(思想站点方向④: 结构化信任) ──
# 写类/危险工具开头调 _coder_gate(...)——白名单内放行+审计,
# 禁区拒绝, 误清空/破坏性操作挂起待批; 加载失败时自动旁路(不阻塞工具)。
try:
    import sys as _sys
    _scene_code_dir = os.path.abspath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "scene_code"))
    if _scene_code_dir not in _sys.path:
        _sys.path.insert(0, _scene_code_dir)
    from coder_contract import gate as _coder_gate
except Exception:
    _coder_gate = None


def _gate_check(tool: str, params: dict) -> Optional[Dict]:
    """契约网关: 返回 None=放行; Dict=拦截(直接作为工具返回)。"""
    if _coder_gate is None:
        return None
    try:
        g = _coder_gate(tool, params)
        if g.get("allowed"):
            return None
        return {"success": False, "error": g.get("reason", "契约拦截"),
                "gate": True, "denied": g.get("denied", False),
                "pending": g.get("pending", False),
                "task_id": g.get("task_id")}
    except Exception as e:
        logger.warning(f"[CoderGate] 网关异常旁路: {type(e).__name__}: {e}")
        return None


# ====================================================================
# 文件工具
# ====================================================================

def read_file(file_path: str, max_size: int = 500 * 1024) -> Dict:
    """读取文件内容

    Args:
        file_path: 文件路径
        max_size: 最大读取字节数（默认 100KB）

    Returns:
        {success, content, error, size}
    """
    try:
        if not os.path.exists(file_path):
            return {"success": False, "content": "", "error": f"文件不存在: {file_path}"}

        size = os.path.getsize(file_path)
        if size > max_size:
            return {
                "success": False, "content": "",
                "error": f"文件过大: {size} > {max_size} bytes",
                "size": size,
            }

        with open(file_path, "r", encoding="utf-8", errors="replace") as f:
            content = f.read()

        return {"success": True, "content": content, "size": size}
    except Exception as e:
        return {"success": False, "content": "", "error": str(e)}


def write_file(file_path: str, content: str) -> Dict:
    _g = _gate_check("write_file", {"file_path": file_path, "content": content})
    if _g is not None:
        return _g
    """写入文件

    Args:
        file_path: 文件路径
        content: 文件内容

    Returns:
        {success, error}
    """
    try:
        os.makedirs(os.path.dirname(os.path.abspath(file_path)), exist_ok=True)
        with open(file_path, "w", encoding="utf-8") as f:
            f.write(content)
        return {"success": True}
    except Exception as e:
        return {"success": False, "error": str(e)}


def search_in_files(root_dir: str, pattern: str, include: str = "*.py") -> List[Dict]:
    """在文件中搜索文本

    Args:
        root_dir: 搜索根目录
        pattern: 搜索模式（正则）
        include: 文件匹配模式

    Returns:
        匹配结果列表
    """
    results = []
    try:
        import fnmatch
        for dirpath, _, filenames in os.walk(root_dir):
            for fname in filenames:
                if not fnmatch.fnmatch(fname, include):
                    continue
                fpath = os.path.join(dirpath, fname)
                try:
                    with open(fpath, "r", encoding="utf-8", errors="replace") as f:
                        for i, line in enumerate(f, 1):
                            if re.search(pattern, line, re.IGNORECASE):
                                results.append({
                                    "file": fpath,
                                    "line": i,
                                    "content": line.strip()[:200],
                                })
                except Exception:
                    pass
        return results[:50]  # 最多返回 50 条
    except Exception as e:
        logger.warning(f"[Tools] 文件搜索失败: {e}")
        return results


def file_replace(file_path: str, old_text: str, new_text: str) -> Dict:
    _g = _gate_check("file_replace", {"file_path": file_path, "old_text": old_text})
    if _g is not None:
        return _g
    """替换文件中的文本

    Args:
        file_path: 文件路径
        old_text: 要替换的旧文本
        new_text: 新文本

    Returns:
        {success, replacements, error}
    """
    try:
        if not os.path.exists(file_path):
            return {"success": False, "error": f"文件不存在: {file_path}"}

        with open(file_path, "r", encoding="utf-8", errors="replace") as f:
            content = f.read()

        count = content.count(old_text)
        if count == 0:
            return {"success": False, "error": f"未找到匹配文本", "replacements": 0}

        content = content.replace(old_text, new_text)

        with open(file_path, "w", encoding="utf-8") as f:
            f.write(content)

        return {"success": True, "replacements": count}
    except Exception as e:
        return {"success": False, "error": str(e), "replacements": 0}


def list_directory(dir_path: str, pattern: str = "*") -> Dict:
    """列出目录内容

    Args:
        dir_path: 目录路径
        pattern: 匹配模式（glob）

    Returns:
        {success, files, dirs, error}
    """
    try:
        import glob as _glob
        if not os.path.exists(dir_path):
            return {"success": False, "error": f"目录不存在: {dir_path}"}

        full_pattern = os.path.join(dir_path, pattern)
        items = _glob.glob(full_pattern)
        files = []
        dirs = []
        for item in items:
            if os.path.isfile(item):
                files.append(os.path.basename(item))
            elif os.path.isdir(item):
                dirs.append(os.path.basename(item))

        return {"success": True, "files": sorted(files), "dirs": sorted(dirs)}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ====================================================================
# Git 工具
# ====================================================================

def git_run(args: List[str], cwd: Optional[str] = None) -> Dict:
    _g = _gate_check("git_run", {"args": args, "cwd": cwd})
    if _g is not None:
        return _g
    """执行 Git 命令

    Args:
        args: Git 参数列表
        cwd: 工作目录

    Returns:
        {success, stdout, stderr, returncode}
    """
    try:
        result = subprocess.run(
            ["git"] + args,
            capture_output=True,
            text=True,
            cwd=cwd or os.getcwd(),
            timeout=30,
        )
        return {
            "success": result.returncode == 0,
            "stdout": result.stdout.strip(),
            "stderr": result.stderr.strip(),
            "returncode": result.returncode,
        }
    except subprocess.TimeoutExpired:
        return {"success": False, "stdout": "", "stderr": "超时", "returncode": -1}
    except Exception as e:
        return {"success": False, "stdout": "", "stderr": str(e), "returncode": -1}


def git_status(cwd: Optional[str] = None) -> Dict:
    """获取 Git 状态"""
    return git_run(["status", "--porcelain"], cwd)


def git_diff(cwd: Optional[str] = None, staged: bool = False) -> Dict:
    """获取 Git 差异"""
    args = ["diff"]
    if staged:
        args.append("--staged")
    return git_run(args, cwd)


def git_log(cwd: Optional[str] = None, count: int = 10) -> Dict:
    """获取 Git 提交日志"""
    return git_run(
        ["log", f"--max-count={count}", "--oneline", "--decorate"],
        cwd,
    )


def git_commit(message: str, cwd: Optional[str] = None) -> Dict:
    """提交 Git 变更"""
    result = git_run(["commit", "-m", message], cwd)
    return result


def git_add(files: Optional[List[str]] = None, cwd: Optional[str] = None) -> Dict:
    """添加文件到 Git 暂存区

    Args:
        files: 文件列表，None 表示添加所有变更
        cwd: 工作目录

    Returns:
        {success, stdout, stderr}
    """
    args = ["add"]
    if files:
        args.extend(files)
    else:
        args.append(".")
    return git_run(args, cwd)


def git_push(remote: str = "origin", branch: str = "main",
             cwd: Optional[str] = None) -> Dict:
    """推送 Git 变更到远程"""
    return git_run(["push", remote, branch], cwd)


def git_branch(cwd: Optional[str] = None, all: bool = False) -> Dict:
    """列出 Git 分支

    Args:
        cwd: 工作目录
        all: 是否显示所有分支（包括远程）

    Returns:
        {success, stdout, branches, current, stderr}
    """
    args = ["branch"]
    if all:
        args.append("-a")
    result = git_run(args, cwd)
    if result["success"]:
        branches = []
        current = ""
        for line in result["stdout"].split("\n"):
            line = line.strip()
            if line.startswith("* "):
                current = line[2:]
                branches.append(current)
            elif line:
                branches.append(line)
        result["branches"] = branches
        result["current"] = current
    return result


def git_checkout(branch: str, cwd: Optional[str] = None,
                 create: bool = False) -> Dict:
    """切换 Git 分支

    Args:
        branch: 分支名称
        cwd: 工作目录
        create: 是否创建新分支

    Returns:
        {success, stdout, stderr}
    """
    args = ["checkout"]
    if create:
        args.extend(["-b", branch])
    else:
        args.append(branch)
    return git_run(args, cwd)


def run_shell(command: str, cwd: Optional[str] = None,
              timeout: int = 60, confirmed: bool = False) -> Dict:
    """执行 shell 命令(bash -c, 三级门控)

    门控(coder_contract):
      结构性禁止(sudo/破坏性/管道执行) → 拒绝, 不可批准
      只读白名单(ls/cat/grep/git status 等) → 自动放行
      其余(python3/pip/curl 等) → 挂起待人工批准;
      批准后带 confirmed=True 重放(结构性禁止仍拒绝)

    Args:
        command: shell 命令
        cwd: 工作目录
        timeout: 超时秒数
        confirmed: 人工批准后重放

    Returns:
        {success, stdout, stderr, returncode, command}
    """
    _g = _gate_check("run_shell", {"command": command, "cwd": cwd,
                                   "confirmed": confirmed})
    if _g is not None:
        return _g
    try:
        result = subprocess.run(
            ["bash", "-c", command],
            capture_output=True,
            text=True,
            cwd=cwd or os.getcwd(),
            timeout=timeout,
        )
        return {
            "success": result.returncode == 0,
            "stdout": (result.stdout or "")[:50000],
            "stderr": (result.stderr or "")[:20000],
            "returncode": result.returncode,
            "command": command,
        }
    except subprocess.TimeoutExpired:
        return {"success": False, "stdout": "",
                "stderr": f"超时({timeout}s)", "returncode": -1,
                "command": command}
    except Exception as e:
        return {"success": False, "stdout": "",
                "stderr": f"{type(e).__name__}: {e}", "returncode": -1,
                "command": command}


def git_merge(branch: str, cwd: Optional[str] = None) -> Dict:
    """合并 Git 分支到当前分支

    Args:
        branch: 要合并的分支名称
        cwd: 工作目录

    Returns:
        {success, stdout, stderr}
    """
    return git_run(["merge", branch], cwd)


def git_clone(url: str, target_dir: Optional[str] = None,
              cwd: Optional[str] = None) -> Dict:
    """克隆 Git 仓库

    Args:
        url: 仓库 URL
        target_dir: 目标目录（可选）
        cwd: 工作目录

    Returns:
        {success, stdout, stderr}
    """
    args = ["clone", url]
    if target_dir:
        args.append(target_dir)
    return git_run(args, cwd)


# ====================================================================
# 代码分析工具
# ====================================================================

def analyze_python_ast(file_path: str) -> Dict:
    """分析 Python 文件的 AST

    Args:
        file_path: Python 文件路径

    Returns:
        {success, functions, classes, imports, complexity, error}
    """
    try:
        with open(file_path, "r", encoding="utf-8", errors="replace") as f:
            source = f.read()

        tree = ast.parse(source)

        functions = []
        classes = []
        imports = []

        for node in ast.walk(tree):
            if isinstance(node, ast.FunctionDef):
                func_info = {
                    "name": node.name,
                    "lineno": node.lineno,
                    "end_lineno": node.end_lineno,
                    "args": [arg.arg for arg in node.args.args],
                    "decorators": [d.id if isinstance(d, ast.Name) else "" for d in node.decorator_list],
                    "docstring": ast.get_docstring(node) or "",
                }
                # 圈复杂度估算
                complexity = 1
                for child in ast.walk(node):
                    if isinstance(child, (ast.If, ast.While, ast.For, ast.ExceptHandler,
                                          ast.AsyncFor, ast.AsyncWith)):
                        complexity += 1
                    elif isinstance(child, (ast.And, ast.Or, ast.Not)):
                        complexity += 0.5
                func_info["complexity"] = complexity
                functions.append(func_info)

            elif isinstance(node, ast.ClassDef):
                methods = []
                for item in node.body:
                    if isinstance(item, ast.FunctionDef):
                        methods.append(item.name)
                classes.append({
                    "name": node.name,
                    "lineno": node.lineno,
                    "methods": methods,
                    "bases": [b.id if isinstance(b, ast.Name) else "" for b in node.bases],
                    "docstring": ast.get_docstring(node) or "",
                })

            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                for alias in node.names:
                    imports.append(alias.name)

        return {
            "success": True,
            "functions": functions,
            "classes": classes,
            "imports": list(set(imports)),
            "total_lines": len(source.splitlines()),
            "file_size": len(source),
        }
    except SyntaxError as e:
        return {"success": False, "error": f"语法错误: {e}"}
    except Exception as e:
        return {"success": False, "error": str(e)}


def count_lines_of_code(file_path: str) -> Dict:
    """统计代码行数

    Returns:
        {total, code, comments, blank}
    """
    try:
        with open(file_path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()

        total = len(lines)
        code = 0
        comments = 0
        blank = 0

        for line in lines:
            stripped = line.strip()
            if not stripped:
                blank += 1
            elif stripped.startswith("#"):
                comments += 1
            else:
                code += 1

        return {"success": True, "total": total, "code": code, "comments": comments, "blank": blank}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ====================================================================
# 测试工具
# ====================================================================

def run_python_test(test_path: str, timeout: int = 60) -> Dict:
    """运行 Python 测试

    Args:
        test_path: 测试文件路径或测试表达式
        timeout: 超时秒数

    Returns:
        {success, passed, failed, output, duration}
    """
    start = time.time()
    try:
        result = subprocess.run(
            ["python3", "-m", "pytest", test_path, "-v", "--tb=short"],
            capture_output=True,
            text=True,
            timeout=timeout,
        )

        duration = time.time() - start
        output = result.stdout + "\n" + result.stderr

        # 解析测试结果
        passed = len(re.findall(r'PASSED|\.\.\.\.\.\.', result.stdout))
        failed = len(re.findall(r'FAILED', result.stdout))

        return {
            "success": result.returncode == 0,
            "passed": passed,
            "failed": failed,
            "output": output[:2000],
            "duration": round(duration, 2),
        }
    except subprocess.TimeoutExpired:
        return {
            "success": False, "passed": 0, "failed": 0,
            "output": "测试超时", "duration": timeout,
        }
    except Exception as e:
        return {
            "success": False, "passed": 0, "failed": 0,
            "output": str(e), "duration": round(time.time() - start, 2),
        }


# ====================================================================
# 工具注册表
# ====================================================================

_tool_registry: Dict[str, Dict] = {}


def register_tool(name: str, func: callable, description: str):
    """注册工具"""
    _tool_registry[name] = {
        "func": func,
        "description": description,
    }


def get_tool(name: str) -> Optional[callable]:
    """获取工具函数"""
    tool = _tool_registry.get(name)
    return tool["func"] if tool else None


def list_tools() -> List[Dict]:
    """列出所有已注册工具"""
    return [
        {"name": name, "description": info["description"]}
        for name, info in _tool_registry.items()
    ]


def init_tools():
    """初始化所有工具"""
    register_tool("read_file", read_file, "读取文件内容")
    register_tool("write_file", write_file, "写入文件内容")
    register_tool("file_replace", file_replace, "替换文件中的文本")
    register_tool("search_in_files", search_in_files, "在文件中搜索文本")
    register_tool("list_directory", list_directory, "列出目录内容")
    register_tool("git_status", git_status, "获取 Git 状态")
    register_tool("git_diff", git_diff, "获取 Git 差异")
    register_tool("git_log", git_log, "获取 Git 提交日志")
    register_tool("git_add", git_add, "添加文件到 Git 暂存区")
    register_tool("git_commit", git_commit, "提交 Git 变更")
    register_tool("git_push", git_push, "推送 Git 变更到远程")
    register_tool("git_branch", git_branch, "列出 Git 分支")
    register_tool("git_checkout", git_checkout, "切换 Git 分支")
    register_tool("git_merge", git_merge, "合并 Git 分支")
    register_tool("git_clone", git_clone, "克隆 Git 仓库")
    register_tool("analyze_python_ast", analyze_python_ast, "分析 Python AST")
    register_tool("count_lines_of_code", count_lines_of_code, "统计代码行数")
    register_tool("run_python_test", run_python_test, "运行 Python 测试")
    logger.info(f"[Tools] 已注册 {len(_tool_registry)} 个工具")

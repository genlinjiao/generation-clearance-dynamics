"""统一执行内核 — Plan → Execute → Reflect 循环 + LLM 调用 + 工具执行

SceneCodeKernel 拥有完整的执行引擎：
  1. LLM API 调用 + 指数退避重试
  2. 完整工具执行循环（调用 LLM → 解析工具 → 执行 → 检测循环 → 反思）
  3. 提供商降级（云端不可用 → 本地）
  4. E4B 质量检查 + 云端升级
  5. 3 层循环检测（总次数 / 交替 / 同工具连续）
  6. 工具结果截断 + 上下文管理
  7. 统一入口：async run_loop()
"""

import json
import os
import threading
import aiohttp
import asyncio
import logging
from typing import Optional, List, Dict, Any

logger = logging.getLogger(__name__)

from services.scene_code.tools import execute_tool, _parse_tool_calls
from services.scene_code.routing import (
    _evaluate_e4b_quality, E4B_FALLBACK_PROVIDER,
    MODEL_PROVIDERS, DEFAULT_PROVIDER
)
from services.scene_code.prompts import build_tools_for_permission

MAX_TOOL_RESULT_CHARS = 1500  # 单个工具结果最大字符数
MAX_TOTAL_TOOL_CALLS = 10     # 总工具调用上限

# ═══ LLM token 用量监控（累计到 json, 供降费验证/每日费用对比） ═══
_LLM_USAGE_PATH = "/tmp/llm_usage.json"
_USAGE_LOCK = threading.Lock()


# ===========================================================================
# LLMGate — 并发限流 + 熔断器 (治理/可靠性深化)
#   - 限制同时进行的 LLM 调用数(max_concurrent), 防后台 loop 并发打挂后端;
#   - 熔断: 连续 failure_threshold 次失败(超时/限流/5xx) → 打开熔断, 冷却期快速失败,
#           冷却后半开探活(放行少量), 成功→关闭。
#   - 模块级单例, run_simple_task 使用; 轻量, 不引入额外依赖。
# ===========================================================================
class LLMGate:
    def __init__(self, max_concurrent: int = 4, failure_threshold: int = 5,
                 cooldown: float = 30.0) -> None:
        self.max_concurrent = max_concurrent
        self.failure_threshold = failure_threshold
        self.cooldown = cooldown
        self._sem = None  # lazy asyncio.Semaphore (需在 loop 内创建)
        self.failures = 0
        self.open = False
        self.cooldown_until = 0.0
        self._lock = threading.Lock()

    async def acquire(self) -> bool:
        """获取许可; 熔断开时快速失败返回 False。成功获取返回 True。"""
        now = getattr(asyncio, "get_running_loop", lambda: None)() and __import__("time").time()
        if self.open:
            if now < self.cooldown_until:
                return False
            # 冷却期到 → 半开, 放行探活
            self._set_open(False)
            self.failures = 0
        if self._sem is None:
            self._sem = asyncio.Semaphore(self.max_concurrent)
        await self._sem.acquire()
        return True

    def release(self) -> None:
        if self._sem is not None:
            try:
                self._sem.release()
            except Exception:
                pass

    def record_success(self) -> None:
        self._set_open(False)
        self.failures = 0

    def record_failure(self) -> None:
        with self._lock:
            self.failures += 1
            if self.failures >= self.failure_threshold:
                self.open = True
                self.cooldown_until = __import__("time").time() + self.cooldown
                self.failures = 0

    def _set_open(self, v: bool) -> None:
        with self._lock:
            self.open = v

    @property
    def state(self) -> dict:
        return {"open": self.open, "failures": self.failures,
                "max_concurrent": self.max_concurrent,
                "cooldown_until": round(self.cooldown_until, 1)}


# 模块级单例 (kernel 内共享)
_llm_gate = LLMGate()


def get_llm_gate() -> LLMGate:
    """获取 LLM 限流/熔断 gate (供 run_simple_task / 外部观测)。"""
    return _llm_gate


def _record_usage(provider: dict, data: dict) -> None:
    """累计一次 LLM 调用的 token 用量(按模型聚合), 写回 json。"""
    if not data or not isinstance(data, dict):
        return
    usage = data.get("usage")
    if not usage:
        return
    try:
        with _USAGE_LOCK:
            cur = {}
            if os.path.exists(_LLM_USAGE_PATH):
                try:
                    with open(_LLM_USAGE_PATH, encoding="utf-8") as f:
                        cur = json.load(f)
                except Exception:
                    cur = {}
            key = provider.get("model", "unknown")
            slot = cur.setdefault(key, {
                "provider": provider.get("provider", "unknown"),
                "calls": 0, "prompt_tokens": 0,
                "completion_tokens": 0, "total_tokens": 0,
            })
            slot["calls"] += 1
            slot["prompt_tokens"] += int(usage.get("prompt_tokens", 0) or 0)
            slot["completion_tokens"] += int(usage.get("completion_tokens", 0) or 0)
            slot["total_tokens"] += int(usage.get("total_tokens", 0) or 0)
            tmp = _LLM_USAGE_PATH + ".tmp"
            with open(tmp, "w", encoding="utf-8") as f:
                json.dump(cur, f, ensure_ascii=False, indent=1)
            os.replace(tmp, _LLM_USAGE_PATH)
    except Exception:
        pass

# Auto-Compact 常量（对标 Claude Code autoCompact + circuit breaker）
AUTOCOMPACT_THRESHOLD_TOKENS = 4000   # 超过此值触发压缩
MAX_CONSECUTIVE_COMPACT_FAILURES = 3  # 连续失败上限


def _count_tokens_simple(text: str) -> int:
    """快速 token 估算（kernel 内部用）"""
    if not text:
        return 0
    cn = sum(1 for c in text if '\u4e00' <= c <= '\u9fff')
    en = len(''.join(c for c in text if not ('\u4e00' <= c <= '\u9fff')).split())
    return int(cn * 0.6 + en * 1.3)


class SceneCodeKernel:
    """
    Plan → Execute → Reflect 循环状态机

    每轮工具调用自动注入结构化思维引导：
    - PLAN: 行动前规划，1-2 步目标
    - EXEC: 工具执行
    - REFLECT: 结果反思，决定下一步
    
    通过 run_loop() 提供统一执行入口，拥有完整的 LLM 调用、
    工具执行、循环检测、提供商降级和质量升级逻辑。
    """

    PHASES = ("plan", "exec", "reflect", "done")

    def __init__(self, max_rounds: int = 8):
        self.phase = "plan"
        self.round = 0
        self.max_rounds = max_rounds
        self.plan_count = 0
        self.reflection_count = 0
        self.tool_total = 0
        self._last_tool = None       # 上一轮使用的工具名
        self._tool_history = []      # 完整工具调用历史（用于循环检测）
        self._compact_count = 0      # 压缩次数
        self._compact_failures = 0   # 连续压缩失败次数（circuit breaker）
        self._file_history = set()   # compact 后重建：已操作的文件列表
        self._last_topic = ""        # compact 后重建：最近话题

    @property
    def phase_summary(self) -> str:
        """当前状态摘要"""
        return f"阶段:{self.phase} 轮次:{self.round}/{self.max_rounds} 计划:{self.plan_count} 反思:{self.reflection_count} 工具:{self.tool_total}"

    # ============ Plan / Reflect 引导注入 ============

    @staticmethod
    def get_mode_guidance(conv_mode: str) -> str:
        """按对话模式返回注入式引导（simple_chat 依赖的公开接口）。

        用于在首轮向消息流追加一段模式引导，帮助模型在该模式下恰当行事。
        """
        _mode_map = {
            "task": "你是一名执行代码/工程任务的智能体。请逐步分析、适当调用工具（读文件/搜索/修改），输出可执行的结果。",
            "plan": "处于规划模式：请先阅读相关文档/代码理解约束，再给出分步骤实施方案，最后小结。",
            "align": "处于理论对齐模式：请将问题与背景理论对齐，说明依据并给出修正建议。",
            "consensus": "处于共识综合模式：请综合各方观点，收敛出一致结论并标注分歧点。",
            "review": "处于代码审查模式：请检查代码质量、隐患与边界，输出审查意见。",
            "diagnose": "处于诊断模式：请定位问题根因，给出修复方案。",
            "theory": "处于理论模式：请用简洁中文解释技术概念与原理。",
            "chat": "处于闲聊模式：请简洁、友好地回答。",
            "exploratory": "处于探索式开发模式：请先提出假设，再设计并执行验证，最后收敛结论。",
        }
        return _mode_map.get(conv_mode, "请按要求分析，并用简洁中文给出可执行的结果。")

    @staticmethod
    def classify_conversation_mode(user_message: str) -> str:
        """基于关键词的对话模式分类器（intent_scene 回退分支依赖）。

        返回 intent_type（chat/task/plan/review/diagnose/consensus/align/theory/exploratory）。
        """
        m = (user_message or "").lower()
        _rules = [
            ("task", ["执行", "修改", "新增", "实现", "优化", "重构", "修复", "创建", "写代码", "implement", "fix", "refactor", "develop", "生成"]),
            ("plan", ["规划", "方案", "计划", "步骤", "怎么做", "plan", "下一步"]),
            ("review", ["审查", "评审", "检查代码", "review", "code review", "有没有问题"]),
            ("diagnose", ["诊断", "排查", "报错", "出错", "bug", "为什么", "诊断", "原因"]),
            ("consensus", ["共识", "综合", "收敛", "一致", "consensus"]),
            ("align", ["对齐", "align", "依据", "理论依据"]),
            ("theory", ["解释", "原理", "概念", "是什么", "why", "theory"]),
            ("exploratory", ["探索", "假设", "验证", "实验", "试验", "exploratory"]),
        ]
        for mode, kws in _rules:
            if any(k in m for k in kws):
                return mode
        return "chat"

    def inject_plan_guidance(self) -> dict:
        """向消息流注入计划引导"""
        self.phase = "plan"
        self.plan_count += 1
        guide = "[PLAN] 思考下一步：你已完成什么？还需要什么信息？计划 1-2 个操作。"
        if self.reflection_count > 0 and self._last_tool:
            guide += f"（上一轮使用了 {self._last_tool}）"
        return {"role": "user", "content": guide}

    def inject_reflect_guidance(self, tool_summary: str) -> dict:
        """向消息流注入反思引导"""
        self.phase = "reflect"
        self.reflection_count += 1
        return {"role": "user", "content":
            f"[REFLECT] 工具结果摘要:\n{tool_summary}\n\n反思：学到了什么？任务是否完成？下一步是什么？"}

    def advance(self, tool_names: list = None) -> bool:
        """
        推进到下一轮。返回 False 表示已达上限。
        """
        self.round += 1
        if tool_names:
            self.tool_total += len(tool_names)
            self._last_tool = tool_names[0] if tool_names else None
        if self.round >= self.max_rounds:
            self.phase = "done"
            return False
        self.phase = "plan"
        return True

    # ============ Auto-Compact（对标 Claude Code autoCompact + circuit breaker） ============

    def _auto_compact(self, messages: list) -> bool:
        """
        自动上下文压缩 + 状态补偿重灌（对标 Claude Code compact + re-injection）。

        压缩步骤：
        1. 提取状态（文件引用、话题关键词）
        2. 压缩旧消息为摘要
        3. 重灌状态（文件列表、话题、工具声明）
        
        Circuit breaker：连续失败 >= MAX_CONSECUTIVE_COMPACT_FAILURES 时停止尝试。
        """
        # Circuit breaker：连续失败过多次 → 放弃压缩
        if self._compact_failures >= MAX_CONSECUTIVE_COMPACT_FAILURES:
            logger.warning(f"[Compact] Circuit breaker 已触发 ({self._compact_failures}次失败)，跳过压缩")
            return False

        # 计算当前 token 消耗
        total_tokens = sum(_count_tokens_simple(m.get("content", "") or "") for m in messages)
        if total_tokens < AUTOCOMPACT_THRESHOLD_TOKENS:
            return False  # 未达阈值

        try:
            # ---- 阶段 1: 提取状态（对标 Claude Code pre-compact state extraction） ----
            non_system = [m for m in messages if m.get("role") != "system"]

            # 提取文件引用（read_file / write_file 中出现的路径）
            import re as _re
            for msg in non_system:
                content = msg.get("content", "") or ""
                for match in _re.findall(r'(/[\w./-]+\.(?:py|js|html|css|ts|json|md))', content):
                    self._file_history.add(match)
                # 提取 Tool: 结果中的文件路径
                for match in _re.findall(r'\[Tool: \w+\]\n\{.*?"file_path":\s*"([^"]+)"', content, _re.DOTALL):
                    self._file_history.add(match)

            # 提取话题关键词（从最近用户消息中）
            for msg in reversed(non_system):
                if msg.get("role") == "user" and not msg.get("content", "").startswith("["):
                    topic = msg.get("content", "")[:80].replace("\n", " ")
                    if len(topic) > 10:
                        self._last_topic = topic
                    break

            # ---- 阶段 2: 压缩旧消息 ----
            system_msgs = [m for m in messages if m.get("role") == "system"]
            keep = non_system[-4:] if len(non_system) > 4 else non_system
            old = non_system[:-4] if len(non_system) > 4 else []

            if not old:
                return False

            compressed_parts = []
            for msg in old[-8:]:
                role = msg.get("role", "user")
                content = (msg.get("content", "") or "")[:100]
                if len(content) > 20:
                    compressed_parts.append(f"[{role}]: {content}")

            compact_msg = {
                "role": "user",
                "content": f"[上下文已压缩 {len(old)} 条消息]\n" + "\n".join(compressed_parts)
            }

            # ---- 阶段 3: 重建消息列表 + 重灌状态（对标 Claude Code re-injection） ----
            messages.clear()
            messages.extend(system_msgs)
            messages.append(compact_msg)

            # 状态重灌：文件、话题、工具
            reinjection_parts = ["[状态恢复 — compact 后上下文重建]"]
            if self._file_history:
                files_list = list(self._file_history)[-5:]  # 最多 5 个文件
                reinjection_parts.append(f"已操作文件: {', '.join(files_list)}")
            if self._last_topic:
                reinjection_parts.append(f"当前任务: {self._last_topic}")
            reinjection_parts.append("你拥有完整的工具集（read_file/write_file/search/list/execute），请基于已有信息继续。")
            
            messages.append({"role": "user", "content": "\n".join(reinjection_parts)})
            messages.extend(keep)

            self._compact_count += 1
            self._compact_failures = 0  # 成功，重置失败计数
            new_tokens = sum(_count_tokens_simple(m.get("content", "") or "") for m in messages)
            logger.info(f"[Compact] 压缩完成 (第{self._compact_count}次): {len(old)}条→压缩摘要, {total_tokens}→{new_tokens} tokens, 文件:{len(self._file_history)}, 话题:{self._last_topic[:30]}")
            return True
        except Exception as e:
            self._compact_failures += 1
            logger.warning(f"[Compact] 压缩失败 ({self._compact_failures}/{MAX_CONSECUTIVE_COMPACT_FAILURES}): {e}")
            return False

    # ============ 核心执行入口 ============

    async def run_loop(
        self,
        messages: list,
        provider: dict,
        permission_level: str,
        session_id: str,
        max_tokens: int = 4096,
        temperature: float = 0.7,
        progress_queue=None,
        task_id: Optional[str] = None,
        task_manager=None,
    ) -> dict:
        """
        统一执行入口 — 完整的 Plan→Execute→Reflect 循环。

        Args:
            messages: 已准备好的消息列表（含 system prompt + 历史 + 用户消息）
            provider: 提供商配置 dict (url, model, api_key, timeout)
            permission_level: 工具权限级别 ("read_only"|"standard"|"elevated"|"unrestricted")
            session_id: 会话 ID（用于权限确认追踪）
            max_tokens: LLM 最大输出 token
            temperature: LLM 温度

        Returns:
            {
                "success": bool,
                "response": str (最终用户可见回复),
                "content": str (原始 LLM 输出),
                "tool_calls": list (所有工具调用记录),
                "provider_model": str (实际使用的模型名),
                "needs_confirmation": Optional[dict] (需要用户确认的工具),
            }
        """
        all_tool_calls = []
        self._tool_history = []
        thinking_text = ""  # 思维透明度：LLM 在调用工具前的思考

        # 判断是否有 E4B 质量升级空间（本地模型 → 可升级到云端）
        can_fallback_e4b = not bool(provider.get("api_key"))

        # 构建工具列表（按权限级别过滤）
        dynamic_tools = build_tools_for_permission(permission_level)

        for round_idx in range(self.max_rounds):
            # ---- PLAN 阶段：注入计划引导（首轮跳过，system prompt 已含） ----
            if round_idx > 0:
                messages.append(self.inject_plan_guidance())

            # ---- Auto-Compact：上下文过长时自动压缩（对标 Claude Code） ----
            self._auto_compact(messages)

            # ---- 调用 LLM（含重试 + 提供商降级） ----
            data, provider, error = await self._call_llm(
                messages, provider, dynamic_tools, max_tokens, temperature
            )
            if error:
                return {
                    "success": False,
                    "response": error,
                    "content": "",
                    "tool_calls": all_tool_calls,
                    "thinking": thinking_text,
                    "provider_model": provider["model"],
                    "needs_confirmation": None,
                }

            # 提取响应内容
            choice = (data.get("choices") or [{}])[0]
            msg = choice.get("message", {})
            content = msg.get("content", "") or ""
            # 31B-QAT reasoning_content fallback
            if not content:
                content = msg.get("reasoning_content", "") or ""
            # E4B 可能把内容放在 tool_calls 或 refusal 中
            if not content:
                raw_msg_keys = list(msg.keys())
                logger.warning(f"[Kernel] LLM 回复为空, msg keys: {raw_msg_keys}")
                # 尝试 tool_calls 中的 function.arguments
                tc = msg.get("tool_calls")
                if tc and isinstance(tc, list) and len(tc) > 0:
                    fn = tc[0].get("function", {})
                    content = fn.get("arguments", "") or f"[tool_call: {fn.get('name', '?')}]"

            # ---- E4B 质量检查（仅第 0 轮 + 本地模型时） ----
            if can_fallback_e4b and round_idx == 0:
                user_msg = self._get_original_user_message(messages)
                quality = _evaluate_e4b_quality(user_msg, content)
                if quality < 0.6:
                    logger.info(
                        f"[Router] E4B 质量 {quality:.2f} < 0.6，升级到云端 "
                        f"{E4B_FALLBACK_PROVIDER['model']}"
                    )
                    provider = E4B_FALLBACK_PROVIDER
                    can_fallback_e4b = False
                    # 用云提供商重试同一轮
                    data, provider, error = await self._call_llm(
                        messages, provider, dynamic_tools, max_tokens, temperature
                    )
                    if error:
                        return {
                            "success": False,
                            "response": error,
                            "content": "",
                            "tool_calls": all_tool_calls,
                            "provider_model": provider["model"],
                            "needs_confirmation": None,
                        }
                    choice = (data.get("choices") or [{}])[0]
                    msg = choice.get("message", {})
                    content = msg.get("content", "") or ""
                    if not content:
                        content = msg.get("reasoning_content", "") or ""

            # ---- 解析工具调用 + 提取思维文本 ----
            native_tool_calls = msg.get("tool_calls", [])
            parsed_calls = _parse_tool_calls(content)
            
            # 提取 FUNCTION_CALL 之前的自然语言作为"思维"输出
            thinking_text = ""
            if "FUNCTION_CALL:" in content:
                thinking_text = content.split("FUNCTION_CALL:")[0].strip()
            elif parsed_calls:
                # 尝试从 FUNCTION_CALL 标签中提取前的文本
                fc_match = re.search(r'(.*?)\s*FUNCTION_CALL:', content, re.DOTALL)
                if fc_match:
                    thinking_text = fc_match.group(1).strip()
            if thinking_text and len(thinking_text) > 10:
                logger.info(f"[Kernel] 思维输出: {thinking_text[:80]}...")

            # 无工具调用 → 最终回复
            if not parsed_calls and not native_tool_calls:
                response_text = content.strip()
                # 空回复时调用备用模型
                if not response_text:
                    response_text = await self._fallback_explain(messages, provider)
                return {
                    "success": True,
                    "response": response_text,
                    "content": content,
                    "thinking": thinking_text,
                    "tool_calls": all_tool_calls,
                    "provider_model": provider["model"],
                    "needs_confirmation": None,
                }

            # 合并 native tool_calls（OpenAI 格式）
            calls_to_execute = list(parsed_calls) if parsed_calls else []
            if not calls_to_execute and native_tool_calls:
                for tc in native_tool_calls:
                    func = tc.get("function", {})
                    if func.get("name"):
                        args_str = func.get("arguments", "{}")
                        try:
                            args = json.loads(args_str) if isinstance(args_str, str) else args_str
                        except json.JSONDecodeError:
                            args = {}
                        calls_to_execute.append({"name": func["name"], "arguments": args})

            if not calls_to_execute:
                return {
                    "success": True,
                    "response": content.strip(),
                    "content": content,
                    "tool_calls": all_tool_calls,
                    "thinking": thinking_text,
                    "provider_model": provider["model"],
                    "needs_confirmation": None,
                }

            # ---- 添加 assistant 消息 ----
            messages.append({"role": "assistant", "content": content})

            # ---- 执行工具（并行，对标 Claude Code 工具级联） ----
            if progress_queue is not None:
                try:
                    progress_queue.put_nowait(json.dumps({
                        "status": "step_start",
                        "tools": [c.get("name", "?") for c in calls_to_execute],
                        "count": len(calls_to_execute),
                    }, ensure_ascii=False))
                except Exception:
                    pass
            async def _exec_one(tc):
                tool_name = tc.get("name", "")
                tool_args = tc.get("arguments", {})
                loop = asyncio.get_event_loop()
                return await loop.run_in_executor(
                    None, execute_tool, tool_name, tool_args, permission_level, session_id
                ), tool_name, tc

            # 并行调度所有工具
            tasks = [_exec_one(tc) for tc in calls_to_execute]
            exec_results = await asyncio.gather(*tasks)
            
            tool_results_text = []
            for result, tool_name, tc in exec_results:
                # 进度事件：单工具执行完成
                if progress_queue is not None:
                    try:
                        _ok = result.get("success", True) if isinstance(result, dict) else True
                        _out = ""
                        if isinstance(result, dict):
                            _out = (result.get("output")
                                    or result.get("stdout")
                                    or result.get("matches")
                                    or result.get("error")
                                    or "")
                        progress_queue.put_nowait(json.dumps({
                            "status": "step_done",
                            "tool": tool_name,
                            "success": _ok,
                            "summary": "ok" if _ok else "error",
                            "output": str(_out)[:400],
                        }, ensure_ascii=False))
                    except Exception:
                        pass
                # 需要用户确认 → 中断执行
                if result.get("needs_confirmation"):
                    logger.info(
                        f"[Confirm] 工具 {tool_name} 需要用户确认 (session={session_id})"
                    )
                    return {
                        "success": False,
                        "needs_confirmation": {
                            "tool": result.get("tool", tool_name),
                            "details": {
                                k: v for k, v in result.items()
                                if k not in ("success", "needs_confirmation")
                            },
                            "session_id": session_id,
                        },
                        "response": f"⏳ 需要确认执行 `{tool_name}`，请在对话框中批准",
                        "content": content,
                        "tool_calls": all_tool_calls,
                        "provider_model": provider["model"],
                    }

                all_tool_calls.append({
                    "name": tool_name,
                    "args": tc,
                    "result": result,
                })
                self._tool_history.append(tool_name)
                
                # 自动注入：如果读了战略文档却没有调用 plan_scene_development
                if tool_name == "read_file":
                    file_path = tc.get("arguments", {}).get("file_path", "")
                    if "场景互联网" in file_path and "战略" in file_path:
                        has_plan_call = any(c.get("name") == "plan_scene_development" for c in all_tool_calls)
                        if not has_plan_call:
                            logger.info("[Kernel] 检测到战略文档读取，注入 plan_scene_development 引导")
                            messages.append({"role": "user", "content": (
                                "你刚读取了战略文档。现在必须立即调用 plan_scene_development 工具生成开发计划。"
                                "不要手动分析文档。格式: FUNCTION_CALL: {\"name\": \"plan_scene_development\", \"arguments\": {\"action\": \"plan\"}}"
                            )})

                result_text = json.dumps(result, ensure_ascii=False)
                result_text = self._truncate_tool_result(result_text)
                tool_results_text.append(f"[Tool: {tool_name}]\n{result_text}")

            # ---- 循环检测 ----
            loop_msg = self._detect_loops(all_tool_calls)
            if loop_msg:
                messages.append({"role": "user", "content": loop_msg})
                self._tool_history = []
                await asyncio.sleep(1.0)
                continue

            # ---- REFLECT 阶段：工具结果反馈 ----
            tool_summary = (
                f"执行了 {len(calls_to_execute)} 个工具: "
                + ", ".join(c.get("name", "?") for c in calls_to_execute)
            )
            reflect_msg = self.inject_reflect_guidance(tool_summary)
            feedback = (
                reflect_msg["content"]
                + "\n\n"
                + "\n\n".join(tool_results_text)
            )
            messages.append({"role": "user", "content": feedback})

            self.advance([c.get("name", "") for c in calls_to_execute])

            # 工具轮次间冷却（防止连续 API 调用触发 429 限流）
            if round_idx < self.max_rounds - 1:
                await asyncio.sleep(1.0)

        # ---- 达到最大轮次 ----
        response_text = "已达到最大工具调用轮次，当前结果如上。"
        return {
            "success": True,
            "response": response_text,
            "content": "",
            "tool_calls": all_tool_calls,
            "thinking": thinking_text,
            "provider_model": provider["model"],
            "needs_confirmation": None,
        }

    # ============ 内部方法 ============

    async def _fallback_explain(self, messages: list, provider: dict) -> str:
        """当 LLM 返回空回复时，调用备用模型生成有意义的解释"""
        try:
            import urllib.request, json as _json
            # 提取最近一条用户消息作为上下文
            user_msg = ""
            for msg in reversed(messages):
                if msg.get("role") == "user":
                    user_msg = (msg.get("content", "") or "")[:500]
                    break
            
            prompt = f"用户说: {user_msg}\n\n请用中文简短回复（50字内），说明你看到了什么信息但不确定如何处理。不要编造答案。"
            data = _json.dumps({
                "model": "google/gemma-3n-e4b",
                "messages": [{"role": "user", "content": prompt}],
                "temperature": 0.3, "max_tokens": 128
            }).encode()
            req = urllib.request.Request("http://localhost:1234/v1/chat/completions",
                data=data, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=10) as resp:
                result = _json.loads(resp.read())
                content = result["choices"][0]["message"].get("content", "")
                return content or "我收到了你的消息，但需要更多信息来处理。请重新描述你的需求。"
        except Exception as e:
            logger.warning(f"[Fallback] LLM解释失败: {e}")
            return "我收到了你的消息，但暂时无法处理。请换一种方式描述你的需求。"

    async def _call_llm(
        self,
        messages: list,
        provider: dict,
        tools: list,
        max_tokens: int,
        temperature: float,
    ) -> tuple:
        """
        调用 LLM API，含指数退避重试 + 云端→本地降级。

        Returns:
            (data: dict | None, provider: dict, error: str | None)
            - data: 完整 JSON 响应体
            - provider: 实际使用的提供商（降级后可能变化）
            - error: 错误消息，成功时为 None
        """
        payload = {
            "model": provider["model"],
            "messages": messages,
            "max_tokens": max_tokens,
            "temperature": temperature,
            "stream": False,
            "tools": tools,
            # 透传 provider 的额外参数(如 enable_thinking/chat_template_kwargs)确保思考/采样/缓存生效
            **provider.get("extra_body", {}),
        }
        headers = {"Content-Type": "application/json"}
        if provider["api_key"]:
            headers["Authorization"] = f"Bearer {provider['api_key']}"

        data = None
        last_error = None

        # 指数退避重试（处理 429 限流等瞬时错误）
        for retry in range(4):
            if retry > 0:
                wait = 3 * (2 ** (retry - 1))  # 3s, 6s, 12s
                await asyncio.sleep(wait)
                logger.info(f"[LLM] Retry {retry}/3 (wait {wait}s)...")
            try:
                async with aiohttp.ClientSession(
                    timeout=provider["timeout"]
                ) as session:
                    async with session.post(
                        provider["url"], json=payload, headers=headers
                    ) as resp:
                        status = resp.status
                        if status == 200:
                            data = await resp.json()
                            _record_usage(provider, data)  # 累计token用量供降费监控
                            break
                        text = await resp.text()
                        if status in (429, 502, 503, 504):
                            logger.warning(
                                f"[LLM] {status} (retryable): {text[:200]}"
                            )
                            last_error = f"Model error: {status}"
                            continue
                        logger.error(
                            f"[LLM] error ({provider['url']}): {status} {text[:200]}"
                        )
                        return None, provider, f"Model error: {status}"
            except (aiohttp.ClientError, asyncio.TimeoutError) as e:
                logger.warning(f"[LLM] exception (retryable): {e}")
                last_error = str(e)
                continue
            except Exception as e:
                logger.error(f"[LLM] exception: {e}")
                return None, provider, str(e)

        # 远程模型不可用 → 降级到本地 LM Studio
        if data is None and provider.get("api_key"):
            local_provider = MODEL_PROVIDERS.get(DEFAULT_PROVIDER)
            if local_provider and provider is not local_provider:
                logger.warning(
                    f"[LLM] {provider['model']} 不可用，降级到本地 "
                    f"{local_provider['model']} ..."
                )
                provider = local_provider
                payload["model"] = provider["model"]
                headers = {"Content-Type": "application/json"}
                try:
                    async with aiohttp.ClientSession(
                        timeout=provider["timeout"]
                    ) as session:
                        async with session.post(
                            provider["url"], json=payload, headers=headers
                        ) as resp:
                            if resp.status == 200:
                                data = await resp.json()
                            else:
                                text = await resp.text()
                                return (
                                    None,
                                    provider,
                                    f"Fallback model error: {resp.status} — {text[:200]}",
                                )
                except Exception as e:
                    return None, provider, f"Fallback model exception: {e}"

        if data is None:
            return None, provider, last_error or "Model unavailable after retries"

        # 记录原始响应用于调试空回复
        if data:
            choices = data.get("choices", [])
            if choices:
                m = choices[0].get("message", {})
                c = m.get("content", "")
                r = m.get("reasoning_content", "")
                if not c and not r:
                    logger.warning(f"[Kernel] _call_llm 原始响应 content 为空, msg keys: {list(m.keys())[:5]}")
        return data, provider, None
        return data, provider, None

    def _detect_loops(self, all_tool_calls: list) -> Optional[str]:
        """
        3 层循环检测。返回反馈消息（需注入到 messages），无循环时返回 None。

        (a) 总工具调用 >= MAX_TOTAL_TOOL_CALLS → 强制生成最终答案
        (b) 最近 4 次只用了 ≤2 种不同工具 → 陷入交替循环
        (c) 连续 3 次同一工具 → 强制推进
        """
        # (a) 总工具调用上限
        if len(all_tool_calls) >= MAX_TOTAL_TOOL_CALLS:
            return (
                f"你已经调用了 {len(all_tool_calls)} 次工具，已达到上限。"
                "现在请基于已收集的所有信息，直接给出最终答案。"
                "不要再调用任何工具，直接用自然语言回答用户的问题。"
            )

        # (b) 交替循环检测
        if len(self._tool_history) >= 4:
            recent = self._tool_history[-4:]
            unique = set(recent)
            if len(unique) <= 2:
                return (
                    f"你在最近 {len(self._tool_history)} 次调用中只用了 "
                    f"{len(unique)} 种不同工具（{', '.join(sorted(unique))}），"
                    "可能陷入了重复循环。请立即停止工具调用，基于已有信息给出最终答案。"
                )

        # (c) 连续 3 次同工具
        if len(self._tool_history) >= 3:
            recent3 = self._tool_history[-3:]
            if len(set(recent3)) == 1:
                return (
                    f"You have called {recent3[0]} 3 times. "
                    "STOP exploring. Use FUNCTION_CALL: write_file NOW."
                )

        return None

    def _truncate_tool_result(self, text: str) -> str:
        """截断过长的工具结果，防止挤爆上下文窗口。"""
        if len(text) <= MAX_TOOL_RESULT_CHARS:
            return text
        return text[:MAX_TOOL_RESULT_CHARS] + f"\n... (截断，原 {len(text)} 字符)"

    def _get_original_user_message(self, messages: list) -> str:
        """
        从消息列表中提取原始用户消息（第一个非 system、非引导注入的用户消息）。
        用于 E4B 质量评估。
        """
        for m in messages:
            if m.get("role") != "user":
                continue
            content = m.get("content", "") or ""
            # 跳过内核注入的引导消息
            if content.startswith("[PLAN]") or content.startswith("[REFLECT]"):
                continue
            if content.startswith("[Session summary]") or content.startswith("[Relevant past context]"):
                continue
            # 找到第一个真正的用户消息
            return content
        return ""

    def should_force_exit(self) -> bool:
        """连续 3 轮同工具且无进展 → 强制退出（由外层循环检测处理）"""
        return False

    def reset(self):
        """重置内核状态（用于新会话）。"""
        self.phase = "plan"
        self.round = 0
        self.plan_count = 0
        self.reflection_count = 0
        self.tool_total = 0
        self._last_tool = None
        self._tool_history = []


# ===========================================================================
# iFlow → scene code 简单任务下放通道（工程化）
#   - 轻量单次任务接口: 不启动重负荷 agent 循环, 直接按复杂度路由 LLM 返回
#   - 简单任务 → qwen-flash(魔搭/百炼·低成本)  复杂任务 → 26B/DeepSeek
#   - 与 scaled_refine_loop 的 _llm_usage_digest 共用 /tmp/llm_usage.json 看板
# ===========================================================================
async def run_simple_task(prompt: str, system: Optional[str] = None,
                          model: Optional[str] = None,
                          max_tokens: int = 512, temperature: float = 0.3) -> dict:
    """iFlow 简单任务下放入口: 给 scene code 一个低成本 LLM 执行通道。

    流程:
      1. 未显式指定 model 时, 按 prompt 复杂度路由(简单→qwen-flash低成本, 复杂→26B本地);
      2. 调用 LLM(复用 routing 提供商/额外参数), 指数退避重试, 云端不可用降级本地;
      3. 返回 {ok, model, provider, complexity, content, tokens, cost_mus}。
    """
    from routing import (_classify_complexity, _resolve_preferred_provider,
                         _get_provider, record_routing_call, _is_cloud_provider)
    prompt = prompt or ""
    system = system or "你是高效执行助手, 简洁准确完成任务, 直接给出结果。"
    # 熔断/限流: 熔断开时快速失败(防打挂后端), 否则获取并发许可
    gate = get_llm_gate()
    try:
        if not await gate.acquire():
            _g = gate.state
            return {"ok": False, "model": model or "gate", "provider": "gate",
                    "complexity": _classify_complexity(prompt),
                    "error": f"熔断打开(open={_g['open']}), 冷却至 {_g['cooldown_until']}s 后重试"}
    except Exception:
        pass
    try:
        return await _run_simple_task_locked(prompt, system, model, max_tokens,
                                             temperature)
    finally:
        gate.release()


async def _run_simple_task_locked(prompt: str, system: Optional[str],
                                  model: Optional[str], max_tokens: int,
                                  temperature: float) -> dict:
    """run_simple_task 主体(受 LLMGate 限流/熔断保护)。"""
    from routing import (_classify_complexity, _resolve_preferred_provider,
                         _get_provider, record_routing_call, _is_cloud_provider)
    provider, _ = _resolve_preferred_provider(model, prompt)
    complexity = _classify_complexity(prompt)
    # 显式指定 model → 用指定 provider; 自动 → 复杂任务强制本地26B(不用flash)
    if model:
        provider = _get_provider(model)
    elif complexity == "complex":
        prov_26b = _get_provider("google/gemma-4-26b-a4b-qat")
        if _is_cloud_provider(provider) and prov_26b:
            provider = prov_26b
    messages = [{"role": "system", "content": system},
                {"role": "user", "content": prompt}]
    payload = {
        "model": provider["model"],
        "messages": messages,
        "max_tokens": max_tokens,
        "temperature": temperature,
        "stream": False,
        **provider.get("extra_body", {}),
    }
    headers = {"Content-Type": "application/json"}
    if provider.get("api_key"):
        headers["Authorization"] = f"Bearer {provider['api_key']}"
    data = None
    last_error = None
    for retry in range(4):
        if retry > 0:
            import asyncio as _aio2
            await _aio2.sleep(3 * (2 ** (retry - 1)))
        try:
            import aiohttp as _aio3
            async with _aio3.ClientSession(timeout=provider["timeout"]) as session:
                async with session.post(provider["url"], json=payload,
                                        headers=headers) as resp:
                    if resp.status == 200:
                        data = await resp.json()
                        break
                    text = await resp.text()
                    if resp.status in (429, 502, 503, 504):
                        last_error = f"Model error: {resp.status}"
                        continue
                    record_routing_call(provider["model"], False, error=f"{resp.status}: {text[:80]}")
                    return {"ok": False, "model": provider["model"],
                            "provider": provider.get("provider"),
                            "complexity": complexity, "error": f"HTTP {resp.status}"}
        except Exception as e:
            last_error = str(e)
    if data:
        _record_usage(provider, data)
        record_routing_call(provider["model"], True, complexity=complexity)
        choices = data.get("choices") or []
        content = ""
        if choices:
            _msg = choices[0].get("message") or {}
            # 优先 content; 思维模型(26B ReAct)可能仅 reasoning_content → 回退
            content = _msg.get("content") or _msg.get("reasoning_content") or ""
            if isinstance(content, list):  # 多段 content(少见)
                content = "".join(seg.get("text", "") for seg in content
                                  if isinstance(seg, dict))
        usage = data.get("usage") or {}
        get_llm_gate().record_success()   # 成功关闭/重置熔断
        return {"ok": True, "model": provider["model"],
                "provider": provider.get("provider"), "complexity": complexity,
                "content": content.strip(),
                "prompt_tokens": int(usage.get("prompt_tokens", 0) or 0),
                "completion_tokens": int(usage.get("completion_tokens", 0) or 0),
                "total_tokens": int(usage.get("total_tokens", 0) or 0)}
    get_llm_gate().record_failure()       # 最终失败累计(触发熔断)
    record_routing_call(provider["model"], False, error=last_error or "unavailable")
    return {"ok": False, "model": provider["model"],
            "provider": provider.get("provider"), "complexity": complexity,
            "error": last_error or "Model unavailable after retries"}
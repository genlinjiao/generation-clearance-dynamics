"""
统一 API 服务 - 探索式开发平台后端

提供以下核心功能：
1. 聊天接口 (/api/chat) - 与 AGI 模型对话
2. 融合聊天接口 (/api/fusion/chat) - 融合层对话
3. 工作流执行 (/api/workflow/execute, /api/orchestrator/*)
4. 工具管理 (/api/tools, /api/tools/execute)
5. 代码审查 (/api/review, /api/code-review/*)
6. 问题诊断 (/api/diagnose)
7. 健康检查 (/api/health, 各子服务 /health)
8. 配置管理 (/api/config/*)
9. WebSocket 心跳 (/heartbeat)
10. 有意识推理系统接口 (/api/conscious/*)
11. 思想意图识别 (/api/thought/intent/*)
12. 设计假设管理 (/api/thought/hypothesis/*)
13. 思想-代码映射 (/api/thought/mapping/*)
14. 多智能体系统 (/api/thought/agent/*)
15. 角色分解 (/api/thought/decomposition/*)
16. 智能体通信 (/api/thought/communication/*)
17. 能力注册 (/api/capability/*)
18. 能力进化 (/api/evolution/*)
19. 知识载体管理 (/api/carrier/*)
20. 反思引擎 (/api/reflection/*)
21. 持续改进 (/api/improvement/*)
22. 可行性预演 (/api/preview/*)
"""

import json
import os
from dotenv import load_dotenv
# 加载项目根目录的 .env 文件
load_dotenv(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '.env'))
import re
import sys
import time
import uuid
import random
import logging
import traceback
import asyncio
from dataclasses import asdict

# CRS 心跳状态获取函数（供 system_routes._build_heartbeat_data 使用）
_crs_heartbeat_status_fn = None
_crs_controller_instance = None

# 意图执行后台任务跟踪
_intent_background_tasks = {}
_intent_execution_results = {}

from datetime import datetime, timedelta
from typing import Optional, List, Dict, Any, AsyncGenerator
from contextlib import asynccontextmanager

from fastapi import FastAPI, APIRouter, HTTPException, WebSocket, WebSocketDisconnect, Request
from fastapi.responses import StreamingResponse

from fastapi.staticfiles import StaticFiles
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, StreamingResponse
from pydantic import BaseModel, Field

# 添加项目根目录到 Python 路径
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

# ==================== 机器人场景注册/恢复 ====================
_SOCIAL_SESSIONS = {}


def _get_social_sessions():
    """[人机交流] 模块级机器人-人会话存储(按 person 名保持, 单机演示)。"""
    return _SOCIAL_SESSIONS


def _get_or_load_social_session(person: str):
    """[人机交流] 从模块级内存优先取, 无则从持久化存储恢复(SocialSession.load), 重启后服务状态可恢复。"""
    _sessions = _get_social_sessions()
    person = str(person or "人")
    sess = _sessions.get(person)
    if sess is None:
        try:
            from virtual_humanoid.human_interaction import SocialSession
            sess = SocialSession.load(person)
            _sessions[person] = sess
        except Exception:
            sess = None
    return sess


def _get_scene_registry():
    """解析可用的 SceneRegistry：优先引擎单例，其次回退到 core_dependencies 已设置的引擎。"""
    _reg = None
    try:
        from core.scene_world.engine import get_scene_world_engine
        _sw = get_scene_world_engine()
        _reg = getattr(_sw, "registry", None) if _sw else None
    except Exception:
        _reg = None
    if _reg is None:
        try:
            from core import dependencies as _cd
            _eng = getattr(_cd, "scene_world_engine", None)
            _reg = getattr(_eng, "registry", None) if _eng else None
        except Exception:
            _reg = None
    return _reg


def _ensure_robot_scene_registered(registry=None):
    """启动时注册/恢复机器人场景到 SceneRegistry（跨重启由引擎持久化恢复）。

    若 registry 中已存在 robot-scene（数据库/JSON 恢复），则直接复用；
    否则构建 RobotScene(costmap+sweep+ego) → to_scene() → SceneRegistry.register。
    """
    try:
        if registry is None:
            registry = _get_scene_registry()
        if registry is None:
            logger.warning("[RobotScene] registry 不可用")
            return None
        scene_id = "robot-scene"
        existing = registry.get(scene_id)
        if existing is not None:
            logger.info(f"[RobotScene] 已恢复: {scene_id} "
                        f"entities={len(existing.entities)} quality={existing.quality_score:.3f}")
            return {"scene_id": scene_id, "restored": True,
                    "entities": len(existing.entities),
                    "quality": round(existing.quality_score, 3)}
        _scode = os.path.abspath(os.path.join(os.path.dirname(__file__), "services", "scene_code"))
        if _scode not in sys.path:
            sys.path.insert(0, _scode)
        from virtual_humanoid.robot_scene import RobotScene
        from virtual_humanoid.gis_costmap import build_costmap_from_map, _default_map_spec
        from virtual_humanoid.scene_registry_bridge import register_robot_scene
        cm = build_costmap_from_map(_default_map_spec())
        robot = RobotScene(scene_id)
        robot.register_costmap(cm, "traversability")
        robot.register_job_carrier("sweep", lambda **kw: {"success": True}, "rect, lane_width")
        robot.set_ego((2.0, 2.0))
        sid, scene, _reg = register_robot_scene(robot, registry=registry, source="robot_scene")
        logger.info(f"[RobotScene] 已注册: {sid} entities={len(scene.entities)} "
                    f"quality={scene.quality_score:.3f}")
        return {"scene_id": sid, "restored": False, "entities": len(scene.entities),
                "quality": round(scene.quality_score, 3)}
    except Exception:
        logger.exception("[RobotScene] 注册失败")
        return None


def _robot_scene_summary(registry=None):
    """生成机器人场景摘要（供 /api/crs/perception/status 与前端面板消费）。"""
    try:
        if registry is None:
            registry = _get_scene_registry()
        if registry is None:
            return None
        scene = registry.get("robot-scene")
        if scene is None:
            # 惰性注册：首次轮询时 engine 已就绪，补注册以跨重启恢复
            _ensure_robot_scene_registered(registry)
            scene = registry.get("robot-scene")
        if scene is None:
            return None
        from core.scene_world.entity import EntityType
        from virtual_humanoid.scene_registry_bridge import get_robot_condensed_views
        ent_by_name = {e.name: e for e in scene.entities}
        robot = ent_by_name.get("robot")
        return {
            "scene_id": scene.scene_id,
            "scene_type": scene.scene_type.value,
            "quality": round(scene.quality_score, 3),
            "entities": [{"name": e.name, "type": e.entity_type.value,
                          "attributes": e.attributes} for e in scene.entities],
            "relations": [{"type": r.relation_type.value, "name": r.name,
                           "source": r.source_id, "target": r.target_id}
                          for r in scene.relations],
            "capabilities": [e.name for e in scene.entities
                             if e.entity_type == EntityType.KNOWLEDGE],
            "self": robot.attributes if robot else None,
            # 凝练视图：robot-scene 的高信息凝练派生，供检索/决策系统性使用
            "condensed_views": get_robot_condensed_views(registry, limit=10),
        }
    except Exception as _robot_sce:
        logger.warning(f"[RobotScene] 摘要失败: {_robot_sce}")
        return None


# ==================== 配置 ====================
from core.config import PROJECT_ROOT, GEMMA_URL, MAX_HISTORY_LENGTH
from ai_assistant_config import config_manager, get_available_models as get_config_available_models

# ==================== 日志配置 ====================
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(name)s: %(message)s',
    handlers=[logging.StreamHandler(sys.stdout)]
)
logger = logging.getLogger("unified_api")

# ==================== 全局状态 ====================
from core import dependencies as core_deps

# 心跳接口实例（在 lifespan 中初始化）
heartbeat_interface = None

# ==================== FastAPI 应用 ====================

@asynccontextmanager
async def lifespan(app: FastAPI):
    """应用生命周期管理"""
    logger.info("🚀 统一 API 服务启动中...")
    core_deps.init_modules()
    logger.info("✅ 模块初始化完成")

    # 记录系统启动时间
    import time as _time_module
    _app_start_time = _time_module.time()
    app.state.start_time = _app_start_time

    # ==================== 初始化全局系统实例 ====================
    # 从 core.dependencies 获取可用性标记（init_modules 已更新）
    COLLABORATIVE_AVAILABLE = core_deps.COLLABORATIVE_AVAILABLE
    FRACTAL_AVAILABLE = core_deps.FRACTAL_AVAILABLE
    CARRIER_AVAILABLE = core_deps.CARRIER_AVAILABLE
    TOOLS_AVAILABLE = core_deps.TOOLS_AVAILABLE
    WORKFLOW_AVAILABLE = core_deps.WORKFLOW_AVAILABLE
    TRANSACTION_MANAGER_AVAILABLE = core_deps.TRANSACTION_MANAGER_AVAILABLE
    HEARTBEAT_INTERFACE_AVAILABLE = core_deps.HEARTBEAT_INTERFACE_AVAILABLE
    SIMPLIFIED_AVAILABLE = core_deps.SIMPLIFIED_AVAILABLE

    # 1. 初始化协同智能系统
    if COLLABORATIVE_AVAILABLE:
        try:
            from collaborative_intelligence.system import CollaborativeIntelligenceSystem
            from collaborative_intelligence.scenarios.exploratory_development_scenario import ExploratoryDevelopmentScenario
            from collaborative_intelligence.scenarios.smart_code_review_scenario import SmartCodeReviewScenario
            from collaborative_intelligence.scenarios.problem_diagnosis_fix_scenario import ProblemDiagnosisFixScenario

            logger.info("🚀 初始化协同智能系统...")
            core_deps.collaborative_system = CollaborativeIntelligenceSystem()
            core_deps.exploratory_scenario = ExploratoryDevelopmentScenario(core_deps.collaborative_system)
            core_deps.code_review_scenario = SmartCodeReviewScenario(core_deps.collaborative_system)
            core_deps.diagnosis_scenario = ProblemDiagnosisFixScenario(core_deps.collaborative_system)
            logger.info("✅ 协同智能系统初始化完成")
        except Exception as e:
            logger.warning(f"⚠️ 协同智能系统启动失败: {e}")

    # 2. 初始化分形代码模型
    if FRACTAL_AVAILABLE:
        try:
            from fractal_code_model import FractalCodeModel
            from fractal_assembler import FractalAssembler
            from fractal_decomposer import FractalDecomposer
            core_deps.fractal_model = FractalCodeModel()
            core_deps.fractal_assembler = FractalAssembler()
            core_deps.fractal_decomposer = FractalDecomposer()
            logger.info("✅ 分形代码模型启动完成")
        except Exception as e:
            logger.warning(f"⚠️ 分形代码模型启动失败: {e}")

    # 3. 初始化知识载体系统
    if CARRIER_AVAILABLE:
        try:
            from carrier_based_generator import CarrierBasedGenerator
            from core.config import COMPUTER_LANG_PATH
            carrier_lib_path = str(COMPUTER_LANG_PATH / "carrier_library")
            core_deps.carrier_generator = CarrierBasedGenerator(library_path=carrier_lib_path, use_database=False)
            logger.info(f"✅ 知识载体系统启动完成，载体数: {len(core_deps.carrier_generator.carriers)}")
        except Exception as e:
            logger.warning(f"⚠️ 知识载体系统启动失败: {e}")

    # 4. 初始化 AGI 功能执行器（融合层）
    if TOOLS_AVAILABLE:
        try:
            from tools import create_executor
            from workflow_orchestrator import register_default_agents

            # 获取工作目录配置
            from ai_assistant_config import get_config_manager
            config_mgr = get_config_manager()
            ai_config = config_mgr.get_config()
            working_dir = getattr(ai_config, 'working_directory', '/Users/jiaogenlin/Projects/ai-half')

            core_deps.function_executor = create_executor(
                fractal_model=core_deps.fractal_model,
                fractal_assembler=core_deps.fractal_assembler,
                carrier_generator=core_deps.carrier_generator,
                collaborative_system=core_deps.collaborative_system,
                code_review_scenario=core_deps.code_review_scenario,
                diagnosis_scenario=core_deps.diagnosis_scenario,
                working_directory=working_dir
            )
            logger.info(f"✅ AGI 功能执行器启动完成，工具数: {len(core_deps.function_executor.executors)}")

            # 注册工作流编排器的默认 agents
            if WORKFLOW_AVAILABLE:
                register_default_agents(core_deps.function_executor)
                logger.info("✅ 工作流编排器 Agent 注册完成")
        except Exception as e:
            logger.warning(f"⚠️ AGI 功能执行器启动失败: {e}")

    # 5. 初始化事务管理器
    if TRANSACTION_MANAGER_AVAILABLE:
        try:
            from transaction_manager import TransactionManager
            core_deps.transaction_manager = TransactionManager(backup_dir=".ai_half_backups")
            logger.info("✅ 事务管理器初始化成功")
        except Exception as e:
            logger.warning(f"⚠️ 事务管理器初始化失败: {e}")

    # 6. 初始化心跳接口（带事件存储回调）
    if HEARTBEAT_INTERFACE_AVAILABLE:
        try:
            from heartbeat_interface import HeartbeatInterface
            core_deps.heartbeat_interface = HeartbeatInterface()
            core_deps._heartbeat_events = []
            core_deps._heartbeat_event_counter = 0

            def _store_heartbeat(data):
                core_deps._heartbeat_event_counter += 1
                event = data.to_dict()
                event["id"] = core_deps._heartbeat_event_counter
                core_deps._heartbeat_events.append(event)
                while len(core_deps._heartbeat_events) > 200:
                    core_deps._heartbeat_events.pop(0)

            core_deps.heartbeat_interface.heartbeat_callback = _store_heartbeat
            logger.info("✅ 心跳接口初始化成功（已设置事件存储回调）")
        except Exception as e:
            logger.warning(f"⚠️ 心跳接口初始化失败: {e}")

    # 7. YOLO 执行器（已在 dependencies.py 中实例化）
    if core_deps.yolo_executor_instance:
        logger.info("✅ YOLO 执行器已就绪")
    else:
        logger.info("⚠️ YOLO 执行器未初始化")

    # 7b. 初始化电脑语言适配器（通过 system_bootstrap 激活 COMPUTER_LANGUAGE_AVAILABLE）
    try:
        from core.deps.system_initializer import init_computer_language_adapter
        if init_computer_language_adapter():
            core_deps.computer_language_adapter = True
            logger.info("✅ 电脑语言适配器初始化完成")
    except Exception as _cla_e:
        logger.warning(f"⚠️ 电脑语言适配器初始化失败: {_cla_e}")

    # 7c. 初始化 YOLO 执行器（通过 system_bootstrap 激活 YOLO_EXECUTOR_AVAILABLE）
    try:
        from core.deps.system_initializer import init_yolo_executor
        if init_yolo_executor():
            core_deps.yolo_executor_instance = True
            logger.info("✅ YOLO 执行器初始化完成（通过 system_bootstrap）")
    except Exception as _yolo_e:
        logger.warning(f"⚠️ YOLO 执行器初始化失败（通过 system_bootstrap）: {_yolo_e}")

    # 8. 初始化 Fallback 系统
    if core_deps.collaborative_system is None and SIMPLIFIED_AVAILABLE:
        gemma_url = os.environ.get("GEMMA_URL", "http://localhost:1234")
        fallback_model = "google/gemma-4-31b-qat"
        fallback_timeout = 180.0
        try:
            from ai_assistant_config import get_config_manager
            manager = get_config_manager()
            config = manager.get_config()
            fallback_model = config.model.name
            fallback_timeout = float(config.model.timeout)
        except Exception:
            pass
        try:
            from multi_agent_system.integrated_system import SimplifiedAgentSystem
            core_deps.fallback_system = SimplifiedAgentSystem(
                gemma_service_url=gemma_url,
                model=fallback_model,
                timeout=fallback_timeout
            )
            logger.info("✅ 使用简化智能体系统作为备用")
        except Exception as e:
            logger.warning(f"⚠️ 简化智能体系统初始化失败: {e}")
    else:
        logger.info(f"⚠️ 跳过 fallback_system 初始化: collaborative_system={core_deps.collaborative_system}, SIMPLIFIED_AVAILABLE={SIMPLIFIED_AVAILABLE}")

    # ==================== 注册工作流编排器的默认 Agent（补充） ====================
    if WORKFLOW_AVAILABLE and TOOLS_AVAILABLE and core_deps.function_executor:
        try:
            from workflow_orchestrator import register_default_agents
            register_default_agents(core_deps.function_executor)
            logger.info("✅ 工作流编排器 Agent 注册完成")
        except Exception as e:
            logger.warning(f"⚠️ 工作流编排器 Agent 注册失败: {e}")

    # ==================== 初始化可行性预演引擎 ====================
    try:
        from feasibility_preview_engine import get_feasibility_preview_engine
        preview_engine = get_feasibility_preview_engine()
        if preview_engine:
            logger.info("✅ 可行性预演引擎初始化完成")
            from workflow_orchestrator import orchestrator
            orchestrator._preview_engine = preview_engine
            orchestrator._use_preview = True
            logger.info("✅ 可行性预演引擎已注入工作流编排器")
    except Exception as e:
        logger.warning(f"⚠️ 可行性预演引擎初始化失败: {e}")

    # ==================== 初始化工作流引擎（workflow_routes 依赖） ====================
    try:
        from routes.workflow_routes import set_workflow_engine
        from closed_loop_workflow_engine import ClosedLoopWorkflowEngine
        wf_engine = ClosedLoopWorkflowEngine()
        set_workflow_engine(wf_engine)
        logger.info("✅ 工作流引擎初始化完成")
    except Exception as e:
        logger.warning(f"⚠️ 工作流引擎初始化失败: {e}")

    # ==================== 注册审计追踪回调 ====================
    try:
        from routes.system_routes import broadcast_audit_trail
        from reflection_engine import get_reflection_engine
        engine = get_reflection_engine()
        if engine:
            engine.set_audit_trail_callback(broadcast_audit_trail)
            core_deps.reflection_engine = engine
            logger.info("✅ 审计追踪回调已注册到反思引擎")
        else:
            logger.warning("⚠️ 反思引擎未初始化，跳过审计追踪回调注册")
    except Exception as e:
        logger.warning(f"⚠️ 审计追踪回调注册失败: {e}")

    # ==================== 初始化目标追踪 ====================
    try:
        from routes.goals_routes import _init_default_goals, _goals
        _goals.clear()
        _init_default_goals()
        logger.info(f"✅ 目标追踪初始化完成: {len(_goals)} 个默认目标")
    except Exception as e:
        logger.warning(f"⚠️ 目标追踪初始化失败: {e}")

    # ==================== 初始化 CRS 心跳控制器 ====================
    try:
        from cognitive_heartbeat_controller import CognitiveHeartbeatController
        from heartbeat_interface import HeartbeatInterface
        hb_interface = HeartbeatInterface()
        controller = CognitiveHeartbeatController(hb_interface)
        # 注册到全局变量和 crs_routes 模块
        global _crs_controller_instance
        _crs_controller_instance = controller
        import routes.crs_routes as crs_routes_mod
        crs_routes_mod.cognitive_heartbeat_controller = controller
        # 通过 core.deps 兼容层设置
        import core.deps as _cd
        _cd.set_cognitive_heartbeat_controller(controller)
        # 保存到模块级变量供 _build_heartbeat_data 使用
        global _crs_heartbeat_status_fn
        _crs_heartbeat_status_fn = controller.get_heartbeat_status
        logger.info("✅ CRS 心跳控制器初始化完成")

        # 初始化 CRS-层注册表桥接器
        try:
            from crs_layer_bridge import CRSLayerBridge, get_crs_layer_bridge
            from layer_agent_base import get_layer_registry
            registry = get_layer_registry()
            bridge = get_crs_layer_bridge()
            bridge.set_registry(registry)
            bridge.set_controller(controller)
            controller.set_layer_bridge(bridge)
            core_deps.crs_layer_bridge = bridge
            logger.info("✅ CRS-层注册表桥接器初始化完成")
        except Exception as _bridge_e:
            logger.warning(f"⚠️ CRS-层注册表桥接器初始化失败: {_bridge_e}")

        # 启动 CRS 自动恢复管理器（延迟启动 + 卡住检测 + 自动恢复）
        try:
            from crs_auto_recovery import get_crs_auto_recovery
            recovery = get_crs_auto_recovery()
            recovery.start()
            core_deps.crs_auto_recovery = recovery
            logger.info("✅ CRS 自动恢复管理器已启动（延迟 120s 后自动启动 CRS）")

            # 初始化自动触发引擎（事件驱动）
            try:
                from auto_trigger import get_auto_trigger
                _trigger = get_auto_trigger()
                core_deps.auto_trigger = _trigger
                logger.info("✅ 自动触发引擎初始化完成（事件驱动模式）")
            except Exception as _at_e:
                logger.warning(f"⚠️ 自动触发引擎初始化失败: {_at_e}")
        except Exception as _crs_re:
            logger.warning(f"⚠️ CRS 自动恢复管理器启动失败: {_crs_re}")
    except Exception as e:
        logger.warning(f"⚠️ CRS 心跳控制器初始化失败: {e}")

    # ==================== 场景世界模型初始化 ====================
    try:
        from core.scene_world.engine import init_scene_world_engine, get_scene_world_engine
        if init_scene_world_engine():
            _sw_engine = get_scene_world_engine()
            core_deps.scene_world_engine = _sw_engine
            core_deps.SCENE_WORLD_AVAILABLE = True
            logger.info("✅ 场景世界模型引擎初始化完成")
        else:
            logger.warning("⚠️ 场景世界模型引擎初始化失败")
    except Exception as _sw_e:
        logger.warning(f"⚠️ 场景世界模型引擎初始化异常: {_sw_e}")

    # ==================== 世界模型注册表激活 ====================
    try:
        from core.scene_world.world_model_bridge import (
            get_world_model_registry, get_world_model_bridge,
            WorldDimension,
        )
        from core.scene_world.physical_world_model import (
            get_physical_world_model, PhysicalLevel,
        )

        _wm_registry = get_world_model_registry()

        # 注册 PhysicalWorldModel（立体地图世界模型）
        _wm_registry.register(
            model_id="physical_world",
            name="物理世界模型（立体地图）",
            dimension=WorldDimension.PHYSICAL_WORLD,
            description="立体地图世界模型：地理坐标、空间位置、实体查询、距离计算",
            source_path="core/scene_world/physical_world_model.py",
        )
        logger.info("✅ 世界模型注册: physical_world (立体地图)")

        # 注册 MentalSceneManager（内心场景/空间推理）
        try:
            from core.scene_world.mental_scene import get_mental_scene_manager
            _mental = get_mental_scene_manager()
            _wm_registry.register(
                model_id="mental_scene",
                name="内心场景管理器（空间推理）",
                dimension=WorldDimension.PHYSICAL_WORLD,
                description="内心场景管理器：基于立体地图的空间推理、符号绑定、空间关系查询",
                source_path="core/scene_world/mental_scene.py",
            )
            logger.info("✅ 世界模型注册: mental_scene (空间推理)")
        except Exception as _mental_e:
            logger.debug(f"⚠️ mental_scene 注册失败: {_mental_e}")

        # 注册 KnowledgeWorldModel（知识世界模型）
        try:
            _wm_registry.register(
                model_id="knowledge_world",
                name="知识世界模型（知识载体）",
                dimension=WorldDimension.KNOWLEDGE_WORLD,
                description="知识世界模型：知识载体查询、路径发现、质量评估",
                source_path="knowledge_world_model.py",
            )
            logger.info("✅ 世界模型注册: knowledge_world (知识世界)")
        except Exception as _kw_e:
            logger.debug(f"⚠️ knowledge_world 注册失败: {_kw_e}")

        # 注册 CompleteWorldModelSystem（微观世界模型）
        try:
            _wm_registry.register(
                model_id="micro_world",
                name="微观世界模型（分子/原子）",
                dimension=WorldDimension.SCIENTIFIC_KNOWLEDGE,
                description="微观世界模型：分子结构查询、化学性质分析",
                source_path="complete_world_model/integrated_system.py",
            )
            logger.info("✅ 世界模型注册: micro_world (微观世界)")
        except Exception as _mw_e:
            logger.debug(f"⚠️ micro_world 注册失败: {_mw_e}")

        # 注册社会智能模型（情感世界）
        try:
            _wm_registry.register(
                model_id="emotion_world",
                name="社会智能模型（情感分析）",
                dimension=WorldDimension.EMOTION_WORLD,
                description="社会智能模型：情感分析、情绪识别、社会关系推理",
                source_path="social_intelligence/emotion_analyzer.py",
            )
            logger.info("✅ 世界模型注册: emotion_world (情感世界)")
        except Exception as _ew_e:
            logger.debug(f"⚠️ emotion_world 注册失败: {_ew_e}")

        # 注册电脑语言智能模型
        try:
            _wm_registry.register(
                model_id="computer_language",
                name="电脑语言智能模型（代码空间）",
                dimension=WorldDimension.TECHNICAL_INVENTION,
                description="电脑语言智能模型：代码分析、知识载体匹配、代码生成",
                source_path="电脑语言智能模型/carrier_based_generator.py",
            )
            logger.info("✅ 世界模型注册: computer_language (电脑语言)")
        except Exception as _cl_e:
            logger.debug(f"⚠️ computer_language 注册失败: {_cl_e}")

        # 注册科学世界模型（科学认知子系统）
        try:
            _wm_registry.register(
                model_id="scientific_world",
                name="科学世界模型（科学认知）",
                dimension=WorldDimension.CONSCIOUSNESS_WORLD,
                description="科学世界模型：科学理论、概念、方法、发现的表示和分析",
                source_path="IP_FOLDER/AGI_AGENTS/scientific_computation_engine.py",
            )
            logger.info("✅ 世界模型注册: scientific_world (科学世界)")
        except Exception as _sw_e:
            logger.debug(f"⚠️ scientific_world 注册失败: {_sw_e}")

        # 注册技术世界模型（技术创造子系统）
        try:
            _wm_registry.register(
                model_id="technical_world",
                name="技术世界模型（技术创造）",
                dimension=WorldDimension.PATENT_WORLD,
                description="技术世界模型：技术发明、方案设计、专利分析、创新启发",
                source_path="IP_FOLDER/AGI_AGENTS/technological_creative_subsystem.py",
            )
            logger.info("✅ 世界模型注册: technical_world (技术世界)")
        except Exception as _tw_e:
            logger.debug(f"⚠️ technical_world 注册失败: {_tw_e}")

        # 初始化专利世界模型适配器（后台异步加载专利数据）
        try:
            from core.scene_world.patent_world_adapter import get_patent_world_adapter
            _patent_adapter = get_patent_world_adapter()
            import threading as _patent_threading
            def _run_patent_init():
                try:
                    if _patent_adapter.initialize():
                        logger.info("✅ 专利世界模型适配器初始化完成")
                        # 等待场景引擎就绪后注入专利场景（最多等30秒）
                        for _retry in range(6):
                            try:
                                from core.scene_world.engine import get_scene_world_engine
                                _sw = get_scene_world_engine()
                                if _sw and _sw.registry:
                                    _patent_adapter.set_registry(_sw.registry)
                                    _sys = _patent_adapter._phase3_system
                                    if _sys and hasattr(_sys, 'search_system') and hasattr(_sys.search_system, 'patent_models'):
                                        _pids = list(_sys.search_system.patent_models.keys())
                                        _injected = _patent_adapter.inject_patents_as_scenes(_pids[:20])
                                        logger.info(f"✅ 专利场景注入: {_injected} 个场景")
                                    break
                                else:
                                    import time as _t
                                    _t.sleep(5)
                            except Exception:
                                import time as _t
                                _t.sleep(5)
                    else:
                        logger.info("ℹ️ 专利世界模型适配器初始化跳过")
                except Exception as _e:
                    logger.debug(f"ℹ️ 专利世界模型适配器初始化异常: {_e}")
            _patent_thread = _patent_threading.Thread(target=_run_patent_init, daemon=True, name="patent-init")
            _patent_thread.start()
            logger.info("📋 专利世界模型适配器初始化已提交到后台线程")
        except Exception as _patent_init_e:
            logger.warning(f"⚠️ 专利世界模型适配器初始化失败: {_patent_init_e}")

        # ==================== 初始化代码场景分析器（后台异步） ====================
        try:
            from services.code_scene.analyzer import get_code_scene_analyzer
            _code_analyzer = get_code_scene_analyzer()
            import threading as _code_threading
            def _run_code_scene_init():
                try:
                    if core_deps.SCENE_WORLD_AVAILABLE:
                        from core.scene_world.engine import get_scene_world_engine
                        _sw = get_scene_world_engine()
                        if _sw and _sw.registry:
                            _code_analyzer.set_registry(_sw.registry)
                            # 分析后端核心代码
                            _backend_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "services")
                            _scenes = _code_analyzer.analyze_project(_backend_dir, max_files=10)
                            logger.info(f"✅ 代码场景分析完成: {len(_scenes)} 个场景")
                except Exception as _e:
                    logger.debug(f"ℹ️ 代码场景分析跳过: {_e}")
            _code_thread = _code_threading.Thread(target=_run_code_scene_init, daemon=True, name="code-scene-init")
            _code_thread.start()
            logger.info("📋 代码场景分析器初始化已提交到后台线程")
        except Exception as _code_init_e:
            logger.warning(f"⚠️ 代码场景分析器初始化失败: {_code_init_e}")

        # 初始化 WorldModelBridge
        _wm_bridge = get_world_model_bridge()
        if core_deps.SCENE_WORLD_AVAILABLE:
            _sw_engine = get_scene_world_engine()
            if _sw_engine and _sw_engine.registry:
                _wm_bridge.set_registry(_sw_engine.registry)
                logger.info("✅ WorldModelBridge 已绑定 SceneRegistry")
            else:
                logger.warning("⚠️ SceneRegistry 未就绪，WorldModelBridge 未绑定")

        logger.info(f"✅ 世界模型注册表激活完成: {len(_wm_registry.list_models())} 个模型已注册")
    except Exception as _wm_e:
        logger.warning(f"⚠️ 世界模型注册表激活失败: {_wm_e}")

    # ==================== 总图自动注册（全量扫描后端模块） ====================
    try:
        import urllib.request
        import json as _json
        import ast as _ast
        from pathlib import Path

        CRAFTSMAN_BASE = "http://localhost:8003"
        BACKEND_DIR = Path(__file__).parent

        # 先快速检查总图服务是否可用，避免数百次 HTTP 超时导致启动卡住
        _craftsman_available = False
        try:
            _test_req = urllib.request.Request(f"{CRAFTSMAN_BASE}/api/health", method="GET")
            with urllib.request.urlopen(_test_req, timeout=3) as _test_resp:
                if _test_resp.status == 200:
                    _craftsman_available = True
        except Exception:
            pass
        if not _craftsman_available:
            logger.info("ℹ️ 总图服务 (localhost:8003) 不可用，跳过全量扫描注册")
            raise RuntimeError("Craftsman service unavailable, skip master-map registration")

        # 扫描 backend 目录下的所有 .py 文件，排除测试和缓存
        scanned_modules = []
        for py_file in sorted(BACKEND_DIR.rglob("*.py")):
            rel_path = py_file.relative_to(BACKEND_DIR.parent.parent)  # 相对于 ai-half
            # 排除不需要注册的路径
            skip_patterns = [
                "/tests/", "/__pycache__/", "/.vite/", "/.ai_half_backups/",
                "/node_modules/", "/generated/", "/data/", "/docs/",
                "test_", "_test", "conftest", "__init__",
            ]
            skip = False
            for pat in skip_patterns:
                if pat in str(rel_path) or py_file.name.startswith("test_") or py_file.name == "__init__.py":
                    skip = True
                    break
            if skip:
                continue

            # 尝试解析文件，提取模块信息
            try:
                tree = _ast.parse(py_file.read_text(encoding="utf-8", errors="ignore"))
            except SyntaxError:
                continue

            # 提取类名作为模块标识
            class_names = [n.name for n in _ast.walk(tree) if isinstance(n, _ast.ClassDef)]
            func_names = [n.name for n in _ast.walk(tree) if isinstance(n, _ast.FunctionDef) and not n.name.startswith('_')]
            import_names = []
            for n in _ast.walk(tree):
                if isinstance(n, _ast.Import):
                    for alias in n.names:
                        import_names.append(alias.name)
                elif isinstance(n, _ast.ImportFrom):
                    if n.module:
                        import_names.append(n.module)

            # 生成模块 ID（使用相对路径作为唯一标识）
            module_id = str(rel_path).replace("/", ".").replace("\\", ".").replace(".py", "")
            # 取文件名（不含扩展名）作为简短名称
            name = py_file.stem

            # 提取模块职责描述（从模块文档字符串或第一个类的文档字符串）
            responsibility = ""
            if (isinstance(tree.body[0], _ast.Expr) and
                isinstance(tree.body[0].value, _ast.Constant) and
                isinstance(tree.body[0].value.value, str)):
                doc = tree.body[0].value.value
                responsibility = doc.strip().split('\n')[0][:200] if doc else ""

            if not responsibility and class_names:
                # 从第一个类的文档字符串提取
                for node in tree.body:
                    if isinstance(node, _ast.ClassDef) and node.body:
                        first_stmt = node.body[0]
                        if (isinstance(first_stmt, _ast.Expr) and
                            isinstance(first_stmt.value, _ast.Constant) and
                            isinstance(first_stmt.value.value, str)):
                            doc = first_stmt.value.value
                            responsibility = doc.strip().split('\n')[0][:200] if doc else ""
                            break

            if not responsibility:
                responsibility = f"{name} 模块"

            scanned_modules.append({
                "id": module_id,
                "name": name,
                "path": str(rel_path),
                "responsibility": responsibility,
                "status": "active",
                "tags": class_names[:5] if class_names else [name],
                "class_names": class_names,
                "import_names": import_names,
                "func_count": len(func_names),
            })

        # 注册模块到总图
        registered_count = 0
        for module in scanned_modules:
            try:
                module_data = {k: v for k, v in module.items() if k in ("id", "name", "path", "responsibility", "status", "tags")}
                body = _json.dumps(module_data).encode("utf-8")
                req = urllib.request.Request(
                    f"{CRAFTSMAN_BASE}/api/master-map/module",
                    data=body, method="POST"
                )
                req.add_header("Content-Type", "application/json")
                with urllib.request.urlopen(req, timeout=10) as resp:
                    result = _json.loads(resp.read().decode("utf-8"))
                    if result.get("success", False) or result.get("module_id"):
                        registered_count += 1
            except Exception as e:
                logger.debug(f"注册模块 {module['id']} 到总图失败: {e}")

        logger.info(f"✅ 总图全量扫描注册完成: {registered_count}/{len(scanned_modules)} 个模块已注册")

        # 基于 import 语句发现依赖关系
        dep_count = 0
        id_set = {m["id"] for m in scanned_modules}
        for module in scanned_modules:
            src_id = module["id"]
            for imp in module["import_names"]:
                for other_id in id_set:
                    if other_id != src_id and (other_id.endswith(imp) or imp.endswith(other_id) or other_id in imp):
                        try:
                            dep_data = {
                                "source_id": src_id, "target_id": other_id,
                                "dep_type": "depends_on",
                                "description": f"{module['name']} 导入 {other_id.split('.')[-1]}",
                                "weight": 1.0
                            }
                            body = _json.dumps(dep_data).encode("utf-8")
                            req = urllib.request.Request(
                                f"{CRAFTSMAN_BASE}/api/master-map/dependency",
                                data=body, method="POST"
                            )
                            req.add_header("Content-Type", "application/json")
                            with urllib.request.urlopen(req, timeout=10) as resp:
                                dep_count += 1
                        except Exception:
                            pass
                        break

        logger.info(f"✅ 总图依赖自动发现完成: {dep_count} 个依赖已注册")

        # ==================== 接口契约自动发现 ====================
        # 重新扫描所有 .py 文件，提取 FastAPI 路由装饰器作为接口契约
        interface_count = 0
        for py_file in sorted(BACKEND_DIR.rglob("*.py")):
            skip_patterns = [
                "/tests/", "/__pycache__/", "/.vite/", "/.ai_half_backups/",
                "/node_modules/", "/generated/", "/data/", "/docs/",
            ]
            skip = False
            for pat in skip_patterns:
                if pat in str(py_file):
                    skip = True
                    break
            if skip or py_file.name.startswith("test_") or py_file.name == "__init__.py":
                continue

            try:
                tree = _ast.parse(py_file.read_text(encoding="utf-8", errors="ignore"))
            except SyntaxError:
                continue

            # 检测文件是否包含 FastAPI 路由装饰器
            has_router = False
            for node in _ast.walk(tree):
                if isinstance(node, _ast.Call) and isinstance(node.func, _ast.Attribute):
                    attr_name = node.func.attr
                    if attr_name in ("get", "post", "put", "delete", "patch", "websocket"):
                        # 检查调用者是否是 router 或 app
                        if isinstance(node.func.value, _ast.Name):
                            caller = node.func.value.id
                            if caller in ("router", "app", "master_map_router",
                                          "system_router", "chat_router", "openai_router",
                                          "v1_router"):
                                has_router = True
                                break

            if not has_router:
                continue

            # 提取所有路由定义
            rel_path = py_file.relative_to(BACKEND_DIR.parent.parent)
            module_id = str(rel_path).replace("/", ".").replace("\\", ".").replace(".py", "")

            for node in _ast.walk(tree):
                if not isinstance(node, _ast.Call) or not isinstance(node.func, _ast.Attribute):
                    continue
                attr_name = node.func.attr
                if attr_name not in ("get", "post", "put", "delete", "patch", "websocket"):
                    continue
                if not isinstance(node.func.value, _ast.Name):
                    continue
                caller = node.func.value.id
                if caller not in ("router", "app", "master_map_router",
                                  "system_router", "chat_router", "openai_router",
                                  "v1_router"):
                    continue

                # 提取路由路径
                endpoint = ""
                if node.args and isinstance(node.args[0], _ast.Constant) and isinstance(node.args[0].value, str):
                    endpoint = node.args[0].value

                # 提取描述（从函数文档字符串）
                description = ""
                # 查找装饰器对应的函数定义
                for item in tree.body:
                    if isinstance(item, _ast.FunctionDef):
                        for deco in item.decorator_list:
                            if isinstance(deco, _ast.Call) and isinstance(deco.func, _ast.Attribute):
                                if deco.func.attr == attr_name and deco.args:
                                    if isinstance(deco.args[0], _ast.Constant) and isinstance(deco.args[0].value, str):
                                        if deco.args[0].value == endpoint:
                                            if (item.body and isinstance(item.body[0], _ast.Expr) and
                                                isinstance(item.body[0].value, _ast.Constant) and
                                                isinstance(item.body[0].value.value, str)):
                                                doc = item.body[0].value.value
                                                description = doc.strip().split('\n')[0][:200]
                                            break

                if not endpoint:
                    continue

                method = attr_name.upper()

                try:
                    interface_data = {
                        "module_id": module_id,
                        "endpoint": endpoint,
                        "method": method,
                        "description": description or f"{method} {endpoint}",
                        "version": "1.0.0",
                        "response_type": "json",
                        "params": {},
                    }
                    body = _json.dumps(interface_data).encode("utf-8")
                    req = urllib.request.Request(
                        f"{CRAFTSMAN_BASE}/api/master-map/interface",
                        data=body, method="POST"
                    )
                    req.add_header("Content-Type", "application/json")
                    with urllib.request.urlopen(req, timeout=10) as resp:
                        interface_count += 1
                except Exception:
                    pass

        logger.info(f"✅ 总图接口契约自动发现完成: {interface_count} 个接口已注册")

        # ==================== 矛盾自动检测与注册 ====================
        contradiction_count = 0

        # 矛盾1：模块无接口（大量模块没有 API 端点）
        if registered_count > 0 and interface_count == 0:
            try:
                con_data = {
                    "contradiction_type": "missing_interfaces",
                    "description": f"所有 {registered_count} 个模块均未注册接口契约，系统缺乏可观测性和可访问性",
                    "involved_modules": [m["id"] for m in scanned_modules[:5]],
                    "severity": "high",
                    "status": "open",
                }
                body = _json.dumps(con_data).encode("utf-8")
                req = urllib.request.Request(
                    f"{CRAFTSMAN_BASE}/api/master-map/contradiction",
                    data=body, method="POST"
                )
                req.add_header("Content-Type", "application/json")
                with urllib.request.urlopen(req, timeout=10) as resp:
                    contradiction_count += 1
            except Exception:
                pass

        # 矛盾2：依赖密度过低
        if registered_count > 1 and dep_count < registered_count * 0.5:
            try:
                con_data = {
                    "contradiction_type": "low_dependency_density",
                    "description": f"依赖密度偏低（{dep_count} 依赖 / {registered_count} 模块），可能存在孤立模块",
                    "involved_modules": [m["id"] for m in scanned_modules[:3]],
                    "severity": "medium",
                    "status": "open",
                }
                body = _json.dumps(con_data).encode("utf-8")
                req = urllib.request.Request(
                    f"{CRAFTSMAN_BASE}/api/master-map/contradiction",
                    data=body, method="POST"
                )
                req.add_header("Content-Type", "application/json")
                with urllib.request.urlopen(req, timeout=10) as resp:
                    contradiction_count += 1
            except Exception:
                pass

        # 矛盾3：接口碎片化（接口数远超模块数）
        if registered_count > 0 and interface_count > registered_count * 3:
            try:
                con_data = {
                    "contradiction_type": "interface_fragmentation",
                    "description": f"接口数量 ({interface_count}) 远超模块数量 ({registered_count}) 的 3 倍，可能存在接口碎片化",
                    "involved_modules": [],
                    "severity": "low",
                    "status": "open",
                }
                body = _json.dumps(con_data).encode("utf-8")
                req = urllib.request.Request(
                    f"{CRAFTSMAN_BASE}/api/master-map/contradiction",
                    data=body, method="POST"
                )
                req.add_header("Content-Type", "application/json")
                with urllib.request.urlopen(req, timeout=10) as resp:
                    contradiction_count += 1
            except Exception:
                pass

        if contradiction_count > 0:
            logger.info(f"✅ 总图矛盾自动检测完成: {contradiction_count} 个矛盾已注册")

    except Exception as e:
        logger.warning(f"⚠️ 总图全量扫描注册失败: {e}")

    # ==================== 初始化知识世界模型（KWM）- 后台异步 ====================
    import threading as _bg_threading
    def _run_bg_init():
        """后台执行耗时的 KWM 初始化、质量评估、载体标注"""
        try:
            import psycopg2
            from psycopg2.extras import RealDictCursor
            import json as _json
            from knowledge_world_model import get_kwm

            conn = psycopg2.connect("postgresql://jiaogenlin@localhost/usrp", cursor_factory=RealDictCursor)
            cur = conn.cursor()
            cur.execute("SELECT id, name, carrier_type, description, quality_score, confidence, data FROM carrier_cache ORDER BY quality_score DESC")
            rows = cur.fetchall()
            conn.close()

            carriers = []
            for row in rows:
                try:
                    data = _json.loads(row['data']) if isinstance(row['data'], str) else row['data']
                    qs = row['quality_score'] or data.get('quality_score', 0.5)
                    cf = row['confidence'] or data.get('confidence', 0.5)
                    carriers.append({
                        'carrier_id': row['id'], 'name': row['name'],
                        'carrier_type': row['carrier_type'] or data.get('carrier_type', 'code_snippet'),
                        'description': row['description'] or data.get('description', ''),
                        'intent': data.get('intent', ''), 'context': data.get('context', ''),
                        'parameters': data.get('params', []), 'programs': data.get('programs', {}),
                        'quality_score': float(qs) if qs else 0.5,
                        'confidence': float(cf) if cf else 0.5,
                        'metadata': data.get('metadata', {}), 'tags': data.get('tags', []),
                        'coordinates': data.get('coordinates', {}), 'layer': data.get('layer', ''),
                        'scene_transform': data.get('scene_transform', {}),
                        'executable_type': data.get('executable_type', 'reference'),
                        'prerequisites': data.get('prerequisites', []),
                        'following_carriers': data.get('following_carriers', []),
                        'semantic_links': data.get('semantic_links', []),
                        # 质量评估关键字段（之前缺失导致 content_quality=0）
                        'content': data.get('content', ''),
                        'code': data.get('code', ''),
                        'domain': data.get('domain', ''),
                        'keywords': data.get('keywords', []),
                        'source': data.get('source', ''),
                        'carrier_category': data.get('carrier_category', ''),
                    })
                except Exception:
                    continue

            kwm = get_kwm()
            kwm.initialize(carriers)
            stats = kwm.get_statistics()
            logger.info(f"✅ [后台] KWM 自动初始化完成: {stats.get('total_carriers',0)} 载体, {stats.get('total_connections',0)} 连接")

            # 自动标注场景变换
            try:
                from scene_encoder import get_scene_transformer
                transformer = get_scene_transformer()
                scene_result = transformer.annotate_all(carriers)
                if scene_result.get("annotated", 0) > 0:
                    logger.info(f"✅ [后台] 场景变换自动标注: {scene_result['annotated']} 条新增标注")
            except Exception as e:
                logger.debug(f"ℹ️ [后台] 场景变换自动标注: {e}")

            # 自动质量评估
            try:
                from carrier_quality_engine import get_quality_engine
                engine = get_quality_engine()
                report = engine.assess_all()
                if report.assessed_carriers > 0:
                    logger.info(f"✅ [后台] 质量评估完成: {report.assessed_carriers} 载体, 平均分 {report.avg_overall}")
                    try:
                        qc = psycopg2.connect("postgresql://jiaogenlin@localhost/usrp", cursor_factory=RealDictCursor)
                        qcur = qc.cursor()
                        updated = 0
                        for cid, score in engine._scores.items():
                            qcur.execute(
                                "UPDATE carrier_cache SET quality_score = %s, updated_at = NOW() WHERE id = %s",
                                (score.overall / 100.0, cid),
                            )
                            updated += 1
                            if updated % 500 == 0:
                                qc.commit()
                        qc.commit()
                        qcur.close()
                        qc.close()
                        logger.info(f"✅ [后台] 质量评分写回数据库: {updated} 条")
                    except Exception as e:
                        logger.debug(f"ℹ️ [后台] 质量评分写回: {e}")
            except Exception as e:
                logger.debug(f"ℹ️ [后台] 自动质量评估: {e}")

            # 自动载体标注
            try:
                from carrier_annotator import get_annotator
                annotator = get_annotator()
                r = annotator.annotate_all()
                if r.get("annotated", 0) > 0:
                    logger.info(f"✅ [后台] 载体自动标注完成: {r['annotated']} 已标注（限制200个）")
            except Exception as e:
                logger.debug(f"ℹ️ [后台] 载体自动标注: {e}")

        except Exception as e:
            logger.debug(f"ℹ️ [后台] KWM 初始化异常: {e}")

    _bg_thread = _bg_threading.Thread(target=_run_bg_init, daemon=True, name="bg-kwm-init")
    _bg_thread.start()
    logger.info("📋 KWM 初始化已提交到后台线程（HTTP 服务可先启动）")

    # ==================== 初始化自动管线调度器 ====================
    try:
        logger.info("📋 开始导入 auto_pipeline_scheduler...")
        from auto_pipeline_scheduler import init_default_pipeline
        logger.info("📋 导入成功，开始 init_default_pipeline()...")
        scheduler = init_default_pipeline()
        # 将耗时管线延迟到后台启动（不阻塞 HTTP 服务）
        _slow_stages = ["build_connections", "sync_quality", "auto_fill",
                        "synthesis_pipeline", "auto_perception", "perception_synthesis_cycle"]
        for _slow_stage in _slow_stages:
            _stage = scheduler.get_stage(_slow_stage)
            if _stage:
                _stage.next_run = datetime.now() + timedelta(seconds=120)  # 延迟 2 分钟后首次运行
                logger.info(f"📋 {_slow_stage} 延迟启动 (+120s)")
        logger.info("📋 init_default_pipeline() 成功，开始 scheduler.start()...")
        scheduler.start()
        core_deps.pipeline_scheduler = scheduler
        logger.info("✅ 自动管线调度器初始化完成（13 个阶段）")
    except Exception as e:
        logger.warning(f"⚠️ 自动管线调度器初始化失败: {e}")

    # 启动自动反射引擎
    try:
        from auto_reflex_engine import get_reflex_engine
        reflex = get_reflex_engine()
        reflex.start()
        core_deps.reflex_engine = reflex
        logger.info("✅ 自动反射引擎已启动")
    except Exception as e:
        logger.warning(f"⚠️ 自动反射引擎启动失败: {e}")

    # 直接启动 CRS 循环（不依赖自动恢复的 API 调用）
    # CRS 循环中同步 urlopen 调用会阻塞 asyncio 事件循环导致 HTTP 无响应。
    # 使用线程池隔离 CRS 循环，避免阻塞主事件循环。
    try:
        if controller and not controller._running and not os.environ.get("CRS_NO_AUTO_START"):
            logger.info("🚀 在独立线程中启动 CRS 认知循环...")
            controller.set_heartbeat_enabled(True)
            import asyncio
            import threading
            def _run_crs_in_thread():
                loop = asyncio.new_event_loop()
                asyncio.set_event_loop(loop)
                try:
                    # 先用 run_until_complete 启动控制器
                    loop.run_until_complete(controller.start_background())
                    # 然后保持事件循环运行，让后台任务得以执行
                    loop.run_forever()
                except Exception as e:
                    logger.warning(f"⚠️ CRS 线程异常: {e}")
                finally:
                    loop.close()
            t = threading.Thread(target=_run_crs_in_thread, daemon=True, name="crs-loop")
            t.start()
            logger.info("✅ CRS 认知循环已在独立线程中启动")
    except Exception as _crs_direct:
        logger.warning(f"⚠️ CRS 直接启动失败: {_crs_direct}")

    # 自动恢复上次打开的项目
    try:
        _last_project = None
        _persist_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "persistence")
        _project_state_file = os.path.join(_persist_dir, "last_project.json")
        if os.path.exists(_project_state_file):
            try:
                with open(_project_state_file, "r") as _pf:
                    _pd = json.load(_pf)
                _last_project = _pd.get("project_path")
            except Exception:
                pass
        if _last_project and os.path.isdir(_last_project):
            logger.info(f"📂 恢复上次项目: {_last_project}")
            # 使用 /api/crs/project/set-current 相同的逻辑
            from routes.crs_routes import set_current_project
            await set_current_project(_last_project)
            logger.info(f"✅ 项目已恢复: {_last_project}")
        else:
            logger.info("📂 没有需要恢复的上次项目")
    except Exception as _proj_e:
        logger.warning(f"⚠️ 项目恢复失败: {_proj_e}")

    # 启动任务系统
    try:
        from services.fusion.task_queue import start_task_loop
        start_task_loop()
        logger.info("✅ 任务系统已启动")
    except Exception as _task_e:
        logger.warning(f"⚠️ 任务系统启动失败: {_task_e}")

    # 恢复持久化任务
    try:
        from services.fusion.task_persistence import get_task_persistence
        _tp = get_task_persistence()
        if _tp.load():
            _pending = _tp.get_pending_tasks()
            if _pending:
                logger.info(f"📋 恢复 {len(_pending)} 个未完成任务")
            _stats = _tp.get_summary_stats()
            logger.info(f"📊 任务历史统计: {_stats['total_tasks']} 条记录")
    except Exception as _tp_e:
        logger.debug(f"任务持久化加载跳过: {_tp_e}")

    # 初始化适配器注册中心
    try:
        from core.adapter_registry import init_adapter_registry
        _adapter_count = init_adapter_registry()
        logger.info(f"✅ 适配器注册中心已初始化: {_adapter_count} 个适配器")
    except Exception as _adp_e:
        logger.warning(f"⚠️ 适配器注册中心初始化失败: {_adp_e}")

    # 初始化告警管理器
    try:
        from alert_manager import get_alert_manager
        _alert_mgr = get_alert_manager()
        logger.info("✅ 告警管理器已初始化")
    except Exception as _alert_e:
        logger.warning(f"⚠️ 告警管理器初始化失败: {_alert_e}")

    # 启动主动建议引擎自动触发
    try:
        from suggestion_engine import start_auto_trigger
        start_auto_trigger()
        logger.info("✅ 主动建议引擎自动触发已启动")
    except Exception as _sug_e:
        logger.warning(f"⚠️ 主动建议引擎自动触发启动失败: {_sug_e}")

    # 启动 NLSceneLearner（自主 NL↔Scene 学习引擎）
    try:
        from services.fusion.nl_scene_learner import get_nl_scene_learner
        _learner = get_nl_scene_learner()
        if _learner.initialize():
            import asyncio
            asyncio.ensure_future(_learner.start())
            logger.info("✅ NLSceneLearner 自主学习引擎已启动")
    except Exception as _learn_e:
        logger.warning(f"⚠️ NLSceneLearner 启动失败: {_learn_e}")

    # 启动 MultimodalSceneGateway 自动多模态感知（G3）
    try:
        from core.scene_world.multimodal_gateway import get_multimodal_gateway
        _gateway = get_multimodal_gateway()
        import asyncio
        asyncio.ensure_future(_gateway.auto_perceive_loop(interval=180.0))
        logger.info("✅ MultimodalSceneGateway 多模态自动感知已启动 (间隔=180s)")
    except Exception as _gw_e:
        logger.warning(f"⚠️ MultimodalSceneGateway 启动失败: {_gw_e}")

    # 启动场景质量治理器定期任务（H2）
    try:
        from core.scene_world.quality_governor import get_quality_governor
        _governor = get_quality_governor()
        import asyncio
        asyncio.ensure_future(_governor.periodic_governance(interval=300.0))
        logger.info("✅ SceneQualityGovernor 定期治理已启动 (间隔=300s)")
    except Exception as _gv_e:
        logger.warning(f"⚠️ SceneQualityGovernor 启动失败: {_gv_e}")

    # 启动知识载体质量治理器定期任务（H3）
    try:
        from core.scene_world.carrier_quality_governor import get_carrier_quality_governor
        _cgov = get_carrier_quality_governor()
        import asyncio
        asyncio.ensure_future(_cgov.periodic_governance(interval=600.0))
        logger.info("✅ CarrierQualityGovernor 定期治理已启动 (间隔=600s)")
    except Exception as _cgv_e:
        logger.warning(f"⚠️ CarrierQualityGovernor 启动失败: {_cgv_e}")

    # 启动 AutoRepairModule 自动修复轮询（I1）
    try:
        from auto_repair_module import get_repair_module
        from master_map_client import MasterMapClient
        from self_improvement_engine import SelfImprovementEngine
        _repair_module = get_repair_module()
        _repair_client = MasterMapClient()
        _repair_engine = SelfImprovementEngine(master_map_client=_repair_client)
        _repair_module.initialize(_repair_engine, _repair_client)
        import asyncio
        asyncio.ensure_future(_repair_module.start_polling(interval=120))
        logger.info("✅ AutoRepairModule 自动修复轮询已启动 (间隔=120s)")
    except Exception as _rep_e:
        logger.warning(f"⚠️ AutoRepairModule 启动失败: {_rep_e}")

    # 启动 SceneTreeBuilder（凝练树自动构建引擎）
    try:
        from services.fusion.scene_tree_builder import get_scene_tree_builder
        _tree_builder = get_scene_tree_builder()
        if _tree_builder.initialize():
            import asyncio
            asyncio.ensure_future(_tree_builder.start())
            logger.info("✅ SceneTreeBuilder 凝练树构建引擎已启动")
    except Exception as _tree_e:
        logger.warning(f"⚠️ SceneTreeBuilder 启动失败: {_tree_e}")

    # ==================== 同步模块可用性标志 ====================
    # 根据 lifespan 中实际初始化结果更新 module_flags
    import core.deps.module_flags as _mf
    _mf.COLLABORATIVE_AVAILABLE = core_deps.collaborative_system is not None
    _mf.FRACTAL_AVAILABLE = core_deps.fractal_model is not None
    _mf.CARRIER_AVAILABLE = core_deps.carrier_generator is not None
    _mf.TOOLS_AVAILABLE = core_deps.function_executor is not None
    _mf.TRANSACTION_MANAGER_AVAILABLE = core_deps.transaction_manager is not None
    _mf.HEARTBEAT_INTERFACE_AVAILABLE = core_deps.heartbeat_interface is not None
    _mf.WORKFLOW_AVAILABLE = core_deps.workflow_orchestrator is not None
    _mf.SIMPLIFIED_AVAILABLE = core_deps.fallback_system is not None
    _mf.CONSCIOUS_REASONING_AVAILABLE = _crs_controller_instance is not None
    _mf.YOLO_EXECUTOR_AVAILABLE = core_deps.yolo_executor_instance is not None
    _mf.COMPUTER_LANGUAGE_AVAILABLE = core_deps.computer_language_adapter is not None
    _mf.KNOWLEDGE_PERSISTENCE_AVAILABLE = core_deps.knowledge_persistence is not None
    _active = sum(1 for k in dir(_mf) if k.endswith("_AVAILABLE") and getattr(_mf, k) is True)
    _total = sum(1 for k in dir(_mf) if k.endswith("_AVAILABLE"))
    logger.info(f"📊 模块标志同步完成: {_active}/{_total} 个模块可用")

    # ==================== 初始化知识生产管线（后台异步，延迟启动） ====================
    try:
        from core.scene_world.knowledge_production_pipeline import get_knowledge_production_pipeline
        _kp = get_knowledge_production_pipeline()
        from core.scene_world.engine import get_scene_world_engine
        _sw = get_scene_world_engine()
        if _sw and _sw.is_initialized():
            _kp.set_synthesis(_sw.synthesis)
            # 后台异步执行首次批量生产（延迟5秒启动，错开CRS启动峰值）
            import threading as _kp_threading
            import time as _kp_time
            def _run_kp_init():
                _kp_time.sleep(5)  # 延迟5秒，让CRS先启动
                try:
                    _apps_snapshot = list(_sw.synthesis.list_applications())
                    _total = len(_apps_snapshot)
                    _max_produce = min(10, _total)
                    _results = []
                    _produced_count = 0
                    for _app in _apps_snapshot:
                        if _produced_count >= _max_produce:
                            logger.info(f"ℹ️ 知识生产管线初始化达到上限({_max_produce})，剩余{_total - _produced_count}个延迟到CRS循环中生产")
                            break
                        if _app.app_id in _kp._produced_carrier_ids:
                            continue
                        _result = _kp.produce_from_application(_app)
                        _results.append(_result)
                        if _result and _result.get('success'):
                            _produced_count += 1
                        # 每处理5个应用休眠0.5秒，降低CPU峰值
                        if _produced_count > 0 and _produced_count % 5 == 0:
                            _kp_time.sleep(0.5)
                    _success = sum(1 for r in _results if r and r.get('success'))
                    logger.info(f"✅ 知识生产管线初始化完成: {_success}/{_produced_count} 个应用已生产 (总数{_total})")
                except Exception as _e:
                    logger.debug(f"ℹ️ 知识生产管线后台初始化异常: {_e}")
            _kp_thread = _kp_threading.Thread(target=_run_kp_init, daemon=True, name="kp-init")
            _kp_thread.start()
            logger.info("📋 知识生产管线初始化已提交到后台线程（延迟5秒启动，上限10个，其余按需生产）")
        else:
            logger.info("ℹ️ 场景世界模型未就绪，知识生产管线延迟初始化")
    except Exception as _kp_e:
        logger.warning(f"⚠️ 知识生产管线初始化失败: {_kp_e}")

    # ==================== 阶段五: 世界模型场景 → CSM 桥接 ====================
    try:
        import threading as _bridge_threading
        import time as _bridge_time
        def _run_bridge():
            _bridge_time.sleep(20)  # 延迟20秒，确保 CSM 引擎和知识管线已就绪
            try:
                from services.scene_code.scene_world_bridge import register_scene_blueprints
                count = register_scene_blueprints()
                logger.info(f"🌉 世界模型→CSM 桥接完成: {count} 个场景蓝图已注册")
            except Exception as _be:
                logger.warning(f"⚠️ 桥接注册失败: {_be}")
        _bridge_thread = _bridge_threading.Thread(target=_run_bridge, daemon=True, name="scene-bridge")
        _bridge_thread.start()
    except Exception as _bridge_err:
        logger.warning(f"⚠️ 桥接线程启动失败: {_bridge_err}")

    # ==================== 初始化载体图谱适配器（后台异步，延迟启动） ====================
    try:
        from core.scene_world.carrier_kg_adapter import get_carrier_kg_adapter
        _ckg = get_carrier_kg_adapter()
        import threading as _ckg_threading
        import time as _ckg_time
        def _run_ckg_init():
            _ckg_time.sleep(15)  # 延迟15秒，错开kp-init的高峰
            try:
                _produced = _kp.get_produced_ids() if '_kp' in dir() else []
                if _produced:
                    from core.scene_world.app_to_carrier import get_app_to_carrier_converter
                    _conv = get_app_to_carrier_converter()
                    with _ckg.batch_import():
                        for _cid in _produced:
                            _carrier = _conv.get_carrier(_cid)
                            if _carrier:
                                _cb = _carrier.to_carrier_base()
                                _ckg.add_from_carrier_base(_cb)
                        _rel_count = _ckg.discover_all_relations()
                    logger.info(f"✅ 载体图谱适配器初始化完成: {_ckg.count_nodes()} 节点, {_rel_count} 关系")
                else:
                    logger.info("ℹ️ 无已生产载体，载体图谱适配器延迟初始化")
            except Exception as _e:
                logger.debug(f"ℹ️ 载体图谱适配器初始化跳过: {_e}")
        _ckg_thread = _ckg_threading.Thread(target=_run_ckg_init, daemon=True, name="ckg-init")
        _ckg_thread.start()
        logger.info("📋 载体图谱适配器初始化已提交到后台线程")
    except Exception as _ckg_init_e:
        logger.warning(f"⚠️ 载体图谱适配器初始化失败: {_ckg_init_e}")

    # ==================== PostgreSQL 历史知识融合（后台异步，延迟启动） ====================
    try:
        from core.scene_world.knowledge_production_pipeline import get_knowledge_production_pipeline
        _pg_pipeline = get_knowledge_production_pipeline()
        import threading as _pg_threading
        import time as _pg_time
        
        def _run_pg_import():
            _pg_time.sleep(25)  # 延迟25秒，错开kp-init和ckg-init的高峰
            try:
                r = _pg_pipeline.import_from_postgresql(max_count=500)
                if r and r.get("success"):
                    logger.info(f"✅ PostgreSQL 历史知识融合完成: 导入{r.get('imported',0)}条, 发现{r.get('relations_found',0)}条关系")
                else:
                    logger.info(f"ℹ️ PostgreSQL 历史知识融合跳过")
            except Exception as e:
                logger.info(f"ℹ️ PostgreSQL 历史知识融合失败: {e}")
        _pg_t = _pg_threading.Thread(target=_run_pg_import, daemon=True, name="pg-import")
        _pg_t.start()
        
        def _run_build_links():
            _pg_time.sleep(35)  # 延迟35秒，最后执行
            try:
                r = _pg_pipeline.build_knowledge_scene_links(max_domains=20)
                if r and r.get("success"):
                    logger.info(f"✅ 知识→场景关联建立完成: 创建{r.get('scenes_created',0)}个场景")
            except Exception as e:
                logger.info(f"ℹ️ 知识→场景关联跳过: {e}")
        _link_t = _pg_threading.Thread(target=_run_build_links, daemon=True, name="pg-links")
        _link_t.start()
        
        logger.info("📋 PostgreSQL 历史知识融合已提交到后台线程")
    except Exception as _pg_e:
        logger.info(f"ℹ️ PostgreSQL 历史知识融合跳过: {_pg_e}")

    # ==================== 初始化场景知识图谱同步监听器 ====================
    try:
        from core.scene_world.scene_kg_adapter import (
            get_scene_kg_adapter, get_scene_kg_sync_listener,
        )
        _ska = get_scene_kg_adapter()
        # 关联 SceneRegistry
        try:
            from core.scene_world.engine import get_scene_world_engine
            _sw = get_scene_world_engine()
            if _sw and _sw.is_initialized():
                _ska.set_registry(_sw.registry)
                # 启动同步监听器
                _skl = get_scene_kg_sync_listener(_ska)
                _skl.start()
                # 执行首次批量同步
                _sync_result = _ska.sync_registry_to_graph()
                logger.info(f"✅ 场景知识图谱同步监听器已启动: {_sync_result.get('synced', 0)} 个场景已同步")
        except Exception as _sk_e:
            logger.debug(f"ℹ️ 场景知识图谱同步初始化跳过: {_sk_e}")
    except Exception as _ska_e:
        logger.warning(f"⚠️ 场景知识图谱同步监听器初始化失败: {_ska_e}")

    # ==================== 初始化载体→场景反馈监听器 ====================
    try:
        from core.scene_world.carrier_scene_sync import (
            get_carrier_scene_sync_manager, get_carrier_to_scene_feedback,
        )
        _csm = get_carrier_scene_sync_manager()
        try:
            from core.scene_world.engine import get_scene_world_engine
            _sw = get_scene_world_engine()
            if _sw and _sw.is_initialized():
                _csm.set_registry(_sw.registry)
                _csm.set_synthesis(_sw.synthesis)
                # 从已有应用建立映射
                _csm.sync_all_from_applications()
        except Exception:
            pass
        _csf = get_carrier_to_scene_feedback(_csm)
        _csf.start()
        logger.info("✅ 载体→场景反馈监听器已启动")
    except Exception as _csf_e:
        logger.warning(f"⚠️ 载体→场景反馈监听器初始化失败: {_csf_e}")

    logger.info("✅ 所有初始化完成，准备监听请求")
    yield
    logger.info("🛑 统一 API 服务关闭")

    # 停止管线调度器
    try:
        if hasattr(core_deps, 'pipeline_scheduler') and core_deps.pipeline_scheduler:
            core_deps.pipeline_scheduler.stop()
            logger.info("✅ 自动管线调度器已停止")
    except Exception as e:
        logger.warning(f"⚠️ 自动管线调度器停止失败: {e}")

app = FastAPI(
    title="探索式开发平台 - 统一 API",
    version="3.0.0",
    lifespan=lifespan,
)

# ==================== 健康检查端点（已移至 routes/health_routes.py） ====================
# 以下端点已迁移到 routes/health_routes.py 中：
#   GET /api/health -> api_health()
#   GET /api/system/health-check -> system_health_check()
#   GET /api/system/health -> get_system_health()
#   GET /api/system/health-score -> get_system_health_score()

# 根路径端点保留在 app 级别（无法通过 prefix="/api" 的 router 注册）
@app.get("/")
async def root():
    """根路径 - 服务状态"""
    return {
        "service": "探索式开发平台 - 统一 API",
        "version": "3.0.0",
        "status": "running",
        "timestamp": datetime.utcnow().isoformat(),
    }


# ============ 知识操作系统 API ============

@app.get("/api/knowledge/dashboard")
async def knowledge_dashboard():
    """知识操作系统控制面板数据"""
    try:
        import sys, os
        _sc_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "services", "scene_code")
        if _sc_path not in sys.path:
            sys.path.insert(0, _sc_path)
        from carrier_store import CarrierStore
        store = CarrierStore()
        store.load_all()
        st = store.stats()
        
        # 维度得分
        try:
            from expert_scene_space import ExpertSceneSpace
            space = ExpertSceneSpace()
            domain_data = space.scan()
        except Exception:
            domain_data = {}
        
        domain_scores = {}
        for dom, dims in domain_data.items():
            scores = {}
            for dk, dv in dims.items():
                if isinstance(dv, dict) and "score" in dv:
                    scores[dk] = round(dv["score"], 2)
                elif isinstance(dv, dict) and "raw" in dv:
                    scores[dk] = dv["raw"]
            avg = sum(s for s in scores.values()) / len(scores) if scores else 0
            domain_scores[dom] = {"dims": scores, "overall": round(avg, 2)}
        
        return {
            "total_carriers": st["total_carriers"],
            "domains": st["domains_count"],
            "avg_confidence": round(st["avg_confidence"], 3),
            "by_domain": st["by_domain"],
            "by_source": st["by_source"],
            "by_type": st["by_type"],
            "domain_scores": domain_scores,
            "index_updated": st["index_updated"],
        }
    except Exception as e:
        return {"error": str(e), "total_carriers": 0}


# ============ KOS 跨域发现 API ============

@app.get("/api/kos/discoveries")
async def kos_discoveries():
    """KOS 跨域发现数据"""
    try:
        import json, os
        log_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "data", "persistence", "cross_os_discoveries.json")
        if not os.path.exists(log_path):
            return {"discoveries": [], "total": 0, "resolved": 0, "pending": 0, "error": "no_database"}
        with open(log_path) as f:
            data = json.load(f)
        return {
            "discoveries": data.get("discoveries", []),
            "total": data.get("total", 0),
            "resolved": data.get("resolved", 0),
            "verified": data.get("verified", 0),
            "pending": data.get("total", 0) - data.get("resolved", 0),
            "generated_at": data.get("generated_at"),
        }
    except Exception as e:
        return {"discoveries": [], "total": 0, "error": str(e)}


@app.get("/api/kos/os-status")
async def kos_os_status():
    """KOS OS 族状态"""
    try:
        import sys, os, json, glob
        _proj_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        _carrier_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                     "data", "persistence", "knowledge_carrier")
        # Count carriers per OS
        counts = {"naturalos": 0, "sceneos": 0, "patentos": 0, "cognios": 0, "medos": 0, "practiceos": 0}
        for fpath in glob.glob(os.path.join(_carrier_dir, "carrier_*.json")):
            fname = os.path.basename(fpath)
            if "arxiv_" in fname or "pubmed_" in fname or "dosing_" in fname or "cooking_" in fname or "medical_" in fname:
                counts["naturalos"] += 1
            elif "scene_" in fname or "gis_" in fname or "globe_" in fname or "cesium_" in fname or "deck_" in fname or "maplibre_" in fname:
                counts["sceneos"] += 1
            elif "patent_" in fname:
                counts["patentos"] += 1
            elif "consciousness_" in fname or "crs_" in fname or "philosophy_" in fname:
                counts["cognios"] += 1
        # MedOS 载体位于项目根 knowledge_carriers/medos/ 子目录
        _medos_dir = os.path.join(_proj_root, "knowledge_carriers", "medos")
        if os.path.isdir(_medos_dir):
            counts["medos"] = len(glob.glob(os.path.join(_medos_dir, "carrier_*.json")))
        # PracticeOS 载体位于项目根 knowledge_carriers/practiceos/ 子目录
        _practiceos_dir = os.path.join(_proj_root, "knowledge_carriers", "practiceos")
        if os.path.isdir(_practiceos_dir):
            counts["practiceos"] = len(glob.glob(os.path.join(_practiceos_dir, "carrier_*.json")))
        return {
            "carrier_counts": counts,
            "total_carriers": sum(counts.values()),
            "oses": [
                {"id": "naturalos", "name": "NaturalOS", "status": "active", "carriers": counts["naturalos"], "sosg": 4, "cli": "naturalos_discovery.py"},
                {"id": "practiceos", "name": "PracticeOS", "status": "active", "carriers": counts["practiceos"], "sosg": 4, "cli": "practice_density_scanner.py"},
                {"id": "medos", "name": "MedOS", "status": "active", "carriers": counts["medos"], "sosg": 4, "cli": "medos_api.py", "endpoints": ["/api/medos/program", "/api/medos/longevity"]},
                {"id": "sceneos", "name": "SceneOS", "status": "active", "carriers": counts["sceneos"], "sosg": 3, "cli": "scene_os_*.js"},
                {"id": "patentos", "name": "PatentOS", "status": "active", "carriers": counts["patentos"], "sosg": 3, "cli": "patentos_cli.py"},
                {"id": "cognios", "name": "CogniOS", "status": "legacy", "carriers": counts["cognios"], "sosg": 2, "cli": "crs_science_driver.py"},
            ],
            "planned": [{"id": o, "name": o.capitalize() + "OS", "status": "planned", "sosg": 4} for o in ["financeos", "eduos", "energyos"]],
        }
    except Exception as e:
        return {"error": str(e)}


# ════════════════════ KOS 机器科学改进 API ════════════════════

@app.post("/api/kos/machine-science/full-loop")
async def kos_machine_science_full_loop(request: Request):
    """KOS 机器科学完整闭环：LLM筛选实质矛盾 → 实验设计 → 模拟 → 消解 → 注册

    这是三步改进的整合：修 L4 断点 + LLM 矛盾筛选 + 锚点验证。
    Body: {top_n: 1, use_anchor: true}
    """
    try:
        body = {}
        try:
            body = await request.json()
        except Exception:
            pass
        top_n = int(body.get("top_n", 1))
        use_anchor = bool(body.get("use_anchor", True))

        from services.scene_code.kos_world_bridge import KOSWorldBridge
        bridge = KOSWorldBridge()

        # 1. LLM 筛选实质矛盾 → 完整闭环
        result = bridge.run_full_loop(top_n_contradictions=top_n)

        # 2. 可选：锚点导向验证（让预测朝可验证方向收敛）
        anchor_result = {}
        if use_anchor and result.get("status") == "completed":
            anchor_result = bridge.run_anchor_guided_discovery(limit=3)

        return {"success": True, "loop": result, "anchor_validation": anchor_result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/machine-science/filter-conflicts")
async def kos_machine_science_filter_conflicts(max_judge: int = 10):
    """KOS 矛盾 LLM 筛选：从 122K 机械噪音中筛选实质矛盾

    返回原始矛盾总数、候选数、筛选后实质矛盾、过滤比例。
    """
    try:
        from services.scene_code.kos_science import KOSScientist
        sci = KOSScientist()
        # 使用线程池避免阻塞事件循环（detect_conflicts 耗时）
        import asyncio
        result = await asyncio.to_thread(
            sci.detect_conflicts_filtered,
            max_judge=max_judge,
            concurrency=3,
        )
        return {"success": True, **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/machine-science/anchor-discovery")
async def kos_machine_science_anchor_discovery(limit: int = 5,
                                               max_kd_nM: float = 50.0):
    """KOS 锚点导向发现：PDBBind 实验锚点 → TARGET 场景 → 预测验证

    从 PDBBind v2020 解析 18759 个复合物，选强结合锚点，
    多尺度预测 ΔG vs 实验 Kd 对比，朝可验证方向收敛。
    """
    try:
        from services.scene_code.kos_world_bridge import KOSWorldBridge
        bridge = KOSWorldBridge()
        result = bridge.run_anchor_guided_discovery(
            limit=limit, max_kd_nM=max_kd_nM)
        # 附上锚点库统计
        try:
            from services.scene_code.pdbbind_anchor import get_pdbbind_anchor
            result["anchor_stats"] = get_pdbbind_anchor().get_statistics()
        except Exception:
            pass
        return {"success": True, **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 研究资产索引 API ════════════════════

@app.get("/api/research/index")
async def research_asset_index():
    """研究资产索引：盘点机器科学成果 + 证据等级 + 消费路径建议

    每项资产标注 evidence_level（L1 内部自洽/L2 外部验证/L3 待验证）
    和 consumption_suggestion（patent/paper/monograph/awaiting_validation）。
    诚实性守卫：pending_external 预测默认 L3 待验证，不进入消费建议。
    """
    try:
        from services.scene_code.research_asset_index import get_research_asset_index
        result = get_research_asset_index().build_index()
        return {"success": True, **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/consumable")
async def research_asset_consumable():
    """仅返回可消费（非待验证）的机器科学成果"""
    try:
        from services.scene_code.research_asset_index import get_research_asset_index
        consumable = get_research_asset_index().get_consumable()
        return {"success": True, "total": len(consumable), "assets": consumable}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 科研出版场景 API ════════════════════

@app.post("/api/research/publishing/run")
async def research_publishing_run(request: Request):
    """论文出版完整流程：推荐期刊 → 审稿模拟 → 投稿包

    Body: {manuscript_id: "manuscript_vanguard_final"}
    """
    try:
        body = await request.json()
        manuscript_id = body.get("manuscript_id", "")
        from services.scene_code.research_publishing import get_research_publishing
        result = get_research_publishing().run_publishing(manuscript_id)
        return {"success": result.get("success", False), **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/publishing/journal")
async def research_publishing_journal(manuscript_id: str = "manuscript_vanguard_final"):
    """期刊匹配决策"""
    try:
        from services.scene_code.research_publishing import get_research_publishing
        return get_research_publishing().recommend_journal(manuscript_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/publishing/review")
async def research_publishing_review(manuscript_id: str = "manuscript_vanguard_final"):
    """LLM/规则审稿模拟（找漏洞）"""
    try:
        from services.scene_code.research_publishing import get_research_publishing
        return get_research_publishing().simulate_review(manuscript_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/publishing/package")
async def research_publishing_package(manuscript_id: str = "manuscript_vanguard_final"):
    """投稿包生成（手稿+cover letter+数据声明+审计状态）"""
    try:
        from services.scene_code.research_publishing import get_research_publishing
        return get_research_publishing().prepare_submission_package(manuscript_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 科研产业化场景 API ════════════════════

@app.post("/api/research/commercialization/run")
async def research_commercialization_run(request: Request):
    """专利产业化完整流程：专利化决策 → 路由 → 检索 → 提交包

    Body: {asset_id: "P007" 或 "P001"}
    """
    try:
        body = await request.json()
        asset_id = body.get("asset_id", "")
        from services.scene_code.research_commercialization import get_research_commercialization
        result = get_research_commercialization().run_commercialization(asset_id)
        return {"success": result.get("success", False), **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/commercialization/assess")
async def research_commercialization_assess(asset_id: str = "P007"):
    """专利化评估（技术性/新颖性/创造性 LLM 判断 + 诚实性守卫）"""
    try:
        from services.scene_code.research_commercialization import get_research_commercialization
        return get_research_commercialization().assess_patentability(asset_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/commercialization/route")
async def research_commercialization_route(asset_id: str = "P007"):
    """专利申请路径建议（CNIPA 首发 / PCT / 巴黎公约 / 待验证）"""
    try:
        from services.scene_code.research_commercialization import get_research_commercialization
        return get_research_commercialization().recommend_route(asset_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/commercialization/package")
async def research_commercialization_package(asset_id: str = "P007"):
    """专利提交包生成（技术方案 + 路由 + 检索 + 优先权策略）"""
    try:
        from services.scene_code.research_commercialization import get_research_commercialization
        return get_research_commercialization().prepare_filing_package(asset_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 专著编纂场景 API ════════════════════

@app.post("/api/research/monograph/run")
async def research_monograph_run(request: Request):
    """专著编纂完整流程：体系规划 → 一致性检查 → 空白识别 → 汇编

    Body: {domain: "system_biology_aging"}
    """
    try:
        body = await request.json()
        domain = body.get("domain", "system_biology_aging")
        from services.scene_code.research_monograph import get_research_monograph
        result = get_research_monograph().run_monograph(domain)
        return {"success": result.get("success", False), **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/monograph/outline")
async def research_monograph_outline(domain: str = "system_biology_aging"):
    """专著体系规划：分层 + 章节 + 素材统计"""
    try:
        from services.scene_code.research_monograph import get_research_monograph
        return get_research_monograph().plan_outline(domain)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/monograph/consistency")
async def research_monograph_consistency():
    """专著内部一致性检查（自身资产冲突，非外部文献竞争）"""
    try:
        from services.scene_code.research_monograph import get_research_monograph
        return get_research_monograph().consistency_check()
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/monograph/gaps")
async def research_monograph_gaps():
    """专著空白识别：待证明定理 + 待验证实验"""
    try:
        from services.scene_code.research_monograph import get_research_monograph
        return get_research_monograph().identify_gaps()
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/monograph/assemble")
async def research_monograph_assemble(domain: str = "system_biology_aging"):
    """专著汇编：创建分层目录 + README 索引"""
    try:
        from services.scene_code.research_monograph import get_research_monograph
        return get_research_monograph().assemble(domain)
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 机器可读知识产品 API ════════════════════

@app.get("/api/research/knowledge/catalog")
async def research_knowledge_catalog(refresh: int = 0):
    """机器可读知识产品目录（双轨：人类文档 + 机器 JSON-LD）

    AI 代理可直接抓取本目录，获知所有知识产品及其证据等级。
    - 默认(refresh=0)：读取仓库文件（秒回，单一事实源）
    - refresh=1：强制重建索引（机器科学闭环入仓后使用）
    """
    try:
        from services.scene_code.research_knowledge_products import get_research_knowledge_products
        kp = get_research_knowledge_products()
        if refresh:
            result = kp.build_catalog()
        else:
            result = kp.load_catalog()
            if not result.get("products"):
                result = kp.build_catalog()
        return {"success": True, **result}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/knowledge/product")
async def research_knowledge_product(asset_id: str = "manuscript_vanguard_final"):
    """单项机器可读知识产品（JSON-LD，含声明级结构）"""
    try:
        from services.scene_code.research_knowledge_products import get_research_knowledge_products
        product = get_research_knowledge_products().get_product(asset_id)
        if product is None:
            return {"success": False, "error": f"未找到产品: {asset_id}"}
        return {"success": True, "product": product}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/machine-science/status")
async def research_machine_science_status():
    """机器科学闭环自动调度状态

    心跳循环每 30 秒检查 MasterMap 未解决矛盾数，矛盾>0 且距上次≥600s
    时后台运行 MachineScienceLoop，有实质修正则产物自动入知识产品仓库。
    """
    try:
        from cognitive_heartbeat_controller import _msl_status
        trigger_desc = {
            "trigger": "MasterMap 未解决矛盾 > 0 且距上次运行 ≥ 600 秒",
            "note": "MasterMap(8003) 不可用时视为无矛盾，不触发",
        }
        return {"success": True, "status": _msl_status, "trigger": trigger_desc}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ 对外发布通道 API ════════════════════

@app.get("/api/research/release/check")
async def research_release_check():
    """发布检查：标注哪些成果可对外发布，哪些保留

    诚实性守卫：L3 待验证与已提交专利默认 restricted。
    """
    try:
        from services.scene_code.research_release import get_research_release
        return get_research_release().check_releasable()
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/release/submission")
async def research_release_submission(manuscript_id: str = "manuscript_kos_platform_nature_aging"):
    """生成期刊投稿包 zip（手稿 + cover letter + 数据声明 + 机器轨元数据）"""
    try:
        from services.scene_code.research_release import get_research_release
        return get_research_release().build_submission_zip(manuscript_id)
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/research/release/opensource")
async def research_release_opensource(assets: str = ""):
    """生成开源导出包 zip（可发布资产 + README + LICENSE + 机器轨元数据）

    assets 逗号分隔，为空默认导出全部可发布资产；专利/L3 自动排除。
    """
    try:
        from services.scene_code.research_release import get_research_release
        asset_ids = [a.strip() for a in assets.split(",") if a.strip()] or None
        return get_research_release().build_opensource_zip(asset_ids)
    except Exception as e:
        return {"success": False, "error": str(e)}


# ════════════════════ KOS Doctor Agent ════════════════════

_kos_doctor = None

def _get_kos_doctor():
    global _kos_doctor
    if _kos_doctor is None:
        import sys, os
        _DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "services", "scene_code")
        sys.path.insert(0, _DIR)
        from kos_doctor_agent import KOSDoctorAgent
        _kos_doctor = KOSDoctorAgent()
    return _kos_doctor


@app.post("/api/kos/doctor/chat")
async def kos_doctor_chat(request: Request):
    """KOS Doctor 聊天 (非流式)"""
    try:
        body = await request.json()
    except Exception:
        body = {}
    msg = body.get("message", "").strip()
    if not msg:
        return {"response": "请输入你的问题", "error": "empty_message"}

    try:
        agent = _get_kos_doctor()
        resp = agent.chat(msg)
        return {"response": resp, "patient": agent.patient.get("name", "")}
    except Exception as e:
        return {"response": f"[KOS error: {str(e)[:80]}]", "error": str(e)}


@app.post("/api/kos/doctor/chat/stream")
async def kos_doctor_chat_stream(request: Request):
    """KOS Doctor 聊天 (流式 SSE)"""
    try:
        body = await request.json()
    except Exception:
        body = {}
    msg = body.get("message", "").strip()
    if not msg:
        return StreamingResponse(
            iter(["data: {\"error\":\"empty_message\"}\n\n"]),
            media_type="text/event-stream"
        )

    async def generate():
        try:
            agent = _get_kos_doctor()
            for chunk in agent.chat_stream(msg):
                escaped = json.dumps({"text": chunk}, ensure_ascii=False)
                yield f"data: {escaped}\n\n"
            yield "data: [DONE]\n\n"
        except Exception as e:
            yield f"data: {{\"error\":\"{str(e)[:80]}\"}}\n\n"

    return StreamingResponse(generate(), media_type="text/event-stream")


@app.post("/api/kos/doctor/refresh")
async def kos_doctor_refresh(request: Request):
    """刷新 KOS Doctor (重新运行仿真)"""
    try:
        body = await request.json()
    except Exception:
        body = {}
    agent = _get_kos_doctor()
    patient = body.get("patient") if body.get("patient") else None
    agent.refresh(patient)
    return {
        "status": "refreshed",
        "patient": agent.patient.get("name"),
        "bioage": agent.result.get("bioage"),
        "gain_years": agent.result.get("gain_years"),
    }


@app.get("/api/kos/doctor/status")
async def kos_doctor_status():
    """KOS Doctor 状态"""
    agent = _get_kos_doctor()
    r = agent.result
    return {
        "patient": agent.patient,
        "bioage": r.get("bioage"),
        "baseline_death": r.get("baseline_death"),
        "vanguard_death": r.get("vanguard_death"),
        "gain_years": r.get("gain_years"),
        "organs": r.get("organs", {}),
        "cascades": [{"name": c[0], "amplification": c[1]} for c in r.get("cascades", [])],
        "history_length": len(agent.conversation_history),
    }


# ════════════════════ MedOS Clinical Decision Support ════════════════════

_medos_imported = False

def _init_medos():
    global _medos_imported
    if not _medos_imported:
        import sys, os
        _DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "services", "scene_code")
        sys.path.insert(0, _DIR)
        _medos_imported = True


@app.get("/api/medos/health")
async def medos_health():
    _init_medos()
    return {
        "service": "MedOS Clinical Decision Support",
        "status": "active",
        "version": "v4.0",
        "integrated_api": True,
        "endpoints": ["/api/medos/program", "/api/medos/cancer", "/api/medos/transition", "/api/medos/longevity"],
    }


@app.get("/api/medos/program")
async def medos_program(age: int = 65, sex: str = "male", smoking: int = 0,
                         lifestyle: str = "average", measured_sbp: int = None):
    """MedOS 四病综合方案 (癌症/糖尿病/高血压/神经退行)"""
    _init_medos()
    try:
        from medos_chronic_disease_program import comprehensive_program
        result = comprehensive_program(age, sex, bool(smoking), lifestyle, measured_sbp)
        if "error" in result:
            raise HTTPException(status_code=500, detail=result["error"])
        return result
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/medos/cancer")
async def medos_cancer(age: int = 65, sex: str = "male", smoking: int = 0):
    """MedOS 癌症预防方案"""
    _init_medos()
    try:
        from medos_chronic_disease_program import comprehensive_program
        result = comprehensive_program(age, sex, bool(smoking))
        return result.get("cancer", {})
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/medos/transition")
async def medos_transition(age: int = 65):
    """MedOS 相变状态查询"""
    return {
        "age": age,
        "mutation_avalanche": {"triggered": age >= 42, "age": 42},
        "beta_decompensation": {"triggered": age >= 50, "age": 50},
        "proteostasis_collapse": {"triggered": age >= 65, "window": "65-78yr"},
        "immune_collapse": {"triggered": age >= 78, "age": 78},
    }


@app.get("/api/medos/longevity")
async def medos_longevity(age: int = 65, bmi: float = 25, comorbidities: str = ""):
    """MedOS 长寿诊所方案 (ASR分期 + 药物处方)"""
    _init_medos()
    try:
        from medos_longevity_clinic import MedOSLongevityClinic
        clinic = MedOSLongevityClinic()
        # 解析合并症
        comorb_list = [c.strip() for c in comorbidities.split(",") if c.strip()] if comorbidities else []
        plan = clinic.assess_patient(age=age, bmi=bmi, comorbidities=comorb_list)
        return {
            "patient": {"age": age, "bmi": bmi},
            "phase": plan.get("phase", {}),
            "drugs": plan.get("drugs", []),
            "organ_protection": plan.get("organ_protection", {}),
            "monthly_cost_cny": plan.get("monthly_cost_cny", 0),
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/medos/cancer_therapy")
async def medos_cancer_therapy(genotype: str = "KEAP1/MYC",
                               drug: str = "GLS1",
                               gs2_eff: float = 0.0,
                               pd1: float = 0.0,
                               dose_mg: float = 136.0,
                               gamma: float = 0.9,
                               t_end: float = 180.0):
    """MedOS 癌症疗效预测 — 双稳态肿瘤-免疫代谢模型

    核心: 代谢-凋亡耦合 v2 + 免疫逃逸 + GLS2 代偿(连续抑制) 的
    肿瘤负担动态模拟. 回答"该基因型 × 该治疗组合 → 肿瘤如何演变".

    参数:
      genotype: KEAP1/MYC (谷氨酰胺依赖) | PTEN-mut (糖酵解) |
                LKB1-mut (FAO) | WT (混合)
      drug:     GLS1 | glycolysis | FAO | combo (联合全阻断)
      gs2_eff:  GLS2 抑制强度 [0,1] — 0=不抑制代偿, 1=完全阻断
      pd1:      PD-1 免疫检查点强度 [0,1] — 0=无, 1=强
      dose_mg:  B1 剂量 (mg QD, 仅 drug=GLS1 时经 dose_to_gs1_eff 桥接)
      gamma:    谷氨酰胺依赖度覆盖 [0,1] (仅用于免疫模型扫描)
      t_end:    模拟天数
    """
    _init_medos()
    try:
        import os as _os, sys as _sys
        _sc = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                            "services", "scene_code")
        if _sc not in _sys.path:
            _sys.path.insert(0, _sc)
        from tumor_immune_metabolism import TumorImmuneMetabolism
        from tumor_metabolic_platform import TumorMetabolicPlatform

        m = TumorImmuneMetabolism()

        # ── 疗效场景: 对照 / 单药 / 单药+PD-1 ──
        # 主平台: 基因型×药物 (三底物); 免疫模型: GLS1 特例 + GLS2 代偿
        def _sim(drug_blocks, gs2_eff_v, pd1_v):
            ts, rows = m.simulate(gs1=drug_blocks.get("Q", 0.0),
                                  pd1=pd1_v, gamma=gamma,
                                  gs2=True, gs2_eff=gs2_eff_v,
                                  t_end=t_end)
            Q, Tc, Te, G2 = rows[-1]
            # 复发窗口: G2 达 0.5 后 Tc 回弹 ≥5e7
            t_comp = next((ts[i] for i, r in enumerate(rows) if r[3] >= 0.5), None)
            t_recur = None
            if t_comp is not None:
                t_recur = next((ts[i] for i, r in enumerate(rows)
                                if ts[i] >= t_comp and r[1] >= 5e7), None)
            return {"Tc_end": round(Tc), "Te_end": round(Te),
                    "Q_end": round(Q, 3), "G2_end": round(G2, 2),
                    "t_compensation": round(t_comp, 1) if t_comp else None,
                    "t_recurrence": round(t_recur, 1) if t_recur else None}

        # 剂量桥接: GLS1 用 B1 剂量 → gs1_eff; 其他通道直接用强度
        if drug == "GLS1":
            gs1_eff = m.dose_to_gs1_eff(dose_mg)
            ctrl = _sim({"Q": 0.0}, gs2_eff, pd1)
            mono = _sim({"Q": gs1_eff}, gs2_eff, pd1)
            combo = _sim({"Q": gs1_eff}, gs2_eff, 0.6)
        else:
            gs1_eff = None
            ctrl = _sim({}, gs2_eff, pd1)
            mono = _sim({"G": 0.7} if drug == "glycolysis" else {"F": 0.7}, gs2_eff, pd1)
            combo = _sim({"G": 0.7} if drug == "glycolysis" else {"F": 0.7}, gs2_eff, 0.6)

        # 基因型-靶点匹配 (主平台四基因型对照)
        platform = TumorMetabolicPlatform()
        target_rows = []
        _drug_map = {"GLS1": {"GLS1": 0.7}, "glycolysis": {"glycolysis": 0.7},
                     "FAO": {"FAO": 0.7}, "combo": {"GLS1": 0.7, "glycolysis": 0.7, "FAO": 0.7}}
        for _g in ("KEAP1/MYC", "PTEN-mut", "LKB1-mut", "WT"):
            try:
                _rows = platform.simulate(genotype=_g,
                                          drugs=_drug_map.get(drug, {}),
                                          pd1=pd1, t_end=120.0)
                target_rows.append({"genotype": _g, "Tc_end": round(_rows[-1][3])})
            except Exception:
                target_rows.append({"genotype": _g, "Tc_end": None})

        # 无复发临界强度 (仅 GLS1 + 单药)
        critical_eff = None
        if drug == "GLS1":
            for _e in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
                _r = _sim({"Q": gs1_eff}, _e, 0.0)
                if _r["t_recurrence"] is None:
                    critical_eff = _e
                    break

        suppression = (1 - mono["Tc_end"] / ctrl["Tc_end"]) * 100 if ctrl["Tc_end"] else 0
        return {
            "success": True,
            "patient_context": {
                "genotype": genotype, "drug": drug, "gamma": gamma,
                "gs2_eff": gs2_eff, "pd1": pd1, "dose_mg": dose_mg,
                "gs1_eff_from_dose": gs1_eff,
            },
            "therapy": {
                "control_Tc": ctrl["Tc_end"],
                "monotherapy_Tc": mono["Tc_end"],
                "mono_suppression_pct": round(suppression, 1),
                "combo_pd1_Tc": combo["Tc_end"],
                "recurrence": {
                    "compensation_days": mono["t_compensation"],
                    "recurrence_days": mono["t_recurrence"],
                    "gs2_eff_no_recurrence": critical_eff,
                },
                "tme": {"Q_end": mono["Q_end"], "Te_end": mono["Te_end"],
                        "G2_end": mono["G2_end"]},
            },
            "genotype_target_matrix": target_rows,
            "interpretation": _cancer_therapy_interpretation(
                drug, genotype, suppression, mono, combo, critical_eff),
            "note": "机制模型(文献参数, 代谢-凋亡耦合v2 + 免疫逃逸 + GLS2连续抑制), "
                    "需真实临床/实验校准",
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


def _cancer_therapy_interpretation(drug, genotype, suppression, mono, combo,
                                   critical_eff):
    """疗效解读 (独立函数便于复用)"""
    parts = []
    if suppression >= 50:
        parts.append(f"单药{_drug_label(drug)}直接饿死有效 (抑制 {suppression:.0f}%)")
    else:
        parts.append(f"单药{_drug_label(drug)}抑制偏弱 ({suppression:.0f}%)")
    if combo["Tc_end"] < mono["Tc_end"]:
        parts.append(f"; +PD-1 免疫放大 → 残瘤 {combo['Tc_end']:,} (再降 "
                     f"{(1 - combo['Tc_end']/max(mono['Tc_end'],1))*100:.0f}%)")
    if mono["t_recurrence"] is not None:
        parts.append(f"; GLS2 代偿后复发 (约 {mono['t_recurrence']:.0f} 天)")
    elif mono["t_compensation"] is not None:
        parts.append("; GLS2 代偿被抑制, 未复发")
    if critical_eff is not None and critical_eff > 0:
        parts.append(f"; GLS2 部分抑制 (≥{critical_eff:.0f}%) 即可阻止复发 — 不需完全阻断")
    elif critical_eff == 0 and mono["t_recurrence"] is None:
        parts.append("; 无抑制即未复发 (代偿被当前方案完全克服)")
    return "".join(parts) + f" (基因型 {genotype})"


def _drug_label(drug):
    return {"GLS1": "GLS1 抑制", "glycolysis": "糖酵解抑制",
            "FAO": "FAO 抑制", "combo": "全通道阻断"}.get(drug, drug)


@app.get("/api/medos/cancer_personalized")
async def medos_cancer_personalized(age: float = 65,
                                    cancer_type: str = "solid"):
    """MedOS 个体化癌症疗效分层 (NaturalOS → MedOS 参数贯通)

    把衰老时钟 7 通路输出 (突变负荷/SASP/NAD+/免疫/端粒/干细胞/mTOR)
    映射为代谢模型参数:
      - γ 谷氨酰胺依赖度 ← mutation_burden + NAD+ 耗竭 + mTOR
      - supp 免疫逃逸   ← immune_index + SASP 炎症
    衰老状态越差 → γ/supp 越高 → 代谢剥夺有效但免疫放大更必要.
    输出个体化疗效分层 (单药/联合 + 复发窗口 + 分层标签)。
    """
    _init_medos()
    try:
        import os as _os, sys as _sys
        _sc = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                            "services", "scene_code")
        if _sc not in _sys.path:
            _sys.path.insert(0, _sc)
        from medos_cancer_personalization import personalize
        result = personalize(age=age, cancer_type=cancer_type)
        return {"success": True, **result,
                "note": "γ/supp 由衰老 7 通路线性映射 (文献合理权重); 需真实队列校准"}
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/medos/cancer_regimen")
async def medos_cancer_regimen(age: float = 65, genotype: str = "WT",
                               cancer_type: str = "solid", pd1: float = 0.6):
    """MedOS 个体化代谢治疗方案生成 (age→supp 覆盖基因型方案)

    整合路线 1-5 为个体化方案:
      - age → 衰老 7 通路 → γ/supp (NaturalOS→MedOS 桥, cancer_personalized)
      - 基因型 → 主导依赖通道 → eff → Hill 剂量
      - 毒性窗口检查 + PD-1 免疫联合 + 时序建议
    输出: 基因型方案 × 个体化 supp/γ 覆盖 — "年龄真正进入方案".
    """
    _init_medos()
    try:
        import os as _os, sys as _sys
        _sc = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                            "services", "scene_code")
        if _sc not in _sys.path:
            _sys.path.insert(0, _sc)
        from personalized_regimen_generator import generate_regimen_personalized
        result = generate_regimen_personalized(age=age, genotype=genotype,
                                               cancer_type=cancer_type, pd1=pd1)
        return {"success": True, "age": age, "genotype": genotype,
                "regimen": result,
                "note": "剂量为示例参数 (2-DG 类 EC50=0.30mM); 需真实 PK/PD 校准"}
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


# ════════════════════ KOS 自主发现管线 ════════════════════
@app.get("/api/discovery/status")
async def discovery_status():
    """KOS 自主模型发现管线状态"""
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                         "services", "scene_code"))
        from autonomous_model_discovery import AutonomousModelDiscovery
        engine = AutonomousModelDiscovery(use_llm=False)
        result = engine.run(max_discoveries=3)
        return {
            "status": "active",
            "gaps": result["n_gaps"],
            "high_correlations": result["high_pairs"],
            "top_discoveries": [
                {"pair": f"{d['var_pair'][0]}↔{d['var_pair'][1]}",
                 "r": d["residual_r"], "gain": d.get("predicted_gain", 0),
                 "hypothesis": d.get("llm_hypothesis", "")}
                for d in result["discoveries"][:3]
            ],
        }
    except Exception as e:
        return {"status": "error", "error": str(e)}


# ════════════════════ KOS 药物评估 SaaS API ════════════════════
@app.post("/api/drug/assess")
async def drug_assess(request: Request):
    """综合药物评估 —— PBPK + 遗传药理 + 细胞类型 + DDI"""
    try:
        body = await request.json()
        drug = body.get("drug", "Rapamycin")
        age = int(body.get("age", 65))
        weight_kg = float(body.get("weight_kg", 70))
        co_meds = body.get("co_medications", [])
        genotypes = body.get("genotypes", {})

        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                         "services", "scene_code"))

        # A: PBPK
        from drug_pbpk_bridge import DrugPBPKBridge, MetabolismModel
        pbpk = DrugPBPKBridge()
        adme = pbpk.assess(drug, age, weight_kg)
        tissue_exp = pbpk.compare_organs(drug, age)

        # B: DDI
        ddi_engine = MetabolismModel()
        ddi_results = []
        for co in co_meds:
            ddi = ddi_engine.predict_ddi(drug, co)
            ddi_results.append({"co_drug": co, **ddi})

        # C: 遗传药理
        pgx_info = {}
        if genotypes:
            from pharmacogenomics_bridge import PharmacogenomicsBridge
            pgx = PharmacogenomicsBridge()
            for gene, gt in genotypes.items():
                pgx.set_genotype(gene, gt)
            pgx_results = pgx.assess_all()
            drug_resp = pgx.predict_drug_response(drug)
            # 提取关键调制
            for gene_id, r in pgx_results.items():
                if r["modulations"]:
                    pgx_info[r["gene"]] = {
                        "genotype": r["genotype"],
                        "effect": r["effect"],
                        "modulations": r["modulations"],
                    }

        # D: 细胞类型影响
        from cell_type_aging_bridge import CellTypeAgingBridge
        cell_bridge = CellTypeAgingBridge()
        benefit_harm = cell_bridge.organ_benefit_harm_profile(drug, age)
        organ_summary = {}
        for organ, effects in benefit_harm.items():
            organ_summary[organ] = {
                "beneficial": len(effects.get("有益", [])),
                "harmful": len(effects.get("有害", [])),
                "net_score": len(effects.get("有益", [])) - len(effects.get("有害", [])),
            }

        # E: 剂量建议
        dose_adj = 1.0
        dose_reasons = []
        if adme["clearance_L_h"] < 3.0:
            dose_adj *= 0.7
            dose_reasons.append("低清除率→建议减量")
        if age > 75:
            dose_adj *= 0.75
            dose_reasons.append("高龄→肝肾清除率下降")
        if drug_resp.get("overall_response", 1.0) > 1.3:
            dose_adj *= 0.67
            dose_reasons.append("遗传超反应型→加强减量")

        return {
            "drug": drug, "age": age, "weight_kg": weight_kg,
            "pbpk": {
                "bioavailability_pct": adme["bioavailability_pct"],
                "effective_t12_h": adme["effective_t12_h"],
                "clearance_L_h": adme["clearance_L_h"],
                "BBB_class": adme["BBB_class"],
                "tissue_exposure": dict(tissue_exp["organ_exposure_ranking"]),
            },
            "drug_interactions": ddi_results,
            "pharmacogenomics": pgx_info,
            "drug_response": drug_resp if genotypes else {"note": "未提供基因型, 使用人群平均值"},
            "organ_impact": organ_summary,
            "dose_recommendation": {
                "adjustment_factor": round(dose_adj, 2),
                "reasons": dose_reasons,
                "suggested_regimen": f"标准剂量的 {dose_adj:.0%}" if dose_adj < 0.9 else "标准剂量",
            },
        }
    except Exception as e:
        return {"status": "error", "error": str(e)}


@app.get("/api/drug/list")
async def drug_list():
    """列出已知 ADME 参数的药物"""
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                         "services", "scene_code"))
        from drug_pbpk_bridge import DRUG_ADME
        return {"drugs": list(DRUG_ADME.keys()), "count": len(DRUG_ADME)}
    except Exception as e:
        return {"status": "error", "error": str(e)}


# CORS 配置
# 注意：vscode-webview:// 的 origin 包含动态 hash（如 vscode-webview://0tgs6hga4p506cdl9tdde7aeolccr5me8656b3k53c6ohn1ubi2m），
# 必须使用 allow_origins_regex 进行正则匹配，因为 allow_origins 中的条目被视为字面字符串。
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:3000",
        "http://localhost:5173",
        "http://localhost:5174",
        "http://localhost:5175",
        "http://localhost:5176",
        "http://localhost:5177",
        "http://localhost:8888",
        "http://localhost:4173",
        "http://localhost:8011",
        "http://127.0.0.1:3000",
        "http://127.0.0.1:5173",
        "http://127.0.0.1:5174",
        "http://127.0.0.1:5175",
        "http://127.0.0.1:5176",
        "http://127.0.0.1:5177",
        "http://127.0.0.1:8888",
        "http://127.0.0.1:4173",
        "http://127.0.0.1:8011",
    ],
    allow_origin_regex=r"(vscode-webview://.*|file://.*)",
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# ==================== API 版本重定向中间件 ====================
# 将 /api/v1/... 请求重写为 /v1/api/...，确保两种路径都能访问 v1 路由


class APIVersionRedirectMiddleware:
    """纯 ASGI 版本重定向中间件(非 BaseHTTPMiddleware)。

    将 /api/v1/... 请求重写为 /v1/api/...。用纯 ASGI 而非 @app.middleware('http')
    以避免与 RateLimitMiddleware(BaseHTTPMiddleware) 嵌套触发 Starlette 已知的
    ExitStack.__exit__ 无限递归(API 版本重定向 + 速率限制双 BaseHTTPMiddleware 嵌套)。
    """

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] == "http":
            path = scope.get("path", "")
            if path.startswith("/api/v1/") and not path.startswith("/v1/"):
                new_path = "/v1/api/" + path[len("/api/v1/"):]
                scope["path"] = new_path
                scope["root_path"] = ""
        await self.app(scope, receive, send)


app.add_middleware(APIVersionRedirectMiddleware)


# ==================== 速率限制中间件 ====================

try:
    from rate_limiter import RateLimitMiddleware, rate_limiter
    app.add_middleware(RateLimitMiddleware, rate_limiter=rate_limiter,
                       exempt_paths={"/api/conscious/map", "/api/health",
                                     "/api/robot/social", "/api/robot/interact"})
    logger.info("✅ 速率限制中间件已注册")
except Exception as e:
    logger.warning(f"⚠️ 速率限制中间件注册失败: {e}")

# ==================== 从共享模块导入工具函数 ====================

from core.api_utils import (
    get_or_create_session,
    get_current_model,
    get_available_models,
    _get_gemma_client,
    call_gemma_api,
    _parse_args_with_state_machine,
    _parse_gemma_format,
    _parse_gemma_array,
    _parse_text_tool_calls,
    execute_tool_call,
)

# ==================== 注册路由模块 ====================

from routes import (
    feedback_router,
    # 已注册的路由器（6 个）
    chat_router,
    openai_router,  # 独立路由器，不通过 v1_router 嵌套
    config_router,
    orchestrator_router,
    system_router,
    code_review_router,
    preview_router,
    # 新增注册的路由器（11 个）
    thought_intent_router,
    design_hypothesis_router,
    thought_code_mapping_router,
    multi_agent_router,
    role_decomposition_router,
    agent_communication_router,
    capability_registry_router,
    capability_evolution_router,
    knowledge_carrier_router,
    reflection_engine_router,
    continuous_improvement_router,
    crs_router,
    goals_router,
    workflow_router,
    master_map_router,
    tools_verification_router,
    # 健康检查路由
    health_router,
    # 有意识推理路由
    conscious_router,
    # 心跳路由
    heartbeat_router,
)

# ==================== API 版本控制 (v1) ====================
# 创建 v1 APIRouter，将所有路由注册到 /api/v1/ 下
# 由于各个路由器已包含 /api 前缀，这里使用 /v1 作为 v1 路由器的 prefix，
# 最终路径为 /v1/api/...，然后通过中间件将 /api/v1/... 重定向到 /v1/api/...
# 同时保留旧路由（无版本号）作为兼容别名

v1_router = APIRouter(prefix="", tags=["v1"])

# 将所有路由器注册到 v1_router
v1_router.include_router(chat_router)
v1_router.include_router(config_router)
v1_router.include_router(orchestrator_router)
v1_router.include_router(system_router)
v1_router.include_router(code_review_router)
v1_router.include_router(preview_router)
v1_router.include_router(thought_intent_router)
v1_router.include_router(design_hypothesis_router)
v1_router.include_router(thought_code_mapping_router)
v1_router.include_router(multi_agent_router)
v1_router.include_router(role_decomposition_router)
v1_router.include_router(agent_communication_router)
v1_router.include_router(capability_registry_router)
v1_router.include_router(capability_evolution_router)
v1_router.include_router(knowledge_carrier_router)
v1_router.include_router(reflection_engine_router)
v1_router.include_router(continuous_improvement_router)
v1_router.include_router(crs_router)
v1_router.include_router(goals_router)
v1_router.include_router(workflow_router)
v1_router.include_router(master_map_router)
v1_router.include_router(tools_verification_router)
v1_router.include_router(health_router)
v1_router.include_router(conscious_router)
v1_router.include_router(heartbeat_router)

# 注册应用模块路由（IP_FOLDER/AGI_AGENTS/）
from routes.app_router import router as app_router
v1_router.include_router(app_router)

# 注册文艺性配置路由
from routes.artistic_config import router as artistic_router
v1_router.include_router(artistic_router)

# 注册诊断与建议路由
from routes.diagnose_routes import router as diagnose_router
v1_router.include_router(diagnose_router)

# 注册世界模型交互式诊断路由
from routes.world_model_diagnose_routes import router as wm_diagnose_router
v1_router.include_router(wm_diagnose_router)
app.include_router(wm_diagnose_router)  # 也直接在 app 级别注册

# 注册场景世界模型路由
from routes.scene_world import router as scene_world_router
v1_router.include_router(scene_world_router)
app.include_router(scene_world_router)  # 也直接在 app 级别注册

# 注册场景世界模型对外接口路由 (I3)
from routes.scene_world_external_routes import router as scene_external_router
v1_router.include_router(scene_external_router)
app.include_router(scene_external_router)

# 注册场景智能体路由 (Phase K)
from routes.agent_routes import router as agent_router
v1_router.include_router(agent_router)
app.include_router(agent_router)

# 注册知识发布平台路由
from routes.knowledge_platform_routes import router as knowledge_platform_router
v1_router.include_router(knowledge_platform_router)
app.include_router(knowledge_platform_router)  # 也直接在 app 级别注册

# 任务系统路由
from routes.task_routes import task_router
v1_router.include_router(task_router)
app.include_router(task_router)

# 工具系统路由
from routes.tools_routes import tools_router
from routes.git_workflow_routes import git_workflow_router
v1_router.include_router(tools_router)
app.include_router(tools_router)
app.include_router(git_workflow_router)

@app.post("/api/world-model/diagnose/call-module")
async def call_backend_module_direct(request: Dict):
    """调用后端服务模块（直接注册在 app 级别）"""
    module = request.get("module", "")
    method = request.get("method", "")
    params = request.get("params", {})
    if not module or not method:
        return {"success": False, "error": "缺少 module 或 method 参数"}
    try:
        from layer_agents.app_layer_agent import call_app_module
        result = await call_app_module(module, method, params)
        return {"success": True, "data": result}
    except Exception as e:
        logger.error(f"调用后端模块失败: {module}.{method}: {e}")
        return {"success": False, "error": str(e)}

# 注册 v1 版本路由
app.include_router(v1_router)

# 挂载静态文件（世界模型控制台）
import os
_static_dir = os.path.join(os.path.dirname(__file__), "static")
if os.path.isdir(_static_dir):
    app.mount("/console", StaticFiles(directory=_static_dir, html=True), name="console")
    logger.info(f"✅ 控制台: /console/world_model_console.html + /console/knowledge_dashboard.html")
    
        # 兼容 .htm 后缀请求（重定向到 .html）
    @app.get("/console/world_model_console.htm")
    async def _redirect_world_model_console():
        from fastapi.responses import RedirectResponse
        return RedirectResponse(url="/console/world_model_console.html")


# ==================== 独立路由器（不通过 v1_router 嵌套） ====================
# OpenAI 兼容 API 端点直接注册到根层级，避免 /v1/v1/chat/completions 路径问题
app.include_router(openai_router)

# ==================== 旧路由（已移除，通过 v1_router 注册） ====================
# 以下废弃路由已在 v20260528 版本中移除：
# chat, config, orchestrator, system, code_review, preview,
# thought_intent, design_hypothesis, thought_code_mapping,
# multi_agent, role_decomposition, agent_communication,
# capability_registry, capability_evolution, knowledge_carrier,
# reflection_engine, continuous_improvement
# 请使用 /api/v1/ 前缀的端点替代

# ==================== 新路由（方向AQ：世界模型控制台前端所需端点） ====================
from routes.layer_routes import layer_router
from routes.pipeline_routes import pipeline_router
from routes.kwm_routes import kwm_router
from routes.carrier_routes import carrier_router
from routes.carrier_usage_routes import carrier_usage_router
from routes.alert_routes import alert_router
from routes.crs_scene_routes import crs_scene_router
from routes.adapter_routes import adapter_router
from api.crs import crs_router
from api.carriers import carrier_router as carrier_api_router
from api.evolution import evolution_router
from routes.user_routes import user_router
from routes.scene_evolution_routes import scene_evolution_router
from routes.auto_routes import auto_router
app.include_router(layer_router)
app.include_router(pipeline_router)
app.include_router(kwm_router)
app.include_router(carrier_router)
app.include_router(carrier_usage_router)
app.include_router(alert_router)
app.include_router(adapter_router)
app.include_router(crs_router)
app.include_router(carrier_api_router)
app.include_router(evolution_router)
app.include_router(user_router)
app.include_router(health_router)
app.include_router(crs_scene_router)
app.include_router(scene_evolution_router)
app.include_router(conscious_router)
app.include_router(heartbeat_router)
app.include_router(auto_router)
app.include_router(feedback_router)

# 场景前端路由 (scene_os.html 调用的 REST API)
from routes.scene_frontend_routes import router as scene_frontend_router
app.include_router(scene_frontend_router)

# 哲学工作台路由 (VS Code 哲学面板 API)
from routes.philosophy_routes import router as philosophy_router
app.include_router(philosophy_router)

# KOS 衰老时钟路由 (4 层评估 API)
from routes.aging_routes import router as aging_router
app.include_router(aging_router)

# KOS 商业场景路由 (体检中心+保险B2B+诊所白标+监管DDT)
from routes.business_routes import business_router
app.include_router(business_router)

# SceneBridge 场景推理路由 (AGI↔LLM 双向桥的场景层: 多路径导航+交叉验证收敛)
from routes.scene_bridge_routes import router as scene_bridge_router
app.include_router(scene_bridge_router)


@app.get("/api/lifecycle/health")
async def get_lifecycle_health():
    """AGI 生命体健康序参量: 最新四维 + 历史趋势序列(供 SceneBridgePanel 趋势曲线)。

    数据源为 agi_bridge.core.agent 每次 code_scene 执行后持久化的 lifecycle_health.json:
    history = [{ts, health_score, status, entropy_reduction, convergence, resource, perturbation_tolerance}, ...]
    """
    try:
        from core.agent import agi_bridge as _ab
        path = _ab._LIFECYCLE_SNAP_PATH
        if not os.path.exists(path):
            return {"latest": None, "history": [], "status": "no_data"}
        with open(path, encoding="utf-8") as f:
            snap = json.load(f)
        return {"latest": snap.get("lifecycle"),
                "history": snap.get("history", []),
                "status": snap.get("overall", {}).get("status")}
    except Exception as e:
        return {"latest": None, "history": [], "status": "error", "detail": str(e)}

# ==================== 全局异常处理器 ====================

from core.exceptions import ErrorResponse, to_error_response


@app.exception_handler(HTTPException)
async def http_exception_handler(request: Request, exc: HTTPException):
    """统一处理 HTTPException，返回标准错误格式"""
    error_response = to_error_response(exc)
    if exc.status_code >= 500:
        logger.error(f"服务器错误 [{exc.status_code}]: {exc.detail} | {request.method} {request.url.path}")
    else:
        logger.warning(f"客户端错误 [{exc.status_code}]: {exc.detail} | {request.method} {request.url.path}")
    return JSONResponse(
        status_code=exc.status_code,
        content=error_response.model_dump(),
        headers=getattr(exc, "headers", None),
    )


@app.exception_handler(Exception)
async def general_exception_handler(request: Request, exc: Exception):
    """统一处理未捕获的异常，返回 500 标准错误格式（带降级检测）"""
    error_detail = str(exc)
    logger.error(f"未捕获异常: {error_detail}\n{traceback.format_exc()}")

    # 检测异常类型，更新降级状态
    path = request.url.path
    error_str = str(exc).lower()

    # 根据请求路径推断降级组件
    if "/api/artistic/" in path or "/api/artistic" in path:
        _record_api_failure("artistic")
    elif "/api/evolution/" in path or "/api/auto-develop" in path:
        _record_api_failure("evolution")
    elif "/api/profile/" in path:
        _record_api_failure("profile")
    elif "/api/layers/" in path:
        _record_api_failure("layers")
    elif "/api/kwm/" in path:
        _record_api_failure("kwm")
    elif "llm" in error_str or "gemma" in error_str or "deepseek" in error_str:
        _record_api_failure("llm")

    error_response = ErrorResponse(
        error="服务器内部错误",
        status_code=500,
        type="internal_server_error",
        detail=error_detail,
    )
    return JSONResponse(
        status_code=500,
        content=error_response.model_dump(),
    )


def _record_api_failure(component: str):
    """记录 API 调用失败到降级管理器"""
    try:
        from api_degradation import get_degradation_manager
        mgr = get_degradation_manager()
        mgr.record_failure(component)
    except Exception:
        pass


# ==================== 矛盾分类器 API ====================


@app.get("/api/contradictions/agent-pending")
async def get_agent_pending_contradictions():
    """
    获取需要编程智能体或人工处理的矛盾列表。

    这些矛盾被 ContradictionClassifier 分类为：
    - needs_agent: 需要编程智能体处理（跨文件拆分、长文件重构等）
    - needs_human: 需要人工决策（架构级问题）

    返回分类器统计信息和待处理矛盾列表。
    """
    try:
        from contradiction_classifier import get_classifier
        classifier = get_classifier()
        stats = classifier.get_statistics()
    except Exception:
        stats = {"error": "分类器不可用"}

    try:
        from master_map_client import MasterMapClient
        client = MasterMapClient()
        contradictions = await client.get_open_contradictions()

        agent_pending = []
        human_pending = []

        for c in contradictions:
            classification = c.get("classification", "")
            # 如果没有分类标记，使用分类器主动分类
            if not classification:
                try:
                    _result = classifier.classify(c)
                    classification = _result["classification"]
                except Exception:
                    classification = "crs_auto"
            if classification == "needs_agent":
                agent_pending.append(c)
            elif classification == "needs_human":
                human_pending.append(c)

        return {
            "success": True,
            "classifier_stats": stats,
            "agent_pending": {
                "count": len(agent_pending),
                "contradictions": agent_pending,
            },
            "human_pending": {
                "count": len(human_pending),
                "contradictions": human_pending,
            },
        }
    except Exception as e:
        logger.error(f"获取待处理矛盾失败: {e}")
        return {"success": False, "error": str(e)}














# ==================== 层智能体初始化 ====================

def _init_layer_agents():
    """初始化并注册所有层智能体"""
    try:
        from layer_agent_base import get_layer_registry
        from layer_agents.interaction_agent import (
            register_interaction_agent, register_intent_agent,
        )
        from layer_agents.world_model_agent import register_world_model_agent
        from layer_agents.planning_agent import register_planning_agent
        from layer_agents.execution_agent import register_execution_agent
        from layer_agents.knowledge_agent import register_knowledge_agent
        from layer_agents.upper_agents import register_all_upper_agents

        register_interaction_agent()
        register_intent_agent()
        register_world_model_agent()
        register_planning_agent()
        register_execution_agent()
        register_knowledge_agent()
        register_all_upper_agents()

        # 注册应用模块为层能力
        try:
            from layer_agents.app_layer_agent import register_app_modules
            _app_count = register_app_modules()
            logger.info(f"✅ 已注册 {_app_count} 个应用能力到层智能体")
        except Exception as _app_e:
            logger.warning(f"应用模块注册失败: {_app_e}")

        registry = get_layer_registry()
        layers = registry.get_registered_layers()
        logger.info(f"✅ 已注册 {len(layers)} 层智能体: {layers}")

        # 自动注册文艺性配置到各层
        try:
            from artistic_adapter import get_artistic_adapter
            adapter = get_artistic_adapter()
            layer_template_map = {
                "L1_user_interaction": "warm_companion",
                "L2_intent_understanding": "professional_counseling",
                "L3_world_model": "calm_analysis",
                "L4_planning_reasoning": "calm_analysis",
                "L5_execution": "professional_counseling",
                "L6_knowledge_management": "calm_analysis",
                "L7_quality_assurance": "professional_counseling",
                "L8_communication_integration": "warm_companion",
                "L9_security_ethics": "professional_counseling",
                "L10_lifecycle": "warm_companion",
            }
            registered = 0
            for layer_id, template in layer_template_map.items():
                if layer_id in layers:
                    adapter.register_layer_config(layer_id, template)
                    registered += 1
            logger.info(f"✅ 已注册 {registered} 层文艺性配置")
        except Exception as _art_e:
            logger.warning(f"文艺性配置注册失败: {_art_e}")

        return registry
    except Exception as e:
        logger.warning(f"层智能体初始化失败: {e}")
        return None


_layer_registry = _init_layer_agents()
if _layer_registry is not None:
    try:
        import core.deps.global_instances as _gi
        _gi.layer_registry = _layer_registry
    except Exception:
        pass


# ==================== API 降级管理 ====================

@app.get("/api/system/degradation")
async def get_degradation_status():
    """获取系统降级状态"""
    try:
        from api_degradation import get_degradation_manager
        mgr = get_degradation_manager()
        status = mgr.get_all_status()
        return {"success": True, **status}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.post("/api/system/degradation/reset")
async def reset_degradation(request: Dict):
    """重置指定组件的降级状态"""
    try:
        component = request.get("component", "")
        from api_degradation import get_degradation_manager
        mgr = get_degradation_manager()
        if component:
            mgr.reset_component(component)
            return {"success": True, "message": f"组件 {component} 已重置"}
        else:
            for name in ["llm", "kwm", "artistic", "evolution", "profile", "layers", "database"]:
                mgr.reset_component(name)
            return {"success": True, "message": "所有组件已重置"}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.post("/api/system/degradation/record-success")
async def record_degradation_success(request: Dict):
    """手动记录组件调用成功"""
    try:
        component = request.get("component", "")
        from api_degradation import get_degradation_manager
        mgr = get_degradation_manager()
        mgr.record_success(component)
        return {"success": True}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.post("/api/system/degradation/record-failure")
async def record_degradation_failure(request: Dict):
    """手动记录组件调用失败"""
    try:
        component = request.get("component", "")
        from api_degradation import get_degradation_manager
        mgr = get_degradation_manager()
        mgr.record_failure(component)
        return {"success": True}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/events/statistics")
async def get_event_statistics():
    """获取事件总线统计"""
    try:
        from event_bus import get_event_bus
        bus = get_event_bus()
        return {"success": True, "statistics": bus.get_statistics()}
    except Exception as e:
        return {"success": False, "error": str(e)}
@app.get("/api/events/recent")
async def get_recent_events(count: int = 50, topic: str = ""):
    """获取最近事件"""
    try:
        from event_bus import get_event_bus
        bus = get_event_bus()
        events = bus.get_recent_events(count=count, topic=topic)
        # 为每个事件添加 _display 格式化字段
        for e in events:
            if isinstance(e, dict) and "_display" not in e:
                e["_display"] = _format_event_for_display(e)
        return {"success": True, "events": events}
    except Exception as e:
        return {"success": False, "error": str(e)}




# ════════════════════ KOS 知识操作系统族 API ════════════════════

_KOS_ROOT = None
_KOS_MODULES = None


def _kos_modules():
    """动态加载项目根 KOS 模块(kos_registry/cross_os_discovery)

    用 importlib 按文件路径显式加载并覆盖 sys.modules,
    避免与 scene_code/kos_registry.py 旧版同名模块冲突。
    """
    global _KOS_ROOT, _KOS_MODULES
    import sys as _sys, os as _os, importlib.util
    if _KOS_ROOT is None:
        _KOS_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
        while not _os.path.exists(_os.path.join(_KOS_ROOT, "kos_registry.py")):
            _KOS_ROOT = _os.path.dirname(_KOS_ROOT)
    if _KOS_ROOT not in _sys.path:
        _sys.path.insert(0, _KOS_ROOT)
    if _KOS_MODULES is not None:
        return _KOS_MODULES

    def _force_load(name, fname):
        _sys.modules.pop(name, None)  # 清除可能冲突的旧模块(scene_code旧版)
        spec = importlib.util.spec_from_file_location(name, _os.path.join(_KOS_ROOT, fname))
        mod = importlib.util.module_from_spec(spec)
        _sys.modules[name] = mod
        spec.loader.exec_module(mod)
        return mod

    kr = _force_load("kos_registry", "kos_registry.py")
    cd = _force_load("cross_os_discovery", "cross_os_discovery.py")
    _KOS_MODULES = (kr.get_kos_registry(), cd.get_cross_os_discovery())
    return _KOS_MODULES


@app.get("/api/kos/os-list")
async def kos_os_list():
    """KOS: 列出所有子 OS"""
    try:
        reg, _ = _kos_modules()
        return {"success": True, **reg.list_os()}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/os/{os_name}")
async def kos_os_detail(os_name: str):
    """KOS: 单个 OS 详情"""
    try:
        reg, _ = _kos_modules()
        return {"success": True, **reg.get_os(os_name)}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/scan")
async def kos_scan(os_name: str = ""):
    """KOS: 扫描载体清单(单OS或全部)"""
    try:
        reg, _ = _kos_modules()
        return {"success": True, **reg.scan_os(os_name or None)}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/cross")
async def kos_cross(q: str = ""):
    """KOS: 跨 OS 关键词搜索"""
    try:
        reg, _ = _kos_modules()
        return {"success": True, **reg.cross_os_query(q)}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/contradictions")
async def kos_contradictions(use_llm: int = 0):
    """KOS: 跨 OS 矛盾检测"""
    try:
        _, disc = _kos_modules()
        return {"success": True, **disc.detect_cross_os_contradictions(use_llm=bool(use_llm))}
    except Exception as e:
        return {"success": False, "error": str(e)}


@app.get("/api/kos/gaps")
async def kos_gaps():
    """KOS: 跨域知识空白"""
    try:
        _, disc = _kos_modules()
        return {"success": True, **disc.find_knowledge_gaps()}
    except Exception as e:
        return {"success": False, "error": str(e)}


# ============ MedOS 四象限 API (细胞数字孪生 ①-④) ============

@app.get("/api/medos/quadrant")
async def medos_quadrant():
    """MedOS 四象限: 演化→检测→控制→治愈

    整合细胞数字孪生四个方向:
      evolution  — 克隆演化回溯(耐药克隆出现时刻, 方向②)
      detection  — 检测技术灵敏度差距(影像/ctDNA/超敏/分子早筛, 方向②)
      control    — 细胞命运控制状态(增殖/衰老/凋亡, 方向③)
      cure       — 疗效/治愈率(单药vs联合 + 虚拟筛选排序, 方向④/①)
    """
    try:
        import sys as _sys, os as _os
        _sc = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                            "services", "scene_code")
        if _sc not in _sys.path:
            _sys.path.insert(0, _sc)

        quadrant = {}
        # ── evolution + detection (方向②) ──
        try:
            from early_detection import CloneEvolution, DETECTION_TECHNOLOGIES
            ev = CloneEvolution()
            quadrant["evolution"] = {
                "resistance_origin_days": round(ev.resistance_origin(), 1),
                "tumor_now": ev.N_now,
                "resistant_freq_now": ev.freq_now,
                "resistant_cells_now": round(ev.n_res_now, 1),
                "interpretation": (
                    f"耐药克隆出现于约 {ev.resistance_origin():.0f} 天前, "
                    "晚期检出时耐药已注定"
                ),
            }
            gap_rows = ev.detection_technology_gap()
            try:
                from early_detection import metabolic_sentinel
                _sentinel = metabolic_sentinel()
            except Exception:
                _sentinel = {"signals": [], "title": "代谢前哨(数据缺失)"}
            try:
                from cross_os_fusion import panel_detection_quadrant
                _panel = panel_detection_quadrant()
            except Exception:
                _panel = {"protocol": {}, "panel_markers": 0,
                          "phenotype_clusters": {}}
            quadrant["detection"] = {
                "technologies": gap_rows,
                "cure_curve_solo": ev.cure_curve("Vemurafenib"),
                "metabolic_sentinel": _sentinel,
                "metabolic_panel": _panel,
                "interpretation": (
                    f"常规影像检出时治愈 {gap_rows[0]['cure_prob']*100:.1f}% vs "
                    f"分子早筛 {gap_rows[-2]['cure_prob']*100:.1f}% / "
                    f"代谢组学前哨 {gap_rows[-1]['cure_prob']*100:.1f}% → "
                    "灵敏度每升一档治愈率上一台阶; 代谢组学是比分子早筛更早的无创信号"
                ),
            }
        except Exception as e:
            quadrant["evolution"] = {"error": str(e)}
            quadrant["detection"] = {"error": str(e)}

        # ── control (方向③) ──
        try:
            from cancer_control_mechanism import evaluate_control, discover_control_knowledge
            normal = evaluate_control(p53=0.9, p16=0.85, damage=0.3)
            escape = evaluate_control(p53=0.2, p16=0.2, damage=0.5)
            restored = evaluate_control(p53=0.8, p16=0.2, damage=0.5)
            quadrant["control"] = {
                "normal": {**normal["distribution"], "state": normal["control_state"]},
                "escape": {**escape["distribution"], "state": escape["control_state"]},
                "restored_by_p53": {**restored["distribution"], "state": restored["control_state"]},
                "knowledge": discover_control_knowledge(),
                "interpretation": (
                    f"正常: {normal['control_state']}; p53/p16 双缺失→增殖失控 "
                    f"{escape['distribution']['proliferating']*100:.0f}%; "
                    f"p53 再激活→凋亡恢复 {restored['distribution']['apoptotic']*100:.0f}%"
                ),
            }
        except Exception as e:
            quadrant["control"] = {"error": str(e)}

        # ── cure (方向④/①) ──
        try:
            from cure_probability import evaluate_cure
            from drug_screening import virtual_screen
            solo = evaluate_cure("Vemurafenib")
            combo = evaluate_cure("Vemurafenib+Cobimetinib")
            screen = virtual_screen()
            quadrant["cure"] = {
                "solo": solo,
                "combo": combo,
                "screen_ranked": [{
                    "drug": r["drug"], "type": r["drug_type"],
                    "cure_prob": r["cure_prob"], "remission_prob": r["remission_prob"],
                    "relapse_mechanism": r["dominant_relapse_mechanism"],
                } for r in screen],
                "best_drug": screen[0]["drug"] if screen else None,
                "interpretation": (
                    f"单药治愈 {solo['cure_prob']*100:.1f}% vs 联合 {combo['cure_prob']*100:.1f}%"
                    f" vs 最优 {screen[0]['drug'] if screen else '—'} "
                    f"{screen[0]['cure_prob']*100:.1f}% → 根治瓶颈在免疫与新生耐药"
                ),
            }
            # 证据状态角标 (方向①筛选 H1-H3 + 方向④治愈 H10-H12)
            from medos_evidence_trace import get_evidence_status
            _ev = get_evidence_status()
            quadrant["cure"]["evidence"] = [
                {"id": _hid, "claim": _ev[_hid]["claim"],
                 "state": _ev[_hid]["evidence_state"],
                 "pmids": _ev[_hid]["pmids"]}
                for _hid in ("H1", "H2", "H3", "H10", "H11", "H12")
                if _ev.get(_hid)
            ]
            # 深度应答展示 (异常应答者免疫维度: 免疫热/冷 → CR 潜力)
            try:
                from super_responder_immune import CASE_PROFILES, ImmuneProfile, \
                    tumor_immune_boost, super_responder_score
                from pkpd_tme_bridge import EfficacyPredictor, TmePenalty
                _pred = EfficacyPredictor()
                _tiers = []
                for _label, _cid in (("热肿瘤", "CASE-02"), ("中-热", "CASE-01"),
                                     ("冷肿瘤", "CASE-06")):
                    _prof = CASE_PROFILES.get(_cid, {})
                    _t = dict(TmePenalty.DEFAULT_MELANOMA_TME)
                    _t.update(ldh=245, ecog=0, age=45, sex="F")
                    _t.update(_prof)
                    _boost = tumor_immune_boost(_t)
                    _sr = super_responder_score(ImmuneProfile.from_tme(_t))
                    _r = _pred.predict_combination("Dabrafenib", "Trametinib", tme=_t)
                    _tiers.append({
                        "tier": _label, "case_id": _cid,
                        "immune_boost": _boost["boost_factor"],
                        "hot_tumor": _boost.get("hot_tumor", False),
                        "cr_potential_pct": _r.get("predicted_depth_pct", 0),
                        "super_responder_score": _sr["score"],
                        "level": _sr["level"],
                    })
                _n_hot = sum(1 for p in CASE_PROFILES.values() if p.get("til_score", 0) >= 2)
                _n_cold = sum(1 for p in CASE_PROFILES.values() if p.get("til_score", 0) == 0)
                quadrant["cure"]["depth_response"] = {
                    "tiers": _tiers,
                    "case_profiles": {"total": len(CASE_PROFILES),
                                      "hot_tumor": _n_hot, "cold_tumor": _n_cold},
                    "interpretation": (
                        f"免疫热肿瘤(高TIL/TMB) 深度应答 CR 潜力 "
                        f"{_tiers[0]['cr_potential_pct']}% vs 冷肿瘤 "
                        f"{_tiers[2]['cr_potential_pct']}% → "
                        "同 ORR 下应答深度由肿瘤免疫微环境决定"
                    ),
                }
            except Exception:
                pass  # 免疫维度数据缺失时不展示
            # 代谢维度: 双稳态肿瘤-免疫代谢模型 (代谢-凋亡耦合v2 + GLS2连续抑制)
            try:
                from tumor_immune_metabolism import TumorImmuneMetabolism
                _mt = TumorImmuneMetabolism()
                _gamma = 0.9  # KEAP1/MYC 谷氨酰胺依赖
                _gs1 = _mt.dose_to_gs1_eff(136.0)  # B1 校准剂量
                _meta_rows = []
                for _eff in (0.0, 0.3, 0.5, 1.0):
                    _ts, _rr = _mt.simulate(gs1=_gs1, pd1=0.0, gamma=_gamma,
                                            gs2=True, gs2_eff=_eff, t_end=180.0)
                    _tc = _rr[-1][1]
                    _t_comp = next((_ts[i] for i, _r in enumerate(_rr) if _r[3] >= 0.5), None)
                    _t_rec = None
                    if _t_comp is not None:
                        _t_rec = next((_ts[i] for i, _r in enumerate(_rr)
                                       if _ts[i] >= _t_comp and _r[1] >= 5e7), None)
                    _meta_rows.append({
                        "gs2_eff": _eff, "Tc_end": round(_tc),
                        "recurrence_days": round(_t_rec, 1) if _t_rec else None,
                        "recurred": _t_rec is not None,
                    })
                _, _rr_combo = _mt.simulate(gs1=_gs1, pd1=0.6, gamma=_gamma,
                                            gs2=True, gs2_eff=0.5, t_end=180.0)
                quadrant["cure"]["metabolic_theranostics"] = {
                    "genotype": "KEAP1/MYC (谷氨酰胺依赖)",
                    "drug": "B1 (GLS1, 136mg QD → gs1_eff={:.3f})".format(_gs1),
                    "gs2_eff_scan": _meta_rows,
                    "combo_pd1_Tc": round(_rr_combo[-1][1]),
                    "interpretation": (
                        "代谢-凋亡耦合下单药 GLS1 直接缩小高依赖肿瘤; "
                        "GLS2 部分抑制(≥30%)即阻止复发 — 不需完全阻断; "
                        "+PD-1 免疫放大进一步清零. 代谢与免疫双引擎互补."
                    ),
                }
            except Exception:
                pass  # 代谢模型缺失时不展示
            # 双引擎交叉: 免疫 tier → 免疫逃逸 supp → 代谢疗效 (integrated_efficacy)
            try:
                from tumor_immune_metabolism import TumorImmuneMetabolism, Params
                import math as _math
                _log10 = _math.log10  # 残瘤对数降幅
                # 免疫 tier → 免疫逃逸强度映射 (热=低逃逸, 冷=高逃逸)
                _supp_map = {"热肿瘤": 0.3, "中-热": 0.5, "冷肿瘤": 0.7}
                _cross = []
                for _t in _tiers:
                    _supp = _supp_map.get(_t["tier"], 0.5)
                    _m2 = TumorImmuneMetabolism(Params(immune_supp=_supp))
                    _gs1e = _m2.dose_to_gs1_eff(136.0)
                    # 代谢单药 (无免疫放大) vs +PD-1 (解除逃逸)
                    _, _mono = _m2.simulate(gs1=_gs1e, pd1=0.0, gamma=0.9,
                                            gs2=True, gs2_eff=0.5, t_end=180.0)
                    _, _comb = _m2.simulate(gs1=_gs1e, pd1=0.6, gamma=0.9,
                                            gs2=True, gs2_eff=0.5, t_end=180.0)
                    _cross.append({
                        "tier": _t["tier"],
                        "immune_boost": _t["immune_boost"],
                        "cr_potential_pct": _t["cr_potential_pct"],
                        "immune_supp": _supp,
                        "metabolic_mono_Tc": round(_mono[-1][1]),
                        "metabolic_combo_pd1_Tc": round(_comb[-1][1]),
                    })
                # 免疫放大增益 (PD-1 相对单药的残瘤降幅)
                for _c in _cross:
                    _c["pd1_gain_pct"] = round(
                        (1 - _c["metabolic_combo_pd1_Tc"] / max(_c["metabolic_mono_Tc"], 1)) * 100, 1)
                _hot, _cold = _cross[0], _cross[2]
                # 残瘤对数降幅 (更稳健的联合增益指标, 避免全接近100%)
                for _c in _cross:
                    _c["log10_reduction"] = round(
                        _log10(_c["metabolic_mono_Tc"] / max(_c["metabolic_combo_pd1_Tc"], 1)), 1)
                quadrant["cure"]["integrated_efficacy"] = {
                    "view": "代谢+免疫 双引擎交叉 (B1 136mg QD, γ=0.9, GLS2 50%抑制)",
                    "cross": _cross,
                    "interpretation": (
                        f"免疫逃逸决定代谢疗效上限: 热肿瘤(低逃逸 supp=0.3) 代谢单药 "
                        f"Tc {_hot['metabolic_mono_Tc']:,} vs 冷肿瘤(高逃逸 supp=0.7) "
                        f"Tc {_cold['metabolic_mono_Tc']:,} — 代谢饿死均有效但冷肿瘤残瘤更高; "
                        f"+PD-1 残瘤对数降幅 热 {_hot['log10_reduction']} log vs 冷 "
                        f"{_cold['log10_reduction']} log — 免疫逃逸越强联合越必要; "
                        f"免疫深度应答 (CR 潜力 热 {_hot['cr_potential_pct']:.0f}% vs 冷 "
                        f"{_cold['cr_potential_pct']:.0f}%) 与代谢联合叠加 → 完整疗效视图."
                    ),
                }
            except Exception:
                pass  # 双引擎交叉数据缺失时不展示
        except Exception as e:
            quadrant["cure"] = {"error": str(e)}

        return {"success": True, "quadrant": quadrant,
                "note": "机制模型示意(文献参数), 需真实临床/实验校准"}
    except Exception as e:
        return {"success": False, "error": str(e)}


if __name__ == "__main__":
    import uvicorn
    import queue
    import threading

    # ==================== 感知 → CRS 实时联动（常驻 worker，非单次 reason）====================
    # 项目根入 path，便于 import conscious_reasoning_system
    _root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    if _root not in sys.path:
        sys.path.insert(0, _root)

    _perception_inbox = queue.Queue()
    _crs_perception_stats = {"done": 0, "last_quality": None, "last_entities": 0,
                             "last_source": None, "queue_depth": 0, "last_error": None,
                             "mechanisms_done": 0, "last_mechanisms": None,
                             "robot_entities": 0, "last_robot_merge": None,
                             "last_robot_derive": None, "last_robot_app": None}

    def _run_mechanisms(tasks):
        """把感知任务域喂给 grand_unified 三大机制(信令+分工+演化)，返回指标。"""
        from virtual_humanoid.grand_unified_demo import (Agent, AgentCenter, run_domain,
                                                         cem, vec_to_agents)
        bases = [(0.0, 0.4), (0.0, -0.4), (0.0, 0.0)]

        def _manual():
            b = bases
            return [Agent("A0", b[0], 0.50, 1.0, 0.0, 0.2),
                    Agent("A1", b[1], 0.20, 0.0, 1.0, 0.2),
                    Agent("A2", b[2], 0.30, 0.2, 0.2, 1.0)]

        r = run_domain(_manual(), AgentCenter(), tasks, use_signal=True, use_claim=True,
                       max_steps=140)
        fitness = (lambda vec: run_domain(vec_to_agents(vec, bases), AgentCenter(),
                                          tasks, use_signal=True, use_claim=True,
                                          max_steps=140)["coverage"])
        hist = cem(fitness, pop=10, gens=8, top_k=3, seed=1)
        return {"coverage": r["coverage"], "steps": r["steps"],
                "evo_mean_start": hist[0]["mean"], "evo_mean_end": hist[-1]["mean"],
                "evo_best": max(h["best"] for h in hist)}

    def _perception_crs_worker():
        """常驻循环：消费感知事件 → unified_perceive → CRS.reason → 三大机制 端到端联动。"""
        from core.scene_world.perception_adapter import PerceptionAdapter
        try:
            from conscious_reasoning_system import ConsciousReasoningSystem
        except Exception:
            ConsciousReasoningSystem = None
        # 让 unified_api 能 import virtual_humanoid（三大机制全景 demo）
        _scene_code = os.path.abspath(os.path.join(os.path.dirname(__file__), "services", "scene_code"))
        if _scene_code not in sys.path:
            sys.path.insert(0, _scene_code)
        engine = None
        while True:
            ev = _perception_inbox.get()
            try:
                pa = PerceptionAdapter()
                r = pa.unified_perceive(source_type=ev.get("source_type", "file"),
                                        source_params=ev.get("source_params", {}),
                                        auto_synthesize=False)
                ids = (list(r.scene.get_entity_ids()) if hasattr(r.scene, "get_entity_ids")
                       else list(getattr(r.scene, "entities", {}).keys()))
                ents = []
                for eid in ids[:30]:
                    ent = (r.scene.get_entity(eid) if hasattr(r.scene, "get_entity")
                           else getattr(r.scene, "entities", {}).get(eid))
                    attrs = getattr(ent, "attributes", {}) or {}
                    ents.append({"id": eid, "name": getattr(ent, "name", eid) or str(eid),
                                 "attributes": {k: str(v)[:80] for k, v in attrs.items()}})
                quality = None
                if ConsciousReasoningSystem is not None:
                    if engine is None:
                        engine = ConsciousReasoningSystem()
                    out = engine.reason(scene={"perception": r.to_dict(), "entities": ents,
                                               "relations": r.relations_count})
                    rq = (out or {}).get("reasoning_result", {}).get("reasoning_quality", {})
                    quality = rq.get("overall_consciousness")
                _crs_perception_stats["done"] += 1
                _crs_perception_stats["last_quality"] = quality
                _crs_perception_stats["last_entities"] = len(ents)
                _crs_perception_stats["last_source"] = f"{ev.get('source_type')}:{len(ents)}"

                # 感知 → 三大机制 端到端：产物转任务域喂信令+分工+演化
                try:
                    from virtual_humanoid.real_backend_demo import build_tasks_from_perception
                    tasks, info = build_tasks_from_perception(r)
                    mech = _run_mechanisms(tasks)
                    _crs_perception_stats["mechanisms_done"] += 1
                    _crs_perception_stats["last_mechanisms"] = mech
                    logger.info(f"[感知→CRS→三大机制] 任务域{len(tasks)} 覆盖率={mech['coverage']} "
                                f"步数={mech['steps']} 演化{mech['evo_mean_start']}->{mech['evo_mean_end']}")
                except Exception as me:
                    _crs_perception_stats["last_error"] = f"mech:{type(me).__name__}: {me}"
                    logger.warning(f"[感知→CRS→三大机制] 失败: {type(me).__name__}: {me}")

                # 感知 → to_scene 归并进 robot-scene（场景合成/环境实时演进）
                try:
                    from virtual_humanoid.scene_registry_bridge import merge_perception_into_robot_scene
                    _reg = _get_scene_registry()
                    _mstat = merge_perception_into_robot_scene(r, registry=_reg) if _reg else None
                    if _mstat:
                        _crs_perception_stats["robot_entities"] = _mstat.get("entities", 0)
                        _crs_perception_stats["last_robot_merge"] = _mstat
                        logger.info(f"[感知→robot场景] 归并: 新增{_mstat['added']} 更新{_mstat['updated']} "
                                    f"场景实体={_mstat['entities']}")
                except Exception as rm:
                    _crs_perception_stats["last_error"] = f"robmerge:{type(rm).__name__}: {rm}"
                    logger.warning(f"[感知→robot场景] 归并失败: {type(rm).__name__}: {rm}")

                # 感知 → 场景代数 combine（关系级合成 robot-scene-derived）
                try:
                    from virtual_humanoid.scene_registry_bridge import derive_robot_scene_from_perception
                    _dstat = derive_robot_scene_from_perception(r.scene, registry=_reg) if (_reg and hasattr(r, "scene")) else None
                    if _dstat:
                        _crs_perception_stats["last_robot_derive"] = _dstat
                        logger.info(f"[感知→场景代数] 派生 robot-scene-derived: "
                                    f"实体={_dstat['entities']} 关系={_dstat['relations']} "
                                    f"策略={_dstat['strategy']}")
                except Exception as rd:
                    _crs_perception_stats["last_error"] = f"robderive:{type(rd).__name__}: {rd}"
                    logger.warning(f"[感知→场景代数] 派生失败: {type(rd).__name__}: {rd}")

                # 感知 → SceneSynthesis 应用注册（凝缩路径：感知场景→robot-scene 互补）
                try:
                    from virtual_humanoid.scene_registry_bridge import ensure_robot_synthesis_app
                    _astat = ensure_robot_synthesis_app(perception_scene=r.scene, registry=_reg) \
                        if _reg else None
                    if _astat:
                        _crs_perception_stats["last_robot_app"] = _astat
                        logger.info(f"[感知→合成应用] {_astat['name']} "
                                    f"gain={_astat['condensation_gain']} "
                                    f"value={_astat['value_score']} paths={_astat['paths_found']} "
                                    f"already={_astat['already']}")
                except Exception as ra:
                    _crs_perception_stats["last_error"] = f"robapp:{type(ra).__name__}: {ra}"
                    logger.warning(f"[感知→合成应用] 注册失败: {type(ra).__name__}: {ra}")

                logger.info(f"[感知→CRS] 实时联动处理完成: source={ev.get('source_type')} "
                            f"实体={len(ents)} 关系={r.relations_count} 认知质量={quality} "
                            f"累计={_crs_perception_stats['done']}")
            except Exception as e:
                _crs_perception_stats["last_error"] = f"{type(e).__name__}: {e}"
                logger.warning(f"[感知→CRS] 联动处理失败: {type(e).__name__}: {e}")
            finally:
                _crs_perception_stats["queue_depth"] = _perception_inbox.qsize()

    @app.get("/api/crs/perception/status")
    def _crs_perception_status():
        return {"ok": True, "stats": _crs_perception_stats,
                "robot_scene": _robot_scene_summary()}

    @app.post("/api/robot/autonomous")
    def _robot_autonomous(req: dict):
        """目标驱动自治: 规划(subgoal)→执行→评估→重规划。"""
        try:
            from virtual_humanoid.scene_registry_bridge import robot_autonomous_loop
            _reg = _get_scene_registry()
            return {"ok": True,
                    "result": robot_autonomous_loop(req.get("goal", ""), registry=_reg,
                                                    max_steps=int(req.get("max_steps", 5)))}
        except Exception as e:
            logger.warning(f"[RobotAutonomous] 自治失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/longhaul")
    def _robot_longhaul(req: dict):
        """端到端长程巡逻任务: 跨省多目标, 决策→执行(真实OSM)→学习闭环。"""
        try:
            from virtual_humanoid.scene_registry_bridge import robot_longhaul
            _reg = _get_scene_registry()
            return {"ok": True,
                    "result": robot_longhaul(
                        mission=req.get("mission", "长程巡逻"),
                        registry=_reg,
                        provinces=req.get("provinces"),
                        targets=req.get("targets"),
                        narrate=req.get("narrate", True),
                        max_steps=req.get("max_steps"),
                        env_battery=float(req.get("env_battery", 800.0)))}
        except Exception as e:
            logger.warning(f"[RobotLonghaul] 长程失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/execute")
    def _robot_execute(req: dict):
        """执行决策输出(行动闭环): 受控环境执行 selected_action → 结果回填效用。"""
        try:
            from virtual_humanoid.scene_registry_bridge import robot_execute
            _reg = _get_scene_registry()
            return {"ok": True,
                    "result": robot_execute(_reg, decision=req.get("decision"),
                                            params=req.get("params") or {})}
        except Exception as e:
            logger.warning(f"[RobotExecute] 执行失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/quality/governance")
    def _quality_governance():
        """质量治理总览：六处执行路径状态+质量基线, 供可观测看板。"""
        from virtual_humanoid.scene_registry_bridge import quality_governance_summary
        reg = _get_scene_registry()
        return {"ok": True, "governance": quality_governance_summary(reg)}

    @app.post("/api/robot/adjudicate")
    def _robot_adjudicate(req: dict):
        """质量基线驱动冲突裁决服务：两候选比较，高质量胜。"""
        from virtual_humanoid.scene_registry_bridge import adjudicate_by_quality
        reg = _get_scene_registry()
        return {"ok": True,
                "result": adjudicate_by_quality(req.get("a"), req.get("b"), registry=reg)}

    @app.post("/api/robot/reinforce")
    def _robot_reinforce(req: dict):
        """质量基线驱动记忆强化：返回按世界模型质量计算的强化强度/权重。"""
        from virtual_humanoid.scene_registry_bridge import reinforce_memory_by_quality
        reg = _get_scene_registry()
        return {"ok": True,
                "result": reinforce_memory_by_quality(registry=reg,
                                                      item=req.get("item"),
                                                      base_load=req.get("base_load", 1.0))}

    @app.get("/api/robot/revalidate")
    def _robot_revalidate():
        """决策回验数据驱动: 按省密度分级统计成功率, 对比验证'密度优先'是否提升效能。"""
        from virtual_humanoid.scene_registry_bridge import decision_revalidation_report
        reg = _get_scene_registry()
        return {"ok": True, "result": decision_revalidation_report(reg)}

    @app.post("/api/robot/locate")
    def _robot_locate(req: dict):
        """接真实无人机/机器人 GPS 回传: GPS→本地costmap坐标+可达性+更新ego。"""
        from virtual_humanoid.scene_registry_bridge import robot_locate
        reg = _get_scene_registry()
        return {"ok": True,
                "result": robot_locate(lat=req.get("lat"), lng=req.get("lng"),
                                       registry=reg, province=req.get("province", ""))}

    @app.post("/api/robot/inject-perceptions")
    def _robot_inject_perceptions(req: dict):
        """注入演示感知实体到 robot-scene, 使认知地图可显示(行人B运动/未知影新现/车C静止)。"""
        try:
            from virtual_humanoid.scene_registry_bridge import inject_demo_perceptions
            reg = _get_scene_registry()
            return {"ok": True, "result": inject_demo_perceptions(reg)}
        except Exception as e:
            logger.warning(f"[InjectPerceptions] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/industry/logistics")
    def _industry_logistics(req: dict):
        """物流配送场景: GPS起终点→真实OSM路网A*配送路径+距离+ETA。"""
        try:
            from virtual_humanoid.industry_scenes import logistics_route
            return {"ok": True,
                    "result": logistics_route(from_gps=req.get("from_gps"),
                                              to_gps=req.get("to_gps"),
                                              province=req.get("province", "shanghai"),
                                              window_m=float(req.get("window_m", 400.0)))}
        except Exception as e:
            logger.warning(f"[IndustryLogistics] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/industry/emergency")
    def _industry_emergency(req: dict):
        """应急响应场景: GPS接警→真实OSM路网救援路径+密度分级调度。"""
        try:
            from virtual_humanoid.industry_scenes import emergency_route
            return {"ok": True,
                    "result": emergency_route(incident_gps=req.get("incident_gps"),
                                              province=req.get("province", "guangdong"),
                                              window_m=float(req.get("window_m", 400.0)))}
        except Exception as e:
            logger.warning(f"[IndustryEmergency] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/industry/social")
    def _industry_social(req: dict):
        """[行业+人机交流] 物流/应急路线规划, 同时把沿途感知的人转社交建议(提出服务)。

        scene_type=logistics/emergency; province=省份; 可选 from_gps/to_gps/incident_gps。
        内部先跑 robot_decide 取认知 → industry_social 聚合路线 + social_offer。
        """
        try:
            from virtual_humanoid.scene_registry_bridge import robot_decide
            from virtual_humanoid.industry_scenes import industry_social
            _reg = _get_scene_registry()
            scene_type = str(req.get("scene_type", "logistics"))
            province = str(req.get("province", "shanghai"))
            # 先跑一次认知(沿途感知人), 供社交意图判定
            cog = None
            try:
                dec = robot_decide(_reg, action="what_to_do")
                cog = (dec.get("decision") or {}).get("cognition") or None
            except Exception:
                cog = None
            res = industry_social(
                scene_type=scene_type, province=province,
                from_gps=req.get("from_gps"), to_gps=req.get("to_gps"),
                incident_gps=req.get("incident_gps"),
                window_m=float(req.get("window_m", 400.0)),
                cognition=cog,
                avoidance=req.get("avoidance"),
            )
            # 人接受衔接: 接受沿途人提的服务 → 执行该行业路线(物流送达/应急到达)
            route = res.get("route") or {}
            if req.get("accept") and isinstance(route, dict) and route.get("ok"):
                so = route.get("social") or {}
                res["accepted"] = {
                    "accepted": True,
                    "person": so.get("person"),
                    "service_action": so.get("service_action"),
                    "executed": True,
                    "scene": scene_type,
                    "delivered_path": route.get("path_len"),
                    "distance_km": route.get("distance_km"),
                    "eta_min": route.get("eta_min"),
                    "note": "人已接受服务, 机器人执行该行业路线(" + ("物流送达" if scene_type == "logistics" else "应急到达") + ")",
                }
                # 行动结果回填(记录该行业执行到效用历史/世界演化), 复用 robot_execute 记录
                try:
                    from virtual_humanoid.scene_registry_bridge import robot_execute
                    _action = "plan_to" if scene_type == "logistics" else "respond"
                    _dec = {"selected_action": _action, "capabilities": [_action]}
                    _params = {"executor": "sim", "x": 6.0, "y": 5.0, "province": province}
                    exec_out = robot_execute(_reg, decision=_dec, params=_params)
                    res["accepted"]["exec_reported"] = bool(exec_out.get("result", {}).get("success", False))
                except Exception as _ee:
                    res["accepted"]["exec_reported"] = False
            return {"ok": True, "result": res}
        except Exception as e:
            logger.warning(f"[IndustrySocial] 行业社交失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene-code/simple-task")
    def _scene_code_simple_task(req: dict):
        """iFlow→scene code 简单任务下放通道：按复杂度路由低成本 LLM 执行。

        简单任务→qwen-flash(低成本) fallback 本地; 复杂任务→26B本地/DeepSeek;
        返回结构化的 LLM 结果(含 usage token 看板)。供 iFlow 把简单问题下放给 scene code。
        """
        try:
            from services.scene_code.kernel import run_simple_task
            _task = asyncio.run(run_simple_task(
                prompt=req.get("prompt", ""),
                system=req.get("system"),
                model=req.get("model"),
                max_tokens=int(req.get("max_tokens", 512)),
                temperature=float(req.get("temperature", 0.3)),
            ))
            return {"ok": bool(_task.get("ok")), "result": _task}
        except Exception as e:
            logger.warning(f"[SimpleTask] 下放失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/social")
    def _robot_social(providers: str = None, person: str = "人", person_reply: str = "",
                      begin: bool = False, use_agi: bool = True, lang: str = None,
                      domain: str = ""):
        """[人机交流] 从当前决策/认知推断社交建议并推进人机会话(单端点闭环, 可注入领域专业服务)。

        基础: 复用 robot_decide 产出的 cognition, 经 social_inference 判定"哪些人是人、其意图、
              该提什么服务"。返回 {people, interactions, services, should_interact, top_target}。
        推进会话: 传 person_reply(人回复) 或 begin(接受执行), 用 SocialSession 推进该人的
              提议→回复(接受/拒绝/要什么)→执行 状态, 结果并入 resp['interaction']。
        (因 interact 端点受框架 BaseHTTPMiddleware 递归 bug 影响, 会话推进在此共用同一 GET 端点。)
        """
        try:
            from virtual_humanoid.scene_registry_bridge import robot_decide, social_inference
            from virtual_humanoid.scene_registry_bridge import social_guidance
            from virtual_humanoid.human_interaction import SocialSession
            _reg = _get_scene_registry()
            dec = robot_decide(_reg, action="what_to_do")
            cog = (dec.get("decision") or {}).get("cognition") or {}
            # 多传感器融合: 把 MultiSensorHub 摄入的真实 camera/lidar 目标(cognition_ready)
            # 并入 cognition(按 name+eid 去重) — 真实传感器里的人→detect_people→社交提议
            try:
                from virtual_humanoid.multimodal_perception import get_hub
                _hb_snap = get_hub().motion_snapshot()
                _hb_recs = _hb_snap.get("recognitions") or []
                _exist = {(r.get("name"), r.get("eid")) for r in (cog.get("recognitions") or [])}
                _add = [r for r in _hb_recs if (r.get("name"), r.get("eid")) not in _exist]
                if _add:
                    cog["recognitions"] = list(cog.get("recognitions") or []) + _add
                    cog["attention_focus"] = (cog.get("attention_focus") or []) + \
                        [a for a in (_hb_snap.get("attention_focus") or [])
                         if a.get("name") not in {x.get("name") for x in (cog.get("attention_focus") or [])}]
            except Exception as _hf:
                logger.warning(f"[RobotSocial] 传感器认知融合跳过: {type(_hf).__name__}: {_hf}")
            # 场景语义分类: 未显式指定域时, 视觉检测(认知目标类型)+人文本联合自动定域
            if not domain:
                try:
                    from virtual_humanoid.expert_knowledge import classify_scene
                    _dets = [{"type": r.get("type")
                              or (r.get("concept") or {}).get("concept_type")
                              or (r.get("concept") or {}).get("attributes", {}).get("type")
                              or r.get("kind") or ""}
                             for r in (cog.get("recognitions") or [])]
                    _sc = classify_scene(text=person_reply or "", detections=_dets)
                    domain = _sc.get("domain", "")
                    cog["scene"] = _sc.get("scene")
                except Exception:
                    pass
            si = social_inference(cog, domain=domain)
            sg = social_guidance(cog, domain=domain)
            # 倒地人检测 → 紧急救助标记(零交互: 巡逻发现即主动介入, 跳过提议确认)
            if any((r.get("type")
                    or (r.get("concept") or {}).get("concept_type")
                    or (r.get("concept") or {}).get("attributes", {}).get("type")
                    or r.get("kind")) == "fallen_person"
                   for r in (cog.get("recognitions") or [])):
                cog["emergency_rescue"] = True
                domain = domain or "medical"
            si["should_interact"] = sg.get("should_interact")
            si["top_target"] = sg.get("top_target")
            si["domain"] = domain            # 知识域(显式指定或场景语义分类自动判定)
            si["scene"] = cog.get("scene")   # 场景标签(如 medical_scene)
            si["emergency_rescue"] = cog.get("emergency_rescue", False)
            # 会话推进(若本端传了 person_reply/begin)
            if person_reply or begin:
                person = str(person)
                sess = _get_or_load_social_session(person)
                if sess is None:
                    from virtual_humanoid.human_interaction import SocialSession
                    sess = SocialSession(person)
                    _get_social_sessions()[person] = sess
                ev = {}
                if person_reply:
                    ev = sess.respond(str(person_reply), use_agi=bool(use_agi), lang=lang)
                    # 人类档案: 交互反馈→信任度/关系动态更新(OtherKnowledge 模式)
                    try:
                        from virtual_humanoid.ped_memory import get_ped_memory
                        _kind = "accepted" if ev.get("accepted") else (
                            "rejected" if ev.get("intent") == "reject" else "chat")
                        get_ped_memory().record_interaction(str(person), _kind,
                                                            str(person_reply)[:60])
                    except Exception:
                        pass
                exec_result = None
                if begin:
                    ev = sess.begin()
                    # 人接受(executing) → 自动执行社交动作(guide/yield/accompany/respond)
                    svc_action = (sess.offer or {}).get("primary_service", {}).get("action") or \
                                 (ev.get("service") or {}).get("id")
                    if not svc_action:
                        # 兜底: 从会话 log 最后一条 respond 的 parsed.service.id 取(人接受的服务)
                        for _lg in reversed(sess.summary().get("log", [])):
                            _ps = (_lg.get("parsed") or {}).get("service")
                            if isinstance(_ps, dict) and _ps.get("id"):
                                svc_action = _ps.get("id")
                                break
                    if svc_action in ("guide", "yield", "accompany", "respond", "approach_person"):
                        try:
                            from virtual_humanoid.scene_registry_bridge import robot_execute
                            _social_dec = {"selected_action": svc_action, "capabilities": [svc_action],
                                           "social": sg}
                            _px = (sg.get("top_target") or {}).get("target")
                            _params = {"executor": "sim", "x": 6.0, "y": 5.0}
                            exec_out = robot_execute(_reg, decision=_social_dec, params=_params)
                            _res2 = exec_out.get("result") or {}
                            _inner = _res2.get("result") or {}
                            exec_result = {"service": svc_action,
                                           "success": bool(_res2.get("success", _inner.get("success", False))),
                                           "path_len": _inner.get("path_len") or _res2.get("path_len"),
                                           "target": _inner.get("target") or _res2.get("target"),
                                           "error": _inner.get("error") or _res2.get("error") or exec_out.get("error"),
                                           "gate": exec_out.get("gate")}
                        except Exception as _ee:
                            exec_result = {"service": svc_action, "success": False,
                                           "error": f"{type(_ee).__name__}: {_ee}"}
                ev["interaction"] = {
                    "state": sess.state,
                    "person": person,
                    "accepted": ev.get("accepted"),
                    "intent": ev.get("intent"),
                    "reply": ev.get("reply", ""),
                    "service": {"id": (ev.get("service") or {}).get("id"),
                                "name": (ev.get("service") or {}).get("name")},
                    "log_count": len(sess.summary().get("log", [])),
                }
                if exec_result:
                    ev["interaction"]["exec_result"] = exec_result
                si["interaction"] = ev["interaction"]
                # 服务状态持久化(会话落盘, 重启可恢复)
                try:
                    sess.save()
                except Exception:
                    pass
                # 领域知识自增长: 从真实服务反馈学习(接受/拒绝/执行成败→载体经验增强)
                try:
                    from virtual_humanoid.domain_learning import learn_from_session
                    _lr = learn_from_session(sess, domain=domain, exec_result=exec_result)
                    _cu = _lr.get("carrier_update") or {}
                    si["learning"] = {"learned": bool(_lr.get("learned")),
                                      "events": int(_lr.get("events_recorded", 0)),
                                      "carrier_updated": bool(_cu.get("updated")),
                                      "carriers": list(_cu.get("carriers", [])),
                                      "reason": str(_cu.get("reason", ""))[:120]}
                except Exception as _le:
                    si["learning"] = {"learned": False, "error": f"{type(_le).__name__}: {_le}"[:120]}
            return {"ok": True, "result": si}
        except Exception as e:
            logger.warning(f"[RobotSocial] 交流失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/interact")
    def _robot_interact(person: str = "人", person_reply: str = "",
                        begin: bool = False, use_agi: bool = True, lang: str = None):
        """[人机交流] 推进一次'机器人-人'会话: 提出服务→等人回复→接受/拒绝→执行(支持中/英/日)。

        person: 对话对象名字(从 /api/robot/social 的 people 取)
        person_reply: 人回复的自由文本(用 AGI 全链理解, 判断接受/拒绝/要什么)
        begin: True 表示人已接受, 转入执行
        use_agi: 是否走 AGI 全链(默认 False 用确定性规则, 传 True 才尝试 AGI)
        session 按 person 在模块级 _SOCIAL_SESSIONS 保持(单机演示)。
        """
        try:
            from virtual_humanoid.human_interaction import SocialSession
            person = str(person)
            sess = _get_or_load_social_session(person)
            if sess is None:
                sess = SocialSession(person)
                _get_social_sessions()[person] = sess
            res = {}
            if person_reply:
                res = sess.respond(str(person_reply), use_agi=bool(use_agi), lang=lang)
            if begin:
                res = sess.begin()
            # 服务状态持久化(会话落盘, 重启可恢复)
            try:
                sess.save()
            except Exception:
                pass
            # 领域知识自增长(通用域: 只记反馈统计, 不更新领域载体)
            learning = None
            try:
                from virtual_humanoid.domain_learning import learn_from_session
                _lr = learn_from_session(sess, domain="", exec_result=None)
                _cu = _lr.get("carrier_update") or {}
                learning = {"learned": bool(_lr.get("learned")),
                            "events": int(_lr.get("events_recorded", 0)),
                            "carrier_updated": bool(_cu.get("updated")),
                            "reason": str(_cu.get("reason", ""))[:120]}
                # 知识自增长回传闭环: 反馈达阈值自动回传管理中心(版本 bump→全机器人 TTL 拉取)
                try:
                    from virtual_humanoid.domain_learning import sync_to_center
                    _sc = sync_to_center("medical")
                    learning["center_sync"] = {"synced": bool(_sc.get("synced")),
                                               "version": _sc.get("version")}
                except Exception:
                    pass
            except Exception as _le:
                learning = {"learned": False, "error": f"{type(_le).__name__}: {_le}"[:120]}
            # 只回纯标量+浅dict摘要, 不嵌入 session 生存体/大 dict, 杜绝循环引用
            resp = {
                "state": sess.state,
                "person": person,
                "accepted": res.get("accepted"),
                "intent": res.get("intent"),
                "reply": res.get("reply", ""),
                "service": {"id": (res.get("service") or {}).get("id"),
                            "name": (res.get("service") or {}).get("name")},
                "proposal": (sess.offer or {}).get("proposal"),
                "log_count": len(sess.summary().get("log", [])),
            }
            if learning:
                resp["learning"] = learning
            return {"ok": True, "result": resp}
        except Exception as e:
            logger.warning(f"[RobotInteract] 交互失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/perception/camera/frame")
    def _perception_camera_frame():
        """[真实摄像头] 抓一帧→HOG行人检测→id关联→MultiSensorHub→运动事件+带框预览(b64)。

        连续流 = 前端定时轮询本端点(约1.2s), 检测结果自动进入轨迹/认知/社交闭环。
        """
        try:
            from virtual_humanoid.vision_stream import camera_readone
            return camera_readone()
        except Exception as e:
            logger.warning(f"[CameraStream] 抓帧失败: {type(e).__name__}: {e}")
            return {"ok": False, "reason": f"{type(e).__name__}: {e}"}

    @app.post("/api/perception/camera/release")
    def _perception_camera_release():
        """[真实摄像头] 释放相机设备(停流后调用, 避免长期占用 macOS 相机指示灯)。"""
        try:
            from virtual_humanoid.vision_stream import camera_release
            return {"ok": True, **camera_release()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/visual_servo")
    def _robot_visual_servo(req: dict):
        """[视觉伺服] 本体 ego 相机感知替代真值驱动双足走向行人。

        每步: MuJoCo ego 渲染 → YOLO/色块检测 → 方位角/单目测距 → 比例航向控制 →
        CPG 步态行走。真值仅评分(reached_truth/dist_truth_final), 不进决策。
        req: {max_steps: 600}
        """
        try:
            from virtual_humanoid.visual_servo import get_servo
            servo = get_servo(reset=bool(req.get("reset", True)))
            r = servo.run(max_steps=int(req.get("max_steps", 600)),
                          with_preview=bool(req.get("preview", True)),
                          greet_on_arrive=bool(req.get("greet_on_arrive", False)),
                          greet_lang=str(req.get("greet_lang", "zh") or "zh"),
                          greet_play=bool(req.get("greet_play", False)),
                          domain=str(req.get("domain", "") or ""),
                          monitor_on_arrive=bool(req.get("monitor_on_arrive", False)))
            r.pop("path", None)
            return {"ok": True, "result": r}
        except Exception as e:
            logger.warning(f"[VisualServo] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/voice/status")
    def _robot_voice_status():
        """[语音交互] 能力探测: macOS say 声音列表 / faster-whisper ASR 可用性。"""
        try:
            from virtual_humanoid.voice import voice_status
            return voice_status()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice/chat")
    def _robot_voice_chat(req: dict):
        """[语音交互] 语音对话闭环: 听(ASR)→懂(AGI NLU)→答→说(TTS)。

        req: {text: "直接文本"} 或 {audio_b64: "<b64>", audio_fmt: "wav|webm|mp3"},
             {lang: "zh|en|ja"(可选), domain: "medical..."(可选), person: "名字"(可选)}
        返回 {user_text, reply, intent, audio(回复语音 b64)}。
        """
        try:
            from virtual_humanoid.voice import voice_chat
            return voice_chat(
                text=str(req.get("text", "") or ""),
                audio_b64=str(req.get("audio_b64", "") or ""),
                audio_fmt=str(req.get("audio_fmt", "wav")),
                lang=req.get("lang"), domain=str(req.get("domain", "") or ""),
                person=str(req.get("person", "行人") or "行人"))
        except Exception as e:
            logger.warning(f"[VoiceChat] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "reason": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice/dialog")
    def _robot_voice_dialog(req: dict):
        """[语音多轮] 到达招呼后的持续对话: person 会话推进一轮(ASR→理解→回复→TTS)。

        req: {person, text} 或 {person, audio_b64, audio_fmt}; {tts: false} 可关语音。
        返回 {reply, done, turns, history} — done=True 表示告别/轮次上限/连续未识别。
        """
        try:
            from virtual_humanoid.voice import voice_dialog
            return voice_dialog(
                person=str(req.get("person", "行人") or "行人"),
                text=str(req.get("text", "") or ""),
                audio_b64=str(req.get("audio_b64", "") or ""),
                audio_fmt=str(req.get("audio_fmt", "wav")),
                lang=req.get("lang"),
                tts=bool(req.get("tts", True)))
        except Exception as e:
            logger.warning(f"[VoiceDialog] 失败: {type(e).__name__}: {e}")
            return {"ok": False, "reason": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/voice/dialog/state")
    def _robot_voice_dialog_state(person: str):
        """[语音多轮] 查询会话状态(轮次/历史/是否结束)。"""
        try:
            from virtual_humanoid.voice import voice_session_state
            return voice_session_state(person)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice/session/open")
    def _robot_voice_session_open(req: dict):
        """[语音多轮] 手动开启会话(招呼语记第一轮)。"""
        try:
            from virtual_humanoid.voice import voice_session_open
            return voice_session_open(str(req.get("person", "行人") or "行人"),
                                      str(req.get("lang", "zh") or "zh"),
                                      str(req.get("domain", "") or ""),
                                      str(req.get("greeting_text", "") or ""))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice/monitor/start")
    def _robot_voice_monitor_start(req: dict):
        """[语音监听] 服务端连续录音: 麦克风→RMS VAD 断句→ASR→多轮对话→say 播报。

        行人直接对机器人说话即可(无需客户端)。首次访问触发 macOS 麦克风授权。
        req: {person, lang, domain, silence_rms(默认800, 可按环境调)}
        """
        try:
            from virtual_humanoid.voice_monitor import start_monitor
            return start_monitor(
                person=str(req.get("person", "行人") or "行人"),
                lang=str(req.get("lang", "zh") or "zh"),
                domain=str(req.get("domain", "") or ""),
                silence_rms=int(req.get("silence_rms", 800) or 800))
        except Exception as e:
            logger.warning(f"[VoiceMonitor] 启动失败: {type(e).__name__}: {e}")
            return {"started": False, "reason": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice/monitor/stop")
    def _robot_voice_monitor_stop():
        """[语音监听] 停止连续录音并释放麦克风。"""
        try:
            from virtual_humanoid.voice_monitor import stop_monitor
            return {"ok": True, **stop_monitor()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/voice/monitor/state")
    def _robot_voice_monitor_state():
        """[语音监听] 状态: 运行中/电平/轮次/最后用户话/最后回复/历史。"""
        try:
            from virtual_humanoid.voice_monitor import monitor_state
            return monitor_state()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/llm/health")
    def _llm_health():
        """[可观测] LLM 调用链健康（确定性计数器 + 异常事件）。

        防止推理链路静默失败：空返回/错误计数、连续失败阈值告警、
        模型键自愈记录。CRS/reflex 每分钟消费同一份异常信号。
        """
        try:
            from fastapi.responses import JSONResponse
            from llm_health import snapshot
            return JSONResponse(
                content={"ok": True, "health": snapshot()},
                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/meta/audit")
    def _meta_audit():
        """[可观测] 数字孪生细胞代谢网络周期自检结果（carbon_audit）。

        reflex 循环每 30 轮（约 30 分钟）跑一次碳平衡审计——稳态残差/
        零钳制/化学计量碳守恒/生理范围四项——结果缓存于
        reflex._meta_audit_last。未跑过时 audit 为 null。
        """
        try:
            from fastapi.responses import JSONResponse
            from auto_reflex_engine import get_reflex_engine
            reflex = get_reflex_engine()
            return JSONResponse(
                content={"ok": True,
                         "audit": getattr(reflex, "_meta_audit_last", None),
                         "check_count": getattr(reflex, "_meta_check_count", 0)},
                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/coder/pending")
    def _coder_pending():
        """[可观测/审批] 编程契约待批队列（run_shell 非白名单/破坏性 git 等）。"""
        try:
            from fastapi.responses import JSONResponse
            import sys as _sys
            _p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "services", "scene_code")
            if _p not in _sys.path:
                _sys.path.insert(0, _p)
            from coder_contract import list_pending
            return JSONResponse(content={"ok": True, "pending": list_pending()},
                                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/coder/approve")
    def _coder_approve(req: dict):
        """[审批] 人工批准/拒绝编程契约待批任务 {task_id, approved}。"""
        try:
            from fastapi.responses import JSONResponse
            import sys as _sys
            _p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "services", "scene_code")
            if _p not in _sys.path:
                _sys.path.insert(0, _p)
            from coder_contract import approve
            r = approve(req.get("task_id", ""), bool(req.get("approved", True)))
            return JSONResponse(content={"ok": r.get("ok", False), **r},
                                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/scene/concepts")
    def _scene_concepts(kw: str = "", limit: int = 20):
        """[概念场景] 词汇检索 + 库全景(1276+ 概念配方)。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            out = {"ok": True, "library_size": len(b._lib()),
                   "results": b.search(kw, limit) if kw else [],
                   "status": b.status()}
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/compile")
    def _scene_compile(req: dict):
        """[概念场景] 自然语言→布置求解→实体注入世界模型(mm→ENU→geo)。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            text = str(req.get("text", "")).strip()
            if not text:
                return {"ok": False, "error": "text 必填"}
            b = get_concept_scene_bridge()
            rep = b.compile_domain(text, learn_missing=bool(req.get("learn_missing", False)))
            spatial = {}
            if rep["injected"]:
                first = rep["injected"][0]
                spatial = {"ref": first["concept"],
                           "nearby": b.spatial_query(first["concept"], "附近")}
            out = {"ok": True, **rep, "spatial": spatial}
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/scene/inspect")
    def _scene_inspect(concept: str, category: str = ""):
        """[概念场景] 点选实例: 类别→领域机器人服务提议 + 空间邻近查询。"""
        try:
            cat2dom = {"医疗器材": "medical", "照护设备": "medical",
                       "交通工具": "logistics", "包装容器": "logistics",
                       "工具": "manufactory", "劳动防护": "manufactory",
                       "常用设备": "manufactory", "文具": "education",
                       "文具办公": "education", "安防消防": "security",
                       "乐器": "guide", "玩具": "guide", "照明装饰": "guide"}
            dom = cat2dom.get(category, "")
            from virtual_humanoid.human_interaction import robot_services
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            nearby = b.spatial_query(concept, "附近")
            svcs = robot_services(dom)
            # 健康建议服务注入(医学域): 影像观察算子×校准 ODE 的报告解读服务
            if dom == "medical":
                svcs = list(svcs) + [{"name": "health_advice",
                                      "desc": "扫影像/体检报告给出健康建议"
                                      "(骨密度/肌肉量/内脏脂肪等)"}]
            ranked = b.service_rank(dom, svcs, concept=concept)
            return {"ok": True, "concept": concept, "category": category,
                    "domain": dom, "services": ranked,
                    "nearby": [{"name": n["name"], "distance_km": n["distance_km"]}
                               for n in nearby]}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/record_service")
    def _scene_record_service(req: dict):
        """[概念场景] 执行结果回写世界模型: 实体 last_service + 时间线留痕。"""
        try:
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            out = b.record_service(str(req.get("instance", "")),
                                   str(req.get("service", "")),
                                   bool(req.get("success")),
                                   outcome_quality=req.get("outcome_quality"),
                                   concept=str(req.get("concept", "")),
                                   domain=str(req.get("domain", "")))
            out["facts"] = b.service_facts()[-5:]
            from fastapi.responses import JSONResponse
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/scene/elders")
    def _scene_elders_list():
        """[照护对象] 已注册老人列表(姓名/位置/见面次数)。"""
        try:
            from virtual_humanoid.ped_memory import get_ped_memory
            return {"ok": True, "elders": get_ped_memory().list_elders()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/scene/personal_report")
    async def api_scene_personal_report(person: str = "", age: int = 65,
                                        frailty: float = 1.0):
        """个人年度健康报告: Markdown 文本。"""
        if not person:
            return JSONResponse(content={"ok": False, "error": "person required"})
        try:
            from services.scene_code.imaging_observation_operators import (
                personal_report)
            r = personal_report(person, age=age, frailty=frailty)
        except Exception as e:
            r = {"ok": False, "error": str(e)}
        return JSONResponse(content=r)

    @app.post("/api/scene/calibrate_eff")
    async def api_scene_calibrate_eff(req: dict):
        """干预效果个体化校准: 干预后实测 → eff_ratio → 数据闭环。"""
        person = req.get("person", "")
        cond = req.get("cond", "")
        after_val = req.get("after_val")
        months = req.get("months", 6)
        ikey = req.get("intervention_key", "default")
        if not person or not cond or after_val is None:
            return JSONResponse(content={
                "ok": False, "error": "person/cond/after_val required"})
        try:
            from services.scene_code.imaging_observation_operators import (
                calibrate_intervention_eff)
            r = calibrate_intervention_eff(person, cond, float(after_val),
                                           float(months), ikey)
        except Exception as e:
            r = {"ok": False, "error": str(e)}
        return JSONResponse(content=r)

    @app.get("/api/scene/phase_alerts")
    async def api_scene_phase_alerts(person: str = ""):
        """λ-相位预警联动: 个体速率×相变阈值的 ETA 预警清单。"""
        if not person:
            return JSONResponse(content={"ok": False, "error": "person required"})
        try:
            from services.scene_code.imaging_observation_operators import (
                phase_alerts)
            r = phase_alerts(person)
        except Exception as e:
            r = {"ok": False, "error": str(e)}
        return JSONResponse(content=r)

    @app.get("/api/organ_timeline")
    async def api_organ_timeline(start_age: int = 40, end_age: int = 90,
                                 frailty: float = 1.0, age: int = 65,
                                 optimize: int = 0, max_combo: int = 3):
        """六器官统一 Timeline: 同一 ASR 时钟的多器官相位日历+快照。

        optimize=1 时追加干预优化器(贪心≤max_combo, 响应较慢)。"""
        try:
            from services.scene_code import organ_timeline as ot
            r = ot.multi_organ_trajectory(start_age, end_age, frailty)
            slim = {o: {"label": i["label"], "unit": i["unit"],
                        "fall_age": i["fall_age"],
                        "fall_event": i["fall_event"]}
                    for o, i in r["organs"].items()}
            out = {"ok": True, "organs": slim,
                   "phase_calendar": r["phase_calendar"],
                   "summary": ot.summary(r),
                   "snapshot": ot.snapshot(r, age),
                   "note": "同一 ASR 时钟驱动的多器官相变, 模型推断仅供参考"}
            if optimize:
                out["optimizer"] = ot.optimize_interventions(
                    frailty=frailty, max_combo=max_combo,
                    start_age=start_age, end_age=end_age)
            return JSONResponse(content=out)
        except Exception as e:
            return JSONResponse(content={"ok": False, "error": str(e)})

    @app.get("/api/scene/lambda_profile")
    async def api_scene_lambda_profile(person: str = ""):
        """个体参数档案: λ 收敛轨迹(每次扫描自动重拟合)。"""
        if not person:
            return JSONResponse(content={"ok": False, "error": "person required"})
        try:
            from services.scene_code.imaging_observation_operators import (
                get_lambda_profile)
            result = get_lambda_profile(person)
        except Exception as e:
            result = {"ok": False, "error": str(e)}
        return JSONResponse(content=result)

    @app.post("/api/scene/findings/cleanup")
    def _scene_findings_cleanup(req: dict):
        """[健康数据保留期] findings store 超期条目清理(默认365天)。"""
        try:
            from imaging_observation_operators import cleanup_findings_store
            r = cleanup_findings_store(
                retention_days=int(req.get("retention_days", 365)))
            return {"ok": True, **r}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/elders/cleanup")
    def _scene_elders_cleanup(req: dict):
        """[照护对象] 档案生命周期: 陌生人超期删除/注册老人超期降级。

        req: {stranger_days?=30, elder_days?=365}
        降级(expired=True)保留身份与健康发现关联, 仅位置失效+识别跳过;
        再见面自动复活。
        """
        try:
            from virtual_humanoid.ped_memory import get_ped_memory
            pm = get_ped_memory()
            r = pm.cleanup(stranger_days=int(req.get("stranger_days", 30)),
                           elder_days=int(req.get("elder_days", 365)))
            return {"ok": True, **r, "elders": pm.list_elders()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/elders")
    def _scene_elders_register(req: dict):
        """[照护对象] 注册老人: {name, x?, y?}(位置=其常驻位, 招呼按距离识别)。"""
        try:
            from virtual_humanoid.ped_memory import get_ped_memory
            name = str(req.get("name", "")).strip()
            if not name:
                return {"ok": False, "error": "缺少 name"}
            pm = get_ped_memory()
            key = pm.bind_elder(name)
            if req.get("x") is not None and req.get("y") is not None:
                pm.remember(key, float(req["x"]), float(req["y"]))
            return {"ok": True, "key": key, "name": name,
                    "elders": pm.list_elders()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/health_scan")
    def _scene_health_scan(req: dict):
        """[健康建议服务链] 照护机器人扫报告 → 观察算子 → 校准 ODE → 建议。

        measurements 键: dxa_bmd/xray_jsw/muscle_csa/mri_vat/trus_volume。
        accept=false(缺省) 返回服务提议; accept=true 人接受 → 执行交付
        + 效用回写(record_service, domain=medical 学习轴)。
        """
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            offer = b.propose_health_service(
                req.get("measurements") or {},
                person=str(req.get("person", "")),
                instance=str(req.get("instance", "")),
                concept=str(req.get("concept", "")))
            if not req.get("accept"):
                return JSONResponse(content={"ok": True, "offer": offer},
                                    headers={"Access-Control-Allow-Origin": "*"})
            q = req.get("outcome_quality", 0.9)
            out = b.execute_health_service(offer, success=True,
                                           outcome_quality=float(q))
            out["offer"] = {"service": offer["service"],
                            "urgency": offer["urgency"],
                            "findings_n": len(offer.get("findings", []))}
            try:   # 效用即时回传管理中心(跨机器人共享, 版本化幂等)
                sync = b.sync_util_to_center("medical")
                out["center_sync"] = {"changed": sync.get("changed"),
                                      "version": sync.get("version")}
            except Exception as se:
                out["center_sync"] = {"error": f"{type(se).__name__}"}
            return JSONResponse(content=out,
                                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/health_scan_image")
    def _scene_health_scan_image(req: dict):
        """[健康建议服务链·真实数据入环] 报告照片 → GLM 读图提取 → 建议提议。

        req: {image_b64 | image_path, person, instance, concept, accept?}
        GLM 提取报告上打印的测量值(印刷真值, 非像素测量) → 观察算子 →
        校准 ODE 双臂预测 → 建议提议。accept=true 直接执行交付+效用回写。
        """
        try:
            from fastapi.responses import JSONResponse
            from imaging_observation_operators import scan_report_image
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            person = str(req.get("person", ""))
            img_in = req.get("image_b64") or req.get("image_path") or ""
            if not img_in:
                return {"ok": False, "error": "缺少 image_b64 或 image_path"}
            input_type = "b64" if req.get("image_b64") else "file_path"
            r = scan_report_image(img_in, input_type=input_type,
                                  person=person,
                                  instance=str(req.get("instance", "")),
                                  concept=str(req.get("concept", "")))
            if not r.get("ok"):
                return JSONResponse(content=r,
                                    headers={"Access-Control-Allow-Origin": "*"})
            offer = r["offer"]
            if not req.get("accept"):
                return JSONResponse(content={"ok": True, **r},
                                    headers={"Access-Control-Allow-Origin": "*"})
            b = get_concept_scene_bridge()
            out = b.execute_health_service(offer, success=True,
                                           outcome_quality=float(
                                               req.get("outcome_quality", 0.9)))
            out.update({"report_type": r["report_type"],
                        "extracted": r["extracted"],
                        "urgency": offer["urgency"],
                        "findings_n": len(offer.get("findings", []))})
            try:   # 效用即时回传管理中心(跨机器人共享, 版本化幂等)
                sync = b.sync_util_to_center("medical")
                out["center_sync"] = {"changed": sync.get("changed"),
                                      "version": sync.get("version")}
            except Exception as se:
                out["center_sync"] = {"error": f"{type(se).__name__}"}
            return JSONResponse(content=out,
                                headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/scene/util_sync")
    def _scene_util_sync(domain: str):
        """[概念场景] 本机服务效用回传管理中心(跨机器人共享, 版本化幂等)。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            out = get_concept_scene_bridge().sync_util_to_center(domain)
            out["facts"] = get_concept_scene_bridge().service_facts()[-3:]
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/event")
    def _scene_event(req: dict):
        """[概念场景] 时间线事件 → 状态机切换 → 布置变化 → 世界模型实体更新。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            scene_id = str(req.get("scene_id", ""))
            etype = str(req.get("etype", ""))
            b = get_concept_scene_bridge()
            out = b.fire_event(scene_id, etype)
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/bind")
    def _scene_bind(req: dict):
        """[概念场景] 绑定事件驱动状态机(states+transitions 定义)。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            out = b.bind_event_scene(str(req.get("scene_id", "")),
                                     req.get("states") or {},
                                     req.get("transitions") or [])
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/scene/sensor_event")
    def _scene_sensor_event(req: dict):
        """[概念场景] 传感器事件入口(真实感知源 → 场景事件状态机)。"""
        try:
            from fastapi.responses import JSONResponse
            from core.scene_world.concept_recipe_bridge import get_concept_scene_bridge
            b = get_concept_scene_bridge()
            out = b.ingest_sensor_event(str(req.get("scene_id", "")),
                                        str(req.get("sensor", "sensor")),
                                        str(req.get("etype", "")),
                                        req.get("value"))
            return JSONResponse(content=out, headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/worldmodel/local")
    def _worldmodel_local(lat: float, lng: float, radius: float = 200.0):
        """[管理中心] 以 geo 为中心的局部世界模型(实体+智能体)。"""
        try:
            from fastapi.responses import JSONResponse
            from virtual_humanoid.world_model_center import get_center
            return JSONResponse(content=get_center().local(lat, lng, radius), headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/worldmodel/register")
    def _worldmodel_register(req: dict):
        """[管理中心] 智能体注册(位置+能力)。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            return get_center().register(str(req.get("id", "agent")), float(req.get("lat", 0)),
                                         float(req.get("lng", 0)),
                                         list(req.get("capabilities", [])),
                                         kind=str(req.get("kind", "robot")),
                                         state=str(req.get("state", "idle")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/worldmodel/observe")
    def _worldmodel_observe(req: dict):
        """[管理中心] 智能体观测上报(众包更新世界模型)。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            return get_center().observe(str(req.get("id", "agent")),
                                        list(req.get("entities", [])))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/worldmodel/agents")
    def _worldmodel_agents(lat: float, lng: float, radius: float = 200.0,
                           capability: str = ""):
        """[管理中心] 附近智能体按能力查询(合作请求入口)。"""
        try:
            from fastapi.responses import JSONResponse
            from virtual_humanoid.world_model_center import get_center
            return JSONResponse(content=get_center().find_agents(lat, lng, radius, capability), headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/worldmodel/behavior")
    def _worldmodel_behavior(req: dict):
        """[管理中心] 智能体行为数字孪生上报(轨迹/模式/结果)。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            return get_center().report_behavior(
                str(req.get("id", "agent")), str(req.get("mission", "")),
                list(req.get("path", [])), list(req.get("modes", [])),
                dict(req.get("result", {})),
                observations=list(req.get("observations", [])) or None,
                lat=req.get("lat"), lng=req.get("lng"))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/worldmodel/knowledge")
    def _worldmodel_knowledge(domain: str = ""):
        """[管理中心] 领域知识包下发。带 domain=下发该领域知识载体(流程/行为/升级触发);
        不带 domain=列出全部可用领域+版本(机器人侧版本比对决定是否重拉)。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            if domain:
                return get_center().get_knowledge(domain)
            return get_center().list_knowledge()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/worldmodel/knowledge")
    def _worldmodel_knowledge_update(req: dict):
        """[管理中心] 知识包更新(知识自增长回传/运营侧编辑): 实质变化才 bump 版本。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            return get_center().update_knowledge(
                str(req.get("domain", "")),
                procedures=req.get("procedures"),
                actions=req.get("actions"),
                escalate_trigger=req.get("escalate_trigger"))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/worldmodel/twin_view")
    def _worldmodel_twin_view(lat: float, lng: float, radius: float = 300.0):
        """[管理中心] 中心级聚合孪生视图: 实体+智能体+观测+行为轨迹+凝练度。"""
        try:
            from fastapi.responses import JSONResponse
            from virtual_humanoid.world_model_center import get_center
            return JSONResponse(content=get_center().twin_view(lat, lng, radius), headers={"Access-Control-Allow-Origin": "*"})
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/worldmodel_mission")
    def _robot_worldmodel_mission(req: dict):
        """[孪生任务] 机器人向管理中心拉局部世界模型→融合孪生→规划→MuJoCo 行走首段。

        body: {lat0,lng0(注册点,缺省上海), target(目标实体名, 如 主图书馆), walk_steps}
        返回: plan(孪生规划 waypoint)+walk(首段行走的实际位移/方向偏差=机械精度量化)。
        """
        try:
            import math as _m
            from virtual_humanoid.world_model_center import get_center
            from virtual_humanoid.robot_world_model import WorldTwin
            from virtual_humanoid.mujoco_hal import MuJoCoHAL
            lat0 = float(req.get("lat0", 31.2305))
            lng0 = float(req.get("lng0", 121.4737))
            target = str(req.get("target", "主图书馆"))
            walk_steps = int(req.get("walk_steps", 60))
            twin = WorldTwin("robot_H", lat0, lng0, ["guide"], center=get_center())
            twin.register(state="on_mission")
            pull = twin.pull_local(radius=300.0)
            plan = twin.plan_to(target, ego_xy=(0.0, 0.0))
            if not plan.get("ok"):
                return {"ok": False, "error": plan.get("reason")}
            wps = plan.get("waypoints", [])
            first = wps[0] if wps else None
            # MuJoCo 行走首段: 朝首 waypoint 方向走 walk_steps 步(量化理论 vs 实际)
            hal = MuJoCoHAL(xml=None)
            hal.act({"type": "move", "turn": 0.0, "speed": 1.0})
            p0 = [float(v) for v in hal._data.xpos[hal._torso_id][:2]]
            for _ in range(walk_steps):
                hal.act({"type": "move", "turn": 0.0, "speed": 1.0})
                hal.step()
            p1 = [float(v) for v in hal._data.xpos[hal._torso_id][:2]]
            walked = _m.hypot(p1[0] - p0[0], p1[1] - p0[1])
            if first:
                ideal = _m.hypot(first["x"] - p0[0], first["y"] - p0[1])
                ideal_dir = [_m.cos(_m.atan2(first["y"] - p0[1], first["x"] - p0[0])) * walked,
                             _m.sin(_m.atan2(first["y"] - p0[1], first["x"] - p0[0])) * walked]
                dir_err = _m.hypot(p1[0] - p0[0] - ideal_dir[0], p1[1] - p0[1] - ideal_dir[1])
            else:
                ideal, dir_err = None, None
            # 行为数字孪生上报: 轨迹(实际行走)+规划(理论) 孪生成对入中心
            traj = [[round(p0[0] + (p1[0] - p0[0]) * t / max(1, walk_steps), 3),
                     round(p0[1] + (p1[1] - p0[1]) * t / max(1, walk_steps), 3)]
                    for t in range(walk_steps + 1)]
            beh = get_center().report_behavior(
                "robot_H", f"前往{target}", traj,
                ["approach"] * walk_steps,
                {"target": target, "plan_dist": plan.get("dist"),
                 "walked_m": round(walked, 2), "dir_err_m": round(dir_err, 3) if dir_err else None},
                lat=lat0, lng=lng0)
            return {"ok": True, "pull": pull, "plan": plan, "behavior": beh,
                    "walk": {"steps": walk_steps, "from": [round(v, 2) for v in p0],
                             "to": [round(v, 2) for v in p1], "walked_m": round(walked, 2),
                             "first_wp": first, "dir_err_m": round(dir_err, 3) if dir_err is not None else None,
                             "ideal_m": round(ideal, 2) if ideal else None}}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/depth/status")
    def _robot_depth_status(source: str = "mjoco"):
        """[深度相机] 能力探测(mjoco 仿真/realsense 部署/synthetic 合成 三源)。"""
        try:
            from virtual_humanoid.depth_camera import DepthCamera
            out = {"mujoco_available": True, "realsense_available": False}
            try:
                import pyrealsense2  # noqa: F401
                out["realsense_available"] = True
            except ImportError:
                pass
            from virtual_humanoid.depth_camera import DepthCamera
            hal = None
            if source == "mujoco":
                from virtual_humanoid.mujoco_hal import MuJoCoHAL
                from virtual_humanoid.mujoco_camera import _ensure_vision_xml
                hal = MuJoCoHAL(xml=_ensure_vision_xml())
            dc = DepthCamera(str(source), hal=hal)
            o = dc.read()
            out.update({"ok": True, "source": o.get("source", source),
                        "depth_m": o.get("depth_m"),
                        "close_def": o.get("depth_m") is not None and o.get("depth_m") <= 1.4,
                        "reason": o.get("reason"),
                        "note": "部署侧换 realsense: DepthCamera('realsense') + pyrealsense2"})
            return out
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice_mission/start")
    def _robot_voice_mission_start(req: dict):
        """[语音任务] 启动: 语音→意图→孪生规划(缩放到场景可走)。"""
        try:
            from virtual_humanoid.voice_mission import mission_start
            return mission_start(str(req.get("person", "行人")), text=str(req.get("text", "") or ""),
                                 lang=str(req.get("lang", "zh") or "zh"))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice_mission/step")
    def _robot_voice_mission_step(req: dict):
        """[语音任务] 推进一段行走/行进中语音打断(停止|改目标重规划)。"""
        try:
            from virtual_humanoid.voice_mission import mission_step
            return mission_step(str(req.get("person", "行人")),
                                walk_steps=int(req.get("walk_steps", 40)),
                                interrupt_text=str(req.get("interrupt_text", "") or ""))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/patrol/rescue")
    def _robot_patrol_rescue(req: dict):
        """[机器人] 巡逻零交互主动救助: 检测倒地人 → 自动急救链
        (播报急救指导+呼叫120+全程导航医务室), 无需行人确认。"""
        try:
            from virtual_humanoid.professional_mission import patrol_rescue
            return patrol_rescue(detections=req.get("detections"),
                                 lang=str(req.get("lang", "zh")),
                                 tts=bool(req.get("tts", False)),
                                 walk_steps=int(req.get("walk_steps", 40)),
                                 max_steps=int(req.get("max_steps", 2000)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/worldmodel/company_spec")
    def _worldmodel_company_spec(req: dict):
        """[管理中心] 公司下发岗位工作要求(职务规范知识包, domain=job_<company_id>)。
        机器人契约 TTL 到期自动拉取——公司改规范, 数字员工自动更新。"""
        try:
            from virtual_humanoid.world_model_center import get_center
            cid = str(req.get("company_id", ""))
            if not cid:
                return {"ok": False, "error": "company_id 必填"}
            return get_center().update_knowledge(
                f"job_{cid}",
                actions=req.get("duties"),
                procedures=req.get("procedures"),
                escalate_trigger=req.get("prohibitions"))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/plan")
    def _robot_edu_plan(learner: str = "student"):
        """[EduOS] 个性化学习路径: DAG 拓扑序+掌握度 → 最近发展区下一课。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().plan_path(learner)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/edu/profile")
    def _robot_edu_set_profile(req: dict):
        """[EduOS] 家长为孩子建档: 昵称/年龄/学段(年龄<7 自动 preschool)。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().set_learner(
                str(req.get("learner", "student")),
                nickname=str(req.get("nickname", "")),
                age=req.get("age"), stage=str(req.get("stage", "")) or None)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/wrong_book")
    def _robot_edu_wrong_book(learner: str = "student", limit: int = 10):
        """[EduOS] 错题本(最近 N 条错题: 题目/你的答案/正确答案)。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().wrong_book(learner, limit)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/parent_report")
    def _robot_edu_parent_report(learner: str = "student"):
        """[EduOS] 家长报告: 星奖励/掌握度/错题本/复习到期/薄弱点/建议。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().parent_report(learner)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/edu/tutor")
    def _robot_edu_tutor(req: dict):
        """[EduOS] 教学对话一步: 讲解下一课+出题 / 收答案判分+更新掌握度+建议下一课。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().tutor_step(str(req.get("learner", "student")),
                                        str(req.get("message", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/edu/practice_gui")
    def _robot_edu_practice_gui(req: dict):
        """[EduOS] 电脑 I/O 孪生体练习界面: 教学闭环经 macOS dialog 双通道
        (显示题目+收答案)运转, 每轮经诚实性检查与契约审计。轮次上限防阻塞。"""
        try:
            from virtual_humanoid.edu_os import tutor_dialog_session
            return tutor_dialog_session(
                learner_id=str(req.get("learner", "student")),
                rounds=int(req.get("rounds", 3)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/skills")
    def _robot_edu_skills(learner: str = "student", age_months: float = None):
        """[EduOS 全成长训练] 技能发展规划: 按月龄+里程碑 DAG 推荐
        当前应训练项(附训练指导/观察判据)/滞后干预/待解锁/已完成。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().skills_plan(learner, age_months=age_months)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/skills_overview")
    def _robot_edu_skills_overview(learner: str = "student"):
        """[EduOS 全成长训练] 技能发展总览(六域分组)。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().skills_overview(learner)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/edu/skills/observe")
    def _robot_edu_skill_observe(req: dict):
        """[EduOS 全成长训练] 观察记录: 家长/机器人确认技能掌握度
        (level 0 未出现/0.5 练习中/1.0 掌握→+3⭐)。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().observe_skill(
                str(req.get("learner", "student")),
                str(req.get("skill_id", "")),
                float(req.get("level", 0)), str(req.get("note", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/reviews")
    def _robot_edu_reviews(learner: str = "student"):
        """[EduOS] 到期复习列表(NaturalOS 节律: 遗忘曲线驱动, 到期优先于新课)。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return {"ok": True, "due": get_edu().due_reviews(learner)}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/edu/profile")
    def _robot_edu_profile(learner: str = "student"):
        """[EduOS] 学习者档案: 掌握度图谱/进度/下一课/历史。"""
        try:
            from virtual_humanoid.edu_os import get_edu
            return get_edu().profile(learner)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}


    @app.post("/api/robot/io/action")
    def _robot_io_action(req: dict):
        """[电脑 I/O 孪生体] 统一授权入口: 动作分级→授权→执行→审计
        (screenshot/describe=观察, notify/dialog=导航, type_text/hotkey=事务)。"""
        try:
            from computer_io import io_action
            contract = None
            try:
                from robot_contract import get_contract as _get_rc
                contract = _get_rc()
            except Exception:
                contract = None
            return io_action(str(req.get("action", "")), req.get("params") or {},
                             contract=contract,
                             confirmed=bool(req.get("confirmed", False)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/io/audit")
    def _robot_io_audit(limit: int = 20):
        """[电脑 I/O 孪生体] I/O 审计链(放行与拒绝全留痕)。"""
        try:
            from computer_io import io_audit_recent
            return {"ok": True, "audit": io_audit_recent(limit)}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/company/status")
    def _robot_company_status():
        """[公司生命体] 全景: 四不变量/守恒卫兵/心跳/M0 就绪度。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().status()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/company/signal")
    def _robot_company_signal(req: dict):
        """[公司生命体] 感知桥: 真实世界事件进入模型改变状态。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().ingest_signal(
                str(req.get("kind", "market")), float(req.get("amount", 0)),
                str(req.get("detail", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/company/invariants")
    def _robot_company_invariants():
        """[公司生命体] 守恒卫兵: 四不变量 violation 检测+降级路径。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().check_invariants()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/company/stress_test")
    def _robot_company_stress(req: dict):
        """[公司生命体] M0 韧性测试: 压力注入场景(S1-S6)执行器。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().run_stress_test(
                str(req.get("scenario", "S1")), rounds=int(req.get("rounds", 3)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/company/deliverable")
    def _robot_company_deliverable(req: dict):
        """[公司生命体 M1] 定义可收费最小交付。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().define_deliverable(
                str(req.get("did", "")), str(req.get("name", "")),
                float(req.get("price", 0)), str(req.get("desc", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/company/payment")
    def _robot_company_payment(req: dict):
        """[公司生命体 M1] 支付凭证录入: 真实付费回流 cash。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().record_payment(
                float(req.get("amount", 0)), str(req.get("payer", "")),
                str(req.get("did", "")), str(req.get("ref", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/company/cost")
    def _robot_company_cost(req: dict):
        """[公司生命体] 消耗记录(现金流分母)。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().record_cost(
                float(req.get("amount", 0)), str(req.get("kind", "api")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/company/m1")
    def _robot_company_m1():
        """[公司生命体] M1 里程碑判定(首个真实付费→桥通)。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().m1_milestone()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/company/cashflow")
    def _robot_company_cashflow():
        """[公司生命体] 现金流(收入 vs 消耗, 自平衡判定)。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().cashflow()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/company/founder_report")
    def _robot_company_founder_report():
        """[公司生命体] 创始人报告(资产→资金链路全景+下一动作)。"""
        try:
            from company_agent import get_company_agent
            return get_company_agent().founder_report()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/contract")
    def _robot_contract_bind(req: dict):
        """[机器人] 绑定行为契约(个人 owner 与/或 公司委托方), 拉取岗位要求。"""
        try:
            from virtual_humanoid.robot_contract import bind_contract
            comp = req.get("company") or {}
            ol = str(req.get("owner_level", "") or comp.get("owner_level", "") or "standard")
            return bind_contract(robot_id=str(req.get("robot_id", "robot_P")),
                                 owner_info=req.get("owner"),
                                 company=comp,
                                 fetch_spec=bool(req.get("fetch_spec", True)),
                                 owner_level=ol)
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/contract/report")
    def _robot_contract_report(since: float = 0.0):
        """[机器人] 责任报告: 为委托方生成可解释的行为审计
        (目的/授权/责任分布/人在环上记录/结论), 行为全部可归属可回溯。"""
        try:
            from virtual_humanoid.robot_contract import get_contract
            return get_contract().accountability_report(since_ts=float(since))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/contract/pending")
    def _robot_contract_pending():
        """[机器人] 待批准列表(人在环上: 高影响行为等待 owner/公司审批)。"""
        try:
            from virtual_humanoid.robot_contract import get_contract
            return {"ok": True, "pending": get_contract().list_pending()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/contract/approve")
    def _robot_contract_approve(req: dict):
        """[机器人] owner 审批人在环上请求: approve=true→以确认态重放原始请求执行;
        approve=false→拒绝并审计闭环。"""
        try:
            from virtual_humanoid.robot_contract import get_contract
            res = get_contract().resolve_approval(str(req.get("task_id", "")),
                                                  bool(req.get("approve", False)),
                                                  by=str(req.get("by", "owner")))
            if not res.get("ok"):
                return res
            if not bool(req.get("approve", False)):
                return {"ok": True, "status": "rejected", "task_id": res.get("task_id"),
                        "reason": "人在环上拒绝, 行为不执行"}
            # 批准: 以 confirmed 态重放原始请求(执行专业任务)
            params = dict(res.get("request_params") or {})
            params["confirmed"] = True
            from virtual_humanoid.professional_mission import professional_start
            r = professional_start(text=str(params.get("text", "")),
                                   detections=params.get("detections"),
                                   hint_domain=str(params.get("hint_domain", "")),
                                   lang=str(params.get("lang", "zh")),
                                   tts=bool(params.get("tts", False)))
            r["approved_task_id"] = res.get("task_id")
            return r
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/contract")
    def _robot_contract_get():
        """[机器人] 当前契约+授权/责任判定摘要。"""
        try:
            from virtual_humanoid.robot_contract import get_contract
            c = get_contract()
            return {"ok": True, **c.to_dict(),
                    "auth_demo": c.authorize("guide", purpose="引导访客"),
                    "rescue_demo": c.authorize("patrol_rescue")}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/professional_mission/start")
    def _robot_professional_start(req: dict):
        """[机器人] 启动专业任务会话(方案执行+规划+接线语音打断钩子)。
        契约绑定后: 先授权后执行(目的归属/职务范围/人在环上), 拒绝则不执行, 审计留痕。"""
        try:
            # 行为契约: 先授权(域→职责关键词映射, purpose 用中文职责词匹配 job_spec)
            auth, action, contract_on = None, "professional_mission", False
            try:
                from virtual_humanoid.robot_contract import get_contract
                from virtual_humanoid.expert_knowledge import classify_scene
                c = get_contract()
                if c.company or c.owner_info:
                    contract_on = True
                    sc = classify_scene(text=str(req.get("text", "")),
                                        detections=req.get("detections"),
                                        hint_domain=str(req.get("hint_domain", "")))
                    domain = sc.get("domain", "guide")
                    action = "patrol_rescue" if (req.get("detections") or []) else {
                        "guide": "引导/讲解", "medical": "急救救助/护送陪同",
                        "logistics": "配送分拣", "manufactory": "维修",
                    }.get(domain, "professional_mission")
                    confirmed = bool(req.get("confirmed", False))
                    impact = str(req.get("impact",
                                 "high_impact" if (req.get("detections") or []) else "normal"))
                    auth = c.authorize(action, purpose=f"{domain} {req.get('text', '')}",
                                       impact=impact, confirmed=confirmed)
                    if not auth.get("allowed"):
                        if auth.get("liability") == "pending":
                            # 人在环上: 入待批准队列, 返回 task_id 供 owner 审批
                            task_id = c.request_approval(action, auth, dict(req))
                            return {"ok": False, "pending_approval": True,
                                    "task_id": task_id, "contract": auth,
                                    "reason": auth.get("reason")}
                        c.audit_log(action, auth, {"ok": False, "status": "denied"})
                        return {"ok": False, "denied": True, "contract": auth,
                                "reason": auth.get("reason")}
            except Exception:
                pass
            from virtual_humanoid.professional_mission import professional_start
            r = professional_start(text=str(req.get("text", "")),
                                   detections=req.get("detections"),
                                   hint_domain=str(req.get("hint_domain", "")),
                                   lang=str(req.get("lang", "zh")),
                                   tts=bool(req.get("tts", False)))
            # 执行后审计留痕
            if contract_on and auth is not None:
                try:
                    get_contract().audit_log(action, auth, r)
                except Exception:
                    pass
                r["contract"] = {"allowed": auth.get("allowed"),
                                 "principal": auth.get("principal"),
                                 "liability": auth.get("liability"),
                                 "reason": auth.get("reason")}
            return r
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/professional_mission/step")
    def _robot_professional_step(req: dict):
        """[机器人] 推进专业任务一段行走/处理语音打断(interrupt_text)。"""
        try:
            from virtual_humanoid.professional_mission import professional_step
            return professional_step(walk_steps=int(req.get("walk_steps", 40)),
                                     interrupt_text=str(req.get("interrupt_text", "")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/professional_mission/walk_full")
    def _robot_professional_walk_full(req: dict):
        """[机器人] 全程行走: 循环 step 直到到达/停止(安全上限 max_steps), 附精度报告。"""
        try:
            from virtual_humanoid.professional_mission import professional_walk_full
            return professional_walk_full(walk_steps=int(req.get("walk_steps", 40)),
                                          max_steps=int(req.get("max_steps", 3000)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/professional_mission/accuracy")
    def _robot_professional_accuracy():
        """[机器人] 精度报告: 理论 waypoint 路径 vs 实际轨迹偏差量化。"""
        try:
            from virtual_humanoid.professional_mission import professional_accuracy
            return professional_accuracy()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/professional_mission/status")
    def _robot_professional_status():
        """[机器人] 专业任务会话状态(进度/目标/重规划数)。"""
        try:
            from virtual_humanoid.professional_mission import professional_status
            return professional_status()
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/professional_mission")
    def _robot_professional_mission(req: dict):
        """[机器人] 专业行为执行: 行为方案→逐 action 执行原语(播报/导航/宣告/确认)。

        输入 {text, detections, hint_domain, lang, tts, walk_steps}。
        导航类 action(陪同前往/规划路径等)→孪生规划域目标实体+MuJoCo 行走首段;
        宣告类(呼叫120/通知等)→TTS 宣告; 其余→播报确认。返回逐 action 执行报告。"""
        try:
            from virtual_humanoid.professional_mission import professional_mission
            return professional_mission(
                text=str(req.get("text", "")),
                detections=req.get("detections"),
                hint_domain=str(req.get("hint_domain", "")),
                lang=str(req.get("lang", "zh")),
                tts=bool(req.get("tts", False)),
                walk_steps=int(req.get("walk_steps", 60)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/behavior/plan")
    def _robot_behavior_plan(req: dict):
        """[机器人] 专业行为方案: 场景分类(视觉+文本)+多流程组合激活→完整行为序列。

        输入 {text(人对话文本), detections(视觉检测[{type:...}], 可选),
              hint_domain(显式域, 可选), lang}。
        返回 {ok, scene, domain, primary(主流程), related(关联流程),
              actions(行为序列), escalate, tts_script, knowledge_source}。"""
        try:
            from virtual_humanoid.expert_knowledge import behavior_plan
            return behavior_plan(text=str(req.get("text", "")),
                                 detections=req.get("detections"),
                                 hint_domain=str(req.get("hint_domain", "")),
                                 lang=str(req.get("lang", "zh")))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/voice_mission")
    def _robot_voice_mission(req: dict):
        """[语音任务] 行人语音→意图→目标实体→孪生规划→行走→到达播报 全链。

        body: {text(或 audio_b64), lang, person, walk_steps}
        "带我去主图书馆" → guide 意图 → 孪生规划 207m → 行走首段 → 到达 TTS。
        """
        try:
            from virtual_humanoid.voice_mission import voice_mission
            return voice_mission(
                str(req.get("person", "行人")), text=str(req.get("text", "") or ""),
                audio_b64=str(req.get("audio_b64", "") or ""),
                lang=str(req.get("lang", "zh") or "zh"),
                lat0=float(req.get("lat0", 31.2305)),
                lng0=float(req.get("lng0", 121.4737)),
                walk_steps=int(req.get("walk_steps", 60)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/multi_mission/start")
    def _multi_mission_start(req: dict):
        """[多机器人] 启动: 分配任务给多台机器人(MissionRunner+管理中心注册)。"""
        try:
            from virtual_humanoid.multi_mission import MultiMissionOrchestrator
            orch = MultiMissionOrchestrator(
                lat0=float(req.get("lat0", 31.2305)),
                lng0=float(req.get("lng0", 121.4737)))
            import virtual_humanoid.multi_mission as _mm_mod
            _mm_mod._ORCH = orch
            missions = req.get("missions", [])
            results = []
            for mi in missions:
                r = orch.deploy(mi.get("robot_id", ""), mi.get("target", ""),
                                text=mi.get("text", ""))
                results.append(r)
            return {"ok": True, "deployed": results,
                    "note": "POST /api/robot/multi_mission/step 逐段推进"}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/multi_mission/step")
    def _multi_mission_step(req: dict):
        """[多机器人] 推进所有机器人各走一段; 返回聚合进度。"""
        try:
            import virtual_humanoid.multi_mission as _mm
            orch = getattr(_mm, "_ORCH", None)
            if orch is None:
                return {"ok": False, "error": "先调 /api/robot/multi_mission/start"}
            results = orch.step_all(int(req.get("walk_steps", 50)))
            return {"ok": True, "results": results}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/worldmodel/mission_status")
    def _worldmodel_mission_status():
        """[管理中心] 全局任务状态聚合(机器人+凝练度+实体/行为统计)。"""
        try:
            import virtual_humanoid.multi_mission as _mm
            orch = getattr(_mm, "_ORCH", None)
            if orch is None:
                return {"ok": True, "status": "无活跃任务"}
            return {"ok": True, "status": orch.mission_status()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/perception/mujoco/frame")
    def _perception_mujoco_frame(walk_step: bool = True):
        """[本体相机] MuJoCo 场景第一人称渲染→YOLO+色块检测→hub→方位角/测距真值对齐。

        机器人"自己的眼睛"(区别于外观察相机): ego 相机挂 torso, 行走时画面随动。
        truth_align 输出检测方位角/单目测距 vs 仿真真值的标定质量。
        """
        try:
            from virtual_humanoid.mujoco_camera import mujoco_readone
            return mujoco_readone(walk_step=bool(walk_step))
        except Exception as e:
            logger.warning(f"[MujocoCamera] 采帧失败: {type(e).__name__}: {e}")
            return {"ok": False, "reason": f"{type(e).__name__}: {e}"}

    @app.post("/api/perception/uav/camera/connect")
    def _perception_uav_camera_connect(req: dict):
        """[真机机载相机] 连接无人机视频源(部署侧推流就绪后调用)。

        source 可插拔: "udp://0.0.0.0:5600"(GStreamer h264) / "http://<ip>/stream"(MJPEG)
                      / "device:0"(USB直插)。
        """
        try:
            from virtual_humanoid.uav_camera import uav_camera_connect
            return uav_camera_connect(str(req.get("source", "udp://0.0.0.0:5600")))
        except Exception as e:
            return {"connected": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/perception/uav/camera/frame")
    def _perception_uav_camera_frame(heading: float = None, gps: str = ""):
        """[真机机载相机] 抓帧→YOLO 检测→遥测融合(世界方位角 bearing)→hub。

        heading(弧度)/gps("lat,lng") 由部署侧 MAVLink 遥测传入, 缺省 None(纯机体系)。
        """
        try:
            from virtual_humanoid.uav_camera import uav_camera_readone
            import math as _math
            ego = None
            if heading is not None or gps:
                ego = {"heading": heading,
                       "gps": [float(x) for x in gps.split(",")] if gps else None,
                       "connected": heading is not None}
            return uav_camera_readone(ego)
        except Exception as e:
            logger.warning(f"[UavCamera] 采帧失败: {type(e).__name__}: {e}")
            return {"ok": False, "reason": f"{type(e).__name__}: {e}"}

    @app.post("/api/perception/uav/camera/release")
    def _perception_uav_camera_release():
        """[真机机载相机] 释放视频源。"""
        try:
            from virtual_humanoid.uav_camera import uav_camera_release
            return {"ok": True, **uav_camera_release()}
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/robot/domain_learning/sync")
    def _robot_domain_learning_sync(req: dict):
        """[机器人] 知识自增长回传: 领域反馈统计→管理中心知识包更新(版本 bump)。
        实战经验提炼为"实战经验"流程, 全机器人 TTL 到期自动拉取新版。"""
        try:
            from virtual_humanoid.domain_learning import sync_to_center
            return sync_to_center(str(req.get("domain", "medical")),
                                  min_new_events=int(req.get("min_new_events", 5)))
        except Exception as e:
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/domain_learning")
    def _robot_domain_learning(domain: str = ""):
        """[知识自增长] 领域智能报告: 从真实服务反馈学到什么(统计/成功率/待学事件)。

        domain 可选(medical/logistics/guide/manufactory), 空=全部(含通用服务统计)。
        """
        try:
            from virtual_humanoid.domain_learning import domain_intelligence_report
            return domain_intelligence_report(str(domain or ""))
        except Exception as e:
            logger.warning(f"[RobotDomainLearning] 报告失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.get("/api/robot/decide")
    def _robot_decide(action: str = "what_to_do", x: float = None, y: float = None,
                      goal: str = None):
        """基于 SceneRegistry 世界模型 + 凝练视图做机器人决策（真闭环验证/目标导向）。"""
        try:
            from virtual_humanoid.scene_registry_bridge import robot_decide
            _reg = _get_scene_registry()
            params = {}
            if x is not None and y is not None:
                params = {"x": x, "y": y}
            if goal:
                params["goal"] = goal
            return {"ok": True, "result": robot_decide(_reg, action=action, **params)}
        except Exception as e:
            logger.warning(f"[RobotDecide] 决策失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    @app.post("/api/perception/ingest")
    def _perception_ingest(req: dict):
        source_type = str(req.get("source_type", "file"))
        source_params = req.get("source_params", {}) or {}
        # 多传感器快路径: camera(YOLO检测框中心)/lidar(range-bearing聚类) → 真实轨迹→运动事件→认知钩子
        if source_type in ("camera", "lidar"):
            try:
                from virtual_humanoid.multimodal_perception import get_hub
                hub = get_hub()
                r = hub.ingest(source_type, source_params.get("frames"), ego=req.get("ego"),
                               dt=float(source_params.get("dt", 1.0)))
                snap = hub.motion_snapshot(ego=req.get("ego"))
                return {"ok": True, "mode": "multimodal_sync", **r,
                        "attention_focus": snap["attention_focus"],
                        "motion_events": snap["motion_events"][:6],
                        "recognitions_n": len(snap["recognitions"])}
            except Exception as e:
                logger.warning(f"[MultimodalPerception] {source_type} 摄入失败: {type(e).__name__}: {e}")
                return {"ok": False, "error": f"{type(e).__name__}: {e}"}
        _perception_inbox.put({"source_type": source_type, "source_params": source_params})
        return {"ok": True, "queued": True, "queue_depth": _perception_inbox.qsize(),
                "source_type": source_type, "source_params_keys": list(source_params.keys())}

    @app.get("/api/perception/tracks")
    def _perception_tracks(k: int = 6):
        """[多传感器感知] 融合轨迹快照: camera/lidar 轨迹+运动事件+注意力焦点+cognition_ready recognitions。

        recognitions 结构对齐 cognitive_inference(type=person 目标可被 detect_people 认出,
        社交层可直接对真实传感器里的人提出服务)。
        """
        try:
            from virtual_humanoid.multimodal_perception import get_hub
            return {"ok": True, "snapshot": get_hub().motion_snapshot(ego=None, k=int(k))}
        except Exception as e:
            logger.warning(f"[MultimodalPerception] 快照失败: {type(e).__name__}: {e}")
            return {"ok": False, "error": f"{type(e).__name__}: {e}"}

    # 机器人场景注册/恢复（跨重启由 SceneRegistry 引擎持久化恢复）
    try:
        _ensure_robot_scene_registered()
    except Exception as _boot_sce:
        logger.warning(f"[RobotScene] 启动注册异常: {_boot_sce}")

    # 人机交流预热(后台: 注册'行人/人类'专业载体 + 懒加载AGI全链NLU)
    def _prewarm_human_social():
        try:
            from virtual_humanoid.human_interaction import ensure_person_carriers, _load_agi, agi_available
            pr = ensure_person_carriers()
            logger.info(f"[RobotSocial] 行人/人类专业载体预热: {pr}")
            _load_agi()
            logger.info(f"[RobotSocial] AGI全链NLU可用: {agi_available()}")
        except Exception as _pe:
            logger.warning(f"[RobotSocial] 人机交流预热失败: {type(_pe).__name__}: {_pe}")

    threading.Thread(target=_prewarm_human_social, daemon=True,
                     name="human-social-prewarm").start()

    threading.Thread(target=_perception_crs_worker, daemon=True,
                     name="perception-crs-worker").start()

    port = int(os.environ.get("PORT", 8001))
    logger.info(f"启动统一 API 服务，端口: {port}")
    uvicorn.run(
        app,
        host="0.0.0.0",
        port=port,
        reload=False,
        log_level="info"
    )


# ==================== 事件总线 API ====================














# ==================== 告警管理器 API ====================


@app.get("/api/alerts")
async def get_alerts(severity: str = "", alert_type: str = "", limit: int = 50):
    """获取告警列表"""
    try:
        from alert_manager import get_alert_manager
        mgr = get_alert_manager()
        alerts = mgr.get_alerts(severity=severity, alert_type=alert_type, limit=limit)
        return {"success": True, "alerts": alerts}
    except Exception as e:
        return {"success": False, "error": str(e)}

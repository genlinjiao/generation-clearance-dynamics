"""行人重识别 — 跨会话位置记忆(色块+位置, 不上 ReID 模型)。

机器人记住"上次在哪里见过一个人", 下次在附近检出时通过空间邻近性
匹配 → 判为"认识的人" → 个性化招呼("上次见过你")。

数据: {ped_key: {lat/lng 或 ENU(x,y), n_pix, first_seen, last_seen, encounters}}
匹配: 空间距离 ≤ match_radius(默认 3m) + 色块面积比 0.5-2.0(容忍视角变化)
过期: last_seen 超 7 天 → 降权(仍保留但不优先匹配)
落盘: ped_memory.json(重启恢复跨会话)。
"""
import json
import math
import os
import time
from typing import Optional

_HERE = os.path.dirname(os.path.abspath(__file__))
_STORE = os.path.abspath(os.path.join(_HERE, "..", "ped_memory.json"))

_MATCH_RADIUS_M = 3.0         # 空间匹配半径(米)
_AREA_RATIO_RANGE = (0.4, 2.5)  # 色块面积比容忍(视角/远近变化)
_EXPIRE_SEC = 7 * 86400       # 7 天过期


class PedMemory:
    """行人位置记忆(跨会话持久化)。"""

    def __init__(self, path: str = _STORE):
        self.path = path
        self._mem: dict = {}      # ped_key → record
        self._load()

    def _load(self):
        if os.path.exists(self.path):
            try:
                with open(self.path, "r", encoding="utf-8") as f:
                    self._mem = json.load(f)
            except Exception:
                self._mem = {}

    def save(self):
        try:
            with open(self.path, "w", encoding="utf-8") as f:
                json.dump(self._mem, f, ensure_ascii=False, indent=1)
        except Exception:
            pass

    def remember(self, key: str, x: float, y: float,
                 n_pix: int = 0, label: str = "") -> dict:
        """记住/更新一个行人(已有则刷新 last_seen/位置滑动平均)。"""
        now = time.time()
        prev = self._mem.get(key)
        if prev:
            # 位置更新: 纯档案缺字段/降级置 None → 直接采用新位置; 否则滑动平均
            if prev.get("x") is None or prev.get("y") is None:
                prev["x"] = round(x, 3)
                prev["y"] = round(y, 3)
            else:
                prev["x"] = round(prev["x"] * 0.3 + x * 0.7, 3)
                prev["y"] = round(prev["y"] * 0.3 + y * 0.7, 3)
            prev["last_seen"] = round(now, 2)
            prev["encounters"] = prev.get("encounters", 1) + 1
            prev["expired"] = False   # 再见面即复活(降级解除)
            if n_pix:
                prev["n_pix"] = n_pix
        else:
            self._mem[key] = {"x": round(x, 3), "y": round(y, 3),
                              "n_pix": n_pix, "label": label,
                              "first_seen": round(now, 2),
                              "last_seen": round(now, 2), "encounters": 1,
                              "trust_level": 0.5, "relationship": "neutral",
                              "preferences": {}, "interactions": []}
        # OtherKnowledge 档案字段补缺(旧档案升级)
        rec = self._mem[key]
        rec.setdefault("trust_level", 0.5)
        rec.setdefault("relationship", "neutral")
        rec.setdefault("preferences", {})
        rec.setdefault("interactions", [])
        self.save()
        return rec

    def recognize(self, x: float, y: float, n_pix: int = 0,
                  radius: float = _MATCH_RADIUS_M) -> Optional[dict]:
        """空间邻近匹配: 找到半径内已知行人 → 返回记录(含 ped_key)。

        匹配优先级: 距离最近 + 非过期。
        """
        now = time.time()
        best_key, best_d = None, radius
        for key, rec in self._mem.items():
            if now - rec.get("last_seen", 0) > _EXPIRE_SEC:
                continue   # 过期降权
            d = math.hypot(rec["x"] - x, rec["y"] - y)
            if d <= radius and d < best_d:
                best_key, best_d = key, d
        if best_key is None:
            return None
        rec = dict(self._mem[best_key])
        rec["ped_key"] = best_key
        rec["match_dist_m"] = round(best_d, 2)
        rec["encounters"] = self._mem[best_key].get("encounters", 1)
        return rec

    # ---- 人类档案(OtherKnowledge 模式: 偏好/信任度/关系/交互历史) ----

    _TRUST_DELTA = {"accepted": 0.05, "rejected": -0.05, "rescued": 0.15,
                    "escorted": 0.08, "chat": 0.02, "hostile": -0.15}

    def record_interaction(self, key: str, kind: str, detail: str = "") -> dict:
        """记录一次社交交互并动态更新信任度/关系(OtherKnowledge 信任规则)。

        kind: accepted(+0.05)/rejected(-0.05)/rescued(+0.15)/escorted(+0.08)/
              chat(+0.02)/hostile(-0.15)。trust 夹紧 [0,1];
              relationship: ≥0.75 friendly / ≥0.4 neutral / <0.4 hostile。
        """
        now = time.time()
        rec = self._mem.get(key)
        if rec is None:
            rec = self._mem[key] = {"x": None, "y": None, "label": key,
                                    "first_seen": round(now, 2),
                                    "last_seen": round(now, 2), "encounters": 0,
                                    "trust_level": 0.5, "relationship": "neutral",
                                    "preferences": {}, "interactions": []}
        rec.setdefault("trust_level", 0.5)
        rec.setdefault("interactions", [])
        delta = self._TRUST_DELTA.get(kind, 0.0)
        rec["trust_level"] = round(max(0.0, min(1.0, rec["trust_level"] + delta)), 3)
        t = rec["trust_level"]
        rec["relationship"] = ("friendly" if t >= 0.75 else
                               "hostile" if t < 0.4 else "neutral")
        rec["interactions"].append({"ts": round(now, 2), "kind": kind,
                                    "detail": str(detail)[:60]})
        if len(rec["interactions"]) > 30:
            del rec["interactions"][:-30]
        self.save()
        return {"key": key, "kind": kind, "trust_level": rec["trust_level"],
                "relationship": rec["relationship"]}

    def set_preference(self, key: str, pref: str, value) -> dict:
        """设置人类一半的偏好(如 语言/喜欢的路线/称呼)。"""
        rec = self._mem.setdefault(key, {"label": key, "preferences": {},
                                         "trust_level": 0.5,
                                         "relationship": "neutral",
                                         "interactions": []})
        rec.setdefault("preferences", {})[pref] = value
        self.save()
        return {"key": key, "preferences": rec["preferences"]}

    def bind_elder(self, name: str, key: str = None) -> str:
        """按姓名注册/绑定老人档案: 同名→复用其键; 否则新键 elder_<name>。"""
        for k, rec in self._mem.items():
            if (rec.get("preferences") or {}).get("称呼") == name:
                self.save()
                return k
        k = key or f"elder_{name}"
        self.set_name(k, name)
        return k

    def nearest_named(self, x: float, y: float, radius: float = 3.0):
        """位置附近最近的"有姓名"老人档案 → (key, name, dist) 或 None。

        多人照护的身份解析: 机器人面前是谁由"位置最近的已注册老人"决定。
        """
        best = None
        for k, rec in self._mem.items():
            name = (rec.get("preferences") or {}).get("称呼")
            if not name or rec.get("expired") or rec.get("x") is None:
                continue
            d = ((rec["x"] - x) ** 2 + (rec["y"] - y) ** 2) ** 0.5
            if d <= radius and (best is None or d < best[2]):
                best = (k, name, round(d, 2))
        return best

    def list_elders(self):
        """全部已注册老人(有姓名档案) → [{key, name, x, y, encounters}]。"""
        out = []
        for k, rec in self._mem.items():
            name = (rec.get("preferences") or {}).get("称呼")
            if not name:
                continue
            out.append({"key": k, "name": name,
                        "x": rec.get("x"), "y": rec.get("y"),
                        "age": rec.get("age"),
                        "encounters": rec.get("encounters", 0),
                        "expired": bool(rec.get("expired"))})
        return out

    def set_name(self, key: str, name: str) -> dict:
        """绑定真人姓名(照护对象注册): 档案称呼=姓名, findings/语音链共用此键。"""
        r = self.set_preference(key, "称呼", name)
        self.save()
        return r

    def set_age(self, key: str, age) -> dict:
        """档案年龄(岁): 亚组进展率定位用。"""
        try:
            a = int(age)
        except (TypeError, ValueError):
            return {"key": key, "age": None}
        if not 0 <= a <= 130:
            return {"key": key, "age": None}
        rec = self._mem.setdefault(key, {"label": key, "preferences": {},
                                         "trust_level": 0.5,
                                         "relationship": "neutral",
                                         "interactions": []})
        rec["age"] = a
        self.save()
        return {"key": key, "age": a}

    def get_age(self, key: str):
        """档案年龄, 无则 None。"""
        rec = self._mem.get(key) or {}
        return rec.get("age")

    def get_name(self, key: str):
        """档案称呼(真人姓名), 未注册返回 None。"""
        rec = self._mem.get(key) or {}
        return (rec.get("preferences") or {}).get("称呼") or None

    def get_profile(self, key: str) -> dict:
        """人类档案查询(偏好/信任/关系/最近交互)。"""
        rec = self._mem.get(key)
        if not rec:
            return {"key": key, "known": False}
        return {"key": key, "known": True,
                "trust_level": rec.get("trust_level", 0.5),
                "relationship": rec.get("relationship", "neutral"),
                "preferences": rec.get("preferences", {}),
                "encounters": rec.get("encounters", 0),
                "recent_interactions": rec.get("interactions", [])[-5:]}

    def cleanup(self, stranger_days: int = 30, elder_days: int = 365,
                now: float = None) -> dict:
        """档案生命周期: 陌生人超期删除, 注册老人超期降级(身份保留)。

        陌生人(无称呼): last_seen 超 stranger_days → 直接删除(临时键)。
        注册老人(有称呼): last_seen 超 elder_days → expired=True 降级——
        档案与健康发现关联保留, 但位置失效(x/y=None)且 nearest_named
        不再命中(历史位置不污染多人身份解析)。
        """
        now = now or time.time()
        removed, expired = [], []
        for k in list(self._mem.keys()):
            rec = self._mem[k]
            age = (now - rec.get("last_seen", 0)) / 86400.0
            named = bool((rec.get("preferences") or {}).get("称呼"))
            if not named and age > stranger_days:
                del self._mem[k]
                removed.append(k)
            elif named and age > elder_days and not rec.get("expired"):
                rec["expired"] = True
                rec["x"] = None
                rec["y"] = None
                expired.append(k)
        self.save()
        return {"removed": removed, "expired": expired}

    def known_count(self) -> int:
        now = time.time()
        return sum(1 for r in self._mem.values()
                   if now - r.get("last_seen", 0) <= _EXPIRE_SEC)


# ---- 模块级单例(跨调用共享) ----
_MEM: Optional[PedMemory] = None


_CLEANED = False


def get_ped_memory() -> PedMemory:
    global _MEM, _CLEANED
    if _MEM is None:
        _MEM = PedMemory()
    if not _CLEANED:
        _CLEANED = True
        try:
            _MEM.cleanup()   # 首次加载自动执行档案生命周期(陌生人清理/老人降级)
        except Exception:
            pass
    return _MEM


def greet_for(rec: dict, lang: str = "zh") -> str:
    """个性化招呼语(结合遭遇次数/信任度/关系/偏好 — 人类档案驱动)。"""
    enc = rec.get("encounters", 1)
    trust = rec.get("trust_level", 0.5)
    rel = rec.get("relationship", "neutral")
    prefs = rec.get("preferences") or {}
    name = prefs.get("称呼") or rec.get("label") or ""
    if rel == "hostile" or trust < 0.4:
        return "您好。如需帮助请告诉我，我会保持礼貌距离。"
    if enc >= 3 and trust >= 0.75:
        base = f"{name}，老朋友又见面啦！" if name else "老朋友，又见面啦！"
        pref = prefs.get("偏好服务")
        return base + (f"还按老样子为您{pref}。" if pref else "很高兴再为您服务。")
    if enc >= 2:
        base = f"{name}，我们又见面了！这是第 {enc} 次见面。" if name \
            else f"你好，我们又见面了！这是第 {enc} 次见面。"
        if prefs.get("偏好服务"):
            base += f"需要继续为您{prefs['偏好服务']}吗？"
        return base
    return f"你好{name and ('，' + name) or ''}，初次见面，我是服务机器人。"

# 本地备份与恢复手册

## 架构

- 工作库：`/Users/jiaogenlin/Projects/generation-clearance-dynamics`（日常编辑/commit）
- 本地 bare 远端：`/Users/jiaogenlin/Projects/generation-clearance-dynamics.git`（完整历史镜像，**完全离线**）

## 日常备份（每次重要 commit 后）

```bash
cd /Users/jiaogenlin/Projects/generation-clearance-dynamics
git push origin main
git push origin --tags
```

## 从 bare 恢复（工作库损坏时）

```bash
git clone /Users/jiaogenlin/Projects/generation-clearance-dynamics.git restoration
cd restoration && git log --oneline | head -3   # 验证历史完整
```

## 迁移回 GitHub（专利申请后需要时）

```bash
cd /Users/jiaogenlin/Projects/generation-clearance-dynamics
gh repo create genlinjiao/generation-clearance-dynamics --private
git remote set-url origin https://github.com/genlinjiao/generation-clearance-dynamics.git
git push origin main --tags
```

（bare 副本保留不动——本地离线镜像继续作为安全底座）

## 建议的外部备份（可选，防本机单点）

定期将 bare 目录打包到外部介质：

```bash
tar -czf /Volumes/<外置盘>/gcd_backup_$(date +%Y%m%d).tar.gz \
  -C /Users/jiaogenlin/Projects generation-clearance-dynamics.git
```

如需加密（外部盘不可信场景）：先 `gpg -c` 再存。

## 安全状态

- **零云端暴露**：无 GitHub remote、无网络传输
- **双副本**：工作库 + bare 镜像（同机）
- **单点风险**：同机双副本仍共用本机磁盘——外部盘定期打包可消除
- **迁移就绪**：bare 是标准 git 格式，`push --mirror` 一步可迁回 GitHub

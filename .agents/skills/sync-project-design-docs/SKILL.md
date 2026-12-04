---
name: sync-project-design-docs
description: Keep this project's design documentation and unified startup entry synchronized with changes to architecture, business behavior, interfaces, parameters, runtime services, and developer workflows.
---

# 同步项目设计与文档

把 `docs/` 视为本项目的设计基线。任何会改变系统行为、边界或使用方式的实现，都应在同一项工作中更新对应文档；不要把文档同步推迟为未落实的后续事项。

## 必须同步的变更

- 模块职责、依赖关系、数据流或系统边界发生变化。
- 业务流程、状态转换、失败处理、恢复或权限规则发生变化。
- 数据结构、接口、单位、频率、错误码或超时规则发生变化。
- 算法约束、关键配置、默认参数或验收指标发生变化。
- 新增、删除或调整需要独立运行的核心服务及其启动顺序。
- 开发环境、构建、测试或部署流程发生变化。

纯内部重构且可证明不改变上述内容时，不要求制造无意义的文档改动。

## 文档映射

| 变更主题 | 更新位置 |
| --- | --- |
| 系统边界、分层和数据流 | `docs/design/system-architecture.md` |
| 业务流程、状态转换和异常处理 | `docs/design/workflow.md` |
| 数据、消息、API 和错误语义 | `docs/design/interfaces.md` |
| 环境、命令和核心服务启动 | `docs/development/getting-started.md` |
| 日常开发与交付约定 | `docs/development/workflow.md` |
| 跨模块且长期有效的技术选择 | `docs/decisions/` 中新增或更新 ADR |
| 项目范围与总体状态 | `docs/guide/overview.md` |

## 工作要求

1. 修改前阅读与改动相关的现有文档，识别实现与设计基线的差异。
2. 同步更新设计意图、实际行为、约束和失败处理；不要只罗列文件或提交记录。
3. 不确定的业务、环境或硬件事实标为“待确认”，不得猜测为已确定设计。
4. 新增核心常驻服务时，在根目录 `start.sh` 中增加菜单项、启动函数和命令别名，并同步开发文档。文档站始终保持为第 `1` 项。
5. 若变更推翻已接受的 ADR，新增替代 ADR，并把旧记录标记为“已替代”。

## 完成检查

```bash
npm run docs:build
bash -n start.sh
git diff --check
```

同时运行与改动相关的业务测试。只有适用检查通过，且实现与相关文档表达一致时，才能声称设计已同步。若依赖或环境导致检查无法运行，应明确报告未验证项和原因。

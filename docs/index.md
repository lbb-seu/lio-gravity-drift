# LIO 长距离重力与倾角漂移研究

面向多公里级激光惯性里程计（LIO）的长期倾角与高程漂移机理分析、速度补偿重力锚定（VAG）原型与可复现实验基准。

- [项目概览](./guide/overview.md)：研究目标、开发/测试集划分、当前实证状态与待验证假设。
- [系统架构](./design/system-architecture.md)：仓库边界、算法模块、数据流与运行/内存安全边界。
- [业务流程](./design/workflow.md)：分阶段实验流程、异常处理与验收场景。
- [接口与数据契约](./design/interfaces.md)：ROS 话题、VAG 参数契约与评测指标定义。
- [开发流程](./development/workflow.md)：需求到交付的日常开发与中文 Git 规范。
- [环境与启动](./development/getting-started.md)：文档站、Docker 构建与验证命令。
- [设计决策](./decisions/index.md)：ADR-0001 等长期技术与实验设计决策。

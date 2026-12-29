# OS Physics

**Thermal and structural simulation for AI agents and engineering software**

[Development plan](PLAN.md) · [中文开发计划](PLAN.zh-CN.md) · [Cloud development · Dot 云端研发任务书](CLOUD.md)

A beam monitor reports a change in pointing after warm-up. How much of that reading could come from the mount moving while the beam stays fixed? Which support design would reduce the error?

OS Physics aims to predict how heat, loads, mounting conditions and vibration change the performance of an instrument. The goal is a local, headless engine that can solve a mechanical or thermal problem on its own and pass temperatures, motion and surface deformation to other engineering tools.

This repository currently contains the design brief. The plans describe intended capabilities. There is no implementation or installable package yet.

## Development

The owner authorizes Dot and its assigned teams to choose their checks, review their work and merge their own focused PRs into `main` when Git permits. No coordinator sign-off or green advisory CI is required. Report known failures and respect enforced protections. External contributions receive maintainer review. Developers control technical formats and their versions. Formal release numbers, release tags and publication require separate authorization.

## 中文简介

OS Physics 是面向智能体和工程软件的热学与结构力学仿真引擎。目标是从材料、载荷、约束和工作环境出发，预测仪器的温度、位移、应力、面形和振动响应。

例如，光束保持不动，监测器预热后却显示指向发生了变化。支架变形能解释多少偏移？更换安装方式又能改善多少？[中文开发计划](PLAN.zh-CN.md)说明如何把物理场计算与仪器读数联系起来。

当前仓库仅含规划，尚无可安装的软件包。

[云端任务书](CLOUD.md)包含两个项目的启动、分工和交接说明。Dot 和获授权的实施团队可以自主检验、自审并合并各自的 PR，无需等待协调者批准。正式发版需另行授权。

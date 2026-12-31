# OS Physics

**Thermal and structural simulation for AI agents and engineering software**

[Development plan](PLAN.md) · [中文开发计划](PLAN.zh-CN.md) · [Cloud development · Dot 云端研发任务书](CLOUD.md)

A beam monitor reports a change in pointing after warm-up. How much of that reading could come from the mount moving while the beam stays fixed? Which support design would reduce the error?

OS Physics aims to predict how heat, loads, mounting conditions and vibration change the performance of an instrument. The goal is a local, headless engine that can solve a mechanical or thermal problem on its own and pass temperatures, motion and surface deformation to other engineering tools.

[Reproduction guide · 安装与验证](docs/reproduce.md)
[Link models in an offline workflow · 离线串联模型与测点](docs/workflow.md)

Install locally with Python 3.10+ and `python -m pip install .`. Build metadata uses the setuptools default placeholder pending owner release. Run `os-physics --list` for installed signatures, or `python -m os_physics examples/film.json`. Supply multiple paths for JSON lines, `-` for stdin and `--fields sag_m,curvature_per_m` for selected outputs. Errors go to stderr with exit 2. In Python call `os_physics.solve(json.load(file))`. Optional metadata travels with each result. Run `python -m unittest discover -s tests` from checkout.

The synthetic film example solves a free thin laminate with perfect bonding, isotropic equibiaxial plane stress and small slopes. List layers bottom to top along +z. Positive intrinsic_Pa means tensile stress at zero strain, supplied independently from process data. Optional alpha_per_K times delta_K adds free strain. In-plane strain varies linearly through thickness to balance force and moment. Positive sag is edge height above center at radius_m. Edge effects, large deflections and process prediction are outside this model.

## Run from an installed environment / 安装后直接调用

No checkout is needed for these offline commands. The example IDs
select synthetic inputs. Export a copy before editing.
以下离线命令无需检出仓库，示例为合成输入。可导出副本自行修改。

```sh
os-physics --list-examples
os-physics --example mesh_project | os-physics --inspect-input --fields materials/alloy
os-physics --run-example thermal --fields temperature_K
os-physics --run-example analysis/nodal_history --fields cell_stress/sampled_peak_Pa
os-physics --run-example workflow/coupon --fields steps/vibration/fields/frequency_Hz
os-physics --run-example workflow/scan_monitor --fields steps/detector/fields/samples/3/reading_rad
os-physics --run-example workflow/assembly --fields steps/surface/fields/uncovered_indices
os-physics --example workflow/assembly > my-assembly.json
os-physics --workflow my-assembly.json --fields steps/half/fields/balance_W
```

In Python use `from os_physics import examples`, then `examples.catalog()`,
`examples.load("thermal")` or `examples.solve("thermal")`. For an exported
analysis, use the catalog's analysis value after `--analysis`. Each workflow
retains every step's resolved inputs and fields. Use a new filename for
the redirected output. Python 接口可列出、复制或运行输入。导出后按目录中的
mode 选择模型、分析或流程；分析名见 analysis 字段。重定向请使用新路径。

## Development

Read [AGENTS.md](AGENTS.md) for the standing developer authorization. Dot and its assigned agents may choose their checks, review their work and merge their own focused PRs into `main` when Git permits. External contributions receive maintainer review. Formal releases require separate authorization.

## 中文简介

OS Physics 是面向智能体和工程软件的热学与结构力学仿真引擎。目标是从材料、载荷、约束和工作环境出发，预测仪器的温度、位移、应力、面形和振动响应。

例如，光束保持不动，监测器预热后却显示指向发生了变化。支架变形能解释多少偏移？更换安装方式又能改善多少？[中文开发计划](PLAN.zh-CN.md)说明如何把物理场计算与仪器读数联系起来。

本地安装用 `python -m pip install .`，运行 `os-physics --list` 查询当前能力。示例均为合成数据。

每位实施智能体可直接从 [AGENTS.md](AGENTS.md) 读取自主检验、自审、合并 PR 和管理 issue 的授权。两个项目的启动、分工和交接说明见[云端任务书](CLOUD.md)。正式发版需另行授权。

## Compare two synthetic mounts / 比较两种合成支承

```sh
os-physics --fields metadata,steady_rad,settled_sample_s examples/monitor_*.json
```

[Check drift between samples · 采样间的漂移](docs/monitor.md#settling-between-samples--采样之间的稳定时间)
with `os-physics examples/settling.json --fields settled_sample_s,continuous/settling_bracket_s`.

See [monitor](docs/monitor.md), [thermal](docs/thermal.md), [frame](docs/frame.md)
and [transfer](docs/transfer.md) for model conventions and limits.

[监测器](docs/monitor.md)把[热网络](docs/thermal.md)的温度传给[平面梁](docs/frame.md)。
[场传递](docs/transfer.md)提供独立的功率投影、刚体位姿和残余面形拟合。
膜层示例沿 +z 自下往上输入各层，正本征应力表示零应变时受拉，
按自由薄板等双轴平面应力平衡求曲率。正矢高表示边缘高于中心，限小斜率、完美结合。

Additional models / 更多模型
[Solid thermoelasticity · 实体热弹性](docs/solid.md) ·
[Damped vibration · 阻尼振动](docs/dynamic.md) ·
[Frictional supports · 摩擦支承](docs/contact.md)

[Absorption to deformation · 吸收功率到形变](docs/assembly.md)

Run `python -m os_physics.study examples/monitor_post.json studies/mount.json`
for [parameter sensitivity · 参数敏感性](docs/monitor.md#sensitivity--参数敏感性).

[Generate labelled tetrahedra · 生成带边界标识的四面体](docs/mesh.md).
Run `python benchmarks/gradient.py` after installation to reproduce the
[mesh error study · 网格误差](docs/refinement.md).

[Photonics beam input · 光束输入](docs/photonics.md) ·
[Solid modes · 实体模态](docs/solid_modes.md) ·
[VTK export · 场导出](docs/export.md)

[Force-dependent thermal joints · 接触力与传热反馈](docs/joint.md)

[Named bonded assemblies · 命名装配](docs/parts.md)

[Save and replay cases · 保存与复核](docs/reproduce.md) ·
[Fit thermal conductance · 热导标定](docs/calibrate.md) ·
[Compare vibration modes · 模态相关性](docs/correlate.md)

[Compare observed and predicted surface shape · 面形比对](docs/quality.md)

[Compare pad placement through a heat cycle · 支承位置与热循环](docs/mounted.md) ·
[3D frictional interfaces · 三维摩擦界面](docs/surface_contact.md) ·
[Separate space and time error · 时空误差分离](docs/nonuniform.md) ·
[Identify conductance and damping · 热导与阻尼辨识](docs/identify.md) ·
[Base motion histories · 基座运动时程](docs/solid_modes.md)

[Transient mount selection and exposure · 瞬态安装选型与曝光](docs/mounted.md#exposure--曝光)
· [Backing stiffness and optical sampling · 支承刚度与光学采样](docs/spatial_budget.md)
· [Contact release and pointing · 接触开离与指向](docs/contact_pointing.md)

[Independent phased supports · 各支点独立运动](docs/solid_modes.md#independent-support-motion--各支点独立运动)

[Two detector footprints · 双感光面](docs/pad_planes.md) ·
[Independent shutters · 独立曝光](docs/shutter.md)

[Volumetric absorption · 保留深度的体热源](docs/photonics.md#volume-absorption--体吸收)

[Reflected wavefront from an assembly · 装配反射波前](docs/parts.md#reflecting-faces--反射面)

Run `os-physics --list-analyses` for [base histories, fitting and validation · 基座时程、拟合与验证](docs/reproduce.md#discover-and-run-analyses--查询和运行分析).

## Reproduce instrument histories / 复算仪器历程

After installation, request individual readings with these commands.
Omit `--fields` for the complete result. The inputs are synthetic.
安装后可直接取数，省去 `--fields` 获取完整输出。以下均为合成输入。

```sh
os-physics examples/mirror_cycle.json --fields anchors/end/mirror_history/1/path_gradient
os-physics examples/partial.json --fields fields/thermal_interfaces/0/mean_jump_K
os-physics examples/support_startup.json --fields history/exposures
os-physics examples/shutter_random.json --fields linear_covariance_rad2
```

[Mirror snapshots and boundary histories · 镜面全场与控温历程](docs/parts.md#full-fields-during-thermal-reversal--热反转过程全场) ·
[Nonmatching heat paths and heaters · 错位热界面与热源](docs/assembly.md#offset-thermal-patches--错位热界面) ·
[Closed cavities · 闭腔辐射](docs/assembly.md#closed-solid-cavities--实体闭腔辐射) ·
[Sliding and unloading · 滑动与卸载](docs/surface_contact.md) ·
[Startup · 启动响应](docs/solid_modes.md) ·
[Cross spectra · 互谱](docs/shutter.md#random-displacement-cross-spectra--随机位移互谱)

[Import thermal CSV tables and check a NIST curve · 导入热物性表与复算公开曲线](docs/material_table.md)

[DC heater to thermal deformation · 电阻加热与热变形](docs/assembly.md#dc-resistive-heating--直流电阻加热)

## Build a case from engineering inputs / 从工程输入建模

[Reuse named loads on tagged tetrahedral meshes · 异名四面体网格复用载荷](docs/mesh_project.md)

[STEP to labelled thermoelastic fields · STEP 曲面标记与热弹性场](docs/cad.md)

| Input / 输入 | Guide / 指南 |
|---|---|
| Imported solids / 外部实体 | [Tagged Gmsh, frame registration and contact pairs · 网格分组、定位和接触](docs/mesh.md#import-tagged-gmsh-solids--导入带标签的-gmsh-实体) |
| Geometry / 几何 | [Annular spacers · 环形隔圈](docs/mesh.md#annular-spacers--环形隔圈) · [Local fixture windows · 局部夹持](docs/parts.md#rectangular-face-anchors--局部矩形锚点) |
| Thermal paths / 热路径 | [Thermal straps · 导热带](docs/assembly.md#thermal-straps--导热带) · [Cooling passages · 冷却流道](docs/exchanger.md) |
| Verification / 验证 | [Public convection problem · 对流公开参照](docs/convection_reference.md) · [Installed API, CLI and replay · 安装版复算](docs/reproduce.md) |

[Transmitted path through a heated plate · 受热平板透射光程](docs/transmission.md)

## Which guide keeps the stop load below 2.5 kN? / 哪种导轨能让限位载荷低于 2.5 kN？

```sh
python benchmarks/guide_design.py
python benchmarks/guide_design.py --emit 65 | os-physics - --fields anchors/right/reaction_N
```

In the [heated bar](docs/solid.md#guide-loads-on-a-heated-part--热态支承载荷),
both 30° and 60° nominal guide normals meet this illustrative criterion.
The transverse stop carries 808 and 2425 N respectively. At +5° the
second reaches 3002 N. Assigning probabilities ¼, ½, ¼ to −5°, 0°, +5°
gives exceedance probabilities 0 and ¼. With ν=0 and 1400 N axial
compression the independent check is 1400 tan θ N, with θ measured
from x toward y. These synthetic assumptions exclude clearance,
compliance and friction. The threshold is a study input.

热胀杆两种标称方案的横向限位载荷分别为 808 和 2425 N。法向从 x 朝 y 计，
60° 方案偏大 5° 后达到 3002 N。若 −5°、0°、+5° 概率为 ¼、½、¼，
则 30° 和 60° 两方案超过假设门槛的概率分别为 0、¼。泊松比取零，
轴向压力 1400 N，可用 1400 tan θ N 复算。未模拟间隙、柔度和摩擦。

For measurement comparisons / 可用观测对照
[Strain rosettes · 应变花](docs/solid.md#reconstruct-principal-strains--重建主应变) ·
[Coolant logs · 量热记录](docs/calorimetry.md) ·
[Acceleration records · 加速度记录](docs/shutter.md#synchronous-accelerometers--同步加速度计) ·
[Mode identification · 模态辨识](docs/correlate.md)

## Recheck a design decision / 复核设计判断

After installing the current checkout, run
`python benchmarks/replay_instruments.py --save ../instrument-records`
to create fourteen [replayable projects](docs/reproduce.md#instrument-records--仪器复算记录).
Use a new directory. The examples use synthetic inputs and public curves.

| Question / 问题 | Reproduce / 复算 |
|---|---|
| How long is a patch in contact? / 测区接触多久？ | [Finite area](docs/overlap.md) · `python benchmarks/replay_instruments.py --case shoe_window` |
| How much heat enters the wall? / 多少热量进入壁体？ | [Wall share](docs/calorimetry.md) · `python benchmarks/replay_instruments.py --case tank_split` |
| Can six open nodes hide contact? / 六点全开仍有接触吗？ | [Quadratic stop face · 二次限位面](docs/stop_bounds.md) · `os-physics examples/stop_bounds.json --fields active_area_m2,compression_N` |
| Does the stop engage? / 限位接触了吗？ | [Clearance and sampling](docs/solid.md#unresolved-contact-strips--未分辨的接触窄带) · `os-physics --analysis variants studies/stop_variants.json --fields rows/1/delta` |
| Are gap and stiffness identifiable? / 能区分间隙与刚度吗？ | [Alternative starts](docs/identify.md#retry-detached-starts--脱开初值与重试) · `python benchmarks/stop_fit.py --start-um 3 --retry-um 1.1` |
| Can averaging hide mirror motion? / 曝光平均会掩盖变化吗？ | [Signed wavefronts](docs/parts.md#mirror-exposures--镜面曝光) · `python benchmarks/mirror_beam.py` |
| Is the calibrated force reliable? / 标定后的力读数可靠吗？ | [Material range](docs/material_table.md) · `python benchmarks/curve_check.py` |
| Could delayed flow readings change the heat balance? / 流量时延会影响热账吗？ | [Flow records](docs/calorimetry.md) · `python -m benchmarks.flow_delay` |
| Which layout tolerates trigger error? / 哪种布置能承受触发误差？ | [Exposure timing](docs/correlate.md) · `python benchmarks/shared_trigger.py` |
| Could a smaller gap overload the fixture? / 间隙减小会让夹具过载吗？ | [Cold bath](docs/fixture_choice.md) · `python benchmarks/replay_instruments.py --case fixture_patch` |
| Which additional reading helps predict cooling? / 怎样补测更有用？ | [Loaded thermometer](docs/identify.md#loaded-thermometer--有热负载的温度计) · `python -m benchmarks.probe_designs` |
| Could a slow thermometer miss the alarm? / 慢探头会漏报吗？ | [Temperature windows](docs/assembly.md#thermometer-readout--温度计示值) · `python benchmarks/replay_instruments.py --case probe_window` |
| Does the release time move under refinement? / 缩步会改变开离时间吗？ | [Nodal events](docs/assembly.md#release-under-global-refinement--全程加密与开离) · `python benchmarks/replay_instruments.py --case shoe_history` |
| Can a heater meter constrain efficiency? / 功率观测能约束效率吗？ | [Deposited power](docs/calorimetry.md) · `python benchmarks/replay_instruments.py --case tank_power` |
| Does heat escaping through the wall matter? / 壁面漏热会影响判断吗？ | [Wall heat loss](docs/calorimetry.md) · `python benchmarks/replay_instruments.py --case tank_bath` |

安装后用上述脚本将十四组输入、完整场、读数与版本信息写进新目录。逐例回放见
[仪器复算记录](docs/reproduce.md#instrument-records--仪器复算记录)。输入采用合成数据及公开曲线。

## Separate numerical error and measurement ambiguity / 区分数值误差与观测歧义

Run from a checkout after installation. These are synthetic controls.
安装后从仓库根目录运行下列合成对照。

| Question / 问题 | Guide and command / 指南与命令 |
|---|---|
| Can a long step invent contact? / 大步长会产生虚假接触吗？ | [Implicit branches · 隐式分支](docs/assembly.md#can-a-warm-shoe-close-its-own-gap--暖浴能自行闭合间隙吗) · `python -m benchmarks.shoe_branches` |
| Is heat balance enough? / 热账闭合就足够吗？ | [Time error · 时间误差](docs/assembly.md#moving-front-time-reference--移动接触时间参照) · `python -m benchmarks.shoe_ode` |
| Which probe fits predict a new reading? / 哪些探头拟合覆盖新读数？ | [Shared bias · 同步共偏](docs/probe_coverage.md) · `python -m benchmarks.probe_intervals \| os-physics --analysis probe_intervals -` |
| What fixes the heat scale? / 怎样确定绝对热量？ | [Weighing and heating · 称重与加热](docs/calorimetry.md#weighing-and-known-heat--称重与已知热输入) · `python -m benchmarks.tank_scale --anchors \| os-physics --analysis tank_scale - --fields anchors/mean` |
| Does a short pulse need more modes? / 短脉冲是否需要更多模态？ | [Full coordinates · 全自由度](docs/solid_modes.md#full-coordinate-pulse-check--全自由度脉冲对照) · `OPENBLAS_NUM_THREADS=1 python -m benchmarks.registration_band` |

## Compare instrument readings across experiments / 跨工况比较仪器读数

| Synthetic study / 合成算例 | Reproduce / 复算 |
|---|---|
| Reinstall a support / 重装支承 | [Independent offsets · 独立零位](docs/identify.md#moving-a-pad-can-change-its-zeros--转向重装后的零位) · `python -m benchmarks.pad_reseat` |
| Inspect missed contact / 检查漏检 | [Grazing · 近切点](docs/shoe_grazing.md) · [Matched histories · 对齐历程](docs/shoe_alignment.md) · [Rejected steps · 拒绝步](docs/shoe_rejections.md) |
| Compare reset candidates / 比较校零候选 | [Joint predictions · 联合预测](docs/probe_coverage.md) · `os-physics --analysis probe_resets studies/probe_resets.json --fields covered_pairs` |
| Separate deposition paths / 区分加热去向 | [Wall meter · 壁面功率计](docs/calorimetry.md) · `python -m benchmarks.tank_wall_meter` |
| Check cancellation / 检查曝光相消 | [Weighted sensor · 加权测区](docs/registration_absolute.md) · `os-physics --analysis area_history studies/area_history.json --fields sensors` |

[Relative motion of irregular footprints · 不规则测区相对运动](docs/patch_motion.md)

## Check an apparent change / 核对表观变化

Use the same clock and undeformed coordinate system for the two planes.
In the synthetic case the side plane appears to shift by −1.5 nm along z.
Replacing the reference shutter with the side shutter removes that shift.
In the harmonic case unequal sampling alone produces a −1 nm mean difference.

两平面采用同一时钟和未变形坐标系。侧面合成读数沿 z 偏移 −1.5 nm，
把基准曝光改到侧面同窗后偏移消失。另一谐波算例仅因采样不同就出现
−1 nm 均值差。详见[异面曝光与相干采样](docs/patch_motion.md)。

```sh
os-physics --analysis patch_array studies/patch_array.json --fields sensors/side/relative,sensors/side/simultaneous
os-physics --analysis paired_exposure studies/paired_exposure.json --fields continuous/mean_m,sampled/mean_m
```

| Synthetic question / 合成问题 | Reproduce from checkout / 仓库内复算 |
|---|---|
| Can a delayed event mimic re-zeroing? / 事件错位与校零能区分吗？ | [Joint holdouts · 联合留出](docs/probe_coverage.md) · `os-physics --analysis probe_events studies/probe_events.json --fields scenarios` |
| Which standards resolve two gains? / 哪些基准能辨识双表增益？ | [Segmented drift · 分段漂移](docs/calorimetry.md) · `python -m benchmarks.tank_references` |
| Does refining contact integration settle the tilt? / 接触积分加密足以判定倾角吗？ | [Bulk refinement · 体加密](docs/fixture_choice.md) · `python -m benchmarks.fixture_refine --method Q2` |
| Can time errors cancel? / 时间误差会抵消吗？ | [Whole contact face · 全接触面](docs/shoe_alignment.md) · `python -m benchmarks.shoe_split` |

## Which errors can change a decision? / 哪些误差会改变判断？

Run from the current checkout after reinstalling. All examples are synthetic.
重新安装后从当前仓库运行，以下均为合成算例。

| Question / 问题 | Reproduce / 复算 |
|---|---|
| Can a correct heat balance hide local error? / 总功率吻合时局部温度可信么？ | [Prescribed flux · 指定热流](docs/fixture_choice.md) · `python -m benchmarks.fixture_flux` |
| Does temperature transfer change the tilt decision? / 温场传递会使倾角跨过门槛吗？ | [Frozen fields · 冻结温场](docs/fixture_choice.md) · `python -m benchmarks.fixture_frozen` |
| Does an initial pressure change contact history? / 初压改变接触历程吗？ | [Restarts · 换浴重启](docs/shoe_alignment.md) · `python -m benchmarks.shoe_reseed` |
| How often are multiple event logs compatible? / 多个事件方案能同时通过多少次？ | [Joint coverage · 联合覆盖](docs/probe_coverage.md) · `python -m benchmarks.probe_union` |
| Does calibration transfer to a new bath? / 标定能迁移到新浴吗？ | [Blind run · 整浴留出](docs/calorimetry.md) · `python -m benchmarks.tank_blind` |

Two side patches move apart by 2 nm. Their opposite weights cancel a common
datum shift at nominal alignment. With 10 mrad axis cones and the supplied
lever-arm tolerances, the [mean enclosure](docs/patch_motion.md) is about
1.999846 to 2.000054 nm. This excludes measurement and sampling errors.

两个侧面测区间距增加 2 nm。标称测轴下，相反权重抵消共同基准定位误差。
按 10 mrad 测轴锥角和示例力臂公差计算，[均值范围](docs/patch_motion.md)
约为 1.999846 至 2.000054 nm，未计测量和采样误差。

```sh
python -m benchmarks.bridge_projection | os-physics --analysis patch_array - --fields projections/opening
```

## Check a local reading / 复核局部读数

After reinstalling, run from the checkout with OPENBLAS_NUM_THREADS=1.
These are synthetic examples. In the heated cube, a 1 s linear ramp gives
70 microstrain averaged over the shutter and a final spatial standard
deviation of 28.284 microstrain. On the fixture, both transfer directions
conserve total heat yet the choice of frozen field changes the conclusion
at 20 nrad. The limit remains unresolved.

重新安装后在仓库根目录运行，设 OPENBLAS_NUM_THREADS=1。均为合成输入。
方块按指定梯度线性升温 1 秒，曝光均值为 70 微应变，末时刻空间标准差为
28.284 微应变。夹具双向传递均保持总功率，但冻结温场与冻结热流给出不同的
20 nrad 判定，暂不能据此选型。

| Question / 问题 | Reproduce / 复算 |
|---|---|
| Can clocks agree at both ends and still bias an average? / 两端对时仍有偏差吗？ | [Clock drift · 时钟漂移](docs/patch_motion.md) · `python -m benchmarks.patch_drift \| os-physics --analysis patch_placement - --fields drift/projections/opening/mean_m` |
| How much strain varies across a gauge? / 测区内应变变化多大？ | [Solid gauge · 实体测区](docs/patch_motion.md) · `python -m benchmarks.solid_gauge \| os-physics --analysis patch_strain - --fields mean_strain,spatial_std` |
| Which field changes tilt? / 哪种场改变倾角？ | [Bidirectional transfer · 双向传递](docs/fixture_transfer.md) · `python -m benchmarks.fixture_transfer --plane 2 --layers 2` |
| Can eight meter checks miss a change? / 八个表读数仍会漏检吗？ | [Withheld bath · 整浴留出](docs/tank_law.md) · `python -m benchmarks.tank_law` |
| Where does a missed implicit root lead? / 漏掉的隐式根如何延续？ | [Substeps · 子步](docs/shoe_tree.md) · `python -m benchmarks.shoe_tree` and `python -m benchmarks.shoe_continuation` |

## From loads to two gauges / 从载荷到两个测区

Run after installing this checkout. The synthetic 10 mm cube expands freely
under a prescribed gradient. The top and side average 100 and 50 microstrain.
[Change the load and replay · 修改载荷并回放](docs/patch_motion.md#solid-readings--实体读数).

安装当前检出后运行。合成 10 毫米方块在指定温度梯度下自由膨胀，
顶面和侧面曝光均值分别为 100 和 50 微应变。

```sh
python benchmarks/solid_readings.py | os-physics --analysis solid_gauges - --fields gauges/top/mean_strain,gauges/side/pose/mean_m
```

[Trigger uncertainty · 量热触发偏差](docs/tank_law.md#checking-when-the-heater-is-off--停热时补测) ·
[Fixture transfer · 夹具独立剖分](docs/fixture_transfer.md) ·
[Nonuniform contact · 非均温接触](docs/shoe_tree.md)

## Which refinement changes a reading? / 哪种加密会改变读数？

Install the current checkout and set `OPENBLAS_NUM_THREADS=1`. These
synthetic comparisons distinguish discretization, physical inputs and
sampling. Each threshold applies only to the stated example.

安装当前检出，设置 `OPENBLAS_NUM_THREADS=1`。以下合成对照分离离散、
物理输入和采样的影响。门槛仅用于对应算例。

| Question / 问题 | Reproduce / 复算 |
|---|---|
| Does the fixture cross 20 nrad at fixed temperature? / 固定温场仍跨过 20 nrad 吗？ | [Co-located stress · 同位置应力](docs/fixture_transfer.md#independent-thickness-counts--独立改变厚度层数) · `python -m benchmarks.fixture_common --layers 1 --mechanical-layers 2` |
| Do four steps resolve the contact area? / 四步能确定接触面积吗？ | [Three initial roots · 三个初始解](docs/shoe_tree.md#continuous-time-after-the-switch--换浴后连续时间对照) · `python -m benchmarks.shoe_face_cycle` and `python -m benchmarks.shoe_face_rates` |
| Why do identical strains give different readings? / 相同应变为何读数不同？ | [Vibrating support · 振动支承](docs/patch_motion.md#strain-on-a-vibrating-support--振动支承应变) · `python -m benchmarks.base_gauges \| os-physics --analysis base_gauges - --fields pairs/axial/sampled` |
| Can two separate changes go unseen? / 两次变化都可能漏检吗？ | [Meter windows · 量热窗口](docs/tank_law.md#repeated-changes--两次变化) · `python -m benchmarks.tank_windows --runs 2` |
| Can a reset hide drift? / 校零会掩盖漂移吗？ | [Clock checks · 对时](docs/probe_coverage.md#drift-between-clock-checks--对时之间的漂移) · `python -m benchmarks.probe_clock \| os-physics --analysis probe_events -` |

[Record optical requests and replay offline · 记录光学请求并离线复算](docs/photonics.md#save-the-exchange--保存跨仓输入输出)

## Compare assumptions at fixed inputs / 固定输入比较假设

Use the installed CLI and run the benchmarks from the checkout with
`OPENBLAS_NUM_THREADS=1`. Both gauges have ±1 ms trigger tolerance.
Independent offsets allow a difference of 41.67–83.07 microstrain.
Sharing a clock narrows it to 62.363–62.381 microstrain. These ranges
describe sampled synthetic histories, excluding modal and mesh error.

安装后从检出目录运行，设 `OPENBLAS_NUM_THREADS=1`。两表触发公差均为
±1 毫秒，独立偏移时差值可达 41.67 至 83.07 微应变，共用时钟时仅为
62.363 至 62.381 微应变。均为合成采样历程，未计模态与网格误差。

```sh
python -m benchmarks.base_band --emit 3 --offset-s .001 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled
```

| Question / 问题 | Reproduce / 复算 |
|---|---|
| How much does omitting a mode change the reading? / 截断模态影响多大？ | [Unequal bandwidth · 异带宽](docs/patch_motion.md) · `python -m benchmarks.base_band` |
| Does restoring heat feedback settle the tilt? / 恢复热反馈能确定倾角吗？ | [Pressure and cooling · 压力与冷却](docs/fixture_transfer.md) · `python -m benchmarks.fixture_feedback --mechanical-layers 2` |
| Does a warm contact state persist? / 暖接触状态能延续吗？ | [Transferred temperature · 温场传递](docs/shoe_tree.md) · `python -m benchmarks.shoe_face_mesh` |
| Can resetting both meters hide a change? / 双表校零会掩盖变化吗？ | [Reset schedules · 校零时序](docs/tank_law.md) · `python -m benchmarks.tank_windows --runs 2 --indices 0 --total-delay-s .8 --wall-delay-s .15 --total-resets 1 5 6 --wall-resets 1 5 6 --jump-w .01` |
| Does the film phase agree with internal reflections? / 膜层相位符合多次内反射公式吗？ | [Record a probe · 记录探针](docs/photonics.md) · `python -m benchmarks.feedback_phase ../gauge.json` |

## Which uncertainties move together? / 哪些误差会一起变化？

Run the synthetic studies from this checkout after installation with
`OPENBLAS_NUM_THREADS=1`. In the vibrating tetrahedron, the shear
contribution peaks at +1 ms and the omitted axial contribution peaks at
−1 ms. Adding separate upper bounds gives 63.82 microstrain. Keeping the
same clock for both gives an upper bound of 62.55 microstrain on this
mesh for the stated constant acceleration and filters.

安装后从检出目录运行，设 `OPENBLAS_NUM_THREADS=1`。合成振动四面体
剪切项在 +1 ms 时最大，遗漏的轴向项在 −1 ms 时最大。分别相加上界为
63.82 微应变，保持同一时钟得到 62.55 微应变上界。仅适用于该网格、
指定恒加速度与滤波模型。

```sh
python -m benchmarks.base_rectangle --limit 62.6e-6
python -m benchmarks.base_drift --emit 3 --offset-s .001 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_rate_range
```

| Question / 问题 | Reproduce / 复算 |
|---|---|
| Does the timing model include modal error? / 计时模型包括模态误差吗？ | [Analytic modes and sampled histories · 解析模态与采样历程](docs/base_drift.md) |
| Do both meshes agree at 20 nrad? / 两种网格在 20 nrad 处判断一致吗？ | [Live cooling and path stresses · 散热反馈及路径应力](docs/fixture_transfer.md#coupled-refinement--反馈下联合加密) · `python -m benchmarks.fixture_coupled` and `--method P1` |
| Where does the warm branch turn? / 暖支在哪里折返？ | [Capacity and step duration · 热容与步长](docs/shoe_turn.md) · `python -m benchmarks.shoe_turn --divisions 1 2 3` |
| How far apart can the two meter windows start? / 双表窗口起点相差多少会漏检？ | [Feasible skew · 可漏检时差](docs/tank_law.md#minimum-feasible-skew--最小可漏检时差) · `python -m benchmarks.tank_skew_limit --indices 0` |
| Does weighting change reflected phase? / 面权重会改变反射相位吗？ | [Save a gauge exchange · 保存跨仓记录](docs/photonics.md#save-the-exchange--保存跨仓输入输出) · [Coherent average · 相干平均](docs/photonics.md#coherent-face-average--面上相干平均) |

## Check the same reading under different assumptions / 同一读数的假设核对

Install the checkout and set `OPENBLAS_NUM_THREADS=1`. In this synthetic
example, a common clock with four independent rate intervals allows
readings on both sides of 12 microstrain. Inspect the two actual clock
schedules in `witnesses`. The reported interval covers the sampled
interpolants. Compare the [analytic modal calculation](docs/base_drift.md)
for a separate check on the same mesh.

安装当前检出，设 `OPENBLAS_NUM_THREADS=1`。合成例中，共钟四段速率可分别
变化，12 微应变两侧都有可行读数。查看 witnesses 中的两套具体时钟。
区间覆盖插值历程，另见同网格的[解析模态对照](docs/base_drift.md)。

```sh
python -m benchmarks.base_piecewise --emit --delay-s .006 --cuts-s .02 .03 .05 | os-physics --analysis base_gauges - --fields pairs/diagonal/sampled/shared_segment_range
python -m benchmarks.base_piecewise --delay-s .006 --cuts-s .02 .03 .05 --limit 12e-6
```

| Question / 问题 | Reproduce / 复算 |
|---|---|
| Do the diagonal and integration rule matter equally? / 剖分方向与积分深度影响一样大吗？ | [Tilt and stress variance · 倾角与应力方差](docs/fixture_transfer.md#reverse-only-the-mechanical-diagonal--仅反向力学剖分) |
| Are the two warm solutions distinguishable? / 两个暖解还能分辨吗？ | [Near the turn · 折返附近](docs/shoe_turn.md) · `python -m benchmarks.shoe_split_turn --divisions 2` |
| How slowly must a meter trigger to hide a pulse? / 触发间隔多长才会漏检？ | [Meter periods · 双表周期](docs/tank_law.md) · `python -m benchmarks.tank_cadence` |
| Does a reflected phase remain defined? / 反射相位仍可确定吗？ | [Field uncertainty · 复场误差](docs/photonics.md#phase-uncertainty--相位不确定度) |

## Can two intervals share the same slope? / 两段能共用一个斜率吗？

A synthetic thermometer reads 319 K at 0, 1 and 2 s. Each slope lies
between −8 and +8 K/s. Separate cubic interpolants could exceed 320 K
for 1.41422 s in total, but they would need opposite slopes at 1 s.
With a single slope there, the maximum falls below 0.759 s. Inspect
the [actual knot values and duration bounds](docs/reproduce.md#one-rate-at-each-knot--相邻插值段共享斜率).

合成温度计在 0、1、2 秒读数均为 319 K，斜率范围 ±8 K/s。两段各自
最大化超温时长会要求中点取相反斜率。保持同一斜率时，超过 320 K
的总时长上界从 1.41422 秒降至 0.759 秒以内。只适用于给定插值与误差
假设。安装当前检出后运行，也可查看双路测温的重叠时长。

```sh
os-physics --analysis thermal_slopes studies/thermal_slopes.json --fields independent,maximum
os-physics --analysis temperature_duration studies/temperature_duration.json --fields channels,union
```

| Synthetic check / 合成对照 | Guide and command / 指南与命令 |
|---|---|
| Reverse a mechanical diagonal at fixed temperature / 固定温场反向剖分 | [Local stress · 局部应力](docs/fixture_transfer.md) · `python -m benchmarks.fixture_diagonals` |
| Switch baths after equal step durations / 同步长延续后换浴 | [Hot intervals · 超温区间](docs/shoe_turn.md) · `python -m benchmarks.shoe_absolute --divisions 1 --cycles 3 --hold-s .025` |
| Couple integration width and period / 联动窗宽与周期 | [Meter resets · 仪表校零](docs/tank_law.md) · `python -m benchmarks.tank_width` |
| Reverse a damped support's acceleration / 有阻尼支承加速度反向 | [Sampled errors · 采样误差](docs/base_drift.md) · `python -m benchmarks.base_joint --steps 32 --slope-m-s3 -20 --mass-per-s 4 --stiffness-s .001` |
| Separate common and local field errors / 区别共同与局部场误差 | [Gaussian integral with a recorded exchange · 归档与高斯积分](docs/photonics.md#shared-gain-and-local-deviations--共同增益与局部扰动) |

## What moves a reading across a limit? / 哪一步改变了判定？

With fixed mass damping and 324 tetrahedra, sampling a synthetic
support at −1, 0 and +1 ms suggests that the filtered 6.5 ms reading
minus the 14.5 ms reading stays below 48.5 µrad. A shared shift near
−0.55026 ms gives 48.63115 µrad. The maximum is for the
[continuous interpolant](docs/base_drift.md#continuous-common-trigger-shift--连续共用触发偏移).
It still changes with the mesh.

固定质量比例阻尼，在 324 个四面体上取 6.5 毫秒与 14.5 毫秒的滤波读数之差。
共同偏移 −1、0、+1 毫秒的结果都低于示例门槛 48.5 微弧度，
约 −0.55026 毫秒时达 48.63115 微弧度。仅对合成插值历程成立，
网格改变仍会影响峰值。

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.base_continuous --divisions 3
python -m benchmarks.fixture_sampling --plane 1 --layers 1 --thermal-layers 2 --recouple
os-physics --analysis thermal_slopes studies/thermal_zones.json --fields maximum
```

| Question / 问题 | Evidence / 复核依据 |
|---|---|
| Does cooling change the tilt again? / 恢复散热后倾角又变多少？ | [Freeze, resample and restart · 冻结、重采样和重启](docs/fixture_transfer.md#restart-pressure-cooling--恢复压力散热) |
| Did a remeshed pad lose heat input? / 网格重建遗漏多少加热功率？ | [Footprint overlap · 面域覆盖](docs/mesh.md#compare-the-actual-footprint--复核实际面域) |
| Can two thermometers share a drift? / 共用斜率误差影响多大？ | [Zone groups · 测区分组](docs/reproduce.md#separate-thermometer-groups--独立温度计分组) |
| Can a change hide between clock settings? / 连续周期下是否漏检？ | [Period intervals · 周期分格](docs/tank_law.md#subdivide-period-ranges--连续周期分格) |
| Do switched-bath solvers agree? / 换浴积分结果一致吗？ | [Time integration · 时间积分](docs/shoe_turn.md#compare-time-integrators--换浴时间积分对照) |
| How much can quadrature change the phase? / 积分误差怎样影响相位？ | [Fixed-field bound · 固定场截断界](docs/photonics.md#gauss-truncation-at-fixed-fields--固定场上的高斯积分截断) |

[Archive the installed analyses · 归档安装版分析](docs/reproduce.md#archive-all-installed-analyses--归档全部安装版分析)

## Can remeshing trigger an alarm? / 重新剖分会触发报警吗？

```sh
python benchmarks/import_loads.py --steps 1 | os-physics --analysis import_loads - --fields controls/mount/within,continuous/consistent/observation
```

The synthetic pad has opposite heating and cooling on one face. Its exact
mean is 300 K. A coarse mesh predicts 145 ms above 300.03 K. Inspect the
[registered loads, thermal capacity and mirror check](docs/mesh.md#panel-alarms--面域超温)
before interpreting the alarm.

合成垫块同一面一半受热、一半冷却，解析均温恒为 300 K。粗网格却报出
约 145 ms 超过 300.03 K。可复核[面载荷、热容及镜像剖分](docs/mesh.md#panel-alarms--面域超温)。

## Does the load arrive when free expansion predicts? / 自由热胀能预测受力时刻吗？

Install this checkout and run the synthetic comparisons from its root.
A 0.5 N corner force acts on a bar heated at 1 K/s. The stop samples
share the same elastic body. Inspect matched and unmatched events,
then compare the impulse against the fixed-branch calculation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_coupled --emit | os-physics - --fields stop_crossings/readout/intervals/0/event_comparisons,stop_crossings/readout/coupled_gauss_N_s
python -m benchmarks.stop_paths --layers 1 2
python -m benchmarks.stop_footprint --axial 2 --shape 1 1 --corner 0 1 --emit 4.375 | os-physics - --fields stop_resultants/0/normal_force_N
```

In the first command sample 10 enters about 9.77 ms later than its
detached prediction. Compare corner [1,1] and one layer in the second
command. The third changes the load to a distributed traction and
returns a force in N at one instant. Mesh and event coverage remain
open. See [coupled contact events](docs/parts.md#coupled-contact-events--耦合接触事件).

安装当前检出，从根目录运行。合成杆按 1 K/s 升温，角点受力 0.5 N。
限位采样点通过同一弹性体相互影响。首条命令的第 10 点比自由热胀
预测晚约 9.77 ms 进入。查看未配对事件，再与第二条命令的单层
[1,1] 角点冲量比较。第三条改为分布面力，只求指定时刻的反力（牛）。
网格和事件覆盖仍待检查。

| Question / 问题 | Reproduction guide / 复算说明 |
|---|---|
| Can one detector explain three changes? / 同一探头能解释三次变化吗？ | [Shared area response · 共用面响应](docs/base_drift.md#one-density-for-every-gate--供所有窗共用的面响应) · `os-physics --analysis base_history studies/base_density_fit.json --fields relative_probes/side/candidates/0/sweep/density_fit` |
| Do asynchronous gauges share clock errors? / 异步测量共用哪些误差？ | [Shared ticks · 共用时钟计数](docs/correlate.md#shared-clock-ticks--共用时钟计数) |
| Does a withheld reading separate two heating patterns? / 留出观测能区分加热分布吗？ | [Pulse margins · 留出补测](docs/mesh.md#held-out-pulse-margins--留出补测的温度余量) |
| Can trigger jitter reverse a comparison? / 触发抖动能使比较换号吗？ | [Joint refinement · 联合加密](docs/fixture_transfer.md#joint-front-and-grid-changes--活动前沿与两场联合加密) |
| Does restarting restore force balance? / 重启能恢复力平衡吗？ | [Mechanical history · 力学历史](docs/surface_contact.md#restart-after-compression--往返后重平衡) |
| What changes when the filter is refined? / 细化滤波会改变什么？ | [Lag discretization · 滞后离散](docs/base_drift.md#isolating-the-lag-step--分离滞后离散效应) |
| Do asymmetric starts select the same state? / 非对称初场是否选中同一状态？ | [Photothermal feedback · 光热反馈](docs/feedback_solid.md#shared-asymmetric-thermal-starts--共用非对称温度初场) |

## Can the heat solver change whether a stop engages? / 热求解会改变接触判定吗？

From the installed checkout run the following synthetic comparisons.
The same two-cell bar and distributed traction are used for all three
heat histories in the first command. Inspect cases → fem, backward and
continuous → detached_maxima for the largest free projection and its time.
With a 440 nm gap, only the thermal finite elements predict contact.
The other two methods sample axial series at the same nodes. All three
interpolate nodal temperatures between saves. The second command shows
the active samples and the intervals that still have uncertain signs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_ramp --steps 8
python -m benchmarks.stop_gradient --gap-nm 440 --steps 8
```

安装后从仓库运行。首条命令固定两格合成杆与分布面力，查看三种热历程
的 detached_maxima。间隙 440 nm 时，只有热有限元预测接触。另两种
方法在同节点采样轴向级数。三者均在保存点之间线性插温。第二条命令
列出受力样点与符号未决的区间。见[独立温场](docs/parts.md#same-ramp-independent-temperatures--同步升温的独立温场)。

| Question / 问题 | Reproduction guide / 复算说明 |
|---|---|
| How much noise does fitting drift amplify? / 拟合漂移放大多少噪声？ | [Short records · 短窗](docs/correlate.md#local-linear-baselines--各通道线性基线) |
| How much does a different heat grid change a reading? / 热网格改变多少读数？ | [Fixed gains · 固定增益](docs/mesh.md) |
| Is a clock effect stable under damping? / 阻尼会改变时钟影响吗？ | [Joint controls · 联合控制](docs/fixture_transfer.md) |
| Is the returning plate hotter? / 平板回程更热吗？ | [Moving footprint · 移动热面](docs/surface_contact.md) |
| Can a repeated mode be cut safely? / 截重根的读数可靠吗？ | [Beam exposures · 梁曝光](docs/base_drift.md) |
| Can final values hide an interaction? / 末值会掩盖交互作用吗？ | [Common times · 共同采样](docs/feedback_solid.md#shared-times-on-the-illuminated-face--受光面共同时刻) |

## Does a fixed detector see the same rise? / 同一体积探头的温升一致吗？

```sh
os-physics examples/cube_probe.json --fields grid_probes/sensor
```

The same synthetic 1 nW source gives 4.658 mK by cell averaging and
4.129362 ± 0.000063 mK by an independent series. See [grid probes](docs/thermal.md#fixed-volume-thermometers--固定体积测温)
and [fixed Photonics input](docs/photonics.md#fixed-detector-and-a-lower-bound-on-the-peak--固定探头与峰值下界).
同一合成 1 nW 体热源，分格平均与独立级数相差约 0.529 mK。
半径仅表示级数截断误差。上例可离线复算。

[Measured rod temperatures and three held-out thermocouples · 公开实测杆温与三路留出](docs/fin_holdout.md)

[Finite fin histories and initial modes · 有限杆温度历程与初态模态](docs/fin.md)

[Type T thermocouple voltage and compensation · T 型热电偶电压与补偿](docs/fin_holdout.md#type-t-junction-pair--t-型热电偶双接点)

## When will the warm end touch? / 热端何时接触？

```sh
os-physics examples/axial_stop.json --fields touch_s,history/4/compression_N
```

A synthetic 20 mm rod starts 2 µm from a compliant stop. With 64 cells
the end touches at 3.81368 s and carries 186.97 N at 6 s. Check
[the axial assumptions and independent references](docs/axial_stop.md)
before using the load. 合成杆长 20 毫米，初始间隙 2 微米。64 格时约
3.81368 秒接触，6 秒承压 186.97 牛。见[轴向假设与独立对照](docs/axial_stop.md)。

[Check a thermometer refresh period · 复核测温刷新周期](docs/fin_holdout.md#installed-period-check--安装版周期检查)
`os-physics examples/refresh_period.json --fields exact_sup_s,schedules`

[Recheck two force readings with one gain and zero · 两个测区共用标定](docs/mesh.md#can-one-meter-explain-both-sections--两个测区能共用一套标定吗)
`python -m benchmarks.layer_meter --emit 91.5 | os-physics - --fields mechanics/section_meter`

## Read a pulse on a warm mount / 热预紧装配的脉冲读出

```sh
os-physics --run-example workflow/pulse_monitor --fields steps/mount/fields/vibration/equilibrium_time_s,steps/detector/fields/exposures
os-physics --run-example analysis/remesh --fields within,observations
```

The synthetic pulse workflow [tracks heating rays](docs/surface_contact.md)
on moving pads and updates absorption with local temperature. It freezes
the 3 s equilibrium for a mechanical pulse. With import_contact observations
and a transient, vibration/observations returns preload plus incremental
displacement in the translating base frame. Its clock starts at zero.
The separate [passive spot](docs/pad_planes.md) and its ray origins move
with the base. The 20 µs common gate gives about 5.53 µrad on the first
axis. Opening the near gate for the first half and the far gate for the
second gives 11.19 µrad. These are interpolated signals on a coarse time
grid. See [mesh audit](docs/mesh.md) and [VTK and JSON replay](docs/export.md).

合成流程对移动受光面重求光线交点，按局部温度更新吸收。
在 3 s 热预紧平衡态冻结温场，机械脉冲另从零计时。
import_contact 同时给观测面与瞬态时，vibration/observations 已包含
预紧位移和相对平移基座的增量。独立被动测量光束随基座运动。
20 µs 同窗首轴约 5.53 µrad，近面取前半、远面取后半时约 11.19 µrad。
两面同窗各漏 20 nJ，远面收集 30 nC。限粗时间网格的信号插值。

## Direct feet or solid posts / 直装还是接杆

```sh
os-physics --run-example workflow/post_mount --fields steps/compare/fields/rows/0/values,steps/compare/fields/rows/1/values
```

Only the two meshes change. The reference uses two 10 mm cubes, the second
extends both downwards by 20 mm with integral square posts. Each foot is
held at 300 K on the same distributed spring law. The same scanning heat
input, tie, opposing ±(100,10,−5) N pulses and two gates give 114.92 and
46.20 µrad worst gated errors. Both exceed the synthetic 16 µrad limit.
Posts triple the mass and raise the sampled stress peak from 1.002 to
1.036 MPa. Each tagged face reports area_mean_K on its undeformed area.
These coarse P1 results freeze the 3 s thermal state for the pulse. No
extra joint resistance, bolt threads or initial-stress stiffness is modeled.

仅换两体网格。基准为两个 10 mm 方块，接杆方案向下各整体延伸 20 mm。
两底面同用 300 K 恒温与相同分布弹簧定律。扫描热源、拉杆、相向的三轴
脉冲及两曝光窗保持一致。最差窗误差从 114.92 降到 46.20 微弧度，均超出
合成限值 16 微弧度。质量增至三倍，采样峰值应力从 1.002 增至 1.036 MPa。
area_mean_K 按参考面面积平均。粗 P1 网格，脉冲冻结 3 s 温场，不含额外
接头热阻、真实螺纹与初应力几何刚度。

## When does the bench reading settle? / 台架读数何时稳定？

```sh
os-physics --run-example workflow/bench_cycle --fields steps/compare/fields/rows/0/values,steps/compare/fields/rows/1/values
os-physics --example workflow/bench_cycle > bench.json
```

Run the exported inputs/design alone with workflow.solve(**design) for full
fields. The two planes sample a fixed passive spot in the stationary mount
frame. A 1 s seating step precedes 0.1 W on the hot mount for 300 s and
300 s off. Compare signed axis histories and absolute readings separately
from drift. ray_monitor criteria.phases names inclusive sampled intervals
(start_s, end_s), each with a reference_s on the same clock. elapsed_s
starts at phase entry and ends at the first sample within limit_rad that
stays inside through the phase end for at least dwell_s. A miss breaks
the run. Null means unresolved or missing reference. No interpolation.
The warm reference is the last heated sample, not an equilibrium estimate.
Cooling targets the seated reading.

import_contact accepts gravity_m_s2 in assembly axes, thermal iteration
relaxation and baths with face, temperature_K and conductance_W_m2K.
A consistent triangle Robin matrix integrates heat to each reservoir.
Positive bath_out_W leaves the solid, included in rejected_J. Synthetic
10 mm feet and integral 20 mm posts use a distributed spring and a finite
thermal resistance at the bench. At 1 µrad and 40 s dwell, sampled warm
and cool times are both 20 s direct and 80 s on posts. Reducing conductance
from 2000 to 250 W/(m² K) gives 200 and 120 s respectively. The post face
is still 0.46 K above ambient after that insulated cycle. Separate pairs
halve stiffness, increase tie shortening 1 µm or turn gravity sideways.
Coarse P1 and time sampling, no fastener heat capacity or measured inputs.

导出后可将 inputs/design 单独交给 workflow.solve(**design) 获取完整场。
固定台架光斑，重力按装配轴。先就位 1 秒，热侧 0.1 W 加热 300 秒，
再冷却 300 秒。两轴有符号曲线、绝对读数和相对漂移分别给出。
criteria.phases 按采样起止时刻与参考时刻分段。预热参考停热前末样，
不代表热平衡，冷却参考就位读数。进入 1 微弧度内至段末保持至少
40 秒，漏检打断，未判定或缺参考返回空值，不插值。底脚三角形按一致
矩阵传热，bath_out_W 向外为正并计入 rejected_J。合成直装和整体接杆
冷热两段分别均需 20、80 秒，底脚热导从 2000 降至 250 W/(m² K)
后变为 200、120 秒，此时接杆方案光学面末温仍高 0.46 K。另对比地基
刚度减半、拉杆多缩短 1 微米及横向重力。限粗剖分和采样，不含紧固件热容或实测。

### Separate equilibrium targets / 独立平衡目标

Run `python -m os_physics.bench --emit > study.json`, edit the synthetic
inputs, then `python -m os_physics.bench - < study.json > result.json`.
In Python use `bench.solve(**bench.example())` from os_physics. Warm and
cool targets solve the switch and last loads separately without storage,
each from zero friction history. These static branches need not match a
path-dependent asymptote. Set missing_s for unavailable readings. Both
the largest nodal temperature error and the two-axis reading norm must
stay within the chosen limits through the sampled tail for dwell_s.
Each extension repeats the last load, rebuilding the operators but
advancing only the next interval from the accepted contact and heat state.
The optional pulse uses the same history, retained in memory. Inspect
attempts, phases and mount for stop reasons, gaps and complete fields.

独立求解加热末载荷与冷却末载荷的稳态，均从零摩擦历史起算，有滞回时
未必是瞬态极限。默认合成低热导接杆在 601 s 角差仅 0.28 微弧度，但最大
节点温差 0.469 K。每次延长 60 秒，重建算子，从已收敛的接触与热状态
续算一步。历史保存在内存，触发脉冲时直接复用。至 1081 s 才确认满足
0.05 K、1 微弧度和至少 40 秒采样保持。missing_s 或漏光中断保持。
未达标且耗尽 max_extensions 时保留未决。只判断采样值。

### Separate post seats / 分体接杆

```python
from os_physics import posts, bench
rows = posts.compare(dict(nominal={}, shift=dict(offset_m=.001,
    stiffness_N_m3=2e11, conductance_W_m2K=750, shortening_m=6e-6)))
print([(key, row["phases"]["cool"]["elapsed_s"]) for key, row in rows.items()])
full = bench.solve(**posts.example(.001))
```

import_contact joints join named a/b faces by bilateral isotropic springs
and heat conduction on the common area. Declare overlap_m2 for partial
coverage. Inspect structure/joints for overlap, force on a, strain energy
and heat from a to b. No separation. Bonds participate in modal, harmonic and transient dynamics.
Tie capacity_J_K splits equally between bearings, lumped by triangle
area, without a separate core temperature or added mechanical inertia.

合成四体，两个 20 mm 接杆向 +y 偏心 1 mm 时每座覆盖 90 mm²。
独立接头在重合面上用双向等刚度弹簧和有限热导，不开离，可接模态、谐响应与瞬态振动。
拉杆热容 0.4 J/K 各半按面积分配给端面节点，无独立芯温或惯量。
成组同步更改偏心、刚度、热导和缩短量，热末最大温差由 0.063 增至
0.098 K，均未达标。两案冷却均从停热后 360 秒起满足采样保持。

```python
from os_physics import posts, import_contact
a = posts.example(.001)["assembly"]
a["vibration"] = dict(stage=9, count=5, transient=dict(
    times_s=[0., 2e-6, 4e-6], mass_per_s=200,
    heat=dict(friction_heat_to_faces=[.3]),
    base_m_s2=[[0,0,0], [0,0,100], [0,0,0]]))
v = import_contact.solve(**a)["vibration"]
print(v["frequency_Hz"], v["transient"][-1]["joints"])
```

Pulse rows report total joint force and energy including preload. Heat flow
uses frozen stage temperatures unless pulse heat is enabled. The synthetic
first frequency is 847.19 Hz. Test the upper instrument's heat balance
separately from post cooling in tests/test_seat_pulse.py.

脉冲行的接头力和弹性能含预载。未启用脉冲热反馈时，热流沿用预热步温度。
此合成偏心例首频为 847.19 Hz。测试单独核对上部仪器的储热和流向接杆的热量。

### Trigger a pulse after cooling / 冷却达标后触发脉冲

```sh
os-physics --run-example analysis/recovery_pulse --fields end_s,extensions,trigger/status,trigger/detector/samples/2/reading_rad
os-physics --run-example workflow/swept_pulse --fields steps/mount/fields/vibration/pulse_heat
```

Use `--example analysis/recovery_pulse` with `--analysis bench` to change
the assembly or trigger. The synthetic eccentric seats need two extensions.
The first qualified end at 721 s supplies the mechanical preload and live
heat state. Pulse readings start at local time zero in the translating
base frame using the same passive spot. With max_extensions zero the
trigger is withheld, leaving cooling observations available. This is a
simulation only. The second example independently exercises blade motion,
a thermal strap, opening slip, damping heat and updated initial stress.

导出第一例后用 bench 分析复算。偏心接杆展期两次，721 秒确认恢复，
按末步预紧和温场模拟脉冲，光斑相对平移基座固定，局部时间从零起算。
设 max_extensions 为零则不触发，保留冷却读数。第二例独立联用扫边、
导热带、开离滑动功、阻尼生热和初应力更新。仅合成模拟。

### Does the mount return after each cycle? / 每轮都能复位吗？

```sh
os-physics --run-example analysis/thermal_cycles --fields repetition
```

Set bench cycles above one to seat once and repeat all later stages on
one clock. Only the final recovery can extend or trigger a pulse. phases
describes that last cycle including extensions. repetition checks each
nominal cooling deadline against the same static target before extensions.
unconfirmed_fraction counts cycles without confirmed recovery, including
missing readings. This is a frequency on one path. Compare paired with
total before using the largest observed norm between matching phases.
The signed change of each friction anchor includes opening resets. It
can reveal accumulating offsets but cannot establish plastic strain.

合成例就位一次，重复三轮加热减预紧、冷却恢复预紧。每轮输入 30 J，
滑功约 6.76、6.41、6.39 nJ（不计就位）。后两轮相对上一轮同相位的
最大节点温差分别为 0.469 和 0.017 K，最大读数差仍有 8.40 和 3.21 微弧度。
三次原定冷却期限均未确认恢复。缺测也计入未确认，需核对配对数。
这是同一路径的频次，不能推断总体失效概率。摩擦锚点的有符号变化包含
开离重置，只作棘变线索。仅最后一轮可展期和触发，原期限记录保留。

### Guided seats with clearance / 带间隙的导向接座

```sh
os-physics --run-example analysis/lift_off --fields mount/result/history/1/resultants/1/force_N,mount/result/history/10/resultants/1/closed_m2
```

Use posts.lift_off() to change the uniform clearance gap_m, offset_m,
guide_N_m3, upward force lift_N per pad or friction law. Each upper pad
has a separate isotropic elastic guide to ground. The post seat carries
compression and Coulomb friction only. The thermal path retains the
specified background conductance even when open. The synthetic 0.1 µm
gap changes the contact law at coincident reference surfaces, leaving
the mesh and detector geometry unchanged. Inspect resultants 1 and 2.

合成接座在参考重合面设 0.1 微米法向间隙，几何及探测器不移动。
上垫各有独立对地各向同性弹簧导向。加热时每垫向上施加 0.5 N，
两座脱开，导向承载，保留背景热导。303 秒撤力后两座采样闭合面积
约 17.86 和 17.12 平方毫米。限小位移、固定配对与准静态载荷。

### Bolt core temperature / 螺栓芯温

```python
from os_physics import posts, bench
job = posts.example(.001)
job["assembly"]["ties"][0]["core_initial_K"] = 310.
r = bench.solve(**job)
print(r["mount"]["result"]["history"][0]["structure"]["ties"][0])
```

Set core_initial_K with positive capacity_J_K and conductance_W_K to
place all tie heat capacity at one internal temperature. Each half has
twice the declared end-to-end conductance. Core expansion uses the whole
length at core temperature. heat_a_to_b_W is the average of a_to_core_W
and core_to_b_W. Their difference charges the core. The synthetic first
second ends at 308.429 K. Compare against 308.333 K with both bearings
held at 300 K under the same backward Euler step. No mechanical mass.
Use field_store for restart. Remesh continuation carries core_K separately
from the body ledgers. Pulse heat and bench recovery include the core.

指定芯温初值后，整根热容集中于芯部，各半段热导为端到端值的两倍。
全长按芯温热胀。两端热流平均值为贯通项，差值为芯部储热率。
合成首秒末芯温 308.429 K，同步长两端定温 300 K 时为 308.333 K。
无机械惯量。用 field_store 续算，跨网格延续时芯温独立于各体搬移。
脉冲热反馈与台架判稳均计入芯温。不指定时仍沿用端面分摊热容。

### Paired deadline risk / 配对超期风险

```sh
os-physics --run-example workflow/bench_risk --fields steps/risk/fields/comparison/effects
```

For each full path, failed_fraction allows missing angles to satisfy
the sampled dwell rule. unconfirmed_fraction treats them as interruptions.
Both retain all computed temperatures and observed deviations. Set a
zero limit on each fraction to bound the probability of any missed
deadline under the supplied joint draws. The two cycles of a draw share
the same contact history. A numerical failure stops the comparison.

合成两轮台架，两底脚热导同时取 250 或 2000 W/(m² K)，权重各为 25% 和
75%。保持 40 秒且满足 0.05 K 和 1 微弧度的采样判据。至少一次超期的条件
概率，整体接杆为 100%，直装为 25%。缺测角分别按可能达标和打断保持处理，
保留温度与已观测角差约束。未把两个周期当成独立抽样，未计模型或离散误差。

### Is the same phase repeatable? / 同相位曝光能否重复？

```python
from os_physics import posts, bench
job = posts.periodic()
result = bench.solve(**job)
print(result["periodic"]["first_confirmed_cycle"], result["repetition"]["failed_fraction"])
```

Set phase_check.windows_s relative to seating and repeat each common gate
every cycle. Integrate linearly interpolated currents and first moments.
Require consecutive adjacent pairs within limit_rad (two-axis norm in
every gate) and limit_K (all sampled nodes and bolt cores). Each current
gate must detect and meet max_far_loss_J. Missing interpolation endpoints
break confirmation but remain possible unless another check fails. Use
observed_rad for available readings, reading_rad for the simulated signal.
deadline_failed and deadline_unconfirmed bound failure at the final nominal
cycle, even after earlier success. Static recovery and pulse triggering
are independent. signed_run counts consecutive changes per axis above
drift_floor_rad with the same sign, resetting on missing or small changes.

合成开离台架芯温从 310 K 起算，冷热阶段各取最后 60 秒同窗积分。
每窗远端漏光 0.06 J，收集 0.09 C。各窗角差不超过 0.1 微弧度，
全周期采样温差不超过 0.05 K，漏光不超过 0.065 J，连续两对符合才确认。
第五轮首次确认，但热窗第二轴仍连续四次同向变化超过 1 nrad。
这只能提示可观测累积漂移，不能证明塑性棘变或无限期收敛。
缺测插值端点中断确认，保留模拟值与可能达标的上界。静态恢复和触发判据独立。

### How much gap conduction is enough? / 间隙导热够用吗？

```sh
os-physics --run-example workflow/periodic_risk --fields steps/risk/fields/comparison/effects
```

Export the workflow to inspect three joint draws of normal clearance,
lift on both pads throughout heating, baseline calibration and outer ray
power. Require two matching pairs by cycle four. Raising background
conductance from 50 to 200 W/(m² K) cuts synthetic failure probability
from 1 to 0.2. The remaining draw loses 66 mJ against a 65 mJ limit.
All paths still fail the separate static recovery test each cycle.
Use posts.periodic_risk() to edit the ensemble directly.

三组联合抽样同时改变双接座法向间隙、全加热段提升力、基线标定和边缘光功率。
要求到第四轮末连续两对符合。背景热导从 50 增至 200 W/(m² K)，合成超期
概率由 100% 降至 20%。剩下一组远面漏光 66 mJ，超过 65 mJ 限值。
所有路径每轮仍未达到独立静态恢复目标。权重为假设，未计网格误差。

### Bolt inertia / 螺栓惯量

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_supports")
job["ties"][0]["mass_kg"] = .006
job["vibration"]["transient"]["heat"]["damping_fraction"] = .7
v = import_contact.solve(**job)["vibration"]
print(v["mass_kg"], sum(r["heat"]["tie_damping_J"] for r in v["transient"][1:]))
```

Optional tie mass_kg defaults to zero. Lump half on each bearing by area,
including slack stages. Gravity, modal, harmonic and transient solves use
the same nodal masses. Returned mass damping heat includes tie_damping_J
at the bearing nodes. No internal bending modes or independent spin.

可选质量默认零，两端各半按面积集中于节点，松弛时仍随端部运动。
重力、模态、谐响应和瞬态共用同一分配。质量阻尼回热已含端面螺栓项，
不另加到芯部。未解析杆件内部弯曲振型与独立自转。

### Does tightening order matter? / 拧紧顺序会改变读数吗？

```python
from os_physics import posts, bench
for first in ("hot", "cold"):
    r = bench.solve(**posts.sequenced(first))
    print(first, r["samples"][2]["reading_rad"], r["periodic"]["first_confirmed_cycle"])
```

Set seating_steps to consume a one-time prefix of assembly stages. In
this synthetic case two 1 g seat ties start slack. Tighten one per second
to 1 µm imposed shortening. Both designs have identical stages from 3 s
onward. Friction and thermal history persist. Only the later 600 s load
cycle repeats. The order changes the first axis by about 0.77 µrad at
3 s. Shortening controls extension directly, without a torque model.

seating_steps 指一次性装配步数，默认一步。合成例前三步先就位再逐根紧固，
两根接座拉杆各 1 g，从松弛到指定缩短 1 微米，未模拟扭矩。第三秒起载荷相同，
但首轴读数相差约 0.77 微弧度。保留热和摩擦历史，从第三秒后才重复冷热循环。

### Shank clearance / 螺杆径向间隙

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_supports")
job["ties"][0]["radial"] = dict(clearance_m=4e-7, stiffness_N_m=1e6)
job["vibration"]["transient"]["event_step_s"] = 1e-7
v = import_contact.solve(**job)["vibration"]
print([e for e in v["events"] if e["kind"] == "radial"])
```

The shank follows the area-lumped least-squares infinitesimal rotation
at bearing a. Project b's relative motion normal to the original axis.
Beyond clearance the frictionless spring reacts at b, transmitting the
opposite force and balancing couple to a even if axially slack. The
nested radial force and energy are separate from axial entries. The
harmonic tangent freezes the branch, radial_risk flags possible changes.
Pulse events split the cubic displacement path at extrema of squared
offset. Check sensitivity to step size and bearing discretization.

杆随 a 端小转动，按三角面积分摊至节点拟合。取 b 端相对杆端的横向位移，
越隙后无摩擦弹簧作用于 b，反力与平衡力偶回传 a，轴向松弛时仍可承载。
径向力和储能单列，谐响应冻结分支。合成脉冲取 0.4 微米径向间隙，
约 1.513 微秒接触、14.157 微秒脱离、16.180 微秒再接触。按三次插值
轨迹的径向距离平方极值分段，需另查时间步和端面离散误差。

## Standalone bracket and heat spreader / 独立支架和散热板

```sh
os-physics --run-example bracket --fields result/cartesian,summary
os-physics --run-example spreader --fields summary,result/anchors/chip/mean_temperature_K
os-physics --example spreader > my-spreader.json
```

In the component model, size_m and shape give horizontal x,y dimensions
and subdivisions. Stack named layers from z=0 upwards. For a single arm
add a leg extending towards negative x and downwards, with size_m and
shape ordered by depth and drop. The rectangular heel fills the corner.
Ports use [parts](docs/parts.md) anchors on each exposed block face.
Optional fractions give lower and upper corners in the remaining axes
in xyz order. Align them with the mesh. Use window_m for fixed spatial
bounds. Call component.build on the inputs without kind to edit the
resolved parts model. Remove thermal for a purely mechanical solve.

The synthetic 5 N offset payload and gravity give a 5.350 N reaction.
The spreader uses a surface source over the central ninth of the cap,
with convection and radiation over the whole top including the source.
At 30 s the sampled peak reaches 305.305 K. Of 120 J applied, 12.196 J
remains at 120 s. Perfect bonds, linear elasticity and reference areas.
Compare mesh and step sizes before using cell stresses near clamps or
corners. The reported maxima use cell stresses, excluding subcell peaks.

component 按 x,y 尺寸及分格数从 z=0 向上叠层。单层臂可加向负 x
伸出并向下的支腿，按伸出量、下垂长度指定尺寸和分格，直角处填实。
ports 绑定外露面，fractions 用其余两轴按 xyz 顺序的左下、右上比例，
须对齐网格。固定位置用 window_m。可编辑输出 model 再用 parts 复算，
去掉 thermal 即纯力学。合成偏载 5 N 加自重，支反力约 5.350 N。
双层散热板中心九分之一区域施加热流，上表面含热源区均对流和辐射，
温变热导与热容下第 30 秒采样峰温 305.305 K，120 秒时仍储热 12.196 J。
完全粘结、线弹性、参考面积。夹持和尖角处需查网格与步长，单元应力
最大值不包含单元内部未分辨的峰值。

### Perforated laminates / 开孔叠层

`os-physics --run-example perforated --fields summary,result/anchors/chip`
models a synthetic 0.5 mm, 5 MPa thermal pad between metal and ceramic.
Use holes in component (all horizontal layers) or on individual parts
blocks. Each opening has two ordered fractional xy corners, e.g.
`[[0.25,0.25],[0.75,0.75]]`. Align with interior grid lines and leave
solid space between holes. Opposing bond triangles must match. Unloaded hole walls
are traction-free and insulated. Surface totals redistribute over remaining
triangles. Inspect area_m2 after edits. The net 1200 mm² under 4 W yields
302.0222 K at the top by series resistance. Pad faces are perfectly bonded,
with compliance and thermal resistance from the finite solid layer.
Use separate contact models for slip, opening or pressure dependence.

合成金属和陶瓷板间夹 0.5 mm、5 MPa 柔性导热垫。component 的 holes
贯穿全部水平层，也可在 parts 各块分别设置。每孔按 xy 比例给出两角，
对齐内部网格线，孔间留实料，粘结面三角形须匹配。默认孔壁绝热自由。
总力和总功率按剩余面分配，改动后核对 area_m2。净面积 1200 mm²，
4 W 下按串联热阻得顶面 302.0222 K。柔顺性和热阻来自实体夹层，
两侧完全粘结，开离、滑移或压力相关行为须另用接触模型。

### Warm-up design comparisons / 预热方案对比

Run `os-physics --run-example analysis/spreader_design` or
`os-physics --run-example analysis/bracket_design`. Use
`examples.load("analysis/bracket_design")["base"]` with `solve` for full fields.
In component.settling, specify start_s, dwell_s and limit_K and/or limit_m.
Compare every mesh vertex on port (default all vertices) to the initial
state or to a separate steady_thermal solve on the same geometry and loads.
Edit both thermal inputs for a change in cooling. The displacement limit
uses Euclidean distance in the fixture frame and saves all structural snapshots.
summary/settling/elapsed_s measures time from start_s to the first sample
within all limits through the final sample with at least dwell_s remaining.
Null means outside at the end or short_dwell. No between-sample guarantee.

Both synthetic examples use 0.2 K, 0.2 µm and 30 s dwell. Raising heat
transfer from 500 to 1500 W/(m² K) reduces sampled warm-up from 150 to
40 s on the 4 W plate. The 1 W bracket tip takes 550 and 400 s at 3000
and 6000 W/(m² K). These coarse linear meshes and constant materials
illustrate the method. Check spatial and time refinement for a decision.

上述两条命令比较散热板和支架，单组完整场取 base 后调用 solve。
settling 中用 start_s、dwell_s 和温度或位移限值。对 port 各顶点
（默认全部）与初态或同几何载荷下独立 steady_thermal 稳态比较，
改冷却时同步改两套输入。位移取夹具坐标系中差向量的模，会保留
全部结构快照。elapsed_s 从起点计至首次满足全部限值并保持到末点
且持续时间达标的采样点。末点超差或保持不足返回空值，不保证点间。
合成算例按 0.2 K、0.2 µm 和 30 秒判定，增强冷却后，4 W 板从
150 秒降至 40 秒，1 W 支架从 550 秒降至 400 秒。粗线性网格和
常物性用于演示，决策前须查时间和空间离散误差。

## Loaded circular lens / 圆镜片夹紧

[Heating and unilateral stops / 热源和单边限位](docs/lens.md)

```sh
os-physics --run-example lens_clamp --fields fields/foundation_force_N,surfaces/front/sag_rms_m
```

Specify signed curvatures towards +z for back and front, with vertices at
0 and thickness_m. The mesh uses radial bands, sectors starting at +x
towards +y and axial layers. seat_bands counts outer radial bands beyond
clear_radius_m. Use a nonnegative force in N **per sector** (scalar
repeats) acting towards −z there. The full rear annulus uses bilateral
normal and tangential springs. Adjust forces when changing sector count.
Each clear polygon fits its own rigid pose using reference area. Rebuild
points as (samples_m + residual_m) @ rotation.T + translation_m.
sag_m projects the local residual on outward facet normals. Check
sampling, geometry and mesh convergence separately from this static
small-strain result. No separation, friction or refraction.

后、前顶点位于 0 和 thickness_m，曲率向 +z 为正。依次指定径向、
周向和厚度分格，外侧 seat_bands 圈为夹持区，内界为 clear_radius_m。
从 +x 朝 +y 排列，每扇区沿 −z 施力，标量逐区重复，加密时需重分总力。
背面整圈双向弹簧，无开离摩擦。合成三处各 1 N 加自重，支承合力
3.06025 N。前后通光多边形分别按面积拟合刚体运动，局部残差沿外法向
投影，前表面 RMS 约 2.47 nm。小应变静力，无折射计算，需另查采样、
曲面离散和网格误差。

### Stress birefringence / 应力双折射

```sh
os-physics --run-example lens_clamp --fields stress_optic/probes/0/crossed_fraction
```

Optional stress_optic propagates x,y Jones amplitudes from back to front
on straight +z lines through the reference mesh. Each segment lists
[σxx−σyy, 2σxy] at both ends in Pa. Its norm times coefficient_per_Pa
gives the signed principal index splitting. Multiply local retarders in
travel order with positive phase for larger index, dropping common phase.
real and imag give the transmission matrix. crossed_fraction is the
intensity through a y analyzer for unit x input. Refine subdivisions
for rotating axes in quadratic elements. Exclude internal facet traces,
out-of-aperture points and stresses beyond the supplied range.

按参考网格沿 +z 直线从后向前积分，轴向不折射，限常系数各向同性弹性
与热膨胀。每段两端应力差与两倍剪应力组成的向量模乘材料系数得主折射率差。
按传播顺序乘 Jones 矩阵，较大折射率对应正相位，去掉共同相位。
合成首点 x 入射、y 检偏强度比约 1.762e−9。二次元内主轴可转动，
用 subdivisions 加密中点积分。沿内面重合、超出口径或有效应力范围均报错。

### Continue to phase confirmation / 续算至同相位确认

```python
from os_physics import bench, posts
job = posts.periodic()
job.update(cycles=3, max_extra_cycles=4)
print(bench.solve(**job)["continuation"])
```

With a phase_check and a positive max_extra_cycles, keep the nominal
deadline flags, then append complete periods until the **current** pair
run qualifies or the budget ends. The synthetic example adds two cycles
and stops at 3001 s. Retain the seating, contact history and bolt core
state in memory. Thermal and mechanical solves resume only at the next
step. Exposure summaries are recomputed. Static cooling extensions and
any pulse trigger follow separately. For paired deadline comparisons
use nominal_deadline, since final path lengths can differ.

设置 phase_check 和额外周期上限，保留原期限结果，再从已接受状态逐轮
续算。合成例原三轮未达标，追加两轮，3001 秒确认。判断当前连续配对，
预算用尽仍未确认则返回 unresolved。内存保留就位、接触和芯温状态，
只推进新步，重算曝光汇总。静态冷却展期与脉冲判据另计。配对比较时
末轮可能不同，原期限风险用 continuation/nominal_deadline。

### Channel wall loads / 孔壁载荷

`os-physics --run-example channel_wall --fields result/anchors/wall,result/cartesian,summary`

In component ports or parts anchors set hole_index (zero-based in holes)
and face by the solid's outward normal into the channel. Thus x+ selects
the low-x wall. Use aligned component fractions relative to the wall in
the other two axes, or global window_m. Check bounds_m after edits.
The synthetic 20 mm² strip receives 4 W and 50 kPa, giving a 1 N reaction
along +x and sampled peak 313.57 K. A unilateral stop on that wall can
represent a rigid guide. Thermal loading stays independent of clearance.
Layer bonds remain perfect.

component 端口或 parts 锚点按 holes 顺序从零指定 hole_index，face
沿实体指向孔内的外法向，x+ 选 x 较小侧。另两轴按 xyz 顺序给孔壁自身
的 fractions 或全局 window_m，须对齐网格。改孔后检查 bounds_m。
合成条带 20 mm²、4 W、50 kPa，支反力 x 分量 1 N，峰温约 313.57 K。
在 wall 增加 stop，normal 为 [1,0,0]、stiffness_N_m3 为 1e12、
gap_m 为 1e-8 时脱开，反向拉力下承压约 0.752 N。热源独立于开离，
层间仍完全粘结。

### Sliding thermal pad / 可滑移实体导热垫

`os-physics --run-example analysis/layer_contact --fields summary`

Use layer_contact.build(**job) on an exported analysis to edit the resolved
surface_contact case. Define layers and holes as for component. Supply
one interface law per adjacent pair from bottom to top. Each top layer
acts on its lower neighbor across the remaining area. Use [layer, face]
for fixtures, heaters, loads and fixed-face moves. Restrain rigid motion
even when detached. Temperatures start by layer, conductivity and volumetric
capacity by material. heat_down_W is positive toward
the base. The two contact resistances are additional to pad conduction.
The pressure term disappears at separation. For transient friction heat
give the shares deposited on upper faces. The rest goes to lower faces.

合成开孔板采用独立实体层，界面按从下到上排序。每面热导为背景乘面积
加压力斜率乘法向载荷，另计垫体热阻。夹持、加热、载荷和规定平移按
[层名, 面名]，脱离后仍需约束刚体运动。按层给初温，按材料给导热率与
体积热容。摩擦热份额给上层，其余给下层。上盖压下 3 微米，横移
10 微米，再提至 8 微米，最后保持横移压回。下侧垫面另设弹性导向。
上界面向下热流从滑动步 0.6785 W 降至开离步 0.03755 W，再贴合时
1.3797 W。限小位移、固定材料配对、准静态力学和端点摩擦功。

### Move clear of the entire seat / 整面移出与复位

```python
from os_physics import examples, layer_contact
job = examples.load("analysis/layer_contact")
job.pop("friction_heat_to_faces")
for law in job["interfaces"]:
    law["mu"] = 0.
job.update(holes=[], shape=[2,2], allow_detach=True,
           travel_m=[{}, {"cap":[.05,0]}, {"pad":[.05,0]}, {}])
print([s["overlap_m2"] for s in layer_contact.solve(**job)["summary"]])
```

Set allow_detach to accept zero overlap during prescribed absolute xy travel.
Keep independent mechanical restraint and transient storage or a heat sink
on each free body. With zero overlap, even background conduction vanishes,
mean_relative_m is null and the seat keeps its index. Thermal state follows
material nodes. The endpoint model excludes heating during the move.

指定各层相对原位的绝对平移，未列层回原位。合成例第二步上座完全移出，
第三步两座均无交叠，末步各恢复 1600 mm²。无交叠时背景热导、力及热流
均为零，保留座号，平均相对位移为空。各体独立约束并保留储热或散热路径。
温度随材料节点延续，端点模型不解析移动途中发热。

### Carry friction through travel / 滑行时延续摩擦

```python
from os_physics import examples, contact_chart, layer_contact
chart = contact_chart.solve(**dict(examples.load("analysis/chart_pair"), snapshot_step=-1))
job = examples.load("analysis/layer_contact")
job.update(holes=[], size_m=[.01,.01], shape=[2,2], carry_friction=True,
           travel_m=[{}, {"cap":[.001,0]}, {"pad":[.05,0]}, {}], allow_detach=True,
           initial_charts=[None, dict(snapshot=chart["snapshot"], pair="seat")])
for r in layer_contact.solve(**job)["summary"]:
    print(r["friction_history"][1], r["seats"][1]["slip_work_J"])
```

Optional initial_charts imports friction only. Identify the selected partner's
material chart coordinates and axes with upper-face xy at zero travel. Supply
bulk temperatures independently. The synthetic example reuses a history
across different solids. Prior work (26.067 µJ) stays in the seat ledger.
Only new work heats the layers. Each step looks up the previous upper material
location in the three median regions per overlap triangle, subtracts relative
travel from the closed anchor, then solves both solids. Newly covered or
formerly open locations start relaxed at the previous displacement on the
current traces. Initial unseeded travel locates the body without doing work.
Avoid also prescribing travel as elastic displacement. Check carried_m2,
sample resolution and step size. This bounded representation preserves the
cumulative work ledger, not local traction moments between meshes. Transpose
loads balance force and moment on each new geometry.

可选初始图仅导入摩擦。将指定配对的材料坐标、切向轴与零行程上体 xy 对齐，
另给体温。此例在不同实体间复用合成历史。累计功保留在座账，仅本步新增功回热。
每步按上体材料点查前次交叠三角的三个中线控制区，闭合锚点扣除相对行程后
重求平衡。新增或原开离位置按前次位移在新配对上松弛。初始未给历史时只定位，
勿将行程重复计入弹性位移。逐步压缩避免递归细分，需查采样覆盖和步长。
当前配对两侧力与力矩平衡，跨网格不保证局部牵引矩守恒。

### Cross a seat between saves / 步内穿越接座

```python
from os_physics import examples, layer_contact
j = examples.load("analysis/layer_contact")
j.update(holes=[], shape=[1,1], carry_friction=True, allow_detach=True,
         footprints={"cap": dict(shape=[2,1])}, stages=[{}, {}],
         travel_m=[{"cap":[x,0]} for x in (-.08,.08)], travel_substeps=2)
j["thermal"]["times_s"] = [0,1,5]
j["fixtures"] = [dict(face=[n,z], fixed_axes=[0,1,2])
                 for n in ("cap","base","pad") for z in ("z+","z-")]
j["interfaces"][1]["preload_Pa"] = 1e5
r = layer_contact.solve(**j)
print(sum(r["stages"][-1]["material_work_J"]["upper"]))
```

After initial seating, travel_substeps (integer ≥2) divides each interval
between changes of relative edge order, including hole edges. Travel and
prescribed displacements interpolate linearly. Loads, heating and coolant
settings hold the destination values. Each returned stage advances storage
and friction. Inspect input_stage (zero based) and stage_fraction. With
carry_friction, material_work_J gives two copies of accumulated new work
on the global node numbering, scattered by the upper and lower traces.
Exclude chart seed work. Do not add the copies. Thermal shares apply separately.

合成例两端均无交叠，2 至 4 秒间穿越。初次定位后按外缘和孔边相遇时刻分段，
段内再等分，行程和规定位移线性变化，力、加热及流体输入取目标步值。
每个子步都推进储热和摩擦。上下材料面各按形函数独立累计新增功，使用全局节点号，
不含导入旧功，两份勿相加。两次各 800 mm² 在 20 kPa 下滑动 20 mm，
各扣除 0.2 µm 弹性伸长，合计 0.6399936 J。仅为离散步核对。
新覆盖点先松弛，脱开步不补算，需加密检查，不定位受力开闭的精确时刻。
New coverage starts relaxed and departing points drop out. Refine for
work and thermal histories. Force-driven events remain sampled.

### Transfer shear between overlap meshes / 交叠网格间传递剪力

Set `project_shear=True` with `carry_friction=True` in the crossing
example. From the second solve onward, reconstruct affine shear in
each old triangle. Integrate it against new triangle shapes on their
intersection in upper material coordinates. Use the projected shear
divided by tangential stiffness as elastic extension at the previous
displacement on the new traces. Apply travel only to samples selected
by the previous closed median regions. Inspect friction_history at
each seat. projection reports retained force and xy first moments
about the previous global origin, and transfer errors before applying
travel and solving equilibrium. Check collapsed triangle counts.
Projection can overshoot the friction cone. Return mapping may then
produce slip. No guarantee of local energy conservation.

上例可加 project_shear=True。从第二次求解起，按上体材料坐标裁剪旧新
三角形，分片线性剪力对新形函数积分，按切向刚度换算弹性伸长。
行程仍仅施于旧闭合中线区覆盖的样点。projection 给出保留区合力、相对
前步全局原点的 xy 一阶矩和投影误差，另计秩亏跳过的三角形数。
守恒只指施加行程及重求平衡前，不保证局部能量，投影超出摩擦锥可致滑移。
tests/test_travel_path.py 的 40 mm 方座连续两次右移 10 mm，第二次保留
800 mm²，剪力 −16 N，新增滑功 0.16 J。

### Turning edge events / 转动边缘时刻

With yaw_rad and travel_substeps set, add yaw_scans=32 to the crossing
example to bracket vertex crossings of the other layer's outer and hole
edges on each input interval. Both layers may translate and rotate.
The scan finds changes of sign in the partner frame, then refines the
time before subdividing. Increase scans for rapid turns or brief contact.
A tangency or a pair of crossings in one scan cell can be missed.
Slip still uses chords and mechanical opening is sampled.

旋转行程和子步同时启用时，另设 yaw_scans 给每个输入区间的扫描份数。
双向检查顶点在对方随动坐标系内穿越外边与孔边的时刻，细化变号根后再分步。
相切及同格两次穿越可能漏检，快转须检查扫描密度。滑移仍为弦长，受力开闭
另查子步。test_rotating_clock 核对同心 32 mm 方片在 40 mm 方座上转过
90° 时的两个解析边缘时刻。

### Compare designs over several load cases / 多工况方案筛选

```sh
os-physics --run-example analysis/bracket_frontier --fields frontier,designs/3mm/cases/heavy
os-physics --example analysis/bracket_frontier > trade.json
os-physics --analysis frontier trade.json --fields designs/4mm/worst
```

Call study.frontier or project.run(job,"frontier"). Use named designs and
scenarios with disjoint edits to existing paths. Each pair solves a fresh
copy of base, optionally with a named analysis. Metric paths begin with
inputs/ or fields/. Declare unit labels in the solver's units. Bounds
min and max are inclusive in every scenario. A min goal compares maxima,
a max goal compares minima. Each objective retains its own worst scenario
(first tie). Only complete feasible rows enter the Pareto comparison.
Identical objectives retain both designs. Solver errors and nulls mark
incomplete rows. A known violation still counts even with missing cases.
No probability weights, tolerance bands or automatic unit conversions.

合成支架分别承受 5 N、1 W 与 10 N、2 W 两组工况。按示例臂部单元
等效应力上限 3 MPa，3 mm 方案重载约 3.986 MPa，超限。4、5、6 mm
方案均保留，最坏峰温依次约 317.24、315.37、314.14 K。厚度与温度
各取最坏工况后同时最小化。仅粗网格离散比较，限值须自定。设计和工况
修改路径不可重叠。逐工况列出超限、缺测和错误，缺结果者不进入前沿。
单位置于原求解器量纲，未换算。完整场可按对应两组修改另行复算。

Set `"select":["4mm","heavy"]` in trade.json to run only that pair.
Use `os-physics --analysis frontier trade.json --fields inputs,fields/summary`
or omit --fields for every field. In Python, pass the same study with
select to project.record and replay, e.g. using the reading
`fields/summary/peak_final_K`. Solver exceptions propagate for inspection.
给 select 后仅算指定组合，返回修改后输入与完整场，错误直接报告。
复算路径可选温度或应力，源文件与基准方案不变。

### Which designs survive mesh and material changes? / 换网格与物性后仍能通过吗？

```python
from os_physics import examples, study
job = examples.load("analysis/bracket_frontier")
job["designs"] = {"4mm":job["designs"]["4mm"]}
job["meshes"] = {"original":{}, "fine":{"shape":[8,4],"layers/0/count":4,"leg/shape":[4,10]}}
job["ranges"] = {"thermal/conductivity_W_mK/alloy":[130,170,3]}
row = study.frontier(**job)["designs"]["4mm"]
print(row["status"], row["mesh_disagreement"], row["cases"]["heavy"])
full = study.frontier(**job, select=row["observed_worst"]["peak"]["select"])
```

Use disjoint edits. Each range gives low, high and a count including
both endpoints. Samples cross every mesh with the full Cartesian product.
Select by design, scenario, mesh (default base) and zero-based indices
in sorted range path order. A design fails when all meshes violate at
one common parameter point and load. A partial violation or missing
reading alone leaves it unresolved. Only complete designs passing every
sample enter worst-case ranking. The observed extrema exclude missing
values. No bounds between samples or claim of mesh convergence.

合成例按路径排序取区间等距样本的零基序号，端点计入总数。修改路径互斥。
重载下热导率 150 W/(m K) 时，两网格应力 2.964 和 3.760 MPa 分居
3 MPa 两侧，单此点未决。130 时两者均超限，故整案超限，仍保留分歧。
缺测不进前沿，观察到的极值可按 select 复算。离散抽样不保证区间内部
或网格收敛，夹角应力需另查。

### Resume a large study / 分批续算

```python
from os_physics import frontier_store
spec = dict(job, source="synthetic", revision="local-1")  # previous example
path = "trade.sqlite"  # new file
state = frontier_store.advance(path, budget=2, **spec)
page = frontier_store.page(path, limit=2)
state = frontier_store.advance(path, resume=True, **spec)
more = frontier_store.page(path, start=page["next"])
result = frontier_store.report(path)
```

One writer. Keep the ordered JSON input and solver revision unchanged.
One SQLite transaction per sample, including solver failures. Resume at
the first uncommitted index. Use page for indexed reads with local
checksums. Only report reads and verifies all summaries in memory
and ranks a complete run. Recompute fields from each row's select.
The caller supplies provenance and controls software versions.

单写者，新文件按项提交读数与错误。续算须保持 JSON 输入顺序、来源和
版本标记一致，由调用者保证实际软件环境。预算仅计本次新增项。
按 next 读取后续页，仅读取时核对所选记录。完整排名需读入并校验
全部摘要，未完成时拒绝排名。完整场用 select 重算。

### Change acceptance limits after a run / 批算后再改限值

```python
from copy import deepcopy
metrics = deepcopy(job["metrics"])
metrics["stress"]["max"] = 3.5e6
review = frontier_store.screen(path, metrics=metrics)
arm = review["designs"]["4mm"]
print(arm["counts"], arm["witnesses"])
full = frontier_store.recover(path, arm["observed_worst"]["peak"]["index"], revision="local-1")
```

screen reads a complete journal with one ordered cursor per mesh.
It keeps design summaries and first witnesses in memory, including the
indices of all peers at the first disagreement. Counts refer to scenario
and parameter combinations. Incomplete and violating groups may overlap.
Retain at least one objective. Only existing metric names with unchanged
paths and units can be reused. Removing a metric drops its constraints and
missing readings. page still shows the original limits' violations.
recover reruns only one indexed input, returning its saved summary
alongside the new fields. Exceptions propagate. Revision is caller supplied.

按网格同步读取同一工况和参数点，内存仅保留方案摘要和首个见证组等信息。
缺测与超限可同时记数。可改目标和限值，保留至少一个目标，指标名、路径与
单位沿用原记录。删指标也删除对应约束和缺测判据。原始分页结果不变。
用索引和原版本标记单独恢复输入并重算全场，返回原摘要供核对，错误直接报告。

### Run a journal from the installed CLI / 安装版命令行批算

```sh
os-physics --example analysis/bracket_frontier > bracket.json
python -m os_physics.frontier_store start bracket.sqlite bracket.json --source synthetic --revision local-1 --budget 2
python -m os_physics.frontier_store resume bracket.sqlite --revision local-1
python -m os_physics.frontier_store page bracket.sqlite --start 2 --limit 2
python -m os_physics.frontier_store screen bracket.sqlite --fields frontier
python -m os_physics.frontier_store recover bracket.sqlite 3 --revision local-1 --fields fields/summary/peak_final_K
```

Use new paths. Edit the exported job before start to add meshes and
ranges. The index above is for the unedited example. Inspect page after
edits. Pass only a metrics object with screen --metrics FILE. Resume
uses the archived study and validates the supplied revision. Use trusted
local files and the same software environment for recovery.
用新路径。开始前可编辑网格与区间，此处索引仅适用于原例。编辑后先分页查索引。
重筛可用 --metrics 单给指标对象。续算读取库内输入并核对版本标记，
使用可信本地文件，保持求解环境一致。

### Does a change help at the same operating point? / 同工况下改善吗？

```sh
python -m os_physics.frontier_store paired bracket.sqlite 4mm --fields designs/5mm/peak
```

Call frontier_store.paired(path, reference) on a complete study. Pair each
candidate with the reference at identical scenario, mesh and range indices.
Positive gain means lower for a min goal or higher for a max goal. Extremes
include both readings and [reference, candidate] indices. Reversal means
both signs were observed. Missing pairs count separately. These raw comparisons
include infeasible designs and use exact ties. Check screen before choosing.
Counts carry no probability model.

按同一工况、网格和区间序号配对，正值表示改善。极值给两读数及基准、候选索引。
反转须两种符号均已出现，缺测单列。比较包含超限方案，仅完全相等计平手。
选型另查 screen。合成热网络将热导 3 加至 6 W/K，同时浴温升高 0.5 K。
功率从 1 到 6 W 时降温收益由 −1/3 变为 +1/2 K，解析式为 P/6 − 0.5。

### Keep measured properties together / 保持同批物性关联

```python
from os_physics import study, examples
job = dict(base=examples.load("thermal"), designs={"first":{}}, scenarios={"on":{}},
           metrics={"T":dict(unit="K",goal="min",path="fields/temperature_K/0")},
           ranges={"power_W/0":[1,6,6]},
           groups=dict(lot=dict(cold={"fixed_K/2":300,"links/0/2":3},
                                hot={"fixed_K/2":310,"links/0/2":6}),
                       sink=dict(a={"links/1/2":1},b={})))
print(study.frontier(**job)["designs"]["first"]["worst"])
```

Each group picks one named set of simultaneous edits. Cross independent
groups, ranges and meshes. Use disjoint paths. Omitted edits retain the
base value. Append labels in sorted group name order after range indices
in select. Journal commands accept the same groups. No probabilities.

合成热网络每批同时改变浴温和热导，再交叉散热端与六个功率点，共 24 项。
路径互斥，空编辑沿用原值。选择向量在区间序号后按组名排序追加各组选项名。
最坏 317 K 对应 ["first","on","base",5,"hot","a"]。批算同用，不赋概率。

New journals record Python implementation and version, OS family, machine
architecture and NumPy, SciPy and mpmath versions. Check page.environment.
Resume and recover reject changes to these values. Older files retain null
environment and caller-managed version checks. Keep revision tied to source
and track optional libraries and BLAS separately. Recovery requires exact
equality of the original metric summary, including missing readings and
violations. Other fields may differ. Use a new study to compare changed runs.

新库记录 Python 实现与版本、系统类型、架构和三项数值库版本，续算与恢复
拒绝这些项变化。旧库环境为空，仍由调用者管理。源码版本、可选库、BLAS
另行记录。恢复严格比对原摘要含缺测与超限，未记录的场量无一致性保证。
结果变化时另开新库对照。

### Split work across processes / 多进程分片

```sh
os-physics --example analysis/bracket_frontier > input.json
python -m os_physics.frontier_store start left.db input.json --source synthetic --revision demo --shard 0 3
python -m os_physics.frontier_store start right.db input.json --source synthetic --revision demo --shard 3 8
python -m os_physics.frontier_store merge combined.db right.db left.db
python -m os_physics.frontier_store screen combined.db --fields frontier
```

Run the two starts independently with identical ordered inputs and runtime.
Use half-open global intervals. Python uses advance(..., shard=[start,end])
and merge(path, parts). Resume budgets and page cursors are local to each
file. Row indices remain global. Finish all writers before merging. Merge
checks each record and coverage without solving and publishes via a hard
link to a new path on a local filesystem. Recover and rank on combined.db.

两条 start 可并行，各自单写。按全局序号左闭右开分片。预算和分页游标在
分片内计数，记录保留全局序号。输入顺序和环境须一致。全部写完后再归并，
检查覆盖和记录校验和，无需重算。本地文件系统须支持硬链接，目标须为新路径。
合并后再恢复全场、筛选或配对。

### Review an unfinished budget / 预算耗尽前复核

Use `python -m os_physics.frontier_store screen bracket.sqlite --provisional`
before resuming an ordinary journal. Only finished feasible designs enter
provisional_frontier. possible_challengers retains unresolved designs
unless a finished frontier member strictly dominates their observed worst
vector. Future samples cannot improve that vector with prior readings fixed.
This is a conservative list, including unseen designs and missing results.
pending_samples counts unrun cases. pending_violations counts groups with
observed breaches still awaiting mesh peers. No solver runs or automatic cuts.

普通库可在续算前用 screen(provisional=True)。仅已完成可行方案进入暂定前沿。
在已有结果保持不变时，追加样本只能维持或恶化各最坏目标。若暂定前沿已有
方案严格支配该向量，则列出支配者。其余未决方案含未算、缺测均保守列为
可能挑战者。待算样本与已见超限仍待其他网格的组数分列，不自动删减任务。

### Compare displacement on separate clocks / 异步温度与位移

```python
from os_physics.holdout import thermal_motion
t = dict(times_s=[-1,1,3], offset_s=1, values_K=[300,302,304], datum_K=300)
a = dict(source="synthetic", temperatures={"wall":t}, motion_m=[[0,0],[1,-2e-6]])
b = dict(a, motion_m=[[2,-3e-6],[4,-8e-6],[6,None]])
print(thermal_motion({"train":a},{"test":b},max_gap_s=2))
```

Give motion pairs [seconds, metres] relative to an independently declared
datum in a consistent frame. Add offset_s to thermometer times to reach
the motion clock. Interpolate only within adjacent finite samples spanning
at most max_gap_s. Null means missing. Fit signed displacement per kelvin,
zero intercept, equal training run weights. Check singular values and
unpaired rows. Compare held-out RMSE with zero motion on identical pairs.
source_seen tests literal labels only. This conditional regression needs
observed temperatures and cannot establish causal or blind validation.

合成例按同一坐标系和独立零位给位移，温度计时刻加 offset_s 转到位移钟。
限相邻有效点间短间隔插值，空值缺测。各训练轮等权拟合无截距有符号热位移
系数。检查奇异值与未配对记录。同源留出两点误差均方根约 0.707 微米，
另报相同配对的零位移基线。来源仅按标签核对。依赖已测温度，不能称盲测。

Candidate data / 候选数据，尚未验证
[M. Weihrauch, thermal loading of thin plates, Mendeley Data v1 (2024)](https://doi.org/10.17632/mpgzfwr7fk.1)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
The catalogue describes 2 s thermography and 4 s rigid-motion-removed
Z displacement. Heat Cycling Data.zip has publisher SHA256
`dc4a6789d2e59357efa478fb8da715b670a62fc9d80c2d65861580c14a5a9a25`.
Archive access returned HTTP 403 here. No data included or scored.
核对原始时标、空间配准、量纲与刚体扣除方式后才能按试件留出。当前未获取
压缩包，以上校验值来自目录，未作实测验证。

### Follow pressure and heat on moving material / 跟踪材料点受压和传热

In the crossing example above add `j["residence_sites_m"]={"cap":[[.025,.02]]}`
before solving. Inspect `r["residence"]["cap"][0]["dose"]`. Geometric
visits split the clock. Within visits, use the right endpoint pressure
and downward conductive flux from the median region containing the upper
material site, including background transfer when open. Sum only mapped
intervals. Check unmapped_s, sample indices and step sensitivity. Positive
pressure defines pressed time. Conductive flux excludes friction and does not
locate pressure transitions within a step.

材料点在上体未放置坐标系给出。几何覆盖分段后取步末所在三角中线区的压力
和向下导热通量。正压力才累计受压时长，开离时背景传热另计入总量。未映射
时长单列，摩擦生热不计入导热。未定位步内压力变化，须查子步和转动扫描。
test_site_dose 将上盖定在 301 K，垫面 300 K，覆盖 1 秒。100 kPa 下为
2020 J/m²，撤预压后受压时长为零，仍有 20 J/m²。

### Share a budget across designs / 跨设计分配预算

```sh
python -m os_physics.frontier_store start rounds.db input.json --source synthetic --revision demo --interleave --budget 4
python -m os_physics.frontier_store reuse next.db rounds.db left.db --retry
python -m os_physics.frontier_store screen next.db --provisional
python -m os_physics.frontier_store resume next.db --revision demo
```

Use input.json and left.db from the split example. With advance(interleave=True)
visit each design at the same load and parameter point before advancing.
Page by arrival. Use each row's global index for recovery. reuse(path, parts,
retry=True) copies committed summaries to a new interleaved file, including
from unfinished shards. Equal duplicates count once. Conflicts abort publication.
Retry leaves errors and null readings out of the copy for subsequent resume.
Keep originals for comparison. Use identical ordered jobs, provenance and
recorded environments. Legacy files without environments can still resume
separately. Use one writer per file and finish writes before copying.

沿用分片示例的输入和左分片。交错库按同一工况与参数轮流计算各设计，
按写入顺序分页，恢复用行内全局序号。reuse 将已提交摘要复制到新交错库，
可含未完成分片。相同项去重，冲突拒绝发布。--retry 跳过出错或缺测记录，
续算时重试，原库保留对照。输入顺序、来源、版本和记录环境须相同，
未记录环境的旧库另行续算。各文件单写，复制前结束写入。

Use `recover next.db 3 --revision demo --cache` with the same module
(or recover(..., cache=True)) to store selected full fields after a verified
recompute. A cache_hit reads that snapshot without solving. Check field_runtime
for build and thread requests at recomputation. Omit --cache to recompute.
Keep single-writer access. Reuse transfers summaries only.

指定 --cache 时首次核对重算摘要后在本库保存全场，命中时直接读取，
field_runtime 记录重算时的线性代数库与线程请求。省略该选项总是重算。
仅限单写，reuse 不复制全场缓存。

With carry_friction, inspect dose.samples for contact state, assembly-axis
shear, anchor and incremental slip at the selected median region. Sum
slip_work_J_m2 separately from conduction. upper_friction_J_m2 and
lower_friction_J_m2 count only enabled heat deposition. Exclude seed work
and separate departure quadrature. This is a sampled local history. Use
seat totals for global energy balance.

启用摩擦延续后，材料点按步末中线区记录状态、装配轴剪力、锚点、滑距和
滑功密度。上下分热仅计已启用回热部分。排除历史种子功和单独离场积分，
整体守恒另查接座总账。test_site_sliding 合成穿越首次映射松弛后滑行
27.5 mm，扣除弹性伸长 0.2 µm，20 kPa 下累计 549.996 J/m²。

### Hold out whole specimens / 按试件整组留出

```sh
os-physics --run-example analysis/specimen_motion --fields rmse_m,zero_rmse_m,folds/a
os-physics --example analysis/specimen_motion > cycles.json
os-physics --analysis specimen_motion cycles.json --fields folds
```

Give each thermal_motion run a specimen ID stable across cycles and sources.
Declare the common frame, signed axis and external datum. The caller performs
registration. Fit with equal weight per usable training run. Hold out all
runs of each specimen together. Pool paired readings within that specimen,
then average mean square errors equally across specimens before taking the
root. A wholly unpaired specimen makes the overall scores null. Inspect
excluded_runs, source_seen and all missing or unmatched observations.
Every fold needs identifiable training data. Predictions use observed
temperatures. Labels alone cannot establish experimental independence.

合成三件四轮，分别留出各件全部周期，按可用训练轮等权拟合。先在各件内
汇总配对平方误差，再按件等权取均方根，热位移与零位移基线分别为
1.721、3.416 µm。整件无配对则总分为空，训练缺测轮另列。各折需可辨识。
由调用者配准坐标系、测轴正向和外部基准，跨来源保持试件编号一致。
仍依赖观测温度，来源与试件标签本身不能证明独立实测。

### Integrate to the seat edge / 积分到接座边缘

In the crossing example set `j.update(residence_sites_m={"cap":[[0.,.02]]}, site_memory={})`.
Read `r["residence"]["cap"][0]["memory"]["visits"]`. Each accepted chord
uses P1 displacement jumps at both ends, including an exit with zero
remaining overlap. Shear components follow lower material axes. The first
placement starts unloaded. Use unseeded carry_friction. Reentry resets
by default. With `site_memory={"rate_per_s":0.5}`, decay the previous exit
shear by exp(−rate × time away), then clip it to the entry friction disk.
Relaxation and clipping losses are separate from sliding work. This local
replay does not feed equilibrium or heat. Never add it to dose or seat
totals. Refine the motion clock for yaw, pressure changes and changing
partners. The displacement jump samples the current partner at each end.

穿越例边缘点随上体移动，取两侧实体一次位移场，按下体材料轴积分至离场，
即使末端已无交叠面积。合成例全程 40 mm 扣弹性伸长 0.2 µm 得 799.996 J/m²。
需无初始图的摩擦延续。重入默认松弛，给非负速率时按离场时长指数衰减，
再按入口摩擦限裁剪，零速率保留记忆。松弛、裁剪与滑功分列。仅单向重放，
不回填力热或叠加原账。两端分别取当前配对，旋转、换伴和变压须查步长。

### Register raw tracker data / 原始测量配准

`os-physics --run-example analysis/raw_motion --fields rmse_m,zero_rmse_m,converted/a/registration`

Export with `--example analysis/raw_motion`, edit and run with
`--analysis raw_motion`. In Python use metrology.register(run, direction)
before combining specimens. Provide integer ticks and [tick, common seconds]
sync pairs for each stream. Interpolate linearly without extrapolation.
Temperature in kelvin is raw × K_per_unit + offset_K. Use independent
calibration and datum records. Scale tracker xyz by m_per_unit. Fit a
proper rotation and translation per sample to ordered fixed marks in metres.
The check point stays out of the fit. Check its signed error vector and
the fit conditioning. Project target minus datum_m along the shared unit
direction. Use null for a missing sample, target or temperature reading.
Check errors do not automatically exclude observations.

原始计数按各自同步点分段线性换算到公共秒钟，禁止外推。温度由独立标定
斜率和截距换算至 K。跟踪仪每帧按固定标志点顺序做刚体配准，另留独立
检查点，不用于拟合或自动剔除。目标减外部基准后沿单位方向投影。缺帧、
缺目标或缺温度用空值。合成两件例标志拟合误差接近零，检查点 z 仍偏
1 µm，整件留出 RMSE 约 1.323 µm。仅演示配准与回归，未验证真实仪器。

### Page archived fields / 分块读取存档全场

```sh
python -m os_physics.frontier_store partition bracket.sqlite 3 result/fields/temperature_K --revision local-1 --chunk 32 --fields total
python -m os_physics.frontier_store slice bracket.sqlite 3 result/fields/temperature_K --start 30 --limit 4 --fields rows,next
```

Use the installed journal example above. partition calls recover with
caching and indexes one list relative to fields. This one-time operation
needs full memory and additional disk space. Finish the writer before
copying the journal. slice (Python slice_field) reads only intersecting
chunks plus metadata and the selected summary. It verifies those chunks
against the recorded cache digest. It neither verifies the full payload
nor requires the original runtime. Inspect field_runtime and environment
before comparing runs. Stop when next equals total.

沿用安装版命令行批算示例。按全局索引和 fields 下的路径选列表，一次分块
会读取或生成完整缓存，另占磁盘。写完后再复制。分页时仅核对所读块与
元数据、摘要及缓存摘要值，不扫描原全场。允许跨环境离线读取，不保证
异机复算一致。next 等于 total 时结束，分块单位为最外层列表项。

### Recheck in another environment / 跨环境只读复核

```sh
python -m os_physics.frontier_store recheck bracket.sqlite 3 --revision local-2 --field result/fields/temperature_K --fields summary_equal,changes,comparison/peak
```

After partition, use recheck in a second installation. Supply the current
revision. It solves the archived input afresh and preserves both summaries,
signed metric changes (new minus saved), and the largest absolute component
difference in a rectangular numeric list, compared in binary64. Omit
--field to compare summaries alone without partitioning. This assumes
unchanged physical units and index correspondence. No acceptance tolerance
or mesh registration. Original recovery and resume checks remain in force.

分块后换安装环境，给当前版本标识，只读重算。保留两份摘要、新减旧的指标差，
按双精度比较矩形数值数组，报绝对差最大位置与两值。省略 --field 仅核摘要，
无需分块。须保证单位与下标对应，不做网格配准或自动判定。原续算和恢复仍核对环境。

### Spend samples near a limit / 优先加密跨限区间

```python
from os_physics import examples, frontier_store as store
job = examples.load("analysis/bracket_frontier")
job["ranges"] = {"thermal/conductivity_W_mK/alloy":[130,170,9]}
store.advance("adaptive.db", interleave=True, budget=0, source="synthetic",
              revision="local-1", **job)
print(store.refine("adaptive.db", revision="local-1", budget=32))
print(store.screen("adaptive.db", provisional=True)["possible_challengers"])
```

Repeat refine or run `python -m os_physics.frontier_store refine adaptive.db --revision local-1 --budget 8`.
Use finite ranges in an interleaved journal. Complete partial levels
first, then endpoints. Bisect the widest interval with an observed limit
status change on any matching pair, otherwise the widest remaining interval.
Ties prefer the lower index. Missing readings cannot demonstrate a crossing.
Each chosen level scans all designs, loads, meshes and grouped properties.
Budget counts solves. Each proposal rereads committed metrics into memory.
Ordinary resume can finish the grid. No interpolation guarantee or early pass.

交错库按求解次数分配预算。先补齐已有参数点的设计、载荷、网格和
物性组，再取端点。逐指标比较同条件两端是否跨限，优先二分最宽跨限区间，
否则二分剩余最宽区间，同宽取低序号。缺测不作跨限证据。每次提议读入
已算指标，可切回普通续算补全。未算点仍未决，不保证点间或网格收敛。

For several ranges, level is a vector of indices in sorted path order.
Sample all corners first. Compare only neighbors on one axis with all
other indices fixed. Prefer crossings, then missing line endpoints, then
other gaps. Compare widths as fractions of each axis span. Ties prefer
the lexicographically first proposal. Corner cost doubles per added range.
See test_adaptive_surface in tests/test_frontier_store.py.

多区间按路径排序给出下标向量。先取所有角点，再沿单轴比较同条件相邻点。
跨限优先，再补各线端点，最后加密普通区间。宽度按各轴全长归一化，同宽按
提议下标字典序取首项。每增加一维角点数翻倍。合成热网络的 3×9 格点、
两方案两物性组共 108 项，中断后续算至完整报告与直接枚举一致。

### Restore shear on reentry / 重入剪力与磨损

For timed carry_friction with translation or yaw, set `reentry_rate_per_s=0.5`
in layer_contact.solve to restore shear on returning upper material
samples before solving equilibrium. Search past steps in reverse until
the last covered median region. An unloaded region clears memory.
Decay by exp(−rate × elapsed seconds between covered samples). This
sampled interval includes unsampled travel. No slip is imposed for that
travel. Omit the rate to reset. Requires unseeded history without trace_normal.
See [wear](docs/wear.md) for entry tracing and shear projection. Check friction_history.reentered_m2.
Relaxation energy is excluded from heating. Only incremental slip work
enters the usual heat split. Refine the time and overlap grids.

Optional `wear_m3_J={"upper":1e-12,"lower":2e-12}` scales each side's
accumulated new work into nodal removed volumes in material_wear_m3.
Use independently calibrated energy wear factors. Enable [wear_feedback](docs/wear.md)
to update the gap, pressure and thermal conductance at the next step.

定时平移或转动时沿上体材料坐标回查最近覆盖的中线区。撤压清空，重入按两次
覆盖采样间隔指数衰减剪力，再求平衡。零速率保留，省略则重置。限无种子、
关闭 trace_normal。可联用入口追踪与剪力投影。间隔包含未采样行程，期间不补滑功，不计
松弛热。test_full_reentry 中 1200 mm² 重入，重置、半衰与保留分别得
0、−12、−24 N。再次滑动仅新增功回热。两侧按各自能量磨损系数累计节点
磨损体积，系数需独立标定。启用 [wear_feedback](docs/wear.md)
可在下一步更新间隙、压力与热导。

### Check clocks and fit sensor gains / 核对时钟与温度标定

In analysis/raw_motion, replace one thermometer's K_per_unit and offset_K
with `"reference_K":[[0,300],[1,300.5],[2,301]],"check_K":[[3,301.7]]`.
Fit an affine law by ordinary least squares on the first set only.
Inspect converted/a/thermometer_fits/wall for predicted minus reference
errors and outside_ticks. Extrapolated observations stay in the study.
On a thermometer or tracker provide check_sync pairs [tick, seconds]
at separate ticks inside the sync span. Read clock_checks for interpolated
minus reference seconds. Checks do not adjust clocks or remove samples.
Use independent standards and record their origin in calibration.

合成例用前三点等权拟合，留出检查点偏差 −0.2 K，计数时刻 120 超出拟合
范围，仍参与回归。温度计可加 check_sync=[[105,0.51]]，跟踪仪可加
check_sync=[[11,0.49]]，两路插值减基准分别为 −10、+10 ms。检查脉冲
不得复用同步时刻，不自动纠偏。须另行核实标定记录来源与独立性。

### Start a high-dimensional study / 高维预算选点

Use `refine(..., strategy="star")` or `refine --strategy star` on an
interleaved journal. After completing pending peers, sample the grid
center (lower middle for even counts) and each axial extreme through it.
This costs at most 1 + 2d levels for d ranges. Bisect observed crossings
as above. Otherwise maximize distance to the nearest sampled point over
64 pseudorandom draws plus one reachable line proposal, normalized by
axis spans. The draw seed is the number of completed levels. This heuristic
can miss interactions. Save proposals and inspect pending_samples before
ranking. The default corners strategy remains available.

交错库可用 star 策略。补齐同条件项后先取中心（偶数取偏低点）及逐轴两端，
d 维至多 1+2d 个参数点。优先加密跨限区，否则从 64 次伪随机抽样和一个
可达的轴线提议中按归一化最近距离择远。以完整参数点数作种子。保存提议，
核对待算数，未排除高维交互。test_star_budget 五维热网络两方案 972 项，
第 21 次求解已加密 6 W 限值，随后补齐同条件项，最终与直接枚举一致。

[Public hydraulic rig temperature records and conditional prediction /
公开液压台架温度记录与条件预测](benchmarks/data/rig/README.md)

### Capture fields during a study / 批算时分块写场

```sh
os-physics --example analysis/bracket_frontier > input.json
echo '{"result/fields/temperature_K":32,"result/fields/structure/displacement_m":25}' > capture.json
python -m os_physics.frontier_store start trade.db input.json --capture capture.json --budget 3 --source synthetic --revision demo
python -m os_physics.frontier_store resume trade.db --revision demo
python -m os_physics.frontier_store slice trade.db 3 result/fields/temperature_K --start 30 --limit 4 --fields rows,total
```

Use a fresh path. In Python pass the mapping to advance as
capture. Paths below fields select lists and values give positive chunk
lengths. Each successful solve commits its summary and requested pages
together without recomputation or a full JSON cache. Solvers still build
one result in memory. A solver failure commits an error without pages.
An invalid selection or interrupted write leaves that sample pending.
Preserve the ordered inputs on resume. Format frontier-3 requires a
capture-aware reader. Use slice and recheck directly. Interleave and
refine also retain pages. Reuse copies summaries only.

新建数据库，capture 按 fields 下的列表路径指定每块长度。逐项同时
提交摘要和所选场块，不重算或保存整份 JSON，单次求解仍需完整结果内存。
求解失败只存错误，选错字段或写入中断则该项待算。续算沿用原设置和顺序。
新格式 frontier-3 须用支持 capture 的程序。可直接分页或复核，交错和
主动加点同样写块，reuse 仅复制摘要。合成支架 3+5 项，索引 3 共 108
个温度值，可跨块读取第 30 至 33 号。

Pass the same `--capture capture.json` to both shard starts in the split
example. Use global indices for slice even before merge. Merge checks
every requested page one chunk at a time, retains the original field
runtime, and binds checksums to the combined journal. Finish all writers
first. Different capture settings require separate studies.

分片示例两次 start 传相同的 --capture capture.json。分片内 slice 也用
全局索引。全部写完后再归并，逐块核验所选场，保留求解时环境并按合并库
重建校验和。不同分块设置不能混合归并。

### Sample near mesh disagreement / 跨网格分歧选点

Use `refine --strategy mesh` or `refine(..., strategy="mesh")` with
the star initialization. For each bound, compare observed pass and fail
on different meshes at identical design, load and grouped properties.
Bisect lines where this set of disagreements changes first (mesh_boundary),
then persistent disagreements (mesh_split), then ordinary crossings.
Otherwise use star coverage. Missing values provide no vote. This changes
sample order only. Review provisional counts and the actual mesh fields.

沿用上文双网格单个 4 mm 支架，热导率区间改为 [130,170,9]，交错库
从零预算开始，用 mesh 策略追加 20 项。合成算例依次算 150、130、170、
140、145 W/(m K)，10 个已算工况组合中 3 组共同超限，2 组分歧。
逐限值固定设计、载荷和成组物性比较各网格，缺测不投票。优先二分
分歧集合发生变化的轴线区间，其次持续分歧、普通跨限，余下同 star。
仅调整次序，无网格收敛或未算点保证。

### Stop before a weak or unaffordable proposal / 按收益与整组预算停止

Use `refine --strategy gain --min-gain 1 --whole-levels --budget 20`
with a revision and an interleaved journal. In Python pass strategy="gain",
min_gain=1 and whole_levels=True. After star initialization count bound
comparisons switching between mesh agreement and disagreement along
each sampled line interval. Require every mesh reading at both ends.
Multiply by unsampled interior levels and divide by solves per level.
Bisect the largest score, using star coverage when all scores vanish.
A score below min_gain stops before the next solve. Existing partial
levels and initialization have null gain and bypass this cutoff.
whole_levels reserves enough budget for all missing peers before starting
a level. Interruptions can still leave partial levels. See pending and needed
on early return. Use resume to enumerate the rest.

各轴线相邻已算点间按条件和限值统计网格分歧状态变化数，要求两端各网格
齐全。乘区间内待算点数，除以每点求解数，优先二分高分区间。低于阈值
则停，初始星形与已有残组补齐不受此限。整组预算不足也可提前停，返回
下一提议与所需次数。合成双网格热网预算 7 用 6 次，下一组得分 1.5，
追加后降至 0.5，阈值 1 时停于 8/18。此启发式可能漏掉未见的分歧，
不代表收敛或未算点可通过。仍可续算补齐。

### Resume with archived fields / 带场续算

Run `python -m os_physics.frontier_store reuse next.db left.db right.db --keep-capture`
or pass keep_capture=True to reuse. Inputs may overlap or be incomplete.
All must have the same capture mapping. Each retained successful row
copies its pages one chunk at a time. Duplicate metadata including field
runtime and page contents must match exactly. A conflict leaves no new
journal. Use slice immediately and resume to capture remaining rows.
Without this option only summaries transfer. Separate recover caches
and later partition calls stay in the originals.

输入分片可交叠、未完成，须指定相同场和块长。保留项逐块核验并复制，
重复项连同运行环境元数据及各块内容须完全一致，冲突则不生成新库。
可立即分页读取，续算沿用分块设置。默认仅复制摘要，后建缓存与分块不搬移。

### Limit elapsed time / 按实耗时间停止

Pass `--time-budget-s 10` to start, resume or refine, or time_budget_s=10
to advance, resume or refine. Keep the solve count budget for refine.
Each invocation starts a new monotonic clock at study setup, after CLI
input and resume header loading. The limit covers selection, evaluation
and storage. Check elapsed_s and overrun_s. Zero permits setup only.
A running solve finishes and commits, including errors. With whole_levels,
a started proposal may finish all peers. Neither overrun is bounded.
Use page or provisional screen to inspect progress before continuing.

每次调用独立计时，含方案选择、求解与写库，不含命令行读入和 resume
预读头。零秒只建库或核对。到时停止启动新项，已开算项继续提交，整组
模式会完成已启动的参数点。超时量无上界，查看 elapsed_s 与 overrun_s。
refine 同时指定次数预算。尚未完成的点可继续计算。

### Edit and replay coupled solves / 编辑与回放耦合求解

```sh
os-physics --run-example analysis/quadratic_heat --fields history/1/contact_W/0,history/1/storage_W
os-physics --run-example analysis/layer_cooling --fields return_tanks/tank/1/level_m,pump_interlock
os-physics --run-example analysis/mirror_transient --fields steps/2/cooling/network/flow_m3_s/0/0
os-physics --example analysis/mirror_transient > mirror.json
os-physics --analysis mirror_transient mirror.json --fields steps/0/absorbed_J
```

Use the name after analysis/ with project.run, record and replay or as the
analysis argument of a frontier study. The synthetic prism pair stores
1 W while 0.29919 W crosses the interface at the second step. The
[vented tank](docs/return_tanks.md) reaches 3.6 mm at 1 s. The
[optical jacket](docs/lens_cavity.md) reverses to −9.134 µL/s.
Earlier analysis archives can still replay their existing records.
The coverage report flags newly added analyses as missing.

用 analysis/ 后的名称选择分析，可编辑导出的输入、留存读数复算或用于批算。
合成双棱柱第二步储热率 1 W，界面传热 0.29919 W。通气箱首秒液位
3.6 mm，光热夹套末段反流 9.134 µL/s。旧档可回放，覆盖报告会指出缺少
新增分析。分别沿用二次元、固定取液回路及镜片直线光路的假设。

### Recheck overlapping archives / 复核交叠场分片

With the two captured bracket shards above, stop writers and run

```sh
python -m os_physics.frontier_store review left.db right.db --indices 2 3 --field result/fields/temperature_K --field result/fields/structure/displacement_m --revision current --time-budget-s 30
```

Use frontier_store.review("left.db", ["right.db"], indices=[2,3],
field=["result/fields/temperature_K"], revision="current") in Python.
Keep ordered study and source identical. Original revisions and runtimes
may differ. Each available global index gets one fresh solve. Inspect
copies by zero-based archive number, including duplicates. Summary equality
does not imply field equality. Check each peak and both versions of any
solver failure. Missing cases return unavailable. A missing requested
partition on a successful pair or a bad checksum stops review. Numeric
fields require matching units and indices. The soft clock stops between
indices, rerun pending separately. Files stay unchanged.

以上两片均须已存指定场，先结束写入。输入顺序和来源相同，版本和环境可异。
按全局序号每项只重算一次，各副本按文件顺序从零编号，逐块核对。分别查看
摘要、各场最大分量差及新旧求解失败。未存项标 unavailable，成功配对缺块或
校验失败会报错。须保持单位与下标对应。软时限在项间检查，剩余 pending
可另行复核。只读操作，不能据此推断已在另一台机器验证。

### Thermal circuits and contact studies / 热流回路与接触研究

```sh
os-physics --run-example analysis/aperture_waves --fields input_W,forward/signed_W,reverse/signed_W
os-physics --run-example analysis/thermal_loop --fields times_s,temperature_K,totals
os-physics --run-example analysis/curved_contact --fields area_m2,history/0/force_on_a_N,history/0/contact_W
os-physics --run-example analysis/wear_study --fields summary/0/seats/1/force_N
```

Use the name after analysis/ for project.run, project.record and study.frontier.
In lens_cooling.thermal_loop give a nodal thermal network with constant
power_W and optional extra_power_W per load interval. Use the load clock for
convection conductance and bath or sky temperatures. Nodes below auxiliary_offset are reserved for solids. Use
[pressure-driven cooling](docs/lens_cavity.md) with flow_times_s spanning
the same period (defaults to load times). The union clock carries
temperatures and branch inertia. Each steps entry contains a local thermal
interval and hydraulic solve. load_indices selects the original schedule
in history_K. Pump and resistance heat deposited_J is already in input_J.
Check junction residuals separately. The synthetic two-solid example
injects 3 J, reverses circulation at 0.25 s, stops heating at 0.75 s
and stops pumping at 1 s. Tank temperature at 2 s is 299.17548 K.

The [P2 saddle](docs/cylindrical_heat.md) uses opposite mesh diagonals.
The [worn stack](docs/wear.md) turns the cap 45 degrees on a refined seat.
Provide either seed (editable travelling layer_contact inputs, uses the
last stage) or stage (a saved initial_stage) plus continuation containing
worn_path options. The latter avoids rerunning the seed. Compare with

```python
from os_physics import examples, study
job = examples.load("analysis/thermal_loop")
print(study.frontier(base=job, analysis="thermal_loop",
    designs={"small":{}, "large":{"network/capacity_J_K/4":10}},
    scenarios={"nominal":{}, "warm":{"network/initial_K/4":300}},
    metrics={"wall":dict(path="fields/temperature_K/0",unit="K",goal="min")}))
```

四项均可按名称批算、保存和回放。thermal_loop 按节点给常功率及可选逐段
附加功率，对流热导、浴温及天空温度可按热载分段。流体节点序号从 auxiliary_offset 起，流体指令
默认跟随热载。两钟并集上延续温度和惯性，load_indices 指原热钟在温度
历史中的位置。各子步热账用局部时间，输入已含泵和流阻回热，混合接头
另查残差。合成双固体共输入 3 J，0.25 秒反向，0.75 秒停热，1 秒停泵，
2 秒箱温 299.17548 K。曲面例在鞍面两侧取相反对角线。
磨损例上盖转 45°。seed 给可编辑移动叠层输入，取末步续算，也可改用
stage 传已存 initial_stage，免重算原历程。continuation 给 worn_path 参数。

The synthetic periodic plane uses 1 Ω impedance. Two normal waves of
2 and 1 V/m give +125 and −31.25 fW. Use the physical medium impedance
for measured fields. Inspect reconstruction and omitted bins separately.
周期平面例取合成阻抗 1 Ω，正反两波为 2 和 1 V/m，有符号功率为
+125 和 −31.25 fW。实际场需用介质阻抗，另查重建误差与遗漏频点。

### Pause within a design sample / 在批算样本内暂停

Save the thermal_loop study above as loop.json (the object passed to
study.frontier with base, analysis, designs, scenarios and metrics).
Use a fresh path and a single writer.

```sh
python -m os_physics.frontier_store start batch.db loop.json --source synthetic --revision demo --interval-budget 2
python -m os_physics.frontier_store resume batch.db --revision demo --interval-budget 4
python -m os_physics.frontier_store resume batch.db --revision demo
```

Use interval_budget in advance or resume to checkpoint thermal_loop
on the combined clock. Count new intervals across samples per invocation.
Time limits are checked between intervals too. Resume finishes a pending
sample from its verified prefix even if the interval option is omitted.
Supply it again for subsequent samples. Steps stay in the study file until
the summary and any captures commit together. Only committed samples count
for review or reuse. A ranged interleaved study can continue with refine. Full sample
history must fit in memory. No mid-iteration restart.

把上文 thermal_loop 批算参数保存到 loop.json。单写者用新区间预算按两钟
并集逐步提交，跨样本累计，本次调用有效。上例两方案各四步，先停在
首案 0.75 s，再停在次案 0.75 s。恢复核对原库断点，含惯性流量与累计
热账。省略区间预算仍接续当前项，以后各项按整项运行。摘要与指定场
同时提交时清除该项断点。复核与复用仅含已完成项，含区间的交错库可用 refine 接回当前项。整项仍需内存，不保存迭代内部状态。

### Rank intervals by gain per second / 按实耗与收益加点

Start an empty interleaved journal with ranges, then use
`refine --strategy rate --budget 20 --min-gain 1` with its path and revision.
The gain score above is divided by the mean measured evaluation seconds
per sample at the two endpoints. When neither endpoint has timings, use
the journal's refinement mean. A positive change needs at least one timing.
Inspect gain_per_s and evaluation_s. Timings include input edits, solver
errors and summary extraction, exclude selection and disk writes, and stay
local to refine in this file. System load and cold starts affect order.

从零预算交错库起算，按两端已测单项平均秒数折算每秒收益，均无时用本库
refine 的总平均。正收益须有实耗记录。阈值按每秒给出，原 gain 策略不变。
含失败项，不含选点和写盘，复用不搬计时。负载和首次导入会影响顺序。
合成双网格测试给左右区间相同收益、单项均耗 5 和 1 秒，优先右区间，
每秒得分 1.5。计时为测试注入值，非性能基准。

### Compare archived meshes / 复核不同网格的存档场

Use the same bracket_frontier study for both shards. Set meshes to
`{"coarse":{},"other":{"shape":[8,2]}}`. Capture result/case/structure/nodes_m,
result/case/structure/tetrahedra and result/fields/temperature_K in each.
With global intervals [0,1) and [1,2) run

```sh
python -m os_physics.mesh_review left.db right.db --indices 0 1 --field result/fields/temperature_K --unit K --frame fixture
```

Use mesh_review.compare with the same arguments in Python. P1 scalar
or vector values interpolate on the supplied tetrahedra in each direction.
Inspect unmapped node indices, maximum Euclidean difference and signed
target minus interpolated components. The mean weights mapped nodes
equally. Require conforming, nonoverlapping cells in a shared reference
frame and common units. Caller verifies these assumptions and that mesh
edits preserve loads. See page limits below. No extrapolation,
continuum bound or guarantee of identical interiors.

沿用支架批算，增加上述两网格，存参考节点、四面体和节点温度三个列表。
同一设计工况参数在两片按公共坐标双向一次插值。调用者核实坐标、
单位、载荷和网格相容性。节点均权，给覆盖缺口、峰值位置和有符号差，
不外推，不证明内部一致或连续误差界。分页与缺口上限见下文。

### Compare cooling and vibration inputs / 对比冷却与振动

```sh
os-physics --run-example workflow/rocking_pulse --fields steps/detector/fields/exposures/0/reading_rad,steps/mount/fields/vibration/damping_loop/body_J
os-physics --run-example analysis/solid_loop --fields totals,bodies/plate/temperature_K
os-physics --example analysis/solid_loop > solid.json
python -m os_physics.thermal_stream solid solid.json --analysis solid_loop --source synthetic --revision local --frame bench --budget 1
python -m os_physics.thermal_stream solid solid.json --analysis solid_loop --source synthetic --revision local --frame bench --resume
```

The [rocking assembly](docs/surface_contact.md) transfers 1.45149 and
1.44392 µJ of damping heat to two nodes in a separate synthetic circuit.
This replay averages energy over thermal intervals without updating the
mechanical pulse. Both beams stay fixed in the initial frame. The first
gate reads (3.38617, −3.49479) µrad. Small rotations and endpoint tracing.
The independent [two-solid example](docs/solid_loop.md) supports project
replay, frontier and the batch interval budget above with analysis solid_loop.

摆动装配用初始系固定加热和测量光束，限小角与端点追迹。两体阻尼热
按热窗平均，另送两个回路节点单向复算，不再叠加到脉冲。独立双实体
算例可用 solid_loop 分析做回放、批算和样本内断点。按两钟并集前进，
首步到 0.5 秒，续算至 2 秒。均为合成输入。

### Inspect sealed pressure and finite return fields / 密闭气压与有限返回场

```sh
os-physics --run-example analysis/sealed_tank --fields steps/0/gas_Pa,steps/1/flow_m3_s
os-physics --run-example analysis/return_wave --fields phase_rad,unmapped_yx,request/plane/ey
```

The [mixed receiver](docs/return_tanks.md) uses absolute pressures.
Refine its time steps before interpreting the gas temperature (#2608).
The separate [reflection example](docs/lens_cavity.md) translates a P1
triangle 62.5 nm along +z. At 500 nm in vacuum the phase changes by π/2.
One pixel falls outside. The request contains a finite return source for
optional propagation. Both analyses run without another engine.

密闭混合箱按绝对压力求解，气温有分步误差，须查步长。另例用合成
正向复场照射平移三角面，四点中一点未覆盖。相移为高度贡献，复反射
系数另乘。两项均可离线运行，request 可用于另行传播。

### Resume an adaptive thermal sample / 自适应热算例续算

```python
from os_physics import examples, frontier_store as store
store.advance("heat.db", interleave=True, budget=0, source="synthetic", revision="local",
    base=examples.load("thermal-switches"), designs={"a":{}}, scenarios={"on":{}},
    ranges={"grid/k_W_mK":[.5,1.5,3]}, capture={"intervals":1,"history_K":2},
    metrics={"T":dict(unit="K",goal="min",path="fields/temperature_K/0")})
print(store.refine("heat.db", revision="local", budget=3, strategy="star", interval_budget=2))
print(store.refine("heat.db", revision="local", budget=3))
```

For transient thermal, thermal_loop and solid_loop, use --interval-budget
on start, resume or refine. Each call first finishes the pending index,
even after changing strategy. A paused index forms a separate resume
proposal. Interval limits can split whole levels. With checkpointing,
elapsed evaluation costs include prefix reconstruction and intermediate
writes through the last saved endpoint, excluding time away. Ordinary
thermal restores paths, face and contact histories on its expanded clock.
Factor counts describe an uninterrupted solve, excluding cache rebuilds.
The last interval commits with the summary and may repeat after interruption.

合成开关例按展开时间轴在中心项第 2 秒暂停，另一次调用先完成该项再取
两端。普通瞬态 thermal 和两种 loop 均可逐区间续算，预算可拆开整组。
续算当前项单独计作一次提议，变更策略仍优先接回。计时含前缀重建和
中间写盘，计至断点，不含离线等待。普通热算保留路径、面温与接触历程，
分解次数按不中断等效值，末步随摘要提交，中断后可能重算末步。

### Remeshing, warm modes and sealed circulation / 换网、热态模态和密闭循环

```sh
os-physics --run-example analysis/rebuild_p1 --fields before_J,after_J,displacement_m/6/2
os-physics --run-example analysis/hot_modes --fields states/0/frequency_Hz,states/1/frequency_Hz
os-physics --run-example analysis/sealed_loop --fields steps/0/cooling/sealed/gas_Pa,steps/1/cooling/sealed/flow_m3_s
```

Use rebuild_p1, hot_modes and thermal_loop respectively for project replay.
The synthetic [two-material remesh](docs/rebuild_p1.md) retains 15 J with
fixed domains. The [reduced vibration](docs/hot_modes.md) example updates
the first frequency from 5.03292 to 5.01859 Hz over one thermal step.
The [sealed loop](docs/return_tanks.md) reaches 110467.94 Pa after one second.
Both branches then reverse. Check time and coupling convergence (#2612).

三个独立合成例依次用 rebuild_p1、hot_modes 和 thermal_loop 分析复算。
固定材料域换网前后约 15 J，降阶模型首频随首个热步下降约 0.0143 Hz，
密闭回路次秒两支各反流 38.72 mL/s。须核对时间离散及耦合收敛。

### Compare edge and cell fields / 边中点和单元场复核

Repeat the archived bracket mesh example with base.order set to 2.
In both shards also capture displacement_m, mid_edges, mid_displacement_m
and stress_Pa under result/fields/structure. Use a fresh pair of files.

```sh
python -m os_physics.mesh_review left.db right.db --indices 0 1 --field result/fields/structure/displacement_m --location p2 --unit m --frame fixture --volume --block 64
python -m os_physics.mesh_review left.db right.db --indices 0 1 --field result/fields/structure/stress_Pa --location cells --unit Pa --frame fixture --block 64
```

Use location="p2" with straight edges and paired edges and mids paths.
Default nodes interpolates vertex values linearly. P2 adds quadratic
edge samples indexed by ["edge", row]. For either use volume=True to
check intersections separately. For cells hold each value constant.
Mean Euclidean component norm is weighted by intersected volume only.
Inspect both signed volume deficits and the worst cell fractions.
Centroid stress omits variation within cells. Numerical intersections
can miss tiny slivers. No error bound. Temporary SQLite tables scale
with mesh size. RAM includes study inputs, page cache, read block and
original capture chunks. Candidate scans can be quadratic. Inspect
unmapped_count even when the first missing_limit indices (default 1024)
are enough for display. Keep original files unchanged while reading.

沿用前文支架两片，改二次元并追加存储以上四个列表。默认顶点线性插值，
p2 加入直边中点。两方向分别取样，另设 volume 核查体积，不能用节点覆盖
替代体域核查。合成例 575 与 775 点均覆盖，位移峰差 1.836 µm，体积差
绝对值至多约 1.7e−21 m³。单元中心应力按分片常数近似，六分量欧氏差按
交叠体积加权平均约 180717 Pa，不表示等效应力。微小交叠可能漏算。
临时磁盘表随网格增长，内存另含输入、页缓存、读取块与原始分块，
候选搜索最坏二次耗时。缺口索引默认最多列 1024 项，总数看 unmapped_count。

### Moving surfaces and a coherent return / 随动表面与相干接收

```sh
os-physics --run-example analysis/follower_contact --fields history/0/bodies/shoe/force_N,history/1/bodies/shoe/heat_W
os-physics --run-example analysis/coherent_return --fields waves/input_W,thermal/steps/0/absorbed_J,truncated_W,reflected/unmapped_yx,receiver
```

The [four-body search](docs/follower_contact.md) takes prescribed current
triangles and returns force and heat for an external equilibrium iteration.
The separate [optical example](docs/lens_cavity.md) takes a saved
vector_half_space packet. Only its forward component launches heat rays.
Inspect waves for reconstruction errors and reverse flux. Supply mode.ex
and mode.ey as [real,imaginary] pairs on the reflected request grid,
in return axes (x,−y,−z). The projection uses the impedance supplied for
wave separation and normal incidence at the return plane. No onward
propagation in this offline command. Use the optional hot_return benchmark
for propagation with the other engines.

四体合成例按规定构形搜索，首步受力 (10,0,5) N，换伴后受热 0.1 W，
平衡迭代由调用者完成。另一合成例输入 400 Ω、10 mW 双像素平面波，
同束正向分量用于吸收和入口首反射。首秒吸收 7.27039 mJ，光线截断
0.191727 mW，返回面近法向相干接收约 0.4 mW。模式按返回坐标逐点给
复数实虚部。检查未覆盖点、反向通量和重建误差。离线命令不另行传播，
实际跨仓传播见 benchmarks/hot_return.py，补零敏感性见 #2619。

### Freeze a separate evaluation / 冻结独立评估计划

```sh
os-physics --run-example analysis/freeze_motion --fields record/coefficient_m_K,sha256
os-physics --run-example analysis/score_motion --fields rmse_m,zero_rmse_m,specimens
```

Before opening held readings, run holdout.freeze_motion on thermal_motion
training runs and planned run IDs with source and specimen labels only.
Use disjoint sources and specimens. Specify the registration, channel and
datum rules, data license and missingness policy in protocol. Archive
the full returned record and digest externally with a timestamp and code
revision. Supply the published pair to holdout.score_motion with all
evaluation runs. No refit. Check paired counts. RMSE pools pairs within
specimens and weights specimens equally. A wholly unpaired specimen
makes overall scores null. The digest checks record consistency. Labels
and a local digest alone cannot establish independence or timing.

先固定数据许可、配准、通道、基准、缺失处理和代码版本。读取留出观测
前仅按训练轮拟合并登记待测轮、试件和来源，保存带时间凭据的完整返回值。
之后给原记录及其已登记摘要和全体评估轮，一次评分不重拟合。来源和试件
标签均不得与训练重叠，真实性及登记时间由外部核验。按件汇总再等权，
整件无配对则总分为空。两个示例使用既有合成数据演示，热位移预测
RMSE 2.108 µm，差于零基线 1.581 µm。未新增实测或盲测。

### Compare separate studies / 跨研究核对场

Use two fresh exports of analysis/bracket_frontier. In the second change
base.shape to [8,2]. Capture the nodes, tetrahedra and temperatures listed
above. Run each study with shard 0 1, the same source and its own revision.

```sh
python -m os_physics.mesh_review first.db second.db --indices 0 0 --mesh-path shape --field result/fields/temperature_K --unit K --frame fixture
```

Pass mesh_paths=["shape"] in Python. Each named path exists in both resolved
cases. After masking those edits, require identical ordered JSON, analysis
and source. Check the actual loads and attachments independently. Only
declare discretization changes. Omission retains the same-study rule.
Inspect both input hashes, revisions, environments, elapsed seconds and
temporary database sizes. Each capture chunk is verified once per pass.
SQLite RTree narrows candidates when available with enclosing bounds.
Original double bounds still apply. Large overlaps can still cost quadratic time.

分别导出两份支架批算，第二份改 base.shape，每份取首项分片并存上述三场。
重复 --mesh-path 指明允许不同的离散参数，省略时仍限同研究。其余解析后的
输入含键序、分析及来源必须一致，加载区和约束实际位置另核。记录两侧摘要、
环境、版本、临时库字节数与总耗时。逐块校验，空间索引不可用或包围盒失真
时回退扫描，仍按双精度边界复查。最坏耗时仍可为二次。

### Release a loaded solid / 热态卸载

```sh
os-physics --run-example analysis/follower_solid --fields history/1/contact/bodies/shoe/force_N
os-physics --run-example analysis/solid_pulse --fields steps/1/switch_J,steps/1/damping_J
os-physics --run-example workflow/release --fields steps/release/fields/steps/0/before_J,steps/release/fields/steps/19/energy_J
os-physics --run-example analysis/level_network --fields steps/1/cooling/valve_steps
os-physics --run-example analysis/faceted_jacket --fields surfaces,steps/0/thermal/surface_W
```

Export workflow/release to edit the [contact solve](docs/follower_solid.md)
and [pulse](docs/hot_modes.md). In follower_solid, release names one body,
its density, viscous seconds and subsequent segments. The returned pulse
input uses the final translated reference coordinates, unchanged elastic
restraints and nodal temperature and elastic displacement, initially at rest.
At local zero remove all other bodies, external loads and thermal boundaries.
This models abrupt removal without impulse or further collisions. The
support's penalty energy is excluded. A synthetic shoe stores 12.7911 µJ
before release. In 20 µs viscous heating receives 2.86716 µJ. Check the
separate parameter work when comparing mechanical energies. Resolve
motion and dissipation by time and mesh refinement. See also the
[float valves](docs/return_tanks.md) and [faceted jacket](docs/solid_loop.md).

可导出 workflow/release 修改热态卸载工况。release 指定单体、密度、黏性秒数
和后续分段。末步平移只进入参考坐标，弹性约束、弹性位移、温度按材料节点保留。
从静止开始，局部零时刻瞬时撤去其余实体、外载和热边界，无冲量或再碰撞，
不含接触罚弹簧储能。合成件卸载前储能 12.7911 微焦，20 微秒内阻尼回热
2.86716 微焦。机械账另计参数变化功，须查步长和网格。末两例分别为密闭
浮阀越口反流和折面冷却夹套。

### Archive long segmented histories / 分段存档长历程

```sh
os-physics --example analysis/solid_pulse > pulse.json
python -m os_physics.segment_store start pulse.db pulse.json --analysis solid_pulse --source synthetic --revision demo --budget 1
python -m os_physics.segment_store resume pulse.db --revision demo
python -m os_physics.segment_store sample pulse.db 1 --field steps/0/temperature_K
python -m os_physics.segment_store replay pulse.db --revision demo
```

Use a fresh local file with one writer. For follower_solid use history/0
instead of steps/0. To limit input memory too, remove segments (contact
uses steps) from the JSON and give --schedule segments.jsonl, one object
per line. In Python pass an iterable as schedule to segment_store.create,
then advance with revision. Keep the source checkout fixed to that revision.
The environment check includes numerical libraries and thread requests.
By default each invocation verifies the full plan and committed prefix. Each new
result and restart state commit together. A solver error leaves the
segment pending. Use a new journal to change inputs. Replay compares
the committed prefix exactly, including full fields. Its complete flag
refers to that prefix. Memory includes model, solver, SQLite cache and
a constant number of segments. Disk grows with history. elapsed_s covers
verification and stepping, excluding initial import of the schedule.
--time-budget-s is soft, checked between segments. archived_solve_s
counts successful archived calls including result normalization.

新库单写。接触用 history/0。长输入可移除 segments（接触为 steps），
用 --schedule 传逐行 JSON 对象，或给 create 传迭代器。源码版本由调用者
保证，另核环境。默认每次续算扫描校验计划与已提交前缀，结果和重启状态同时
提交，失败项仍待算，改输入另起库。回放严格比对已提交部分，complete
仅指该部分。内存含模型、求解器、页缓存和常数段数据，磁盘随时长增长。
时间软限在段间检查，实耗含校验及推进，不含初次导入。累计求解时间仅含
已存调用及结果规范化。

### Read a heated mount on a moving base / 热态装配惯性读数

```sh
os-physics --run-example workflow/hot_readout --fields steps/pulse/fields/invalid_since_s,steps/detector/fields/exposures/0/reading_rad
os-physics --run-example analysis/return_ports --fields available_W,truncated_W,reflected/unmapped_yx,combined
```

Export the workflow to edit import_contact.pulse_export. Select a zero-based
thermal stage, supply segments and optionally replace E_Pa and viscous_s by
material name. The pulse input carries the [linearized preload](docs/hot_modes.md)
and named faces. Use steps/mount/fields/pulse with solid_pulse or segment_store.
Each inertial_observations history begins at the entry state and includes
preload plus inertial displacement once. Segment endpoints precede the
next constraint projection. Do not interpolate through displacement jumps.
Check the full history for changes of contact, friction or tie branch.
At the first sampled violation invalid_since_s retains the pulse time
across restarts and the solver withholds optical histories. Run the pulse
separately for diagnostics if the detector binding consequently fails.

The synthetic 20 µs exposure sees (−5.0124, 8.9674) µrad under a fixed
passive beam. Each plane misses 20 nJ. Use only for small base rotations,
sampled branch checks and piecewise linear signal integration. The
[separate return ports](docs/lens_cavity.md) example routes the same
hot first reflection to two modes and recombines their complex amplitudes.

导出首例，在 pulse_export 选零基热预载步，给分段及可选的具名材料动态
模量和黏性秒数。导出的 pulse 可独立续算。惯性面历史含入口和各段末，
每次叠加一次预载及惯性位移。段末先于下一次约束投影，位移突跳处勿跨越
插值。采样接触、摩擦或拉杆切换后，记录首次失效时间并跨重启保留，
停止返回光学面。此时下游绑定会失败，单算脉冲查看诊断。合成固定光束
20 微秒内读数约 (−5.0124, 8.9674) 微弧度，每面漏光 20 纳焦。
限小角度和采样信号线性插值。另例将热态入口首反射分到两端口后相干合束。

### Change exposure windows after a long pulse / 长脉冲存档后改曝光窗

```python
import json
from os_physics import examples, project, segment_store
job = examples.load("workflow/hot_readout")
mount = project.run(job["inputs"]["mount"], "import_contact")
segment_store.create("tagged.db", mount["pulse"], analysis="solid_pulse",
                     source="synthetic", revision="local")
segment_store.advance("tagged.db", revision="local")
camera = job["steps"][-1]["case"]
with open("camera.json", "x") as out:
    json.dump(camera, out)
print(segment_store.expose("tagged.db", camera, near="optic", far="reference")["exposures"])
```

Edit exposures in camera.json and run
`python -m os_physics.segment_store expose tagged.db camera.json --near optic --far reference`.
Use unbound ray_monitor inputs with a spot and optional target_rad and
limit_rad in criteria. Name an optional opaque surface with --opaque.
Read and check the prefix through the last shutter. Recompute both rigid
and full signals only in overlapping intervals. Integrate piecewise linear
photocurrent, first moments and power independently per plane. Summation
order differs from the in-memory path. Memory scales with one segment and
window count. A displacement projection in an intersected segment, a
branch violation in the prefix or missing coverage prevents exposure.

改 camera.json 中的曝光窗，近远面可异步，可另指定遮光面。用未绑定的光斑
输入，criteria 可给目标和限值。逐段校验至最后关窗，只对交叠段重追全场和
刚体信号。分别积分电流、一阶矩和功率，分段线性，求和顺序与整段法不同。
内存随单段和窗数增长。交叠段有位移投影跳变、此前分支失效或时间不足时报错。

### Resume a trusted prefix / 可信前缀续算与分批复核

```sh
os-physics --example analysis/solid_pulse > model.json
python -m os_physics.segment_store start series.db model.json --analysis solid_pulse --source synthetic --revision demo --budget 1 --field steps/0/damping_J > first.json
python -m os_physics.segment_store resume series.db --revision demo --from-report first.json --field steps/0/damping_J
python -m os_physics.segment_store replay series.db --revision demo --budget 2 > review.json
python -m os_physics.segment_store replay series.db --revision demo --from-report review.json
```

Use fresh output paths. Pass the previous advance result's checkpoint
as checkpoint in Python. Keep the same field list and operation.
Replay requires an unchanged committed length. Each call checks the
environment, revision, header, last processed result and newly used plan
links. Replay compares every new result with its stored counterpart.
This assumes a trusted unchanged prefix and single writer. Checksums
detect accidental changes only. Local checks can miss earlier corruption
and future plan damage. Omit the report after interruption, stale output
or suspected damage for full checks and summary reconstruction. Replay
then starts from zero. Summary covers processed segments only, recording
the earliest extremum on ties, last value and arithmetic sum per finite
scalar path. Sum increments such as energy in J. A sum of powers is
not an energy integral.

使用新文件，Python 把前次返回的 checkpoint 原样传给 advance。
同操作、同字段次序，回放期间保持已存长度不变。局部核对环境、版本、
库头、上次末段与新读计划链，回放另逐段核对新算全场。限单写者与可信
未改前缀。校验和仅防意外，早期损坏和未读计划错误可能漏过。中断、
报告过期或怀疑损坏时去掉 --from-report 全核并重建摘要，回放从头开始。
摘要限已处理段，极值同值取首次，另列末值与算术和。合成三段阻尼热
共 13.9077 µJ，峰值在 0.02 s。功率直接相加不能当能量。

### Share a budget across segmented jobs / 多个分段任务共享预算

```python
import json
from os_physics import examples, segment_store, segment_batch
paths = {"light":"light.db","heavy":"heavy.db"}
for name, factor in zip(paths,[1,2]):
    job = examples.load("analysis/solid_pulse")
    job["segments"][0]["base_m_s2"][0] *= factor
    segment_store.create(paths[name],job,analysis="solid_pulse",source="synthetic",revision="demo")
with open("paths.json","x") as out:
    json.dump(paths,out)
print(segment_batch.run(paths,revision="demo",fields=["steps/0/damping_J"],budget=1)["next"])
```

```sh
python -m os_physics.segment_batch paths.json --revision demo --field steps/0/damping_J
python -m os_physics.segment_batch paths.json --revision demo --field steps/0/damping_J --replay --budget 3 > partial.json
python -m os_physics.segment_batch paths.json --revision demo --field steps/0/damping_J --replay --from-report partial.json
```

Resolve paths from the working directory. Use separate journals with the
same analysis, revision and comparable units. Round robin attempts one
segment per turn. A failed step stays pending and leaves the other jobs
running. Check rows for errors (CLI exit 2). Preflight checks all journals
before stepping, even with zero budget. Time limits are soft. Only fully
processed plans contribute to observed_peaks. Replay of a partial archive
cannot qualify. Pass the previous result as previous to resume the queue
and trust the prefix as described above. Keep input order and files fixed.
Memory includes all summaries and one active model with its segment.

用当前工作目录下独立库，同分析、同版本，另核量纲可比性。按输入次序轮转，
尝试一段计一次，失败留待处理，本轮跳过该库，另查各行 error。零预算仍做
全组预检，时间软限在段间检查。跨案峰值仅取完成全计划者，部分存档即使
回放通过也不入选。Python 用 previous 传上次完整返回值，沿用可信前缀和
轮转位置，保持顺序与文件不变。内存含所有摘要和当前求解模型及分段。

### From sliding to a fixed beam / 滑移、卸载与固定光束

```sh
os-physics --run-example analysis/follower_slip --fields history/1/contact/slip_work_J,restart/cumulative_slip_J
os-physics --run-example workflow/slip_readout --fields steps/release/fields/steps/0/before_J,steps/detector/fields/exposures/0
os-physics --run-example analysis/chamber_loop --fields steps/1/cooling/sealed/tanks/cold/gas_Pa
os-physics --run-example analysis/etalon --fields reflected_W,transmitted_W,absorbed_W,imbalance_W
```

Export the workflow to edit [contact](docs/follower_solid.md) and
[release](docs/hot_modes.md). The synthetic shoe expands at 20 ppm/K.
After seating and sliding, remove the other solids at rest. Pass
release.observations with face and datum pairs on the released mesh.
Reference coordinates include the final rigid placement. Elastic initial
motion rotates into assembly axes once. Scalar restraints must remain
axis aligned as subspaces. Fully fixed nodes accept any final placement.
Use release.sparse_modes=0 for sparse dynamics without spectra. The two
opposing side faces act as ideal sampling planes 10 mm apart. No refraction.
The 20 µs fixed-beam gate reads (1.4722,31.0034) µrad including a shape
contribution of (0.3448,11.6150) µrad. Use segment_store on the exported
pulse with faces near and far. The separate [two-tank](docs/return_tanks.md)
and [multiple reflection](docs/lens_cavity.md) analyses use synthetic inputs.

导出流程可改热膨胀、摩擦和载荷。合成滑块滑功约 13.764 微焦，滑块分热
30%，卸载初能约 5.557 微焦。末态放置计入参考坐标，弹性初位移转到装配轴。
整点固定可任意转动，部分固定旋转后须仍能用坐标分量表示。指定卸载体上的
具名观察面与基准面，稀疏动力可跳过频谱。相距 10 毫米的两侧面为理想
采样面，不计折射。可用 near、far 在存档上重做曝光。仅端点插值，
需核网格和步长。另两例分别为双箱反流与多层相干反射，未用实测数据。

### Heat a coherent stack / 相干膜堆的自热

```sh
os-physics --run-example analysis/hot_etalon --fields absorbed_J,steps/2/temperature_K,steps/2/film/sag_m
os-physics --run-example stage_track --fields motion/samples/2/brake_tracks/plate/contact_K,motion/imbalance_J
```

Export the first example for hot_etalon.solve or --analysis hot_etalon.
Provide an [etalon](docs/lens_cavity.md) input and a [thermal](docs/thermal.md)
network with constant background power, optional links, convection and radiation.
In propagation order assign each optical layer a zero-based node. Apply
dn_per_K and dk_per_K to temperature minus reference_K. Layer watts add
at shared nodes. power_factor scales incident power per step. Reflection
and transmission coefficients and final_unit_response refer to the
original packet even during cooling. Each backward Euler iteration starts
from the same previous state. Check trial_K against temperature_K and
refine time and depth. Split a thick layer into several slices and assign
thermal properties and links separately. Verify the supplied optical
range, effective heated area and thermal capacities independently.

Optional laminate uses the same thicknesses in +z order with separate
elastic, expansion and intrinsic stress inputs. Uniform in-plane temperature
per slice, small slopes and perfect bonding. Sag does not alter propagation.
In the synthetic example, 30 ms illumination deposits 83.256 µJ and the
free rim rises 468.32 nm. The second command independently solves a
[moving brake footprint](docs/stage_stack.md).

首例按传播次序逐层绑定从零编号的热节点。各层相对参考温度线性更新
折射率和消光系数，每轮从前一步温度重算，按节点累加驻波吸收。按步指定
入射功率倍率，关光时仍给原光包对应的复系数与末次响应。核查热网每步
储热、环境散热、额外热源与光功率差，按时间和深度加密。适用温区、
有效受热面积和热容由调用者核定。可另给机械物性与独立的工艺应力，
按 +z 自下而上完全粘结、层内横向均温和小斜率计算自由翘曲，暂不反馈
形变。合成例照射 30 毫秒后停光 10 毫秒。第二条独立计算移动制动热斑。

### Advance through stop changes / 限位切换后自动续算

```sh
os-physics --run-example analysis/event_pulse --fields steps/0/events,steps/1/events
os-physics --example analysis/event_pulse > commands.json
python -m os_physics.segment_store start stops.db commands.json --analysis event_pulse --source synthetic --revision demo --budget 1 --field steps/0/event_count > closed.json
python -m os_physics.segment_store resume stops.db --revision demo --from-report closed.json --field steps/0/event_count
```

Use event_pulse.solve with a [solid_pulse](docs/hot_modes.md) model containing
stops. Supply initial or restart separately. Each held command splits into
equal intervals no longer than max_step_s. On a detected branch change,
bisect down to tolerance_s, accept the right endpoint and continue the
unused interval from that state. events gives absolute times and changed
stop indices. pieces includes each result and its restart. remaining covers
only the rest of that subdivision. Inspect projection and impulse separately.
Commands commit individually. Memory scales with a command, including
event splits up to max_substeps. If exhausted the command stays pending.
A new journal is needed to change controls.

合成单质量在 40 毫秒处反向加载。按指令归档，每段含完整子步、各自的
重启状态和合计能量。remaining 只指当前等分内余量。限位开闭按投影后
到末端的变号二分，再从右端继续。检查投影跳变和冲量。每条指令的总
子步数超限则本条仍待算，改参数需新库。二分宽度 1 纳秒时，40 毫秒
步长报首次闭合 28.28427 毫秒，连续解析值 26.59693 毫秒。步内往返
或多点交替可能漏检，见 [#2655](https://github.com/JunLin615/os-physics/issues/2655)。
The bracket applies to the discrete step. It can miss multiple crossings
and does not bound the error relative to continuous motion.

### Pause inside a held load / 指令内暂停

```sh
os-physics --example analysis/event_pulse > held.json
python -m os_physics.segment_store start pieces.db held.json --analysis event_stream --source synthetic --revision demo --budget 1 > hit.json
python -m os_physics.segment_store sample pieces.db 0 --field command
python -m os_physics.segment_store resume pieces.db --revision demo --from-report hit.json
python -m os_physics.segment_store replay pieces.db --revision demo
```

Use segment_store.create with analysis="event_stream" and the same input as
event_pulse. Each accepted step commits separately, including the solid
restart, zero-based command index, event and cursor for the remaining time.
A null cursor ends that command. Budget, committed, sample and summary
indices count accepted steps. Total steps remain unknown until the final
command ends. Check processed_commands against commands even on successful
replay. max_substeps still applies per command across restarts. If exhausted,
retain the partial archive and start another with revised controls.
Use segment_store.expose as above on either archive with model.readout.
It traces accepted steps inside commands too. The original event_pulse
format still loads one whole command at a time. See #2655 for time bias.

同一输入另建 event_stream 库。预算、抽样和汇总按已接受子步计，逐步落盘，
内存只需当前模型与有限个子步。command.cursor 为空时该指令完成。
最终步数事先未知，回放成功仍须核对已处理指令数。每条指令跨重启累计
子步上限，超限保留已有结果，另建新库调整。两种事件库均可指定模型
读出面重做曝光，按子步端点线性插值，遇投影跳变按原规则拒绝。

### Compare pulse archives on separate clocks / 不同采样时钟的脉冲对照

Export held.json above, change max_step_s to 0.005 in fine.json, then run

```sh
python -m os_physics.segment_store start fine.db fine.json --analysis event_stream --source synthetic --revision demo
python -m os_physics.pulse_compare pieces.db fine.db --field relative_m/1/0 --unit m --limit .0001
```

pulse_compare.compare(left,right,field="relative_m/1/0",unit="m",limit=.0001)
compares right minus left using accepted endpoints, starting at the later
first endpoint. Use right_field for a different path. Verify the same physical
site, axes, unit and time origin independently. Only the frame label is checked.
Use point readings, not per-step totals. The integral of squared difference
is exact for linear interpolation between samples. Missing or invalid readings
exclude adjoining intervals. Projection jumps and optional --max-gap-s
exclude incoming intervals. Stop changes are reported and retained. No
extrapolation. RMS is null without valid duration. Contiguous same-sign
excursions merge across isolated equalities. --max-windows limits stored
windows, not counts or duration. Read-only checks cover result checksums,
not plan replay. Each stream holds one segment including any nested pieces.

合成 40 与 5 毫秒两组按右减左，对照首个共同可插值时刻至末端，
覆盖 51.716 毫秒，位移差 RMS 为 0.59328 毫米，绝对差大于 0.1 毫米
共两窗 49.677 毫秒。两组各两次开闭，保留 #2655 偏差。路径相对单步，
自行核对物理测点、单位、方向与时钟原点。缺测或失效剔除相邻区间，
投影跳变与超长间隔剔除前段，接触切换仍计入。窗口条数可限，统计
不截尾。仅核读出结果校验和，计划另回放。可混读三种脉冲存档。

### Rebuild a loaded model / 载荷下改形与换网

```sh
os-physics --run-example analysis/cad_reshape --fields before_J,removed_J,added_J,after_J
os-physics --run-example analysis/follower_remesh --fields mapping/traction/shoe/after/force_N,after/restart/cumulative_slip_J
```

The first [thermal edit](docs/cad.md) removes 11 J from a 16 J tetrahedron
and adds material at −7 J relative to 300 K. Compare after_J with the
ledger and inspect imbalance_J from rounded nodal temperatures. Use
initial_delta_K and projected_J for the projection before adding the
reference temperature. Keep the absolute round-trip discrepancy (#2670)
separate. The second
[fixed-domain remesh](docs/follower_solid.md) runs before, transfers the
loaded state, then resumes after. Two square faces change diagonals.
The synthetic sliding shoe retains −6 N tangential force and 24 µJ slip
work at rest. Export either input with --example. Use cad_shared.reshape
or follower_remesh.solve in Python. Use follower_remesh.remesh directly
for an existing tracked restart. Verify material identity separately.

pulse_compare also reads follower_solid archives including nested travel.
Try --field contact/closed_m2 --unit m2 --limit 0 --interpolation end
to hold each accepted area over its preceding interval. The first sample
still sets the start of coverage. Use --exclude-changes to omit intervals
ending in a reported stop change or a change of follower partner, face or
closure. These flags cannot detect unseen events between samples.

首例按 300 K 参考温度显式核对新增、删除和保留材料，节点绝对温度舍入
可留微小余差，另列加回参考温度前的温差与投影热量（#2670）。第二例不改材料域，先按 before 加载，传递热场、压剪与
锚点，再按 after 续算。仅限同伴体、共面全受压摩擦源面。对照随动库
时包含步内行程，end 按步末保持，首个样本之前不计。可排除末端出现
换伴、换面或开闭的区间，无法发现采样间漏检的切换。

### Compare vector probes and energy meters / 向量测点与累计量对照

```sh
os-physics --example thermal-switches > heat.json
python -m os_physics.thermal_stream heat heat.json --frame local --source synthetic --revision demo --budget 1
python -m os_physics.thermal_stream heat heat.json --frame local --source synthetic --revision demo --resume
cat > meter.jsonl <<'DATA'
{"source":"synthetic","revision":"demo","frame":"local","fields":{"meter":{"unit":"J","kind":"cumulative","site":"heater"}}}
{"time_s":0,"meter":7,"ok":true}
{"time_s":1,"meter":7,"ok":true}
{"time_s":1.25,"meter":32,"ok":true}
{"time_s":2,"meter":107,"ok":true}
{"time_s":6,"meter":107,"ok":true}
DATA
cat > check.json <<'DATA'
{"left":{"path":"heat","site":"heater","field":"interval/input_J","unit":"J","kind":"interval"},
 "right":{"path":"meter.jsonl","site":"heater","field":"meter","unit":"J","kind":"cumulative","mask":"ok"},
 "gates":[[[0,1.375],[0,1.375]],[[1.375,6],[1.375,6]]]}
DATA
python -m os_physics.history_compare check.json
```

Use history_compare.compare(**job) on static journal prefixes or JSONL.
Each side adds offset_s to its seconds. Declare the same site, axes, unit
and reference frame after independent registration. Labels cannot prove
identity. Use mask for a boolean validity path. Null components invalidate
the vector. Point samples interpolate linearly. For segment_store solid
pulses try field temperature_K with point_m [0.25,0.25,0.25] and location
nodes on analysis/solid_pulse, or stress_Pa with cells. Use reference P1
tetrahedra, continuous nodal values and unique cell interiors. Stress uses
the stored component order and Euclidean norm. No tensor weighting.
Check whether preload is included. Missing endpoints, projection jumps
and intervals longer than max_gap_s interrupt interpolation.

Interval amounts belong to the preceding interval. JSONL can specify
start_s in the header for the first amount. Cumulative readings use signed
increments. Compare constant rates per source interval on common valid
time. RMS and peak are in unit/s for amounts. Each gate pair independently
compares right minus left means for points or totals for amounts, even
on disjoint clocks. A partial gate reports its integral but no value.
Memory includes model, one stored segment per side and gate summaries.
Reads verify archived results, not plan replay. Keep writers stopped.

合成热网在 1 至 2 秒输入 100 J。累计表从 7 J 起读，按区间常速率重分段，
在 1.375 秒切分得 37.5 和 62.5 J，公共时段功率差 RMS 为零。累计量按
有符号增量处理，区间量只需步末有效。左右分别指定加到时刻的偏移及独立
闸门，点值按线性插值求窗均值，能量求窗总量，右减左。缺测窗只列已覆盖
积分，不补齐。点值首样以前不插值。可比较固体脉冲库的参考坐标一次节点
温度、单元应力或直接指定向量路径。应力用存储分量欧氏范数，须另核预载、
轴向、单位和测点身份。停止写入再核已存前缀，检查结果校验和，计划另回放。

### Archive an optical heating cycle / 热光循环断点存档

```sh
os-physics --example analysis/hot_backing > plate.json
python - <<'PY'
import json
with open("plate.json") as f:
    job = json.load(f)
job["steps"] = [{"dt_s":.01},{"dt_s":.005,"power_factor":2},{"dt_s":.01,"power_factor":0}]
with open("cycle.json","x") as f:
    json.dump(job,f)
PY
python -m os_physics.segment_store start plate.db cycle.json --analysis hot_etalon --source synthetic --revision demo --budget 1 --field steps/0/absorbed_J > first.json
python -m os_physics.segment_store resume plate.db --revision demo --field steps/0/absorbed_J --from-report first.json
python -m os_physics.segment_store replay plate.db --revision demo
```

For [thermoelastic backing and periodic optical feedback](docs/lens_cavity.md)
or a uniform hot_etalon, archive one converged thermal step per record.
Only time and temperatures carry over. Each step retains its local thermal
solve, original-power optical response and absorbed_J for that interval.
The nested thermal clock resets each step. For registered backings compare
plate.db with a second run via history_compare using kind interval, field
absorbed_J and unit J. Use direct temperature_K paths for network probes.
Spatial sampling supports backing/stress_Pa at cell interiors. For a
[travelling contact](docs/follower_solid.md), use follower_stream instead
and compare contact/slip_work_J on the same basis.

热光分析按收敛热步存档，仅延续时间和节点温度。每步保留局部从零起算
的热网、原功率光学响应和该段吸收焦耳数。带背板时按背板坐标系核对
区间能量，温度按网络节点取值，应力可取单元内部。随动接触则按接受
子步另存，用同一对照器重分段滑功。不在光场或温度迭代中途重启。

### Resume across mesh changes / 跨改形对照和断点

Run after the meter example above. Use the same JSON job format with
`python -m os_physics.history_compare job.json`.

```python
import json
from os_physics import history_compare as hc
with open("check.json") as stream:
    job = json.load(stream)
r = hc.compare(**job, budget=3)
while not r["complete"]:
    r = hc.compare(**job, budget=3, checkpoint=r["checkpoint"])
print(r["right_integral"], r["rms"])
```

For multiple cases pass jobs (a mapping of names to comparison jobs) and
budget to hc.batch or the CLI. Budget counts rows across both sides.
Unused shares can expire. The final EOF check may need another call.
Use unchanged trusted files and save the checkpoint as JSON. It stores
positions, pending intervals and partial integrals. Paths, file times,
counts or sizes and journal header keys check common changes. Earlier
rows are trusted. A nested segment may be decoded again. Each part
keeps its header and handle open. Stop all writers throughout.

Use mask ["ok","running"] to require both boolean flags on each reading.
For a cumulative meter set reset to a required row path containing null
for ordinary differences or the new baseline at the **start** of that
interval. A reset at an unknown instant needs a gap or a separate part.
Negative increments alone do not indicate resets.

For follower_stream or follower_solid try a side like

```json
{"parts":[{"path":"before.db"},{"path":"after.db"}],"body":"shoe",
 "field":"current_m","unit":"m","site":"centre","point_m":[0.005,0.005,0.015],"location":"nodes"}
```

Register surviving material in the same reference frame and independently
verify its identity. Each part can override body, field, location,
offset_s and edge paths. Use nonoverlapping clocks. No point interpolation
across a rebuild. Use displacement_m for local elastic motion or current_m
for placed coordinates. A deleted point, disconnected traces or ambiguous
cell stress require a separate decision. For field_store.stream contact
use temperature_K or structure/displacement_m at nodes (order one) or
p2 (order two), structure/stress_Pa in cells. For a quadratic hot backing
use backing/displacement_m with p2. Generic tetrahedral field journals
accept explicit mids and edges paths to midpoint values and vertex pairs.

上例热网与累计表按每次三行续算，仍得 100 J 和零功率差。多案用 jobs
按序轮转，预算按两侧合计行数分配，尾部检查可能需再调一次。保持静止可信
前缀，断点不复核已读行。mask 数组要求全部为真。累计量 reset 指向每行
必填路径，空值按原读数差，数值为该区间起点重置后的基数，负差不自动重置。
改形前后按原材料参考坐标逐库定位，不跨段插值。材料身份须另核，已删点或
断开界面双值拒绝。随动 current_m 含放置运动，displacement_m 为局部弹性位移。
接触流与背板位移按阶次用 nodes 或 p2，单元应力用 cells，二次边按节点对定位。

### Follow a retained point through a cut / 跟踪切补前后的保留材料点

Use job, steps, rebuilt and edit from the
[loaded body edit](docs/follower_solid.md#cut-or-replace-a-loaded-body--受载体切补与替换)
with fresh paths. The old schedule continues past index 1.

```python
from os_physics import segment_store as store, history_compare as hc
options = dict(analysis="follower_stream",source="synthetic",revision="demo")
store.create("old.db",dict(job,steps=steps[:3]),**options)
store.advance("old.db",revision="demo")
branch = follower_remesh.from_archive("old.db",1,rebuilt=rebuilt,edit=edit)
store.create("cut.db",dict(branch["job"],steps=[steps[1]]),**options)
store.advance("cut.db",revision="demo")
side = hc.branch_probe("old.db","cut.db",1,body="shoe",field="temperature_K",
                       point_m=[.0075,.005,.015],site="inside",edit=edit)
with open("compare-cut.json","x") as out:
    json.dump(dict(left=side,right=side),out)
print(hc.compare(side,side)["left"]["jumps"])
```

Run `python -m os_physics.history_compare compare-cut.json`. Replace the
second side with an independent record for an actual comparison.
branch_probe reconstructs the transfer once, checks the complete restarted
base and binds journal header hashes. The first part ends at through_index
inclusive. The second uses from_restart to interpolate from the projected
state. Jumps report the two one-sided values separately and contribute no
time. Temperature, elastic displacement and placed position are supported.
Preserve body names and material IDs and confirm the site lies in both meshes.

旧库虽有三步，仅取到第 1 号接受步。核对重新投影所得完整重启输入后，
用新库起点插值，2 秒处左右极限单列，跳变不占时间。合成自对照覆盖 2 秒，
仅检验存取。可替换右侧为独立记录。仅适用于同名同材、两侧均覆盖的测点。

The retained site jumps from 300.00000768 to 300.70833870 K at the edit.
Lumped projection mixes fill into the retained region despite global energy
balance (#2689). 集总投影虽守恒，局部仍因补料混入跳升 0.70833 K，保留偏差。

### Energy while conditions coincide / 多条件同时满足的能量

For a synthetic pressure-front run with the installed package, put the
checkout tests directory on PYTHONPATH and choose a fresh directory.

```python
from test_pressure_front import case
from os_physics import lens_cooling, history_compare as hc
lens_cooling.stream_loop("front",case(),frame="bench",source="synthetic",revision="demo")
prefix = "step/cooling/sealed/fronts/0/"
pump = dict(path="front",site="pump",field=prefix+"drive_input_J",kind="interval",unit="J",
            conditions=[dict(path=prefix+"branch_m3",min=0,hold="end"),
                        dict(path=prefix+"fill_fraction",min=.01,hold="end")])
r = hc.compare(pump,pump)
print(r["compared_s"],r["left_integral"],r["left"]["outside_s"])
```

This selects the two intervals with nonnegative delivered branch volume
and at least 1% final fill. Input energy is 0.37909231 J over 2 s.
Use end for a scalar label applying to the preceding interval. By default
each condition varies linearly between adjacent readings. Intersect all
inclusive min or max bounds in stored units on each side. For example,
temperature ≥301 K on a 300+2t ramp and pressure ≥8.25 Pa on a 10−t
ramp select 0.5 to 1.75 s, hence 12.5 J for a constant 10 W.
Clip only after forming rates on the full interval. No redistribution
to qualifying times. For otherwise valid intervals, outside_s records
excluded duration and condition_missing_s records unavailable conditions.
A gate containing excluded time remains incomplete. An absent path counts
as missing. Check units and sample density, especially at flow reversal.

例中按步末标记筛选支路体积非负且末端充液率至少 1% 的两段，2 秒驱动
输入 0.37909231 J。默认对标量条件按原单位作线性插值，取各闭区间交集；
hold 为 end 时将末读数用于前一整段。先算全段速率再截窗，不重分配能量。
有效段中条件不符与条件缺测时长分列，缺路径算缺测，闸门部分覆盖仍不给
整窗值。注意检查步长和换向敏感性（#2684）。

### Follow repeated edits and independent controls / 多次改形和异步控制

Use the cut example with a list of successive accepted branches. Each
index belongs to the immediately preceding archive. Keep an explicit edit
for material changes. A pure remesh assumes unchanged material IDs.

```python
branches = [dict(path="cut.db", index=1, edit=edit)]
side = hc.lineage_probe("old.db", branches, body="shoe", material="A",
    point_m=[.0075,.005,.015], field="temperature_K", site="inside")
side.update(audit=True, controls=[dict(name="force", unit="N", source="synthetic",
    offset_s=1, min=1, samples=[[0,0],[.5,2],[1,0],[1.5,2],[2,0]])])
print(hc.compare(side,side)["compared_s"])
```

Each branch is reconstructed once at setup. After removal or replacement,
all later readings are missing, including refills. For partition transfers
pass a list of `dict(result, time_s=t)` to
`hc.material_history(events, point="b")`. Each addition opens a separate
generation. Only retained points get a jump. Supply all edits in one frame.

Controls use their own [seconds, scalar] pairs shifted onto the comparison
clock. Intersect all bounds with the existing conditions. Linear by default,
hold may be start or end. No extrapolation. Nulls and uncovered time count
toward control_missing_s on otherwise eligible intervals. Each accepted
slice consumes a cursor unit, with a minimum of one per input row. Keep
control tables small. Audit rechecks **all** previously decoded rows on
each resume outside this budget, including exhausted parts. It checks
content consistency, not source authenticity. Omit audit for trusted files.

逐次给出前库接受步编号与下一库路径，建表时重算每次投影。原材料消失后
不把同坐标新料接上旧轨迹。分区改形结果逐项加 time_s，按测点名读出代次、
左右值和保留点跳变，须同坐标系且无遗漏。各控制表的时间加自身偏移，
按线性或首末保持取阈值交集，缺测不外推。示例在有记录的 1 至 3 秒内
选出两段共 1 秒。每行至少占一份预算，若分成多段按段计。audit 开启时
每次续算在预算外重读全部已比行，核对内容变化，不能验证来源真实性。

### Replay a moving internal boundary / 移动内界面与磨损回放

```sh
os-physics --run-example analysis/partition_history --fields totals,lineage/b/generations
os-physics --run-example analysis/follower_wear --fields history/0/cuts/shoe/removed_m3
```

Export either with --example and use the analysis name after the slash
in project.record or project.run. The [material and wear guide](docs/follower_solid.md)
describes the separate thermal and displacement traces and the coupon data.
In the synthetic partition_history a boundary moves out and back.
The initial 28 J becomes 19 J then 18.592593 J relative to 300 K.
Point b has two lifetimes. The returned material is new. Read each
history entry for fields, material ledgers and one-sided point values.
Times order the edits. There is no implied heat evolution between them.
To include an external solve before any edit after the first, give that
edit a solved object with source and complete fields on the **preceding**
rebuilt mesh. intervening_J records the change in stored energy, including
any external error. It cannot verify the inputs to that solve. Check the
individual budgets even if totals/imbalance_J is small.

导出算例后按斜线后的分析名记录与复算。合成内界面往返两次，以 300 K
为基准，28 J 变为 19 J 再变为 18.592593 J。点 b 重新补料后分属两代。
逐步查看各材独立热场、弹性初态与左右迹。时刻仅用于排序。第二次及之后
可在改形前用 solved 提供 source 及上次新网格上的完整 fields。外部求解的
净储能变化单列 intervening_J，其中也可能含外部误差。总账闭合不能替代
逐步核验。另一个合成算例用约 24 nL 的实际切量检查磨损与重搜，详见
[材料和磨损说明](docs/follower_solid.md)。

### Solve between two edits / 两次改形之间求解

```python
from os_physics import examples, project
job = examples.load("analysis/partition_history")
advance = dict(source="synthetic",substeps=4,conductivity_W_mK=dict(A=1,B=3),
    interfaces=[dict(sides=[["bar","A"],["bar","B"]],W_m2K=2)],
    material={m:dict(E_Pa=1e8,nu=.25,alpha_per_K=1e-5) for m in "AB"},
    cell_power_W=[1,0],fixed=[0,1,2,4,5,8])
job["edits"][1]["advance"] = advance
r = project.run(job,"partition_history")
step = r["history"][1]["interval"]
print(step["materials"],step["interfaces"],r["totals"])
```

Instead of solved, specify advance on a later edit. This acts on the
previous rebuilt mesh over the difference in edit times. Recheck all
indices on that mesh. Give power in W per tetrahedron, loads_N in N per
global xyz node, and fixed as global xyz DOFs. Substeps hold forces and
heating constant. Exterior boundaries are insulated. Each distinct pair
of touching [body,material] labels across a conforming face needs exactly
one interface in W/(m² K), including zero for insulation. Changing a
label pair without revisiting the interfaces fails the solve. The order
of sides in the result follows the cells, independently of input order.

Lumped P1 heat capacity, isotropic conduction and a consistent triangular
contact operator advance independent temperatures by backward Euler.
At the end solve P1 static equilibrium using each cell's mean thermal
strain. Displacement is continuous on shared nodes, including across
different bodies. Use bonded meshes only. Imported displacement remains
in the edit history. It is superseded by static equilibrium, with no
velocity, stored preload memory or sliding at this internal interface.
Inspect interval.materials and interval.interfaces in each receiving
history entry before interpreting totals. In this synthetic example A
stores 3.442245 J, including 2.442245 J received from B and 1 J external
heat. Check time and mesh sensitivity separately.

第二次及以后可用 advance 替代 solved。索引均按上次新网格填写，时间取
两次改形之差。每个四面体给总功率 W，节点力为全局 xyz 牛顿，固定约束为
全局自由度编号。外表绝热。共面相邻单元的不同 [体,材料] 组合各报一次
热导 W/(m² K)，绝热也要显式填零，左右按实际输出顺序判读。恒载下分等步
后向欧拉解集总热容和各向同性导热，三角面一致积分，保留两侧独立温度。
末态按单元均温重解静力平衡，共节点位移连续，跨体也按粘结处理。历史保留
投影位移，静力更新不延续速度或预载记忆，内界面不滑移。合成例 A 区外加
1 J，B 区向 A 区传 2.442245 J。查各材热账与界面方向，另验网格和时间步。

### Archive edits and wear / 改形与磨损逐次存档

```sh
os-physics --example analysis/partition_history > edit.json
python -m os_physics.segment_store start edit.db edit.json --analysis partition_history --source synthetic --revision demo --budget 1 > one.json
python -m os_physics.segment_store resume edit.db --revision demo --from-report one.json
python -m os_physics.segment_store replay edit.db --revision demo
```

Use the same commands with follower_wear and fresh files. Each schedule
line is one edit object or one nonempty array of wear steps. A record
includes one local history entry, the rebuilt mesh and fields for restart.
Wear carries pending volume and directions. Read history/0/ledger/slip_J
per batch. Partition totals are local. To reconstruct lifetimes use
hc.material_history on the concatenated history entries.

```python
from os_physics import history_compare as hc
a = dict(path="edit.db",material_point="first",generation=1,
         site="base",field="temperature_K",unit="K",audit_indices=[0])
print(hc.compare(a,a)["left_integral"])
```

This self-check integrates 302.111111 K s. Use another mesh with the same
body, material, location and generation or a registered JSONL sensor with
its own offset_s on the right. Between successive edits interpolate from
the previous after value to the next before value. No duration belongs to
a jump. An absent point breaks the trace. Omit generation to include all
lifetimes separately. Generation numbers are local, so verify the physical
identity. For interval meters the first edit has no preceding time span.
audit_indices binds selected committed SQLite records to the comparison
checkpoint and rechecks those records outside the row budget on resume.
It cannot detect changes elsewhere or authenticate the original. Use
audit=True for full decoded prefix checks. Keep journals static.

同样可用 follower_wear，另取新文件。外部计划每行一个改形对象或非空
磨损步数组。每条只含本次历史与续算状态，磨损延续方向和待切体积，
分区总账按次输出。连接各条 history 可重建材料代次。自对照积分
302.111111 K s。右侧可换同体、同材、同位置和代次的另一网格，或带
独立 offset_s 的已配准 JSONL 测量。上次改形后到下次改形前线性插值，
跳变无时长，失联不跨接，不指定代次则分别计入各代。代次身份须外核。
首次改形无前置时段。audit_indices 在预算外复核指定已提交记录，不能
发现未抽中改动或认证来源。完整已读前缀复核用 audit=True，文件须静止。

### Resolve readings inside a contact interval / 接触步内读数

```sh
os-physics --run-example analysis/line_cycle --fields steps/4/reservoirs/1/temperature_K
os-physics --run-example analysis/pulse_swept --fields steps/0/slip_J
os-physics --run-example analysis/partition_contact --fields history/1/interval/contact_J
```

The [finite reservoirs](docs/return_tanks.md) end at 291.391644 K on
the right. The [moving patch](docs/hot_modes.md) dissipates 2.397068 mJ.
The [partitioned support](docs/follower_solid.md) receives 48 mJ across
both sides. These are separate synthetic cases.

```python
from os_physics import examples, segment_store as store, history_compare as hc
j = examples.load("analysis/partition_contact")
store.create("contact.db",j,analysis="partition_history",source="synthetic",revision="demo")
store.advance("contact.db",revision="demo")
a = dict(path="contact.db",material_point="base",field="temperature_K",unit="K",site="base")
print(hc.compare(a,dict(a,contact_samples=True))["peak"])
```

The two edit endpoints miss 0.09773 K at 0.5 s. contact_samples inserts
accepted follower substeps using the pre-edit tetrahedron and its own
material temperature trace. The final substep is already the left limit.
Other intervals still use the two endpoints. Even an identical mesh
can smooth nodal data on projection. Here max_edit_jump is 0.615893 K
(#2689). Compare external readings against the correct side of an edit.

三个独立合成例依次为右箱末温、随动斑滑功和双侧合计摩擦热。
contact_samples 按改形前单元及该材料独立热迹插入随动子步，末子步
已计入左极限，其他区间仍取端点。只看端点在半秒时漏掉 0.09773 K。
相同网格投影也可能平滑节点值，本例最大跳变 0.615893 K，外测须核对
改形时刻的侧别。

### Which wear probes survive? / 磨损后测点是否保留

```python
from os_physics import examples, segment_store as store, history_compare as hc
job = examples.load("analysis/follower_wear")
store.create("wear.db",job,analysis="follower_wear",source="synthetic",revision="demo")
store.advance("wear.db",revision="demo")
for z in (.015,.01):
    probe = dict(path="wear.db",site="pad",unit="K",field="temperature_K",
                 body="shoe",wear_material="pad",location="nodes",point_m=[.005,.005,z])
    print(hc.compare(probe,probe)["compared_s"])
```

In material coordinates the interior point lasts 2 s from the first
accepted sample. The original surface lasts 1 s. Each batch uses its
incoming mesh and the updated mesh after cutting. Interpolate temperature
or elastic displacement to the last pre-cut value, resume from the
projected value only for retained points. A removed point cannot resume.
Use a separately registered JSONL trace or a second wear mesh as the other
side. Registration and material identity remain the caller's responsibility.

自首个接受样本起，材料坐标下内部测点覆盖 2 秒，原表面仅 1 秒。
逐批使用切前网格与切后重建网格。温度或弹性位移插值到切前，保留点
从投影值续接，被切点终止。另一侧可用另网格或独立时钟的 JSONL。
须外核配准和材料身份。

Run `python benchmarks/wear_mesh.py` with the installed package. Rotating
the shoe and left rail meshes about their centres changes the diagonals.
Both original faces disappear after 1 s of observations. The largest
temperature difference across the four probes is 3.2631 µK. This compares
discretizations with synthetic two-sided coupons. It supplies no accuracy
bound. 双边合成磨损例绕中心转网格改变对角线，四点最大差 3.2631 µK，
两原表面都只覆盖 1 秒。该差值不能当作误差界。

### Compare fixed-beam drift from asynchronous archives / 异钟存档的固定束漂移对照

```sh
python benchmarks/archive_monitor.py trial
python -m os_physics.archive_monitor trial/study.json > readings.json
```

Install first and use a new directory. In Python call archive_monitor.compare
with the exported arguments or expose for one design. Each draw shares two
history_compare point inputs across designs. Supply translation of pivot_m in
metres and a rotation vector in radians, registered to the initial frame.
Use P1 field_store.stream import_contact archives in base coordinates. The
external base moves the loaded mesh once for optical tracing only. Gravity,
inertia, contact and heating are not recalculated. Use separate solves for
changed loads. Inspect source, revision and site registration independently.

Within each simultaneous shutter, interpolate displacement and both base
vectors on the union of clocks, including shutter edges. Integrate linear
photocurrents and moments. The base-only reading plus mount_rigid_rad plus
shape_contribution_rad reconstructs the full angle when all three exist.
end_pose includes the base, relative datum fit and residuals. Mean shear
and anchors use linear interpolation in mount axes. Split slip energy at
constant rate per contact step. Check step refinement at slip transitions.
Keep files static. Set keep_knots to false to omit the per-window clock
list. The streaming integrator holds adjacent field states, one interval's
trace cache, accumulated signals, contact vectors and final face poses
per window. Overlapping windows use their own shutter edges. Missing
time, a base jump inside a window or a miss leaves its angle unavailable.

Compare two-axis drift from reference_index, or omit it to use an absolute
target_rad (default zero). risk gives lower and upper weights of any window
exceeding limit_rad, treating missing errors as possible failures. In the
synthetic example, both feet share conductance 250 or 2000 W/(m² K) with
weights ¼ and ¾. At an illustrative 6 µrad drift limit the post exceeds
in both draws and direct mounting only in the first. The post has smaller
absolute errors from zero in all six comparisons. No measured probabilities
or continuum error bounds.

先安装，另建新目录。每次联合抽样共用两条异钟记录，平移以支点为准，
转角为初始坐标系旋转向量。按各自偏移配准，取双面同窗和各钟并集，
插值基座向量与一次元位移。基座运动只在光学追迹时施加一次，不回算
重力、惯性及接触。另核实测点身份、来源和模型版本。电流及一阶矩线性
积分，基座、安装刚体增量和残余面形贡献可逐轴相加。切簧锚点和剪应力
在安装系线性求均，滑功按步内匀速率分摊，须查切换步长。静止库只读，
按相邻场逐段积分，重叠窗独立截取。各窗保留信号、接触向量及末端面位姿，
keep_knots 设为 false 可仅存采样数，省去随时间增长的时刻表。缺测、窗内基座突跳或漏光使该窗读数未决。

合成例首窗作零位，接杆与直装在低热导下最大漂移为 8.783 与 8.066 µrad，
高热导下为 6.181 与 4.177 µrad。按示例 6 µrad 门槛与假设权重，任一窗
超限的风险分别为 1 与 0.25，缺测按可能超限给上下值。若关心对零的绝对
指向误差，接杆六次均较小。门槛和概率由使用者给定，未做实测验证。

### Check two independently sampled detectors / 双面异钟观测复核

In the archived mount example, add observed to a design's input alongside
path. Each current and shift is a history_compare point specification,
including path, field, site and unit, with optional mask, offset_s and
max_gap_s. For example, build one detector with

```python
def plane(path,site):
    return dict(current=dict(path=path,site=site,field="photocurrent",unit="A"),
                shift=dict(path=path,site=site,field="xy",unit="m"))
observed = dict(near=plane("first.jsonl","near"),far=plane("second.jsonl","far"))
```

Register shifts relative to the reference spots in the same transverse
axes. Use nonnegative current. Each channel can have its own file and
clock. Integrate current times shift as a quadratic on the common linear
pieces. Require complete coverage and the detector's mean-current threshold.
validation reports absolute predicted minus observed angle RMS (vector
norm, equal paired window weights). A missing observed signal never
changes the simulated risk. Check paired counts. A common origin and
independent calibration remain external requirements.

Optional dwell_s in compare requires ordered nonoverlapping windows.
settling gives the earliest opening of a contiguous passing suffix of
at least this duration through the last shutter. Missing simulated angles
interrupt confirmed_s but can pass for possible_s. Neither crosses a gap
between shutters. These are window averages only.

各设计可在 path 旁加 observed。近远面分别给电流与相对参考光斑的双轴
位移，四条通道均可异钟，沿用 history_compare 的路径、单位、测点和掩码。
公共分段上精确积分两个线性插值量的乘积。全窗覆盖且平均电流达标后
核对绝对角，按配对窗等权取向量均方根。观测缺失不改变模拟判定。合成
电流与位移同步从零线性升至 1 A 和 1 µm，得到 2/3 µm。需独立校准配准。
dwell_s 用有序无交叠窗判断持续达标，返回连续达标尾段最早开窗时刻。
模拟缺测打断确认，可能达标时允许缺测，两者均不跨空窗。仅判断窗均值。

### Compare inertial archives / 惯性系同窗复核

```sh
python benchmarks/dynamic_mount.py run
python -m os_physics.archive_monitor run/study.json
```

Each design can supply pulse (a solid_pulse, event_pulse or event_stream
journal path) and named faces. Use the journal clock. Base motion is
included once. Invalid branches and jumps within a shutter still stop
the calculation. For incremental work call segment_store.expose with a
positive budget in committed rows. Pass the returned checkpoint back
until exposures arrive. Maintain an immutable trusted prefix. The digest
checks the request, state and boundary, without authenticating older rows.

For a contact path use stage={case, name, offset_s} in place of both base
channels. Supply a stage_motion case and register the undeformed mesh
at zero travel. Travel sums through the named carriage, whose elastic pose
is applied about its centre. This small-angle optical replay omits inertial
feedback to the mount. For partition_history use path plus partition with
index, faces (body, material, face triples) and named face/datum observations.
See tests/test_dynamic_mount.py. One interval uses saved current positions
and separate material temperatures, from the first saved substep to the
last before the next edit. Rebind after each edit.

Replace draws with levels mapping ordered mesh or time labels to paired
draw lists for refinement. Keep the physical inputs and draw order fixed.
The differences include movement of the reference shutter and risk bounds.
They do not bound continuum error.

合成接杆与直装各自热预载后施加同一基座加速度。以首窗为零，第二窗
两轴漂移分别约 (0.294, −0.062)、(−10.062, −16.096) nrad。将
dynamic_mount.build 的 subdivisions 从 1 改成 2，步长 2 降至 1 µs，
模长变化约 −0.009 与 +0.088 nrad。levels 依次给同源网格或步长的
配对抽样，保持顺序和输入。差值计入零位变化，不能当成误差上界。

pulse 指向脉冲或事件库，直接用惯性系面形，拒绝叠加基座。曝光积分可
按正整数 budget 分批读取已提交行，回传 checkpoint 续算，须信任静止
前缀。普通接触库可用 stage 指定台体工况、名称及时间偏移，网格配准到
零行程，累加名义行程并绕台心施加小角位姿，不回算惯性载荷。分材库
按编辑序号 index 和材料面三元组绑定，按实际位置和独立温度读出，
只覆盖同一区间已存接触子步，改形后重新绑定。详见上述测试。

[Finite cameras on both heated film ports / 热膜双端有限像素与电子读出](docs/port_cameras.md)

### Read the physical field at a CAD selection / 由 CAD 选择回读物理场

Use export.render_registered(packet, pick, observation, index, source=...)
on a native Mech observation/1 packet, successful pick and registered
planar P1 observation. Save identity and pass it back as expected on
subsequent selections. The native packet digest detects edits, without
authenticating its origin. A changed assembly pose, instance path,
design or observation requires renewed registration. Pass the returned
scene to OS Render, then call export.render_hit(packet_from_export, hit).
The returned cad_triangle is the original packet index. The residual
is in the rigid fit's local axes. Displacement is total world motion.

With OS Mech a482689a46515df0b5a889ad36e2306480e90b82 and OS Optics
b13db29eb43cc641a0f6746c14c2733fd69b2b44 installed, put OS Render
384662c9032a7df960c348c378fb44886edcee73 on PYTHONPATH with its
Python dependencies. Run python -B benchmarks/instrument_loop.py and
python -B benchmarks/registered_render.py.

按上述提交安装 Mech、Optics 和 Render 依赖。原生拾取须通过观测包摘要、
三角形重心坐标和完整平面覆盖核对。保留 identity，下一次以 expected
传入，装配位姿、实例路径、设计或观测改变时重新配准。Render 查询
回传原三角形序号、世界总位移、扣刚体后的局部残差和可用温度。合成
立方体同一重心处，显示倍率 1 与 100 均得 306.227795 K 和 x 位移
1.258639 µm。摘要只核内容一致性。

### Pause inside implicit film heating / 膜堆热迭代内续算

```sh
os-physics --example analysis/hot_backing > stack.json
python -m os_physics.heat_iterations stack.json --budget 1 > first.json
python -m os_physics.heat_iterations stack.json --budget 100 --previous first.json > next.json
```

Use hot_etalon.advance(case, budget=..., checkpoint=...) until complete.
Each page reports only newly accepted steps and their absorbed_J. Sum
pages once. The checkpoint holds the last accepted and next trial
temperatures, time and iteration, bound to the supplied case. Preserve
the same runtime and revision. Only the final page emits final_unit_response.
One budget unit includes the entire optical solve and thermal update,
including any inner cavity rounds. The segment journal still stores
whole accepted thermal steps.

预算按光场和热场联合外迭代计，包含全部腔内往返。每页仅返回本次
接受的步骤和吸收能量，勿重复累计。断点记录原工况摘要、上次接受
温度、试算温度、时间和迭代序号。保持环境和版本不变。示例第一页
未接受时间步，再迭代两次完成，吸收约 20.358 µJ。原收敛门槛和步内
迭代上限跨页有效。分段库仍以整步提交。

### Replay parallel cooling and stage cycles / 并联冷却与周期台体回放

```sh
os-physics --run-example analysis/parallel_cycle --fields steps/0/port_in_m3/0
os-physics --run-example analysis/stage_cycles --fields last/motion/samples/1/pose_m_rad/0/0
```

Both synthetic cases support project.record and project.replay. See
[parallel cooling](docs/parallel_cycle.md) for the compiled common solid
and full-pipe manifold assumptions. The [stage](docs/stage_stack.md)
analysis keeps each comparison and the last trajectory. For an unresolved
run, pass checkpoint with a larger total max_cycles. This carries the
previous phase samples, event sequence, controller queue and passing
streak across calls. Use stage_cycles.stream with save=True to obtain
the same checkpoint at any unconfirmed cycle. Keep the case, runtime
and criteria fixed. A physical restart alone begins a fresh streak.

两个合成例均支持项目记录与复算。并联例用已编译的共固体与满管集管。
台体分析保留各周期对照与末周期完整轨迹。未确认时将 checkpoint 传回，
增大全程上限 max_cycles，工况、环境和判据不变。与单独使用物理
restart 不同，断点延续同相位样点、事件、控制器队列及连续通过次数。
stream 设 save=True 可在任一尚未确认周期保留断点。

### Shared wet pickup and plunging return / 同口双向交换和落水射流

Extend a same_port entry below with lane_fraction (positive area shares
per branch summing to one), mix_area_m2 (total downstream plume area at
least the nozzle area), air_ratio (nonnegative limiting air/liquid volume
ratio) and gas_R_J_kgK (specific gas constant). Example from an installed
environment with tests on PYTHONPATH, outside the source tree:

~~~sh
python -c 'from test_manifold_lanes import lanes; import json; print(json.dumps(lanes()))' > lane.json
python -m os_physics.parallel_cycle lane.json > out.json
python -m unittest test_manifold_lanes
~~~

Each lane spends its own velocity head in either direction. Wet flows
can oppose each other. Withdrawal losses leave the system. A primed
downcomer recovers lift until exposure. When dry, pump against the lift
h to the immerse_m3 level and return at v² = (Q/A)² + 2gh. The fall
share 2gh/v² multiplies air_ratio. Gas captured at tank conditions
separates immediately without net transfer. At impact momentum flux F,
a uniform plume occupying its share S of mix_area_m2 can carry mass
flow √(ρSF). After subtracting jet and gas mass rates, positive excess
entrains liquid. With overturn_m3_s this replaces jet_entrainment in
the two-layer exchange. Inspect gas_network for gross lane flows,
fall_work_J (already in jet_heat_J), launch and impact impulses,
air_recirculated_kg and plume_exchange_m3. Synthetic, quasi-steady,
with calibrated spreading and air uptake. No bubble residence or waves.

在下节同口配置中增设各支路正面积份额 lane_fraction（和为一）、总扩散
面积 mix_area_m2（至少等于口面积）、夹气极限体积比 air_ratio 和气体
比气体常数 gas_R_J_kgK。湿润时分道双向耗散，抽吸损失外排。露口后
克服至再浸液位的升程，落差功在回热内只计一次，按落差占冲击动能
份额夹气并立即脱气。按冲量流和扩散截面扣除气液质量流量后求卷吸，
配合有限翻混时取代 jet_entrainment。气泡滞留和波动未建模，须标定。
合成对流例 1 ms 同口抽出约 3.975 µL、回入 3.606 µL。

### Return through an exposed pickup / 露口后的同口回液

In manifold.slugs set same_port to two entries, each null (separate
submerged return) or an object with positive area_m2, density_kg_m3 and
seal_flow_m3_s. While exposed the pickup blocks withdrawal and all branch
returns share that tank's nozzle. At return flow Q the required extra
pressure is ρ(Q/A)²/2. The remaining fraction max(0,1−Q/seal_flow_m3_s)
of the float gas bypass stays open. The independent tank vent stays
unchanged. gas_network.tank_conductance_J_K_s_Pa reports stroke means.
jet_impulse_N_s integrates ρQ²/A into each tank. jet_heat_J integrates
jet power into the return before top-layer mixing and jet_entrainment.
It is part of resistance_J and excluded from rejected_J and liner routing.
At immersion the original submerged model resumes. This reduced valve
law neglects free fall, gas carry-under and wave motion. Calibrate it
and the entrainment ratio separately.

same_port 逐箱给正喷口面积、液体密度和封气流量，null 沿用独立淹没
回口。失封后禁止抽液，汇合回流按速度头增压，浮阀气导随流量线性
减至零。表中气导为步均值。射流冲量逐箱积分，动能计入总损失并在
上层卷吸前回热，不再外排。再浸后恢复原模型。忽略自由落差、夹气
和波动，气导与卷吸均须标定。按下节安装及路径运行合成例，约
7.978 ms 露口、20.538 ms 复位，回热 454.47 µJ。

~~~sh
python -c 'from test_manifold_nozzles import nozzle; import json; print(json.dumps(nozzle()))' > nozzle.json
python -m os_physics.parallel_cycle nozzle.json > nozzle-out.json
python -m unittest test_manifold_nozzles
~~~

### Moving end columns and vent admission / 端柱惯性与动态进气

On a motion branch add attached with a positive stub_m3 (effective
flooded entrance volume at **each** end), velocity_m_s (one rightward
speed when full, otherwise two speeds positive **into** the line) and
admissions (a queue of extra vent objects using the vents schema).
The stubs add inertia only, with no additional swept heat capacity.
Initial gaps, vents and detached speeds may all be empty. Command
admit_m3 inside attached liquid or exposure_taps_m3 on a full line
consumes one charged gas stub, already connected to the plenum at its
assigned conductance. Each daughter inherits the splitting velocity.
Opening from rest needs positive relative acceleration. The vent follows
the new gap. It keeps its dead volume when liquid reconnects.

The moving mass m obeys m du/dt = A Δp − ρ A max(u,0) u at an open end,
including hydrostatic, valve, header and nozzle effects in Δp. A full
line uses |u| in place of max(u,0). Each tank crossing dissipates half
the transported mass times speed squared in addition to line resistance.
Inelastic reunion conserves axial momentum including the end stubs.
A closed valve, empty seat or exposed pickup arrests prohibited motion
at the **start** of the following stroke. Inspect gas_network for
column_stop_N_s, column_exchange_loss_J, column_impulse_error_N_s
(in branch then end order), capture_J including stops, and net support
impulse positive to the right. Resolve short reversals and thermal steps
separately. No water hammer, cavitation or transient gas-feed inertia
within the moving-column solve. See [separate pressure waves and
tank bubbles](docs/flow118.md) for frozen-state acoustics and gas retention.
独立小扰动波动与罐内夹气见链接，慢变端柱未双向耦合。

倾斜支路可选 attached。stub_m3 为两端各自的等效入口惯性容积，不增
换热容积。velocity_m_s 满管给向右一项，否则给双端向内两项。
admissions 为预充气支管队列，格式同 vents，初始即与共腔按气导相连。
满管可从空隙表起步。指令在端柱内或露口在满管时按序接通支管，
子柱继承速度，静止开隙需相对加速度为正。吸入静液、排出随流动量，
每端按过流动能计耗散。重接按含端管的质量守动量。阀关、排空及露口
在下一步起点制停禁止方向并计支承冲量与损失。未解水锤、气蚀或气路
惯性。合成对称算例约 47.571 ms 换向、72.708 ms 接回，耗散
654.408 µJ。仓外非编辑安装，按下节设置测试路径。

~~~sh
python -c 'from test_manifold_columns import column; import json; print(json.dumps(column()))' > column.json
python -m os_physics.parallel_cycle column.json > columns-out.json
python -m unittest test_manifold_columns
~~~

### Inclined liquid plugs / 倾斜冷却支路的孤塞

From a noneditable installation outside the checkout, add its tests directory
to PYTHONPATH. All cases below are synthetic.

~~~sh
python -c 'from test_manifold_inertia import collision; import json; print(json.dumps(collision()))' > pair.json
python -m os_physics.parallel_cycle pair.json > pair-out.json
python -m unittest test_manifold_inertia
~~~

In manifold.slugs add a motion list, one entry per branch. Use null to
retain the horizontal common-pressure model. Without attached, start with one
or more gaps. Supply area_m2 (constant bore), rise_m (right minus left,
left datum zero), density_kg_m3, linear drag_per_s and velocity_m_s
for each detached plug in order, positive to the right. Each vents entry
describes a gap with positive dead_m3, gas_Pa, gas_K and nonnegative
conductance_J_K_s_Pa to the plenum. A vent follows its gap then retains
its dead volume after closure. Gas arrays order tanks, vents, plenum.
Without attached, only preinstalled gaps are supported here.

The detached mass obeys axial pressure force, gravity and viscous drag.
By default attached columns retain quasistatic hydraulics with a moving hydrostatic
head. Free plugs merge inelastically. An end capture arrests the plug
and passes its momentum to the support. Inspect gas_network for signed
impulse_to_support_N_s by branch and quadrature impulse_error_N_s
by incoming plug. Branch losses include drag and capture, routed by
loss_to_liner over the accepted interval. branch_potential_J and
kinetic_change_J include changes only. Check event and thermal step
resolution. No water hammer, surface tension or entrapped bubbles.

manifold.slugs.motion 逐支给定，null 沿用水平等压模型。倾斜支路从
左端零高程起按均匀截面、全长高差、密度、线性阻尼和孤塞向右初速
求解。每个初始气隙配独立死容积和通往共腔的气导，闭合后保留死腔。
气体表顺序为双箱、气隙引管、共腔。未配 attached 时不支持中途再进气。
默认端柱准静态，孤塞沿程换热，自由碰并守动量，接回时支座接收冲量。
阻尼与捕获耗散按支路分热，本步内摊入壁面。合成例约 16.713 ms 碰并、
132.890 ms 接回，另有封闭绝热气室独立数值对照。须核事件和热步，
未模拟水锤、毛细和夹气。原换向和湿润误差保留于 #2781、#2714。

### Keep the mounting surfaces during refinement / 加密时保留安装面

```sh
python benchmarks/dynamic_mount.py --levels meshes
python -m os_physics.archive_monitor meshes/study.json > comparison.json
```

gmsh.refine accepts the same tagged linear ASCII input as gmsh.read.
It returns fresh text, original element tags keyed by new element tag,
edge endpoints keyed by midpoint tag, and both sets of surface measures.
Tags used as JSON keys are decimal strings. All incident tetrahedra
share edge nodes. Eight children per cell use the shortest central
octahedron diagonal, four triangles per tagged face retain its groups.
Update the mesh text and re-solve from named boundary data. Rebuild
indexed data separately. No transfer of forces, fields or memory by index.

For the synthetic pulse the direct mount's second shutter drift changes
from 18.982 to 11.636 nrad on spatial refinement and to 11.416 nrad on
halving the refined time step. Post drift changes from 0.300 to 0.002
and 0.003 nrad. Neither exceeds the illustrative 6 µrad. The post's
first component changes sign. See [#94](https://github.com/JunLin615/os-physics/issues/94)
before drawing conclusions from these coarse meshes.

一次四面体全局加密，每边共用中点，每单元八分，中央八面体取最短对角线，
标记面四分。返回新文本、子单元到原编号、中点到端点的对应表和前后面量。
按面组重新施载并从预载重算。索引输入另建，不按编号继承力、场或历史。
合成脉冲以第一窗为零位，直装第二窗漂移从 18.982 降至 11.636 nrad，
细网格再减半时间步得 11.416 nrad。接杆依次 0.300、0.002、0.003 nrad，
首分量变号。示例 6 µrad 判定未变，网格差不能作为误差界。

### Track surviving gauge fragments / 跟踪测区分裂与消失

In partition_history set `gauges={"pair":["bar",["A","B"]]}` to measure
the surviving part of initial exterior face group pair. Each edit clips
previous fragments in material coordinates against like-oriented coplanar
faces of the same body and material. Replaced cells, erosion and burial
permanently remove coverage. Per-material before, retained and lost areas
refer to that edit. Each retained triangle carries the initial face index
root and previous fragment index parent (initial face on the first edit).
Means integrate P1 fields over the surviving area only. A lost gauge has
null means. Fragment count may grow across remeshes. Use surfaces for
loads, supports and probes following newly exposed material.

For automatic wear transfer, when a connected patch lacks a common
outward direction, split the charts by shared child ancestry. Each old
face and all its descendants stay on one chart. Each chart still needs
a single-valued projection. Overlap and history loss are reported per
the selected projection. See tests/test_partition_gauges.py for a closed
shell and a two-material gauge.

分材改形中 gauges 以初始面名、实体和材料登记测区。逐步裁剪同材同向
共面残片，按材料列出本步前、保留和丢失面积。替换、切除或掩埋后不再
恢复。均值按保留面积积分，消失后为空。连续换网可能增加残片数。载荷、
约束和随新露面移动的探头仍用 surfaces。共边退移面无公共外向轴时按
共享子面的关系拆区，各区仍需投影单值，按投影核查覆盖与历史损失。

### Radial material columns / 径向材料柱

An inseparable automatic wear patch without a common outward axis now
tries a shared interior point of both skins. Each facet is a separate
chart. Intersections clip each old triangle against rays through the new
triangle edges. A donor can feed several facets, even across a seam.
Old areas apportion slip, wear, heat and spring loss. New areas average
spring extension before the Coulomb limit. Only matching material and
surviving partner sites carry springs. Projection change is separate
from friction heat. This requires single-valued star-shaped patches,
costs pairwise comparisons and does not model material flow.
For separate local centers, split panels and opening or closure paths see
[material histories](docs/geo118.md)。局部多核、分裂面板和开闭路径见链接。

Set an edit's `radial_origins_m={"top":[0.25,0.25,0.125]}` to choose
the origin for a named automatic retreat patch or gauge. A radial gauge
follows columns to the named rebuilt skin, including noncoplanar faces.
It measures newly exposed material along the ray. In its material ledger
retained and lost areas refer to the old skin, mapped_m2 and field means
to the new. Omit this option for stationary material fragments. Reproduce
with tests/test_partition_radial.py.

不可拆的退移面无共同外向轴时自动求新旧面共有的星形核，逐面沿射线
裁剪，允许跨缝分配。按旧面面积分摊滑功、磨损、热量及切簧损失，按新面
面积平均切簧伸长并限幅。材料或接触伙伴更换后不继承旧切簧。需径向
单值，逐对比较，不模拟材料流动。改形步可用 radial_origins_m 指定
退移面或测区的投影中心。测区跟踪同名新面沿射线露出的同材部分，允许
非共面，保留和丢失面积按旧面计，mapped_m2 和场均值按新面计。若要
跟踪原始材料残片则不指定中心。

### Audit a partner change / 核查改形换伴

At the first continued contact step, read `skin_transfer[body].routes`.
Each old/new triple identifies source face, partner body and partner
face. Old uses the stored anchor if present. New uses the receiving
contact search. A null new source face means lost source coverage,
while a null partner on a retained face means no current hit. Rows sum
donor reference area, tracked wear and slip, and historical source and
target heat shares. The target share belongs to the old interaction.
These amounts follow the source and are never applied again as fresh
heat. Carried and discarded spring energies partition the donor state
before relaxation and projection. A new partner starts without the
unrelated spring. With unchanged source reference triangles and no
chart mapping, refine old panels against the new partners directly.
A subdivided parent contributes its quadrature mean, so subpanel
gradients can be smoothed. Panel count may grow. See tests/test_partition_routes.py.

续算首步的 skin_transfer 分实体列出 routes。新旧三元组依次为源面、
伙伴实体和伙伴面，旧侧优先取存储锚点，新侧按接触搜索。新源面为空表示
源面覆盖丢失；源面尚在而伙伴为空表示当前未命中。各行累加旧参考面积、
已跟踪的磨损、滑功和两侧历史热量。旧伙伴热份额随源面记账，不向新伙伴
重复加热。弛豫和投影前的旧切簧能分保留与丢失，换伴后不挪用旧切簧。源参考三角
未变且未用投影图时按新伙伴直接细分原面板。细分按父片积分均值分配，
可能平滑片内梯度，面板数量会增加。

### Sensitivity across edits / 改形前后灵敏度

Run `python -m os_physics.partition_response response.json` or
`partition_response.solve(**job)`. Supply complete partition_history
inputs nominal, plus and minus at p, p+h and p−h and positive step h.
Use joint on every advance with fixed quadrature (split off). Keep the
same time grid, constraints, mesh connectivity and contact branches.
Provide consistently registered perturbations of one scalar parameter.

Each signed replay redoes material and spring transfer and applies one
nominal joint Jacobian solve per accepted endpoint to the residual change
at fixed endpoint state. It carries the corrected state into the next
step. The centered derivative includes support reactions and discarded
spring energy per parameter unit. Check replay residuals, vary h and
compare independent full solves. Only selected branch changes are checked.
linear_openings estimates elapsed time within an edit by a linear gap
root between consecutive accepted samples on the same target facet. It
does not split the heat step or find hidden openings. Storage grows with
the sum of the step Jacobians.

给出同一参数的标称、正负扰动三份完整输入及正步幅 step。各段用 joint、
固定样点和相同时间网格、约束、网格拓扑与接触分支。每步在标称末态
重算扰动残差，用标称联合雅可比修正一次，再沿改形和切簧历史向前传递。
按参数单位给出反力与切簧损失等导数。需核对回放残差、扰动步幅和完整
重算，分支检查有限。开离时间仅在同一目标片相邻样点之间按间隙线性
插值，未拆热步，可能漏掉步内短暂开离。复算见 tests/test_partition_response.py。

### Split a thermal step at lift-off / 开离时拆分热步

In partition_history use follower `release_heat=true` and
`opening_time_s=1e-10` (choose a positive time tolerance in seconds)
with fixed sites. See tests/test_partition_open.py. Repeated solves
from the edit checkpoint bracket the first detected opening among
negative-to-nonnegative gaps with the same partner and target facet.
At the open end of the bracket the preceding thermal step still uses
the closed-side conductance, releases the old spring heat once and
reports the new reaction. The remaining interval starts from this state.
Check opening_root.bracket_s, end_gap_m and the per-step residuals.

Root trials and event endpoints use staggered correction without a joint
Jacobian. Other steps retain the requested solver. Replaying prefixes
can be expensive. This needs isolated, resolved crossings. Interior
excursions and changes of facet or partner can go undetected. Panel
splitting and partition_response sensitivity do not use this option.

分材历程在固定样点下同时指定 release_heat 和正的 opening_time_s
秒容差。从改形断点重复求解，在同一伙伴同一面片的负间隙变非负时
包围最早检出的开离。取包围右端为热步终点，保留闭侧热导，释放一次
切簧热并重算反力，再从此状态继续。核查时间包围、末间隙和残差。
试根和事件端点用交错校正，无联合雅可比，前缀重算成本较高。需可分辨
横穿，可能漏掉步内短暂开离、跨片及换伴，不与分裂面板或变分回放混用。

### Drive a seated instrument from a stage / 台体驱动已就位的仪器

```python
from os_physics import examples, project, stage_base, solid_pulse
mount = project.run(examples.load("workflow/hot_readout"), "workflow")["steps"]["pulse"]["case"]
del mount["segments"]
from test_stage_servo import carriage  # tests on PYTHONPATH
pulse = stage_base.build(stage=carriage(), name="X", mount=mount)
steps = solid_pulse.solve(**pulse)["steps"]
```

Use python -m os_physics.stage_base job.json --solve with the same arguments.
Omit --solve to write solid_pulse input for segment_store. Register the
mount at the initial pose, at rest. Two constant acceleration holds match
each stage sample's change in position and velocity about the stage centre,
including upstream travel. Optional loads gives one dict per interval
(fixed, loads_N, power_W). Refine output times to resolve fast changes.
Small rotations, one-way inertia, no feedback of mount reactions to servo.

For archive_monitor.expose, partition={"bindings":[...]} takes consecutive
index, faces and observations dictionaries as in test_dynamic_mount.
Each binding identifies the same instruments on its own mesh in common
material coordinates. Rebuild older journals to include initial positions.
Repeated times in knots_s are left and right limits. Each jump takes zero
time. A gate uses its first reference spot and reports its final mesh pose.
A missing interval still invalidates the reading.

台体初态静止，安装网格已经就位。每段两次恒加速度匹配台心平移与小角
转动、速度及上游行程，合成临界阻尼台在 1 ms 约移动 341 nm。基座
惯性进入实体方程，台体未反向受载。分材库逐段显式重绑同一测面，材料
坐标须统一。重建旧库以保存段初位形，改形瞬间双侧分别积分，首段参考
光斑作零位，末姿态在末段网格上。未覆盖时间不补齐。

[Moving hot cameras / 随动热膜双端曝光](docs/port_cameras.md) ·
[Shared jacket vents / 共用夹套露口](docs/parallel_cycle.md) ·
[Partition retreat / 分材退移](docs/follower_solid.md) ·
[Stage switches / 台体切换](docs/stage_stack.md)

### Condition paired mount choices / 联合更新安装选型

After the meshes example, save this synthetic observation as data.json
and run python -m os_physics.mount_posterior levels.json data.json where
levels.json is the archive_monitor output for meshes/study.json.

```json
{"source":"synthetic","level_prior":{"coarse":0.2,"mesh":0.3,"time":0.5},"observations":[{"design":"direct","window":1,"delta_rad":[-1.1e-8,0]}],"covariance_rad2":[[9e-18,1e-18],[1e-18,9e-18]]}
```

mount_posterior.condition takes the report's results and these keywords.
Pair the same physical draws in order across levels. Specify a positive
definite Gaussian covariance in observation order (u,v per row, including
shared reference uncertainty). Missing calibration predictions stop the
update. Other missing shutters widen risk and settling CDF bounds.
Minimum peak error shares split exact ties equally. A robust risk winner
requires strict separation of failure probabilities. Level priors express
alternative models and are independent of draw priors. They cannot
establish convergence or bound discretization bias.

联合高斯观测按每窗 u、v 排列，协方差包含共享零位。各层必须按相同
顺序配对同一物理抽样。示例后验层权重约为 0.000287、0.31977、0.67994。
接杆峰值较小，两案均通过原 6 µrad 门槛，按失败风险无法唯一选型。
若启用 dwell_s，另报确认与可能沉降的累计概率。层权重是示例假设，
不能用来证明网格收敛。#94、#78 的差异仍须单独评估。

### Resume optical round trips / 光场往返断点

```sh
os-physics --example analysis/hot_backing > stack.json
python -m os_physics.heat_iterations stack.json --rounds --budget 1 > one.json
python -m os_physics.heat_iterations stack.json --rounds --budget 500 --previous one.json > rest.json
```

Use hot_etalon.advance(case, rounds=True, budget=..., checkpoint=...).
One unit advances all layer screens once, or one external cavity return
when lateral propagation is disabled. Nested solves preserve the external
incident field, both internal wave directions and their counters. A final
screen solve also preserves the converged cavity ledger. Geometry and FFT
operators rebuild on each page. Use the same mode for every page.
Only accepted thermal steps contribute absorbed_J.

合成例首次推进一轮，续算 44 轮，吸收 20.358 µJ。启用横向传播时
预算按内层散射轮计，否则按外腔往返计。每页重建算子，保存双向复场、
外腔入射或已收敛功率账。断点大小随场和切片数增长，不在单次 FFT
中暂停。热步未接受时不计吸收能量，续算时勿切换预算单位。

### Return support impulses to a moving carriage / 台体与实体双向反馈

Use the same fresh stage_base job with `python -m os_physics.stage_reaction job.json`
or `stage_reaction.coupled(**job)`. Start the clock at zero. Exclude the solid
from the stage mass and payloads. Apply external solid loads (including its
own weight if needed) explicitly through loads_N. All restraints, stops and
foundations ride on that carriage. The initial seated stage excludes the
new reaction. Use motion.initial for an independently prepared equilibrium.
Initial velocity includes nominal travel and the stage twist. Displacements
are changes from that starting pose.

Each interval solves for one held centre force and moment after seating
(motion.wrench_N_Nm, xyz then xyz, one row per stage). Two acceleration
holds reproduce the endpoint kinematics. The opposite impulse follows from
applied loads minus consistent-mass inertial momentum change, including
restraint switches. Moments use reference arms in the small-angle frame.
Inspect intervals[].residual_N_Nm and refine the original time grid.
Impulse matching does not guarantee energy matching or resolve impulsive
collisions. The inner solver's max_calls option limits function evaluations
apart from Jacobian construction and the final check.

台体采样、控制器采样与延迟送达分段，发现台体或导轨事件后用原三次
行程缩短区间重解。event_s 内的端点事件不再拆步。未检出事件、实体
内部接触根和瞬时冲击时间不保证对齐。每原区间一份恒载，可在边界
改约束。输出 pulse 为连续实体历程，intervals 含每段台体状态与反力。
本入口不接外部重启、内嵌读出和单向变分。合成核对见
tests/test_stage_reaction.py，1 kg 台体带 1 kg 实体，初速 0.1 mm/s，
与双倍质量的解析阻尼振子比较。单向 stage_base 也可带初速。

At an original command boundary add, for example, this load option

~~~json
{"impact":{"indices":[0],"restitution":0.5,"gap_tolerance_m":1e-14,
           "stage_fraction":0.3,"weights":[0,0,0,1]}}
~~~

Give explicit motion.initial and stage thermal capacity. First apply any
external impulse, then impose frictionless normal restitution on the
selected seated solid stops (zero-based indices, independent normals).
The unilateral solve uses the coupled consistent mass. Check closing
velocities, contact impulses, loss and heat in intervals[].impulse.
The lumped stage and solid nodes receive the heat before integration.
Use nonnegative unit-sum weights. Thermal strain changes from this jump
are outside the instantaneous kinetic ledger. Brake forces are finite:
they carry no impulse and select a new branch after the velocity jump.
A frozen preload tangent contributes tie inertia and heat capacity.
Check pulse.invalid_since_s. Moving restraint capture is excluded.

在原指令起点指定同时碰撞的限位编号和间隙容差。先施加外冲量，再按共同
恢复系数解非负法向冲量。分热比例给台体，余量按节点权重分给实体。
须显式台体初态和热容。制动力有限，速度跳变后重判粘滑。预紧采用冻结
切线，包含拉杆惯性和热容，不含运动约束捕获。跳温热应变另核。合成例 tests/test_stage_impact.py 中双惯量解析接触冲量
1.3125 mN s，动能损失 4.176136 µJ。

For automatic isolated impacts, move impact to the top level of the
stage_reaction job as auto_impact, omit indices and use positive
restitution. The first interval starting on the compressed side of
a bracket applies the reset to seated nodal stops before continuing.
The command boundary sample is pre-reset. At a final boundary extend
the schedule to observe the jump. Refine event_s and max_exchange_s.
The gap tolerance limits overshoot, with a small penalty contribution
inside the bracket. Same-side excursions between samples can escape
detection. Avoid sustained contact and rebound accumulation.

自动模式见 tests/test_stage_auto.py 的 automatic()。同一时刻外冲量
优先，恢复系数大于零。上页末点保留碰前态，下页首区间按压入侧和闭合
速度施加冲量与分热。检查 impulse.indices、solid_bracket_s、功热残差
和预紧有效时刻。超出 gap_tolerance_m 时拒绝。两次采样间可能漏根，
须加密交换步和事件容差。仅支持节点限位，不适用持续接触。

### Map mechanical, thermal and sampled states / 热机与采样状态周期映射

Run `python -m os_physics.stage_return state.json` with the synthetic
input returned by tests/test_stage_state.py function state(). Use
full_scales to assign positive units to every active coordinate group,
or scales to select scalar paths. The full option expands all stage poses
and velocities, free relative coordinates and velocities, nodal temperatures,
stage stored_J, motor winding_J by servo name, commands_N and delayed held_N.
The last two are post-sample initial controller values in motion.initial,
one row per queued sample from oldest to newest, columns in sorted servo
order. For a nonzero extra_delay_s, give the held vector separately.
Stored energies are relative to the stage thermal reference initial_K.
Explicit energy seeds require power_W (defaults to zero for full_scales).
Use constant restraints, optionally frozen preload and memoryless
brakes. Use zone_J for [local temperature fade](docs/dyn118.md).
No cumulative wear fade, brake tracks or active face memory in full coordinates.
For a preloaded solid, mount.initial.temperature_K selects the actual
initial temperature independently of the preload datum thermal.initial_K.

全态模式 full_scales 按组给尺度。队列取起点采样后状态，从旧至新，
列按伺服名排序，额外延迟时另给当前保持力。台体和绕组初始储热相对
初温计。固定约束，可带冻结预紧及局部热区制动温衰。每个方向正负各完整重算一次，
输出从首态到各轮末态的矩阵。仅比较事件顺序相同的轨迹，检查双侧差，
半径与增益不能证明非周期轨迹的稳定性。22 维合成例另核热桥温差与队列移位。

### Continuous reduced-stage reference / 降阶台体连续参考

Run `python -m os_physics.stage_continuous reduced.json` with the
reduced() input from tests/test_stage_continuous.py. In translational
coordinates q (m), give mass, stiffness and damping matrices and one
held force vector per interval. Each row G of normals defines depth
G q − gap. Positive depth adds G transpose times stiffness times depth
to restoring force. Supply direction entries with the shape and units
of the corresponding inputs per unit perturbation. Keep normals and
command times fixed. Each branch uses a matrix exponential and its
Fréchet derivative. The root derivative divides the negative depth
variation by the signed normal speed. Events include moving-root
variations, samples report fixed-clock variations.

合成双惯量连续解按实际限位面求根。首闭时移 −48.03966 µs/N，
150 µs 实体相对位移变分 106.55795 nm/N。独立核对见
tests/test_stage_transfer.py 的 reference。保留 #2779 离散差异。
默认平动、线性分支、连续罚力和孤立横穿。
每个扫描段同一面多次过零或相切可漏检，须加密 scan_s。
不从完整台体自动提取降阶矩阵。

For isolated rigid rebounds supply restitution per row in (0,1] in
place of penalty response (stops_N_m ignored, may be zero). Start
open. The impulse and kinetic loss are differentiated on the moving
surface. The outgoing field transports the variation back to the
fixed clock. Each optional controller.queue_N row is a generalized
force vector. Hold the head over one command interval, then shift
and append −gain_N_m q − gain_Ns_m v. Put all gain and queue
directions directly under direction. See tests/test_stage_hybrid.py
for a two-inertia example compared with independent DOP853 integration.
For simultaneous rebounds and a single sustained rigid contact see [contact variations](docs/dyn118.md). No thermal feedback or saturation. 持续压紧及同时反弹见链接。
An event at a command edge or exceeding max_events raises an error.

可选 restitution 指定各法向反弹系数。移动触发面上求碰撞冲量和动能损失
变分，回到固定时钟后更新控制队列。audit_s 开启步内排漏，按矩阵指数
的绝对值上界估计法向加速度，无法排除多根的区间二分至指定秒数，
或累计达到 10000 次探测后停止加密。查看 uncertain_windows 中的试算
时间窗与法向编号，无审计时空表无证明意义。浮点无向外舍入，后续结果
以未漏根为前提。合成振子 6.3 s 单次扫描漏掉的两根经加密检出。

Run `python -m os_physics.structure_continuous case.json` with
structure_case() from tests/test_stage_hybrid.py. The assembly takes a
solid_pulse P1 structure, frozen initial temperature, nodal stops,
times_s and external nodal loads_N per interval. Optionally add one
translating support with unit axis, bare mass, spring, damping and
external forces. Its zero-initialized displacement precedes the free
relative_dofs in node-major xyz order. Supply options in those assembled
coordinates. The output includes the dense continuous model for inspection.

一般结构在给定初温上组装一致质量、弹性、粘性、热应变与节点限位。
可接单轴平动支承，外力做共同平移功，内热应力仅作用于相对自由度。
适合小规模连续参考，碰撞损失单列，无温度演化。合成四面体双惯量
质量矩阵首行 2、0.25 kg，次行 0.25、0.1 kg，另核独立积分。

For event_pulse closure sweeps, each projected topology interval now
uses nine interior samples to predict extrema of individual quadrature
gaps. Every candidate is checked on freshly clipped triangles. Inspect
partial_switches as well as switches. The predictor cannot certify
coverage. Refine unresolved uncertain_windows and check the trial path.

转面闭合扫描按投影拓扑窗逐积分点预测间隙极值，再实际裁剪核对。
合成例 tests/test_stage_mixed.py 中 257 等距点漏掉的局部卸载发生在
归一化时刻 0.531716 至 0.531756，合力始终存在。未决窗口仍需加密。

With sweep_curve set to closure, event_pulse returns any_loaded_s
(lower and upper duration of compression on at least one face pair)
and unresolved_pair_s (duration when some pair remains uncertain).
The second counts time even when another pair is known compressed.
Each accepted piece has steps[0].stops.closure_audit in local seconds,
recomputed after bisection. Both bounds depend on the computed
overlap windows and quadratic interpolation. A mixed pair can
remain unresolved throughout. No guarantee for continuous dynamics,
roundoff, or omitted geometry.

闭合扫描在接受步上重算窗口，将所有面片对的已知压紧区间取并集作下界，
再并入未决区间作上界。未决总时长也按并集计，可能与已知压紧重叠。
这些界仅针对计算出的投影重叠窗和二次插值。两秒合成轨迹的解析压紧
时长 0.4 s 见 tests/test_stage_mixed.py。试算窗仍保存在 sweep_trials。

### Predict another specimen / 跨试件预测

Run `python -m os_physics.experiment_posterior job.json` or use
`experiment_posterior.predict(**job)`. The experiments dictionary maps
each run name to its archive_monitor refinement report. A scenario has
an id, positive probability and choices mapping every run to [level,
zero-based draw]. This explicit normalized joint prior replaces all
marginal weights. Pair physical inputs by provenance, even if their order
differs. Supply a source description.

Each observation specifies experiment, design, window index and delta_rad
[u,v]. Targets use the same selection without data. noise_rad2 orders
the observed pairs consecutively and includes measurement correlations.
Optional factors_rad on each selection maps a latent name to two coefficients
in radians. Reuse names for shared discrepancy, e.g. {"model":[1e-7,0],
"part1":[0,2e-7]}. Change part1 to part2 for a new independent specimen.
Each name denotes one independent standard normal. The same discrepancy
law applies to every scenario. No fitting of hyperparameters is implied.

各实验可用不同时间窗和试件。预测均值与全协方差含相依离散抽样及
条件模型差异，不含未来读出噪声。component_means_rad 按情景输入顺序，
within_rad2 为各分量共同协方差。archive_only 仅重加权原始档案的风险
及沉降判定，未将连续差异重新施加到门槛。合成解析输入和跨试件协方差
见 tests/test_experiment_posterior.py。#94、#78 原误差保留，未作实测验证。

### Propagate discrepancies through all windows / 全窗差异传播

Add `paths` to the experiment job. Give a two-axis **delta** coefficient per
window for each independent standard normal, matching any observation or
target on that path. Set reference-window coefficients to zero. For example,
with the synthetic two-experiment job in tests/test_experiment_posterior.py:

```json
{"count":20000,"seed":12,"series":[{"name":"new","experiment":"b","design":"A","dwell_s":1,"factors_rad":{"model":[[1,0]],"part2":[[1,0]]}}]}
```

Each replica uses one conditional Gaussian realization across all series.
Scenario probabilities are integrated by weighted summation with common
random numbers. Pairs are lower and upper probabilities under missing data.
Inspect window_risk, any-window risk, joint any_failure and the CDF of the
start of a contiguous passing suffix at window openings. mc_se estimates
Monte Carlo standard error only. Check multiple seeds and counts, especially
for rare events. Runtime scales with scenarios, replicas, windows and factors.

在原任务加 paths，逐窗给相对基准的双轴差异系数，基准窗为零。同名因子
跨试件和时窗共享，每次抽样都按观测条件化。各情景按后验加权。缺测时
报告上下概率，空档中断沉降尾段，按各开窗时刻统计满足保持时长的尾段
起点累计概率。限窗均值，未加入未来读出噪声。抽样标准误不含模型、网格
和时间误差。合成例见上述测试。

### Read a curved assembly and illuminate a stack / 曲面装配回读与膜堆受光

Run `python benchmarks/curved_return.py` with the optional Mech, Render,
Photonics and Optics environments. Tested read-only trees in that order:

~~~
a482689a46515df0b5a889ad36e2306480e90b82
384662c9032a7df960c348c378fb44886edcee73
b5bb849debe5db9ded04f0ef9468c77a2711f36a
b13db29eb43cc641a0f6746c14c2733fd69b2b44
~~~

instrument.facets builds the reference observation for a native Mech
selection. Attach history in that node order, using physical SI motion
and pose. Node IDs denote representative CAD vertices. Verify any FE
correspondence separately. The registered trace must match the complete
oriented tessellation, modulo vertex and triangle ordering. Periodic seam
vertices within 1e-14 m share one value. Use this only on continuous skins.
The pick projection distance to the smooth CAD surface is separate from
the vertex registration error. export.render_assembly combines selections
at one time and frame. Inspect the per-object identities and pass expected
on reuse. Query by material location even when display scale changes.

export.residual_aperture takes a grid of Render hits on one locally flat
facet patch, u cross v outward, origin_m at the first sample in reference
axes. It multiplies the outgoing vacuum field by exp(−4πi h/λ) using only
the residual height toward the source. Transport pose separately. Normal
reflection with prescribed polarization and unit amplitude reflectivity,
no global curvature diffraction, multiple scattering or feedback to CAD.
The synthetic example uses imposed shear and propagates the second patch
through Photonics, implicit film heating and an Optics camera.

合成双圆柱同一设计、不同实例路径，周期接缝合并同点，只接连续表皮。
严格核对同向全分片和位置，光滑面投影距离另列。输入为指定剪切位移。
局部平面真空正入射，按原材料坐标选点，出射场只加残余高度的往返相位，
刚体变换另传。显示倍率 1 与 100 的相位一致。第二实例首点残差高度
282.20 nm，10 ms 末吸收 191.28 µW，移除 682.69 µW，透射阵列收集
1.091 mW。核对有限网格和限带损失，见 #2619。未作实测。

### Thermoelastic pupils / 热弹性光瞳

Run `python benchmarks/heated_pupil.py` with the above optional engines
(Photonics here at 40abf686155d42cc640b774d60850a10831d26e7).
instrument.heated_facets takes common nodes_m, tetrahedra and material_ids
in mesh, quadratic_heat inputs in thermal, and P1 solid inputs in mechanical.
The final heat increment's cell means drive elasticity. The selected skin
must have matching outward boundary triangles. Node IDs now index the solid.
Render at reference positions for fixed material sampling. Interpolate
vertex temperatures linearly on each triangle. Transport rigid pose separately.

With projected=True, export.residual_aperture checks transverse registration
and returns nominal sag and local incidence cosine. On each front-facing
facet, subtract the nominal path and apply −4π cos(i) times the residual
normal displacement divided by wavelength. Supply the visible hit for each
parallel ray along −u×v. This first-order scalar phase assumes perfect
reimaging of the nominal pupil, without vignetting, polarization rotation,
redistribution or diffraction between conjugate pupils. Check mesh and pitch.

双圆柱合成热流 1000、2000 W/m²。底面固定并向 300 K 热浴散热。
二次热单元末态均温增量驱动一次实体，曲面逐片核对外法向与边界，
节点号为实体索引。零显示倍率按原材料点取样，顶点温度线性插值。
两面各跨两片，中心温度解析值 301.25、302.5 K。去刚体与标称面形后
按局部法向残差和入射余弦叠加相位，刚体另传。理想共轭光瞳中继，
未算片间衍射、遮挡或偏振旋转。再经 Photonics、热膜与 Optics，
透射阵列收集约 1.090616 mW。非实测，有限网格误差见 #2619。

### Time above a pointing limit / 窗间超限时长

In each experiment_posterior paths.series entry, optionally add
`continuous.scenarios` keyed by every scenario id. Each value is a
complete time trace, for example

~~~json
{"times_s":[0,1,2,3],"delta_rad":[[0,0],[2,0],[0,0],[0,0]],"factors_rad":{}}
~~~

Supply instantaneous deltas with the same zero and axes as the archive,
and one coefficient pair at each knot for each named Gaussian factor.
Knots can differ between trajectories with equal start and end times.
Give each observed endpoint explicitly. No interpolation of shutter averages
is implied. Conditional replicas share the window model's latent draws.
Intersect each linear segment with the closed tolerance disk to estimate
mean time outside, longest passing run, passing suffix and probabilities
of exceeding the limit or meeting dwell anywhere or through the end.
Window-only any_failure remains separate. An optional continuous.comparison
takes the same format as scenarios for a paired mesh or time refinement
with fixed posterior weights. Its difference and sampling error cannot
bound continuum bias.

按情景编号给出同基准、同坐标的完整瞬时双轴轨迹和各因子逐点系数。
起止一致，内部节点可异步。共用条件抽样，分段线性轨迹与限值圆盘求交。
上例按 1 rad 限值，超限 1 s，最长达标与末段达标均为 1.5 s。
可另给独立加密结果 comparison，按同一后验权重计算配对差和抽样标准误。
窗均值风险仍单列。时间离散偏差须单独判断，保留 #94 和 #78。

For contact, inertial pulse or partition journals set `trajectory=true` in archive_monitor
compare. This additionally traces all common knots between the first
opening and last close, including shutter gaps. In continuous replace
scenarios with `"archive_factors_rad":{"one":{}}` for scenario one with
no latent correction. Supply a coefficient map for every scenario id.
The experiment selects each trajectory from the corresponding level,
draw and design. An unmarked gap, weak knot
or lost reference prevents continuous inference. This mode stores each
instantaneous reading. Refine the original clocks to detect narrow peaks.

接触、惯性脉冲或分材库可加 trajectory，追迹首开至末闭间全部公共节点，包含空窗。
按情景给 archive_factors_rad，自动选层、抽样和设计，使用与窗均值相同
的参考零位。未标明缺段、弱信号或零位缺失时拒绝连续判定。
合成双窗漏峰复算见 tests/test_archive_monitor.py。

### Bound closed shutters and thermal iterations together / 双预算相机续算

For port_history streaming, combine `--pixels page.jsonl --budget 100 --window-budget 1`
and resume with a new pixel file and `--previous page.json` (redirect stdout to
a distinct JSON file per page). In Python give pixel_sink, budget and
window_budget. Both limits are positive and adjustable between calls. An
accepted step spanning many shutters stores its wave and both cached source
rates until consumed. Count the step and its absorbed energy only on its
first page. A camera-only page can use zero iterations. Stop on top-level
complete. Keep the original schedule in memory and commit pixels only
after a successful page.

按闭窗数与热迭代数同时分页，任一用尽即暂停。同一热步跨页保存场和两臂
光源速率，接受步与吸收能量只计首次。续算须另用新像素文件，整页成功后
再采纳。只读相机尾段可耗零次热迭代，按顶层 complete 判断结束。

### Propagate between heated pupils / 片间传播与回热

With the optional four engines on the same paths as heated_pupil, run
`python benchmarks/pupil_train.py --job > train.json` then
`python -m os_physics.pupil_train train.json`. Omit --job on the benchmark
to include the final hot stack and Optics camera. Each independent solid
receives steady heat before its residual reflection phase is computed.
Use full vacuum cells, a normal plane wave power convention on input,
and parallel unfolded grids in nm between stations. Give the matching
world position of sample [0,0] in m, unit axes and a positive clearance
to launch Render rays onto the selected skin. Nominal figure and rigid
alignment are externally compensated. No cross-instance obstruction,
return path or polarization conversion is modeled.

Photonics supplies vector half-space fields and signed axial flux.
Reject missing sample centres and local backflow. Each cell deposits
its absorbed share uniformly on its hit triangle. Compare triangle_W,
thermal_mapping_error_W, thermal imbalance and gap_difference_W.
The latter includes truncation, sampling and tangential field reuse.
It may be negative. No rescaling. Refine the CAD skin for local heat.

合成双圆柱用 20 µm 展开光程，首面吸收 21.23535 mW，次面吸收
3.04869 mW，末阵列收集 153.448 µW。按命中三角面均摊热量，光斑小于
面片时局部温度不可信。只核对采样中心覆盖，未解遮挡、多次反射或偏振转换。
固定首面及 2 µm 方形接收范围，源每轴积分从 8 加密到 16，次面 2×2
入射功率从 152.434 降至 152.367 mW。再单独加密接收网格至 8×8
得 149.354 mW。保留有限窗差和 #2619，非实测。

### Bound interruptions in a trace / 连续历程的缺段界

The inertial pulse trajectory uses one journal pass, taking current and
first moments at both segment ends, interpolating them at the outer
limits and retaining intervening knots. A projection jump still invalidates
a segment. Partition edits retain both sides at equal times. Supply repeated
times in explicit paths to encode left and right limits. Zero duration
adds no time outside. A failing side interrupts a passing run.

For contact and partition comparisons use `"trajectory":"bounds"` to
retain internal gaps with observed endpoints. In explicit continuous
paths add `"known":[true,true,false,true]` for times [0,1,1,2,3]
to leave (1,2) unknown. Unknown intervals must have positive length.
Replace estimates with lower and upper summaries by treating unknown
interiors as entirely failing or passing. The bounds cover missing
time under the linear model, excluding numerical and sampling error.
Alongside scenarios, optional mesh and time maps independently repeat
the comparison with the same latent draws. Differences use conservative
opposite endpoints when either side has gaps.

分材编辑与显式轨迹可用相同时刻的左右值，跳变时不插值。惯性库一次
读完，按电流和一阶矩插值，投影突跳仍拒绝。接触与分材库可显式开启
缺段界，保留两端有效的内部断段。例中其余时间均达标时，超限时长
为 0 至 1 秒，最长连续达标为 1 至 3 秒。mesh、time 分别给同情景的
独立加密轨迹，沿用条件抽样。仍须核对跨步漏峰及 #2806 末位偏差。

### Resolve finite footprints and returns / 有限光斑与多返热反馈

With Shapely ≥2.1 and the four optional engines, run
`python benchmarks/pupil_train.py --returns`. Add `--job` to export the
pupil_train CLI input. Set finite per station. Each projected rectangular
cell has uniform incident flux and absorptance. Clip against front-facing
triangles along −u×v, keeping the nearest region by affine depth.
opaque_instances lists extra two-sided blocking instance IDs from the
same Mech packet. Inspect coverage and unreturned_W for shadow and spill.
Sample centres must still hit the selected surface for residual phase.
Scale reflected field amplitude by the square root of the visible power
fraction. This cell approximation omits subcell phase and edge diffraction.

Set thermal_rounds to bisect long edges of illuminated parent facets and
their descendants through every incident tetrahedron. No thermal contacts
during refinement. Keep structural nodes fixed. Integrate each visible
polygon with a degree-two triangle rule. quadratic_heat fluxes may specify
one face and samples_W rows [barycentric triple, watts] (four numbers).
Check the returned thermal mesh, parent_cells and volume-averaged temperature
increments used for P1 elasticity. Compare multiple rounds and pitches.

For returns, repeat identical station inputs for that instance. Supply
feedback.iterations and tolerance_W. Each optical pass uses the other
visits' previous absorption and its own new load. Check converged and
successive total absolute changes of cell watts. A finite prescribed path
adds heat incoherently between visits. It excludes resonance and automatic
path search. Count each visit's absorbed_W once.

合成双圆柱按指定路径反射三次，首片局部热网二轮二分，结构网不变。
首片初次及回程吸收 21.23535、0.437691 mW，次片吸收 3.04869 mW。
三次热网输入误差均小于 7e−17 W，末阵列收集 22.03023 µW。
面片交叠按深度逐区裁剪，遮挡与溢出单列，热源按二次形函数分配。
回程以各次吸收总绝对变化判停。相位仍取中心，温度回读仍按原顶点线性插值。
非实测，不保证局部收敛或光场截断误差。保留 #2619 和 #2752。

### Commit pixels with the restart / 相机像素与断点一起提交

Use fresh local paths on a filesystem with hard links. With the optional
camera engines installed, try the two calls below after exporting the
port_history example. A bundle contains one page.result JSON row and
pixels.data JSON rows in id order. Read the result with port_history.read_page
even if stdout failed. In Python use port_history.publish(path, **job).
The legacy --pixels JSONL option now publishes only after successful
computation but stores no checkpoint.

~~~sh
python -m os_physics.port_history dual.json --budget 100 --window-budget 1 --page a.db
python -m os_physics.port_history dual.json --budget 100 --window-budget 2 --previous-page a.db --page b.db
~~~

双预算示例把 windows_s 改为 [[0,0.002],[0.002,0.004],[0.004,0.03]]。
单写者，先写同盘临时库，再一次发布到新路径。求解或序列化失败时不发布，
既有文件不覆盖。仅保证本地可见性原子化，不保证断电后目录持久。

### Recondition after discretization changes / 变更离散后重算后验

After dynamic_mount.py --levels mounts, run

~~~sh
python benchmarks/replay_mount.py mounts/study.json > posterior.json
python -m os_physics.experiment_posterior posterior.json
~~~

For replay use experiments entries containing study (archive_monitor inputs)
or results (saved levels). Each replay levels map replaces the chosen level
for every scenario of each named experiment, keeping draw indices fixed.
Recompute likelihoods and all predictions. Use archive_factors_rad for
continuous trajectories. Supply a replacement paths per replay if knot
coefficients change. Pair draw identities independently. The example's time
level also uses the finer mesh. Compare it to mesh for a time-only change.
Use separate levels with the same mesh to vary time alone.

Inertial journals with trajectory="bounds" apply each displacement projection
at segment entry and refit the rigid face. Preserve both sides of internal
jumps. Any weak knot leaves its neighboring positive intervals unknown,
including leading and trailing gaps. Shutters still integrate current and
first moments. Missing zero references prevent inference.

合成惯性库在 10 ms 的约束投影保留左右值，20 和 30 ms 信号不足，
两段各 10 ms 标为未知。显式连续轨迹允许空值，邻接正时长段须标记未知。
网格与时间两组可独立替换层并重新条件化，保持物理抽样、零位规则与窗不变。
示例仅一个情景，多情景解析权重见 tests/test_monitor_replay.py。
仍须检查跨步漏峰、抽样误差及 #94、#78、#2806。

### Integrate phase in clipped cells / 边缘像元内相干积分

Set coherent_cells and finite together on each selected pupil_train station.
Trace Render rays at polygon quadrature points. The centre may miss the
skin. Integrate exp(i phase) over visible area divided by **full** cell
area. The next gap receives only that constant mode. Inspect resolved_W,
unresolved_W (reflected power outside that mode) and unreturned_W
(shadow plus spill). No energy from discarded modes is added to heat.
Phase and mean temperature are null on empty cells. Inspect seam_hits,
which counts coincident edge queries returning the adjacent CAD triangle.
The integration facet supplies the one-sided normal. Refine the pitch
for rapid phase variation. No subcell propagation or error certification.

~~~sh
python benchmarks/pupil_train.py --job | jq '.first += {coherent_cells:true, finite:true, origin_m:[0.01,-0.0000005,0.00599925]} | .following=[]' > edge.json
python -m os_physics.pupil_train edge.json > edge-out.json
~~~

合成圆柱第一排全覆盖，第二排中心在面外，仍各有 1/4 面积覆盖。
吸收 13.27209 mW，未返回 398.16281 mW，反射中的常数模式为
552.78270 mW，其余 97.54989 mW 单列。按同一位置的共边核验接缝，
用积分侧法向。定相位时模式功率比例为覆盖率平方。保留 #2619。

### Disk schedules and trajectory audits / 磁盘日程与逐段后验

From the port_history example export one [open,close] pair per JSONL line,
seconds, in increasing nonoverlapping order. Omit windows_s from the job.

~~~sh
jq -c '.windows_s[]' job.json > shutters.jsonl
jq 'del(.windows_s)' job.json > camera.json
python -m os_physics.port_history camera.json --schedule shutters.jsonl --page first.db --budget 100 --window-budget 1
python -m os_physics.port_history camera.json --schedule shutters.jsonl --previous-page first.db --page second.db --budget 100 --window-budget 2
~~~

In Python open the lines and use `with port_history.schedule(lines) as gates:`
then pass windows_s=gates to publish. Each invocation snapshots the full
schedule on temporary disk, 16 bytes per window, and binds the checkpoint
to the ordered binary64 pairs. Reuse the context across pages to avoid rescans.
Poses and thermal inputs still reside in memory.

For experiment_posterior continuous scenarios, comparison, mesh or time,
replace a scenario trajectory by a local file descriptor such as
`{"jsonl":"knots.jsonl","sha256":"...","factors_rad":["gain"]}`.
Use the raw file SHA256. Each line holds time_s, delta_rad (pair or null),
factors_rad (map every declared factor to a pair), and optional boolean
known_from_previous (default true). Use false for positive intervals touching
a missing knot. Keep jumps as two rows at the same time. The two sequential
passes return bounds even when identical. Only use trusted local jobs.

磁盘日程与原内嵌日程的断点分开。合成三窗分两页与一次计算的六行像素、
漂移完全一致。后验按行读入，驻留相邻结点与各抽样的累计量，跨零时长
跳变和未知段保界。文件须预先按共同基准生成，热输入、观察窗与原档案
生成仍可能驻内存。非异机验证。保留 #2806、#94 和 #78。

### Search registered optical faces / 自动寻面与偏振分支

With the four optional engines on the paths used for heated_pupil, run

~~~sh
python benchmarks/facet_paths.py > paths.json
python -m os_physics.facet_paths paths.json > tree.json
~~~

facet_paths.solve searches all selected cold skins at every visit. Each
station shares the drum input plus a passive 4 by 2 jones matrix of
[real,imaginary] pairs. It maps incident s,p to reflected s,p followed by
transmitted s,p. Use s along direction cross outward normal, falling back
to direction cross the least-aligned Cartesian axis at normal incidence.
Use p along direction cross s. Supply transverse complex Cartesian
field_sqrt_W and origin_m in the assembly frame. Phase advances by
+2π distance/wavelength. Thin vacuum sheets use the same matrix from
either side and straight transmission. Each leaf reports the field at
its last origin. Choose clearance_m below any resolved separation.
At a seam Render picks one facet. Only selected faces participate.

The synthetic 200 µW source at four hits gives 71.036768 µW absorbed,
20.5 µW escaped and 108.463232 µW truncated. Inspect balance_W and each
solution's mapping_error_W. Independent point loads can give singular
local temperatures. Use distributed rays and refine. No interference
between rays, bulk refraction or shape feedback in this geometric model.

For finite pupil_train stations compare screen.visible_mean_P2_K over the
lit child faces with the original temperature_K. With coherent_cells and
retain_modes true, cell_modes stores both polarizations in the original
field units. For each pixel the xy array contains complex pairs. Mode zero
is the full-cell mean. Apply pupil_heat.change_basis(complex_xy,weights)
to recover all area-square-root weighted samples in facets order plus a
dark complement. Each facet entry gives its triangle and barycentric
coordinates. Only mode zero propagates in the standard gap solver.

自动追迹只选已配准的冷态曲面，双向薄片，功率归一，分支截断单列。
各次吸热以材料点重心坐标累计到同一实体，点载荷峰温无网格收敛保证。
有限斑另用细网二次温场积分。双圆柱三次相干反射首像元 301.910914 K，
原插值 301.478666 K。离散模式变换保范数且可逆，间隙仍仅传常数模，
末阵列 22.0302266 µW。仅合成。保留 #2752 和 #2619。

### Cross time step with mesh / 网格与时间步交叉复算

~~~sh
python benchmarks/dynamic_mount.py --crossed factorial
python benchmarks/replay_mount.py factorial/study.json > fac.json
python -m os_physics.experiment_posterior fac.json > fac.out
~~~

Use replay.mesh, replay.time and replay.crossed with the same experiments
and distinct levels for mesh alone, time alone and both. Confirm actual
mesh and clock identity independently. The example builds four fresh
archives per design. The legacy level named time refines both, clock
refines time alone. Compare posterior means, covariance and probabilities.
Interaction equals both minus the two single changes plus baseline
when using absolute corner values. Contrasts include reconditioning.

接杆第二窗首轴的粗网缩步变化 −4.42649 prad，细网 −1.54364 prad，
交互 2.88285 prad。仅合成双设计，层名不同不证明物理抽样配对或收敛。
另见 [多核历史](docs/geo118.md)、[台体变分](docs/dyn118.md)、
[夹气和管路](docs/flow118.md)。

### Audit inertial archives without retaining trajectories / 逐段复核惯性库

~~~sh
jq '.stream_trajectories=true' fac.json > disk.json
python -m os_physics.experiment_posterior disk.json > disk.out
cmp fac.out disk.out
~~~

Use inertial pulse studies with trajectory="bounds" and replay.
The solver writes private temporary knot files while accumulating
shutter integrals, then subtracts the chosen reference during posterior
evaluation. Keep each archive_factors_rad scenario map empty here.
Use explicit JSONL trajectories for per-knot discrepancy coefficients.
In Python segment_store.expose accepts knot_sink(time_s,reading_rad,known)
with trajectory="bounds". Treat output as provisional until success.

四层合成回放与内存版逐字节相同。缺失参考拒绝推断，约束投影左右值和
弱信号未知段分别保留。临时文件随求解退出清理。仍需容纳当前分段、
装配输入、各窗汇总及各抽样状态。一般接触多时钟轨迹暂不支持此选项。

### Retrace a finite launch after deformation / 热变形后固定有限斑再追迹

With the same four engines as facet_paths, run

~~~sh
python benchmarks/hot_paths.py > beam.json
python -m os_physics.facet_paths beam.json > hot.json
~~~

Replace rays by bundle. Its transverse unit axes define the launch normal by
their cross product. Supply the centre before the vacuum gap, x,y pitch in m
and row-major x,y complex amplitudes (real, imaginary pairs in √W per cell).
The periodic paraxial Fourier step retains all sampled modes. Check wraparound
and sampling by enlarging and refining the grid. Beyond that gap each sample
follows independent geometric branches. At every visit interpolate between
jones and hot_jones.jones using the local quadratic temperature, clamping
outside range_K. The first trace uses reference geometry and the background
temperature. Each subsequent trace uses the previous solve's total motion once.
Check both nodal changes and truncated power. Each receiver bins forward
escaping paths on a fixed plane with shape [nx,ny]. centroid_m uses projected
incoherent powers. coherent_proxy_W assumes perfect mode overlap within a bin,
so it depends on binning and belongs outside the heat and power balances.

合成算例的 200 µW 固定入射先在周期近轴间隙传播，随后各点独立寻面。
按 P2 局温插值两组无源偏振矩阵，区间外取端值。每轮重新施加载荷，
从第二轮起按上轮实际总位移更新几何。三轮吸收从 71.036768 增至
71.054605 µW。两接收面相距 20 mm，第二轴质心差除以间距变化约
−3.646 nrad。检查温度与位移残差、截断功率和周期回绕。相干估计假设
同格同模，热源仍按非相干点功率，局温有网格依赖。曲面之间尚未作衍射传播。

### Replay contact and camera clocks from disk / 接触与相机多时钟磁盘复算

Set stream_trajectories in experiment_posterior replay with trajectory
"bounds" on the study. Contact, translation and rotation can use separate
clocks. The contact span must include both endpoints. Missing spot signals mark
both adjacent positive durations unknown. Keep both sides of a base reset
at equal times. Only integrate the corresponding one-sided signals.
Set identity_paths on a contact study, e.g.
`{"h":["thermal","baths",0,"conductance_W_m2K"]}`, to compare named
inputs read from each archived case across levels. This checks selected
properties only. Keep paths stable during refinement.
Add a distinct physical_id string to each draw and keep it across levels to
catch permutations of equal-weight specimens. Labels are caller assertions.

For each archive_factors_rad scenario use a mapping from factor names to
lists of two-axis coefficients in radians or to objects with jsonl and
sha256 (file bytes). Write one object per archive knot, in order including
both sides of jumps, e.g. `{"time_s":1,"coefficient_rad":[0,1e-8]}`.
Use replay-specific paths if knot clocks change. To move a camera's poses
out of the input, use the same schedule on every port_history page.

~~~sh
jq -c '.reflected.poses[]' moving.json > motion.jsonl
jq 'del(.reflected.poses)' moving.json > camera.json
python -m os_physics.port_history camera.json --reflected-poses motion.jsonl --budget 100 --window-budget 1 --page first.db
~~~

也可给 --transmitted-poses。每行一条原姿态记录，时刻从零严格递增。
每次 CLI 全扫并临时索引，按需读取，断点核对日程。Python 可用
shutters.pose_schedule 文本行上下文。合成五姿态两窗分页续算完成，
改末时刻后拒绝。接触库与平移、转动异钟合并，首末须齐。弱信号两侧正时长标未知，
基座跳变保留左右值，曝光分段积分。identity_paths 从接触存档按键和
下标读出指定物性，跨层逐设计核对，未选属性仍须另查。逐点误差系数按同序双轴弧度给出，
时钟变化须另配，跳变两侧分别列。跨层可给各抽样唯一 physical_id，
由调用者确认物理含义。合成双支承三层重复输入磁盘和内存后验逐字节一致。

[External heating · 外置热驱动](docs/port_cameras.md) · [Wear · 改形](docs/geo120.md) · [Stage heat · 台体热态](docs/dyn120.md) · [Transport · 输运](docs/flow120.md)

Related engineering guides / 相关工程说明
[Concave wear surfaces · 凹面磨损](docs/geo119.md) ·
[Multiple supports · 多面压紧](docs/dyn119.md) ·
[Entrained gas · 管内夹气](docs/flow119.md)

### Send the retained modes across a finite gap / 保留高阶模式穿过间隙

~~~sh
python benchmarks/pupil_train.py --returns --job > pupil.json
jq '(.first,.following[].station)|=(.coherent_cells=true|.retain_modes=true)|.following[]|=(.modal_gap=.gap|del(.gap,.modal_gap.subcells))' pupil.json > modes.json
python -m os_physics.pupil_train modes.json > modes.out
python benchmarks/hot_paths.py > beam.json
jq --slurpfile field modes.out 'del(.bundle)|.incident_wave={wave:$field[0].stations[-1].propagation,axes:[[0,1,0],[0,0,-1]],center_m:[0.012,0.0002,0.0031]}' beam.json > relay.json
python -m os_physics.facet_paths relay.json > relay.out
~~~

In pupil_train use modal_gap in place of gap after a finite station with
coherent_cells and retain_modes. The inverse basis gives the tangential
field at each clipped triangle quadrature point. Each is a weighted point
emitter for OS Photonics. Sum E and H before evaluating the normal Poynting
flux. Cross-check quadrature by refining the input grid, especially for
short gaps. The destination still samples the field at pixel centres.
The example takes the wave **before** the last station and places it
at the centre of a separate assembly's launch grid. This one-way relay
preserves forward flux and transverse polarization ratios, dropping local
ray tilt and longitudinal fields. No return heat to the upstream train.

用 modal_gap 替换 gap，删去 subcells。各裁剪三角形积分点恢复切向场，
逐点调用 Photonics 后先相加电磁场再求法向功流。短间隙需加密验证，
接收仍为中心采样。示例选最后一站入射波，放入独立装配，保持正向功率
与偏振比，忽略倾角与纵场，不回热至上游。合成末段 21.891835 mW，
下游吸收 7.995282 mW，剩余功率分逃逸与截断。未作实测。

### Register coherent branches before heating / 配准相干支路后回热

From modes.out and beam.json above, displace a second copy by half a pixel.

~~~sh
jq --slurpfile field modes.out 'del(.bundle)|.ray_budget=5000|.coherent={order:2,axes:[[0,1,0],[0,0,-1]],center_m:[0.012,0.0002,0.0031],branches:[{wave:$field[0].stations[-1].propagation,offset_m:[0,0]},{wave:$field[0].stations[-1].propagation,offset_m:[5e-7,0],phase_rad:2}]}' beam.json > mix.json
python -m os_physics.facet_paths mix.json > mix.out
~~~

Replace incident_wave by coherent. All branches must already be in the
same vacuum plane, wavelength and axis frame. offset_m locates each grid
centre relative to center_m along the two axes, overriding upstream origins.
phase_rad adds a phase to both E and H. Use SI longitudinal E and magnetic
components, and field_unit_v_m for transverse E. Piecewise constant cells
of unequal pitch are split at their combined boundaries. Local real Poynting
vectors after summation set direction and normal power. Reverse flow is
unsupported. Zero normal flow contributes no rays. Use order by order Gauss
points per lit rectangle. Retrace each point through the displaced selected
faces to resolve partial shadow and distribute P2 loads. Refine the order and
hit budgets independently. Geometrical branches after launch still exchange
incoherent powers. The overlay describes a prescribed field, without modelling
the source combiner or upstream feedback.

所有支路须预先变换到同一真空面和坐标轴。offset_m 从公共中心量至
各网格中心。按各自格边界切分，先叠加含 phase_rad 的电磁场再算功流，
沿局部能流方向投射横向偏振。各亮区每轴 order 点，每轮按真实位移
重新寻面，采样遮挡及分布热载。示例两份 21.891835 mW 输入干涉项
−13.665069 mW，合成 30.118600 mW。四次命中上限时吸收 11.082310 mW，
截断仍达 15.669662 mW，温度位移迭代停止不代表路径已收敛。
只在入射面相干合束，不含上游回热或支路间后续衍射。均为合成。

### Heat both sides of a coherent relay / 双向相干回热

~~~sh
python benchmarks/thermal_relay.py > relay.json
jq '.iterations=3' relay.json > part.json
python -m os_physics.thermal_relay part.json > part.out
python -m os_physics.thermal_relay relay.json --resume part.out > result.json
~~~

Use OS Photonics aperture_path with separate vacuum vector drives at the same
wavelength. Each optical frame locates the first sample in nm and gives
orthonormal u,v in an unfolded relay. The station uses its own CAD origin in
metres. Register corresponding pixels in the same order. The optical chart
is prescribed and excludes rigid pose changes. Each sweep propagates both
ways, reversing row order and the v component on backward emission. Add
drives with phase_rad before scattering. Set power reflectance R and station
absorptance A. Each clear area transmits with amplitude sqrt(1-A-R) and
reflects with i sqrt(R) times the integrated residual phase factor (conjugate
phase on the back). A times the sum of both incident powers heats the P2
solid. Inspect gap_difference and unresolved_modes_W separately. The local
power convention uses transverse peak E squared over twice vacuum impedance,
a paraxial approximation. Check grid size, pitch and subcells independently.

合成双源分别为 155.821703 与 1.818504 mW，干涉项 +27.975134 mW。
首片背入射 0.989607 mW，两片吸收 3.732099 与 0.374624 mW。光场
最大分量变化与逐像元吸收变化绝对值之和同时达标才停止。未收敛时
可从完整输出续算，iterations 为新增轮数。只保留常量模式，固定光学
配准，有限遮挡按裁剪区域算，未返回的光不加热遮挡物。间隙功差含
截光及离散误差。仅近轴薄片模型，非实测。与 facet_paths 的几何
分支分别求解，后者的路径截断仍见 #2860。

### Preserve missing ends of a mounting history / 保留轨迹首尾缺测

~~~sh
python benchmarks/archive_monitor.py study121
jq '.windows_s=[[-2,0]]+.windows_s+[[601,605]]|.reference_index=1|.trajectory="bounds"' study121/study.json > clocks.json
python -m os_physics.archive_monitor clocks.json > clocks.out
~~~

For contact and partition archives, bounds now include the whole requested
span in memory and on disk. Null end readings enclose unknown intervals,
even when there is no common time. Keep an independently valid reference
exposure or absolute target. Include these extra knots in discrepancy
coefficients. Partition identity_paths can address the original case or
explicit edit rows, e.g. {"capacity":["capacity_J_m3K"],"end":["edits",2,"time_s"]}.
The latter verifies the full journal plan. Select physically corresponding
properties on each level. Indices and paths must agree across levels.

接触、改形存档首尾缺测用空读数标记，保留完整未知时段，不外推。
例中第 1 号窗作基准，从 −2 到 605 秒。逐点系数须含缺测端点。
可从改形日志的初始输入或指定编辑抽取物性、时刻跨层核对，仍需
自行确认未选属性、测区和材料的对应关系。

[Cut history · 切削](docs/geo121.md) · [Stage memory · 台体历史](docs/dyn121.md) · [Tank transport · 罐间输运](docs/flow121.md)

### Check path budgets and detector drift together / 联查截断与探测漂移

~~~sh
python benchmarks/relay_probe.py result.json
python benchmarks/path_budget.py > budget.json
python -m os_physics.facet_paths budget.json > budget.out
jq .refinement budget.out
~~~

The first command compares an independent unit probe on the deformed
relay using OS Optics and the local intersection routine. For geometric
paths use facet_paths.refine(job, **options) or the CLI refinement object.
Each level reruns thermal feedback, increasing Gauss order over all lit
cells. Require two successive thermally converged levels below the specified
truncation ceiling. Compare the sum of absolute changes in absorbed, escaped,
truncated, individual thermal input and incoherent pixel powers. Also bound
the maximum nodal or centroid shift and maximum vertex or edge temperature
change. An absent requested centroid precludes acceptance. Inspect
refinement.converged even if feedback.converged is true. This empirical
check can miss small shadow boundaries and does not certify discretization
error. The coherent receiver proxy is excluded.

第一条用前节输出，单位探针只核对变形后交点及方向。后两条为独立
合成几何算例，每级增加全域积分阶数，命中与查询上限可增不可减。
连续两级热迭代与路径截断通过后，再检查功率变化总量、位移和斑心
最大变化及温差。原例三级热迭代均停止，末两级截断 17.73 与
46.01 nW，位置变化 1.18027 µm 超过 10 nm，联合判据未通过。
第三级用完 5000 次查询。需独立加密查询预算和遮挡边界。

### Tilted relay power and row restarts / 倾斜光面功率与分块续算

~~~sh
python benchmarks/thermal_relay.py | jq '.normal_flux=true | .sheets[1].grid.frame.u=[0.96,0,0.28]' > tilted.json
jq '.tile_rows=1|.tile_budget=5' tilted.json > tiles.json
python -m os_physics.thermal_relay tiles.json > partial.json
python -m os_physics.thermal_relay tilted.json --resume partial.json > full.json
~~~

Set normal_flux to sum coherent E and H before evaluating the incident
Poynting vector on each side. Back illumination uses the negative chart
normal. Local negative incident flux is unsupported by this scalar heating
law. The splitter applies the same amplitudes to E and direction-adjusted
vacuum impedance times H. Their component residuals share tolerance_V_m.
Outgoing powers are local estimates. Each gap reconstructs H from the
outgoing E boundary. This approximation omits interface angle dependence,
standing-wave absorption and changes of registration with rigid motion.

Set both tile options to limit new receiver blocks per invocation. A
partial_sweep response contains a checkpoint and completed history only.
Resume with either budget changed or both removed. Blocks use the OS
Photonics aperture_path._path window interface (tested at 35d72d1).
A restart replays thermal solves within the unfinished sweep. Full arrays
and history still occupy memory. Old jobs default to transverse power.

双向回热可按各片坐标系法向计算平均能流。源先相干叠加，前后侧
分别算功率再相加，背侧法向取反。倾斜算例两片吸收 3.717563 和
0.339512 mW。局部入射功率为负时停止，不裁零。出射功率基于薄片
近似，未包含角度相关膜系与驻波吸收。配准仍为指定值。按目标行分块，
首轮中断续算与整算输出逐字节一致，仍需保留全场和历史。仅合成复算。

### Separate absolute and relative paths / 绝对与相对读数分开保界

In experiment_posterior paths.series, request two named paths on the same
archive design. Add "absolute_target_rad":[0,0] to one path to compare raw
two-axis readings with a fixed target. Supply its own absolute discrepancy
coefficients. The other path uses archive deltas. With trajectory="bounds"
and continuous.archive_factors_rad, a missing reference makes all relative
intervals unknown while absolute readings keep their original coverage.
Condition only on available gates. Shared factor names retain correlation.
Unknown intervals give conservative envelopes, without fitting a missing
reference or asserting that every endpoint combination is attainable.

同一设计分两条路径，绝对路径给 absolute_target_rad 和独立定义的误差
系数，另一条沿用存档基准。缺基准不补零。0 至 11 秒合成算例中，
首秒缺测，后十秒绝对读数合格，绝对超限时长界为 0 至 1 秒，相对界
为 0 至 11 秒。磁盘与内存复算见 test_archive_monitor。观测和条件
预测仍须选完整读数，逐段界仅针对分段线性轨迹。

### Reuse long camera schedules / 复用长日程索引

~~~sh
python benchmarks/port_history.py > job.json
jq -c '.windows_s[]' job.json > windows.lines
jq -c '.case.steps[]' job.json > heat.lines
jq -c '.transmitted.poses[]' job.json > poses.lines
jq 'del(.windows_s,.case.steps,.transmitted.poses)' job.json > camera.json
for kind in windows heat poses; do
  python -m os_physics.schedule_index "$kind" "$kind.lines" "$kind.db"
done
python -m os_physics.port_history camera.json --indexed --schedule windows.db --heat-steps heat.db --transmitted-poses poses.db --page first.db --budget 100 --window-budget 1
python -m os_physics.port_history camera.json --indexed --schedule windows.db --heat-steps heat.db --transmitted-poses poses.db --previous-page first.db --page second.db --budget 100 --window-budget 2
~~~

Build once from UTF-8 JSONL into fresh files. Use --indexed for all external
schedules on a page, including reflected poses if supplied. In Python use
schedule_index.build(path,kind,lines) then with schedule_index.indexed(path,kind)
as the schedule context. An index is a standalone snapshot. Rebuild to take
source edits into account. Each reader checks the catalog and accessed 64 KiB
blocks only. Checksums detect accidental damage and do not authenticate input.

三种日程沿用原校验与断点身份。源文件修改后另建快照，不覆盖旧文件。
只读事务按需读取并校验，不检查未访问块。实跑首轮用文本，次轮改用三份
索引可完成三窗。十万窗测试中损坏第二块仍可查首尾，访问坏块时报错。

### Resolve first-hit shadow edges / 首次命中的遮挡边界

~~~sh
python benchmarks/path_budget.py | jq 'del(.refinement) | .coherent.center_m[2]=0.005997 | .shadow={levels:3,probe_budget:500} | .ray_budget=1000' > shadow.json
python -m os_physics.facet_paths shadow.json > shadow.out
jq '[.overlay,.truncation,.balance_W,.feedback.converged]' shadow.out
~~~

At every thermal iteration, probe the four corners and centre of each
illuminated rectangle. Split into quarters where the first object differs,
counting a miss as a distinct outcome. Each final rectangle carries its own
Gauss rule. The probe budget is separate from ray_budget. Review mixed_W
at the subdivision limit and unchecked_W after probe exhaustion. These are
incident powers, not error estimates. Unchecked power precludes refinement
acceptance. Increase levels independently of order. Five probes can miss
a small obstacle or a change in later branches. The truncation list assigns
each stopped path to its depth and limiting budget, hits first on ties.

合成边缘移至 5.997 mm，热迭代每轮按当前形面重新判断首个命中对象。
末轮 145 次探测，7 次四分，22 条入射线。仍混合 26.544 µW，未检查
0 W，深度 4 截断 71.966 µW。此例单独检查分层功率，不改变 #2860
原例或其判据。后续反射遮挡、小于探测间距的细缝仍可能漏检。

[Contact · 接触](docs/geo122.md) · [Stage · 台体](docs/dyn122.md) · [Coolant · 冷却](docs/flow122.md)

### Move the pupil with the solid / 光面随热态刚体运动

~~~sh
os-physics --run-example analysis/pupil_pose
os-physics --list-extensions
python benchmarks/thermal_relay.py | jq '.follow_pose=true|.normal_flux=true|.history_limit=2' > moving.json
os-physics --analysis thermal_relay moving.json > full.json
jq '.tile_rows=1|.tile_budget=5' moving.json > start.json
os-physics --analysis thermal_relay start.json > partial.json
python -m os_physics.thermal_relay moving.json --resume partial.json > resumed.json
cmp full.json resumed.json
~~~

The first command works standalone. Supply your own JSON with --analysis
pupil_pose. The two right-handed charts share the first material pixel.
Map its full lever-arm motion by the cold change of basis from mechanical
metres to unfolded optical axes, then convert the origin to nm. Rotate
both pixel axes. A 20 nm mechanical x translation in the example moves
the optical origin from 20000 to 20020 nm in z.

For the relay use the four engine setup above and Shapely >=2.1.
--list-extensions shows optional signatures and missing modules, without
checking versions. Use thermal_relay, pupil_train and facet_paths with
--analysis, workflow bindings, variants or project.record/replay. They
are outside the standalone replay_all suite. With follow_pose=true each
sweep fits all hot faces, maps their absolute poses from the cold frames
and propagates between the updated charts, including a fixed external
drive. Incoming fields are indexed by material pixel. Reflection still
uses only local residual phase. Read sheets[i].registration and history.
During iteration the incident fields lag one update. This thin-screen
model assumes fixed material coverage and co-moving masks, no relative
occluder motion or remeshing. Use facet_paths for independent moving
obstructions. Check convergence before interpreting a result.

独立算例可直接替换机械原点、正交轴、刚体转动和平移及展开光学坐标。
可选分析入口同时支持工作流、设计比较和单项记录复算。缺模块可查询，
版本与按需几何依赖另核对。开启 follow_pose 后每轮从冷态更新配准，
固定外源重投，反射仅计局部残差。遮罩相对材料固定，步内入射场滞后
一轮。history_limit 只保留末几轮，completed 给总轮数。分块暂停保存
本轮各片热解，增加断点体积，恢复无需重解。全场和单轮热解仍需内存。
合成双片算例 14 轮收敛，吸收 3.7312 和 0.3745 mW，第五块后恢复与
整算逐字节相同。未做实测或独立衍射精度认证。

### Follow later shadow edges / 后续分支遮挡

~~~sh
python benchmarks/path_budget.py | jq 'del(.refinement) | .coherent.center_m[2]=0.005997 | .shadow={levels:3,min_levels:1,probe_budget:1000,paths:["RR","RT","T"]} | .ray_budget=2000' > routes.json
os-physics --analysis facet_paths routes.json --fields overlay,truncation,balance_W,feedback/converged
~~~

Choose geometric prefixes shorter than max_hits. R reflects and T
continues straight. Compare the next object or miss after each prefix
and each of its ancestors, sharing intersections. Probes ignore coating
strength, so even dark branches can trigger splits. probe_budget counts
launch points. Each costs at most one query per distinct prefix including
the root. min_levels requests uniform initial quarters where the budget
permits. Neither this nor the five probes guarantees finding narrow gaps.
The separate return-edge test gives 0.625 for an exact 0.63 incident
fraction at level four with a uniform first hit.

路径按反射 R、直透 T 逐步查询，含空路径和公共前缀，随热态重算。
min_levels 控制最低细分，预算用尽计 unchecked_W。合成例末轮
145 探点、485 次求交、22 条入射线，混合 26.544 µW，四次命中
截断 71.966 µW。此例与首命中结果相同，未消除 #2860 原负例。

### Change a valve or a bolt input / 修改滑阀或螺栓输入

~~~sh
os-physics --example analysis/coolant_waves > loop.json
os-physics --analysis coolant_waves loop.json --fields history/0/jacket/tanks/mean/position_m/0
os-physics --example analysis/stage_hot_reference > bolts.json
os-physics --analysis stage_hot_reference bolts.json --fields samples/0/delta_tension_N/0
~~~

Edit SI inputs before solving. Both methods support explicit workflow
bindings and project replay. coolant_waves collects all rows in memory.
Use the module CLI for streaming. For inputs, independent checks and
limits see [coolant](docs/flow123.md), [stage](docs/dyn123.md) and
[contact](docs/geo123.md).

两项输入随包安装，可供工作流、参数比较和单项复算。罐网分析保留全历史，
长序列用模块逐行输出。接触切步与改形片长沿用 partition_history 入口。

### Relative stops and incident fields / 相对运动遮罩和入射场

~~~sh
python benchmarks/relay_mask.py > masked.json
python -m os_physics.thermal_relay masked.json > hot.json
python -m os_physics.relay_field masked.json wave --revision demo --block-rows 1
python -c 'from os_physics import field_store as f; print(f.array("wave","normal_W")[0])'
~~~

Use the same optional engines as for the moving pupil. With follow_pose,
add masks to a sheet. Supply each mask's triangles_m in cold mechanical
world coordinates. Omit owner for a fixed mask or name another sheet's
picked instance for rigid motion. Every sweep maps these triangles into
the receiving sheet using both **previous** fitted poses, including after
a restart. Inspect mask_in_material_m and coverage. These are geometric,
opaque stops in the existing clearance range. They act on both directions
as the same projected aperture, with no heating of the stop, elastic
distortion of the mask or propagation from the edge.

relay_field.write streams the coherent sources to a prescribed receiver
(target grid), before any thermal updates or clipping. The CLI uses the
first cold grid. Read field_store.blocks by row range. Ex,Ey (V/m) and
Hx,Hy (A/m) have trailing real and imaginary components. normal_W is signed
per pixel. receiver.json preserves the target frame and pitch in nm,
wavelength and drive digest. Use fresh paths. Only the receiver is tiled.
The source and the separate coupled thermal solve still use full arrays.

合成固定挡片遮住首片左列，右列最终覆盖约 0.999561。双向回热 11 轮
收敛，吸收 1.828306 和 0.089439 mW。遮罩三角形以冷态机械世界米制
坐标输入，可给 owner 绑定另一片的实例名。采用上轮双方刚体位姿，
不含遮罩弹性变形、回热及边缘衍射。两向共用投影。另用独立入口按行
输出首片冷态遮挡前的相干入射场，法向功率共 185.611062 mW。每次一行
和两行结果相同。此处限制接收端单块行数，光源和双向求解仍需完整数组。

### Reuse propagated rows and separate incident stops / 双向场复用与分向遮挡

~~~sh
python benchmarks/relay_mask.py > mask.json
python - <<'PY'
import json
j = json.load(open("mask.json"))
s = j["sheets"][0]
s["directional_masks"] = dict(front=s.pop("masks"))
json.dump(j, open("directional.json", "w"))
PY
python -m os_physics.relay_field directional.json launch --revision v1 --block-rows 1
python -m os_physics.thermal_relay directional.json --launch launch --field-cache paths --revision v1 --block-rows 1 > hot.json
python -m os_physics.thermal_relay directional.json > direct.json
~~~

Use fresh launch and path directories in a trusted local workspace. With
normal_flux, thermal_relay.solve_cached accepts field_cache with root,
revision and optional launch and block_rows. The external launch provides
the cold field. Every new pose, forward hop and reverse hop uses its own
receiver store keyed by complete grids, source, drives, direction, format
and revision. Change revision when changing propagation code. Reads verify
metadata and all five arrays. Regenerate pre-v2 receivers before importing.
H is stored in the physical chart. normal_W counts power along the chosen
propagation direction. One writer per cache. Budget disk for every distinct
hop. Receiver propagation is row blocked. Source planes, assembled waves
and thermal solutions still reside in memory. Use tile_budget separately.

With follow_pose, directional_masks.front and .back use the same receiving
chart and clearance convention as masks. Supply projected stops for each
incident path. Omitted sides are clear. Both loads feed a common thermal
mesh before evaluating the two reflected phases. Use station.thermal_rounds to bisect the union of visible faces on both paths, even for a currently dark return.
There is no extra outgoing stop, edge diffraction or backside depth trace.

同一接收坐标下分别指定两路入射遮挡，默认缺省侧全通。两路共同回热，
分别求相位。此处不反向追踪实体厚度。示例单行缓存与整场直算均 14 轮，
两片吸收 1.830981 和 0.094145 mW，首片正反向分别挡去 94.265268 和
0 mW。缓存按源、几何、驱动、方向、格式和版本区分，逐次核对数据。
更换传播代码须更换版本。限可信本地目录单写者，需预留各次传播的磁盘
空间，完整源、拼接后的场与热解仍驻内存。

For a standalone edited solid run
`os-physics --run-example mesh_pulse --fields gauges`.
改形后的热预紧模态和脉冲见 [mesh project](docs/mesh_project.md)。

For a bonded joint with independent temperatures and a pulsed volume source
run `os-physics --run-example mesh_joint --fields response/steps/0/interfaces`.
分区温度、界面热阻、两侧应力与基座响应见 [mesh_joint](docs/mesh_project.md#bonded-joints-with-thermal-resistance--有热阻的粘结面)。

In the directional example above, set `s["station"]["thermal_rounds"] = 1`
before saving. Keep thermal contacts and sampled background flux off the
refined grid. Both mappings use identical parent cells. Check front_absorbed_W
and back_absorbed_W against the combined heat increment via thermal_mapping_error_W
and back_mapping_error_W (both signed, combined-load checks).
首片加密一次以两路可见面的并集选边，暗路也参与选区。合成网格从 228 增至
232 个热单元，14 轮后两向吸收 1.826122 和 0.004860 mW。两次合载映射
误差均约 6.6e−17 W。加密暂不支持接触热阻与采样式背景通量。

### Open a hot joint under a base pulse / 基座脉冲下的热态开合

Use [mesh_contact](docs/contact129.md) with separate meshes, named loads,
active frictional contact and two fixed-beam readouts. For shared nodes use
mesh_pulse. 分体网格可从热预紧续算开合及滑移，逐侧查应力、温度和传热。
共节点粘结仍用 mesh_pulse。

```sh
os-physics --run-example mesh_contact --fields interfaces/0/history/3/a,detector/exposures/0/reading_rad
```

After a follower move, [keep all bodies](docs/contact129.md#continue-after-a-partner-change--换伴后保留各体)
with coupled_pulse. 随动换伴后可保留全部实体，继续计算小运动开合。
See also [disk relay](docs/relay129.md), [coolant cells](docs/flow129.md),
[sweep coverage](docs/geo129.md) and [section spectra](docs/dyn129.md).
双向场分块、冷却格速、扫掠并集和频谱截面力见各链接。

For renewed contact and event substeps see [moving interfaces](docs/contact130.md).
命名装配可在脉冲中重新搜面、换伴并逐侧核热量，见[复算说明](docs/contact130.md)。
See [beam variations](docs/dyn130.md) and [moving gas](docs/flow130.md)
for section sensitivities, sliding boundaries and variable face inertia.
梁截面方向变分、伙伴分界细化和移动气泡变惯量联解见以上链接。

### Compare variable-length fields / 比较变长场与历程

[Peak temperature, accumulated slip heat and detected angles across designs · 批量对比峰温、累计滑移热与有效读数](docs/metrics131.md)

### Rebuild and drive a heated assembly / 热装配重建与驱动

[Boundary identity · 边界身份](docs/binding131.md) ·
[Moving contact events · 随动事件](docs/geo131.md) ·
[Thermostats and material laws · 恒温与温变物性](docs/heat131.md) ·
[Valve impacts and suspended return · 阀碰停与悬浮回流](docs/flow131.md) ·
[Heat and probe archives · 热场与探针存档](docs/relay131.md) ·
[Matched transparent plate · 匹配透明板](docs/bulk131.md)

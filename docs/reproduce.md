# Reproduce from a fresh checkout / 从新检出目录复算

In a Python 3.10+ virtual environment run the following from the repository
root. Optional meshio and scikit-fem enable independent mesh and finite element checks. Physics
requires NumPy and SciPy. After installation the examples run offline.

```sh
python -m pip install .
python -m pip install meshio scikit-fem
python -m unittest discover -s tests
python benchmarks/reproduce.py
python benchmarks/replay_all.py
python benchmarks/gradient.py
python benchmarks/settling.py
```

The installed check executes in a temporary directory without PYTHONPATH.
It compares every example through the console command and the Python API,
checks malformed input in a mixed batch, runs a four-case sensitivity study
and writes a temporary quadratic VTK file. It uses single-thread OpenBLAS
to check identical JSON in the same installation. Numerical values can vary
between platforms. Use the analytic tolerances in the tests across systems.

For the optional [cross-engine study](photonics.md), supply a compatible
Photonics checkout separately. Keep the revision, original input, dependency
versions, output and notes on assumptions together. Do not commit restricted
observations. The engineering examples are synthetic. Independent references
include [public 6061-T6 correlations](material_table.md), the [convection
target](convection_reference.md) and [cantilever modes](solid_modes.md).

The second installed check, replay_all.py, covers every name returned by
os-physics --list-analyses. It compares full CLI outputs with API project
records, then checks a selected scalar after JSON serialization and replay.
The checkout revision labels the run. Install the same checkout first.
The command fails if its coverage differs from the installed analysis list.
Neither exact replay nor agreement between interfaces establishes accuracy.

| Question | Independent check | Limits to revisit |
| --- | --- | --- |
| [Mount drift](monitor.md) | First-order exponential and symmetric heat cancellation | Effective conductance, time sampling and elastic supports |
| [Conduction](thermal.md) | Slab solution, conductivity integral and pulse energy | Material interval and spatial resolution |
| [Stress](refinement.md) | Zero-stress gradient and prescribed stress patch | Interpolation order and constraints |
| [Frame](frame.md) | Cantilever, gravity, restrained thermal strain | Shear, local stress concentrations |
| [Vibration](dynamic.md) | Oscillator transfer and transient step | Modal coverage and damping identification |
| [Contacts](joint.md) | Closed-form force and temperature balance | Unknown force law and possible multiple branches |
| [Field transfer](transfer.md) | Power and moment, rigid fit and signed sag | Sampling, reference frame and misses |
| [Film](../tests/test_film.py) | Equal-modulus bilayer and layer reversal | Independent residual process stress |

新建 Python 虚拟环境后在仓库根目录执行上方命令。meshio 与 scikit-fem 用于可选的独立网格、有限元核对。
安装入口检查在临时目录中清除 PYTHONPATH，逐个比较命令行与 Python API
的完整结果，另测批处理错误、参数扫描与二次单元导出。跨平台复算应以
解析对照和容差为准。独立光学引擎仅在跨仓联算时需要。保留输入、代码提交、
依赖版本、结果及适用假设。工程例为合成输入，另有公开材料曲线、对流测点和悬臂
模态参照。replay_all.py 逐项比对已安装 --list-analyses 中所有方法的完整 CLI 输出
与 API 项目记录，每项经 JSON 往返复算一个标量。提交号来自当前检出，须先安装
相同提交。逐项一致不能证明物理精度。

## Save and compare / 保存与复核

```sh
python -m os_physics.project examples/monitor_post.json --settings studies/record.json --revision "$(git rev-parse HEAD)" --record post-record.json
python -m os_physics.project post-record.json
os-physics --fields history/0/pointing_rad,thermal/temperature_K/1 examples/monitor_post.json
```

The record includes the entire case, fields and user-provided provenance.
Use a clean checkout with the installed revision. The command records
the supplied revision string without checking its correspondence to the
installed package. Select scalar paths and absolute tolerances in the
same units as the outputs. The sample criteria check repeatability, not
model accuracy. Replay compares only those paths. Exit 0 means all within
tolerance, 1 indicates drift, 2 indicates invalid data. Recording refuses
to overwrite an existing file. For Python use `os_physics.project.record`
and `replay`. Keep private inputs and results outside public repositories.

保存时保留完整工况、场、来源与运行环境。提交号需与所安装的代码相符，
程序不会自动核实。路径使用斜线和零起始索引。复算仅比较指定标量，容差单位
应与该标量一致。示例判据检验可重复性，不代表模型误差。退出码 0 表示通过，
1 表示读数超差，2 表示输入错误。不会覆盖已有文件，私有工况请保存在仓库外。

The inclusive absolute comparison uses the exact difference of the parsed
integers and binary floats. Use `within` for the decision. The displayed
`difference` may round to the limit even on failure (1 minus −2⁻⁵⁴ at a
limit of 1), or be null on float overflow. Decimal parsing still rounds.

读数按解析后的整数和二进制浮点数精确作差，绝对值等于容差时通过。
显示差值可能舍入至门槛（如 1 减 −2⁻⁵⁴，门槛 1，实际超差），
浮点溢出时为 null。以 `within` 判定。十进制解析仍有舍入。

### Replay fitted parameters and dynamic studies · 标定与动态研究复核

```sh
python -m os_physics.project studies/support_noise.json --settings studies/record_identify.json --revision "$(git rev-parse HEAD)" --record support-record.json
python -m os_physics.project support-record.json
python benchmarks/replay_studies.py
```

An optional settings key analysis selects identify, calibrate, correlate,
quality, base_sweep or base_history on the original study JSON. Use the
same name with Python record. These records use os-physics/project-2
and require the named analysis on replay. Older tools need updating to
open them. Ordinary model records still read and write project-1.
Retain both fit and holdout inputs in the record. Include rank alongside
estimates to detect loss of identifiability, and choose non-null scalar
readings with study-specific tolerances. Replaying a fit includes refitting.
A changed data set belongs in a separate record.

The last command uses a temporary directory and the installed package
to check all six analyses against their dedicated module commands, then
replays one scalar per study with exact equality in the same environment.
Use a clean checkout and matching installation for revision attribution.

设置文件可用 analysis 指定上述六类研究之一，输入沿用各自原始 JSON。
此类记录用 project-2，旧工具需更新，普通模型继续使用 project-1。标定复核
会重新拟合，记录同时保留训练及留出数据。建议将秩和估计值一起核对，选择
非空标量并设置符合研究目的的容差。更换数据应另存新记录。最后一条命令在
临时目录用已安装模块核对六种研究完整输出，再逐项复算各自一个标量。

For studies with observe use analysis sparse_sweep or sparse_history to
replay the selected-node response. The six-command benchmark above covers
the original dense dynamics and fitting studies.
含 observe 的研究用 sparse_sweep 或 sparse_history 重放指定节点响应。
上方六项复算脚本覆盖原稠密动力学和拟合研究。

### Repeat a support audit / 复算支点模态诊断

```sh
python -m unittest discover -s tests -p test_support_drive.py
```

The sparse support_drive audit uses a fixed pseudorandom start to avoid
run-to-run changes in the low digits of natural frequencies. The replay
test compares the first frequency and maximum truncation difference at
zero tolerance within one process. Use physical tolerances between builds
and check mesh sensitivity independently. Install scikit-fem as well as
meshio for the optional independent finite element and VTK tests.

support_drive 稀疏模态诊断采用固定伪随机初向量，减少频率末位随运行变化。
同一进程内以零容差复核第一频率和最大截断差。跨环境应用实际容差，另查
网格误差。独立有限元与 VTK 回读测试分别需要 scikit-fem 和 meshio。

## Discover and run analyses / 查询和运行分析

```sh
os-physics --list-analyses
os-physics --analysis correlate studies/shear.json --fields subspaces/blind/holdout_error
os-physics --analysis base_history studies/base_pulse.json
```

`os_physics.project.analyses()` lists the same signatures used by project replay.
Call `os_physics.project.run(case, analysis="correlate")` on a decoded study.
The CLI accepts multiple files or stdin, one method per batch. Use the study
object directly without adding a model kind. Input and result conventions
follow [base motion](solid_modes.md), [calibration](calibrate.md),
[identification](identify.md), [mode correlation](correlate.md) and
[surface comparison](quality.md).

分析入口沿用项目复算的方法表，和 --list 中的物理模型分开查询。
每批指定一种分析，输入原始研究 JSON 对象，无需添加 kind。可用标准输入或
多个路径，--fields 按斜线分隔路径取数。上例返回留出轴向误差和基座脉冲响应。

## Discrete joint uncertainty / 离散联合不确定度

```sh
python benchmarks/support_ensemble.py --emit | os-physics --analysis ensemble - --fields columns,mean,std,mixture_rms_rad
python benchmarks/support_ensemble.py --n 2
```

Call `os_physics.ensemble.solve(**study)` or use analysis ensemble in a project.
Supply source (probability basis), model (one ordinary case), parameters and
readings (objects mapping slash paths to SI unit strings in the input and
output respectively). Units are labels supplied by the caller. Each samples
entry gives a positive probability and a values object with an absolute
numeric value for every parameter path. Probabilities must sum to one.
A failed sample stops the analysis with its zero-based index. Keep the same
physical meaning for each reading across draws.

Columns list parameters then readings in declaration order. The samples
matrix, mean, std and population covariance use this order. A covariance
entry has the product of its two column units. These moments describe
the specified finite population, with no independence assumption or
linearization. For zero-mean random shutter and support_drive exposures,
mixture_covariance_rad2 averages the conditional angular covariances and
mixture_rms_rad takes the square root of its diagonal. This differs from
averaging conditional RMS values. No additional measurement error is assumed.

The synthetic [fixed patch](shutter.md#fixed-sensor-grid--固定采样阵列) example
pairs 81 and 99 MN/m with edge delays of 120 and 80 µs respectively. An
independent clock error of ±10 µs affects both a 90 µs and a nominally
synchronous exposure offset. All four combinations have equal probability.
At n=2 the conditional RMS values have means 0.70769 and 0.38327 µrad
and standard deviations 0.05674 and 0.00490 µrad. Mixture RMS changes
from 0.60106 and 0.22421 at n=1 to 0.70996 and 0.38330 µrad at n=2.
The population excludes spatial error. No calibrated distribution is implied.

用 ensemble 分析可复算离散联合分布。source 说明概率依据，model 是单个
普通模型。parameters 和 readings 分别用输入、输出斜线路径映射到调用方
提供的 SI 单位标签。samples 每行给正概率 probability 和包含全部参数
绝对数值的 values。概率和为一，任一工况求解失败即报从零开始的序号。
各工况应保持读数的物理含义一致。columns 先列参数再列读数，样本矩阵、
均值、标准差和总体协方差均按此顺序，协方差单位是两列单位之积。
无需独立性或线性化。零均值随机曝光另按概率平均条件角协方差，再由
对角线开方得到混合均方根，不能直接平均各工况均方根。

合成固定面片用 81、99 MN/m 分别配 120、80 µs 边缘时延，两窗名义
错时为 90、0 µs，另加共同的 ±10 µs 独立时钟误差。四种组合等概率。
n=2 条件均方根标准差分别为 0.05674、0.00490 µrad，混合均方根从
n=1 的 0.60106、0.22421 变到 0.70996、0.38330 µrad。上述假设不含
空间误差或额外测量噪声，未作实测标定。

[Weighted sliding events and absent transitions · 滑移事件和未出现工况的加权统计](passive_events.md#conditional-transition-times--转换时刻的条件统计)

## Pair designs on shared draws · 同一组输入比较设计

```sh
python benchmarks/paired_window.py
python benchmarks/paired_window.py --emit 0 | os-physics --analysis ensemble - --fields comparison/effects/0
```

An ensemble request can include comparison with a second model B and a
nonempty criteria mapping from selected reading paths to target, limit and
tie (all in reading units). A and B must use identical input and output
paths, frames, units and parameter meanings. Each draw replaces the same
absolute parameter values in both cases. Use this for shared uncertainty.
The two samples tables follow the original columns. Effects follow criteria
order and include their path. Difference is B−A. Improvement is
|A−target|−|B−target|. The better and worse probabilities use improvement
above tie or below −tie. Equality is tied. Exceedance requires absolute
deviation strictly greater than limit. Newly exceeding and recovered
probabilities count only transitions across that limit, with total draw
probability as denominator. These are discrete scenario probabilities.

The [transmission study](transmission.md) compares free thickness with
both z faces locked. Synthetic binary dn/dT and expansion deviations
have prescribed correlation. At −1, 0, +1 the free design exceeds 50 µrad
with probability 0, 0.25, 0.5 respectively. The locked one exceeds with
probability 0.5 throughout. Under independence it improves mean absolute
error by 2 µrad yet doubles the exceedance probability. The paired
difference has 20 µrad standard deviation throughout since the common
index contribution cancels. This optical comparison omits stress optics,
support realization and uncertainty in the assumed probabilities.

ensemble 可选 comparison，内含第二个 model 和 criteria，按读数路径指定同单位
目标 target、允许偏差 limit、平局范围 tie。两设计的路径、坐标、单位与参数含义
须相同。逐样本用同一绝对值覆盖参数，适用于共同偏差。结果按判据顺序列出路径。
差为 B−A，改善为 A 到目标绝对距离减 B 到目标绝对距离。改善超过 tie 为更好，
低于负 tie 为更差，边界归平局。超差指绝对距离严格大于 limit。新增超差及恢复
合格均以全部样本概率为分母。合成窗口例对比自由厚度与两面轴向固定。两材料参数
相关系数 −1、0、+1 下，自由方案超过 50 µrad 的概率分别为 0、0.25、0.5，固定
方案均为 0.5。独立时固定方案平均绝对误差改善 2 µrad，超差概率却翻倍。共同
折射率项抵消，差值标准差恒为 20 µrad。未计应力光学、支承实现及概率假设误差。

### Check example discovery · 检查算例覆盖

```sh
python -m unittest discover -s tests -p test_replay_coverage.py
```

This quick check compares the model and analysis registries with the
example kinds and the fixtures in benchmarks/replay_all.py. It reads
study files and checks the existence of input generators. Run the two
installed checks above to actually execute the generated cases and
compare numerical outputs.

轻量检查比对模型、分析方法与示例及复算输入列表，读取研究文件并检查输入生成脚本
是否存在。实际执行和数值比对仍需运行上方两个安装版复算脚本。

### Replay a design change / 回放工况差值

```sh
os-physics --analysis variants studies/stop_variants.json --fields rows/1/delta
```

Put the original model in `base`, and map each name in `variants` to
existing input paths and replacement values. Every row starts from
the same base. Optional `analysis` in the input selects a named operation
such as `calorimetry` on each case. Nesting `variants` is unsupported.
Use a metric name without slashes mapped to a scalar output path in
`metrics` for replay. An array of paths still works for direct comparisons.
Each delta is variant minus reference, or null when either reading is
null. Order is the reference followed by JSON insertion order. Preserve
that order for indexed replay and check the row name.

The synthetic 3 µm gap releases the oblique stop. Relative to the
reference, the signed force increases 462.264 N, the stored energy
falls 0.213688 mJ and z moment increases 6.00943 N m. Record with
analysis `variants` and a reading such as `rows/1/delta/load_N` in N
using the project instructions above.

将基准输入放在 `base`，各工况独立替换已有路径。输入中的 `analysis`
可选具名分析，例如 `calorimetry`，不可嵌套工况比较。回放时用不含
斜线的指标名映射标量路径，旧路径列表仍可比较。差值为工况减基准，
任一读数为空则差值为空。首行为基准，之后按 JSON 输入顺序，按索引
回放需保持顺序并核对行名。合成杆间隙增至 3 µm 后开离，有符号法向力
增加 462.264 N，储能减少 0.213688 mJ，z 力矩增加 6.00943 N m。

## Instrument records / 仪器复算记录

```sh
python -m pip install .
python benchmarks/replay_instruments.py --save ../instrument-records
OPENBLAS_NUM_THREADS=1 python -m os_physics.project ../instrument-records/stop_fit.json
```

Use a new directory or omit `--save` for temporary checks. Select cases
with repeated `--case` flags. The script checks installed Python sources
against the checkout. It generates the inputs from the repository,
runs the installed CLI and project recorder from a temporary directory
without PYTHONPATH, compares all output fields, then reruns each saved
project against selected scalar readings. A dirty working tree marks
the revision accordingly. Zero absolute tolerances check repeatability
in this installation only. Keep all JSON files with their environment
details. Multiple plausible parameter sets, under-resolved mesh or
inadequate sampling still require physical checks.

用全新目录保存，省略 `--save` 仅临时检查。可重复指定 `--case` 选取算例。
脚本先比对安装版和检出目录源码，再从仓库生成输入，在临时目录清除
PYTHONPATH 后分别运行安装版命令行、工程记录与回放。完整字段应与工程
记录一致，回放核对指定标量。零绝对容差仅用于同环境复算。保留记录中的
版本与环境信息，另行检查多解、网格及采样误差。

### Reading three decisions / 复核三个判断

```sh
python benchmarks/replay_instruments.py --case fixture_patch --case probe_window --case tank_bath
```

| Record / 记录 | Compare / 比较 |
|---|---|
| fixture_patch | 17.21 nm, 298.98 K, uniform / 均匀换热。23.0106 mN > 23 mN |
| probe_window | 9.5–10 s, slow < 310 K < fast / 慢探头漏报 |
| tank_bath | 0.01 W/K, export + 2σ = −5.269 + 2 × 1.292 < 0 J / 净输运为负 |

The fixture record preserves one counterexample. Repeat the full mesh
and bath scan before selecting a clearance. The probe record compares
three indicators of the same computed field. The tank record uses a
known bath. See the linked studies in the README for the omitted-loss
comparison and sensitivity to fit bounds.

夹具记录只复现一个反例，选型前需重跑网格与热浴扫描。三支探头共用同一
计算温场。量热回放假设热浴已知，忽略漏热的对照及拟合边界敏感性见首页链接。

### Release and heating records / 开离与加热记录

```sh
python benchmarks/replay_instruments.py --case shoe_history --case tank_power
python -m benchmarks.shoe_history --gap-um 5.12 | os-physics --analysis stop_starts - --fields changes/0/events
python -m benchmarks.tank_power --emit | os-physics --analysis tank_scale - --fields holdout/heat/total_exported_J
```

The saved 5.15 µm gap record includes the interpolated shift, temperature
difference and finer cumulative heat. At 5.12 µm the event sequences differ
and no shift is available. In the heated tank record, total_exported_J
sums the signed holdout transport across intervals. Temperatures are held
out but the new heater is metered. Replay checks the same implementation.
For independent time integration run `python -m benchmarks.shoe_interior`
and `python -m benchmarks.tank_power` separately.

5.15 微米间隙记录保存开离时差、温差和细档累计热量。改为 5.12 微米时
事件序列不同，无可比时差。量热记录对留出段各区间有符号输运求和，留出温度，
仍使用该段功率观测。工程回放检验同实现复现，独立时间积分对照另跑上述两例。

### Window and wall share / 接触时窗与壁面分流

```sh
python benchmarks/replay_instruments.py --case shoe_window --case tank_split
```

The window project stores sampled signed pressure and two triangulations.
Replay starts at that interface. Regenerate the input to rerun the synthetic
P1 thermal calculation. The tank project stores synthetic observations
and fits the wall share, including a common meter zero. Check rank before
comparing predictions when changing its basis.

时窗工程从已采样的有符号压强和两组三角形开始回放，需重新生成输入才能重算合成
热过程。量热工程保存合成观测，拟合壁面分流和共同表计零点。更改基函数后先检查
秩再比较预测。

### Time above a temperature limit / 超温时长

```sh
os-physics --analysis temperature_duration studies/temperature_duration.json --fields union,channels
```

Give synchronized increasing times in seconds and one positive Kelvin
series per name. With rates_K_s for all names use cubic Hermite interpolation,
otherwise linear. The synthetic left channel follows 321−16(t−0.375)² K,
the right follows its time reversal. Each spends 0.5 s above 320 K and
the union lasts 0.75 s. Removing the supplied rates makes both linear
interpolants stay below 320 K. The brackets cover only the assumed
polynomials under the [coefficient guard](shoe_turn.md#time-above-320-k--超温时长).
A nonzero guard leaves a plateau at the threshold ambiguous.

同时采样的各路正绝对温度共用递增秒表。有全部温度变化率时用三次
Hermite 插值，缺省线性。合成左右测区各超过 320 K 半秒，重叠四分之一秒，
合计 0.75 秒。删去变化率则全程低于门槛。区间只针对所选插值与系数
余量，未计观测或动力学误差。恰好等于门槛的平台在非零余量下保留未解。

### Reading and slope tolerances / 读数与斜率公差

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("studies/temperature_duration.json")),error_K=0.1,rate_error_K_s=1)))' | os-physics --analysis temperature_duration - --fields union
```

Optional absolute errors apply at each knot and channel. For Hermite data
at fractional time u of a step h, the temperature basis weights are
nonnegative and sum to one. The absolute slope weights sum to h u(1−u).
Bracket the union using the nominal curves shifted both ways by
error_K + rate_error_K_s h u(1−u). Linear records allow only temperature
error. outer_duration_s is conservative because neighboring steps share
one slope and may require opposite deviations. It does not ensure all
perturbed records are physical. Nominal duration_s remains available.

各时刻各路输入可指定统一的温度与变化率绝对误差。步长 h 秒、归一时间 u
时，三次插值温度权重和为一，斜率权重绝对值之和为 h u(1−u)，据此
上下平移求超温时长外界。相邻两段可能要求同一斜率向相反方向变化，
外界未必可达。保留标称区间，不保证所有扰动满足物理条件。线性历程
只允许温度公差。

### One rate at each knot / 相邻插值段共享斜率

```sh
os-physics --analysis thermal_slopes studies/thermal_slopes.json --fields independent,maximum
```

One sensor at 319 K at 0, 1 and 2 s has nominal zero slopes with ±8 K/s
tolerance. Each interval separately permits 319+8u(1−u) K, hot for
√0.5 s above 320 K. The required slopes at 1 s conflict. For each knot,
divide its rate range into panels cells. For a maximum use the higher
left rate and lower right rate of each cell pair, reversed for minima.
These choices bound the interpolant pointwise. Dynamic programming sums
duration bounds along compatible cell paths. Repeat on actual grid
vertices for a witness with one slope per knot. With eight cells the
maximum lies between 0.70710 and 0.75837 s, versus 1.41422 s allowed
without coupling. Cost per interior step scales quadratically in panels.
The model requires a positive lower temperature envelope.

单路温度在 0、1、2 秒均为 319 K，斜率 0±8 K/s。若分别最大化两段超过
320 K 的时长，中点斜率需同时取 −8 和 +8。将每个斜率区间分成 panels 格，
用每对格的左高右低端点求上界，反之求下界。动态规划累加可相连格子的
时长，再用真实网格点求共享斜率见证。八格时最大超温时长介于
0.70710 和 0.75837 秒，逐段独立上界为 1.41422 秒。仅针对给定三次
插值、独立输入公差与系数余量。要求温度下包络为正。内段成本随格数平方增长。

### Common slope errors across zones / 多测区共用斜率误差

```sh
os-physics --analysis thermal_slopes studies/thermal_zones.json --fields rate_model,independent,maximum
```

Supply matching named temperature and slope arrays on the same time grid.
Each knot has one additive slope error in K/s shared across all zones and
both adjoining segments. Temperature errors may vary independently.
The graph optimizes time with **any** zone above threshold, counting overlaps
once. Within each segment all channels respond to the same error with the
same Hermite basis signs, so the cell corners still bound the union.
In this synthetic example different zones dominate successive seconds.
Allowing opposite errors at 1 s would give two hot intervals of length
√0.5 s each. With shared errors the maximum lies between 0.7071056 and
0.7071076 s. The witness starts with 319 + 8t(1−t) K on the left.
The bounds assume the specified interpolation and coefficient guard.
Separate sensor rate errors would require a different model.

同一时间网格上按名称提供温度和斜率。每个时刻的斜率加性误差由各测区及相邻
两段共用，温度误差可独立变化。每段内各通道对应的 Hermite 基函数同号，
格子端点仍可包围任一区域超温的并集时长，重叠只计一次。合成例中两区先后
占优，若允许 1 秒时误差相反，两段均可超温 √0.5 秒。共用误差时最大时长
在 0.7071056 至 0.7071076 秒之间，见证解左区首段为 319 + 8t(1−t) K。
限指定插值与系数余量，各区独立斜率偏差不在此模型中。

### Separate thermometer groups / 独立温度计分组

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("studies/thermal_zones.json")),rate_groups={"left":"A","right":"B"})))' | os-physics --analysis thermal_slopes - --fields maximum
```

Use the same group name for sensors sharing an additive slope error.
Distinct groups can choose independent errors at a knot, still continuous
in slope across the knot for each channel. With groups A and B the left
and right sensors can take −8 and +8 K/s respectively at 1 s. The two
hot parabolas then attain √2 s of union exposure. This comparison changes
only the error model. The Cartesian graph stores up to
(intervals) × (panels + 1)^(2 × groups) edges. Explicit group requests
default to `max_edges=1000000`. Reduce panels or set a suitable budget.
Omit the mapping for a single common error.

同组仪表在同一时刻共用斜率加性误差，异组可独立选择，每条曲线的相邻段仍须
共用节点斜率。上例只改变分组，1 秒时左右可分别取 −8、+8 K/s，两段抛物线
合计可达 √2 秒。笛卡尔图最多存储段数乘 (panels + 1) 的 2 倍组数次方条边。
显式分组时默认上限一百万条，可减少 panels 或调整 max_edges。不分组时
所有测区共用误差。

### Archive all installed analyses / 归档全部安装版分析

```sh
python -u benchmarks/replay_all.py --save ../analysis-records
python -m os_physics.project ../analysis-records/thermal_slopes.json
```

Choose a new directory. Each successful analysis writes one complete
project after the CLI fields match the API and the selected reading
survives JSON replay. A failed run can leave a partial directory.
Check the exit status. The three installed replay scripts first compare
the Python package files imported outside the checkout with checkout
sources and flag a dirty checkout in the revision. This check does not
identify binary dependencies, verify a separate console wrapper or
detect changes during a run. Keep the environment and tree fixed.
Replaying the same implementation checks reproducibility only.

请选择新目录。每项分析在命令行与 Python 完整场一致且指定读数通过
JSON 回放后写出一个完整项目。失败可留下部分文件，请核对退出状态。
三个安装版脚本先在检出目录外定位安装包，比对 Python 源文件，
并在版本中标记未提交改动。此检查不核验二进制依赖、独立的命令行
启动器或运行中发生的变动，请固定环境和工作树。同实现回放仅核对复现。

### Check a full analysis archive / 检查完整分析归档

```sh
python -m os_physics.project ../analysis-records --check-analyses
```

Run against a directory created by `benchmarks/replay_all.py --save`.
In Python call `os_physics.project.replay_analyses(directory)`.
The result lists missing and unexpected JSON files by stem, the recorded
revisions and each method's result. An unreadable or mismatched record
is marked unresolved. Other matching cases still run. For each case
`within` tests the selected readings with their declared absolute
tolerances, while `fields_equal` compares the entire decoded field tree
without a numerical tolerance. Thus readings can pass even if another
field has changed. The command returns 1 unless all installed analyses
are present exactly once under their own names, no extra JSON stems are
present, one revision is recorded and both comparisons pass throughout.
The report shows environments for interpretation. This strict check
neither authenticates a revision nor establishes independent accuracy.
Older individual records remain replayable without this directory check.

使用上节生成的目录。报告按文件名列出缺失与多余项、记录版本及各项结果。
文件无法读取或方法名不符时标记未决，继续检查其他项目。within 按指定绝对
容差核对所选读数，fields_equal 则比较整个解码后的字段树，不加数值容差。
即使读数相符，其他字段仍可能变化。只有目录中 JSON 名称恰好覆盖当前全部
分析、均与记录方法名一致、记录版本唯一且两项比较全部通过时才返回 0。
环境信息供核查差异，不能据此认证版本或证明物理准确度。仍可单独回放旧记录。

[Replay registered loads and constraints / 复算注册载荷与约束](mesh.md#rebuild-from-two-msh-files--从两份网格重建并复算)
is included as `import_loads` in replay_all. Older archives can still be
checked individually. Their coverage report lists the absent analysis.
旧归档仍可逐项复算，完整覆盖报告会标明缺少该项。

### Heating under a probe / 探头下的热量分配

```sh
os-physics --analysis panel_partition studies/panel_partition.json --fields fractions,predictions_K/mid
python -m benchmarks.panel_record | os-physics --analysis panel_partition - --fields feasible,fractions
```

The installed analysis takes pure temperature responses in K in the order
solid, bead, rejected. Use a single unknown split across all named readings.
The second command regenerates the synthetic inputs from the checkout.
An edge probe covers half the depth. The 32×8 response model uses 64×16
synthetic switch and cooling readings with ±0.25 mK allowances. Direct
heating of the bead can account for 9.638–10.074%. The withheld 50 ms
rise spans 0.312714–0.313578 K (rounded). These limits assume fixed
linear responses and exclude model error. Empty feasible sets have no
fraction or prediction fields. Check feasible before selecting fields.

按固体、探头、未吸收的顺序给出三组纯响应，各时刻共用同一分配比例。
用关断和冷却两个合成读数限制分配，50 ms 留出预测不参与拟合。温升单位 K，
输入需使用相同基准。先查 feasible，无解时不给分配或预测。此范围仅适用
给定线性响应。第二条命令可在检出中重新生成输入。旧的 36 项分析归档
仍能逐项复算，按当前目录检查时将报告缺少 panel_partition。

### Vary pure responses / 纯响应误差

```sh
python -m benchmarks.panel_uncertainty --radii-K 0 .0002 .0003
```

Optionally add `response_errors_K` to the panel_partition input. Each named
triple supplies independent nonnegative absolute radii for the pure
responses, ordered as above. Omitted rows have zero error. By default
a split is feasible if some realization fits all observed intervals.
With `require_all: true` the same split must fit for every realization.
Nonnegative weights put each extreme at a corner. The reported predictions
include the allowed response variation and respect the observed intervals.
Errors shared between readings would require additional constraints.
Omit both new inputs to reproduce earlier fields exactly.

给每个纯响应指定独立的绝对误差半径，缺省行取零。默认保留至少有一组
响应能匹配全部观测的分配，require_all 为真时要求每组允许响应都能匹配。
以 0.2 mK 假设半径为例，直接入探头比例两种范围分别约为
9.46–10.25% 和 9.81–9.90%。半径改为 0.3 mK 后前者仍可行，后者为空。
结果包含响应变化对留出读数的影响。独立误差假设不描述共同偏差，
示例半径没有经过网格误差标定。

### One thermometer zero / 共用测温零偏

```sh
python -m benchmarks.panel_uncertainty --radii-K .0002 --bias-K -.0005 .0005
```

Use `shared_bias_K` = [low, high] for one unknown offset added to every
indicated reading. In this mode `joint_vertices` lists solid, bead, rejected
fractions and the offset in K. The fraction triples in `vertices` are their
distinct projections and may include interior points. `predictions_K` includes
the same offset even for holdouts. With require_all, choose one split and
one offset that work for every allowed set of independent responses. For
small studies the solver enumerates triples of active planes. A fixed bias
only needs pairs.

共用零偏加在全部示值上，留出预测也包括同一个偏置。joint_vertices 每行
依次为固体、探头、未吸收比例和零偏 K。vertices 只列不同的比例投影，
可能包含投影内部点。require_all 要求固定同一个分配与零偏，再遍历允许的响应。
在 0.2 mK 独立误差与 ±0.5 mK 共用零偏假设下，探头分配可行范围约
9.27–10.44%，对全部响应都适用的范围约 9.62–10.09%。仅适用小规模线性问题。

## Can a heater change hide a difference? / 功率跳变能掩盖差异吗？

```sh
os-physics --analysis panel_jump studies/panel_jump.json --fields first_overlap
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_history --times .005 .1 | os-physics --analysis panel_jump - --fields first_overlap
```

Use os_physics.panel_jump.solve with two or three increasing times_s
after a cold start. Supply nominal rises step_K and delayed_K, one
row per jump_s, in the same order. For jump j and reading t, the
delayed entry is the step at t−j or zero for t≤j. Use one linear
time-invariant model per table. Keep the same offset within bias_K
for all its readings. allowance_K is independent per reading.
Each hypothesis may fit different gains before and after j within
1 ± relative. With shared_time true compare the same jump time,
otherwise check every ordered combination of listed times.

first_overlap brackets the smallest absolute gain change cap allowing
a common reading vector, including touching. Null means no overlap
within the allowed gain range. Inspect checks for each pair and timing.
At cap d the gain box is the sum of a common segment of radius
relative−d/2 and two segments of radius d/2. Project onto perpendiculars
to every generator in 2D or cross products of generator pairs in 3D.
The support inequalities are affine in d. Rational arithmetic treats
the supplied numbers as exact, without bounding their physical errors.

The synthetic 100 mW study uses a Q2 reference, a 32×16 cosine model
and jump times 4, 5 and 20 ms. Adding a 20 ms reading to 5 and 100 ms
moves first overlap from 1.011% to 1.058%. Recheck discretization
before using a 1% limit. See [sensor assumptions](mesh.md#move-the-jump-independently--独立移动功率跳变时刻).
Earlier archives remain replayable and may omit panel_jump in coverage.

冷启动后给两或三个递增时刻（秒）。每个线性时不变模型输入标称阶跃温升
step_K 和按 jump_s 排列的 delayed_K。第 j 秒跳变时，t 秒的延迟项取
t−j 秒阶跃，t≤j 时为零。各模型可分别选取 bias_K 内固定零偏和
1 ± relative 内前后增益，各读数另有独立 allowance_K 误差。
shared_time 为真时两个模型采用同一跳变时刻，否则遍历给定时刻的笛卡尔积。

first_overlap 包围首次能给出相同读数向量的绝对增益跳变上限，包含相切。
无交集返回 null，逐对逐时刻见 checks。把增益范围分解为共用和两个独立
线段，二维取生成方向的法向，三维取两两叉积，在各方向求对跳变上限的
线性约束。仅对输入数值作有理运算，未计物理误差。合成 100 mW 算例用
Q2 参照和 32×16 模态，跳变可在 4、5、20 毫秒。5、100 毫秒两次读数
间补测 20 毫秒使首次重叠从 1.011% 升至 1.058%。1% 判定仍需复核离散。
旧归档可逐项复算，按新目录检查可能缺少 panel_jump。

### Between switch times / 跳变时刻之间

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("studies/panel_jump.json")), monotone_bins=True)))' | os-physics --analysis panel_jump - --fields timing
```

Enable monotone_bins only when each delayed response stays between
its tabulated endpoints. For example, a collocated heater and sensor
in a linear symmetric thermal model with positive mass and stiffness
give a sum of rising modal steps with nonnegative weights. A stable
first-order readout with nonnegative impulse response preserves this.
Ordered samples alone do not establish that assumption.

For a cap d, moving the jump within one bin changes each prediction
from its midpoint-response model by at most d times half the endpoint
difference in magnitude. Allow each reading to vary independently
inside that box. The relaxed threshold gives a lower bound, and
a sampled overlap gives an upper bound. In timing, separate means
all relaxed sets are disjoint. A null upper alone leaves the interior
unresolved. first_overlap still refers only to the listed times.
The example gives about 1.011–1.058% conditional on exact input
samples over 4–20 ms. It excludes physical and inversion errors.

仅在每项延迟响应都落在相邻端点值之间时启用 monotone_bins。例如正定
对称线性热系统同点加热测温时，模态阶跃是非负权重的递增项之和。
非负脉冲响应的一阶读出保持单调。仅凭采样有序不能证明该假设。
跳变上限 d 乘端点响应差绝对值的一半，给出偏离端点平均响应模型的
逐读数余量。允许各读数独立变化，放松求下限，用采样相容求上限。
timing 中 separate 表示全部放松集合仍分离，仅 upper 为空时内部可能
未决。first_overlap 仍只针对列出的时刻。示例 4–20 毫秒约为
1.011–1.058%，假定输入准确，未计物理和反演误差。

### Locate archive differences / 定位归档字段差异

```sh
python -m os_physics.project ../records --check-analyses --field-changes
```

Use the directory produced by benchmarks/replay_all.py. The optional
changes list compares arrays by index. In pattern a null marks an array
index. Each numeric group reports the count and two actual paths with
their saved and recomputed values. absolute is the largest absolute
change, scaled the largest absolute change divided by the larger of
the two magnitudes at that entry. The paths may differ. For opposite
nonzero values of equal magnitude the scaled result is 2, even for
a rotation near 10⁻²⁰ rad. Check units and physical scale. A null
absolute magnitude indicates overflow in conversion to float.

A key example records presence on each side. A length change compares
only common indices and records both lengths. Type and nonnumeric
value changes keep the first example. No mode rematching, tolerance
adjustment or aggregation across key paths is performed. Original
fields_equal, within, complete and exit status still apply.

目录由 benchmarks/replay_all.py 生成。可选 changes 按下标对齐数组，
pattern 中 null 代表下标。每组数值差异给出次数及实际位置、原值和
复算值。absolute 取差的绝对值最大处，scaled 取绝对差除以该位置
两数最大绝对值的最大处。两处可以不同。等大反号时后者为 2，即便
转角仅约 10⁻²⁰ rad，也要结合单位和物理量级判断。绝对差转浮点
溢出时 magnitude 为空。key 记录键是否存在，长度变化记录双方长度
且仅比较共同下标，类型或非数值变化保留首例。未重配模态、修改
容差或合并不同键路径。原有字段相等、读数判据、完整性和退出码不变。

### State changes during replay / 回放状态变化

With `--check-analyses --field-changes`, numeric groups list all
`sign_changes` between negative, zero and positive and all
`integer_changes` between two integer values, when present. Inspect the
paths and both values. An integer can be a count or a physical quantity.
Boolean flags differ from numeric 0 and 1 even without diagnostics.
A change in sign near zero alone cannot establish a physical reversal.
Reading tolerances remain as recorded.

用 `--check-analyses --field-changes` 查看各组数值中负、零、正之间的全部
变化及整数之间的变化。按具体路径核对原值与新值，整数也可能是物理量。
即使关闭诊断也区分布尔状态与数字 0、1。近零变号不足以认定物理方向反转。
读数沿用归档容差。

### Do the same comparisons still hold? / 工程判据是否变化？

After generating records with the installed package, run from the checkout
with each environment. Keep the original archive unchanged.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m os_physics.project ../records --check-analyses --field-changes
python -m benchmarks.replay_decisions ../records studies/replay_decisions.json
```

The second command checks only the named comparisons, independently of
the archive verdict. Each rule compares a scalar path to another path
or a numeric limit in the declared unit. Check units and array ordering
before reusing rules. Exact ties count as a separate outcome. A changed
relation or unresolved case returns 1. The synthetic study deliberately
includes four zero tests sensitive to numerical dependencies.

In the Python 3.12.14 Linux run recorded in #814, moving from NumPy 2.6.0,
SciPy 1.18.1 and mpmath 1.4.1 to 2.3.5, 1.17.0 and 1.3.0 changed all
four zero tests. The order of full-rank layouts stayed the same. All
channels gave the lowest leakage and noise. Split had lower leakage
than tip but higher noise. This comparison covers the returned modes
and the assumed noise model only.

用同一份归档在不同环境下执行以上两条命令。第二条独立检查规则文件中的
标量路径与同单位路径或常数之间的关系，保留相等这一结果。复用时须核对单位
与数组顺序。关系改变或未决均返回 1。#814 的合成对照刻意保留四项敏感的零值
比较，换依赖后四项均变。满秩布局排序未变，全通道的泄漏和噪声最低，分散布置
比端部布置泄漏低但噪声高。限于所返模态与指定噪声，不改变原归档检查结果。

### Four zero tests / 四项零值对照

Run `python -m benchmarks.replay_zero ../records/tank_scale.json`.
The two rotations use uniform full triangles and linear displacements.
Integrating centered barycentric products reduces each fit to three
equally weighted vertices. Rational arithmetic on the returned binary
inputs gives zero for the yz gauge z rotation and side patch x rotation.
In the four-point survey, centered x and y are orthogonal and both
annihilate the common reference. Each slope variance is 1/36 × 10⁻¹²
and their covariance vanishes. Arrays give numerical and reference
values in that order. These controls use the checkout fixtures.

The tank uses the archived input. Exact summation of its **returned**
energy terms at index 14 still gives −1.27 × 10⁻¹³ and +4.41 × 10⁻¹³ J
in the two environments above. This locates a difference upstream of
the final ledger sum. It does not bound time integration or fit errors.

两项转角使用仓库算例的整片均匀线性三角形。形心化后面积矩等价于三顶点
等权求解，用输入浮点值的精确有理数表示得到两个零。四点测量的两列中心化
坐标正交，共模偏移被抵消，故斜率协方差也为零。数组依次为数值解与对照。
水箱用归档输入。第 14 号区间返回的能量项即使精确相加，换环境后仍从
−1.27 × 10⁻¹³ 变到 +4.41 × 10⁻¹³ J。差异在最后求和前已存在，不能由此
推断时间积分或拟合误差上界。

### Freeze the tank fit / 固定水箱拟合参数

For a successful `tank_scale` fit, request `return_log_parameters=true`
to obtain natural logs of the numerical SI parameters in `parameter_order`.
Reuse them directly to avoid taking the log of rounded exponentials.
In the checkout use the same synthetic archive in both environments.

```sh
# Environment A
python -m benchmarks.tank_frozen ../records/tank_scale.json > ../A.json
# Environment B
python -m benchmarks.tank_frozen ../records/tank_scale.json --freeze ../A.json > ../B.json
# Environment A
python -m benchmarks.tank_frozen ../records/tank_scale.json --freeze ../B.json
```

The benchmark retains the case to check matching inputs. It assumes the
two-inlet synthetic fixture and compares against its independent
temperature-coordinate generator. In #814 the sign at interval 14 followed
the seven fitted log parameters in both directions. Holding them fixed
reproduced the same reported imbalance and total exported heat in the
other environment. The exported heat differed from the generator by
about −3.46 × 10⁻¹⁰ J even though the balance residual was much smaller.

拟合成功时可选取 SI 数值的自然对数参数，顺序见 `parameter_order`。按上述
顺序在两个环境间交换，避免对取指数后的舍入值再求对数。脚本保留输入供核对，
限合成双入口算例。第 14 号区间热账残差的符号跟随七个拟合参数，双向固定后
残差和总输出热量均复现。与独立温度坐标生成器相比，输出热量差约
−3.46 × 10⁻¹⁰ J。局部热账闭合程度不能替代输出热量的误差估计。

### Replay a cluster / 复算近频模态组

```sh
# Environment A, then B
python -m benchmarks.replay_cluster ../records/modal_design.json > ../cluster.json
python -m benchmarks.replay_cluster ../records/modal_design.json --reference ../cluster.json
```

Compare the channel projections before noise whitening. For each layout
inspect principal angles after whitening, rank and normalized errors
on omitted channels. The center layout lacks rank. In #814 all nine
frequencies and channel projections were identical across environments.
The tip, split and all-channel target spaces gave angles below 8 × 10⁻¹⁶ rad.
The leakage changes arose downstream of projection. Equal sampled
spaces cannot establish agreement throughout the solid.

先比较噪声白化前的通道投影，再检查白化后各布局的主角、秩与留出通道归一化
误差。中心布局秩不足。#814 的九个频率和投影逐项相同，其余三种布局目标
子空间主角均低于 8 × 10⁻¹⁶ rad。泄漏差异出现在投影之后。测点子空间一致
不能推出整个实体场一致。

### Interpreting runtime metadata / 解释复算环境

New project records include mpmath, Python implementation, system and machine
alongside Python, NumPy and SciPy versions. The `thread_requests` object
records selected BLAS and OpenMP environment settings. Missing means unset,
null means the setting was outside the recorded decimal format. These are
requests only. Actual thread counts, linked libraries and CPU dispatch can
differ. Older records keep their original metadata. Neither missing nor
different environment metadata changes numerical tolerances.

新记录补充 mpmath 版本、Python 实现、系统及机器架构。thread_requests
仅记录选定 BLAS 与 OpenMP 线程数设置，缺项表示未设置，null 表示不符合
所记录的十进制格式。实际并发数、链接库与处理器指令分派仍可能不同。
旧记录保留原环境字段，不因缺项或差异改变容差。

The optional `linear_algebra_build` reports BLAS and LAPACK build names
and versions separately for NumPy and SciPy. Null denotes missing or
unrecognized metadata. A generic blas declaration may resolve to a
different provider at runtime. Paths, full build logs and flags are
excluded. Compare these hints before exchanging frozen fields.

可选字段 linear_algebra_build 分别记录 NumPy 和 SciPy 构建时声明的
BLAS、LAPACK 名称与版本，缺失或无法识别时为 null。通用 blas 名称
在运行时可能指向不同实现。不保存路径、完整构建日志或编译选项。
交换冻结字段前可先比较这些线索。

### Check leakage independently / 独立核查泄漏增益

Run `python -m benchmarks.replay_leakage ../records/modal_design.json --digits 60`
in each environment. For static layouts with full target rank, compare
whitened SVD against high precision generalized least squares in sensor
coordinates. Given target and omitted projections A and B and covariance
C, form X = C⁻¹A and L = (XᵀA)⁻¹XᵀB. The gain is the square root of the
largest eigenvalue of LLᵀ. Increase precision for ill-conditioned inputs.
This check takes the binary projection and covariance as given.

In #814 the Cholesky factors and whitened matrices agreed exactly.
The singular values differed. Both environments gave high precision
gains of about 2.003863845 (tip), 2.003862641 (split) and 1.844878142
(all). The center layout lacks rank. This leaves model error open.

对满秩静态布局，用高精度传感器坐标广义最小二乘独立复核白化后的奇异值
分解。输入为已有浮点投影和协方差，病态时应增加精度。#814 中两环境的
Cholesky 因子和白化矩阵完全一致，奇异值出现差异。高精度增益确认全通道
最低、分散布局次之、端部最高。中心布局秩不足。未检验模型误差。

### Locate the first changed fit evaluation / 找出拟合首次分歧

Use `return_fit_trace=true` on `tank_scale` for log coordinates,
normalized residuals and their Jacobian at each new evaluation, including
trial steps. Rows follow training runs, time, wall then probe and any
appended meter residuals. Columns follow `parameter_order`. The trace can
be large. Disabling it keeps the original results.

```sh
python -m benchmarks.tank_trace ../records/tank_scale.json > ../trace.json
# Change environment
python -m benchmarks.tank_trace ../records/tank_scale.json --reference ../trace.json
```

In #814 both SciPy versions agreed on the first residual and Jacobian.
The next step changed two coordinates, by up to 6.94 × 10⁻¹⁸ in log
drift gain. Both stopped after seven evaluations with the same status.
Changing only NumPy preserved all seven evaluations but changed reported
singular values and propagated uncertainties.

可选记录包括试探步在内的每次新求值，含对数参数、归一化残差及其雅可比。
按训练工况、时间、壁温和探头顺序排列，仪表残差另附，列按 parameter_order。
记录可能较大。#814 两个 SciPy 版本的初始残差和雅可比一致，下一步两个
坐标改变，对数漂移增益差最大约 6.94 × 10⁻¹⁸。同为七次求值且终止状态相同。
单换 NumPy 时七次求值完全一致，奇异值和传播后的不确定度仍有变化。

### Which change crosses 3.9 microstrain? / 哪项变化跨过 3.9 微应变？

Run `python -m benchmarks.replay_axial --steps 32` and repeat with 64
and 128. The synthetic unit tetrahedron has a 20 kg free axial mass,
240 kN/m stiffness and a 50 kg base participation load coefficient.
Advance each linear acceleration segment from the preceding displacement
and velocity by an affine particular solution plus a damped sinusoid.
The first pulse strain energy is about 1.808182665560561 µJ.

For the separate constant drive, filter both the exact cosine response
and its piecewise linear interpolant before sampling. The absolute
asynchronous mean difference is 3.867594 µstrain in continuous time.
At 32 steps it is 3.909595 µstrain in both #814 environments, above an
illustrative 3.9 limit. At 64 and 128 steps it is 3.869384 and 3.870316.
The interpolation error is nonmonotone. This calculation keeps the
spatial model fixed. The continuous result is not a continuum-solid test.

单位四面体的轴向等效质量为 20 kg，刚度 240 kN/m，基座加速度载荷系数为
50 kg。分段线性激励用仿射特解和阻尼正弦解逐段衔接。脉冲首步应变能约
1.808182665560561 µJ。另对恒加速度，分别滤波连续解和线性插值，再按两组
时刻采样。示值差绝对值连续解约 3.867594 微应变，两环境 32 步均为
3.909595，跨过示例门槛 3.9。64 和 128 步分别为 3.869384 和 3.870316，
插值误差并不单调。只对固定空间离散核对时间误差。

The historical #814 survey results above precede the
[common reference correction](transmission.md#large-common-references--大共模偏移).
Replaying those records after the correction can change the last digits
of χ² even with identical dependencies. Preserve the old archive and its
zero-tolerance failure. Use a separate directory for a new reference.

上文 #814 的测量计算在共模修正之前。修正后即使依赖相同，χ² 末位也可能
改变。应保留旧归档及其零容差失败，新基准另存。

### Strict rank at a frozen projection / 固定投影的秩判据

Run in the source checkout. Exchange the same frozen file across environments.
在源码目录运行，用同一份冻结文件跨环境比较。

```sh
python -m benchmarks.replay_rank --project ../records/modal_design.json > ../frozen.json
python -m benchmarks.replay_rank --frozen ../frozen.json
```

Compare NumPy and SciPy GESDD/GESVD with an 80-digit mpmath SVD on
identical whitened binary inputs. Optionally install cvxopt==1.3.3
and append `--cvxopt` to the second command for its GESVD build.
Only `nominal` uses the study cutoff. Other rows probe strict inequality
around the weakest returned singular value ratio. On the synthetic tip
array at 0.47399060049666025 we observed ranks 2 and 3 across drivers,
while all agreed at 1e-8. A wide matrix lacks full column rank even
when all returned singular values pass. The reference excludes model,
whitening and input errors and has finite precision.

相同白化二进制输入下比较 NumPy、SciPy 两种算法及 mpmath 80 位参考。
可选安装 cvxopt==1.3.3 后第二条命令追加 `--cvxopt`。仅 nominal
为原门槛，其余探测最小返回奇异值与最大值比附近的严格不等式。
合成 tip 布局在 0.47399060049666025 观察到秩 2 和 3，原门槛
1e-8 下均一致。宽矩阵即使所有返回值通过也不满列秩。
参考仍为有限精度，不含建模、白化或输入误差。

### Why did stiffness counts change? / 刚度非零元数为何改变？

```sh
# First environment / 第一环境
python -m benchmarks.replay_stiffness ../records/stop_bath.json > ../bulk.json
# Second environment / 第二环境
python -m benchmarks.replay_stiffness ../records/stop_bath.json --reference ../bulk.json
```

This serial benchmark intercepts bulk assembly before adding springs.
It requires invariant matrices within each run and identical cell DOFs,
coordinates, constitutive tensors and call counts across runs. At positions
stored on just one side it integrates P1 or straight P2 tetrahedra using
rational arithmetic on the represented inputs. For P2 the affine gradient
uses the exact barycentric second moments (1+δᵢⱼ)/20. Each position retains
both values and the exact fraction in N/m. On a synthetic stop bath,
2543 versus 2439 entries concealed 108 changed positions, all exact zeros.
This checks neither entries present on both sides nor solution accuracy.
No matrix pruning or replay tolerance change.

串行脚本截取加弹簧前的体刚度。要求单次运行内矩阵不变，两次单元自由度、
坐标、本构和调用次数相同。对仅一侧存储的位置，按已表示的输入值进行
有理数积分。直边二次四面体的梯度为仿射函数，使用重心坐标二阶矩
(1+δᵢⱼ)/20。每项保留两次结果和精确分数，单位 N/m。合成 stop_bath
从 2543 到 2439 个非零元，实际改变 108 个位置，精确值均为零。
未检查两边都存储的位置或解精度，不删矩阵项，不改回放容差。

Use `python -m benchmarks.replay_bulk_swap ../records/stop_bath.json ../bulk.json`
in the second environment to rerun with local loads, constraints and solvers.
Compare native output with a local CSR rebuild (control), importing only
positions stored on one side including their values (support), replacing
only values stored on both sides (shared), and importing the whole matrix
(both). Check that the control reproduces native output before attributing
changes. Counts of changed fields are neither additive nor error magnitudes.
In a Debian replay, switching only support changed 312 fields including
compression, even though all 108 disputed positions integrate to zero.
Switching the whole matrix still left 329 differences from the archive.

第二环境可执行上述 replay_bulk_swap 命令，载荷、约束及求解器保持本地计算。
先核实重建本地 CSR（control）与原解一致，再比较仅交换单边存储的位置和值
（support）、仅交换双方均存储的值（shared）及整矩阵（both）。变化数不能
相加，也不代表误差大小。Debian 复算中，尽管 108 个争议位置积分恰为零，
仅交换这些位置仍改变了含压紧力在内的 312 个字段。整矩阵交换后仍有
329 项与归档不同。

### Padding before sparse factorization / 稀疏分解前补零

Capture solid_gauges with replay_stiffness on the first installation.
On the other run
`python -m benchmarks.replay_ordering ../records/solid_gauges.json ../bulk.json --digits 60`.
At the final thermal load the test reproduces local free displacements
before comparing the single-sided position exchange. Both scaled matrices
are also solved with explicit zeros on the union of their patterns.
Inspect row and column permutations. On Debian LAPACK 3.12.1, padding
1669 to 1703 stored positions changed the MMD ordering and moved
the solution by 7.84e−21 m in infinity norm. Under natural ordering
padding moved it by zero in this run. A high precision dense solve of
the two unscaled systems put the coefficient effect at 5.28e−23 m.
These checks concern algebra on one fixed mesh and load. They give
no global ordering recommendation or spatial error bound.

第一环境用 replay_stiffness 保存 solid_gauges，第二环境运行上述命令。
末态热载荷下先复现本地自由位移，再交换单边位置。缩放后在两种矩阵的
存储位置并集上显式补零，核对行列置换。Debian LAPACK 3.12.1 下
1669 项补至 1703 项改变 MMD 排序，解的无穷范数差为 7.84e−21 m。
本次自然排序补零差为零。高精度稠密解按未缩放矩阵估计系数影响为
5.28e−23 m。仅限固定网格与载荷的代数对照，不能据此推荐通用排序
或界定空间误差。

### Force and bath balance / 压紧力与热浴平衡

Run `python -m benchmarks.replay_bath_balance ../records39/stop_bath.json`
on a replay_all archive. This diagnostic requires the synthetic axial
coupon in benchmarks.stop_bath. Nominal decimal dimensions and properties
define a 60-digit arithmetic reference. Geometry and input rounding
therefore remain in the discrepancy. With trial F, h = h₀ + sF, the end
temperature is T(h) = B + 500(310−B)/(500+h) K for bath B. Apply normal
series compliance and clip compression at zero to get R(T). Solve the
active quadratic and also check the detached root. Isolate one reference
F* by bracket. For stored values A (returned compression), H and U
(applied coefficient and mean temperature), define g as the secant of
R(T(h(F))) from F* to F, using its rational expression at coincidence.
Then (1−g)(A−F*) equals

    [A−R(U)] + [R(U)−R(T(H))] + [R(T(H))−R(T(h(F)))] + g(F−A).

The terms separate force, temperature, coefficient and iteration effects
by substitution. They depend on this order. They do not identify a
particular library routine. Compare heat leaving with both the reference
and the reported patch law. No replay tolerance changes.

对合成轴向试件，按标称十进制尺寸与物性用 60 位算术求参照解，输入和
几何舍入也计入偏差。对接触二次方程及脱开支分别检查，用括区间隔离
一个参照解。上式按顺序替换返回力、端温、实际换热系数与试算力，
各项除以 1−g，g 为解析反馈割线增益。另查外流热功率对参照值和面上
换热律的偏差。按此顺序，1c9daa5 的 A 归档与 Debian C 复算相差
+3.951 pN，四项依次约 +0.883、−2.054、0、+5.121 pN。两者在同一支。
归因依赖替换顺序，不能锁定某个库函数，不改回放容差。

The same command decomposes outward heat P(h) = area × h × (T(h)−B).
It substitutes the reported patch integral, mean temperature, coefficient
and trial load in that order. Trial-load effects include the entire
coupled solution error. For C minus A these contributions are +2.393,
−4.254, 0 and −7.826 fW. At the applied coefficient compare all six
element fluxes and each fixed-end reaction with the nominal solution.
The x=0 face diagonal gives corner weights (2,1,1,2)/6 in this mesh's
node order. Swapping the first two fixed reactions in a copy leaves the
total unchanged but moves 38 mW. Use only the original coupon ordering.

同一命令还拆分外流功率。按面上积分、端温、换热系数、试算力依次替换，
C 减 A 为 +2.393、−4.254、0、−7.826 fW。试算力项包括整个耦合求解偏差。
固定实际换热系数，按标称解核对六个单元热流密度和定温端各反力。
仅适用于该试件原节点顺序，定温端四角权重为 (2,1,1,2)/6。
在副本中交换前两个定温点反力，总量不变，局部却移动约 38 mW。

### A contact decision changes / 接触判定变化

`python -m benchmarks.replay_gap --offsets 20 25 35 40 50` changes the
stop_variants reference coupon gap by binary64 spacings from 2.4 µm.
This is a new stress test, separate from the archived variants. The
uniform 10 K rise gives free normal travel (3/5)LαΔT. Compare the
actual binary gap with both nominal decimal and represented L and α
using rational arithmetic. At +25 (0x1.421f5f40d838fp-19 m), the latter
predicts opening by 1.0233e−20 m. Both Python 3.12 installations A and B
gave zero active area. Debian C gave 100 mm² and 5.622 pN. Even its
area range was entirely active. The range concerns the computed field
and excludes solution error. Preserve both decisions. Offsets do not
model manufacturing tolerances.

上述命令另设临界工况，不修改归档。均匀升温 10 K，沿法向自由行程为
(3/5)LαΔT。间隙从 2.4 µm 的浮点数起按间距偏移，取实际二进制间隙，
分别按标称十进制及已表示的长度、膨胀系数作有理数对照。+25 时后者
应开离 1.0233e−20 m。A、B 接触面积为零，Debian C 却报 100 mm²、
5.622 pN，面积区间两端也为全接触。该区间针对计算所得的场，未计求解误差。
两种判定均保留，偏移量不代表制造公差。

Run `python -m benchmarks.replay_gap_field --offset 25`. Remove the stop
but retain the right y restraint for a separate solve. On each stored P2
trace, project with the exact 3:4:5 normal and subtract the binary gap.
Form each edge coefficient as twice the midpoint value minus half the
endpoint sum. Rational signs classify the Bernstein hull before conversion
to floating point for display. A mixed hull leaves the triangle unresolved.
On A the detached solve leaves four triangles unresolved and the coupled
one has four nonpositive hulls after 55 iterations. On C both solves give
four strictly positive hulls, with six coupled iterations. Thus on C even
the separately computed free field disagrees with the axial reference.
The detached solve need not reproduce a Newton iterate. This test cannot
certify the displacement solution or isolate a single backend routine.

另行移除限位但保留右端 y 约束求解。对存储的二次面位移，按精确 3:4:5
法向投影后扣除二进制间隙，边系数为两倍中点值减两端值之和的一半。
先按有理系数符号判定 Bernstein 凸包，再转浮点显示。跨零保留未决。
A 的独立自由解四片均未决，耦合 55 次迭代后四片均非正。C 两解均为
四片严格正，耦合迭代 6 次。C 即使移除限位，自由解也已偏离轴向参照。
自由解不保证重现某一步牛顿迭代，结果不认证位移精度，也未锁定某个库函数。

Run `python -m benchmarks.replay_gap_refine --offset 25 --steps 2` in a
separate serial process. Only the detached structural solve is instrumented.
Form rational residuals of stored stiffness and loads. Round each residual
for the original scaled factor solve, accumulate corrections exactly and
round the output once. On C the residual infinity norm before final rounding
fell from 1.51e−12 to 3.00e−40 N. After rounding all four triangles
still projected positive. On A one was nonpositive and three unresolved.
This leaves assembly and input effects open. The residual does not apply
to the rounded output and cannot bound continuum error.

另开串行进程按上述命令仅检查脱开结构解。对存储的刚度和载荷精确计算
残差，舍入残差后用原缩放分解求修正，精确累加后才舍入输出。C 的最终
舍入前残差无穷范数从 1.51e−12 降至 3.00e−40 N。输出舍入后四片仍均为正。
A 一片非正、三片未决。装配和输入影响仍待检查。该残差不适用于舍入后的
输出，也不能给出连续体误差界。

### A manufactured free displacement / 自由膨胀对照

Run `python -m benchmarks.replay_gap_split` serially. For the same
detached coupon, use affine uₓ = 10αx. Its exact thermal load b on free
coordinates comes from uniform stress 10Eα. The only loaded free degrees
are x at the nine edge midpoints on the right. Each incident triangle
contributes one third of its resultant at each midpoint. For stored K and
load f, reassemble f₁₀ with exactly 10 K rise. Split f−Ku into f−f₁₀,
f₁₀−b and b−Ku in rational arithmetic. Solve with the same floating
operator for each rounded term and the total separately. Inspect all 15
projected nodal shifts in metres. This excludes final solution rounding.
At +25, nominal opening with represented dimensions is 10.23×10⁻²¹ m.
On A temperature contributes −5.88 to −2.19 in those units and stiffness
+8.18 to +16.68. On C both reinforce, +6.97 to +17.44 and +5.34 to
+9.84. Total C shifts are +16.46 to +24.51. Do not sum extrema across
nodes or interpret the samples as a continuous bound.

同一脱开模型取仿射解 uₓ = 10αx。均匀热应力对应自由载荷 b 仅在右端九个
边中点沿 x 非零，每个相邻三角形贡献其合力的三分之一。另用精确温升
10 K 重装载荷 f₁₀。有理分解 f−Ku 后，对温度、载荷装配、刚度装配三项及
总量分别舍入并用相同浮点算子求解。保留 15 个节点法向偏移，未计最终
解舍入。以 10⁻²¹ m 为单位，+25 时按已表示尺寸开离 10.23。A 温度项
−5.88 至 −2.19，刚度项 +8.18 至 +16.68。C 两项同向，温度 +6.97 至
+17.44、刚度 +5.34 至 +9.84，总偏移 +16.46 至 +24.51。不能跨节点
累加极值，也不能把节点值当作连续界。

Run `python -m benchmarks.replay_gap_uniform --offsets 21 23 25 29 30`
serially. Repeat the nonlinear stop solve with exactly 10 K at structural
assembly, retaining the original thermal errors separately. At +25 the
contact decisions **exchange**. A changes from open to fully loaded
(55 to 5 iterations), C from fully loaded to open (6 to 21). At +23 the
original A solve exhausted 64 steps. At +21, +29 and +30 the uniform A
control did so. Keep these as unresolved. Neither agreement with an
analytical sign nor more uniform input proves the computed field reliable.

上述命令另行固定结构装配温升为精确 10 K，重算非线性接触，并保留原温差。
+25 时判定互换，A 从开离变为全接触（55→5 次迭代），C 从全接触变为开离
（6→21 次）。A 原解在 +23、均匀对照在 +21、+29、+30 用尽 64 步，
均保留未决。符号与解析解一致或输入更均匀都不足以证明场量可靠。

`python -m benchmarks.replay_gap_active --offsets 16 20 25 35` records
the active quadrature indices before each update, as predicted by the
line model, and after projecting the stored displacement again. On
8328b29 with this instrumentation the native A run at +16 predicted 17
active points at termination but returned 13. At +35 C predicted 24
and returned 22. The +25 discrepancy persists even where final sets
match. A failed solve keeps the history with no accepted decision.

上述命令依次保留更新前、线模型预计、更新后重新投影的活动积分点编号。
给 8328b29 加记录后，A 原温场 +16 终止时预计活动 17 点，实际 13 点；
C +35 预计 24 点，实际 22 点。+25 即使末步集合一致仍会出现跨环境分歧。
失败保留历程，未作接受判定。

At #974 the diagnostic records the old termination rule. Subsequent
sampled-stop solves reproject the rounded full step and continue Newton
iteration if the active indices differ. On A the native +16 case now
takes 39 steps and C +35 takes 14. A uniform +28 and +31 now reach
the existing 64-step failure limit. This check concerns consistency of
the final active set only. It does not resolve the +25 ambiguity, ensure
a unique contact area or affect the separate clipped P1 integrator.

#974 保留原终止逻辑的复现。其后采样限位在候选终止时重新投影舍入后的
整步位移，活动点集改变则继续迭代。A 原温场 +16 需 39 步，C +35 需
14 步。A 均匀 +28 和 +31 现在达到原有 64 步失败上限。只核对末步集合
自洽性，不消除 +25 歧义，不保证面积唯一，未改另行裁切的一阶积分器。

### Linear clipping control / 一阶裁切对照

`python -m benchmarks.replay_gap_clip --offsets -10 25` reruns the
coupon with linear displacement and clipped triangles. On a triangle
with one positive vertex, multiply the positive area fraction by one
third of that vertex compression to obtain the face mean positive part.
For two positive vertices subtract the negative triangle integral.
Use exact rational arithmetic on the stored field with the 3:4:5 normal
and separately on the rounded nodal projections. At +25 on C these give
15.292% and 10.667% contact and 22.318 and 11.058 fN respectively.
The solver agrees with the latter, but the reference bar is open.
At −10 A reports open despite a 1.516 pN reference compression.
This is a floating-point stress test, not a measurable clearance.

一阶位移配合三角形裁切重算。单个顶点受压时，正区面积占比乘该点
压入量的三分之一即整面正部均值。两点受压则扣除负区积分。对存储位移
按精确 3:4:5 法向投影、另对已舍入节点投影分别作有理数积分。C 在 +25
分别得面积占比 15.292%、10.667%，力 22.318、11.058 fN。求解器符合
后者，但参照杆开离。−10 时 A 报开离，参照压力为 1.516 pN。仅为浮点
压力测试，间隙变化无实测依据。

### Bulk defect on both stacks / 两栈体刚度误差

After capturing bulk.json with replay_stiffness on the first installation,
run on the second from the checkout:

```sh
python -m benchmarks.replay_bulk_defect ../records/stop_bath.json ../bulk.json
```

Enumerate every within-cell DOF pair. For each stack sum absolute errors
against exact tetrahedral integration by row, then round the maximum
upward. Multiplying by a displacement infinity norm in m bounds the
force error in N at that same displacement for stored geometry and
elasticity. This excludes subsequent solves and boundary terms. In
the synthetic A/C comparison, all 108 entries present on just one side
integrate to zero. Both stacks have about 2.161e−5 N/m maximum row error,
mostly from entries with identical values. Agreement can hide assembly
error. The dense local enumeration is intended for small controls.

先在第一环境用 replay_stiffness 保存 bulk.json，再在第二环境执行上式。
逐单元枚举全部自由度对，按行累加相对有理积分的绝对误差，再将最大值
向上舍入。乘以位移无穷范数（米）得到同一位移下的力误差界（牛），
限存储几何与弹性矩阵，不含边界项和后续求解。合成 A/C 两栈仅一方
存储的 108 项积分均为零。两边最大行误差均约 2.161e−5 N/m，主要
来自数值相同的项。两栈一致也可能存在装配误差。适用于小规模对照。

Add `--state result/fields/structure` for stop_bath to apply both bulk
defects to the same archived displacement u. Check vertex positions and
quadratic edge indexing first. For E = assembled minus exact bulk matrix,
force_error_upper_N rounds max |E u| upward after rational summation.
signed_quadratic_error_J is the rounded signed value of uᵀE u/2. For A
and C the force bounds are about 1.050 and 1.043 pN. This does not bound
the change of stop reaction after re-equilibration or include thermal
load errors. Use a matching state from the same mesh and frame.

追加上述 --state 选项，在同一归档位移下检查体刚度误差作用。先核对顶点
及二次边编号。对装配减精确积分的矩阵 E，逐行有理累加后向上舍入最大
力分量绝对值，再另报有符号的二次型差 uᵀE u/2。A、C 力界约为
1.050、1.043 pN。须选同网格同坐标系的状态，未计热载荷误差，也不能
据此约束重平衡后的限位反力变化。

### Re-equilibrate at archived temperature / 固定归档温度重平衡

```sh
python -m benchmarks.replay_bath_balance_exact ../records/stop_bath.json --integrate-load
```

Hold all archived nodal temperatures fixed. Rebuild the local P2 system
and solve the sampled active branch by integer elimination. Replace
first the bulk matrix and then the thermal load by rational cell integrals.
Check each compression sign after each solve. A changed mask remains
unresolved. The optional load check requires one material, axis-aligned
constant expansion and no external force. Use small systems with
homogeneous constraints. Stored sampling, geometry and elasticity still
apply. This excludes thermal feedback and spatial discretization errors.

For A temperatures, A changes compression by about −0.402, +1.430,
−1.515 pN in those three steps. C gives −0.123, +1.491, −1.458 pN.
Differences are taken before rounding the forces for display. Retain
the original archive verdict even when the contributions cancel.

固定 A 档案各节点温度，重建本地二次系统。依次整数消元重求原装配平衡、
替换为有理体刚度积分、替换为有理热载荷积分。每次复核活动点，换集
保留未决。A 三步压紧力变化约 −0.402、+1.430、−1.515 pN，
C 约 −0.123、+1.491、−1.458 pN。先求差后舍入。限小规模齐次
约束，载荷复核限单材料、轴向常膨胀系数且无外力。沿用存储采样、
几何与弹性矩阵，未计热反馈或空间离散误差。相消不改变原归档判定。

### Return to the bath feedback / 恢复热浴反馈

Run `python -m benchmarks.bath_root_check` and repeat with `--hot`.
These use the axial linear temperature field on the synthetic P2 coupon.
With fixed active samples, excess is affine in end temperature. Two rational
mechanical solves give its coefficients. Substitute the uniform bath law,
clear the positive denominator and bracket the quadratic on each monotone
piece, retaining tangencies. Check each sign across the rational bracket
before rounding its endpoints outward. From 0 to 1000 N, the cold fully
loaded branch gives about 81.6922 N. Hot candidates include detachment,
4.91720 and 671.49790 N. Partial masks remain unchecked. This does not select a dynamic branch.

对合成二次杆采用轴向线性温度场。固定活动集的超程随端温仿射变化，
用两次有理力学求解确定系数。代入均匀热浴定律并消去正分母，按单调段
夹住二次根，保留切根。先在有理括区间复核各点符号，再向外舍入。
0 至 1000 N 内冷浴全压支约 81.6922 N，热浴含脱开、4.91720 和
671.49790 N。只检查全开、全压候选，不作动态选支。

Add `--partial` to check for other sampled equilibria. For trial
compression F, every excess on the two extreme masks has a linear
numerator over the same positive denominator. Split at every numerator
zero and test the points separately. Positive leading pivots of the
symmetric integrated free stiffness imply uniqueness for each trial.
Where neither extreme mask applies, write d_free = d + H D p, with
sample compliance H positive semidefinite, spring diagonal D and
p = max(d,0). Taking the D inner product with p bounds its D norm by
that of positive free excess. Total force then cannot exceed the
spring sum times the largest positive free excess on the interval.
Compare to the trial interval before rounding. Inspect partial.unresolved
and individual candidate status. This covers the fixed sampled coupon
and axial bath law only.

加 --partial 可查其余采样平衡。按全开、全压各点超程分子的零点切分，
单查切点。对称自由刚度的顺序主元为正，每个试探力下平衡唯一。两种
极端集合均不适用时，利用柔度半正定和弹簧加权内积，把总压力上界
取为总弹簧刚度乘以段内最大正自由超程，与试探区间作有理比较。
核对 partial.unresolved 和各候选状态。仅限该离散采样与轴向热浴定律。

### Compare CPU kernel requests / 比较计算内核请求

New records and replay reports include `dispatch_requests`. A recognized
`OPENBLAS_CORETYPE` request is lowercased, an unrecognized value becomes
null and an unset variable is omitted. Older records may omit the object.
This does not identify the actual kernel. For a local diagnostic, inspect
OpenBLAS startup messages in a fresh process. Only request kernels supported
by the host and build. The following example used an x86-64 host supporting
both kernels, after generating the archive once with default dispatch.

新记录和复算报告中的 dispatch_requests 仅保存已识别的小写内核请求，
未识别记为 null，未设置则省略该键。旧记录可能无此对象。另起进程核对
OpenBLAS 启动消息才能进一步确认。仅在处理器和库均支持时指定相应内核。
以下 x86-64 合成例支持两者，先以默认分派生成一次档案。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/replay_all.py --save ../records
for core in SkylakeX Haswell; do
  OPENBLAS_VERBOSE=2 OPENBLAS_CORETYPE=$core python -m os_physics.project ../records --check-analyses --field-changes > "../$core.json"
  echo "$core $?"
done
```

On one installation at bb47a7c (Python 3.12.14, NumPy 2.6.0, SciPy 1.18.1,
mpmath 1.4.1), default and SkylakeX matched all 38 synthetic archives.
With Haswell, 16 matched all fields and 30 passed the original readings.
Retain exit 1. Compare the actual fields and discrete choices before
interpreting the change. The counts are machine and archive dependent.

在上述固定版本的一次安装中，默认和 SkylakeX 均与 38 份合成档案一致。
Haswell 全字段一致 16 份、选取读数通过 30 份，保留退出码 1。先检查
具体字段和离散选择。计数依赖机器和档案。

### Repelling implicit iterate / 排斥型迭代不动点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_separatrix
python -m benchmarks.shoe_separatrix --emit 3e-8 > ../middle.json
os-physics ../middle.json --fields temperature_K/0,intervals/0/stop_feedback/trace_Pa/0
```

Replay the **same** middle.json in each installation. This is a constructed
stress case outside the 38 archives. A uniform 2 J/K coupon starts at
300 K with gap 2 µm against a 320 K shoe, zero background transfer,
no reversible source. For rise R, force F in N and time step d in s,
R = 0.2 d F / (2 + 0.01 d F). Mechanics returns max(0, a(R−5)),
where a = 0.4e−6/(1/5e8+1/3.5e8) N/K. At d=1, this equation has
three roots with temperatures 300, 306.05433 and 316.51710 K. The
pressure iteration derivative at the middle root is about 4.004.
This concerns the numerical iteration. From the detached initial
condition the continuous heat equation stays cold.

Start at 868274.4885645754 Pa, the rounded middle pressure. With the
default 0.01 Pa tolerance all three tested stacks return the middle
temperature. Perturb the seed by −0.01 or +0.01 Pa to obtain cold or
hot instead. Two half steps from the original seed give cold. At the
original seed, deliberately put a tolerance between the observed first
residuals. On this x86-64 host the two Python 3.12.14 stacks accept
2.841e−8 Pa on pass one. System Python 3.13.5 rejects 3.050e−8 Pa
and reaches cold on pass 26. At 1e−8 Pa all three give cold. Results
depend on the numerical stack and host. No production tolerance changed.
A small residual cannot choose among multiple solutions.

在各环境回放同一文件。这是原 38 份档案之外的构造压力测试。均温试件
热容 2 J/K，初温 300 K，热浴 320 K，间隙 2 微米，背景换热为零，
不含可逆热。按上式复算一步方程，三根对应 300、306.05433 和
316.51710 K。中根压力迭代导数约 4.004，连续方程从初始脱开状态
始终保持冷态。以舍入中根为初压，默认 0.01 Pa 判据下三个环境均接受
中根。初压减、加 0.01 Pa 则分别选中冷、热支。原初压改用两个半步
得到冷态。特意在首轮残差之间取 3e−8 Pa，两套 3.12.14 一次接受，
系统 3.13.5 迭代 26 次回冷支。改取 1e−8 Pa 均回冷支。结果依赖机器
和数值栈，未改求解器默认容差，小残差不能判定唯一支路。

### Exchange the first mechanical step / 交换首个力学增量

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_first_update > ../first.json
# Compare on another stack, running the same checkout
/usr/bin/python3 -m benchmarks.shoe_first_update --reference ../first.json
```

For the synthetic middle seed above, capture the first pressure update
under the default stopping criterion. Compare its mismatch with the
3e−8 Pa stress threshold offline. Run serially. The optional bulk swap
reconstructs a CSR matrix from dense entries. Replace the first
`through` linear solve increments only after checking case, free DOFs,
constrained matrices and right-hand sides for exact numerical equality.
Missing matches remain unresolved. The final mechanical reassembly
for reporting is outside this experiment.

On the same host, first temperatures and loads matched across A and C.
Exchanging the bulk stiffness alone made the first constrained matrix
and load equal, while increments still differed and the stopping decision
stayed local. Exchanging also the first increment reversed the decision
in both directions. This isolates sensitivity to that solve, without
identifying a particular backend operation or a physical branch.

用默认停止条件捕获上述中根初压的第一次更新，离线比较 3e−8 Pa
压力测试门槛。单进程运行。可先把对方稠密存储的体刚度重建为 CSR。
仅在工况、自由度、约束矩阵和右端数值完全相同时交换前 through
次求解增量，不匹配则保留未决。不交换另行生成末态输出的力学重算。
A 与 C 首温和载荷一致。只交换刚度后，第一次约束矩阵和右端均相同，
增量仍不同，判定保持本地结果。再交换首次增量则两个方向均反转。
尚未确定具体后端运算或物理支路。

### Common scaled system / 同一缩放方程

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_first_update > ../first.json
python -m benchmarks.shoe_factor ../first.json > ../factors.json
/usr/bin/python3 -m benchmarks.shoe_factor ../first.json --reference ../factors.json
```

Keep the first file fixed across serial runs. Require the same scaled
CSC data, indices, column pointers, RHS and diagonal scaling before
comparing. The 80-digit calculations solve both the stored scaled
matrix and the matrix reconstructed from the permuted stored L,U
factors. Compare the latter solution with the returned increment too.
Report infinity norms in physical metres. These contributions can
cancel. They do not account for error before scaling. Replay with
the locally computed, exchanged and rounded high-precision first
increment to check the pressure criterion.

With frozen A bulk, A and C have identical scaled systems and permutation
vectors, but different L,U factors. Combined shifts versus the 80-digit
solution are about 5.06e−22 and 7.06e−22 m respectively. With the rounded
80-digit increment both first residuals become 2.841e−8 Pa. This does
not validate a physical solution or identify a specific library change.

单进程运行并固定首份文件。先要求缩放 CSC 系数、索引、列指针、右端及
缩放完全一致，再以 80 位分别求解原缩放矩阵与置换还原的存储 LU 乘积，
并与实际增量比较。报告物理位移无穷范数，各项可能相消，不含缩放前误差。
固定 A 体刚度，A 与 C 缩放方程和置换相同，LU 因子不同。相比 80 位解
分别相差约 5.06e−22、7.06e−22 m。换入舍入到双精度的 80 位首增量后
两边残差均为 2.841e−8 Pa。不能由此判定物理支路或归因具体库版本。

### Pressure stop sensitivity / 压力停止判据敏感性

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_first_update > ../first47.json
python -m benchmarks.shoe_rounding --bulk ../first47.json
/usr/bin/python3 -m benchmarks.shoe_rounding --bulk ../first47.json
python -m benchmarks.shoe_rounding --bulk ../first47.json --tolerance .01
```

Freeze A bulk and verify the first constrained system. Move one local
physical increment component by one binary64 neighbour either way.
Repeat the remaining first pressure update. On A and C both sides of
3e−8 Pa occur (2.841 and 3.050 times 10⁻⁸ Pa), including changes at
global DOF 9. These 24 perturbations are a sensitivity sample only.
The default 0.01 Pa accepts them all. Separately, native trials without
perturbations or frozen bulk vary the initial pressure by ±0.01 Pa
or halve the time step. At the artificial tolerance the two offsets
end at 300 and 316.517 K and two steps give 300 K on both stacks.
No change to solver tolerances or branch choice.

固定 A 体刚度并核对首个约束方程，逐个把本地首增量的一个物理位移
分量向上或向下移动一个相邻浮点数，复算首轮剩余过程。A、C 都能在
全局自由度 9 等处跨过人为判据 3e−8 Pa（2.841 和 3.050 ×10⁻⁸ Pa）。
24 次扰动只反映采样敏感性，默认 0.01 Pa 全部接受。另用原生求解，
不冻结刚度、不移动浮点数，在人为判据下将初压偏移 −0.01、+0.01 Pa，
两栈分别终至 300、316.517 K。原初压改两步则均至 300 K。求解器未改。

### Which Newton increment matters? / 哪次牛顿增量影响判据？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_first_update > ../bulk48.json
python -m benchmarks.shoe_rational ../bulk48.json
/usr/bin/python3 -m benchmarks.shoe_rational ../bulk48.json
```

With A bulk, solve each stored 12×12 **unscaled** binary64 system
as exact fractions, verify zero rational residual, then round each
coordinate once. Replay the first pressure update replacing neither,
either or both increments. Always regenerate the second equation after
changing the first increment. Norms are maxima of absolute components.
This leaves assembly, line search, state accumulation and stopping in
native arithmetic. A and C refer to the stacks above.

固定 A 体刚度，将 12 阶缩放前双精度线性方程按精确分数求解，验证分数
残差为零后逐分量舍入一次。两次增量独立替换，若替换第一次则重新生成
第二个方程。各范数取绝对值最大分量。组装、线搜索、状态累加和停止
仍用原计算。A、C 环境同上。

| Replaced 替换 | A mismatch Pa | C mismatch Pa |
|---|---:|---:|
| Neither 均否 | 2.84053e−8 | 3.05008e−8 |
| Second 第二次 | 2.84053e−8 | 3.05008e−8 |
| First 第一次 | 2.63099e−8 | 2.63099e−8 |
| Both 两次 | 2.63099e−8 | 2.63099e−8 |

First native errors are 1.03e−21 and 6.55e−22 m. On C, replacing
only the second step increases its force residual from 8.90e−15 to
1.30e−14 N despite nearest rounding of each coordinate. Only the first
replacement changes acceptance at 3e−8 Pa on C. All pass 0.01 Pa.
No physical branch or continuum accuracy follows.

首增量原误差分别为 1.03e−21 和 6.55e−22 m。C 仅替换第二次时，
即使各分量都舍入到最近值，力残差仍从 8.90e−15 增至 1.30e−14 N。
只有替换首增量会改变 C 在人为 3e−8 Pa 处的判定，默认 0.01 Pa
全部通过。不能据此判断物理支路或连续体精度。

### Direct full-contact equilibrium / 直接求全接触平衡

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_first_update > ../bulk48.json
python -m benchmarks.shoe_exact_stop --bulk ../bulk48.json
/usr/bin/python3 -m benchmarks.shoe_exact_stop --bulk ../bulk48.json
```

On the same frozen A bulk and load, assemble the two x-normal face
triangles directly. The contact mass has diagonal area/6 and off-diagonal
area/12. Add kM to stiffness and kM times the constant gap to load.
Solve on the twelve free coordinates with exact fractions of stored
binary values. Require zero residual and strictly positive compression
at all four corners, sufficient throughout each linear triangle.
Separately sum the two native Newton increments as fractions. Check
the rounded sum reproduces each recorded pressure after ordinary
gap subtraction and stiffness multiplication.

固定 A 体刚度及载荷。两个 x 法向三角形的接触质量阵对角为面积的
1/6、非对角为 1/12。刚度加 kM，载荷加 kM 乘统一间隙。在十二个自由
坐标上用已存双精度的精确分数求解。核实零残差和四角均压紧，线性面
内也压紧。另将原生牛顿两次增量按分数相加，核对舍入后经通常减间隙、
乘刚度运算确实还原逐点压力。

| Max mismatch 最大压力差 (10⁻⁸ Pa) | Exact 精确 | Round displacement 位移舍入 | Native pressure 压力舍入 |
|---|---:|---:|---:|
| Direct 直接 A/C | 2.83396 | 2.83978 | 2.84053 |
| Increments 增量 A | 2.86625 | 2.83978 | 2.84053 |
| Increments 增量 C | 3.05154 | 3.05154 | 3.05008 |

The C increment sum already fails 3e−8 Pa before rounding the displacement.
The exact result here is conditional on the assembled bulk, load and
one thermal iterate. It does not identify the physically correct branch.
C 增量和在位移舍入前已超人为门槛。精确结果只针对固定组装量和该次
热迭代，不能确定物理支路。

### Temperature quantization / 温度舍入

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_quantization --tolerance 1e-8 --native
```

Use the same rounded middle seed. On this isothermal coupon with ν=0,
one second, no reversible heat and full contact or separation, the scalar
map is ΔT=20hp/(ρcL+hp), p′=max(0,(αLΔT−g)/(1/k+L/E)). Here h is the
pressure slope, g the gap, k the stop stiffness per area. Compare exact
fractions of binary inputs to decimal design values. Round only one stage
to binary64 on each iteration. The lower-first control moves only the
first rounded absolute temperature down one neighbour and then rounds
absolute temperatures normally. Compare the synthetic native calculation
separately. The scalar model drops spatial assembly and solver errors.

同一舍入后中间初压，等温、泊松比零、一步一秒、无可逆热，接触全开
或全闭。上式 h 是压力换热斜率，g 为间隙，k 为单位面积限位刚度。
按双精度输入的精确分数复算，对照十进制设计值。每轮仅一个阶段舍入。
lower_first 仅第一轮将绝对温度再降一个相邻浮点数，后续正常舍入绝对
温度。另跑原生合成算例。标量对照不含空间组装和求解误差。

| Rounded stage 舍入阶段 | First p′−p 首差 Pa | Iterations 轮数 | Final 末温 K |
|---|---:|---:|---:|
| None 无 | +7.219e−10 | 1 | 306.05433 |
| Rise 温升 | +5.694e−10 | 1 | 306.05433 |
| Pressure 压力 | +6.985e−10 | 1 | 306.05433 |
| Absolute 绝对温度 | +1.812e−8 | 51 | 316.51710 |
| Lower first 首轮下移 | −2.869e−8 | 25 | 300 |

The A native solve ends at 300 K in 26 iterations with first **absolute**
mismatch 2.841e−8 Pa. Its first temperature matches the lower neighbour.
That agreement alone cannot isolate the cause. All five scalar controls
accept immediately at the default 0.01 Pa. This stress case starts at a
repelling implicit root.

A 原生首轮温度恰与较低邻点相同，首差绝对值 2.841e−8 Pa，26 轮至
300 K。相符不足以断定成因。默认 0.01 Pa 下五种标量对照都首轮接受。
该人为压力检验从排斥型隐式根出发。

### Where the thermal neighbour changes / 热迭代在哪一步改变邻点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_reduced_heat
/usr/bin/python3 -Werror -m benchmarks.shoe_reduced_heat
```

Capture the first eight-node equation and its one-coordinate reduction.
For each, sum the stored entries as exact fractions and solve the scalar
balance. Relative to the binary-input scalar rise R above, the difference
is (δrhs−R δlhs)/lhs with the captured denominator. The additive
contributions are verified before conversion to floats. The bulk RHS
includes the actual matrix-vector product on 300 K. The contact RHS
includes the corresponding product on −20 K. Assembly and reduction
terms retain subsequent rounding, separately from the final linear solve.

截取首轮八节点方程及单坐标降维方程。各自按精确分数累加存储值并求商。
相对上文双精度输入的标量温升 R，按上式用实际分母分解差值，转浮点前
核对逐项和。体导热和接触右端分别包含作用于 300 K、−20 K 的实际
矩阵向量乘积。组装、降维及最终线性求解分开看。

On A/C, even the assembled quotient rounds to the lower neighbour at
306 K. The reduced quotient differs from R by −17.966 fK on both.
Storage contributes −9.227 fK and the bulk RHS −4.645 fK. Contact RHS
contributes −5.864/−5.709 fK. Other terms partly cancel. The native solve
ends at −18.837 fK relative to R. This is arithmetic sensitivity in an
artificial test, far below physical temperature resolution.

A、C 两栈在组装后精确求商再加基温就已舍入至较低邻点。降维后两者
温升差同为 −17.966 fK，其中储热 −9.227 fK，体导热右端 −4.645 fK，
接触右端 −5.864/−5.709 fK，其他项部分抵消。原生求解后相对 R 差
−18.837 fK。此为人为测试的算术敏感性，远低于物理测温分辨率。

### Storage and uniform diffusion together / 储热与均温导热共同作用

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.shoe_storage
python -Werror -m benchmarks.shoe_storage --uniform
/usr/bin/python3 -Werror -m benchmarks.shoe_storage --uniform
python -Werror -m benchmarks.shoe_storage --steps 2
```

The same eight nodes are in a single isothermal group. Compare native
determinant volumes, scalar triple products, and exact rational nodal
capacity sums rounded once per node. Only storage changes in the first
command. With `--uniform` also set the bulk diffusion matrix to zero,
valid for this constant spatial temperature subspace. This diagnostic
does not modify the ordinary solver.

On A the signed total capacity errors against the stored geometry
are +4.372, +0.375 and −0.014 fJ/K. At 1e−8 Pa, every storage choice
alone ends at 300 K. Removing the bulk alone also ends at 300 K.
Combining either alternative storage with bulk cancellation on A and C
raises the first temperature by one neighbour, from 306.05433330754266
to 306.0543333075427 K. The first mismatch becomes 2.026e−8 Pa and
the endpoint goes to 316.517 K. The native A two-step thermal schedule
with all three storage choices ends at 300 K. The default pressure
tolerance accepts the original one-step trial. This interaction near a
repelling solution cannot rank physical models.

八节点仅一个等温组。储热体积依次用原行列式、标量三重积、逐节点
精确分数累加后一次舍入。首条命令仅变储热。加 --uniform 还把体导热
矩阵清零，仅在此空间均温子空间成立。普通求解器未改。A 总热容误差
分别 +4.372、+0.375、−0.014 fJ/K。人为 1e−8 Pa 下单改储热或
单消去均温导热仍至 300 K。A、C 组合两种改动，首温升高一个浮点邻点，
首差变为 2.026e−8 Pa，终至 316.517 K。A 原导热两步三种储热均至
300 K。默认压力容差接受原单步首轮。排斥解附近的交互不能评判物理
模型优劣。

### Signed separation and the extra iteration / 开离负值与额外一轮

```sh
python -m benchmarks.shoe_quantization --signed --native --tolerance 1e-8
```

The earlier 25-iteration lower-first control in #1333 tracked only
compressive pressure. The native clipped-face feedback uses a **signed**
gap indicator for stopping and only its positive part for heating.
For an open gap replace the scalar update by k(αLΔT−g) using the free
expansion, since there is no reaction. The next thermal iterate still
gets zero conductance. At 300 K the indicator is −10 MPa, whereas the
contact pressure is zero. In this control the signed iteration needs
26 updates, agreeing in count and final temperature with native A.
This explains a possible extra iteration without equating the histories.

#1333 的首轮下移标量对照只跟踪压紧压力，25 轮。原生裁切面用有符号的
间隙指标判断停止，仅正部参与换热。开离时无反力，按自由热胀更新为
k(αLΔT−g)。下一轮热导仍为零。300 K 时指标为 −10 MPa，实际接触
压力为零。有符号对照用 26 轮，与原生 A 轮数和终温一致，未说明逐轮
相同。

### An accepted iterate without a warm root / 无暖根仍满足停止条件

```sh
python -Werror -m benchmarks.shoe_residual_bands --native
python -m benchmarks.shoe_residual_bands --dt 33999999993/70000000000 --tolerance .0001
```

For the decimal isothermal design let β=14,000,000/17 Pa/K and
q=2,000,000/Δt Pa with time in seconds. For p>q/3 the next pressure
is β(20p/(q+p)−5). The level r of its signed change satisfies
p²+(q−15β+r)p+q(5β+r)=0. At tolerance ε take the closed interval
for change ≥−ε and remove the open interval for change >ε. Isolate
the square roots by integer arithmetic on exact fractions. For
0≤p≤q/3 the signed residual is affine in the thermal rise minus p,
concave in p and increasing here for the allowed time range. It ends
at −q/3, outside the allowed tolerances. For negative p keep the band
around −10 MPa separately.

At 1 s the two warm temperature widths at 0.01 Pa are 32.37 and
8.08 nK. At 17/35 s the roots coalesce and the accepted width is
696.93 µK. Just 10⁻¹⁰ s earlier the warm roots are absent, yet
a 666.74 µK wide interval passes. Native A with the fold pressure
seed accepts 309.99999999897 K in one iteration at 0.000847764 Pa.
At 0.0001 Pa there is no accepted warm interval for this earlier
step. These are bounds for the exact scalar map, excluding assembly
and solver error. The native result is a separate numerical comparison.
No general instability or physical branch choice follows.

十进制等温设计用上式求压力更新差为 r 的二次方程。以精确分数和整数
平方根包围端点，取更新差不小于负容差的闭区间，再去掉大于正容差
的开区间。0 至 q/3 上差值递增但仍低于负容差；负压另保留 −10 MPa
附近的带。1 s、0.01 Pa 时两暖带温宽仅 32.37、8.08 nK，17/35 s
重根时增至 696.93 µK。步长再短 0.1 ns，无暖根却仍有 666.74 µK
温宽满足停止条件。原生 A 用折返点压力起算，首轮残差 0.000847764 Pa，
接受近 310 K。该步容差 0.0001 Pa 时解析暖带为空。解析界只针对标量
映射，不含组装与求解误差，原生结果另列。不能据此认定普遍不稳定
或判断物理分支。

### Iterations before release / 开离之前的迭代轮数

```sh
python -Werror -m benchmarks.shoe_escape --native .0001
```

Start at p₀=5β below the fold in step duration, with relaxation one.
Ignore early termination in the scalar control. Let c=(15β−q)/2,
y²=5βq−c² and θ=atan((p−c)/y). Each engaged update subtracts
atan(y/(q+c)) from θ by the tangent difference identity. Stop counting
at the first n with pₙ≤q/3. The map is evaluated on p>q/3, so q+p>0
and no tangent pole is crossed. Check the pressure inequalities on
both sides with interval arithmetic. Small counts are also verified by
direct rational iteration.

| Step below 17/35 s 步长缩短量 s | Scalar updates 标量轮数 | Native A mismatch after 80 updates 原生末差 Pa |
|---:|---:|---:|
| 1e−4 | 153 | 1752.27 |
| 1e−6 | 1546 | 8.53222 |
| 1e−8 | 15480 | .0847806 |
| 1e−10 | 154817 | .00084777 |

All four native trials are unresolved at 0.0001 Pa within 80 iterations.
The counts describe fixed-point updates at a single implicit step.
They are neither physical release times nor a recommendation to increase
the iteration cap.

步长比折返点短上表数值，初压取折返点值，松弛系数一。标量对照不提前
停止。用正切差公式将压力迭代转成固定角度递减，首次不超过 q/3 时
停止计数。压紧段 q+p 为正，不跨正切极点。用区间算术核对相邻两次
压力，另以精确分数直接迭代核实较小轮数。原生 A 在 0.0001 Pa、
80 轮下四次均未决。表中轮数描述单个隐式时间步的迭代，不能解读为
物理开离时间或增加迭代上限的建议。

### Inspect a failed pressure iteration / 查看失败压力迭代

```sh
python -m benchmarks.shoe_failure_trace | python -m os_physics --analysis stop_starts - --fields complete,trials/0/accepted_iterations,trials/1/failed_iteration/trace_Pa/79
```

Without restart, on fixed grids or field-guess refinement, set `iteration_traces` to
true to keep pressure mismatches in Pa and any enabled reversible and
contact power mismatches in W. Complete trials list accepted intervals.
An exhausted local iteration reports the failed interval, indexed
from zero. If earlier intervals were accepted, `prior_iterations`
keeps their diagnostic traces separately. No comparison field or
restart state is supplied for this incomplete trajectory. Nonfinite trace entries are null. Other errors may have no
trace. Failed trials remain unresolved and supply no comparison field.
The option is off by default.

At the synthetic no-warm-root step above, the first tolerance accepts
0.000847764 Pa. The tighter trial remains unresolved at 0.000847770 Pa
on update 80. The scalar escape count belongs to a separate calculation.

不重启、采用固定网格或首猜温场逐次减半时，可设 iteration_traces 为 true，
保留压力差（Pa）和已启用的可逆功率、接触功率差（W）。成功试算列出
各接受区间。局部迭代耗尽报告失败区间，从零编号。若此前已接受若干步，prior_iterations
另存其迭代诊断，不提供重启场。非有限项用 null，
其他失败可能没有轨迹。失败仍为未决且不提供比较场，默认关闭。上文
无暖根的合成步长，第一档接受 0.000847764 Pa，收紧后第 80 轮
0.000847770 Pa 仍未决。标量退出轮数另算。

### Direction of the last accepted update / 接受时的末次更新方向

```sh
python -m benchmarks.shoe_fold_seeds --emit | python -m os_physics --analysis stop_starts - --fields solved,trials/4/accepted_iterations
for n in 1 2 3; do python -Werror -m benchmarks.shoe_fold_seeds --divisions "$n"; done
```

For clipped P1 faces, accepted intervals with `iteration_traces` include
the minimum and maximum signed updated minus trial pressure over the
stop nodes. These are changes before relaxation. A single direction at
the sampled seeds cannot certify absence of a root between samples.

At the preceding no-warm-root time step, allow exactly one update.
Start at the fold pressure plus −280, −270, 0, +270 and +280 Pa.
On all three isothermal meshes, 0.01 Pa accepts only the middle three
and 0.0001 Pa accepts none. Every accepted change is negative. The
largest difference between accepted temperatures is 655.714 µK,
within the analytic band width 666.74 µK. The predictions are sensitive
to the iteration seed despite consistent mesh results.

裁切一阶面开启 iteration_traces 后，成功区间另报末次松弛前更新压力
减试压的限位节点最小与最大值。单看样点同号不能排除其间的根。用上文
无暖根步长，只允许更新一次，初压相对折返值偏移 −280、−270、0、+270、
+280 Pa。三种等温网格在 0.01 Pa 均只接受中间三档，0.0001 Pa 全部
未决。接受的变化均负。接受温度最大差 655.714 µK，在解析带宽
666.74 µK 内。网格结果一致仍有初压敏感性。

### A stable continuation after a spurious first step / 虚假首步后的稳定延续

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.shoe_fold_history --emit | python -m os_physics - --fields history_K
for opt in '' '--limit 1' '--relaxation .5' '--cold' '--tolerance .01'; do
  python -Werror -m benchmarks.shoe_fold_history $opt
done
```

Repeat the same synthetic no-warm-root duration twice. With the cold
initial temperature and no compression, the only exact decimal-design
history is 300 K throughout. Given an already accepted first temperature
T₁>305 K, however, the second implicit step has a positive pressure p
satisfying p²+(q−15β)p−βq(T₁−305)=0, q=2×10⁶/Δt and β=14×10⁶/17.
Its pressure update derivative is βq(320−T₁)/(q+p)². For T₁ near 310 K
the derivative is .17157 and the second temperature is about 317.07107 K.
Small conditional errors at step two do not repair the first step.

两次使用相同的合成无暖根步长。冷态精确历程始终为 300 K。若首步
已接受约 310 K，上式正压根在下一步稳定，给出约 317.07107 K。
次步条件误差很小仍不能验证首步。这个基准不改变求解器默认值。

On AMD EPYC 9V74 the first mismatch was .000847763848 Pa on A/B
and .000847768039 Pa on C. A retrospective stress tolerance of
.000847766 Pa gives counts (1,15) versus (6,15). With relaxation .5,
A/B accept (1,44) while C exhausts 80 updates at the first interval.
A one-update cap at full relaxation fails at interval 1 versus 0
(zero based). All three accept (1,13) at the ordinary .01 Pa tolerance
and follow the cold branch with the zero seed. These stack-dependent
results are observations, not expected test constants.

同机 A/B 和 C 首次残差见上。事后夹在两者之间的压力容差下，松弛
系数 .5 时 A/B 各步迭代 1、44 次，C 首步 80 次耗尽。全松弛限制
一次更新时分别在第二、第一步失败。默认 .01 Pa 下三栈均为 1、13 次，
改用零压初猜均保持冷态。以上跨栈差异只记录本次观察。

### Refine only the first interval / 仅细分首段

```sh
python -Werror -m benchmarks.shoe_fold_refine
python -Werror -m benchmarks.shoe_fold_refine --relaxation .5
python -Werror -m benchmarks.shoe_fold_refine --cold
```

For the preceding synthetic coupon, keep both observation times and
the entire second step fixed. With x=T−305 in K, c=Δt β/10⁶, a warm
first step must give zero energy defect 2(x+5)−cx(15−x) J. Minimize
this quadratic on [0,15] using fractions at the actual binary duration.
Higher temperatures only increase the defect. A strictly positive
minimum excludes every compressed root of this decimal-design model,
even if a pressure iteration accepts. It does not bound floating-point
assembly errors. The original minimum is just 4.118 nJ, increasing to
8.75 J or 10 J on halving or quartering the first interval. Inspect
aligned_K and failed_interval separately. Only completed histories
receive the first-step flag. No general contact solver settings change.

固定两次读数时刻和第二步，仅对上述合成试件首段加密。按实际二进制
步长，用分数求十进制设计模型暖支热账残差的最小值。超过 320 K 后
残差继续增大。最小值严格为正即可排除所有压紧根，不能由此约束浮点
装配误差。整步下限仅约 4.118 nJ，二分和四分后为 8.75 和 10 J。
未决历程另报，标志只用于完整结果的第一步。未改通用求解设置。

### Root existence versus reaching a branch / 有根与可达

```sh
python -Werror -m benchmarks.shoe_fold_initial
python -Werror -m benchmarks.shoe_fold_initial --relaxation .5
python -Werror -m benchmarks.shoe_fold_initial --cold
```

For the same synthetic coupon, change only the initial temperature T₀.
The cold energy defect becomes 2(T−T₀) J. The compressed quadratic
above shifts by −2(T₀−300) J, so half its former minimum gives the
critical initial rise. At the original duration it takes about
2.058824 nK. Compare the actual binary T₀ to the rational critical
temperature before rounding the two root locations for display.

At +2.0 and +2.1 nK the first step has zero and two warm roots
respectively. A, B and C accept near 310 K in one warm-seeded update
in both cases. At +2.1 nK the nearest root remains about 14.35 µK
away. Throughout T₀<305 K the exact continuous trajectory stays
detached at T₀, since the heat source vanishes in this open region.
Halving the step recovers T₀ in these tests. The unperturbed failure
on C with half relaxation remains unresolved. These nanokelvin inputs
stress the numerical decision, without implying instrument precision.

仅改变初温，压紧支热账整体减去两倍初温增量，按有理数先判断根数。
临界增量约 2.058824 nK。+2.0 和 +2.1 nK 时分别无暖根和有两个
暖根，三栈暖初猜却都一步接受约 310 K，后者离最近根仍约 14.35 µK。
低于 305 K 时无接触热源，连续历程恒为初温。步长二分恢复此结果。
保留 C 栈零扰动、半松弛未决。此为数值压力测试，不代表仪器精度。

### Which check rejected an update? / 哪项阻止接受？

```sh
python -m benchmarks.shoe_face_replay --emit 1 | python -c 'import json,sys; d=json.load(sys.stdin); d["model"]["stop_feedback"]["contact_tolerance_W"]=1e-10; print(json.dumps(dict(d,halvings=2,iteration_traces=True)))' | os-physics --analysis stop_starts - --fields levels/1/trials/2/accepted_iterations
```

Each interval reports enabled limits keyed by trace name. Entry i in
`failed_checks` lists residuals exceeding their limit at update i
(zero-based) or missing a finite value. An empty list means simultaneous
acceptance. The synthetic warmest guess on the two-step grid needs eight
updates on the first interval. The first four fail all three checks,
then three still fail pressure and reversible power. The second interval
accepts immediately. On the four-step grid the counts are 6,1,1,1.
Every grid starts from the same initial field. Iteration acceptance
alone gives no physical branch or time-error guarantee.

每区间列出启用的容差。failed_checks 从零计，逐次列出超限或值非有限
的残差，空列表表示同时通过。合成最高温首猜二分后首步八轮，前四轮
三项均超限，接着三轮压力与可逆功率仍超限。次步一次通过。四分后为
6、1、1、1 轮。各网格初场相同，接受不能保证物理分支或时间精度。

### Subdivide the contact face / 细分接触面

```sh
python -Werror -m benchmarks.shoe_face_checks --background 4000 --halvings 4
python -Werror -m benchmarks.shoe_face_checks --background 4000 --halvings 4 --emit | os-physics --analysis stop_starts - --fields levels/1/trials/0/accepted_iterations/1
```

Interpolate the three coarse first guesses to 27 nodes. Keep the cold
initial state and the 320 K bath. Use 4000 W/(m² K) background conductance
on the entire stop in addition to the local pressure term. For clipped
faces the accepted trace includes the mechanically active area in m².
With the cold guess at 2.5 s, 1, 2, 4, 8 and 16 steps report 1.217 µN,
3.132, 8.892, 12.354 and 14.364 N respectively. Active area grows
from 0.000573 to 27.062 mm². The summary counts first passes from one
in interval zero. A first pass can be lost on the next iteration.
These synthetic results leave spatial and temporal errors open.

粗网格三组首猜插至 27 点，初场仍冷，热浴 320 K。接触面全域加背景热导
4000 W/(m² K)，局部压力项另计。裁切面接受记录包含力学接触面积。
冷首猜在 2.5 秒末由一步至十六步，力从约 1.217 微牛增至 14.364 牛，
面积从 0.000573 增至 27.062 平方毫米。摘要首步各项首次通过从一计，
后续仍可能超限。合成时空误差未决。

### Continuous time on a fixed coupon / 固定试件网格的连续时间

```sh
for n in 1 2 3; do python -Werror -m benchmarks.shoe_face_clock --divisions "$n"; done
for method in Radau DOP853; do python -Werror -m benchmarks.shoe_face_clock --method "$method" --rtol 1e-9 --max-step .05; done
```

Keep the same synthetic model and lumped sensible heat. Integrate the
dense mechanical tangent contribution to effective heat capacity with
the full face background mass and the clipped pressure operator. Sum
the pressure operator entries and divide by the pressure slope for
force. Locate sign changes of the smallest nodal gap. Tangencies or
multiple crossings within a step may be missed. Both fine time runs
at two cells per direction give 1.69527266 s and 16.548548 N at 2.5 s.
One and three cells give 206.64 and 0.003130 N. Some coarse nodal
temperatures exceed the bath. Agreement in time leaves large spatial
uncertainty. The reference shares constitutive assumptions with the
implicit step, using separate dense mechanics and adaptive integration.

合成输入与集中显热不变。稠密力学切线计入有效热容，全接触面背景矩阵
叠加裁切压力矩阵，后者总和除以压力斜率得力。按最小节点间隙变号
定位，可能漏切触及一步内多次变化。每向两格时两种细时间积分都给出
1.69527266 秒、末力 16.548548 牛；每向一格和三格末力分别约 206.64、
0.003130 牛。粗网格有节点超过热浴温度。独立时间算法共用本构假设，
空间误差仍大。

### Is the contact physical? / 连续体是否接触？

```sh
python -Werror -m benchmarks.shoe_free_bath --modes 3
python -Werror -m benchmarks.shoe_free_bath --modes 8
python -Werror -m benchmarks.shoe_face_clock --divisions 4
```

Before engagement, uniform heating across the face permits purely
axial expansion at zero stress (axial expansion coefficient only,
zero Poisson ratio). The constraints allow it. Hence reversible heat
vanishes and end travel equals 0.4 µm per kelvin of mean rise. For
insulated left and Robin right ends on length L = 20 mm, write the
20 K deficit relative to the bath in cosines of μx/L. The positive
roots satisfy μ tan μ = 8. Projection of a constant and averaging
over the rod give the normalized weights
2 sin²μ / [μ(μ + sin μ cos μ)]. They sum to one by completeness.
Each decays as exp(−μ² Fo), Fo = 10⁻⁵ t/L². After N terms the
omitted deficit is at most 20 exp(−N²π² Fo) K. The mean increases
strictly, so its first crossing of 5 K determines first touch.
Root finding and arithmetic remain floating point.

Three terms suffice to exclude contact at 2.5 s. Eight give a mean
rise of 3.780385 K, 0.487846 µm remaining gap and onset at 3.812608 s.
Thus the contacts on the one through three cell meshes are spurious.
Four cells give zero final force and no detected crossing. This
does not validate the full temperature field or motion after contact.

接触前仅轴向热膨胀、泊松比为零，约束允许无应力自由伸长，可逆热项
为零。左绝热、右对流，余弦投影再取均值给出上式正权重，总和为一。
首个遗漏根大于 Nπ，故可按上式限尾。均温单调，升温 5 K 时首次触碰。
三项即排除 2.5 秒前接触，八项得均升 3.780385 K、余隙 0.487846 微米，
首触约 3.812608 秒。前三档网格均误报，四格未检出且末力为零。
未认证浮点误差、完整温场或接触后路径。

### Where does false overlap enter? / 虚假穿透从哪一步出现？

```sh
for n in 1 2 3 4; do python -Werror -m benchmarks.shoe_face_space --divisions "$n"; done
```

Disable the spring and pressure heat throughout. Report maximum free
travel in µm at 2.5 s, against 2 µm clearance and 1.512154 µm continuum
travel. These are diagnostic counterfactuals even after numerical overlap.

| Cells / 每向格数 | Integrated / 体均 | Interpolated / 插值 | Lumped / 集中 | Reversible / 加可逆项 |
|---|---:|---:|---:|---:|
|1|2.048318|3.558774|2.964913|2.964786|
|2|1.913657|2.259498|2.377826|2.377457|
|3|1.791047|1.941791|2.015988|2.015677|
|4|1.713545|1.798021|1.837161|1.836951|

Keep P1 mechanics fixed along each row. The first column of results
integrates the detached cosine solution over each tetrahedron. With k
of four vertices at the upper x plane, normalized depth has Beta(k,4−k)
density by uniform barycentric measure. Use 12 Gauss–Jacobi points
and 12 modes. Then interpolate the same solution at vertices. Next
replace the thermal field with the lumped heat eigensolution without
mechanical heat. Finally include the stress-rate term by DOP853.
The first overlap in each of the first three rows enters at a different
operation. Replacing the first field by its mean predicts the same
uniform travel on every mesh and misses the corner effect. These
differences depend on the order of replacement.

始终去掉弹簧与压力换热，表为 2.5 秒最大自由行程（微米），间隙 2，
连续体行程 1.512154。各行力学一阶网格不变。先以四面体内归一深度
的 Beta 分布作 12 点求积，积分 12 模态温场。再改为同场节点插值、
集中热容无力热反馈的特征解、最后计入应力率。前三行分别在力学离散、
温度插值、热场求解时首次误报。整杆均温不能解释角点偏大。分解依赖
替换次序，穿透后仍为去接触的假设对照。

### After first touch / 首触之后

```sh
for n in 16 32 64 128 256; do python -Werror -m benchmarks.shoe_axial --cells "$n"; done
python -Werror -m benchmarks.shoe_axial --method Radau
python -Werror -m benchmarks.shoe_axial --no-work
python -Werror -m benchmarks.shoe_axial --no-feedback
python -Werror -m benchmarks.shoe_axial --cells 256 --no-work --no-feedback
```

Extend the same synthetic uniform bath through 6 s. Start from cell
averages of the cosine solution at first touch. On the uniform full
contact branch, bar and spring in series give pressure p = S(T̄−305),
S = Lα/(1/kₛ + L/E), for absolute temperature T. If pressure rises,
stress becomes more compressive and the reversible heat source is
αT dp/dt. Integrating over the bar gives
(C−αS T̄) dT̄/dt = q/L, where C is volumetric heat capacity. The
finite-volume calculation uses the local source and this pressure
rate. The inward flux q uses half a cell in series with the interface
conductance 4000 + 0.01 p in SI units. Stop if surface heating reverses.
Energy increments start at first touch. Check the integrated reversible
contribution against αV p(305+p/(2S)).

At 6 s, 64, 128 and 256 cells give 187.03570, 187.06481 and 187.07208 N.
Replacing BDF by Radau at 64 cells changes force by about 3 µN.
Dropping reversible work or the pressure heat feedback separately at
64 cells gives 186.15274 or 138.51552 N. Dropping both at 256 cells
gives mean rise 6.674526 K versus the Robin series 6.674535 K.
These are numerical comparisons on a prescribed symmetric branch.
They do not establish lateral stability, uniqueness or a spatial bound.

同一均匀热浴延长至 6 秒，以首触级数温场的单元均值起算。假设整面均匀
受压，杆和弹簧串联，压力随均温线性变化。压应力增大对应可逆热源
αT dp/dt，积分总量按上式核对。有限体积法在界面串联半格热阻，热账
从首触开始，遇反向换热停止。64、128、256 格末力分别为 187.03570、
187.06481、187.07208 牛。64 格去掉可逆项或压力传热反馈分别为
186.15274、138.51552 牛。仅对称分支数值对照，未证横向稳定、唯一性
或空间误差界。

### Boundary flux integral / 边界热流积分

```sh
for n in 64 128 256 512 1024 2048; do python -Werror -m benchmarks.shoe_axial_flux --steps "$n"; done
python -Werror -m benchmarks.shoe_axial_flux --no-work --no-feedback
```

Check the same symmetric branch without spatial cells. Write
Y = T exp(−αp/C) to cancel the spatially uniform stress-rate term in
the equation for absolute temperature. Subtract the detached cosine
solution T₀ continued beyond first touch. The remaining input w is
inward flux times exp(−αp/C) minus the detached flux. It starts at zero.
The mean of Y−T₀ equals the integral of w divided by CL. Its face
value is the convolution of w with the insulated slab kernel at age u

    [1 + 2 Σ exp(−j²L²/(κu))] / √(π k C u),    j = 1,2,…

Here k is conductivity and κ diffusivity. Integrate linear segments of
w by the zeroth and first kernel moments, keeping two image pairs by
default. The mean relation eliminates the newest w for each trial
pressure. Match the transformed surface flux using a scalar root on
the nondecreasing pressure branch up to 15S. No unloading is included.

At 6 s, 64, 256 and 2048 steps give 187.071385, 187.074313 and
187.074505 N. Dropping both thermal couplings reproduces the continued
Robin solution. The comparison with the cell method shares the
constitutive law and onset, with separate evolution and boundary
discretization. Neither refinement difference bounds the exact error.

绝对温度乘 exp(−αp/C) 消去均匀应力率的作用，减去延续的自由加热解。
变换热流差由零起，积分除以 CL 给出均温差，表温差按绝热层核卷积。
分段线性热流按核矩积分，默认保留两对镜像。均温关系消去末热流，
求解表面条件，仅跟随压力非减分支。6 秒时 64、256、2048 步分别得
187.071385、187.074313、187.074505 牛。与分格法共用本构与接触时刻，
演化和边界离散独立，未证误差上界。

### Verify grouped ordinary tests / 按模块分片核验普通测试

Use a clean checkout at a fixed commit and a fresh report directory
outside it. The example runs shards sequentially. Separate workers
can run different zero-based indices with the same settings. Each
discovers the suite once and keeps each module together. Adjust the
number of processes to the available CPU quota.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir ../ordinary-results
python -Werror -m benchmarks.ordinary --parts 2 --plan
for i in 0 1; do
  python -Werror -m benchmarks.ordinary --parts 2 --index "$i" \
    --write "../ordinary-results/$i.jsonl" 2>"../ordinary-results/$i.log"
done
python -Werror -m benchmarks.ordinary --parts 2 --check ../ordinary-results/*.jsonl
```

Use --pattern 'test_guide*.py' consistently for a focused check.
Only --check can report verified=true. It compares fresh discovery
against ordered success IDs and completion records. A failed test,
skipped or expected failure, interrupted report, duplicate or missing
shard prevents a positive result. Keep stderr logs for diagnosis and
use a new path for any rerun. A plan is discovery only. The recorded
revision, interpreter, selected package metadata, warning options and
thread requests are consistency checks. They cannot attest to the
actual BLAS backend or machine identity. Use trusted local reports.

在固定提交的干净检出中执行，另建仓外目录。上例依次运行两片，也可
按 CPU 配额分配不同编号。每个进程只发现一次，按模块整体轮转分派。
所有命令使用相同 pattern 时可核验子集。plan 仅发现，只有 check 会
核对本次发现的全部成功 ID、分片编号和完成标记。失败、跳过、预期失败、
中断、重复或缺片均不能报全过。保留标准错误日志，复跑另用新文件。
仅使用可信本地报告；版本和环境字段不能证明实际 BLAS 后端或机器身份。

To inspect a running or interrupted set, use the identical pattern and
part count with `--progress ../ordinary-results/*.jsonl`. Include only
files with at least a complete header. The tool checks each observed
success against the corresponding discovery prefix. Missing files show
as missing and a file without a terminal record stays partial, even
with all success IDs present. A failed completion, malformed line,
duplicate key or mismatched JSON type is rejected. If reading during
a write, retry after a whole line has appeared. Progress always reports
verified=false. Run --check separately after completion.

运行中或中断后可保持同样的 pattern 和分片总数改用上述 --progress。
只传已写完文件头的报告，按发现顺序逐项检查成功记录前缀。缺片显示
missing，未写完成标记即使成功 ID 齐全也显示 partial。拒绝失败标记、
损坏行、重复键和 JSON 类型不符。若恰逢正在写入，等整行写完再读。
进度始终报告 verified=false，完成后另用 --check。

### Compare the same 90 installed examples / 比较同一组 90 个安装例

Use a clean checkout. Install it separately in each virtual environment.
Use the Python interpreter next to the installed os-physics script.
The fixed list in benchmarks/installed_matrix.py preserves the
[earlier sample and order](https://github.com/JunLin615/os-physics/issues/2#issuecomment-8229238668).
It is a subset of the examples.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/path/to/A/bin/python -Werror benchmarks/installed_matrix.py --capture ../A.json
/path/to/B/bin/python -Werror benchmarks/installed_matrix.py --capture ../B.json
/path/to/A/bin/python -Werror benchmarks/installed_matrix.py --compare ../A.json ../B.json
```

Each capture starts the CLI outside the checkout, checks installed Python
sources against the tree, and saves the input hashes, runtime paths and
all outputs to a new local file. Keep these files private if paths or inputs
are sensitive. Use --root to select a separate clean checkout. Comparison
requires matching revision and ordered input hashes. Add more captures
after B to compare each with A. fields_equal counts complete JSON values
matching A using field_changes.compare. cumulative_equal counts examples
still equal across every stack seen so far. A difference returns exit 1.
No tolerance or selected reading is substituted. Matching results alone
do not establish physical accuracy.

各环境单独安装干净检出，使用与 os-physics 同目录的解释器。上述固定
90 例沿用链接中的顺序。仓外批量运行，核对安装源码，保存输入摘要、
路径和全部输出到新文件。涉及私有路径或输入时仅本地保存。--root
可另指干净检出。比较要求版本、输入顺序及摘要相同，B 后可追加其他
环境。fields_equal 为各自相对 A 的全字段一致数，cumulative_equal
为截至该环境的共同一致数。有差异退出 1，无额外容差。跨环境一致性
不能证明物理准确性。

## Choose sensors under shared calibration errors / 共用标定下选测点

```sh
os-physics --run-example workflow/sensor_selection --fields steps/choose/fields/selection
os-physics --example workflow/sensor_selection > sensor-study.json
os-physics --workflow sensor-study.json --fields steps/choose/fields/samples
```

The ensemble analysis accepts an optional analysis name (including workflow)
for its model and comparison model. Omit contact_events in this mode.
Optional selection.target and each channels entry's path point to scalar
readings. Set count to the number of channels to install. Every subset of
that size is tried using the same physical samples, without further solves.
Allow for combinatorial cost. Missing readings stop the study.

Each channel adds independent zero-mean noise with positive sigma in
reading units. Optional calibration entries add
`(offset + gain * (reading - pivot)) * z`, with dimensionless gain and
offset and pivot in reading units. Each name denotes one standardized
zero-mean error z shared across channels. Distinct names, noise and
physical draws are mutually independent. Use parameter draws instead
for errors affecting the forward solve. Avoid counting an error twice.

Estimate the true target as mean plus the sum over selected channels of
`weight * (observed - center)`, matching weights to channels in order.
Ranked RMS is minimized by weighted linear least squares with calibration
and noise penalties. Physical residual, independent noise and each
calibration RMS combine in quadrature in target units. These are expected
errors under the input distribution, without holdout or mesh allowance.

The synthetic four-draw scan varies support stiffness and contact heat
conductance. For predicting the first axis at 3 s the prior spread is
176.65 nrad. The earlier angle with either bearing thermometer gives
about 78.56 nrad RMS versus 158.89 nrad for both thermometers. The tiny
difference between sides gives little evidence to favor one in hardware.

ensemble 可用 analysis 指定工作流或其他非 ensemble 分析，比较模型也用
同一入口，此时省略 contact_events。selection.target 和 channels 各 path
均引用标量 readings。复用各工况枚举 count 个通道的全部组合，注意组合
数量，漏读时停止。每通道独立零均噪声标准差 sigma 为正。calibration
同名共用一个零均单位方差误差 z，附加量见上式，gain 无量纲，offset、
pivot、sigma 同读数单位。异名误差、独立噪声与物理样本相互独立。
影响正向解的参数用联合抽样，勿重复计入。

按 channels 顺序用 weights 乘观测减 centers 的差，求和加 mean 预测目标。
加权最小二乘同时计入物理残差、独立噪声、各标定源，分项均方根平方
相加再开方为总 rms，均用目标单位。合成例四种地基刚度与接触热导组合，
3 秒首轴先验标准差约 176.65 nrad，较早角度加任一连接耳测温约 78.56 nrad，
双测温约 158.89 nrad。未计网格误差或留出实测，两侧微小差异不足以选边。

### Missing channels and joint parameters / 观测缺失与装配参数

```sh
os-physics --run-example workflow/sensor_update --fields steps/choose/fields/columns,steps/choose/fields/selection/conditioning
```

Set ensemble selection.observed by channel in its declared units. Null
or omitted channels convey no information. Missingness is assumed
independent of the assembly. Independent Gaussian read noise and unit
Gaussian shared calibration factors give a different covariance per
draw. Include its determinant in the likelihood. Inspect squared
Mahalanobis distances even if the normalized probabilities concentrate.
A poor prior grid can exclude the true state. Moments follow columns.
Comparison effects retain prior probabilities and add conditional ones
assuming the same parameter draws apply to both designs. Sensor ranking
still describes the original experiment before observations.

合成四工况等先验。早期读数 −1.28 微弧度、热端 300.755 K、冷端缺测，
前两案权重约 73.23% 与 26.77%，3 秒读数条件标准差 87.70 纳弧度。
按通道单位输入 observed，缺项或 null 假定与装配无关。按每个工况的
独立高斯读出噪声和共用高斯标定误差积分。检查马氏距离，离散候选可能
全部不适用。两方案共享抽样参数才可解释 conditional。选点排名仍用先验。

### Thresholded exposure / 曝光删失

```sh
os-physics --run-example workflow/sensor_censor --fields steps/choose/fields/selection/conditioning,steps/choose/fields/comparison/effects
```

Use one or more events such as `"leak":{"above":1.5e-8}` or
`"current":{"below":0.001}` in selection.observed, in channel units.
Provide numeric predictions in every draw, even for a lost spot. Use
missed energy or integrated charge when the angle is unavailable.
The event describes a noisy scalar threshold report. Include it only
when the detection mechanism supports that model. Each channel can instead
report a numeric value or be absent. The squared Mahalanobis distance uses only
numeric reports. Given those reports and shared calibration, censored.log_probability
is the log joint Gaussian probability per draw, included once in the posterior.
Prior channel rankings still assume uncensored analog acquisition.

A synthetic 1 mW core and 10 nW satellite illuminate passive planes.
The satellite grazes the near edge. Integrating linearly interpolated
power and current moments from 1 to 3 s gives 20, 10, 10 and 10 nJ missed
at the near plane. A separate leak monitor reports above 15 nJ with
2 nJ Gaussian noise. For a 4 µrad first-axis exposure limit the estimated
risk falls from 75% to 1.84% after this report. Moving the satellite
200 nm inward gives no exceedance among the four draws. The crossing
time is unresolved between snapshots. These are synthetic conditional
risks, sensitive to edge position and time sampling.

在 selection.observed 可给多个通道各一个 above 或 below 事件，单位同通道。
所有工况都要提供数值预测，失光时可选漏光能量或电荷，勿把缺失角填零。
马氏距离仅计数值报告。给定这些报告并考虑共用标定后，各工况阈值联合事件
对数概率见 censored.log_probability。先验排名仍假设能读出连续值。
合成双光点在 1 至 3 秒曝光，按采样间线性插值积功率和电流矩。独立漏光计
噪声标准差 2 nJ，报告超过 15 nJ。首轴曝光角超过 4 微弧度的概率从
75% 降至 1.84%，将弱光点向内移 200 nm 后四案均未超限。未解析步内
越边时刻，结果受边缘定位和采样影响，无实测依据。


For example, add `"hot":{"below":300.755},"cold":{"above":300.1}`
to the observed leak event. Each threshold uses its own channel units.
Multiple events appear under `censored.events`. Conditional independence
gives a sum of log tails. Otherwise we integrate successive truncated
Gaussian innovations, with the rarest marginal first. Two events use
64 and 128 Gauss–Legendre nodes, three or more use 4096 and 16384
scrambled Sobol points (seed 76). Inspect `censored.log_change`, the absolute
difference of the two log estimates per draw. It is a sensitivity diagnostic,
not a bound. Rare events and near singular correlations may need a separate
convergence study.

例如在漏光事件旁加入 `"hot":{"below":300.755},"cold":{"above":300.1}`。
多事件见 censored.events。条件独立时直接相加对数尾概率。相关时从边际
概率最小的事件开始，逐项积分截断高斯变量。双事件用 64 和 128 点
Gauss–Legendre，更多事件用固定扰动种子 76 的 4096 和 16384 点 Sobol。
censored.log_change 是两档对数概率的绝对差，只反映采样敏感性。罕见事件和
接近奇异的相关性需单独核对收敛。

### Predicting dual-plane acquisition / 双面探测与角度合格率

```sh
os-physics --example workflow/sensor_detection > acquisition.json
os-physics --run-example workflow/sensor_detection --fields steps/choose/fields/selection/detection,steps/choose/fields/comparison/detection,steps/choose/fields/comparison/effects
```

Set ensemble selection.detection to a map of required channel thresholds,
for example `{"near":{"above":0.002000005},"far":{"above":0.002000005}}`
in C. All gates must pass on the next exposure. Use the same model for
each design. For every assembly draw, recalculate the signed calibration
effects from that design's predictions. Read noise and calibration are
fresh between exposures. Within an exposure the calibration sources are
shared as specified. Omit observed to predict from the prior alone.

Read success for A under selection.detection and B under comparison.detection.
The conditional_success values update only assembly weights from observations
of A. For each comparison criterion, detected_within_a and detected_within_b
are joint probabilities of acquiring **and** meeting the limit on the physical
prediction. The conditional block uses updated weights. The analog RMS ranking
is unchanged. Always choose numeric readings, e.g. charge alone if any spot is
lost completely. These gates model noisy comparator decisions separately from
the detector's geometric hit status.

合成例中两个比较器均要求电荷超过 2.000005 mC。每面独立读出噪声
3 nC，共用零点误差 2 nC，均为标准差。1 至 3 秒曝光，原位双面同时
触发概率 6.4843%，弱光点内移 200 nm 后为 99.9968%。若原位曾观测到
近面触发、远面未触发，按更新后的装配权重再曝光，原位双面触发概率
为 7.9366%，同时满足首轴 4 µrad 限值的联合概率为 0.0420%。
内移方案四工况均在限内。无实测，结论对阈值和先验分布敏感。

selection.detection 按通道给出全部必需的阈值事件。两方案见
selection.detection 和 comparison.detection 的 success。
conditional_success 仅用原方案观测更新装配权重。每次曝光重新独立标定，
同一次内按指定来源共享误差。detected_within_a 和 detected_within_b
按每条判据计算探测并合格的联合概率，conditional 采用更新权重。
连续读数选点排名不变。比较器与几何命中分开，完全失光时可仅选择电荷等
仍有数值的量，缺角不能作零处理。

### Retaining calibration across exposures / 跨曝光沿用标定

```python
from os_physics import examples
from os_physics.project import run
job = examples.load("workflow/sensor_detection")
job["steps"][0]["case"]["selection"]["persistent"] = ["zero"]
result = run(job, "workflow")["steps"]["choose"]["fields"]
for name in ("selection", "comparison"):
    print(result[name]["detection"])
```

Use persistent only with observed and detection. It lists calibration
sources common to the completed observation of A and a new exposure
on A or B. Individual gains still use the appropriate design and draw.
Readout errors and unlisted sources renew independently between exposures.
With this option conditional_success and the conditional joint yields
also account for learned calibration. See conditional_log_probability per
draw. When past events are censored the joint and past probabilities use
the same quadrature nodes in the ratio. Inspect conditional_log_change
for sensitivity when integrating multiple events.

persistent 列出从原方案观测到下次曝光（原方案或备选）保持不变的
标定误差源，增益仍按各自预测计算。其余来源及读出噪声重新独立抽取。
须同时指定 observed 和 detection。此时更新后的触发和联合合格概率
也利用已获得的标定信息。已删失事件与新事件联合积分，用同组积分点
计算条件概率比。合成例沿用零点后，原位条件触发概率从 7.9366% 变为
约 7.5043%。逐工况见 conditional_log_probability，积分两档差异
见 conditional_log_change。

### Repeated censoring and periodic risk / 多轮删失与周期风险

~~~sh
os-physics --run-example workflow/periodic_update --fields steps/risk/fields/selection/conditioning,steps/risk/fields/selection/detection,steps/risk/fields/comparison/effects
~~~

In ensemble selection use rounds instead of observed. Each dictionary
can use different channels pointing at different clocks of the same
physical draw. Missing keys and null skip a reading. Empty dictionaries
still advance the clock. Give correlation by calibration source instead
of persistent. Its stationary unit Gaussian errors have correlation
rho to the power of the round separation, with rho in [−1,1], default
zero. Read noise is independent. The next detection uses the following
round, including for a paired alternative after observing the baseline.
Channel IDs under conditioning are [zero-based round, channel].
Ranking remains a single-round prior calculation. Dense covariance
and joint quadrature are intended for short histories. Inspect log_change
between integration budgets separately from sampling error.

用 rounds 代替 observed，按轮提供通道字典。不同通道可指向同一物理
抽样的不同周期。缺键或空值跳过，空字典仍推进一轮。用 correlation
代替 persistent，按标定源给相邻轮相关系数，默认零。平稳标准正态误差
跨轮相关为该系数的间隔次幂，读出噪声独立。conditioning 以从零开始的
轮号和通道标识数据。先观测基准方案，下一轮可预测任一方案。
选点排序仍按单轮先验。稠密协方差和联合积分适合短记录，另查积分预算
变化与抽样误差。

Synthetic baseline far-plane losses above 63 mJ in cycle two and below
67 mJ in cycle three, with zero drift correlation 0.7, raise the paired
alternative's deadline failure probability from 20% to 33.82%.
Cycle four is withheld. The baseline predictive probability of a reading
below 65 mJ is 66.61%. These are conditional predictions under three
assumed draws, without observed fourth-cycle validation.

合成基准远面漏光第 2 轮高于 63 mJ、第 3 轮低于 67 mJ，零点相关
系数 0.7。另一设计的超期风险从 20% 升至 33.82%。留出第 4 轮，
基准读数低于 65 mJ 的预测概率为 66.61%。限三个假设抽样，
没有用实测第四轮验证。

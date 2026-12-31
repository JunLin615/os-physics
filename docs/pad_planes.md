# Two sensor footprints · 双感光面读数

```sh
python benchmarks/pad_exposure.py
python benchmarks/pad_exposure.py --study --n 3 --count 16
python benchmarks/pad_exposure.py --emit inner --n 3 --count 16 --extra-x-m .015 .018333333333333333 | os-physics - --fields history/16/input_J
python -m unittest discover -s tests -p test_planes.py
```

Call `os_physics.planes.solve` with frame, source, preloaded points_m,
their incremental displacement_m, positive calibrated baseline_m and
two dictionaries near and far. Each specifies disjoint global indices
for its rigid fit and a probe index in that set. All points contribute
equally to the datum. The sensor patches are mechanical proxies for
detectors facing a fixed +x beam. Use z displacement in the bench frame
and constant nominal separation L. The inferred beam shift at a probe
is minus its displacement. Ignore optical propagation, path-length changes,
active pixel rotation and gain. The proxy is intended for small changes.

At both probes first evaluate common rigid displacement C from the datum,
then the separate patch fit P, then actual displacement D. With
A(u) = atan2(u_near,z − u_far,z, L), the three signed terms are A(C),
A(P) − A(C), A(D) − A(P). They sum to reading_rad = A(D). A common
translation cancels and a common y rotation θ of perfectly aligned probes
gives atan(sin θ) once. Each patch includes its absolute transform,
transform relative to the datum and residuals in reference axes.
Reconstruct with the absolute transform applied to point plus residual.
Reference +z defines the reported sag, distinct from bench-z displacement.

Use the [same pulse and shutter](mounted.md#exposure--曝光) and 15 top
points on a 10 mm grid. In nominal mm, near covers x = 0,10 and far
x = 30,40, both y = 0,10,20. Probe (10,10) and (30,10) at z = 5,
L = 20 mm. Average signed angles from 31 to 41 s. The table shows µrad,
total mechanical degrees of freedom and Newton factorizations for 16 steps
per leg. From n=3 double only thickness layers or bisect x intervals
where any pad row changes contact state during the shutter (front),
or intervals with either endpoint sliding (slip). Extend cuts through
the body and restart the cycle with area-weighted linear heating. Identical
or empty marks are skipped. These changes include bulk compliance.

| pad | mesh | common | local | residual | reading | DOF | LU |
|---|---|---:|---:|---:|---:|---:|---:|
| inner | 3 | 1.969 | −.751 | −.258 | .960 | 1092 | 146 |
| inner | thickness | 1.685 | −.771 | −.294 | .620 | 1911 | 149 |
| inner | front = slip | 2.208 | −.724 | −.261 | 1.224 | 1260 | 143 |
| outer | 3 | −2.068 | −.949 | −.416 | −3.433 | 1092 | 224 |
| outer | thickness | −2.159 | −.999 | −.425 | −3.582 | 1911 | 216 |
| outer | front | −2.073 | −.950 | −.412 | −3.434 | 1176 | 219 |
| outer | slip | −2.003 | −1.027 | −.403 | −3.434 | 1344 | 214 |

At n=4 inner and outer read +.929 and −3.532 µrad. The absolute reading
still favors inner even as the global tilt ranking reverses. For n=2 outer,
16 to 32 steps shifts the reading from −3.00164 to −3.02504 µrad.
Sampling the fine solution at the original cadence gives −3.02459 µrad,
separating time stepping from shutter quadrature. Similar readings can
hide compensating local and common changes. No error bound or hardware
selection follows from these synthetic tests. LU counts exclude fill.

用 `os_physics.planes.solve` 输入坐标系、来源、预紧后坐标、增量位移、
标称间隔和两组感光面。各组 indices 为互不重叠的全局编号，probe 为其中
一个全局编号。15 点等权拟合整体位姿，近面取 x 为 0、10 mm，远面为
30、40 mm，两面 y 均为 0、10、20 mm，z 为 5 mm。以两个支承区模拟
沿 +x 固定光束上的探测器，探针 x 为 10、30 mm，y 为 10 mm，间距固定
20 mm。假设光斑读数为实验台 z 位移的相反数，限小变化，忽略实际传播、
像素转动和增益。用整体、分面刚体和实际位移依次算角并按上式作差，
平移抵消，共同转动只计一次。各面输出绝对、相对基准位姿和参考系残差，
将残差加回原点位后只应用一次绝对变换。面形沿参考 +z 计算。

沿用原热循环，31 至 41 秒平均有符号角。表列每程 16 步下整体、局部、
残余和总读数（微弧度）、自由度和牛顿分解次数，未计填充。由 n=3 分别
加倍厚度层数、二分曝光中任一行状态改变的 x 区间、二分至少一端滑动的
区间。贯穿实体，按面积重算热源，全程重跑。内侧两组标记重合。n=4 时
内外读数为 +.929、−3.532 微弧度，整体排序翻转，双面读数仍以内侧
绝对值较小。n=2 外侧从 16 到 32 步变化 −.02340 微弧度，细解隔点
重算可知其中约 −.00046 来自曝光求积。局部与整体变化可互相抵消，
厚度与前沿加密影响也不同。仅为合成比较，无误差上界或实测选型证据。

## Sparse factor counts · 稀疏分解填充

```sh
python benchmarks/pad_exposure.py --study --n 3 --count 16 --fill
python benchmarks/pad_exposure.py --emit inner --fill --n 1 --count 4 | os-physics - --fields history/0/newton_fill
```

Set `report_fill: true` in a surface_contact case for one newton_fill
entry per mechanical factorization, in coupling and iteration order.
Counts are stored entries for the free tangent and explicit SuperLU
factors L and U, including both diagonals. Materializing the factors
incurs overhead, so this is off by default. The benchmark reports peak
and cumulative L+U sizes and the largest (L.nnz+U.nnz)/tangent.nnz.
Without Newton solves these are 0, 0 and null. Excludes thermal solves
and initial constraint checks. Counts depend on ordering and libraries.

On SciPy 1.17.0, the inner pad's base, thickness and front cases have
peak sizes 147762, 485047 and 176652, peak ratios 4.52, 7.98 and 4.58,
and cumulative sizes 21.57, 72.27 and 25.26 million. Doubling thickness
costs 3.35 times the cumulative entries for just three extra solves.
These counts measure sparsity costs only. No timing or RAM claim.

在 surface_contact 工况启用 report_fill 后，每步按耦合迭代顺序给出
各牛顿分解的自由切线矩阵、显式 L 和 U 的存储条目，两条对角线均计入。
提取因子会增加开销，默认关闭。不含热求解和初始约束检查。输出峰值、
累计 L+U 条目及相对于切线矩阵的最大比值，无分解时分别为 0、0、null。
内侧原网格、厚度和前沿加密的累计条目分别为 2157、7227、2526 万。
厚度加倍仅多三次分解，累计条目达到原来的 3.35 倍。结果依赖排序与库，
不能直接当作内存峰值或耗时。

## Second pulse · 留出脉冲

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/pad_budget.py
OPENBLAS_NUM_THREADS=1 python benchmarks/pad_budget.py --n 1 --count 4 --tolerance 1e-11
python -m unittest discover -s tests -p 'test_pad*.py'
```

Select the union of front and slip cuts above with 0.5 W and all friction
heat leaving through the platen. Freeze those cuts for a separate
0.25 W synthetic pulse of identical duration. Compare absolute values of
the **signed mean two-plane reading** from 31 to 41 s. Repeat each case
sending all slip heat to the platen and then all to the solid. The table
shows the latter in µrad. Start at n=2 with eight intervals per leg and
change one setting at a time.

| pad | base | double layers | double intervals | local x cuts |
|---|---:|---:|---:|---:|
| inner | +0.41806 | +0.23734 | +0.41652 | +0.54519 |
| outer | −1.44333 | −1.54152 | −1.46553 | −1.52565 |

The outer time shift splits into −21.36 nrad at fixed shutter cadence
and −0.84 nrad from sampling twice as often on the refined solution.
Switching deposition shifts outer base by −1.88e−14 rad, unchanged at
shown precision when tightening both coupling and equilibrium tolerances
from 1e−10 to 1e−11 K and N respectively. Small differences or zeros
can be numerical. Peak explicit factor entries increase from 28788 to
76492 on doubling thickness. Inner x cut is at 17.5 mm and outer cuts
at 32.5 and 37.5 mm. No local run if training marks no cuts.

`smaller_sampled` requires strictly separated sampled magnitude ranges
including both heat partitions. Overlap gives unresolved. At n=1 with
four intervals per leg the inner signed reading changes from +0.158
to −0.134 µrad on doubling thickness, so `inner_spans_zero` is true
even though its sampled magnitudes remain smaller. Neither the ranges
nor the heat endpoints bound unsampled choices or joint refinements.
This power holdout uses the same model and has no measured validation.

先用 0.5 W、摩擦热全送支承的工况选出前沿和滑移区加密位置，固定后以
相同时长 0.25 W 留出脉冲复算。每项分别把摩擦热全送支承、全送实体。
比较 31 至 41 秒双面有符号均值的绝对值。表中为全送实体的有符号读数
（微弧度），基准 n=2、每程八步，逐项加倍层数、步数或局部细分 x。
内侧加点 17.5 mm，外侧 32.5 和 37.5 mm，无标记则跳过局部细分。
外侧加倍步数在相同曝光采样下变化 −21.36 nrad，再加倍采样变化
−0.84 nrad。外侧基准分热改变读数约 −1.88e−14 rad，热与力容限
分别收紧十倍至 1e−11 K 和 1e−11 N 后显示位不变，微差与零仍可能
受数值精度影响。加倍层数时峰值分解条目从 28788 升至 76492。

两种分热下所有采样绝对值区间严格分离才报告较小侧，重叠则未定。
n=1 每程四步内侧加倍层数后由 +0.158 变为 −0.134 微弧度，绝对值仍
较小但符号未定。区间和两端分热不约束未采样条件或联合加密。合成留出
沿用同一模型，无实测验证。

### Joint refinement · 联合加密

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/pad_budget.py --joint
```

Cross the two thicknesses, two time grids and, when cuts exist, the
two x grids above. Restart each full cycle with both heat partitions.
For signed reading R the reported interaction of A and B is
R(AB) − R(A) − R(B) + R(base), other factors at base. The three-way
term is the difference between that contrast with and without the third
refinement. Time includes the change in shutter sampling. Apply these
differences before taking magnitudes for comparison.

| pad | sum of three single shifts / 单项变化之和 | joint shift / 联合变化 | local × thickness / 局部与厚度 | all refined / 全部加密后读数 |
|---|---:|---:|---:|---:|
| inner | −0.05513 | +0.05002 | +0.10625 | +0.46808 |
| outer | −0.20270 | −0.22379 | −0.02095 | −1.66712 |

All columns in µrad with full deposition. The inner shift reverses
direction relative to adding the single shifts. Across both partitions
sampled magnitudes now span 0.233–0.545 and 1.443–1.667 µrad for inner
and outer. The ordering survives this check. Even the joint run keeps
the original width grid and contact law. Mixed differences measure
sensitivity without establishing convergence or a physical error bound.

交叉组合两档厚度、两档时间网格及有标记时的两档 x 网格，每种分热均从头
复算。对有符号读数，两个因素的交互项为同时加密的读数减去两项各自加密
的读数再加回基准值，其他因素取基准。第三因素加密前后该交互项之差为
三阶交互项。时间因素含曝光采样变化。先算差分，再取绝对值比较两种支承。
表列全送实体时的微弧度，内侧联合变化与三项变化之和方向相反。两种分热下
内外侧绝对值采样范围为 0.233–0.545 和 1.443–1.667 微弧度，排序保持。
宽度网格和接触律均未变，交互项只度量敏感性，不能证明收敛或给出误差界。

## Fixed ray on moving triangles / 固定光线与运动三角面

```sh
os-physics --run-example ray_monitor --fields samples/1
os-physics --run-example workflow/scan_monitor --fields steps/detector/fields/samples/3/reading_rad
os-physics --run-example workflow/vibration_monitor --fields steps/detector/fields/samples/8/reading_rad
```

In ray_monitor provide an origin, unit direction and two transverse
orthonormal calibration axes, all in the mesh frame. The forward ray
meets both passive triangular detectors in the reference configuration.
Use absolute nodal displacement snapshots in that frame, or base_response
from base_history with all nodes in mesh order. In the latter case
the beam stays fixed to the translating base. For an inertially fixed
beam supply snapshots including base displacement instead.

Each hit uses the closest forward intersection on that patch, on either
side. Inspect candidates for ties or folds. The barycentric weights on
the moving triangle identify material coordinates on the reference
triangle. Project these onto the axes and subtract the reference reading.
For each axis the apparent angle is atan2(far shift minus near shift,
calibrated baseline_m). A miss or parallel patch yields null angles.
A reversed or coincident pair violates the detector ordering. No pixel
response, refraction, occlusion or motion interpolation.

The scan uses the coupon base and sloped face as passive sensing patches
with projected calibration, independently of the heating rays. Its final
angles are about −0.160 µrad each. The vibrating fixture gives 0.800 µrad
on the second axis at 16 ms. Both are synthetic sample readings.

ray_monitor 在网格坐标系定义射线起点、单位方向和两根横向正交单位标定轴。
near、far 为零起始三角形索引。提供同系总位移快照，或按网格顺序保留
全部节点的 base_history 输出作为 base_response，后者光线随基座平移。
惯性系固定光线需用包含基座位移的快照。参考时两面均须命中。

每面取正向最近交点，双面有效，检查 candidates 识别多解。按变形后重心
坐标找原面材料点，投影并扣除初始读数。各轴取远减近的读数变化与标定
基线的 atan2。漏检或平行给空值，远近次序错误时报错。无像素响应、折射、
遮挡或位移时间插值。试件两面作为被动测区，探测光线与加热光束
独立，末次两轴约 −0.160 µrad。振动例 16 ms 第二轴约 0.800 µrad。
均为合成采样读数。

### Separate tagged bodies / 异体标记面

```sh
os-physics --run-example workflow/contact_monitor --fields steps/detector/fields/samples/1
```

Omit nodes_m and bind near and far to two import_contact observations
in the same frame with matching indices and time_s. Their local point and
triangle numbering may differ. The first pass uses total displacement
once. A second pass uses only each absolute area-fit transform. The
difference in angles is shape_contribution_rad, null when either reading
is missing. No assumed additivity of displacements after projection.
The synthetic tie_pulse variant gives the pad a thermal expansion coefficient
of 20 ppm/K and measures the hot joint and cold mount as passive targets.
At 3 s the first channel reads about −9.27 µrad, including about −9.34 µrad
from shape. These are virtual targets without obscuration.

省略 nodes_m，将 near 和 far 绑定到两个 import_contact 观测面，须同坐标系、
同序号和时刻。各面独立编号。总位移只施加一次，另以各面绝对面积拟合位姿
求刚体读数。总读数减刚体读数得 shape_contribution_rad，任一漏检时为空。
合成例在 tie_pulse 中给垫块增加 20 ppm/K 热膨胀系数，观测热侧接触面与冷侧
支承面，忽略遮挡。3 s 第一通道约 −9.27 µrad，其中形变项约 −9.34 µrad。

### Sampled recovery and design changes / 采样恢复与设计变量

```sh
os-physics --run-example workflow/scan_design --fields steps/compare/fields/rows
os-physics --example workflow/scan_design > sensitivity.json
```

For ray_monitor set criteria.target_rad to two signed readings (default
zero). The error is the Euclidean norm of their differences from the two
reported channels. Check missed_indices and detected_count before comparing
sampled_peak_rad. Only valid samples enter the peak, null if none. Supply
limit_rad for settled_sample_s, the start of the final uninterrupted run
of valid in-band samples, sorted by unique time. A miss breaks that run.
Set dwell_s for the minimum elapsed span to the last sample. Zero permits
a single last reading. No guarantee between or beyond samples.

The synthetic study compares both supports at half stiffness, the pressure
slope of contact thermal conductance at half value and both changes together.
Edit inputs/design for the shared workflow and steps/0/case/variants for
changes. The 2.5 µrad example limit uses zero dwell. All three samples
were detected in each case. At 10 s only the reference and softer-support
cases are inside. Bearing temperature and tension use sample 1 at 3 s.
This comparison does not bound material or mesh uncertainty.

ray_monitor 的 criteria.target_rad 指定双轴目标，默认零。按双轴误差的
欧氏范数取有效采样峰，比较前核对漏点和有效数。给 limit_rad 后按时间
排序，末段连续有效且在限内的首个采样时刻为 settled_sample_s。漏检中断
该段。dwell_s 要求末段最短跨度，默认零允许仅末次合格。无采样间保证。
例中可编辑 inputs/design 及 steps/0/case/variants，分别或同时将两支承
刚度、接触热导随压力变化的斜率减半。各工况均检出三次。以合成限值
2.5 µrad、零驻留时间比较，10 s 仅原方案及只降低刚度者在限内。
端温和张力取第 2 个样本 3 s。未包络材料与网格不确定性。

### Finite spot and clipping / 有限光斑与截光

```sh
os-physics --run-example spot_monitor --fields samples/1/far,summary
os-physics --example spot_monitor > detector.json
```

For ray_monitor, spot.offsets_m gives pairs of offsets along the two
axes from origin_m. Each parallel ray carries its own positive power_W
in watts, including any quadrature weight. Both passive sensors see the
incident distribution independently. Each uses its own spot.near or
spot.far responsivity_A_W, constant or one nonnegative value per triangle.
On shared edges the selected closest triangle supplies the gain (first
on an exact tie). Inspect rays and candidates at response discontinuities.
optical_uv_m is the captured power centroid in material coordinates.
uv_m uses photocurrent weights. Subtract the reference current centroid
on each plane before differencing. Both reference planes must register.
A zero or sub-minimum_A signal is weak even with geometric hits.
Weak readings and complete misses interrupt recovery. partial_indices
tracks mixed hit and miss footprints independently of signal validity.
Use with snapshots, base_response or tagged observations. This samples
a prescribed spot without diffraction, shadowing or charge spreading.

At 1 s the synthetic far plane captures 3 of 4 mW. Its 1.5 mA exceeds
1.4 mA. The two surviving rays see −2 and +2 mm with powers 2 and 1 mW.
The first angle is atan(−1/150) rad. Raising minimum_A to 0.0016
excludes this sample from the peak. In both cases recovery begins at
2 s with the 5 mrad limit and 1 s dwell.

给 ray_monitor 的 spot.offsets_m 指定相对 origin_m 沿两轴的偏移对。
每根平行射线的正功率 power_W 已含积分权重。两个被动面独立接收同一
分布。spot.near 与 spot.far 分别给出非负响应度 responsivity_A_W，
可统一指定或按三角形排列。共边取最近交点所在面，距离完全相同取首面，
响应不连续时检查 rays 与 candidates。optical_uv_m 为材料坐标的收光功率
重心，uv_m 按光电流加权，每面扣除各自参考电流重心。参考时两面须有效。
电流为零或低于 minimum_A 时标记 weak，与完全漏检一样中断恢复计时。
partial_indices 独立记录部分截光。适用位移快照、基座相对运动与异体
观测面，未模拟衍射、遮挡和电荷扩散。

合成例在 1 秒时远端接收 4 mW 中的 3 mW，电流 1.5 mA 高于 1.4 mA。
材料坐标 −2 和 +2 mm 处各收 2 和 1 mW，第一轴读数 atan(−1/150) rad。
将门限升到 1.6 mA 后该样本不参与峰值。按 5 mrad 限值、1 秒驻留，
两种设置都自第 2 秒恢复。

### Quadratic detector motion / 二次面运动

```sh
os-physics --run-example curved_monitor --fields samples/0/far,samples/0/reading_rad
```

For snapshots on one mesh supply structure.mid_edges and mid_displacement_m
together, as in the quadratic solid output. Reference edges are straight.
All detector edges need a midpoint displacement. Supply the original
vertex triangles even with a spot. At barycentric coordinates w, each
edge ij adds 4 wᵢ wⱼ times its midpoint deviation from linear displacement.
The material point uses the original triangle at those same coordinates.

The solver expresses the ray intersection in chord coordinates and
iterates the quadratic correction projected onto the unit triangle.
The maximum vertex Frobenius norm of the transverse correction Jacobian
bounds its norm throughout the triangle. Below one the projected map
contracts. An exterior solution fails the unprojected barycentric check.
Inspect the selected hit's contraction_bound, batch iterations and physical
residual_m. An edge-on chord, insufficient contraction or failure to
converge in 256 steps raises an error. Refine or reconsider the detector
view. This excludes folds within a face. Check candidates across faces.

In the synthetic example the far plane moves by (200,100,0) µm times
1−(z/0.01 m)². At z=0 the ray thus travels 0.2002 m and reads
−atan(0.001) rad on the first axis, even though the vertices stay fixed.

同网格快照在 structure 中成对提供实体输出 mid_edges 和 mid_displacement_m，
须覆盖探测面的全部边。初始边为直线，仍按顶点给三角形，支持有限光斑。
每边中点位移减线性插值，乘两端重心坐标乘积的四倍后叠加到线性位移。
用求得的重心坐标回查初始材料点。

在弦面坐标中将二次修正迭代投影到单位三角形，横向修正雅可比矩阵的
顶点最大 Frobenius 范数包络面内范数，小于 1 保证收缩。以未投影的重心
坐标排除面外解。检查命中面的 contraction_bound、批次迭代数及物理残差
residual_m。弦面平行光线、无法保证收缩或 256 步未收敛时显式报错，
需加密或调整视角。不支持单面折叠，跨面多解检查 candidates。
合成远面位移为 (200,100,0) µm 乘以 1−(z/0.01 m)²。顶点静止，
z=0 处光线行进 0.2002 m，第一轴为 −atan(0.001) rad。

### Integrating clipped spots / 截光与曝光积分

```sh
os-physics --run-example spot_monitor --fields exposures,summary
```

With a spot, supply exposures as pairs of independent rectangular shutters
near_s and far_s inside the recorded times. For each detector interpolate
captured and missed power, photocurrent and current times material position
linearly between records. Integrate these signals at all knots and both
shutter endpoints. A weak signal contributes charge and a complete miss
contributes zero current moment. Divide the integrated moment by charge
before subtracting the reference centroid. Apply minimum_A to the exposure
mean current. Both channels must register for a reading. Tagged observations
also expose the rigid-only comparison. summary still describes instantaneous
samples. This interpolation cannot locate unrecorded clipping events.

In the synthetic 0–2 s window the far plane misses 1 mJ and collects
3.5 mC. Weighting −2/3 mm by 1.5 mC and zero by 2 mC gives −2/7 mm.
The first angle is −atan(1/350) rad. For the delayed 1.5–2.5 s far
shutter the missed energy falls to 0.125 mJ under linear interpolation.

有限光斑可加 exposures，各项 near_s 和 far_s 分别给两面矩形曝光起止时刻，
须在记录范围内。对接收和漏失功率、电流、电流乘材料坐标逐项在记录间
线性插值，按窗端和内部节点积分。弱信号仍贡献电荷，完全漏检时电流矩为零。
积分矩除以电荷再减参考重心，以平均电流判定 minimum_A，两面都有效才给
角度。异体观测面另给刚体读数。summary 仍统计瞬时样本，插值无法确定
未记录的截光事件。合成例远面 0 至 2 秒漏失 1 mJ，收集 3.5 mC，
按 1.5 和 2 mC 加权 −2/3 和 0 mm 得 −2/7 mm，第一轴为 −atan(1/350) rad。
远面改为 1.5 至 2.5 秒后插值漏失 0.125 mJ。

### Compare pulse designs / 比较脉冲工况下的装配选择

```sh
os-physics --run-example workflow/pulse_design --fields steps/compare/fields/rows
```

Each exposure error_rad is the Euclidean distance to criteria.target_rad
(default zero). exposure_summary keeps detected_peak_rad on valid gates.
One missing gate makes complete_peak_rad and margin_rad null. With a
limit, within requires every gate detected and inside or on the limit.
Margin is limit minus complete peak. Sample dwell time is separate.
For import_contact vibration/sampled gives total equivalent stress peak
over saved times and cells, tension extrema per tie, and indices of any
contact state or tautness change since the previous sample.

The synthetic 16 µrad limit applies to both gates. Halving both foundation
stiffnesses moves the larger error from 17.43 to 14.47 µrad but raises
sampled peak stress from 0.894 to 0.929 MPa. Increasing shortening to
8 µm instead gives 17.42 µrad and still allows zero tension. No ranking
outside these two windows, loads and discretization is implied.

曝光误差为相对目标的双轴欧氏距离。detected_peak_rad 只看有效窗，
任何漏窗令完整峰值与余量为空。给限值时，全部检出且均未超限才通过，
余量为限值减完整峰值。采样驻留另算。vibration/sampled 返回保存时刻
各单元等效应力峰、各连接张力极值和接触状态或张紧状态改变的采样索引。
合成限值 16 µrad，两侧地基刚度减半使两窗较大误差从 17.43 降到
14.47 µrad，但应力峰从 0.894 增至 0.929 MPa。改为缩短量 8 µm 时
误差约 17.42 µrad，张力仍会降至零。不能外推至其他时窗、载荷或剖分。

## Moving opaque faces / 移动遮挡面

```sh
os-physics --run-example blade_monitor --fields samples/1/far/rays/2,exposures/0
```

In ray_monitor, optional opaque uses the same format as near and far.
Supply triangle indices on the moving mesh or a third observation with
matching frame, indices and times. Both reference detectors must still
give valid readings. An otherwise valid hit becomes blocked when the
nearest opaque intersection lies on the segment from the ray origin to
that detector, including the endpoints. Its original intersection is
retained alongside blocker. Neither passive detector blocks the other.

For a spot, blocked_W and blocked_J are subsets of missed_W and missed_J
on each plane. Do not add losses across planes. In the synthetic example
the blade at 1 s blocks the +4 mm ray on the far plane only. At 2 s it
blocks the center ray and the far signal falls below threshold. Over
0–2 s the sampled linear signal gives 6 mJ captured and 2 mJ blocked
there, with 3 mC and about −6.667 mrad. Increase sampling near blade
crossings. The model does not resolve substep edges, grazing rays,
diffraction, reflected light or heat deposited in the blade.

ray_monitor 的 opaque 与近远面同格式，给随动网格三角形或同参考系、
同序号和同时间的第三组观测。两面参考态须可读。若从光线起点到原
交点的闭线段有遮挡，状态改为 blocked，保留原交点及最近 blocker。
被动两面不互挡。每面 blocked_W 与 blocked_J 已含在相应漏失量中，
勿跨面累加。合成例 1 秒只挡远面正 4 毫米光线，2 秒挡中心光线导致
远面低于门限。前两秒线性插值远面收集 6 mJ、遮挡 2 mJ、电荷 3 mC，
首轴约 −6.667 mrad。遮挡切换附近宜加密采样，未解步内扫边、掠射、
衍射、反射及挡片发热。

### Detection labels and missing records / 缺光与缺测

`os-physics --run-example analysis/signal_loss --fields signals`

In ensemble, keep finite scalar readings such as current for the usual
moments. Add signals keyed by result row path. Each row must have boolean
detected, and a scalar or vector value at the given relative path when
detected, null otherwise. Specify unit. Use observed detected or lost for
an exact label, missing or omit it for no evidence. All observed labels
must match a baseline draw jointly. With no matching mass, incompatible
leaves posterior probabilities null. A holdout label contributes only a
binary Brier score. The separate signals probabilities apply to both
designs. Paired recovery and dropout use the same draws. Numeric moments
and selection retain their own weights. No noise model for these labels.

ensemble 的普通 readings 保留电流等有限标量，signals 按结果行路径
指定相对 value 路径和 unit。detected 为真假，检出时给标量或向量，
未检出时给空值。observed 取 detected 或 lost，按基准方案联合精确
匹配；missing 或省略表示缺测。无匹配则 incompatible，后验留空。
holdout 只计二元 Brier 分数。两方案共用基准条件权重，按配对样本
统计恢复和新增丢失。数值矩与 selection 的权重独立，不含标签噪声。
合成例远端电流 1.5 mA，确认一次未检出后，留出曝光检出概率从
50% 降至 37.5%，实际给定检出标签时分数 0.390625。

### Repeated noisy detection labels / 多轮噪声检出标签

`os-physics --run-example analysis/signal_joint --fields selection/conditioning,signals/channels`

Set false_positive and false_negative on each signal (both default zero).
A label can be wrong even when a physical detection has no ambiguity.
For joint inference supply signal_rounds alongside selection.rounds, one
dictionary per round, keyed by signal paths. Omitted or missing labels
have unit likelihood. Keep holdouts separate and omit observed. Assume
independent label errors over paths and rounds given the physical draw,
also independent of the meter errors. Do not reuse a label derived from
the same noisy current as independent evidence. Calibration correlations
and censoring still apply to the numeric channels. Joint weights feed
conditioning, paired conditional effects and signal predictions.
evidence_probability and its log describe the labels alone. Without
signal_rounds the numeric and discrete updates stay separate.

按通道给误报率和漏报率，默认均为零。两轮合成读数为 1.50 和 1.53 mA，
标准差 0.03 mA，独立标签先报缺光再报检出。以同一物理抽样为条件，
标签误差跨通道、轮次及相对数值仪表独立，不能重复使用同一噪声电流
生成的标签。signal_rounds 与 selection.rounds 逐轮对齐，省略或 missing
不计入，留出项不得参与更新。联合权重约 49.16%、41.48%、9.36%。
留出曝光物理检出率 90.64%，计入误报 10%、漏报 20% 后报告率 73.45%，
按报告率算 Brier 约 0.07049。证据概率仅指标签，未指定 signal_rounds
时两种更新独立。

### Shared electronic gate / 同源门控

`os-physics --run-example analysis/signal_gate --fields signals/gate_enable_posterior,signals/channels`

Give channels sharing a trigger the same gate.name and enable_probability.
One Bernoulli draw per name and round enables all its channels. Disabled
means a lost report even for false positives. Missing adds no evidence.
Conditional on enablement, false_positive and false_negative apply
independently. Meter readings are ungated. gate_enable_posterior conditions
on the fitted rounds. reported_probability and holdout Brier refer to a
fresh round with the same physical draw. Trigger states are independent
between rounds. This does not model persistent electronic faults.

同名触发器每轮共用一次开关，关闭时全部报丢失，缺测不提供证据。开启后
误报漏报按通道条件独立，数值表读数不受门控。合成先验开启率 75%，首轮
双丢失、次轮有检出，联合读数后两次开启后验约 16.56%、100%。独立新轮
留出曝光物理检出率约 95.58%，报告率 57.68%，Brier 0.17910。跨轮触发
独立，不含持续故障。

### Independent label controls / 独立误报与漏报标定

`os-physics --run-example analysis/signal_controls --fields label_calibration`

Call ensemble.calibrate_labels(signals, controls) directly or pass
label_controls to ensemble.solve. Use independently known negatives
for false_positive and positives for false_negative. Verify trigger
enablement separately. Supply positive beta shapes [error, correct] in
prior and integer counts in the same order for train and optional
holdout. Each channel fits separately. coverage sets central posterior
and beta-binomial predictive intervals. The holdout log probability
scores the observed count. Brier averages over individual trials.
Only training posterior means feed subsequent rounds as fixed rates.
Uncertainty in the rate is integrated for the control holdout alone.

仅用独立确认已触发的阴性、阳性对照，分别标定误报和漏报。先验形状和
训练、留出计数均按错误、正确排序。各通道独立，coverage 指定等尾区间。
合成训练各 18 次，均匀先验下误报均值 10%、漏报 20%。留出 10 次中
漏报 8 次，超出 95% 预测区间，Brier 为 0.52。此失败保留，留出不参与
拟合。仅对照留出按 beta 二项分布积分，后续各轮用固定后验均值。

### Persistent triggers and shared calibration / 持续故障与共享标定

```python
from os_physics import ensemble, examples
job = examples.load("analysis/signal_controls")
job["gate_persistence"] = {"trigger": .6}
r = ensemble.solve(**job)
print(r["signals"]["gate_enable_posterior"])
print(r["signals"]["channels"]["exposures/0"]["posterior"])
```

With aligned signal and meter rounds, set gate_persistence to a mapping
(even empty) to integrate each calibrated error probability across rounds.
Omit this input for the fixed-mean model. Start each named gate at its
enable probability. Each round thereafter retain its state with probability
given by the mapping (default zero), otherwise draw afresh. Disabled rounds
cannot register detections and do not update error counts. Combine paths
sharing the last gate and enabled error/correct counts per channel within
each physical draw. State count may grow rapidly with channels and rounds.
Gate probabilities use all training observations. Posterior and paired
reports predict the next round on the same electronics. Holdout labels
stay outside the fit. The physical draw and each channel's truth remain
fixed across observed rounds. Persistence is supplied independently.

设置 gate_persistence（可为空字典）后，将各通道误报和漏报的标定后验
跨轮积分。首轮按指定开启率抽样，此后按给定概率保留原开关状态，否则
重抽。关门不累计误报漏报。按末态及各通道有效计数合并路径，通道和轮数
增加可能导致状态数快速增长。物理样本及各通道真值跨观测轮不变，后验
和配对预测沿用同一电子系统到下一轮。留出不参与拟合。合成保持率 60%
时开启后验 36.19%、100%，下轮留出曝光报告率 68.48%，Brier 0.09932。

### Consecutive report deadlines / 连续报告期限

```python
from os_physics import ensemble, examples
job = examples.load("analysis/signal_controls")
job["gate_persistence"] = {"trigger": .6}
print(ensemble.signal_deadline(job, "exposures/0", 5, 2,
    holdout=["lost", "detected", "lost", "detected", "lost"]))
```

After training, start the run length at zero and keep the posterior gate
and calibration counts. Predict repeated reports for one fixed physical
channel. Use label="lost" for consecutive losses. first_probability
starts at future cycle one. Optional holdout scores the event by the
deadline using a separate complete sequence. The earlier single-report
holdout is scored separately. Use short horizons as count states grow.
This criterion concerns reported labels alone, independent of mechanical
phase tolerances.

从训练后下一轮开始，连续计数归零，保留门状态及标定计数的联合后验。
固定物理样本和通道，预测五轮内首次连续两次报检出的概率为 75.20%。
另给完整合成留出，交替报告未达标，Brier 0.56557。可改为连续报丢失。
首达数组从未来第一轮起，状态空间随轮数增长。仅判断电子报告，
机械同相位容差需单独核对。

### Forecast with changing physical states / 逐周期物理状态

```python
from os_physics import bench, posts, ensemble, examples
case = posts.periodic()
case["phase_check"]["limit_m"] = 1e-9
rows = bench.solve(**case)["periodic"]["rows"]
path = [r["physical_pair"] for r in rows[1:]]
job = examples.load("analysis/signal_controls")
job["gate_persistence"] = {"trigger": .6}
print(ensemble.signal_deadline(job, "exposures/0", len(path), 2,
      future_truth=[path for draw in job["samples"]]))
```

The optional limit_m checks the largest norm of the nodal displacement
change in assembly axes over corresponding samples, including rigid motion.
The four maxima are 737.09, 39.16, 4.875 and 0.606 nm. physical_pair
uses simulated gates even when readings are withheld. The first cycle
has no pair. Here only the last pair qualifies. The example assumes the
same reporting electronics for phase qualification and uses one synthetic
future path for every draw. Substitute distinct boolean paths in original
draw order. Historical conditioning retains the original fixed truth.
Future false positives and negatives accumulate separate enabled counts.
The probability of two consecutive positive reports is 7.059%, including
false reports. This is conditional on the assumed paths and calibration.

可选 limit_m 比较各同相位样本中节点位移差的最大范数，含刚体运动。
四次最大差约 737.09、39.16、4.875、0.606 纳米。首轮无配对，缺测不改变
模拟物理判据，仅末对通过。此处假设相位合格信号沿用同一报告电路，所有抽样
共用一条合成未来路径。可按原抽样顺序逐行给布尔序列。历史条件化仍用原固定
真值，未来分别累计开门时误报和漏报的计数。连续两次肯定报告概率 7.059%，
包含误报，取决于给定未来路径和校准假设。

### Independent trigger controls / 独立门控标定

```python
from os_physics import ensemble, examples
train = [[False,False]]*7 + [[False,True]]*3 + [[True,False]] + [[True,True]]*9
fit = ensemble.calibrate_gate(source="synthetic", train=train, holdout=[[False,True,True]])
job = examples.load("analysis/signal_controls")
for spec in job["signals"].values():
    if spec.get("gate", {}).get("name") == "trigger":
        spec["gate"]["enable_probability"] = fit["enable_probability"]
job["gate_persistence"] = {"trigger": fit["persistence"]}
print(fit, ensemble.signal_deadline(job, "exposures/0", 5, 2))
```

Use directly observed boolean enables at the study cadence. Each sequence
conditions on its own first state. Rows and columns of transitions are
off then on. Here on follows off with probability .3 and on with .9,
giving persistence .6 and stationary enable .75. Conditional maximum
likelihood pools the rows at zero persistence for negative association.
Require both starting states and a switch. Holdout Brier is .25 here.
Impossible transitions give null log probability and a count. No parameter
uncertainty propagation. A lost signal alone cannot establish gate state.

按研究采样间隔直接观测布尔门状态，不能把漏检直接当作关门。每段以首状态
为条件，段间不连，行列均按关、开排列。合成例从关到开为 .3，开到开为 .9，
条件极大似然给保持率 .6、稳态开启率 .75。负相关时在零保持率边界合并两行。
须两类起态和至少一次切换。留出 Brier 为 .25。不可能转移单列次数，对数概率
为空。未传播参数不确定度。

### Changing physical truth during conditioning / 历史中的逐周期真值

```python
from os_physics import ensemble, examples
job = examples.load("analysis/signal_controls")
key = "samples/1"
job.update(gate_persistence={"trigger":1.},
           history_truth=[{key:[True,False]} for _ in job["samples"]])
print(ensemble.signal_deadline(job, key, 2, 2,
      future_truth=[[True,False] for _ in job["samples"]])["by_deadline"])
```

Give one mapping per original draw, with a boolean per historical round
for each overridden channel. Omitted channels and default forecasts use
the model draw's own detection. Use gate_persistence={} for independent
gates. The synthetic second detection proves the shared gate stayed on.
The first loss and second detection increment separate beta error counts.
The probability of two future detections is (16/21)(3/21) = 10.884%.
The latter report is a false positive. Longer histories and many
simultaneously calibrated channels can multiply the number of states.

每个原始抽样可按通道指定历史各轮布尔真值，省略通道及默认预测仍用
模型自身判定。独立门用空字典。合成例保持率为一，次轮检出可知门始终开。
首轮漏报、次轮误报分别更新两套计数。未来连续检出概率约 10.884%，
其中第二次为误报。长历史、多路同时标定可能导致状态数快速增长。

### Propagate gate uncertainty / 传播门控不确定度

```python
from os_physics import ensemble, examples
job = examples.load("analysis/signal_controls")
job["signal_rounds"][0] = {}
job["history_truth"] = [{"samples/1":[True,True]} for _ in job["samples"]]
r = ensemble.gate_deadline(job, "samples/1", 1, 1, source="synthetic",
    train=[[False,True,False]], holdout=["lost"],
    candidates=[dict(probability=.5, enable_probability=p, persistence=0.)
                for p in (.25,.75)], future_truth=[[True] for _ in job["samples"]])
print(r["by_deadline"], r["between_gate_std"])
```

Supply independent direct control sequences as in calibrate_gate and
a discrete prior with interior enable probabilities and persistence below one.
Every candidate applies to all channels on this gate, rerunning the job.
Its posterior uses transitions conditional on initial states plus the joint
meter and report likelihood. log_joint_kernel omits common Gaussian constants.
Holdout only scores the mixture. between_gate_std measures variation of
conditional success probabilities across gate hypotheses.

合成两种开门率的独立控制转移似然相同。历史检出使高开门率的后验权重为
75%，灵敏度均值更新到 17/21，下一次检出概率 50.595%。同一门控的各通道
共用参数，每候选重跑完整任务，按控制转移和历史仪表与报告联合似然加权。
留出只用于评分。标准差只反映候选间概率差异，未覆盖离散先验之外的模型。

### Predict two designs from the same history / 同一观测比较两种设计

```python
from copy import deepcopy
from os_physics import ensemble, examples
job = examples.load("analysis/signal_controls")
other = deepcopy(job["model"])
other["spot"]["power_W"] = [.002,.004,.002]
job["comparison"] = dict(model=other)
key = "samples/1"
r = ensemble.paired_gate_deadline(job, key, 2,
    history_paths={key:["samples/0",key]}, future_paths=["samples/2",key],
    holdouts={"alternative":["lost","detected"]}, source="synthetic",
    train=[[False,True,False]],
    candidates=[dict(probability=.5, enable_probability=p, persistence=.5)
                for p in (.25,.75)])
print(r["future_truth"], r["alternative_truth"])
print(r["baseline"]["by_deadline"], r["alternative"]["by_deadline"])
```

Map each changing historical channel to one model result path per round.
Unlisted channels use their usual detection. List future result paths for
the forecast channel in observation order, common to both models. Keep
the same signal value schema, calibration and cadence. The alternative
shares the baseline meter, gate and label posterior, even when its own
physical history differs. This compares marginal probabilities, without
estimating the probability of a paired win. Holdouts only score forecasts.
The calculation repeats baseline solves for each gate and forecast.
Use modest ensembles. Model paths can be repeated for a repeated sequence.

用逐轮结果路径替代逐抽样手填真值。未列通道保持原判定，未来路径两设计共用，
采样间隔、标定和值格式保持一致。只用基准观测更新仪表、门控与报告后验。
合成例依次选取同一轨迹的采样位置，替代方案光功率加倍。留出仅评分，
输出为两种边际概率之差，不能解释成配对胜率。每候选每预测重复基准求解，
适合小规模对照。

The synthetic two-report probabilities are 32.783% and 38.645%.
合成连续两次检出概率分别为 32.783% 和 38.645%，包含误报。

Gate forecasts reuse physical readings within one call. For the paired
example, three draws and two designs need six model evaluations regardless
of the number of gate candidates. Calibration, observation likelihood and
first-run probabilities are recomputed. Only selected physical rows are
retained for reuse. A subsequent call starts fresh.

同次配对预测按设计和抽样序号复用物理读数，三组抽样、两个设计共求解六次。
门控候选数增加时仍逐一重算标定、观测似然和连续检出概率。缓存仅保留所取
物理读数及关联的事件与协方差，调用结束即释放，修改模型后重新求解。

# Flat plate cooler / 平板换热器

```sh
os-physics --analysis exchanger studies/exchanger.json --fields continuous_no_axial_W,mixing_error_W,axial_change_W,exchanged_W,imbalance_W
```

Use `os_physics.exchanger.solve(**study)`. Supply dimensions in m,
wall conductivity W/(m K), film coefficients W/(m² K), positive hot and
cold stream capacity rates (mass flow × specific heat) in W/K, inlet
temperatures in K and the source of these assumptions. Set arrangement
to parallel or counter and cells to a positive integer. The model field
is a standalone thermal case. Nodes are hot fluid, cold fluid and wall
midplane blocks, each in physical order from hot inlet to hot outlet.
A counterflow cold stream visits its block in reverse order.

Assume steady 1D streams, uniform films, constant properties, insulated
ends and no external loss. Each mixed cell connects to its wall midplane
through a film and half the wall in series. With axial_conduction,
adjacent midplanes also conduct through the wall cross section. This
is a thin-wall approximation with one through-thickness wall unknown.
No pressure drop, bypass, phase change or flow correlations.

For area A, film coefficients h and wall thickness d, conductance
UA = A / (1/h_hot + d/k + 1/h_cold). The independent continuous
control omits axial conduction. Integrating the two stream energy
equations with heat transfer per unit length UA (T_hot − T_cold)/L
gives the following effectiveness for x = UA/C_min and r = C_min/C_max.

* Parallel flow gives (1 − exp(−x(1+r))) / (1+r).
* Counterflow gives (1 − z)/(1 − r z) with z = exp(−x(1−r)).
  Equal rates give x/(1+x).

Multiply by C_min times inlet difference to obtain continuous_no_axial_W.
Subtract this from the mixed network without axial conduction to get
mixing_error_W. The change from enabling axial conduction on that
same grid is axial_change_W. The sum gives exchanged_W. imbalance_W
is heat released by the hot stream less heat absorbed by the cold one.

|Flow 流向|Cells 格数|Continuous control W|Mixing error W|Axial change W|Exchanged W|
|---|---:|---:|---:|---:|---:|
|Parallel 顺流|16|18.9923|−0.2843|−0.0450|18.6629|
|Parallel 顺流|64|18.9923|−0.0705|−0.0495|18.8723|
|Counter 逆流|16|23.2049|−0.7528|−1.0852|21.3669|
|Counter 逆流|64|23.2049|−0.1924|−1.1668|21.8457|

输入长度、宽度、壁厚（m），导热率、两侧膜换热系数、两股流体的质量流量
乘比热（W/K）、入口温度（K）和来源。按热侧入口至出口方向排列热流体、
冷流体和壁中面三组节点，逆流时冷侧按反序访问。model 可交给 thermal
独立复算。每格完全混合，液膜与半壁热阻串联，axial_conduction 可启用
相邻壁中面的轴向导热。稳态薄壁，两端绝热，恒物性，无压降、旁流或相变。
上式由连续能量方程积分得到无轴向导热参照。混合误差为同样关闭轴向导热时
离散减连续，轴向变化为同网格开启减关闭。例如逆流 16 格两项均为负，
加密到 64 格混合偏差减小，但壁轴向影响增大。上表只改变算例流向与格数。
无轴向参照不能证明开轴向时已收敛。合成未实测。

## Continuous axial conduction / 连续轴向导热

```sh
os-physics --analysis exchanger studies/exchanger.json --fields axial_reference/status,axial_reference/exchanged_W,axial_reference/discrete_error_W,axial_reference/max_abs_wall_error_K
```

With axial conduction enabled, set axial_reference_tolerance to request
an independent SciPy collocation solution. Use axial coordinate x/L,
temperatures relative to the cold inlet divided by the inlet difference,
and axial heat flux Q divided by C_min times that difference. Let H
and C be the total hot and cold conductances to the wall midplane,
K = k × width × thickness / length, and s = +1 for parallel, −1 for counter.
With h, c, w the normalized hot, cold and wall temperatures,

    h′ = −H(h−w)/C_hot
    c′ = s C(w−c)/C_cold
    w′ = −Q C_min/K
    Q′ = [H(h−w)−C(w−c)]/C_min

Fix h(0)=1 and c=0 at the cold inlet. Set Q=0 at both ends.
The collocation mesh starts at nine points independently of the
network. reference_max_nodes defaults to 1000. Check axial_reference.status
before using its output. An unresolved solve returns diagnostics only.
The residual tolerance controls the normalized ODE defect. Check
output sensitivity separately.

For the supplied counterflow example, tolerances 1e−5, 1e−7, 1e−9
with a 3000-node allowance take 49, 214 and 988 nodes. The continuous
duty changes from 22.01147223 to 22.01147225 W. This indicates a
−1.193429 W axial effect in the continuous model. With axial conduction
enabled, the discrete minus continuous errors for 16 and 64 cells are
−0.644550 and −0.165756 W. Maximum wall midplane errors at cell centers
are 0.28635 and 0.07545 K. Both discretizations share the same
thin-wall and mixed-film assumptions.

启用轴向导热后指定 axial_reference_tolerance 可独立求连续边值解。上式按
长度、入口温差及小热容流率乘入口温差归一化，两端轴向热流为零。初始
九点网格不依赖热网，默认最多 1000 点。先查求解状态，未收敛只报诊断。
容差控制方程残差，另查工程量变化。逆流例连续换热量约 22.01147225 W，
较无轴向情形减少 1.193429 W。含轴向时，16 与 64 格离散偏差分别为
−0.644550、−0.165756 W，壁中面格心最大温差分别为 0.28635、0.07545 K。
两种解使用相同的薄壁和换热膜假设，无实验校准。

## Wall strip bending / 壁条热弯曲

```sh
os-physics --analysis exchanger studies/wall_strip.json --fields strip/solution/displacement_m_rad/16,strip/solution/reaction_N_Nm/0,strip/solution/spring_N_Nm/16
```

For a slender free-sided strip, supply wall_strip with Young's modulus
E_Pa, density rho_kg_m3, expansion coefficient alpha_per_K, stress-free
reference_K, source and [frame anchors](frame.md). The strip spans the
full plate width. Positive x follows hot flow, +y points toward the
hot face, positive rotations are counterclockwise. Use one beam per
thermal cell. strip.model is a standalone frame case. Temperature varies
linearly in each half of the wall and is constant along each beam.

Let g_h and g_c be the hot and cold half-wall gradients, each equal
to the link power toward −y divided by cell face area and conductivity.
The mean temperature exceeds the midplane value by the signed amount
b = thickness × (g_h−g_c)/8. The equivalent linear gradient is
(g_h+g_c)/2. These preserve the zeroth and first moments of thermal
strain. The frame returns stresses from the linear projection.
strip.corrected_sections restores the remaining stress at cold face,
midplane and hot face, in that order, by adding E α b × (−1,+1,−1).
Use its element-local x_m for cut positions.

In the synthetic spring-supported design, tip displacements are
+32.200 and −159.620 µm and tip rotation is −1.11118 mrad.
The clamp carries +3.2200 N, −0.07981 N and −0.02394 N m.
With only the inlet clamp, integrated heat balance gives the check
tip angle = −α exchanged_W / (width × conductivity). This is a one-way
linear beam model. Excludes pressure prediction, plate action, local stress
concentrations, buckling and deformation-induced flow changes.

细长自由侧边壁条可用 wall_strip 给出材料、无应力温度、来源与平面梁锚点。
+x 沿热流体方向，+y 指向热面，逆时针为正。每个温度格对应一根梁，格内沿
长度恒温，厚度方向两段线性。按热应变零阶与一阶矩匹配平均温度和等效梯度。
因壁内轴向导热，热侧与冷侧梯度可不同。梁原始结果采用线性投影，修正后
corrected_sections 在冷面、中面、热面依次补回自平衡应力，x_m 为单元局部
位置。算例末端位移 +32.200、−159.620 µm，转角 −1.11118 mrad。合成单向
计算，未预测流体压力，忽略板效应、局部集中、失稳和变形对流动的反馈。

### Continuous tip check / 端部连续参照

```sh
os-physics --analysis exchanger studies/wall_strip.json --fields axial_reference/status,axial_reference/tip
```

When both options are enabled, a converged thermal reference supports
a fully clamped inlet with arbitrary end springs, forces and fixed axes.
Other root conditions or interior anchors give an unsupported tip
status. Free tip extension uses the integrated wall midplane temperature.
The mean-temperature correction integrates to zero because both wall
ends are insulated. Free angle uses the heat balance above. For vertical
deflection use the same angle formula with each half-wall power weighted
by remaining span, then averaged over both sides. Integrating the fluid
equations by parts gives these moments from the mean stream temperatures.
Apply the exact uniform cantilever tip flexibility to this free motion
and solve equilibrium with the end restraints. Report tip force and
moment separately for fixed constraints and springs. Errors are the
frame results minus this continuous model.

For studies/wall_strip.json the reference displacement is
(+32.2347, −165.3266) µm and rotation −1139.521 µrad.
At 16 cells, vertical error is +5.7061 µm and angle error +28.346 µrad.
At 64 cells the errors are +1.4584 µm and +7.246 µrad.
At 16 cells changing only the vertical spring from 0 to 5000 N/m
reduces the angle error from +53.372 to +5.296 µrad in this example.

同时启用壁条与连续热参照时，支持入口全固支、末端任意弹簧、力与零位移
约束。中间锚点或非固支根部会标记端部参照不适用。绝热端使截面均温修正
沿长度积分为零。转角由总换热量给出，挠度另乘各段到端点的力臂，利用流体
方程分部积分，再由悬臂柔度矩阵求末端约束力。误差为离散减连续。16→64 格
的转角偏差由 +28.346 降至 +7.246 µrad。此例增大末端竖向弹簧刚度会减小
转角偏差，不代表真实支承必然改善。

## Thermal startup / 启动热响应

```sh
python benchmarks/strip_startup.py
python benchmarks/strip_startup.py --initial 310
python benchmarks/strip_startup.py --emit 2 --initial 310 | os-physics --analysis exchanger - --fields startup/peak_abs_rotation_index,startup/strip_history/3
```

Set startup with source, increasing times_s from zero, initial_K (one
value or all thermal nodes in model order) and three positive **total**
capacities hot_J_K, cold_J_K and wall_J_K. Divide each inventory evenly
among its cells. Both inlets and capacity rates stay fixed. Propagate by
sparse_exponential or choose backward_euler. The reported steady result
is unchanged. startup.model can be replayed separately.

wall_intervals compares the time integrals of hot-to-wall and wall-to-cold
power with wall storage. When wall_strip is present, recompute deflections,
reactions and corrected stress extrema from instantaneous half-wall
powers at each sample. During warm-up the two face powers generally
differ. For an unrestrained tip use their spatially integrated **average**
in the angle formula. By default wall storage is lumped at the midplane. Face
temperatures follow algebraically. Ignore through-thickness diffusion
delay, inertia and support dynamics. Check these approximations for fast
changes. peak_abs_rotation_index selects the first sampled maximum in the
given window, with no guarantee that sampling caught a continuous peak.

For the 16-cell synthetic strip at 295 K initially, the largest sampled
angle magnitude through 60 s at 1 s spacing is 1.10376 mrad at 60 s,
below the steady 1.11118 mrad. With only initial temperature raised to
310 K, the sampled rotation reaches −1.22035 mrad at 6 s. A 10 s grid
instead reports −1.20910 mrad at 10 s.

启动输入包括来源、从零起递增的时间、统一初温或逐热节点初温，以及热侧、
冷侧、壁体各自的总热容 J/K，按格数均分。入口温度和热容流率固定，稳态
结果仍保留。wall_intervals 核对热侧供热、冷侧取热与壁储热。若启用壁条，
逐样点按瞬时半壁热通量恢复位移、反力与修正应力极值。启动时两面功率通常
不同，自由端角度公式需取其平均。默认热容集中在中面，忽略厚度扩散时延及机械
惯性。295 K 初温下 60 秒内采样转角幅值低于稳态，310 K 初温则在 6 秒采到
−1.22035 mrad，超过稳态幅值。采样峰值不是连续最大值，合成未实测。

### Wall thickness diffusion / 壁厚方向扩散

```sh
python benchmarks/strip_startup.py --emit 2 --initial 310 --layers 4 | os-physics --analysis exchanger - --fields startup/strip_history/3
```

Set startup.wall_layers (positive integer, default 1) to split the wall
into equal finite volumes through its thickness. The startup model lists
hot and cold stream blocks first, then wall blocks from cold to hot,
each in +x order. Supply initial_K in this order or as one scalar.
Divide both total wall capacity and axial conductance among layers.
Each film is in series with one half-layer. Face temperatures come
from instantaneous film powers. Project the piecewise linear profile
through faces and centers by exact integration of the first two strain
moments. Stress extrema include all layer centers and both faces.
The separate steady calculation and continuous control keep their
single-midplane assumption. Axial conduction can therefore change
the long-time difference between startup and steady solutions.

For the 310 K start above, replace startup.times_s by
[0,0.02,0.1,0.5,1,4,5,6,7,8,10] and compare sampled rotations (µrad).

|Layers 层数|20 ms|100 ms|1 s|6 s|
|---:|---:|---:|---:|---:|
|1|−20.360|−99.549|−705.390|−1220.347|
|2|−7.069|−42.431|−592.495|−1221.412|
|4|−2.590|−25.182|−579.963|−1221.780|
|8|−1.356|−20.827|−577.887|−1221.871|

startup.wall_layers 将均质壁沿厚度等分。初温数组先两股流体，后按冷到热
排列各壁层，每块均沿 +x 排列。壁热容和轴向热导按层数均分，膜热阻串联
半层热阻。通过表面和层心分段线性插值，精确积分温度零阶和一阶矩，应力
极值包含各层心。稳态与连续参照仍为单中面近似，有轴向导热时长时极限可
不同。上表可见六秒时过冲判断保持，但 20 ms 的早期读数对壁厚分层敏感，
八层也未证明收敛。合成且准静态，快速机械响应需另核。

### Coupled slab decay / 流固联合衰减模态

```sh
python benchmarks/wall_mode.py
python benchmarks/wall_mode.py --emit 8 | os-physics --analysis exchanger - --fields startup/strip_history/1/tip_m_rad
```

This separate control has one mixed volume per side, equal heat capacities
C and capacity rates R on both sides, equal film conductances H, no axial
conduction and a free beam tip. Start from the analytic steady circuit
with two flow resistances 1/R, two films 1/H and two half-wall resistances
1/G where G = 2 k A/d. Add an antisymmetric wall temperature perturbation
sin(λ x) exp(−λ²t/τ) K with x = 2y/d and τ = wall heat capacity / (2G).
The hot chamber follows the same decay with amplitude b and the cold
one has amplitude −b. The film and fluid energy equations give

    b = sin λ + (G/H) λ cos λ
    (R − C λ²/τ) b + G λ cos λ = 0.

The root between π/2 and π is 1.75325005, with decay time 0.203326 s.
Integrating x sin(λ x) gives the initial equivalent gradient perturbation
6 (sin λ / λ² − cos λ / λ) / d in K/m. Multiply the total gradient by
−α L for free rotation. Compare point samples at layer centers and
both fluid temperatures over 0, 20, 100 and 500 ms.

|Layers 层数|Max absolute K error|20 ms angle error µrad|500 ms angle error µrad|
|---:|---:|---:|---:|
|4|0.018520|+209.624|−40.090|
|8|0.004845|+53.044|−10.067|
|16|0.001217|+13.304|−2.519|
|32|0.000304|+3.329|−0.630|

独立控制采用两侧各一个等热容、等热容流率的混合腔和相同膜热导，关闭轴向
导热，梁末端自由。在稳态热阻解上叠加反对称正弦壁温和两侧反号的腔温扰动。
上式由膜热通量与流体热平衡给出联合衰减率。按解析一阶温度矩求自由端转角。
表中为层心和两腔采样温度最大绝对误差及两个时刻的有符号转角偏差。初始
温度按层心给出，即使初始点温度吻合，分段重构的转角也有误差。该例用于
隔离厚度离散误差，不构成前述多格工况误差界或实测证据。

### Structural inertia / 结构惯性

```sh
python benchmarks/strip_inertia.py
python benchmarks/strip_inertia.py --emit 8 | os-physics --analysis exchanger - --fields startup/inertia/tip_m_rad/8,startup/inertia/frequencies_Hz/0
```

With wall_strip, set startup.inertia to an object giving source and
nonnegative Rayleigh mass_per_s and stiffness_s (including springs
in the stiffness matrix). Start in the first thermal equilibrium
displacement with zero velocity. Interpolate the full static thermal
load linearly between samples, retaining every free beam mode.
For each modal displacement q and instantaneous static equilibrium s,
let e = q − s. Advance [ωe, v, s′] by a matrix exponential with
e′ = v − s′ and v′ = −ω² e − (a + b ω²) v. Reset the target slope
on each interval. Modal velocity v is continuous through slope changes.

startup.inertia reports tip motion, velocity and dynamic minus static
displacement. The existing strip_history reactions and stress extrema
remain quasi-static. Check sampling for both thermal load interpolation
and peaks. This retains the Euler–Bernoulli, small-motion and one-way
assumptions. This example omits added mass and time-dependent pressure forcing.

For eight axial cells, four thickness layers and the synthetic 310 K
start, the first frequency is 35.716 Hz. At 80 ms, 64 intervals give
−18.456 µrad dynamically versus −18.145 µrad quasi-statically.
The largest sampled absolute difference rises from 0.409 to 0.478 µrad
as intervals increase from 8 to 64. No spatial convergence claim.

启用壁条后，startup.inertia 提供阻尼来源、质量与刚度比例系数。初始结构
处于初温下的静力平衡，速度为零。逐段线性插值完整等效热载，保留全部自由
模态，矩阵指数推进相对瞬时平衡的偏移和实际速度。输出端点动态位移、速度
与动静差。strip_history 中的应力和反力仍为准静态。上例 80 ms 时动态与
准静态转角分别 −18.456、−18.145 µrad。时间加密需兼顾载荷插值与峰值采样，
空间误差待查。此例为合成单向模型，不含流体附加质量或时变压力激励。

### Dynamic reactions and mechanical work / 动态反力与机械功

```sh
python benchmarks/strip_inertia.py --emit 8 | os-physics --analysis exchanger - --fields startup/inertia/supports/0/reaction_N_Nm/8,startup/inertia/energy
```

startup.inertia.supports groups anchors by node. Each time row gives
fixed reaction (free entries are residuals) and spring action separately
in +x, +y, +z rotation order. The dynamic correction to static reaction
is M(ü+a u̇) + K(u−u_static+b u̇), including constrained rows of the
consistent mass. Ground spring action includes its stiffness damping.
At 80 ms with eight intervals the root carries 7.16920 N, −1.52845 mN
and −0.455686 mN m.

energy is a mechanical **equivalent load** balance. elastic_J is
uᵀKu/2 including springs, kinetic_J is velocity energy, both per sample.
For each interval work_J integrates the effective thermal and mechanical
nodal loads against motion. damping_J integrates Rayleigh dissipation.
For unit modal mass, k = ω², c = a + b k, p = k s with linear target s.
The integrals follow from

    ∫q dt = ∫s dt − (Δv + c Δq)/k
    ∫p dq = Δ(p q) − k s′ ∫q dt
    ∫c v² dt = s′ (Δv + c Δq) − Δ[(v²+k(q−s)²)/2].

Roundoff can dominate small changes beside a large preload. The balance
is algebraically related to the modal solution. A critical-damping ramp
test separately integrates analytical velocity and power. Do not add
this ledger to thermal energy. It excludes the temperature-dependent
stress-free energy offset. Damping is not returned to the thermal model.

按锚点所在节点输出固定反力和地基弹簧作用，含一致质量的固定行与刚度阻尼。
自由分量为残差。energy 仅核对等效机械载荷。弹性势能含地基弹簧，和动能
按时刻给出。功、阻尼耗散与残差按区间给出。上式从模态方程积分得到，
另以临界阻尼斜坡解析速度独立核查。大预载下微小能量差可能受舍入影响。
未包括温变无应力能量偏置，耗散未回传热网，不能与热账直接相加。

### Dynamic strip stresses / 动态壁条应力

```sh
python benchmarks/strip_inertia.py --emit 64 | os-physics --analysis exchanger - --fields startup/inertia/fibres/minimum,startup/inertia/fibres/maximum
```

At each thermal sample, evaluate the dynamic minus static axial strain
and the curvature of the cubic transverse displacement correction.
Add E(Δu′ − y Δv″) to the static stress including the non-linear
temperature-profile correction. Rayleigh damping forces do not enter
this elastic constitutive relation. Without pressure the stress is linear along each
member at fixed y and piecewise linear through the thickness at each
end. Check both ends at every slope break and face, retaining the two
different element values possible at shared nodes.

fibres gives tensile-positive extrema per sample and their overall
locations. cell and end are zero based, x_m and y_m are global strip
coordinates in metres. The synthetic 80 ms example remains compressive.
The minimum is −450.210 kPa at the hot root face at 80 ms versus
−450.854 kPa quasi-statically. The maximum is −42.961 kPa. Peak values
are limited to the sampled times and the beam approximation. No local
clamp stress concentration or fluid pressure stress is included in this example.

在静态修正纤维应力基础上，按动静位移差求轴向应变和三次挠度曲率修正。
瑞利阻尼力不计入弹性应力。逐单元两端检查两表面与各层心，共享节点保留
两侧单元差异。fibres 输出按时刻的拉正应力极值及总体极值位置，cell 与 end
从零编号，坐标为壁条全局米制。示例 80 ms 内均为压应力，热侧根部最小值
−450.210 kPa，准静态 −450.854 kPa。只覆盖采样时刻，未计夹持应力集中和
流体压力。

### Differential pressure / 壁面压差

```sh
python -c 'import json; c=json.load(open("studies/wall_strip.json")); c["wall_strip"]["pressure_difference_Pa"]=100; print(json.dumps(c))' | os-physics --analysis exchanger - --fields axial_reference/tip/displacement_m_rad,strip/solution/displacement_m_rad/16
```

Optional pressure_difference_Pa is the signed hot minus cold pressure
in Pa. This known uniform load stays on during startup. Positive pressure
acts along −y. The generated frame represents the constant line load
q = −width × pressure difference by an equivalent transverse acceleration
q/(ρ A) in gravity_m_s2. Its metadata records the pressure and load.
Keep these consistent if changing the section or mass in exported cases.
This is a small-displacement dead load. There is no fluid pressure
prediction or follower force.

Add qL⁴/(8EI) and qL³/(6EI) to the free vertical displacement and angle
before applying support flexibility. For dynamic stresses the constant
pressure contribution is quadratic along each cell. With normalized
position s add q y L_cell² s(1−s)/(2I) to endpoint interpolation.
Check its stationary point including the dynamic linear term. Interior
extrema report null end and the global x_m.

The synthetic 100 Pa case shifts the continuous tip rotation from
−1.139521 to −1.638783 mrad. The 16-cell result is −1.610437 mrad.
A separate simply supported one-cell test with zero expansion recovers
the maximum at midspan from the quadratic pressure moment.

pressure_difference_Pa 给定热侧减冷侧的均匀压差，正值沿 −y，启动时保持。
导出的梁以等效横向加速度表示恒定线载，实际压差和线载记录在元数据中。
修改截面或密度时须保持一致。小变形恒载，不预测压力或随动效应。连续参照
先叠加自由悬臂压差挠度和转角，再施加支承。动态应力计及二次弯矩和线性
动应力修正，内点极值的 end 为空。合成 100 Pa 使连续末端转角由 −1.139521
变为 −1.638783 mrad，未实测。

### Transverse added mass / 横向附加质量

```sh
python benchmarks/strip_inertia.py --added .2844
python benchmarks/strip_inertia.py --added .2844 --emit 8 | os-physics --analysis exchanger - --fields startup/inertia/added_mass/total_kg,startup/inertia/frequencies_Hz/0
```

Optional startup.inertia.transverse_kg_m is a prescribed nonnegative
line mass, uniform or one value per axial cell in +x order. State the
basis for this estimate in the inertia source. Four-point Gauss integration
of transverse cubic shape products retains translation and slope
coupling, including constrained rows for dynamic reactions. The mass
coefficient in Rayleigh damping multiplies this combined mass matrix.
added_mass.kinetic_J is already included in energy.kinetic_J.
The added mass does not alter static loads, axial inertia, coolant flow
or thermal storage. No fluid interaction between different strips or
frequency-dependent hydrodynamic model is inferred.

The synthetic value 0.2844 kg/m equals the strip line mass. It adds
0.08532 kg and divides the first bending frequency by √2 from 35.716
to 25.255 Hz. At 64 intervals over 80 ms the sampled peak absolute
dynamic correction increases from 0.478 to 0.690 µrad.

可给统一或沿 +x 逐格指定的非负横向附加线质量，来源写入惯性参数说明。
按三次挠度形函数积分，保留平移和转角耦合与约束行。质量比例阻尼使用合并
质量，附加动能已包含在总动能中。该参数不改变静载、轴向惯性、流量和热容，
不预测频率相关的流体作用。合成例附加线质量等于壁条线质量，首阶弯曲频率
由 35.716 降到 25.255 Hz，64 区间动静转角差峰值由 0.478 增至 0.690 µrad。

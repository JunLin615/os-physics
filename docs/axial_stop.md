# Uniform axial stop / 均匀轴向限位

After installation, copy [the example](../examples/axial_stop.json),
edit the dimensions and rerun. The Python entry is
`os_physics.solve(case)`. Give a source description and SI inputs as
in the example. Times start at zero and increase. They are output
requests, independent of internal adaptive steps. Use BDF or Radau
and set rtol (default 1e−8). Change cells separately.

```sh
os-physics examples/axial_stop.json --fields touch_s,history/1/gap_m,history/4/compression_N,history/4/residual_J
```

A uniform rod starts unstressed at initial_K. The fixed end x=0 and
sides are insulated. The end x=L faces a warmer constant bath across a
nonnegative gap. Assume axial motion only, uniform cross sections, small
strain, constant properties and instantaneous mechanical equilibrium.
Allow free lateral contraction. No lateral contact variations, inertia,
friction, unloading or cooling. Zero gap means initial touch. A null
touch_s means no touch detected through the last request. With zero
background conductance, initial pressure and heat input both stay zero.

For compression p and axial expansion coefficient α, strain is
α(T−T₀)−p/E. Travel is the axial integral. Above the mean rise
gap/(αL), pressure increases at S = αL/(1/stiffness + L/E) Pa/K.
The bath conductance per area is background + slope × p. The inward
flux uses the half-cell resistance in series. Integrate cell temperatures
from time zero, restart at first touch, and include reversible heating
αT dp/dt. See [the derivation and independent integral](reproduce.md#after-first-touch--首触之后).
Nonpositive effective capacity during heating and flow reversal stop
the calculation.

Temperatures are cell-centred in K. Displacements at edges are in m,
positive toward the stop. Face temperature is reconstructed. Report
positive compression and inward heat. Energy since zero should satisfy
sensible_J = inward_J + reversible_inward_J. The residual uses the
analytical pressure integral. Closure alone cannot establish accuracy.

| Cells / 格数 | First touch / 首触 s | Force / 6 秒末力 N |
|---:|---:|---:|
| 32 | 3.816904 | 186.64984 |
| 64 | 3.813682 | 186.96843 |
| 128 | 3.812877 | 187.04800 |
| 256 | 3.812675 | 187.06788 |

The [detached series](reproduce.md#is-the-contact-physical--连续体是否接触)
gives 3.812608 s. At 2.5 s the 64-cell gap error is 0.417 nm, above
the example 0.2 nm target. 128 cells meet it. The transformed flux
calculation gives 187.07450 N at 2048 steps. The separate post-touch
cell benchmark starts from analytical onset, whereas this solver carries
its own spatial error across touch. No general error bound is implied.

安装后修改示例，按上方命令运行。参数用国际单位，说明材料与接触律来源。
输出时刻从零递增，求解器自行选步。取恒物性、等截面、小应变和准静态
轴向运动，允许自由横向收缩。固定端和侧面绝热，另一端经非负间隙面对
恒定较暖热浴。压力使换热系数线性增加，端面另计半格热阻。不含横向
接触变化、摩擦、惯性、卸载和降温。间隙为零表示初始接触，首触时间
为空表示末时刻前未检出。背景热导为零则始终无热流与压力。

从零时刻起算，首触时切换方程，计入可逆热。温度在格心，位移在格边，
朝限位为正，端面温度由热流重建。压缩与向内热量为正。热账核对显热
等于入热加可逆项。解析首触约 3.812608 秒，64 格在 2.5 秒间隙偏差
0.417 纳米，未达示例 0.2 纳米目标，128 格达到。独立热流积分 2048 步
给出 6 秒末力约 187.07450 牛。只从首触起算的分格对照用解析首触，
本模型从冷态保留离散误差。均为合成结果，无通用误差上界。

## Does the grid shift first touch? / 网格会推迟首触吗？

```sh
os-physics examples/axial_stop.json --fields touch_s,detached
```

Set optional reference_modes to a positive integer for the detached
continuum check. Use the same initial and bath temperatures, clearance,
axial expansion and thermal data as the cell calculation. The result
continues the constant bath beyond the last output if necessary.
For zero gap the result reports initial touch. For positive clearance,
zero background or insufficient free expansion at equilibrium gives
no finite touch. The cell history remains unchanged.

Let Bi = hL/k, Fo = kt/(CL²), f = gap/(αL(Tbath−Tinitial)). Use the
[cosine deficit series](reproduce.md#is-the-contact-physical--连续体是否接触)
with roots of μ tan μ = Bi. The omitted positive weight equals one
minus the retained sum. For N terms multiply that weight by zero and
by exp(−N²π² Fo) to bracket the missing deficit. Invert each monotone
curve. The initial flux bound Fo ≥ f/Bi also applies at touch.
The interval covers series truncation only. Roots, weights and
subtraction use floating arithmetic. Numerically coincident endpoints
do not imply exact time. Three terms here give 3.812598–3.812666 s.
With eight, the 64-cell prediction is about 1.074 ms late.
computed_minus_reference_s appears only for a detected finite crossing.

可选 reference_modes 为正整数，用同一几何、热学及间隙参数检查连续体
首触，不修改分格结果。参考解假定恒浴可延续到末输出之后。零间隙为
初始接触；正间隙下若背景热导为零或平衡自由伸长不足，则无有限首触。
余弦级数余权等于一减已保留权重和。按上式限制遗漏温差，分别反解单调
曲线，另按初始最大入热限制最早时刻。三项为 3.812598–3.812666 秒，
八项显示 64 格约晚 1.074 毫秒。只计截断，不含浮点或求根误差。

## Infer travel from sparse thermometers / 从稀疏测温推断伸长

```sh
os-physics examples/axial_profile.json
```

Use [axial_profile](../examples/axial_profile.json) for simultaneous
temperature intervals including both ends. Assume a continuous,
nondecreasing, convex temperature along x and uniform expansion
coefficient. For example, a detached uniform rod with insulated left
end and a warmer step bath at right heats monotonically in time.
The diffusion equation then gives nonnegative spatial curvature.
Recheck this assumption with internal sources, changing baths or
mechanical feedback. A compatible result means a profile exists.
It cannot verify the assumption from sparse data.

Propagate upper readings left and lower readings right by monotonicity.
The greatest convex minorant of the upper values is the largest
admissible temperature profile if it clears the lower readings.
Otherwise compatible is false and conflict_index identifies a violated
propagated constraint. Integrate the hull by trapezoids. For each
candidate subinterval, the temperature at its midpoint bounds its
average from below by convexity. Use the last reading at or before
that midpoint. Maximize the resulting lower bound over partitions
at sensor positions. The lower bound need not be attainable. The
calculation uses rational operations on supplied binary numbers and
rounds output intervals outward.

Free travel is α times the integral above initial temperature. A
positive free overlap is a comparison with the gap, without spring or
thermal feedback. The actual force requires a contact model.
Equality stays unresolved. In the example the upper mean is 304.8 K
and free travel at most 1.92 µm. Removing the midpoint leaves the
2 µm comparison unresolved.

同时刻温度区间须含两端。假设轴向温度连续、非减且凸，膨胀系数均匀。
例如左绝热右恒温热浴的均匀杆，开离时温度随时间非减，由扩散方程
得空间曲率非负。内热源、换浴或力热反馈下需重新判断。相容只说明
存在满足假设的温场。上界向左、下界向右传播，取上界的最大凸下包络，
若低于下限则报告冲突。对包络梯形积分得上限。子区间均温不低于中点
温度，取中点或其左侧最后一支表的下限，在测点划分中最大化总下限。
下限未必可达。以输入浮点值为有理数计算，输出区间向外舍入。
自由伸长比较不计接触反馈，恰好相等时未决。示例上限为 1.92 微米，
去掉中点后无法确定是否小于 2 微米。

### From voltage windows to travel / 从电压窗口到伸长

```sh
python -Werror -m benchmarks.axial_windows --emit | os-physics - --fields free_travel_m,clearance_comparison
python -Werror -m benchmarks.axial_windows --width 1 --divisions 3
```

Generate synthetic [Type T windows](fin_holdout.md#voltage-averaging--电压平均)
on either side of 2.5 s. Each contains eight linear temperature segments
from the 12-mode detached rod, a triangular aperture, moving terminals
and fixed 25 °C compensation. The assumed indication interval is ±5 mK
and the terminal range in each window is padded by 50 mK at both ends.

For nondecreasing heating and nonnegative normalized voltage weights,
the earlier mean wire voltage cannot exceed the target hot EMF minus
the smallest earlier terminal EMF. The later mean cannot fall below
the target hot EMF minus the largest later terminal EMF. Invert the
two extreme combinations. The reconstruction uses only window order
and intervals, without the synthetic weighting shape. It requires
actual acquisition support wholly before or after the target.
Unknown lag and timing could violate this condition.

At 100 ms per side, end probes alone give an upper travel of
3.0373 µm. Adding the midpoint reduces it to 1.9125 µm. At 1 s,
three uniformly spaced probes give 2.1517 µm and leave the comparison
open. Four give 1.9695 µm. The synthetic reference is 1.5122 µm.
No general error bound on the generated samples or voltage inversion
is included.

在 2.5 秒前后各取三角窗，合成温度由 12 模态开离杆按每窗八段线性
重建。端子随时间变化，补偿固定 25 °C。示值假设 ±5 毫开尔文，
端子范围两端另加 50 毫开尔文。若温度随时间非减，电压加权非负且
归一，则早窗电压下限加最小端子电势给出目标热端电势下限；晚窗相反。
重建只用时序和区间，未知时延若让窗口跨过目标则不适用。每侧 100 ms
时仅两端表的伸长上限 3.0373 微米，加中表后为 1.9125 微米。每侧
1 秒时三表未决，四表上限为 1.9695 微米。未认证合成读数或反解误差。

### Unknown lag and clock offset / 未知滞后与时偏

```sh
os-physics examples/axial_windows.json --fields minimum_response,free_travel_m,clearance_comparison
```

The installed [axial_windows example](../examples/axial_windows.json)
assumes monotone heating from known initial_K, instantaneous spatial
point probes and first-order junctions initialized at that same
temperature. Bound each time constant by lag_max_s. Give a nonnegative
aperture's complete time support, one interval before and one after
time_s at each position. The support may move by clock_error_s.
The terminal_C bounds including terminal_error_K must hold throughout
all possible supports. Use a common known fixed compensation_C. The
recorded indicated_C may have error_K additive error. All three error
settings and lag_max_s default to zero. Voltages follow the ideal Type T
model. See the convex profile assumptions above.

A matched early junction cannot be hotter than the target. At every
late sample it is at least initial_K + f × target rise, where
f = 1−exp(−g/lag_max_s) and g is the shortest possible delay from the
target to the late window. Use f=1 for zero lag. Positive lag needs
positive g. Invert the extreme voltage combinations before dividing
the upper rise by f. This outer estimate ignores correlations between
distinct windows. Invalid supports raise an error. Inconsistent
readings return compatible=false. Voltage inversion uses floating
point. The rational profile step starts at the converted intervals.

The synthetic 10 ms clock allowance and 20 ms lag limit give f≈0.98889
and free travel at most 1.95950 µm. At 40 ms lag the comparison is
unresolved. These are hypothetical limits.

安装示例假设自已知初温单调加热，点探头一阶响应且初态匹配。每位置
给出目标时刻前后各一段完整采样支撑，时偏有界，端子范围加误差后
覆盖所有可能时刻。补偿温度固定。早窗结温不超过目标温度；晚窗内
最短延迟 g 须在非零滞后下严格为正，结温升幅至少是目标升幅的 f 倍。
按电压反解后，上升幅上限再除以 f。按上节凸温场条件推断自由行程。
有理计算从反解后的区间开始，反解自身未认证。合成 10 毫秒时偏、
20 毫秒滞后上限得行程至多 1.95950 微米，滞后改为 40 毫秒则未决。

### Known late aperture / 已知晚窗形状

```sh
python -c 'import json,pathlib; x=json.loads(pathlib.Path("examples/axial_windows.json").read_text()); x["lag_max_s"]=.04; x["probes"]=[dict(p,late_weights=[0,1]) for p in x["probes"]]; print(json.dumps(x))' | os-physics - --fields minimum_response,free_travel_m
```

For each probe, optional late_weights are nonnegative relative voltage
weights at equally spaced knots including both ends of the late interval.
Use linear interpolation and assume the entire aperture translates with
the clock offset. Compute the average of the minimum step response
over this aperture. On a segment of duration d, integrate exp(−du/τ)
against the left and right hat functions on 0 ≤ u ≤ 1. The Type T
reference curve is convex over the supported range. Jensen's inequality
makes the EMF at the weighted mean junction temperature a lower bound on
the weighted mean hot EMF. Thus the upper rise estimate can use this
average response. A zero guard now works for a positive-width aperture.

At lag ≤40 ms the same synthetic indications with unknown weights give
an upper travel of 2.16603 µm. Rectangular [1,1] and symmetric triangular
[0,1,0] give 2.01574 and 2.00664 µm. Both comparisons remain unresolved.
A rising ramp [0,1] gives 1.98545 µm. This changes an assumption on
the same readings. No actual aperture is inferred.

可逐探头给晚窗等距结点非负相对电压权重 late_weights，含首尾，线性
插值，时偏使窗整体平移。按帽函数积分最小阶跃响应。T 型曲线凸，平均
热端温度对应的电势不超过平均热端电势，故升幅上限可用平均响应。
40 毫秒滞后下，同一组合成示值按矩形、对称三角窗分别得上限 2.01574、
2.00664 微米，都未决。线性递增权重得 1.98545 微米。只比较不同采样
假设，未辨识实际仪器。

### Shared terminal drift / 共用端子漂移

```sh
python -c 'import json,sys; x=json.load(sys.stdin); x["probes"][1]["windows"][0]["indicated_C"]=28.90; print(json.dumps(dict(x,lag_max_s=0,shared_terminal_panels=16)))' <examples/axial_windows.json | os-physics - --fields compatible
```

Optional shared_terminal_panels subdivides the common additive terminal
error at time_s over ±terminal_error_K. Enlarge each interval by
terminal_drift_K_s (default zero) times the farthest possible sample
distance in seconds including clock uncertainty, clipping to the same
absolute limit. Keep each panel that survives the temperature and shape
checks. Travel spans their union. Survival is necessary only. Different
windows may still take mutually inconsistent extremes within a panel.
The nominal terminal_C ranges remain independent. Without panels the
original separate bounds apply.

In this synthetic zero-lag change the middle indication drops 0.04 K.
Separate ±0.05 K terminal errors admit it. A shared constant offset
fails on all 16 panels. With 0.1 K/s drift 14 survive. These numerical
checks do not certify inversion roundoff or identify hardware drift.

把目标时刻共用端子加性误差的正负范围等分，再按含时偏的最远采样
时距乘限速向外放宽，仍受原绝对限值约束。各窗原端子区间可独立变化。
保留未被排除的分格并汇总行程，格内仍未要求整条误差历程一致。
合成中表示值下降 0.04 K，零滞后下独立端子误差未排除，共用恒偏时
16 格全排除，允许每秒漂移 0.1 K 后余 14 格。未认证反解舍入或辨识硬件。

## Heating and unloading / 加热与卸载

```sh
os-physics examples/axial_cycle.json --fields crossings,history/1/inward_W,history/4/compression_N
```

For piecewise constant baths use axial_cycle with [start_s, K] pairs
from zero. A switch preserves cell temperatures, pressure and heat.
Read flux and reconstructed face temperature on the new bath side.
Keep the axial law above, including reversible pressure heating during
loading and cooling on release. Use one uniform pressure. This does
not resolve lateral instability or independent contacts.

Write C for volumetric heat capacity, θ for mean rise and b for the
threshold rise. Integrate cumulative heat divided by CV,

    q = θ − αp(T₀ + b + p/(2S))/C.

For q>b invert the quadratic on its positive-capacity branch, otherwise
p=0. Integrate deviations from the mean multiplied by exp(−αp/C).
Their rates are the same factor times each cell's conductive heating
rate minus its mean, divided by C. This removes the pressure derivative
even on unloading. Energy closure follows by construction. The tests
also compare the original temperature ODE before the bath switch and
a detached matrix exponential through both switches.

Radau restarts at each switch. Inspect simple roots of its cubic heat
interpolants, including pairs within one step. The initial state is
reported in history. Tangencies, roots at step boundaries and near
coincident events are numerically unresolved. Refine max_step_s and
rtol separately from cells. At 16 cells the synthetic example enters
at 3.82981 s, leaves at 6.51990 s and enters again at 12.04028 s,
reaching 281.41 N at 15 s. These are discrete predictions.

分段恒浴用 axial_cycle，自零时起给出每段开始秒数及浴温 K。切换
保留格温、压力和累积热量，热流与重建端温取新浴侧。积分总入热除以
总热容，受压时用有效热容为正的二次方程分支反解温升。各格偏离均温
的量乘上述指数后积分，消去压力导数。热账由构造闭合。另与换浴前
原温度方程、全程脱开时矩阵指数比较。各段重启 Radau，检查步内三次
插值的简单根。切触、步边和极近根无保证。合成 16 格时约 3.830 秒
接触、6.520 秒脱开、12.040 秒再接触。需分开细化时间和空间，仍为
均压轴向模型，未含横向失稳与独立多点。

### Face integral through both switches / 两次换浴的端面积分

```sh
python -Werror -m benchmarks.axial_cycle_flux --hz 256
python -Werror -m benchmarks.axial_cycle_flux --hz 512 --cells 16 32 64
```

Multiply **absolute** temperature and flux by exp(−αp/C). The transformed
temperature solves the linear heat equation. Convolve the transformed
flux with the insulated slab face kernel using three reflected image
pairs and piecewise linear flux. Store separate values on either side
of each switch. At each endpoint solve the scalar pressure law using
the transformed mean, which reaches 305 K at zero-pressure touch.
Locate sign changes by integrating the linear flux. The check can miss
multiple crossings within an interval. It assumes the low-pressure
branch, with no proof of uniqueness or image and time error enclosure.

| Steps/s | First contact s | Release s | Return s | Final N |
|---|---|---|---|---|
| 128 | 3.812402 | 6.506539 | 12.025139 | 282.92180 |
| 256 | 3.812536 | 6.507568 | 12.024641 | 282.97284 |
| 512 | 3.812582 | 6.507918 | 12.024473 | 282.99013 |

At 16, 32 and 64 cells the installed model gives 281.41046, 282.60315
and 282.90029 N. Changing rtol from 1e−8 to 1e−10 and limiting steps
to 50 ms changes each by less than 4e−8 N. This does not bound spatial
error. Release at 64 cells is 6.508813 s.

绝对温度与热流同乘指数因子，按线性热方程绝热板核做端面卷积。
取三对镜像，热流分段线性，换浴左右分别保存。变换后均温在无压
接触点为 305 K。据均温解压力，积分步内热流定位变号。未保证一步
内多次过零、分支唯一性、镜像或时间误差。表中仅变时间分辨率。
安装版 16、32、64 格末力分别约 281.410、282.603、282.900 N。
各自收紧时间积分变化不足 4e−8 N，未消除空间误差。

## Coupled contact points / 多点联动

```sh
os-physics examples/axial_bank.json --fields compression_N,signed_slack_m,rotation_rad,residual_m
```

A rigid crosshead translates against support_N_m and rotates against
torsion_Nm_rad. Its axial travel at signed lever arm x is u+xθ. Use
small rotations and frictionless point springs in parallel. Each local
stiffness k includes the rod and contact in series. For free overlap d
(free expansion minus initial clearance), solve

    H = diag(1/k) + 11ᵀ/K + xxᵀ/Kθ
    F ≥ 0,  s = HF − d ≥ 0,  Fᵀs = 0.

Cholesky reduction gives a nonnegative least squares problem. Positive
local springs make H positive definite. Report the infinity norm of
min(s,F/k) in metres and retain signed slack for numerical inspection.
Check scaling and conditioning before interpreting tiny forces.
At −10, 0 and 10 mm the synthetic free overlaps are 1000, 100 and
−100 nm. Free overlap gets two of the three states wrong. Rotation
of −44 µrad engages the last contact at 23 N. Translation of 225 nm
leaves 125 nm at the centre. The first point carries 67 N. No spatial
contact pressure distribution or friction is inferred.

刚性横梁受平动弹簧及扭簧支承，正转角使正力臂处轴向位移增加。
各点局部刚度含杆与接触串联。自由重叠量是自由热胀减初始间隙。
按上述互补方程解非负力，保留有符号余隙和米制残差。合成三点中
自由重叠误判两处。横梁转动使右点从自由间隙 100 纳米变为受力
23 牛，平移使中点留隙 125 纳米，左点受力 67 牛。限小转角无摩擦
点接触，不代表点内压力分布。

### Multiple rods and stepped baths / 多杆换浴

```sh
os-physics examples/axial_bank_cycle.json --fields history/3/free_overlap_m,history/3/compression_N,history/4/rotation_rad
```

Use axial_bank_cycle for separate insulated axial rods driving those
contacts. Arrays of areas, gaps and offsets use the same order as
each bath list. Length, material and heat law are common. Supply
[start_s, [bath K per rod]] for each step. Take the new flux at
switches. The guides exchange no heat with the rods. Contact with
the head changes conductance to each independent prescribed bath.

For each rod integrate T exp(−αp/C) minus the initial temperature by
BDF and accumulate actual inward heat. Recover the free expansion
from the unscaled mean, solve the crosshead problem with local stiffness
A/(1/stiffness + L/E), update pressure and repeat until all force
updates divided by local stiffness are at most 1e−16 m. Reject loss of
positive local effective capacity or iteration failure. Inspect the
reported residual after recovery. Only output times are checked for
contact states. No crossing count or global branch guarantee is given.

At 7 s, the synthetic right rod has about 55 nm free overlap but
carries no load. The middle rod carries about 29.2 N. At 10 s the
middle and right rods both carry load. The eight-cell example needs
separate space and time refinement. For n identical symmetrically
placed rods in identical baths, compare one axial_cycle rod with
1/stiffness increased by nA/K. This checks pressure heating and unloading
with an independent state variable and integrator.

各杆独立绝热侧面，共用长度、材料和热律。面积、间隙、力臂及每段浴温
按同一顺序给出。横梁只联动力学，接触改变各杆与自身指定浴的传热。
积分指数变换温度，逐次恢复真实温度及互补力。力更新量除以局部刚度
须不超过 1e−16 米，另查回代残差。只报请求时刻，不保证事件覆盖。
合成八格例 7 秒右杆自由重叠约 55 纳米但不受力，中杆约 29.2 牛；
10 秒中、右均受力。全对称时可按上式串联柔度，用单杆变量和另一种
积分器核对。仍需时空细化。

### Three direct temperature equations / 三杆温度方程

```sh
python -Werror -m benchmarks.axial_three --cells 8 --rtol 1e-9 --compare
python -Werror -m benchmarks.axial_three --cells 32
```

On the same synthetic three rods, enumerate all eight contact sets.
Balance the crosshead in translation and rotation on each set, then
check signed overlaps. If B maps free overlaps in nm to forces in N,
F′ = 400 B mean(T′). Insert this into the cell equations with reversible
heating 2e−7 T F′ in K/s for these areas and solve three coupled rates.
Radau integrates temperatures directly. At eight cells the maximum
force discrepancy from BDF over four snapshots drops from 5.32 µN
to 0.157 µN or less as both tolerances change from 1e−8 to 1e−9.
Agreement does not test spatial error.

At 7 s, for 4/8/16/32 cells, the right free overlap is
−14.22/55.04/73.31/77.88 nm. After crosshead motion the right gap is
68.12/17.96/4.84/1.58 nm. The positive gap at the finest grid
is small. Its continuum sign needs a separate check.

逐一枚举八个接触集合，按横梁力与力矩平衡及重叠量符号选择。代入
可逆热后联解三杆力变化率，直接积分温度。八格四个快照与原入口的
最大力差随容差收紧从约 5.32 微牛降至 0.157 微牛以内。7 秒右杆
四格自由重叠为负，更细三档为正。计入横梁后四档均留隙，但从
68.12 缩到 1.58 纳米。连续体符号仍需独立核对。

### Three face integrals / 三杆端面积分

```sh
python -Werror -m benchmarks.axial_three_flux --hz 512
python -Werror -m benchmarks.axial_three_flux --hz 1024
```

Use the same eight mechanical sets, replacing the cell equations with
three face integrals. Subtract the detached constant-conductance solution
including the 6 s switch. For step ages below 0.8 s use the half-line
Robin flux fraction erfcx(400√(1e−5 t)), integrating it for the mean.
For older steps use 12 finite rod modes. Convolve only the transformed
flux correction, keeping the two sides of the switch separate. Iterate
endpoint pressures until force changes fall below 1 nN. There is no
proof of uniqueness or event coverage between endpoints.

At 7 s right gap in nm for 128/256/512/1024 steps per second is
0.501550/0.500148/0.499683/0.499523. The last two fall below 0.5 nm
while the 32-cell result exceeds it. The right correction stayed zero
at the checked knots. These are numerical comparisons. Neither contact
nor compliance with a 0.5 nm clearance is certified.

保留八组力学判据，用三杆端面卷积替换空间网格。扣除含换浴的自由解，
短时用半无限体对流边界核，较晚用有限杆级数，仅卷积变换热流的差值。
换浴两侧分开，端点力变化降至 1 纳牛以下停止迭代。7 秒右间隙从
每秒 256 步的 0.500148 纳米变为 1024 步的 0.499523 纳米，32 格
结果仍高于 0.5 纳米。只见离散时刻右路修正为零，未证唯一性、
步间状态或间隙达标。

### Contact between output times / 输出之间的接触

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),event_resolution_s=1e-5)))' <examples/axial_bank_cycle.json | os-physics - --fields contact_intervals
```

For axial_bank_cycle the optional positive event_resolution_s requests
contact_intervals in rod order. A closed interval here carries strictly
positive force. An open interval has strictly positive slack. Keep
unresolved intervals even between equal states. The resolution controls
subdivision of each step, not the width of merged unresolved runs.
At most 2048 splits per accepted step are used. This test concerns the
[order 1 to 5 BDF](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.BDF.html)
dense polynomial, excluding integration, mesh and floating point error.

Enclose each transformed mean U by the Bernstein coefficients of its
step polynomial. For the static problem, subtract the two variational
inequalities. Since H dominates diag(1/k), the change in F/√k has
Euclidean norm at most the norm of √k times the change in free overlap.
At the midpoint choose a nonnegative force f. Make it an exact static
solution by perturbing free overlaps so slack is zero at loaded points
and nonnegative elsewhere. Charge the perturbation and the interval
variation of U at fixed f in the weighted overlap norm, giving defect D.

On a ball of radius R about f in the force norm, bound the pressure
feedback Lipschitz factor L by the largest k α length β U exp(βF),
using β = α/(CA), the upper U and F ≤ f+√k R. If L < 1 and
D ≤ (1−L)R, the fixed point in this ball is unique and its distance
is at most D/(1−L). Test force and slack with these variations, or
subdivide. No claim of uniqueness outside the ball.

The first right engagement is bracketed by unresolved runs near
7.22734–7.22740, 7.05885–7.05895 and 7.01585–7.01592 s at 4, 8
and 16 cells. Even the finest interval does not include mesh error.

可选参数要求按杆输出区间。受力和开离分别需压力、余隙严格为正，
同状态之间也保留未决区间。按 BDF 稠密插值的伯恩斯坦系数包围均温，
用加权力范数的静力非扩张性、回代残差和压力反馈收缩球检查符号。
收缩只保证球内唯一。每步最多二分 2048 次，分辨率只控制单格，
未决区间合并后可更长。4、8、16 格右点首次接触附近分别约为
7.2274、7.0589、7.0159 秒。结果不包含时间积分、空间和舍入误差。

### Will a shared reading error change the active set? / 共用读数误差会改变接触集合吗？

```sh
python -c 'import json,sys; x=json.load(sys.stdin); print(json.dumps(dict(x,cells=16,overlap_modes_m={"common":[4e-9]*3})))' <examples/axial_bank_cycle.json | os-physics - --fields history/3/contact_margin
```

Both axial_bank and each axial_bank_cycle snapshot accept named signed
overlap increments in m. Each name has one scalar coefficient in
[−1,1] acting on all points. For independent errors use a separate name
for each point, zero elsewhere. Keep the temperatures and mechanical
parameters otherwise fixed. The perturbations do not rerun feedback.

For the loaded set solve the two equilibrium equations in translation
and rotation with exact rational arithmetic on the stored binary
spring, overlap and offset values. Check the proposed set first.
An inconsistent set has no margin estimate. Positive signed margins
are local spring compression at loaded points and clearance elsewhere.
For each point sum the absolute changes over all modes on that same
branch. The smallest margin divided by its change is the first touch
scale. A zero initial margin already counts as touch. The exact scale
and a signed coefficient vector are rational strings. For strict
results the vector is outside the unit box. No extension beyond the
first contact change is justified. Floating point input assembly,
thermal accuracy and material uncertainty remain separate.

At 7 s, ±10 mK mean errors correspond to ±4 nm free overlap on the
synthetic rods. At 4, 8 and 16 cells a common error gives first touch
scales 25.796, 6.799 and 1.833. Independent errors give 12.711, 3.350
and 0.903. Only the last reaches the right stop within the specified
box. This distinction is mesh dependent.

两入口可给各点的自由重叠扰动，单位米。每个命名向量乘同一个
正负一以内系数。独立误差用各自只有一项非零的向量。按已存二进制
输入精确求解原接触集合的平动与转动平衡，核对符号。受力点看局部
弹簧压缩，其余点看余隙。逐点把余量除以各向量影响绝对值之和，取
最小倍率并给出触界系数。倍率大于一时系数在原盒外。只针对快照，
不重算热反馈。7 秒合成例共用 10 毫开误差在 16 格时倍率 1.833，
独立时 0.903，右点可能触及。4 和 8 格均未触及。未包输入形成误差、
热场和物性误差。

### Interior force peak / 内部载荷峰值

```sh
os-physics examples/axial_sweep.json --fields sweep/peaks,sweep/unresolved
```

In axial_bank set overlap_sweep_m to a direction v. For −1 ≤ z ≤ 1
use d+zv as the prescribed free overlaps. A numerical solve proposes
a loaded set. On this set the two equilibrium equations and each
contact sign are affine in z. Intersect all sign conditions using
rational arithmetic on the binary inputs. Repeat on uncovered intervals.
Interior loaded flags describe positive force away from boundaries.
A set valid only at a single point cannot cover a segment. If proposals
fail to cover part of the range, inspect unresolved. No global peaks
are returned then. Otherwise each force peaks at a segment endpoint.

In this synthetic example the right force is 28.571 and 28 N at the
two extremes. At z≈7/48 it reaches 41.667 N as the middle point joins.
Replacing free_overlap_m by [−3e−7,1e−7,7e−7] brings events near
coincidence. On one run the first force peaked at 6.66e−16 N. The
tiny branch comes from binary input values. A proposed set may also
fail there. No physical resolution of this load is implied.

用给定方向乘 −1 至 1 的参数改变自由重叠量。数值求解提出受力点集，
精确求交每个符号约束，递归处理未覆盖段。分段内部标记正力，交接
处可为零。若有未决段不报全局峰值。合成右点两端为 28.571 和 28 牛，
中点加入时参数约 7/48，右点达 41.667 牛。改成上述近同时事件后，
一次复算左点峰值仅 6.66e−16 牛。保留二进制输入带来的极小分支，
并非物理分辨能力。若无法确定分支则保留未决。

### Right contact after 7 s / 7 秒后的右点接触

```sh
python -Werror -m benchmarks.axial_three_flux --hz 1024 --onset
```

Continue the face integrals from 7 s with the centre alone loaded,
checking zero prior right flux correction at the knots. At right
touch the right free travel beyond the gap equals the translation,
so the required centre force in N is 0.4 times this excess in nm.
Use this force to undo the centre temperature transformation. Subtract
the centre free overlap from the translation plus local compression.
Solve this scalar zero on the first sign-changing interval, integrating
the linear correction flux up to the trial time and evaluating the
detached series there. The centre-only continuation is hypothetical
beyond touch. It does not predict loads after engagement.

At 128, 256, 512 and 1024 steps/s the right touch delay from 7 s is
1.64733, 1.64273, 1.64120 and 1.64067 ms. Compare about 15.89 ms on
the 16-cell BDF interpolant. No time step extrapolation, exclusion of
earlier hidden pairs or numerical error certificate is assumed.

从 7 秒起只延续中点受力的假设分支。右点刚触时自由超程等于横梁
平移，乘 0.4 牛每纳米即所需中点力。用该力还原中杆温度，按平移
加局部压缩等于中杆自由超程定位变号根，步内积分线性修正热流。
每秒 128 至 1024 步的延迟从 1.64733 到 1.64067 毫秒，16 格 BDF
插值约 15.89 毫秒。不预测接触后的载荷，未排除更早步内成对过零。

### Two coupled heater changes / 两组联动加热变化

```sh
os-physics examples/axial_plane.json --fields plane/axes,plane/peaks/1
```

In axial_bank give overlap_plane_m with two named vectors of changes
in free overlap. Each multiplier runs from −1 to 1. These externally
prescribed sensitivities do not model heater power or thermal dynamics.
For every proposed contact set, clip the square by the affine sign
conditions. Retain regions of positive area. Permanent unloaded touch
is assigned to the inactive set. The exact area fractions must sum
to one. They describe parameter area, without a probability model.
For n contacts this takes 2ⁿ proposals, subject to branch_limit
(default 4096). Rational values refer to the supplied binary inputs.

The synthetic centre spring carries at most 120 N at the four corners.
It carries about 142.857 N at (5/14, 5/14), where both outer points
just touch. This is the global peak because each polygon has affine
force and its vertices have all been compared. A 130 N limit would
pass all four corners and fail inside.

给两组有名称的自由重叠变化量，系数各在正负一之间。按所有接触
集合的仿射符号条件裁剪参数正方形。永久零力触点归非活动集，正面积
区域占比须精确合为一，不作概率解释。需枚举 2ⁿ 组，默认上限 4096。
合成中点力在四角最高 120 牛，内部两侧刚触时约 142.857 牛，
故仅查四角会漏报 130 牛限值。变化量由外部指定，未计算加热功率
或热反馈。

### Can another branch remain at positive capacity? / 正热容支路能否多解？

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),branch_ceiling_K=321)))' <examples/axial_bank_cycle.json | os-physics - --fields branch_check
```

For the exact cell ODE, U=T exp(−βF) in each rod stays positive and
below or at the larger of the initial and hottest bath temperatures
for that rod. Internal conductances are positive. At the boundary the
effective bath in U is the prescribed temperature times exp(−βF),
with nonnegative conductance. This maximum principle also holds
through the bath changes.

Supply a candidate true temperature ceiling C. With local springs k,
expansion per kelvin a and gaps g, let d=max(0,a(C−T₀)−g).
Static balance gives ‖F/√k‖² ≤ FᵀHF = Fᵀfree ≤ ‖F/√k‖ ‖√k d‖.
On the nonnegative ball of radius ‖√k d‖, bound each F by √k times
the radius. If every upper U times exp(β times its force cap) is
strictly below C, static rebalance maps this ball into itself.
If max(k a β C)<1, the map contracts in that norm. The fixed point
depends Lipschitz continuously on U, so the finite cell evolution
is unique across contact changes. Even a second root outside this
ball at the same U cannot have k a β Tmean<1 in every rod. Along
the force segment between roots each exponential derivative is
bounded by its larger endpoint value, again giving strict contraction.

The 321 K trial gives slope ≤0.005288 and temperature caps about
320.1461, 315.1439 and 320.1461 K (rounded up). The 320 K trial
is inconclusive. These sufficient inequalities use ordinary floating
point. They do not enclose integration, spatial or roundoff error,
exclude roots with lost local capacity, or count event times.

变换温度 U 服从离散最大值原理，上界逐杆取初温与各浴温最大值。
假定真温上限 C，先由静力功等式得到加权力球，再用球内最大压力
检查还原真温是否仍低于 C。若还满足最大局部反馈斜率小于一，
则球内收缩，固定点随 U 利普希茨连续，精确半离散历程唯一。即使
另一根在球外，只要两根各杆均满足上述局部正热容条件，沿连线的
指数导数不超过两端较大值，也会导出收缩矛盾。321 K 通过，320 K
未决。未排除失去正热容的根。普通浮点检查，不含时空误差、舍入
保证或事件计数。

### After engagement with uncertain baths / 浴温不确定时的触后载荷

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.axial_three_flux --hz 512 --post
python -Werror -m benchmarks.axial_common --hz 256 --cells 8 16 32 64 --bath-K .01
python -Werror -m benchmarks.axial_common --hz 256 --cells 8 16 32 64 --gap-nm 4 --bath-K .01
python -Werror -m benchmarks.axial_common --hz 256 --cells 8 16 32 64 --gap-nm -4 --bath-K -.01
```

Continue the coupled face integrals to 10 s with all eight contact sets
available. Shift all three gaps by the same increment and all six bath
settings by the same temperature increment. Keep the initial temperature
fixed and rerun pressure heating and contact conductance from time zero.
The reported right overlap equals free travel minus head motion including
rotation. A positive value includes local elastic compression. Transitions
only compare signs at adjacent knots and can miss intervening events.

At 512 steps/s the nominal right force at 10 s is 52.12372 N.
Increasing every bath by 10 mK puts the right rod in compression
at 7 s (+0.10751 nm). Increasing every gap by 4 nm as well gives
−2.00037 nm. Reversing both changes gives +0.29543 nm. These two
changes would cancel under uniform complete thermal equilibration
if initial temperature stayed fixed. They do not cancel during heating.

With the bath change alone, 8, 16, 32 and 64 cells give −17.088,
−3.976, −0.719 and +0.028 nm at 7 s. Only the last agrees in sign
with the integral calculation. At 10 s the force differences against
256 steps/s are −1.25334, −0.31209, −0.07793 and −0.01946 N. No
rigorous spatial or time error interval is implied.

三根杆共用间隙变化，换浴前后各端子共用浴温变化，初温固定。从零时
重算压热效应与接触热导，积分至 10 秒。正重叠表示局部弹性压缩。
仅记录相邻节点变号，仍会漏掉步内事件。全体浴温升高 10 毫开，
7 秒右点重叠约 +0.10751 纳米。若同时加大间隙 4 纳米则为 −2.00037
纳米，两项一起反向则为 +0.29543 纳米。完全均匀平衡时会相消的
变化在瞬态仍有影响。仅改浴温时，8 到 64 格中仅最后一档与积分
参照的接触判定相同，10 秒末力差异见上。未给出严格时空误差界。

### Time error at a fixed cell count / 固定格数的时间误差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 8 16 32 64; do
  python -Werror -m benchmarks.axial_defect --cells "$n" --bath-K .01 --rtol 1e-9 --limit .0001
done
```

The trial uses cubic polynomials on Radau steps for transformed
temperature U and a separate cubic force with nonnegative Bernstein
coefficients. All claims below concern this trial and the exact
cell ODE in real arithmetic. Computed residuals and bounds have no
directed rounding. This calculation neither bounds the BDF trajectory
nor removes spatial error.

Measure E as the Euclidean norm over rods of the cell mean absolute
temperature errors in U. For the trial force, pay the absolute static
slack in nm wherever that force polynomial is nonzero. At identically
zero force pay only negative slack. Write D for the norm of these
defects. They perturb the trial overlaps into exact static balance.
In the 321 K branch box the force error in N is bounded by

```text
G (D + A E),  A = 400 exp(β Fmax),  G = 1/(λ − 400 · 321 · β).
```

Here Fmax is the common force cap at zero gap change. Only nonnegative
gap increments are used. The hottest bath is at most 320.1 K, and
320.1 exp(β Fmax) < 321. Start with λ equal to local compliance
1/K in nm/N. On each step assume E ≤ limit. From the resulting force
radius R, charge each slack the additional error
‖Hᵢ‖R + A limit + 400 · 321 · βR. Coordinates with identically zero
trial force and remaining positive slack are inactive in both solutions.
Repeat the force estimate with λ the smallest eigenvalue of the
remaining principal compliance. This follows by subtracting the
two static variational inequalities on those coordinates. If none
remain the force error vanishes.

Subtract the two heat equations using true conductance for the
temperature difference. Diffusion and the diagonal heat sink cannot
increase the absolute sum on a rod. The remaining tip flux difference
at fixed trial temperature is bounded by its force derivative times
the force radius. If M bounds the largest such derivative on possibly
active rods, the upper derivative of E is at most

```text
S + L E,  S = norm(thermal defect) + M G D / 20000,  L = M G A / 20000.
```

The areal heat capacity is 20000 J/(m² K). Multiply the tip residual by
its positive Robin denominator before taking Bernstein bounds. Bound
exponentials by linear Taylor polynomials with second derivative
remainders. Add jumps of the trial at step boundaries. Propagate
(E + S Δt) exp(L Δt). This bounds every point of the step by continuity
if it stays within limit. Otherwise report that step as unresolved,
preserving earlier results. A negative slack lower bound alone cannot
establish compression. Compare trial_N with radius_N as well.

以 Radau 稠密解和独立非负力多项式构造试算历程。E 为各杆变换温度
误差绝对值的格均值组成的向量二范数。静力余隙残差按受力与否分别
计费。按假设半径先排除确定不接触的分量，再以剩余柔度子矩阵最小
特征值收紧力差。导热和散热对每杆绝对误差和不增，另计力变化导致
的热流差和热方程残差。用伯恩斯坦系数及指数泰勒余项覆盖步内，
累加步界跳跃，按上式传播。超过 limit 即保留未决，余隙下界为负
也不能单凭此判为接触。仅限固定格数的精确半离散方程，未计浮点
运算误差，也不直接限制另一算法的时间轨迹。

For the 10 mK bath change, the 7 s right slack lower bounds at
8, 16 and 32 cells are 17.071, 3.951 and 0.685 nm rounded down.
At 64 cells the right force lower bound is 4.10 mN. Under the stated
arithmetic assumptions time error cannot explain this sign change.
The 32 and 64 cell runs leave the requested tube around 8.82 and
8.64 s respectively. Keep their later load bounds unresolved.

共同升高浴温 10 毫开，7 秒时前三级的右侧余隙下界分别为 17.071、
3.951、0.685 纳米。64 格右力下界为 4.10 毫牛。在上述计算假设下，
仅靠时间误差不能解释换号。32 与 64 格分别在约 8.82、8.64 秒后
超出指定误差范围，后续载荷界仍未决。

### Can the first crossing hide a second one? / 首触附近还会再次过零吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 8 16 32 64; do
  python -Werror -m benchmarks.axial_defect --cells "$n" --bath-K .01 --rtol 1e-9 --limit .0001 --resolution .00001
done
```

Cover the entire accepted time prefix using the preceding defect
estimate and subdivide the cubic trial on uncertain steps. The first
point without proven positive right slack and the first point with
proven positive right force bracket first engagement. Uncertain cells
can merge into runs wider than the requested resolution. Each step
uses at most 2048 splits.

At any possible zero, first require a strictly open left and a
strictly loaded centre. Locally continue with the right end unloaded.
With c,r denoting centre and right, the derivative of the right free
overlap minus translation in nm/s at a zero is

```text
400/20000 [ q_r − H_rc exp(β F_c) q_c / (H_cc − 400 β mean(T_c)) ].
```

Here q is the transformed inward face flux. The mean U rate is q/20000.
Differentiate centre equilibrium to get the second term. For a lower
bound set right force to zero, bound centre pressure by the force
radius and enlarge each transformed tip temperature range by cells
times E. Charge only positive centre heating against entry. At a bath
jump require the sign on both sides. A strictly positive result
throughout the uncertain intervals forces every zero to go from
open to loaded. Indeed the centre-only continuation is admissible
just before the zero and violates right clearance just after it. Local
positive capacity and static uniqueness force right contact then.
Consequently once loading is established there is exactly one entry
on this checked prefix. A failed derivative test is inconclusive.

沿通过误差检验的时间前缀，逐步检查右杆正余隙与正力，二分未决
区间，每步最多切分 2048 次。首次无法证实正余隙到首次确定正力之间
包含首触。若可能触及时左杆严格分离、中杆严格受力，则沿右侧无力的
延续分支微分中杆平衡式，得到右侧自由超程减平移的导数。右力置零，
中力按半径包围，端点变换温度误差按格数乘 E 计。所有可能零点处
导数均正意味着只能从分离进入受力，换浴处须两侧均通过。已确定
受力后可排除此时间前缀内再次过零。仍限半离散模型及上述舍入假设。

With 10 mK added to both baths on all rods, first right entry relative
to 7 s falls in [54.708,56.506], [12.961,13.125], [1.265,2.798] and
[−0.651,−0.208] ms at 8, 16, 32 and 64 cells. In each case the lower
speed at possible zeros exceeds 302 nm/s. Uniqueness ends at the last
checked step (about 8.82 and 8.64 s for 32 and 64 cells).

各浴温同升 10 毫开后，四档首触相对 7 秒的毫秒区间见上。每档可能
零点处进入速度下界均超过 302 纳米每秒。唯一性只覆盖已检验前缀。

### Continuum residual from face integrals / 端面积分的连续体残差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.axial_continuum --hz 128
python -Werror -m benchmarks.axial_continuum_bound --hz 64
python -Werror -m benchmarks.axial_continuum_bound --hz 1024 --limit .01
```

For the same +10 mK synthetic case take the transformed temperature
U=T exp(−βF) and the continuous insulated-back rod. Condition on a
regular solution on the 321 K branch. Use linear trial forces, but
prescribe the two one-sided corrections w to the detached inward flux
on each span, interpolating them linearly. This defines a trial field
satisfying the diffusion equation exactly. Its mean correction has rate
w/20000. At the face convolve w with the Neumann kernel from the three
face integrals. Thus there is no cell consistency assumption.

The face response to a flux step is concave (its derivative is a
positive sum of decaying Neumann modes and a constant). Its primitive,
the ramp response, is convex. Expand w in jumps of value and slope.
For each translated response bound the error of its chord by twice
the absolute midpoint gap, from concavity of the unsigned gap.
Sum with absolute jump sizes. At ages ≤10 s omitted image n≥4
has exponential factor ≤exp(−64−36(n−4)). Include its integrated
tail in the midpoint, chord and knot estimates.

Apply the same chord rule separately to detached Robin steps at 0 and
6 s. Mean and face are concave by their positive modal coefficients.
At age ≥0.8 s, omitted modes n≥12 have amplitude ≤2/(nπ−0.5) and
decay ≤exp(−0.02 n²π²). At younger ages drive the finite rod with the
half-line flux, bounded by 4000 W/m² per K. Its extra face response
is bounded by 4000 times the image step tail starting at n=1
(exp(−50 n²)). Restoring the Robin condition changes temperature
by at most that extra response by comparison. These tails are below
1e−12 per unit step. Charge five times this in chord estimates for
endpoints and the second difference. At a static snapshot 1e−7 nm
covers the norm of the mean tail mapped to expansion.

Use the previous static defect method with products of linear chords
in quadratic Bernstein form and the second derivative remainder for
each exponential chord. With B the bath, V the detached face and W
the face correction, bound the flux residual directly as

```text
w − 100 F (B−V) − (4000+100 F) [B expm1(−βF) − W].
```

In each rod the spatial mean absolute transformed error grows at most
by the absolute boundary forcing error divided by 20000. Integrating
the diffusion equation against a smooth approximation of sign gives
a nonpositive interior term, and the true Robin sink is dissipative.
Propagate the same E tube as for cells with the flux derivative at the
trial face and no half-cell resistance. All arithmetic including FFT,
root evaluation and quadrature formulas assumes negligible roundoff.
At 64 Hz the 1 mK tube ends at 6 s. At 1024 Hz the 10 mK tube reaches
7 s but the right trial force 0.02214 N has radius about 0.355 N.
Contact remains unresolved. Neither output is an experimental result.

合成 +10 毫开例，假设 321 K 支路上存在正则解。力按线性插值，
变换温度采用绝热背面的连续杆，指定自由解热流之外的分段线性
修正，换浴两侧分别取值，故内部扩散方程精确满足。均温修正速率
为 w/20000，端面由诺伊曼核卷积得到。热流阶跃与斜坡响应分别凹、
凸，按值跳和斜率跳展开，逐项用两倍中点弦差包住整段。自由对流
阶跃分别同样处理，镜像和模态截断尾项见上。静力与端面热流残差
用二次伯恩斯坦形式与指数弦差包围。对每杆扩散方程乘符号函数的
光滑逼近积分，内部扩散和真实对流散热不增加平均绝对误差，
其余边界误差除以 20000 后沿用前述传播式，无半格热阻。
不含 FFT 等运算舍入误差。64 Hz 的 1 毫开上限只覆盖至 6 秒，
1024 Hz 的 10 毫开上限可到 7 秒，但右力约 0.02214 牛、半径
约 0.355 牛，接触仍未决。

### Resolve the bath step separately / 单独解析换浴阶跃

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for bath in 0 .01; do
  python -Werror -m benchmarks.axial_continuum_bound --match --hz 1024 --bath-K "$bath"
done
```

Use 8524 W/(m² K) for the **reference step only** on the left rod.
It approximates the trial conductance at 6 s (45.24 N). Keep 4000
for initial heating and all other reference steps. The actual law
remains 4000+100 F. This subtracts most of the square-root transient
from w. With ΔB the bath change and J its reference face response,
add 4524(ΔB−J) to the left flux residual above. Weight J chord error
by |100 F−4524|. In the step formulas use Bi=17.048 and 8524 for
the early flux cap, still within the stated series tail allowance.

Under the same continuum and arithmetic assumptions the 7 s right
slack is at least 0.226 nm at nominal inputs. The 0.5 nm question
remains open. At +10 mK the right force is 22.145 ± 10.801 mN
(rounded out to cover displayed centre rounding). Thus the 32-cell
open prediction at +10 mK disagrees with the continuum result.
At 512 Hz the matched 7 s force radius is still 41.1 mN. Retain
the unresolved result. The 1 mK tube ends before 8.58 s in both
1024 Hz runs. No claim about intermediate crossings or later loads.

仅将左杆换浴阶跃的参考热导设为 8524 W/(m² K)，取自 6 秒约
45.24 牛的试算力。初始加热及其他阶跃仍用 4000，实际热导律不变。
解析扣除大部分平方根瞬变，左端残差增加 4524(ΔB−J)，其中 ΔB
为浴温变化，J 为该阶跃的端面响应。其弦差乘 |100 F−4524|。
早期通量上界改用 8524，级数尾界仍足够。按前述连续体和算术假设，
1024 Hz 标称例 7 秒右间隙至少 0.226 纳米，是否达 0.5 纳米仍未决。
共同升浴温 10 毫开后，右力至少 11.34 毫牛，与 32 格分离预测相反。
512 Hz 仍未决，两种输入 1024 Hz 的 1 毫开误差范围均未覆盖到
8.58 秒，尚不能判定中间过零次数与后续力。

### Does the continuum path graze? / 连续体支路会擦触吗？

The same matched commands also return right_trace and unique_entry.
On each accepted step, let R bound force error using the updated E
(which covers the whole step). Let D bound the norm of the Robin
residual in W/m² and M the maximum active flux derivative. The running
maximum of (D+MR)/4000 bounds the **pointwise** transformed temperature
error everywhere. Indeed constant barriers ±this maximum enclose the
initial data and the boundary error forcing divided by true conductance
(≥4000), with zero derivative at the insulated back. Apply parabolic
comparison on each span. This independent bound can greatly exceed E.

Inflate the face chords by this maximum and their interpolation errors.
At every possible right zero use the same centre-only derivative test
as for cells, now with the true face and no half-cell resistance.
Retain the lowest entry speed over every contiguous uncertain interval.
If any test is missing or nonpositive leave uniqueness unresolved.
Strict opening initially, strict loading at the checked end and positive
entry speed at every possible zero imply exactly one entry on this
prefix. The step intervals include their endpoints.

At 1024 Hz the nominal entry is between 7 and 7.002930 s, and the
+10 mK entry between 6.997070 and 7 s. The lower speed exceeds
300 nm/s in each uncertain run. The bounds apply only through
checked_s (8.57324 and 8.54785 s respectively), with the same regularity
and arithmetic assumptions. They do not extend uniqueness to 10 s.

上述匹配命令另报右侧状态区间及进入唯一性。每步以更新后的 E 求
整步力误差 R，端面热流残差范数上界为 D，活动热流对力的导数上界
为 M。取 (D+MR)/4000 的历史最大值，常数正负屏障可包住初值、
绝热背面和真实对流边界的误差驱动，故由比较原理得到全场逐点
变换温差界。与端面弦差叠加后，沿用前述仅中杆受压的进入速度检验，
无需半格热阻。每个未决段取全部可能零点的速度下界，任一步缺失或
非正均不能断定唯一性。初始严格分离、末端严格受力且所有可能零点
均严格进入，则该前缀恰进入一次。1024 Hz 标称与 +10 毫开例分别
在 7 秒后、前的 2.930 毫秒内进入，下界均超过 300 纳米每秒。
限前述正则性与舍入假设，未覆盖至 10 秒。

### Can clearance and temperature share one error? / 间隙和温度能共用误差吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.axial_continuum_bound --match --hz 1024 --gap-nm 4 --band-K .0001 --slope-nm-K 400 --independent-nm .002
python -m benchmarks.axial_continuum_bound --match --hz 1024 --gap-nm 4 --band-K .0001 --independent-nm .04
```

Use bath increment bath_K + u on every rod and both baths, keeping the
initial 300 K. Increase all gaps by gap_nm + slope_nm_K u + v in nm.
Here |u| ≤ band_K and |v| ≤ independent_nm. Keep every bath increment
in [0,0.1] K and every gap increment in [0,100] nm so the same branch
bounds apply. The slope is an assumed calibration relation.

Keep the midpoint trial force and flux correction. Rebuild the detached
field at the bath extremes. At a fixed time, the trial temperature,
Robin residual and static slack are affine in (u,v). Active absolute
defects and inactive negative parts have convex norms, so the largest
vertex enclosure covers the rectangle. Use the smallest vertex slack
and the largest defect bounds at each step. For the force derivative
and entry speed use the full temperature and bath ranges, taking the
low right bath and high centre bath for the latter. This covers a
family of solutions even if their actual active sets differ.

The first synthetic family, centred at +10 mK with 400 nm/K slope
and 2 pm extra gap error, has at least 0.533 nm right clearance at
7 s. Entry lies between 7.000976 and 7.010743 s. Replacing the shared
40 pm variation by independent ±40 pm (second command, omitting the
extra 2 pm) leaves the 1 mK tube after 6.5117 s. This is inconclusive
about contact. Both checks retain the continuum assumptions above.

三杆两段浴温共同增加 bath_K + u，初温仍为 300 K。全部间隙共同
增加 gap_nm + slope_nm_K u + v 纳米，u 和 v 的绝对值分别不超过
band_K 和 independent_nm。浴温增量限 0 至 0.1 开，间隙增量限
0 至 100 纳米。斜率为假设标定关系。保留中心试算力与热流修正，
按浴温端值重建自由温场。固定时刻的试算温度、对流残差和静力余隙
对两参数仿射。受力处取绝对值、无力处取负部后范数为凸函数，
逐步用顶点最大界和最小余隙覆盖整族。力导数与进入速度另取整个
温度与浴温范围。真实接触集合可随参数变化。

首例以 +10 毫开为中心，400 纳米每开，附加 2 皮米间隙误差，
7 秒右间隙至少 0.533 纳米。次例独立改变 ±40 皮米（不加额外
2 皮米），1 毫开误差范围只覆盖到约 6.5117 秒，触碰未决。
同样限前述正则支路及运算假设。

### Separate static branches at a save / 保存点逐支路复核

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.axial_continuum_bound --match --hz 1024 --gap-nm 4 --band-K .0001 --independent-nm .04 --limit .002
```

Each snapshot adds static, retaining the original norm estimate.
Enumerate all eight candidate active sets A. Set reference force f
equal to trial force on A and zero elsewhere. At this reference let
g denote slack evaluated with a trial mean. If δ is the true mean
error and S=diag(400 exp(βf)), the actual active force change is

```text
−(H_AA − D)⁻¹ (g − Sδ)_A .
```

D contains the force secant slopes of expansion at the true U,
each between zero and 400·321·β. The branch box applies on the
whole secant. Add H times the change to (g−Sδ) on inactive rows.
For fixed data each resulting component is a ratio of multi-affine
functions of the diagonal entries by Cramer's rule. The denominator
stays positive by the compliance bound. Thus extrema occur at corners,
since a linear fractional function on each coordinate is monotone
or constant. At each corner retain the paired gap and mean vertices
and apply the Euclidean error ball to the combined row. Add 2e−10 K
to E for the norm of detached series tails. Discard a set only if
some required nonnegative quantity has negative upper bound. Retained
sets need not all be attainable. The hull can include zero even if
one candidate has positive load.

For the preceding independent ±40 pm case, the 1 mK tube still ends
before 7 s. A separate run using 2 mK as bootstrap radius reaches
7.208 s with E about 1.4463 mK at 7 s. At that save the old slack
lower bound is about −0.428 nm. Only the centre-loaded set survives
and right clearance is in [1.3528,2.6474] nm. The radius controls the
error propagation argument. It is independent of the 0.5 nm design
comparison. All results retain the regularity and arithmetic assumptions.

保存点保留原范数界，另枚举八种接触组合。仅在候选受力分量保留
试算力，其余参考力置零。按真实变换均温对膨胀量作力的割线展开，
斜率对角阵 D 的元素在零与 400·321·β 之间。受力变化如上式，
其余余隙另加 H 乘力变化。按克拉默法则各输出是关于斜率逐变量
仿射的两个量之比，分母为正，逐变量单调或恒定，故只查角点。
保留间隙与温度的成对顶点，对组合后的行施加欧氏误差球，另加
2e−10 开覆盖自由解均温级数尾项。仅在某项上界为负时排除组合，
留下的组合未必全都可达。独立 ±40 皮米例，原 1 毫开范围仍未到
7 秒。另用 2 毫开作传播假设半径，7 秒时 E 约 1.4463 毫开，
原余隙下界 −0.428 纳米。逐支路仅剩中杆受力，右间隙范围
[1.3528,2.6474] 纳米。设计比较仍取 0.5 纳米，正则与运算假设同前。

### Installed joint snapshot / 安装版联合快照

```sh
os-physics examples/axial_snapshot.json --fields branch,compression_N,clearance_m,sets
```

Use the crosshead, rod and local spring parameters of axial_bank_cycle.
For each vertex supply the absolute rod means of U=T exp(−βF) in K
and unloaded gaps in m in offset order. Here β=α/(volumetric capacity
times rod area), with compression F positive. All coordinates use
**one** convex combination of vertices. Add an independent Euclidean
ball of radius mean_error_K to the mean vector. Derive the transformed
means from a compatible thermal calculation. A raw thermometer reading
cannot be substituted directly. The source should explain this evidence.

The branch check uses the smallest gaps, maximum transformed means
plus the error radius and the supplied true mean ceiling. It applies
the preceding contraction argument to mean temperatures only. A failed
check returns resolved_branch=false without force ranges. Otherwise the
static corner method above takes 3^n combinations across n rods (sum
over all sets), limited by corner_limit, default 6561. Each surviving
set gives outer bounds and the top-level intervals enclose their union.
The synthetic two-vertex case gives 0.2494 to 0.6730 nm right clearance,
rounded out. Permitting independent combinations of the same gaps and
mean vectors leaves contact possible in the enclosure. No arithmetic
error, temperature reconstruction or thermal history is certified.

沿用 axial_bank_cycle 的横梁、杆和接触弹簧参数。各顶点按偏心距顺序
给出绝对变换温度 U=T exp(−βF) 的杆均值（开）和无载间隙（米），
β 为热膨胀系数除以体积热容与杆截面积之积，正 F 表示受压。所有
坐标使用同一组顶点凸组合权重，另给均温向量叠加半径 mean_error_K
的欧氏误差球。变换均温须来自相容热计算，应在 source 说明依据，
不能直接代入温度计读数。

由最小间隙、各变换均温上界加误差半径和真实均温上限作收缩检验，
只覆盖均温静力问题。失败时报 resolved_branch=false，不输出力范围。
通过后 n 杆共查 3 的 n 次方组角点，corner_limit 默认 6561。
外层区间覆盖所有保留组合。合成两顶点例右间隙约 0.2494 至 0.6730
纳米；允许同样的温度和间隙独立组合后，包络内无法排除接触。
不保证温度重建、热历史或浮点精度。

### Is the sign of head tilt determined? / 横梁转角能定号吗？

```sh
os-physics examples/axial_tilt.json --fields compression_N,translation_m,rotation_rad,head_travel_m
```

The gap is fixed at 2 µm. The two transformed means warm together,
with the positive-offset rod 2 mK higher before adding an error ball
of radius 0.1 mK. The two individual compression ranges overlap.
Subtracting their endpoints independently admits both signs of torque.
For each set and slope corner instead combine the signed reaction
rows before applying the shared vertices and mean error ball. Divide
total force by support stiffness and moment about zero by torsion
stiffness. Use translation plus offset times rotation for travel at
each rod. Intersect with the separate nonnegative-force enclosures
and take the union hull. The example gives positive rotation between
17.28 and 47.15 nrad. These are conditional outer limits.

固定间隙 2 微米，两杆变换均温共同升高，正偏心杆高 2 毫开，
另加半径 0.1 毫开的均温误差球。两根杆各自的压力范围重叠，
独立取端点算力矩会容许两种符号。在每种接触组合与割线斜率角点，
先组合带符号力响应行，再施加成对顶点与误差球。总力除支座刚度
得到平移，关于原点的力矩除扭转刚度得到转角。各处行程为平移加
偏心距乘转角。与非负力的独立包络取交再跨组合取外包，示例转角
范围为正的 17.28 至 47.15 纳弧度。仅为所给条件下的外界。

### Impulse over the checked prefix / 有效前缀上的冲量

`python -m benchmarks.axial_continuum_bound --match --hz 1024 --limit .02 --adaptive`
recomputes each step on a local trial tube. If its propagated mean error exceeds
that tube, enlarge it and recompute all active-set and thermal bounds, finally
trying the supplied cap. Stop before the first failed step. Integrate the linear
force trial plus and minus the accepted force radius over each accepted step,
clipping the lower line at zero (a triangle on a crossing), with exact zero on
proved inactive contacts. The synthetic +10 mK case gives 81.532 to 81.916 N s
on the right over 10 s, conditional on the regular branch and ignoring rounding.
The fixed 1 mK tube still stops near 8.548 s. The cap controls the proof attempt,
without changing any physical decision threshold.

上述命令逐步试用局部传播半径。若均温误差越界，则扩大半径并重新计算接触集合
和热界，最后试用给定上限。首次失败的步不计入前缀。对每个已通过步的线性试力
加减力误差积分，下界在零处截断，跨零时取三角形面积。已证脱离的接触贡献为零。
在正则支路假设下忽略舍入，合成升温 10 mK 时右杆十秒冲量在 81.532 至 81.916 N s。
固定 1 mK 半径仍在约 8.548 s 停止。传播上限仅用于尝试证明，物理判定门限不变。

### Does a continuous branch exist? / 连续支路存在吗？

Run `python -m benchmarks.axial_branch` and repeat with `--rate-s 10`.
For the three-rod continuum study above, take any **fixed** admissible
gap vector and bath increments in the stated range. Start at 300 K.
The following argument covers a mild solution with continuous forces,
including switches. It does not require a classical time derivative of
the force at contact.

1. Given bounded inward flux q, solve the insulated Neumann heat problem
   for U and clip its means and tips to [0,M], M = 320.1 K, only when
   evaluating the boundary law. For a force iterate of norm at most
   R = √3 K₀ 400 (321−305) with K₀ the inverse minimum eigenvalue of H,
   the true temperature reconstructed from clipped U is at most
   M exp(βR) = 320.24615 K rounded up. The static contact map solves the
   positive-orthant quadratic problem with Hessian H and drive
   400(U exp(βF)−305) minus nonnegative gap increments. Testing against
   zero bounds the force norm by K₀ times the norm of positive drive,
   hence by R. Strong monotonicity gives contraction factor
   K₀ 400 β 321 < 0.00529 and mean-to-force gain G A as above.
2. Use sup over time of exp(−s t) times Euclidean flux norm, on any
   finite horizon. With zero initial difference the mean gain is
   1/(20000 s). The tip gain is at most the Laplace integral of the
   positive image kernel, coth(√(40 s))/√(10⁷ s). Each image contributes
   exp(−2 n √(40 s)) times the direct term, doubled for n ≥ 1.
   The boundary map is (4000+100 F)(B exp(−βF)−U_tip).
   With h = 4000+100 R its flux contraction factor is at most

   ```text
   h coth(√(40 s))/√(10⁷ s) + (100+h β) M G A/(20000 s).
   ```

   At s = 10000 per second this is below 0.748. The slow norm fails
   this sufficient test. No exponentially weighted values need numerical
   evaluation along the trajectory.
3. The fixed point stays in [0,M]. Test the heat equation with the
   positive excess over M and the negative part below zero. Diffusion
   dissipates each squared excess and the clipped flux points inward
   at both barriers. Thus clipping is inactive. Bounded flux gives
   continuous means and tips (the singular kernel is locally integrable),
   hence continuous force. The strict temperature margin blocks a first
   exit from the regular branch by continuity. The preceding heat error
   inequality also holds by weak testing with smoothed sign.

This does not exclude disconnected, extremely hot algebraic roots or
instantaneous jumps to them. No precision certificate or material
validation follows from the contraction.

上述三杆固定可行间隙和热浴范围内，从 300 K 出发，在连续力支路上
可构造唯一温和解。仅计算边界律时把变换均温与端温截到 [0,320.1] K。
由静力变分不等式与零力比较得到半径 R 内的自映射，强单调性给出
静力收缩及均温到力的增益。对热流向量取指数加权时间上确界，
端温增益由正镜像核的拉普拉斯积分控制，均温增益来自能量守恒。
按上式取每秒一万的权重率，热流映射收缩因子小于 0.748。
低权重率未通过充分检验。用超出上下限的部分作弱试函数，
扩散与边界均抑制越界，因此截断不生效。端温、均温和力连续，
严格温度余量排除首次离开正则支路。接触切换无需力的经典时间导数。
不排除孤立高温代数根或跳变，未认证舍入或材料适用性。

### Persistent three-point geometry / 持续三点几何偏差

```sh
python -m benchmarks.axial_continuum_bound --hz 256 --match --adaptive --limit .2 --gap-nm 4 --shape-nm -.01 0 .01 --shape-nm .01 0 -.01
```

Each repeated shape gives a vertex of rod gap corrections in nm (left,
centre, right). Choose one convex combination for the entire history,
independent of the common gap and bath parameters. Keep total increments
in [0,100] nm at all corners. The trial uses the average shape. At fixed
trial force and correction flux, shape enters the static defect affinely.
Take all products of shape and bath/gap vertices, retaining each triple
at a static snapshot. Propagation through norms can lose persistence and
give a wide outer bound. The illustrated tilt leaves centre gap input
unchanged, but at five seconds the loaded left rod also moves the centre
datum. Do not infer a common measured clearance.

每组 shape 给出左、中、右三杆间隙修正顶点（纳米），全程采用同一
凸组合，与共同间隙和热浴参数独立，各角点总增量须在 0 至 100 纳米内。
以平均形状生成试解。固定试力与修正热流后，静力残差对形状为仿射，
取形状与热浴间隙顶点的笛卡尔积，静态快照保持三杆配对。范数传播
会丢失部分跨时相关性，外界可能偏宽。例中倾斜不改变中杆初始间隙，
但五秒时左杆已经受压，中间基准也会移动。

### Multiple entries and releases / 多次进入与释放

Read `events_on_prefix` in left, centre, right order for the same command.
The report covers only checked_s. At a possible zero of rod j, remove it
and consider the signed overlap it would have against the remaining head.
This continuation changes sign exactly when the rod changes state, by
uniqueness and positive effective compliance. For each possible active
subset A of other rods, its derivative at the zero is

```text
d_j − H[j,A] (H[A,A]−D)⁻¹ d_A
d_i = 400 h_i (B_i − exp(β F_i) U_tip,i) / 20000
D_ii = 400 β mean(T_i)
```

Use F_j=0. Bound d with signed interval products, including cooling.
Enumerate D endpoints 0 and 400 β 321. Holding other diagonals fixed,
every inverse entry is linear fractional with positive denominator,
so each scalar extreme occurs at a corner. Include both possibilities
for simultaneous switches and both one-sided rates at bath jumps.
This speed is for detached continuation at a zero, in nm/s.

Between strict endpoint states a uniform strict sign at **every possible
zero** permits at most one crossing. Opposite endpoint states then force
a single compatible transition. Equal states imply no zero under that
sign condition. Retain unresolved windows for possible grazing, multiple
roots, inconsistent signs or an unbracketed prefix end. This logic allows
several distinct windows for the same rod.

按左、中、右查看 events_on_prefix，仅覆盖已核验前缀。在候选零点
去除目标杆，考察相对剩余横梁的有符号自由重叠量。由唯一性和正有效
柔度，其符号区分进入与脱离。用上式求零点处的延拓速度，目标力取零。
带符号区间乘法保留冷却；对其他可能活动组合枚举对角项端点，因固定
其余项后分母为正且为线性分式，极值在角点。计入同时切换和换浴两侧。
严格端态间若每个可能零点速度严格同号，至多穿越一次。端态相异时
须与穿越方向相符，同态时可排除零点。擦触、多根、方向矛盾和缺少
端态的窗口保留未决，同杆可有多个独立窗口。

### Can a fitted closure just touch? / 拟合闭合量是否恰好擦触？

```sh
os-physics examples/axial_touch.json
```

Use axial_touch for **one prescribed scalar Hermite segment**. Supply
two endpoint penetrations (positive closes), their velocities, duration
and positive linear stiffness. For normalized time, form the cubic over
the exact input numbers. One-sided Sturm variations count distinct roots
on open intervals. Repeating on the last common divisor counts additional
multiplicity. Record endpoint and bisection zeros once. At depth exhaustion
a bracket can contain several roots. before and after give the signs on
either side of the enclosed roots, null outside the segment. A zero
polynomial sets coincident. Adjacent segment endpoints refer to the same
instant and must be counted once when joining segments.

Integrate positive parts by the polynomial primitive on root-free spans.
Inside remaining brackets of width w, use w times the sum of absolute
derivative coefficients to bound height. A uniform absolute penetration
error error_m gives two translated curves. Their positive durations and
spring impulses bound any history inside the band by monotonicity.
Root counts apply only to the three reported curves. The synthetic
nominal double root at 0.5 s carries no impulse. At the upper edge,
contact lasts 0.25 s with impulse 1/96 N s. No continuum error estimate
or coupled trajectory follows from a fit. In particular this test leaves
the three-rod continuum grazing windows open.

axial_touch 只取一段给定标量 Hermite 历程，输入两端压入量（正为闭合）、
速度、时长和正线性刚度。以输入数值为精确值，归一时间后用单侧 Sturm
变号数计算开区间内不同零点数，再对公因式递归计重数。端点和二分点的根
只记一次。深度耗尽时一个区间可含多根，before、after 表示根组两侧符号，
段外为空，恒零标为 coincident。拼接时共用端点去重。

无根区间用原函数积分，剩余含根区间以宽度乘导数系数绝对值和限制高度。
给定全段压入量绝对误差 error_m，平移上下两条曲线按单调性包住任一带内
历程的受力时长与冲量。根数仅适用于报告的三条曲线。合成标称 0.5 秒处
二重根不贡献冲量，上边界承压 0.25 秒，冲量 1/96 N s。未估计拟合对
连续体的误差，三杆耦合擦触窗口仍未决。

### Is a near-zero slack an open stop? / 近零余隙表示脱开吗？

```sh
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),audit_balance=True)))' < examples/axial_bank_cycle.json |
  os-physics - --fields history/2/signed_slack_m,history/2/frozen_balance
```

Set audit_balance on axial_bank or axial_bank_cycle. At each output,
freeze the reported free overlaps and stored local spring constants.
Solve the two translation and rotation equilibrium equations as rationals
on the proposed active set. If infeasible, restart at zero force. Add a
negative-slack contact, minimize on the free face, and stop at intervening
zero loads to remove them. Positive spring stiffness makes the energy
strictly convex. This check leaves the thermal trajectory and raw loads
unchanged. Exact sign tests distinguish positive force (loaded), positive
clearance (open) and both zero (touch). Scalars are displayed as floats.

From frozen_balance clearance to signed_slack_m the three additive
contributions are the reported force error evaluated through exact springs,
rounding in the stored compliance matrix at that force, and evaluation of
the matrix product and subtraction. force_error_bound_N rounds the largest
absolute load discrepancy upward. In the example at 6 s, the left slack
changed sign between builds near 10⁻²⁰ m. Both frozen balances give zero
clearance and about 43.49 N. The underlying free overlaps can still differ.
This check excludes time integration, thermal feedback and material errors.

两种模型设 audit_balance 后，在各输出时刻冻结已报自由重叠量与储存局部
刚度，按建议活动集有理求解平移与转动平衡。建议不可行时从零力起步，
加入负余隙点，在自由面极小化严格凸能量，途中若有力降至零则移除。
保留原载荷与温程。按精确符号区分受压、脱开或恰好接触，数值以浮点显示。
冻结余隙加上按精确弹簧计算的力误差贡献、储存柔度矩阵装配误差贡献和
乘减求值误差即原有符号余隙。最大力差向上取整。例中 6 秒左杆余隙
约 10⁻²⁰ m 且跨栈变号，两个冻结解均为零余隙、承压约 43.49 N。
不含两栈自由重叠量之差、时间积分、热反馈或材料误差。

### Many stops under two loads / 多支点双载荷

```sh
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),plane_search="adaptive")))' < examples/axial_plane.json |
  os-physics - --fields plane/peaks
```

For overlap_plane_m the default search enumerates all masks. With
plane_search set to adaptive, branch_limit instead budgets the number
of convex fragments inspected. At the vertex average of each fragment,
solve equilibrium exactly. Clip successively by that branch's linear
inequalities, saving each rejected piece for later. A child interior
violates at least one inequality of the parent branch, even if the
sample itself lies at simultaneous touch. Skip zero-area fragments.
Rebuild the full polygon of each distinct mask on the original square,
verify unit total area, then use the vertices for peak forces. Lower
dimensional boundaries are covered by continuity. Exhaustion raises an
error. A large arrangement can still be expensive. Multiple equal peaks
may return different witnesses.

双载荷默认枚举活动集。选 adaptive 时 branch_limit 限制已检查的凸多边形
片数。按各片顶点平均点精确求解，依次用活动集不等式裁剪，保存每个被切出
的正面积部分。即使取样点恰逢多点同时接触，子片内部也至少违反父支路的
一条不等式。对发现的每个不同活动集在原正方形上重建完整区域，精确核对
总面积为全域后按顶点求峰值。连续性覆盖低维边界。预算用尽时报错。
复杂划分仍可能耗时，并列峰的见证可以不同。

In `os-physics examples/axial_array.json --fields plane/peaks/12` the 24
synthetic unit springs have 48 positive-area regions. The spring at x=0
peaks at 20/43 N with a witness at (1, 251/4300).
此例 24 根单位弹簧有 48 个正面积区域，x=0 处弹簧峰值 20/43 N，
一组见证为 (1, 251/4300)。

### Common trigger and force error / 共用触发与力误差

```sh
os-physics examples/force_gates.json
OPENBLAS_NUM_THREADS=1 python -m benchmarks.axial_force_gates | os-physics -
```

Give force_gates nonnegative force_N at increasing times_s, an absolute
error_N for each linear span, and rectangular gates [start_s, end_s,
signed weight]. Add one shift from shift_s to every gate. Sum the
weighted means in N. Combine overlapping densities before choosing
pointwise force limits, clipping the lower curve at zero. Split shifts
when a gate edge crosses a knot or clipping point. Each integral is
quadratic on a piece, so endpoints and an interior stationary point
suffice. The calculation uses rational input values and rounds range_N
outward. envelope_shift_s gives approximate optimizers of the envelopes,
which can allow errors inconsistent with the coupled physical path.

The second command uses the checked continuum prefix with a 4 nm gap
increment and a 0.01 K bath increment at 256 Hz. For the left rod,
5.75–6 s minus 5.875–6.125 s with a shared ±0.25 s shift gives about
[−2.5064, 12.2717] N. The upper envelope peaks near +0.18985 s.
The upstream tube excludes floating-point error. This synthetic result
does not settle the sign or bound errors in the instrumentation.

按递增时刻给出非负力、每段线性插值的绝对误差，以及各矩形窗的起止秒数
和有符号权重。所有窗共用同一时偏，输出加权均力之和。时间重叠处先合并
密度，再选逐点上下界，力下限截到零。窗边越过节点或截断点时分段，
每段二次积分只需比较端点与内部驻点。按输入值作有理运算，范围向外
舍入。返回的时偏近似给出包络极值，逐点误差未必能同时在耦合历程实现。

第二条命令用 256 Hz、间隙增量 4 纳米、浴温增量 0.01 K 的连续体已核验
前缀。左杆两窗均力相减，共用 ±0.25 秒时偏，范围约为 [−2.5064,12.2717]
牛，上界约在 +0.18985 秒达到。上游未计浮点误差。合成结果未能确定符号，
也不包含仪器误差。

### Simultaneous reversal / 同时换浴

```sh
python -m benchmarks.axial_reversal --delay-s 0
python -m benchmarks.axial_reversal --delay-s 0.00005
```

A separate continuum control uses three identical 320 K baths switching
to 290 K at 6 s plus delay_s. Set **each gap by definition** to the
detached 6 s expansion (about 2669.814 nm). The printed interval charges
the modal tail only. Entering rounded gap numbers in a different solver
does not reproduce the exact tangency. Positive Robin series weights
give strictly increasing detached mean and tip temperatures. An early
switch precludes contact, zero delay gives three simultaneous isolated
zeros with a corner in the closure curve and no impulse. After switching
the detached field stays above 290 K and its mean decreases.

For positive delay d up to 100 µs use the regular branch above. The equal
force vector solves the full head balance with compliance 1/K + 7.5 nm/N
per rod. Uniqueness preserves symmetry. Put X = 400 times the change in
transformed mean U since onset, in nm. While X is positive the force
lies between X divided by this compliance and X divided by the compliance
reduced by 400 β 321. This follows by bounding the exponential secant.
At X ≤ 0 the force is zero. X' is 400/20000 times transformed inward flux.

Over 3d bootstrap F ≤ 1 N. Compare U with continued detached heating.
The face kernel integral bounds the whole field response because every
cosine mode is maximal at the source in absolute value. Bound the image
tail by a geometric sum. For a lower estimate subtract the maximum
cooling flux and the removed detached flux. For an upper estimate the
difference satisfies a dissipative Robin condition with excess forcing
at most 100 F × 20 W/m². Use the two detached tip endpoints and these
corrections to bound both flux signs. Thus X increases until the switch,
then decreases to zero. Check that the peak force stays below the assumed
cap and release occurs before 3d. Integrate the two triangular bounds
for impulse. At release the whole field still exceeds 290 K, ruling out
reentry. All results exclude roundoff and material uncertainty. This
symmetric control leaves the asymmetric trajectory unchanged.

另设三杆同浴 320 K，在 6 秒加 delay_s 时同换到 290 K。各间隙以自由
加热 6 秒的解析伸长定义，约 2669.814 纳米。输出只计级数尾项，舍入
间隙不保证复现擦触。正系数级数给出严格递增的自由均温和端温。提前
则不接触，准时则三杆同时出现孤立折点零值，无冲量。换浴后自由温场
高于 290 K，均温下降。

延后 d 在 100 微秒以内时，等力解满足完整横梁平衡，每杆有效柔度
1/K + 7.5 纳米每牛，由正则支路唯一性保持对称。令 X 为变换均温自
进入以来增量乘 400，单位纳米。X 非正则力为零，否则按指数割线界，
力介于 X 除以该柔度和 X 除以扣去 400 β 321 后的柔度之间。X 的导数
为变换向内热流密度乘 400/20000。

在 3d 内先设每杆力至多 1 牛。与继续自由加热比较，端面核各余弦项
绝对值控制全域，镜像尾项按等比和估计。下界扣最大冷却及被移除的
自由热流，上界利用差场耗散边界，仅需加入至多 100 F × 20 瓦每平方米
的额外热流。结合自由端温两端值，换浴前后 X 分别严格增减。检查峰力
小于假设且 3d 前已释放，再积分上下三角形求冲量界。释放时全域仍高于
290 K，此后无再进入。未认证舍入与材料误差，未替代非对称原工况。

### Release order after common entry / 同时进入后的释放顺序

```sh
python -m benchmarks.axial_release_order
python -m benchmarks.axial_release_order --hot-K 316 318 320 --cold-K 298 294 280
```

Set each gap by its own detached expansion at 6 s. The default hot
baths are 320, 318 and 316 K. All switch after one additional microsecond
to 280, 294 and 298 K. Keep each force below a trial 0.02 N until three
delays past entry. Apply the previous heat comparison separately to
each rod. Bound both 400 Ū' and its product with exp(β F), including
uncertainty in the Robin coefficient. The latter drive differentiates
the loaded balance after the pressure derivative moves to the diagonal.

For each possible nonempty active set A project the heating drive and
the magnitude of cooling through (H_AA−D)⁻¹. Each diagonal of D ranges
from zero to 400 β 321. Require every projected component to be strictly
positive in both phases. Thus all three enter together, and under cooling
each loaded force decreases. At a zero, eliminating the other loaded
rods gives the same crossing sign by the positive Schur complement,
including simultaneous changes. Reentry is excluded within the tube.

At a release use the secant from the common entry. With time s measured
from the switch in multiples of delay, the force vector divided by delay
is the same inverse applied to average heating drive minus s times
average cooling magnitude, using transformed drives. The vanishing
component gives a ratio of projected drives. Use the **same** diagonal
corner in both projections. Holding the other variables fixed the common
determinant cancels, leaving a linear fraction with positive denominator.
Thus corner tests suffice. Bound each ratio over all sets containing that
rod. Repeat after dropping sets inconsistent with strictly separated
release windows. Overlap gives no order. Check the peak cap, all releases
before the horizon, and a temperature floor above every cold bath.
Subsequent detached cooling then prevents any later entry.

For the first command the left, centre and right release about 95–105,
144–154 and 182–191 ns after the switch (see after_switch_s for values).
Reversing both triples reverses the order. These synthetic exact-gap
comparisons exclude arithmetic error, manufacturing and timing tolerances.

各杆间隙按各自 6 秒自由伸长定义，默认热浴 320、318、316 K，同时进入
一微秒后换为 280、294、298 K。沿用前节热比较，各杆先设力不超过
0.02 牛，检查至进入后三倍延时。同时包住变换均温导数乘 400 及其再乘
压力指数的值，后者用于求受力支路切线。对所有非空活动集，枚举对角
斜率从零至 400 β 321 的端点，要求有效柔度逆矩阵投影后的升温驱动与
冷却幅值各分量都严格为正。正舒尔补使零点延拓与力导数同号，故一起
进入、冷却时逐一卸载，计入同时变化。

释放时相对进入点取割线，以延时为单位，换浴后时长等于该杆投影平均
升温驱动与冷却幅值之比。使用变换驱动，分子分母共用同一对角顶点，
消去行列式后逐变量为正分母线性分式。先包住所有含该杆的活动集，再按
已分离的窗口剔除矛盾组合。窗口重叠不确定先后。核验峰力、释放时限
及全域温度高于冷浴，此后自由冷却不再进入。默认顺序为左、中、右，
同时镜像两组浴温则反转。合成精确间隙对照未包舍入、加工和触发误差。

### Move the three gaps together / 三杆间隙一起移动

```sh
python -m benchmarks.axial_release_order --common-pm -.05 .05 --panels 4
python -m benchmarks.axial_release_order --gap-vertices-pm .2 .2 .2
```

Add a fixed offset to the series gaps. Each repeated gap-vertices-pm is
a vertex of one convex hull in picometres. Alternatively split one common
offset across panels. Compare release order inside each panel before
intersecting the lists of strictly ordered pairs. Entry times are relative
to 6 s, releases relative to the later switch. Positive offsets delay
free entry. For negative offsets start the comparison earlier, using
the lower detached speed at 6 s to cover the entire negative shift.
Bound the initial clearance by integrating between endpoint speeds.
Use all paired offsets in the projected secant. At the switch require
the all-active linear solution to be strictly positive for every allowed
diagonal. This implies full contact by uniqueness of the linear
complementarity solution for the actual secant diagonal. Test the
bootstrap cap over all subsets. Failure of a sufficient test leaves
the comparison open.

With ±0.05 pm a single panel resolves no order. Four recover left before
centre before right even though the separate release envelopes overlap.
At fixed +0.2 pm the right releases before the centre, reversing that
pair relative to zero correction. Picometre fractions here describe a
synthetic sensitivity experiment, without evidence of such machining
accuracy. This does not resolve the original unequal-bath trajectory.

各间隙按皮米加固定偏差。重复给定三元顶点构成凸包，或将一个共同偏差
区间分格，先逐格定序，再取严格先后关系的交集。进入时间相对 6 秒，
释放相对换浴。负偏差用 6 秒自由速度下界回推至仍脱开的时刻，按两端速度
积分包住初始余隙，投影割线保留偏差组合。换浴时要求所有允许对角下全
活动线性解均严格为正，由实际割线对角下线性互补解唯一性知均受压。
试力上限检查全部子集。充分条件失败仍未决。

共同 ±0.05 皮米整格不能定序，四格虽有跨格时间范围交叠，仍得到左先于中、
中先于右。固定 +0.2 皮米则右先于中，与零修正相反。这是合成灵敏度对照，
无对应加工精度依据，也未确定原异浴轨迹。

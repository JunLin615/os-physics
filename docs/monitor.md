# Fixed beam along +x / 固定光束沿 +x

The example models a vertical support and a horizontal sensor rail in one
right-handed bench frame. Each frame member gets [low node, high node, depth m]
from sections. Order follows local +y, so the left side of an upward member
is high. Mean temperature relative to reference_K drives extension and the
difference divided by depth drives bending. Section temperatures are uniform
along each member. The rail is held at reference temperature in both studies.
The lumped side capacities scale with height and conductances to the bench
scale inversely. These are assumed effective parameters, independent of the
elastic material. No contact calibration, optical propagation or inertia.

The first-order indicated angle is minus the difference in detector y motion
divided by nominal spacing. Internal relative y removes the datum rotation.
Do not add that rotation to the total indication again. Coordinates in metres
must uniquely locate each detector and datum within tolerance_m. Reapply
`os_physics.monitor.locate(nodes_m, point_m, tolerance_m)` before assigning
indexed loads and supports on rebuilt geometry. Check member orientations too.

Use the README command. For the synthetic 1 W asymmetric input, the 20 mm
and 100 mm mounts give steady 167 and 2500 µrad. The first samples remaining
within 10 µrad of independent steady solutions through 20 s are 1 and 14.5 s
at 0.25 s steps. Null means unresolved. Refine the time grid before decisions.
The differential temperature follows C dD/dt + (G_bench + 2 G_cross) D = 1 W.
Use opposing temperature probes, an independent tilt reference and differential
detector motion to check this hypothesis.

竖直支承和水平感光面导轨共用右手实验台坐标。每根杆按局部 +y 排列
[低侧热节点, 高侧热节点, 间距 m]，平均温升决定伸长，温差除以间距决定弯曲。
导轨保持参考温度。有效热容与高度成正比，向实验台导热的热导与高度成反比。
小角度读数为两感光面 y 位移差的负值除以标称间距，已含基准转动。
几何更新后用 locate 重新定位支承和载荷，检查杆方向。合成算例在 0.25 s
步长下，直装和接杆分别从 1 s 和 14.5 s 起到记录结束均距稳态不超过 10 µrad。
请细化步长并核对两侧温度、基准倾角和感光面相对位移。未标定接触条件，
未模拟光传播或惯性，不能据此推断实际产品优劣。

## Sensitivity / 参数敏感性

```sh
python -m os_physics.study examples/monitor_post.json studies/mount.json
```

For any case, `os_physics.study.compare(base, variants, metrics)` copies the
base for each named variant. Replace existing fields via slash-separated keys
and zero-based list indices. Select scalar outputs by the same syntax. Retain
both inputs with the result. Each delta subtracts the reference. Null denotes
an unresolved reading. At 0.1 and 0.4 W/K per bench link the steady readings
are 3.33 and 1.67 mrad. The weak interface fails to reach the 10 µrad band
within the 20 s window. Symmetric heating cancels differential motion here.
For pulses omit settling_limit_rad since the driver needs a constant target.

每个命名工况从基准独立复制，路径用斜线分隔键和从零开始的索引，仅替换
已有字段。输出标量的差值以基准为零，未确定读数保留 null。实验台两侧热导
各改为 0.1 或 0.4 W/K 时，稳态分别为 3.33 或 1.67 mrad。弱导热工况在
20 s 内尚未进入容差范围。脉冲加热请省略稳态判据。保留两个输入文件以复算。

## Continuous reference / 连续时间对照

After installation run `python benchmarks/settling.py`. For these symmetric
networks the indication approaches its final value with time constant
τ = C/(G_bench + 2 G_cross). The 10 µrad crossing is
τ log(|steady_rad|/1e-5). Compare the first sampled time inside the band.

| Mount | Continuous s | Backward Euler 0.25 s | Backward Euler 0.015625 s | Exponential 0.25 s |
| --- | ---: | ---: | ---: | ---: |
| Direct | 0.46890 | 1.0 | 0.50 | 0.50 |
| Post | 13.80365 | 14.5 | 13.859375 | 14.0 |

The default coarse step overestimates direct settling by more than a factor
of two. Set network.integrator to exponential for small linear models.
The exponential method removes time integration bias here, while finite
sampling still delays detection. The synthetic ranking survives refinement.

连续解的时间常数等于单侧热容除以单侧对实验台热导与两倍横向热导之和。
默认粗步长对直装的稳定时间高估一倍以上。小型线性模型可选 exponential，
在采样时刻恢复解析读数。采样间隔仍影响首次达标时间。本例排序未随加密改变。

## Settling between samples / 采样之间的稳定时间

```sh
os-physics examples/settling.json --fields settled_sample_s,continuous
```

Two sides of a synthetic post each warm by 1 K at equilibrium. Their
decay rates are 1 and 2 per second. The angle relative to steady state
is 0.001(exp(−t)−exp(−2t)) rad. Both samples at 0 and 10 s satisfy
a 100 µrad limit, so settled_sample_s is zero. Yet at ln 2 seconds
the angle reaches 250 µrad. The continuous settling time is
−ln((1−√0.6)/2) s, bracketed by 2.1830110 and 2.1830120 s.

Set positive settling_resolution_s and settling_limit_rad in monitor
for constant linear nodal links, fixed temperatures and constant
convection. No changing loads, flow, bars, radiation or grids. Use
small networks, as the conductance eigensolve is dense. The frame
loads and constraints must remain fixed. The calculation uses the
capacity-scaled conductance spectrum and the affine pointing response
to unit nodal changes. The dot product of coefficients_rad with
exp(−rates_per_s · t) gives deviation from steady. Check its initial
value and the measured thermal rates before relying on this model.

The continuous calculation is independent of the history integrator
and extends beyond the last sample. Bound each term and its derivative
by endpoint values. When the derivative sum has fixed sign use the
two endpoints of the total. Otherwise retain the summed bounds.
Subdivide ambiguous intervals to the time resolution and merge adjacent
like classifications. The sum of absolute coefficients times the
slowest decay bounds the infinite tail. The bracket runs from the
last proven violation (or zero) to the end of all possible violations.
A witness is one evaluated point, without an extremum guarantee.
The resolution limits single cells. Grazing can leave a much wider
unresolved run. This uses floating point, excluding roundoff, parameter
and model errors.

合成接杆两侧稳态均升温 1 K，衰减率为每秒 1 和 2。零秒与十秒
均满足 100 微弧度要求，按采样判为零秒即稳定。实际在 ln 2 秒
达到 250 微弧度，最后进入允许带约为 2.183011 秒。设置两个正值
参数可另算连续历程。仅限固定热源、恒定线性节点热导与对流、固定
温度约束及不变力学载荷。用稠密热模态和单位温变的线性响应复算
相对稳态的指向角，与原采样积分器无关。按各指数项及导数两端值
包围区间，用最慢衰减率控制无限尾段。最后确定超限至最后可能超限
给出稳定时间范围，未证实超限时下界为零。相邻未决格会合并。
见证值不保证为峰值。未计舍入、参数和建模误差。

### Can two translating detectors appear to tilt? / 两感光面平移会被读成倾角吗？

```sh
os-physics examples/detector_settling.json --fields continuous/settling_bracket_s,continuous/detectors
```

Add detector_windows to continuous settling. Specify delay_s from
the common trigger and width_s for each of near and far. Both are
nonnegative. Zero width samples an instant. The bracket now refers
to the trigger time, regardless of when acquisition ends. The original
simultaneous result is still available. Each ideal rectangular shutter
multiplies a decay mode of rate r by W=exp(−r delay) times
(1−exp(−r width))/(r width), using a factor of one at zero width
for the quotient.

Let P denote the simultaneous angle coefficient and N the near
detector translation coefficient divided by detector spacing. The
measurement coefficient is W_far P + (W_near−W_far) N. The two terms
common_far_rad and mismatch_rad use the far window as the common
reference. Add them once. The beam remains fixed in the bench frame.

Both sides of this synthetic mount follow 1−exp(−t) K. The two
detectors translate together by 2(1−exp(−t)) µm. With 100 ms exposures
and the far window 300 ms later, the first apparent deviation is
−4.93288 µrad. The 1 µrad settling bracket is 1.5959231–1.5959237 s.
No detector noise, clipping or timing uncertainty is included.

连续计算可给近、远感光面分别设置相对共同触发的延迟和曝光时长。
零宽为瞬时读取。按矩形曝光窗对每个指数模态积分，输出同用远窗
时的角度和异窗带来的附加项，两项各计一次。原同步结果保留。合成
支承两侧同步升温，两感光面一起平移，真实角度不变。曝光各 100
毫秒，远窗晚 300 毫秒时，零时触发表观偏移 −4.93288 微弧度。
以触发时刻计，约 1.595924 秒后稳定在 1 微弧度带内。未计噪声、
截光和时序误差。

### Bracket the far exposure / 在远窗两侧各读一次近端

Run `python -Werror -m benchmarks.monitor_bracket` after installation.
Keep near [0,0.1] s and far [0.3,0.4] s. Add near [0.6,0.7] s.
Average the two near readings, subtract the far reading and divide by
0.1 m. With the same exposure shape, every affine common translation
cancels pointwise in shutter coordinates. A far displacement relative
to the near plane of −Lθ contributes the true middle-window mean θ.

For the same synthetic exponential translation this changes the apparent
deviation from −4.93288146 to −0.63925650 µrad. If absolute acceleration
is bounded by a, the central second difference divided by two costs
at most a h²/2, by integrating the triangular kernel of half-span h.
For a=2 µm/s² and h=0.3 s the angle error is at most 0.90 µrad. At
speed ≤2 µm/s, independent ±1 ms shifts of three complete windows add
at most 0.04 µrad by absolute weights. This requires data before zero
for negative first shifts. Here fix the first trigger. The addition
then drops to 0.03 µrad, giving 0.93 µrad against 1 µrad. The estimate
is available only at 0.7 s nominally, by 0.701 s with these shifts.
This bounds common motion only. Independent deformation, gain, bias,
unequal shutter kernels or unbounded acceleration need separate checks.

保留原近、远窗，增加 0.6 至 0.7 秒近窗。两近窗均值减远窗，再除以
基线。相同曝光核下，仿射共模平移精确抵消，保留中间远窗的真实平均
角度。原合成指数平移下，表观偏差从 −4.93288146 降到 −0.63925650
微弧度。加速度上限 2 微米每平方秒给出 0.90 微弧度界。速度上限
2 微米每秒、三窗各自偏差 1 毫秒时另计 0.04 微弧度。为避免首窗
越过零时，这里固定首窗，另计 0.03 微弧度，合计 0.93 微弧度。
结果标称 0.7 秒才可用，最迟 0.701 秒。仅约束共模平移，异窗核、
独立形变、增益、零偏与未知加速度仍须另查。

### Unequal shutters and detector errors / 异曝光核与探测器误差

```sh
os-physics examples/monitor_bracket.json --fields weights,indicated_rad,bounds_rad,interval_rad
```

Take three +y displacement readings in metres (near, far, near). Estimate
the constant near minus far displacement divided by positive axial
separation, in the small-angle limit. Each shutter is a mixture of
[start_s, end_s, positive mass] on a common clock starting at zero.
Mass is integrated weight, normalized per reading. A zero width is a
point, otherwise the weight is uniform inside the interval. Overlaps
are allowed. Interpolate the two near values at the far time centroid,
strictly between their centroids. Subtract the far reading. This cancels
any affine common translation at nominal times.

For signed normalized shutter measure μ the residual of common motion z
is ∫ z″(u) K(u) du with K(u) = ∫ (t−u)₊ dμ(t), by integrating twice.
The two cancelled moments remove both initial conditions. Multiply
∫ |K| by the supplied absolute acceleration bound. Between shutter edges
K is quadratic. Integrate exactly where its Bernstein controls share a
sign. Else bisect to depth (0–48 per span, default 12), bounding the
area between the absolute signed integral and the integral with absolute
controls. The area pair and final interval round outward from rational
calculations on the parsed numbers. Increase depth if that pair is wide.

Each entire gate may shift by ±jitter_s. Bound this additional common
motion by absolute speed times shift. Supply speed over the entire
possible history, local_error_m per reading covering local deformation
and noise even after shifts, and differential_bias_m bounding the
absolute near minus far bias. One constant additive offset shared by
all three cancels. Add worst cases, without assuming statistical
independence. Gain, baseline and shutter shape errors are excluded.
The example gives −0.63636 µrad with ±0.87516 µrad (rounded up).
The sign is unresolved. The assumed error budgets are synthetic.

使用同一时钟下近、远、近三次 +y 位移（米），估计恒定近减远位移
除以正轴向间距的小角度。每窗为若干 [开始秒,结束秒,正质量]，
按窗归一化，质量为积分权重。等端点取瞬时值，否则区间内均匀，
允许重叠。远窗时间重心须严格位于两近窗重心之间。在该处线性插值
近端再减远端，标称时刻下消去共同平移的常数与匀速分量。

对带符号曝光测度 μ，二次积分得共同平移残差 ∫ z″(u) K(u) du，
其中 K(u) = ∫ (t−u)₊ dμ(t)。以加速度绝对上界乘核绝对积分。
各端点间核为二次式，伯恩斯坦系数同号则精确积分，否则二分到
depth（0 至 48，默认 12），以积分绝对值和系数取绝对后的积分
夹住面积。按解析后的输入数值做有理运算，面积和最终区间向外舍入。
面积上下界相距较远可加深细分。

每次曝光整体可偏移 ±jitter_s，另按全时段速度绝对上界计入共同运动。
local_error_m 按每次读数覆盖偏移后的局部变形与噪声，
differential_bias_m 限制近远固定偏置之差的绝对值。三次共用的
常偏置抵消。按最坏情形相加，无统计独立假设。未计增益、间距和核形误差。
合成例约 −0.63636 ± 0.87516 微弧度（半径向上取整），符号未决。

### A change with grouped clock offsets / 分组钟差下的变化

Run `os-physics examples/monitor_change.json`. Supply two near/far/near
triples on one continuous common translation. The near−far signal is
constant within each triple. Subtract the first angle from the second
using a common baseline. A persistent differential zero cancels, so
bound only its change in bias_change_m. Retain errors per observation,
including any reuse. Each clock has one unknown additive shift for
all its exposures. Speeds, accelerations and local budgets must hold
over the full shifted history.

Apply the preceding hinge area to the signed combination of all six
gates. For each zero-total clock group the derivative with respect to
its shift integrates common velocity against signed shutter mass.
Integration by parts bounds it by acceleration times the absolute
area under the signed cumulative mass. Integrate each linear span
exactly, splitting at zeros. Take the smaller of this timing cost
and separate speed costs. Nonzero groups use only the latter. One
clock translates the entire hinge kernel without changing its area.
All input numbers are treated as parsed, with rational arithmetic
and outward conversion of interval endpoints.

The synthetic 1.5 µrad change has 0.2 µrad timing allowance versus
0.8 µrad for independent shifts. The two-clock interval still reaches
−0.06584 µrad rounded down. For one shared clock set all six IDs to
`one` and clock_jitter_s to `{"one":0.01}`. The lower endpoint then
exceeds 0.134 µrad. The one-clock assumption needs separate evidence.

两组三次近远近读数共用一条连续平移历程，组内近减远信号恒定。
第二组角度减第一组，近远固定零差抵消，只计零差的变化和逐次局部误差。
每个钟名对应一个全程固定时移，全部误差界须覆盖移窗后的历程。
按六窗带符号组合计算曲率面积。每组有符号质量和为零时，对时移
求导再分部积分，用加速度乘累计质量绝对面积限制导数，逐段线性
过零处分割，与逐次速度界择小。质量和非零只用速度界。全共钟时
核整体平移，面积不变。按解析输入做有理运算，区间端点向外舍入。
合成变化 1.5 微弧度，分近远两钟后时移误差由 0.8 降至 0.2 微弧度，
下端仍约 −0.06583，符号未决。全共钟下端超过 0.134 微弧度，该条件
需另有依据。

### Continuous relative offset / 连续相对钟差

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),relative_panels=64)))' <examples/monitor_change.json |
  os-physics - --fields relative_area_sup_s2,motion_bound_rad,interval_rad
```

Keep the same two independent clock shifts. When each clock carries zero
net signed mass, every relative shift still cancels common affine motion.
A global translation preserves kernel area. Fix one group and move the
other over the sum of the two jitter radii in either direction. At each
panel centre bound the signed hinge kernel's absolute area as before.
Its variation is bounded by half the panel width times the smaller
absolute cumulative area of the two groups, since that cumulative
function is the shift derivative up to sign almost everywhere. This
also holds for point gates by integrating first with respect to shift.
Use the smaller motion bound from this procedure and the original sum
of curvature and timing. That sum remains visible in bounds_rad.
relative_area_sup_s2 encloses a kernel norm, without implying the
extremizing acceleration respects the speed cap.

The original lower bound −0.06584 µrad was inconclusive. With the same
data and 64 panels the angle change lies between 0.12328 and 2.87672
µrad rounded out. This does not resolve the separate single-bracket case.

两钟各自的带符号质量和均为零时，无论相对偏移如何仍能消去仿射运动。
核整体平移不改绝对面积，因此固定一组，另一组在正负两钟抖动半径之和
内移动。以各格中心的核面积估计，另加半格宽乘两组累计质量绝对面积
的较小值。后者来自对时移求导，点窗也可先对时移积分。与原曲率和
时移成本之和择小，原分项仍列在 bounds_rad。面积上确界只针对核，
不保证极端加速度满足速度限制。原下端为负，同一输入用 64 格得
[0.12328, 2.87672] 微弧度。单组三窗的原未决不变。

### Joint speed and acceleration / 速度与加速度同时受限

```sh
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),speed_panels=16,speed_m_s=2e-7)))' < examples/monitor_bracket.json |
  os-physics - --fields joint_nominal_sup_rad,interval_rad
```

monitor_bracket and monitor_change accept speed_panels per interval
between distinct shutter edges. joint_nominal_sup_rad encloses the
largest absolute common-motion bias at nominal times. The original
curvature term in bounds_rad remains available for comparison. The final
interval uses the tighter nominal bound plus timing, local and bias costs.
For two balanced clock groups, relative_panels can tighten it further.

With signed exposure mass zero, integrate velocity times the signed tail
mass F. On an edge interval of length h with endpoint tail values f,g,
linear velocity interpolation gives nodal weights L=h(2f+g)/6 and
R=h(f+2g)/6. A linear program proposes bounded velocities and difference
multipliers. Clip successive speeds to both limits using rational numbers
for a feasible lower witness. For any multiplier y, assign L+y and R−y
to the two endpoint velocities. The remaining acceleration kernel has
quadratic Bernstein controls L+y, hg/2−R+y and y−R. Sum nodal weights
before applying the speed limit. Integrate absolute kernels as for the
curvature test. This upper bound covers motion between nodes even when
the proposed multipliers are inaccurate.

The original synthetic three-window case remains unresolved. Assuming a
separately supported 0.2 µm/s limit instead of 2 µm/s gives a nominal
supremum between 0.3744 and 0.3808 µrad and a negative interval. The
example supplies no measurement supporting that tighter speed limit.

两种接口均可在相邻曝光边界间设 speed_panels 个小段。以有符号曝光
尾质量乘速度积分。线性规划建议节点速度和差分乘子，以有理数依次
约束速度及相邻增量构成可行下界。任意乘子 y 把端点权重改为 L+y 和
R−y，余下加速度核的二次 Bernstein 控制量如上。先合并节点系数再
用速度界，并对段内核取绝对积分，乘子不精确仍有上界。报告标称计时
下共同运动偏差绝对值上确界，原曲率项保留供比较。最终区间另计时差、
局部误差与偏置，也可结合相对时钟细分。原三窗例仍未决。另假设速度
上限从 2 降到 0.2 µm/s，标称上确界在 0.3744 至 0.3808 µrad 间，最终
区间为负。示例没有支持这一新假设的实测证据。

### Do the near readings admit that speed? / 近端读数允许这个速度吗？

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin), fit_motion=True)))' < examples/monitor_bracket.json | os-physics - --fields motion_fit
```

Use fit_motion on monitor_bracket if both near observations share one
constant offset and bias. Include any time-varying local displacement
in local_error_m. Subtract the two near readings. Remove at most their
two local error allowances, then divide the remaining absolute change
by the integral of the absolute cumulative difference of their normalized
shutters plus both jitter limits. Integration by parts gives this necessary
lower limit on the speed budget for **any** common path. For the example,
795 nm over at most 0.551 s requires at least 1.44283 µm/s. Therefore
the 0.2 µm/s sensitivity case above is incompatible under these assumptions.
Its formal interval is still returned and cannot support a sign decision.

At nominal timing try the common path vt + at²/2. Require both endpoint
speeds on the full time range and acceleration inside the supplied bounds.
Subtract integrated motion from each reading. Intersect the two remaining
near offset intervals. In the (v,a) plane include all four lines where
near interval endpoints coincide, along with speed and acceleration
boundaries. The angle extrema for this family occur at intersections
because on each resulting polygon both endpoint objectives are affine.
Assign differential bias to the near channel. Reconstruct each reading as
near_m + near_bias_m or far_m, plus the shutter average and local_m.
Witness parameters are displayed in floating point. The angle enclosures
round outward from rational calculations on the supplied numbers.

With the original 2 µm/s the two examples give −1.47295 and +0.09813 µrad.
Both signs fit all three readings. This is an inner family, leaving the
original outer bounds unchanged. A single witnessed sign does not exclude
the other. An empty quadratic family alone gives unresolved.

两次近端观测共用一个恒定位移和零偏时可启用 fit_motion，时变局部位移
须计入 local_error_m。近端读数差绝对值扣去两次局部误差预算，除以
两近窗归一累计质量差绝对值的积分加两次时偏界。分部积分表明任何
共同轨迹的速度上限都不能低于该值。例中 795 纳米除以 0.551 秒，至少
需 1.44283 微米每秒。上文 0.2 微米每秒灵敏度假设与此条件下的读数
不相容，保留的形式区间不能据以判断符号。

在标称时间试取共同运动 vt + at²/2，核对全时域两端速度和加速度。
扣除各窗积分后对两近端区间取交。在速度、加速度平面内除约束边界外
还取近端区间端点相等的四条直线。各分区内角度上下端点都是仿射函数，
可在交点取极值。偏差计入近端；用近端位移加偏差或远端位移，再加平均
运动及局部误差即可复原读数。参数显示为浮点，角度按输入数值有理计算后
向外舍入。原 2 微米每秒下，两见证约为 −1.47295 和 +0.09813 微弧度，
正负均可解释全部三次读数。只找到单一符号不能排除另一符号，二次轨迹
族为空也不能单独判定不相容。原外界保留。

### Use both near readings in the angular bounds / 双近端约束角度界

```sh
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),fit_motion=True,speed_panels=8,speed_m_s=1.6e-6)))' < examples/monitor_bracket.json | os-physics - --fields motion_fit,conditioned,interval_rad
```

With both fit_motion and speed_panels the stable near offset must satisfy
both readings. For any real w, use weights (1−w, −1, w). The parameter of
interest stays the same. Cancellation of constant velocity is no longer
required since the joint velocity and acceleration bound includes affine
drift. Charge timing and local uncertainties with absolute weights.
Intersect the resulting intervals with the original one. Empty intersection
means incompatibility. A nonempty intersection is an outer bound only.

For trial weights solve two nodal linear programs with bounded speed,
velocity increments and reading errors, imposing the measured near
difference as an equality. Its multipliers suggest w. Independently
recompute each bound using rational velocity and acceleration kernels,
including between nodes. The endpoints w=0 and 1 also contribute.
When acceleration vanishes use the exact speed cost of the first moment.

At a **hypothetical** 1.6 µm/s ceiling the old interval spans both signs.
At eight panels the conditioned interval is within [−1.193, −0.074] µrad
and there is a compatible quadratic trajectory. No supplied calibration
supports that ceiling. At the original 2 µm/s the sign stays unresolved.

同时启用两项时要求两个近端读数共享恒定偏移。任取实数 w 用权重
(1−w,−1,w)，目标量不变。联合速度和加速度界已计入匀速漂移，
时间与局部误差乘权重绝对值。所有结果与原区间取交，空交表示不相容，
非空仅为外界。用两个节点线性规划约束速度、增量和读数误差，
实测近端差等式的乘子仅用于建议 w。每个权重独立以有理核复核，
覆盖节点之间，并计入 w 等于零或一的结果。加速度为零时按一阶矩
直接计匀速代价。假设上限 1.6 微米每秒，原区间跨零，八格联合界
位于 [−1.193,−0.074] 微弧度内，存在相容二次轨迹。没有该上限的
校准依据，原 2 微米每秒仍不能定向。

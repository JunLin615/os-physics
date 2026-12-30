# Thickness contributions at fixed front depth · 固定前沿深度分解厚度影响

Follow [front refinement](fixture_front_split.md) at the deeper front
(depth 3). Keep the P1 pulse, stations and in-plane meshes fixed. At
each damping and time resolution let A, B, C and D denote perturbed
minus baseline tilt for the original, thermal-only doubled, mechanical-only
doubled and jointly doubled layer counts. All four histories solve the
coupled problem. The thermal contrast B−A includes the mechanical response
to the changed heat mesh. Neither field is frozen.

接[前沿加密](fixture_front_split.md)，固定较深的前沿二分深度 3，
沿用 P1 脉冲、测站和面内网格。在每组阻尼和时间分辨率下，A、B、
C、D 表示原层数、仅热层加倍、仅力学层加倍和两者加倍的扰动减基线
倾角。四组都重新耦合求解，热层差 B−A 包含力学对热网格变化的响应，
未冻结任一场。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_fixture_layer_split test_fixture_front_split test_fixture_gate_width test_fixture_pulse_exposure test_fixture_damping_scan
d=$(mktemp -d)
for a in 0 635.18; do
  b=0
  if [ "$a" = 635.18 ]; then b=1.02558e-6; fi
  for s in 2 4; do
    for m in 1 2; do
      python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 1 1 1 "$m" --depth 3 --substeps "$s" --window 5e-7 1.5e-6 --alpha-per-s "$a" --beta-s "$b" > "$d/$a-$s-$m.json"
    done
    python -Werror -m benchmarks.fixture_layer_split "$d/$a-$s-1.json" "$d/$a-$s-2.json" 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --error-nrad 1e-10
  done
done
```

The same trigger (0.49–0.51 µs) and width (0.99–1.01 µs) apply to every
term in each contrast. Integrate the interaction D−B−C+A directly on the
saved linear-velocity interpolants. The table gives outward rounded
enclosures in 10⁻⁶ nrad before the assumed 10⁻¹⁰ nrad per-contrast radius.
The damped rows use α=635.18/s and β=1.02558 µs.

每个差值的各项共用触发 0.49–0.51 µs 和宽度 0.99–1.01 µs。
直接对存档线性速度插值的交互项 D−B−C+A 积分。下表为向外取整包络，
单位 10⁻⁶ nrad，尚未加入每项假设半径 10⁻¹⁰ nrad。阻尼组
α=635.18/s，β=1.02558 µs。

| Damping / 阻尼 | Steps / 步 | B−A | C−A | D−B−C+A | D−A |
|---|---:|---:|---:|---:|---:|
| Off / 无 | 4 | [9.09,9.64] | [−3.42,−3.22] | [9.77,10.36] | [15.63,16.59] |
| On / 有 | 4 | [−8.70,−8.19] | [−2.50,−2.35] | [7.92,8.41] | [−2.79,−2.62] |
| Off / 无 | 8 | [22.61,24.24] | [−2.17,−1.95] | [1.81,2.04] | [22.46,24.11] |
| On / 有 | 8 | [2.15,2.27] | [−1.95,−1.80] | [6.84,7.40] | [7.29,7.61] |
| Off / 无 | 16 | [33.48,36.83] | [−0.04,0.30] | [−11.82,−10.78] | [22.99,24.97] |
| On / 有 | 16 | [5.59,5.67] | [−1.92,−1.77] | [6.66,7.31] | [10.51,11.03] |

At four steps the thermal contrast alone reverses sign between damping
settings. At eight and sixteen steps it stays positive. At sixteen steps
the undamped mechanical contrast spans zero and the interaction reverses
sign between damping settings. In that undamped case changing mechanical
layers after thermal refinement gives [−11.86,−10.49] in the same units.
The assumed radius has no independent error proof. These synthetic contrasts
leave physical switching, absolute tilt at 20 nrad and continuum accuracy open.

四步时仅加密热层已能复现阻尼端点换号，八、十六步下两端均正。
十六步无阻尼时力学层差跨零，交互项则在两阻尼端点换号。此时若先加密
热层，再加密力学层，后者的变化为 [−11.86,−10.49]（同单位）。
假设半径无独立误差保证。合成差值未解决真实换支、20 nrad 绝对倾角
和连续体精度问题。

## Does the layer sign depend on in-plane meshes? · 面内网格会改变热层差符号吗？

Keep the mechanical layer count at one and the front depth at three.
Run four thermal-layer sweeps for the original grids, doubled thermal
in-plane counts, doubled mechanical in-plane counts and both changes.
The pulse stays on the same two physical rectangles. Check the registered
nodal energy vector on each heat mesh, since those vectors differ in length.
An incomplete sweep leaves all comparisons unresolved. Mixed clocks,
damping settings and misregistered pulses are rejected.

力学厚度固定一层，前沿深度固定为三。按原网格、热网格面内加倍、
力学网格面内加倍、两者面内加倍的顺序，各自计算一层和两层热网格。
保持两个物理矩形不变，按各自网格核查节点能量向量，长度随热网格变化。
任一轨迹未完成则保留整体未决。拒绝时钟、阻尼不匹配及脉冲错位。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_fixture_layer_plane test_fixture_layer_split test_fixture_gate_width test_fixture_pulse_exposure test_fixture_front_split test_fixture_damping_scan
d=$(mktemp -d)
for a in 0 635.18; do
  b=0
  if [ "$a" = 635.18 ]; then b=1.02558e-6; fi
  for s in 2 4; do
    prefix="$d/$a-$s"
    for p in 1 2; do
      for q in 1 2; do
        python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts "$p" 1 "$q" 1 --depth 3 --substeps "$s" --window 5e-7 1.5e-6 --alpha-per-s "$a" --beta-s "$b" > "$prefix-$p$q.json"
      done
    done
    python -Werror -m benchmarks.fixture_layer_plane "$prefix-11.json" "$prefix-21.json" "$prefix-12.json" "$prefix-22.json" 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --error-nrad 1e-10
  done
done
```

Let Lᵢⱼ be the two-layer minus one-layer response at thermal and mechanical
in-plane factors i,j. Read these as `layer_contrast`. The in-plane effects
at one and two layers are in `planes_original` and `planes_doubled`.
In `planes_on_layer_contrast`, the interaction I=L₂₂−L₂₁−L₁₂+L₁₁ combines
eight histories. Subtract represented tilt and velocity as rationals at
common knots before computing the exposure envelope. Each bound uses
the same timing box and units as above. The interval endpoints are
rounded outward. Different extrema need not share a trigger.

热网格和力学网格面内倍数为 i,j 时，两层减一层记为 Lᵢⱼ，对应
`layer_contrast`。一层、两层各自的面内影响见 `planes_original` 和
`planes_doubled`。`planes_on_layer_contrast` 中交互项
I=L₂₂−L₂₁−L₁₂+L₁₁ 合用八条历程。在共同节点以有理数对已存倾角和
速度取差，再求曝光包络。沿用上表时钟盒、单位及向外取整方式。
各极值未必在同一触发时刻取得。

| Damping / 阻尼 | Steps / 步 | L₁₁ | L₂₁ | L₁₂ | L₂₂ | I |
|---|---:|---:|---:|---:|---:|---:|
| Off / 无 | 4 | [9.09,9.64] | [8.61,9.14] | [11.46,12.17] | [20.75,22.01] | [9.76,10.36] |
| On / 有 | 4 | [−8.70,−8.19] | [−8.00,−7.54] | [−6.84,−6.44] | [−2.78,−2.61] | [3.17,3.37] |
| Off / 无 | 8 | [22.61,24.24] | [23.37,24.83] | [25.59,27.41] | [35.23,37.79] | [8.87,9.80] |
| On / 有 | 8 | [2.15,2.27] | [1.77,1.91] | [3.71,3.76] | [8.73,9.05] | [5.36,5.71] |
| Off / 无 | 16 | [33.48,36.83] | [34.80,37.50] | [37.15,40.68] | [45.21,49.62] | [6.73,8.27] |
| On / 有 | 16 | [5.59,5.67] | [4.83,4.90] | [7.03,7.15] | [12.60,13.08] | [6.31,6.74] |

Every grid pair reproduces the damping sign reversal at four steps.
It disappears at eight and sixteen steps. For sixteen damped steps,
the thermal plane change alone reduces L, but changing both planes
increases L. The large interaction prevents additive extrapolation.
This synthetic check retains one mechanical layer. Continuum error,
physical switching and the absolute 20 nrad decision remain unresolved.

四种面内组合都复现四步阻尼端点换号，八、十六步均未复现。
十六步有阻尼时单加密热面内网格使 L 减小，联合面内加密使 L 增大，
交互项不可忽略。该合成对照固定一个力学层，连续体误差、真实换支及
绝对倾角 20 nrad 判定仍未决。

## Signed local return / 局部有符号热反馈

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 1 1 1 2 --depth 3 --substeps 2 --window 5e-7 1.5e-6 --alpha-per-s 635.18 --beta-s 1.02558e-6 > ../pulse47.json
python -m benchmarks.fixture_return_load ../pulse47.json
```

Read the saved P1 pressure-operator load difference in joules for
each step. Test it against six common linear hats on the support
(x=18,20 mm fastest within y=0,4,8 mm at z=0). Transpose interpolation
preserves net energy and both planar moments by linear reproduction.
These signed loads describe thermal feedback from the perturbation.
They are neither contact forces nor heat generated by friction.
The reaction column separately compares mechanical endpoint changes.

With two mechanical layers, subtract one thermal layer from two.
At eight steps cumulative loads in fJ are approximately
[−0.345, +0.167, −0.177, −0.879, +0.028, −0.099].
The net is −1.305 fJ versus 1.722 fJ summed in absolute value over
steps and hats (−1.275 and 1.688 at four steps). Only the stored
discrete feedback is compared. Spatial, time and solver errors remain.

逐步读取 P1 压力算子变化引起的等效热载荷（焦耳），按支承底面六个
公共线性帽函数投影。z=0，y=0、4、8 mm，每行 x=18、20 mm。
插值的转置因能重现线性函数而保留总热量与两个面内一阶矩。
此处比较扰动导致的热反馈，不能把它当作接触力或摩擦生热。反力列
另列各步末的机械反力变化之差。

两层力学网格下，热层二减一，八步累计各位置见上列，净值 −1.305 fJ，
逐步逐点绝对值之和 1.722 fJ；四步分别为 −1.275、1.688 fJ。仅比较
已存离散反馈，时空和求解误差未决。

## Successive time changes / 相邻时步的热层差变化

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in 2 4; do
  python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 1 1 1 2 --depth 3 --substeps "$s" --window 5e-7 1.5e-6 --alpha-per-s 635.18 --beta-s 1.02558e-6 > "../layer-$s.json"
done
python -m benchmarks.fixture_layer_rate ../layer-2.json ../layer-4.json --factor .5
```

Require identical stored rows and tilt histories at the repeated eight
steps. For layer differences L at 4,8,16 steps put A=L₈−L₄ and
B=L₁₆−L₈. Bound B±rA over one shared gate, r positive. Strict opposite
signs establish |B|<r|A|, equal strict signs establish |B|>r|A|.
Leave contact with zero or the specified error margin unresolved.
Use the same units and clock box as the plane study above. With damping
and two mechanical layers all four in-plane combinations give
|B|<½|A|. For the original pair A lies in [9.373,9.833] and B in
[3.177,3.398] in units of 10⁻⁶ nrad. This compares three interpolants,
without assuming contraction continues or estimating continuum error.

要求重复八步的已存行和倾角历程一致。以 L 表示热层差，在同一窗内
对 A=L₈−L₄、B=L₁₆−L₈ 求 B±rA 的包络，r 为正。严格异号则
|B|<r|A|，严格同号则 |B|>r|A|，触零或落入指定误差余量则未决。
沿用上文时钟盒。双力学层、有阻尼时，四种面内网格均有 |B|<½|A|。
原面内组合的 A、B 分别在 [9.373,9.833]、[3.177,3.398] 内，
单位 10⁻⁶ nrad。只比较三档插值，不假设继续收缩或给出连续体误差。

## Hold the bulk fixed and bisect the front / 固定体网格加密前沿

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 2 3; do
  python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 2 1 1 2 --depth "$d" --substeps 2 --window 5e-7 1.5e-6 --alpha-per-s 635.18 --beta-s 1.02558e-6 > "../front-$d.json"
done
python -Werror -m benchmarks.fixture_layer_split --front ../front-2.json ../front-3.json 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --error-nrad 1e-10
```

Give two thermal-layer sweeps at adjacent front bisection depths.
Keep both in-plane counts and both initial layer counts fixed. At
each time resolution integrate the four traces over the same clock
box. Interaction is the thermal-layer difference at the deeper front
minus the corresponding shallower result. The illustrative sign margin
applies separately to each reported contrast.

输入两组相邻前沿二分深度下的热层扫描。固定两种面内格数和两种
起始层数。每档时间分辨率用同一时钟盒积分四条轨迹。交互项为
较深前沿的热层差减较浅前沿的热层差。示例符号余量分别用于每项对照。

For this synthetic damped pulse the thermal-layer difference at
both depths lies within [−8.058,−7.599] at four steps and
[+0.095,+0.203] at eight steps in units of 10⁻⁶ nrad. Absolute
front changes at either layer count are below 5.6e−13 nrad.
Their signs and the interaction signs remain unresolved at the
specified 1e−10 nrad margin. The observed time reversal survives
this bisection. This does not establish convergence of the front
or a physical sign change.

合成有阻尼脉冲，两档前沿深度的热层差四步时均落入 [−8.058,−7.599]，
八步时均落入 [+0.095,+0.203]，单位 10⁻⁶ nrad。任一热层数下前沿
变化绝对值均低于 5.6e−13 nrad。在给定 1e−10 nrad 余量下，前沿变化
及交互项符号未决。时间细化换号在此次前沿二分中保留。未证明前沿
收敛或物理换号。

## Swept area during one step / 单步扫过面积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 2 1 1 2 --depth 3 --substeps 2 --window 5e-7 1.5e-6 --alpha-per-s 635.18 --beta-s 1.02558e-6 > ../front-paths.json
python -Werror -m benchmarks.fixture_front_motion ../front-paths.json --depth 8
```

Regenerate old pulse files to include front_paths. Each accepted interval
records P2 start and end penetrations in nm and the starting rate in nm/s
for the baseline and perturbed solves. The same quadratic path in normalized
time u as the moving Robin calculation is used here. Its Bernstein controls
are start, start + dt × rate / 2, end. A point counts once per interval
if the penetration attains both positive and nonpositive values. This
includes a return within the interval. Areas from separate intervals can
overlap.

旧档案需重算以写入 front_paths。每个接受步同时保留基准、扰动两条
路径的 P2 起终侵入量（nm）和起点速率（nm/s）。沿用移动换热计算在
归一化时间上的二次路径，Bernstein 控制值为起点、起点加半步乘初速、
终点。步内侵入量既出现正值又出现非正值的点各计一次，包含步内返回。
不同时间段的扫过面积可以重叠。

For each spatial triangle bound every spatial Bernstein coefficient
over time by endpoints and any quadratic extremum. If their overall
range cannot cross zero, exclude the triangle. Count the triangle in
the lower bound if its six coefficients are all positive at one time
and all nonpositive at another. Try endpoints, midpoint and the extremum
at the centroid. Subdivide unresolved triangles into four, up to the
chosen area depth. The upper bound includes all remaining triangles.
These estimates in m² apply to stored interpolants in exact arithmetic.
Changing area depth leaves the heat quadrature and dynamics untouched.

对三角形各空间 Bernstein 系数用时间端点及二次极值包络。整体取值
范围不能跨零则排除。若某时刻六个系数均为正、另一时刻均非正，则
计入下界。检查端点、中点及重心处的极值时刻。未决三角形四分至
指定面积深度，上界包含余下未决区域。仅按精确算术估计已存插值的
面积（m²）。加密面积检查不改变换热积分和力学解。

For this synthetic case the 48 baseline and perturbed intervals all
have lower area zero at depth 8. Upper areas range from 0.07067 to
0.07105 mm² on the 16 mm² patch. This leaves actual front motion
unresolved. After removing front_paths the regenerated histories and
all original fields matched the earlier depth-3 pulse file.

合成算例基准与扰动共 48 个区间，面积深度 8 的下界均为零。16 mm²
支承面上的上界在 0.07067–0.07105 mm² 之间。前沿是否移动仍未决。
去除 front_paths 后，本次复算与此前前沿深度 3 的脉冲文件全字段一致。

### Clip only the remaining triangles / 仅裁切未决三角形

```sh
for d in 8 10 11; do
  python -Werror -m benchmarks.fixture_front_motion ../front-paths.json --depth "$d" --clip
done
```

Let D be the largest absolute difference between a spatial edge
Bernstein coefficient and the average of its endpoint coefficients,
over the three temporal control nets. The quadratic field differs
from the affine vertex interpolant by at most 2D/3 since the sum of
off-diagonal barycentric products is at most 2/3. This holds for the
whole interval by convexity in time. Interpolate each vertex's
temporal maximum and add this guard to cover possible positive area.
Subtract the area guaranteed positive by the corresponding minimum
minus the guard. For a lower bound, at the witness times above,
subtract the smallest upper active area from the largest lower
active area and clip at zero. Any two active sets differ in area by
at most their symmetric difference. Apply locally before summing to
avoid cancellation between triangles.

对三个时间控制网，空间边 Bernstein 系数与两端系数平均值之差的最大
绝对值记为 D。二次场与顶点仿射插值差不超过 2D/3，因为非对角重心
坐标乘积之和不超过 2/3，时间基函数非负且和为一。逐顶点取时间最大
值，插值后加该余量，求可能为正的面积，再减去由时间最小值插值减
余量保证始终为正的面积，得到上界。下界取上述见证时刻中活动面积
下界最大值减活动面积上界最小值，与零取大。两集合的面积差绝对值
不超过对称差面积。各三角形分别处理后相加，避免相互抵消。

On the stored synthetic pulse the clipped lower bound is positive in
1, 47 and 48 of 48 intervals at area depths 8, 10 and 11. At depth
11 every swept area lies between 2.24 and 73.12 µm². In 20 of 24
matched intervals the perturbed lower bound exceeds the baseline
upper bound. The other four differences are unresolved. This
establishes changes of contact state on the stored interpolants
subject to arithmetic error. It does not attribute the tilt reversal
to contact or bound the trajectory error.

合成脉冲已存的 48 个区间中，面积深度 8、10、11 的裁切下界分别有
1、47、48 个为正。深度 11 的扫过面积均在 2.24–73.12 µm² 之间。
24 对区间中 20 对的扰动下界超过基准上界，另四对差值未决。
在算术误差限制下，可辨认插值上的接触状态改变，尚不能据此把倾角
换号归因于接触，也未限制轨迹误差。

### Compare baseline and perturbed areas / 比较基准与扰动扫过面积

```sh
python -Werror -m benchmarks.fixture_front_motion ../front-paths.json --depth 10 --max-depth 14 --margin-m2 1e-13 --clip
```

Subtract the baseline interval from the perturbed interval using
opposite bounds. Refine each pair until the difference clears the
specified margin in either direction or the depth limit is reached.
A null sign is unresolved. At a 0.1 µm² margin, 15, 5, 3 and 1 pairs
finish at depths 10, 11, 12 and 14 respectively. The only negative
difference is the last of eight steps with one thermal layer,
[−1.414,−0.107] µm². Two thermal layers on that same 5.25–6 µs
interval give [+1.218,+2.541] µm². With one thermal layer the last
of four steps gives [+0.138,+0.220] µm² but covers 4.5–6 µs.
Do not compare these two time grids as if the final intervals matched.

扰动区间减基准区间，取相反端点相减。每对独立加密到差值在任一方向
超过余量，或到达上限。空符号为未决。余量 0.1 µm² 时，面积深度
10、11、12、14 分别判定 15、5、3、1 对。唯一负值在单热层八步的
末步 [−1.414,−0.107] µm²。同一 5.25–6 µs 区间改为双热层得到
[+1.218,+2.541] µm²。单热层四步末步为 [+0.138,+0.220] µm²，
覆盖 4.5–6 µs。两档时间网格的末步并不等时。

### Match the final time span / 对齐末段时长

```sh
python -Werror -m benchmarks.fixture_front_motion ../front-paths.json --depth 12 --max-depth 14 --margin-m2 1e-13 --clip --terminal-s 7.5e-7
```

Choose a duration within the final step of every stored trajectory.
Restrict the quadratic by evaluating its penetration and derivative
at the new start, keeping the original endpoint. At 5.25–6 µs the
four-step single-layer difference becomes [−1.539,−0.232] µm².
With two thermal layers it is [+1.314,+2.636] µm². Both signs now
match the eight-step results above. The sign reversal with thermal
layer count persists on these stored interpolants. Changing only the
duration on the same four-step trace reversed the single-layer sign.
No causal link to earlier tilt windows has been inferred.

指定所有轨迹最后一步都能容纳的时长。用二次插值求新起点的侵入量和
导数，保留原终点。对齐到 5.25–6 µs 后，四步单热层面积差变为
[−1.539,−0.232] µm²，双热层为 [+1.314,+2.636] µm²。两者均与
上文八步同号。已存插值上的热层换号保留。同一四步单热层轨迹仅改变
统计时长便换号。未推断其与更早倾角窗口的因果关系。

## Hold only the thermal return path fixed / 仅固定换热反馈路径

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in 2 4; do
  python -Werror -m benchmarks.fixture_pressure_replay --substeps "$s" --clock 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --margin-nrad 1e-10
done
```

Use the 21 in-plane pair, two mechanical layers, damping and depth 3
above. For each layer count retain the two Robin matrices from every
accepted baseline step. Propagate the added 3 µs pulse through these
operators, starting its temperature change at zero. Add this change
to each baseline temperature snapshot. Replay live mechanical contact,
including temperature-dependent bulk stiffness and damping, from the
same initial equilibrium using the same time steps. The thermal return
alone uses the prescribed baseline pressure history. Its time variation
is retained.

沿用面内 21、双力学层、上述阻尼及前沿深度 3。每档热层数保存基准
接受步的两个 Robin 矩阵。用这些算子从零温差推进额外的 3 µs 脉冲，
逐步加回基准温度。由同一初始平衡态、相同时步重新求力学接触，保留
温度相关体刚度和阻尼。仅换热反馈使用指定基准压力历程，仍随时间变化。

The fixed trace subtracts baseline tilt from this mechanical replay.
Replay a second time using the actual perturbed snapshots. Feedback
subtracts the fixed-path replay from that second replay. Replay error
compares the original perturbed solve to this repeated calculation.
Their signed sum recovers full perturbation minus baseline. Compute
the two-layer minus one-layer difference on each trace before window
integration. The sign margin is a study parameter. This intervention
checks sensitivity within the synthetic discretization. It does not
represent an independently measured pressure history.

fixed 为上述力学回放减基准。另用实际扰动温度快照再回放一次，
feedback 为此次回放减固定换热路径回放，replay_error 为原扰动解减
此次回放。三项有符号之和恢复完整扰动解减基准。各项先取热层二减一，
再对共同窗积分。符号余量由算例指定。此处仅在合成离散模型内检验
路径影响，未使用独立实测压力。

At 4 and 8 steps both live and fixed-return layer differences lie
in [−8.058,−7.599] and [+0.095,+0.203] respectively, in units of
10⁻⁶ nrad. The feedback contrast stays below 1e−13 nrad in magnitude,
inside the 1e−10 nrad unresolved margin. Replay error was zero at
all knots. Maximum temperature decomposition residual was below
3e−16 K. The reversal in this exposure persists without changing
the pressure-dependent thermal operators in response to the pulse.
The mechanical contact law is active throughout the replay.

四步、八步时，完整及固定换热路径两种热层差都分别落入
[−8.058,−7.599] 和 [+0.095,+0.203]，单位 10⁻⁶ nrad。
反馈项对热层差的贡献绝对值低于 1e−13 nrad，在 1e−10 nrad 未决余量
之内。原扰动回放在所有节点差值为零，温差分解最大余差低于 3e−16 K。
即便换热算子不随脉冲改变，曝光换号仍存在。力学接触定律始终参与计算。

## Separate mechanical substeps and temperature histories / 分离力学子步与温度历程

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_pressure_replay --substeps 2 --subdivisions 2 4 --clock 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --margin-nrad 1e-10 > ../pressure-4.json
python -Werror -m benchmarks.fixture_pressure_replay --substeps 4 > ../pressure-8.json
python -Werror -m benchmarks.fixture_pressure_time ../pressure-4.json ../pressure-8.json
```

Preserve the four-step baseline and perturbed thermal snapshots.
Interpolate nodal temperatures linearly between them and repeat the
mechanical solve at 8 and 16 steps, reassembling forces and stiffness
and updating contact. Do not change the thermal trajectory during
these replays. At each resolution subtract baseline from perturbed
tilt, then subtract one thermal layer from two.

保留四步基准与扰动温度快照。节点温度线性插值，分别用八、十六个
力学步重新组装力和刚度并更新接触。回放时不更新热历程。每档均从
扰动倾角扣除基准，再取热层二减一。

The dynamics term compares the 8-step replay to the original 4-step
result. The temperature history term replaces the replay by the live
8-step result, keeping those mechanical step times. It therefore
includes any return of mechanical changes into the heat solve.
Both contrasts include the effects of the stated interpolation.
Their signed sum at one gate equals the joint change. Integrate each
before bounding over the shared clock box. Adding independently
maximized values would discard that shared clock.

dynamics 比较八步力学回放与原四步结果。temperature_history 保持
八步力学时刻，用完整八步结果替换回放，包含力学变化回到热计算的影响。
两项受上述插值假设影响，同一窗下有符号和等于联合变化。分别积分后
对共用时钟盒求界。独立极值相加会丢失共用时钟约束。

The four-step layer contrast [−8.058,−7.599] becomes
[+0.0958,+0.2030] on doubling only mechanical steps and
[+2.799,+2.854] on quadrupling them, in 10⁻⁶ nrad. For the
4→8 split the dynamics contribution is [+7.802,+8.153] and the
temperature history contribution [−0.000372,−0.000342] in the same
units. Thus the mechanical substeps suffice to reproduce the sign
change with the interpolated four-step temperature path. This
comparison is conditional on the interpolation, damping and discrete
contact. It gives no bound on remaining time or spatial error.

四步热层差 [−8.058,−7.599]，仅力学步加倍后变为 [+0.0958,+0.2030]，
增至四倍后为 [+2.799,+2.854]，单位 10⁻⁶ nrad。四步到八步的力学
贡献为 [+7.802,+8.153]，温度历程贡献为 [−0.000372,−0.000342]，
单位同上。固定四步温度插值历程，仅力学加密已能复现换号。该结论
依赖插值、阻尼和接触离散，尚未限制剩余时空误差。

### Near a zero of the thermal contrast / 热层差零点附近

```sh
python -Werror -m benchmarks.fixture_pressure_crossing ../pressure-4.json ../pressure-8.json
python -Werror -m benchmarks.fixture_pressure_crossing ../pressure-4.json ../pressure-8.json --jitter 2e-11
```

Keep the mechanical times fixed at eight steps. At 1 µs duration,
isolate all possible zeros on the first microsecond of trigger times
using Bernstein sign variations on the stored trajectories. Each
eight-step contrast has a single crossing. The one with interpolated
four-step temperatures occurs 115.044 to 115.047 ps later than the
one with live temperatures. The four-step original stays negative.

固定八步力学时刻，窗长 1 µs，存档轨迹上用 Bernstein 变号次数
隔离首个微秒内所有可能的触发零点。两条八步热层差各有一个穿越点。
四步温度插值的穿越比完整热更新晚 115.044 至 115.047 ps。
原四步解在该范围内始终为负。

Select the midpoint between crossing brackets after seeing both
traces (about 548.4524 ns). Bound the signed contrasts over a common
box with independent ±10 ps shifts of trigger and duration. The
replay gives [1.351, 2.659] and the live path [−2.660, −1.351] in
10⁻¹⁰ nrad. The change due to temperature history lies in
[−4.011, −4.010] in those units. At ±20 ps the requested margin
of 10⁻¹⁰ nrad is unresolved at this center. This is a selected
sensitivity example on saved binary values. Neither the requested
margin nor the zero bracket accounts for solver or model errors,
physical timing precision or remaining discretization error.

观察两轨迹后取零点包围区间间隙的中点，约 548.4524 ns。共用同一
时钟盒，触发与窗长独立变化 ±10 ps。以 10⁻¹⁰ nrad 为单位，回放
在 [1.351, 2.659]，完整热更新在 [−2.660, −1.351]，温度历程
引起的变化在 [−4.011, −4.010]。同一中心改为 ±20 ps 后，要求的
10⁻¹⁰ nrad 余量未决。这是从二进制存值中选出的敏感性案例。余量与
零点包围均未计求解或模型误差、实际时钟精度与剩余离散误差。

### Front depth and crossing uncertainty / 前沿深度与穿越不确定性

Repeat the front loop above with `for d in 2 3 4`. Run

上文前沿循环改用 `for d in 2 3 4`，再运行

```sh
python -Werror -m benchmarks.fixture_pressure_front ../pressure-4.json ../pressure-8.json ../front-2.json ../front-3.json ../front-4.json
```

Require exact equality of the two central live traces at both time
resolutions across the pressure replay and front sweeps. At eight
mechanical steps and 1 µs duration, subtract the live depth-3 zero
time from each alternative. Assume a uniform 10⁻¹⁰ nrad error on
each layer contrast independently. Locate crossings after subtracting
and adding that constant to each contrast. With a single descending
crossing of each bounding curve, every possible zero is between their
outer endpoints. A perturbed curve need not have a unique zero.

要求压力回放与前沿扫描的中档完整轨迹在两种时间分辨率、两种热层数
下逐项相等。八个力学步、窗长 1 µs，各方案零点时刻都扣除深度 3
完整解零点时刻。假定每条热层差各自有 10⁻¹⁰ nrad 一致误差。分别
减、加该常数求穿越。上下包络各自只有一个向下穿越时，所有可能零点
都在两穿越区间外端之间。扰动后未必仍为唯一零点。

| path / 路径 | stored shift / 存值位移 ps | with assumed error / 加假定误差 ps |
| --- | ---: | ---: |
| replay / 热插值 | [115.044,115.047] | [57.674,172.415] |
| fixed thermal return / 固定换热 | [−0.0326,−0.0307] | [−57.411,57.348] |
| depth 2 / 深度 2 | [−0.0271,−0.0251] | [−57.405,57.353] |
| depth 4 / 深度 4 | [−0.0969,−0.0949] | [−57.476,57.282] |

Only the replay shift keeps a definite sign under this allowance.
Depth changes are nonmonotone. The allowance is a sensitivity input
and has not been established as a bound on the solve.

该余量下仅热插值位移保留确定符号。随深度变化不单调。余量用于敏感性
分析，尚未验证其能包住实际求解误差。

### Vary the stopping tests / 改变停止条件

Use one thread for the synthetic study. Save each run separately.
单线程运行合成算例，每档结果单独保存。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$(mktemp -d)
for pair in '11 9' '13 9' '11 13' '13 13' '14 13'; do
  set -- $pair
  for n in 2 4; do
    args=''
    if test "$n" = 2; then args='--subdivisions 2'; fi
    python -Werror -m benchmarks.fixture_pressure_replay --substeps "$n" $args --tolerance-N "1e-$1" --tolerance-K "1e-$2" > "$d/$1-$2-$n.json"
  done
  python -Werror -m benchmarks.fixture_pressure_stopping "$d/11-9-2.json" "$d/11-9-4.json" "$d/$1-$2-2.json" "$d/$1-$2-4.json"
done
python -Werror -m benchmarks.fixture_pressure_replay --substeps 2 --tolerance-N 1e-17 --subdivisions 2
```

The force tolerance applies to the initial cut-contact equilibrium and
the dynamic corrections. The temperature tolerance controls the transient
coupling update only. Keep the steady thermal iteration at 10⁻⁹ K.
For both baseline and pulse, each layer's `stopping` pools accepted
live endpoints. It reports maximum thermal update, heat and dynamic
force residuals, total coupling iterations and the Newton updates
on the final trial of each step. It excludes the static and replay solves.

力容差用于初始切割接触平衡与动力学修正。温度容差只改变瞬态耦合
迭代，稳态热迭代仍为 10⁻⁹ K。每层的 stopping 汇总基准与脉冲两种
完整更新路径的已接受步末值。报告温度末次更新量、热残差和动力学力
残差各自的最大值、耦合迭代总次数和各步最后一次试算的牛顿更新总数。
统计不含静力和回放求解。

For each path, integrate the alternative layer contrast minus the
reference contrast with the same 1 µs gate at every trigger in
[0,1] µs. Bound the change over this interval and separately subtract
the two zero brackets. If the crossings cannot both be isolated,
keep the change envelope. A failed solve leaves the comparison unresolved.
These are differences between stored trajectories. They give no bound
on remaining solver, time, spatial or model errors.

每种路径以相同的 1 µs 窗积分替代档热层差减基准档热层差，对首个
微秒内全部触发时刻求界，另将零点区间相减。不能同时隔离两穿越时
仍保留变化包络。求解失败则比较未决。所得仅为存值变化，尚未限制
剩余求解、时间、空间或模型误差。

With NumPy 2.3.5 and SciPy 1.17.0 the default four-step run reached
4.802×10⁻¹³ N and 1.538×10⁻¹¹ K (maxima rounded up across the two
layers). At 10⁻¹⁷ N both initial solves failed.

NumPy 2.3.5、SciPy 1.17.0 默认四步解两档热层的动态残差及末次温度
更新最大值向上取整如上。力容差 10⁻¹⁷ N 时两层初始求解都失败。

Inspect `original_change` as well as `paths.replay.change` and
`paths.live.change`. The original four-step path needs no crossing.
With only the force tolerance reduced from 10⁻¹¹ to 10⁻¹³ N the
accepted four-step Newton update totals rise from 8 to 10 and 8 to
11 for one and two layers. The original contrast change lies in
[−5.892,−0.638] × 10⁻¹³ nrad throughout the trigger interval.
Both eight-step paths have zero change on these records.

同时查看 original_change、paths.replay.change 和 paths.live.change。
四步原解无需穿越。仅将力容差从 10⁻¹¹ 收紧至 10⁻¹³ N 时，一、二层
四步接受端点的牛顿更新总数分别从 8 升至 10 和 11。原解热层差变化
在全部触发时刻都落在 [−5.892,−0.638] × 10⁻¹³ nrad，存值八步力学
回放和完整八步解的热层差变化均为零。

### Reuse the same trigger / 固定触发中心

Use the rounded center from the earlier study for every tolerance pair.
Without `--trigger`, each run selects its own midpoint. Both paths must
still have a single isolated crossing for this comparison.

沿用前文四舍五入后的中心，所有容差档共用。省略 --trigger 时每档各自
选取中点。此比较仍要求两路径各有一个隔离穿越。

```sh
for pair in 11-9 13-9 11-13 13-13 14-13; do
  for j in 1e-11 2e-11; do
    python -Werror -m benchmarks.fixture_pressure_crossing "$d/$pair-2.json" "$d/$pair-4.json" --trigger 5.484524e-7 --jitter "$j"
  done
done
```

At the default and tightened force settings (10⁻¹¹ and 10⁻¹³ N,
10⁻⁹ K), ±10 ps gives replay [+1.410,+2.718] and live
[−2.630,−1.322] in 10⁻¹⁰ nrad on the stack above. With ±20 ps both
still have definite signs on the saved data. Neither meets the requested
10⁻¹⁰ nrad margin. This fixed center was selected retrospectively.

上述环境、温度容差 10⁻⁹ K、两档力容差下，±10 ps 回放与完整解区间
如上，单位 10⁻¹⁰ nrad。放宽至 ±20 ps 时存值仍可定号，但两者都未达
10⁻¹⁰ nrad 的要求余量。该固定中心来自事后选择。

### Separate initialization and motion / 分开初始静力和动力更新

`--tolerance-N` supplies the force test in the steady preparation and
the default for both subsequent stages. `--initial-tolerance-N`
changes only the static solve on the prepared temperatures at t=0.
`--dynamic-tolerance-N` changes only the acceleration solve after that
state is saved. Use the same settings on live and replay paths. The
starting velocity and acceleration remain zero, so a loose initial
force residual can enter the next step. Each layer's
`stopping.initial_contact` reports the baseline initial infinity norm
of the force residual, Newton update count, integrated stop force and
tilt. The pulse begins after this equilibrium.

--tolerance-N 用于稳态准备，并作为后面两阶段的默认力容差。
--initial-tolerance-N 只改变既定初温场下 t=0 的静力求解。
--dynamic-tolerance-N 在保存初始状态后只改变加速度求解。完整更新和
回放沿用相同设置。初速和初始加速度仍取零，初始不平衡可传到下步。
每层的 stopping.initial_contact 报告基准起点力残差无穷范数、
牛顿更新次数、积分限位力和倾角。脉冲从平衡求解之后开始。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for pair in '11 11' '8 11' '11 14'; do
  set -- $pair
  python -Werror -m benchmarks.fixture_pressure_replay --substeps 1 --depth 0 --initial-tolerance-N "1e-$1" --dynamic-tolerance-N "1e-$2"
done
```

Synthetic two-step check with front depth zero on the same stack.
Relax only the initial equilibrium from 10⁻¹¹ to 10⁻⁸ N. Both layers
take one Newton update instead of two. Residuals rise to 3.151 and
3.436 × 10⁻¹⁰ N. Initial tilts change by +6.614 and +7.434 × 10⁻⁶
nrad. The full layer contrast averaged over 0.5–1.5 µs changes by
+1.750 × 10⁻¹² nrad. The common initial tilt cancels from each pulse
minus baseline at t=0, but subsequent pressure and temperature can
depend on the initial field.

同一环境的合成两步检查，前沿深度零。只将初始力容差从 10⁻¹¹ 放宽到
10⁻⁸ N，两热层设置各执行一次牛顿更新，原为两次。残差升至 3.151、
3.436 × 10⁻¹⁰ N，初始倾角变化 +6.614、+7.434 × 10⁻⁶ nrad。
0.5–1.5 µs 完整更新热层差均值变化 +1.750 × 10⁻¹² nrad。
零时刻各自脉冲减基准消去共同初始倾角，后续压力和温度仍受初场影响。

Tightening **only** dynamics from 10⁻¹¹ to 10⁻¹⁴ N leaves both
initial records identical. Accepted update totals go from 4 and 5
to 8 each, the largest accepted dynamic residual is 6.072 × 10⁻¹⁸ N,
and the same mean changes by −9.410 × 10⁻¹² nrad. This does not
resolve the failure with a common 10⁻¹⁴ N tolerance or bound the
error at eight steps.

仅收紧动力求解至 10⁻¹⁴ N 时两份初始记录各自不变，已接受的更新总数
由 4、5 变为各 8，最大动态残差 6.072 × 10⁻¹⁸ N，同一均值变化
−9.410 × 10⁻¹² nrad。共用 10⁻¹⁴ N 容差的失败仍保留，不能据此
限制八步误差。

### Cross the saved thermal paths / 交叉回放初始误差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_initial_paths --substeps 4 --depth 3 --initial-N 1e-11 1e-8 --dynamic-N 1e-11
```

Use one steady preparation per layer count. For the baseline and
pulse independently, save the two live nodal temperature histories
at initial equilibrium tolerances A and B. Replay each history twice
with the full mechanical contact solve, starting once at A and once
at B. Write U(initial, temperatures) for each replay. The reported
motion term is U(B,A) − U(A,A), thermal is U(A,B) − U(A,A), and
interaction is the remaining change to U(B,B). The latter temperature
path includes any change of thermal iteration error. Check the
diagonal replays against the live histories in replay_discrepancy.
Contrast is pulse minus baseline, layer_difference is two layers
minus one. Each exposure uses the same linear velocity interpolant.

每种热层数只做一次稳态准备。无脉冲与有脉冲分别按初始静力容差 A、B
保存两套耦合节点温度历程。每套温度都从 A 和 B 起步，各自重新求解
接触动力学。记 U(初始档，温度档)，motion 是 U(B,A) − U(A,A)，
thermal 是 U(A,B) − U(A,A)，interaction 是到 U(B,B) 的剩余变化。
温度路径还含热迭代误差的变化。replay_discrepancy 比较同档回放与
耦合原解，contrast 为有脉冲减基准，layer_difference 再取二层减一层。
曝光统一使用速度线性插值。

### Truncate only the initial displacement / 仅截断初始位移

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do
  for t in 1e-11 1e-14; do
    python -Werror -m benchmarks.fixture_initial_modes --layers "$n" --dynamic-N "$t"
  done
done
```

Freeze the prepared temperature at t=0. No pulse or bath evolution.
Subtract the 10⁻¹¹ N static displacement from the 10⁻⁸ N solution.
Project this difference using the mass matrix and the reference
contact tangent. A cut within 10⁻⁸ relative separation in squared
frequency is flagged as unresolved. This numerical screen cannot
certify the eigenvalue gap. For each retained count add either the
projection, its complement, both or neither to the reference. Use zero
initial velocity and acceleration in all cases and advance all 1572
free coordinates with nonlinear contact. Only the initial condition
is reduced. The signed truncation is both minus retained, equal to
the omitted effect plus interaction, including numerical error.

固定准备好的初温，不施加脉冲，也不推进热浴。将 10⁻⁸ N 静力位移减去
10⁻¹¹ N 的结果，用后者的接触切线模态和质量内积投影。截断处频率平方
相对间距不大于 10⁻⁸ 时标为未决，此筛查不能证明谱隙。分别向基准解
叠加投影、补空间部分、两者或均不加。统一从零速度、零加速度开始，
按全 1572 自由度和非线性接触演化，仅初始条件做降维。截断差为两者
全加减去只加投影，含遗漏部分单独作用及交互，仍混有数值误差。

On NumPy 2.3.5, SciPy 1.17.0 at 10⁻¹¹ N dynamic tolerance, retaining
8, 32 and 128 modes gives 0.5–1.5 µs mean truncation differences
of −159.89, +4.15 and +7.52 in 10⁻⁹ nrad for one thermal layer.
The corresponding two-layer values are −177.62, +4.48 and +8.39.
The one-layer omitted squared mass norm decreases from 1.104 × 10⁻⁴⁰
at 32 modes to 1.459 × 10⁻⁴¹ kg m² at 128. A smaller omitted norm
does not imply a smaller signed reading error.

上述环境取动力容差 10⁻¹¹ N，保留 8、32、128 模态时，0.5–1.5 µs
曝光截断差一层依次为 −159.89、+4.15、+7.52，二层为 −177.62、
+4.48、+8.39，单位 10⁻⁹ nrad。一层遗漏质量范数平方从 32 模态的
1.104 × 10⁻⁴⁰ 降至 128 模态的 1.459 × 10⁻⁴¹ kg m²，曝光偏差
绝对值却增大。此对照不能估计连续体误差或热反馈下的误差界。

### Which omitted displacement matters? / 哪种遗漏位移影响曝光？

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_initial_modes --dynamic-N 1e-14 --tangent-steps 8 16 32 64 128
```

The additional tangent rows use linear motion at the reference
temperature and contact tangent K. Keep the same bulk-only stiffness
term in the damping matrix. Reverse each average-acceleration step
and its clipped linear-velocity exposure integral. This gives the
gradient g of mean tilt with respect to initial displacement. Hold
initial velocity at zero and compare zero acceleration with initial
acceleration change −M⁻¹K d for displacement change d. This calculation
uses the free-coordinate matrices, including off-diagonal damping
couplings in the modal basis.

Let P project onto the retained modes in the mass inner product.
For omitted h = (I−P)d the signed response is gᵀh. Its magnitude is
bounded by ‖(I−P)M⁻¹g‖_M ‖h‖_M via Cauchy–Schwarz. The reported
radius assumes exact arithmetic, positive definite mass and exact
mass orthogonality. It applies only to this discrete linear problem.
It excludes eigensolver, contact linearization, mesh, integration
and measurement errors.

额外的 tangent 结果把温度和接触切线 K 固定在基准初态。阻尼的刚度项
仍只计实体。逆向传递各平均加速度步及截窗速度线性插值积分，求出平均
倾角对初始位移的梯度 g。初速为零，对比零初始加速度与位移差 d 引起的
初始加速度差 −M⁻¹K d。使用自由坐标矩阵，保留模态间的阻尼耦合。

设 P 为质量内积下的保留模态投影，h = (I−P)d。遗漏响应 gᵀh 的绝对值
以 ‖(I−P)M⁻¹g‖_M ‖h‖_M 为界。输出半径假定精确算术、正定质量和
严格质量正交，只针对该离散线性问题，未计特征求解、接触线性化、网格、
积分和测量误差。

One thermal layer, same stack and exposure as above. Values in
10⁻⁹ nrad. Parentheses give the omitted-space radius. Even at 128
steps with consistent acceleration the 128-mode discrepancy exceeds
the 32-mode one, while the radius decreases. These are separate
time grids, without an extrapolation or a time error bound.

一热层，同上环境和曝光，单位 10⁻⁹ nrad，括号为遗漏子空间半径。
即使 128 步且初始加速度满足平衡，保留 128 模态的偏差仍大于保留
32 模态的偏差，半径却减小。各档时间网格独立比较，未外推或限定时间误差。

| Retained / 保留 | Steps / 步 | Zero / 零 | Consistent / 平衡 |
|---:|---:|---:|---:|
|32|8|4.151 (1113.02)|2.825 (591.99)|
|128|8|7.521 (397.54)|4.210 (210.86)|
|32|128|2.696 (756.40)|2.621 (738.94)|
|128|128|5.033 (270.44)|4.915 (264.21)|

### Update the tangent during a ramp / 温升时逐步更新切线

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_initial_ramp
```

On the one-layer prepared temperature add 0.01 K times
(x/L)(1−z/D)t/(6 µs), with length L and thickness D. This is a
prescribed field. Both static starts use the same nodal histories.
Compare their nonlinear replay difference to two discrete adjoints.
The first freezes the initial contact and material tangent. The
second rebuilds the integrated contact tangent and bulk damping
at each right endpoint of the tighter static start. Compare the
zero-acceleration columns to replay. Consistent acceleration is a
separate linear control. The tangent uses the contact integration
rule at the reference displacement. Quadrature changes, finite
changes of contact, stopping and cancellation remain in the
discrepancy.

一热层准备温度上叠加 0.01 K × (x/L)(1−z/D)t/(6 µs)，L、D 为长度
和厚度。两档静力初态共用指定节点温度历程。非线性回放作差，对比两种
离散伴随。前者冻结初始接触和材料切线，后者在较严初始静力解的每个
右端点重新求积分接触切线和实体阻尼。用零初始加速度列对照回放，
平衡加速度列为单独线性控制。切线按基准位移上的接触积分规则计算，
差异中仍有求积变化、有限接触变化、停止误差及相消影响。

At eight steps on the same stack the replay difference is
6.615063 × 10⁻⁶ nrad. Subtracting the frozen and varying predictions
gives +1.952 × 10⁻¹² and −8.929 × 10⁻¹⁴ nrad. The smaller difference
on this ramp does not bound the error on coupled paths.

同一环境八步回放差为 6.615063 × 10⁻⁶ nrad。分别减冻结和逐步更新
预测得 +1.952 × 10⁻¹² 和 −8.929 × 10⁻¹⁴ nrad。该指定温升下的
偏差缩小不能限定耦合历程误差。

### Propagate the small difference / 直接推进微小位移差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for t in 1e-14 1e-11; do
  python -Werror -m benchmarks.fixture_initial_ramp --dynamic-N "$t"
done
```

For the same prescribed nodal temperatures, the two solves share
mass, damping, bulk stiffness and thermal load. Write B for the shoe
trace, p = Bu − gap for the signed penetration vector and J for
the matrix integrated over the active part of the face. The discrete
shoe force is BᵀJp. With 0 and 1 denoting reference and changed runs,

```
Bᵀ(J₁p₁ − J₀p₀) = BᵀJ₁B(u₁ − u₀) + Bᵀ(J₁ − J₀)p₀.
```

Use J₁ on the left of the incremental equation and the negative of
the last term as a load. Advance two columns with a common factorization
per step. One carries the initial displacement difference, the other
the load. This avoids subtracting large final tilts. It still requires
both nonlinear contact histories. The two contributions depend on
which run supplies the matrix. Solver residual differences and
roundoff are excluded from the equation and can affect the comparison.

同一指定节点温度下，两解共用质量、阻尼、实体刚度和热载荷。B 是接触
迹映射，p = Bu − 间隙，J 是活动面上的积分矩阵。上式 0、1 分别指
基准和改变后的解。将 J₁ 对应刚度放在增量方程左侧，末项取负作载荷。
每步共用矩阵分解，两列分别推进初始位移差和载荷项，避免直接相减
大倾角。仍需两条非线性接触历程，分项依赖选哪条路径作矩阵。方程
没有计入求解残差之差及舍入，二者会影响对照。

For reference_matrix, put J₀ on the left and replace p₀ by p₁ in
the load. Both forms give the same combined history in exact arithmetic
on two exact endpoint solutions. Their isolated contact terms need
not agree. matrix_choice_nrad subtracts the second combined mean from
the first. Inspect replay_minus_combined_nrad separately. Small
disagreement between these reconstructions does not establish that
the original nodal states were accurate.

reference_matrix 改用 J₀ 作左端，载荷中的 p₀ 换成 p₁。若两档端点
解和运算均精确，合成历程相同，但单独的接触分项可以不同。
matrix_choice_nrad 是前一种总均值减后一种。另看直接回放减增量的
replay_minus_combined_nrad。两种重建差异很小也不能证明原节点解精确。

At 10⁻¹⁴ N on the same stack the combined means differ by
2.54 × 10⁻²¹ nrad, while direct replay minus the first reconstruction
is −8.99 × 10⁻¹⁴ nrad. Both isolated contact contributions
(+5.84 and +6.20 × 10⁻¹⁶ nrad) are smaller than that discrepancy.
The contact contribution remains numerically unresolved.

同一环境下取 10⁻¹⁴ N，合成均值相差 2.54 × 10⁻²¹ nrad，但直接回放
减第一种重建为 −8.99 × 10⁻¹⁴ nrad。两个单独接触分项 +5.84 和
+6.20 × 10⁻¹⁶ nrad 均小于该偏差，接触贡献仍属数值未决。

### Trace the replay discrepancy / 追踪回放偏差

The same fixture_initial_ramp command now saves both motions. For the
changed matrix convention above, let u, v and a denote changed minus
reference displacement, velocity and acceleration on the free degrees
of freedom. At each new endpoint recompute

```
r = M a + D v + K₁ u − Bᵀ(J₀ − J₁)p₀
q = u − u_old − h v_old − (h/2)² (a_old + a)
s = v − v_old − (h/2) (a_old + a)
```

The common applied load cancels before evaluating r. K₁ includes the
bilateral supports and changed stop. defects.records reports spatial
maximum absolute values in N, m and m/s. Use longdouble for these
differences (see mantissa_bits), then solve in binary64. Add r to
the load and q and s to the displacement and velocity predictors
respectively, each in its own column. defects.means_nrad gives their
signed exposure contributions and the combined prediction including
the original two columns. Compare it to nodal_nrad obtained by
subtracting states before applying the probe. replay_minus_nodal_nrad
isolates the change from subtracting separately evaluated readings.

上节同一命令保存两条运动历程。u、v、a 分别为自由节点位移、速度和
加速度的改变后减基准差。按上式计算每步平衡和两项运动学偏差。
共同热载荷先消去，K₁ 含双向支承和改变后的限位刚度。
defects.records 给出绝对值空间最大值，单位依次为 N、m、m/s。
差值用 longdouble（有效位数见 mantissa_bits），求解用双精度。
把 r 加到载荷，q、s 分别加到位移和速度预测，各自单列推进。
defects.means_nrad 给出有符号曝光贡献及连同原两项的合计。
nodal_nrad 先减节点再算读数，replay_minus_nodal_nrad 给出
改为分别取读数后相减带来的差异。

On Linux x86_64, Python 3.12.14, NumPy 2.6.0 and SciPy 1.18.1,
eight steps at 10⁻¹⁴ N give +2.72031 × 10⁻¹², −2.54465 × 10⁻¹⁴ and
+8.27 × 10⁻¹⁸ nrad from r, q and s. Replay minus nodal is
+1.37 × 10⁻¹⁵ nrad, larger than the +5.49 × 10⁻¹⁶ nrad contact term.
Nodal minus combined is −3.39 × 10⁻²¹ nrad. This checks bookkeeping
on the stored synthetic solutions. The balance term includes rounding
and assembly differences. It cannot establish physical accuracy or
resolve contact effects.

上述 Linux 环境八步、10⁻¹⁴ N 下，r、q、s 分别贡献 +2.72031 × 10⁻¹²、
−2.54465 × 10⁻¹⁴、+8.27 × 10⁻¹⁸ nrad。回放减节点差 +1.37 × 10⁻¹⁵
nrad，超过接触分项 +5.49 × 10⁻¹⁶ nrad。节点差减合计为 −3.39 × 10⁻²¹
nrad。此处仅核对合成解的分项记账，平衡项含舍入与组装差异，
物理精度和接触贡献仍未决。

### Fix the initial fields / 固定初场

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_fixed_ramp
python -Werror -m benchmarks.fixture_fixed_ramp --delta-K 1e-14
```

Hold the initial temperature and static displacement arrays equal,
with zero initial velocity and acceleration. Keep the 10⁻¹¹ N static
and 10⁻¹⁴ N dynamic tolerances. Perturb only the final ramp amplitude
of 0.01 K by delta_K, default 10⁻¹² K. The eight saved endpoints span
6 µs. For the two prescribed paths, balance gives the largest absolute
nodal temperature change and free-force residuals. Recompute each path
in longdouble from stored velocities and accelerations, assembled bulk
and damping matrices, thermal force, bilateral springs and active shoe
matrices. difference_N measures the maximum absolute component of the
residual vector difference. Rounding and grouping differ from the
solver's effective equation and from the incremental check in defects.

With changed operators on the left, the source terms in sources_nrad
are propagated separately to the 0.5–1.5 µs mean. For bulk stiffness
H, damping D and thermal force f they are f₁ − f₀, (H₀ − H₁)u₀,
(D₀ − D₁)v₀ and the previous contact return. Here u₀ and v₀ refer
to the reference motion **at the current endpoint**. all_loads uses
their sum. A small closure error tests the algebra with the same
assembled data. It gives no bound on cancellation in assembling those
loads, the discretization error or the true response.

固定初始温度、静力位移，初速度和加速度均为零。静力、动力容差
分别为 10⁻¹¹、10⁻¹⁴ N。只改变 0.01 K 温升终幅，默认增加 10⁻¹² K。
八步共 6 µs。balance 给出节点温度最大绝对变化和自由节点平衡残差。
用已有运动、组装的实体与阻尼矩阵、热载荷、双向支承和接触矩阵，
逐条路径用 longdouble 复算。difference_N 是残差向量之差的最大
绝对分量。运算分组及舍入与求解时的有效方程、defects 增量核对均有差别。

以上四项为热载荷、弹性、阻尼和接触返回，按改变后的算子分别推进至
0.5–1.5 µs 曝光均值。u₀、v₀ 是当前步末的基准位移和速度。
all_loads 对载荷之和推进。闭合偏差只检查同一批组装数据的代数关系，
不能约束载荷组装的相消、离散误差或真实响应。

On the same NumPy 2.6.0 stack, changing delta_K from 10⁻¹² to 10⁻¹⁴ K
moves the thermal term from −1.30707 × 10⁻¹¹ to −1.20212 × 10⁻¹³ nrad,
the elastic term from +4.02070 × 10⁻¹³ to −1.81063 × 10⁻¹⁴ nrad and
the balance term from +1.17297 × 10⁻¹² to +7.02009 × 10⁻¹⁴ nrad.
The elastic sign change in this synthetic calculation remains unresolved.

同一 NumPy 2.6.0 环境，增幅由 10⁻¹² 降至 10⁻¹⁴ K，热载荷项从
−1.30707 × 10⁻¹¹ 变为 −1.20212 × 10⁻¹³ nrad，弹性项从
+4.02070 × 10⁻¹³ 变为 −1.81063 × 10⁻¹⁴ nrad，平衡项从
+1.17297 × 10⁻¹² 变为 +7.02009 × 10⁻¹⁴ nrad。此合成算例中
弹性项变号仍未决。

### Assemble the change within each element / 单元内直接组装增量

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_fixed_ramp --elements
python -Werror -m benchmarks.fixture_fixed_ramp --elements --delta-K 1e-14
```

Keep both original motions. For this comparison only, recompute
the thermal, elastic and damping sources from the two replayed
mechanical nodal temperature fields. Interpolate their difference
directly. Let x, y be the old and new temperature offsets at one
quadrature point, d the interpolated change, s the stiffness slope,
a the expansion coefficient at the reference and b half its slope.
The change in relative stiffness is sd. The change in relative
stiffness times integrated expansion is

```
d [a + (b + as)(x + y) + bs(x² + xy + y²)].
```

This finite difference retains the cubic term. Test virtual work
against exact simplex moments with a one-ulp amplitude change and a
25% reduction. The benchmark retains the original contact return and
left operators. defects now absorbs differences between the two source
assembly methods. Absolute residuals in balance still use each original
assembly. Rounding in the prescribed temperatures and their transfer
remains.

保留两条原运动历程。将传给力学的两组节点温度先相减再插值，
重算热力、弹性和阻尼三项。x、y 是求积点前后温差，d 是插值得到的
变化，s 为相对刚度斜率，a 是参考温度处的膨胀系数，b 是其斜率的一半。
相对刚度变化为 sd，上式给出相对刚度乘积分热应变之差，保留三次项。
用单纯形精确矩核对幅值改变一个浮点间隔和下降 25% 的虚功。
接触返回和左端算子保持原值。defects 此时也含两种组装方法之差，
balance 仍按原组装重算绝对残差。指定温度和场传递的舍入仍在。

On the same stack, the two perturbations now give elastic terms
−4.72501 × 10⁻¹⁵ and −4.72185 × 10⁻¹⁷ nrad. Both signs agree in
this evaluation. The thermal terms are −1.29449 × 10⁻¹¹ and
−1.29382 × 10⁻¹³ nrad. Replay means and both absolute equilibrium
records are unchanged. The incremental balance terms of
+1.45395 × 10⁻¹² and +6.13653 × 10⁻¹⁴ nrad still exceed the elastic
contributions. The physical sign remains unresolved.

同一环境下，两档单元差分弹性项均为负，分别为 −4.72501 × 10⁻¹⁵ 和
−4.72185 × 10⁻¹⁷ nrad，热力项为 −1.29449 × 10⁻¹¹ 和
−1.29382 × 10⁻¹³ nrad。回放均值与两条绝对平衡记录不变。增量平衡项
+1.45395 × 10⁻¹² 和 +6.13653 × 10⁻¹⁴ nrad 仍超过弹性分项，
物理符号未决。

### Differentiate the ramp / 温升幅值导数

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_ramp_direction
```

For the 0.01 K ramp, propagate the amplitude derivative from zero
initial change. At time fraction r the input direction is
r(x/L)(1−z/D), transferred to the mechanical mesh before multiplying
by a small amplitude. For a temperature offset t, the derivative
of the cubic material factor above is a + 2(b + as)t + 3bst².
With primes denoting amplitude derivatives, use the load

```
f′ − H′ (u + βv)
```

at the reference endpoint. β is the stiffness coefficient in
Rayleigh damping. The left operator uses the current active shoe
matrix. This assumes that movement of the zero-pressure boundary
has zero first variation of force and that no finite area is exactly
at the gap. Motion of numerical quadrature points and changes in
iteration count are outside this derivative. Compare centered
differences of complete nonlinear replays. These share the mesh
and material law. Pass `--checks` without values to skip those solves.

0.01 K 温升，初始变化为零。在时间比例 r 处直接传递方向
r(x/L)(1−z/D)，无需先乘小增幅。材料三次因子对温差 t 的导数为
a + 2(b + as)t + 3bst²。上式撇号为幅值导数，β 为瑞利阻尼中
刚度项系数，u、v 取基准步末值。左端使用当步活动接触矩阵。
假定零压力边界移动不贡献一阶力，且没有有限面积恰好位于间隙处。
不含数值求积点移动及迭代次数变化。与完整非线性回放的中心差分
对照，两者共用网格与材料律。只传 `--checks` 不带数值可略去差分。

On the same stack at eight steps the synthetic tangent is
−12.952972035 nrad/K. Centered minus tangent is +4.44 × 10⁻⁹
and +2.23 × 10⁻⁷ nrad/K at 10⁻⁴ and 10⁻⁶ K. Repeat with
`--steps 16 --checks` to obtain −19.651327241 nrad/K.
Agreement on the coarse discretization leaves time error unresolved.

同一环境八步合成切线为 −12.952972035 nrad/K。10⁻⁴、10⁻⁶ K 的
中心差分减切线为 +4.44 × 10⁻⁹、+2.23 × 10⁻⁷ nrad/K。
加 `--steps 16 --checks` 后为 −19.651327241 nrad/K。
同一粗离散下的吻合仍未解决时间误差。

### Compare sensitivities at common times / 在共同时刻比较灵敏度

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_ramp_gate
```

For the same amplitude derivative, double the number of steps on
the full 6 µs ramp. Hold the physical exposure fixed. Compare three
cubic Hermite means using both tilt and tilt rate at each retained
time. Denote the coarse trajectory by A, the fine trajectory at
only the coarse times by B and the full fine trajectory by C.
endpoints_nrad_K is B−A and sampling_nrad_K is C−B. These terms
depend on the interpolant. They partition the observed change,
without bounding remaining errors.

The original linear velocity rule integrates from the left tilt.
It reaches the stored right tilt when the displacement increment
equals the step times the mean endpoint velocity. In that case the
Hermite cubic reduces to the same quadratic. Skipping fine points
can break that identity, so inspect shared_endpoint_mismatch_nrad_K
and the three anchor-minus-Hermite values. Use `--gate` with opening
and closing times in seconds for a different window.

同一温升幅值导数，在 6 µs 历程上逐档倍增步数，固定曝光窗口。
三次 Hermite 插值同时使用所留时刻的倾角和角速度。A 为粗解均值，
B 为细解只取粗时刻的均值，C 为细解均值。endpoints_nrad_K 为 B−A，
sampling_nrad_K 为 C−B。两项依赖插值方法，只分解观测到的变化，
不限定剩余误差。

原线性速度插值从左端倾角积分。若位移增量等于步长乘两端速度均值，
则达到右端存值，三次 Hermite 也退化成同一二次式。跳过细步后
这一等式可能失效，可查 shared_endpoint_mismatch_nrad_K 和三种
左端积分与 Hermite 的差。可用 `--gate` 指定开闭时刻，单位为秒。

With the same stack and exposure, 8→16 and 16→32 steps change the
mean derivative by −6.69836 and −1.52042 nrad/K. The endpoint terms
are −6.67474 and −1.51828 nrad/K, the sampling terms −0.02361 and
−0.00214 nrad/K. Applying the left anchor rule to decimated samples
instead changes B by +1.70847 and +0.35754 nrad/K. Time propagation
remains unresolved even though sampling terms are relatively small.

同一环境和窗口，8→16 和 16→32 步均值导数变化 −6.69836 和
−1.52042 nrad/K。共同时刻项 −6.67474 和 −1.51828 nrad/K，
采样项 −0.02361 和 −0.00214 nrad/K。对跳点后的历程改用左端积分，
B 会变化 +1.70847 和 +0.35754 nrad/K。采样项较小，时间推进仍未决。

### Replay with the initial tangent / 初始切线回放

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 8 16; do
  python -Werror -m benchmarks.fixture_ramp_direction --steps "$n" --checks --frozen
done
```

Move operator changes to the right of the derivative equation.
Factor the effective initial matrix once. Use four columns with the
same zero initial change. fixed retains the time-dependent derivative
load computed on the reference motion. For bulk stiffness H and
contact stiffness S, the other three loads are

```
elastic    (H₀ − Hᵢ) xᵢ
damping    β(H₀ − Hᵢ) yᵢ
contact    (S₀ − Sᵢ) xᵢ
```

Here xᵢ and yᵢ are the displacement and velocity derivatives from
the evolving tangent calculation at the current endpoint. In exact
arithmetic the four means sum to that calculation's mean. This is
an accounting identity that uses the full trajectory. It does not
predict the response of a different physical support. The fixed term
still contains the influence of step size on the reference motion
through the load.

把导数方程中算子随时间的变化移到右端。分解一次初始有效矩阵，
四列从零变化起步。fixed 保留基准运动上的时变导数载荷。H 为实体
刚度，S 为接触刚度，xᵢ、yᵢ 是逐步更新切线所算的步末位移、速度
导数。精确运算下四项均值之和等于原导数。这一恒等式依赖整条
已知轨迹，不能预测换支承后的真实响应。fixed 仍通过右端载荷包含
基准运动对步长的依赖。

On the same stack, fixed changes from −12.95295651 to −19.65129698
nrad/K. The sum of the three operator terms changes by only
−1.473 × 10⁻⁵ nrad/K. The contact contribution alone changes from
+1.80225 × 10⁻⁵ to +1.28040 × 10⁻⁵ nrad/K. Both reconstructions differ
from the direct tangent by less than 4 × 10⁻¹³ nrad/K. Propagation
and time-dependent forcing still need separate checks.

同一环境下 fixed 从 −12.95295651 到 −19.65129698 nrad/K。
三项算子贡献之和仅变化 −1.473 × 10⁻⁵ nrad/K。接触分项从
+1.80225 × 10⁻⁵ 到 +1.28040 × 10⁻⁵ nrad/K。两次重建与直接切线差
均小于 4 × 10⁻¹³ nrad/K。传播和时变载荷仍待分别核对。

### Fixed linear ramp in continuous time / 固定线性升温的连续时间对照

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_ramp_laplace --steps 8 16 32 64 128 256 512 1024 --orders 12 20 28
```

Hold the initial bulk and stop tangents, mass M and damping D fixed.
Also hold the load shape fixed. With initial displacement u₀ and
zero initial velocity, use F = f′ − H′u₀ evaluated at the initial
temperature for the final spatial direction. Apply F t/T with T = 6 µs.
The resulting linear model differs from the preceding fixed column,
which retained a time-dependent load shape. Start the derivative at
zero displacement and velocity. For probe p the Laplace transform of
the accumulated tilt derivative is

```
pᵀ (K + sD + s²M)⁻¹ F / (T s³).
```

K includes the initial contact and bilateral supports. At each exposure
edge use a vertical contour with Euler averaging, then subtract and
divide by the window duration. Compare with Newmark average acceleration
using the same spatial operators. The numerical inversion has separate
shift and truncation errors. Neither method resolves the evolving
contact or the spatial discretization.

固定初始实体和接触切线、质量 M、阻尼 D，同时固定载荷形状。
以初始位移 u₀ 和零初速度，在初温下用终幅方向求 F = f′ − H′u₀，
施加 F t/T，T = 6 µs。上节 fixed 列仍保留载荷形状随时间的变化，
两者模型不同。导数的初始位移和速度均为零。上式为测量向量 p 所取
累积倾角导数的拉普拉斯变换。K 包含初始接触和双向支承。分别在
窗口两端用竖直线求积与欧拉平均反演，相减除以窗宽。与相同空间
算子的 Newmark 平均加速度法比较。反演另有平移与截断误差，
两法都不能确定时变接触或空间离散的精度。

On the same stack the shift 12 inversions at orders 12, 20, 28 give
−21.63997226, −21.63997240 and −21.63997240 nrad/K. Repeat with
`--shift 10 --orders 16 --steps 64` to obtain −21.63996980 nrad/K.
Newmark gives −12.95287146, −19.65125259, −21.17167553 and
−21.63951461 nrad/K at 8, 16, 32 and 1024 steps. The large change
between the first two meshes persists in this fixed model. Equal
printed digits across orders do not cover contour shift error.

同一环境平移参数 12、阶数 12、20、28 反演分别为 −21.63997226、
−21.63997240、−21.63997240 nrad/K。用
`--shift 10 --orders 16 --steps 64` 改算得 −21.63996980 nrad/K。
Newmark 取 8、16、32、1024 步时分别为 −12.95287146、−19.65125259、
−21.17167553、−21.63951461 nrad/K。前两档大幅变化在此固定模型下
仍出现。两阶打印数值相同不能覆盖平移参数误差。

### Cancel the first repeated image / 消去首个重复像

```sh
python -Werror -m benchmarks.fixture_ramp_laplace --lower-shift 10 --orders 12 16 --steps 64
```

Consider exact transforms and the infinite trapezoidal sum, **before**
Euler truncation. At time t the frequency spacing π/t periodizes the
causal primitive A with period 2t after exponential weighting. Undoing
the weight gives a sum of A((2j+1)t) qʲ for j ≥ 0 with q = exp(−2 shift).
Here the underlying linear ramp continues past the gate. Two shifts
with q_high < q_low therefore remove the j=1 term by taking
(high − r low)/(1 − r), r = q_high/q_low.

Assume symmetric positive definite stiffness K and mass, and symmetric
positive semidefinite damping. For a unit step of F the initial energy
about the static equilibrium K⁻¹F cannot increase. The displacement
in the K norm is at most twice the dual norm of F. Integrating once
for the ramp and again for the primitive gives

```
|A(t)| ≤ sqrt(pᵀK⁻¹p) sqrt(FᵀK⁻¹F) t² / T.
```

Use the sum of the two edge bounds divided by the exposure duration.
Multiply by the sum of (2j+1)² qʲ starting at j=1 for one shift.
For paired.remaining_alias_nrad_K start at j=2 and combine the two
tails with absolute extrapolation weights. These are conditional
image budgets computed with floating-point solves. They exclude
matrix asymmetry, rounding, finite Euler sums and spatial errors.
They cannot certify printed digits of the numerical inversion.

在无限梯形求和、变换精确的条件下，频率间距 π/t 对应周期 2t。
还原指数权后，第 j 项为 A((2j+1)t) qʲ，q = exp(−2 shift)，
A 为线性加载持续延伸的累积读数。对两个平移参数按上式组合可消去
j=1 项。假设质量、刚度对称正定，阻尼对称半正定。对阶跃 F，
相对静力平衡的能量不增，位移的刚度范数不超过 F 对偶范数的两倍。
积分两次并除以 T 得上式。窗口两端各自取界，相加除以窗宽，
再乘从 j=1 开始的 (2j+1)² qʲ 级数。组合时从 j=2 开始，用外推
权重绝对值相加。这些量按浮点求解估计，只约束上述条件下的重复像，
不含矩阵非对称性、舍入、有限欧拉求和截断或空间误差，不能保证
反演的有效位数。

On the same stack, single-shift estimates at 10 and 12 are
8.68 × 10⁻⁴ and 1.59 × 10⁻⁵ nrad/K. The paired image estimate is
9.44 × 10⁻¹⁴ nrad/K, yet orders 12 and 16 give −21.639972307 and
−21.639972445 nrad/K. The discrepancy exceeds that estimate.

同一环境平移 10 和 12 单独估计为 8.68 × 10⁻⁴ 和 1.59 × 10⁻⁵ nrad/K，
组合后重复像估计为 9.44 × 10⁻¹⁴ nrad/K，但 12、16 阶结果分别为
−21.639972307 和 −21.639972445 nrad/K，两阶差仍超过重复像估计。

### Finite Euler sums / 有限欧拉求和

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_ramp_euler --orders 12 16 20 28 36
python -Werror -m benchmarks.fixture_ramp_laplace --orders 16 28 --lower-shift 10 --steps 64
```

Use the previous symmetric model with bulk stiffness H, support
stiffness S ≤ Ω² M and damping αM + βH, α ≥ 0, β > 0.
Estimate Ω² by the largest absolute row sum of S divided row by row
by the mass diagonal and then by the smallest eigenvalue of the
diagonally normalized local P2 mass. Assembly and restriction to free
coordinates preserve the local lower inequality for M.

For a complex vector of unit mass norm let b and w be its quadratic
forms in H and S. Divide its dynamic stiffness by 1+βs. For y = Im s > 0,

```
Im [ b + (s²+αs+w)/(1+βs) ]
  = (y/β) [1 + (αβ−1−β²w)/|1+βs|²].
```

Hence for y² > Ω² + β⁻² the original dynamic stiffness has modulus
at least y² g(y), g(y)=1−(Ω²+β⁻²)/y². This bounds the inverse in mass
coordinates because every normalized quadratic form obeys the same
lower bound. The primitive transform is analytic there and bounded
by C/(y⁵ g(y)), C the two mass-dual norms of p and F multiplied
together and divided by T.

Euler averaging of partial sums ending at n through 2n applies the
binomial weights to their alternating remainders. Reindex the tails.
The result is an alternating sum starting at j=n+1 of nth forward
differences divided by 2ⁿ, up to sign. For index k ≥ j, integrate the
nth derivative over n unit steps. On every such center use Cauchy's
estimate with radius r k in **index** units, r=n/(n+5) by default.
The minimum imaginary frequency there is yₖ=(1−r)kπ/t. Bound each
term by n! C / [(2rk)ⁿ yₖ⁵ g(yⱼ)]. If g(yⱼ) ≤ 0 report unresolved.
Sum by the first term times 1+j/(n+4) using an integral, then scale
by exp(shift)/t. Combine edges and shifts with absolute weights.

以上模型要求对称，实体刚度 H，支承刚度 S ≤ Ω² M，阻尼 αM + βH，
α 非负且 β 为正。对支承绝对行和逐行除以质量对角，再除以对角归一化
单元质量矩阵的最小特征值，取最大值估计 Ω²。单元质量下界在组装和
截取自由度后仍成立。质量范数为一的复向量，其 H、S 二次型为 b、w。
动态刚度除以 1+βs 后虚部如上。若 g(y) 为正，原动态刚度二次型的模
至少为 y²g(y)，由此得质量坐标下的逆范数界，累积量变换模至多
C/(y⁵ g(y))。C 为测量与载荷的质量对偶范数之积除以 T。

对 n 至 2n 项末端的交错余项作二项权平均，重排为从 j=n+1 起的
n 阶前向差分交错和，系数绝对值 2⁻ⁿ。差分化为导数在 n 个单位
区间上的积分。第 k 项在各积分中心按索引半径 rk 作柯西估计，
默认 r=n/(n+5)，圆盘内最低虚频 yₖ=(1−r)kπ/t。若 g(yⱼ) 非正则
未决。否则按上式逐项取界，利用 k 的 −(n+5) 次方衰减，首项乘
1+j/(n+4) 控制总和，再乘 exp(shift)/t。两端与两档按绝对权合并。

On the same stack paired 16 and 28 give −21.639972444944 and
−21.639972444976 nrad/K. Paired Euler estimates at 16, 28 and 36
are 2.75 × 10⁻³, 4.57 × 10⁻¹² and 6.43 × 10⁻¹⁸ nrad/K, separate
from the image estimate of 9.44 × 10⁻¹⁴. These estimates use floating
norms and the symmetric idealization. Assembly asymmetry and rounding
in all solves and sums remain unbounded.

同一环境 16、28 阶双平移结果 −21.639972444944 和 −21.639972444976
nrad/K。16、28、36 阶组合欧拉截断估计 2.75 × 10⁻³、4.57 × 10⁻¹²、
6.43 × 10⁻¹⁸ nrad/K，另有重复像估计 9.44 × 10⁻¹⁴。范数按浮点
估计，模型假设对称，未约束组装非对称性与求解、求和的舍入。

### Switch damping on live contact / 活动接触下切换阻尼

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 8 16; do
  python -Werror -m benchmarks.fixture_ramp_damping --steps "$n"
done
for n in 8 16 32; do
  python -Werror -m benchmarks.fixture_ramp_damping --steps "$n" --depth 9
done
```

Share the initial static displacement, zero velocity and acceleration,
prescribed temperature snapshots and assembled bulk matrices. At each
endpoint solve the nonlinear one-way contact separately for zero
damping, mass only, bulk stiffness only and both. Defaults are
α = 635.18/s, β = 1.02558 µs. The 0.01 K ramp spans 6 µs. mass and
bulk subtract the undamped reading from each single-term case.
total subtracts it from the two-term case. interaction is total
minus both single effects. Compare the 0.5–1.5 µs mean to the final
tilt at 6 µs. Here the results are in nrad for actual changes of
the synthetic motion, with no division by a temperature increment.

For each history use a separate Bernstein subdivision of the stored
quadratic penetration on the stop. force_N begins at the first step
and refers to the integrated positive normal force at saved times.
initial_force_N is shared. The signed intervals combine independent
endpoint bounds and may overestimate. depth affects only this check.
These intervals exclude trajectory, contact solve, time and roundoff
errors. Prescribed temperatures omit any damping heat return.

共用初始静力位移，初速度与加速度均为零。指定温度历程及组装的
实体矩阵相同。无阻尼、仅质量项、仅实体刚度项和双项分别在每步末
求解单边非线性接触。默认 α = 635.18/s、β = 1.02558 µs，6 µs 内
温升幅值为 0.01 K。mass、bulk 和 total 是两种单项及双项分别减去
无阻尼结果。interaction 为总变化减去两个单项变化。对照 0.5–1.5 µs
均值及 6 µs 末值。倾角按合成运动变化量给出，单位 nrad，不除以温差。

对每条已存二次穿透场独立作 Bernstein 细分，force_N 从第一步末
开始给出正压力积分，共用初值见 initial_force_N。有符号变化按独立
区间合并，可能偏宽。depth 只调整这一复核，不计轨迹、接触求解、
时间及舍入误差。指定温度下没有反馈阻尼热。

With the same stack at 8, 16 and 32 steps the mass-only changes of
mean tilt are −79.54, +3.57 and +5.10 × 10⁻⁶ nrad respectively.
At 32 steps total gives +1.46696 nrad in the exposure and −8.82749
nrad at the end. At 16 steps the mass-only final force difference
spans zero at depth 6 but lies within [2.233, 2.321] µN at depth 9.
At 32 steps and depth 9 it lies within [2.241, 2.330] µN, while
the interaction lies within [−0.654, −0.475] µN. The sign of the
mass-only mean in the time limit remains unresolved.

同一环境 8、16、32 步仅质量项的均值变化依次为 −79.54、+3.57、
+5.10 × 10⁻⁶ nrad。32 步总变化在曝光均值为 +1.46696 nrad，末值为
−8.82749 nrad。16 步仅质量项末端力变化在深度 6 跨零，深度 9
在 [2.233, 2.321] µN 内。32 步深度 9 对应 [2.241, 2.330] µN，
交互项在 [−0.654, −0.475] µN 内。仅质量项的均值变化在时间极限下
仍未定号。

### Mass damping by endpoint / 逐步核对质量阻尼

```sh
python -Werror -m benchmarks.fixture_mass_return
```

Replay both nonlinear contact paths through the first endpoint at
or after the exposure closes. steps counts the entire 6 µs ramp.
Hold β fixed (default zero), change α from zero to 635.18/s.
Use the damped endpoint matrices on the left. On the right pair
−αM v₀ with each endpoint load adjoint, where v₀ is the motion
without mass damping at that endpoint. Pair the contact return
from the two active matrices separately. Inspect positive and
negative damping sums for cancellation. The residual against
the direct nodal replay includes solver and kinematic defects.
All terms share the computed trajectories.

steps 仍指完整 6 µs 升温步数。两条非线性接触历程只推进至覆盖
曝光结束的首个端点。固定 β（默认零），α 从零改为 635.18/s。
左端取改变后的矩阵。右端逐步将 −αM v₀ 与载荷伴随配对，
v₀ 是该步末无质量阻尼时的速度。另计两活动矩阵产生的接触返回。
对照阻尼正负项的相消。与直接节点差回放的偏差包含求解和运动学
缺陷，各分项共用合成轨迹。

### Independent time inversion for mass damping / 质量阻尼独立时间反演

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_contour --orders 12 24 48 72
python -Werror -m benchmarks.fixture_mass_contour --orders 48 --shift 15 --betas 0 5e-9 1e-8 1.8e-8 1.9e-8 2e-8 1.02558e-6
for beta in 1e-8 2e-8; do
    python -Werror -m benchmarks.fixture_mass_return --steps 32 64 128 --beta "$beta"
done
```

Freeze the initial tangent and differentiate the prescribed ramp at zero
amplitude. Keep all 1572 mass-normalized modes of the supported system.
For Laplace frequency s the modal operator is diagonal with entries
s(s+α)+(1+sβ)λ, minus sβ Tᵀ H T. Here H is the extra stiffness outside
the bulk on 39 DOFs and T restricts modes to these DOFs. Solve for this
trace first to exclude support damping. Contract the undamped-in-mass
load response with the transposed damped probe response using −sα
times their bilinear product. This resolvent identity avoids subtracting
two nearly equal tilts. Divide by the ramp duration and s³ for the
integrated ramp, invert at both gate edges and difference per unit time.
linearized_nrad scales the derivative by 0.01 K.

冻结初始切线，在零幅值处对指定升温求导。保留有支承系统全部
1572 个质量归一化模态。在拉普拉斯频率 s，模态算子为对角项
s(s+α)+(1+sβ)λ 减 sβ Tᵀ H T。H 是实体之外的附加刚度，T 将
模态限制到这些刚度涉及的 39 个自由度。先在这些自由度求解，
以排除支承阻尼。取无质量阻尼的载荷解及加入质量阻尼的转置
探针解，双线性积乘 −sα 得响应差，避免相近倾角直接相减。
除以升温时长与 s³，在曝光两端分别反演积分再取差除以窗宽。
linearized_nrad 是导数乘 0.01 K。

Mean changes in 10⁻⁶ nrad / 均值变化，单位 10⁻⁶ nrad

| β (ns) | Frozen 48, shift 15 / 冻结 | Live 32 / 非线性 | Live 64 | Live 128 |
|---|---:|---:|---:|---:|
| 10 | +3.36006 | +2.28355 | +0.99902 | +2.56120 |
| 20 | −0.60173 | −1.04642 | −1.94842 | −1.02885 |

At β = 18 and 19 ns the frozen estimate changes from +0.17441 to
−0.21463 in these units. This is a numerical sign change on one
linearization. The eigensolve uses the lower triangle. Neither contour
agreement nor the table bounds assembly asymmetry, rounding, inversion,
space or evolving-contact errors. The nonlinear time limit remains open.

同一单位下 β = 18、19 ns 的冻结估计分别为 +0.17441、−0.21463。
此数值反号仅属固定线性化。特征求解用下三角。不同反演参数的
一致性和表中数值均不能约束组装非对称、舍入、反演、空间离散及
接触演化误差。非线性时间极限仍未决。

### Adaptive time integration with moving contact / 接触演化与自适应时间积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_rk --frozen --betas 0 1.8e-8 1.9e-8 --tolerances 1e-6 1e-8
python -Werror -m benchmarks.fixture_mass_rk --tolerances 1e-6 1e-8
```

Use DOP853 with time measured as fraction x of the 6 µs ramp.
Carry displacement change, duration times velocity and the integral
of displacement projected on the normalized probe, all in metres.
The absolute tolerance is the requested relative tolerance times
10⁻¹² m. Read the integral at both gate edges using dense output.
Run the baseline without mass damping (α=0) and α=635.18/s separately,
both with the same consistent mass and bulk damping β. The explicit
method can be expensive for large β. It shares spatial assembly,
the prescribed thermal field and contact integration with Newmark.

The evolving calculation preassembles the affine change in stiffness
and cubic change in thermal force for the fixture material laws.
Recover higher powers from changes at x=±1 and the derivative at zero.
Keep the initial force imbalance and evaluate cut pressure at every
stage. The frozen calculation retains only the first variation, with
the static state treated as exact. Its mean changes at β=0, 18 and
19 ns and tolerance 10⁻⁸ differ from order 48, shift 15 inversion by
less than 2 × 10⁻¹⁴ nrad. Agreement tests time integration only.

以 6 µs 升温时长为单位，记时间为 x。DOP853 状态包括位移增量、
速度乘升温时长和位移沿归一化探针投影对 x 的积分，均以米计。
绝对容差为相对容差乘 10⁻¹² m。通过连续插值读取曝光两端积分。
分别积分 α=0 和 635.18/s，保持一致质量与实体阻尼 β。显式方法
在 β 较大时可能耗时。空间组装、指定温场和接触积分与 Newmark
共用。

演化计算预组装此材料律的一次刚度变化和三次热载变化，通过
x=±1 处增量与零点导数恢复高次项。保留初始力不平衡，每一阶段
重算切割接触压力。冻结计算只保留一阶变化，视静态解为精确。
在 β=0、18、19 ns 及相对容差 10⁻⁸ 下，冻结均值变化与 48 阶、
平移 15 反演之差均小于 2 × 10⁻¹⁴ nrad。该一致性仅核对时间积分。

With moving contact at β=18 ns the change is +1.747618 and
+1.747622 × 10⁻⁷ nrad as the tolerance decreases. At 19 ns it is
−2.142810 and −2.142807 × 10⁻⁷ nrad. The opposite signs persist
in this calculation. Solver tolerances do not bound the contrast
or prove a unique zero between these samples.

接触演化时，随容差减小，β=18 ns 的差值为 +1.747618 和 +1.747622，
19 ns 为 −2.142810 和 −2.142807，单位均为 10⁻⁷ nrad。两档保持反号。
求解容差不能充当差值误差界，也不能证明两点间只有一个零点。

### Frequency bands at zero bulk damping / 无实体阻尼时的分频误差

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_bands
```

At β=0 all mass-normalized supported modes of the frozen tangent
decouple. For each mode solve from rest for the undamped response
and the change in response at α=635.18/s. The latter is a damped
oscillator loaded by −α times the first velocity. Integrate both
by an augmented matrix exponential including a ramp and a primitive.
Separately use Newmark with the same clipped exposure as the live
model. Weight by modal load and probe projections times 0.01 K.
Each cut in Hz belongs to the band above it. Inspect signed error
(discrete minus exponential) and the sum of absolute modal errors.
The latter depends on the basis within repeated eigenspaces.

在 β=0 时，冻结切线的质量归一化有支承模态解耦。逐模态从静止
求解无阻尼响应和加入 α=635.18/s 后的变化。后者为有阻尼振子，
载荷取前者速度乘 −α。增广升温斜坡与积分量后求矩阵指数。
另用与演化模型同窗的 Newmark 积分。权重为载荷与探针各自的
模态投影相乘再乘 0.01 K。切分点以 Hz 计，归入高侧频带。
对照离散减矩阵指数的有符号误差与逐模态绝对误差之和。后者
在重根子空间内依赖所用的基。

Errors in 10⁻⁶ nrad / 误差，单位 10⁻⁶ nrad

| Steps / 步数 | All / 总计 | <1 MHz | 1–2 MHz | 2–3 MHz | ≥3 MHz | Absolute sum / 绝对值和 |
|---|---:|---:|---:|---:|---:|---:|
| 32 | −2.39430 | +3.88408 | −5.98044 | −0.31996 | +0.02202 | 199.53050 |
| 64 | −3.93543 | +1.20414 | −6.03977 | +0.89213 | +0.00807 | 83.92588 |
| 128 | −1.51921 | +0.30640 | −1.98492 | +0.09010 | +0.06922 | 28.36691 |

From 32 to 64 steps the positive cancellation below 1 MHz fades
while the 1–2 MHz error persists. The total moves further from
the exponential value +7.495247 even as the absolute sum falls.
This explains nonmonotonicity for the frozen synthetic model only.
No bound on moving contact, spatial resolution or roundoff follows.

32 到 64 步，低于 1 MHz 的正项抵消减弱，1–2 MHz 负误差仍在。
即使绝对值和下降，总值也更偏离矩阵指数的 +7.495247。这只解释
冻结合成模型的非单调性，不约束演化接触、空间分辨率和舍入误差。

### Pair the two time errors / 两种时间误差的配对

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_pair
python -Werror -m benchmarks.fixture_mass_pair --beta 1.8e-8
```

Take the mass-damping contrast on the evolving fixture and subtract
the same contrast on the initial tangent at **the same time step**.
The two adjoints use the same initial stiffness and their own damping.
At each endpoint contract their difference with the initial imbalance,
the linearized ramp and the remaining thermal load. The latter two
sum to Δf − ΔK u₀ for bulk stiffness change ΔK. For each path contract
its own adjoint with −ΔK(u−u₀), −β ΔK v and the initial minus current
active pressure matrix acting on current penetration. Subtract the
two paths after these contractions. This contact term measures the
departure from the frozen tangent on both paths. It differs from the
contact return between two evolving tangents in fixture_mass_return.

用演化模型的质量阻尼差减去初始切线模型**相同步长**下的质量阻尼差。
两个伴随共用初始刚度，分别使用各自的阻尼。逐端点将伴随之差与
初始不平衡、线性化升温及剩余热载配对。后两项之和为 Δf − ΔK u₀，
ΔK 是实体刚度变化。每条轨迹各自将伴随与 −ΔK(u−u₀)、−β ΔK v
以及初始减当前活动压力矩阵作用于当前穿透量的结果配对，再相减。
此处接触项衡量两条轨迹各自偏离冻结切线的影响。fixture_mass_return
则在两种演化切线之间计算接触返回量。

At β=0 the paired differences are +3.9202, +3.7226 and +3.5980 ×
10⁻¹⁰ nrad at 32, 64 and 128 steps. Compare +3.5264 × 10⁻¹⁰ nrad
from subtracting the two DOP853 contrasts at tolerance 10⁻⁸.
The individual Newmark errors were of order 10⁻⁶ nrad. At 128 steps
the elastic and remaining thermal terms are +5.2873 and −1.7001 ×
10⁻¹⁰ nrad. The contact term is smaller in magnitude than the
unreconstructed difference at all three resolutions. Cancellation
in this synthetic example supplies no error bound.

β=0 时 32、64、128 步配对差为 +3.9202、+3.7226、+3.5980 × 10⁻¹⁰ nrad。
DOP853 容差 10⁻⁸ 的两种差值相减得 +3.5264 × 10⁻¹⁰ nrad。
单独的 Newmark 误差为 10⁻⁶ nrad 量级。128 步的弹性项和剩余热载项
分别为 +5.2873 和 −1.7001 × 10⁻¹⁰ nrad。三档接触项的绝对值均小于
重建偏差。本合成例的相消不能给出误差界。

### Paired balance defects / 配对平衡缺陷

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_pair --audit
python -Werror -m benchmarks.fixture_mass_pair --audit --beta 1.8e-8
```

At each endpoint evaluate force balance and both Newmark kinematic
relations on stored paths relative to static rest. Use long double
for the residuals (64 significand bits here), then propagate each
defect in double precision under that path's frozen matrices. Subtract
the undamped-in-mass contributions from the damped ones. At β=18 ns,
128 steps, the discrepancy is +8.9282 × 10⁻¹² nrad. Balance contributes
+8.9076, displacement +0.02017 and velocity −0.000092 in the same
units. After accounting for these terms the discrepancy is about
+5 × 10⁻¹⁶ nrad. The balance term still exceeds the magnitude of the
contact return (−4.0297 × 10⁻¹² nrad). This is a reconstruction of
the stored paths. All three evolving comparisons (32, 64, 128 steps)
remain negative at 18 ns, opposite to the adaptive time result.

在相对静止初场的已存轨迹上，逐端点复核力平衡和两条 Newmark 运动学
关系。残差用长双精度（此处有效位 64 位），再用各自的冻结矩阵以
双精度传播，最后按有质量阻尼减无质量阻尼取差。β=18 ns、128 步时，
偏差为 +8.9282 × 10⁻¹² nrad。同一单位下，力平衡贡献 +8.9076，
位移 +0.02017，速度 −0.000092。扣除后剩余约 +5 × 10⁻¹⁶ nrad。
平衡项仍超过接触返回量（−4.0297 × 10⁻¹² nrad）的绝对值。这仅是
已存轨迹的重建。18 ns 下 32、64、128 步演化对照仍均为负，与自适应
时间积分反号。

### Finer time steps in displacement increments / 位移增量下的时间加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_pair --audit --beta 1.8e-8 --steps 256 512
python -Werror -m benchmarks.fixture_mass_time
python -Werror -m benchmarks.fixture_mass_time --frozen --steps 128 256 512 1024
```

Use the same incremental force function as DOP853, now with implicit
average-acceleration Newmark. At a trial acceleration a evaluate
M (f(x,u,v) − a), where f returns acceleration at the current trial
displacement and velocity. Correct a by solving with the fixed
M + h C₀/2 + h² K₀/4. Here h is the time step, C₀ excludes support
damping and K₀ includes the initial unilateral tangent. Reuse the
factorization but update the force at every trial. Failure to satisfy
the componentwise force tolerance in the correction budget marks the
case unresolved. The reported residual includes the numerical mass
solve. The first command instead solves in absolute coordinates and
uses different assembly and stopping arithmetic. Both start with
zero velocity and acceleration, and keep the stored initial imbalance
in the evolving forces.

这里复用 DOP853 的增量力函数，按隐式平均加速度 Newmark 推进。
对试探加速度 a，按当前试探位移、速度求加速度 f(x,u,v)，取
M (f(x,u,v) − a) 为残差，解固定矩阵 M + h C₀/2 + h² K₀/4
得到加速度修正。h 为时间步长，C₀ 不含支承阻尼，K₀ 含初始
单边接触切线。复用分解，每次试探都更新力。修正次数用尽仍有
分量超过力容差时标为未决。所报残差包括质量矩阵数值求解的影响。
首条命令使用绝对坐标，组装及停止判据的数值算法也不同。两者初始
速度、加速度均为零，演化时保留已存初始不平衡。

At β=18 ns the evolving contrast at 128, 256 and 512 steps in
incremental coordinates is −0.309743, +0.047404 and +0.142573 ×
10⁻⁶ nrad, respectively. The absolute-coordinate values are
−0.309742, +0.047403 and +0.142573. Compare adaptive +0.174762.
The frozen incremental case gives +0.166344 at 1024 steps versus
adaptive +0.174412. The earlier sign reversal is reproduced, and
the new positive results do not certify a limit.

β=18 ns，128、256、512 步位移增量坐标演化差值为 −0.309743、
+0.047404、+0.142573 × 10⁻⁶ nrad。绝对坐标对应 −0.309742、
+0.047403、+0.142573。对照自适应 +0.174762。同一单位下，
1024 步增量坐标冻结值 +0.166344，自适应冻结值 +0.174412。
保留早先反号结果，新增正值也不证明时间极限。

### Does the time comparison survive a change of layers? / 改变层数后时间对照仍成立吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_space
python -Werror -m benchmarks.fixture_mass_space --layers 3 5 6 8
python -Werror -m benchmarks.fixture_mass_space --layers 4 --betas 1.8e-8 --live --tolerance 1e-6
```

Keep the prescribed 20 × 4 × 1 thermal record. Every vertical line of
the 10 × 2 mechanical grid meets thermal vertices on both faces.
Along each such line the transferred temperature is linear through
thickness. Subdividing it preserves the mechanical Q1 temperature
field. Reverse the tetrahedral split in z without changing the probe
locations (4,4,4) and (12,4,4) mm or the bottom stop footprint.
Recompute the static state on each mesh. Use DOP853 and compare
α=635.18/s minus zero. The default holds the initial tangent fixed.
Use --live to evolve contact and material response with the same
prescribed field. Neither run returns heat to the thermal grid.

保持指定的 20 × 4 × 1 温场记录。10 × 2 力学面内网格的每条竖线都在
上下表面对准热网格顶点，传入温度沿竖线为线性。细分厚度仍保持
力学网格上的 Q1 温场。反转 z 向四面体剖分，不改变 (4,4,4) 和
(12,4,4) mm 两测点及底面限位区域。各网格重新求静态解。用 DOP853
计算 α=635.18/s 减零的均值差。默认冻结初始切线，--live 在相同
指定温场下演化接触和材料响应。两者均不回传热量。

Frozen change in 10⁻⁶ nrad, original / reversed split, tolerance 10⁻⁸.
冻结变化量，单位 10⁻⁶ nrad，原剖分 / 反向剖分，容差 10⁻⁸。

| Layers / 层数 | β=0 | β=18 ns |
|---|---:|---:|
| 1 | −4.71319 / +1.12672 | −6.62764 / −3.14682 |
| 2 | +7.49525 / +6.62686 | +0.17441 / +0.37251 |
| 4 | −0.26910 / −1.91069 | −5.84070 / −6.90803 |

Both splits change sign from two to four layers at both damping
settings. The numerical signs on the two-layer problem have no
established spatial validity. The point constraints and in-plane
discretization are still shared.

两档阻尼下，两种剖分从二层变四层均反号。二层数值符号尚无空间
可靠性依据。各档仍共用点约束及面内离散。

### In-plane motion and thermal resampling / 面内位移与温场重采样

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_space --plane-factor 2 --layers 2 --betas 1.8e-8 --tolerance 1e-6
python -Werror -m benchmarks.fixture_mass_space --plane-factor 2 --layers 2 --betas 1.8e-8 --tolerance 1e-6 --resample
```

Double both in-plane counts. In the first command select the two
faces' values at the original 10 × 2 mechanical corners and prolong
that Q1 field. In the second command sample the same source record
at the 20 × 4 corners, retaining additional spatial information.
Both evaluate the same prescribed ramp. Compare the first to the
coarse result for mechanical refinement including the support mesh,
and the two fine runs to each other for the effect of additional
temperature samples. The thermal record stays prescribed throughout.

两个面内方向同时加倍。首条命令取上下两面原 10 × 2 力学网格角点的
温度并延拓该 Q1 温场。第二条在 20 × 4 网格角点重采样同一原始记录，
保留额外的空间信息。两者使用相同的指定升温斜坡。将首条与粗网格
比较可查包括支承网格在内的力学加密影响。两种细网格互相比可查
新增温度样点的影响。热记录始终给定。

Omit --plane-factor 2 for the matching coarse control. At two
layers and β=18 ns the original and reversed contrasts in 10⁻⁶
nrad are +0.174412 / +0.372515 on the coarse grid, +18.220884 /
+18.001360 after prolongation and +18.220894 / +18.001366 after
resampling. The fine-grid static residual reaches 2.79 × 10⁻¹² N.
The small resampling effect has no separate error bound. Mechanical
refinement also changes the representation of point constraints
and local readings.

省去 --plane-factor 2 得匹配的粗网格对照。两层、β=18 ns 时，
以 10⁻⁶ nrad 计，原向 / 反向的粗网格结果 +0.174412 / +0.372515，
延拓后 +18.220884 / +18.001360，重采样后 +18.220894 / +18.001366。
细网格静力残差可达 2.79 × 10⁻¹² N。微小的重采样影响没有单独误差界。
力学加密也改变了点约束和局部读数的离散表达。

### Do point and area readings agree? / 点和面读数是否一致？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 1 2; do
    python -Werror -m benchmarks.fixture_mass_space --aperture --plane-factor "$p" --layers 2 4 --betas 1.8e-8 --tolerance 1e-6
done
```

Keep the point-driven DOP853 time grid and integrate the dense
displacement output over each clipped segment. Four Gauss points
integrate the degree-seven interpolant. Compare point_nrad to
change_nrad from the additional state in the ODE. On this same
trajectory area_nrad replaces the point samples by rectangular
means, x=2–6 and 10–14 mm, each across the entire 8 mm width on
the top surface. Each P2 triangle contributes its area times the
mean of its three edge midpoints. The order of subtraction and
8 mm separation stay fixed. These are distinct synthetic sensors.

保持由点读数参与控制的 DOP853 时间网格，逐段裁至曝光窗后用四点
高斯积分计算七次连续插值的位移均值。将 point_nrad 与常微分方程中
附加积分状态给出的 change_nrad 比较。area_nrad 在同一轨迹上把点
替换为顶面 x=2–6 和 10–14 mm、均跨全宽 8 mm 的矩形均值。每个二次
三角形贡献为面积乘三个边中点的均值。相减顺序与 8 mm 间距不变。
两者代表不同合成传感器。

For these eight frozen cases the point contrasts from the two time
integrals differ by less than 6 × 10⁻¹³ nrad. Area contrasts range
from +79.174 to +80.991 in 10⁻⁶ nrad, while the points range from
−6.909 to +18.221. The smaller spread does not validate a chosen
footprint or bound its continuum error.

八个冻结算例的点读数变化用两种时间积分所得差异小于 6 × 10⁻¹³ nrad。
以 10⁻⁶ nrad 计，面读数变化位于 +79.174 至 +80.991 之间，点读数变化
位于 −6.909 至 +18.221 之间。较小的离散范围不能用来验证测区选择或
给出连续体误差界。

### Horizontal datum sensitivity / 水平基准约束敏感性

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 1 2; do
    python -Werror -m benchmarks.fixture_mass_space --unpin --aperture --plane-factor "$p" --layers 2 4 --betas 1.8e-8 --tolerance 1e-6
done
```

Keep the static solution located by the x and y constraints at the
origin and by the y constraint at (14,0,0) mm. Restore those three
coordinates in the mass, loads and stiffness before integration,
starting with the same displacements and zero velocities. Reindex
the vertical trace to keep the contact geometry unchanged. The
dynamic mass solve needs no in-plane stiffness against rigid motion.
This changes the model of the supports during motion. It is a
sensitivity check for the synthetic fixture, with no release impulse
or changes to the vertical springs.

静态初场仍由原点 x、y 及 (14,0,0) mm 处 y 三个约束定位。时间积分前
在质量、载荷、刚度中恢复这三个自由度，保持相同初始位移和零速度。
重编竖直迹矩阵列号，保持接触几何不变。动态质量求解无需约束面内
刚体运动的刚度。此项改变运动期间的支承模型，仅作合成敏感性
检验，没有附加释放冲量或改变竖直弹簧。

At β=18 ns, 10 × 2 × 2, the point contrast changes from +0.17441
to −5.48193 in 10⁻⁶ nrad for the original split. On 20 × 4 × 2 it
changes from +18.22088 to +15.89718. Over the eight cases without
horizontal pins the area contrasts range from +78.55 to +80.62 in
the same units. Removing the pins does not settle spatial error.

β=18 ns 时，原向剖分 10 × 2 × 2 的点读数差从 +0.17441 变为
−5.48193，20 × 4 × 2 则从 +18.22088 变为 +15.89718，单位均为
10⁻⁶ nrad。取消水平点约束的八个工况中，面读数差位于 +78.55 至
+80.62 之间。解除点约束并未解决空间误差。

### Separate rigid pitch / 分离刚体俯仰

Use the --aperture loop without --unpin. In the same dense readout
pitch_nrad gives the change in whole-body pitch, positive about +y.
Fit the small rigid motion by least squares in volume at uniform
density. For the rectangular body, rotation about the centroidal
y axis is orthogonal to the other five rigid motions. Its nodal
vector is r = (z − zc, 0, xc − x). Multiply the full consistent
volume matrix by r **before** restricting weights to free DOFs.
Check rᵀ V r against volume times (length² + depth²)/12. Divide
rᵀ V u by this inertia, then convert radians to nrad. Subtract this
pitch once to obtain point_residual_nrad and area_residual_nrad.
These residuals depend on the chosen volume reference.

沿用上文 --aperture 循环，不加 --unpin。pitch_nrad 为相同连续插值上整块
材料绕 +y 的俯仰变化。均匀密度下按体积做小运动最小二乘拟合。
长方体绕形心 y 轴的转动与其余五个刚体运动正交，节点向量为
r = (z − zc, 0, xc − x)。先用完整一致体积矩阵 V 乘 r，再限制到
自由度。以体积乘（长度平方 + 厚度平方）/12 核对 rᵀ V r。
将 rᵀ V u 除以此惯量，弧度转换为 nrad。点和面读数各只减去一次
俯仰角，得到 point_residual_nrad 和 area_residual_nrad。
两者均依赖这里选定的体积参考。

In the original 10 × 2 × 2 split the point change +0.17441 combines
+2.69465 pitch with −2.52024 residual, in 10⁻⁶ nrad. In the original
20 × 4 × 2 split these become +18.22088, +2.55102 and +15.66986.
The residual changes sign under refinement. The rigid term alone
does not explain this sensitivity.

原向 10 × 2 × 2 点差 +0.17441 包含刚体项 +2.69465 和残差 −2.52024，
单位为 10⁻⁶ nrad。原向 20 × 4 × 2 时分别为 +18.22088、+2.55102、
+15.66986。加密时残差反号，仅靠刚体项无法解释变化。

### Check pitch by external moments / 由外力矩核对俯仰角

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_torque
python -Werror -m benchmarks.fixture_mass_torque --plane-factor 2
```

Without horizontal pins, rigid pitch θ obeys I(θ″+α θ′) equal to the
sum of pad and stop moments about the centroid. Internal thermal
forces, bulk stiffness and bulk damping do no work on rigid rotation.
Use the initial tangent and motion relative to equilibrium. Integrate
each moment divided by I against the exposure kernel from ramp start.
For a gate [a,b], the kernel at time t is
[J(max(b−t,0)) − J(max(a−t,0))]/(b−a), with
J(h)=(αh + exp(−αh) − 1)/α² and J(h)=h²/2 for zero α.
Expand through h⁸ at αh ≤ 0.01. Split both at the gate edges and at
each step. Eight Gauss points integrate this polynomial times the
degree-seven interpolant. The comparison reuses the trajectory.

The frozen pitch contrast in 10⁻⁶ nrad is +2.33241 (+0.35717 pads
and +1.97524 stop) and +2.34219 (+0.35917 and +1.98302) after
in-plane refinement. The differences between moment and displacement
contrasts are within 2 × 10⁻¹⁵ nrad. This checks a discrete balance
and the readout, without certifying the support model.

无水平点约束时，俯仰角 θ 满足 I(θ″+α θ′) 等于支垫和限位相对形心
的力矩之和。内部热载、实体刚度和实体阻尼对刚体转动不做功。
用初始切线及相对平衡态的运动，分别将两类力矩除以惯量后从升温
起点按曝光核积分。窗 [a,b] 在时刻 t 的核为
[J(max(b−t,0)) − J(max(a−t,0))]/(b−a)，其中
J(h)=(αh + exp(−αh) − 1)/α²，α=0 时 J(h)=h²/2。
αh ≤ 0.01 时展开至 h⁸，在窗边及每步分段，八点高斯积分该多项式
与七次连续插值的乘积。此核对复用原轨迹。

以 10⁻⁶ nrad 计，冻结俯仰差 +2.33241（支垫 +0.35717、限位 +1.97524），
面内加密后 +2.34219（+0.35917、+1.98302）。力矩与位移所得差值的
偏差均小于 2 × 10⁻¹⁵ nrad。仅复核离散平衡和读数，不能验证支承模型。

### Restore horizontal reactions / 恢复水平约束反力

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_torque --pinned
python -Werror -m benchmarks.fixture_mass_torque --pinned --plane-factor 2
```

For the same frozen linearization use c for constrained horizontal
coordinates and f for free ones. The additional external force on c
is M_cf (ü + αu̇) + K_cf (u + βu̇) − F_c(t), using the free increment
u, bulk stiffness and effective ramp F. Project this force onto the
centroidal rigid rotation. The first term contains the same time
operator as the scalar pitch equation. With zero initial increment
and velocity, its integrated contribution pin_mass_nrad uses M_cf u
directly. It includes mass damping and needs no finite differencing.
The remaining terms use the exposure kernel. pin_nrad is their
combined contribution including pin_mass_nrad. Releasing the pins
also changes the other reactions, so this decomposition applies
to the pinned trajectory only.

沿用冻结线性化，c 指水平约束坐标，f 指自由坐标。自由位移增量为 u，
K 为实体刚度，F 为有效升温载荷。约束处新增外力为
M_cf (ü + αu̇) + K_cf (u + βu̇) − F_c(t)，按形心刚体转动投影。
首项含与俯仰方程相同的时间算子。初始增量和初速度为零，因此
pin_mass_nrad 可直接由 M_cf u 的曝光均值计算，已含质量阻尼，
无需差分。其余各项按曝光核积分。pin_nrad 包含 pin_mass_nrad
及其余约束贡献。释放约束还会改变其他反力，此分解只适用于保留
水平约束的轨迹。

The pin contribution changes from +0.35828 to +0.20424 in 10⁻⁶ nrad
when doubling the in-plane resolution. Its cross-mass part falls
from +0.09711 to +0.02514. This is a sensitivity of a point support
on the chosen meshes, without physical stiffness calibration.

面内加倍后水平点约束的贡献从 +0.35828 变为 +0.20424，其中质量
交叉项由 +0.09711 降至 +0.02514，单位 10⁻⁶ nrad。此为选定网格上
点支承敏感性，实际刚度未标定。

### Replace the pins with distributed shear springs / 以分布剪切弹簧替换水平点约束

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_torque --pad-ratio 1
python -Werror -m benchmarks.fixture_mass_torque --pad-ratio 1 --plane-factor 2
python -Werror -m benchmarks.fixture_mass_space --unpin --pad-ratio 1 --aperture --layers 2 --betas 1.8e-8 --tolerance 1e-6
```

After static registration remove the horizontal pins. Apply two
independent tangential springs per unit area on the three bilateral
pads only (24 mm² total), referenced to the initial displacement.
pad-ratio multiplies their normal stiffness 10¹² N/m³ for each of
the x and y directions. Reuse the same degree-four integration of
P2 shape products. These elastic springs have no damping, opening or
slip law. No horizontal spring acts at the unilateral stop. Compare
horizontal_nrad to the vertical pad and stop contributions on this
trajectory. The default ratio zero leaves horizontal motion free
when pins are removed.

静态定位后去除水平点约束。仅在三个双边支垫（总计 24 mm²）上施加
两个独立的单位面积切向弹簧，以初始位移为零力基准。x 和 y 方向的
刚度分别为法向刚度 10¹² N/m³ 乘 pad-ratio，沿用二次形函数乘积的
四次精度积分。这些弹簧无阻尼、开离或滑移模型，单边限位没有水平
弹簧。对照 horizontal_nrad 与同条轨迹上的竖向支垫及限位贡献。
去除点约束时默认比值为零，水平方向自由。

At ratio one the horizontal moment contributes +0.20306 and
+0.20276 × 10⁻⁶ nrad to pitch on the original two-layer splits
at 10 × 2 and 20 × 4. The full pitch changes are +2.53380 and
+2.54331 in the same units. Neither the ratio nor the boundary
model has been measured.

比值为一、原向两层，10 × 2 与 20 × 4 两种网格上水平力矩对俯仰
变化贡献 +0.20306 和 +0.20276 × 10⁻⁶ nrad，俯仰变化总计 +2.53380
和 +2.54331，单位相同。比值及边界模型均无实测依据。

### Conditional time error from the equations / 由方程残差估计条件时间误差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_residual
python -Werror -m benchmarks.fixture_mass_residual --tolerances 1e-11 1e-12
```

Use a fixed initial tangent and a ramp from rest. Target the symmetric
parts of the assembled stiffness K and damping C. Assume nonnegative
energies and positive mass M. On each clipped DOP853 step reconstruct
degree-seven displacement u and physical velocity v independently
from eight Gauss samples. Include any jump at each left endpoint
against the preceding polynomial or zero initial data. Re-evaluate
the prescribed force F and form

```text
d = v − u′
r = F − M v′ − C v − K u
s² = dᵀ K d + rᵀ M⁻¹ r
```

The energy norm of the state error is the square root of displacement
error squared in K plus velocity error squared in M. Its derivative is
at most s by passivity and Cauchy–Schwarz. To bound a displacement
mean, integrate velocity error once more. At physical time t let H be
the fraction of the gate remaining, and J the integral of H from t to
the gate end. The resulting estimate for readout g is

```text
||g||_(M⁻¹) [ ∫ (J s + H ||d||_M) dt
           + Σ (J ||jump||_energy + H ||jump_u||_M) ].
```

Use H and J at the left of each segment and bound each integral
of a norm by the segment length times its RMS. Eight Gauss points
integrate the squared polynomial norms. Add the two radii for a
mass-damping contrast. This conditional estimate omits floating-point
and assembly error, spatial error, model uncertainty and nonlinear
evolution. It assumes the stated matrix properties.

固定初始切线，从静止施加斜坡。目标为组装后的刚度和阻尼对称部分，
假定刚度与阻尼半正定、质量矩阵正定。每个裁剪后的 DOP853 步用八点
高斯节点分别重建七次位移 u 和物理速度 v。左端与上一段右端或零初值
的跳变单计。按上式重新计算运动学缺陷 d、力残差 r 与合成量 s。
状态误差能量范数为位移误差的 K 范数平方与速度误差的 M 范数平方
之和开根。由被动性与柯西不等式，其导数不超过 s。再积分速度误差
来估计位移均值。H 是当前时刻 t 后尚未曝光的比例，J 为从 t 到曝光
结束对 H 的积分，g 为读数向量。按上式逐段取左端的 H、J，以段长乘
均方根约束范数积分，八点高斯可积各多项式平方。两次质量阻尼工况
的半径相加。条件估计依赖所列矩阵假定，未计浮点与组装误差、空间
误差、模型不确定性和非线性演化。

For β=18 ns, 10 × 2 × 2, the point change is approximately +0.17441
in 10⁻⁶ nrad. At tolerances 10⁻⁸, 10⁻¹⁰, 10⁻¹¹ and 10⁻¹² the estimated
radii are 93.67, 1.622, 0.21145 and 0.02791 in the same units.
Only the last of these conditional intervals excludes zero for this
point. At 10⁻⁸ the area and pitch estimates are already positive,
+80.14 ± 20.82 and +2.695 ± 2.132. The spatial reversals remain.

β=18 ns、10 × 2 × 2，点差约 +0.17441，单位 10⁻⁶ nrad。同一单位下，
相对容差 10⁻⁸、10⁻¹⁰、10⁻¹¹、10⁻¹² 的半径估计为 93.67、1.622、
0.21145、0.02791。此点仅最后一档条件区间不含零。面差和刚体差在
10⁻⁸ 已为正，分别为 +80.14 ± 20.82 和 +2.695 ± 2.132。空间反号仍在。

### Follow the change directly / 直接传播质量阻尼差

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_coupled
python -Werror -m benchmarks.fixture_mass_coupled --beta 1.9e-8 --tolerances 1e-8
```

Use the same symmetric frozen equations and assumptions as the
previous estimate. Integrate the baseline and the finite change on
one time grid. The change solves the damped equation with load
−α M v₀, where v₀ is the baseline velocity. Scale its state by
dividing by α times ramp duration during integration. Reconstruct
the physical change for the residual calculation. The baseline
polynomial used in the load has its own velocity error. Bound that
error in the mass norm by the cumulative energy defects and jumps
of the baseline. Each baseline defect at t affects the change with
weight α times the integral of J from t to gate end. For [a,b] this
weight is α [(b−t)³ − max(a−t,0)³] / [6(b−a)] for t ≤ b.
Add base_velocity_nrad to the change's own radius_nrad. Read
combined_radius_nrad before interpreting the sign.

沿用上一节的对称冻结方程及假设。在相同时间网格积分基准和有限差值。
差值满足含质量阻尼的方程，载荷为 −α M v₀，其中 v₀ 为基准速度。
积分时将差值状态除以 α 与升温时长的乘积，计算残差时恢复原量纲。
载荷所用基准多项式也有速度误差。以基准累计能量缺陷和跳变约束
该误差的质量范数。基准在 t 时的缺陷对差值的权重等于 α 乘 J 从 t
到窗末的积分。对 [a,b]、t ≤ b，权重为
α [(b−t)³ − max(a−t,0)³] / [6(b−a)]。将 base_velocity_nrad 与
差值自身的 radius_nrad 相加，以 combined_radius_nrad 核对符号。

At 18 ns the point contrast is +0.174412 in 10⁻⁶ nrad. The radii
at 10⁻⁶, 10⁻⁸ and 10⁻¹⁰ tolerance are about 1.24041, 0.02192 and
0.00038. At 10⁻⁸ the baseline velocity contributes 0.01207 of the
0.02192. At 19 ns the same tolerance gives −0.21463 ± 0.02180.
Opposite signs hold under these conditional time estimates on the
two-layer model only. They do not remove the spatial reversals.

18 ns 点差 +0.174412，单位 10⁻⁶ nrad。容差 10⁻⁶、10⁻⁸、10⁻¹⁰ 的
半径约 1.24041、0.02192、0.00038。10⁻⁸ 时基准速度贡献其中
0.01207。19 ns 同容差得 −0.21463 ± 0.02180。仅在二层模型和这些
时间估计假设下得到反号，空间反号仍在。

### Is a mesh reversal larger than the time error? / 网格反号能否与时间误差分开？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for p in 1 2; do
    python -Werror -m benchmarks.fixture_mass_coupled --layers 4 --plane-factor "$p" --tolerances 1e-7 1e-8
done
```

Keep the same Q1 field during in-plane refinement. Form residual
readout vectors by subtracting the volume pitch vector before
computing the inverse-mass norm. The individual sign checks below
include base velocity transfer. For mesh differences add the two
time radii. Retain the symmetric, frozen, passive-system assumptions
and floating-point exclusions above. Use --reverse to change the
split or --unpin with --pad-ratio to change horizontal restraint.

面内加密保持相同 Q1 温场。先从读数向量减去体积俯仰向量，再计算
质量逆矩阵范数。以下各项定号均含基准速度传播。比较网格差时加上
两个时间半径。沿用上文对称、冻结、被动系统的条件，未计舍入。
--reverse 可改变剖分，--unpin 与 --pad-ratio 可改变水平约束。

At tolerance 10⁻⁷ with β=18 ns, point changes are −5.841 ± 0.246 and
+16.884 ± 0.338 in 10⁻⁶ nrad. After removing pitch, the corresponding
changes are −8.457 ± 0.246 and +14.395 ± 0.338. This time estimate
separates both sign reversals on these particular meshes. For the
area the change from one mesh to the other is only +0.06344, below
the combined radius of 0.09232 at this tolerance.

容差 10⁻⁷、β=18 ns 时，点差 −5.841 ± 0.246 与 +16.884 ± 0.338，
扣除俯仰后分别为 −8.457 ± 0.246 与 +14.395 ± 0.338，单位 10⁻⁶ nrad。
在这些网格上，此时间估计可分辨两种反号。面读数差从一个网格到
另一个仅变化 +0.06344，小于该容差下合计半径 0.09232。

At 10⁻⁸ the two area radii sum to 0.01269, below the estimated
+0.06344 change. Separating two discrete results does not establish
the sign of either error relative to the continuum.

收紧至 10⁻⁸，两个面读数半径之和为 0.01269，小于约 +0.06344 的变化。
能区分两网格结果仍不能确定各自相对连续体的误差方向。

### Evolving material with frozen contact / 温变材料与冻结接触

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_coupled --tolerances 1e-10 1e-11
python -Werror -m benchmarks.fixture_mass_coupled --varying --tolerances 1e-10 1e-11
```

The second command restores the affine change in bulk stiffness,
its contribution to damping and the quadratic and cubic thermal
load terms. Both use the initial contact tangent and take the static
reference as exact. The residual estimate now assumes nonincreasing
stiffness in the energy sense. The prescribed ramp is nonnegative
and the modulus slope negative, so in exact assembly the extra
term from the derivative of stiffness in the energy equation is
nonpositive. For the seven-degree reconstruction the force residual
has degree at most eight. Use nine Gauss points for its squared norm.

At 18 ns in the original two-layer case the point change moves from
+174.41235 to +174.75849 in 10⁻⁹ nrad. The material effect +0.34614
is smaller than the combined time radius 0.75819 at tolerance 10⁻¹⁰.
At 10⁻¹¹ the radius falls to 0.09942. The pitch effect +0.000428
is still smaller than its 0.00227 radius. The estimate does not
include moving contact, assembly or rounding errors.

第二条命令恢复实体刚度的仿射变化、相应阻尼变化以及二、三次热载项。
两者都冻结初始接触切线，视初始静力参考为精确。残差估计另假定刚度
在能量意义下不增。指定升温斜坡非负，模量斜率为负，在精确组装下
能量方程中的刚度导数项非正。七次重建的力残差最高八次，平方范数用
九点高斯积分。

原向二层、18 ns，点差从 +174.41235 变为 +174.75849，单位 10⁻⁹ nrad。
材料影响 +0.34614，在容差 10⁻¹⁰ 下小于合计时间半径 0.75819，
10⁻¹¹ 时半径降至 0.09942。刚体俯仰影响 +0.000428 仍小于其半径
0.00227。未计接触演化、组装与舍入误差。

### Contact switching under bounded motion / 有界位移下的接触切换

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_front --width-nm .1 --depth 8 --partitions 32
```

On the initial two-layer P2 shoe, let p be penetration and let d
bound absolute normal displacement everywhere. Exactly the points
with −d < p ≤ d can switch under some such displacement. Bracket
both positive areas for p ± d by subdividing the initial triangles,
then clipping the vertex interpolant shifted by a bound on its
quadratic defect. For any particular increment u the scalar departure
from the initial tangent is
(p+u)₊ − p₊ − 1[p>0]u. It lies between zero and (d−|p|)₊.
Integrating the switchable area from 0 to d gives the integral
of that envelope. Left and right sums enclose it by monotonicity.

At an assumed 0.1 nm the initial active area is 7.65517–7.65527 mm²,
the switchable area 0.31442–0.31460 mm² and the integrated envelope
15.225–16.226 µN after multiplying by 10¹² N/m³. The lower endpoint
describes the envelope only. Actual motion may leave the area unchanged
and the remainder zero. This synthetic calculation excludes rounding,
initial equilibrium and mesh errors. The assumed displacement still
needs verification on the evolving solution.

原向二层 P2 鞋面，设初始穿透为 p，处处法向位移绝对值不超过 d。
在允许位移中可切换的点恰为 −d < p ≤ d。细分三角形，以顶点插值
加减二次偏差界后裁切，分别包围 p ± d 的正区面积。对实际增量 u，
偏离初始切线的标量余项 (p+u)₊ − p₊ − 1[p>0]u 在零与
(d−|p|)₊ 之间。把可切换面积从零积分至 d 得到包络积分，利用单调性
以左右和夹逼。

假设 d 为 0.1 nm，初始活动面积 7.65517–7.65527 mm²，可切换面积
0.31442–0.31460 mm²，乘以 10¹² N/m³ 后包络积分 15.225–16.226 µN。
下限只针对包络。实际运动可能不改变活动面积，余项也可能为零。
此合成计算不含舍入、初始平衡和网格误差。位移假设仍需对演化解核验。

### Propagation through moving contact / 演化接触的误差传播

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_tube --width-nm .1 --levels 1
python -Werror -m benchmarks.fixture_mass_tube --width-nm .15 --levels 48
```

Keep the preceding affine material and assume an exact static reference
and exact initial tangent. Compare the *moving* unilateral stop solutions
with the reconstructed frozen-contact baseline and damped-minus-baseline
motions. Within a trial width d the scalar remainder above is 1-Lipschitz
in u and vanishes outside the switchable band. With its area bounded by
A, let S = 10¹² A in N/m. Bound every normal evaluation in the inverse
mass norm by g, the largest dual norm of the subdivided P2 Bernstein rows.
Bound the reconstructed normal motion by U on each time piece using
degree-seven Bernstein coefficients in time and those same spatial rows.

For mass-norm displacement error P and energy norm E (including velocity),
front-load all local residual and jump allowances at the left endpoint.
Then propagate the positive comparison system P′ = E,
E′ = g S (U + g P) by the constant-coefficient hyperbolic solution.
For the difference path, use its own U, P and E and add α times the
baseline end-of-piece energy bound to E′ to cover the velocity forcing.
Accept a piece only when the sum of U + g P for both paths is strictly
below d. This rules out a first exit by continuity, including within the
piece. Use the final P on each clipped piece to bound its mean error.
Only moving_radius_nrad includes these terms. Other radii still describe
the frozen-contact time comparison.

The single 0.1 nm trial fails. With 48 widths up to 0.15 nm the required
width is at most 0.12347 nm. In 10⁻⁶ nrad the area change is
80.138 ± 40.328, pitch 2.695 ± 4.131 and point 0.175 ± 181.492
(rounded). Only the area separates from zero here. The conditional
estimate excludes spatial discretization, cut assembly including the
initial tangent, equilibrium and rounding errors. All inputs are synthetic.

沿用温变材料，假设静力参考和初始切线精确。将演化单边接触解与冻结
接触的基准和阻尼差重建轨迹比较。试探宽度 d 内，标量余项对 u 的
利普希茨常数为 1，可切换带外为零。面积上界为 A，令 S = 10¹² A，
单位 N/m。取细分 P2 伯恩斯坦行向量的最大逆质量范数 g，包围处处
法向取值增益。结合各时间段七次伯恩斯坦系数得重建法向位移上界 U。

以 P 表示位移误差的质量范数，E 表示含速度的能量范数。把各段局部
残差和跳跃额度提前至段首，再由双曲函数精确传播比较方程 P′ = E，
E′ = g S (U + g P)。差轨迹使用自身的 U、P、E，另给 E′ 加上 α 乘
基准段末能量界，计入速度驱动。两条轨迹的 U + g P 之和严格小于 d
才接受该段，从连续性排除段内首次越界。用截窗各段末 P 界定均值误差。
仅 moving_radius_nrad 含上述各项，其他半径仍针对冻结接触的时间误差。

单档 0.1 nm 未决。48 档至 0.15 nm 时所需宽度至多 0.12347 nm。
单位 10⁻⁶ nrad，面读数差约 80.138 ± 40.328，俯仰 2.695 ± 4.131，
点差 0.175 ± 181.492，只有面读数可定号。条件估计不含空间离散、
含初始切线的裁切组装、静力平衡及舍入误差。全部为合成输入。

### Local shoe gains / 鞋面局部增益

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32
```

Keep the 64 triangles after two subdivisions separate. Restrict each
gain g, reconstructed peak U and switchable stiffness S to its triangle
and sum g S (U + g P) before integrating the comparison system. Require
both motions together to fit the same trial width on every triangle.
The resulting width bound is 0.09149 nm with the assumptions above.
In 10⁻⁶ nrad the area and pitch changes are about 80.138 ± 14.977 and
2.695 ± 1.534. The point change 0.175 ± 67.401 remains unresolved.
The single global-width failure remains part of the comparison.

两次细分后保留 64 个三角形，分别计算局部增益 g、重建峰值 U 与可切换
刚度 S，先求和 g S (U + g P) 再积分比较方程。每个三角形上两项运动
合计都须在同一试探宽度内。沿用上述假设，位移界为 0.09149 nm。单位
10⁻⁶ nrad，面读数和俯仰差约 80.138 ± 14.977 与 2.695 ± 1.534。
点差 0.175 ± 67.401 仍未决。保留全局单档验证失败。

### Initial cut integration / 初始裁切积分

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_cut --depths 10 --orders 12 24 48
```

Keep the order-12 static displacement fixed throughout. Shift each
mixed triangle's vertex interpolant down and up by the quadratic guard.
On each resulting positive region integrate the full P2 shape outer
product times 10¹² N/m³. The affine cuts leave triangles or complements
of triangles. The 3×3 transformed Gauss rule integrates degree four
plus the linear Jacobian exactly. Since each outer product is positive
semidefinite, the exact tangent lies between these matrices in quadratic
form for **every** trial vector, even with signed P2 shapes.

Subtract the candidate tangent from both and take congruences with
the Cholesky factor of T M⁻¹ Tᵀ for nodal trace T. Extreme eigenvalues
enclose the mass-normalized error on the trace subspace. The largest
lower eigenvalue or negated smallest upper eigenvalue also bounds its
norm from below. For force, apply the lower matrix to the initial
penetration. On each omitted strip true pressure is at most twice
the guard times stiffness. Multiply the integrated allowance by the
trace gain and use both triangle inequalities in the inverse mass norm.

At depth 10, order 12 gives a tangent error norm between 1.399 and
2.135 million s⁻² and a force error between 1.476 and 1.562 in
10⁻⁹ √kg m/s². Orders 24 and 48 give force upper bounds 0.081 and
0.044 in the same units. Both force lower bounds vanish. Do not infer
resolution of tiny eigenvalues near roundoff. These synthetic checks
exclude rounding, mesh error and changes in the equilibrium position.

固定 12 阶静力位移。将混合三角形的顶点插值上下移动二次偏差界，
在对应正区积分 P2 形函数外积乘 10¹² N/m³。仿射裁切留下三角形或其
补集，变换后的 3×3 高斯公式精确积分四次乘积及一次雅可比因子。
外积半正定，即使 P2 形函数变号，真切线对任意试向量的二次型仍在
两矩阵之间。分别减候选切线，用节点迹 T 的 T M⁻¹ Tᵀ 的 Cholesky
因子作合同变换，以极端特征值夹逼迹子空间的质量归一化误差。下矩阵
最大特征值、上矩阵最小特征值取负也给出范数下界。力用下矩阵作用于
初始穿透，遗漏带内压力不超过两倍偏差界乘刚度。积分后乘迹增益，在
逆质量范数下应用正反三角不等式。

深度 10，12 阶切线误差范数 (1.399–2.135)×10⁶ s⁻²，反力误差
(1.476–1.562)×10⁻⁹ √kg m/s²。24、48 阶反力上界同单位 0.081、
0.044，下界均为零。舍入附近的微小特征值不作定论。合成检验未计
舍入、网格误差和平衡位置变化。

### Motion from the computed static position / 从计算静位形出发

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32 --cut-depth 10
```

Start both motions from rest at the computed position. Add the inverse
mass norm of its static residual plus the cut force allowance to the
baseline energy rate. This common forcing cancels directly in the
difference but still enters through baseline velocity. Add B (V + P)
to **both** comparison energy rates using their respective motions.
Here B is the mass-normalized tangent error bound above and V bounds
the minimum mass norm of any extension of the reconstructed normal
trace. At each Bernstein control z that norm is ‖L⁻¹ z‖₂ for
L Lᵀ = T M⁻¹ Tᵀ. The extension suffices because the tangent error
acts only on that trace.

At depth 10 the inverse mass residual 2.965×10⁻¹¹ √kg m/s² is below
the cut force error lower bound. Including both and tangent error gives
width ≤ 0.09149 nm and radii 14.977, 1.534 and 67.404 in 10⁻⁶ nrad
(area, pitch, point). Point remains unresolved. This accounts for an
initial imbalance during motion. Starting at the true static equilibrium
may change the result. Other assembly, mesh and rounding errors remain
outside this synthetic estimate.

两条轨迹从计算位形静止出发。给基准能量变化率加初始静力残差的逆质量
范数及裁切反力额度。共同驱动在差方程中直接抵消，仍通过基准速度传递。
两条比较方程的能量变化率分别加 B (V + P)，B 为上文质量归一化切线误差
界，V 为重建法向迹的最小质量范数延拓的上界。对各伯恩斯坦控制量 z，
该范数为 ‖L⁻¹ z‖₂，其中 L Lᵀ = T M⁻¹ Tᵀ。切线误差仅作用于该迹。

深度 10，残差逆质量范数 2.965×10⁻¹¹ √kg m/s²，低于裁切反力误差
下界。两者及切线误差均计入，宽度 ≤ 0.09149 nm。面、俯仰和点读数
半径分别为 14.977、1.534、67.404，单位 10⁻⁶ nrad，点差仍未决。
此处计算从不完全平衡初态出发的运动。改用精确静平衡初态可能改变
结果。其他组装、网格及舍入误差仍未计入。

### Equilibrium shift / 静平衡位移变化

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32 --cut-depth 10 --equilibrium
```

Start both exact motions at the equilibrium of the continuous cut law on
this fixed mesh, keeping coordinates relative to the computed position.
Let H contain bulk and bilateral supports only, positive definite with
the specified horizontal constraints. The change e satisfies
(H + Tᵀ J T) e = r for exact initial imbalance r and a secant J between
zero and the fully closed matrix F in quadratic form. Reuse the cut
allowance with H⁻¹ in place of M⁻¹. If the dual H norm of r lies in
[a,b], then a/(1+λ) ≤ ‖e‖_H ≤ b, where λ is the largest eigenvalue of
H⁻¹ Tᵀ F T. Convert b to a mass norm with √tr(H⁻¹ M) and to the comparison
energy norm with √(1+λ) using the candidate tangent instead of F.
Initialize only the baseline errors. The common initial displacement
cancels in the difference.

Here ‖e‖_H is between 1.461×10⁻¹⁶ and 1.409×10⁻¹⁵ √J and the continuous
normal shift is at most 1.547×10⁻¹⁸ m. Area, pitch and point radii still
round upward to 14.977, 1.534, 67.404 in 10⁻⁶ nrad. This is conditional
on the specified assembled elastic model, with no floating-point,
continuum or support uncertainty included.

两条精确轨迹均从固定网格上连续裁切律的静平衡位置出发，坐标仍相对
计算位形。H 仅含实体及双边支承，在指定水平约束下正定。静平衡位移
变化 e 满足 (H + Tᵀ J T) e = r，r 为精确初始不平衡力，割线 J 的
二次型在零和全闭矩阵 F 之间。以 H⁻¹ 替换 M⁻¹ 复用裁切力估计。若 r
的 H 对偶范数在 [a,b] 内，则 a/(1+λ) ≤ ‖e‖_H ≤ b，λ 为
H⁻¹ Tᵀ F T 的最大特征值。以 √tr(H⁻¹ M) 乘 b 得质量范数上界，
以候选切线替换 F 后用 √(1+λ) 乘 b 得比较能量范数上界。只初始化
基准误差，共同初始位移在差中抵消。

此例 ‖e‖_H 为 1.461×10⁻¹⁶ 至 1.409×10⁻¹⁵ √J，连续法向变化至多
1.547×10⁻¹⁸ m。面、俯仰与点读数半径向上取整仍为 14.977、1.534、
67.404，单位 10⁻⁶ nrad。仅针对给定组装弹性模型，未计浮点、连续体
离散与支承不确定性。

### Backward force weights / 反向力权重

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_adjoint
```

Use the affine-material frozen-contact linear equations as a reference
for error transfer. In reverse physical time from the gate end, the
displacement and velocity covectors are M A and M B. Write subscripts
0 and 1 for baseline and difference. With c the bulk damping, integrate

    M A₀′ = −K B₀                    M B₀′ = M A₀ − c B₀ − α M B₁
    M A₁′ = −K B₁ + g χ / H          M B₁′ = M A₁ − (c + α M) B₁

from zero. Here χ is the gate indicator and H its width. Split at
the gate edge, center the degree-seven reconstructions before
differentiation and integrate squared residual norms with nine nodes.
The four jump and residual allowances multiply maximum mass norms of
baseline displacement, baseline velocity, difference displacement and
difference velocity respectively to give nrad. A separate two-coordinate
forward Radau calculation tests this transpose including arbitrary
initial data and simultaneous forcing.

The synthetic point probe gives 0.003315 and 8.666 nrad/N as upper
estimates of integrated absolute shoe weights for the **reconstructed**
baseline and difference adjoints. These alone omit the adjoint defects,
initial errors and the size and timing of shoe forces.

用温变材料、冻结接触的线性方程作误差传递参考。自窗末沿物理时间倒推，
位移与速度对偶向量分别为 M A、M B。下标 0、1 分别表示基准和差，c 为
实体阻尼。上式从零出发，χ 为曝光窗指示函数，H 为窗宽。窗边分段，
七次重建中心化后求导，以九点积分残差范数平方。四个跳跃和残差额度
依次乘基准位移、基准速度、差位移、差速度的最大质量范数得 nrad。
独立双自由度正向 Radau 检验含非零初值与同时施力。

合成点读数的基准、差伴随重建在鞋面的绝对权重积分上界约为 0.003315、
8.666 nrad/N。单看这两个量尚未计入伴随缺陷、初态误差及鞋面力大小
和时序。

### Pairing the two histories / 正反轨迹配对

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32 --cut-depth 10 --equilibrium --adjoint 1e-8
```

Subtract the exact frozen-contact solution from the exact moving one.
The resulting linear error equation is driven by the moving solution's
nonlinear remainder, tangent discrepancy and initial imbalance. It starts
with the shared equilibrium shift on the baseline only. Multiply by the
reconstructed backward covectors and integrate by parts. Bound each
contribution independently.

* Pair forward force bounds with backward B on every overlapping time
  piece. Restrict the shoe weight polynomial to that overlap before
  taking each triangle's maximum. Use the mass-minimal trace projections
  for the tangent discrepancy, and the full mass norm for the algebraic
  imbalance.
* Pair the initial displacement covector with the elastic shift bound.
  Charge adjoint residuals and jumps against the maximum state errors.
  The forward comparison dominates the exact moving-minus-frozen error
  as well as the reconstruction error against moving contact. Indeed the
  exact pair is driven by the same bounded physical force differences
  without reconstruction drift or jumps.
* Add the frozen-contact time radius, including velocity transfer, to
  reach the actual reported estimate. Keep the previous direct bound
  in moving_radius_nrad for comparison.

At β=18 ns on the original two-layer mesh the point difference is
+174.75849 ± 22.503 in 10⁻⁹ nrad. The frozen time term costs 21.924,
the two nonlinear terms together 0.560 and the adjoint defects 0.017
(rounded upward separately). The earlier direct radius 67404 remains
unresolved. The positive result applies only on this mesh with the
synthetic constitutive laws and passive operators above. It excludes
rounding, other assembly errors and discretization in space.

精确演化接触解减精确冻结接触解，所得线性误差方程由演化解的非线性
余项、切线偏差和初始不平衡驱动。共同平衡位移变化只进基准初值。
乘重建反向对偶向量，分部积分后分别估计各项。

* 正向力界与反向 B 在每段交集配对。将鞋面权重多项式限制到该交集，
  再取各三角形最大值。切线项用最小质量范数迹投影，代数残差用全质量
  范数。
* 初始位移对偶向量与弹性位移界配对，伴随残差及跳跃乘状态误差最大值。
  正向比较同时控制精确演化减冻结的误差和演化解相对重建的误差。前者
  由相同的有界物理力差驱动，无重建漂移和跳跃。
* 再加含速度传递的冻结接触时间半径，得到相对所报数值的总界。
  moving_radius_nrad 保留原直接界。

β=18 ns，原向二层网格点差 +174.75849 ± 22.503，单位 10⁻⁹ nrad。
冻结时间项 21.924，两个非线性项合计 0.560，伴随缺陷 0.017，分别
向上取整。原直接半径 67404 仍未决。正号只针对该网格和上述合成
本构与被动算子，未计舍入、其余组装误差和空间离散。

### Signed readouts under moving contact / 演化接触下的读数方向

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for beta in 1.844e-8 1.846e-8; do
    python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32 --cut-depth 10 --equilibrium --adjoint 1e-8 --beta "$beta" --tolerance 1e-10
done
python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .15 --levels 48 --cut-depth 10 --equilibrium --adjoint 1e-8 --layers 1
```

The readings object takes the tighter available radius around the same
estimate and subtracts the volume pitch interval with endpoints reversed.
Both radii remain in changes. The two-layer point changes at β=18.44
and 18.46 ns lie in [2.447, 4.228] and [−5.335, −3.556] in 10⁻⁹ nrad.
Under the same conditional assumptions there is at least one zero
between them. The finite-dimensional stop force is globally Lipschitz
and the other coefficients vary continuously with β. No uniqueness or
monotonicity follows. The point minus pitch is negative at both ends.

At β=18 ns, in 10⁻⁶ nrad, changing one to two layers takes the raw
point from [−6.642, −6.613] to [0.152, 0.198]. With pitch removed
the intervals are [−10.699, −8.314] and [−4.077, −0.963]. The finite
area minus pitch stays positive. All use the same input temperature
and fixed locations. Use --reverse for the reflected z split.
The point reversal survives evolving contact. Neither mesh determines
the continuum sign.

readings 对相同中心值取可用的较小半径，扣除体积俯仰时交换区间端点。
changes 保留两个半径。二层点差在 β=18.44 与 18.46 ns 分别落在
[2.447, 4.228] 与 [−5.335, −3.556]，单位 10⁻⁹ nrad。沿用上述条件，
两者之间至少有一个零点。有限维接触力全局利普希茨，其余系数对 β
连续。不能推出唯一性或单调性。扣除俯仰的点差在两端均为负。

β=18 ns，单位 10⁻⁶ nrad，一层改二层，原始点差由 [−6.642, −6.613]
变为 [0.152, 0.198]。扣除俯仰后分别为 [−10.699, −8.314] 和
[−4.077, −0.963]。面读数扣除俯仰后仍为正。温场输入和位置固定。
可用 --reverse 反射 z 剖分。演化接触下仍有点差反号，两档网格均不能
确定连续体方向。

### Changing horizontal restraint under evolving contact / 演化接触下改变水平支承

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_tube --local --width-nm .1 --levels 32 --cut-depth 10 --equilibrium --adjoint 1e-8 --unpin --pad-ratio 1
```

Release the three horizontal datum constraints. Keep the earlier
distributed shear springs referenced to the registered order-12
position throughout the equilibrium correction and motion. Add their
stiffness to H in both the forward and backward shift estimates. With
free horizontal motion (ratio zero), the positive-definite equilibrium
estimate is unavailable. Use the computed starting position instead.

At 18 ns on the two-layer mesh, in 10⁻⁶ nrad, replacing the pins by
ratio-one springs takes the raw point interval from [0.152, 0.198] to
[−5.569, −5.523]. After pitch subtraction the latter is
[−9.636, −6.524]. The finite area minus pitch stays positive at
[60.077, 93.076]. This reversal concerns assumed restraint only. It
does not identify the real mounting stiffness or bound mesh error.

释放三个水平定位约束。沿用分布剪切弹簧，平衡修正及运动中均以原
12 阶定位位形为弹簧零力基准。正反向静位移估计的 H 都加入水平弹簧
刚度。若水平自由（比值零），正定静平衡估计不适用，可从计算位形起步。

18 ns 二层网格，单位 10⁻⁶ nrad，点约束改比值一弹簧，原始点区间由
[0.152, 0.198] 变至 [−5.569, −5.523]。后者扣俯仰后为
[−9.636, −6.524]，面读数扣俯仰后仍为正 [60.077, 93.076]。
反号只针对假定支承，未识别真实安装刚度，也不界定网格误差。

### Active and advancing area / 接触及继续压入面积

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.fixture_mass_tube --local --contact-history --width-nm .1 --levels 32 --cut-depth 10 --equilibrium
```

The contact object reports time means over 0.5–1.5 µs. Active means
strictly positive penetration. Advancing requires positive normal velocity
there at the same time. Velocity limits cover the **whole** shoe in the
direction of penetration, including detached points. They describe material
motion, not the lateral speed of the contact front.

Use the dense velocity state in physical seconds. Its error in the mass norm
is bounded by the energy comparison on each time piece. Apply the same local
trace gains as for displacement. For the damped path add baseline and
increment before taking time Bernstein extrema, and sum both error radii.
Subdivide the two enclosed P2 fields together. At the finest level bound
their positive intersection from above by the smaller positive area and
from below by the sum minus the triangle area, clipped at zero. Weight by
the gate overlap of each piece.

contact 给出 0.5–1.5 µs 内的时间均值。接触要求穿透量严格为正，继续压入
还要求该处同时具有正法向速度。速度范围覆盖整块鞋面，包括开离点，正向
为压入方向。该速度描述材料运动，不代表接触前沿横向速度。

直接使用以秒为时间单位的速度状态，以每段能量比较约束质量范数下的误差，
沿用位移的局部迹增益。有阻尼轨迹先加基准与增量再取时间 Bernstein 极值，
误差半径相加。两个 P2 场在同一位置同步细分，末级三角形内的共同正面积
上界取两正面积较小值，下界取两者之和减三角形面积后与零取大。按每段
与曝光窗的重叠时长加权。

In the synthetic two-layer damped case at β=18 ns the mean active area
is 7.7232–7.7349 mm², of which 4.4226–6.3449 mm² is advancing. The
normal velocity error allowance reaches 36.91 µm/s. The baseline and
damped intervals overlap. These conditional estimates exclude spatial
discretization and roundoff.

合成二层 β=18 ns 加质量阻尼时，平均接触面积 7.7232–7.7349 mm²，其中
继续压入 4.4226–6.3449 mm²。法向速度误差额度达 36.91 µm/s。基准和
加阻尼区间重叠，条件估计不含空间离散及舍入。

### Stored energy from velocity and from endpoints / 速度积分与端点储能

Repeat the contact-history command above. For both paths compare
`integrated_rate_N` with `force_change_N` and `integrated_power_J`
with `stored_change_J`. The first estimates use the reconstructed
velocity and motion envelopes over the full gate. The second evaluate
the displacement reconstruction at the gate edges and subtract bounds
in reverse order. Both calculations use the same error propagation.

For fixed geometry and stiffness density k, integrate k times normal
velocity on the active area for the compression rate. Multiply by
penetration for stored power. On fully active triangles, integrate
P2 products exactly. Bound pressure uncertainty times signed velocity
using the largest absolute velocity control. On mixed triangles
subdivide together. At the last level use affine cuts for the upper
active area. Bound the means of positive penetration and its square by
convexity at the spatial mean and at the Bernstein controls. Retain
both signs of velocity on a possible cut.

In the damped two-layer run, compression increases by 73.39–216.01 µN
from endpoints and 46.33–239.08 µN by rate integration. Stored energy
increases by 38.55–448.55 fJ from endpoints. Velocity integration
alone gives −37.90 to 524.31 fJ, leaving the sign unresolved. These
conditional results cover the given shoe springs only. They omit bulk
energy, damping work, space discretization and roundoff.

复跑上面的 contact-history 命令。两条轨迹分别比较 integrated_rate_N 与
force_change_N、integrated_power_J 与 stored_change_J。前者用整个窗口
重建的速度与运动包络积分，后者在窗端按位移重建求值并反序相减。两种计算
共用误差传播。

固定几何和刚度密度 k 时，在接触区积分 k 乘法向速度得合力变化率，再乘
穿透量得储能功率。全闭三角形精确积分 P2 乘积，对压力误差项用速度控制值
绝对值的最大值。混合区同步细分，末层用仿射裁切界定可能接触面积。由凸性
用空间平均值及 Bernstein 控制值夹住穿透正部及其平方的均值。可能接触区
保留速度正负两种情形。

二层加质量阻尼时，端点压缩合力增加 73.39–216.01 µN，速率积分给出
46.33–239.08 µN。端点储能增加 38.55–448.55 fJ，仅由速度积分得
−37.90 至 524.31 fJ，符号未决。只计指定鞋面弹簧，未含体内储能、阻尼功、
空间离散及舍入。

### Change in compression due to mass damping / 质量阻尼对合力的影响

Read `contact/damped_minus_baseline` from the same command. At each
physical time, connect the baseline penetration p to the damped one
by p+s d with 0 ≤ s ≤ 1. Integrate the previous force rate and power
formula along s, replacing velocity by the displacement difference d.
Use the propagated **difference** error for d. The absolute baseline
error only alters the swept penetration interval. This includes points
switching on or off the stop. Average the difference over the gate or
evaluate it at each edge and subtract.

For the original two-layer mesh the mean compression increases by
1.308–15.536 nN and the mean spring energy increases by 11.74–53.94 aJ.
The change from opening to closing the shutter is 61.39–95.90 nN larger
in compression and 192.12–293.91 aJ larger in energy. Subtracting
the separate absolute endpoint changes would leave both signs open.
The result is conditional on this discrete synthetic model.

查看同一命令的 contact/damped_minus_baseline。对每个物理时刻，取穿透路径
p+s d，其中 p 为基准，d 为加质量阻尼后与基准之差，0 ≤ s ≤ 1。以 d
代替速度，沿 s 积分前述合力变化率和储能功率公式。d 用差量自身的误差界，
基准绝对误差只影响扫过的穿透区间，包含开闭切换。对差量取窗均值，或在
两窗端求差量后再相减。

原向二层网格平均压缩合力增加 1.308–15.536 nN，平均储能增加 11.74–53.94 aJ。
开窗到关窗之间的合力增量多出 61.39–95.90 nN，储能增量多出
192.12–293.91 aJ。分别相减两条轨迹的绝对端点变化区间仍无法判定这两个符号。
以上仅对该合成离散模型有条件成立。

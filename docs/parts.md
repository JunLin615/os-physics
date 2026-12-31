# Named assembly / 命名装配

Run `os-physics examples/parts.json --fields anchors,max_snap_m`. Named
axis-aligned [cuboids](mesh.md) share one right-handed frame. Each bond
joins two opposing whole faces. Only explicitly bonded nodes merge, and
they must match one to one within tolerance_m. Keep tolerance far below
the smallest spacing and physical clearance. max_snap_m reports the largest
node correction. Confirm the faces and inspect the resolved coordinates.
No sliding, offsets, partial bonds or automatic contact. Check free surfaces
when more than two parts meet, as shared nodes also tie common edges.

An anchor selects a named part plus an exterior face or a unique global
point_m. Rebuilding resolves anchors from geometry. Use fixed_axes for zero
displacements, face traction_Pa or point load_N for global xyz loads. Anchor
means weight vertices equally and omit edge midpoints. The output case is
an independent [solid](solid.md) input usable for VTK export. cell_parts
links each cell to its owner. Save the original case for remeshing.

Synthetic check: two 10 mm segments with zero Poisson ratios under 100 kPa
extend by 1 and 0.5 µm respectively. Refinement preserves the 1.5 µm end
reading. An observation bound to the wrong part fails even if its target
exists on another part.

所有轴对齐长方体共用右手坐标系。仅显式绑定的相对整面合并，节点需在容差内
一一匹配。容差应远小于最小网格间距及实体间隙。重建后检查最大吸附距离、
命名零件和解析出的坐标。约束与受力按全局轴设置，面上给牵引 Pa，点上给力 N。
观察值为顶点等权平均，忽略边中点。输出 case 可独立求解或导出。仅适用于
完美结合，不处理滑移与局部结合。两段合成试件的总伸长应为 1.5 µm。

## Thermal anchors · 命名热边界

```sh
os-physics examples/thermal_parts.json --fields anchors/junction,anchors/heater/mean_temperature_K,fields/balance_W
```

Any anchor can require expected_bounds_m, the two bench xyz corners
(minimum, maximum) of its axis-aligned bounding box. Rebuilding rejects
a coordinate change beyond tolerance_m even if the face name still matches.
Without that guard a face follows its named part. Point anchors remain
fixed in the shared frame. Inspect triangles and area_m2 on thermal faces.

Adding thermal selects [assembly](assembly.md) with perfect thermal
and mechanical bonds. Map conductivity_W_mK by material name and fixed_K
by anchor name. Conflicting temperatures on a shared node fail. Supply
reference_K, an observe face name, and absorption in assembly conventions.
Name one illuminated receiving face for point or footprint sources. Omit
illuminated for a voxel calculation, which uses the entire volume. Source
coordinates stay in the original frame across remeshing. Optional
thermal_baths and radiation map face names to assembly settings without
face indices. The returned case can be rerun independently, and fields
contains the assembly results. Face temperatures use integrated P1 area
means. Displacements still use equal vertex weights.

The synthetic 1 W example puts 10 and 20 K/W in series, giving 310 K
at the junction and 330 K on the heater. Try changing both shape arrays
to [3,3,3]. This check covers matching grids and whole faces only.

任意锚点均可用 expected_bounds_m 限定包围盒的最小和最大 xyz 坐标，
超出 tolerance_m 时即使面名未变也拒算。省略时面跟随零件，点仍按公共
坐标定位。添加 thermal 后按材料名给导热率，按锚点名给恒温，按面名给
观测、热浴和辐射条件。共享节点恒温冲突时报错。点热源或面元需指定
illuminated 接收面，体源省略该项。重建不会移动热源。返回独立可复算的
稳态装配 case，fields 含热弹结果。面温按面积积分，位移仍按顶点等权。
合成例 1 W 依次通过热阻 20 和 10 K/W，热端 330 K、结合面 310 K。
仅限匹配网格、整面完美结合。

## Rebuilding a pulse · 重建脉冲

```sh
python benchmarks/named_pulse.py
python benchmarks/named_pulse.py --emit | os-physics - --fields fields/thermometers/offset/history_K,fields/pose_history
```

Within thermal, set times_s, initial_K matching all fixed nodes,
capacity_J_m3K by material name and optional power_scale and pose_indices
as in [assembly](assembly.md). Each conductivity_law field is a map by
material name. For each thermometers entry replace faces with anchor, the
name of the receiving exterior face. Keep the sensor geometry in the
shared frame. The compiled case contains the resolved indices and can be
replayed. Anchor means describe the final state.

The synthetic 1 W pulse lasts 10 s followed by 10 s cooling. An independent
1D finite-volume control on the same two materials uses harmonic face
conductivities, adaptive BDF steps and half-cell boundary reconstruction.
At 40, 80 and 160 cells per part the switch temperatures are 311.44571,
311.44440 and 311.44407 K. These are numerical comparisons. With 3 bricks
per edge per part and 16 steps per phase the off-centre thermometer gives
311.25358 K then 304.71902 K versus 304.67750 K after cooling in the finest
control. Even sub-picojoule interval imbalance can accompany a 0.19 K
switch error. The 1D control assumes laterally uniform excitation.

thermal 中按材料名给体积热容及 conductivity_law 的各字段。脉冲可采用
统一初温，须与恒温节点一致。thermometers 中以接收面锚点名 anchor
替代编号 faces，保留独立传感器坐标。编译出的 case 可重放，锚点均值为
末态值。合成 1 W 加热十秒再冷却十秒。独立一维有限体积采用调和面热导率、
自适应 BDF 和半格边界重建，要求横向均匀激励。每段十六步、每边三等分
的关断温度仍比细格参照低约 0.19 K，即使逐步能量差小于一皮焦。

### Spatial initial temperature / 空间初温

```sh
python benchmarks/warm_start.py
python benchmarks/warm_start.py --emit | os-physics - --fields fields/thermometers/offset/history_K
```

In thermal.initial_K use a scalar or e.g.
`{"frame":"bench","axes_m":{"x":[0,0.01,0.02]},"values_K":[300,307,310]}`.
Supply increasing coordinates in the assembly frame. Nest positive data
in x,y,z order, omitting invariant axes. Multilinear interpolation samples
the snapped nodes once, clipping only within tolerance_m at grid edges.
Cover all nodes and match prescribed temperatures. The compiled initial_K
can be replayed. Sampling does not conserve the continuous initial energy.

For homogeneous cooling with a fixed left end and insulated remaining
faces the exact rise is 10 sin(πx/0.04) exp(−10⁻⁵(π/0.04)²t) K in SI,
initial excess 40/π J. At 10 s, 32 steps and 4 then 8 axial bricks per part,
initial energy errors shrink from −0.04093 to −0.01023 J but the offset
sensor error grows from +8.94 to +17.47 mK. At 8 bricks and 128 steps
it is −6.20 mK. Refine time and space separately. Transverse counts stay fixed.

初温可给标量或上例同坐标系的递增网格。正温度数组按 x、y、z 顺序嵌套，
省略的轴上取常数。对合并后的节点做多线性插值，网格边缘仅容许 tolerance_m
内的截断，须覆盖全部节点并满足恒温条件。可重放编译后的节点初温。
插值不保证连续初始能量守恒。上式为左端恒温、其余绝热的均质合成冷却解。
横向网格不变，每件轴向四格加密至八格时初始能量误差约减至四分之一，
但 32 步末测温误差从 +8.94 增至 +17.47 mK，八格改用 128 步后为
−6.20 mK。需分别检查空间与时间误差。

### Reflecting faces / 反射面

```sh
python benchmarks/mirror.py
python benchmarks/mirror.py --emit | os-physics - --fields anchors/heater/mirror
```

Add `"mirrors":{"heater":5e-7}` at parts level. Each key names a complete
exterior face anchor, each value a wavelength in metres. Assume uniform
illumination at normal incidence from outside, small slopes and unit
ambient index. At the final state use path = −2 displacement · outward
normal in assembly axes. Area integration over reference triangles
includes quadratic edge motion when present. Fit one affine path plane.
piston_m is its value at center_m. path_gradient is its dimensionless
tangent gradient in xyz. centered_rms_m removes only piston,
residual_rms_m and residual_rms_waves remove piston and gradient together.
Do not add a separate pose contribution. No ray tracing, clipping or
coating phase. This diagnostic is separate from the replayable solid or
assembly case.

For the synthetic heated mirror, four bricks per edge per part give
57.07 and 61.61 nm residual RMS with linear and quadratic mechanics.
Symmetric continuum loading predicts zero tilt, yet fitted y gradients
are −10.39 and −2.63 ppm. Check mesh bias before using the tilt.

在 parts 顶层按外表面锚点名指定波长（米）。假设外部正入射、折射率一、
整面均匀照明、小斜率。末态光程为沿外法向位移的负二倍，按参考三角形
面积积分，二次位移保留边中点。一次拟合平面给出面积中心光程和装配坐标
下的无量纲切向梯度。centered_rms_m 仅去活塞，residual_rms_m 与
residual_rms_waves 同时扣除活塞和倾斜，勿再叠加刚体运动。未计光线传播、
截光或膜相位。编译的底层算例不含该后处理。合成例每件每边四格时一、
二次结构给出 57.07、61.61 nm 残余均方根。对称连续解倾斜为零，但拟合
的 y 梯度仍有 −10.39 和 −2.63 ppm，使用前须检查网格偏差。

### Spring supports and mirror bias / 弹性支承与镜面偏差

```sh
python benchmarks/offset_mirror.py
python benchmarks/offset_mirror.py --emit | os-physics - --fields anchors/heater/mirror
python -m unittest discover -s tests -p test_offset_mirror.py
```

Use `"foundation":{"stiffness_N_m3":1e11}` on an exterior face anchor,
or supply normal_N_m3 and tangent_N_m3 together inside foundation.
Each triangle can receive one distributed linear spring to stationary
ground. Use the returned anchor's foundation_index to read the zero-based
entry in the solid's foundation_resultants. At parts level, mirror_axes
(e.g. "yz") reflects the tetrahedral subdivision about each part's local
midplanes. Use even counts along each selected axis in every part to
keep bonded faces conforming. Optical mirrors are specified separately.

合成例在 base 的 y−、y+ 外表面设置对地分布线性弹簧。每个三角形只能用一次，
可用统一刚度或同时给法向、切向刚度（N/m³）。用锚点的 foundation_index
从零索引结构结果 foundation_resultants。装配顶层 mirror_axes 指定每个零件
以自身中面对称剖分的方向，各件对应方向须偶数格。光学镜面另由 mirrors 指定。

In bench coordinates a 1 W rectangular heater (6 × 10 mm in yz) applies
a 10 s pulse at x = 20 mm, followed by 10 s cooling. Retain the warm
start, temperature-dependent heat capacity and conductivity, convection
and radiation of the enthalpy example. Keep the full 10 × 10 mm mirror.
Below are final y path gradient in ppm and residual RMS in nm for four
bricks per part edge and quadratic displacement. Skew s multiplies base
spring stiffness 10¹¹ N/m³ at y± by 1±s.

| mirror_axes | y offset / mm | s | steps per phase | gradient / ppm | RMS / nm |
|---|---:|---:|---:|---:|---:|
| none | 0 | 0 | 4 | −2.071 | 63.03 |
| yz | 0 | 0 | 4 | 0 | 69.68 |
| yz | 1 | 0 | 4 | −10.426 | 69.40 |
| yz | 1 | 0.1 | 4 | −10.805 | 69.40 |
| yz | 1 | 0.1 | 8 | −8.701 | 64.78 |

The step change exceeds the support effect. At eight steps, two bricks
give −7.070 ppm. The last row's weighted triangular thermometer at
switch-off gives 312.371, 312.479 and 312.586 K for y shifts −100, 0
and +100 µm. This passive sensor cannot alter the mirror. Each case
maps 1 W within roundoff with interval imbalance below 1 pJ.

沿用温变热容、温变导热、暖启动、对流和辐射。在 bench 坐标 x=20 mm
施加 6 × 10 mm 的矩形 1 W 热源，十秒后关断，再冷却十秒。全口径
10 × 10 mm 不变。表中每件每边四格，二次位移，y± 支承刚度乘以
1±s。末态光程 y 梯度的时间步变化大于支承差异，末行改为两格得
−7.070 ppm。末行三角测温斑沿 y 移动 −100、0、+100 µm，关断时读数
依次为 312.371、312.479、312.586 K，测温不反作用于镜面。各例完整
映射 1 W，单步能量差小于 1 pJ。

Independent control / 独立对照。For a free homogeneous coupon with
T−300 = g x, g = 1000 K/m, α = 10⁻⁵/K, remove rigid modes at the origin,
on x and on y as in free(). The displacement
u = αg ((x²−y²−z²)/2, xy, xz) has symmetric gradient αgx I and zero
stress. Thus path at x=L is αg(y²+z²−L²). Over [0,W]² each tangential
slope is αgW and residual RMS is αgW²/√90. Quadratic elements recover
100 ppm and 105.409 nm. This checks sign, displacement and aperture
integration only. The nonlinear supported case has no certified error
bound or experimental validation.

均质自由件用原点及 x、y 轴上约束去刚体运动，上式应变正好抵消热应变。
二次元恢复两个方向各 100 ppm 和残余 105.409 nm。该对照只检验符号、
位移和口径积分，不能为非线性支承算例给出误差界。均未实测。

### Isolating displacement error / 分离位移误差

```sh
python -m pip install scikit-fem
OPENBLAS_NUM_THREADS=1 python benchmarks/offset_hex.py
```

Freeze the full piecewise linear temperature after cooling for the emitted
two-brick case above. Sample inside the original tetrahedra at independent
hexahedral quadrature points. Assemble vector Q2 elasticity and both
spring faces with scikit-fem, then project reflected path by square moments
on x = 20 mm. Check both pad areas and the optical area (each 100 mm²)
and vanishing z slope. The tetrahedral baseline gives −8.49750 ppm in y
and 90.39081 nm RMS. Columns nx, nt are counts per part along x and
each transverse direction. q is the requested thermal load quadrature
order. The piecewise temperature gradient jumps within hexahedra.

固定上述两格导出算例冷却后的四面体分片线性温度场。在独立六面体积分点
求值，用 scikit-fem 重新组装二次位移和两侧弹簧，用正方形矩积分解
x=20 mm 的反射光程。检查两块支承面与镜面各 100 mm²，以及 z 梯度为零。
四面体基准 y 梯度 −8.49750 ppm，残余 90.39081 nm。每件 x 向 nx 格，
各横向 nt 格。q 是热载荷求积阶次，六面体内温度梯度存在跳变。

| nx | nt | q | Q2 y / ppm | Q2 RMS / nm |
|---:|---:|---:|---:|---:|
| 2 | 2 | 4 | −8.45705 | 89.93969 |
| 2 | 2 | 8 | −8.48244 | 89.74807 |
| 4 | 2 | 4 | −8.50836 | 91.79301 |
| 2 | 4 | 4 | −8.51775 | 92.23088 |

Refining either direction reverses the sign of both differences.
Increasing q alone reduces the slope discrepancy but increases the RMS
discrepancy. These differences include load integration error and cannot
bound the shared thermal error. Synthetic only.

单独加密任一方向都使两项差值反号。只提高 q 时梯度差缩小而残余差变大。
差值包含热应变载荷求积误差，无法约束共用温度场的误差。仅合成。

### Independent three-dimensional heat solution / 独立三维热解

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/pulse_hex.py` with scikit-fem
13.0.0. Add `--fields` for full temperature histories indexed by time, x,
y, z on the bench axes in metres. The input is the same two-brick offset
case above. Only input data are shared with the tetrahedral computation.
Use trilinear hexahedra for heat, a consistent enthalpy increment, local
temperature-dependent conductivity, convection and fourth-power radiation.
Newton solves backward Euler steps of 2.5 s. Integrate the rectangular
flux against the surface basis by exact interval moments. Keep the Q2
mechanical mesh at two cells per part edge and load quadrature order 8.
Check the cooling endpoint against tetrahedral nodes and the full aperture.

运行上面的脚本，加 `--fields` 输出 bench 系以米计的坐标及按时间、x、y、z
排列的完整温度历史。与上述偏置双支承两格四面体例只共享输入。独立三线性
六面体热解用一致焓增量、局部温变导热、对流及四次方辐射，后向欧拉每步
2.5 秒，牛顿求解。矩形热流按区间矩精确积分。固定位移二次六面体每边两格，
热载荷求积阶次 8。表中只加密热网格，比较末态四面体节点及全口径。

| heat cells per part edge | max node difference / K | Q2 y / ppm | Q2 RMS / nm |
|---:|---:|---:|---:|
| 2 | 0.6920 | −7.49846 | 56.6367 |
| 4 | 0.8155 | −10.73873 | 55.4529 |
| 8 | 0.8420 | −11.56486 | 56.6116 |

The coarse tetrahedral y slope minus Q2 changes from −0.01506 ppm
with shared temperature to −0.99904 ppm with independent two-cell heat
and +3.06736 ppm at eight cells. Free-node residual sums stay below
0.3 pJ per step. Heat discretization and transfer dominate this comparison.
Fine thermal cells cross mechanical quadrature regions. Neither time nor
load integration error is bounded. Synthetic coupon only.

粗四面体减二次六面体的 y 梯度差从共享温度的 −0.01506 ppm 变为独立
两格热解的 −0.99904 ppm，八格为 +3.06736 ppm。单步自由节点残差和
绝对值小于 0.3 pJ。此比较以热离散和传递影响为主，热网格细分后跨越
机械求积区域，不能据此约束时间误差和载荷积分误差。仅合成试件。

### Separating face load and thermal response / 区分面力与热响应

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/mirror_load.py
python benchmarks/mirror_load.py --emit | os-physics - --fields anchors/heater/mirror
```

Use the [temperature-dependent expansion](solid.md#temperature-dependent-expansion--温变膨胀)
coupon with nonzero Poisson ratios. Add a fixed mirror traction in Pa,
(2×10⁵(y−0.005)−10⁵(z−0.005), 100, −200) in bench metres. Compute
independent Q1 heat (four cells per edge per part), then integrate
expansion directly at Q2 load points. Both mechanical meshes use two
cells per direction per part. Compare to the two-cell tetrahedral heat
solution and quadratic tetrahedral mechanics.

在上述温变膨胀、非零泊松比试件的镜面上叠加所示牵引（Pa），bench 坐标
以米计。独立六面体热解每件每边四格，在二次位移求积点直接计算热应变。
四面体热解每边两格，两种位移网格均每边两格，比较冷却末态。

| Method | thermal y / ppm | loaded y / ppm | loaded z / ppm | loaded residual / nm |
|---|---:|---:|---:|---:|
| tetrahedra | −7.3865 | −9.2799 | −2.9276 | 77.5502 |
| hexahedra | −9.2414 | −11.1437 | −2.9968 | 42.9546 |

Subtracting thermal-only gradients cancels thermal loads by linearity.
Tetrahedron minus hexahedron for the mechanical increment is +0.00879 ppm
in y and +0.06921 ppm in z. The total y difference is +1.864 ppm.
RMS changes cannot be separated by superposition. Synthetic, no error bound.

利用线性叠加，减去纯热梯度可消除热载荷。机械增量的四面体减六面体差值
为 y +0.00879 ppm、z +0.06921 ppm，而合载 y 差为 +1.864 ppm。
残余均方根不满足线性叠加。仅合成，未界定误差。

### Full fields during thermal reversal / 热反转过程全场

```sh
os-physics examples/mirror_cycle.json --fields anchors/end/mirror_history/1/path_gradient,anchors/end/mirror_history/2/path_gradient,fields/snapshots/1/structure/stress_Pa/0
```

Set snapshot_indices in thermal (or directly in a transient assembly) to
unique zero-based time indices. The snapshots list follows request order.
Each row has index, time_s, pose, cell flux_W_m2 and full quasi-static
structure including mid-edge fields at order two. Read nodal temperatures
from history_K using the row's index. Each named mirror gives corresponding
mirror_history rows using the same reference plane at every instant.
Request only pose_indices for smaller records. Shared indices reuse a solve.

The synthetic 300 → 310 → 295 → 300 K boundary sequence yields reflected
y gradients −272.234, +90.479 and +7.292 ppm at 50, 100 and 150 seconds.
These are coarse step readings. The residual reading at 150 s includes
thermal lag. No equilibrium hysteresis or inertia is implied.

在 thermal 或瞬态 assembly 直接指定 snapshot_indices，从零起且不得重复。
按请求顺序返回每个时刻的位姿、单元热流及准静态结构全场，二阶含边中点。
用行内 index 到 history_K 取节点温度。各命名镜面按同一参考面给出
mirror_history。仅取位姿可用 pose_indices。合成边界经历升温、降温再回到
300 K，三个 50 秒步末反射光程 y 梯度依次为 −272.234、+90.479、+7.292 ppm。
回温末态仍有热滞后，粗步结果不能证明平衡态滞回，未计惯性。

### Ramp or step / 斜坡与阶跃

```sh
python benchmarks/cycle_ramp.py
python benchmarks/cycle_ramp.py --emit ramp --n 64 | os-physics - --fields anchors/end/mean_temperature_K,anchors/end/mirror/path_gradient
```

The same four thermostat readings allow different boundary histories.
A step applies the next target immediately after each knot. A ramp
interpolates linearly to it. For this constant-property thermal problem,
subtract the driving temperature and expand in sin((m+½)πx/L), insulated
at x=L. Each step excites the decaying homogeneous solution while the
ramp supplies a constant modal forcing. Increasing 2048 modes to 8192
changes the ramp end by under 2e−11 K. A second calculation diagonalizes
the actual lumped thermal mesh, retaining identical quasi-static mechanics.

| 150 s | 1D end K | mesh minus 1D K | 64 steps per leg minus mesh K | mesh continuous-time y ppm | 64 steps y ppm |
| --- | ---: | ---: | ---: | ---: | ---: |
| step | 299.747435 | −0.024536 | −0.014601 | 3.69681 | 3.89081 |
| ramp | 298.356629 | +0.068933 | +0.025753 | 21.24533 | 20.91595 |

Four readings alone cannot distinguish these two inputs. With a single
step per leg both predict 7.29150 ppm. Neither mechanical spatial error
nor the actual control profile can be determined from this comparison.

每段起点后立即跳到下一目标，或在两点间线性过渡，均可产生相同四个采样值。
减去控温值，用一端恒温另一端绝热的正弦级数得到独立一维末温。另对同一集总
热容网格作广义特征分解，连续时间解减一维解为空间差，后向欧拉减同网格
连续时间解为时间差。每段一步均得 7.29150 ppm，连续时间两种输入却相差
约 17.55 ppm。此比较不能确定真实控温轨迹，也未消除力学空间误差。

### Independent displacement reference / 独立位移参照

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/ritz_cycle.py` after installing.
For mirror_cycle.json at 150 s, expand displacement in total-degree Legendre
polynomials on the entire brick. Integrate the 1D thermal series and rotated
quadratic free strain in the weak load. Remove rigid coefficients, then
restore the rotation that fixes y on the x edge. Only the y-linear term
averaged over z enters the reflected path gradient. The other two rotations
cannot change this component. Degrees 10→12 give 3.28650→3.28648 ppm for
steps and 22.73965→22.73968 ppm for ramps. These are numerical comparisons,
without certified error bounds.

At 8×4×4 bricks, replace the ramp temperature by its piecewise linear
interpolant at exact nodal samples (22.60958 ppm), replace the Ritz basis
by quadratic tetrahedra (22.60857), then use lumped thermal FE at continuous
time (22.67841). Signed changes of −0.13010, −0.00101 and +0.06984 ppm
partially cancel. See cycle_ramp.py for time stepping.

在原合成自由镜面 150 s 末端，用全域勒让德多项式作三维位移近似，
保留温度级数、主轴旋转、二次自由应变及原角点基准。
10→12 阶的阶跃与斜坡反射梯度分别为 3.28650→3.28648、22.73965→22.73968 ppm。
斜坡 8×4×4 网格依次换入解析节点温度的线性插值、二阶四面体位移、
连续时间集总热解，梯度变化 −0.13010、−0.00101、+0.06984 ppm。
分项有抵消，阶次差并非严格误差界。时间误差另见 cycle_ramp.py。

## Rectangular face anchors · 局部矩形锚点

```sh
os-physics examples/window.json --fields anchors/pad/centroid_m,anchors/pad/area_m2,anchors/pad/mean_temperature_K
```

Set window_m on an exterior face to the low and high xyz corners in the
shared frame. Keep the normal coordinate equal in both corners. Use grid
lines for all four edges. Only triangles fully inside within tolerance_m
are retained. A missing edge that changes the bounds beyond tolerance stops
the solve. Inspect bounds_m, centroid_m (area weighted), area_m2 and triangles
after each rebuild. The resolved subset drives constraints, tractions,
thermal boundaries and observation. Adjacent windows can share constrained
nodes. Avoid overlapping applied loads unless superposition is intended.
Quadratic constraints still follow the [solid](solid.md) edge rule.

In the synthetic example a 50 mm² heater carries 1 W and 5 N along x at
(20,7.5,5) mm. The offset half-face clamp reacts with (0,−0.025,0.0375)
N m about the origin including the quadratic edge nodes. Mesh changes can
still alter the temperature and displacement near the clamp.

在外表面用 window_m 给出公共坐标下矩形最小、最大 xyz 角点，法向坐标相等。
四边须落在网格线上，只保留容差内完整三角形，重建后若边界超差则拒算。
检查 bounds_m、面积形心 centroid_m、area_m2 与 triangles。约束、面力、热边界和
观测使用同一选区。相邻窗口可共用约束节点，重叠载荷会叠加。二阶约束沿用
实体边规则。合成例 50 mm² 加热区输入 1 W，形心 (20,7.5,5) mm 受 x 向 5 N，
计入二阶边中点后偏置夹持面相对原点反力矩 (0,−0.025,0.0375) N m。夹持处
局部温度和位移仍需检验网格误差。

## Normal pressure on a named face · 命名面的法向压力

Give a scalar `pressure_Pa` on an exterior face anchor, optionally restricted
by window_m. Positive values push inward, negative values pull outward.
The [solid](solid.md) resolves the interior from each adjacent tetrahedron.
Choose either pressure_Pa or traction_Pa per anchor. Use load_N at points.
See [pressure and strain identification](identify.md#load-meter-and-strain-gauges--载荷表与应变片).

外表面锚点可给标量 pressure_Pa，允许用 window_m 限定区域。正值向内压，
负值向外拉，按各三角形相邻实体单元判断方向。同一锚点在 pressure_Pa 和
traction_Pa 中二选一。点锚点仍用 load_N。

### Thermal cycles at a stop / 热循环与限位

```sh
python benchmarks/stop_cycle.py
python benchmarks/stop_cycle.py --emit .25 .25 | os-physics - --fields anchors/right/stop_history/1
```

Faces carrying a [stop](solid.md#elastic-guides-and-clearance--弹性导向与间隙限位),
foundation or roller expose the final corresponding `*_resultant`. With
`thermal.snapshot_indices`, the anchor also has `stop_history`,
`foundation_history` or `roller_history`, in chronological order.
For fixed springs `interval_work_on_solid_J` is the decrease in stored
energy since the previous selected sample (first is null). This excludes
reactions at other constraints. No event timing is inferred between samples.

The synthetic bar prescribes all thermal vertices at two ends. Linear
temperature through the length and axial expansion alone give normal
travel 0.24 µm/K times the mean end rise. The 1 µm gap opens below
4.16667 K rise. A common +0.25 K offset after initialization changes
the nominal 4 K reading from detached to 6.604 N compression. Equal and
opposite offsets leave the load unchanged. P2 represents the resulting
quadratic axial displacement. This isolates boundary error without
testing transient diffusion or sensor dynamics.

具名支座输出末态合力和力矩。请求热快照时，限位、地基、导轨对应的历程按
时间排序。固定弹簧对实体的区间功等于相邻所选快照间储能的减少量，首项
为空，不含其他约束反力，也不推断采样间的接触时刻。合成杆全部温度节点
位于两端，线性温度场仅引起轴向热胀，二阶位移可表示其二次分布。两端
平均温升每开尔文引起法向自由行程 0.24 µm。初始后两端同偏高 0.25 K，
标称 4 K 温升由开离变为受压 6.604 N，反向等量偏差则相消。只隔离边界
误差，未检验瞬态扩散或传感器动态。

### Diffusion and false engagement / 扩散与误接触

```sh
python benchmarks/stop_diffusion.py
python benchmarks/stop_diffusion.py --bias -.25
python benchmarks/stop_diffusion.py --bias -.25 --emit 8 32 | os-physics - --fields anchors/right/stop_resultant
```

Step both ends of the same synthetic rod up 10 K. Lateral faces are
insulated. At 1.4 s the exact mean rise divided by the end rise is
1 minus the sum over positive odd j of
8 exp(−λt)/(jπ)² with λ=(jπ/L)² k/C. We keep 1000 terms. Replace
the exponential by (1+λt/m)⁻ᵐ for m backward Euler steps on the
continuous slab. The one-step mean fraction also equals tanh(z)/z
with z=L/(2√(kt/C)). Map mean rise to compression by the series
compliance above. Take successive differences after applying the
boundary bias, time discretization, capacity-weighted tetrahedral
temperature and finally 3D mechanics. The last difference includes
nonuniform contact. Differences depend on order at lift-off.

At 32 steps, exact compression 4.354 N has a time correction of
−1.336 N. The thermal grid adds 40.017, 9.457 and 2.340 N at 4, 8
and 16 axial cells. With −0.25 K bias the continuous solution is
open. Eight cells predict 3.908 N while 16 predict release. Tiny
equilibrium residuals do not guarantee contact accuracy. This test
isolates axial expansion and uses a single transverse cell in each
direction. The series truncation has only been checked for the stated
time scales. No general error bounds or measurements are implied.

同一合成杆两端阶跃升温 10 K，侧面绝热。取前一千个奇次正弦项求空间
平均温升，再将指数衰减换成后向欧拉因子独立计算时间误差。按边界偏差、
时间离散、四面体容量加权温升、三维力学的顺序逐项作差，末项包含接触不均。
开离附近分解与顺序有关。1.4 s 时解析压力合力 4.354 N，32 步时间修正
−1.336 N，轴向 4、8、16 格分别再加 40.017、9.457、2.340 N。边界
偏低 0.25 K 后解析开离，8 格仍报 3.908 N，16 格才开离。横向各一格，
仅轴向热胀，未给出任意时间下的截断保证或一般误差界。

### Audit Cartesian supports / 核对直角坐标约束

```sh
os-physics examples/stop.json --fields cartesian,anchors/right/stop_resultant
```

`cartesian` reports the net force and moment about the frame origin on
the undeformed solid for fixed_axes and displacement_m. Add separate
roller, stop and foundation forces when checking equilibrium. The
synthetic bar has Cartesian reactions (277.358,369.811,0) N and
(−1.849,1.387,6.009) N m, cancelling the stop. Each constrained
component belongs to one group listing all anchors imposing it. Shared
reactions cannot be apportioned without more information. The older
per-anchor reaction_N can include the same component multiple times.
Selected thermal snapshots give a chronological cartesian/history.

By default a quadratic edge with both endpoints constrained on an
axis also constrains that midpoint to their average. An empty group
anchor list identifies `implicit_edge_axes` bridging distinct supports.
For independent feet set `named_midpoints:true` to interpolate only
where the endpoints share an anchor on that axis. In the compiled
quadratic solid `midpoint_axes` lists all retained [vertex,vertex,axis]
triples. An empty list retains no Cartesian midpoint constraints.
Roller selection remains independent. Point support stresses can
depend on refinement even if resultant forces converge.

`cartesian` 汇总固定及给定位移对原构形的反力和关于坐标原点的力矩，
导轨、限位和地基另计。合成杆的约束合力、合矩与限位正好相消。每个
自由度只归入一个组，多锚点共用时无法独立分摊，旧版逐锚点反力可能重复。
热快照按时间排序。二阶边两端同轴受约束时默认约束中点为端值平均，
锚点列表为空的组列出跨支座的隐含边约束。独立支脚可设
`named_midpoints:true`，仅在两端同轴共用锚点时约束中点。展开后的
`midpoint_axes` 逐项列出保留的两顶点编号及轴号，空列表释放全部直角
坐标中点约束。导轨独立处理。点支承应力可能随网格改变。

### Probe a curved mirror / 弯曲镜面的局部探测

```sh
python benchmarks/mirror_beam.py
python benchmarks/mirror_beam.py --emit 16 | os-physics - --fields anchors/left/mirror/path_gradient,anchors/right/mirror/aperture/through_fraction
```

A mirror entry may instead take
`{"wavelength_m":5e-7,"gaussian":{"center_m":[0.001,0.005],"sigma_m":[0.002,0.002],"order":16}}`.
Use global coordinates in xyz order with the face normal axis removed.
This is independent Gaussian **power** weighting with standard
deviations sigma_m. The axis-aligned rectangular face clips the probe.
The aperture reports the incident fraction intercepted before reflection,
the missing fraction, the exact truncated center in two axes and signed
quadrature centroid error. Fit piston, path gradient and residual using
conditional weights on the sampled surface. The same fixed footprint
is used at every snapshot. This diagnostic probe does not heat the
surface or move with the mirror. No diffraction or reflected power loss
model is applied.

On the synthetic free plate, a thickness gradient of 5000 K/m gives
quadratic reflected path α(dT/dz)(x²+y²) plus piston, relative to the
center. Whole-face tilt vanishes. Left and right probes intercept 68.29%
each and give opposite x gradients, −24.33 and +24.33 µrad at order
32 versus ±26.72 µrad magnitude at order 4. Check aperture order as
well as the displacement mesh. A fitted gradient can differ from a
local derivative at the beam centroid.

镜面可用上述对象指定波长和高斯探测光。坐标为全局 xyz 去掉法向轴，标准差
按功率定义。矩形面截取光束，输出反射前截获及损失比例、解析截断质心、
求积质心偏差。按截获部分的归一权重拟合活塞、光程梯度和残余面形。热快照
沿用固定光斑，探测光不加热，不随镜面移动，未计衍射及反射率。合成自由板
厚度温度梯度 5000 K/m，全口径斜率为零，两侧各截获 68.29%，32 阶 x 梯度
分别为 −24.33、+24.33 µrad，4 阶幅值为 26.72 µrad。需独立核查求积阶次
与结构网格。拟合斜率可能不同于质心处导数。

### Mirror exposures / 镜面曝光

```sh
python benchmarks/mirror_exposure.py | os-physics - --fields anchors/left/mirror_exposures/0
```

Add `"exposures_s":[[1,2],[1,1.5]]` to a mirror object with
`wavelength_m` and optionally `gaussian`. Select thermal snapshots
bracketing each positive interval. Within each interval integrate
piecewise linear **signed** reflected paths uniformly in time at fixed
spatial weights. Time order is resolved separately from input order.
Output includes mean piston, its time standard deviation, mean gradient
and its dimensionless 3×3 population covariance. The mean squared
instantaneous shape residual after piston and tilt removal equals the
sum of squares of `mean_shape_rms_m` (residual of the mean path) and
`shape_variation_rms_m` (time variation of that residual field).
Each interval is independent. These path statistics do not simulate
coherent optical detection. Refine snapshots at reversals and contact
transitions. Unsampled excursions cannot be reconstructed.

镜面对象中添加曝光起止秒数列表，由热快照覆盖各区间。固定空间权重，
按时间排序对有符号反射光程分段线性插值，均匀曝光。报告活塞均值与时间
标准差、梯度均值与无量纲总体协方差。逐时扣除活塞和倾斜后，瞬时残余的
时空均方等于平均面形残余均方与面形变化均方之和。合成反转的 1 至 2 s
平均面形残余接近零，面形变化仍为 14.95 nm RMS。未模拟相干探测，开离
或反转附近需要加密快照，无法恢复采样间遗漏的变化。

### When does a stop reach a specified load? / 限位何时达到指定载荷？

```sh
python benchmarks/stop_crossing.py | os-physics - --fields fields/stop_crossings
```

In `thermal`, set
`"stop_crossings":{"readout":{"stop":"right","compression_N":100,"tolerance_s":0.001}}`.
The compiled assembly uses a zero-based stop index. Every thermal
time sample gets a static solve, reusing selected snapshots. For each
adjacent pair on opposite sides of the threshold (equality counts as
loaded), bisect time and solve again on linearly interpolated nodal
temperatures. Output gives the ordered time and load endpoints, the
zero-based thermal interval and a force interpolation comparison.
Tolerance controls only the interval width. Refine the thermal grid
and stop quadrature independently. A bracket may contain multiple
crossings and an excursion between same-side samples can be missed.
This estimates quasi-static threshold passage, without impact.

The synthetic 1 K/s ramp reaches 100 N at
(1e−6 + 100(1/5e8 + 0.36/3.5e8))/0.24e−6 = 5.42857 s,
then unloads through it at 14.57143 s. Interpolating endpoint forces
would put the first crossing at 2.16327 s because of initial clearance.

在热学输入中按上例提供限位锚点、正压力阈值及正的时间容差。逐热时刻复用
快照或另解静力，达到阈值归为受载。相邻时刻状态有别时，对节点温度线性
插值并二分重算力学，返回时间与力的括区间。合成 1 K/s 升降温分别在
5.42857、14.57143 s 经过 100 N。因初始间隙，直接插值反力误报首次在
2.16327 s。容差只控制括区间宽度，多次穿越可能漏报，须独立加密热时程、
网格和接触积分。限准静态，无撞击。

Optionally add `"substeps":12` inside `readout` to solve mechanics at
12 equal subintervals of each thermal interval before checking for
crossings. Read `intervals` for the sampled loads and `trapezoid_N_s`
for the total normal impulse estimate. The synthetic pulse gives
2696.541 N s at 12 subdivisions and 4622.642 N s at one. The impulse
uses the uniform sampling grid without bisection points. Refining the
mechanical sampling cannot recover missing thermal history, and the
trapezoidal estimate has no error bound. Compare the [displacement
interpolant](solid.md#which-field-should-be-interpolated--插值对象与冲量).

在 readout 中可加 `"substeps":12`，每个热区间先按 12 等分插值温度并
重算力学，再搜索阈值。intervals 给出采样载荷，trapezoid_N_s 仅按均匀
等分点作梯形求积，不含二分点。示例 12 等分为 2696.541 N s，一段则为
4622.642 N s。仍可能遗漏段内变化，不能恢复缺失的热历程或给出求积误差界。

### Work during opening and closure / 开合过程做功

```sh
python benchmarks/stop_cycle.py --emit 0 0 | os-physics - --fields fields/mechanical_intervals/1
```

With `energy_audit:true` and thermal snapshots, `mechanical_intervals`
orders the selected states by time. For each fixed stop compare the
exact conservative work (decrease in spring energy) with the endpoint
trapezoid of normal force against normal travel **at each quadrature
point**. Switched area counts samples changing activity between the
endpoints. Same-side excursions can be invisible. A 4 K rise leaves
40 nm of unloaded travel. Heating to 10 K loads the stop to 462.264 N.
The endpoint estimate is too negative by 9.245 µJ, half the product
of that travel and load. Unloading reverses the error.

The applied load vector is constant throughout these thermal runs and
the prescribed constraints are stationary. `material_contribution_J`
is the remaining change in solid elastic energy after applied, foundation
and stop work. It combines thermal strain and any elastic modulus change.
Do not treat it as dissipated heat or add it to the one-way thermal ledger.

开启能量核对并选取热快照后，按时间顺序逐段对照弹簧储能减少量与各积分点
法向力对法向行程的端点梯形积分。切换面积只统计端点开合状态不同的点。
4 K 时还剩 40 nm 间隙，升到 10 K 时压力合力 462.264 N，端点估算做功
偏负 9.245 µJ，卸载时反号。外载恒定、约束不动，实体储能变化扣除外载、
地基和限位做功后为热应变及模量变化的合计贡献。不可计为耗散热或直接加入
单向传热账本。

### Hidden compression pulse / 隐藏压紧脉冲

```sh
python -m benchmarks.stop_hidden
python -m benchmarks.stop_hidden --emit 16 | python -m os_physics - --fields fields/stop_crossings/readout
```

In this synthetic bar a uniform 1 K/s rise reverses expansion. Axial
tangent expansion starts at 17.5 ppm/K and falls by 4 ppm/K per kelvin.
Free normal excess in nm is 24(0.25²−(t−4.375)²), with t in seconds.
The peak is 0.495283 N and the exact impulse is 0.165094 N s.
Eight equal steps in 10 s miss all pressure. Sixteen catch the peak
and both half-height crossings but overestimate impulse by 87.5%.
32 and 80 steps both give about 0.154776 N s, still 6.25% low.

合成杆均匀升温 1 K/s，轴向切线膨胀系数从 17.5 ppm/K 开始，
每升高 1 K 下降 4 ppm/K。10 秒内八等分漏掉全部压力，十六等分
命中峰值和两次半高穿越，冲量却高估 87.5%。32 和 80 等分都给出
约 0.154776 N s，仍低估 6.25%。两档一致不能证明收敛。

### Probe detached overtravel / 探测脱开解峰值

```sh
python -c 'import json; from benchmarks.stop_hidden import setup; c,_=setup(8); c["thermal"]["stop_crossings"]["readout"]["free_peak"]=True; print(json.dumps(c))' | python -m os_physics - --fields fields/stop_crossings/readout
```

For one sampled unilateral stop and temperature-independent stiffness,
`free_peak` adds a mechanical evaluation at the largest detached normal
excess in each thermal interval. With linearly interpolated temperatures
and constant or linear tangent expansion, free displacement is quadratic
in time. Fit each contact sample using the two endpoints and midpoint.
Reapply the stop at the selected time before searching for crossings.
Read the extra time in `intervals/*/detached_peak`. Interval and substep
indices refer to the thermal interval and its augmented sampling grid.

The eight-step example recovers both half-height crossings by probing
4.375 s. The augmented trapezoid still gives 0.309552 N s. Detached
peak time need not maximize the coupled load. Other excursions and
contact between spatial samples can still be missed. This floating
probe provides no exclusion test for absent contact.

单个采样单边限位、刚度不随温度变化时，可开启 free_peak。线性插值温度且
切线膨胀系数至多线性时，脱开位移至多为时间二次式。按每个接触采样点
的两端及中点拟合，选取热区间内最大脱开超程时刻，恢复限位后重算。
substep 以增补后的时间网格为准。八步例在 4.375 s 补算，找回两次半高穿越，
梯形冲量仍为 0.309552 N s。脱开峰值未必对应最大合力，也可能遗漏其他
时间段和空间采样点之间的接触。不能据浮点探测排除接触。

### Candidate pressure windows / 候选受压时窗

```sh
python -c 'import json; from benchmarks.stop_hidden import setup; c,_=setup(8); c["thermal"]["stop_crossings"]["readout"].update(free_peak=True,window_panels=1); print(json.dumps(c))' | python -m os_physics - --fields fields/stop_crossings/readout/gauss_N_s
```

With `free_peak`, request `window_panels` equal panels per candidate
window. For a single sampled stop, a detached solution with no positive
excess satisfies the unilateral equations. If a sample penetrates, zero
pressure would require that same detached solution and is inconsistent.
Union the positive portions of all fitted sample quadratics in each
thermal interval. Apply two-point Gauss on each panel inside that union,
solving coupled mechanics at each abscissa. Inspect `candidate_windows`
for times and force samples. The extra quadrature leaves crossing
brackets and the trapezoidal estimate unchanged.

For the reversal, a candidate window of 4.125–4.625 s gives
0.165094 N s on one panel. The pressure here is quadratic on that
window. Switching among active samples can invalidate that property.
The fitted quadratics use floating solves and binary64 times. Tiny
windows, assembly errors and spatially missed contact remain unresolved.
The result estimates impulse for interpolated temperatures only.

在 free_peak 下加 window_panels，指定每个候选窗的等分数。单限位所有
采样点均无正超程时，脱开解满足单边方程。若发生穿透，零压力将与同一
脱开解矛盾。逐热区间取各点拟合二次式正值段并集，在各等分段内按
两点高斯节点重算接触平衡。候选窗及取样不修改原穿越括区间和梯形值。
反转例 4.125–4.625 s 一段即得 0.165094 N s，因为窗内合力恰为二次。
活动集变化后未必成立。浮点拟合、极窄时窗、装配和空间漏检仍有限制，
仅为插值温度下的冲量估计。

### Overlapping windows / 重叠时窗

`python -m benchmarks.stop_overlap` places two independent bars under a
common sampled stop. The detached parabolas peak at 4.375 and 4.625 s,
both with 0.25 s half width. The combined loaded interval is 4.125–4.875 s.
The reference impulse is 0.312772 N s. One and two panels over the union
give 0.304727 and 0.322405 N s. Three panels align with both internal
events. Four lose that alignment.

With `window_panels`, specify positive `window_cut_s` to use interior
entries and exits of individual detached samples as extra cuts. Within
each union interval, take cuts in increasing order at least that far
from the previous accepted cut and the right end. Retain both outer
ends even for a shorter isolated interval. At 10 ns spacing the two
interior cuts recover the reference with one panel per piece. This
spacing is a sampling choice. A coupled sample can switch at a different
time from its detached prediction.

两根独立杆共用一个限位组，峰值在 4.375 和 4.625 s，半宽均为
0.25 s。并集内一段和两段冲量分别约 0.304727 和 0.322405 N s，
参照为 0.312772 N s。三段恰好对齐内部事件，四段又错开。
使用 window_panels 时可给正的 window_cut_s，按时间顺序加入各脱开
采样点进出时刻，与已采纳的前一切点及右端点至少间隔该秒数。
即使孤立短窗小于该间隔也保留两端。本例取 10 ns，每片一段恢复参照。
此参数仅用于选点，耦合后的局部换集时刻可能不同。

### Coupled contact events / 耦合接触事件

Run `python -m benchmarks.stop_coupled --emit | os-physics - --fields stop_crossings/readout`.
With window_panels, set positive integer coupled_panels to sample that many
equal subintervals per candidate piece. Re-equilibrate at each endpoint,
bisect changed sample masks to tolerance_s and insert bracket midpoints
for a second impulse estimate (coupled_gauss_N_s). Compare coupled_events
(bracket and signed overtravel along the normal) with detached_sample_windows_s
by zero-based sample. The original quadrature and load crossings stay separate.
Equal masks may hide excursions. Events at the union boundary may lie just
outside the search after rounding. Neither event completeness nor impulse
accuracy is certified.

合成杆右上角 (.02,.01,.01) m 沿 x 加 0.5 N。每段取 coupled_panels 个等分，
端点重平衡，对活动集合变化二分至 tolerance_s，再按括区间中点重分积分。
按从零起算的采样号对照脱开候选窗与耦合过零两端的有符号法向超程。
默认单层第 10 点约 4.09270 s 进入，末个脱开候选进入约 4.08293 s。
原积分与重分积分分别为 0.326248、0.326274 N s。改用 --layers 2
得 0.326432、0.326453 N s。相同端点活动集可能漏掉中间往返，
外端过零可能因舍入落在窗外。未认证事件完备、冲量精度或体网格收敛。

### Frozen active branches / 固定活动分支

Run `python -m benchmarks.stop_paths --layers 1 2 3`. For the same bar,
condense the detached stiffness to the sample compliance H. In squared
time offset q from 4.375 s, each free excess falls by 24 nm per s².
For active springs D, solve (I + H D) d = free(q) for intercept and
slope. Descend from detachment to q=0, adding springs at the largest
remaining positive root. Integrate each resulting quadratic in time
on both sides of the peak. Inspect sign_defect_m for active samples
at the outer edge. Nonmonotone slopes and unordered events stay
unresolved. Near simultaneous events can defeat floating point
ordering even at zero corner load. This shares the assembly and
spatial quadrature with the direct solver.

同一热胀杆以 4.375 s 为中心，两侧按时间差平方延续。各点自由超程
斜率为 −24 nm/s²。消去体自由度后固定活动集解截距和斜率，逐次加入
下一过零点，按原时间分段解析积分。输出外端活动点符号缺陷。斜率
非负或次序冲突保留未决，零角点力下近同时事件也可能无法排序。
本例右上角单层第 10 点在约 4.09270663 s 进入。四角 0.5 N 轴向力
分别计算，一层最大冲量在 (y,z)=(10,0) mm，二、三层移至 (0,0) mm。
与直接重平衡共用装配与空间积分，角点集中载荷下未证体收敛。

`python -m benchmarks.stop_paths --layers 1 --load 0 --exact` orders
events using rational rank-one updates on the **stored condensed**
compliance, free excess and spring coefficients with decimal −24 nm/s²
slope. Equal roots enter together. The width uses the squared-offset
difference divided by the sum of offsets, so inspect width_s even if
offset_s rounds both ends to the same value. Integration still uses
floating point. This does not recover accuracy lost before condensation.
Rational updates can be expensive on larger faces.

加 --exact 可在已存储的凝聚柔度、自由超程与弹簧系数上按有理数更新，
斜率采用十进制 −24 nm/s²。同根同时进入，时间宽度由平方差除以两端
偏移之和求出。即使 offset_s 两端舍入相同也应查看 width_s。积分仍用
浮点，不能恢复凝聚前精度，大面有理更新代价较高。

For each interval with coupled_panels, inspect event_comparisons. Group
by sample and direction. One interior detached boundary and one observed
change give shift_s = coupled bracket minus the stored detached time,
outward rounded. A bracket containing the candidate is unresolved.
Missing, repeated or touching candidates stay unmatched. A clipped
window endpoint alone does not establish a crossing. See
coupled_event_indices for zero-based links to coupled_events. Timing
describes sampled evidence only. It excludes errors in the detached
fit and cannot detect hidden pairs.

每个启用 coupled_panels 的区间可查 event_comparisons。按采样号、
进出方向分别配对，唯一内部候选与唯一观测给出 shift_s，即耦合
括区间减存储的脱开时刻并向外舍入。括区间包含候选则未决，缺失、
重复或相切则不匹配。时窗被裁切的端点本身不能证明穿越。
coupled_event_indices 从零起指向 coupled_events。仅说明采样证据，
不计脱开拟合误差，仍可漏掉成对穿越。

### Replace the corner point force / 将角点力分布到端面

`python -m benchmarks.stop_footprint` applies a bilinear axial traction
on the 10 mm square end. Normalize each in-plane coordinate to [0,1]
and measure it from the edge opposite the selected corner. Multiply
the two coordinates by four times the average traction. Cubic triangle
moments give consistent P1 nodal loads with resultant 0.5 N and centre
one third of a side from each selected edge. This is a different load
from a point force. Use --shape NY NZ and --depth for independent mesh
and stop quadrature changes.

The largest impulse occurs for the high-y, low-z corner on 1×1,
low-y, high-z on 1×2, and low-y, low-z on 2×2 and 4×4. The last two
maxima are 0.32543645 and 0.32547339 N s. The axial mesh stays at one
cell. Neither the ordering nor the values establish convergence.

10 mm 方形端面采用双线性轴向面力。两坐标从所选角点对边起算并归一，
相乘再乘四倍平均面力。按三角形三次矩一致分配，合力 0.5 N，中心
距所选两边各三分之一边长，与角点集中力工况不同。--shape NY NZ
调整体网格，--depth 调整限位积分。最大冲量在 1×1 时靠高 y、低 z，
1×2 时靠低 y、高 z，2×2 与 4×4 时靠低 y、低 z，后两者约为
0.32543645、0.32547339 N s。轴向仅一格，排序和数值仍待检验。

Vary --axial independently. At fixed --shape 2 2 the largest impulse
moves from corner 0 0 with one axial cell to 1 0 with two and four,
then 0 1 with eight. Use --emit for a standalone equilibrium snapshot
at the given seconds after starting a uniform 1 K/s ramp. Prescribe
temperature at every node, including interior planes. This isolates
mechanics and does not solve a heat equation.

```sh
for n in 1 2 4 8; do python -m benchmarks.stop_footprint --axial "$n" --shape 2 2; done
python -m benchmarks.stop_footprint --axial 2 --shape 1 1 --corner 0 1 --emit 4.375 | os-physics - --fields stop_resultants/0/normal_force_N
```

固定端面 2×2，轴向一格时角点 0 0 的冲量最大，两格、四格时为
1 0，八格时为 0 1。--emit 按秒给出独立平衡输入。所有节点按
1 K/s 同步升温，包含内部截面。只比较力学离散，未求解热传导。
示例在 4.375 s 的法向力约 −0.778302 N。

### Diffusion and missed pairs / 扩散与成对漏检

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2 4 8 16; do python -m benchmarks.stop_gradient --gap-nm 440 --steps "$n"; done
```

The synthetic 20 mm bar has two axial cells, the distributed upper corner
load (0.5 N), and both ends ramping from 300 to 310 K over 10 s. Backward
Euler supplies interior temperatures. Between saves interpolate nodal
temperature linearly. For a fixed mask the condensed excess is quadratic.
Subdivide its three Bernstein coefficients until each spring's controls
agree in sign with its mask. Integrate by averaging the force controls
times duration. Times in each piece are relative to start_s. Omit uncertain
intervals from covered_impulse_N_s and report them even for equal end masks.
Floating point signs are diagnostic only. There is no thermal feedback.

合成杆长 20 mm，轴向两格，上角分布力 0.5 N，两端 10 秒内从 300 升至
310 K。后向欧拉求内部温度，保存点之间按节点线性插温。固定活动集下
凝聚过盈是二次式，递分至各弹簧的 Bernstein 系数均符合假定符号，
按力系数均值乘时长积分。子段时间相对 start_s，未决段单列且不计入
已覆盖冲量。一步时两端时刻都脱开，中间仍有接触。上述步数对应已覆盖
冲量约 5.734、1.513、0.292、0.00142、0 N s。浮点符号仅作诊断，
无热反馈，未证明连续体脱开。

For a pending sign interval, scale spring force by inverse square root
stiffness. Its map from free excess times square root stiffness is
nonexpansive. Indeed the scaled contact problem minimizes a quadratic on
the positive orthant with Hessian I + √K H √K for compliance H and
diagonal spring stiffness K. Add the variational inequalities at two
solutions and use H positive semidefinite. Bound departure from the
midpoint by the largest scaled control distance and multiply by
‖√K 1‖ to bound total force change. On cycling, use zero as reference
and discard negative free inputs in the norm bound from the inequality
against zero. The resulting impulse_range_N_s includes pending segments.
It assumes exact arithmetic on the discrete model. Numerical evaluations
do not enclose roundoff, mesh or time integration error.

未决段按弹簧刚度平方根缩放自由过盈，反向缩放弹簧力。柔度矩阵半正定时，
两解变分不等式相加可得缩放映射不扩张。用三控制点相对段中值的最大距离
限制总力变化。若活动集循环则相对零解估计，仅取自由过盈正部。一步 440 nm
算例中，--tol 从 0.001 降至 1e−6 秒，含未决段的冲量范围宽度由约
1.32e−4 缩至 1.25e−10 N s。按离散模型精确算术推导，浮点计算未包入
舍入、网格或时间推进误差。

### Same ramp, independent temperatures / 同步升温的独立温场

Run `python -m benchmarks.stop_ramp`. For the axial heat equation with
diffusivity 10⁻⁵ m²/s and both ends rising 1 K/s, subtract the steady lag
x(L−x)/(2α) from elapsed time in seconds and restore its decaying odd
sine series to satisfy the initial condition. Use exponential decay or
the product of backward Euler factors. Sample both at the same nodes and
times as the thermal FEM. All three use the same P1 mechanics and linear
interpolation in time. For 440 nm and four steps, thermal FEM gives
0.29163 N s while neither series gives contact. Inspect mode_change_K
for the effect of doubling 128 odd modes. Zero can mean rounding.

运行上述命令。等速升温热方程减去抛物线滞后量后，用奇次正弦级数恢复初值，
分别采用指数衰减与后向欧拉连乘。与热有限元取相同的节点和时刻，三者共用
一阶力学与线性插温。440 nm 四步时，热有限元约 0.29163 N s，两种级数均
未检出接触。mode_change_K 是奇模态数从 128 加倍的变化，可因舍入为零。
未证明两节点间或连续时间无接触。

Inspect detached_maxima in `python -m benchmarks.stop_ramp --steps 8`.
With a common gap and positive springs the unloaded solution is admissible
exactly when no detached projection exceeds the gap. Maximize each
interval's free quadratics, retaining one maximizing sample per tied
interval. The critical gaps are 440.306, 435.824 and 431.739 nm for thermal
FEM, backward Euler modes and exponential modes. Each maximum occurs
between saves. The values describe this sampled and interpolated model.
They do not predict the loaded area once the gap is exceeded.

查看 detached_maxima。统一间隙、正刚度时，脱开解可行当且仅当全部自由
投影均不超过间隙。逐段求二次式最大值，并列区间各保留一个最大点。
八步下热有限元、后向欧拉模态和指数衰减模态对应临界间隙分别约
440.306、435.824、431.739 nm，峰值均在保存时刻之间。仅限采样及
插值模型，不能推断接触后的受力面积。

### Keep total loads fixed / 保持总载荷

On a face or window use `"force_N":[5,0,-2]` instead of pressure or
traction to distribute a global resultant uniformly over the resolved
area. Read area_m2 and traction_Pa on the anchor. For a uniform heater
use `"surface_flux":{"anchor":"pad","source":"synthetic","power_W":1}`
in additional_sources. Positive power is inward. Both use reference area
after rebuilding. Changing the footprint can still change the moment.

面或窗口锚点用 force_N 指定全局合力，按重建后的参考面积均布，与压强、
面力密度互斥。点力仍用 load_N。均匀面热源可用 power_W 指定总功率，
向内为正，与热流密度及梯度互斥。改变窗口时总力不变，力矩可能变化。

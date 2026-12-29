# Nonmatching planar surfaces / 非匹配共面网格

```sh
os-physics examples/overlap.json --fields area_m2,b/moment_Nm,b/power_W,balance_W,balance_Nm
python -m unittest discover -s tests -p test_overlap.py
```

Pass the [example](../examples/overlap.json) to `os_physics.solve`.
Supply two compact triangle patches a and b in one right-handed xyz frame
(m). Orient triangles outward on both bodies, with opposite normals.
All vertices must lie within tolerance_m of a's first face plane (default
10⁻¹⁰ m). Areas are projected onto that plane. The solver rejects inconsistent
winding, poor triangle conditioning above 10⁸ and detected positive-area
overlap within either mesh above 10⁻¹¹ of the smaller triangle. Use separate
calls for different planes. Validate mesh topology and frame registration
upstream. Tiny geometric features and distant origins require care.

At a's nodes give the vector traction_Pa on b, and signed flux_W_m2
from a to b. Omitted fields default to zero. Alternatively replace the
flux with contact containing a_K, b_K at respective nodes and one constant
nonnegative h_W_m2K. The local flux is h(Ta−Tb). These are prescribed
fields. No contact search under deformation, pressure law, thermal equilibrium
or friction history is solved here.

The common footprint is clipped by triangle half-planes. Every resulting
subtriangle uses a quadratic-exact three-point rule to integrate products of
linear shapes and linear exchange density. Each side receives consistent
nodal loads_N and power_W, opposite signs at the same quadrature points.
Set samples=true to return subtriangles with a_face and b_face indices,
three barycentric rows per side and one weight_m2 **per row**.
Use the input triangles to recover the corresponding node indices.

Check per-face covered_fraction on **both** sides. By default any face
missing more than coverage_tolerance (relative, default 10⁻¹⁰) aborts.
Set require_full=false to inspect partial coverage. Only common area
contributes. No missing load is redistributed. On a, uncovered_force_N
and uncovered_W describe prescribed exchange outside b. The corresponding
bounds integrate interpolated nodal magnitudes to detect sign cancellation.
Uncovered contact heat is undefined without b's temperature. balance_N,
balance_W and balance_Nm sum the two sides of the common area only.
Moments use original node positions about the common origin, so slightly
offset surfaces can show a residual couple. Inspect plane_error_m too.

Synthetic check on a 10 mm square with different triangulations. A linear
z traction from 0 to 60 kPa along x gives 3 N at (6⅔, 5) mm, hence
(0.015, −0.020, 0) N m. Mean temperature difference 12.5 K at
1000 W/(m² K) yields 1.25 W. Tests translate and rotate the square, check
the two nodal power vectors under side reversal and cover partial overlap.

## 中文

两侧三角面片 a、b 用同一右手坐标系和米制紧凑节点表，均按外法向绕序，
两侧法向相反。投影到 a 的首个三角形平面，检查全部节点离面偏差、绕序、
三角形病态及同侧重叠。不同平面分开调用，预先核对坐标注册与拓扑。极细特征
和远原点可能造成精度损失。a 侧逐节点指定施于 b 的面力向量 Pa 和从 a 到 b
的热流密度 W/m²，默认零。热流亦可由两侧节点绝对温度与常数面热导系数给出。
只传递给定场，未求解变形后的搜索、接触压强、热平衡或摩擦历史。

逐对裁剪相交三角形，以三点二次精确积分计算两侧节点力和功率。同一点的
交换量符号相反。samples=true 返回每个子三角形对应的两侧面编号、各三行
重心坐标及每行面积权重。默认任一面漏覆比例超过 coverage_tolerance 就报错。
require_full=false 可检查局部覆盖，未覆盖处不补偿。检查双方逐面覆盖率，
a 侧另报漏覆的给定合力、功率及按节点模长积分的上界，以识别正负抵消。
对侧缺温度时不外推接触传热。守恒差只计公共区域，绕原点力矩使用原节点，
微小离面偏差仍可能产生力偶。合成例方形边长 10 mm，线性载荷给出 3 N 和
(0.015, −0.020, 0) N m，平均温差 12.5 K 对应 1.25 W，无实测数据。

### Compare pressure fronts / 压强前沿对照

Optional `signed_pressure_Pa` contains arrays `a` and `b`, one value per
respective node. Use signed values before unilateral clipping. Positive
means closed on either patch, independent of winding. For comparison of
two predictions on the same side reverse the second triangle winding.
On every common triangle intersect the two positive affine regions.
`contact_area` reports each area, intersection, both exclusive areas
and their sum (disagreement), all in m² on the common footprint only.
This diagnostic leaves loads and heat exchange unchanged.

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_overlay` for
synthetic cooling. At one second the 4×4×2 grid adds 2.045 mm² of contact
relative to 2×2×1. The (20,5,0) mm node releases at 0.59747 s on the
coarse grid. No release was detected on 4×4×2 over this second. Both
use the same independent P1/DOP853 implementation. Neither gives a
continuum event guarantee.

可选 signed_pressure_Pa 的 a、b 各给所在网格节点的有符号压强，截断前正值表示
接触。同一侧两种预测需将第二组面反向。逐个公共三角形切分正区，输出双方接触面积、
交集、各自独有面积和对称差，单位平方米，仅覆盖重叠域，不改变载荷与换热。
上述合成冷却算例同用独立 P1 与 DOP853 实现，1 秒时 4×4×2 比 2×2×1 多接触
2.045 平方毫米。粗网格节点 0.59747 秒开离，细网格一秒内未检出。未证明连续体开离。

### Contact duration over a footprint / 有限测区接触时长

```sh
python -m benchmarks.shoe_window --emit | os-physics - --fields area_history,b/uncovered_m2
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_window
```

Supply optional `area_history` with increasing `times_s`, a two-endpoint
`window_s` inside that trace and `signed_pressure_Pa` (time rows, A node columns).
B defines the fixed observation area. Inspect both coverage reports when
`require_full=false`. On each common triangle interpolate signed pressure
linearly in space and time, split time at vertex zeros and integrate the
positive area adaptively. Divide `active_m2_s` by covered area for mean
contact duration (null without overlap), or by window length for mean area.
The quadrature estimate excludes interpolation, branch and mesh error.

Synthetic reversal, x = 20 mm, y = 4.8–5 mm, z = 3.2–4.2 mm, 0.25–0.75 s.
Sampling the independent P1/DOP853 solution 16 intervals per bath gives
0.18158, 0.28975 and 0.50000 s on 2×2×1, 4×2×2 and 4×4×2 respectively.
An illustrative 0.25 s minimum changes verdict. No continuum guarantee.

可选 area_history 给出递增秒数、其内两个时窗端点和 A 侧有符号压强（行对应时间，
列对应节点）。B 是固定测区，允许部分覆盖时要核查两侧缺失面积。公共三角形上
按空间与时间线性插值压强，在顶点过零处分段，自适应积分正压面积。面积时间积除以
覆盖面积得平均接触时长（无覆盖则为空），除以窗长得平均面积。积分误差估计不含
插值、分支和网格偏差。上述合成反转例固定 0.2 平方毫米测区与半秒窗口，每浴采样
16 段，三网格均值依次为 0.18158、0.28975、0.50000 秒。假设最低要求 0.25 秒，
网格会改变判断，不能据此推断连续体结果。

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_threshold` to solve
for a gap yielding 0.25 s average contact on that footprint. Keep all
gap trials. A missing bracket, incomplete footprint or excessive duration
residual leaves the crossing unresolved. From 4 to 16 sampling intervals
per bath, the three crossings in µm move from 5.005985 to 5.006077,
5.059937 to 5.060482 and 5.271313 to 5.271639. The ODE time integrator
chooses its own steps. These sample counts change interpolation only.
The bracket [4.9,5.6] µm gives one crossing per run without proving
monotonicity, uniqueness or continuum accuracy.

上述命令求平均接触 0.25 秒时的间隙。保留试算值，未夹根、测区覆盖不足或时长
残差过大均报未解。每浴采样 4→16 段，三网格交点分别为 5.005985→5.006077、
5.059937→5.060482、5.271313→5.271639 微米。独立积分自选步长，这里只改变
采样插值。在 4.9 至 5.6 微米间各得一个交点，未证单调、唯一或连续体精度。

### Contact at different times / 接触时空错位

Along with `area_history`, pass `b_history` with B's own `times_s` and
`signed_pressure_Pa` rows. Both traces must cover the requested window.
The result adds B, common, A-only, B-only and disagreement integrals
in m² s over the common footprint. Merge temporal knots, split at vertex
zeros and candidate edge intersections of the two moving zero lines, then
integrate their common positive fraction. The disagreement estimate adds
both individual quadrature estimates and twice the intersection estimate.
Near-coincident boundaries can lose precision through subtraction.

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_mismatch`. Over the
whole synthetic 100 mm² shoe at 0.25–0.75 s, 2×2×1 at 4 versus 16
sampling intervals per bath changes integrated contact by +0.000288 mm² s.
The symmetric difference is 0.001802 mm² s. Comparing the former with
4×4×2 at 8 intervals gives 0.98238 mm² s, changing both mesh and sampling.

可另给 b_history 的 times_s 和 signed_pressure_Pa，两侧各自时序须覆盖同一窗口。
合并时间节点，按顶点过零及两条移动零线可能在边上相遇的时刻切分，再积分共同
正压区。面积时间积单位为平方米秒，另报双方独有部分及对称差。对称差积分误差
估计为两侧估计加两倍交集估计，近重合边界相减可能损失精度。上述合成整面
100 平方毫米，0.25–0.75 秒，粗格每浴采样 4 与 16 段净差 +0.000288 平方毫米秒，
对称差 0.001802 平方毫米秒。前者与 4×4×2 每浴 8 段相比为 0.98238 平方毫米秒，
同时改变了网格和采样。

### Separating mesh and sampling / 分离网格与采样

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_interaction`.
Use four binary contact fields in order 0 (2×2×1, four intervals per
bath), 1 (4×4×2, four), 2 (2×2×1, eight) and 3 (4×4×2, eight).
All use the same physical area and time window. Mesh discrepancies at
fixed sampling are 0.98139 and 0.98215 mm² s. Sampling discrepancies at
fixed mesh are 0.00144 and 0.00294 mm² s. These are finite differences
of sampled independently integrated fields, excluding implicit stepping.

For signs c = (1,−1,−1,1), the integral of the signed combination is
0.000764 mm² s. To avoid hiding local cancellations, integrate its
square as well. Since the signs sum to zero and an indicator difference
squares to its absolute value, sum −cᵢcⱼ times each of the six pairwise
disagreements to obtain 0.004382 mm² s. Near zero, subtraction can lose
precision. The summed quadrature estimate excludes clipping roundoff.

四个接触指示场按粗、仅空间加密、仅加倍采样、同时加密排列。每浴固定四、八段，
两网格差异依次为 0.98139、0.98215 平方毫米秒。固定粗、细网格时两采样率差异为
0.00144、0.00294 平方毫米秒。这里使用独立时间积分的采样场，未计隐式推进。
按正负负正组合积分净值 0.000764 平方毫米秒。为避免抵消，另积分组合的平方。
因系数和为零且指示场差的平方等于其绝对值，六对不一致量分别乘以两系数乘积
的负值后相加得 0.004382 平方毫米秒。近零时相减可能损失精度，求积误差估计之和
不含几何切分舍入误差。

### Reverse integration order / 交换积分次序

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_quadrature` generates
20 pairs of signed pressure traces on one triangle over one second
(seed 618). An independent calculation solves for the positive time
interval at each fixed subtriangle centroid, intersects the two time
intervals and averages over the face. With 64, 128 and 256 subdivisions
per edge, maximum differences from the moving-area calculation in mean
joint duration are 60.40, 20.70 and 7.28 µs. Centroid error remains.
These tests use a single linear time interval and no thermal solver.

上述命令用种子 618 生成单面一秒内的 20 对合成有符号压强历程。独立算法先在
各子三角形形心求两侧正压时间区间及交集，再按面积平均。每边 64、128、256 等分，
共同平均接触时长与移动面积法最大差为 60.40、20.70、7.28 微秒。仍有形心积分
误差。仅检验单段线性时间插值，未验证热求解器。

# Distributed contact and heat flow / 三维面接触和传热

```sh
os-physics examples/surface_contact.json --fields normal,history/1/pressure_Pa,history/1/heat_out_W
python -m unittest discover -s tests -p test_surface_contact.py
OPENBLAS_NUM_THREADS=1 python benchmarks/surface_contact.py
```

Pass the [case](../examples/surface_contact.json) to `os_physics.solve`.
Use one first-order [solid](solid.md) in a named xyz frame (SI), with each
body restrained even when separated. Each patch lists exterior triangles
`faces`. Inward normals come from the opposite tetrahedral vertex. A triangle
can appear only once. For two deformable bodies in the same mesh give
`other`, triangles in corresponding vertex order with separate node indices,
identical coordinates and opposite inward normals. Otherwise the support
is rigid. Use `gap_m` to represent a small initial clearance.

Each step adds absolute nodal xyz `loads_N` to persistent structure loads
and sets absolute xyz `support_m` translations per patch (zero for paired
faces). Omitted arrays mean zero. By default results follow patch, face and vertex
order, three samples per triangle, each with `weight_m2` equal to area/3.
A shared vertex contributes separately to each incident face, including
different normals. Sum `force_N` to obtain force on the first surface.
The opposite face receives the negative. Free entries of structure reactions
are equilibrium residuals after subtracting contact forces.

For relative translation u of first minus second, inward unit n, tangent
d = u − (u·n)n, stiffnesses kn_Pa_m and kt_Pa_m, compute

- p = max(0, preload_Pa − kn (gap_m + u·n)), with zero default preload and gap.
- Project kt (anchor − d) onto the tangent disk of radius mu p to give shear s.
- Force = weight (p n + s). On slip commit anchor = d + s/kt, on opening
  anchor = d, otherwise retain it. Initial anchors are zero.

Sparse Newton with backtracking uses the sliding tangent including variations
in pressure and direction. Each step reports Newton counts per coupling pass
in `iterations`. Only a converged step commits friction. The optional
`thermal` replaces prescribed delta_K. Supply positive per-material
conductivity_W_mK, reference_K, fixed_K (node to kelvin), and signed
nodal_power_W on every node. Patch conductance equals area weight times
(background_W_m2K + slope_W_KN × p), both coefficients defaulting to zero.
Background persists across a gap. Positive heat_out_W leaves the first side
for the paired vertex or rigid bath_K. Internal exchanges cancel in balance_W,
which sums fixed-node extraction and bath flow minus supplied power.
Every thermal component needs a heat path on each pass. Starting at reference_K
and continuing from the prior step, relax towards steady conduction until
the last unrelaxed maximum temperature difference in mismatch_K is within
tolerance_K. Mechanical temperatures differ from reported thermal temperatures
by at most this tolerance.

Small displacements, constant reference normals and
quasi-static steps only. No finite sliding or impact. See below for
transient heat storage. Refine near transitions and test interface laws,
relaxation and tolerances. Unresolved iterations raise errors. Stiff penalties
can ill-condition the solve. All values below are synthetic.

## Checks / 对照

A 10 mm cube (E = 1 GPa, ν = 0) and the platen each have normal stiffness
10⁷ N/m. A 2 µm closure gives 10 N in series and 100 kPa. The cube and
contact each contribute 10 K/W so a 20 K difference gives 1 W and a
310 K interface. Sliding 6 µm in y and 8 µm in z redistributes pressure.
Opening eliminates the contact heat path. Separate tests cover two cubes
in series, orthogonal supports and a uniform expansion case where the
temperature rise d satisfies d(d+1) = 6.

| bricks per axis / 每轴划分 | slide increments / 滑移步 | heat / W | peak / kPa |
|---:|---:|---:|---:|
| 1 | 8 | 0.998133 | 111.58 |
| 2 | 8 | 0.996094 | 129.40 |
| 4 | 8 | 0.993889 | 153.95 |
| 6 | 8 | 0.993021 | 165.76 |
| 4 | 1 | 0.993889 | 153.95 |
| 4 | 16 | 0.993889 | 153.95 |

The 4→6 heat change is below 0.1%, while peak pressure changes by about
7.7%. With 4 bricks per axis, 1→16 slide increments change y force from
1.80262 to 1.80188 N. Peak pressure remains mesh sensitive. Neither energy
balance nor load refinement establishes local pressure accuracy.

## 中文

使用一阶四面体实体，各体在分离时也须独立约束。每个接触区的 faces 为外表面
三角形，内法向由对顶点确定，不依赖绕序。一个面只能用一次。默认对侧为刚性
支承。双变形体应放在同一网格，other 按面和顶点顺序列出对侧三角形，两侧
节点编号不同、坐标完全一致、内法向相反。初始间隙 gap_m 单列。

每步 loads_N 为叠加在实体常驻载荷上的绝对节点力，support_m 为各支承的
绝对平移，双体配对处须填零。两者按统一坐标系 xyz 给出，省略为零。
默认按接触区、面、顶点顺序输出，每点面积权重为面面积的三分之一。相邻面的
公共顶点分别积分，可处理不同法向。force_N 是第一侧受力，对侧反向。
法向压强 p 按上式计算，预紧压强和间隙默认零，刚度单位 Pa/m。切向试应力
投影到半径 μp 的圆盘。滑移后更新锚点，分离时重置为当前相对切向位移，
粘着时保留。锚点从零起，整步收敛后才提交。iterations 按耦合轮次列出
带回溯的牛顿迭代次数。自由分量反力为计入接触后的力平衡残差。

可选 thermal 取代 delta_K，给出各材料导热率、参考温度、恒温节点和各节点
净输入瓦数。热导等于面积权重乘以基础系数加压强斜率项的和，基础项在分离时
仍保留。heat_out_W 正值表示由第一侧流向配对节点或刚性恒温支承 bath_K。
balance_W 为恒温节点及支承散热减输入，内部交换抵消。每轮都须有有效散热路径。
由参考温度起，后续步沿用上步温度，松弛迭代至未松弛的最大温差满足 tolerance_K，
力学所用温度与输出温度之差在该容差内。迭代不收敛时报错。

合成例中实体与界面等刚度串联，压入 2 µm 后为 10 N、100 kPa，热阻各为
10 K/W，温差 20 K 对应 1 W 和界面 310 K。滑移后上表显示每轴划分 4→6 时
总热流变化低于 0.1%，峰值压强仍变化约 7.7%。网格为 4 时滑移步数 1→16，
y 向力由 1.80262 变为 1.80188 N。峰值尚未证实收敛。仅限固定法向、
小位移准静态过程，未含大滑移、冲击，瞬态储热见下文。开闭附近需加密载荷步，
检查刚度、热导、松弛及容差敏感性，过高罚刚度可能造成病态。无实测标定。

## Tilt and partial lift-off / 倾斜与局部分离

Optionally give each step a `rotation_rad` array of small xyz rotation
vectors per patch, zero on paired faces. Rigid displacement at reference
vertex x is support_m + rotation_rad × x about the frame origin. For a pivot
at c subtract rotation_rad × c from the prescribed translation. Normals and
lever arms remain in the original configuration.

Each history entry includes one `resultants` row per patch. force_N and
moment_Nm sum actual vertex forces including shear about the frame origin.
As a separate integration check, clip each triangle to negative effective
gap. Integrating the affine compressive pressure over that region gives
closed_m2, clipped_normal_N and clipped_normal_moment_Nm. The signed
normal_error_N and normal_moment_error_Nm are vertex estimates minus clipped
values for the normal component only. They measure integration discrepancy
at the same solved displacement. They do not correct equilibrium, estimate
shear or thermal error, or bound displacement error. Opposing faces can
cancel errors in a patch total.

Run `python benchmarks/tilted.py`. A synthetic 10 × 4 mm rectangle of
fixed nodes with springs (10¹¹ Pa/m) under a 1 mrad y tilt and 3.7 µm gap
has pressure 10⁸ max(0, x−0.0037) Pa with x in metres. The triangular load
acts at x = 7.9 mm. The clipped force (7.938 N), y moment and area match
direct integration at all tested resolutions. From 1 to 32 divisions along
x, vertex force error falls from 58.73% to 0.0331%, y moment error from
100.92% to 0.0806%. The strip isolates quadrature from bulk compliance.

每步可为各刚性支承指定绕坐标原点的小转角向量 rotation_rad，配对界面填零。
参考点 x 处的位移为 support_m 加上转角向量叉乘 x。若绕 c 转动，先从平移
中减去转角向量叉乘 c。法向和力臂保持参考构型。resultants 按区汇总实际
合力及绕原点的力矩（含摩擦）。另沿有效间隙零线切分各面，在负间隙部分
解析积分线性压强，给出闭合面积、法向合力和力矩。误差为顶点积分减切分
结果，限同一位移场下的法向积分，未修正平衡，也不代表摩擦、传热或位移
误差，区内可发生抵消。上述合成固定节点弹簧条将积分与实体变形分离。
沿 x 从 1 加密至 32 格，合力误差由 58.73% 降至 0.0331%，y 力矩误差
由 100.92% 降至 0.0806%。切分结果与解析压强分布积分一致。

### Heat sequences · 逐步热载荷

When thermal is present each step may include extra_power_W, one signed
wattage per node added to the thermal baseline for that step alone. input_W
reports their combined sum. The contact anchors persist through a sequence
such as cold preload, steady illumination and cooling. By default each step reaches
steady thermal balance. No elapsed time or heat capacity is implied.
In the example, repeating the compression three times and adding [0,0.25]
repeated four times on step two gives 1, 1.5 and 1 W of bath heat flow.
See test_heat_sequence in tests/test_surface_contact.py.

给定 thermal 时，各步可用 extra_power_W 在基础热源上叠加逐节点瓦数，省略为零，
仅当步生效。input_W 记录当步合计输入。可连续模拟预紧、受热、冷却，保留摩擦
历史。默认各步均为稳态，无时间或热容含义。算例重复压紧三次，中间一步在右侧四个
节点各加 0.25 W，支承散热依次为 1、1.5、1 W。

## Nonmatching deformable faces · 非匹配变形体接触

```sh
python benchmarks/nonmatching.py | os-physics - --fields history/0/resultants,history/0/balance_W
python -m unittest discover -s tests -p test_nonmatching.py
```

For a paired patch with nonmatching=true, faces and other contain outward
triangles on independent grids. By default both sides require complete coverage on
one common reference plane within 1e−10 m. Use separate patches for distinct
planes. Keep gap_m for a uniform clearance offset. See [overlap](overlap.md)
and the [thermal interface](assembly.md) for geometry checks. Default paired
patches retain the vertex pairing described above.

In this mode samples are the three interior quadrature points of each
clipped subtriangle, ordered as in overlap. sample_m and weight_m2 give
the positions and per-point weights. overlap is keyed by decimal patch
index. Interpolate both displacement and temperature differences there.
Apply the transpose of the same interpolation for contact forces and heat.
Friction history stays at these reference points. For clipped normal force
diagnostics reconstruct the signed affine pressure at the three corners
before integrating its positive part. Opening and sliding fronts still
need refinement. No evolving surface search or finite slip tracking.

The synthetic 2×2 versus 3×3 grid test places two equal 10 mm slabs and
an interface spring in series. Their equal normal compliance divides
300 kPa nominal preload to 100 kPa, giving 10 N over 1 cm². Conductance
density becomes 1000 W/(m² K) and 30 K drives 1 W. A separate 50 N
tangential load test exercises opening and sliding and checks equilibrium
and residual friction on unloading. It does not establish local accuracy.

双体接触区设 nonmatching=true 时，两侧三角形均须外向，独立编号、共面且默认
完整覆盖。每个裁剪子三角形采用三个内部积分点，sample_m 给出位置。用同一
插值求两侧位移差与温差，再用转置分配反力和热量，摩擦历史固定在参考点。
压强截断诊断先反推子三角形顶点的带符号压强。不同平面分区输入。示例两块
等柔度板与界面串联，名义预压 300 kPa 对应实际 100 kPa、合力 10 N、传热
1 W。另测 50 N 切向加载后的局部张开、滑移和卸载残余力。仍需加密检查状态
分界，不支持变形后重新搜索或有限滑移。

## Transient storage · 瞬态储热

Inside thermal, provide times_s from zero with one interval per step,
positive capacity_J_m3K per material and initial_K per node consistent
with fixed_K. History starts at the first interval endpoint. The initial
state has zero friction anchors and no prior mechanical load history.
Include a preload interval to establish prior contact. Each step uses
its loads throughout the interval. The thermal solve adds lumped capacity
times temperature change divided by step duration. Each coupling iteration
uses the same previous endpoint until a converged state is committed.

The backward Euler energy ledger is input_J minus rejected_J (baths and
thermostats) minus stored_J, giving imbalance_J. Internal paired heat
cancels. Heat capacity permits insulated bodies and temporary separation.
Mechanical equilibrium remains quasi-static. Friction heating is opt-in below. Refine around changes in loads and contact status.

Run `python benchmarks/transient_contact.py`. Only node 1 of the synthetic
cube can change temperature. Its two tetrahedra give 1 J/K from one
quarter of each heat capacity, and 1/15 W/K from their squared shape
gradients 2/L² times kV. Two triangle weights give another 1/30 W/K
at 100 kPa. Exact excess temperature at 10 s is 10/e K. With 4, 8, 16
and 32 steps the errors are 0.4172, 0.2186, 0.1121 and 0.0567 K.
See tests/test_contact_time.py for opening and insulated pair checks.

在 thermal 内同时给从零开始的 times_s、每种材料的体积热容 capacity_J_m3K
和逐节点初温 initial_K，须符合恒温条件。每个载荷步对应一个时间区间，历史
从首个区间末开始。初始摩擦锚点为零，需要预紧历史时先安排预紧区间。采用
集中热容和后向欧拉，同一步的耦合迭代保持前步末温度不变。输入能量减外部
散热和储能变化得到 imbalance_J，内部传热抵消。力学仍为准静态，摩擦生热需显式启用。
单节点算例热容 1 J/K，总热导 0.1 W/K，10 秒末解析温升为 10/e K。时间步
从 4 加密至 32 步时误差由 0.4172 降至 0.0567 K。开闭附近需单独加密。

## Sliding band and energy · 滑移带与能量

```sh
python benchmarks/contact_fronts.py --case | os-physics - --fields history/1/resultants
python benchmarks/contact_fronts.py
python -m unittest discover -s tests -p test_contact_fronts.py
```

Use the fixed strip above with the pivot on z = 2 mm. After closing, move
the stop by D = 0.9 µm along +y at constant pressure, μ = 0.31,
kt = kn = 10¹¹ Pa/m. With a = 3.7 mm and tilt θ = 0.001 rad, slip
extends from a to a+b where b = kt D/(μ kn θ). For r = (x−a)/b
between zero and one, shear is kt D r and irreversible travel is D(1−r).
Beyond the band the shear stays at kt D with zero slip. Integrating gives
1.745419 N tangential force and width × b × kt D²/6 = 156.774 nJ of work.
The computed work sums minus the contact force dotted with the anchor
increment. This is exact per spring only for this monotone constant-pressure
slide with fixed direction after normal seating.

Replay both steps after bisecting each interval whose endpoint states
differ. The seed must sample all three states. Compare five rounds against
uniform spacing at the same final cell count. Errors are computed minus
analytic, with compression positive. Cell counts exclude earlier solves.

| mesh / 划分 | cells / 格数 | front bracket / 分界区间宽 µm | normal / 法向 mN | shear / 切向 mN | work / 功 nJ |
|---|---:|---:|---:|---:|---:|
| uniform / 均匀 |14|714.29|15.061|−1.174|−0.029|
| fronts / 仅分界 |14|78.125|0.281|−0.00725|−25.062|
| uniform / 均匀 |47|212.77|2.154|0.572|−0.157|
| fronts + slip interior / 分界与滑移区内部 |47|78.125|0.281|−0.00725|0.050|

Interior work density is quadratic. Front-only refinement misses that
curvature even when forces look accurate. The small uniform 14-cell work
error also depends on cancellation. This synthetic comparison isolates
quadrature. It cannot establish accuracy for deformable bodies. Compare
travel against edge clearances, texture and pressure length scales before
using fixed pairs. If overlap or partners change appreciably, use updated
contact geometry and history transfer. Compare possible dissipated power
(work times cycle rate for repeated identical strokes, counting return
separately) with the local thermal budget. Temperature prediction with
significant dissipation needs heat partition and transient transport.

合成刚性条绕上表面倾斜压紧后，沿 +y 恒压平移 0.9 µm。开闭与滑粘分界分别位于
3.7 和 6.603226 mm。滑移带内切应力线性上升，不可逆位移线性下降，两者乘积
积分为 156.774 nJ。上述锚点增量做功公式仅用于此恒压单向滑移。初始网格须采到
三种状态，每轮仅二分状态不同的区间或同时二分滑移区内部，重新计算两步。
表列计算减解析值，法向压缩为正，格数仅计末次网格。只追踪分界会漏掉带内二次
功密度的积分误差，均匀网格也可能因误差抵消而偶然准确。此例不验证变形体精度。
滑移距离应与边缘余量、表面纹理和压强变化尺度比较，配对与覆盖显著变化时需更新
接触几何并传递历史。相同冲程的功乘频率可与局部热预算比较，回程需另算。若不可
忽略，还需热量分配和瞬态传热模型，启用方法见下文。

## Deformable mount · 弹性支架

```sh
python benchmarks/elastic_fronts.py --case | os-physics - --fields history/1/resultants
OPENBLAS_NUM_THREADS=1 python benchmarks/elastic_fronts.py
python -m unittest discover -s tests -p 'test_*fronts.py'
```

Repeat the synthetic loading above on a 10 × 4 × 2 mm elastic strip
(E = 5 GPa, ν = 0.25), fixing both x ends. For a back-face two-gauge
readout about +y, subtract z displacement at x = 7.5 mm from that at
2.5 mm, both at y = 2 mm and z = 0, then divide by 5 mm. This includes
bending. The JSON lists final transitions as y, left x, right x (m) and
the two states. Bisect x intervals containing a transition in any sampled
row and replay the full load path three times, starting from 8 × 2 × 2.
The table compares the last mesh against uniform controls.

| x × y × z | Fy (N) | −Fz (N) | tilt / 倾角 (µrad) | K nnz | Newton LU |
|---|---:|---:|---:|---:|---:|
| local / 局部 16 × 2 × 2 |1.32085|6.42273|72.615|12053|5|
| 16 × 2 × 2 |1.29060|6.31640|78.109|12053|6|
| 32 × 2 × 2 |1.28313|6.28294|80.227|23813|6|
| 64 × 2 × 2 |1.28192|6.27720|80.885|47333|6|
| 32 × 4 × 2 |1.27172|6.29584|79.407|43467|6|
| 32 × 2 × 4 |1.25168|6.09897|90.671|43467|6|
| 32 × 4 × 4 |1.23836|6.10276|90.019|79093|6|
| 32 × 2 × 2, 8 slide steps / 8 步 |1.28331|6.28288|80.262|23813|19|

At mid-width the local and 64-cell meshes bracket slip to stick at
6.719–6.875 mm. Their opening brackets touch at 4.375 mm but lie on
opposite sides. Local refinement misses bulk compliance. Doubling z
resolution at 32 × 2 × 2 shifts tilt by +10.44 µrad, compared with
−0.82 µrad for y and +0.035 µrad for eight sliding increments. These
are sensitivities without a converged reference. K counts stored entries
of the full solid stiffness. Newton counts sparse factorizations per
history, excluding initial restraint checks, fill-in and earlier meshes
(20 total Newton factorizations across the four local runs). No dense
matrix or runtime comparison is implied.

同一合成载荷下仅固定弹性条两端。背面中心线 x 为 2.5 和 7.5 mm 两测点的
z 位移以前者减后者再除以 5 mm，包含弯曲。每轮把任一横排末步采到状态
变化的 x 区间二分并重算全部历史。局部与均匀 64 格的中心滑粘区间相同，
开闭区间却在 4.375 mm 两侧，倾角相差 8.27 µrad。32 × 2 × 2 下厚度
加倍划分使倾角增大 10.44 µrad，宽度加倍划分减小 0.82 µrad，滑动改用
八步增加 0.035 µrad。仅追踪界面分界不足以判断整体柔度，未证明收敛。
表列实体刚度存储项和单次历史的牛顿稀疏分解次数，不含约束预检与分解填充，
四次局部计算总计 20 次牛顿分解。

## Friction heating · 摩擦生热

```sh
python benchmarks/friction_heat.py
python benchmarks/friction_heat.py --emit .5 | os-physics - --fields history/1/resultants,history/1/input_W
python -m unittest discover -s tests -p test_friction_heat.py
```

All solves report per-sample incremental slip_m (anchor travel during slip,
zero on stick or separation) and slip_work_J = area × μ × endpoint pressure
× slip_m. Patch resultants sum slip_work_J, cumulative_slip_work_J since
the start, and current shear_elastic_J = Σ area × |shear|²/(2 kt).
Only converged steps advance history. Opening resets the anchor without
heating. The endpoint rule can miss unloading losses or attribute motion
across an open gap to reclosure. Resolve first touch before translating.
Subdivide pressure changes, turns, reversals and releases, and check
sensitivity. This is no general mechanical energy balance. Keep the
reference pairing fixed, replay the history after mesh changes.

For transient cases only, set top-level friction_heat_to_faces to one
fraction in [0,1] per patch to convert all slip work into heat. Omitting
the array disables conversion. Each thermal iteration distributes interval
average power through the shape functions of faces and the remaining
fraction through other. For a rigid partner the remainder leaves directly
as friction_external_W, outside the solid input and rejection ledger.
The sum of friction_nodal_W is included in input_W. Conductive heat_out_W
remains separate. Set tolerance_K below the temperature effect of interest.

In this synthetic control a 1 cm² fixed patch at 100 kPa slides along
(0,0.6,0.8). The tangential spring (1 MN/m) reaches 3 N at 3 µm.
Travel 0→2→10→10→7→0 µm dissipates 0, 21, 0, 0 and 12 µJ.
The first 10 µm take 25.5 µJ of work including 4.5 µJ stored.
The 0.25 s slide generates 84 µW. Node 1 gets one third of the first
side share f. Its backward Euler rise is f × 7 µJ/(1 J/K + 0.25 s ×
0.1 W/K), giving 0, 1.7073, 3.4146 and 6.8293 µK for f = 0, ¼, ½, 1.
This checks partition and time discretization against a discrete solution.
The fractions are assumptions without measured calibration.

逐积分点给出步内滑移量 slip_m 与耗散 slip_work_J，后者为面积权重乘摩擦系数、
步末压强与滑移量。每区 resultants 汇总当步耗散、从起点累计耗散及当前切向
弹簧储能。仅收敛后提交历史。开离重置锚点，不计生热。步末近似会遗漏卸压中的
耗散或在重新接触时多算间隙内运动。先解析初触再平移，变压、转向、往返和开闭
需细分检查。未给出完整机械能平衡。限参考配对不变，换网格应重算全程。

仅瞬态可选顶层 friction_heat_to_faces，每区填一个零至一的比例，省略则不生热。
启用时每轮将耗散全部转热，按步长折成功率，按形函数分给 faces 和 other 两侧。
刚性对侧直接带走的余量记为 friction_external_W，不进入实体热账。节点热源
friction_nodal_W 已计入 input_W，传导热流另列。温差容限应小于目标效应。
合成恒压往返算例累计耗散 33 µJ，首次到达 10 µm 另有储能 4.5 µJ。正向滑移
步内生热 84 µW，第一侧分热比例零至一时节点 1 温升零至 6.8293 µK。
解析值针对离散热方程，比例为假定，无实测。

### Pulse sensitivity · 热脉冲分热敏感性

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/pad_friction.py
python benchmarks/pad_friction.py --pad inner
python benchmarks/pad_friction.py --n 1
python benchmarks/pad_friction.py --count 16
python benchmarks/pad_friction.py --tolerance 1e-11
python benchmarks/pad_friction.py --emit .5 --n 1 --count 4 | os-physics - --fields history/4/resultants
```

Use the [pad exposure](mounted.md#exposure--曝光) 0.5 W pulse. For each
mesh compare every node and interval endpoint with the same solve sending
all friction heat to the rigid partner. Report the signed difference with
largest magnitude. Include the one-second preload in cycle work and time.
Power is the maximum interval-average generation over the cycle.
The table uses full deposition in the plate except the half-share column.

| pad / 位置 | n | intervals per leg / 每段步数 | cycle / nJ | power / nW | ΔT / nK | half / nK |
|---|---:|---:|---:|---:|---:|---:|
| inner |2|8|14.37|0.913|6.11|3.06|
| outer |1|8|354.75|9.925|63.34|31.67|
| outer |2|8|205.96|5.212|43.82|21.91|
| outer |2|16|208.67|5.285|44.57|22.29|

At n=2 the outer peak occurs at (35,20,0) mm at 41 s. Tightening
tolerance_K from 1e−10 to 1e−11 preserves the displayed 8-step peak.
The default 1e−7 K exceeds these signals. Worst single-step heat imbalance
is below 2.2 pJ. Spatial sensitivity dominates the tested temporal change.
The slide heat is tiny relative to the 20 J pulse here. No bound for
other contact laws, cycling rates or positioning errors follows.

沿用合成支承曝光算例，逐节点、逐时刻减去同网格摩擦热全部流向支承时的
温度，列出绝对差最大处的有符号差。除最后一列各半分热，表中摩擦热全部
进入板体。全程含一秒预紧，功率取步平均生热率峰值。外侧 n=2 时峰值在
(35,20,0) mm、41 秒。每段八步时耦合容差由 0.1 收紧到 0.01 nK 不改变
表中峰值，默认 100 nK 大于信号。单步热不平衡低于 2.2 pJ。该例空间
变化大于时间步变化，耗散远小于 20 J 脉冲输入，无法据此约束其他接触律、
循环频率或指向误差。

### Variable pressure · 变压误差

```sh
python benchmarks/friction_release.py
python benchmarks/friction_release.py --emit release --count 4 | os-physics - --fields history/4/resultants
```

Reuse the fixed patch and full heat deposition above. The first second
establishes the initial state. Over the next second assume a continuous
linear ramp sampled in N equal increments. Compare the discrete input
energy after seating against integrated slip work along that ramp.

* Release at fixed 3 µm tangent offset. Decrease pressure from 100 kPa
  to zero. The spring unloads along the Coulomb cap from 3 N to zero
  while the anchor travels 3 µm. All 4.5 µJ of initial shear energy
  dissipates. Endpoint sampling loses 4.5/N µJ.
* Close from 1 µm clearance to 1 µm compression while moving 10 µm
  tangentially. After first touch halfway through the ramp, 5 µm
  of travel splits into 3 µm elastic and 2 µm sliding while the cap
  rises linearly from 0 to 3 N. Exact work lost is 3 µJ. Even N
  samples first touch and overcounts by 6/N µJ. With N=3, the first
  closed increment includes gap travel and total work reaches 6.333 µJ,
  worse than the 6 µJ at N=2.

For N=16 the respective estimates remain 4.219 and 3.375 µJ. A closed
thermal ledger cannot distinguish these errors. Align load samples with
contact changes and refine within sliding periods before using heat rates.

合成恒定位移条在首秒建立初态，随后一秒线性加载，分 N 个等步。固定切向
偏移 3 µm，压强从 100 kPa 降到零，摩擦上限由 3 N 降到零，锚点移动
3 µm，初始切向储能 4.5 µJ 全部耗散，步末法少算 4.5/N µJ。另从间隙
1 µm 压至压入 1 µm，同时平移 10 µm。中途初触后 5 µm 行程含弹性
3 µm 与滑移 2 µm，摩擦上限从零升至 3 N，解析耗散 3 µJ。偶数步多算
6/N µJ。三步跨过初触，误计间隙运动，6.333 µJ 比两步的 6 µJ 更差。
十六步时两例仍为 4.219 和 3.375 µJ。即使热平衡闭合也应对齐状态变化
时刻并在滑移期间加密。

### Linear slip path · 共线滑移积分

```sh
python benchmarks/friction_release.py --rule linear
python benchmarks/friction_release.py --emit release --count 1 --rule linear | os-physics - --fields history/1/input_J
```

Optional top-level `slip_rule="linear"` integrates the pressure cap during
sliding between solved steps. The first step always uses the default
`"endpoint"` rule. Establish initial contact and shear there. Assume
affine local relative motion, fixed friction and collinear loading at
each sliding point. Include a zero effective gap sample at every
transition between compression and separation. The solver rejects a
skipped crossing or sliding with appreciable transverse initial shear.
Use refined endpoint steps for general vector paths.

Along the final shear direction (opposite anchor travel), initial trial
shear minus cap is −m. Its final trial excess is e = kt × slip_m.
For e positive the sliding fraction is r = e/(m+e). The cap averaged
over slip is C1 + r(C0−C1)/2 where Ci = μ pi. Multiply by area and
slip_m for work, including unloading up to zero pressure even if the
endpoint state is open. Feed the interval mean power into the same
thermal solve. This recovers 4.5 µJ on release in one interval and
3 µJ on closure in two. It does not resolve within-step changes of
direction, bulk compliance or the temperature trajectory.

顶层可选 `slip_rule="linear"`。首步仍按默认 `"endpoint"` 建立初态。
后续假定各滑移点相对位移随时间线性变化，加载共线，摩擦系数固定。
压入与分离之间需显式取有效间隙为零的时刻。漏采或滑移时初始剪应力有
明显横向分量将报错。一般矢量路径应加密使用默认法。

沿锚点增量的反向，试剪应力减摩擦上限由 −m 线性变到正超量 e，
滑移占比为 e/(m+e)，在这段内取摩擦上限平均值计算耗散。即使步末刚好
开离，也包含卸压至零的滑移。以全步平均功率反馈，单步卸压得到 4.5 µJ，
两步闭合得到 3 µJ。步内转向、实体响应和温度轨迹仍需单独细分。

### Rotating friction · 转向摩擦

```sh
python benchmarks/friction_orbit.py
python benchmarks/friction_orbit.py --emit 8 | os-physics - --fields history/8/resultants
```

Hold the same synthetic patch at 100 kPa. In bench (y,z) coordinates
let e = (cos θ, sin θ), b = (sin θ, 1−cos θ). Seat at θ = 0, then
drive the platen along 3e + 4b µm for one turn in one second.
The continuous anchor is −4b µm. Its derivative −4e µm/rad opposes
the shear force 3e N obtained from the anchor plus platen shift.
Thus the trajectory stays on the Coulomb circle and returns to the initial
anchor. Stored energy stays at 4.5 µJ. Integrating 3 N times 4 µm/rad
gives 24π µJ lost, half deposited in the solid.

With the endpoint rule, 8, 32 and 128 intervals give 58.698, 70.703 and
74.188 µJ. The final anchor errors are 1.005, 0.283 and 0.073 µm.
The final stored energy alone misses this directional error. Both the
polygonal input and discrete anchor update change with step count.

合成条恒压 100 kPa，在实验台 (y,z) 面沿上式圆周运动一秒。连续锚点
−4b µm 对角度的导数与摩擦力 3e N 反向，全程保持滑移，一周后锚点
回到起点。储能恒为 4.5 µJ，累计耗散 24π µJ，半数进入实体。默认步末法
取 8、32、128 步分别得到 58.698、70.703、74.188 µJ。末步锚点误差
分别为 1.005、0.283、0.073 µm，单看储能无法发现。加密同时改变输入
折线与离散锚点更新。

#### Separate geometry and history · 折线与历史误差

The same script integrates each straight chord independently of the
endpoint solver. Move elastically to the exit of the spring disk of
radius R = 3 µm. Over subsequent travel x in units of R, unit shear u
obeys du/dx = d − (u·d)u, with d the fixed chord direction. If initial
u·d = a, then u·d = (a cosh x + sinh x)/(cosh x + a sinh x).
The transverse component divides by the same denominator. Integrating
the parallel component gives slip R log(cosh x + a sinh x).
The reversal and oblique tests compare this solution with a scalar
control and 4096 local projections.

For 8 chords the exact polygon minus continuous work is −5.225 µJ
and the solver minus exact polygon is −11.475 µJ. For 128 chords these
are −0.0208 and −1.189 µJ. Most of the latter total error comes from
history integration. The norm of anchor drift on the exact polygon
is 1.25 nm, versus 72.93 nm from the solver. These drift norms do
not add as scalars.

同一脚本对每条直线先弹性加载至半径 3 µm 的弹簧圆盘出口，再按上述
单位剪力方向方程解析积分滑移量。用反向标量解及斜向 4096 次投影对照。
八段时折线解析减连续圆周为 −5.225 µJ，求解器减折线解析为 −11.475 µJ。
128 段时分别为 −0.0208 和 −1.189 µJ，历史积分误差占主导。此时折线
解析锚点漂移为 1.25 nm，求解器为 72.93 nm，向量误差模长不可直接相加。

#### Prescribed chord solver · 规定运动的逐段积分

```sh
python benchmarks/friction_orbit.py --rule chord
python benchmarks/friction_orbit.py --rule chord --emit 8 | os-physics - --fields history/8/resultants
```

Choose top-level `slip_rule="chord"` for prescribed piecewise linear
tangential strokes with all mechanical contact nodes fixed and pressure
constant at each sample across the sequence. Drive the rigid support.
These restrictions let the solver replace the endpoint shear without
changing any free equilibrium equation. The initial zero-anchor step
uses the endpoint projection, exact for straight loading from zero
shear under the same constant pressure. Subsequent strokes use the
analytic chord integration above, updating reaction, anchor and heat.
Here slip_m measures integrated path length and can exceed net anchor
travel. Friction heating remains optional and uses interval-average
power. At 128 steps the work bias falls from −1.210 to −0.0208 µJ,
with the polygonal path error still present. This mode cannot model
changing contact partners or pressure variation.

顶层 `slip_rule="chord"` 用于接触节点力学自由度全部固定、每个采样点
压强全程恒定、刚性支承分段直线切向运动的情况。修正切向力仅影响约束反力，
不改变自由方程。首步从零锚点恒压直线加载，沿用步末投影。此后按上式
逐段积分，更新反力、锚点与耗散。slip_m 为累计路径在本步的增量，可超过
锚点净移动量。分热仍需显式开启，取步平均功率。128 步时耗散偏差由
−1.210 降至 −0.0208 µJ，仍有折线误差。不支持变压或配对改变。

#### Elastic orbit · 弹性转向对照

```sh
python benchmarks/elastic_orbit.py
python benchmarks/elastic_orbit.py --emit 8 | os-physics - --fields history/8/structure/displacement_m/0
```

Give only the central contact node free x,y motion. Four linear
tetrahedra fill a pyramid with base vertices at ±L along x and y and
apex at z=L, L=10 mm. The central shape gradients are (±1,±1,−1)/L.
At ν=0 the cross terms cancel and the diagonal stiffnesses are each
(E+2G) times volume 2L³/3 divided by L². For E=50 MPa this gives
2/3 MN/m, equal to kt times the central weight 2L²/3. The friction
limit at that node is 2 N. The two springs in series reach it at
6 µm total deflection. The bulk takes half the elastic displacement.

Double the circular stroke above in the xy plane. The central work
alone is 2 N × 8 µm × 2π in the continuous solution. At 8 and 64
intervals the ordinary endpoint solver gives 78.265 and 97.337 µJ.
Exact polygon work from the condensed spring is 93.565 and 100.420 µJ.
The maximum central displacement discrepancy against the polygon drops
from 698 to 139 nm while force divided by bulk stiffness matches solved
displacement within 2e−17 m. Force equilibrium can hide slip error.
The synthetic free-node control omits heat and uses the default rule.

合成四面体棱锥仅底面中心节点可沿 x、y 移动。底面顶点在两轴正负 L 处，
高度 L=10 mm。中心形函数梯度为 (±1,±1,−1)/L。泊松比为零时交叉项
抵消，实体切向刚度为 (E+2G) 乘总体积再除以 L²，与中心接触弹簧同为
2/3 MN/m。中心摩擦上限 2 N，串联总弹性行程 6 µm，两者各半。将圆周
运动转到 xy 面并加倍，中心耗散解析值 32π µJ。默认法 8→64 步时中心
耗散 78.265→97.337 µJ，串联弹簧折线解析为 93.565→100.420 µJ。位移
最大偏差 698→139 nm，力平衡换算误差低于 2e−17 m，仍不能保证滑移精度。
本对照未启用热场。

#### Fixed octagon and heat · 固定八边形与热账

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/elastic_heat.py
python benchmarks/elastic_heat.py --emit 2 --share .25 | os-physics - --fields history/16/temperature_K
python -m unittest discover -s tests -p 'test_elastic*.py'
```

Keep the eight chords above fixed. Seat over the first second, then
traverse each edge in 1/8 s with equal subdivisions. The fixed rim
reaches 4 N at 3 µm and dissipates 12 µJ during seating alone.
The center just reaches yield. The analytic spring solutions including
seating give 93.565 µJ at the center and 237.660 µJ at the rim.
Deposit half locally and send half to the platen. Keep the rim and
apex at 300 K. With 10 W/(m K) and 1.2 MJ/(m³ K), the free center
has conductance k × 3V/L² = 0.2 W/K and lumped capacity 0.2 J/K.
Its rise at 2 s is 148.287 µK by numerical convolution of exact
center work with exponential decay (time constant 1 s).
Compare backward Euler using exact interval work to that reference
for time bias, then replace work by endpoint predictions for slip bias.

| steps/edge 每边步数 | Newton LU | center 中心 µJ | max anchor error 中心锚点误差 nm | slip bias 滑移 µK | time bias 时间 µK |
|---:|---:|---:|---:|---:|---:|
|1|33|78.265|1397|−24.866|−6.052|
|4|112|88.316|511|−8.662|−1.400|
|16|385|92.130|140|−2.374|−0.342|

At 16 subdivisions the solid receives 164.048 µJ, stores 29.114 µJ
and rejects 134.934 µJ. The platen takes another 164.048 µJ.
Even a step imbalance below 0.01 pJ leaves 2.72 µK bias.
LU counts mechanical Newton factorizations only. This synthetic
control has no thermal expansion, changing partners or mesh study.

固定前述八条弦，首秒就位，随后每边用时 1/8 秒，边内等分。外圈刚性约束，
首秒耗散 12 µJ，中心刚达滑移上限。含首秒解析总耗散分别为外圈 237.660、
中心 93.565 µJ。各半分热，外圈及顶点固定 300 K。中心热导与集总热容见上，
对解析中心耗散做指数核数值卷积，2 秒末温升 148.287 µK。精确分步耗散
代入后向欧拉减卷积值为时间偏差，再改用步末法耗散所得增量为滑移偏差。
每边 16 步时，实体与支承各获 164.048 µJ，实体储热 29.114 µJ、排热
134.934 µJ。单步热账差小于 0.01 pJ，温升仍偏低 2.72 µK。LU 仅计力学
牛顿分解次数。本合成对照未含热膨胀、变配对及网格研究。

#### Reference pairs · 参考配对适用性

```sh
python benchmarks/elastic_heat.py --emit 2 --pair-limit-m 15e-6 | os-physics - --fields history/16/resultants/0/pair_audit,history/16/pair_first_exceeded
```

Optionally set top-level `pair_limit_m` to a list of positive distances,
one per patch. Choose a conservative limit from available edge margins,
surface texture or pressure variation scales. At each committed sample
`pair_offset_m` is the xyz tangential displacement of faces relative
to the partner at the original reference coordinates, including support
rotation. It includes elastic motion. The corresponding
`pair_first_exceeded` is the zero-based first step where its norm
strictly exceeded the limit, or −1. Track even open intervals because
a later reclosure still uses the original pairs. Flags persist on return.

Patch `pair_audit` gives the current maximum offset and whether any
sample has ever exceeded its limit. `flagged_m2` sums those samples'
quadrature weights and `flagged_closed_m2` counts the subset currently
at positive pressure. `cumulative_flagged_slip_work_J` sums work for
each sample starting with its first flagged interval. The octagon ends
at a maximum of 6 µm yet all 200 mm² crossed the illustrative 15 µm
limit (rim step 4, center step 6), flagging 233.38 µJ of work.
This screens sampled history only. It does not compute actual lost
coverage, bound errors, change forces or transfer anchors. Refine time
to check missed excursions. If partner changes matter, use a model
with updated geometry and history transfer before trusting the loads.

顶层可选 `pair_limit_m`，每区一个正距离，按边缘余量、纹理或压强变化
尺度保守取值。逐点 `pair_offset_m` 为第一面相对原配对点的切向位移
三分量，含支承转动与弹性位移。其模首次严格超限的步号从零起算，未超限
记 −1。即使开离也记录，返回不消除标记。区汇总给出当前最大偏移和历史
超限标记，按积分权重合计曾超限面积及其中当前压强为正的面积。累计标记
耗散从各点首次超限区间起整步计入。八边形算例末步最大仅 6 µm，全部
200 mm² 却都曾超过示例限值 15 µm，外圈第 4 步、中心第 6 步，标记
耗散 233.38 µJ。只筛查已采样历史，不代表实际失接面积或误差界，不改反力
或迁移锚点。需细分查漏，显著变配对需另用更新几何并传递历史的模型。

#### Translating rail · 平移导轨

```sh
os-physics examples/rail.json --fields history/1/rail,history/2/resultants/0/cumulative_slip_work_J
python -m unittest discover -s tests -p test_rail.py
```

Optional top-level `rail` resolves changing partners for a homogeneous
rigid strip translating along one unit tangent `direction`. Give its
reference xyz `origin_m` and strictly increasing scalar `nodes_m` in
the structure frame. One preloaded patch with fixed contact nodes and
parallel normals is required. Set absolute `support_m` along the axis
from zero, with straight strokes between steps. Rotations and uncovered
samples are rejected. Assume constant pressure by default, full transverse coverage
and identical properties along the strip. Only the rigid strip may have
large travel. There is no deformable partner remeshing. See below for the optional rail temperature
solve.

For each fixed material sample, subtract platen travel from its initial
axial coordinate to obtain `position_m`. At a knot choose the segment
to the right except at the final endpoint. Report zero-based `segment`
and unsigned index change `crossings`. Carry each sample's global spring
anchor unchanged across segment boundaries. Interpolate the opposite
endpoint force onto rail nodes (`reaction_N`). Integrate linear shape
functions on each traversed segment over the sliding tail of the stroke,
excluding elastic loading and reversal. The resulting rail `slip_work_J`
is an alternative distribution of the same total irreversible energy,
before partition. Only `external_W` represents the rail's share per
interval when friction heating is enabled. This projection conserves
total work and its axial first moment for the discrete samples. Refine
the patch for spatial resolution.

顶层可选 `rail` 表示均质刚性长条，坐标为结构系中相对原点的轴向投影减导轨
平移量。输入单位切向、三维原点、严格递增的一维节点坐标，逐步给出从零开始的
绝对平移。仅单区预紧，默认恒压、平行法向、接触节点固定、横向全覆盖。只允许导轨
大行程，拒绝转动和越界。节点取右段，末端取左段，输出从零起的段号和跨段数。
锚点跟随固定采样点，换段保留全局历史。反力按末位置分配到导轨节点，沿实际
滑移区间逐段积分线性形函数，排除弹性加载与反向卸载。导轨耗散为分热前同一笔
功的另一种分布，不可重复相加。开启分热时 external_W 才是逐节点流向导轨的
平均功率。保留离散样点总功和轴向一阶矩，需加密接触面。未求双变形体重配对。导轨温度选项见下文。

Synthetic example / 合成对照：10 N × 0.3 = 3 N, elastic travel / 弹性行程
3 µm. Travel / 行程 0 → 12 → 11.996 → 0 mm. Every sample crosses a knot
on the short reversal with zero slip heat and spring energy dropping
from 4.5 to 0.5 µJ. Total dissipation is 3 × (0.011997 + 0.011994) =
0.071973 J. Independent quadrature checks each nodal work on the first
stroke. 短回退全部换段，无摩擦热，弹性储能由 4.5 降至 0.5 µJ。全程耗散
0.071973 J，首程逐节点与独立数值求积核对。

**Pressure ramps / 变压卸载**

With `slip_rule="linear"` the second and later steps can also prescribe
normal translation. Start at the reference preload with zero normal
translation. On this fixed-node rail an affine stroke may now cross zero
effective gap. Clip each sample at its crossing, release the shear spring
on withdrawal and reset the anchor at re-entry. Travel while open deposits
no heat. The rod diffuses the deposit during the remaining open time.
The solid receives step-average friction power and defaults to endpoint conductance.
Without a rail the linear rule still needs explicit zero-gap steps.
After yield, pressure varies linearly in time and slip rate is constant.
Split the path at rail knots and integrate pressure times each hat function
with two Gauss points. A falling pressure cap can cause slip even at fixed
axial travel. Deposit that work at the stationary coordinate.

In examples/rail.json set the linear rule and replace the three support
vectors by [0,3e-6,0], [0.5e-6,0.009003,0], [1e-6,0.009003,0].
During 9 mm travel the tangential force drops from 3 to 1.5 N.
Tangential drive work is 20.25 mJ and shear storage falls by 3.375 µJ.
The heat centroid travels 4/9 of that stroke relative to its starting
coordinate. Final unloading at fixed axial position dissipates another
1.125 µJ, of which 75% goes to the rail. Normal spring work is separate.

线性规则允许从第二步起加入法向平移，首步保持初始预压。
固定节点导轨按仿射行程逐点求零间隙时刻，开离释放剪切储能，重入时重设
锚点，开离后导轨继续扩散但空行程无返热。实体用整步平均摩擦功率和
默认端点热导。无导轨时线性规则仍需显式零间隙步。按屈服后的时间比例确定热源路径，在各段对压强与形函数之积做两点
高斯积分。按上列三步替换示例位移，9 mm 行程切向输入功 20.25 mJ，切向
储能下降 3.375 µJ，热源质心相对起点移动行程的 4/9。原位卸压释放剩余
1.125 µJ，其中 75% 给导轨。法向弹簧功另计。

Synthetic holdout / 合成留出 (`python -m unittest discover -s tests -p test_rail_crossing.py`).
From 3 µm axial preload travel, move 10 mm while lifting 2 µm, then
reverse 8 mm while restoring normal load. Only half of each stroke is in
contact. Dissipation is 7.5045 and 5.9955 mJ. Compare both directions
to explicit splits at zero gap, including each nodal deposit and a 64-mode
rod at 75% heat share. This keeps fixed material samples on the solid.
从轴向预行程 3 µm 起，前进 10 mm 同时抬升 2 µm，后退 8 mm 同时恢复压力，
两步各半程接触，耗散分别为 7.5045 和 5.9955 mJ。正反方向均与显式分步核对，
包括逐节点返热和分热 75% 的 64 阶导轨。实体侧材料采样点仍固定。

**Pressure-dependent heat to a prescribed bath / 给定热浴的变压换热**

```sh
python -m benchmarks.rail_exchange --steps 1 2 4 8 16
```

With transient heat and linear slip, `rail.heat_rule="affine"` integrates
pressure-dependent conductance against the two linear temperature hats
during contact. The first stroke retains the reference preload. Background
conduction spans the whole step. The returned `earlier_W_K` and `later_W_K`
multiply the respective excess temperatures. Their sum is the mean
`conductance_W_K`, alongside `endpoint_conductance_W_K`. The resulting
`heat_out_W` is step-average flow to a prescribed bath, independent of
frictional heating of the rod. Bulk conduction still uses backward Euler.
The default `endpoint` keeps the original outputs.

瞬态线性滑移可选上述仿射规则，首段维持初预压。按接触区间对压强热导乘
前后温差形函数积分，背景热导覆盖整步。前后系数之和为平均热导，另报端点
值。heat_out_W 为流向给定热浴的整步平均功率，与摩擦返热到导轨分别计算。
实体内部仍用后向欧拉，默认端点规则保持原输出。

At 300 K fixed against 298 K the three one-second strokes give 0.22,
0.07 and 0.07 J by exact ramp integration. With free temperatures,
16 steps per stroke give 0.306099 J (endpoint) and 0.307121 J (affine)
in total. 固温时三段解析换热量如上。放开温度后每段 16 步，两法累计
换热仍差约 1.02 mJ。合成对照不提供时间误差上界。

### Sliding heat sources / 滑移热源

```sh
python benchmarks/rail_temperature.py --emit | os-physics - --fields history/2/rail
python benchmarks/rail_temperature.py
```

Add `rail.thermal` with uniform `initial_K`, `area_m2`, volumetric
`capacity_J_m3K`, `conductivity_W_mK` and positive integer `modes`.
Requires transient friction partition. The first and last rail nodes bound
an insulated rod. Read end-of-step cross-section averages `temperature_K`
at material nodes, spatial mean `mean_K` and cumulative `stored_J` above
initial. Only the external friction share heats the rod. The contact bath
remains separate. No thermal feedback, transverse gradients or flash
temperature prediction.

Each moving sample projects onto cos(nπx/L) from the left end.
The constant term stores deposited joules divided by total heat capacity.
For n=1 through modes, integrate twice this increment against the cosine
and diffusion decay exp(−α(nπ/L)² × lag), weighted by normalized pressure
over sliding time only. Linear travel and pressure give exponential
moments of orders zero and one. Node spacing controls observation only.
Truncation can ring and undershoot near point sources. Check mode count.

在 rail.thermal 内提供上述均匀初温、截面积、体积热容、导热率与正整数
非零余弦项数，需启用瞬态摩擦分热。首末节点界定绝热杆，返回步末材料节点
截面平均温度、全杆均温和相对初始储热。仅计导轨分得的摩擦热，原热浴独立，
无反馈、横向温差或摩擦闪温。常数项按总热容守恒；其余项对真实滑移时段按
压强加权积分移动点源与扩散衰减，支持线性卸压。节点间距只影响观测，需检查
项数，点源附近截断可能振荡甚至低于初温。

Synthetic check / 合成核对：rail.json, 10 mm², 1 MJ/(m³ K), 10 W/(m K).
Independent reflected Gaussian kernels (13 periods, both images per edge,
adaptive quadrature in square root of time lag) give maximum sampled rises
0.179413, 0.125846, 0.277472 K at 1, 2, 3 s. 镜像高斯核独立积分得到上述
采样峰值。16 → 512 项首程最大节点差 21.105 → 0.513 mK，回程
10.502 → 0.0164 mK。停滑一秒后的吻合掩盖了热源附近的误差。末步累计储热
53.97975 mJ。These are sampled differences after moving, resting and
returning, without measured validation or a bound on peak error.

### Finite source width / 有限热源宽度

```sh
python benchmarks/rail_temperature.py --width .0016
python benchmarks/rail_temperature.py --width .0016 --emit | os-physics - --fields history/0/rail
```

Optional `rail.thermal.source_width_m` spreads each sliding heat input uniformly
over that full axial width around its moving center (default zero). Every
footprint must stay inside the rod throughout travel, including sticking.
Averaging cosines gives sin(k w/2)/(k w/2), preserving total heat and centroid.
This changes the rod temperature calculation alone. Reaction and nodal work
and power still represent point samples. Overlapping heat inputs add linearly.

可选全宽 w 将热源在移动中心两侧各铺开 w/2，默认零。包括黏着在内全程须覆盖，
重叠线性叠加。对余弦项取区间均值，保留总热量与热源质心。只影响导轨温度，
反力、节点功与功率仍按点分配。上例独立镜像核对高斯沿宽度积分，512 项三个
时刻节点最大差小于 0.7 µK，首程采样最高温升 159.326 mK，点源镜像参考
179.413 mK。两者末步储热同为 53.97975 mJ。Synthetic samples only.

### Two deforming lines / 双侧变形与重配对

```sh
os-physics examples/sliding.json --fields history/0/segments,history/1/dissipated_J
```

Use kind `sliding` to replay prescribed trajectories, e.g. exported axial
positions from two separate structural calculations. Supply ordered absolute
positions at every time in one named axis, linear in time. Each A material
sample carries a shear spring (N/m, initially relaxed), positive constant
normal force and Coulomb limit μN. B nodes interpolate material velocity on
the current segment. Both lines may stretch. B must cover A, with no
inversion. No normal separation, rotations, contact feedback or free motion
solve. Do not add this work to friction already counted in another model.

Split at moving B knots. For local time u from 0 to 1, length L₀(1+ru)
and signed gap g from the left node, relative travel integrates
(g′−rg₀)/(1+ru). Carry elastic extension continuously across knots and
solve for first yield before accumulating slip. Positive endpoint reactions
act along the axis. Work is by prescribed actuators against these forces.
Eight-point Gauss integration per stick or sliding piece estimates nodal
work and B heat weights. Compare imbalance_J (work minus change in spring
energy minus dissipation), refine time for strong stretch and check heat
distribution separately. Stored energy is instantaneous. Work and slip are
interval increments. Heat is interval mean power for thermal.extra_power_W
on each side, with all dissipation converted and fraction heat_to_a on A.

两侧各给定同一坐标轴下逐时刻有序材料点的绝对位置，步内线性运动。A 点携带
初始松弛的剪切弹簧与恒定法向力，B 段按变形后位置插值材料速度。跨节点切段，
传递弹性伸长，按相对速度积分并定位屈服。全程须覆盖。仅回放给定位移，
无开离、旋转、自由位移求解或接触反馈。勿重复计热。端点反力沿轴为正，
驱动功抵抗接触反力。各段八点高斯积分，检查功减储能变化和耗散的残差，
大伸缩时加密时间另核分热。储能为瞬时量，功和滑移为区间增量，耗散全转热，
两侧平均功率可分别接热网络。合成例第二点去程经过 0、1、2 段，两点相对
行程分别为 20、22 mm 乘 ln(4/3)，回程先弹性卸载并反向加载共 1 mm。
去回程耗散分别为 8.455826、7.705826 mJ，均未实测。

#### Thermal replay / 分热复算

```sh
python benchmarks/sliding_heat.py
python benchmarks/sliding_heat.py --emit | os-physics - --fields thermal/temperature_K
```

Optional `network` takes [nodal thermal inputs](thermal.md) in A then B
material order with [optional auxiliary nodes](passive_events.md#independent-coolant-volumes--独立冷却容腔) last. Sliding supplies elapsed times and interval-averaged extra
power. Use power_W for steady external loads and extra_power_W for
additional signed watts per interval and node. The thermal clock starts at
origin_s on the mechanical clock. Links stay attached to their nodes.
[Repeated heater switching and contact events · 分时加热与接触事件](passive_events.md#repeated-engagement--重复接触).
No automatic cross-interface conductance, thermal feedback or change of
conductance with stretch. Compare time subdivisions even for the exponential
integrator because the sliding source moves within each interval.

可选 network 按 A 后 B 材料点顺序设置热网络，末尾可追加辅助节点，power_W 给出额外恒载，
extra_power_W 可按区间、节点叠加带符号的瓦数。
时程与区间平均摩擦热自动生成，热时钟从机械时刻 origin_s 起算。
导热连接固定，不自动跨界导热或随伸长变化，无温度反馈。合成绝热例每点
0.01 J/K，每程 1、8、32、128 步的 B 末点折返温升分别为 103.715、
106.687、106.848、106.860 mK。折返点 A 的两点共同多走 10 µm，
128 步温升增加 0.463 mK，总耗散从 16.16165 增至 16.18754 mJ。
单步热源平均误差超过此行程效应。指数法只精确传播分段恒定载荷，
仍须细分移动热源时间，不据此给出实物控制公差。

#### Compliant commands / 柔性驱动

```sh
python benchmarks/sliding_drive.py
python benchmarks/sliding_drive.py --emit | os-physics - --fields history/31/actual_a_m,thermal/temperature_K
```

With optional positive `drive_N_m` per A sample, `a_m` gives the commanded
spring anchor D. The massless point x starts relaxed and solves K(D−x)=F,
where F is the contact spring force on B. Each point moves independently.
The track still follows prescribed motion. Supply ordered commands and
ensure actual points stay ordered (checked at sample times only). The
track must cover actual points, even if an anchor overhangs. No inertia,
normal load variation, in-plane coupling between A points or heat feedback.

On each moving segment let v be command speed minus track material speed
at x. During elastic loading or unloading F′=kpv, p=K/(K+k). At outward
sliding F′=0 and p=1. With segment length L, v′=−p(L′/L)v. Integrate this
power law up to a crossing or force cap, then restart with continuous F.
The segment fraction evolves at pv/L. Nodal work and heat use the same
eight-point integration as above. `work_a_J` is work at D, `stored_J`
includes `drive_stored_J`, and `actual_a_m` reports solved x. Reactions
are still contact forces. Use the thermal history for both bodies.

指定每点正驱动刚度后，a_m 为弹簧锚点指令 D，实际位置 x 由 K(D−x)=F
平衡求得，F 为作用于 B 的剪切力。初始无载。按当前段长的幂律积分相对速度，
在换段及屈服处切分，反向先卸载。驱动功取锚点功，总储能含驱动弹簧。
B 给定位移，仅要求覆盖实际接触点。A 各点独立、无惯性、恒法向力，
实际点次序只核对采样时刻，须另确保步内不交叉。无热反馈。

合成例驱动与接触刚度相等，折返点实际位置 8.5、10.5 mm。每程 128 步，
往返耗散 13.96409 mJ，B 末点折返温升 82.217 mK。独立参照每小步冻结配对，
以串联刚度做增量限幅和显式导热，每程 256 至 16384 步时总耗散差由
+0.5135 降到 +0.0080 µJ，折返和终态全部节点最大温差由 548 降到 8.24 µK。
These synthetic differences include time discretization in both calculations.
No specimen measurements or continuous-time peak bounds.

#### Heat exchange along the stroke / 移动接触导热

```sh
python benchmarks/sliding_exchange.py
python benchmarks/sliding_exchange.py --emit | os-physics - --fields history/31/contact_links,history/31/contact_W
```

[Load-dependent conductance · 法向力相关热导](passive_events.md#load-dependent-heat-transfer--法向力相关的移动热导)

With a nodal network, optional `contact_W_K` sets a nonnegative conductance
per A point. Integrate linear B shape functions in time over the actual
trajectory including elastic sticking. Divide each point conductance between
B nodes using those interval mean weights. This models parallel thermal
paths. Each carries equal and opposite heat rates on A and B. Do not
duplicate the same path in network.links. The interval operator is rebuilt
for each propagation. Each history row lists added `contact_links` as
[A index, B index in combined network, W/K] and corresponding `contact_W`
from A to B at the end temperature with interval mean conductance.
These rates cannot be used as interval energies. Use thermal.intervals
for total energy balance. thermal.link_W follows the final network order
(static links, last moving links, then bars).

给定热网络时，contact_W_K 按每个 A 点设置非负热导。按实际位置对 B 形函数
做时间平均，含黏着和换段，再分配为并联热路，勿在固定连接重复计入。
每步按平均热导重建算子。contact_links 记录合并网络的两端编号与热导，
contact_W 为步末温度下从 A 到 B 的功率，不能直接乘步长求能量。
不考虑接触面积、压力或温度改变热导，无温度对运动反馈。

Compared to the insulated interface at the same resolution, adding
0.01 and 0.02 W/K changes the synthetic outer B temperature at reversal
by −3.641, +2.484, +2.596 and +2.604 mK at 1, 8, 32 and 128 steps per leg.
合成算例中每程一步会判错导热影响的方向。每程 128 步时 A 最终多储热
0.8142 mJ，系统累计能量残差绝对值小于 2e−14 J。能量守恒不能替代时间加密，
未做实测。

#### Separating time averages / 分离两类时间平均

Run `python benchmarks/sliding_exchange_reference.py`. Reuse the independent
incremental mechanical reference above. Advance six thermal histories by
explicit midpoint on the same fine grid. For each friction source history
(fine or averaged), subtract the corresponding insulated outer B reading
at reversal. Hold only the indicated quantities at their bin averages.
All bins lie within one leg. The table gives differences in mK with
8192 mechanical steps per leg. Interaction = both − source − G + fine.

| Bins per leg / 每程分段 | Fine / 细步 | Source only / 仅平均热源 | G only / 仅平均热导 | Both / 均平均 | Interaction / 交互项 |
| --- | --- | --- | --- | --- | --- |
| 1 | 2.6044 | −0.6746 | 0.6453 | −3.6409 | −1.0072 |
| 8 | 2.6044 | 2.5092 | 2.5802 | 2.4835 | −0.0016 |
| 32 | 2.6044 | 2.5969 | 2.6029 | 2.5954 | −0.000001 |

独立增量参照在相同细步上用显式中点法传播六组温度，折返与终态均核对
两侧总储热。对每种热源时序均扣除相同热源下的绝热界面结果。每程只分
一段时，仅平均热源已使合成例温差反号，仅平均热导仍为正。交互项为
两者均平均减去两项单独平均再加细步值。细步每程 512、2048、8192 时，
对照主求解器分段平均结果（含绝热基线），三种分段、六节点、折返与
终态的最大绝对温差约为 241、60、15 µK。仍含细步配对和传播误差。
The fine grid is a numerical reference for these synthetic histories only.
Differences smaller than its refinement changes are unresolved.

#### Normal load history and release / 法向载荷时程与开离

```sh
os-physics examples/sliding_unload.json --fields history/1/loss_J,history/2/contact_links,history/3/reaction_a_N,thermal/temperature_K
```

For either prescribed or compliant commands, `normal_N` can also be a
nonnegative time-by-A array, linear between samples. This overrides the
constant load assumption above. Insert samples at the onset and end of
opening. Two zero endpoints give an open interval with no friction,
contact links or counted slip. Recontact starts with zero shear.
Positive normal force keeps the specified contact conductance even if
friction is zero. The normal motion and its work are outside the model.
A supplied load history cannot predict when a clamp actually opens.

At each contact search the elastic force trial against **both** moving
bounds ±μN, including interior extrema of trial minus bound. At sliding
force F = ±μN, the solved speed is D′−F′/K and the irreversible rate is
that speed minus interpolated B speed and F′/k. Stop sliding if this
rate turns inward. Integrate its absolute value for slip and weight by
μN for energy with eight-point quadrature on each piece. A history input
adds endpoint `normal_N` and interval `loss_J` per point. Check imbalance
and refine through steep stretch or closely spaced events.

规定位置或柔性驱动均可将 normal_N 设为逐时刻逐点的非负载荷，步内线性。
在开离起止时刻显式取样。两端零载的整步断开接触热路，不计滑移，重接触
从零剪力开始。正载时热导仍按给定值分配。法向运动与功不在账内，开离
时刻需给定。步内检查试算剪力与正负摩擦限的差值极值，防止漏掉短时滑移。
滑移中扣除两弹簧伸长率，将不可逆行程按瞬时摩擦限加权积分求各点耗散。

合成算例中两根 1000 N/m 弹簧串联，锚点移动 2 mm 后剪力 1 N，各储能
0.5 mJ。锚点停住，法向力由 4 N 线性减到零时，接触点前移 1 mm 并跨段，
累计不可逆行程 2 mm。解析耗散为三角形面积 1 mJ，全由储能释放。
B 侧 0.7 mJ 按 1/12、19/21、1/84 分配。开离移动 2 mm 后反向重接触，
A 末反力 +0.5 N。Synthetic check only, without measurements.

#### Clamp travel / 夹具法向行程

```sh
os-physics examples/sliding_clamp.json --fields history/0/normal_work_J,history/1/contact_fraction,history/1/total_imbalance_J,thermal/temperature_K
```

Replace normal_N by signed closure_m (time by A point, linear within a
step, positive into the pad) and positive normal_stiffness_N_m per point.
N = kn max(closure, 0). Each point independently cuts off the open part
of its stroke at zero closure before computing slip, work and residence.
contact_fraction is the closed duration divided by the step duration.
Heat inputs and conductances still average over the **whole** step.
Insert opening events explicitly to resolve thermal transients.

normal_work_J integrates N d(closure) per point. normal_stored_J sums
N²/(2 kn). Include initial_normal_stored_J for a preloaded start.
stored_J and imbalance_J still describe shear and drive. total_stored_J
includes normal storage. total_imbalance_J compares all actuator work
with total storage change and dissipation. The normal spring is reversible,
independent of shear and temperature. The prescribed travel controls the
friction bound. This does not predict clamp travel under external loads.

用逐时刻逐点的 closure_m 和各点法向刚度 normal_stiffness_N_m 替代
normal_N。正值压紧，负值为间隙，步内线性。各点单独截取正压时段，
contact_fraction 为其占比。热导和热源仍按整步平均，热瞬态需加密。
法向功为各点接触力对压入量的积分，初始预压储能单列。原储能与残差
仅含切向及驱动，total_stored_J 与 total_imbalance_J 计入可逆法向弹簧。
此时切向和温度不反作用于法向力。

In the synthetic example contact lasts one second in each step.
合成例两步各接触一秒，占比 1/2、1/3。法向功依次 +1、−1 mJ。
剪力从零升至 0.5 N，2 mm 接触行程中两弹簧共伸长 1 mm，滑移
1 mm，耗散 0.25 mJ。锚点停止后卸载再耗散 0.25 mJ，绝热网络共储热
0.5 mJ。No measurements were used.

#### Reciprocal pad compliance / 法切互易耦合

```sh
os-physics examples/sliding_coupled.json --fields history/0/normal_N,history/1/normal_N,history/2/normal_work_J,thermal/temperature_K
```

Optionally supply dimensionless shear_per_closure β per A point with
closure_m. Positive β means that compression shifts the pad's zero-shear
position toward +x. Restrict B to rigid translation during contact.
Let c be positive compression, e the pad shear travel after subtracting
irreversible slip, k the shear stiffness and kn the relaxed normal stiffness.
Use the elastic potential

    U = kn c²/2 + k (e − β c)²/2
    F = k (e − β c),   N = kn c − β F
    −μ kn c/(1 − μ β) ≤ F ≤ μ kn c/(1 + μ β).

Both denominators must be positive. extension_m is F/k. Initially F = 0
even for preload. With drive stiffness K the sticking increment of F is
the relative command increment minus β Δc, divided by (1/k + 1/K).
On each closed linear stroke, intersect the trial line with the moving
bounds. After first yield follow the active bound. Integrate the products
of linear shape and force functions exactly between node crossings.
shear_transfer_J = −∫β F dc contributes to both the shear balance
(imbalance_J) and normal_work_J. Count it once in total work. The normal
storage component remains kn c²/2. Temperature does not change the law.

逐点指定无量纲 shear_per_closure，正值表示压紧使零剪力位置沿 +x 移动。
接触时 B 仅可刚性平移，要求 μ|β| < 1。以上势能对剪切和压入量的导数
分别给出 F 与 N，A 的切向反力为 −F。初始剪力为零。法向功包含转入切向
的功 shear_transfer_J，汇总时勿重复相加。闭合段按线性试算剪力与移动
界限的交点确定滑移起点，换段后对形函数和力的乘积逐段精确积分。

Synthetic check / 合成核对：β = 1，μ = 1/2，压紧 1 mm 后横移 3 mm。
压入量不变而法向力从 2 N 降至 2/3 N。两侧极限剪力 −1 N 与 +1/3 N。
横移与松夹耗散分别 5/9 和 2/9 mJ，松夹返还法向功 1/3 mJ。
This is a local constitutive example without temperature feedback or
measurement validation.

#### Energy through the cycle / 功热联合核算

```sh
os-physics examples/sliding_coupled.json --fields energy/total,energy/peak_interval,energy/peak_abs_imbalance_J
```

With a network, energy.intervals follows history in order. energy.total
sums each signed term. peak_interval indexes the largest absolute step
imbalance from zero. The external balance in J is

    imbalance = work + external_heat − mechanical_change − thermal_change
                − environment − sink.

work includes both tangential actuators and, only for closure input,
normal work (includes_normal_work). external_heat integrates network
power_W plus extra_power_W. Positive environment and sink denote heat removed.
deposited subtracts external heat from the thermal solver's integrated
input. conversion_error is mechanical dissipation minus deposited heat.
Subtraction can lose small friction contributions beside large heaters.
Balance tests accounting, not temperature or trajectory accuracy.

有热网时，energy.intervals 与 history 逐行对应，total 为带符号合计，
peak_interval 是最大绝对残差所在步的零基序号。给定法向力时仅计切向功；
压入量模式计入法向功与预压储能变化。外部热量含热网恒载与分时功率，
环境与恒温器移走的热为正。摩擦耗散减去热网实际输入扣除外部热后的
差值即 conversion_error_J，强外热源可能导致相减损失精度。
合成耦合例外功与储热均约 0.777778 mJ。仍需检查时程加密下的局部温度。

#### Local temperature check / 局部温度核查

```sh
python benchmarks/sliding_coupled_heat.py
python benchmarks/sliding_coupled_heat.py --emit 9 | os-physics - --fields thermal/history_K/18
```

The coupled example has an analytic source history. During the second
second the shear trial rises at 3 N/s from −1 N. Sliding starts at
1 + 4/9 s and the pad crosses B1 at 1 + 2/3 s. Power is 1 mW during
sliding up to 2 s, then (3 − t) 4/9 mW through release. Independently
advance four temperatures with DOP853 using instantaneous power, position
and conductance. Restart at each event. Check total storage against the
analytic heat at 2 and 3 s. Tightening relative tolerance from 1e−8 to
1e−12 changed these snapshots by at most 1.23e−12 K in one run.

| Steps/s 每秒步数 | Error in B2−B0 at 2 s (mK) 温差偏差 | Max nodal error at 2 and 3 s (mK) 最大节点偏差 |
| --- | --- | --- |
| 1 | −2.007197 | 1.683771 |
| 3 | −0.222984 | 0.112742 |
| 9 | −0.020310 | 0.012844 |
| 27 | −0.002256 | 0.001427 |
| 81 | −0.000251 | 0.000159 |

按解析滑移时刻和换段时刻分段，用瞬时热源与热导独立推进四节点温度。
2 s 时 B2−B0 参照值 2.842981 mK。表中偏差为整步平均解减去连续参照。
每秒一步时累计能量残差仅约 5.18e−16 J，仍低估该温差约 71%。
每秒 9 步起所有事件均落在网格上，仍有步内平均误差。仅为该合成工况的
数值参照，无实测。The reference applies to this specific fixture only.

#### Temperature-controlled closure / 温控压入量与单向假设核查

```sh
os-physics examples/sliding_feedback.json --fields thermal_feedback/status,thermal_feedback/max_abs_residual_m,thermal_feedback/delta_normal_N,thermal_feedback/replay/history/0/contact_fraction
```

With a network and closure_m, supply a signed thermal_closure_m_K matrix
(one row per A point, columns in combined thermal node order). Model an
external, quasi-static normal actuator. Positive gain increases compression.
Start with the prescribed solution, retained at top level. After each pass
apply the same sampled law at every time and replay from the initial state.

    c_next(t) = closure_m(t) + gain @ (T_pass(t) − T_initial)

Interpolate corrected samples linearly. By default thermal_feedback
contains a single_replay for sensitivity screening. To iterate, supply
positive feedback_tolerance_m and set feedback_iterations (default 1).
Check status before using replay. converged means the maximum absolute
difference between next and applied corrections over all samples and
points meets the tolerance. iteration_limit leaves the last unresolved
replay available. max_abs_residual_m records each pass. residual_m is the
final signed difference. changed_at_samples flags changes of positive
closure. delta fields are replay minus baseline. Contact fraction, forces
and dissipation follow history rows, temperatures include the initial sample.

This sampled fixed point has no convergence or uniqueness guarantee.
Refine time separately. For passive thermal expansion this is a sensitivity
check only. Normal work is supplied by an external actuator. No reciprocal
thermoelastic heat, control delay, actuator saturation or temperature
dependence of friction is modeled.

给定热网和压入量后，thermal_closure_m_K 每行对应一个 A 点，每列对应
合并热网节点。以初温为基准，正增益表示温升压紧。保留顶层单向结果，
按各时刻温升修正原始压入量，从初态整段重算。默认只重放一次。指定
正反馈残差容差（单位 m）与迭代上限后，须核查 status。iteration_limit
保留未收敛结果，converged 只表示所有采样点的压入量修正残差达标。
各 delta 字段为重放减去单向结果，changed_at_samples 标记接触状态变化。
无收敛或唯一性保证。法向功由外部执行器提供，若用作被动热膨胀估算，
只宜评估敏感性，未计热弹反向热效应、控制延迟、行程限位和摩擦温变。

Synthetic example / 合成例：初始压入 5 µm，温升 1 K 松开 10 µm。
单向保持 5 N，耗散 1.996 mJ。每秒一步时设接触时长为 f 秒，剪力
三角形峰值 2f/(f+0.002) N，外部加热与摩擦共升温 1+0.1f²/(f+0.002) K。
按线性插值开离条件，f 乘以上式等于 0.5，独立求根得 f≈0.47731236，
耗散 0.475321 mJ。该值仍有时间离散误差，未实测。

#### Continuous release check / 连续开离时刻核查

```sh
python benchmarks/sliding_feedback.py
python benchmarks/sliding_feedback.py --emit 8 | os-physics - --fields thermal_feedback/status,thermal_feedback/replay/energy/total
```

For the synthetic actuator above, let θ denote the temperature rise in K.
Up to yield θ = t, with t in s. The trial 1000 t N meets the limit
F = 2 − 4 θ N at t = 2/1004 s. During slip the irreversible speed is
0.001 + 4e−6 dθ/dt in m/s because the shear spring unloads. Integrate

    dt/dθ = (0.01 − 4e−6 F)/(0.01 + 0.001 F)

to θ = 0.5 K. Integrating F times the actuator velocity independently
gives the heat since no shear energy remains. The reference opens at
0.4559598873 s with 440.401127 µJ dissipated. Normal work remains external.

| Steps/s 每秒步数 | Opening error (µs) 开离偏差 | Dissipation error (µJ) 耗散偏差 |
| --- | --- | --- |
| 1 | +21352.47 | +34.919574 |
| 8 | +384.08 | +0.849596 |
| 32 | +24.01 | +0.040734 |
| 64 | +0.635 | +0.006866 |
| 128 | +0.948 | +0.000812 |

以上只针对该合成温控执行器。先按黏着升温求初滑，再由剪切弹簧卸载
修正滑移速率，按热平衡积分至温升 0.5 K。以剪力对切向位移积分另核耗散。
表中采样解减去连续参照，压入残差均小于 1e−14 m。开离误差未单调下降，
不可仅凭耗散或反馈残差选择步长。No experimental validation.

#### Passive normal expansion / 被动法向热膨胀

[Continuous two-pad reference · 双点连续参照](passive_events.md)

```sh
os-physics examples/sliding_passive.json --fields thermal_feedback/status,thermal_feedback/closure_m,thermal_feedback/replay/energy/total
```

Set positive `passive_tolerance_K` instead of the actuator tolerance in m.
Use the same gain matrix G and iteration limit. The top level retains the
one-way calculation. Check `thermal_feedback.status` before using `replay`.
The maximum absolute temperature update must meet the tolerance across
all nodes and times. The residual in m is G times this signed update.
No shear_per_closure in this model. The normal free energy is

    c = prescribed closure + G (T − T_initial)
    N_i = k_i max(c_i,0)
    Ψ_normal = Σ N_i²/(2 k_i)

The entropy contribution −GᵀN gives an internal energy correction
−TᵀGᵀN and signed reversible heating T_j Σ_i G_ij dN_i at node j.
C is the uncoupled heat capacity. To certify positive constrained capacity
on free nodes we require diag(C/T) − Gᵀ diag(k) G positive definite
using all pads and each node's highest trial or updated temperature
in each pass. This conservative check may exclude viable partial contact.
Heating and cooling can both occur without sliding.

Assume linear sample interpolation, integrate reversible heat over the
closed part of each step, then apply interval mean power. Network
convection and radiation follow the chosen thermal integrator.
In replay history, normal_work_J uses effective closure and
external_normal_work_J uses prescribed closure. reversible_heat_J
is per thermal node. In the combined energy ledger, work_J includes
only external work, deposited_J counts friction alone. Add
coupling_change_J to mechanical_change_J and thermal_change_J before
balancing against work plus external heat less environment and sink.
Reversible heat is internal. Preserve time refinement even after convergence.

指定正的 passive_tolerance_K 替代执行器压入容差，禁用剪切压入交叉项。
原工况保留在顶层。检查所有时刻、所有节点的最大温度更新量达标后再取
replay。上式采用单向法向弹簧自由能，热容为未耦合值。用各自由节点最高
试算温度、全接触刚度做正定充分条件检查，可能保守拒绝局部接触。
按温度与压入量线性插值，在实际闭合时段积分可逆热，区间平均后输入热网。
history 中 normal_work_J 含热膨胀，external_normal_work_J 仅计外加压紧。
总账 work_J 仅计外功，deposited_J 仅计摩擦转热。储能另加 coupling_change_J，
不可将可逆热再计入外热。需独立加密时间。

The synthetic two-pad example combines release, engagement, moving
conductance, convection, radiation and a fixed bath. At the supplied
coarse samples, friction contributes 0.130157 mJ and reversible heating
0.655823 mJ. 合成双点例包含开离、接触、移动热导、对流、辐射与恒温端。
以上为粗步长计算，未做实测或时间收敛认定。

## Offset paired contact · 错位双体接触

```sh
python benchmarks/offset_contact.py | os-physics - --fields overlap,history/0/resultants/0/transfer
```

For nonmatching patches only, give the expected positive common area
`overlap_m2` to accept partial coverage (relative tolerance 1e−9). Check
both uncovered areas and per-face fractions. Only the intersection carries
contact and interface heat, even for background conductance. For each such
patch, `transfer.a` and `transfer.b` give contact loads in the respective
`overlap` node order, sums and moments about the frame origin using undeformed
nodes. The two balance vectors add the independently scattered loads or
moments. Plane mismatch within tolerance can leave a small couple.
The synthetic fixed slabs share 60 mm² centered at (10,7,5) mm. At 300 kPa
and 30 K difference the first slab receives −18 N along x, moment
(0,−0.09,0.126) N m and loses 5.4 W. Fixed pairing still requires small slip.

仅非匹配面可用预期交叠面积 overlap_m2 明示允许局部覆盖，相对容差 1e−9。
核对两侧未覆盖面积及逐面覆盖率，交集外无接触或背景传热。transfer 两侧
节点力按 overlap 对应节点顺序排列，力矩相对参考构形坐标原点。分别从节点力
求和核对平衡，平面偏差可能留下微小力偶。合成全固定例交集 60 mm²，形心
(10,7,5) mm，300 kPa、温差 30 K 下首侧 x 向 −18 N，力矩 (0,−0.09,0.126)
N m，向外传热 5.4 W。固定配对仍限小滑移。

### A pad crossing a hole and an edge / 垫片跨孔与伸出板边

After installation, edit the bundled synthetic study in Python.

```python
from os_physics import examples, layer_contact

job = examples.load("analysis/layer_contact")
job["footprints"] = {"pad": dict(origin_m=[.013, .004], size_m=[.03, .032],
                                 shape=[3, 3], holes=[])}
for seat in job["interfaces"]:
    seat.update(overlap_m2=.027*.032-.017*.02,
                gap_film=dict(k_W_mK=.024, depth_m=20e-6))
out = layer_contact.solve(**job)
print(out["result"]["overlap"]["1"]["uncovered_a_m2"])
for row in out["summary"]:
    print(row["conductance_W_K"][1], row["heat_down_W"][1])
```

Override each layer's minimum xy corner in the stack frame, xy lengths,
cell counts and hole rectangles independently. Omitted keys inherit the
stack defaults. Hole coordinates are fractions of **each local layer**.
Supply the expected common area on each partially covered seat. The solver
clips both meshes, checks that area and leaves the exposed remainder free
of interface forces and heat. Side a is the upper solid. Here the 3 mm
overhang and the hole leave only 524 mm² common to each pair.

An optional stagnant film adds k/(depth + max(effective_gap_m, 0))
in W/(m² K) in parallel with background and pressure terms at each
sample. Use a positive residual path length at closure. Account for
preload in the effective clearance. Avoid counting the same gas path
in background. This endpoint approximation assumes fixed pairs, negligible
film storage and no lateral flow. It excludes rail and clip_heat.

按层给堆叠坐标系中最小 xy 角、宽长、网格数和局部孔洞，缺省继承全局值。
孔洞分数相对于各自的层，空列表可取消。局部覆盖须指定预期交叠面积。
上层为 a，下层为 b。合成例中垫片伸出 3 mm，扣除跨孔部分，每面交叠
524 mm²，垫片未覆盖 436 mm²，板未覆盖 676 mm²。裸露处无界面传力传热。
可选静止薄层以导热率除以正的残余厚度与有效开度正部之和，与背景和压力
项并联。有效开度已计预压，背景勿重复计入气隙。上界面滑移、开离、再压下时
热导依次约为 1.263、0.462、1.287 W/K。按步末固定配对，不计薄层储热或
横向流动，不与轨道或前沿裁切换热联用。

### Rebuild moving overlaps / 逐步重建行程覆盖

```python
from os_physics import examples, layer_contact

job = examples.load("analysis/layer_contact")
job.pop("friction_heat_to_faces")
for seat in job["interfaces"]:
    seat.update(mu=0., slope_W_KN=0., background_W_m2K=1000.)
for stage in job["stages"]:
    stage["moves"][0]["translation_m"][0] = 0.
job["travel_m"] = [{"cap": [x, 0.]} for x in (0., .005, .01, 0.)]
out = layer_contact.solve(**job)
for row in out["summary"]:
    print(row["time_s"], row["overlap_m2"], row["conductance_W_K"])
```

Use one map per stage with absolute xy translations from each layer's
footprint. Omitted layers return to zero travel. Fixtures and heaters
follow the layer. Give only additional small displacements in moves.
Leave overlap_m2 unset for automatic rectangle and hole intersection
checks against triangle clipping. Every interface needs positive geometric
overlap. Read seats for mechanically closed areas.

During each interval hold the new geometry fixed and re-equilibrate both
fields. Temperatures follow material nodes. Each stages entry contains a
standalone case and result on its own clock starting at zero. Summary
times use the original clock. No within-step sweep, inertia, friction
history or change in pairing due to elastic distortion.

每步按各层初始位置给绝对 xy 行程，未列出的层回到原位。夹具和加热器
随层移动，moves 只给附加小位移。省略 overlap_m2 时按矩形与孔洞独立
计算交叠，核对三角面裁切值。每个界面须有正几何交叠，实际闭合面积
见 seats。合成例上界面覆盖 1200→900→600→1200 mm²，恒定面热导下
总热导为 1.2→0.9→0.6→1.2 W/K。段内保持新几何，温度随材料节点
传递，每段 stages 可从局部零时刻复算，summary 使用全局时间。
限无摩擦，未计段内扫动、惯性及弹性形变引起的重新配对。

### Coolant through the stack / 开孔板串联流道

```python
from os_physics import examples, layer_contact

job = examples.load("analysis/layer_contact")
job["thermal"]["coolant_streams"] = [dict(
    capacity_rate_W_K=.2, inlet_K=295., segments=[
        dict(face=[name, 0, "all"], h_W_m2K=1000.)
        for name in ("cap", "pad", "base")])]
for row in layer_contact.solve(**job)["summary"]:
    stream, = row["coolant_streams"]
    print(stream["outlet_K"], stream["heat_out_W"])
```

Address a hole by layer, zero-based local hole index and outward solid normal
(x+, x-, y+, y- or all four). The same names work for fixtures, moves, heaters
and forces. In surface_contact replace each face key with faces containing
outward exterior triangles. Use each coolant triangle once across all streams.
Specify flow order explicitly and check the plumbing independently.

Each well-mixed segment passes its outlet to the next. With constant heat
capacity rate C and no fluid storage, C (Tout − Tin) = h A (Twall − Tout)
is positive for heat removed from the solid. The solver integrates the
linear wall field on reference facets and eliminates fluid temperatures
within each steady or transient solve. Each outlet depends on all upstream
walls, which can increase matrix storage. No hydraulic losses or leakage model.

每段指定层名、局部孔序号（从零开始）和从实体指向孔内的法向，all 取四壁。
夹持、位移、加热和力可共用这些面名。直接用 surface_contact 时改用 faces
列出朝外三角面，流道之间不共用面片。流向按段顺序，连通性由用户核对。
各段充分混合，热容流率和入口温度恒定，忽略流体储热、压降及泄漏。
稳态和瞬态均在参考面上积分，与固体联立求解。正值表示固体散热。
合成算例首秒出口 299.192 K，带走 0.83834 W。上游壁温影响所有下游段，
长流道可能增加矩阵存储量。

## Shear and local cooling / 剪切与局部冷却

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_solid --emit --n 4 | python -m os_physics - --fields history/4/resultants
for n in 2 4 8; do python -m benchmarks.shoe_solid --n "$n"; done
python -m benchmarks.shoe_solid --divisions 3 --n 4
```

For rigid patches set integer `interior_level` ≥ 0 for three interior
degree-two points on each of 4^level subtriangles. Samples carry separate
anchors. Shape functions interpolate motion and temperature, their
transpose distributes force and heat. Use sample_m for coordinates.
Omitting the level preserves vertex sampling. Principal expansion uses
the solid conventions with constant coefficients.

The synthetic 20 × 10 × 10 mm shoe starts uniformly at 306 K with axial
expansion only. Clamp the rear instead of prescribing y on the contact.
After 1.25 ms cooling against a 290 K bath, move 1 µm along y, withdraw,
translate while open, re-engage and reverse. Each leg lasts 1.25 ms.
Compare μ=.2 with μ=0, returning all endpoint friction work to the solid.
At 2.5 ms on 27 nodes, level 1 with four steps per leg, pressure differences
span −300 to +323 kPa and maximum absolute nodal temperature change between
runs is 12.95 mK. With 64 nodes it reaches 29.88 mK. Point extrema depend
on sample positions. Cumulative work on 27 nodes at 2/4/8 steps is
18.17/19.83/20.67 µJ. Endpoint updates miss within-step events and can
discard spring energy on release. These numbers exclude reversible
thermoelastic heat and do not establish converged dissipation.

刚性支承可设非负整数 interior_level，每面均分为 4 的该次方个小三角形，
每片用三个二次精度内点。各点独立保存锚点，按形函数插值位移与温度，
用转置分配力与热，坐标见 sample_m。省略时沿用顶点积分。主轴热膨胀
沿用实体坐标约定，仅支持常系数。

合成试块初温 306 K，仅轴向膨胀。改为背面夹紧，放开接触端 y 约束。
290 K 浴冷却后依次沿 y 走 1 µm、撤离、开离平移、再闭合、反向，
各段 1.25 ms。比较摩擦系数 0.2 与零，端点滑移功全部返热。
27 节点、一级面细分、每段四步，2.5 ms 法压差范围约 −300 至 +323 kPa，
节点温差绝对值最大 12.95 mK，64 节点达 29.88 mK。极值依赖采样坐标。
27 节点每段 2/4/8 步累计滑移功约 18.17/19.83/20.67 µJ。端点法可能
漏掉步内事件，开离可能丢失弹性储能。未计可逆热，耗散未收敛。

## Tangential basis changes / 切向基变换

Run `python -m benchmarks.shoe_basis`. The standalone Python function
`os_physics.contact_history.remap` accepts counterclockwise triangles
in one material plane (m), two local orthonormal right-handed row axes
per cell, and identifiers for the material pairs and their unchanged
law. Give piecewise constant local shear (Pa), accumulated slip length
(m), dissipation per area (J/m²) and a common isotropic stiffness (Pa/m).
For every retained intersection, map shear to the common frame with
the transpose of the old axes and then to the new components with the
new axes. Inspect both coverage reports before continuing. Unmatched
pairs are excluded and flagged. Caller-supplied identity is essential.
No transport across changing normals, automatic restart of point samples
or constitutive update on opening is implied.

In the synthetic square, opposite forces cancel while 12.5 µJ remains
stored. After a diagonal swap and oblique increment, radial returns
agree to 1e−9 Pa. Replacing one partner leaves 50 mm² unresolved.

在同一材料平面内，以米为单位逆时针给出三角形。每片输入两行右手正交
单位基、代表材料配对及不变本构的标识、分片常量局部剪应力（Pa）、
累计滑移长度（m）、单位面积耗散（J/m²），共用各向同性刚度（Pa/m）。
旧基转置把分量转回公共平面，新基给出交片上的新分量。配对身份由调用者
提供。换对区域排除并标记，接续前核对双侧覆盖。未处理变法向输运、点值
历史自动重启或开离本构。合成方块合力相消仍储能 12.5 µJ。换对角线后
施加斜向增量，径向返回与直接计算相差小于 1e−9 Pa。换一侧配对则有
50 mm² 未决。

## Restart a sliding solid / 滑移实体重启

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_checkpoint --divisions 2 --n 4
```

For a single planar rigid patch with interior quadrature, pass
`checkpoint={"pair":"shoe-pad","axes":[[0,1,0],[0,0,-1]]}` to
surface_contact.solve. Choose orthonormal row axes whose cross product
is the inward normal. To continue, set checkpoint.previous to the returned
checkpoint and give the next absolute positions. Use the saved temperature_K
as transient initial_K and restart times_s at zero. Each local anchor
is transformed through the old and new bases, including relaxed anchors
while open. Displacement seeds Newton and cumulative slip work carries over.
Only endpoint steps without rail or pair audit are supported. Keep the same
solid, properties and material partners. The caller identifies the pair.
Exact node and sample coordinates, weights, frame and mechanical contact
parameters are checked. Mismatches stop the restart. Sample reordering
is supported, interpolation to a new mesh is outside this operation.

The synthetic 27-node run above changes basis and reverses face ordering
at segment boundaries. After sliding, open travel and recontact, maximum
sample pressure and shear differences from the uninterrupted run are below
1e−7 Pa. This checks continuation of the discrete solution only.

单个平面刚性支承采用内点积分，在 checkpoint 中指定材料配对标识 pair
和两行正交单位切向基 axes，叉积朝内。将返回的 checkpoint 放入下次
checkpoint.previous，给后续绝对位置。瞬态用所存 temperature_K 作为
initial_K，时间从零重新计。锚点经旧基和新基变换，包含开离时松弛的
锚点。位移作为牛顿初值，滑移功接续累计。仅支持无轨道和配对审计的
端点法。调用者须保持实体、物性和材料配对一致。核对节点、测点坐标、
权重、坐标系和接触力学参数，不一致则拒绝重启。允许面序变化，未做
换网格插值。上述合成 27 节点例在滑动、开离平移、再接触后分别换基
重启并重排面序，与连续求解的法压和剪应力差均小于 1e−7 Pa，仅核对
离散解接续。

## Heat during separation / 开离段返热

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_release --steps 1 2 4 8 16
```

Use `slip_rule="release"` for fixed material pairs without rail or restart.
Only a positive pressure followed by zero changes the endpoint rule.
Interpolate effective gap and relative tangent linearly, stopping at zero
gap. With u going from 0 to 1 over this closed part, the Coulomb cap
is C(1−u) and the elastic trial is s + ub, b = −kt Δtangent. The first
outward intersection gives slip onset. For the returning shear direction
n, c = n·b/|b| satisfies dc/dx = (|b|/C)(1−c²), x = −log(1−u).
Integrate (C + |b|c)/kt for slip and weight it by C(1−u) for loss per
area. Only loss enters the step-averaged friction source. The final
anchor follows free travel. Endpoints can miss intermediate events.
Keep the same partners, inspect pair_limit_m and refine the actual steps.

For synthetic 27-node withdrawal at four steps per leg the last closed
samples together store 0.182 µJ. The opening portions dissipate 0.288 µJ
because relative tangential motion also does work. Withdrawal loss including
still-closed steps at 2, 4 and 8 steps is 2.708, 1.933 and 2.471 µJ.
The assumed 2 µm pair limit is illustrative. Time accuracy remains unresolved.

固定材料配对可用 `slip_rule="release"`，不含轨道或重启。仅对法压从正到零
的步修改端点法。有效间隙和相对切向位移按直线变化，积分至零间隙。
闭合段归一时间 u 从零到一，摩擦上限 C(1−u)，弹性试算剪应力 s + ub，
b 为切向位移增量乘以负切向刚度。取首次向外穿越作为起滑点。返回剪应力
方向与 b 的夹角余弦 c 按上式演化。积分 (C + |b|c)/kt 得滑移长度，
再按摩擦上限加权得单位面积耗散。仅耗散按整步均摊返热，开离后自由
运动重置锚点。端点可能漏掉中间事件，须确认配对、检查 pair_limit_m 并细化。

合成 27 节点每段四步，各点末次闭合储能合计 0.182 µJ，开离步耗散
0.288 µJ，相对切向运动也做功。每段 2、4、8 步含仍闭合步的撤离总耗散
为 2.708、1.933、2.471 µJ。配对限值 2 µm 仅作示例，时间精度未决。

## Withdrawal time error / 撤离时间误差

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_withdraw --steps 2 4 8 16 32 --substeps 1 8 64 256
```

Hold the first stroke at four steps and independently refine withdrawal from
2.5 to 3.75 ms. On the resulting fixed-pair paths interpolate effective gap
and relative tangent. Repeat radial returns on these substeps without feeding
forces or heat back. Reject replay if the pair audit has failed. With shear s,
relative tangent d and area A, right-end input −A s₁·Δd equals stored energy
change plus endpoint slip loss plus A |Δs|²/(2 kt). The last term is a
discrete work defect, excluded from the heat. The identity checks arithmetic
and does not bound physical error.

At 8, 16 and 32 withdrawal steps the coupled release model gives 2.471,
3.011 and 3.283 µJ. With 256 substeps per interval the corresponding replay
gives 3.547, 3.550 and 3.552 µJ. At 32 steps one radial return per interval
gives 3.278 µJ. The opening-only change is small here relative to the
remaining time sensitivity. These are synthetic comparisons on one mesh.

先行程固定四步，仅加密 2.5 至 3.75 ms 的撤离段。保留相同配对，按已求
路径线性插值有效间隙和切向相对位移，逐子步径向返回，不回传力或热。
配对超限拒绝回放。面积 A、剪应力 s、切向相对位移 d 下，右端输入功
−A s₁·Δd 等于储能变化、端点滑移功及 A |Δs|²/(2 kt) 三项之和。末项
是离散功偏差，不返热。恒等式只核算算术，无法限定物理误差。

撤离分 8、16、32 步，开离修正耦合解为 2.471、3.011、3.283 µJ，各段
256 子步回放得 3.547、3.550、3.552 µJ。32 步各段单次径向返回为
3.278 µJ。此例中仅修正开离的变化较小，仍有显著时间敏感性。
以上均为单一网格上的合成对照。

## Coupled slip substeps / 耦合滑移子步

```sh
export OPENBLAS_NUM_THREADS=1
for m in 1 4 16; do
  python -m benchmarks.shoe_withdraw --steps 4 8 --returns "$m" --substeps 1 4 16 128
done
```

For endpoint integration set `slip_substeps` to a positive integer (default
1). Above one, start from the second state and interpolate relative motion
from the previous converged state to each Newton trial. Repeat the radial
return, differentiating every anchor update for the endpoint tangent.
The final shear enters equilibrium and total substep slip work supplies
the step-averaged heat. State is the last substep state. Keep material pairs
fixed, without rail or restart. Bulk equilibrium, conductance and temperature
remain at the outer step scale. Refine both resolutions.

Here --returns applies throughout, including the four steps before withdrawal.
The first stored energy changes slightly between counts. At eight withdrawal
steps the synthetic loss rises from 2.468 to 3.278 to 3.481 µJ. Replaying
the last path with 128 returns gives 3.543 µJ, while four outer steps with
16 coupled returns give 3.235 µJ. Agreement of equal-count replay checks
the discrete update only.

端点法可选正整数 slip_substeps，默认 1。大于 1 时从第二个状态起，
将前一收敛点至本次牛顿试值的相对运动线性细分。各子步径向返回，
对锚点更新逐次求导构造端点切线。末次剪应力参与平衡，累计滑移功
整步平均返热，状态取末子步。仅固定配对，无轨道或重启。实体平衡、
热导与温度仍用外步，须分别细化。

此例 --returns 也作用于撤离前四步，初始储能略有变化。合成撤离八步
耗散从 2.468 增至 3.278、3.481 µJ。末条路径以 128 子步回放得
3.543 µJ，而四外步、16 耦合子步为 3.235 µJ。同子步数回放一致
仅核对离散更新。

### Continuous time on the rail cube · 导轨立方体的连续时间对照

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.rail_exchange --reference --steps 8 16 32
```

Independently assemble the six unit-axis paths from vertex 0 to 7 of
this 10 mm cube. Each edge difference contributes 0.1/6 W/K along its
path, each tetrahedron contributes 1/24 J/K per incident vertex. Integrate
the seven free temperatures, bath and fixed-node outflows and friction
work. Split at 1, 1.5 and 2.5 s. Slip speeds during release and re-entry
are 10.006 and 7.994 mm/s from the shrinking and growing shear radii.
DOP853 and Radau give 0.3068574102 J bath exchange and 299.50468342 K
minimum final temperature. At 32 steps per stroke the endpoint and affine
exchange errors are −0.376 and +0.131 mJ. Both still use implicit Euler
for the bulk. The spatial discretization is shared.

独立按 10 mm 立方体从 0 到 7 号顶点的六条坐标轴路径装配，每条路径各边
贡献 0.1/6 W/K，每个四面体向各关联顶点贡献 1/24 J/K。对七个自由温度、
热浴与固定节点流出和摩擦功积分，在 1、1.5、2.5 s 分段。按剪切弹性半径
变化求得开离、重入滑速 10.006、7.994 mm/s。两种积分器均得热浴交换
0.3068574102 J，最终最低温度 299.50468342 K。每段 32 步时端点、仿射法
交换误差分别为 −0.376、+0.131 mJ。实体均用后向欧拉，空间离散仍相同。

### Unload before changing partners · 换对之前显式卸载

```sh
python -m unittest discover -s tests -p test_remap_unload.py
```

`os_physics.contact_history.unload(state, kt_Pa_m, cap_Pa, relative_change_m)`
advances all supplied old cells to separation. Give one initial friction
limit (Pa) and relative tangential displacement **up to separation** per
cell in its old two-axis frame. Assume affine displacement and a linear
limit ramp to zero. Elastic trial shear changes by −kt times displacement.
Feed the returned state into `remap` only if this unloading path applies.
A changed identity alone supplies no release law.

`remap` now partitions old history into retained, changed_pair and outside.
Only retained intersections enter the returned state. Inspect per-source
areas and signed area_residual_m2 for roundoff. Excluded work is historical,
never a fresh heat source. Changed partners remain unresolved. For a
10 mm square held at fixed tangential displacement during unloading,
12.5 µJ stored adds to 25 µJ prior loss. A half-square target with one
changed partner retains 3.125 µJ, rejects 15.625 µJ and leaves 18.75 µJ
outside. Repeating an oblique unload before and after a fully covered
diagonal swap checks frame consistency.

显式卸载输入旧材料单元的初始摩擦上限和当地双轴下**截至分离**的相对切向
位移。假设位移仿射、上限线性降至零，弹性试剪应力增量为 −kt 乘位移。
全部输入单元均卸至分离，仅在该路径成立时把结果传给 remap。换对本身
不提供卸载规律。原有历史分为保留、换对、范围外，只有保留交片进入新状态。
检查各来源面积及有符号面积残差。排除的历史耗散不可再返热，换对仍未决。
10 mm 方块固定切向位移卸载，原耗散 25 µJ 加释放 12.5 µJ。半方块接收且
部分换对时依次为 3.125、15.625、18.75 µJ。另以全覆盖换对角线前后
分别斜向卸载检查坐标一致性。

### Bending and spin in a material chart · 材料坐标中的弯折和自转

```sh
python -m unittest discover -s tests -p test_contact_transport.py
```

`os_physics.contact_history.transport(old_m, new_m, old_xyz_m, new_xyz_m,
old_axes, new_axes, old_pairs, new_pairs, state, kt_Pa_m)` uses the same
planar metric chart, local two-axis rows and state as `remap`. Supply the
three corresponding bench vertices per triangle at each end (m). For
each facet solve ΔUV B = ΔXYZ and require BBᵀ = I. A local traction row
maps through its chart axes and B. Material directions specify spin even
when the normal is unchanged or reversed. This is prescribed co-rotation
without slip, unloading, stretch or inferred partner changes. Callers
must supply physically compatible embeddings and pair identities.
Both meshes are checked for continuity at material vertices lying on
another facet's edge, including hanging nodes. For affine maps agreement
at both ends implies agreement along their shared segment. The keyword
`seam_tolerance_m` (default 1e−12 m) sets both the chart proximity for
this test and the maximum permitted xyz gap. Choose it below distinct
material separations. Inspect `seams` for counts and maximum gaps. This
does not check paths between snapshots. Run
`python -m unittest discover -s tests -p test_contact_seams.py` for a
fold with no matching endpoints and a rejected 1 µm tear.

The returned `triangles_xyz_m`, `axes_xyz` and `shear_xyz_Pa` follow
the retained intersections. Original planar totals stay in chart coordinates.
The two retained xyz resultants can differ under bending. Inspect `excluded`
for each unmatched old state and its changed/outside area weights. Its
source geometry is provenance only. Never add the whole parent area again.
Synthetic checks include a diagonal swap, a right-angle fold and return,
an in-plane spin and a normal reversal. A 1% stretch is rejected.

沿用 remap 的等距平面材料坐标、局部二维基和历史，另给两端逐片对应的三个
实验台顶点（m）。解上式并检查逐片等距，局部牵引经材料基再乘 B 变到三维。
材料方向决定自转，法向不变或反向也可用。仅按给定运动共转，不推断滑移、
卸载、拉伸或新配对。调用方须保证嵌入相容和材料身份，不检验快照间的路径。
新旧材料网格均检查顶点与其他片边的连续性，包括悬挂节点。仿射映射在共享段
两端一致即可保证段内一致。seam_tolerance_m 默认 1e−12 m，兼作材料坐标
邻近判据及三维间隙上限，应小于不同材料点的实际分隔。seams 返回检查次数与
最大间隙。上例测试无共同端点的折叠，拒绝 1 µm 撕裂。
输出交片的实验台顶点、基和剪应力。原平面合量仍在材料坐标，弯折前后保留区
的三维合力可以不同。excluded 保存未匹配旧状态和换对、范围外面积，来源三角形
只供追溯，不能再累加完整母片。合成核对包括换对角线、直角折叠还原、面内自转
和法向反向，拉伸 1% 被拒绝。

### Active front heat feedback / 活动前沿换热反馈

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_front_heat --levels 0 1 2 --returns 4
```

Set `clip_heat=True` in surface_contact with thermal data and no rail.
On every coupling iteration reconstruct signed P1 pressure from each
triple of samples and clip its positive part. Integrate the pressure
times two shape functions on each clipped triangle, keeping background
exchange over the entire face. For clipped vertex pressures p, the local
integral divided by area is (1+δij)(Σp+pᵢ+pⱼ)/60. Transform back into
sample coordinates and assemble through the temperature jump. See
`exchange_blocks_W_K` (one 3×3 matrix per triple), `conductance_W_K`
(row sums) and `heat_out_W` (matrix times jump). In interior coordinates
these entries can have either sign. Use `exchange_nodal_W` for the assembled
outward loads on both sides. Mechanics and friction heat still use their
material samples. This changes spatial integration only.

Synthetic hot shoe at −50 µrad z rotation, four steps per leg and four
coupled returns. At level zero, after one withdrawal step, sampled and
clipped exchange give 0.07525 and 0.06723 W/K. From the start of
withdrawal the peak absolute nodal temperature changes at levels 0/1/2
are 753/120/11 µK and peak pressure changes at samples are 96/21/1.3 Pa.
Clipped withdrawal losses are 0.595/0.607/0.603 µJ. Bulk mesh, material
pair validity beyond the assumed 2 µm limit and time accuracy remain open.

在 surface_contact 的非轨道热模型中设置 clip_heat=True。每轮耦合从每组三点
恢复一次有符号压力，在正压分片上按上式积分压力与两个形函数之积。背景换热
覆盖整面。变换回样本坐标后用温度跳量装配。依次输出每组三点的 3×3 热导块、
行和与矩阵乘温差的结果。内部采样坐标下分量可正可负，使用 exchange_nodal_W
检查两侧组装后的节点流出功率。力学和摩擦返热仍取材料样点，仅改变空间换热积分。

合成热靴绕 z 轴转 −50 µrad，各段四步，每步四次耦合返回。零级撤离第一步后，
采样和裁切法热导为 0.07525 与 0.06723 W/K。撤离起点至结束，0/1/2 级最大
节点温差为 753/120/11 µK，样点最大压差为 96/21/1.3 Pa。裁切撤离耗散为
0.595/0.607/0.603 µJ。实体网格和时间精度未决，2 µm 配对限值为示例。

### Multiple material points at one location / 同一位置的多处材料

`transport` reports `self_intersections.old` and `.new`. For each pair of
overlapping closed xyz boxes, intersect each edge with the opposite triangle
in both directions. At the vertices of the intersection, check the distance
between the two material preimages. Its square is convex, so checking these
vertices includes the maximum. A distance above `seam_tolerance_m` flags
`unresolved` and records a witness with face indices, location and distance.
Even isolated touches count. Keep the resulting transport for diagnostics
only until self-contact has been resolved. A changed pair remains flagged.

The intersection test uses rational arithmetic on the supplied binary
coordinates after float conversion. It can be expensive for dense folds.
It does not allow for coordinate uncertainty or physical thickness.
See `python -m unittest discover -s tests -p test_embedding_intersections.py`
for folds, one-point contacts, one-ulp offsets and a nearly coplanar crossing.

transport 分别记录新旧快照的自交。对包围盒相交的三角形双向求各边与对方
的交点，检查交集顶点的两处材料坐标距离。距离平方为凸函数，最大值可在顶点
取得。超出 seam_tolerance_m 即标记未决，记录两片编号、位置和距离。单点触碰
也计入，换对标志保留。解决自接触前这些历史仅供诊断。对转为浮点后的二进制
坐标按有理数求交，密集折叠成本可能较高。未考虑坐标不确定度和实体厚度。
测试覆盖折叠、触点、一个浮点间距偏移和近共面穿越。

### Selective partner replacement / 选择性换对

```sh
python -m unittest discover -s tests -p test_contact_replacement.py
```

Call `contact_history.replace_after_release` with the first eight arguments
of `remap`, then `cap_Pa` and `relative_change_m` as for `unload`.
Use only on the same planar footprint when unchanged intersections hold
fixed and all changed intersections follow their old cell's prescribed
unloading path to separation. Each replacement starts relaxed without
history. The caller specifies identities and must establish these conditions.
Inspect `partition` for the original remap including its rejected pieces.
The outer coverage counts these pieces geometrically. If incomplete beyond
the relative tolerance there is no restart. Otherwise `restart` holds the
new planar cells and state. Keep `archive` separately. Only `release_J` is
fresh loss, computed before combining with any prior work.

For the synthetic 10 mm square at 0.5 MPa shear, replacing half its area
at fixed displacement releases 6.25 µJ. The other half retains 6.25 µJ
elastic and 12.5 µJ historical loss. Replacing both halves with ±0.5 µm
motion along initial shear gives 0 or 25 µJ release respectively.

沿用 remap 前八个参数，加 unload 的逐旧片摩擦上限及相对位移。仅适用平面
范围相同、匹配交片保持不动、换对交片按原片给定路径卸载到分离、新配对
无应力无历史的情况。调用者指定身份并核实假设。partition 保留原换对拒绝
记录，外层覆盖计入这些交片。超出相对容差的缺失不生成 restart。新片与
状态见 restart，旧历史另存 archive。只有 release_J 是新增耗散，独立计算
以免被大额历史累计吞没。合成 10 mm 方块、0.5 MPa 剪应力，位移不变时
半面换对释放 6.25 µJ，另一半保留同量储能和 12.5 µJ 历史耗散。整面换对
沿初剪应力方向移动 ±0.5 µm 时释放量分别为 0、25 µJ。

#### Spatially varying release / 空间变化卸载

`relative_change_m` also accepts (old triangles, 3, 2) in old vertex
order and local axes. Interpolate the prescribed motion on changed
intersections only. Keep the initial cap constant per old cell. Use
`release_level` (default zero) for three degree-two points on each
of 4^level subtriangles per intersection. Constant paths need only
the centroid. Each archive entry reports mean `release_slip_m` and
`source_nodal_J`, `target_nodal_J` in the respective parent vertex orders.
These are two P1 projections of the **same** loss. Never add them.
Heat partition between physical bodies still needs a model.

Run `python -m unittest discover -s tests -p test_release_loads.py`.
On a 10 mm right triangle with initial 0.5 MPa shear, kt = 10¹² Pa/m
and motion (x/10 mm) µm along shear, only the region beyond 5 mm
reverses. Integrating the two regimes separately gives 2.70494155 µJ.
Levels 0/1/3 give 2.87698413/2.70432692/2.70493865 µJ. Refinement
does not certify other reversal geometries.

相对位移可按旧片三顶点各给两个旧局部分量，仅在换对区插值。初始摩擦上限
每旧片恒定。release_level 默认零，每交片分成 4 的指定次方个子片，各用
二次精度三点积分，恒定路径只需重心。逐交片存平均滑移和按原、新母片顶点
顺序的两套节点耗散，表示同一份能量，禁止相加。实体间热分配仍需建模。
10 mm 直角等腰三角形初剪应力 0.5 MPa，切向刚度 10¹² Pa/m，沿剪应力
移动 (x/10 mm) µm，仅 x 超过 5 mm 时反向。分段积分为 2.70494155 µJ，
0/1/3 级分别为 2.87698413/2.70432692/2.70493865 µJ。未认证其他反向分布。

#### Rapid turning in release / 快速转向开离

For r = |b|/C ≥ 2, directly integrating the slip rate in logarithmic
time can skip the initial rotation over a width of order 1/r. Integrate
the saturated rate analytically and subtract the deficit in t = r x.
For transverse motion from the cap the dimensionless correction is
∫₀¹ y^(q/(2r))/(1+y) dy with q = 1 for slip and q = 2 for loss.
At r = 10⁴ both corrections previously rounded to zero in a direct
adaptive integral. The scaled calculation gives 0.69310606 and
0.69306494 respectively. Compare with the independent digamma sum in
`python -m unittest discover -s tests -p test_rapid_release.py`.
The prescribed motion still needs a valid contact pair.

当 r = |b|/C ≥ 2 时，对数时间内直接积分可能漏掉宽度约 1/r 的初始转向。
先解析积分饱和速率，再用 t = r x 积分差额。从上限开始垂直转向时，
滑移与耗散的无量纲修正分别取上式 q = 1、2。r = 10⁴ 时原直接自适应积分
给出两个零，缩放后分别为 0.69310606 和 0.69306494。上述测试另用双伽马
函数求和对照。给定运动仍需满足配对假设。

#### Nearly reversed opening / 近反向开离

With initial shear (1,0) Pa, cap 1 Pa, kt = 1 Pa/m and trial change
(−1,δ) Pa, a cosine rounded to −1 can discard an entire late turn.
Near reversal use the norm ratio of the sum and difference of unit
directions to locate the turn. Compute 1−r via the difference of
squared lengths on the binary inputs. For δ = 10⁻⁸, slip and loss
are 1.57079632×10⁻⁸ m and 9.30691396×10⁻¹⁶ J/m². At δ = 0 both
vanish. These scaled component checks exclude errors in identifying
slip onset. Compare with 55-digit direct integration via
`python -m unittest discover -s tests -p test_near_reversal.py`.

初剪应力 (1,0) Pa、上限 1 Pa、kt = 1 Pa/m、试增量 (−1,δ) Pa 时，
余弦舍入到 −1 可漏掉整个末期转向。近反向时按两单位方向和、差的模之比
定位转向，对二进制输入用平方差计算 1−r。δ = 10⁻⁸ 时滑移与耗散分别为
1.57079632×10⁻⁸ m 和 9.30691396×10⁻¹⁶ J/m²，δ = 0 时两者为零。
上述无量纲比例算例以 55 位直接积分核对，未涵盖起滑判断误差。

#### Grazing slip onset / 近切起滑

Take the preceding unit scales with initial shear (1−a,d), a = 2⁻⁵³
and trial change (−1,0). At remaining time g the free shear (g−a,d)
reaches radius g when g = (a²+d²)/(2a). For d = 1.4×10⁻⁸ the initial
squared norm rounds to 1 although g ≈ 0.882706. Direct subtraction
overstates the tiny release loss by about 0.67%. Near the rim the solver
recomputes the squared radial margin on the binary inputs. For k = a/d
the analytic slip and loss are 2gk atan(1/k) and (gk)² log(1+1/k²).
Run `python -m unittest discover -s tests -p test_release_onset.py`.
Input precision and the affine path remain assumptions.

沿用前节单位尺度，初剪 (1−a,d)，a = 2⁻⁵³，试增量 (−1,0)。剩余时间 g 时，
弹性试剪 (g−a,d) 与半径 g 相交，得上式。d = 1.4×10⁻⁸ 时初剪模平方
舍入成 1，但起滑处 g 约为 0.882706，直接相减使极小耗散偏高约 0.67%。
现在圆周附近按二进制输入重算平方余量。上例用解析滑移和耗散对照，未覆盖
输入自身精度或路径偏离仿射假设的误差。

### Normal force on the moving front / 活动前沿法向力

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_front_heat --levels 0 1 --returns 4
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_front_heat --levels 0 1 --returns 4 --clip-normal
```

For fixed pairs without chord or rail, `clip_normal=True` integrates
positive P1 pressure in each Newton evaluation. On the closed subtriangles
assemble the mass matrix M in sample coordinates. For signed sample pressure
p the load weights are M p. The moving boundary term vanishes at zero
pressure, so the derivative with respect to p is M. A corner can carry
load even when all three interior samples are open. In this mode
`normal_weights_N` are signed coefficients for force transfer and
`normal_elastic_J` is the integrated penalty energy. Use `pressure_Pa` for
pointwise pressure. Tangential force, slip and friction heating remain sampled. Check their sensitivity separately, especially for corners
and small closed regions. Combine with `clip_heat=True` for pressure-dependent
thermal exchange.

In the preceding synthetic example with clipped heat and level zero,
the maximum withdrawal normal force discrepancy against polygon integration
falls from 0.801 N to below 10⁻¹² N. Loss changes from 0.5951 to 0.5814 µJ.
With both clipping options, level one gives 0.6069 µJ. The normal force
identity leaves the slip and bulk errors open.

固定配对且不用 chord 或轨道时，clip_normal=True 在每次牛顿试算中对正压区
分片积分。闭合区在采样坐标下的质量矩阵为 M，有符号样点压力 p 对应载荷
系数 M p，边界压力为零，故对 p 导数为 M。三个内点全开时角区仍可能受压。
normal_weights_N 是传力用有符号系数，normal_elastic_J 为法向罚弹簧积分
储能，局部压力见 pressure_Pa。切向力、滑移和摩擦热仍按样点，
窄小闭合区尤其要另查敏感性。可叠加 clip_heat=True 计算压力相关换热。

上例采用裁切换热和零级积分，撤离阶段相对多边形积分的最大法向力差
从 0.801 N 降到 10⁻¹² N 以下。耗散由 0.5951 变成 0.5814 µJ。两种裁切
同时启用时一级积分给出 0.6069 µJ。法向力一致仍不能确定滑移和实体误差。

#### Front coverage and pairing / 前沿覆盖与配对

With `clip_normal=True`, check per patch `shear_cap_N` (integral of μp)
and `sampled_shear_cap_N` (same quantity by sample weights).
`unsampled_closed_m2`, `unsampled_compression_N` and
`unsampled_shear_cap_N` count only triangles with all three sample pressures
zero. Partly sampled triangles can still misrepresent shear. With
`pair_limit_m`, `pair_audit.exceeded` now also includes reconstructed
triangle vertices. The norm of the P1 tangential displacement attains
its maximum at a vertex. Inspect `corner_max_offset_m` and
`pair_corner_first_exceeded` (one triple per trace triangle).
`sample_exceeded`, area and work flags still describe samples only.
This is a floating point check of discrete states, without a roundoff
margin or inter-step search.

Run `python -m unittest discover -s tests -p test_front_pair_audit.py`.
In a synthetic 1 mm closed strip all six coarse samples are open.
The 2.5 N compression supports a 0.5 N shear cap. The peak offset at
samples is 2.911 µm but a corner reaches 3.162 µm, exceeding the
illustrative 3.05 µm limit. Level two detects the excursion but its
sampled cap is 0.556 N and even the resultant shear exceeds 0.5 N.
Treat these loads as unresolved. No friction force is rescaled.

启用法向裁切后，逐区对照 μp 积分与样点加权总摩擦上限。unsampled 三项
仅计三点全开的三角形所漏闭合面积、压力合量和摩擦上限。部分采到仍可能失真。
启用配对限值时，超限标志也检查各迹三角形的重建角点，因为一次切向位移的模
在顶点取得最大值。记录当前角点最大值及逐角点首次超限步号。样点标志、面积
及功仍按样点。仅浮点离散状态检查，无舍入余量或步内搜索。

合成 1 mm 闭合条带，粗网格六点全开，压力合量 2.5 N，摩擦上限 0.5 N。
样点最大偏移 2.911 µm，角点 3.162 µm 超出示例 3.05 µm 限值。二级细分
检出偏移，样点上限却达 0.556 N，切向合力也超过 0.5 N，载荷仍未决，
未缩放摩擦力。

#### Independent endpoint return / 独立端点返回

```sh
python -m benchmarks.shoe_shear_strip
```

Call `os_physics.contact_front.integrate(nodes_m, faces, signed_Pa,
trial_Pa, mu, kt_Pa_m, level=0)` on counterclockwise triangles in a
common 2D tangent plane. Give signed pressure and two trial shear
components per vertex. Clip at zero pressure, then refine each closed
triangle into 4^level pieces with three interior points per piece.
The endpoint slip length is excess trial norm over the Coulomb cap
divided by kt. Project the resulting force and endpoint loss to P1
nodes. The slip boundary inside contact still needs refinement.
Supply actual trial fields. This does not reconstruct history, update
equilibrium or integrate loss along the unloading path.

In the 1 mm strip, normalized coordinates y,z run from zero to one
across the full square. Trial shear is (−2−z,y) MPa, cap in the strip
is 0.1(1−10y) MPa. Integrating direction in z analytically then y by
adaptive quadrature gives (−0.49993059,0.00675602) N. Levels zero and
three differ from this reference by 4.89 µN and 1.19 nN respectively.
The prescribed pair excursion still exceeds its assumed limit.

在同一二维切平面给逆时针三角形、逐点有符号压力与两分量试剪应力。
先按零压裁切，各闭合交片四分 level 次，逐子片用三个内点。试剪模超出
摩擦上限的部分除以 kt 得端点滑移长度。力与端点耗散投影回一次节点。
内部滑移边界仍需加密。须输入实际试剪场，不从样点补造历史，不更新平衡
或沿卸载路径积分。1 mm 条带按整面边长归一化 y、z，试剪为 (−2−z,y) MPa，
区内上限 0.1(1−10y) MPa。先沿 z 解析积分方向，再沿 y 自适应求积，
得 (−0.49993059,0.00675602) N。零级和三级误差分别为 4.89 µN、1.19 nN。
给定配对偏移仍超示例限值。

#### Interior stick islands / 内部粘着岛

Pass `directions=n` (integer ≥3) to `contact_front.integrate` for a
separate geometric check of sliding area. Intersect the closed triangle
with n half planes e·trial ≤ μp, for uniformly spaced unit directions e.
This outer stick polygon contains the Coulomb disk constraint. Multiplying
the right side by cos(π/n) gives an inner one. A triangle whose three
vertices satisfy the disk condition sticks by convexity. Subtract both
areas from the closed area to obtain `sliding_interval_m2`. These
geometric comparisons apply to the prescribed affine endpoint fields,
without a floating point enclosure. They leave sampled loads unchanged.

In `python -m unittest discover -s tests -p test_contact_stick_area.py`,
a 1 m right triangle has trial shear (x−0.3,y−0.3) in Pa with coordinates
in m and constant cap 0.1 Pa. All three samples slide, yet a disk sticks
inside the triangle. With 64 directions the sliding interval is about
[0.468559,0.468635] m². Exact area is 0.5−0.01π m².

给 directions=n（整数至少 3）时另查滑动面积。沿均匀分布的单位方向 e
求闭合三角形与 n 个半平面 e·试剪 ≤ μp 的交区，得粘着外多边形。右端再乘
cos(π/n) 得内多边形。三个顶点都粘着时由凸性可知整片粘着。闭合面积减去
两面积得滑动区间。只对给定仿射端点场作几何比较，未计浮点包络，不改
样点载荷。上例 1 m 直角三角形中试剪为 (x−0.3,y−0.3) Pa，坐标以 m 计，
上限 0.1 Pa。三点均滑动，内部仍有粘着圆盘。64 方向滑动面积区间约为
[0.468559,0.468635] m²，解析值为 0.5−0.01π m²。

#### Translating triangles / 三角形平移路径

For the same ordered material triangles, set `check_translation=True`
in `transport` to prescribe straight uniform translations per face.
Endpoint displacements must agree exactly across each face after conversion
of the coordinates to binary floats. A swept box search and separating
axes give closed times of contact for relatively moving pairs. Each
`translation_contacts` entry lists face indices and two rational strings
in fractions of the step. Any such touch flags the history as unresolved,
even at a seam. Co-moving faces rely on the snapshot checks. Matched
seam-point differences interpolate linearly, so their lengths cannot
exceed the larger endpoint value. Physical clearance, rotation, remeshing,
changing partner kinematics and collision response remain outside this test.

在相同且同序的材料三角形上给 transport 传入 check_translation=True，
各片作匀速直线平移。坐标转为浮点数后按有理数计算，每片三个顶点位移
须严格一致。扫掠包围盒筛选后用分离轴求相对运动片的接触闭区间。
translation_contacts 逐对记录片号及步内起止比例的有理数字符串。
即使仅在接缝触碰也标未决，同移片仍由快照检查。接缝对应点差向量
线性插值，长度不超过两端最大值。不含厚度间隙、转动、换网格、
配对运动重建或碰撞响应。

`python -m unittest discover -s tests -p test_contact_motion_path.py`
includes a synthetic crossing only at 1/3 of a step with clear endpoints.
合成反例仅在步内三分之一处相交，两端均无交点。

#### Heat deposited before replacement / 换对前两体受热

```python
from os_physics.contact_history import release_heat
# row from replace_after_release, two old triangles sharing one diagonal
heat = release_heat(row, [[0, 1, 2], [0, 2, 3]], [[6, 5, 4], [6, 4, 3]],
                    [1000., 3000.], [3000., 1000.], conversion=.8)
```

Model each old contact as two semi-infinite solids initially at the same
uniform temperature with perfect thermal contact and local 1D conduction.
Temperature continuity equates both half-space heat-flux convolutions
with the same inverse-square-root time kernel divided by each material's
effusivity e = √(k ρ c) in J/(m² K √s). Thus side A receives eA/(eA+eB)
of the heat even for a variable release rate. Supply e per old triangle,
and the fraction of fresh dissipation converted to heat. Use only for
negligible motion relative to the thermal footprint, small diffusion depth
and negligible lateral spreading. No finite contact resistance or feedback.

Both old node tables must match the original chart vertex for vertex,
regardless of outward orientation. This correspondence is caller supplied.
Each side gives sparse `nodes` and `nodal_J` integrated over release.
Keep the unconverted loss separate. The projection residual compares
converted energy with the two assembled loads and excludes model and
quadrature error. No historical loss or new partner receives this pulse.

假定原两体等初温、理想热接触、半无限局部一维导热。两侧表温相同，
热流与时间差负二分之一次幂卷积后各除以热惯量 e = √(kρc) 相等，
所以即使释放功率变化，A 侧仍占 eA/(eA+eB)。逐旧片输入热惯量，
conversion 指新增耗散的转热比例。仅适用相对运动对热斑可忽略、
扩散层薄且横向扩散可忽略的情形。无有限热阻和反馈。
调用方保证两侧旧片节点逐列对应原材料图顶点，无须同向外法线。
各侧按节点编号给出积分热量，另列未转化部分与投影残差，残差不含
求积及模型误差。旧累计耗散不再计热，新伴体不分此热。

`python -m unittest discover -s tests -p test_release_heat.py` checks
a 6.25 µJ synthetic release with 2.5 µJ per body and 1.25 µJ unconverted.
合成对照释放 6.25 µJ，两体各得 2.5 µJ，余 1.25 µJ 未转热。

#### Resistance and pulse shape / 热阻和脉冲形状

Run `python -m benchmarks.release_resistance`. Keep the local half spaces,
place the heat at a massless interface and insert constant areal resistances
R between it and each solid. With Laplace impedances Z = R + 1/(e√s),
side A takes ZB/(ZA+ZB). Its unit-step response is
H(t) = f + (g−f) erfcx((1/eA+1/eB)√t/(RA+RB)), with ideal share f and
initial share g = RB/(RA+RB). Integrate H(Tx) over x = 0…1 for constant
power to separation T. Weight by 2x for linearly falling power, from
superposing step decrements. This latter case fits fixed displacement
with shear at the cap and a cap declining linearly to zero.

Synthetic eA,eB = 3000,1000 in SI and RA,RB = 3e−5,1e−5 m² K/W.
At 1 ms equal-energy pulses give
A fractions 0.478803 constant and 0.509410 falling, reversing which
partner takes more. Ideal contact gives 0.75. The quadrature estimate
concerns the kernel only. No temperature-dependent resistance, subsequent
exchange, measured release profile or feedback. Check the two 1 ms
cases by independent Laplace inversion in test_release_resistance.py.

保持局部半无限体假设，在无热容发热界面至两体之间各加恒定面热阻。
拉普拉斯阻抗 Z = R + 1/(e√s)，A 侧取 ZB/(ZA+ZB)。阶跃响应 H(Tx)
对归一化滞后 x 从 0 至 1 积分为恒功率累计份额。线性降至零的功率
用逐步扣减阶跃叠加，积分权为 2x，适用于位移固定、初剪达限且
摩擦上限线性降至零的情形。合成热惯量 3000、1000，面热阻 3e−5、
1e−5 m² K/W，1 ms 同能量恒功率与递减功率的 A 侧份额为 0.478803、
0.509410，受热较多一侧反转，理想接触则为 0.75。用独立拉普拉斯
反演核对。求积估计仅针对核积分，无温变热阻、后续交换、实测或反馈。

The last two rows from `python -m benchmarks.release_resistance`
use `collinear` for signed initial shear s, stiffness k, affine relative
motion d and cap C declining linearly to zero. With b = −kd and
σ = sign(s+b), solve s+bu = σC(1−u) at slip onset u. The remaining
fraction is |s+b|/(C+σb). Evaluate the falling-power kernel only over
that duration. For s+b = 0 the path has no loss and no share is defined.
Assume all dissipation converts to heat and ignore heat-spot movement.

For s = C = 0.5 MPa, k = 10¹² Pa/m, the above 1 ms case with d = 1 µm
slips in reverse only in the final third. A takes 43.68% of 0.041667 J/m²
versus 50.94% of 0.125 J/m² at rest. Compare totals to the vector law
with test_release_reversal_heat.py. This prescribes motion without solving
the contact equilibrium.

末两行按给定共线仿射位移 d 计算。设试剪增量 b = −kd，末试剪符号
σ = sign(s+b)，初剪 s、初上限 C。起滑后剩余比例 |s+b|/(C+σb)，
只在此时段积分递减功率核。末试剪为零则无耗散，不定义份额。
假定全部转热且忽略热斑移动。初剪与上限同为 0.5 MPa、刚度 10¹² Pa/m，
上述 1 ms 工况给定 1 µm 位移仅末三分之一反向滑动，A 分得 0.041667 J/m²
的 43.68%，位移固定则分得 0.125 J/m² 的 50.94%。总量与向量本构核对，
未求接触平衡。

#### Finite layers at separation / 分离时有限层储热

Run `python -m benchmarks.release_slab` for the same falling pulse.
Both solids start uniformly at the same temperature. For each layer use
γ = √(sC/k), volumetric capacity C and depth L. Replace the half-space
impedance 1/(kγ) by tanh(γL)/(kγ) for a rear fixed at initial temperature
or coth(γL)/(kγ) for an insulated rear. The fixed rear transmits sech(γL)
times the incident flux in Laplace space. Subtract cumulative rear loss
from incoming heat to obtain storage. All fractions use total generated
heat through separation. The exposure here ends at separation.

For k = 9 and 1 W/(m K), C = 1 MJ/(m³ K), L = 100 µm and 1 ms,
A receives 51.49% with fixed backs but retains just 20.44% against B's
47.40%. Insulated backs give 50.39% stored in A. Compare 25-digit de Hoog
and 35-digit Talbot inversion of the incoming fraction after conversion
to float. Agreement cannot bound inversion, subtraction or model errors,
especially for tiny rear terms. test_release_slab.py checks symmetric
storage with independent cosine modes. No lateral diffusion or feedback.

同一递减脉冲、相同均匀初温。背面恒初温或绝热时，半无限阻抗
1/(kγ) 分别乘 tanh(γL) 或 coth(γL)。恒温背面流出与界面流入的
拉普拉斯域比为 sech(γL)。累计流入减去背面流出得分离时储热，
均按总生热归一。导热率 9 和 1 W/(m K)、体热容 1 MJ/(m³ K)、
厚 100 µm、时长 1 ms，恒温背面时 A 虽流入 51.49%，仅储存 20.44%，
低于 B 的 47.40%。绝热背面时 A 储存 50.39%。比较两种精度与反演法
转浮点后的流入份额，另用余弦模态核对对称储热。极小背面项、相减
和反演误差无界证，不含横向扩散与反馈。

#### Lateral diffusion / 横向扩散

Run `python -m benchmarks.release_lateral`. Apply a prescribed periodic
heat pulse with integrated density 0.125(1+cos(qx)) J/m², triangular in
time. For a cosine mode use γ² = sC/k + q² in both impedances and
multiply the incident flux by the solid impedance alone to obtain the
solid surface temperature rise. Each side has constant material properties.
For the fixed-back 100 µm, 1 ms case, at the source trough (zero local
generation) A and B rise by 55.32 and 45.19 µK at 1 mm wavelength, but
442.61 and 990.29 µK at 0.1 mm. The local ordering changes despite
unchanged means. test_release_lateral.py compares to a half-space impulse
integral. No moving contact, finite footprint, pressure dependence or
certified inversion accuracy.

固定背温、100 µm、1 ms 工况给定周期热源 0.125(1+cos(qx)) J/m²，
功率线性降至零。两侧各自为均匀材料，余弦模态取 γ² = sC/k + q²，
流入热流仅乘实体阻抗得固体表面温升。波长从 1 mm 缩至 0.1 mm，
零局部发热的波谷处 A、B 温升从 55.32、45.19 µK 变为 442.61、
990.29 µK，均值不变但局部排序反转。另用半无限体脉冲积分核对。
无移动接触、有限斑边缘、压力依赖或反演精度认证。

#### Translating source / 移动热源

`python -m benchmarks.release_travel` translates the cosine on **fixed**
solids at speed v. Replace qx by q(x−vt), keep the falling power envelope
and mean energy. Shift the ramp transform by ±iqv to recover real cosine
and sine coefficients separately. The reported peak is a temperature
position modulo one wavelength at cutoff, when source power reaches zero.
For 1 mm wavelength, 1 ms and 1 m/s, A and B peak at 384.04 and 339.80 µm.
This prescribes heating without transporting material history or contact
resistance. A small amplitude makes a peak position sensitive to error.

`moving_surface` supports travel up to one wavelength in this benchmark.
The final diagnostic deliberately probes the raw inversion beyond it.
For 25 cycles and identical 10 mm slabs with k = 1 W/(m K), C = 1 MJ/(m³ K)
and zero resistance, 25- and 50-digit de Hoog inversions give a cosine
coefficient near +3.20e−7 K per J/m². Independent half-space convolution
gives −5.36e−6. Multi-cycle inversion remains unresolved. Precision agreement
does not check frequency sampling. No peak-position accuracy guarantee.

在静止实体上令热源相位为 q(x−vt)，保持线性递减包络和平均能量。
对功率拉普拉斯变换作 ±iqv 平移，分别求余弦和正弦系数。1 mm 波长、
1 ms、1 m/s 时，关断瞬间 A、B 表面温升峰位按一个波长取模为 384.04、
339.80 µm。未移动材料历史或热阻。小振幅时峰位敏感，无精度保证。

当前基准只支持移动至多一个波长。末行刻意越界检查原始反演。
25 周期、相同 10 mm 层、导热率 1 W/(m K)、体热容 1 MJ/(m³ K)、
零热阻时，25 与 50 位反演余弦系数均约 +3.20e−7 K/(J/m²)，
独立半无限卷积却为 −5.36e−6。精度一致未排除频域漏采，多周期未决。

#### Image check for many cycles / 多周期镜像对照

`python -m benchmarks.release_images` checks identical layers with equal
heat split. At lag fraction x multiply the half-space kernel by
1 + 2 Σ σᵐ exp(−m²β/x) for m = 1…N, β = L²/(αT), diffusivity α,
rear sign σ = −1 fixed or +1 insulated. Integrate against sine and
cosine at the source frequency, then rotate from lag to source time.
The omitted absolute series starts at N+1 with ratio at most
exp(−(2N+3)β). Using ∫√x dx = 2/3 on [0,1] gives the reported geometric
tail in K per J/m². Keep its natural logarithm if the value underflows
(null). This excludes arithmetic and quadrature errors. The latter has
a separate estimate. Cancellation can be severe for thin fixed layers.

At 25 cycles and 10 mm, the cosine remains −5.36e−6. At 10 µm with
24 images, the sine is −5.26e−6 fixed and +6.06e−4 insulated.
test_release_images.py checks the thin cases by analytically integrating
1000 depth modes. The original inversion failure and asymmetric layers
remain unresolved.

相同层等分热量，在归一化滞后 x 处将半无限体核乘镜像和，
β = L²/(αT)，定温背面镜像交替变号，绝热同号。按源频率加权求积，
再从滞后转回源时刻。截断后相邻绝对项比至多 exp(−(2N+3)β)，
用几何级数和 √x 在单位区间积分给尾项估计。下溢时保留自然对数，
数值记 null。不含浮点和求积误差，薄定温层相消可严重。
25 周期、10 mm 时余弦仍为 −5.36e−6 K/(J/m²)。厚 10 µm、24 项时
正弦为定温 −5.26e−6、绝热 +6.06e−4，另用 1000 个厚度模态积分核对。
原反演失败和非对称层多周期仍未决。

#### Unequal layers in depth modes / 异材层的厚度模态

Run `python -m benchmarks.release_modes` for the 100 µm fixed-back pair.
Use continuous linear elements in depth with consistent capacity and
the lateral kq² term. Eliminate the massless source between the two
resistances. A receives RB/(RA+RB) of the power plus (TB−TA)/(RA+RB)
per area. Require a positive resistance sum. Diagonalize the two layers
together. With λ the mode decay rate, integrate 2x exp(−zx) on the unit
lag interval, z = (λ+iqv)T, then restore the phase exp(iqvT).
The real and imaginary parts give cosine and sine rise coefficients.

For 25 cycles, B's cosine at 8, 32, 128 divisions per layer is
−12.65, −6.87, −7.23 µK per J/m². The approach is nonmonotone.
test_release_modes.py compares one cycle against transform inversion
and identical layers at 25 cycles against images. Unequal-layer error
at 25 cycles remains unresolved. This is a fixed interface and the
forcing translates, with no thermal advection of either solid.

对 100 µm 背面恒温异材层，沿厚度用一次元、一致热容及横向 kq² 项。
消去无热容源点后 A 侧流入为 RB/(RA+RB) 倍发热功率密度加
(TB−TA)/(RA+RB)，热阻和须正。联合对角化后逐模态积分线性功率
和移动相位。25 周期时每层剖分 8、32、128 份，B 侧余弦系数
−12.65、−6.87、−7.23 µK/(J/m²)，变化非单调。1 周期对照变换反演，
同材 25 周期对照镜像法。异材 25 周期误差未决。只移动热源，无实体平流。

#### Isolating the forcing poles / 分离移动热源的极点

`python -m benchmarks.release_poles` gives an independent reference for
the unequal layers. Write G(s) for the interface power to solid surface
temperature transfer and p = iqv. With z = s−p the transformed response
is 2G(s)(1/z−1/(Tz²))/T. Subtract the principal part at p before numerical
inversion. At cutoff T its explicit contribution is −2 exp(pT)G′(p)/T².
Combine the residuals for ±p into cosine and sine transforms before
inverting each. Use positive wavenumber. This avoids asking the inversion
to resolve a rapidly oscillating pole pair directly.

For the 25-cycle B surface, coefficients are −7.26051 and +61.45589 µK
per J/m². The complex difference from 128 elements per layer is 0.04741
in the same units. test_release_poles.py checks the equal-layer 25-cycle
failure against images and unequal layers at zero speed and one cycle
against the original inversion. This alternative does not change the
original failure record or establish accuracy over all frequencies.

用 G 表示界面功率到固体表温的传递函数。令 p = iqv、z = s−p，
从 2G(s)(1/z−1/(Tz²))/T 扣除 p 点的极点主部，关断时显式贡献
−2 exp(pT)G′(p)/T²。正负频率余项组合为余弦、正弦后分别反演。
限正波数。异材 25 周期 B 表面两系数 −7.26051、+61.45589 µK/(J/m²)，
与每层 128 元的复差模为 0.04741 µK/(J/m²)。同材 25 周期原失败
对照镜像法，异材静止与单周期对照原反演。保留原反例，无全频精度认证。

#### Carrying temperature with a sliding partner / 滑动伴体携带温度

`python -m benchmarks.release_advection` prescribes independent tangential
speeds for the source and two periodic, homogeneous solids. For a spatial
factor exp(−iqx) in the source frame add iq(v−v_source) to each body's
temperature generator. Include the declining envelope as an affine state
and propagate with one matrix exponential. Rotate back to laboratory
coordinates at cutoff. This retains thermal history through partner changes
under uniform translation. It assumes uninterrupted contact, fixed areal
resistances and prescribed heating independent of speed. There is no
friction law, separation within the pulse or return to force equilibrium.

With A fixed, a 1 m/s source, 1 mm period, 1 ms pulse, 0.125 J/m² mean
and 128 elements per layer, moving B at 0, 0.5, 1 m/s changes its surface
rise amplitude from 126.64 to 679.88 to 971.30 µK. A peaks at 384.04,
586.33, 803.41 µm modulo the period. test_release_advection.py checks a
common-frame translation against stationary depth modes and verifies a
joint speed shift, reversal with partner exchange and spatially uniform
power. These do not bound spatial or matrix exponential errors.

给定周期均质两体和热源各自切向速度，随源系中每体温度算子加
iq(v−v_source)，加入线性递减包络状态，用矩阵指数推进后转回实验室系。
连续接触、固定热阻、独立指定发热时保留换对中的温度历史，不含摩擦
本构、脉冲内分离或力平衡回传。固定 A、热源 1 m/s、周期 1 mm、
时长 1 ms、平均 0.125 J/m²、每层 128 元，B 以 0、0.5、1 m/s 运动时
其表温升幅值 126.64、679.88、971.30 µK，A 峰位按周期取模为 384.04、
586.33、803.41 µm。核对共同平移、整体变速、反向交换和均匀功率，
不据此给出空间及矩阵指数误差界。

#### Separated motion and recontact / 分离运动与再接触

`python -m benchmarks.release_rejoin` propagates both complete depth
fields. Supply steps to `history` as (seconds, A speed, B speed, source
speed in m/s, power). None disconnects both faces. A pair of affine
endpoints in W/m², including two zeros, connects them. Its complex
cosine+i·sine coefficients use a source frame coincident with the lab
at each step's start. Carry the source phase explicitly across splits.
Only the zero wavenumber integral is the mean stored energy per area.
The user must supply consistent motion and nonnegative combined heating.

Take insulated backs, 64 elements each, and three 1 ms intervals. First
move B with the source at 1 m/s under the previous declining pulse.
Disconnect, translate B by 0 or 0.5 mm, then reconnect at rest without
generation. At x = 0 final A/B rises are 717/958 or 539/343 µK, reversing
order despite identical mean energies. A 1 mm shift recovers the first
case. test_release_rejoin.py checks phase, storage and registration.
Mechanical contact status, pressure, sliding work and heat conversion
are prescribed or omitted. Instant velocity changes neglect inertia.

逐步保存两体完整厚度场。每步给时长、A/B/热源速度及功率。
None 表示断开，两个线性功率端值即使全零仍接通。余弦加 i 倍正弦
系数按每步初始重合的随源系给定，切步时须传源相位。仅零波数积分
为平均储热面密度。调用者保证运动相容和总功率非负。

绝热背面、每层 64 元，三段各 1 ms。先让 B 与前述递减热源同速
1 m/s，再断开移动 B 计 0 或 0.5 mm，最后静止重接且不发热。
原点末态 A/B 温升 717/958 或 539/343 µK，平均储热相同而局部反序。
移动 1 mm 恢复首例。核对相位、储热与配准。未求力学开闭、压力、
滑移耗散或转热比例，速度跳变忽略惯性。

#### From sliding work to recontact temperature / 滑移功到重接触温升

`python -m benchmarks.release_work` replaces the imposed pulse by a
prescribed unloading path. Attach independent shear springs to A, initially
at the positive cap C = C₀(1+cos qx), stiffness k. The uniform B surface
moves by −d, d ≥ 0, while the cap decreases linearly to zero. Each spring
slides by d+C/k. Dissipation per area is Cd/2+C²/(2k), a combination of
external work and released storage. Its power falls linearly, with a
second spatial harmonic even at zero travel. Project converted heat onto
both moving layers with the same 1 ms connected, open and reconnected
intervals. Retain thermal fields while restarting mechanically relaxed.

For C₀ = 0.5 MPa, k = 10¹² Pa/m and d = 0.5 µm, mean external work
0.125 and storage 0.1875 J/m² give 0.25 J/m² of heat at 80% conversion.
With 64 elements per layer, translating B by +0.5 mm while disconnected
changes the final origin rises from 2.069/2.534 to 1.592/0.888 mK.
The second harmonic adds 99 µK to B there. test_release_work.py checks
the local vector unloading law and storage. Constant thermal resistance
during contact, independent A-side springs, no B-side shear memory,
no pressure or temperature feedback. The prescribed cap includes isolated
zeros. The thermal connection there is an independent assumption.

在静止 A 上布置独立切向弹簧，刚度 k，初剪为正上限 C = C₀(1+cos qx)。
均匀 B 位移 −d，d 非负，上限线性降至零。滑移 d+C/k，单位面积耗散
Cd/2+C²/(2k) 为外功与释放储能之和，功率线性下降，零位移仍有二次谐波。
沿用接触、分离、再接各 1 ms，保留两体温度，新接触无初剪。
C₀ = 0.5 MPa、k = 10¹² Pa/m、d = 0.5 µm 时平均外功 0.125、储能
0.1875 J/m²，80% 转热得 0.25 J/m²。每层 64 元，分离时 B 多移
+0.5 mm，末态原点温升从 2.069/2.534 变为 1.592/0.888 mK。
二次谐波在此给 B 增加 99 µK。核对局部向量卸载与储热。
恒定热阻独立指定，包括上限孤立零点。无 B 侧剪切记忆、压力或温度反馈。

#### Conductance modulated by pressure / 压力调制热导

`python -m benchmarks.release_pressure` runs only the first millisecond
of release_work. Set h = 5000 + 20000(1−t/T)(1+cos qx) W/(m² K),
assuming pressure follows the prescribed cap and both resistances vary
in the same proportion. A receives 1/4 of generated power plus
h(TB−TA), B the remainder. Use implicit midpoint in time. Eliminate
depth unknowns for each signed Fourier mode and solve the coupled jumps.
The cosine multiplies the jump by shifting it one mode in each direction.
`omitted_peak_W_m2` is the largest sampled midpoint amplitude at order
M+1 generated by the retained jump through order M. It excludes feedback
from discarded modes. Check both bodies' step balances separately.

With eight depth elements per side and 64 steps, raising M from 2 to 8
reduces this amplitude from 2.653 to 1.63e−6 W/m². B at x = 0 changes
by 13.92 µK despite total energy residuals below 1e−13 J/m². At M = 8
and 128 steps, increasing depth elements 8 to 32 changes B by 72.87 µK.
test_release_pressure.py checks a full midpoint assembly with 16 angular
samples and a constant-h matrix exponential. No pressure feedback, bound
on discarded response or guarantee against stiff midpoint oscillations.

只计算 release_work 首毫秒。假定压力正比给定上限，两热阻同比变化，
热导 h = 5000 + 20000(1−t/T)(1+cos qx) W/(m² K)。A 接收 1/4
发热功率加 h(TB−TA)，其余归 B。隐式中点法逐有符号模态消去厚度自由度，
余弦乘积使相邻模态耦合。逐体逐步核账，记录保留至 M 阶的温差生成的
第 M+1 阶热流在各中点最大幅值，未包含被舍模态反馈。

每层 8 元、64 步，M 从 2 增至 8，漏项从 2.653 降至 1.63e−6 W/m²。
总能残差均小于 1e−13 J/m²，B 原点温升仍变 13.92 µK。固定 M = 8、
128 步，每层 8 至 32 元则变 72.87 µK。另以 16 点角向积分全矩阵及
恒热导矩阵指数核对。无压力反馈、截断响应界或刚性中点振荡保证。

#### Thermal closure after travel / 分离移动后的热闭合

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.release_closure`.
Keep both temperature fields after release_pressure. For 1 ms with
zero exchange use independent depth eigenmodes and shift B by +0.5 mm.
Rejoin at rest for 1 ms. Sum each column's free normal extensions
∫αΔT dz (A/B coefficients 10/20 ppm/K), subtract a 4 pm clearance,
clip at zero and multiply by 10¹⁷ Pa/m. Iterate midpoint pressure
to a sampled change ≤10⁻⁷ Pa or raise after 32 iterations. Reuse
h = 5000 + 20000 p/(1 MPa) W/(m² K), including background exchange
in locally open regions after rejoining. This synthetic sensitivity
case omits elastic redistribution, compression work and new slip.

For 8 elements, 8 harmonics and 64 steps per contact interval,
128 → 512 angular samples change final mean pressure from 54166.69
to 54173.65 Pa and sampled closure from 55/128 to 223/512. At 512
samples and 128 steps, increasing depth elements 8 → 16 drops mean
pressure to 53916.52 Pa from 54171.88 Pa. The clipped pressure has
higher harmonics than the temperature. Sample fractions do not
bound contact area. Check constant conductance against an independent
matrix exponential with quarter-period travel in test_release_closure.

保留 release_pressure 两侧温度，分离 1 ms 内零换热，按独立厚度模态
推进并将 B 平移 +0.5 mm。静止再接 1 ms。沿厚度积分 αΔT（A/B 热膨胀
系数 10/20 ppm/K），两侧伸长之和扣 4 pm 间隙，取正部乘 10¹⁷ Pa/m。
迭代中点压力至采样变化不超过 10⁻⁷ Pa，32 次未达则报错。热导
h = 5000 + 20000 p/(1 MPa) W/(m² K)，再接后局部开离仍有背景换热。
合成灵敏度算例忽略弹性重分配、压缩功和新滑移。

8 元、8 阶、各接触段 64 步，角向 128 → 512 点使末态平均压力由
54166.69 变为 54173.65 Pa，闭合点占比从 55/128 变为 223/512。
512 点、128 步下厚度 8 → 16 元使均压从 54171.88 降至 53916.52 Pa。
裁切压力含更高阶谐波，采样比例不能定界接触面积。恒热导另以四分之一
周期平移的矩阵指数复核。

#### Material shear on both sides / 两侧材料的剪切记忆

`python -m benchmarks.shear_memory` calls
`os_physics.shear_memory.pair_step`. Carry each signed extension
with its own material point. For a prescribed pair, two Kelvin–Voigt
layers in series see the same traction F. Each has τė + e = F/k
with a common relaxation time τ. At constant relative drive v, stick
requires F = (Σe + τv)/Σ(1/k), linear in time until a fixed Coulomb
cap is reached. During slip F stays on the bound. The slip rate
v − Σė approaches v exponentially and can reverse, initiating stick
before sliding the other way. Integrate the affine traction solution
and the two viscous losses ∫kτė² dt separately from interfacial work.
Use cap_Pa=None during separation. Both layers relax at zero traction
without contact slip. A cap of zero still counts frictionless slip.

Two synthetic equal-area pairs with k = (2,1) TPa/m and τ = 1 ms
stick through opposite 1.5 µm strokes over 2 ms, then open for
0.25 ms. Reverse each drive over 6 ms with a 0.3 MPa cap. Exchanging
only B's partners while open raises mean interfacial loss on return
from 0.10671 to 0.43187 J/m². Mean viscous loss changes from 0.32052
to 0.40558 J/m². This scalar model requires prescribed pairings,
piecewise constant caps and speeds. It excludes inertia, normal
work, changing area and temperature feedback.

每侧有符号伸长随自身材料点保存。串联两层 Kelvin–Voigt 介质满足
τė + e = F/k，松弛时间相同。恒速 v 下粘着剪应力 F = (Σe + τv)/Σ(1/k)
随时间线性变化。达到固定摩擦限后，滑移率 v − Σė 指数趋向 v，
可先转入粘着再反向滑移。分段解析积分，两侧黏性耗散 ∫kτė² dt
与界面摩擦功分列。分离时传入 cap_Pa=None，零应力松弛且不计滑移。
零上限仍计无摩擦滑移。

两对等面积合成材料点，k = (2,1) TPa/m，τ = 1 ms。2 ms 内沿相反方向
各粘着移动 1.5 µm，分离 0.25 ms，6 ms 内反向返回，摩擦限 0.3 MPa。
分离时仅交换 B 侧配对，回程平均界面耗散从 0.10671 增至 0.43187 J/m²，
黏性耗散从 0.32052 变为 0.40558 J/m²。标量、给定配对、分段恒速恒上限，
未计惯性、法向功、面积变化与温度反馈。

#### Strip equilibrium / 条带平衡

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_balance`.
For one stroke from zero anchors, recompute both the positive-pressure
mass and the Coulomb return on the clipped x+ patch after each elastic
update. Apply both nodal fields to the solid. Relax by 1/2, stopping
at a maximum free residual of 10⁻¹⁰ N or reporting failure after 80
updates. The function returns the residual sequence, fields and
endpoint losses. The fixed control matches the semi-analytic strip
force within 2 nN at quadrature level 3. The frictionless elastic
control checks against clipped Newton equilibrium.

In the synthetic elastic case with one division, levels 0 → 3 move
Fz from 5.02953 to 5.02608 mN. At level 2 with two and four divisions,
compression changes from 1.89719 to 1.67842 N and endpoint loss from
0.91880 to 0.81006 µJ. Tangential force stays below the integrated cap,
but the corner offset still exceeds 3.05 µm in all these runs. Keep
the original sampled failure. This separate balance does not carry
history, correct pairing, return heat or bound spatial error.

零锚点单步。每次弹性更新后在 x+ 面裁切正压区，重算法压质量矩阵及
库仑返回，两者节点力同时回传实体。松弛 1/2，自由残差最大值达 10⁻¹⁰ N
停止，80 次仍不达则报错。返回残差序列、场与端点损失。固定对照三级
求积与半解析合力差小于 2 nN，无摩擦另以裁切牛顿平衡复核。

合成可变形算例一等分，零至三级使 Fz 从 5.02953 变为 5.02608 mN。
二级求积下二至四等分，压力合量从 1.89719 变为 1.67842 N，端点耗散
从 0.91880 变为 0.81006 µJ。切向合力低于积分上限，角点偏移仍均超
3.05 µm。保留原采样失败。独立平衡不传历史、不修正配对、未返热，
未定界空间误差。

#### Replaying the strip / 裁切条带上的历史重放

Pass `history=[(signed_Pa, trial_Pa), ...]` to
`contact_front.integrate` in time order, excluding the current step.
Use the same material chart, stiffness and friction throughout. Supply
−kt times tangential relative displacement for **all** trials, starting
with zero anchors. At every new clipped quadrature point interpolate
each nodal trial increment, add the prior returned stress and project
onto the corresponding Coulomb disk. Opening resets the returned stress
to zero. Only the current endpoint contributes loss to the returned
record. Replaying all steps at each endpoint costs quadratic time over
the path. Pair changes and between-step release are outside this rule.

Run `python -m benchmarks.shoe_strip_reverse`. After the initial stroke
translate the platen +0.12 µm along y then return. With one solid
division and one step per leg, increasing quadrature level 0 → 4
moves the turning y force from 0.28936 to 0.30182 N and round-trip
loss from 12.597 to 11.924 nJ excluding preparation. At level 4
increasing to four steps moves the turning z force from 5.971 to
5.758 mN. The pair limit is exceeded throughout this study.
These synthetic endpoint balances do not resolve path accuracy.

按时间将此前各步（不含当前）的有符号压力和试剪数组传入 history。
全程同一材料坐标、刚度及摩擦系数，零初锚点，各步试剪均取 −kt 乘
相对切向位移。在新裁切求积点逐步插值节点试剪增量，加上一步返回
剪应力再投影至相应库仑盘。开离时剪应力清零。输出耗散仅含当前端点。
整条路径重放时间代价平方增长，不支持换对或步内开离。

首步后沿 y 正向移动 0.12 µm 再返回。实体一等分，每程一步，求积
零至四级使折返 y 力从 0.28936 变为 0.30182 N，扣除准备的往返耗散
从 12.597 变为 11.924 nJ。四级下增至每程四步，折返 z 力从 5.971
变为 5.758 mN。全部算例仍有配对超限，合成端点平衡未确定路径精度。

#### Strip heat feedback / 条带返热

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_heat` repeats
the reversal with 1 ms preparation and 1 ms per leg. Compare returning
all endpoint loss to the shoe with returning none. Solve backward
Euler on the rise from 300 K with lumped storage, 10 W/(m K), 1 MJ/(m³ K)
and a 300 K platen. Integrate h = 0.01 p W/(m² K) for p in Pa on the
clipped patch. Iterate nodal heating, x expansion (20 ppm/K), compression
and shear together to 10⁻¹¹ N free residual and 10⁻¹⁵ K thermal update.

At quadrature level 2 and two steps per leg, 1, 2 and 4 divisions yield
peak nodal rises of 3.085, 11.119 and 37.914 µK. Compression at reversal
increases by 10.476, 14.023 and 18.949 µN with heating. Step energy
defects below 10⁻¹⁷ J leave the diffusion layer and mechanics unresolved.
The original pairing limit is still exceeded. The synthetic model uses
endpoint losses including preparation, with no within-step heat timing.

初始加载 1 ms，往返各 1 ms。对照端点耗散全部返热和不返热。以 300 K
为基准和夹具温度，集中热容、后向欧拉，导热率 10 W/(m K)，体热容
1 MJ/(m³ K)，压力 p 用 Pa 时裁切面热导 h = 0.01 p W/(m² K)。节点热源、
x 膨胀（20 ppm/K）、法压和剪切同迭代，自由残差 10⁻¹¹ N、热更新
10⁻¹⁵ K。二级求积每程两步，1、2、4 等分的节点峰值温升 3.085、
11.119、37.914 µK，返热使折返压力合量增加 10.476、14.023、
18.949 µN。单步能量缺口低于 10⁻¹⁷ J，扩散层与力学均未收敛。
原配对仍超限。合成算例计入准备段端点耗散，未分辨步内热源时序。

#### Frozen strip load / 固定条带热载荷

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_depth` freezes
the balanced first loss on the 2×2 face (0.918802 µJ) as 1 ms of
constant power, without bath or mechanical feedback. Reuse the same
nodal energies at identical y,z. Compare whole-face mean rises from
one backward Euler step and a matrix exponential. With insulated
sides, lateral diffusion integrates to zero. For mean flux q, diffusion
length d = √(αt) and depth L, the continuous-space backward Euler
reference is qd coth(L/d)/k. The continuous-time **half-space**
reference is 2qd/(k√π). Here L/d = 200.

Grade depth as L(j/n)² from the heated face. With tetrahedral lumping,
n = 16, 32, 64 yields backward Euler means of 90.53, 94.39, 94.17 µK
against 91.88 µK. Using triangle area shares times depth dual lengths
instead yields 79.07, 87.71, 90.78 µK. This tensor mass reproduces
the independent 1D discrete chain in test_strip_depth. At n = 64 the
exponential means are 106.31 and 102.57 µK against 103.68 µK for
the half-space. Energy balance and one close mean cannot validate
local fields. The synthetic input retains the exceeded pairing flag.

固定 2×2 面首步平衡耗散 0.918802 µJ，同 y,z 节点分配，1 ms 恒功率，
无热浴及力学回传。对照单步后向欧拉和矩阵指数的整面平均温升。侧面
绝热使横向扩散积分为零。均热流 q、扩散长度 d = √(αt)、厚度 L 下，
连续空间后向欧拉参照 qd coth(L/d)/k，连续时间半空间参照 2qd/(k√π)，
本例 L/d = 200。自热面按 L(j/n)² 分层，四面体集中热容 n = 16、
32、64 时后向欧拉均值 90.53、94.39、94.17 µK，对照 91.88 µK。
改用三角形面积份额乘厚度对偶长度得 79.07、87.71、90.78 µK，
与独立一维离散链核对。64 层两种矩阵指数均值 106.31、102.57 µK，
半空间 103.68 µK。能量守恒和单次均值接近不能验证局部场，合成热源
仍标记配对超限。

#### Fixed strip temperature / 固定条带温升

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_local` keeps
the same mechanics and pulse. Average over 0 ≤ y ≤ 1 mm and all z.
Project the continuous endpoint loss density on the clipped triangles
using Duffy quadrature and insulated cosine modes. A mode of wavenumber
q contributes its mean flux times coth(Lr)/(kr) for backward Euler,
r² = q² + 1/d², or erf(qd)/(kq) for continuous time on the half-space,
using the zero-mode limit above. test_strip_local checks the latter
against a time integral of Gaussian images at the near edge.

At 512 modes and order 96 the two means are 917.37 and 1036.23 µK.
The same window on the 2×2 lateral mesh with 64 graded layers and
tensor mass gives 325.59 and 367.92 µK, integrating the P1 trace on
the clipped observation strip. Reintegrated power differs by only
1.36 fJ over the pulse. A good whole-face mean conceals a large
local deficit. The mode truncation error is unbounded by these
comparisons. Pairing remains outside the stated limit.

保持力学及脉冲，固定 0 ≤ y ≤ 1 mm、z 全宽。在裁切三角形上对连续
端点耗散密度用 Duffy 求积和绝热余弦模态展开。波数 q 的均热流乘
coth(Lr)/(kr) 得后向欧拉温升贡献，r² = q² + 1/d²，连续时间半空间
则乘 erf(qd)/(kq)，零阶取前述极限。另以近边高斯镜像时间积分核对。
512 阶、96 点求积得 917.37 和 1036.23 µK。2×2 面、64 层加密、
张量热容下对同测区裁切积分一次迹场仅 325.59 和 367.92 µK。
脉冲总能重积差仅 1.36 fJ。整面均值接近仍可低估局部温升，未定界
模态截断误差，配对仍超限。

#### Transverse refinement / 横向独立加密

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_remesh`
integrates out z and keeps depth continuous. Distribute each Duffy
sample by linear y weights. Preserve total energy and first moment,
reject uncovered samples, and diagonalize the lumped insulated P1
chain. Apply the same mode responses as above with discrete
wavenumbers. Integrate the P1 field over the fixed 1 mm strip.

The half-space mean with 2, 16 and 64 equal intervals is 352.38,
986.53 and 1034.70 µK. With y = 10(j/n)² mm and order 96,
n = 64, 128, 256 gives 1035.78, 1036.13 and 1036.21 µK. These
are independent thermal grids under the same synthetic 2×2 mechanical
face, with pairing still exceeded. Conservation does not resolve
the window and refining thermal grids cannot check the load model.

积分消去 z，深度保持连续。Duffy 样点按 y 向线性权重分配，保总能量
与一阶矩，拒绝未覆盖。对角化绝热集中质量一次元链，以离散波数代入
前述核，在固定 1 mm 条带积分一次场。横向均分 2、16、64 段时半空间
均值 352.38、986.53、1034.70 µK。按 y = 10(j/n)² mm 加密，96 点求积，
n = 64、128、256 得 1035.78、1036.13、1036.21 µK。相同合成 2×2
力学面仍超配对限值，守恒不能验证局部值，热网格加密不验证力学载荷。

#### Directional load refinement / 分方向加密力学载荷

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_strip_load`.
Hold the 1 mm sensor, 128 thermal modes and order 24 integration fixed.
Use quadratic spacing away from x+ and y−, uniform along z. Starting
with four bricks per direction, doubling only x, y, or z changes the
synthetic half-space mean of 937.01 µK to 873.78, 915.41 or 938.71 µK.
Doubling all gives 841.25 µK. The changes interact. Even at fixed
brick count and quadrature level 1 the uniform 4³ mesh gives 913.87 µK.
These loads retain the pair-limit violation. No convergence bound.

固定 1 mm 测区、128 热模态和 24 点求积，离 x+ 与 y− 面距离按二次
分布，z 向均分。从各向四格出发，单独加倍 x、y、z 使合成半空间
均温升由 937.01 分别变为 873.78、915.41、938.71 µK。全部加倍得
841.25 µK，变化存在交互项。固定 4³ 格与一级力学求积，均分也给出
不同的 913.87 µK。配对仍超限，未定界收敛误差。

#### History on today's contact region / 当前接触区的超限历史

`contact_front.pair_exposure` takes all sampled P1 tangential offsets
(time × node × 2 in m), including open times, on one material chart.
Clip the current pressure at zero. On each clipped triangle find the
peak over all sample times and corners, including the boundary. The
region always inside the offset disk is convex there. Intersect its
inscribed and circumscribed polygon tests over time and subtract the
two safe integrals from current area and normal force. Inspect
`exposed_m2`, `exposed_N` and any roundoff warning. The geometric
bounds exclude floating-point error and unsampled motion. Keep the
whole-patch `exceeded` flag even if both exposed integrals vanish.

`python -m benchmarks.shoe_strip_pair` holds the first 2×2 pressure
fixed and adds a hypothetical earlier offset while withdrawn. At zero
extra travel, the whole-patch peak is 3.162 µm but only 3.001 µm over
the closed region against 3.05 µm. An extra −0.2 µm platen shift
along y during withdrawal exposes 0.28186–0.28230 N of the present
1.89719 N at 256 directions. No mechanical replay, partner change,
contact acceptance or measurements are implied.

同一材料坐标下输入历次一次切向偏移（时刻 × 节点 × 2，米），含开离。
裁切当前正压区，逐片检查各时刻和角点（含边界）最大偏移。片内始终
不超限的区域为凸集。对各时刻内外接多边形求交，从当前面积和压力
合量扣除两组安全积分。检查 exposed_m2、exposed_N 及舍入警告。
几何界未计浮点误差和采样间运动。即使两积分均零也保留整面超限标记。

固定 2×2 首步压力，假设此前撤离时另有偏移。无附加位移时整面峰值
3.162 µm，当前受压区仅 3.001 µm，限值 3.05 µm。若撤离时夹具沿 y
多移 −0.2 µm，256 方向估计当前 1.89719 N 中有 0.28186–0.28230 N
曾超偏移限。未按假设路径重算力学、换对、判定验收或实测。

#### Withdrawal and elastic reclosure / 撤离与弹性重闭合

Run `python -m benchmarks.shoe_strip_withdraw`. Lift the platen
+0.2 µm along x, verify full separation at the sampled excursion,
shift −0.2 µm along y and return y either before or during closure.
Rebalance each endpoint on the 2×2 face. Open anchors reset but
past offset excursions still count. With four steps per normal
leg and 128 directions the two final compressions are 1.98743 and
2.05544 N. Of these 0.29696–0.29878 and 0.30812–0.31001 N lie on
points with prior excessive offset. These are rounded geometric
estimates conditional on the solved samples.

For simultaneous return, one, two and four steps give 58.71, 17.60
and 7.20 nJ on closure. Endpoint withdrawal loss is zero at one and
two steps, then 5.78 nJ at four. A zero endpoint result can miss
released energy. No step-interior search, heat transfer or partner
change. Both synthetic paths remain outside the pairing limit.

夹具沿 x 抬升 0.2 µm，核对采样点全开，沿 y 移动 −0.2 µm，在闭合
前或闭合时返回。2×2 面逐端点重平衡，开离重置锚点，保留超偏移历史。
法向每程四步、128 方向，末态压力合量 1.98743 和 2.05544 N，其中
曾超限点承受 0.29696–0.29878 和 0.30812–0.31001 N。几何估计已取整，
以所求样本为条件。同时返回时，一、二、四步闭合耗散分别为 58.71、
17.60 和 7.20 nJ。撤离端点耗散前两档为零，四步为 5.78 nJ。
零端点值可能漏掉释放能量。未做步内搜索、返热或换对，两条合成路径
均保留配对超限。

#### Opening inside a step / 步内开离

`contact_front.integrate(..., history=history, release=True)` reports
`opening_loss_J` and its nodal partition separately from `loss_J`.
Clip the previous positive-pressure area by current nonpositive signed
pressure. At each integration point, replay the previous endpoint
returns. Interpolate signed pressure and tangential displacement to
the instant of separation, then integrate slip on the shrinking disk.
The previous load path and the regions still closed retain the endpoint
rule. Do not combine history with `directions` stick bounds, which
require affine trial shear and can fail after an earlier projection.

Run `python -m benchmarks.shoe_strip_release` at level 1. With one
withdrawal step, endpoint loss is zero, opening adds 12.043 nJ and
initial storage is 10.921 nJ. Tangential displacement changes as
the elastic solid recovers. With 2, 4 and 8 steps the combined loss is
13.338, 9.158 and 10.638 nJ. Path accuracy and partner validity remain
unresolved. No thermal return or change in equilibrium in this replay.

此前正压区再按当前非正有符号压力裁切。逐求积点重放此前端点返回，
取仿射压力和切向运动至开离时刻，在缩小的库仑盘上积分。opening_loss_J
及节点分配另列，未并入 loss_J。历史与仍闭合区沿用端点法。历史投影后
试剪未必仿射，拒绝同时用 directions 估计粘着面积。

一级求积，一步撤离端点耗散为零，开离增加 12.043 nJ，初始储能
10.921 nJ，实体回弹时切向位移也改变。2、4、8 步合计 13.338、
9.158、10.638 nJ。路径精度与配对仍未决。此回放未返热或改变平衡。

#### Recontact inside a step / 步内重接触

`contact_front.integrate(..., history=history, entry=True)` uses only
the fraction p₁/(p₁−p₀) of tangential travel when signed pressure goes
from p₀ ≤ 0 to p₁ > 0. For affine motion and pressure, trial shear and
cap then grow together from zero. Use the final returned shear to
rebalance and the mean cap for slip work on these points. Apply the
same entry rule during history replay. Initial loading without a prior
sample and continuously closed segments keep the endpoint convention.

Run `python -m benchmarks.shoe_strip_entry`. With simultaneous return
at 1, 2, 4 and 8 steps per leg, closure losses are 0.814, 1.713,
3.212 and 3.108 nJ. A single step with entry disabled gives 58.71 nJ
despite the same final force at printed precision. Returning while
open gives zero sampled closure loss with entry enabled. The original
pair-limit failure, temporal and spatial uncertainty remain.

有符号压力从 p₀ ≤ 0 增至 p₁ > 0 时，仿射压力及运动假设下只取
p₁/(p₁−p₀) 的切向行程。试剪与摩擦限从零同比增长，取末态剪力
重平衡、平均摩擦限计功，历史重放同样处理。无前样本的首步和始终
闭合处仍用端点法。同步返回每程 1、2、4、8 步，闭合耗散 0.814、
1.713、3.212、3.108 nJ。单步若不修正得到 58.71 nJ，虽末态力
在显示精度内相同。先横向返回再闭合，修正后采样闭合耗散为零。
配对超限、时空误差均保留。

#### Positive affine cap / 正值仿射上限

`os_physics.shear_ramp.advance([1.,0.], [0.,1.], 1., .5, 1.)`
takes initial shear and the straight trial increment in Pa, start
and end caps in Pa, and tangential stiffness in Pa/m. Both caps must
be strictly positive. For normalized time t solve for the exit in
w = t/(1−t) using the positive root of
|s₀ + w(s₀ + b)|² = (C₀ + w C₁)². During sliding let c be the cosine
between shear and increment b. Integrate d(atanh c)/dt = |b|/C(t)
and for changing cap use adaptive quadrature for slip rate (|b| c − C′)/k and its
product with C. The example ends at (0.235294, 0.441176) Pa and
dissipates 0.705839 J/m². Checks include a direct ODE, subdivision,
rapid rotation and a vanishing end-cap limit. Boundary outputs rounded
outside the disk are scaled inward to remain valid restart inputs.
Near tangency and extreme scales remain sensitive to roundoff. This
point reference does not change the strip solver.

初始剪力与直线试剪增量 b、始末摩擦限用 Pa，切向刚度用 Pa/m，
两端上限均须严格为正。以 w = t/(1−t) 解上式正根求离开弹性盘的时刻。
滑移时剪力与 b 的夹角余弦 c 满足 d(atanh c)/dt = |b|/C(t)，变限时自适应
积分滑移率和耗散率。上例末剪力 (0.235294, 0.441176) Pa，耗散
0.705839 J/m²。核对直接微分方程、分步、快速转向与末限趋零。
边界输出若舍入越界则向内缩以便重启。近相切和尺度极差时仍对舍入敏感。
独立点对照未更改条带求解器。

With constant cap C, initial sliding cosine c₀ ≥ 0 and sliding
fraction f, put x=f|b|/C. Integrating tanh gives
(C/k) log(cosh x + c₀ sinh x) metres of slip. For x≤1, compute
cosh x − 1 as 2 sinh²(x/2) and use log1p. For larger x factor out
exp x. Work per area is C times slip. If a nonzero increment gives
an end norm rounded to the cap, recompute the exit quadratic from
the exact rational values of the input floats before rounding the
scaled coefficients. Apply this correction for an initially admissible
represented stress. At C=1 Pa and k=2 Pa/m, starting at (1,0) Pa,
a transverse 1e−9 Pa trial increment gives 2.5e−19 J/m² of work.
The stored end stress still has finite precision. Other near-boundary
cases and extreme exponent ranges remain subject to rounding.

若摩擦限 C 恒定，滑移初始余弦 c₀ 非负，滑移占时比例 f，则令
x=f|b|/C。积分双曲正切可得上式滑移量，乘 C 得单位面积耗散。
小 x 使用半角及 log1p，大 x 提取指数因子。非零增量后若末模长舍入至
上限，对输入浮点值以有理数重算越界方程，再将归一化系数转为浮点数。
该修正用于初始精确表示值可行的情况。上例微小横向增量仍产生耗散。
存储末态和其他近边界、极端尺度情况仍受舍入影响。

#### Common refinement in time / 各时刻接触区的公共剖分

`python -m benchmarks.shoe_strip_ramp` freezes the equilibrated
entry-enabled withdrawal and simultaneous return. On each original
face subdivide by every sampled zero-pressure line. Replay affine
motion and signed pressure at the resulting material samples. Use
the opening, entry and positive-cap rules on their respective pieces.
As a control replay the original endpoint update at the same points
for segments that remain closed.

With four steps per leg and level 1, 576 points ever see positive
pressure. Withdrawal and return dissipate 14.250 and 2.332 nJ,
excluding initial loading. Final z shear changes by −31.22 µN,
split into −31.83 µN from the update and +0.61 µN from quadrature.
The update contribution was −32.23 µN at level 0. This is a residual
on the frozen solution. Rebalancing may change the path. No heat
feedback and the synthetic offset limit remains exceeded.

冻结启用触点入口后的撤离及同步返回平衡路径，逐面按全部时刻的零压线
分片，在同一批材料点按仿射位移和有符号压力重放。分别采用开离、
重接触和持续正压规则；持续正压另在相同点用原端点更新对照。
每程四步、一级求积，576 点曾受正压。扣除初始加载，撤离及返回耗散
14.250 和 2.332 nJ。末态 z 剪力变化 −31.22 µN，更新规则贡献
−31.83 µN，求积贡献 +0.61 µN。零级时规则贡献 −32.23 µN。
这是冻结路径残差，重平衡可能改变结果。未返热，合成配对仍超限。

#### Rebalance through a turn / 剪力转向重平衡

Call `contact_front.integrate` with `entry=True, ramp=True` for
continuous shear evolution on positive-to-positive pressure steps.
The first sample still uses endpoint return. Set `work=False` during
equilibrium iterations to omit loss fields and skip slip quadrature.
Recompute at equilibrium with work enabled and use `release=True` on
steps with history to record opening work separately. The benchmark
`python -m benchmarks.shoe_strip_turn` applies these rules on the
current front. Its thermal coupling is disabled.

With four steps per leg the final z force changes by −30.13 and
−27.82 µN at levels 0 and 1 compared with endpoint treatment of
persistently closed points. At level 1 withdrawal and return dissipate
14.250 and 2.332 nJ. Peak free residual is below 10⁻¹⁰ N. The frozen
common refinement also changes quadrature, so its difference from
these numbers cannot isolate rebalancing. Synthetic results remain
sensitive to refinement and exceed the pairing limit.

持续正压段启用 entry 与 ramp，首样本仍用端点返回。平衡迭代可设
work=False 省略耗散字段和滑移求积，收敛后重新计功，有历史时启用
release 另计开离耗散。此算例逐当前前沿平衡，未联算热反馈。每程四步
相对持续正压段端点处理，末态 z 力在零、一级分别变化 −30.13 和
−27.82 µN。一级撤离及返回耗散 14.250 和 2.332 nJ。峰值自由残差
低于 10⁻¹⁰ N。冻结公共剖分另有求积变化，两者差异不能单独归因于
重平衡。合成结果仍对加密敏感，配对超限。

#### Heat through withdrawal / 撤离返热

`python -m benchmarks.shoe_strip_coupled` enables ramp heat feedback.
Deposit the chosen fraction of the two disjoint loss fields on the
shoe during each thermal iteration. Preparation, withdrawal, open
translation and reclosure each take 1 ms. The backward Euler solve
uses interval energy and endpoint exchange. It cannot resolve the
time of generation or exchange before opening. On one brick with
level 0 and full return, 1, 2 and 4 steps per normal leg give
13.258, 13.890 and 14.342 nJ during withdrawal. Four steps give
1.384 nJ on return. Step heat imbalance stays below 4×10⁻¹⁷ J.
Mesh, timing and partner validity remain unresolved.

每次热迭代按给定份额将开离与末态闭合两块不重叠耗散返给鞋块。准备、
撤离、开离横移、重闭合各 1 ms。后向欧拉用区间能量和末端热交换，
未分辨发热时刻和开离前换热。单砖零级全返热，法向每程 1、2、4 步
撤离返热 13.258、13.890、14.342 nJ。四步重闭合返热 1.384 nJ。
单步热账差小于 4×10⁻¹⁷ J。网格、时序及配对有效性仍未决。

#### Moving exchange / 开离前换热

`contact_heat.interval(x, faces, p0, p1, slope, background, order=4)`
returns two CSR matrices in W/K. Multiply each by the corresponding
endpoint nodal temperature minus bath temperature, sum, then multiply
by duration for outward joules. Pressure (Pa, signed) and temperature
gap (K) vary linearly in time on fixed P1 triangles. Use slope in
W/(K N), background in W/(m² K). Split time at each vertex crossing,
then clip in space at each Gauss point. General moving fronts require
order checks. Compare a translating line p=x−t on the unit right
triangle, whose positive time integral is x²/2.

`python -m benchmarks.shoe_strip_exchange` keeps preparation and
bulk conduction at endpoint treatment. On one synthetic brick,
1, 2 and 4 steps per normal leg at order 4 transfer 9.559, 10.037
and 10.393 pJ to the bath on withdrawal. Endpoint exchange alone
gives 0, below 0.001 and 4.159 pJ. Heat generation timing remains
unresolved. Large steps can overshoot with affine temperature.
The 3.05 µm pairing limit is exceeded.

固定一次三角面上，有符号压力和相对热浴温差随时间线性变化。各顶点
过零处分段，在高斯时刻裁切正压区域。两矩阵分别乘首末温差，相加
后乘时长即得流出热量。移动直线 p=x−t 的正部在单位时间内积分为
x²/2。一般前沿仍需检查求积阶次。单砖合成算例准备步及体导热沿用
端点处理。法向每程 1、2、4 步，四阶撤离换热 9.559、10.037、
10.393 pJ，端点对应为零、低于 0.001、4.159 pJ。未解析发热时刻，
线性温差大步可能过冲，3.05 µm 配对超限。

#### Replay across one remesh / 跨一次换网格重放

`contact_replay.remesh` advances one interval from chronological pairs
of old nodal signed pressure and zero-anchor trial shear (Pa) to a new
P1 field. Both meshes use counterclockwise triangles in the same metric
chart with fixed axes. Identify both partners and their unchanged law
on each face. Incomplete coverage beyond tolerance or a changed pair
returns an unresolved report without loads. Intersect triangles, split
on earlier zero sets and replay the ramp law at material points. The
transpose of the new shape map transfers force and both disjoint loss
fields to new nodes. Add opening and closed losses for this interval.
Prior dissipation stays in the earlier records.

`python -m benchmarks.shoe_strip_replay` partially lifts and reverses
the shoe. Freeze the n=2 endpoint. At level 2, inserting n=1 history
changes closed loss from 17.835 to 18.436 nJ and z shear by −808.09 µN.
Splitting the n=2 control on earlier fronts itself changes z shear by
−20.53 µN relative to the original equilibrium. These synthetic changes
include field and quadrature differences. No rebalancing or partner
replacement. The pairing limit remains exceeded.

在相同材料坐标系、切向基和接触定律下，输入旧网格按时序的节点有符号
压力、零锚点试剪力及新网格末态场。三角形均逆时针。逐面标明配对，
覆盖缺口超过容差或配对改变则保留未决，不返回载荷。两网格求交后按
历史零压线分片，在材料点重放，按新网格形函数分配力与两类耗散。
只将本步开离和闭合耗散相加，旧耗散留在原记录。

部分撤离再反向，冻结 n=2 末态。二级求积换入 n=1 历史后闭合耗散从
17.835 变为 18.436 nJ，z 剪力变化 −808.09 µN。n=2 对照按旧前沿
分片本身相对原平衡变化 −20.53 µN。含场及求积差异，未重平衡，
未更换接触伙伴，合成配对仍超限。

#### Simultaneous release and entry / 同步开离与重接触

`python -m benchmarks.shoe_strip_mixed` rocks the shoe by −20, +20
and −20 µrad around the face centre parallel to y. The y shifts
are 0, −40 and +120 nm. Pass the entire mechanical ramp history as
`restart` to `stroke` for the last step only. Recompute material replay
inside each force iteration. On the rigid control, opening, persistent
and entering regions each cover 5 mm². With elastic n=1 → 2 at level 0,
they cover 4.894, 4.084 and 4.779 mm². Opening and closed losses are
4.526 and 9.282 nJ, changing to 4.650 and 10.156 nJ at level 1.
With n=2 throughout at level 0 they are 3.479 and 7.503 nJ.
The synthetic pairing limit remains exceeded. No thermal restart,
partner replacement or convergence claim.

绕过接触面中心、平行于 y 的轴依次摇摆 −20、+20、−20 µrad，沿 y
平移 0、−40、+120 nm。仅末步传入此前完整力学历程，在每次力平衡
迭代中重放材料历史。刚性对照的开离、持续接触、进入面积各 5 mm²。
弹性 n=1 → 2 零级求积时依次为 4.894、4.084、4.779 mm²。开离和
末态闭合耗散 4.526、9.282 nJ，一级变为 4.650、10.156 nJ。全程
n=2 零级为 3.479、7.503 nJ。合成配对仍超限，未重启热场，未换
伙伴，不能判定收敛。

#### Timing of returned heat / 返热时刻

`python -m benchmarks.shoe_strip_pulse` freezes the rocking path
without remeshing or thermal feedback. Isolate the last 1 ms at
zero initial temperature rise. Replay affine pressure and motion at
common material points. Split loss into equal time bins and count
opening, entry and persistence **within each bin**. A point can thus
contribute to different categories across bins. Compare the full heat
return against the same nodal totals spread uniformly. Each pair of
outputs lists binned then uniform results. Both use moving exchange
and backward Euler bulk conduction.

On one brick with eight bins and level 1, 13.116 nJ gives bath heat
0.234 and 0.394 pJ. Midpoint nodal maxima are 9.30 and 23.51 nK
although the final maxima differ by under 0.004 nK. Level 0 gives
12.279 nJ, so spatial integration remains material. Synthetic fixed
pairing exceeds the offset limit. No continuous time bound.

冻结不换网格、无热反馈的摇摆路径。单独计算最后 1 ms 从零温升开始的
响应，在共同材料点重放线性压力和运动。按等长时段分配耗散，每段内
区分开离、进入和持续接触，同一点在不同段可归入不同类。各输出对依次
为分时返热和相同节点总能量均摊，两者都用移动换热与体内后向欧拉。

单砖八段一级求积，13.116 nJ 使热浴获得 0.234 和 0.394 pJ。中点节点
最大温升 9.30 和 23.51 nK，末态最大值之差却小于 0.004 nK。零级
耗散为 12.279 nJ，仍受空间积分影响。合成配对超限，无连续时间界。

#### Fixed window on the last pulse / 末次脉冲固定测区

`python -m benchmarks.shoe_strip_window` uses the same frozen path
and samples. Project each bin directly onto lateral cosine modes
before nodal averaging. Average over all z and 0–1 mm in y.
Use insulated edges, semi-infinite depth, no bath, 10 W/(m K)
and 1 MJ/(m³ K). For wave number q and diffusivity α, the surface
step kernel times conductivity is erf(q√(αt))/q with the continuous
limit at zero. Difference the kernel across bin edges for the end
value and its time primitive for mean exposure over the full 1 ms.

With eight bins, level 2 and 256 nonconstant modes, the binned
versus uniform source gives 19.626 versus 14.444 µK at the end,
but 7.275 versus 9.643 µK over the exposure. Level 1 gives 18.481
and 7.306 µK for the binned source. The ordering depends on the
observable. No error bound, thermal feedback or pairing clearance.

沿用冻结路径的材料点，在节点平均之前将各段热量直接投影到横向余弦
模态。取整个 z 和 y 的 0–1 mm 均温，侧边绝热、半无限深度、无热浴，
导热率 10 W/(m K)，体热容 1 MJ/(m³ K)。各段边缘的阶跃核之差给出
末态，其时间原函数之差用于 1 ms 全曝光平均。

八段、二级、256 个非常数模态，分时与均匀返热末态为 19.626 与
14.444 µK，全曝光却为 7.275 与 9.643 µK。一级分时返热对应 18.481
与 7.306 µK。排序随读数定义改变，无误差界、热反馈，配对仍超限。

#### Finite slab and bath / 有限厚度与热浴

`python -m benchmarks.shoe_strip_slab` reuses the bin energies and
lateral modes. Grade depth quadratically from the heated face of
a 20 mm slab with insulated rear. Solve the lumped conduction modes
and integrate each exponential through the bins and exposure. Check
the long-time insulated mean slope and the steady face resistance
with a uniform bath.

With eight bins, level 1 and 128 nonconstant modes, the 1 mm mean
exposure without a bath is 6.745, 7.151 and 7.262 µK at 32, 64 and
128 layers. The half-space gives 7.301 µK. A uniform 5000 W/(m² K)
face bath gives 7.081 µK at 128 layers versus 9.163 µK for the
uniform-in-time source. This bath applies even where the shoe opens.
The source is synthetic and frozen with the offset limit exceeded.

沿用分段热量和横向模态，从受热面二次分级至 20 mm 绝热背面，求集中
热容导热模态，逐段积分指数响应和曝光。核对绝热长时均温斜率与均匀
热浴下的稳态热阻。八段、一级、128 个非常数模态，无热浴时 1 mm
曝光均温随 32、64、128 层依次为 6.745、7.151、7.262 µK，半空间
为 7.301 µK。128 层面上均匀热浴 5000 W/(m² K) 得 7.081 µK，等
能量均匀发热得 9.163 µK。该热浴也覆盖开离区，合成热源冻结且配对超限。

#### Spatially varying bath / 非均匀移动换热

`python -m benchmarks.shoe_strip_mobile` retains both lateral cosine
indices. At each bin midpoint clip the pressure on each triangle and
integrate the product of basis functions times 0.01 W/(K N) times
positive pressure by Duffy quadrature. The bath couples modes, including
z dependence even for a full-z readout. Solve for constant net flux
in each bin using that bath matrix times the bin-mean temperature.
The previous bins enter by second differences of the half-space
step primitive. Test against uniform Robin cooling and zero slope.

Eight bins, level 1, indices 0–32 and 0–8 and order 32 give 122.94 pJ
to the bath and 7.278 µK mean exposure. The uniform-in-time control
gives 200.15 pJ and 9.390 µK. Reducing the z index limit to 4 gives
122.40 pJ for binned heating. Midpoint pressure can miss short contacts.
The synthetic frozen path exceeds the offset limit. No mechanical
feedback or error bound.

保留两个横向余弦指标，逐段中点按正压裁切，换热斜率 0.01 W/(K N)，
用 Duffy 求积组装模态耦合。即使对整个 z 取均值也要保留 z 向耦合。
用段均温求解分段常值净热流，历史项取半空间阶跃原函数二阶差分。
对照均匀 Robin 换热及零斜率。八段一级、指标 0–32 与 0–8、32 阶
求积，分时发热传给热浴 122.94 pJ，曝光均温 7.278 µK。均匀发热
对应为 200.15 pJ 和 9.390 µK。z 截至 4 时分时传热 122.40 pJ。
中点可能漏过短时接触。合成冻结路径配对超限，无力学反馈和误差界。

#### Intra-bin exchange / 段内换热

`python -m benchmarks.shoe_strip_product` integrates the product of
instantaneous bath matrix and temperature. Keep piecewise constant
net flux. Split time at vertex pressure crossings and integrate in
square-root time from each bin start to resolve the thermal kernel.
Verify a 1% contact interval and compare constant bath matrices with
the analytic bin mean.

For eight bins, level 1, indices 0–16 and 0–4 and spatial order 16,
the midpoint bath transfers 125.741 pJ for the binned source. Time
orders 2, 4 and 8 give 125.665, 125.598 and 125.598 pJ. Four bins at
order 4 give 129.415 pJ. Agreement across orders leaves bin size,
modal truncation, frozen mechanics and excess offset unresolved.

保持净热流分段常值，对瞬时换热矩阵乘瞬时温差积分。按顶点过零分段，
从每段起点作时间平方根代换，核对只持续 1% 的接触及恒矩阵解析段均值。
八段一级、指标 0–16 与 0–4、空间 16 阶，分时返热中点法传热 125.741 pJ。
时间 2、4、8 阶得 125.665、125.598、125.598 pJ。四段四阶为 129.415 pJ。
求积阶次接近仍未解决分段、模态截断、冻结力学和配对超限。

#### Constant shift feasibility / 固定偏置区间

`contact_front.shift_interval` takes body-minus-platen offsets
(time × patch node × 2, m), a positive radius and an axis. Intersect
all axial chords of the offset disk. A transverse excess or disjoint
chords give an empty interval. The witnesses identify limiting samples.
On fixed P1 faces with linear time interpolation, convexity covers
intermediate offsets under **frozen displacements**. No rounding bound.

`python -m benchmarks.shoe_strip_offset` retains the original rocking
path. At n=1 and 2 the peak offsets are 3.1943 and 3.1858 µm, above
3.05 µm despite zero exposed force at sampled closures. Frozen lower
y biases are 152.35 and 143.49 nm. Independently rebalance a different
synthetic path shifted +160 nm from preparation onward. Peaks become
3.0428 and 3.0344 µm. At n=1 preparation loss changes from 1.464 to
1.376 µJ. This control does not validate the original pair or resolve
the actual partner motion.

输入体相对压板的切向偏移（时间 × 面节点 × 2，米）、半径和方向。
求各点允许的轴向弦段交集。横向超限或弦段不交则无解，返回限制样本。
冻结位移时，由凸性覆盖固定一次面和线性时间插值，不含舍入界。

原摇摆轨迹 n=1、2 峰值为 3.1943、3.1858 µm，超出 3.05 µm，虽然
各采样闭合区超限力均为零。冻结时 y 偏置下端为 152.35、143.49 nm。
从准备起加 160 nm 后独立重平衡另一合成轨迹，峰值为 3.0428、
3.0344 µm。n=1 准备耗散从 1.464 变为 1.376 µJ。原配对仍超限，
真实伙伴运动未决。

#### Mechanical substeps / 力学分步

`python -m benchmarks.shoe_strip_substep` rebalances the last leg
at 1, 2 and 4 steps on one brick, retaining eight thermal bins,
order 4 time integration, lateral indices through 16 and 4 and the
same preparation. The first two mechanical states are fixed. Each
step replays its own pressure history at level 0 for thermal loads.
At +160 nm the final pulse deposits 12.279, 13.430 and 13.803 nJ.
The original level 1 equilibrium rule reports 11.925, 12.940 and
13.267 nJ. The 1 mm exposure gives 6.536, 6.979 and 7.236 µK.
This change includes moving quadrature as well as mechanical timing.
The unshifted path still exceeds the pairing limit. Frozen thermal
replay omits deformation feedback and earlier heat.

单砖末程重平衡 1、2、4 步，保持八个热分段、四阶时间求积、两个横向
指标上限 16、4 和前两个力学状态。各步按自身压力历史零级重放。偏置
+160 nm 时末程返热 12.279、13.430、13.803 nJ，原一级平衡积分为
11.925、12.940、13.267 nJ。1 mm 曝光均温 6.536、6.979、7.236 µK。
差异同时包含移动求积与力学分步。无偏置路径仍超限，热重放未反馈
位移，也未计入此前热量。

#### Common points across schedules / 跨步数公共材料点

`python -m benchmarks.shoe_strip_common` cuts the same faces on
the union of both mechanical schedules' endpoint pressure fronts.
Replay both paths on these points at eight thermal bins. Cross each
source with each bath. In `by_bath_source` rows select bath, columns
select source, coarse before fine. Off-diagonal entries are synthetic
controls. Subtract the coarse result separately for each replacement
and report the mixed difference and total.

At +160 nm the 1→2 step exposure change is +168.94 nK on 147 points.
On 588 points it is +212.74 nK, comprising +214.96 from the source,
−2.28 from the bath and +0.068 nK interaction. The 2→4 change on
its own 591 points is +30.99 nK. Common replay leaves equilibrium
quadrature, physical pairing and omitted thermal feedback unresolved.

取两种力学步数各端点零压线并集裁切，在同一批材料点上按八个热分段
重放。矩阵按行取热浴，按列取热源，先粗后细，非对角项是合成对照。
分别计算单项替换相对粗解的差、交互项和总差。+160 nm 时 1→2 步曝光
在 147 点变化 +168.94 nK，588 点变化 +212.74 nK，其中热源 +214.96、
换热 −2.28、交互 +0.068 nK。2→4 步另取 591 点变化 +30.99 nK。
公共重放仍未解决平衡求积、实际配对和热反馈。

#### Earlier heat in the return window / 返回窗口中的余热

`python -m benchmarks.shoe_strip_preheat` assumes 1 ms each for
preparation, outward motion and return on the +160 nm path. During
preparation hold the first pressure and spread its endpoint loss
uniformly in time. The last two legs use interpolated pressure and
motion. Separately propagate each stage's heat and the full sequence
with the same bath. Each input is integrated over the source stage,
while bath heat and mean temperature refer to the final 1 ms only.

With eight bins per stage and level 1, preparation, outward motion and
return contribute 452.715, 16.608 and 7.286 µK to 476.609 µK in the
1 mm strip. Superposition assumes frozen mechanics and a linear thermal
model. The dominant term depends on the assumed initial loading.
The original unshifted pairing failure remains.

+160 nm 轨迹的准备、去程、返回各 1 ms。准备段保持初始压力，将首步
端点耗散均匀铺开。其余两段按压力和运动线性插值。在同一换热历史上
分别推进三段热源及总热源。输入按发热阶段计，热浴收热与曝光均温仅
计末 1 ms。每段八格一级积分，1 mm 测区准备、去程和返回分别贡献
452.715、16.608、7.286 µK，总计 476.609 µK。叠加依赖冻结力学和线性
传热，主项依赖准备假设。原无偏置配对失败保留。

#### Order of preparation / 准备次序

`python -m benchmarks.shoe_strip_sequence` starts open with 300 nm
lift and compares a 200 nm move along −y before or after closing.
Each action takes 0.5 ms. Both reach +160 nm at 1 ms, followed by
identical 1 ms outward and return commands. Pressure and relative
motion vary linearly within each mechanical step. The earlier
zero-anchor initialization remains a separate case.

At level 1 and eight bins per ms on one brick, moving before closing
gives zero sampled preparation loss. Moving after closing gives
55.266 nJ. Return-only heat contributes 9.661 versus 7.287 µK to
the exposure. Including previous heat gives 10.702 versus 43.153 µK.
Both paths stay below the synthetic 3.05 µm offset limit. Preparation
changes subsequent shear and heating. No mechanical feedback, actual
pair tracking or convergence claim.

从抬升 300 nm 的全开状态开始，沿 −y 移动 200 nm 和闭合各用 0.5 ms，
互换顺序。1 ms 时两者都到 +160 nm，随后去程、返回各 1 ms 的命令
相同。力学步内压力、相对运动线性插值，保留原零锚点初始化对照。
单砖一级每毫秒八段，先移动后闭合，采样准备耗散为零；先闭合再移动
为 55.266 nJ。仅返回热源贡献 9.661 与 7.287 µK，含余热则为 10.702
与 43.153 µK。两者都在合成 3.05 µm 限值内，但后续剪力和发热改变。
未反馈力学，未追踪真实配对，未证明收敛。

#### Nested thermal restart / 嵌套热重启

`python -m benchmarks.shoe_strip_restart` adds thermal feedback to
the final mechanical restart. Use uniform nested default tetrahedra
and unchanged material. Prolong temperature and old pressure on the
trace. Rebuild the nodal loss at each iteration by material replay.
Use order 4 exchange and endpoint energy balance, including both
opening and closed losses. Each step takes 1 ms. Preparation uses
the original endpoint rule with the +160 nm bias.

At level 0, n=1 → 2 changes heat content by −2.33×10⁻²¹ J at transfer.
The final nodal peak rise is 6.188 µK versus 29.291 µK with n=2
throughout. The three tested schedules have absolute cumulative heat
defect below 10⁻¹⁷ J. This synthetic comparison shows why conservation
alone cannot establish accuracy. No coarsening or changed pairs.

在最后一步力学重启中加入热反馈。均匀嵌套默认剖分、材料不变，插值
温升和旧面压，各次迭代按材料历史重算开离、闭合节点耗散，以四阶
换热和端点热平衡联算。每步 1 ms，准备按 +160 nm 偏置原端点规则。
零级求积 n=1 → 2 转移热量变化 −2.33×10⁻²¹ J，末态节点峰值温升
6.188 µK，全程 n=2 却为 29.291 µK。三组累计热账差均小于 10⁻¹⁷ J，
合成算例仍未证明精度。未处理粗化或更换配对。

#### Crossed restart fields / 重启场交叉对照

`python -m benchmarks.shoe_strip_factor` transfers the old temperature,
signed pressure and trial shear to the terminal grid before replay.
Choose n=1 or 2 temperature by row and n=1 or 2 pressure and shear
by column, solving the final n=2 step each time. Mixed inputs are
deliberately inconsistent sensitivity controls. At level 0 the end
temperature rise averaged over 1 mm increases 8.033 µK. Replacing
temperature alone contributes +8.062 µK, mechanical history alone
−0.029 µK. The change of returned heat, −2.890 nJ, instead comes
mostly from mechanical history. Representing coarse fields on the
fine grid changes integration cells relative to direct overlap
replay. The coarse-history return is 13.923 versus 13.853 nJ there.
Synthetic results remain sensitive to quadrature and prior loading.

重放前将温升、有符号面压和试剪力转至末态网格。行取 n=1、2 温度，
列取 n=1、2 面压及剪力，各自联算 n=2 末步。混合输入特意作为非自洽
敏感性对照。零级时 1 mm 末态平均温升增加 8.033 µK，单换温度贡献
+8.062 µK，单换力学历史 −0.029 µK。返热变化 −2.890 nJ 则主要来自
力学历史。先把粗场表示在细网格上会改变积分分片，粗历史返热为
13.923 nJ，直接求交重放为 13.853 nJ。合成结果仍受求积和此前加载影响。

#### Cyclic vertex ordering / 顶点循环排列

Set `canonical=True` in `contact_replay.remesh` to rotate each input
face and overlap triangle to the lexicographically first vertex in
the shared chart. This fixes the fan triangulation for cyclic changes
of face indices. Keep the original ordering by default for replay.
The rule depends on the chart and cannot establish quadrature accuracy.

`python -m benchmarks.shoe_strip_chart` freezes the n=2 endpoint
and supplies n=1 history directly or interpolated to the n=2 trace.
With three opposite cyclic shifts of old and new faces, the combined
range at level 0 is 13.943–14.126 nJ. Canonical ordering gives
14.038 nJ in all six cases, changing to 14.971 nJ at level 1.
Synthetic fixed-pair control only. No rebalancing after changing
the history or ordering.

启用 canonical 后，将两网格输入面和交叠三角形循环排列至公共坐标中
字典序最小的顶点开头，固定扇形剖分。默认仍保留原顺序。冻结 n=2 末态，
n=1 历史直接求交或先插值到细面，旧、新面反向循环三种排列。零级六组
耗散范围 13.943–14.126 nJ，统一顺序后均为 14.038 nJ，一级则为
14.971 nJ。规则依赖坐标选择，不能证明积分精度。合成固定配对，未
按新历史或顶点顺序重平衡。

#### Equal-count quadrature / 等点数求积

At level zero set `duffy_order=n` (integer ≥2) in
`contact_front.integrate` or `contact_replay.remesh` to average
Gauss integration over the three apex choices. Each clipped triangle
uses 3n² weighted points. The default subdivision rule is unchanged.

`python -m benchmarks.shoe_strip_duffy` compares both rules on the
same canonical replay with the n=2 endpoint frozen. At 12, 48 and
192 points per piece, Duffy minus subdivision loss is −0.6844,
−0.0066 and +0.0036 nJ. At 192 points the y force still differs by
−0.221 mN. Equal point counts need not give equal runtime or accuracy.
These are synthetic comparisons sharing a contact law and clipping.

零级设 duffy_order 为至少 2 的整数 n，按三顶点轮换求平均，每片 3n²
个带权点，默认细分规则不变。冻结 n=2 末态并统一顶点顺序，每片
12、48、192 点时 Duffy 减细分耗散为 −0.6844、−0.0066、+0.0036 nJ。
192 点时 y 力仍差 −0.221 mN。相同点数不保证同耗时或精度。
合成对照共用接触定律与裁切。

#### Matched gate after transfer / 转移后同窗曝光

`python -m benchmarks.shoe_strip_gate` freezes the n=2 final
displacement and replaces the prior temperature (row) or pressure
and trial history (column) from n=1 to n=2. Prolong the coarse fields.
Replay both histories on the union of their zero-pressure cuts,
including the terminal cut. Use common thermal bins for the last
1 ms, pressure-dependent exchange, backward Euler conduction and
trapezoidal time averaging of the same 1 mm face strip.

Eight bins and 1080 points give 3.7812 and 11.8409 µK on the
diagonal. The +8.05974 µK change includes +8.07030 µK from
temperature, −10.594 nK from mechanical history and +0.033 nK
interaction. With 270 points and four then eight bins the total
changes are +8.06044 and +8.06075 µK. The y force under the two
histories differs from the frozen equilibrium by +7.685 and
−8.671 mN at 1080 points. These synthetic contrasts include prior
mesh and load differences. They do not measure interpolation alone
or establish an error bound. Off-diagonal cases are diagnostic.

冻结 n=2 末态位移，按行将旧温升从 n=1 换为 n=2，按列替换压力和试
剪力历史。先插值粗场，按两历史与末态零压线并集分片，末 1 ms 同一
热分段、随压换热、体内后向欧拉，1 mm 固定测区梯形曝光平均。
八段 1080 点对角为 3.7812 与 11.8409 µK。总变化 +8.05974 µK，温度
贡献 +8.07030 µK，力学历史 −10.594 nK，交互 +0.033 nK。270 点四段、
八段总变化 +8.06044、+8.06075 µK。1080 点两历史 y 力相对冻结平衡
分别差 +7.685 和 −8.671 mN。非对角仅作诊断，合成差异含先前网格与
载荷影响，未隔离纯插值误差，未给出误差上界。

#### Round trip / 同源往返

`python -m benchmarks.shoe_strip_roundtrip` uses only one n=2
trajectory. Coarsen prior temperatures to n=1 by capacity averaging
and sample pressure and trial shear at shared vertices. Prolong back
to n=2. Compare original and transferred histories by row (thermal)
and column (mechanical) in the same final 1 ms and 1 mm gate.

With eight bins and 1008 common points, the exposure falls from
11.8410 to 3.3811 µK despite a coarse heat defect below 10⁻²⁰ J.
The thermal contribution is −8.45968 µK, the mechanical contribution
−0.182 nK and the interaction −0.007 nK. The y force differs from the
frozen endpoint by −8.720 and −8.422 mN. This isolates a compression
experiment, with no rebalancing or continuous accuracy guarantee.

只用一条 n=2 轨迹。旧温升按热容加权平均至 n=1，压力和试剪力取共有
顶点值，再插值回 n=2。行按温度、列按力学，比较原场与往返场，末
1 ms、1 mm 同窗。八段 1008 点曝光从 11.8410 降至 3.3811 µK，尽管
粗化热账差小于 10⁻²⁰ J。温度贡献 −8.45968 µK，力学 −0.182 nK，
交互 −0.007 nK。两组 y 力相对冻结末态差 −8.720 与 −8.422 mN。
合成压缩试验未重平衡，无连续精度保证。

In `benchmarks.shoe_strip_roundtrip`, use
`compare(bins=8, level=1, projection=True)` to replace averaging with
[capacity projection](mesh.md). Exposure becomes 5.7615 µK. The minimum
returned rise is −1.2458 µK despite the coarse energy defect of only
−6.35×10⁻²² J. Keep the undershoot visible. Preserving linear fields
does not recover the localized heating or guarantee positivity.

改用上述热容加权投影后，曝光为 5.7615 µK，粗化热量差仅
−6.35×10⁻²² J，但返回温升最低达 −1.2458 µK。保留此下冲。
再现线性场不能恢复局部热斑，也不保证非负。

#### Restart after compression / 往返后重平衡

`python -m benchmarks.shoe_strip_rebalance` keeps the original first
two 1 ms ramps on n=2 and restarts the last 1 ms on the same mesh.
Compare the unchanged history with the two round trips above. Replay
traction history on the material chart and iterate the final elastic,
friction and thermal equations for each case. Report the **endpoint**
mean rise over the 1 mm strip. This uses one implicit thermal step
with order-four interval exchange and level-zero contact quadrature.
The gate above uses a different time and space rule. The force residual
here checks equilibrium only for this discrete restart. Earlier
compressed states are not re-equilibrated.

The original, averaged and projected endpoints are 11.9072, 3.4553
and 5.8341 µK. All three residuals are below 0.077 nN per free
component. The projected minimum is still −1.2450 µK. The projection
changes the y force by +90.6 µN relative to the uncompressed restart.

前两段各 1 ms，用同一 n=2 轨迹。原场、平均往返、投影往返分别在
同一细网格重启末段 1 ms，按材料坐标回放摩擦历史，迭代弹性、接触
与温度。隐式单热步，区间换热四阶，接触求积层级为零。1 mm 测区
**末点**均温升分别为 11.9072、3.4553、5.8341 µK，三组自由分量残差
均低于 0.077 nN。投影最低温升仍有 −1.2450 µK，y 力较原场增加
90.6 µN。此处仅重平衡离散末步，未重算压缩后的准备步，与上节
曝光计算采用不同时空求积，不能据此认定冻结场偏差已消失。

Vary `benchmarks.shoe_strip_rebalance.compare(depth=d)` at fixed 2×2
contact cells. Through the 20 mm thickness use d uniform bricks, and
d/2 for the intermediate coarse field. The ratio fine/coarse on the
face must divide d so that both grids share the same P1 refinement.
Both mechanical and thermal volume meshes change, including preparation.

固定接触面 2×2 单元，在 20 mm 厚度上均分 d 层，中间粗场 d/2 层。
为保持 P1 嵌套，面内细粗比例须整除 d。准备和重启的热学、力学
体网格一起改变。表中列出末点测区温升和投影相对原场的 y 力差。

| d | Original 原场 µK | Averaged 平均 µK | Projected 投影 µK | ΔFy µN |
|---|---:|---:|---:|---:|
| 2 | 11.9072 | 3.4553 | 5.8341 | +90.6 |
| 4 | 21.5832 | 6.2615 | 10.4215 | −73.8 |
| 8 | 40.8432 | 11.8978 | 19.7925 | −135.9 |

The force shift changes sign. Even 2.5 mm bricks are thick compared
with √(αΔt) = 0.1 mm at α = 10⁻⁵ m²/s. The minimum projected endpoint
at d=8 is −3.0700 µK. Neither the temperature nor force shift is resolved.

力差出现换号。热扩散率 10⁻⁵ m²/s、步长 1 ms 时扩散长度仅 0.1 mm，
八层时每层仍厚达 2.5 mm，投影末点最低温升为 −3.0700 µK。温升与
力差均未收敛。

#### Timed partner exchanges / 定时变配对

`os_physics.shear_memory.pair_history` takes two rows of initial
extensions and stiffnesses in material order, a shared relaxation time
and chronological intervals. Each interval has `duration_s` and three
lists in A order. `partner` is a permutation of zero-based B indices,
`travel_m` gives signed relative travel and `cap_Pa` gives the Coulomb
cap or None for separation. Both bedding states and viscous losses
follow their material pads. Interface work and loss use the current
pair. Averages divide by the total nominal area on one side. The
instantaneous switch itself does no work in this idealized scalar
model. No geometric search, impact or finite sliding solution is implied.

`python -m benchmarks.shear_exchange` repeats the two-pad experiment
with 0.25 ms separation and delays the prescribed switch into the 6 ms
return. At delays of 0, 1, 3 and 6 ms (unchanged), mean return friction
is 0.43187, 0.37305, 0.17894 and 0.10671 J/m². Bulk loss drops to
0.28779 J/m² at 3 ms then rises to 0.32052 J/m² without exchange.

两侧等面积垫块分别按材料顺序给出初始伸长、刚度和共同松弛时间。
每段给时长及按 A 排列的 B 零基编号置换、相对位移和摩擦上限
（分离取 None）。伸长和黏性损耗按材料跟踪，界面功和摩擦损耗按
当段配对计，按单侧名义总面积求平均。标量模型假设瞬时换对本身
无额外功，未求几何配对、冲击或实际有限滑移。

双垫块分离 0.25 ms 后回程 6 ms。交换延迟 0、1、3、6 ms（不交换）
时，平均回程摩擦耗散分别为 0.43187、0.37305、0.17894、0.10671 J/m²。
体内损耗在 3 ms 降到 0.28779 J/m²，不交换时回升到 0.32052 J/m²。

#### Independent thermal grid / 独立热网格

`benchmarks.shoe_strip_graded.compare` repeats the two preparation
orders above with fixed mechanical paths. Pass `slide_first=True` for
translation before closure. The thermal mesh uses `divisions*refinement`
bricks per lateral axis and d bricks through 20 mm, with distances
20(j/d)ᵖ mm from the contact face (`power` p, default 2). Keep material
quadrature points fixed while moving the thermal nodes. Deposit their
heat with P1 weights, interpolate signed pressure on the refined face
and check total heat each bin. Use backward Euler conduction, interval
exchange, insulated remaining faces and a trapezoidal mean on the last
1 ms over the first 1 mm in y. Bath and storage cover all 3 ms.

按上述两种准备次序冻结力学路径，先平移取 `slide_first=True`。
热网格面内各轴 `divisions*refinement` 份，厚度 d 层，距接触面
20(j/d)ᵖ mm，默认 p=2。材料求积点固定，热量按一次形函数分配，
有符号压力插值到加密面，每格核对输入热量。后向欧拉导热、区间
换热，其余面绝热。y 起始 1 mm 测区末 1 ms 用梯形曝光，热浴与
储热按全部 3 ms 计。

For one mechanical brick, `bins=8, level=1, depths=(32,)` and
`refinement` 1, 2, 4 and 8, translation first gives 1.989, 3.510,
5.745 and 7.675 µK. Closure first gives 11.238, 18.976, 28.352 and
36.235 µK. All energy residuals are below 4×10⁻²² J. The 8×8 lateral
spacing (1.25 mm) still exceeds the gate width. Differences with the
half-space results above also include thermal time integration, source
sampling relative to the thermal grid and the bath representation.

单力学砖，一级求积，每毫秒八段，厚度 32 层。面内各轴 1、2、4、
8 份时，先平移得 1.989、3.510、5.745、7.675 µK，先闭合得 11.238、
18.976、28.352、36.235 µK，热账残差均低于 4×10⁻²² J。面内八份时
间距 1.25 mm 仍大于测区宽度。与半空间法之差还含热时间积分、热源
采样相对热网格的分布和热浴表示差异，未给出收敛界。

For local refinement pass `refinement=8` and
`fractions=[0,.025,.05,.075,.1,.15,.25,.5,1]`. Repeat these splits
in both directions of every mechanical contact cell. This preserves
the original cell diagonals, hence the signed pressure trace. Integrate
the clipped strip using physical triangle areas. With one mechanical
brick the 1 mm gate now spans four intervals. Resolution outside the
gate changes too, including the z direction.

面内局部细分可用上述参数。每个力学接触格在两个方向重复相同分割，
保留原格对角线及有符号压力迹。测区裁剪按物理三角形面积加权。
单力学砖上 1 mm 测区内现有四格。测区外及 z 方向网格也有改变。

At 32 layers and eight bins/ms, level 1 gives 9.384 and 42.409 µK
(translation first and closure first). Level 2 gives 9.044 and
42.396 µK. The two orders have different sensitivity to the source
quadrature. Neither difference is a bound.

32 层，每毫秒八段，先平移与先闭合在一级求积时为 9.384 与
42.409 µK，二级时为 9.044 与 42.396 µK。两种次序对热源求积
敏感性不同，差值均非误差界。

Set `thermal_quadrature=True` to interpolate every signed pressure and
zero-anchor trial vector onto the nested thermal triangles **before**
the Coulomb replay. This resolves the thermal shape function breaks
in deposition. With four bins/ms, level zero, 16 layers,
`refinement=4, fractions=[0,.05,.1,.3,1]`, changing from the mechanical
to the thermal face rule changes the two exposures from 6.902 and
38.243 µK to 7.450 and 37.218 µK. The first path's return input also
changes from 15.551 to 17.792 nJ. Both results use the same frozen
mechanical traces. The two quadratures sample different material points
and need not produce the same energy.

使用 `thermal_quadrature=True` 时，先把各段有符号压力和零锚点试剪力
插值到嵌套热面，再分片回放摩擦，使热形函数折线落在求积片边缘。
每毫秒四段、零级、16 层、上述四份划分，从力学面求积换成热面求积，
两曝光由 6.902、38.243 变为 7.450、37.218 µK。先平移的回程输入从
15.551 变为 17.792 nJ。冻结力学迹相同，但取样材料点不同，积分总热量
也会改变，不能据此认定后者已收敛。

Keep friction `bins` per ms fixed and choose `heat_substeps` equal
thermal steps within each bin. Spread that bin's nodal energy evenly,
interpolate pressure and reintegrate the bath each substep. Set
`theta` in [0,1] for the new endpoint weight of bulk conduction.
The default 1 is backward Euler and 0.5 uses trapezoidal conduction.
This weight does not change the interval exchange formula. Smaller
weights may require shorter steps for stability. Check extrema at all
step ends, including negative rises, separately from heat conservation.

固定每毫秒摩擦分段数 `bins`，每段热步数取 `heat_substeps`，等分
该段节点能量，插值压力，每小步重算区间换热。体导热新端点权重
`theta` 可取 0 到 1，默认 1 为后向欧拉，0.5 为梯形法，区间换热
公式不变。小权重可能需缩短时间步以保持稳定。除热账外，还应检查
所有步末的极值，保留负温升。

For translation first with the preceding thermal face rule, use
`(bins, heat_substeps, theta)` = (4,1,1), (4,4,1), (4,4,0.5) and
(16,1,0.5). Exposure is 7.450, 8.374, 8.713 and 8.666 µK. The last
two have the same 16 thermal steps/ms and 17.792 nJ return heat but
the peak rises from 59.19 to 64.65 µK. All cases show undershoots
(−22 to −27 nK) despite heat defects below 10⁻²² J.

上节热面求积先平移，按以上四种设置，曝光分别 7.450、8.374、
8.713、8.666 µK。末两组每毫秒同为 16 热步，回程发热均为
17.792 nJ，但峰值由 59.19 增至 64.65 µK。各组热账差虽低于
10⁻²² J，仍均有负温升（约 −22 至 −27 nK）。

`minimum_node` records the local heat budget at the first sampled
minimum. In the (4,1,1) case, node 186 at (20,0,1) mm falls from
−13.73 to −22.47 nK at 2.25 ms. No heat is deposited there. Conduction
supplies 0.216 pJ but the consistent boundary matrix removes 0.287 pJ
through its coupling to other nodal temperatures. The storage change
is −0.071 pJ. This is a discrete nodal budget, not pointwise cooling.

`lump_bath=True` replaces each symmetric interval exchange matrix by
its diagonal of row sums. This preserves total exchange for prescribed
temperatures and the nodal response to a constant field. Solved fields
change. Here the minimum becomes zero and exposure changes from
7.4501 to 7.4472 µK. This comparison neither clips the solution nor
establishes general positivity.

`minimum_node` 记录首次达到最低采样值时的节点热账。上例 (4,1,1)
在 2.25 ms，186 号节点 (20,0,1) mm 从 −13.73 降到 −22.47 nK。
本地无热源，导热流入 0.216 pJ，一致换热矩阵因邻点耦合流出
0.287 pJ，储热变化 −0.071 pJ。这是离散节点热账，不能视作点态冷却。

`lump_bath=True` 将各对称区间换热矩阵按行和集中到对角线。给定温度
的总换热及常温场的各节点响应保持，但求解温度会改变。本例最低为零，
曝光从 7.4501 变为 7.4472 µK。未裁掉负值，未证明一般非负性。

#### Discrete temperature sign / 离散温升符号

`os_physics.contact_heat.positivity(L,R)` checks the two matrices
in L u₁ = R u₀ + q (J/K, rises in K and loads in J). Require nonpositive
off-diagonals of L, strictly positive row sums of L and nonnegative R.
For u₀,q ≥ 0, any negative minimum of u₁ would give a negative L u₁
in that row. This is a sufficient condition in exact arithmetic. A
failed check leaves the sign unresolved. The benchmark uses assembled
coefficients with no sign tolerance and checks the bin loads separately.
It does not bound roundoff or establish continuum behavior.

`axial_conduction(nodes_m, cells, conductivity_W_mK)` assembles isotropic
P1 tetrahedral conduction in W/K where every tetrahedron has an edge
parallel to each axis. Each directional derivative is an edge difference
divided by its length. The element quadratic form therefore sums
k V (ΔT/length)² over those three edges. This avoids cancellation
in structural zeros. `axial=True` compares against the usual assembly,
then uses the axial matrix for the thermal solve.

对 L u₁ = R u₀ + q，检查 L 非对角非正、行和严格为正、R 逐项非负。
矩阵单位 J/K，温升 K，节点热量 J。旧温升与热源非负时，若新温升有
负最小值，对应行左端必为负，矛盾。这只是精确算术充分条件。按装配
数值直接检查，不设符号容差，另查热源。未过则未决，不含舍入或连续域
误差保证。

各四面体沿三个坐标轴各有一条边时，线性温度的方向导数即边温差除以
边长。各向同性导热二次型是三项 k V (ΔT/边长)² 之和。沿轴装配直接
保留结构零。`axial=True` 与常规装配比较后采用沿轴矩阵。

On the translation-first (4,1,1) case the usual assembly can leave
a 1.29×10⁻²⁰ J/K positive off-diagonal in step one. The axial matrix
differs by at most 1.07×10⁻¹⁴ W/K per entry in this run. With that
matrix, consistent exchange fails the sign test in 10 of 12 steps
and retains −22.47 nK. Lumped exchange passes all 12 here with either
1 or 0.5 bulk weight. These results concern this grid and clock only.

先平移 (4,1,1) 算例，常规装配第一步可留 1.29×10⁻²⁰ J/K 的正非
对角项。本次沿轴与常规导热装配逐项之差最大 1.07×10⁻¹⁴ W/K。
沿轴装配时，一致换热 12 步中 10 步未过符号检查，仍有 −22.47 nK；
行和集中换热取体导热权重 1 或 0.5 都过 12 步。仅限此网格与时步。

For axial conduction and lumped exchange, `heat_substeps="auto"`
uses `contact_heat.lumped_substeps` to plan each grid's clock.
Bound pressure by interpolating each vertex's maximum over the path.
P1 weights are nonnegative and each ramp is affine in time, so the
positive part of this envelope bounds the active pressure. Use the
resulting row sums g (W/K). The old temperature basis has mean 1/2.
Thus the old diagonal stays nonnegative in exact arithmetic when
Δt [(1−θ) Hᵢᵢ + gᵢ/2] ≤ Cᵢ. Round the required count up and still
test the assembled signs. This does not target exposure accuracy.

For translation first, two bins/ms, 16 layers, `refinement=2`,
`fractions=[0,.1,1]`, level zero, θ = 0.5 and mechanical face
quadrature, one step per bin fails all six checks despite zero minimum.
Node 16 limits the estimate to two steps per bin, which pass all 12
checks. Exposure changes from 5.990 to 6.348 µK.

沿轴导热及行和集中换热可设 `heat_substeps="auto"`。各顶点取历程
最大压力再插值。一次形函数非负、时间分段仿射，故其正部上界覆盖活动
压力。取所得换热行和 g，旧端点时间基函数平均为 1/2，按上述不等式
令旧端系数对角非负。步数向上取整，仍逐步检验实际矩阵。此准则不控制
曝光误差。

先平移，每毫秒摩擦两段，16 层，面内按上述两份细分，力学面零级求积，
θ = 0.5。每段一热步时最低温升虽为零，六步均未过。16 号节点控制，
每段需两步，12 步均过，曝光由 5.990 变为 6.348 µK。

#### Timing within a friction bin / 摩擦分段内的发热时序

Set `timing=True` for an adjoint replay. Keep all operators and each
bin's nodal energies fixed. In reverse order add the step-end gate
weight to the running adjoint, solve with Lᵀ, read the resulting z on
the heated nodes, then propagate Rᵀz. With zero initial rise, exposure
is the sum of zᵀq over thermal steps. Uniform deposition checks the
forward replay. For `independent_K`, assign each nodal energy to its
lowest or highest coefficient in the bin. For `common_K`, sum the
nodal contributions first and choose one substep per bin. Linearity
also covers arbitrary convex mixtures of those placements.

Use the two-bin case above with four substeps per bin. For translation
first, uniform exposure is 6.374 µK and independent extrema are
2.967–8.913 µK. Closure first gives 29.475 µK and 25.020–33.816 µK.
Separation here is conditional on both frozen histories, the mesh,
the sampled friction energies and this discrete timing uncertainty.
There is no guarantee for unresolved source changes, mechanics or
continuous time.

设 `timing=True`。固定热算子和每段各节点热量。逆序加入步末测区
权重，解 L 转置方程，读取热源节点处的 z，再传回 Rᵀz。初温升为零时，
曝光为各步 zᵀq 之和。等分热量与正向回放核对。各节点独立时，每段
在该节点系数最小或最大处放入热量。共同定时时，先加总节点贡献，
每段再选一个热步。线性也覆盖这些分配的凸组合。

上例每毫秒两段，每段改为四热步。先平移的均匀曝光为 6.374 µK，
独立极值 2.967–8.913 µK，先闭合为 29.475 µK 和 25.020–33.816 µK。
仅在两条冻结轨迹、网格、采样摩擦热量和该离散时序不确定集下分开，
未覆盖其他热源变化、力学误差或连续时间。

#### Spatial redistribution / 热源重新分配

`contact_heat.relocation_profile` keeps heat in each time bin but allows
a fraction of **total** input heat over the trajectory to move anywhere
on the discrete face. For the upper curve choose each node's greatest
substep sensitivity within that bin. Moving a joule gains the difference
between the bin's greatest sensitivity and this local value. There is
no destination capacity constraint. Move origins in descending order
of gain, splitting the last one as needed. The lower curve applies this
argument to the negative objective. Returned profiles interpolate
linearly in the budget fraction. Spatial freedom includes deposition
outside the current contact. It is an uncertainty model with no change
of conductance, pressure or friction work.

`contact_heat.relocation_profile` 保持每段总热量和压力、换热及摩擦功。
允许全程总热量中的一部分在本段内重新分配到面上任意节点。上曲线先取
各节点在本段最大的热步灵敏度。该段全局最大灵敏度减本地值，给出每焦耳
移动收益。目的节点无容量上限，故按收益递减移动，最后一项可部分移动。
下曲线对负目标同理。返回折点间按预算比例线性插值。此不确定集允许
移动到瞬时接触区外，不代表真实传热路径。

`python -m benchmarks.shoe_strip_motion` uses the preceding two-bin
case. Apply the same budget fraction independently to 16.941 and
101.846 nJ for the two preparations. At two, four and eight thermal
steps per bin the minimum closure-first minus translation-first gap
with timing alone is 17.854, 16.107 and 15.017 µK. Exposure ranges
first touch at relocation budgets of 28.94%, 25.91% and 23.96%.
The threshold varies with resolution and is not an acceptance limit.

上例每毫秒两段，两条路径总热量分别为 16.941、101.846 nJ，各自独立
分配相同比例预算。每段两、四、八热步时，仅时序变化下的先闭合减先
平移最小差为 17.854、16.107、15.017 µK。曝光区间初次相接的移动预算
分别为 28.94%、25.91%、23.96%。阈值仍随离散改变，不能作验收线。

With `positions_m` (one distinct planar point per node), charge
energy times Euclidean distance. Divide by total path energy to get
mean distance. For each source and bin, form the upper concave envelope
of attainable sensitivity versus distance up to the first maximum.
Linear pieces represent splitting between destinations. Pool them in
decreasing order of gain per unit cost. Their slopes are locally
decreasing, so this respects every source's piece order. Reverse sign
for the minimum. Distinct-node transport is a discrete relaxation
with no destination capacity or pointwise displacement limit.

`benchmarks.shoe_strip_motion.study(n, distance=True)` with n = 2,
4 and 8 gives first overlap at mean distances 332.09, 293.73 and
267.93 µm respectively. These means measure redistribution of energy,
not physical pad travel. The contrast routine checks both possible
initial orderings and reports null if the intervals never meet.

传入各节点不同的平面坐标 `positions_m` 后，按热量乘欧氏距离计费，
除以路径总热量得平均距离。每个热源在各段内按距离与可达灵敏度作上凹
包络，止于首次最大值。线段代表在两个目的点间分配。各原点斜率递减，
故全局按单位费用收益递减选取仍保持各原点的顺序。最小值反号求解。
未设目的点容量或逐点位移限值。每段两、四、八步时，曝光首次相接的
平均距离为 332.09、293.73、267.93 µm。该距离描述热量重新分配，
不能解释为垫块实际行程。检查两种初始顺序，始终分开时返回空值。

`relocation_profile(..., support=mask)` restricts both timing and
destinations by a Boolean array shaped like the sensitivities. Each
positive source must have an admissible substep. In the strip study
`supported` admits a nodal basis function when any adjacent triangle
has positive pressure at any vertex at either end of that thermal step.
This checks for contact over some area and time under the prescribed
affine ramps, even for nodes on the open side. It permits heating an
entire node without the other nodal shares of the same contact point.

At four steps per bin 142 and 166 of 216 node-step pairs remain.
First overlap moves from 25.90565% to 25.90593%. The distance result
stays at 293.73 µm. Keep both relaxations separate from actual friction
heat distributions and from the material pairing check.

布尔掩码与灵敏度数组同形，限制时间及目的节点。正输入至少有一个可用
热步，否则未决。若相邻三角形在热步任一端点有任一顶点压力为正，
则该节点的基函数在本步有接触支撑，即使节点本身开离。此条件仍可把
热量集中到单一节点，未强制同一接触点的其余形函数分配。

每段四步时，两路径分别保留 216 个节点与热步组合中的 142、166 个。
首次重叠由 25.90565% 变为 25.90593%，平均距离仍为 293.73 µm。
两种松弛都未验证实际摩擦发热或材料配对。

### Heat on a moving triangular patch / 三角面上的移动热源

`os_physics.contact_track.trace(nodes_m, faces, path_m, power_W, duration_s)`
takes a conforming, nonoverlapping P1 triangulation in planar material
coordinates, two endpoint positions and two endpoint powers. For uniform
travel and linear power it splits at edge crossings and integrates the
quadratic power × shape function by two-point Gauss quadrature. A shared
edge uses one incident face. Inspect `segments` (null face off mesh),
`nodal_J` and `uncovered_J`. Supply the power allocated to this side.
Use well-conditioned triangles. Near-edge classifications are floating
point. No friction law, feedback or unique partner history is inferred.

平面材料坐标下输入无重叠共形三角网格、两端点和分给该侧的两端功率。
按匀速直线和线性功率在跨边处分段，用两点高斯积分联动同一点的形函数，
共边仅计一次。检查分段面号、节点焦耳与未覆盖焦耳，越界面号为空。
三角形应良态，近边判定受浮点影响。未推断摩擦本构、热反馈或唯一配对历史。
复算 / Reproduce with `PYTHONPATH=.:tests python -m unittest test_contact_track`.

`python -m benchmarks.shoe_strip_track` replays the last 1 ms of the
synthetic rocking stroke. In the linearized platen chart the position is
the shoe material coordinate minus trial shear divided by tangential
stiffness. Assign all loss to the platen, uniformly within each bin's
positive-pressure interval. Compare against freezing each point at the
start of the millisecond. A deliberate seam at 151.3 µm probes crossing.
`crossing_bins` counts point-bins with heat spanning multiple triangles,
so it can drop if the point crosses before dissipation begins. Inspect
uncovered joules including roundoff gaps. The shoe retains its own history.
The original pairing limit is exceeded. No two-body equilibrium is claimed.

合成摇摆路径末 1 ms，在小转动承接面坐标下由垫块材料坐标减试切应力除以
切向刚度，得到对侧位置。全部耗散分给承接面，每格正压段内均匀分配，
与冻结在该毫秒起点对照。刻意在 151.3 µm 设边探查跨面。1、4、16 格
的末累计节点热量差一范数约 2.78、4.83、4.99 pJ。仅计发热且跨面的
点与时格组合，若发热前已跨边则不计。保留浮点窄缝的未覆盖热量。
垫块保留单侧历史，原配对超限仍在，未求双体平衡。

`os_physics.contact_track.exchange(nodes_m, faces, path_m, conductance_W_K, duration_s)`
uses the same track and a pair of nonnegative conductances. For nodal
temperatures changing linearly during the step, ordered as one shoe point
then all platen nodes, it returns sparse matrices A, B (J/K) and uncovered
conductance-time (J/K). Outward heat is A T₀ + B T₁. Each covered piece
integrates the jump outer product with three Gauss points, exact through
the quartic time integrand. A prescribed track allows heat flow both ways.
No thermal expansion update is included. The time scheme does not ensure
positive temperatures for arbitrary steps.

同一轨迹给两端非负热导，温度按垫块一点、承接面各节点排列。步内节点温度
线性，返回起末两稀疏矩阵与未覆盖热导时间积分，单位均为 J/K。两矩阵分别
乘起末温度相加得到流出热量。分片三点高斯积分覆盖时间四次项。允许双向
换热，轨迹给定，未更新热膨胀，任意步长不保证保正。
`PYTHONPATH=.:tests python -m unittest test_track_exchange`

`python -m benchmarks.platen_feedback` slides a lumped 0.01 J/K shoe
at 80 mm/s over an insulated 10 × 10 × 1 mm thin P1 plate (10 W/m/K,
1 MJ/m³/K). All temperatures are rises. A synthetic 10 N preload grows
by 2 N/K of shoe rise. Kinetic friction 0.2, equal heat shares and
conductance 0.001 W/K per N couple both temperatures to load during
each step. Use `run(4, 8, 0., return_stroke=True)` for the constant
load control (32 mJ). Only a bracketed positive load is sought, with
no uniqueness guarantee. Retain unresolved steps. Normal elastic work,
stick, wear and finite patch regularization are omitted.

绝热薄板 10 × 10 × 1 mm，导热率 10 W/(m K)、体热容 1 MJ/(m³ K)，
垫块热容 0.01 J/K。合成全滑移 80 mm/s，预紧 10 N 随垫块温升每 K
加 2 N，摩擦系数 0.2，热平分，热导每 N 为 0.001 W/K。输出均为温升。
仅取括区正载荷根，未证明唯一性。无正根括区保留未决。忽略法向弹性功、
粘着、磨损及有限面积正则化。固定 16 步，面内 2、4、8 等分末载荷
11.655、11.663、11.720 N，板峰升温 0.158、0.222、0.707 K。
点源峰值对网格敏感，不能外推连续体。

`python -m benchmarks.platen_patch` uses the same shoe temperature with
a translating uniform 2 mm square footprint. Tensor Gauss weights divide
both friction power and conductance. Order one is the point control.
At 8 cells per side and 16 steps, orders 3, 5, 7 yield final plate
maxima 0.503, 0.488, 0.484 K. Crossing element boundaries makes spatial
quadrature approximate. No continuum error bound follows.

保持垫块均温，2 mm 方形匀压面以张量高斯权重同时分配热功率和热导。
一阶退化为点源。每边 8 格、16 步，3、5、7 阶板末峰升温约为
0.503、0.488、0.484 K。面内积分跨单元边界仍有误差，无连续域误差界。

`python -m benchmarks.platen_clip` independently clips the fully covered
horizontal square stroke against each triangle. Split at vertex and
corner events. Polygon vertices then vary linearly, area is quadratic,
and two shape factors and two time hats raise the degree to at most six.
Use four Gauss points per interval and exact triangle second moments.
The coverage check rejects missing area above roundoff tolerance.

独立切分全覆盖水平行程。按顶点、角点事件分时，交多边形顶点线性移动，
面积二次，乘两形函数与两时间基函数后至多六次。每段四点高斯与三角形
二次矩积分，覆盖检查超容差即中断。8 格 16 步末峰 0.481131 K，
比 7 阶张量对照低约 2.71 mK。32 步为 0.480631 K，空间误差仍未决。

`python -m benchmarks.platen_window` integrates the P1 field on a fixed
1 mm square centred at (9, 3.7) mm. Average the linear temperature
interpolant over the 25 ms before reversal and separately over the next
25 ms on a return stroke. With 16 steps per stroke and 4, 8, 12 cells
per side, outward readings are 85.25, 109.64, 107.98 mK. The grid trend
changes direction. At 12 cells, halving the step from 12.5 to 6.25 ms
still shifts the result by −6.34 mK.

固定测区中心 (9, 3.7) mm，边长 1 mm，逐面裁切积分。按步内线性温度
分别平均反向前后 25 ms。每行程 16 步、每边 4、8、12 格时去程读数
85.25、109.64、107.98 mK，空间趋势换向。12 格将步长从 12.5 减至
6.25 ms 仍变 −6.34 mK。8 格 16 步回程 422.67 mK，未确认联合收敛。

`python -m benchmarks.platen_cosine` repeats the insulated 2 mm footprint
and 1 mm sensor with normalized cosine modes per axis from zero through n.
Analytic footprint means and product integrals retain local two-way exchange.
DOP853 integrates temperature, work and sensor exposure with a step boundary
at reversal. For n = 16, 32, 48 the outward averages are 101.07, 100.54,
100.69 mK. At n = 48 the return is 489.72 mK. Oscillatory truncation
error remains. Compare the same windows, not nodal maxima.

绝热薄板各轴取 0 至 n 阶归一化余弦，解析积分移动热面内各模态与模态乘积，
保留局部双向换热。DOP853 分段同时积分温度、功与测区曝光，反向处分步。
16、32、48 阶去程 101.07、100.54、100.69 mK，48 阶回程 489.72 mK。
截断差仍有振荡，仅对照相同时窗和测区，不作为连续域认证。

`python -m benchmarks.platen_clock` repeats each fixed mesh with DOP853,
instantaneous clipping and triangle edge midpoint products. Subtract
this reading from the fixed-step result, then compare adaptive P1 with
the adaptive 32-mode-index reference. The latter difference includes
modal truncation and time integration residuals. Neither is an error bound.

同网格用 DOP853 与瞬时切分、三角形边中点积矩对照。8 格每程 16 步，
固定步减自适应去、回程分别 +1.728、−2.456 mK。自适应 P1 再减最高
32 阶余弦读数分别 +7.372、−64.418 mK。后项仍含模态截断及时间积分
残差，均非误差界。

### Moving restraints · 移动约束

Each step accepts optional `prescribed_m` pairs [fixed DOF, absolute
metres], unique per step, zero if omitted. Incompatible with rail and
checkpoint. For named restraints, area-averaged relative displacement
and reactions see [staged clamping](mesh.md#staged-clamping--分步夹紧).

每步 prescribed_m 可列出 [已固定自由度, 绝对位移米]，每项仅一次，省略即归零。
不可与 rail 或 checkpoint 联用。具名支承、平均位移差和反力见上述分步夹紧。

## Tagged assembly modes / 带标签装配的工作点模态

```sh
os-physics --run-example analysis/mount_modes --fields vibration/frequency_Hz,vibration/tie_extension_m
os-physics --example analysis/mount_modes > mount.json
os-physics --analysis import_contact mount.json --fields vibration/blocked,result/history/1/state
```

Add positive rho_kg_m3 to each material and vibration with a zero-based
stage and mode count. The synthetic second thermal stage gives about 5502 Hz
for the first mode. The dense solve uses consistent linear tetrahedral mass,
fixed support increments, distributed foundation springs and the converged
small-motion branch. Closed samples contribute normal stiffness. Sticking
samples also contribute tangential stiffness unless frictionless. Taut links
contribute axial stiffness after thermal expansion. Open samples and slack
links contribute none. Temperature, pairing and axes stay fixed. This omits
initial-stress geometric stiffness, link mass and thermal dynamics. Frequency
can remain unchanged across different loads on the same branch.

The output includes mass-normalized modes (mode, node, xyz in kg^-1/2)
and maximum absolute free residual per mode (N per m sqrt(kg)).
A zero effective gap, a frictional sample sliding or at its limit, or a tie at
zero extension suppresses modes. Inspect blocked indices alongside the
stage equilibrium. Near switches compare the margins to numerical errors
and anticipated motion. No positive finite vibration amplitude is implied.

各材料给正密度 rho_kg_m3，vibration 指定从零起的 stage 和模态数 count。
合成热历程第二步首频约 5502 Hz。采用线性四面体一致质量、固定支点增量、
弹性地基和收敛状态下的切线刚度，稠密求解。闭合点计法向，黏着点另计切向，
无摩擦时不计切向。扣除热伸长后拉紧的连接计轴向刚度。开离和松弛时不计。
温度、配对、轴向冻结，忽略初应力几何刚度、连接质量与动态热反馈。
同一分支内载荷变化可以不改变频率。振型按质量归一，顺序为模态、节点、xyz。
零有效间隙、摩擦滑移或达到极限、连接刚好松弛时查 blocked 索引，保留静力
结果并停止模态计算。接近切换时需核对余量、数值误差及实际振幅。

### Follow fixed rays as the mount bends / 变形后重求入射位置

```sh
os-physics --run-example workflow/tracked_scan --fields steps/mount/fields/case/metadata/retrace,steps/detector/fields/samples/1/reading_rad
```

For import_contact supply retrace with directions (unit vector in the
assembly frame per beam), positive upstream_m and tolerance_W. Each
parallel ray starts upstream of its registered reference point. Re-solve
the whole contact and heat history from its original initial conditions,
intersect the first forward triangle of the selected deformed patch at
each stage end, and redistribute the **same** absorbed watts by its P1
weights. Preserve other heaters. Stop when every illuminated beam-stage
has L1 nodal load change at most tolerance_W before relaxation
(default 1, allowed (0,1]). A miss or exhausted max_iterations (default
20) fails the solve. The output case replays the last applied loads.
To recompute feedback after edits, rerun the original analysis or workflow.
Beam calculation maps describe the initial reference. See retrace for
actual applied and target loads, ray hits and convergence. No occlusion,
angle-dependent absorptance or within-step motion. The fixed point may
depend on initialization. Use shorter stages for rapidly moving parts.

合成例在装配坐标系沿 (0.8,0.6,0) 入射，各束从原登记点上游
upstream_m 处出发。每轮从原始初态重算热接触全历程，按步末变形
面首个正向交点的重心权重重分原吸收功率，保留其他加热器。每束每步
松弛前节点功率差绝对值之和都不超过 tolerance_W 才接受。漏点或
超迭代次数报错。示例三轮收敛，3 s 双轴约 −3.389、2.390 µrad。
原映射保留在 beams，实际载荷、目标及收敛见 retrace。输出 case
只复算末轮载荷，改参数请重跑原分析或流程。不含遮挡、吸收率变化
及步内运动，可能依赖初态。快速运动应缩短步长。

### Forced response at preload / 预紧下的受迫响应

```sh
os-physics --run-example analysis/mount_modes --fields vibration/harmonic/responses/1/branch,vibration/harmonic/responses/2/contact_switch_samples
```

Optional vibration.harmonic takes drive_Hz, relative mass damping mass_per_s,
real face loads in the stage loads syntax and common base_m_s2 (optional
base_imag_m_s2). The solve uses **all** free modes independent of the number
of returned shapes. Read real and imaginary increments with exp(+iωt).
At zero frequency use a constant acceleration in the moving frame.
Add increments to the selected static fields once. reaction is the fixed
constraint force on the structure, foundation the spring force, drag the
distributed damping force. Their sum plus applied loads balances absolute
inertia. Node order matches case.structure.nodes_m.

Inspect branch first. In this synthetic example 5000 Hz is within the
linear branch, while 5502 Hz would switch contact. The latter is a trial
solution only. Scalar gap and tie checks use sinusoid amplitudes. Friction
uses a sufficient lower bound from the complex shear norm and minimum
pressure. A witnessed limit at 0, 90, 180 or 270 degrees gives switch,
a nonpositive bound without a witness gives unresolved. At DC this also
tests reversal, so within is conservative for a single steady increment.
No post-switch solution is computed.

vibration.harmonic 支持频率列表 drive_Hz、相对速度质量阻尼 mass_per_s，
与静载格式相同的实部面力 loads 和共同基座加速度 base_m_s2（虚部可选
base_imag_m_s2）。全自由模态求解，不受输出振型数影响。按 exp(+iωt)
读实虚部，零频表示随动系恒加速度。增量与选定静态场只叠加一次。
reaction 为固定约束施力，foundation 为地基力，drag 为分布阻尼力，
三者加外力平衡绝对惯性。先看 branch。合成例 5000 Hz 在分支内，5502 Hz
预测切换，只能查看试算场。间隙和连接用振幅检查，摩擦用最小压力和
复剪力范数给出充分界。四个直角相位任一达到极限报 switch，界不充分又
未见越限报 unresolved。零频也检查反向，单向静增量下偏保守。未解切换后状态。

### Local absorption feedback / 局部温度对吸收的反馈

```sh
os-physics --run-example workflow/absorbing_scan --fields steps/mount/fields/case/metadata/beams/scan/absorbed_J,steps/mount/fields/case/metadata/retrace/maximum_l1_W
```

Optionally set retrace.absorption by beam name. Supply source, strictly
increasing temperature_K and nonnegative relative_absorption with one
value per knot. The piecewise linear multiplier applies to the original
absorbed watts of each ray at its own end-stage interpolated temperature.
Use the same relative law for every wavelength, polarization and stage
of a given beam. Split beams for distinct laws. Requires audited incident
ray powers. No extrapolation or absorption above incident power.
outgoing_W combines both exits for each target iterate. The initial
Photonics audit remains unchanged. reference_W and reference_J retain
the original schedule, absorbed_W and absorbed_J report applied loads.
The convergence tolerance covers the combined power and position update.

在 retrace.absorption 按束名给来源、严格递增的开尔文温度和非负
相对吸收倍率。依各光线步末交点温度分段线性插值，乘原始吸收功率。
同束各波长、偏振和阶段共用倍率，不同规律请分束。不允许外推、
缺入射光线功率或超过入射功率。outgoing_W 为目标迭代反射与透射
之和，原光学记录不改。reference_J 为原热账，absorbed_J 为实际
施加值。合成例 300 K 起每升温 1 K 增加原吸收量的 2%，八轮后
三步约 0.40753、0.83472、0 J。该曲线无材料标定依据。

### Vibration through branch changes / 跨状态的装配瞬态

```sh
os-physics --run-example analysis/mount_modes --fields vibration/transient/6/changed_samples,vibration/transient/7/tie_tension_N,vibration/transient/10/tie_tension_N
```

Set vibration.transient with times_s increasing from zero, mass_per_s,
optional lists of face loads per instant and optional base_m_s2 triples
per instant. Omit count for a transient alone. The selected static stage
supplies frozen temperatures, tie adjustment, applied loads and anchors.
Start at zero relative displacement increment and velocity. New loads
are **increments**, including at time zero. The clock restarts at the
stage. Implicit Newmark average acceleration solves all free coordinates,
including when modes are blocked. Newton uses endpoint friction, unilateral
normal springs and tension-only ties. The default tolerance_N is 1e-8,
max_iterations 30. Refine times for unresolved steps, transitions and peaks.
No re-pairing or restitution. Thermal feedback is opt-in.

Each sample reports incremental relative motion, loads, reaction and
foundation forces, distributed drag and absolute acceleration. Contact
tractions and tie tensions are **total** values. Compare changed_samples
and changed_ties against the prior saved state. In the synthetic pulse
eight contact samples open at the 12 µs save. The tie is slack at 14 µs
and carries 3.58 N at 20 µs. These are discrete results on a coarse mesh.

vibration.transient 输入从零递增的 times_s、质量阻尼 mass_per_s，可按时刻
给出面力列表 loads 和基座加速度三元组 base_m_s2。只算瞬态可省 count。
从静力工作点重启计时，冻结温度、预紧调节、原载荷，继承摩擦锚点。
相对位移增量与速度从零开始，含首点在内的新载荷均为增量。即使模态
受限也可用 Newmark 平均加速度法逐步求解全自由度，步末更新摩擦、
单向接触与拉紧状态。默认 tolerance_N 为 1e-8，max_iterations 为 30。
输出相对运动、面力、支承及地基力增量、分布阻尼力与绝对加速度。
接触应力和连接张力为总量。changed_samples 和 changed_ties 与上次保存状态
比较。合成粗网格例在 12 微秒保存时八点开离，14 微秒连接松弛，20 微秒
张力约 3.58 N。无重配对或恢复系数，热更新需启用，切换与峰值需细化步长。

### Within-step timing / 步内时刻

```sh
os-physics --run-example analysis/mount_modes --fields vibration/events
```

Each event gives the starting save index (interval), zero-based contact
sample or tie index, transition and mechanical time. Interpolate signed
compression and tie extension with cubic Hermite endpoint displacements
and velocities. Search each monotone piece, including reversals between
equal endpoint states. Interior tangencies are excluded and a saved zero
is inactive. This estimates crossings of the interpolant only. It neither
reintegrates nor locates friction changes. Refine the actual time grid
before using these estimates.

按步端位移与速度三次 Hermite 插值，逐单调段定位接触压缩量与连接伸长
过零，包括同状态两端间的反转。步内相切不计，保存点恰为零按未激活处理。
interval 为左端保存序号，index 为接触采样点或连接序号，均从零计。
合成例首点开离约 10.90 微秒，松弛约 12.58 微秒，恢复拉紧约 19.72 微秒。
仅为机械钟插值估计，未重新积分或定位黏滑，实际判断仍须细化时间步。

### Independently timed supports / 异步支承

```sh
os-physics --run-example analysis/mount_supports --fields vibration/sampled,vibration/observations/optic/history/2
```

Each vibration.transient.supports entry drives the fixed axes of one
[body, group] face with accel_m_s2 triples relative to the common translating
base. Use disjoint constrained DOFs and increasing times_s spanning the
same start and end. The solver inserts every knot, linearly interpolates
nodal forces and all drives and uses average acceleration for support
velocity and displacement from rest. Reactions include consistent mass
coupling at the constrained coordinates. Damping uses velocity relative
to the common base. Each face save retains mechanical time_s and default frozen
thermal_time_s (null without a timed equilibrium). Preload affects contact
and tie state. The stiffness excludes initial stress geometry.

各支承在 vibration.transient.supports 指定 face、独立递增 times_s 和相对
公共平移基座的 accel_m_s2 三分量。仅驱动该面的固定轴，受控自由度
不可重叠。首尾须一致，按全部时钟并集线性插值节点力与驱动。从静止
用平均加速度积分支承速度与位移，反力包含一致质量耦合，阻尼按相对
公共基座的速度。合成例两支承在 20 微秒末速度分别为 ±0.3 m/s。
观测保留机械 time_s 与默认冻结的 thermal_time_s（无热时刻时为空）。
预紧影响接触和连接状态，未计初应力几何刚度。

### Pulse heat and preload / 动态摩擦热与预紧

```sh
os-physics --run-example analysis/mount_supports --fields vibration/transient/8/heat,vibration/transient/9/thermal_time_s
```

To advance the thermal clock from a timed preload, set
vibration.transient.heat.friction_heat_to_faces to one fraction in [0,1]
per pair for side a. Side b receives the remainder. Remove heat to freeze
temperature. The selected stage's nodal powers stay on, including any
previously traced illumination. Backward Euler uses endpoint contact
conductance, tie conduction and friction work (area × endpoint shear
magnitude × sliding anchor travel). Each iteration restarts from the same
old temperature and anchors. Update thermal strains, tie expansion and
stress, accepting when the maximum temperature mismatch is at most
tolerance_K (default 1e-9) within max_coupling passes (20). Inspect
mismatch_K and newton_iterations on each step. Modal and harmonic results
still use the initial equilibrium. Event interpolation treats the change
in thermal tie length as a smooth step with zero endpoint slopes.

在有时钟的热预紧后启用 vibration.transient.heat，按接触对顺序给
friction_heat_to_faces（a 侧比例，b 侧分余量）。删去 heat 即冻结温场。
所选步节点功率持续，包括已追迹照明。按步末接触热导、连接热导和
摩擦功（面积 × 步末切应力幅值 × 滑动锚点行程）隐式后退欧拉求温。
每轮从同一旧温度与锚点出发，更新热应变、连接热伸长及应力。
默认最多 20 轮，最大温差残差不超过 1e−9 K，逐步见 mismatch_K 与
newton_iterations。模态、谐响应仍取初始工作点。连接过零插值假设
热伸长变化在两端斜率为零。

Synthetic 20 µs pulse with a 1 W heater adds about 0.470 µJ friction
heat to 20 µJ supplied. Endpoint work misses sliding before release,
damping heat is excluded and illumination is held fixed. Refine time
steps before interpreting heat or force peaks.
合成 20 微秒内，1 W 外热源输入 20 微焦，摩擦另增约 0.470 微焦。
步末法可能漏掉开离前滑动，未计阻尼热或重新追光，热量和力峰需缩步复核。

#### Switching heaters during vibration / 振动期间切换加热

```python
from os_physics import examples
from os_physics.project import run

job = examples.load("analysis/mount_supports")
job["vibration"]["transient"]["heat"]["heaters"] = [
    dict(face=["hot", "mount"], times_s=[3e-6, 9e-6], increment_W=[-1]),
    dict(face=["cold", "mount"], times_s=[2e-6, 10e-6, 14e-6], increment_W=[2, 3])]
print(run(job, "import_contact")["vibration"]["pulse_heat"])
```

Each face receives a signed uniform power increment (total W per interval,
zero outside) over its own increasing mechanical times_s. Switches insert
new mechanical and thermal steps. The synthetic example turns off the
held 1 W heater for 6 µs and adds 28 µJ on the other side. The resulting
42 µJ plus friction enters input_J. Compare against stored_J and rejected_J.
Changes in time grid also affect the dynamic response.

各面按各自递增的机械时刻切换，逐段给有符号总功率增量，面内均布，
区间外增量为零。切换点插入热与力两场求解。合成例暂停原 1 W 热源
6 微秒，另一面增加 28 微焦。input_J 共计 42 微焦加摩擦热，另见
储热与排热分项。时间网格变化也影响动力响应。

## Local coating response / 局部膜系响应

```sh
os-physics --run-example workflow/stack_scan --fields steps/mount/fields/case/metadata/retrace/projections/0/hits/0/stack,steps/mount/fields/case/metadata/beams/scan/absorbed_J
```

In import_contact, retrace.stacks maps each chosen beam to an independent
stack specification, mutually exclusive with absorption on that
beam. The audited reference powers initialize iteration. At every hit the
incident watts drive a coherent plane-wave calculation using the deformed
outward normal and local temperature. Enter layers from ambient to substrate
with n = [real, extinction], exp(−iωt), vacuum wavelength and thickness in nm.
Apply linear dn_per_K, dk_per_K and fractional thickness slope alpha_per_K
relative to reference_K inside range_K. The recursion sums internal reflections
and deposits 1−R−T entirely on the face. Exterior indices are real, the exit
wave must propagate. No roughness, stress
optics, film thermal resistance or rerouting of outgoing light. By default each beam
uses a single wavelength and coating regardless of reference band names.
The synthetic example gives 0.38525, 0.77793 and 0 J. See test_stack_scan
for a separate characteristic-matrix check. No external optical engine needed.

retrace.stacks 按束设置独立膜系（默认单色 s 偏振），同束不能再设吸收倍率。
原始吸收功率只作迭代初值。逐射线用入射功率、变形面外法线和交点温度，
从入射介质到基底给各层折射率实部、消光系数与纳米厚度。相对参考温度
分别线性修改两项光学常数与厚度。递推计入膜内多次反射，把剩余吸收热
全部加在表面。外介质无损，基底须有传播波。默认每束独立指定单一波长与膜系，
不沿用原波段标签。未计粗糙度、应力光学、膜热阻与出射光再追迹。
合成输入与独立矩阵核对均非实测，也未调用外部引擎。

## Retrace during a pulse / 脉冲期间重追光线

```sh
os-physics --run-example workflow/live_pulse --fields steps/mount/fields/vibration/pulse_heat,steps/detector/fields/exposures/0/error_rad
```

Set vibration.transient.heat.retrace to true with an illuminated retraced
equilibrium. At each implicit thermal iteration, subtract the preload
beam distribution and deposit the newly intersected rays, preserving
other heaters. Rays are fixed in the translating base frame. Keep the
stage's incident pattern, recompute stack or absorption law with current
temperatures and displacements, and stop on the pulse temperature criterion.
Each accepted endpoint saves heat.projections. pulse_heat.absorbed_J is
already included in input_J. Default false holds the original distribution.
No step-internal illumination changes. The 20 µs synthetic
example stores 7.77976 µJ including 7.77928 µJ absorbed and 0.48745 nJ of
friction heat. The common gate error is about 6.013 µrad.

热预紧阶段须已照明并重追光线。开启上述选项后，每轮脉冲热迭代扣除原光源分布，
保留其余热源，用预紧位移加增量重求交点，按当前温度更新膜系或吸收倍率。
光源固定在平移基座系，保持该阶段入射图案。按脉冲温度判据停止，逐步末保存投影。
总输入已含分束吸收热。默认关闭并保持原分布。未计步内光源改变。
合成 20 微秒储热 7.77976 微焦，含光吸收约 7.77928 微焦和摩擦热约 0.48745 纳焦，
同窗误差约 6.013 微弧度。

## Heating an opaque blade / 挡片受热

```sh
os-physics --run-example workflow/blade_pulse --fields steps/mount/fields/case/metadata/beams/scan/blade_target_J,steps/mount/fields/vibration/pulse_heat
```

Set retrace.blades per registered beam. Give one face [body, group],
a source and a constant absorptance in [0,1]. Start the audited rays
upstream of both faces. At each preload iteration and each live pulse
update the nearest forward intersection wins, with ties going to the blade.
Both sides of the tagged triangles can intercept light. On a blade hit,
deposit incident power times absorptance on its nodes, report the rest as
reflected and skip the receiver stack. Native stack requests omit these
hits. No other faces intercept light. Point samples can miss crossings
between solves. There is no diffraction or secondary reflection tracing.

The synthetic 1 mm thick blade catches green light only. Its stage targets
blade_target_J are 0.2, 1.2 and 0 J. Compare target and applied powers in
the projection residuals. The 20 µs pulse deposits 12 µJ on the blade,
already included in 13.17179 µJ optical heat. Friction is separate.

按束设置 retrace.blades，指定挡片面 [体名, 面组]、来源 source 与常数
absorptance（0 到 1）。从两面上游发出已核对功率的射线，预热迭代和启用
重追的脉冲更新均取最近正向交点，同距挡片优先。指定三角形双面不透光，
按吸收率将热量分给挡片节点，其余记为反射。该射线跳过接收膜系与原生请求。
其他面不参与遮挡，离散采样可能漏过步内扫边，未计衍射和反射光再追迹。
合成 1 mm 厚挡片只截绿光，三阶段目标吸收 0.2、1.2、0 J，可查投影残差核对
目标与实际施加功率。20 µs 脉冲中挡片吸收 12 µJ，已计入总光热约 13.17179 µJ，
摩擦热另计。

## Spectral heating / 分谱段受热

```sh
os-physics --run-example workflow/spectral_pulse --fields steps/mount/fields/case/metadata/beams/scan/absorbed_J,steps/mount/fields/vibration/pulse_heat
```

Give a single stack with optional polarization (s by default, or p), or
set retrace.stacks.scan.by_band to a map from explicit incident ray band
labels to stacks. The selected stack supplies wavelength, polarization
relative to the local incidence plane and optical constants. Use separate
rays for incoherent components. These settings replace the reference
response even if its labels describe different optical data. Inspect the
band and stack at each hit and export the converged stage requests with
photonics.stack_requests. The synthetic example uses 532 nm s and 633 nm p
at distinct positions. Its first two stages absorb 0.27226 and 0.70124 J,
then the mechanical pulse at stage index 1 absorbs about 7.01241 µJ.

单膜系可设 polarization 为 s（默认）或 p，也可按入射射线的显式 band 名称，
用 retrace.stacks.scan.by_band 指定各自的波长、相对局部入射面的偏振与光学常数。
非相干分量分别给射线。即便参考光学计算采用不同数据，也以此处设置重算。
逐交点可查 band 和 stack，收敛阶段可用 photonics.stack_requests 导出。
合成例在不同位置入射 532 nm s 光与 633 nm p 光，前两段吸收约 0.27226 和
0.70124 J，从第二段末开始的机械脉冲另吸收约 7.01241 µJ。

### Reintegrate branch changes / 分支切换重积分

```python
from os_physics import examples
from os_physics.project import run
job = examples.load("analysis/mount_modes")
job["vibration"]["transient"].update(
    event_step_s=1e-7, heat=dict(friction_heat_to_faces=[.3]))
v = run(job, "import_contact")["vibration"]
print(v["reintegration"], v["pulse_heat"])
```

Set positive event_step_s to retry a step in two halves when a contact
changes between stick, slip and open, a tie changes activity or the cubic
normal or axial interpolant predicts a crossing. Retry down to this step
width, retaining the original knots. Only accepted steps advance friction
anchors and temperature. Use their indices for observations and exports.
reintegration.transitions gives endpoint changes and mechanical time
brackets. events still estimates interpolated crossings. The synthetic
case takes 51 accepted steps and deposits about 17.24 nJ of friction heat.
The width controls detected changes only. Short slip excursions may remain
hidden. By default friction work uses endpoint shear, so the final segment into
opening contributes zero. Refine both times_s and event_step_s to check.

给正 event_step_s，遇黏着、滑动、开离之间的状态改变、连接松紧切换或
法向或轴向三次插值预报过零，就二分重算至指定步宽内。保留原时刻，
仅接受步更新摩擦锚点和温场。观测与导出按新序号取样。
reintegration.transitions 给出步端变化及机械钟区间，events 仍为插值。
合成例接受 51 步，摩擦生热约 17.24 nJ。步宽只限制已发现的切换，
步内短暂滑动仍可能漏检。摩擦功默认用末端剪力，进入开离的最后子步为零，
需同时细化 times_s 和 event_step_s 检查。

### Solid initial stress / 实体初应力

```python
from os_physics import examples
from os_physics.project import run
job = examples.load("analysis/mount_modes")
job["vibration"]["geometric_stiffness"] = True
v = run(job, "import_contact")["vibration"]
print(v["stability"], v.get("frequency_Hz"))
```

This option adds V grad(Ni)ᵀ σ grad(Nj) times the identity to each solid
node pair in the incremental modal, harmonic and pulse operators. By default freeze
the selected stage's P1 stress (Pa, tension positive) on reference volumes.
Contact normals, tie directions and foundation axes remain fixed. No
follower load, tie rotation stiffness or postbuckling.
The synthetic lowest frequency changes from 5501.97 to 5500.60 Hz.

With count, inspect stability.status on the initial branch. A nonsmooth
branch is blocked. A minimum mass-normalized eigenvalue below minus
resolution_s2 indicates unstable. Within ±resolution_s2 it is unresolved.
Both suppress modal and harmonic results. The scale is free dimension
times machine epsilon times spectral radius, a numerical heuristic only.
The weakest mass-normalized direction uses node order. Without count,
a smooth branch reports not_requested. Transients run independently,
so stable does not certify later states or accuracy of the model.

实体各节点对在模态、谐响应和脉冲增量算子中加入上述几何刚度。
采用所选预紧步的 P1 初应力（Pa，拉正），参考体积，脉冲内默认冻结。
接触法向、拉杆方向与地基轴固定，未含随动力、拉杆转向刚度、
屈曲后响应。合成首频由 5501.97 降至 5500.60 Hz。

给 count 后查看初始分支 stability.status。非光滑处分支为 blocked。
最小质量归一特征值低于负分辨尺度报 unstable，在正负尺度内报
unresolved，两者不返回模态和谐响应。尺度为自由度数乘机器精度和
谱半径，仅作数值提示。最弱方向按节点排列。未给 count 时光滑分支
为 not_requested。瞬态独立计算，stable 不保证后续状态或模型精度。

### Pulse dissipation and evolving stress / 脉冲耗散与应力更新

```python
from os_physics import examples
from os_physics.project import run
job = examples.load("analysis/mount_modes")
v = job["vibration"]
v["geometric_stiffness"] = True
v["transient"].update(event_step_s=1e-7, update_geometric=True, heat=dict(
    friction_heat_to_faces=[.3], opening_substeps=32, damping_fraction=.8))
print(run(job, "import_contact")["vibration"]["pulse_heat"])
```

For a closed-to-open step, interpolate gap and tangential position linearly
up to separation. Use opening_substeps radial returns with midpoint Coulomb
limit times plastic travel. opening_J is included in friction_J. Other
steps keep endpoint work. Check subdivisions and step size for reversals.
damping_fraction in [0,1] deposits that share of mass drag work at mean
relative velocity. Integrate the P1 shape times squared velocity on each
tetrahedron. Use zero for purely external damping. update_geometric uses
the last accepted thermoelastic stress for the next increment, preserving
force at tangent changes. Initial modal stability and reference mesh stay
fixed. This is a lagged small-motion model.

从闭合到开离的步内，线性插值间隙和切向位置至分离，按 opening_substeps
等分，逐段径向回归，用中点库仑上限乘塑性滑移量求功。opening_J 已计入
friction_J。其余步仍按末端算功。反向滑移需检查分段与时步。按步平均
相对速度求质量阻尼功，将 damping_fraction 比例作为热源，逐四面体积分
形函数乘速度平方。阻尼若全在外部耗散则取零。update_geometric 用上个
接受步的热弹应力更新下步几何刚度，切换时保持恢复力连续。初始模态判断
及参考网格不变，限小运动滞后更新。合成例 51 步，摩擦热约 19.15 nJ
（含开离 1.91 nJ），阻尼转热约 2.469 µJ。

## Swept blade and thermal straps / 挡片扫边与导热带

```python
from os_physics import examples, workflow
flow = examples.load("workflow/blade_pulse")
pulse = flow["inputs"]["assembly"]["vibration"]["transient"]
pulse["heat"].update(
    blade_sweeps=dict(scan=dict(times_s=[0,9e-6,20e-6],
        translation_m=[[0,0,0],[0,.002,0],[0,-.002,0]])),
    straps=[dict(from_face=["blade","mount"], to_face=["cold","mount"],
                 conductance_W_K=.1)])
print(workflow.solve(**flow)["steps"]["mount"]["fields"]["vibration"]["pulse_heat"])
```

Motion knots join the pulse clock. Add the prescribed assembly-frame
translation only to the optical screen, independently per beam. This
represents actuator motion without inertia. Hold elastic motion and
temperature at the implicit endpoint. In each interval split linear
translation at projected edge crossings and sample each segment midpoint.
See projections.scan.segments for times and hits, nodal_W for mean power.
Keep the blade ahead of and separate from the receiver. Use smaller
steps to resolve elastic motion or changing thermal response. Optional
massless straps engage at pulse onset between area means of named faces.
Positive strap_J leaves from_face. Internal transfer cancels in input_J.

挡片动作时刻并入脉冲钟。按束指定装配坐标系下光学挡片的平移，忽略执行器
惯性。弹性位移和温度取隐式步末值，平移按时间线性插值，过三角形投影边时
切段，段中点追迹，输出各段时刻和交点以及步平均节点功率。挡片应保持在
接收面上游且不相交。需另行细化时步分辨弹性运动和温度变化。导热带从脉冲
开始接通，按两面的面积平均温差换热，无自身热容。strap_J 为从起面流出的
净热量，不计入外部输入。上述合成脉冲挡片吸收约 11.701 µJ，热带转移约
28.413 µJ（含预热储能）。两端均漏过、步内遮挡 40% 的解析对照见
tests/test_swept_heat.py。

## Anisotropic pads / 各向异性垫块

For partial or mismatched interfaces use `surface_contact` or
`analysis/import_contact`. Each thermal.conductivity_W_mK entry can be
a scalar, a symmetric positive definite matrix in the assembly frame or
principal values with right-handed row axes and optional active rotvec_rad.
Mesh placement does not rotate these entries. For affine material data
supply conductivity_law or transient capacity_law as in assembly
(reference_K, range_K, slope_W_mK2 or slope_J_m3K2 arrays per material).
The import analysis takes the same fields grouped by material name.
Newton solves heat at each contact iteration with the pressure held fixed.
Read thermal_newton_iterations for the last pass, capacity_J_K at time
zero and cell_flux_W_m2 at tetrahedron centroids for tensor or variable k.

局部错位、非匹配、可开合的柔性接头使用上述两个入口。张量和主轴均按装配坐标，
不会随网格摆放旋转。导热率及体热容可用温度一次函数，每种材料指定参考温度、
有效范围与斜率。接触迭代中按当前压力解热方程。节点热容为初始值，体热容取
步内温度中点积分，热流为单元中心值。以下为合成示例，保持小位移固定配对。

```python
from os_physics import examples
from os_physics.project import run
job = examples.load("analysis/import_contact")
job["thermal"]["conductivity_W_mK"]["pad"] = dict(
    axes=[[0,1,0],[-1,0,0],[0,0,1]], principal_W_mK=[5,20,8])
for row in run(job, "import_contact")["result"]["history"]:
    print(sum(row["heat_out_W"]), row["cell_flux_W_m2"][0])
```

### Closed cavities with spot cooling / 辐射腔与局部冷却

Combine thermal.cavities with thermal.baths and pressure-dependent contact.
Use the assembly cavity format (outward faces, emissivity, source, optional
power, seed, method and subdivisions). For import_contact use top-level
cavities and replace faces with ordered groups such as
`[["shell","inside"],["heater","outside"]]`. Emissivity follows concatenated
triangle order. Keep contact and bonded faces outside the radiating set.
Optical visibility and view factors default to the reference mesh.
Each history row reports cavity_out_W per cavity and original triangle,
positive outward. field_store.audit integrates these as cavity_out_J.
Internal exchange does not count towards external cooling.

在 thermal.cavities 给出与 assembly 同格式的封闭灰体腔，可同时设置
thermal.baths 局部热浴和压敏导热接触。命名装配在顶层用 cavities，
以 groups 中有序的 [部件, 面组] 列表代替 faces，发射率按拼接后的三角形
顺序。剔除接触和黏接面。遮挡和角系数默认按参考构型计算。每步按腔、按
原三角形列出向外为正的 cavity_out_W，流式区间积分为 cavity_out_J，
属于内部交换。合成黑壁、局部热浴和跨断点热账见 tests/test_contact_cavity.py。

## Multiple blades and specular collection / 多挡片与反射回收

Use an ordered list of opaque faces per beam. The nearest positive or
zero distance wins, with the last blade winning ties. After a blade hit,
trace its specular reflection to the nearest other listed blade and stop.
Keep the reflected path clear of the receiver and any unlisted geometry.
No diffuse scatter, self-reflection or further bounces are modeled.
For two or more blades, supply one translation vector per blade per knot,
in list order, on a common pulse clock. Use disjoint nodes. Each sweep
splits at projected edge, origin and depth crossings on both paths.
The search enumerates triangle pairs and depth comparisons, so keep
face sets small. Elastic displacement stays frozen within each step.

```python
from copy import deepcopy
from os_physics import examples, workflow

flow = examples.load("workflow/swept_pulse")
a = flow["inputs"]["assembly"]
catch = a["bodies"]["catch"] = deepcopy(a["bodies"]["blade"])
catch["mesh"]["placement"]["origin_m"] = [-.006, .002, 0]
a["thermal"]["initial_K"]["catch"] = 300
blades = a["retrace"]["blades"]
blades["scan"] = [blades["scan"], dict(face=["catch", "mount"],
                                      absorptance=.5, source="Synthetic catcher")]
s = a["vibration"]["transient"]["heat"]["blade_sweeps"]["scan"]
s["translation_m"] = [[offset, [0,0,0]] for offset in s["translation_m"]]
v = workflow.solve(**flow)["steps"]["mount"]["fields"]["vibration"]
print(v["pulse_heat"])
```

In this synthetic pulse 14.626 µJ reaches blades. The collector absorbs
1.463 µJ of the first reflection. This secondary_J is included in blade_J
(13.164 µJ) and absorbed_J (14.885 µJ). The remaining reflected_blade_J
leaves the model. Per-ray reflected_W is local to each hit. Inspect
hits/.../secondary for the second intersection.

按束传入挡片列表，最近非负交点优先，同距时后列挡片优先。一次镜面反射仅
追到其他已列挡片中最近的一块，不含漫散射、自反射或后续追迹。反射路径须
避开接收面与未列物体。多挡片各自使用独立节点，按列表顺序逐时刻提供平移
向量。步内冻结弹性变形，两段光路均按跨边、过原点及深度次序变化分段。
逐对比较适于小面组。合成脉冲截获 14.626 微焦，二次吸收 1.463 微焦已
计入挡片吸收 13.164 微焦及总光热 14.885 微焦。逐次反射功率见 reflected_W，
未继续吸收的能量见 reflected_blade_J。解析对照见 tests/test_multiblade.py，
倾斜平面把光折回至横向，2 秒内有 0.8 秒落在移动收集面，二次吸收 0.08 焦。

## Local viscous damping / 局部黏性阻尼

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_supports")
p = job["vibration"]["transient"]
p.update(event_step_s=1e-7, dashpots=[
    dict(a=["hot","mount"], b=["cold","mount"], axis=[0,1,0],
         damping_N_s_m=10, heat_fractions=[.2,.5]),
    dict(a=["hot","joint"], b=["cold","joint"], axis=[0,1,0],
         damping_N_s_m=40, heat_fractions=[.5,.5])])
p["heat"]["damping_fraction"] = .8
v = import_contact.solve(**job)["vibration"]
print(v["dashpot_loss_J"], v["pulse_heat"])
```

Each massless dashpot acts along a fixed assembly unit axis. Project
area-mean velocity of a minus b onto that axis. The force on a equals
minus damping_N_s_m times this speed, with the opposite force on b.
The same reference area weights distribute forces. This generally
nonproportional damping enters the pulse residual, tangent, reactions
and drag_N. The link stays active across contact opening. It does not
change the modal or harmonic solve.

dashpot_loss_J gives work per device in input order, per accepted step
and summed over the pulse. Use the mean of endpoint speeds squared
after averaging, times coefficient and step length. Optional heat_fractions
default to [0,0]. Nonzero shares require pulse heat and return that
fraction to a and b by area. The remainder leaves the model. Inspect
heat/dashpot_nodal_J and pulse_heat/dashpot_J for the deposited part.
damping_fraction and damping_J apply only to mass drag.

沿装配系固定单位轴投影两面参考面积平均速度差 a−b，乘负阻尼系数得
作用在 a 上的有符号力，b 受反力。无质量元件在接触开离时仍连接，按面积
分力，计入脉冲残量、切线、反力与 drag_N；不改变模态或谐响应。
每个接受步先平均两端时刻的速度差再平方，乘阻尼与时长得耗散。
dashpot_loss_J 按输入顺序逐步及累计给出。heat_fractions 默认均为零，
非零须启用脉冲热，按面积向 a、b 回热，余量离开模型。damping_J 仅为
质量阻尼回热。合成双支点各产生相反的 0.3 m/s 末速度，第一件末力 −6 N，
耗散 46.994 µJ，回热 32.896 µJ。第二件耗散 3.223 µJ 全回热。
含外热、摩擦和质量阻尼后储热 57.524 µJ。测试另将斜向元件替换为按
面速度重建的等效载荷，逐步复核位移及接触状态。

Transient dashpots additionally accept quadratic_N_s2_m2 = q ≥ 0.
With c = damping_N_s_m (zero allowed for q > 0), the force on a is
−(c + q |v|) v and the resistance tangent is c + 2 q |v|. For heat,
evaluate (c + q |u|) u² Δt using mean endpoint speed u and the implicit
linear coefficient. This midpoint estimate can miss reversals within
a step. Refine time independently of the thermal balance. With c = 0,
q = 20 N s²/m², a prescribed 0.6 m/s gives −7.2 N.

瞬态阻尼器另可给非负 quadratic_N_s2_m2 = q。q 正时线性系数 c 可为零。
a 面受力 −(c + q |v|) v，阻力切线 c + 2 q |v|。热源按两端有符号
速度均值 u 与隐式线性系数算 (c + q |u|) u² Δt。步内反向可能漏算，
即使热账闭合也需加密时间步。取 c = 0、q = 20 N s²/m²，给定
0.6 m/s 得 −7.2 N。

### Local harmonic damping and moving supports / 频域局部阻尼与运动支点

```sh
os-physics --run-example analysis/mount_harmonic --fields vibration/harmonic/responses/1/branch,vibration/harmonic/responses/1/dashpot_loss_W,vibration/harmonic/responses/1/mean_power_W
```

In vibration.harmonic, use stage-format moves and moves_imag for real
and imaginary translations on fixed axes relative to the common base.
Likewise loads_imag adds a quadrature component to loads. Use peak
phasors, exp(+iωt), the same for every frequency. DC needs real inputs.
Specify dashpots here separately from transient. Use the same faces,
unit axes and coefficients as in the transient, with optional heat return.
The full modal system retains off-diagonal damping, including the effect
of prescribed motion on the free equations. With local dampers the dense
complex solve costs O(n³) per positive frequency for n free DOFs.
At a pole without mass damping, the dampers must span the resonant
subspace (rank tolerance 1e−12 times the full modal trace Frobenius norm).

With these options mean_power_W balances signed mean work rates from
loads, equivalent base inertia and support reactions against mass and
local damping losses, all in the common base frame. Internal pair forces
cancel in the net force. Read dashpot_speed and dashpot_force_on_a
along the axis in input order. Each dashpot_loss_W equals c|v|²/2.
At 5000 Hz the synthetic supports move 10 nm in quadrature, so the first
10 N s/m damper loses 0.987 µW. The second between free faces loses
1.024 µW. Check branch before interpreting these trial results.

vibration.harmonic 的 moves 和 moves_imag 沿用静载格式，给出相对共同
基座的约束轴平移实虚部。loads_imag 补充面力虚部。各频率共用峰值
相量，按 exp(+iωt) 读，直流只接受实数。此处另设 dashpots，面、轴和
系数与瞬态同义，可选回热。全模态保留非对角阻尼和运动支点对自由方程
的作用。局部阻尼每个正频率做稠密复数求解，n 个自由度代价 O(n³)。
无质量阻尼且遇共振时，各阻尼器须覆盖共振子空间，判秩容差为全部
模态在阻尼器上投影矩阵 Frobenius 范数的 1e−12 倍。

上述选项下，mean_power_W 在共同基座系中核对面力、基座等效惯性力和
支点反力的有符号平均功率与质量阻尼及局部耗散。内力成对抵消。
dashpot_speed 与 dashpot_force_on_a 按输入顺序沿轴取值。每个
dashpot_loss_W 为 c|v|²/2。合成例 5000 Hz 两支点振幅各 10 nm，
相差四分之一周期，首个 10 N s/m 阻尼器耗散 0.987 µW，自由面间的
第二个耗散 1.024 µW。先检查 branch 判定该分支是否可用。

### Harmonic motion of a named face / 命名面谐振动

```sh
os-physics --run-example analysis/mount_harmonic --fields vibration/harmonic/responses/1/observations/optic/relative
```

Each harmonic response with observations now includes first-order
increments of the stage's reference-area rigid fits. Face and datum
rotations are spatial vectors in the common base frame. Relative motion
is in the fitted datum frame, including movement of its axes. Translation
is the increment of the transform's origin term. In the synthetic
5000 Hz case the relative z rotation is (1.474 + 2.553 i) µrad.
Residual displacement uses the face's original axes and node order.
For either quadrature, with stage face rotation R, reference point x,
stage residual e and increments w, t and de, reconstruct the nodal
increment as w × (R (x + e)) + t + R de. Use the face transform alone
or compose datum and relative motion once. These derivatives assume
a unique smooth fit, small vibrations and the reported contact branch.

每个带 observations 的频点给出所选静态阶段按参考面积拟合的刚体运动
一阶增量。面与基准的空间转角矢量在共同基座系中，relative 在拟合的
基准系中，已扣除基准轴转动影响。平移是变换原点项的增量。合成例
5000 Hz 相对 z 转角为 (1.474 + 2.553 i) µrad。残差按面原始坐标轴与
节点顺序给出。实虚部各自按上式重建，R 为静态面旋转，x 为原始点，
e 为静态残差，w、t、de 分别为转角、平移和残差增量。直接用面变换
或组合一次基准和相对运动。要求拟合光滑唯一、振幅小、接触分支有效。

### Peak stress with preload / 计入预紧的峰值应力

```sh
os-physics --run-example analysis/mount_harmonic --fields vibration/harmonic/responses/1/stress
```

Select unique zero-based tetrahedron indices in vibration.harmonic.stress_cells.
At phase θ the tensor in assembly axes is preload_Pa + stress_real_Pa cos θ
− stress_imag_Pa sin θ. The six entries include physical shear. Each
total_peak_Pa is the largest von Mises stress over that single tone for
one selected cell. phase_rad reports a maximizing phase. Different cells
can peak at different times. DC uses only θ = 0. The solver finds
stationary points of squared equivalent stress with two tangent half-angle
charts and a quartic polynomial. The synthetic 5000 Hz peaks for cells 0
and 6 are 81.876 and 102.694 kPa. Inspect branch before using this
frozen-temperature, small-strain result.

vibration.harmonic.stress_cells 选择不重复的四面体编号，从零开始。
装配系中相位 θ 的应力为 preload_Pa + stress_real_Pa cos θ
− stress_imag_Pa sin θ，六分量含物理剪应力。total_peak_Pa 为各单元
该单频下的最大 von Mises 应力，phase_rad 为一个峰值相位，各单元
可不同时达到峰值。直流只取 θ = 0。以两组正切半角坐标求等效应力
平方驻点的四次方程。合成例 5000 Hz 单元 0 和 6 分别为 81.876 和
102.694 kPa。使用冻结温度的小应变结果前请先核对 branch。

### Named heater and enclosure / 命名加热块与腔壁

```sh
os-physics --run-example analysis/named_cavity --fields cavities
os-physics --example analysis/named_cavity > heater.json
os-physics --analysis import_contact heater.json --fields result/history/0/imbalance_J
```

The synthetic 50 mm suspended gray cube starts at 340 K inside a 100 mm
black cavity at 300 K. An ideal restraint on the cube conducts no heat.
The outer shell seats on a cooled plate. In each cavity, give either
`group_emissivity` in `groups` order or `emissivity` (scalar or per triangle).
The import_contact report adds `cavities/i/outward_W` indexed by stage
then group. At 2 s the two heater groups together lose about 2.687 W.
This transfer is internal, separate from the 1 W heater and plate bath.

合成工况中，50 mm 灰体方块悬于 100 mm 黑壁腔内，初温分别为 340 和
300 K。理想约束不导热，外壳通过接触向冷板散热。每腔可按 groups
顺序给 group_emissivity，或用 emissivity 给定统一值或逐三角形值。
import_contact 的 cavities/i/outward_W 先按阶段再按面组列出向外净功率。
2 s 时加热块两组合计放出约 2.687 W，属于内部交换，单列于 1 W
外加热源和冷板热浴之外。

Set `geometry` to `"deformed"` per surface_contact or import_contact cavity
to recompute triangle areas, visibility and radiosities after each mechanical
iterate. The thermal Newton solve uses these fixed factors until the next
mechanical iterate. Pulse heat uses the preload plus relative displacement.
The accepted history row (pulse: its heat record) has
`deformed_cavities/0/view_factors` and area and sampling diagnostics for
cavity zero, in refined triangle order when subdividing. Keep walls closed,
disjoint and correctly wound throughout motion. Use rays for occlusion.
A fixed seed reuses the sampling pattern but near grazing hits can change
discontinuously. Check ray power, mesh and coupling convergence separately.
Cost includes a dense exchange matrix per moving cavity per saved step.
Conduction and material contact pairs remain on the reference mesh.
In the installed case the heater translates 15 mm toward the right wall
at step two. Its net heating of that wall rises from 0.450 to 0.619 W
(512 rays per triangle). Choose `"reference"` to freeze the geometry.

surface_contact 或 import_contact 的每个腔可用 geometry 设为 deformed。
每次力学迭代后重算面积、可见性和辐射度，热牛顿迭代内暂时固定角系数。
脉冲热用预载位移与相对位移之和。历史行（脉冲取 heat）的
deformed_cavities/0 提供第零个腔的角系数、面积与采样诊断，细分后按
子三角形排序。各壁全程应保持封闭、互不穿插、绕序正确。遮挡请用 rays。
固定种子复用采样，掠射附近可能跳变，需分别检查射线数、网格与耦合
收敛。每步每个运动腔存储稠密交换数据。导热与材料接触配对仍按参考
网格。安装例第二步加热块向右移动 15 mm，右壁净吸热约从 0.450 增至
0.619 W（每三角形 512 条射线）。设为 reference 则冻结辐射几何。

### Where each group's heat goes / 面组间净传热

Enable `group_exchange: true` in a named cavity. The installed heater
example returns `cavities/0/net_to_W` by stage, sending group, receiving
group. Positive means heat leaves the row group. These are net exchanges
after all diffuse gray reflections. Each row sum gives the group's outward
power. A reflected path can connect surfaces without a direct sight line.
The matrix is antisymmetric, so count each unordered pair once.
The first cavity's heater skin transfers about 2.757 J to the right wall
over 5 s. This is an internal transfer.

命名腔设置 group_exchange 为 true 后，cavities/0/net_to_W 按阶段、
发送组、接收组排列，正值表示从行组流出。该反对称矩阵计入漫灰壁
多次反射，即使两面不能直视也可交换。行和即该组净放热功率，每对
只计一次。安装例 5 s 内加热块 skin 向右壁净传热约 2.757 J，属内部交换。

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from os_physics import examples, field_store
job = examples.load("analysis/named_cavity")
opts = dict(analysis="import_contact", source="synthetic", revision="trial")
with TemporaryDirectory() as root:
    run = Path(root)/"heater"
    field_store.stream(run, job, stop=1, **opts)
    field_store.stream(run, job, resume=True, **opts)
    print(field_store.audit(run)["cavity_pairs_J"]["0"][4][1])
```

Direct surface_contact inputs can instead use `group_sizes` per cavity,
counts partitioning the ordered original triangles before subdivision.
Read `cavity_pairs_W` on history rows and pulse heat records, keyed by the
zero-based cavity index as a string. Stream audits integrate the same
matrix over the chosen interval.

直接使用 surface_contact 时每腔可给 group_sizes，顺序列出各组细分前
三角形数量。历史行和脉冲热记录的 cavity_pairs_W 用从零起的腔编号
字符串作键，流式核算可在指定区间积分。

For open radiative ports, the extra reservoir row and variable emissivity,
see [assembly](assembly.md#open-cavities-and-variable-emissivity--开腔与温变发射率).
开口黑体边界、外界交换行和温变发射率见上述装配文档及 analysis/open_cavity。

### Harmonic heat history / 谐响应回热历程

```sh
os-physics --run-example analysis/mount_heating --fields vibration/harmonic/responses/1/heat
```

Use import_contact vibration.harmonic. Each frequency starts independently
from the transient preload stage. For each interval in heat.times_s from
zero, solve the full harmonic system at the previous temperature, then
take one backward Euler thermal step with mean losses and continuing
stage heat inputs. By default geometry, pressure-dependent conductance and preload
stay fixed. Only damping feeds back. Use slow envelopes spanning many
cycles. Check time refinement and branch status. A possible switch in
gap, total pressure (including normal viscous traction), friction or tie
state stops heat before the affected step. Thermal drift of preload is
outside that check.

Mass drag returns heat.mass_fraction of its power by consistent tetrahedral
integration plus lumped tie mass at bearings. Each supports entry damps
a face mean along axis against the common base, returning heat_fraction
by area. Both fractions default to zero. Pair dashpots use heat_fractions
as for pulses. contact_N_s_m3 lists one normal viscosity per patch, active
only at closed points. Half the power goes to each side (the rigid side
leaves the model). Each coefficient including mass_per_s accepts positive
piecewise linear {K, values} without extrapolation. Temperatures use the
arithmetic nodal mean for mass, area means for devices (equal weights
between faces), and local trace means for contacts. Response is at the
interval start, temperature at the end. nodal_W includes all deposited
losses. tie_heat_W is included in mass_heat_W. Input and rejection also
include the preload thermal problem.

从瞬态预紧步独立启动各频率。heat.times_s 从零递增，每段用上一步
温度求全模态谐响应，平均损耗与该预紧步热源一起做一步后向欧拉。
默认几何、预紧与接触热导固定，仅阻尼随温度更新。每段应跨多个振动周期，
另查步长。间隙、含黏性项的压力、摩擦或拉杆分支可能切换时停在该步前，
不判定慢热胀造成的预紧漂移。response 在段首，温场在段末。

质量阻尼按 heat.mass_fraction 回热，体内一致积分并含端面杆质量。
supports 沿 axis 将面均速相对基座阻尼，按 heat_fraction 面积分配，
两种比例默认零。双面阻尼沿用脉冲的 heat_fractions。contact_N_s_m3
按接触区给法向黏性，仅闭合点生效，两侧均分，刚壁侧排出。系数可给
正值分段线性表 {K, values}，禁止外推。质量取全节点算术均温，面阻尼
取面积均温，双面等权，接触取局部两侧均温。合成 5 kHz 首段 0.1 s
回热约 0.6552 µJ。nodal_W 含全部回热，mass_heat_W 已含 tie_heat_W。

### Resume a contact pulse / 接触脉冲断点续算

```python
import json
from os_physics import examples, import_contact
job = examples.load("analysis/mount_supports")
pulse = job["vibration"]["transient"]
pulse["stop_s"] = 7e-6
first = import_contact.solve(**job)["vibration"]
del pulse["stop_s"]
pulse["resume"] = json.loads(json.dumps(first["checkpoint"]))
last = import_contact.solve(**job)["vibration"]
samples = first["transient"] + last["transient"][1:]
```

Keep the entire drive and original clock. Choose an interior time on the
union of input grids, including support and heater knots. Set a later
stop_s for another segment. Equilibrium and operators are rebuilt, earlier
dynamic increments skipped. The checkpoint carries the accepted relative
motion, acceleration, friction anchors, temperature and core states,
and restoring force offset for updated geometric stiffness. A digest
checks the compiled case, stage, drive settings and saved state for changes.
Use the same solver and numerical environment. Each segment includes
both endpoints. Sum segment energy ledgers, drop the duplicate boundary
sample and offset local event indices when joining. The first resumed
sample carries no preceding interval heat or changes.

保留完整驱动和原时钟，在输入、支点和加热等联合时间网格的内部节点
设置 stop_s。续算时可设更晚的断点。重建预紧和算子，跳过已完成动力步。
保存相对运动、加速度、摩擦锚点、温场、杆芯状态及更新几何刚度的内力
补偿，校验编译工况、阶段、驱动和状态摘要。使用相同求解器与数值环境。
各段含两端，能量按段相加，拼接去掉重复端点，事件下标按段平移。
续段首样不重复计入上段末步热账和状态切换。

### Curved material patches / 曲面材料分区

Run `os-physics --run-example analysis/contact_chart --fields ledger`.
Use `contact_chart.solve(reference, rebuilt, state, added_enthalpy_J_m2)`
for one independently registered material sheet. Each side gives CCW
chart_m triangles, matching bench xyz_m vertices and partner IDs (including
law identity). Overlaps within a chart, discontinuous seams and intersecting
embeddings are rejected. The two rows of the polar factor of the chart to
xyz derivative carry anchor and shear components. Positive pressure acts
along their cross product. All densities use *material chart area*, including
enthalpy relative to a common datum and accumulated friction work. Supply
a constant state per old triangle. Keep bulk storage separate.

Common fragments retain state. Changed partners retain sheet enthalpy only.
Changed and removed histories go to archive. New material requires explicit
enthalpy by rebuilt triangle. Fresh contacts start open with zero anchor
in a locally reset displacement convention. Feed the returned reference and
state to another remap. Ledger moments use bench origin and integrated
centroids. Rotating normals and changing arms may change the wrench.
No release path, equilibrium solve, bulk continuation or inferred CAD
correspondence. Resolve small cut cells before repeated use.

合成算例旧片和新片各 1 平方米，共同区 0.5 平方米，保留焓 7 J、累计耗散
2.5 J、开离面积 0.125 平方米。移出区另存 9 J 焓，新增区指定 1 J。
每片给出逆时针材料三角形、同序空间顶点、含接触律的对象标识。
按材料面积给常值面密度和共同焓基准，与体热容分开。局部锚点和剪应力沿
映射梯度极分解的两行，正压沿两行叉积。换对象保留片焓，旧历史归档；
新接触从局部位移归零、开离开始。力矩相对台架原点，法向转动和力臂变化
可改变合力矩。返回 reference 与 state 可接下一次重映射。需自行配准，
不含卸载路径、重平衡或实体续算，重复切分前检查细小碎片。

### Pulse damping tables / 脉冲温变阻尼

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_supports")
p = job["vibration"]["transient"]
p.update(mass_per_s=dict(K=[250,350], values=[300,700]),
         dashpots=[dict(a=["hot","mount"], b=["cold","mount"], axis=[0,1,0],
                        damping_N_s_m=dict(K=[250,350], values=[10,110]),
                        heat_fractions=[.2,.5])])
p["heat"]["damping_fraction"] = .8
rows = import_contact.solve(**job)["vibration"]["transient"]
print(rows[-1]["mass_per_s"], rows[-1]["damping_N_s_m"])
```

Use positive linear tables spanning the preload and trial temperatures.
Mass drag uses the nodal mean, pair damping the mean of two area means.
Without pulse heat the coefficients stay at preload values. With heat,
each thermal iteration updates endpoint coefficients for the mechanical
solve and heat return. The positive work estimate uses these coefficients
times squared interval mean speeds integrated over the step. For varying
damping this differs from work by trapezoidal endpoint forces. Refine
the pulse clock to assess this approximation. Samples report the rates
actually used when tables are present.

正值分段线性表须覆盖预紧和迭代温度。质量阻尼取节点均温，双面
阻尼取两个面积均温的平均值。未开启脉冲热反馈时固定在预紧值。
开启后每轮热迭代重算段末系数并用于力学和回热。耗散采用段末
系数乘段均速平方并按步长积分，变系数时与两端力梯形功有差异，
需加密时间步评估。使用表时各样本给出实际采用的系数。

### Rebalance on a slow thermal clock / 慢热漂移下重求预紧

```sh
os-physics --run-example analysis/mount_drift --fields vibration/harmonic/responses/0/heat
```

Set vibration.harmonic.heat.rebalance to true. Each slow interval
holds the stage loads, prescribed moves, tie shortening, compiled power
map and start-of-interval mean damping losses. The static thermal contact
solve advances temperature, tie cores, friction anchors, pressure-dependent
conductance, stress and displacement together. Read the end state under
equilibrium (absolute thermal time), and the drive at the start under
response (including selected stress peaks and face phasors). The outer
time_s is elapsed. heat.observations tracks end poses and residuals.
Each subsequent drive rebuilds the tangent, modes and branch checks,
including initial stress if selected. A blocked or unstable next drive
keeps prior steps. The final equilibrium is not tested for another drive.

Refine the slow grid to resolve drift. By default this split model freezes power
during each slow step, without retracing light. By default it omits slow slip
work as heat. It cannot follow impacts or rapid branch switching. The
example's transient support pulse and harmonic envelope are independent
experiments from the same preload. The synthetic 5 kHz case gives tie
forces of 23.61259 and 23.59529 N after 0.1 and 0.2 s.

设置 vibration.harmonic.heat.rebalance 为 true。每个慢步保持预紧步的
载荷、规定位移、拉杆缩短量、编译后的热源和段首谐响应平均回热功率。
静态热接触联立更新温度、杆芯、摩擦锚点、压力相关热导、应力及位移。
外层 time_s 为历时，equilibrium 为段末平衡场及绝对热时钟，response
为段首驱动，含所选应力峰值及面位姿相量。heat.observations 给段末
位姿和残余面形。下段重建切线、模态和分支检查，按设置计入初应力。
不可线性化或失稳时保留已完成步骤，末步后不再检查下一次驱动。

需加密慢步评估漂移。默认段内功率冻结，不追迹光路，不把慢滑移功回热，
不解析碰撞或快速切换。示例的支点脉冲与谐响应分别从同一预紧状态
出发。合成 5 kHz 工况在 0.1 和 0.2 s 后拉力为 23.61259 和 23.59529 N，
接触总热导分别为 0.120850 和 0.121181 W/K。

#### Slow slip heating / 慢滑移回热

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_drift")
del job["vibration"]["transient"]
job["pairs"][0]["mu"] = .03
job["vibration"]["harmonic"]["heat"].update(times_s=[0, 30, 60], friction_heat_to_faces=[.3])
heat = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]["heat"]
print(heat["status"], heat["history"][0]["friction_J"])
```

With rebalance, set friction_heat_to_faces per patch to the fraction
going to the first face. Each thermal iteration uses endpoint Coulomb
traction times irreversible anchor travel on sliding samples. The
synthetic first step returns 15.05 nJ, split 30/70. The next drive
is blocked at the friction limit. friction_nodal_J and friction_external_J
(partner outside the mesh) partition friction_J. deposited_J and nodal_W
still count damping alone. This omits slip before opening in a single
step and fast cyclic microslip.

开启 rebalance 后，按接触片设置 friction_heat_to_faces 给第一面的份额。
每轮热迭代以滑移点段末库仑牵引乘不可逆锚点行程。合成首步回热
15.05 nJ，两面分得 30% 与 70%，下次驱动因达到摩擦极限而停止。
friction_J 分为节点 friction_nodal_J 和域外对面 friction_external_J，
deposited_J 和 nodal_W 仍只统计阻尼。未解析步内开离前滑移及快速循环微滑。

#### Heating up to separation / 慢步开离前回热

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_drift")
del job["vibration"]["transient"]
job["ties"][0]["alpha_per_K"] = 4e-5
job["materials"]["pad"]["alpha_per_K"] = -2e-5
job["vibration"]["harmonic"]["heat"].update(
    times_s=[0,10,20], slip_rule="release", friction_heat_to_faces=[.3])
heat = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]["heat"]
print([step["opening_J"] for step in heat["history"]])
```

With rebalance and friction heat enabled, release integrates the shrinking
Coulomb limit from the committed state until the gap reaches zero along
an affine relative path. Each thermal trial starts from the same anchors.
opening_J is included in friction_J. Closed endpoints retain the endpoint
rule. The synthetic contracting pad opens at all twelve samples, dissipating
30.24475 nJ, then zero while open. A separate 4096-step radial return
agrees within 0.1% per point on slip and work. Refine the slow grid for
nonlinear paths. No fast cyclic slip or impact model.

开启慢步重平衡与摩擦回热后，release 沿相对位移直线段，从已提交状态
积分收缩的库仑极限至恰好分离。每轮热试算从同一锚点起算。opening_J
已计入 friction_J，末态仍闭合的点沿用端点规则。合成负膨胀垫片十二点
全部开离，首段耗散 30.24475 nJ，后续开离段为零。独立用 4096 子步
径向返回核对逐点滑移和功，差异均在 0.1% 内。非线性路径需加密慢步，
不含快速循环滑移及冲击。

#### Illumination during harmonic heating / 谐振回热中的光照

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_drift")
del job["vibration"]["transient"]
scan = examples.load("workflow/absorbing_scan")["inputs"]["assembly"]
job.update(frame=scan["frame"], beams=scan["beams"], retrace=scan["retrace"])
job["vibration"]["harmonic"]["heat"].update(retrace=True, friction_heat_to_faces=[.3])
heat = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]["heat"]
for step in heat["history"]:
    print(step["time_s"], step["retrace"]["projections"]["scan"]["absorbed_J"])
```

For a retraced illuminated preload with rebalance, enable heat.retrace to
replace the compiled beam power each slow step. Fixed rays intersect the
end geometry with local temperature and the same absorption laws, stacks
or screens as in the preload. Keep the other heaters and the mean damping
power from the start. Iterate from the same prior state until each beam's
nodal L1 change meets the preload tolerance_W. Read applied_W for heat
input, target_W and hits for the final projection. If max_iterations runs
out, status is unresolved with prior history and the last trial under
blocked.retrace. This neglects oscillation within one drive cycle and
holds the same illumination schedule entry. In the synthetic example,
absorption rises from 46.5523 to 46.6814 mJ per 0.1 s step.

预紧步需有光照且开启重追迹。在 rebalance 下开启 heat.retrace，
每个慢步替换原有光束热源。固定光线按段末变形和局部温度重新求交，
沿用预紧的吸收律、膜系或挡片。保留其他加热器与段首平均阻尼功率。
每轮从同一段首状态重算，逐束节点功率变化的 L1 范数需满足预紧
tolerance_W。applied_W 是实际热输入，target_W 与 hits 是最后一次投影。
用尽 max_iterations 后保留已完成历史，返回 unresolved 及
blocked.retrace 中的最后尝试。光照保持预紧步设置，未解析单周期内
振动对光斑的影响。合成例中每 0.1 秒吸热从 46.5523 增至 46.6814 mJ。

### Beam motion within a harmonic cycle / 单周期内运动扫斑

In the illuminated mount_drift Python example above, insert these lines
before solving. 上述带光照的 mount_drift 例在求解前插入以下设置。

```python
job["beams"]["scan"]["placement"]["translation_m"][1] = .005
drive = job["vibration"]["harmonic"]
drive.update(drive_Hz=[5], base_m_s2=[0,0,0], base_imag_m_s2=[0,2,0])
drive["heat"].update(cycle_samples=16, cycle_frame="inertial")
```

With rebalance and retrace, choose at least three equally spaced phases
of a positive-frequency drive. At each slow iteration add the real part
of the starting displacement phasor times exp(i phase) to the trial end
geometry of all bodies. Rays stay fixed relative to the moving base by
default (cycle_frame="base"). For "inertial" use absolute displacement,
including base translation. Each projection has phases with phase_rad,
nodal_W and hits. Their mean nodal load is target_W. The applied map
after coupling feeds the thermal balance. With cycle_samples omitted
the original end-only projection remains.

The synthetic inertial sweep crosses the face diagonal. First-step
absorption for 8, 16 and 32 phases is 46.95675, 46.95755 and 46.95776 mJ.
This is a full-cycle mean at every slow step, even for a partial period
on the thermal clock. Use it when thermal ripple is negligible. Refine
both clocks, especially near moving screens. Narrow occlusions can be
missed. Rays still need a receiving face or blade at every sampled phase.

开启 rebalance 和 retrace 后，对正频驱动每周至少等距取三点。段首位移
相量乘 exp(i 相位) 后取实部，叠加到各体慢步试算末态。光束默认固定在
基座上，inertial 则按含基座平移的绝对位移追迹。每束 phases 列出弧度、
节点瓦数和交点，逐节点均值为 target_W，耦合后按 applied_W 回热。
不设 cycle_samples 时保持原来的段末投影。合成惯性系扫斑跨过三角形
对角线，8、16、32 相位首段分别吸热 46.95675、46.95755、46.95776 mJ。
即使慢步不足一周也用整周平均，限温度纹波可忽略。慢步与相位均须
加密检查，短暂遮挡可能漏采。每个采样相位仍需命中接收面或挡片。

### Re-equilibrate material pieces on a solid / 分片历史接实体重平衡

`os-physics --run-example analysis/chart_solid --fields solid/bulk_transfer,solid/history/1/resultants`

In contact_chart.solve supply solid_path with a single rigid support
patch on a P1 solid. List faces exactly as rebuilt.xyz_m with inward
chart normal. Keep the same support displacement datum as for anchor_m.
New partners start at zero anchor. For each mapped piece use three interior
samples with the parent triangle displacement and temperature basis. Rotate
material anchors into the new tangent plane. Recompute pressures and shear
by equilibrium under each absolute support_m. The initial state and
ledger remain the transfer record. Read solid.history for updated anchors
and forces at solid.sample_m, indexed by piece_index into provenance.

Give thermal.initial_K on the new mesh or supply bulk with old tetrahedra,
nodes, temperatures, common frame and unchanged material IDs. The latter
integrates intersections with complete same-material coverage. Use constant
volumetric capacities. bulk_J is relative to thermal.reference_K. Archived
sheet enthalpy stays separate. Prior work uses chart area. New tractions
and work use physical reference facet area, with friction_fraction entering
the bulk. No second deposit of prior work. Small motions, fixed material
partners and endpoint slip only. A step ending open can miss pre-release work.

实体仅一个刚性支承片，按重建顶点顺序绑定，材料图法向朝实体内部。沿用
锚点原有位移基准，换对象时锚点从零开始。每个交叠片三点积分，插值用
所属实体面的基函数。输入压力和剪力留作转移记录，每步按绝对位移重新
平衡，更新后的场见 solid.history。可直接给新初温或用 bulk 在同坐标系、
同材料编号和完整覆盖下按四面体相交转移体焓，限常热容。独立面焓不并入
体温。已有耗散按材料图面积累计，新功按实体参考面积分摊，不重复加热。
合成反向剖分初始体焓 2 J，旧耗散 10 µJ。滑移步 11.262 µJ 进入实体
（60%），开离后再压恢复 10 N。小运动固定配对，端点法可能遗漏开离前滑功。

### Two deformable chart partners / 双变形体接触图

Run `os-physics --run-example analysis/chart_pair --fields solid/initial_bulk_J,solid/history/1/resultants`.
In place of the rigid bath above, give patch.other in the same vertex order
as faces with distinct coincident nodes and opposite inward normals. Use
one combined structure, constrain each body and drive fixed DOFs through
steps[].prescribed_m. The three interior samples per piece use the same
barycentric weights on both faces. friction_fraction goes to faces and
the remainder to other. friction_to_support_J counts only external heat.
Either support accepts thermal.capacity_law in surface_contact format.
Use one common reference_K within all capacity ranges. The projected
quantity is nodal enthalpy integrated with vertex lumping. Each step
uses the integrated affine capacity for bulk_J. No sliding search.

合成两体同用一套装配坐标，other 按 faces 顶点顺序给出重合但独立的
对面节点，法向相反。分别约束，固定自由度用 prescribed_m 驱动。
每片三点按同一重心系数向两体传力传热，摩擦热按 60% 和 40% 分摊。
刚性和双体均可设仿射体积热容，公共焓基准须在各材料范围内。
两个边长 1 cm 方块初温 301、299 K，积分初焓 0.995 J。泊松比为零，
压下 2 µm 时两体和界面串联合力 8 N，滑动回热 16.067 µJ 后开离再压。
仅限小位移固定配对。

### Rebuild again from an accepted step / 已接受步重新建图

```python
from os_physics import contact_chart, examples
job = examples.load("analysis/chart_pair")
saved = contact_chart.solve(**job, snapshot_step=1)["snapshot"]
path = job["solid_path"]
path.update(bulk=saved.pop("bulk"), steps=path["steps"][2:])
path["thermal"]["times_s"] = [0, .01, .02]
again = contact_chart.solve(**saved, rebuilt=job["rebuilt"], solid_path=path)
print(again["solid"]["initial_bulk_J"])
```

Use a zero-based index or −1 for the last accepted step. Replace rebuilt
and path geometry together for a mesh change. Retain the original reference
coordinates, material axes and absolute displacement datum. Each interior
sample supplies two triangles between its vertex, the edge midpoints and
the centroid. This piecewise constant projection preserves integrated
force, sheet enthalpy and cumulative work with traction per chart area.
Moments can change as the sample locations change. Inspect the mapped
ledger against history resultants before re-equilibrating. Repeated splits
grow the mesh and can perturb stick/slip. Use a fresh local time axis.

按零起步号或 −1 取末步，同时更换目标图和实体网格，保留原参考几何、
材料轴和绝对位移基准。每个积分点用顶点到边中点和重心的两个三角形
表示，保留开离、锚点、累计滑程与耗散。牵引按图面积折算，合力、面焓
与累计功守恒。积分点位置改变可能影响力矩和粘滑，需对照转移账与原步
合量。每次细分片数增加。示例在滑动后重建，以新时间轴续算开离和再压，
体焓从 0.995016067 J 接续。

### Stopping and restarting coolant / 停泵和复流

```python
from os_physics import examples, layer_contact
job = examples.load("analysis/layer_contact")
job["thermal"]["coolant_streams"] = [dict(
    capacity_rate_W_K=[.2, 0., 0., .1], inlet_K=[295., 330., 290., 298.],
    segments=[dict(face=[name, 0, "all"], h_W_m2K=[1000., 250., 250., 800.],
                   capacity_J_K=.4, initial_K=295.)
              for name in ("cap", "pad", "base")])]
for row in layer_contact.solve(**job)["result"]["history"]:
    s, = row["coolant_streams"]
    print(s["outlet_K"], s["wall_out_W"], s["heat_out_W"], s["storage_W"])
```

In a transient solve, give scalar or per-interval capacity rate, inlet
temperature and wall coefficient. Give both constant capacity_J_K and
initial_K per stored segment. All segments need storage for zero flow.
The backward Euler balance in W is
`h A (Twall − Tout) = rate (Tout − Tin) + capacity (Tout − Told)/dt`.
Thus wall_out_W is heat leaving the solid, heat_out_W is net heat
advected out (in rejected_J), and storage_W charges the fluid (in stored_J).
During a stop, outlet_K gives the local mixed temperature. No transport
between cells. Supply h independently even at zero flow. Check time
resolution and mixing assumptions. Flow reversal and axial conduction
are outside this model.

Use [body, group] for each face in import_contact. Thermal pulse feedback
holds the preload interval settings and advances the stored fluid state
on accepted steps. Layer travel retains fluid by stream and segment index.
For fixed material pairs use field_store.stream for restart. Its audit
returns coolant_out_J integrated over time and coolant_storage_J computed
from the endpoint temperatures, both by stream.

瞬态热容流率、入口温度、壁面换热系数可给常数或每时段一值。储热段同时给
热容和初温，停流时所有段均须储热，独立指定停流换热系数。后向欧拉下，
壁面流出功率等于净带走功率加储热率，后两项分别计入排热和储热。
合成例停流两秒，各段独立混合，末段温度增至 297.832 K，流体总储热约
0.844 J，带走 0 J。复流一秒末温度 298.408 K，带走 0.04076 J。
不含逆流、轴向导热和水力求解，须核对混合假设及步长。
导入装配按 [体名, 面组] 指定，脉冲沿用预载时段设置，接受步才更新流温。
层行程按流道和分段序号传递流温。固定配对用 field_store.stream 续算，
audit 逐流道积分净带走热量，并由首末温度独立计算储热量。

### Reversible coolant / 流道换向

The following extension supersedes the forward-only limit above. Add
`reverse` to a stream as a boolean or one boolean per transient interval.
Use the inlet temperature of the active supply end and a nonnegative
capacity rate. Segment order in the report always follows the input,
including when the stream outlet is segment 0. At zero flow the selected
end has no thermal influence. Storage stays with each physical segment.

在前一节停泵示例求解前加入下列设置即可换向。热容流率保持非负，
入口温度随实际供液端给定。段序及储热历史按输入固定，逆流先经过末段，
从第 0 段流出。零流量下换向不影响储热，仍不含轴向导热。

```python
job["thermal"]["coolant_streams"][0].update(
    reverse=[False, True, False, True], capacity_rate_W_K=[.2, .1, 0., .3])
```

Synthetic second interval / 合成第二时段：330 K → 296.714814 K，
`heat_out_W` = −3.328519 W. The fluid supplies heat / 流体供热。

### Pressure-driven coolant branches / 压力驱动的流道网络

```python
from os_physics import hydraulic, examples, layer_contact
ports = dict(left=dict(pressure_Pa=[300., 0., 100., 300.], temperature_K=295.),
             right=dict(pressure_Pa=[0., 300., 100., 0.], temperature_K=298.))
branches = [dict(a=a, b=b, resistance_Pa_s_m3=r*1e9,
                 segments=[dict(face=[name, 0, "all"], h_W_m2K=800.,
                                capacity_J_K=.4, initial_K=295.)])
            for a, b, r, name in (("mid", "right", 1., "base"),
                                  ("left", "mid", 3., "pad"),
                                  ("left", "mid", 1.5, "cap"))]
net = hydraulic.solve(ports, branches, heat_capacity_J_m3K=2e6, intervals=4)
print(net["pressure_Pa"]["mid"], net["flow_m3_s"])
job = examples.load("analysis/layer_contact")
job["thermal"]["coolant_streams"] = net["coolant_streams"]
for row in layer_contact.solve(**job)["result"]["history"]:
    print(sum(s["heat_out_W"] for s in row["coolant_streams"]), row["imbalance_J"])
```

Use fixed gauge pressures and supply temperatures at external reservoirs,
constant or per interval. Omit intervals for a single operating point.
Each branch has an ordered wall stream. Positive volume flow goes from a
to b, with Q = (Pa − Pb)/R. Positive net_supply_m3_s leaves a reservoir.
Each connected component needs a reservoir. For this synthetic case the
parallel pair gives 1e9 Pa s/m³, equal to the trunk. The midpoint holds
150, 150, 100 and 150 Pa, and the trunk carries +150, −150, 0 and +150
µL/s. The first mix weights pad and cap outlet temperatures 1:2.
Internal junctions conserve volume, with one fluid and ideal instantaneous
mixing of current-step outlet enthalpies. Generated inlet_K values at
junctions are placeholders replaced in the implicit solve for moving fluid.
Keep all streams together. At zero flow supply stored segments as above.

适用小型稳态线阻管网，瞬态逐段给定储槽表压与供液温度，流量随即响应。
各连通分量至少一个定压储槽，支路正向从 a 到 b，储槽净供液量以流出为正。
合成例并联等效阻力等于总管阻力，首段总流量 150 µL/s，pad 和 cap 按
1:2 混合，第二段反向分流，第三段停泵，第四段复流。内部节点无容积，
流动时由当前步上游出口焓同步确定入口温度，覆盖生成输入中的占位值。
全网流道一并传入，停泵仍需逐段储热。各段独立给换热系数。

Assumptions / 假设：constant volumetric heat capacity and resistance,
prescribed h, dense pressure solve for small networks, no fluid inertia,
viscous heating or driven recirculation loops / 容积热容及阻力恒定，小型稠密
求解，不含流体惯性、黏性产热及强制环流。

### Pump curves and recirculation / 泵曲线与闭环

To drive a closed loop, continue from the branches above. Give one pressure
reference per closed component, omitting temperature. This junction still
mixes all returning fluid. It supplies no external mass or heat. Pressure
ports with temperature still act as reservoirs in open circuits.

沿用上节的 branches。每个封闭连通分量只给一个压力参考点，省略温度。
该点仍按回流焓混合，无外部补液和换热。带温度的定压端仍代表开放储槽。

```python
branches[0].update(b="left", pump=dict(
    head_Pa=[300., 800., 0., 300.], curve_Pa_s2_m6=1e16))
net = hydraulic.solve(dict(left=dict(pressure_Pa=500.)), branches, 2e6, intervals=4)
print(net["flow_m3_s"][0], net["pump_power_W"][0])
job = examples.load("analysis/layer_contact")
job["thermal"]["coolant_streams"] = net["coolant_streams"]
for row in layer_contact.solve(**job)["result"]["history"]:
    print(sum(s["heat_out_W"] for s in row["coolant_streams"]), row["imbalance_J"])
```

Each optional pump has signed pressure rise H = H₀ − K Q |Q| from a to b,
so R Q = Pa − Pb + H. Supply nonnegative shutoff pressure H₀ (scalar or
per interval) and constant nonnegative K. At zero H₀ the quadratic loss
remains. Backflow uses the same signed law, without a check valve.
The synthetic loop has 2e9 Q + 1e16 Q² = H₀ in forward flow, giving
100, 200, 0 and 100 µL/s. Hydraulic power H Q equals resistor dissipation
(20, 80, 0 and 20 µW). Neither term enters the thermal model.
A damped pressure solve determines flow, then the wall solve closes all
inlet temperatures simultaneously. Net advected heat cancels over the loop,
while coolant storage can change. Provide an external heat sink for steady
heat rejection. Use small networks as cycle closure is dense in stream count.

支路可设泵，正向压升 H = H₀ − K Q |Q|，满足 R Q = Pa − Pb + H。
给定非负关断压升（常数或逐时段）和非负常系数 K。停驱仍有二次阻力，
逆流按同式延拓，无止回阀。合成算例总流量依次为 100、200、0、100 µL/s，
泵水力功率 20、80、0、20 µW 与线阻耗散相等，两者均未计入热源。
逐段阻尼迭代求压力后，热求解同步消去各入口温度。环内净平流带热为零，
流体仍可储热。稳态排热需另设外部热沉。环路按流道数稠密求解，限小网。

### Axial conduction within branches / 支路内轴向导热

Continue from the pump example. Move the cap segment onto the trunk,
keeping the pad as the return path. This synthetic case retains fluid
storage and conducts even during the third interval with the pump off.

沿用泵例。将 cap 流段移入总管，pad 作为回路。合成算例保留流体储热，
第三段停泵时仍能导热。

```python
a, b, c = branches
a.update(axial_W_K=[.2])
a["segments"].append(dict(c["segments"][0], initial_K=315.))
net = hydraulic.solve(dict(left=dict(pressure_Pa=500.)), [a, b], 2e6, intervals=4)
job["thermal"]["coolant_streams"] = net["coolant_streams"]
for row in layer_contact.solve(**job)["result"]["history"]:
    cells = row["coolant_streams"][0]["segments"]
    print([s["axial_out_W"] for s in cells], row["imbalance_J"])
```

On a hydraulic branch or wall stream give one constant nonnegative W/K
per adjacent pair, in input order even on reversal. Positive links enable
a dense implicit solve within that branch, with insulated ends. Across
junctions only the flow transports heat. Each cell reports net outward
conduction ∑ Gᵢⱼ(Tᵢ − Tⱼ) as axial_out_W, so wall_out_W equals storage_W
plus heat_out_W plus axial_out_W. These internal fluxes cancel in each
branch. Omit links for the original advection and storage model.

水力支路或壁面流道按输入顺序给定每对相邻流段间的恒定非负热导，单位 W/K。
换向时无需重排。存在正热导时，支路内稠密隐式联立，两端轴向绝热，
跨节点仅靠流动传热。逐段报告净导出功率 axial_out_W，壁面供热等于
储热率、净平流带热与净导出功率之和。支路内导热总和为零。省略时沿用原模型。

### Heat exchange between branches / 跨支路换热

Continue with the two branches from the axial example. Connect the hot
cap fluid to the return path through a massless exchanger. This link
transfers heat without moving mass, including when the pump stops.

接上例，用无热容的换热器连接 cap 流段与回路流段。仅传热，无质量交换，
停泵时仍起作用。

```python
a.update(exchange=[dict(segment=1, to=[1, 0], W_K=.4)])
net = hydraulic.solve(dict(left=dict(pressure_Pa=500.)), [a, b], 2e6, intervals=4)
job["thermal"]["coolant_streams"] = net["coolant_streams"]
for row in layer_contact.solve(**job)["result"]["history"]:
    print([[s["exchange_out_W"] for s in t["segments"]]
           for t in row["coolant_streams"]], row["imbalance_J"])
```

On a branch or wall stream, specify each pair once. Use zero-based input
indices for the local segment and target [stream, segment], unchanged
on reversal. A positive constant G in W/K adds G(Tᵢ − Tⱼ) to the outgoing
power of i and its opposite to j. Add exchange_out_W to the cell balance
above. It sums to zero over the whole network. All fluid temperatures
are eliminated together, dense in total segment count. Use small networks
and avoid double counting conduction already resolved in solid walls.

支路或流道上每对仅给一次。按输入顺序从零编号，给本段及目标 [流道, 段]，
换向不改编号。正恒定热导 G（W/K）使本段向外传热 G(Tᵢ − Tⱼ)，对端相反。
上节逐段热账另加 exchange_out_W，全网合计为零。所有流段同步稠密消元，
适用于小网。避免与已显式建模的固壁重复传热。

### Flow inertia and restart / 流体惯性与续算

Start again from the pressure-driven example's original three branches.
Use a pump pulse in a closed loop. The pump stops after 1 s but the
coolant keeps circulating. Pass identical intervals to both solvers.

从压力驱动例原始三支路重新开始。在闭环中驱泵一秒，停驱后仍有余流。
两个求解器使用相同的时段。

```python
branches[0].update(b="left", inertance_Pa_s2_m3=2e9,
                   pump=dict(head_Pa=[400., 0., 0., 0.], curve_Pa_s2_m6=0.))
net = hydraulic.solve(dict(left=dict(pressure_Pa=500.)), branches, 2e6,
                      intervals=4, dt_s=[1., 1., 2., .5])
print(net["flow_m3_s"][0], net["kinetic_energy_J"][0])
job = examples.load("analysis/layer_contact")
job["thermal"].update(times_s=[0., 1., 2., 4., 4.5], coolant_streams=net["coolant_streams"])
for row in layer_contact.solve(**job)["result"]["history"]:
    print(row["imbalance_J"])
```

Give constant branch inertance L ≥ 0 (ρ length / area for a uniform tube).
With any positive L, supply positive dt_s as a scalar or list. The implicit
balance is L(Q − Qold)/Δt + RQ = Pa − Pb + H. The first term is reported
as inertial_drop_Pa and LQ²/2 as kinetic_energy_J. End flows feed the
wall solver. Start at rest or pass a balanced signed initial_flow_m3_s
list in branch order. Restart fluid temperatures separately. This synthetic
loop has L/R equivalent to 1 s and gives 100, 50, 16.667 and 11.111 µL/s
by the backward Euler recurrence. The scheme loses L(Q − Qold)²/2 per
step in addition to physical resistance. Refine steps to check timing.
No compressibility, water hammer or conversion of pump work to heat.

各支路给非负常惯性 L（均匀管为密度乘长度除以截面积）。存在正惯性时
给正步长常数或逐步列表。后向欧拉动量式见上，报告惯性压降与步末动能。
壁面使用步末流量。默认静止，也可按支路顺序给节点平衡的有符号初流量
initial_flow_m3_s，续算时另传流段温度。合成回路时间常数 1 s，
按离散递推得 100、50、16.667 和 11.111 µL/s。除线阻耗散，每步还存在
L(Q − Qold)²/2 数值耗散，需细化步长核对时序。未含可压缩性、水锤或泵功转热。

### Body storage and hot spots / 分体储热与热点

```python
from os_physics import examples, import_contact
job = examples.load("analysis/mount_drift")
job["vibration"]["body_heat"] = True
v = import_contact.solve(**job)["vibration"]
print(v["body_heat"]["hot"])
print(v["harmonic"]["responses"][0]["heat"]["body_heat"]["hot"])
```

For pulse heat and each available slow harmonic history, read body_heat
by mesh name. history starts with zero stored_J, then gives each interval's
signed solid enthalpy change (vertex lumping, constant or affine capacity)
and endpoint volume_mean_K, peak_K and local Gmsh peak_node_tag. Totals
span only the returned segment, including on restart. peak_time_s uses the
first sampled maximum on the pulse or slow clock. Refine space and time
separately. Tie, core and fluid storage remain outside this solid summary.
Use import_contact.body_heat(case, history) independently for a fixed
assembled mesh, including initial time_s and nodal temperature_K.

设置 vibration.body_heat 后，脉冲及每个有慢步结果的谐振驱动按体名
给出历史。首行储热为零，后续为本步实体焓差（顶点集中、常或仿射热容）、
末态体积均温、节点峰温和局部 Gmsh 点号。汇总只含返回时段，含重启情形，
峰值时刻为脉冲或慢步时钟上首次采样最大值。须分别加密空间和时间。
拉杆、芯部和流体储热另计。独立调用 import_contact.body_heat(case, history)
时沿用同一装配网格，历史含初始时刻和节点温度。

### Inertial illumination during slip / 瞬态滑移中的惯性系光照

```python
from os_physics import examples, import_contact
job = examples.load("workflow/live_pulse")["inputs"]["assembly"]
del job["vibration"]["harmonic"]
pulse = job["vibration"]["transient"]
pulse["heat"].update(inertial=dict(velocity_m_s=[0,-10,0], substeps=2),
                     damping_fraction=.8, opening_substeps=16)
pulse["base_m_s2"] = [[0, 1e7*t, 0] for t in pulse["times_s"]]
v = import_contact.solve(**job)["vibration"]
print(v["pulse_heat"], v["transient"][-1]["heat"]["base_translation_m"])
```

With transient heat.retrace, inertial={} fixes all rays in the initial frame.
Set initial base velocity in m/s (default zero). Double integration of
piecewise linear base_m_s2 from zero translation gives base_translation_m
even at event cuts and after restart. Only ray intersections use absolute
motion. Without inertial the sources move with the base. Positive integer
substeps (default one) divides every merged drive, blade and heater
interval before contact event refinement. Every step solves dynamics and
heat together. Base motion, elastic deformation and temperature use the
implicit endpoint even during separate blade sweeps. Refine to resolve
short occlusions or sliding. This synthetic run deposits 7.7790 µJ from
light, 2.8665 µJ from drag and 0.0160 µJ from slip including release.

瞬态 heat.retrace 下加 inertial={} 将各束光固定在初始坐标系。
基座初速默认零，按分段线性加速度从零位移积分两次，事件切步和
重启沿用同一轨迹。仅光线求交使用绝对运动，不加 inertial 时光源随基座。
substeps 为正整数，默认 1，在接触事件加密前等分合并的驱动、挡片
和加热器时间段。每步联解动力和热。即使另有挡片扫动，基座平移、
弹性变形和温度都用隐式末值，短遮挡与滑移须加密。合成例光照、
阻尼和含开离的摩擦分别沉积 7.7790、2.8665 和 0.0160 µJ。

### Base velocity events / 基座速度事件

In the inertial illumination example, set
`pulse["heat"]["inertial"]["turns"] = True` to solve heat and motion at
interior zeros of each nonconstant base velocity component. The quadratic
velocity can cross zero twice even when its endpoint signs agree. Coincident
cuts share a solve. Use the returned time_s for stop_s. These events alone
do not locate optical edges or prove a peak temperature.

在惯性光照例中加 turns=True 可在各非恒定基座速度分量的内部零点联解
热与运动。即使端点同号也能捕获两次反向，重合事件共用一次求解。
可用返回的 time_s 断点续算。仅分割速度零点仍不能定位光斑边缘或验证峰温。

### Inertial edge crossings / 惯性扫斑跨边

Set `pulse["heat"]["inertial"]["crossings"] = True` to integrate the
cubic base translation within each pulse step, optionally with affine
blade motion. Elastic shape and temperature remain at the implicit endpoint.
Projected triangle coordinates and depth differences are cubic, including
specular collection. Split at their roots and use two Gauss samples per
interval. With constant absorption this integrates cubic nodal weights.
Inspect projections.samples for time_s, weight_s, base_translation_m and hits.
A ray missing all active faces deposits zero. missed_reference_J counts
its reference absorbed energy, **not** incident energy. Keep the launch point
upstream throughout travel. Preload and default endpoint projection still
require coverage. Refine substeps for nonlinear coatings, feedback and
temperature extrema. Optical samples do not add thermal solves.

crossings=True 在每个动力步内按三次基座平移和可选线性挡片平移积分，
弹性变形与温度仍取隐式末值。用投影重心坐标和深度差的根分段，每段
两点高斯积分。恒定吸收时可积准三次节点权重。每束 samples 给出采样
时刻、秒权重、基座平移与命中详情。未命中任何面时沉积为零，
missed_reference_J 统计漏掉的参考吸收能量，不能当成入射能量。
发射点须全程处于上游，预载和默认末点追迹仍要求覆盖。
光学采样不增加热求解次数，非线性膜、反馈和温度极值须另加密 substeps。

### Pump drive and fluid energy / 泵驱动与流体能量

For each branch interpret the pump as an ideal head source in series
with drag K|Q|³ W (`pump_drag_W`). The signed net `pump_power_W` is
P = H₀Q minus drag. Give optional `pump.drive_efficiency` η in (0,1]
and nonnegative `pump.idle_loss_W` B, constant or per interval, default
1 and 0. The drive input is B + H₀Q/η for forward flow or B + ηH₀Q
for reverse flow, assuming recovery. Set B to zero when switched off.
`drive_loss_W` is this input minus H₀Q. Pump heat is drag plus drive loss.
Use a separate linear R for the remaining pipe dissipation. This assumed
split requires independent drive data for physical calibration.

Each step satisfies the following balance, using end powers and branch
pressure work (Pa − Pb)Q. For steady or quasi-steady flow the power
difference on the left vanishes. Only the two heat terms are physical
dissipation. Kinetic change can have either sign.

    Δt (pressure_power_W + drive_input_W − resistance_heat_W − pump_heat_W)
      = kinetic_change_J + time_discretization_loss_J

逐支路假设理想压源串联泵内二次阻力，泵净水力功率为 H₀Q 减 K|Q|³。
驱动效率 η 与空耗 B 可设常数或逐时段给定，默认 1、0，关机需将空耗设零。
正向驱动输入为 B + H₀Q/η，反向假设可回收，为 B + ηH₀Q。
驱动输入减 H₀Q 为驱动损失，加泵内阻耗即泵热。另计管阻热 RQ²。
上式压力功率按两端压差乘流量，均用步末功率。稳态与准稳态左侧功率差为零。
动能增量可正可负，时间离散耗散不作热源。此分配假设需独立驱动数据标定。

### Heating the coolant / 流体回热

Continue the inertial loop above, with 80% drive efficiency. Route half
of pump heat and all pipe heat into the fluid. Each branch has one cell.

沿用惯性回路，驱动效率 80%，泵热一半和全部管阻热进入流体。每支路一段。

```python
branches[0]["pump"]["drive_efficiency"] = .8
for branch in branches:
    branch["heat_to_segments"] = dict(resistance=[1.])
branches[0]["heat_to_segments"]["pump"] = [.5]
net = hydraulic.solve(dict(left=dict(pressure_Pa=500.)), branches, 2e6,
                      intervals=4, dt_s=[1., 1., 2., .5])
job["thermal"]["coolant_streams"] = net["coolant_streams"]
for row in layer_contact.solve(**job)["result"]["history"]:
    print(sum(s.get("source_W", 0.) for s in row["coolant_streams"]), row["imbalance_J"])
```

The synthetic first second delivers 5 µJ from the drive and 20 µJ from
the resistors to the fluid. Another 5 µJ of drive loss stays outside the
model. The 10 µJ kinetic gain and 10 µJ time integration loss never enter
the thermal source. Fractions are nonnegative per original segment, with
sum at most one separately for each loss type. Unassigned shares are
external. By default no heat is routed. Alternatively prescribe nonnegative
segment `source_W` directly, constant or per interval. Position stays
fixed during reversal. Use storage for stopped flow. Flow properties are
independent of temperature.

Cell and stream reports show nonzero `source_W`. Add it to wall_out_W
in the cell balance. It counts once in input_W and input_J. A field store
audit includes nonzero coolant_source_J by stream within source_J.

合成首秒流体得到 5 µJ 驱动损失与 20 µJ 管阻热。另有 5 µJ 驱动损失留在模型外，
10 µJ 动能增量与 10 µJ 数值损失均不计入热源。两类分配系数分别按原流段
顺序给非负列表，各自总和至多为一，余量外排，默认均不回热。也可直接给各段
非负热源 source_W（常数或逐时段），与支路分配互斥。逆流时位置不动，
停流须给储热参数。水力参数不随温度变化。段和支路报告非零 source_W，
段平衡时将其加到壁面来热，总输入仅计一次。场存储审计将非零流道热源逐路
列为 coolant_source_J，已包含在 source_J 中。

### Moving layer entry / 移动层进入

In `layer_contact.solve` with `travel_m` and `carry_friction=True`, set
`trace_entry=True` to trace each final upper material sample backwards
along the relative xy translation. The last entry through the lower
rectangle or out of its holes starts a relaxed spring at the previous
elastic jump evaluated on the new pair. Only subsequent rigid travel
loads it. Inspect per-seat `friction_history` after the first pose for
`residence_fraction` in sample order and quadrature `entered_m2`.
Refine `travel_substeps` for material lost
before the endpoint and changes in pressure or elastic motion.

移动层开启 travel_m、carry_friction 和 trace_entry，沿相对平移反查上层材料点
最近一次进入下层矩形或离开孔洞的时刻。以新配对处上一步弹性位移差为松弛基准，
仅计进入后的刚性行程。首姿态后逐座读取 friction_history 的样点驻留比例
residence_fraction 和新进入积分面积 entered_m2。
步末前退出、压力与弹性变化仍需加密 travel_substeps。合成算例
`test_travel_path.TravelPath.test_entry_work` 验算 20 kPa × 800 mm² ×
(10 mm − 0.2 µm) = 0.1599968 J，含两面材料累计量和回热。

Add `trace_normal=True` with `trace_entry` to clip the affine effective
gap path at separation or closure. The generated ordered single-step
contact_state stores previous_jump_m and residence_fraction. Retained
samples recover their donor gap and shear. New or previously open sites
use the previous displacement on the new pair, relaxing at the later
of geometric entry and closure. Separation uses the shrinking-disk
release integral. Closed-to-closed retained samples keep endpoint work.
Only final overlap samples contribute. Refine travel_substeps for
earlier exits and changes of direction. Thermal conduction remains
endpoint based. Friction heat uses interval work.

加 trace_normal 按线性有效间隙截断法向开闭。保留点沿用来源间隙和剪应力，
新增或原已打开的点用新配对上一步位移，在几何进入和闭合两者较晚处松弛。
分离用收缩摩擦圆积分。持续闭合点仍按末态算功，仅累计末态搭接样点，
提前离开和中途转向需加密 travel_substeps。热传导仍取末态，回热按区间功。
合成 test_partial_normal 在半步分离、次步中点正交再闭合时分别核对
29.09091 和 28.8 µJ，test_entry_derivative 以差分核对黏滑切线。

### Thermal feedback to flow / 温度反馈流量

`hydraulic.solve` accepts resistance_Pa_s_m3 per interval.
Use `hydraulic.couple(layer, ports, branches, heat_capacity_J_m3K, laws, tolerance_K=1e-7)`
for layer_contact without preassigned streams. Move each
branch resistance into its corresponding law. Give temperature_K knots,
positive resistance_Pa_s_m3 values, seed_K and optionally positive pump
drive_efficiency values up to one instead of a pump setting. Each pass
interpolates at the branch outlet for that interval, solves all flows
and replays the wall history from the original state. Inspect evaluated_K,
outlet_K and residuals_K. No extrapolation. The bound controls the
temperature mismatch only. The outlet is a lumped proxy for the branch.

未指定流路时可按支路出口温度反馈。每支路给温度表、阻力表、
迭代初温，可把泵效率也移入表中。逐轮从初态重算流量和壁温，越界或超预算
明确报错。出口仅代表集中温度，容差仅约束温度迭代差。
test_feedback 用合成 100 Pa 泵和换向压差核对流量、正向驱动及反向回收。

### Optical feedback clock / 光路切换反馈时钟

```python
from os_physics import examples, import_contact
job = examples.load("workflow/blade_pulse")["inputs"]["assembly"]
pulse = job["vibration"]["transient"]
pulse.update(times_s=[0,20e-6], loads=[[],[]])
pulse["heat"].update(
    inertial=dict(velocity_m_s=[0,500,0], crossings=True, feedback_step_s=1e-6),
    blade_sweeps=dict(scan=dict(times_s=[0,20e-6],
                                translation_m=[[0,0,0],[0,.002,0]])))
v = import_contact.solve(**job)["vibration"]
print(v["optical_feedback"]["intervals"])
```

With crossings enabled, positive feedback_step_s bisects a trial when
samples within it change hit status, triangle or blade on either leg.
Each half solves mechanics, optical deposition and heat again, until the
change disappears or the step meets the specified duration. The elastic
shape and temperature still use each substep's implicit endpoint. Use
substeps to refine smooth motion or changes hidden by the endpoint shape.
Restart on the original merged grid, outside adaptive subdivisions.

Intervals follow transient.times_s clipped to the returned history.
Energy sums use accepted steps only. The first sampled peak includes
both ends and gives a zero-based assembly node index. Check peak and
energy convergence separately. In this synthetic example 16 accepted
steps deposit 12.88208 µJ with peak 323.479129 K at 10 µs and final
maximum 323.478837 K.

启用 crossings 后，若同一试步内任一段光路的命中状态、三角形或挡片
发生变化，正数 feedback_step_s 触发二分。两半分别联算动力、光照和热，
直到变化消失或步长满足要求。弹性形状和温度仍取各子步隐式末值。
平滑运动或末态形状掩盖的变化需用 substeps 另加密。断点选原合并网格时刻。

intervals 按 transient.times_s 分段并裁到返回时段。能量仅累加接受步。
节点峰温含两端，取首次采样最大值，装配节点序号从零起。峰温与能量
要分别检查收敛。合成例接受 16 步，沉积 12.88208 µJ，10 µs 时峰温
323.479129 K，末态最高 323.478837 K。

### Work up to departure / 移动层退出功

With `layer_contact.solve`, add `trace_exit=True` to `trace_entry=True`
and `carry_friction=True`. Use `allow_detach=True` for zero final overlap.
The solver follows each previous upper quadrature point along the relative
xy translation until its first lower boundary or hole. At that fraction
it evaluates a radial return with affine elastic motion at the old pair,
including normal closure or earlier release. There is no endpoint force
from the lost segment. The old pair receives the work on both material
maps and splits the heat during thermal iteration. Per-seat `exit_work_J`
is included in incremental and cumulative totals when departures occur.
Sample arrays remain in final order. Add `history[0]["departure"]["slip_work_J"]`
to final sample work for the interval, using `previous_indices` into the
previous sample array. The two quadratures approximate different portions
of the path. Refine the surface mesh for partial exits and travel_substeps
for renewed contact, changing pressure and the lower heat footprint.

在移动层求解中同时开启 carry_friction、trace_entry、trace_exit，完全离开时
允许 allow_detach。按两层相对平移，正向追踪上一步上层积分点至首次越界或入孔。
在旧配对上按线性弹性位移路径算到退出，含法向闭合或提前释放。退出段无末态力，
功记入两侧材料场并按指定比例参与热迭代。发生退出时，每座 exit_work_J
已计入步功和累计功。末态样点数组不变，另见 departure 的 previous_indices
和 slip_work_J。部分退出需加密面网格，反复穿孔、压力变化及下层受热位置
需加密 travel_substeps。合成 test_departure_heat 对照 20 kPa × 1600 mm² ×
(20 mm − 0.2 µm) = 0.6399936 J，test_depart_partial_and_empty_seat 验算
起始半搭接、相邻座为空、沿负 y 离开及 1∶3 分热。

### Prescribed layer rotation / 规定平面转动

In `layer_contact.solve`, pair `travel_m=[{}, {"cap":[.001,0]}]` with
`yaw_rad=[{}, {"cap":.5, "pad":-.2}]` for two stages. Angles are absolute,
unwrapped radians about +z through each translated outer rectangle center.
An omitted name has zero yaw at that stage. Hole walls and named faces
follow the mesh. Constraint axes, loads and elastic displacement vectors
use the common frame. The first pose seats the assembly. Subsequent poses
pull upper samples back to their original sites, carrying tangent springs
with the lower layer frame. Each sample slips along its own relative
chord. Use carry_friction, trace_entry, trace_normal and trace_exit to
include entry, separation and departure heat. Initial charts use upper xy before placement and rotate spring
vectors with the lower frame. Set project_shear=True
to preserve both first moments on the retained region. With yaw maps,
the projection report uses current_world_xy for the new positions of
upper material and the co-rotated shear before applying the new stroke
and Coulomb return. Without yaw maps the original donor coordinates apply.

With yaw maps, travel_substeps divides each interval uniformly in center
translation and angle. There are no automatic edge cuts. Refine for
arc length, changing directions and brief contacts. One unresolved
full revolution can produce a zero chord. End forces and conduction
use the rotated mesh, with the original small-strain solid assumptions.

在两阶段移动层中可同时给出上述 travel_m 和 yaw_rad。每层绕平移后外矩形
中心沿 +z 转动，角度为不折返的绝对弧度，省略取零。孔壁和面名随网格动，
约束轴、力和弹性位移仍按公共坐标给定。首姿态就位，此后反查上层材料点，
切向弹簧随下层转动，逐点按相对弦向滑移。可同时开启进入、法向和退出追踪，
初始图表使用未就位上层 xy，弹簧向量随下层旋转。可叠加 project_shear 保留共域剪力
及两轴一阶矩。给出转角表时按上层材料新位置和随下层转动后的剪力在当前
世界坐标中统计投影，再加载本步行程并作摩擦圆返回。无转角表仍按原来源坐标
统计。test_rotating_shear_moments 验算共同转 90° 后负 y 剪力 8 N，
两轴一阶矩 −0.16、−0.168 N·m，新增滑功为零。给出转角表时 travel_substeps 均分位移和角度，
无自动切边。弧长、换向和短暂接触需细分，一步整圈会漏算行程。末态力和
导热按转后网格求解，沿用小应变假设。合成 test_shared_turn_and_relative_chord
核对同心共转零功和相对转角 0.2 rad 的逐点弦长功，test_partial_turn 核对
正方形转 45° 后的搭接比例 2(√2−1)、退出功及累计量。

### Distributed hydraulic feedback / 分段水力反馈

In hydraulic.couple replace a law's resistance_Pa_s_m3 with
segment_resistance_Pa_s_m3, one table per physical segment on the same
temperature_K grid. Series resistances add at each interval end. An
optional zero-based pump_segment selects the local temperature for
drive_efficiency. Otherwise efficiency follows the outlet, which swaps
ends on reversal. Inspect evaluated_segments_K and segment_resistance_Pa_s_m3
by branch, segment and interval. Heat routing still uses explicit
heat_to_segments shares. With travel_m the flow and sources are held over
travel_substeps and the temperature iteration uses only stage endpoints.

每段用自身混合温度查表，串联相加。换向时保持原段序，泵效率可指定从零开始
的固定测温段，省略按流向出口。阻力热仍按显式比例分配。移动子步内流量和
热源保持，按输入阶段末温度反馈。合成 test_moving_series 以两段不同斜率
核对正向、换向、停流、重启的压差除以总阻力、固定测温效率和每个子步热账。

When combining project_shear with trace_entry, newly entered sites
start relaxed. Redistribute projected loads over retained closed donors
by area-weighted least squares to match force and both first moments.
Inspect error_N and error_first_Nm before using the result. Sparse
support can leave residuals or concentrate traction beyond the friction
cone. Moments refer to endpoint overlap before slip return. Subdivide
re-entry across holes to resolve loss of contact between endpoints.

保矩与进入追踪并用时，新进入样点从松弛状态开始。面积加权最小二乘只在
保留的闭合来源点上重分配投影载荷。样点不足时可能有残差或超过摩擦锥，
需核对 error_N 与 error_first_Nm。目标为两端共域且在摩擦返回之前，
穿孔再进入需细分。合成 test_moments_and_departures 同查进入、退出功、
力矩和热账，test_rotated_chart_seed 核对共转后初始锚点积分。

### Predict motion during optical sweeps / 扫斑步内形变预报

In the example above add shape_slices=2 inside inertial. With crossings,
integrate the linearly interpolated endpoint velocities backwards from
the current Newmark trial position. Freeze relative deformation at each
slice midpoint and integrate the base and blade motions within the slice.
Each projection sample records shape_fraction. The temperature remains
the implicit trial endpoint. Refine both slice count and feedback clock.
A short crossing between midpoint shapes can still be missed.

在上述 inertial 增加 shape_slices=2。由试步末位置和线性插值速度回推
各小段中点形变，再积分段内基座和挡片运动。温度仍用隐式末态，短暂穿越
可能漏采。合成例 16 个接受步，输入 12.882076 µJ。substep_peak_K
为含端点的节点采样峰，兼容旧 peak_K。continuous_peak_K 为空，
表示未确定连续峰。The sampled peak includes both ends. A null
continuous_peak_K means the continuous maximum is unresolved.

### Pump commands inside thermal stages / 热阶段内泵指令

Pass `flow_times_s=[0., .5, 1.25, 2.]` to `hydraulic.couple` on a two-second
job. All lists for pressure, reservoir temperature, pump head, idle loss,
prescribed efficiency, wall film coefficient and direct segment source
then use the three command intervals. Scalars remain constant. Each
command applies through its right endpoint. The solver inserts all thermal
and motion cuts and iterates resistance, efficiency, flow, segment heat,
and storage on the union. Read `times_s`, zero-based `command_index`
and `stage_index` next to hydraulic results. Use `np.diff(out["times_s"])`
for integrating power. For a moving stack with precomputed streams,
pass their `coolant_times_s` directly to `layer_contact.solve`.

首阶段保持初始姿态。启用 travel_substeps 时，后续阶段的位姿、指定
位移按原路径插值，其他载荷分阶段保持。不启用时保持本阶段指定姿态。
泵指令可在热步内换向，流体惯性仍按每个合并子步后向欧拉，须自行检查
时间收敛。省略 flow_times_s 时沿用阶段末反馈。合成 test_pump_clock
在静止和移动两种条件下以压差、惯性递推、分段蓄热和壁面热账核验。

### Material visits across holes / 穿孔重入和连续驻留

For a timed moving stack, give upper-layer xy points in metres in the
assembly frame before applying any travel or yaw. For example, on a solid
cap use `sites = {"cap": [[.025, .02]]}`. Read
`layer_contact.residence(job, sites)["cap"][0]` for the first site's
positive-duration coverage intervals over the adjacent lower solid.
The first pose is held. Subsequent translations and unwrapped yaw
interpolate linearly. Hole rims belong to the solid. A zero-duration touch
does not count as a visit. Use `residence_sites_m=sites` with timed
`travel_substeps` in solve to insert entry and exit cuts into the
mechanical and thermal path. Read the same report under `residence`.
Hydraulic feedback with flow_times_s includes those cuts as well.

点按移动和转动前的装配坐标给出。intervals_s 保留每段进入到退出时间，
reentries 统计首次覆盖后的再次进入次数，total_s、longest_s、current_s
分别为总驻留、最长连续驻留和末态连续驻留。双孔往返合成试验 9 s 内
重入四次，总驻留 7 s，最长 2 s，末态 0.5 s。转动时须给 yaw_scans，
同一格内双根仍可漏检，应加密复核。几何覆盖忽略弹性变形和法向分离，
不能当作受压时长。只切指定点事件，摩擦功仍需检查空间和时间离散。

With yaw, set yaw_scans and check refinement for multiple crossings within
a scan cell. Coverage ignores elastic displacement and normal separation.
Only selected sites trigger extra cuts. Check friction work under spatial
and temporal refinement.

### Temperature during a sweep / 扫斑步内温度

On a fresh workflow/blade_pulse assembly, keep the original retrace
and use the following transient in place of the optical clock example.

从新加载的 workflow/blade_pulse 装配输入开始，保留原有 retrace，
用下列瞬态替换上文光路切换时钟示例，不另加挡片运动。

~~~python
pulse = job["vibration"]["transient"]
pulse.update(times_s=[0,20e-6], loads=[[],[]])
pulse["heat"].update(inertial=dict(crossings=True, shape_slices=2,
    feedback_step_s=2.5e-6, feedback_change_K=5e-5))
v = import_contact.solve(**job)["vibration"]
print(v["optical_feedback"])
~~~

Positive feedback_change_K enables linear nodal temperature interpolation
from the accepted start to the implicit trial end at each optical Gauss
point. Inspect temperature_fraction alongside the frozen midpoint
shape_fraction. If any nodal endpoint change exceeds the requested
kelvin increment and the step exceeds feedback_step_s, discard the trial
and solve both halves, including contact, dynamics and heat. Check
max_node_change_K and over_limit_steps (zero-based within each drive
interval) for increments remaining above the target. This is a refinement
trigger. Small endpoint changes can hide interior extrema. Omit
feedback_change_K to retain endpoint optical temperatures.

给正温变目标后，按每个光学高斯点的时刻在已接受起温和试算末温间
线性插值节点温度。温度插值比例与形变中点比例分列。任一节点温变
超过目标且步长大于指定时限，就放弃试步，分两半各自重算接触、动力与热。
每个驱动区间内报告最大节点温变及仍超目标的步号（从零开始）。
该目标只触发加密，端点温变小仍可能漏掉内部极值。省略时沿用末温。

Synthetic example above uses four accepted steps, input 13.171786 µJ,
node sample maximum 323.479159 K. Only accepted increments enter the
energy ledger. substep_peak_K covers accepted endpoints, including the
initial node values. continuous_peak_K stays null. The separate analytic
test_temperature_quadrature integrates a linear 300 to 310 K ramp,
doubling absorbed power from 0.2 W over 2 s, to 0.6 J.

上述合成例接受四步，输入 13.171786 微焦，节点采样峰 323.479159 K。
能量账只累计接受步，采样峰含起点和接受步末节点，连续峰仍未知。
独立解析对照为 2 秒内温度由 300 K 线性升至 310 K，吸收功率由
0.2 W 线性加倍，累计 0.6 J。

### Base rocking and face accelerometers / 基座摆动与面加速度计

```python
from os_physics import examples, project
j = examples.load("analysis/mount_harmonic")
j["vibration"]["harmonic"] = dict(drive_Hz=[1000], mass_per_s=500,
    base_rotation=dict(origin_m=[0,0,0], alpha_rad_s2=[0,0,100]),
    accelerometers=dict(sensor=["hot","joint"]))
v = project.run(j, "import_contact")["vibration"]
print(v["harmonic"]["responses"][0]["accelerometers"])

j = examples.load("analysis/mount_supports")
p = j["vibration"]["transient"]
p.update(base_rotation=dict(origin_m=[0,0,0],
    alpha_rad_s2=[[0,0,1e8*t] for t in p["times_s"]]),
    accelerometers=dict(foot=["cold","mount"]))
p["heat"]["damping_fraction"] = .8
v = project.run(j, "import_contact")["vibration"]
print(v["transient"][4]["accelerometers"], v["pulse_heat"]["damping_J"])
```

In either drive, base_m_s2 translates origin_m in the assembly frame.
Add angular acceleration crossed with each undeformed lever arm before
applying the complete mass matrix, including tie mass. Harmonic inputs
use peak xyz phasors with optional alpha_imag_rad_s2 at positive frequencies.
Transient angular acceleration interpolates linearly on times_s, including
at inserted support and event times. Independent support motions are
relative to this common moving base. Keep relative modes, displacement,
damping and observations in that frame. Accelerometers average the common
base and absolute accelerations separately over reference triangles.
The synthetic 1 kHz joint y response is 1.029741 − 0.000063i m/s² for
1 m/s² base y there. At 7 µs the other example adds −100000 m/s² to
14 m/s² on the restrained axis. No proof of convergence or measured data.

Small rocking perturbations only. Ignore spin, centrifugal and Coriolis
terms, changes in gravity direction and products with deformation.
DC represents an instantaneous acceleration limit. Only the cubic edge
crossing method requires pure translation. See test_mount_rotation.py
for independent degree-two modal force quadrature and the scalar
Newmark step response on the same mesh.

两种驱动均按装配轴给转动中心位置和该处平动加速度，角加速度叉乘
各参考力臂，完整质量矩阵含拉杆附加质量。谐响应可在正频率给角加速度
虚部，瞬态在原时间点间线性插值，适用支点和事件插入时刻。独立支点运动、
位移、阻尼与观测均相对共同基座。按参考面面积分别平均基座和绝对加速度。
合成例首个接头 y 向基座加速度为 1 m/s²，1 kHz 绝对响应实部约 1.029741。
另一例 7 µs 时冷侧支点 y 向为 14 − 100000 m/s²，全程质量阻尼回热
约 0.997176 µJ。限小摆动，忽略持续自转、离心、科氏项、重力方向变化及
形变乘积，零频只取瞬时加速度极限。三次多项式跨边积分仅支持平移。
同网格用独立二次求积核对模态力和单模态离散阶跃解，未证网格收敛或实测。


### Fixed light and rocking supports / 固定光束与摆动支承

```python
from os_physics import examples, workflow
job = examples.load("workflow/live_pulse")
a = job["inputs"]["assembly"]
del a["vibration"]["harmonic"]
p = a["vibration"]["transient"]
p.update(base_rotation=dict(origin_m=[.002,.001,0],
         alpha_rad_s2=[[0,0,3e10*t] for t in p["times_s"]]),
         inertial_observations=True)
p["heat"]["inertial"] = dict(velocity_m_s=[0,-1,0],substeps=2)
d = job["steps"][-1]
d["case"]["source"] = "Synthetic passive beam fixed in the initial frame"
d["bind"] = {k:v.replace("/observations/", "/inertial_observations/")
             for k,v in d["bind"].items()}
steps = workflow.solve(**job)["steps"]
print(steps["detector"]["fields"]["exposures"][0]["reading_rad"])
v = steps["mount"]["fields"]["vibration"]
print(v["transient"][-1]["base_pose"],v["pulse_heat"]["absorbed_J"])
```

Use transient inertial_observations with named observations to return both
the usual moving-frame faces and faces expressed in the initial assembly
frame, even without heat. Bind the latter directly to a fixed ray_monitor.
For each accepted time, integrate the piecewise linear translational and
angular accelerations twice from zero pose and zero rates, except for an
optional initial velocity_m_s in heat.inertial. For preloaded, displaced
point x, base_pose gives pivot c (origin_m), pivot shift d (translation_m)
and rotation R, so the observed point is c + d + R(x − c). Do not apply
that motion again. A proper rotation from the integrated small-angle vector
preserves lengths and face residuals. Mechanics still neglects spin terms.
The frame name refers to the shared initial coordinates.

Use heat.inertial independently for fixed heating rays. Rocking uses
endpoint geometry only, so refine substeps. turns detects translational
turns only. Omit crossings for rocking. In this synthetic example the base
reaches 40 µrad and −20 µm in y at 20 µs. The first common gate reports
(3.38617, −3.49479) µrad, with 7.77925 µJ absorbed over the pulse.
The tests check first moments against each fixed beam line and compare
the checkpoint continuation with the uninterrupted solution.

For harmonic drives with named observations and positive frequencies,
also try `j["vibration"]["harmonic"]["inertial_observations"] = True`
in the mount_harmonic example above after setting
`j["observations"] = dict(sensor=dict(face=["hot","joint"], datum=["cold","mount"]))`.
Read inertial_observations beside observations on each response.
Divide both acceleration phasors by −ω². Harmonic base_pose translation
is the shift of the coordinate origin, including the lever arm from the
pivot. Compose that incremental rotation and translation with each
preloaded face and datum to first order. Relative pose and residuals
stay unchanged. Keep displacements and angles within the linear regime.

瞬态启用 inertial_observations 后，保留随动系结果，另在初始装配坐标系
输出各观测面，可直接接固定光束 ray_monitor，无需热耦合。平动与角加速度
分段线性插值，初始位姿与速度为零，heat.inertial 可另给平动初速。
每个接受时刻按转心、转心平移和旋转矩阵把含预载的形变点转到惯性系，
勿重复叠加。小转角向量构成正交旋转以保持面形，动力学仍忽略持续自转项。
固定加热光线另启用 heat.inertial，摆动时按末点求交，须加密 substeps，
turns 只找平移反向，不能启用 crossings。合成例 20 微秒末基座转过
40 微弧度，沿 y 平移 −20 微米，同窗两轴读数约 3.38617 与 −3.49479
微弧度，累计吸收 7.77925 微焦。测试核对固定光路一阶矩与断点续算。

谐响应同名选项须有具名观测面和正频率，逐频在响应中查看。两种加速度
相量均除以 −ω²，谐响应 base_pose 的平移指坐标原点，已计转心偏距。
按一阶增量与预载后的面及基准位姿复合，相对位姿与残差不变。
低频须确认运动幅值仍符合线性假设。

### Damping heat to a cooling loop / 阻尼热回放到冷却回路

```python
from os_physics import examples, project
job = examples.load("analysis/mount_supports")
loop = examples.load("analysis/thermal_loop")
v = job["vibration"]
v["transient"]["heat"]["damping_fraction"] = .8
v["damping_loop"] = dict(circuit=loop, body_nodes=dict(hot=0, cold=1))
r = project.run(job, "import_contact")["vibration"]["damping_loop"]
print(r["body_J"], r["transfer_error_J"], r["result"]["totals"])
```

Alternatively use damping_loop.solve(case, vibration["transient"], circuit=loop,
body_nodes=...) with the resolved case. Map every body to one solid thermal
node in the same frame. Shared receivers sum their deposits. Use the original
pulse clock even on restart. The circuit clock must cover the returned
segment. Outside the segment only the original circuit loads apply.
The synthetic hot and cold bodies supply 0.651 and 0.346 µJ, added to
the existing 3 J. Count damping_nodal_J (already including bearing deposits)
and dashpot_nodal_J only. Friction, light and undeposited losses stay out.

The replay assumes uniform power over each accepted pulse interval, integrated
by overlap and averaged over each circuit load window. Inspect deposited_J
by window and node, transfer_error_J and the resolved inputs. Use finer
load windows for peaks. The pump clock can remain independent. Circuit
temperatures never update the original pulse. Do not add its stored energy
to this alternative thermal calculation.

按原脉冲时钟将各体阻尼热映射到同坐标系的实体热节点，可多体共用。
只计实际分配的质量阻尼热（已含拉杆端面项）与阻尼器热，排除摩擦与光照。
合成两体分别供热约 0.651 和 0.346 微焦，原回路 3 焦载荷保留。
每步功率视为常数，按交叠时长积分再按热载窗平均，泵钟独立。
回路须覆盖本次续算段，段外无附加热，需合并全历程时先拼接并去重断点。
检查各窗各节点能量、传递误差和实际输入，求峰值须缩短热载窗。
单向替代热计算，不反馈原脉冲，两套储热勿相加。

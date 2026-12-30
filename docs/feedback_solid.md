# Finite beam on a prism / 棱柱边缘的有限光斑

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid --n 2 4 --depth 1 2 --incident .2
```

The synthetic prism occupies x,y ≥ 0, x+y ≤ 1 mm, z from 0 to 1 mm.
Use `prism(n, depth)` for the bench-frame assembly, node order and
triangles. P1 tetrahedra resolve n intervals on each front leg and depth
intervals along z. Clamp the back and hold it at 300 K. Other faces are
insulated apart from absorbed power. Conductivity is 100 W/(m K),
Young's modulus 70 GPa, Poisson ratio 0.25, expansion 20 ppm/K.

Send a uniform 160 µm square along +z, fixed at (0.5,0.5) mm in lab xy.
Only the front is coated. Missed power stays outside the heat load. Assume
local s incidence on each facet, wavelength 532 nm, substrate index 1.5
and one 5 µm film with index 3.5 + 0.005 (T−300 K)/K + 0.002i from
300 to 360 K. No film stress, thickness change, side illumination or
spatial coherence. Clip the projected triangles and map three points per
clipped subtriangle back to material coordinates. Use the interpolated
temperature for Fresnel absorption, then solve conduction and small-strain
elasticity on the reference mesh. In moving runs reproject displaced P1
facets and update incidence. A projected displacement gradient norm below
one on the convex front is required. Retain missed watts, failed iterations
and unresolved coverage. The final matrix_error_W sums absolute differences
from a separate characteristic matrix evaluation at the same rays.

At n=4 and depth=2 (96 tetrahedra) the intercepted power changes from
100 to 100.00298 mW and peak nodal temperature from 300.668370 to
300.668392 K. The minimum z displacement is −4.811 nm. At depth=1
the moving peak is 300.535074 K. Mesh sensitivity exceeds the geometry
effect. This cold-start fixed point establishes neither branch completeness
nor stability. Optical quadrature accuracy and physical validation remain open.

合成棱柱取 x、y 非负，x+y ≤ 1 mm，z 为 0 至 1 mm。可用
prism(n, depth) 取得台架坐标系装配、节点顺序和面片。一阶四面体
沿正面两直角边各分 n 段，深度分 depth 段。背面夹紧且恒温 300 K，
其余面除吸热外绝热。导热率 100 W/(m K)，杨氏模量 70 GPa，泊松比
0.25，热膨胀系数 20 ppm/K。

均匀方斑边长 160 µm，沿 +z，实验室中心固定于 (0.5,0.5) mm。
只计正面涂层，未截获功率不返热。各面局部 s 偏振，波长 532 nm，
基底折射率 1.5，单层膜厚 5 µm，300 至 360 K 内折射率为
3.5 + 0.005 (T−300 K)/K + 0.002i。不计膜应力、膜厚变化、侧照
和空间相干。裁切投影三角形，每个交片三角形取三点映回材料坐标，
按插值温度算菲涅耳吸收，再在参考网格上求导热和小应变弹性。随动组
重投影变形面片并更新入射角，凸正面要求投影位移梯度范数小于一。
保留漏光、迭代失败与覆盖未决。matrix_error_W 是同一组射线与独立
特征矩阵吸收结果之差的绝对值和。

n=4、depth=2 共 96 个四面体，截获从 100 变为 100.00298 mW，
节点峰温从 300.668370 变为 300.668392 K，最低 z 位移 −4.811 nm。
深度仅分一层时随动峰温 300.535074 K。网格敏感性大于几何反馈差异。
冷启动固定点未证明分支完整性或稳定性。光学求积精度与实测均未决。

## Optical integration / 光学求积

```sh
export OPENBLAS_NUM_THREADS=1
for k in 2 3 4; do
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics python -m benchmarks.feedback_solid --n 4 --depth 2 --order "$k" --live
done
```

Omit --live and PYTHONPATH for standalone use. The optional order selects
Gauss points per axis on a Duffy square for every clipped triangle.
Interpolate temperature rise to preserve the 300 K endpoint exactly.
The live check performs one OS Photonics evaluation at each final optical
input, then solves the assembly again. It reports the sum of absolute
absorption differences and maximum nodal temperature and component motion
differences. Live failures remain separate from the local fixed point.
At 2/3/4 the moving peak is 300.668391977 / 300.668392070 / 300.668392070 K.
All six checks against OS Photonics d9a8391c39a35a7dc08346f7657b125a5c1daef4
give maximum temperature differences below 6e−14 K. This checks the same
discrete rays and does not independently validate their placement.

单独使用时去掉 --live 与 PYTHONPATH。可选 order 指每个交片三角形经
Duffy 变换后单位方形每轴高斯点数。插值温升以精确保留 300 K 端点。
联算按末次各光学输入调用 OS Photonics 并重求一次实体，报告吸收差
绝对值之和及温度、位移分量最大绝对差，联算失败与本地固定点分开保留。
每轴 2、3、4 点时随动峰温分别为 300.668391977、300.668392070、
300.668392070 K。上述版本六组节点温差均小于 6e−14 K，仅核对相同
离散光线，不独立验证光线位置。

## Fixed geometry at 4 W / 4 W 固定几何多支

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_branches
```

On the 96-tetrahedron prism use three Gauss points per Duffy axis and
keep all ray positions fixed. Interpolation B maps free nodal rises to
ray rises. For conduction H, precompute H⁻¹ Bᵀ and solve the feedback
equations only on illuminated nodes. Retain every start, including repeats
and iterates leaving the optical law. Recompute full static assemblies
for candidates. For instantaneous optical feedback, take the largest
generalized eigenvalue of Bᵀ diag(dQ/dT) B − H against consistent
capacity (1 MJ/(m³ K)). Use central differences of 1 and 0.1 mK.
Dense matrices here target small meshes.

The 301 K start exits the material range. Starting at 307, 311 and 313 K
gives three candidates. At the material midpoint (0.5,0.5,0) mm their
temperatures are 308.048, 311.758 and 315.149 K and z displacements
−57.98, −84.24 and −109.43 nm. Both differences give leading rates near
−287, +1687 and −382 per second. These are local discrete thermal
perturbations with no moving geometry or inertia. The search can miss roots.

96 个四面体，每轴三个高斯点，固定所有光线。以 B 表示自由节点到
射线的温升插值，用导热矩阵 H 预求 H⁻¹ Bᵀ，仅在受光节点解反馈
方程，逐个保留初值、重复根和越界迭代，候选再重算完整静态装配。
光学瞬时响应，取 Bᵀ diag(dQ/dT) B − H 对一致热容矩阵的最大广义
特征值，体热容 1 MJ/(m³ K)，中心差分 1 及 0.1 mK。稠密矩阵仅宜小网格。

301 K 初值迭代越过材料范围。307、311、313 K 出发得到三个候选，
材料中点 (0.5,0.5,0) mm 温度为 308.048、311.758、315.149 K，
z 位移 −57.98、−84.24、−109.43 nm。两种差分下主增长率约
−287、+1687、−382 每秒。仅离散热系统局部扰动，未含几何随动或惯性，
不能排除漏根。

## Moving candidates / 随动候选

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_follow
```

After each thermal root solve, reproject the prism with the returned
displacements. Seed the next solve with all nodal temperatures to allow
changes in the active face set. Preserve the trace on failure. With the
same 4 W input all three 307, 311 and 313 K starts intercept **more**
than 2 W. The midpoint changes by +2.38, −4.63 and +3.76 mK relative
to the initial stationary roots. The 301 K attempt still exits the law.
The reported rates freeze each projected geometry. Convergence of this
outer iteration does not imply dynamical stability. Root switching,
mesh sensitivity and missing states remain possible.

每次求得热平衡候选，以返回位移重投影棱柱，再以全体节点温度为初值，
允许受光面集合变化。失败时保留过程。相同 4 W 入射，307、311、313 K
三种初值的截获均高于 2 W，而中点相对于首次固定几何根分别变化
+2.38、−4.63、+3.76 mK。301 K 初值仍越界。所列增长率冻结该轮投影
几何。外迭代收敛无法证明动态稳定，仍可能跳支、受网格影响或漏解。

## Motion in the thermal tangent / 热切线中的位移

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_modes
```

For the clamped P1 prism, assemble all nodal expansion loads using the four
equal cell weights. Factor elasticity once per candidate. At each ±1 and
±0.1 mK nodal perturbation, update static motion, interception, incidence,
film temperature and nodal deposition. Solve the generally nonsymmetric
thermal eigenproblem with consistent capacity. For the moving candidates
above, leading real parts at 0.1 mK are −286.52, +1684.57 and −382.57 per
second. The other difference step changes each by less than 0.001 per
second. All probes used 54 rays. The count alone cannot rule out a change
of clipping topology. This local discrete derivative assumes immediate
elastic equilibration and a fixed reference thermal mesh. It excludes
inertia, delayed optics and long-term stability conclusions.

夹紧的一阶棱柱按单元四节点等权组装温升载荷，每个候选只分解一次弹性
矩阵。逐节点扰动 ±1、±0.1 mK，重算静位移、截获、入射角、膜温与节点
吸收功率。用一致热容求一般非对称热系统特征值。上述三支 0.1 mK
差分最大实部分别为 −286.52、+1684.57、−382.57 每秒。另一档差分变化
均小于 0.001 每秒。各扰动均用 54 条光线，数量相同不能排除裁切拓扑
变化。仅限离散局部导数、瞬时弹性平衡及参考热网格，未计惯性、光学
延迟或长期稳定性。

## Direct perturbation / 直接扰动

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_evolve
```

Use the real leading right mode from a 0.1 mK derivative. Normalize its
largest absolute component to +1. Perturb by ±1 mK and solve the nonlinear
thermal system for 0.2 ms with 4 and 8 implicit midpoint steps. Re-evaluate
static displacement, clipped rays, film and absorbed load at each midpoint
iterate. Measure gain at the normalization node. The reported energy terms
sum free rows only, with storage from the free-free consistent matrix and
conduction from the free-free thermal operator on temperature rise.
They exclude the reactions of fixed temperature rows.

At 8 steps the two signs give gains near 0.94431, 1.40040–1.40098 and
0.92634 on the three respective branches. The middle linear prediction
is 1.40062. The 301 K start remains unresolved. These short paths test
one perturbation direction per state, with the same mesh and loading law.

取 0.1 mK 差分得到的主实右模态，绝对值最大分量定为 +1。沿该模态
施加 ±1 mK 扰动，分别以 4 和 8 个隐式中点步推进 0.2 ms。每次中点
迭代重算静位移、裁切光线、膜系和吸收载荷。在归一节点取增益。能量
各项仅求和自由行，储能和传导使用自由行列的一致热容及导热矩阵和温升，
不含恒温约束行的反力热流。

8 步下正负扰动增益在三支分别约为 0.94431、1.40040 至 1.40098 和
0.92634。中间支线性预测为 1.40062。301 K 初值仍未决。短时程仅检验
每支一个扰动方向，沿用相同网格与载荷定律。

## Transferring candidate temperatures / 候选温度跨网格

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_grid
```

Interpolate the material front temperature from each coarse fixed-geometry
root by position onto four other discretizations. Only illuminated nodes
seed the nonlinear equations. Recompute all heat loads and displacements.
Keep failed starts and repeated candidates. A new solve can switch branches.
This interpolation transfers neither internal energy nor equilibrium.

At 4 W, refining the two front legs from 4 to 6 intervals at depth 2 gives
308.648, 311.596 and 315.732 K at the same material midpoint. Refining depth
to 4 makes both lower starts stall, for either front resolution. The upper
start gives 316.361 and 317.344 K respectively. Raising only the optical
order from 3 to 4 on the original mesh changes the midpoint by at most
0.502 mK for these candidates. Failed iteration cannot establish absence.

固定几何，将各粗网格根的正面温度按材料位置插值到另外四种离散配置。
仅受光节点参与非线性方程初值，载荷、温度和位移全部重算。保留失败、
重复和可能的跳支。插值不传递内能或平衡状态。

4 W 下深度分两层，正面直角边由四段加至六段，中点温度 308.648、
311.596、315.732 K。深度改为四层时，两种正面分辨率下的低、中两组
初值均停滞，高温初值得 316.361 和 317.344 K。只在原网格把光学阶数
从 3 提至 4，中点温度变化均不超过 0.502 mK。迭代失败无法证明无解。

## Local prism turns / 棱柱局部转折

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_fold
python -m benchmarks.feedback_solid_fold --h .0001
```

With fixed projection, solve reduced equilibrium F=0, F′v=0 and vᵀv=1
for active node rises, power and a right null direction. Start from the
response to uniform absorption scaled to 10 or 14 K peak rise. Report
singular values and project the power derivative and directional curvature
onto the left null direction. Use their quadratic prediction to seed two
nearby temperatures at the same power, 1 mW into the predicted two-root
side. Recompute both assemblies and frozen growth rates.

| Front intervals 正面 | Depth 深度 | Upper turn W 上转折 | Lower turn W 下转折 |
| --- | --- | --- | --- |
| 4 | 2 | 4.533175 | 3.479725 |
| 6 | 2 | 4.314277 | 3.372748 |
| 4 | 4 | 3.831366 | 2.998989 |
| 6 | 4 | 3.498292 | 2.833455 |

At each 1 mW check the two leading thermal rates have opposite signs.
Depth refinement shifts the upper candidate through 4 W. This is consistent
with stalled lower starts. Local numerical turns cannot rule out other
branches and these grids do not establish convergence.

固定投影，联立降维平衡 F=0、F′v=0 及 vᵀv=1，求受光节点温升、功率
及右零方向。将均匀吸收对应响应缩放至峰值温升 10 或 14 K 作初值。
报告奇异值，将功率导数和沿右零方向的曲率投影到左零方向。由二次近似
预测双根一侧，在该侧距转折 1 mW 处给两个预测初值，重求实体及冻结
几何增长率。各组两根的主增长率异号。深度加密使候选上转折跨过 4 W，
与低、中温初值停滞相符。局部数值转折不能排除其他分支，未证明网格收敛。

## Geometry inside the turn equations / 转折方程内的几何反馈

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_motion_turn --n 4 6
python -m benchmarks.feedback_solid_motion_turn --h .0001
```

Use the inverse conduction columns G for unit loads on the active material
nodes A. From trial rises d on A, reconstruct all free temperatures as
rises G (G[A,:])⁻¹ d and solve the static expansion. Reproject the fixed
beam at each trial, including both directional derivative evaluations in
the augmented equations. Reject new illuminated nodes outside A. Report
singular values from separate coordinate differences at half the step and
check curvature with two offsets. A local search can still switch roots,
miss turns or straddle changes in the clipping topology.

Across the same four meshes the eight moving candidates shift down by
1.25–2.00 mW relative to frozen projection. With four intervals on each
front leg, the two-layer upper and lower shifts are −1.887 and −1.999 mW.
At four layers they are −1.451 and −1.549 mW. These changes are small
compared with the shift on depth refinement.

取受光材料节点 A 的单位热载荷对应导热逆矩阵列 G。由 A 上试温升 d
重建全体自由节点温升 G (G[A,:])⁻¹ d 并求静力热膨胀。每次试值都重投影
固定光斑，包含增广方程中方向差分两侧。出现 A 以外受光节点即拒绝，
另以半步逐坐标差分复核奇异值，两档偏移检查曲率。局部搜索仍可能跳根、
漏转折或跨过裁切拓扑变化。

上述四套网格的八个随动候选比冻结几何降低 1.25 至 2.00 mW。正面四段
深度两层时上下转折变化 −1.887、−1.999 mW，深度四层时 −1.451、
−1.549 mW，均小于深度加密带来的变化。

## Redistributing the same nodes / 相同节点数下的网格重分布

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_grade
python -m benchmarks.feedback_solid_grade --n 8
```

For normalized coordinate s, grade both front axes with
(1 + sign(t)|t|ᵖ)/2 where t = 2s−1. For depth use sᑫ. This places nodes
near the optical center and near z=0 independently while preserving the
diagonal edge. Use the same laboratory beam and frozen projection. Each
record gives the actual axis fractions and intercepted fraction.

With 432 tetrahedra (n=6, depth=4) the upper candidate powers for (p,q)
= (1,1), (2,1), (1,2), (2,2) are 3.498, 3.545, 2.953 and 2.923 W.
The effect of lateral redistribution changes sign. With n=8 and the
same depth the powers are 3.376, 3.270, 2.724 and 2.552 W. This
sensitivity persists despite half the beam being intercepted in every
case. Grading changes element aspect ratios and quadrature partitions.
Ray counts can include small clipping slivers. No error bound follows.

归一坐标 s 在两条正面坐标轴按 (1 + sign(t)|t|ᵖ)/2 重分布，其中
t = 2s−1，深度坐标按 sᑫ 重分布。两方向分别向光斑中心及 z=0 加密，
保留斜边、实验室方斑和冻结投影。各行列出坐标比例和截获比例。

432 个四面体（n=6、深度四层）下，(p,q) 为 (1,1)、(2,1)、(1,2)、
(2,2) 时上转折候选分别为 3.498、3.545、2.953、2.923 W。横向重分布
影响变号。n=8 同样四层则为 3.376、3.270、2.724、2.552 W。全部截获
一半光功率仍有显著变化。单元长宽比、求积分区也随之变化，光线计数
可能包含极小裁切片，不能据此确定误差界。

## Independent conduction check / 独立导热核查

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_cosine
python -c 'from benchmarks.feedback_solid_cosine import mean_rise; print(mean_rise(.1,1024))'
```

Replace feedback by uniform **absorbed** power W=0.1 W on the intercepted
triangle. Reflect across the insulated diagonal. The resulting square
column takes 2W on a centered square of side aL, a=0.16. Other exterior
sides are insulated and the back at depth L remains isothermal. The two
footprint means agree by symmetry. For conductivity k the surface rise
averaged over the illuminated region is

`2W/(kL) Σᵢⱼ Aᵢ Aⱼ tanh(r)/r`, with `r=2π√(i²+j²)`, i,j ≥ 0.

Use unity at r=0. Neumann cosine modes of odd index vanish by centering.
Testing the solution with the same top hat gives A₀=1 and
Aᵢ=2 sinc²(ia) for i>0 with normalized sinc. Parseval gives ΣAᵢ=1/a.
Outside the square cutoff N the nonnegative remainder is at most
`2W/(kL) [a⁻²−(Σ₀ᴺ Aᵢ)²]/[2π(N+1)]` in exact arithmetic.

N=1024 gives 6.679654 K before a tail below 15 µK. On eight front
intervals and four layers the uniform and doubly graded tetrahedra give
4.002 and 5.119 K. This exposes spatial bias under a prescribed load.
The tail estimate excludes roundoff and applies only to this series.
It does not bound the nonlinear turn locations.

改用截获三角区上均匀**吸收**功率 W=0.1 W。沿绝热斜边反射为方柱，
中心边长 aL 的正方形接收 2W，a=0.16。其余侧面绝热，深度 L 处恒温。
由对称性两种光斑均温相同。上式中 k 为导热率，r=0 时取一。中心对称
消去奇数阶余弦。用同一方斑取平均得到 A₀=1，正指标 Aᵢ=2 sinc²(ia)，
采用归一化 sinc。由帕塞瓦尔等式 ΣAᵢ=1/a，截断外项非负且 r 至少
为 2π(N+1)，得上式余项估计。

N=1024 时部分和 6.679654 K，余项小于 15 µK。正面八段深度四层，
均匀和双向二次分级四面体结果分别为 4.002 和 5.119 K，给定热流下
存在明显空间偏差。余项估计不含浮点舍入，仅适用本级数，不能限定
非线性转折位置。

## Symmetric film on the cosine kernel / 余弦热核上的对称膜层

```sh
export OPENBLAS_NUM_THREADS=1
for k in 64 128 256; do
  python -m benchmarks.feedback_solid_film --modes "$k" --m 1 2 4 6 8
done
```

Restrict the reflected square to profiles even about both center lines.
Use m × m equal cells per quadrant and check diagonal reflection to
1e−7 K. Average each normalized cosine over source and sensing cells.
Use absorption at the cell mean and constant flux per cell. Half the
incident watts reach the physical triangle. For thermal kernel G, local
absorptance vector A and rises d, solve d = P G A(d) with prescribed
arithmetic mean of d, eliminating incident power P. Differentiate the
bordered system for dP/d(mean rise). Refine sign changes of that slope
and of P−4 W only between adjacent resolved starts.

Scan 301 to 320.5 K by 0.5 K. At 256 modes per index, m=6 gives a
second local maximum at 4.003513 W with two 4 W mean temperatures
317.480557 and 317.613132 K. At m=8 this maximum drops to 3.997292 W
and no crossing is found in the scan. The cell model and the cosine
truncation both matter. Mean temperature differs from nodal peak. No
asymmetric branches, geometric feedback, global isolation or stability
analysis here. Failed continuation or unsampled extrema can hide roots.

反射方柱仅取关于两条中线均对称的温度分布，每象限 m × m 等格，
对角线反射误差检查至 1e−7 K。源格、测格分别对归一化余弦求平均。
用格均温计算吸收率，每格热流均匀。实际三角区截获总入射功率的一半。
热核 G、局部吸收率 A、温升 d 满足 d = P G A(d)。给定 d 的算术平均，
消去入射功率 P。对增广系统求导得 P 对平均温升的斜率。仅在相邻
已求得的初值间细化斜率及 P−4 W 的变号。

301 至 320.5 K 每隔 0.5 K 扫描，各指标截至 256。m=6 第二个局部峰值
4.003513 W，4 W 下得到均温 317.480557、317.613132 K。m=8 峰值降至
3.997292 W，扫描未检出交点。热格数和级数截断均会影响结果。均温和
节点峰温不同。未覆盖非对称解、几何反馈、全域隔离或稳定性，接续失败
或漏采极值均可能漏根。

## Same-interval pairs / 同格双根

```sh
export OPENBLAS_NUM_THREADS=1
for k in 64 128 256; do
  python -m benchmarks.feedback_solid_split --modes "$k"
done
```

At 4.003 W two 0.5 K grid endpoints can have the same sign even when
a pair lies inside. Preserve the initial scan. When a resolved local
turn is inside such a bracket and reaches the other side, split there.
Check each new candidate by solving the cell equations at fixed power
without constraining the mean.

For m=6 and N=256 the original scan misses both means 317.524130 and
317.574828 K in [317.5,318]. The local maximum is 4.003513 W. At
N=128 the pair is 317.533055 and 317.566237 K. At N=64 no such pair is
detected. Neither are crossings detected for m=8 here. This comparison
shares the same thermal and optical models. Unobserved turns, discontinuous
branch selection and unresolved cell limits prevent a completeness claim.

4.003 W 下，0.5 K 扫描格两端同号仍可能含双根。保留原扫描，在格内
已求得局部转折且达到另一侧时从该点切分。对新增候选再固定功率求解
热格方程，去掉均温约束。

m=6、N=256 时原扫描漏掉 [317.5,318] K 内的 317.524130 与 317.574828 K，
局部峰值 4.003513 W。N=128 两根为 317.533055、317.566237 K。N=64
未检出这对根。m=8 亦未检出交点。两种求根共用热核与膜系。仍可能漏掉
转折、切换分支，热格极限未决，不能主张完整性。

## Reflection-breaking candidates / 破坏中线对称的候选

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_parity
```

A solution on the prism must reflect across its insulated diagonal in
the extended square. It need not be even about the two midlines. In the
sector odd about x=0.5 mm and even about y=0.5 mm, keep odd x cosine
indices and even y indices through 2N. For kernel G=L Lᵀ and local flux
slope D including power, compute the largest eigenvalue of Lᵀ D L.
Crossing one flags a possible static singularity. This gain is dimensionless
and does not measure a temporal growth rate.

For each sampled sign change about one, take the later sample's mode.
Subtract its transpose on the full square to preserve the prism diagonal.
Normalize by the largest absolute component. With all cosine indices
included through 2N on the full square, solve the nonlinear equations at
unknown power with projection coefficient ±0.25 K on this direction.
Check diagonal reflection and report the maximum temperature difference
under center inversion. The projected mode seeds a local search only.

At N=128 and m=2, scanning 301 to 323.75 K by 0.25 K gives two pairs near
3.950461 and 3.482109 W. Inversion differences are 0.501 and 0.503 K.
For m=4 and 6 the largest sampled gains are only 0.829 and 0.738.
The coarse pairs may be discretization artifacts. Finer-grid continuation
and other symmetry sectors remain unresolved.

棱柱解在延拓方柱上须关于绝热斜边对称，但不一定关于两条中线分别
对称。取 x=0.5 mm 中线奇、y=0.5 mm 中线偶的扰动，保留至 2N 的
x 奇指标与 y 偶指标。核矩阵 G=L Lᵀ，含入射功率的热流导数 D，
求 Lᵀ D L 最大特征值。跨过一提示可能出现静态奇异点，无量纲增益
不表示时间增长率。

每个跨一的采样区间用后一端模态，在全方形减去其转置以保留斜边
对称，按绝对值最大分量归一。全方形采用至 2N 的全部余弦指标，
给定该方向投影系数 ±0.25 K，联立求非线性平衡和未知功率。检查
斜边对称，报告中心反演最大温差。投影模态仅用于局部搜索。

N=128、m=2，301 至 323.75 K 每隔 0.25 K 扫描，分别在 3.950461
和 3.482109 W 附近找到两组候选，中心反演温差约 0.501 和 0.503 K。
m=4、6 采样最大增益仅 0.829、0.738。粗格候选可能源于离散误差，
细格接续及其他对称子空间未决。

## Common-power retest / 同功率重求

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_reseed
```

For each projected pair use the arithmetic mean of its two powers for
both full-square solves. Remove the odd projection constraint. Average
the old piecewise constant temperatures by rectangular intersection,
including for nonnested grids. This preserves the initial area mean
only. Recompute all cell powers. Retain failed attempts and report both
direct and inversion-matched temperature differences.

At N=128 both coarse pairs persist at m=2 with direct differences above
0.5 K and inversion-matched differences below 1e−10 K. At m=3 and 4
the attempts stall. At m=6 the 3.950461 W starts return nearly identical
profiles with mean 324.11254 K and inversion differences below 1e−8 K.
The 3.482109 W attempts stall. These outcomes depend on seeding and the
local solver. They leave finer asymmetric branches unresolved.

每对候选以两功率算术平均作为共用功率，移除奇模态约束。将分片常温
按矩形交叠面积传递，允许非嵌套网格。仅保留初始面积均温，所有热格
功率重算。保留失败，分别报告直接及中心反演匹配的温度差。

N=128、m=2 时两对仍成立，直接温差大于 0.5 K，反演匹配差低于
1e−10 K。m=3 和 4 重求停滞。m=6 时 3.950461 W 的两次求解返回
几乎相同的温度场，均温 324.11254 K，反演差低于 1e−8 K。
3.482109 W 初值仍停滞。结果依赖初值和局部求解器，细网格非对称支未决。

## Do the asymmetric candidates reach the finer kernel? / 非对称候选能否到达细格核？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_bridge
python -m benchmarks.feedback_solid_bridge --m 6 --steps 150 --ds .025
python -m benchmarks.feedback_solid_bridge --m 4 --modes 256 --steps 150 --ds .025
```

Lift each m=2 candidate onto a nested square. The coarse operator first
averages source densities, applies the coarse kernel and repeats the result
on each subcell. Blend it linearly with the fine kernel. Keep the projection
onto the seed's inversion-odd temperature component fixed at its initial
value, freeing power and blend. Pseudo-arclength uses RMS temperature in K,
power in W and dimensionless blend, each with unit weight. The tangent uses
a centered 0.0001 K film derivative. Check the full residual including the
normalized projection, and reject lost diagonal symmetry.

At N=128 the four paths turn back to blend zero, with sampled maxima
around 0.523 for m=4 and 0.507 for m=6. From 3.95046 W the return is near
3.48205 W, from 3.48211 W near 3.95036 W. Each seed defines its own
projection. At m=4 and N=256 the sampled maxima approach 0.524. Intermediate
blends are mathematical diagnostics only. The fine endpoint remains
unresolved. Other paths and dynamical stability remain untested.

将 m=2 候选复制到嵌套细格。粗算子先平均源密度，作用粗核再复制到子格，
与细核线性混合。固定初始温场在自身中心反演奇分量上的投影，功率和混合
系数自由。伪弧长按温度均方根（K）、功率（W）和无量纲混合系数等权，
切向量采用 0.0001 K 中心差分。检查含归一化投影的残差及斜边对称性。

N=128 四条路径折返至零，m=4、6 的混合系数采样最大值约 0.523、0.507。
从 3.95046 W 返回约 3.48205 W，从 3.48211 W 返回约 3.95036 W，
各自投影不同。m=4 提高到 N=256 时采样最大值约 0.524。中间混合仅作
数学诊断，细格端点仍未决。未检验其他路径与动力稳定性。

## Moving pairs near the turns / 随动转折附近的双解

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_motion_pair
python -m benchmarks.feedback_solid_motion_pair --offset .00001
```

Use the moving tangent and projected curvature for two starts on the
predicted pair side of each turn. Re-solve every free nodal heat balance
with instantaneous static displacement and updated beam clipping. Rebuild
the nonsymmetric thermal tangent at both 1 and 0.1 mK derivative steps.
For the synthetic four-interval two-layer prism, 1 mW inward from the
upper and lower turns the largest nodal separations are 0.15029 and
0.14015 K. At 10 µW they fall to 0.01503 and 0.01401 K. The lower pair
at 3.4777366 W lies below the frozen lower turn. The cooler candidate has
leading real growth +4.69 per second and the hotter −4.63 per second.
These are local discrete rates. The mesh shifts the turns by more than
the offsets, and no branch count or long-term behavior is certified.

按随动切线与投影曲率，在各转折预测双解侧给两个初值。每次更新静态
位移和光斑裁切，重求全部自由节点热平衡。用 1 和 0.1 mK 两档差分步长
重建非对称热切线。合成正面四段两层棱柱中，距上下转折向内 1 mW 时
两解最大节点温差分别为 0.15029、0.14015 K。改为 10 µW 后降至
0.01503、0.01401 K。下转折附近 3.4777366 W 双解低于冻结下转折功率，
较冷解主增长率约 +4.69 s⁻¹，较热解约 −4.63 s⁻¹。仅为局部离散增长率，
网格造成的转折变化更大，未认证分支总数或长期行为。

## Omitted odd modes at fixed slopes / 固定斜率下的奇模态截断

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_odd_tail --m 2 4 6 8 --modes 128
```

Hold each sampled temperature field, power and finite-difference film
slope D fixed. For odd x and even y, the parity-extended cell averages
have disjoint supports. Parseval gives their full unweighted Gram matrix
(m/width)² I. Subtract the retained Gram matrix and multiply by the kernel
scale 1/(100 L m²) and maximum omitted impedance bound 1/[π(2N+1)].
Adding this positive semidefinite remainder bound to the truncated G
gives an upper matrix. For positive gain the maximum of xᵀDx/(xᵀG⁻¹x)
increases monotonically with G in matrix order even for mixed signs of D.
Clip negative maxima to zero.

For N=128, across 92 samples per grid the largest clipped gains lie
approximately in [1.3029,1.3059], [0.8286,0.8331], [0.7378,0.7401] and
[0.7447,0.7463] for m=2,4,6,8. Omitted odd modes alone cannot lift the
latter three sampled maxima to unity under these assumptions. The estimate
excludes numerical roundoff, changes in equilibrium or slope, intermediate
temperatures, other symmetry sectors and cell discretization.

固定每个采样温场、功率与差分膜层斜率 D。x 奇 y 偶延拓的热格平均函数
支集互不重叠，帕塞瓦尔恒等式给出完整无权格拉姆矩阵 (m/width)² I。
扣除保留部分，乘核系数 1/(100 L m²) 与遗漏阻抗上界 1/[π(2N+1)]，
得到半正定余项上界。加到截断核 G 得上界矩阵。即使 D 正负混合，
正增益时 xᵀDx/(xᵀG⁻¹x) 最大值随 G 在矩阵序下单调不减。负最大值取零。

N=128 时每格 92 次采样，m=2、4、6、8 的截零后最大增益分别约在
[1.3029,1.3059]、[0.8286,0.8331]、[0.7378,0.7401]、[0.7447,0.7463]。
在上述假设下，仅补齐奇模态不能让后三组采样最大值达到一。未计舍入、
平衡态或膜斜率变化、中间温度、其他对称子空间及热格离散误差。

## All reflected sectors / 全部反射子空间

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_sectors --m 2 4 6 8 --modes 64 128 256
```

Re-solve the mean-temperature scan for each cutoff. At each sample,
average the quadrant with its transpose before differencing film power.
For even-even and odd-odd parity, retain exchange-symmetric quadrant
matrices to impose diagonal reflection. Odd-even paired with minus
its transpose provides the remaining sector. Together these give
m(m+1)+m² degrees of freedom. The signed spectrum was checked against
a full-square kernel restricted only by diagonal reflection.

At N=128, m=4,6,8 the maximum sampled odd-odd upper estimates are
0.5984, 0.5497 and 0.5494, rounded up. The even-even lower estimates
exceed 1.6 on all three grids. Near 317.55 K the m=6 turn moves from
4.00198 to 4.00322 to 4.00351 W for N=64,128,256. At m=8 it remains
below 4 W. The tail estimate applies separately at each frozen slope,
excluding shifts of the equilibrium and unsampled states. Static gain
does not establish dynamical stability.

每个截断阶次独立重求均温扫描，各采样点先取象限温场与转置的平均，再差分
膜功率。偶偶、奇奇子空间保留交换对称矩阵以满足斜边反射。奇偶项与其
负转置配对形成剩余子空间，共 m(m+1)+m² 个自由度。用仅施加斜边对称的
全方形核核对含负值的完整谱。

N=128，m=4、6、8 时奇奇增益采样最大值的上界向上取整约为 0.5984、
0.5497、0.5494，偶偶增益采样最大值下界均超过 1.6。317.55 K 附近
m=6 转折随 N=64、128、256 从 4.00198 移到 4.00322、4.00351 W，
m=8 则均低于 4 W。余项估计仅分别适用于各自冻结斜率，未计平衡态变化
与未采样状态，静态增益不能确定动力稳定性。

## Finer thermal cells / 加密受光热格

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_fine --m 6 8 10 12 16 20 --modes 256 512 1024
```

For the same finite cosine sum, pair source and receiver indices on
each axis. Contract the y products with modal impedance in blocks, then
apply the x products and reorder. This avoids forming every two-axis
basis vector. The original direct contraction remains the default in
`feedback_solid_film`.

Bracket a local turn in mean temperature from 317.4 to 317.7 K.
At N=1024, m=6,8,10,12,16,20 give 4.003625, 3.997410, 3.994406,
3.992737, 3.991051 and 3.990264 W. For m=20 raising N from 512 to
1024 adds about 29 µW. At 3.995 W the m=8 fixed-power retests give
317.48360 and 317.59226 K. From m=10 onward neither subinterval
brackets a crossing at that power. This is local evidence only.
An empty list cannot exclude other roots or resolve cell error.

对相同有限余弦和，按轴配对源和接收格索引。先把 y 方向乘积与模态阻抗
分块收缩，再作用 x 方向乘积并重排，不必构造每个双轴基向量。原
`feedback_solid_film` 仍默认采用直接求和。

在均温 317.4 至 317.7 K 搜索局部转折。N=1024、m=6、8、10、12、16、20
依次得到 4.003625、3.997410、3.994406、3.992737、3.991051、3.990264 W。
m=20 时 N 从 512 增至 1024 仅增加约 29 µW。3.995 W 下 m=8 固定功率
重求得 317.48360、317.59226 K。所测 m≥10 时两个子区间均未夹住交点。
空列表不能排除其他根，也无法确定热格误差。

## Moving candidates at common watts / 同一功率下的随动候选

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.feedback_solid_moving_search
python -m benchmarks.feedback_solid_moving_search --n 10 12 --depth 4 --rises 7 10 13 16 19 22 26 30 35 40 45 50 55
python -m benchmarks.feedback_solid_moving_search --n 4 6 8 --depth 4 --order 5 --rises 7 11 14 17 30 40
```

Scale the uniform-absorption initial profile by each peak rise. Solve for
the illuminated nodal temperatures with static conduction and elastic
extension to the whole prism. Update clipping and temperature-dependent
absorption on every evaluation. Reject a changed load support, missed
beam or ray temperature outside the synthetic law. Check every free
heat balance. Group by maximum nodal temperature difference from the
first representative (default 1 µK), retaining all trial outcomes and
reassembling each representative with its final optical load.

At 3.4777366 W and order three, n=4 with two layers gives peaks 307.27868,
313.63441 and 313.64844 K. With four layers n=6 gives 310.05621, 310.87973
and 316.61177 K. Only one candidate was recovered for each of n=8,10,12
with four layers (316.95512, 316.96680 and 316.77468 K). Order five gives
316.96158 K at n=8. Mesh and quadrature still matter. Failed starts and
the restricted beam support leave other equilibria and stability open.

将均匀吸收初始温场按峰值温升缩放。求受照节点温度，用静态导热和
弹性方程延拓到整个棱柱，每次求值都更新光斑裁切与温变吸收。载荷
超出原节点集、光斑错失或光线温度超出合成定律范围都保留失败。
检查每个自由节点热平衡。按与首个代表解的最大节点温差分组（默认
1 µK），保留全部尝试，用最终光载荷重新装配核查各代表解。

3.4777366 W、三阶求积时，n=4 两层得到峰值 307.27868、313.63441、
313.64844 K。n=6 四层得到 310.05621、310.87973、316.61177 K。
四层 n=8、10、12 各只找到一个候选（316.95512、316.96680、
316.77468 K），n=8 五阶求积改为 316.96158 K。仍有网格、求积影响。
初值失败及受照节点集限制使其余解未决，未判定稳定性。

### Growth through illuminated nodes / 经受照节点计算增长率

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_trace_growth --n 4 6 8 10 12
```

For fixed illuminated support the optical source depends on nodal
temperatures and three components of instantaneous motion there.
Use a thin QR basis spanning the rows of this linear map from free
temperatures. Perturb along those directions at 1 and 0.1 mK and map
the derivative back to all columns. Solve the full nonsymmetric
generalized thermal eigenproblem. Independently reclip along the leading
unit mode and report the Euclidean residual per kelvin. The calculation
assumes differentiability and rejects detected support changes.

At n=6 and four layers the above three candidates in ascending peak order
give leading real rates −128.07, +294.91 and −325.52 per second. The hot
candidates at n=8,10,12 give −323.58, −333.26 and −339.59 per second. For
n=12, 24 directions cover 364 free temperatures, with a direct residual
below 3×10⁻¹¹ W/K at both increments. These local synthetic rates do
not bound transient amplification or exclude missed branches.

受照节点集固定时，光源仅依赖这些节点的温度和瞬时位移三分量。
用薄 QR 分解取得覆盖此线性映射行空间的正交基。沿基方向作 1 和
0.1 mK 扰动，映射回全列后求完整非对称广义热特征问题。另沿主单位
模态重新裁切，报告每开尔文的欧氏残差。假定可微，拒绝检出的受照
节点集变化。

四层 n=6，上述三个候选按峰温升序的主增长率实部分别为 −128.07、
+294.91、−325.52 每秒。n=8、10、12 热支候选分别为 −323.58、
−333.26、−339.59 每秒。n=12 用 24 个方向覆盖 364 个自由温度，
两档直接残差均低于 3×10⁻¹¹ W/K。这些合成局部增长率未约束瞬态
放大，未排除漏支。

## Re-equilibration at fixed watts / 固定功率再平衡

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_rebalance --m 2 4 6 8 --modes 256 1024 2048
```

At each requested mean rise solve for a finite-kernel candidate T and
its power W. Keep that power fixed when adding the missing even cosine
terms Δ. Different rows can have different powers. Write 0 ≤ Δ ≤ E = LLᵀ
in positive semidefinite order as Δ = LSLᵀ with ‖S‖₂ ≤ 1. For film
absorptance q and kernel G use the map

    X ↦ X − B [X − 300 − W (G + Δ) q(X)]

with B the inverse finite-kernel Jacobian at T. Bound its displacement at
T by the preconditioned finite residual norm plus W ‖BL‖ ‖Lᵀq(T)‖.
For each trial Euclidean radius r evaluate the analytic film derivative
with interval arithmetic on each Tᵢ ± r. Bound the derivative of the map
by the inverse defect plus W times the sum of two terms. These are the
norm of BG scaled columnwise by slope changes and ‖BL‖ times the norm
of Lᵀ scaled by absolute slope bounds. If displacement plus r times this
derivative bound is below r, the map contracts into the ball. This gives
a local solution there and a mean shift at most r/m in exact arithmetic.

At m=8, N=2048 the 315 K candidate gives about 65 µK mean allowance.
The 317.5 and 320 K tests remain unresolved. Failure does not rule out
equilibria. The calculation assumes the symmetric, stationary, cellwise
film model. Floating-point matrix norms, kernel assembly and endpoints
are numerical, with no outward rounding guarantee or spatial error bound.

在每个指定均温升下求有限核候选 T 和功率 W，补入遗漏的偶余弦项 Δ
时保持此功率不变，各行功率可不同。按半正定序 0 ≤ Δ ≤ E = LLᵀ，
可写 Δ = LSLᵀ 且 ‖S‖₂ ≤ 1。取有限核雅可比逆 B，用上式迭代。
中心变化量由预处理后的有限核残差范数加 W ‖BL‖ ‖Lᵀq(T)‖ 控制。
对每个试探欧氏半径 r，在各 Tᵢ ± r 上用区间算术计算膜吸收率 q 的
解析斜率。映射导数界为求逆缺陷加 W 乘两项之和。第一项是 BG 按斜率
变化界逐列缩放后的范数，第二项是 ‖BL‖ 乘 Lᵀ 按斜率绝对值界逐列
缩放后的范数。若中心变化量加 r 倍导数界小于 r，则映射在球内自映且
收缩，精确运算下球内有局部解，均值变化不超过 r/m。

m=8、N=2048 时 315 K 候选的均温余量约 65 µK。317.5 与 320 K
仍未决，失败不排除有解。仅限对称、固定光斑、格内均温的合成模型。
矩阵范数、核装配与端点为浮点计算，未保证向外舍入，未约束空间误差。

### Two local solutions with the same thermal tail / 相同热核尾项下的两局部解

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_rebalance --m 2 4 6 8 --modes 1024 2048 --curvature
python -m benchmarks.feedback_solid_pair_tail
```

Tighten each slope change by the smaller of its interval estimate and
radius times the interval supremum of absolute film curvature. At m=8,
N=2048 the 317.5 K test above now gives about 233 µK mean allowance.
320 K remains unresolved. Separately, hold both local candidates at
3.995 W. At m=8, N=512 the contraction search fails. At N=1024 and
2048 the two local mean ranges have gaps of 0.10729 and 0.10845 K.
The same PSD tail can be applied in both balls. At m=10 the bracket
does not yield both candidates. This numerical check concerns only
the stationary cell model, with the same arithmetic limitations as
above. It does not count roots globally or settle spatial resolution.

对每格斜率变化，取区间估计与半径乘膜吸收率二阶导数绝对值区间上界
中较小者。m=8、N=2048 时上述 317.5 K 的均值余量约 233 µK，
320 K 仍未决。另将两个局部候选同时固定在 3.995 W。m=8、N=512
时收缩搜索失败，N=1024、2048 时两个局部均温范围间隔分别为
0.10729、0.10845 K，可在两球使用同一半正定尾项。m=10 夹区未找到
两候选。仅为静止热格模型的数值核查，运算限制同上，未核实全域根数
及空间分辨率。

## Full temperature box on four cells / 四热格全温区分盒

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_boxes
python -m benchmarks.feedback_solid_boxes --modes 256 --bins 2400
```

Reflect one of four square cells across the prism hypotenuse, leaving
three free temperatures. Do not impose central inversion. Start with
[300,360]³ K. Tabulate absorptance ranges from midpoint values and
slopes plus interval curvature remainders. Intersect each box with the
thermal image using the positive kernel. Bound the local Newton map
with a fixed inverse at the midpoint and columnwise derivative variation.
Discard disjoint images, contract or bisect remaining boxes, and check
strictly internal contractions by solving and evaluating all four heat
equations. Retain failed checks, tiny boxes and the unprocessed queue
when the budget runs out.

At 3.995 W the two runs visit 1841 and 1200 boxes. Both find nine
candidates and leave no boxes flagged unresolved. At N=128 the three
uniform candidates are near 316.85048, 320.84352 and 325.32208 K. The
other six form three inversion pairs. This is a floating-point search,
without directed rounding throughout. It does not certify a root count,
stability or persistence on finer cells.

四个方格中一格由棱柱斜边反射确定，剩余三个温度独立，不强加中心反演。
初始范围为 [300,360]³ K。用分段中点值、斜率及区间曲率余项制吸收率表。
利用正热核取热映像交集，再用中点处固定逆和逐列导数变化限制局部牛顿
映像。排除不相交情形，其余收缩或二分。对严格向内的收缩盒求解并核对
四个热平衡方程。保留失败、过小盒及预算耗尽时的剩余队列。

3.995 W 下两次分别访问 1841、1200 个盒，各找到九候选，未标出未决盒。
N=128 时三个均温候选约为 316.85048、320.84352、325.32208 K，
其余六个组成三对中心反演解。浮点搜索未全程定向舍入，不认证总根数、
稳定性或细格延续。

### Transfer all four-cell candidates / 全部四热格候选加密

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_solid_box_transfer
python -m benchmarks.feedback_solid_box_transfer --modes 1024 --m 4 6 8 10 12 16
```

Reconstruct the full square kernel from the four parity projections.
Transfer each coarse field by exact area overlap, impose only hypotenuse
reflection, and solve at the same 3.995 W with the analytic film derivative.
Verify every square cell and group fields within 1 µK maximum difference.

At m=8, N=256 the recovered means are 317.48498, 317.59096 and 324.18356 K.
At N=1024 the transfer search recovers 317.48360 and 324.18534 K, missing
the 317.59226 K candidate independently found by the local fold search.
For m=10,12,16 at N=1024 only the hot candidate is recovered, at 324.15515,
324.15230 and 324.15375 K. No recovered field breaks inversion above 1 µK.
Keep failed attempts. Seed transfer does not establish branch continuity,
exhaustiveness, thermal stability or spatial convergence.

以四种奇偶投影重构全方形核。按精确面积重叠传递各粗格温场，只施加
斜边反射，用解析膜导数在相同 3.995 W 下重求。核查全部方格，按最大
温差 1 µK 内分组。

m=8、N=256 找到均温 317.48498、317.59096、324.18356 K。N=1024 时
传递搜索找到 317.48360、324.18534 K，漏掉局部转折搜索另行找到的
317.59226 K。N=1024、m=10、12、16 时仅恢复热候选，均温 324.15515、
324.15230、324.15375 K。已恢复场的中心反演偏差均未超过 1 µK。
保留失败，初值传递不确定分支连续性、完备性、热稳定性或空间收敛。

## Film variation inside one source cell / 单个热源格内的膜吸收变化

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_subcell --m 4 6 8 10 12
```

Keep each parent heat source uniform. Let P replicate its density onto
s×s children and A average back. Compute H = G_child P and check
A H against the parent kernel at the same cosine cutoff. Evaluate the
nonlinear film law on child mean temperatures **before** averaging
absorptance back. Re-solve the parent absorptance equations and separately
find a local zero of power slope at prescribed mean rises from 17.4 to
17.7 K. The tangent differentiates both child heating and the mean
constraint. The child heat residual checks the parent-averaged source,
excluding power variations within a parent.

For m=8, N=1024, s=1,2,4 the local turns are at 3.997410, 3.991120,
3.989662 W. At 3.995 W freezing the two original sources and using s=4
raises absorbed power by 0.880 and 0.933 mW. Each parent mean is preserved
to numerical precision but a child differs from its parent by up to
1.28 K. Both split levels fail to recover either original candidate from
those starts. This is a change in the discrete film model, outside the
preceding thermal tail allowance. Other solutions and full spatial
convergence remain open.

保持每个母格的热源均匀，用 P 将密度复制到 s×s 子格，A 为反向平均。
算 H = G_child P，同一余弦截断下比较 A H 与母格核。在各子格均温
先求非线性膜吸收率，再平均回母格。重求母格吸收率方程，另在指定
平均温升 17.4 到 17.7 K 内寻找局部功率斜率零点。切线同时微分子格
加热和均值约束。子格热残差核查母格平均后的热源，未反馈格内功率变化。

m=8、N=1024、s=1、2、4 的局部转折为 3.997410、3.991120、
3.989662 W。3.995 W 下冻结原两个热源，s=4 时吸收功率增加
0.880、0.933 mW。各母格均值在数值精度内保持，子格与母格温差最高
达 1.28 K。两档细分均未从这些初值恢复原候选。此离散膜模型变化超出
前述热核尾项余量，其他解与整体空间收敛未决。

## Restoring nonuniform heat / 恢复非均匀热源

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_source --fractions 0 .25 .5 .75 1
```

At child absorptance q, apply the child kernel to (1−x) P A q + x q.
This preserves every parent integral at fixed q. The fraction x interpolates
between two discretizations, with no material interpretation. Differentiate
the normalized heating equation at fixed mean rise to find a local turn
within 17.3–17.8 K. Search each side and separately 24–24.5 K, then check
each child balance at the requested watts with the reconstructed source.

At 3.995 W, N=1024, s=2, m=4, the turn rises from 3.993308 W at x=0
to 3.995920 W halfway and 3.997410 W at x=1. The last case recovers
317.48360, 317.59226 and 324.18534 K mean temperatures. For m=8 the
turn stays below target at all five samples (3.991120, 3.991140,
3.991135, 3.991105, 3.991051 W). The hotter bracket still yields
324.15375 K at x=1. Retain missing brackets. Reflection restrictions,
finite cutoffs and local solves leave other branches, stability and
spatial convergence open.

以子格吸收率 q 生成热源 (1−x) P A q + x q，作用于子格热核。
固定 q 时各母格积分不变。x 只在两种离散间插值，没有材料含义。
对指定均温升的归一化加热方程求导，在 17.3–17.8 K 内求局部转折。
分两侧及另一区间 24–24.5 K 搜索，再按目标功率重建热源核对子格平衡。

3.995 W、N=1024、s=2、m=4 时，x=0、0.5、1 的转折功率依次为
3.993308、3.995920、3.997410 W，末档恢复均温 317.48360、317.59226、
324.18534 K。m=8 时五个样点的转折均低于目标（3.991120、3.991140、
3.991135、3.991105、3.991051 W），x=1 仍在高温区间得到 324.15375 K。
保留未括住的区间。受反射限制、有限截断和局部求解影响，其他分支、
稳定性和空间收敛未决。

### Rebalancing redistributed sources / 热源重分配后的再平衡

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_source_tail --modes 1024
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_source_tail --modes 2048
```

Write M = (1−x) P A + x I. Even with symmetric G and M, the product G M
can be nonsymmetric. Factor the missing thermal operator **before** source
redistribution. For tail Δ = L S Lᵀ, use Δ M = L S (Lᵀ M) in both the
defect and derivative terms of the contraction test. Recompute the
preconditioner using G M. This treats an omitted heat kernel at fixed M.

For m=4, s=2, N=1024 at 3.995 W, x=0.5, the lower two mean intervals
remain separated by over 0.066 K. The hot candidate has mean radius under
0.71 mK. The three N=2048 fields fall in the respective N=1024 balls.
At x=0 the lower pair is still unbracketed. This numerical estimate lacks
outward rounding and excludes changes of cells, redistribution and geometry.

令 M = (1−x) P A + x I。即使 G 和 M 对称，G M 也可能不对称。先分解
重分配前的热核尾项 Δ = L S Lᵀ。在收缩检验的缺陷和导数两项中均使用
Δ M = L S (Lᵀ M)，以 G M 重求预条件矩阵，仅考虑固定 M 下的热核遗漏。

m=4、s=2、N=1024、3.995 W、x=0.5 时两低温均值区间相隔超过
0.066 K，高温候选均值半径小于 0.71 mK。N=2048 三个温场均落在
对应 N=1024 球内。x=0 仍未括住低温双解。数值估计未保证向外舍入，
不覆盖格划分、重分配及几何的变化。

### Reclip at a different quadrature order / 随动几何换阶重裁切

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_moving_quadrature
```

For the moving n=4, two-layer prism at 3.4777366 W, use all three
order-three candidates separately. Copy illuminated nodal temperatures,
extend statically, and record the maximum field change before re-clipping
the moving facets and computing absorbed power. Then solve again with
the new rule at fixed incident power. Each nodal seed index refers to
the source candidate list, including when the restart fails.

Extension changes each field by less than 1e−10 K. With order seven,
the 307.27868 K candidate shifts by −1.30 µK after rebalancing.
For the two warmer seeds, frozen absorbed powers change by −33.20
and −33.45 µW. Neither restart recovers a solution at orders four,
five or seven. This local failure leaves the fold location and other
branches unresolved. The synthetic material and fixed mesh are unchanged.

随动棱柱 n=4、两层、3.4777366 W，分别采用三阶求积的三个候选。
复制受照节点温度，静态延拓并记录温场最大变化，再重裁切随动面片、
重算吸收功率。保持入射功率，用新阶次重新求解。即使失败，节点初值
编号也指向原候选表。

延拓使各温场变化小于 1e−10 K。七阶重平衡后，307.27868 K 候选峰值
变化 −1.30 µK。两个较暖初值的冻结吸收功率分别变化 −33.20、
−33.45 µW，四、五、七阶均未从两者恢复解。此局部失败仍未确定
转折位置和其他分支，合成材料与固定网格不变。

### Power sensitivity near the moving turn / 随动转折附近的功率灵敏度

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 3 7; do
  python -m benchmarks.feedback_solid_trace_growth --n 4 --depth 2 --watts 3.47805 --order $k --rises 7 13 13.8
done
```

At fixed temperatures the geometry is fixed and absorbed load q scales
linearly with incident power P. For conduction H and moving load Jacobian
A solve (H−A) dT/dP = q/P. Report the Euclidean condition number of H−A
and the slope at the current hottest free node (first index in a tie).
Reclip along the normalized power tangent and scale the directional
difference back for a residual check. A change of hottest node can make
the maximum nondifferentiable.

At 3.47805 W both rules recover two warm candidates in addition to a cold
one. With a 0.1 mK difference step, order three gives slopes −61.88 and
+61.34 K/W at node 5. At order seven the peaks are 313.63162 and
313.65012 K, slopes −266.17 and +265.63 K/W, condition numbers about
5845 and 5928, and leading growth rates +6.19 and −6.08 per second.
These are local linearizations on one synthetic mesh. They do not
determine transient branch selection or bound spatial errors.

固定温度时几何不变，吸收载荷 q 与入射功率 P 成正比。导热矩阵 H、
随动载荷雅可比 A 下求解 (H−A) dT/dP = q/P。报告 H−A 的二范数
条件数及当前最热自由节点的斜率（并列时取首个）。沿归一化功率
切线重裁切，再将方向差分按原长度缩放核查残差。峰值换点时最大值
可能不可微。

3.47805 W 时两种规则均在冷态外恢复双暖态。使用 0.1 mK 差分步长，
三阶节点 5 斜率 −61.88、+61.34 K/W。七阶峰温 313.63162、
313.65012 K，斜率 −266.17、+265.63 K/W，条件数约 5845、5928，
主增长率 +6.19、−6.08 每秒。单一合成网格局部线性化不能确定瞬态
选支或约束空间误差。

### Moving quadrature remainder / 随动求积余项

```sh
for w in 3.47805 3.4777366; do
  OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_moving_defect --watts $w
done
```

Use active node rises d and the target rule throughout F(d)=d−Gq(d).
At the transferred seed a, reclip for each centered difference forming J.
For a recovered endpoint b and r=F(b)−F(a)−J(b−a), solve

    b−a = −J⁻¹F(a) − J⁻¹r + J⁻¹F(b).

At 3.47805 W, changing order three to seven shifts warm node 5 by
+30.126 and −31.074 mK. At a 0.1 mK step the second term contributes
+11.463 and −12.029 mK. The third is below 1 nK in maximum norm.
The second term includes differencing errors. This decomposition uses
the recovered endpoint and gives no bound or guarantee of branch identity.
At 3.4777366 W both warm restarts fail and only local predictions remain.

用受照节点温升 d，按目标阶次计算 F(d)=d−Gq(d)。从转移初值 a
逐方向重裁切并中心差分得到 J。上式按恢复的终点 b 分解实际位移，
其中 r=F(b)−F(a)−J(b−a)。3.47805 W 三阶换七阶，两暖态节点 5
温度变化 +30.126、−31.074 mK。在 0.1 mK 差分步长下，第二项
贡献 +11.463、−12.029 mK，包含差分误差。末项最大范数小于 1 nK。
事后分解不提供误差上界或分支一致保证。3.4777366 W 两暖态
重启失败，只保留局部预测。

### Independent prism cells / 各棱柱热格独立初值

```sh
for w in 3.95 3.995; do
  OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_multistart --modes 1024 --watts $w
done
```

Draw 32 independent fields (PCG64 seed 27, uniform 315–329 K) on the
triangular half. Reflect across the insulated edge and also start from
each inverted field. Solve at common power, keeping failed starts and
matching inverted candidate fields within 1 µK in maximum norm.
At 3.95 W, m=2 recovers six candidates including an inversion pair at
321.023845 K mean with 0.525289 K maximum contrast. 34 of 64 starts fail.
At m=4 and 8 the search finds three and two candidates, respectively,
all inversion symmetric to 1 µK. At 3.995 W and m=8 only the hot field
returns (60 successes, four failures), missing both known cooler fields.
Hits cannot estimate physical probabilities, stability or completeness.

在三角半域各格独立生成 32 组 315–329 K 均匀初值（PCG64 种子 27），
沿绝热边反射，同时从每组中心反演场起算。固定功率，保留失败，按
最大范数 1 µK 匹配反演候选。3.95 W、m=2 时 64 次中 34 次失败，
恢复六个候选，包括均温 321.023845 K、最大差 0.525289 K 的反演对。
m=4、8 分别恢复三、两个候选，均在 1 µK 内反演对称。3.995 W、m=8
仅得热场（60 次成功、四次失败），漏掉两个已知较冷场。命中次数不能
推断物理概率、稳定性或完备性。

### Moving prism mesh transfer / 随动棱柱换网格

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.feedback_solid_moving_mesh
python -m benchmarks.feedback_solid_moving_mesh --bounded
```

At 3.4777366 W interpolate only the material front of each n=4 depth=2
candidate as a starting field. Extend illuminated values statically on
the target and reclip. Report the change at the same material midpoint,
including z displacement relative to the fixed back. No heat is transferred.
The second run uses bounded least squares (active rises 0–60 K) on each
target, with the same residual and assembly checks as direct root solving.

Five of nine direct restarts leave the film range. Bounded restarts from
the cold candidate change midpoint temperature by +0.4353 K for n=6,
+1.2067 K for depth=4 and +2.7775 K for both changes together. With both
changes the warm starts reach 310.05621 and 310.87973 K, missing the known
316.61177 K solution. Different starts can reach the same state. These
differences cannot be used as same-branch mesh error bounds.

3.4777366 W 下只插值 n=4、深度两层各候选的材料前表面作为初值，在
目标网格静态延拓受照节点后重裁切。比较同一材料中点温度及相对固定
背面的 z 位移，不传递热量。第二次运行在各目标上使用受照温升 0–60 K
的有界最小二乘，保留直接求根的残差和装配检查。

直接重启九次中五次越出膜温区。有界冷态重启仅改 n=6、仅改深度四层、
同时更改时中点温度分别变化 +0.4353、+1.2067、+2.7775 K。两项均改时
两个暖态初值到达 310.05621、310.87973 K，漏掉已知的 316.61177 K 解。
不同初值可到达同一解，差异不能当作同支网格误差上界。

### Does reflection preserve the moving solution? / 镜像后是否仍平衡？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_solid_mirror --n 6
```

Swap x and y at all reference nodes and in the displacement vectors.
Keep the connectivity. For temperature rise d, permutation P, conduction H,
motion response R and absorption vector q, decompose the reflected defect
H P d − q(Pd,R P d) into the reflected original residual, (HP−PH)d,
P q(d,u)−q(Pd,Pu), and q(Pd,Pu)−q(Pd,R P d). Compare signed terms at
the worst node separately from their individual maximum norms.

At n=6 depth=4 the three candidate fields differ from their reflections
by 0.0981, 0.1055 and 0.1656 K. All three reflections fail balance by
1.492, 1.605 and 2.504 mW at node 6 due to conduction. Rebuilding motion
changes individual loads by up to 6.77 µW elsewhere. These asymmetries
can arise from the discretization and do not establish spontaneous
symmetry breaking in the continuum.

交换参考节点及位移分量的 x、y，保持连接不变。温升 d、置换 P、导热 H、
位移响应 R、吸收向量 q 下，将镜像缺陷 H P d − q(Pd,R P d) 分为
原残差的镜像、(HP−PH)d、P q(d,u)−q(Pd,Pu)、q(Pd,Pu)−q(Pd,R P d)。
分别报告最差节点各项的符号值和各自最大范数。

n=6、四层三个候选与镜像温差为 0.0981、0.1055、0.1656 K。镜像后
节点 6 由导热造成 1.492、1.605、2.504 mW 失衡。重算位移使其他节点
载荷最多改变 6.77 µW。离散可造成不对称，不能推断连续体自发破缺。

### Reflection-compatible tetrahedra / 镜像相容四面体

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.feedback_solid_even
for k in 5 7 9; do python -m benchmarks.feedback_solid_even --rises 17 --order $k; done
```

Use even n and flip the diagonals of squares crossed by x=y. Extrude
each triangle and split it by vertex order using sorted coordinate
pairs as keys. Adjacent prisms agree on the vertical faces and the
reflected tetrahedra belong to the same mesh. Leave all temperatures free
except on the rear boundary. At n=6 and depth=4 the order-three 7 and
11 K starts fail. The 17 K start reaches 317.62321 K with reflected
conduction defect below 1e−12 W. Clipping and quadrature still contribute
62.83 µW. Orders 5, 7 and 9 reduce this to 155.1, 0.706 and 0.0129 nW.
The hottest node reaches 317.62469 K at order nine. This connectivity
change can move equilibria and does not imply uniqueness.

取偶数 n，翻转 x=y 穿过的各方格对角线。拉伸各三角形，用排序后的
坐标对给顶点定序并剖分，使相邻棱柱竖直面相容，镜像后仍为原网格
四面体。除后面外不约束温度。n=6、四层三阶的 7、11 K 初值均失败，
17 K 初值得到 317.62321 K，镜像导热缺陷小于 1e−12 W。裁切与求积
仍贡献 62.83 µW，五、七、九阶降至 155.1、0.706、0.0129 nW。
九阶峰值 317.62469 K。连接改变可移动平衡，未证明唯一。

### Paired moving quadrature / 成对随动求积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 3 5 7; do python -m benchmarks.feedback_solid_dual_clip --rises 17 --order $k; done
```

Use half the incident power for each of two integrations. Reflect the
nodal temperatures and motion for the second pass, then reflect sample
positions back. The resulting load [q(d,u)+Pq(Pd,Pu)]/2 commutes with
reflection for this centered square on the paired facets, even for
asymmetric input fields. At n=6 depth=4, from a 17 K start, all three
reflected equilibrium residuals fall below 1e−12 W. The peaks still
change from 317.623209 to 317.624709 to 317.624685 K. Symmetry recovery
does not establish quadrature accuracy or exclude asymmetric roots.

两次积分各取一半入射功率，第二次反射节点温度和运动，再反射采样位置
回原参考系。居中方形光斑和成对面片下，载荷 [q(d,u)+Pq(Pd,Pu)]/2
与反射可交换，即使输入不对称也成立。n=6、四层、17 K 初值下三个
镜像平衡残差均小于 1e−12 W。峰值仍从 317.623209 变到 317.624709
再到 317.624685 K。恢复对称性不保证求积准确，也不排除非对称根。

### Static odd directions / 静态反对称方向

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 4 6 8; do python -m benchmarks.feedback_solid_moving_odd --n $n; done
```

Use the paired rule and split active nodes into orthonormal even and odd
coordinates under x/y interchange. For unit-power static temperature
response f(d), fix the midpoint rise r and solve d = r f(d)/f(d)ₘᵢd in
even coordinates. Check the full balance. At recovered power P, reclip
with ±0.1 mK along each odd basis vector to project I−P f′ onto the odd
space. Report determinant sign, least singular value and leakage into
even coordinates.

For 5–25 K rises sampled every kelvin with four layers, the minimum
sampled singular values for n=4,6,8 are 0.965, 0.951, 0.922. The two
odd directions show no sampled determinant sign change. This local
static check cannot exclude unsampled singularities, disconnected
asymmetric states or dynamic instabilities.

成对求积下按 x/y 交换将受照节点分为正交归一的对称和反对称坐标。
单位功率静态温升响应 f(d)，固定中点温升 r，在对称空间求解
d = r f(d)/f(d)ₘᵢd，核查全部平衡。恢复功率 P 后沿各反对称基向量
±0.1 mK 重裁切，将 I−P f′ 投影到反对称空间，记录行列式符号、
最小奇异值和向对称空间的泄漏。

四层、5–25 K 每隔 1 K 采样，n=4、6、8 的采样最小奇异值为
0.965、0.951、0.922。两个反对称方向组成的子空间未见采样行列式
变号。局部静态检查不能排除漏采奇异点、孤立非对称态或动力失稳。

### Releasing symmetry at fixed watts / 同功率解除对称约束

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 3 5 7; do python -m benchmarks.feedback_solid_intersections --order $k; done
```

Interpolate active rises only between adjacent resolved samples spanning
2.8 W. Retain exact hits once. Start unconstrained balanced solves from
each guess and with opposite 0.25 K changes on reflected node pairs.
At n=6 depth=4 all nine starts per order reach three distinct candidates
per rule. At order seven the peaks are 308.938626, 312.478323 and
316.355340 K with active odd norms below 1 µK. The hot peak changes by
6.53 mK from order three to seven. Interpolation is only an initializer.
Sampled crossings can miss turns and the specified starts can miss roots.

仅对夹住 2.8 W 的相邻已解采样插值受照节点温升，恰好命中的采样仅取
一次。每个初值再分别给镜像节点对施加相反的 0.25 K 变化，解除中点
和对称约束求平衡。n=6、四层、每阶九次起算，各恢复三个不同候选。
七阶峰温 308.938626、312.478323、316.355340 K，受照节点反对称
范数均低于 1 µK。热支峰值三到七阶改变 6.53 mK。插值只作初值，
采样可能漏转折，指定初值可能漏根。

### Local growth by reflection sector / 镜像分量局部增长率

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in 3 7; do python -m benchmarks.feedback_solid_parity_growth --order $k; done
```

Use all free temperatures for the consistent capacity and moving
heat Jacobian. Project both matrices into even and odd coordinates
and retain the off-diagonal block norms. Reclip along each lifted
leading eigenvector and evaluate its full residual. The projected
rates describe independent sectors only when cross coupling vanishes.

At 2.8 W with order three and 0.1 mK differences, the even rates in
ascending peak order are −259.65, +6300.57 and −295.91 per second.
The odd rates are −1321.97, −1314.36 and −1321.25 per second. The
middle candidate is locally unstable to even perturbations. The
calculation assumes instantaneous elastic response and does not select
a transient solution.

用所有自由温度建立一致热容和随动热雅可比。将两矩阵分别投影到
对称和反对称坐标，保留非对角块范数。沿各主特征向量还原到全空间
后重裁切并计算全残差。仅当交叉耦合消失时可独立解释各投影增长率。

2.8 W、三阶、0.1 mK 差分下，按峰温递增，对称增长率为 −259.65、
+6300.57、−295.91 每秒，反对称为 −1321.97、−1314.36、−1321.25
每秒。中间候选对对称扰动局部失稳。假定弹性瞬时响应，未确定瞬态
选支。

### Transient departure at fixed power / 定功率瞬态偏离

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.feedback_solid_select
python -Werror -m benchmarks.feedback_solid_select --order 7 --counts 64
```

Sort the released candidates by peak and perturb the middle rise profile
by scaling it to change the midpoint by ±0.25 K. Add opposite 0.05 K
changes to every reflected pair of free nodes. Evolve all free temperatures
without enforcing symmetry. Use the full consistent-capacity eigensystem
and integrate constant heat to predict each step. Reclip the moving beam
at the predictor and integrate the affine heat joining the two loads to
correct it. Elastic response is instantaneous. The nodal energy check is
for this interpolated drive and the free equations only.

At 2.8 W on the n=6 four-layer prism, order three gives peaks at 2 ms
of 309.683 and 315.910 K in 32 steps, 309.672 and 315.918 K in 64 steps.
The latter states are closer to the cold and hot candidates respectively
but still differ by 0.73 and 0.76 K in maximum nodal distance. These
finite trajectories establish neither limiting equilibria nor basin
boundaries. Time and quadrature differences are diagnostics only.

按解除约束后的候选峰温排序，缩放中支温升场使中点改变 ±0.25 K，
另在全部自由镜像节点对上施加相反的 0.05 K 变化。推进全部自由温度，
不施加对称约束。一致热容全模态先按常热源预测，再在预测状态重裁
随动光斑，按两端光热载荷的线性插值积分校正。弹性瞬时响应。
节点能量核对只针对插值热源和自由方程。

2.8 W、n=6 四层、三阶求积，2 ms 峰温在 32 步为 309.683 和 315.910 K，
64 步为 309.672 和 315.918 K。后者分别靠近冷、热支，但最大节点差仍有
0.73、0.76 K。有限时程未确定极限平衡或吸引域边界。时间步和求积变化
只用于诊断。

With order seven and 64 steps the peaks are 309.671 and 315.920 K.
The terminal free heat imbalances are 1.29 and 1.75 mW. Neither is a
steady solution. 七阶 64 步时峰温 309.671 和 315.920 K，末态自由节点
热不平衡最大值为 1.29 和 1.75 mW，两者均未达到稳态。

### Power history / 功率历史

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.feedback_solid_ramp
```

Start at the cold and hot 2.8 W equilibria. Ramp linearly to 3.6, 2.8,
2.0 and 2.8 W over 1 ms per leg. Recompute heat at each stage and scale
by the instantaneous power ratio, valid for this linear optical film at
fixed temperature and geometry. Carry all free temperatures across knots.
Report distances to the starting equilibria only upon returning to 2.8 W.

At 32 steps per leg, cold and hot starts give first-return peaks of
315.268 and 316.454 K and final peaks of 309.242 and 313.787 K. With 16
steps the hot-start final peak is 313.145 K. The cold-start peak at
3.6 W moves by 0.896 K between these step counts. This strong step
sensitivity limits quantitative interpretation. The returns are transient
and do not establish static hysteresis or uniqueness.

分别从 2.8 W 冷、热平衡起步，每段 1 ms 线性升降到 3.6、2.8、2.0、
2.8 W。每个阶段重算热源，按瞬时功率比缩放，利用固定温度和几何时
此膜系的光学线性。跨段保留所有自由温度，只在回到 2.8 W 时报告相对
起始平衡组的距离。

每段 32 步，冷、热起步首次返回峰温分别为 315.268 和 316.454 K，
末次为 309.242 和 313.787 K。16 步时热起步末次为 313.145 K，
冷起步在 3.6 W 的峰温两档相差 0.896 K。时间步敏感性限制定量解释，
瞬态返回不能确证静态滞回或唯一性。

### Independent moving-field starts / 随动场独立初值

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 6 8; do python -Werror -m benchmarks.feedback_solid_paired_starts --n "$n"; done
python -Werror -m benchmarks.feedback_solid_paired_starts --n 8 --depth 6 --order 5
```

Stratify each illuminated nodal rise independently into four equal bins
from 3 to 23 K. Store the actual starts and their reflected partners.
Use the exact static extension for other nodes. Keep all failed trials,
then check the full temperature field against its reflection and against
the partner solve. At 2.8 W with four layers and order three, seed 41
gives two candidates from eight starts on each mesh. Peaks are 308.939
and 316.349 K at n=6, 309.714 and 317.007 K at n=8. The n=6 search
misses the known middle candidate. This finite search
cannot exclude other branches.

每个受照节点温升独立在 3–23 K 间四等分分层抽样。记录实际初值及镜像，
其他节点取静态延拓。保留失败，核对全温度场相对自身镜像和配对解的差。
2.8 W、四层、三阶、种子 41，每网格八次起算各得两候选。n=6 峰温
308.939 和 316.349 K，n=8 为 309.714 和 317.007 K。n=6 漏掉已知中支，
未见非对称解不能排除其他分支。

At n=8 with six layers and order five, four trials stall and four
recover a single peak at 317.985 K. Both depth and order change here.
n=8、六层、五阶时四次停滞，另四次恢复同一 317.985 K 峰温候选。
此处同时改变厚度层数和求积阶次。

### Thickness sensitivity of moving turns / 随动转折的厚度敏感性

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.feedback_solid_paired_turn
python -Werror -m benchmarks.feedback_solid_paired_turn --depth 6 --order 5 --rise 11
```

Seed the singular tangent solve from a stationary footprint. Use paired
moving illumination in the nonlinear residual, null vector equation and
independent coordinate differences. Reassemble the full system at the
turn. Start on both sides along the computed null vector at a shared
1 mW power offset selected by projected curvature. Require two distinct
released neighbors with the usual heat and assembly checks.

At n=8 and order three, four layers give local extrema of about 2.939452
and 2.467032 W. Six layers give 2.655351 and 2.276855 W. Each of the
four neighboring pairs differs by at least 0.217 K. The upper turn moves
across 2.8 W with depth refinement, consistent with the lost cold starts.
This local calculation cannot exclude disconnected solutions or certify
the continuum branch count.

从固定光斑起算奇异切线方程，非线性残量、零空间向量方程和独立坐标
差分均用配对随动照明。在转折点重装配全系统。按投影曲率选择偏移
1 mW 的共同功率，沿零空间向量两侧起算，要求两个不同的自由邻解均
满足原热平衡与装配核对。

n=8、三阶，四层局部极值约 2.939452、2.467032 W，六层约 2.655351、
2.276855 W。四组邻解各自相差至少 0.217 K。上转折随厚度加密跨过
2.8 W，与冷态起算失败相符。局部计算未排除断开解，未认证连续体支数。

At six layers, order five gives 2.655241 W for the upper turn, a change
of about −0.110 mW from order three. 六层改为五阶，上转折为 2.655241 W，
比三阶约低 0.110 mW。

### Grading at fixed cell count / 固定单元数的分级

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for a in 1 1.5; do for b in 1 2; do
  python -Werror -m benchmarks.feedback_solid_paired_turn --n 6 --depth 4 --horizontal "$a" --vertical "$b" --rise 11
done; done
for k in 5 7; do
  python -Werror -m benchmarks.feedback_solid_paired_turn --n 6 --depth 4 --vertical 2 --order "$k" --rise 11
done
```

Grade lateral coordinates toward the beam center and depth toward the
illuminated face with powers a and b. Preserve ungraded coordinates,
reflected connectivity and the physical beam. Check positive volume and
save the actual nodes. At n=6, four layers and order three, the local
upper turn in W changes as follows.

面内坐标向光束中心、深度向受照面按幂 a、b 分级，保持未变方向的坐标、
镜像连接及实际光束。检查正体积，保存实际节点。n=6、四层、三阶时，
局部上转折功率如下，单位 W。

| a | b=1 | b=2 |
|---|---:|---:|
| 1 | 3.075699 | 2.798754 |
| 1.5 | 3.040242 | 2.471707 |

The mixed difference is about −0.292 W. With a=1 and b=2, orders five
and seven give 2.798713351 and 2.798713360 W. Their agreement does not
resolve mesh bias or the branch count at 2.8 W.

交互差约 −0.292 W。a=1、b=2 时，五、七阶分别得 2.798713351 和
2.798713360 W。两者接近未消除网格偏差，也未确定 2.8 W 的分支数。

### Crossing a static turn in time / 动态经过静态转折

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.feedback_solid_turn_delay
python -Werror -m benchmarks.feedback_solid_turn_delay --rise 15 --counts 64
python -Werror -m benchmarks.feedback_solid_turn_delay --duration .003 --counts 32 64
python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 64
```

Use both released neighbors 10 mW inside a turn. Check the graded mesh
coordinates before advancing. Ramp linearly to 10 mW beyond the turn,
then hold for an equal duration. Track the material midpoint temperature
relative to its static turn value. Save every sampled equality and sign
change. An empty list means no detected crossing. Crossings between
samples can be missed and step errors can shift the brackets.

On the depth-graded six-division mesh above (a=1, b=2, order three),
the 1 ms upward ramp crosses the static power at 0.5 ms. By 2 ms with
32 steps per leg the colder start reaches 310.585 K, below 310.749 K.
The warmer start reaches 316.327 K. For the downward ramp from the
lower turn neighborhood, 64 steps per leg give 314.953 and 309.718 K.

从转折内侧 10 mW 的两个自由邻解分别起步，推进前核对分级网格坐标。
线性变功率到转折外侧 10 mW，随后等时保持。追踪材料中点相对静态
转折温度的所有采样命中和符号变化。空表表示未检测到经过，可能漏掉
步间变化，步长误差还会移动区间。

上述 n=6 深度分级网格（a=1、b=2、三阶），1 ms 上升段在 0.5 ms
经过静态转折功率。每段 32 步，至 2 ms 较冷初值只到 310.585 K，
仍低于 310.749 K。较热初值到 316.327 K。下转折附近降功率、每段
64 步时分别得 314.953 和 309.718 K。

With a 3 ms upward ramp and 3 ms hold the colder path has no sampled
crossing at 32 or 64 steps per leg. With 8 ms per leg and 64 steps,
power passes the static turn at 4 ms and the midpoint passes its turn
temperature between samples at 11.500 and 11.625 ms. This interval
describes one discrete trajectory only.

3 ms 升功率再保持 3 ms，每段 32、64 步的冷路径均未检出越过。改为
每段 8 ms、64 步，功率在 4 ms 经过静态转折，中点在 11.500 至
11.625 ms 的采样间越过转折温度。区间仅描述这一离散时程。

### Independent time integration / 独立时间积分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 64 128
python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 64 128 256 --method bdf2
```

For each leg use a backward Euler conduction predictor and a trapezoidal
corrector to restart from the carried temperature. Then use BDF2 on the
consistent capacity and conduction matrices, extrapolating optical load
as twice the latest value minus the preceding one. Report negative
extrapolation without clipping. Recover the discrete input and conduction
increments from 3ΔEₖ−ΔEₖ₋₁=2hPₖ for each term separately. Nodal balance
checks that recurrence but cannot detect temporal oscillations.

各段从上段传来的温度重新起步。后向欧拉导热预测、梯形校正，然后用
一致热容和导热矩阵推进 BDF2，光热载荷取最近值的两倍减前一次值。
负外推保留并报告。分别按 3ΔEₖ−ΔEₖ₋₁=2hPₖ 恢复离散输入与导热增量。
节点平衡核对该递推，不能检出时间振荡。

On the cooler trajectory at 128 steps per leg, the exponential scheme
brackets the crossing at 11.375–11.4375 ms and BDF2 at 11.250–11.3125 ms.
BDF2 at 256 steps gives 11.28125–11.3125 ms. On the warmer trajectory,
the BDF2 final samples at 256 steps alternate between about 318.44 and
315.68 K despite nonnegative extrapolations. Keep this numerical failure.
Neither scheme resolves a physical crossing time or a warm oscillation.

较冷路径每段 128 步时，指数法越过区间 11.375–11.4375 ms，BDF2 为
11.250–11.3125 ms。BDF2 每段 256 步时为 11.28125–11.3125 ms。较热
路径在 256 步时 BDF2 末端交替约 318.44 和 315.68 K，外推均非负仍
出现振荡。保留此数值失败。两法均未确定物理越过时刻或热支振荡。

### Implicit thermal feedback / 隐式光热反馈

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in '32 64' 128; do
  python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts $s --method coupled
done
```

Recompute the moving optical load on the new temperature in both
the trapezoidal start and BDF2. Use the extrapolated load only to
initialize BDF2. Mix up to five previous load residual differences by
least squares and re-evaluate the actual load. Require a nodal heat
change at most 10⁻¹¹ W and a temperature update at most 10⁻¹⁰ K within
20 calls. Store per-step diagnostics on completed legs. If iteration
fails, keep the preceding midpoint samples and report the failed step.
A small residual does not prove uniqueness of the implicit solution.

梯形起步和 BDF2 均在新温度重算随动光热载荷。外推载荷仅用于 BDF2
初始化。用至多五个历史载荷残差差分作最小二乘混合，再重算实际载荷。
20 次内须同时满足节点热量变化率差不超过 10⁻¹¹ W、温度更新不超过
10⁻¹⁰ K。完成的每段保存逐步诊断，迭代失败保留此前中点采样与失败
步号。小残差不能证明隐式解唯一。

The warmer path fails at ramp steps 13 and 27 for 32 and 64 steps per
leg. At 128 steps it finishes at 317.194 K, with at most nine calls per
implicit solve. The cooler path crosses between 11.250 and 11.3125 ms.
One completed refinement does not settle the warm trajectory.

较热路径在每段 32、64 步时分别于升功率第 13、27 步失败。128 步时
完成并终至 317.194 K，每次隐式求解至多调用九次。较冷路径在
11.250 至 11.3125 ms 间越过。一次加密完成尚未确定热路径。

### Local time refinement / 局部时间加密

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for t in .01 .0025; do
  python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 4 --method coupled --tolerance "$t"
done
python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 4 --method coupled --tolerance .0025 --levels 8
```

With a tolerance in kelvin, counts specify initial blocks per leg. Restart
each block twice from the same temperature, with two and four steps.
Compare all free temperatures at the block midpoint and end. Accept the
four-step path only if both comparisons meet the tolerance. Otherwise
bisect, including on failed solves. Record rejected blocks and preserve
only accepted states for continuation. Exhausting the split depth leaves
an unresolved path. The comparison is local and provides no cumulative
time error bound. It does not alter the implicit solve criteria.

指定以 K 为单位的容差时，counts 表示每段的初始块数。每块从同一温度
分别用两步、四步重启，在块中和块末比较全部自由温度。两次差异均满足
容差才取四步路径，否则二分，求解失败时也二分。记录拒绝的块，只用
接受的状态继续。耗尽二分层数的路径保留未决。局部比较不提供全时程
误差界，隐式求解条件保持不变。

At 10 mK the warmer path needs 80 accepted ramp steps and 16 hold
steps, ending at 317.193738 K. At 2.5 mK six levels are exhausted at
3.4375 ms. Allowing eight levels reaches level seven and finishes with
132 ramp steps and 16 hold steps at 317.193677 K. Both completed runs
retain four failed implicit block attempts. On the cooler path neither
tolerance triggers a split, leaving a coarse 11–11.5 ms crossing bracket.

10 mK 时热路径升功率接受 80 步、保持接受 16 步，末态 317.193738 K。
2.5 mK 时在 3.4375 ms 耗尽六层。允许八层后用到第七层，升功率接受
132 步、保持接受 16 步，末态 317.193677 K。两次完成的热路径均保留
四次隐式块求解失败。冷路径两组均未触发二分，越过区间仍粗至
11–11.5 ms。

### Sampled event refinement / 采样事件细分

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.feedback_solid_turn_delay --duration .008 --counts 4 --method coupled --tolerance .0025 --levels 8 --event-step-s .00001
```

Pass a signed scalar function of the free temperature rise to
`refine(event=..., event_step_s=...)`. The command uses the centre
temperature minus its value at the moving fold. If either trial spans
zero (including its starting state and exact hits), bisect until the
four-step spacing is small enough. Both trials must still pass the
existing temperature comparison. Inspect `coarse_hit`, `fine_hit`
and `event_split` in the attempts. Only accepted samples determine
`passages_s`. A crossing can disappear on restart or fall between samples
of both trials. Spacing does not bound the error in the crossing time.

给 `refine` 传入自由温升的有符号标量函数和时步上限（秒）。命令用
中心温度减去移动转折处的中心温度。两步、四步任一路径的采样范围
含零（含起点和恰好命中）时二分，直到四步路径的步长满足上限。
仍须通过原温差检查。尝试记录给出粗、细路径命中与事件细分标记。
只用接受的采样报告越过区间。越过可在重启后消失，两路采样也可能
同时漏过事件。步长不能界定越过时刻误差。

### Shared asymmetric thermal starts / 共用非对称温度初场

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.feedback_solid_shared_start --depth 2 4
```

Sample (1−z/L)(11±2(x−y)/L) K above the 300 K rear on each mesh.
This prescribes common nodal samples of a continuous field. The P1
interpolants and stored energy can differ. At constant 2.8 W evolve
both reflected starts independently, retaining local step retries.
Compare the reflected end fields within each mesh and the common front
midpoint across meshes. The Euclidean odd norm depends on node count.
Seek steady candidates anew on each mesh. Report a match only within
the existing 1 µK full-field separation and 1 nW free-node balance
limits. Even a unique match among the starts cannot establish a basin
of attraction, stability or completeness of the candidate list.

各网格在 300 K 后端基准上取 (1−z/L)(11±2(x−y)/L) K 温升。采样函数
相同，P1 插值与储热可不同。恒功率 2.8 W 下独立推进两个反射初场，
保留局部重试。同网格比较反射后的末态，跨网格比较共用前表面中点。
奇分量欧氏范数随节点数而变。每张网格独立搜索稳态。按已有全场
1 µK 分离尺度与自由节点 1 nW 热平衡门槛共同匹配。即使所搜候选中
恰有一个匹配，也未证明吸引域、稳定性或候选完整性。

### Depth and time together / 厚度与时间联合变化

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.feedback_solid_joint --n 2 --depth 1
python -Werror -m benchmarks.feedback_solid_joint --n 2 --depth 1 --blocks 4
```

Repeat both reflected starts on a rectangle of depth counts and initial
time blocks, doubling each independently. Compare final rises on exactly
coincident free coordinates only. The interaction is the time change on
the finer mesh minus that on the coarser mesh. Inspect same_time_grid
before interpreting zero differences. Adaptive retries can produce
identical accepted grids. In the first synthetic run the finer mesh
takes 12 steps both times, while the coarser one takes 4 and 8.
The largest joint change is about 1.016 K at 0.1 ms. These differences
are neither error bounds nor evidence of matching steady branches.
Each run retains its own candidates, retries and unmatched paths.

合成算例分别加倍厚度格数和初始时间分段数，四种组合均重算两个反射初场。
仅在坐标完全一致的自由节点比较末态温升，交互项为细网格时间变化量减去
粗网格对应变化量。首例细网格自适应重试后均走 12 步，粗网格分别走 4、
8 步。零差先查 same_time_grid。0.1 ms 时联合变化最大约 1.016 K，
不据此推断误差上界或稳态同支。各次候选、重试和未配对路径分别保留。

### Shared times on the illuminated face / 受光面共同时刻

`python -m benchmarks.feedback_solid_joint --n 2 --depth 1 --blocks 4 --levels 0`
disallows local retries. Inspect midpoint for the common accepted times,
grid alignment across depths and nesting across time refinements. On
success the 16 and 32 step grids share 17 samples. The interaction at
the front centre reaches an absolute 1.123 mK at 50 µs, compared with
0.668 mK at 100 µs. Only coincident stored times enter these peaks.
If an interval fails the temperature check, the path remains unresolved.

上述命令禁用局部重试。midpoint 报告共同接受时刻、两厚度网格的时刻
对齐情况及时间加密的嵌套情况。16 和 32 步共 17 个样点。受光面中心
交互项绝对值在 50 µs 达 1.123 mK，末态 100 µs 仅 0.668 mK。仅比较
完全重合的存储时刻，不含采样间极值。未过温差检查的路径仍列未决。

### Independent triangle cubature / 独立三角形求积

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.feedback_solid_cubature --blocks 4
python -m benchmarks.feedback_solid_cubature --blocks 8
```

Keep the same synthetic 2.8 W, 100 µs, asymmetric starts with both signs
on a 2 by 1 prism grid. Reclip each displaced facet using the same geometry
and combine reflected beams. Compare Duffy orders 2 and 4 with a symmetric
seven-point rule exact through degree five. The latter uses a centroid
and two triples of barycentric permutations. All three retain the same
film law. With adaptive subdivision disabled, a rejected trial stays
unresolved. Compare only identical accepted clocks and free nodes.

Four and eight blocks give 16 and 32 accepted steps. For the positive
skew the final centre difference (order 4 minus 2) is about 0.35983 and
0.36021 µK respectively. Order 4 minus the symmetric rule is below
0.00004 µK in magnitude here. At four blocks each search finds one
candidate with leading real growth near −459.10 per second for both
derivative increments. Neither terminal field matches the candidate.
Local linear decay gives no global selection or space error bound.

固定合成 2.8 W、100 微秒、双向非对称初场及相同空间网格。沿用相同
变形面裁切、反射配对和膜层定律，比较二阶与四阶 Duffy 求积和五次
精确的七点对称求积。关闭自适应再细分，拒绝步保留未决，只比较实际
时钟和自由节点一致的历程。4 和 8 个分段分别接受 16 和 32 步。
正偏初场中心末温四阶减二阶约 0.35983 和 0.36021 微开，四阶与对称
求积差绝对值均小于 0.00004 微开。四段时各找到一个候选，两档导数
步长下主增长率实部约 −459.10 每秒。两方向末场都未匹配候选，局部
线性衰减不能证明全局选支或限定空间误差。

### Lateral, depth and time contrasts / 面内、厚度与时间交叉对照

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.feedback_solid_axes --blocks 8
python -m benchmarks.feedback_solid_axes --blocks 16
```

For each reflected start, inspect `paths[i].contrasts` at the illuminated
face centre. The three characters select lateral count (2 or 4), depth
(1 or 2), and time blocks (base or double). A 0 fixes coarse, 1 fixes
fine, and a dash takes fine minus coarse on that axis. Repeated dashes
give successive differences. Compare only nested accepted clocks,
without interpolation or local retries. Each run retains its own search,
rejection and selection evidence. The same film and order-2 quadrature
are used throughout.

At 8 blocks run 110 fails at the first interval for both starts. At
16 blocks, comparing 64 and 128 steps, positive skew gives final
changes of +3.507 K (-11), +2.454 K (1-1) and +0.0172 mK (11-).
The last peaks at +1.747 mK at 17.1875 µs. The two spatial changes
interact by +1.583 K at the end (--1). Their interaction changes
by +1.869 mK at 17.1875 µs under time refinement (---).
These synthetic sampled differences give neither a continuum error
bound nor a unique steady branch.

分别查看两个反射初场的受光面中心。三位依次表示面内格数（2、4）、
厚度格数（1、2）和时间分段数（原值、加倍）。0 固定粗档，1 固定细档，
横线表示该轴细减粗，多个横线表示逐轴求差。仅比较实际接受且嵌套
的时刻，不插值或局部重试。各自保留求根、拒步与选支记录。固定膜层
和二阶求积。八段时两初场的 110 均在首段失败。十六段起步比较 64 和
128 步，正偏初场末态面内、厚度、时间差分别约 +3.507 K、+2.454 K、
+0.0172 mK。时间差在 17.1875 微秒达 +1.747 mK。两空间轴末态交互项
约 +1.583 K，时间加密使该交互项在 17.1875 微秒改变 +1.869 mK。
合成采样差不能限定连续域误差或确定稳态支路。

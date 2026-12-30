# Tetrahedral solids / 四面体实体

Run `os-physics examples/solid.json`. Use a conforming non-overlapping mesh
in a named right-handed Cartesian frame. Each four-node cell uses a zero-based
material index. The linear isotropic law takes Young's modulus E_Pa, Poisson
ratio nu and optional alpha_per_K and rho_kg_m3. delta_K is nodal change
from stress-free temperature, integrated by cell mean. fixed holds xyz scalar
degrees of freedom 3i, 3i+1, 3i+2 at zero. loads_N gives nodal xyz vectors,
gravity_m_s2 requires density, and tractions takes pairs of exterior triangles
and constant global traction vectors in Pa. Output stresses are centroid
xx, yy, zz, xy, yz, zx in Pa, tension positive. deformed_m uses physical scale.
Check reaction_N and the maximum free-component imbalance residual_N.

The example expands by 2 µm along each 10 mm axis. Fixing all components
gives −28 MPa normal stress. Tests also prescribe tractions on four oblique
cells to recover shear. These are analytical checks. Linear elements
are for small problems, small strains and small rotations. They can be too
stiff in bending or near incompressibility. Refine the mesh and compare.
No automatic detection of mesh intersections.

示例采用右手坐标，节点单位 m，四面体及材料索引从零开始。各节点温升
相对无应力状态，单元内取平均。固定自由度按每节点 xyz 连续编号。
外表面载荷为三角形节点与全局牵引向量 Pa 的配对。输出形变为真实尺度，
单元中心应力按 xx、yy、zz、xy、yz、zx 排列，受拉为正。合成例自由伸长
2 µm，全固定时正应力为 −28 MPa。限小规模、小应变、小转动，弯曲与近不可
压缩问题需警惕过硬。请检查网格相交、加密误差及支反力。

Optional order=2 inserts a shared displacement node on each edge. Its
component is fixed whenever both endpoints have that component fixed.
Check this implied constraint before modelling isolated pins. Nodal loads
remain at vertices. Uniform face traction distributes equally to three edge
midpoints. Volume integration uses four degree-two quadrature points.
mid_edges gives endpoint pairs for mid_displacement_m and mid_reaction_N.
Sum both vertex and midpoint reactions. Stress remains a centroid sample
and the thermal field remains linear. Observation by vertex indices omits
midpoints. See [gradient benchmark](refinement.md).

可选 order=2 引入共享边中点。两端同分量均固定时中点也固定，孤立点支承
需特别核对。均匀面力分配到三边中点，体积分采用四点二次精度公式。
合计支反力时加上 mid_reaction_N。应力仍仅采样中心，温度场仍为线性。

Static solid stiffness and assembly heat conduction use sparse matrices.
dofs and stiffness_nnz report the full mechanical dimension and stored
nonzero count. The direct solver uses diagonal scaling and rejects singular
or very small pivots. This heuristic can flag severe scale separation.
Review constraints, material contrast and cell quality. Sparse factors and
quadratic element blocks can still consume significant memory. The separate
modal model still uses dense matrices.

静力刚度和装配导热采用稀疏矩阵，dofs 与 stiffness_nnz 给出机械总自由度及
非零元数。对角缩放后若主元过小，需检查约束、材料差异与网格质量。分解时
仍可能增加内存。独立模态模型仍使用稠密矩阵。

## Elastic foundations · 分布弹性支承

In `solid` or the `structure` of `assembly`, supply, for example,
`"foundations":[{"faces":[[0,1,2]],"stiffness_N_m3":1e11}]`.
Use exterior triangles once each, in either winding. An immobile backing
applies traction −k u in Pa for global displacement u in metres. To remove
a spring omit its face. This linear bond resists tension and shear equally
and adds no heat path. Use a contact model for opening or slip.

The stiffness integrates products of surface shape functions exactly for
both orders. `foundation_force_N` sums restoring forces on the solid, including
edge nodes. Add it once alongside fixed reactions when checking global
balance. `foundation_energy_J` is the total stored spring energy.
For a 10 mm cube with E=1 GPa, ν=0 and the above k across the bottom,
100 kPa downward on top produces 1 µm spring compression plus 1 µm solid
compression. Both orders recover 10 N reaction and 5 µJ spring energy.
Run `python -m unittest discover -s tests -p test_foundation.py` or
[compare heated supports](spatial_budget.md#tetrahedral-foundations--四面体弹性支承).

在 solid 或 assembly 的 structure 中加入上例字段。外三角面只能使用一次，
顺序不限。固定基底施加 −k u 牵引，单位 Pa，位移单位 m。两阶单元均精确积分
形函数乘积。弹簧总恢复力已含边中点，核对整体平衡时与固定反力相加一次。
输出储能单位 J。10 mm 立方体验证中弹簧与实体各压缩 1 µm，两种阶次均得到
10 N 支承力与 5 µJ 弹簧储能。三向等刚度，可承受拉力，不增加热路。
脱开或滑移应使用接触模型。

### A one-axis spring with a backing offset / 有基准偏移的单轴弹簧

```sh
os-physics examples/guide_foundation.json --fields foundation_resultants,elastic_energy/virtual_work_J
```

In a foundation patch, combine positive stiffness_N_m3 with direction,
a nonzero xyz vector in the mesh frame. Normalize it to d. The spring
traction is k (b − u·d) d. It supplies no other restraint. Check the
remaining rigid modes. By default b is zero. In static solid or assembly
use travel_m for a fixed nonzero datum b. Give one [vertex, signed metres]
pair per patch vertex. Interpolate b linearly even with quadratic elements.
Reversing d requires negating b to keep the same physical backing.
The reported mean displacement is total displacement. Spring energy uses
the relative displacement. The virtual work check pairs actual spring
forces with total displacements. Count the backing once.

In this synthetic cube a 3 μm backing shift toward +z and 100 kPa
compression leave the bottom at +2 μm and the top at +1 μm. The foundation
stores 5 μJ and contributes +20 μJ to the virtual work identity.
This is a static preload, without a prescribed time trajectory.

在支承片中配合正 stiffness_N_m3 输入网格坐标系非零向量 direction，
归一化得 d，牵引为 k (b − u·d) d。其余方向自由，须检查刚体模态。
默认 b 为零。在静力 solid 或 assembly 中可用 travel_m 对片内每个顶点
给一对 [顶点编号, 带符号米数] 指定固定基准 b，二次单元也按线性插值。
反转 d 时须同时反转 b 才保持相同物理支承。报告总位移均值，按相对
位移算储能，用实际弹簧力和总位移核对虚功，勿重复计入基准偏移。

合成立方体的基准向 +z 移 3 μm，受 100 kPa 压力后底面位移 +2 μm、
顶面 +1 μm。支承储能 5 μJ，虚功项 +20 μJ。这是静态预载，未给定
基准随时间的运动。

### Directional support loads · 分方向支承载荷

Instead of the scalar stiffness a patch accepts both `normal_N_m3` and
`tangent_N_m3`. Each value must be finite and nonnegative, at least one
positive. For the original triangle unit normal n the traction is

`−kn (u·n)n − kt [u − (u·n)n]`.

The tangential plane is isotropic. Either winding gives the same force.
Setting kt to zero removes tangential resistance. Check for rigid modes
and remember that the normal spring can still pull. No gap, stick-slip
transition or dissipated energy is modelled here.

`foundation_resultants` follows input patch order. Each row reports the
force on the solid in N, right-handed moment in N m about the input frame
origin using undeformed coordinates, and elastic energy in J. A shift of
origin by a changes M to M − a × F. Per-patch output uses the same integrated
element blocks as assembly, including mid-edge terms. The totals and the
patch rows describe the same loads. Count them once.

每片支承可用 normal_N_m3 与 tangent_N_m3 分别指定法向和面内刚度，均为有限
非负数且至少一项为正。面内各向同性，翻转三角形顺序不改变牵引。切向刚度为零
时应检查剩余刚体自由度，法向仍可受拉。未模拟间隙、滑粘和耗散。
foundation_resultants 按输入顺序记录各支承对实体的力、相对输入坐标原点的
右手力矩和储能。力臂取未变形坐标，计入二阶边中点。与总量只能计入一次。

## Patch motion / 支承面平均位移

Each `foundation_resultants` row gives reference `area_m2` and
`mean_displacement_m` in the input xyz frame. Average the three corner
displacements on each linear triangle, or the three edge midpoint
displacements for a quadratic triangle (the integrated vertex weights
vanish). Combine using triangle areas. In [assembly identification](identify.md)
use `structure/foundation_resultants/i/mean_displacement_m/component`
only when the observation represents that same area average.

```sh
python benchmarks/bath_patch.py
python benchmarks/bath_patch.py --fit > patch.json
python -m os_physics.identify patch.json
```

A synthetic 1 mm cube with expansion 20 ppm/K warms by 5 K. A uniform
(40,0,−40) kPa load acts on its sole flat, uniform z=0 support.
Force balance fixes its mean displacement at (80,0,−20) nm even with
thermal distortion. Across one and two divisions per axis, linear and
quadratic displacement and a mirrored split at two divisions, the origin
moves only 30.039–30.190 nm in x. Inserting that point into the mean
formula gives about 2.65 times the true shear stiffness. Using the patch
mean recovers kn=2e12, kt=5e11 N/m³ and predicts (−60,0,15) nm for a
held-out −3 K change with reversed (−30,0,30) kPa. Assumed 1 nm errors,
no added noise or measurements. With multiple supports, the individual
resultants need independent information. This check does not constrain
local deformation error or thermal conductance.

每片支承输出参考面积及输入坐标系下平均位移。线性三角形取三顶点均值，
二阶三角形取三边中点均值（顶点形函数积分为零），再按三角形面积加权。
上面的辨识路径只适用于相同面积平均的观测。

1 mm 合成立方体升温 5 K，膨胀系数 20 ppm/K。唯一平面均匀支承受
(40,0,−40) kPa 载荷，力平衡给出平均位移 (80,0,−20) nm。改变剖分、
位移阶次及镜像方向，原点 x 位移仅 30.039–30.190 nm，若将该值代入均值
公式，切向刚度估计约为真值 2.65 倍。按面均值辨识后，降温 3 K 并反向加载
的留出预测为 (−60,0,15) nm。假定误差 1 nm，未加噪声，无实测。多支承时需
独立确定各片合力；该检查无法约束局部形变误差或热导。

## Imposed displacements / 规定位移

For static solid and assembly structure, prescribed_m lists [vertex DOF,
metres] pairs in the global frame, alongside fixed (zero). In parts use
an anchor displacement_m xyz list with null on unspecified components.
Each rebuild resolves the same point or face and rejects conflicting
values. Quadratic edges interpolate the component when both endpoints
are constrained, including edges between pins. Inspect mid_edges.
Anchor reaction_N sums constrained components on its vertices and implied
edges. Overlapping anchors can include the same reactions, so count once.
Displacements remain constant through thermal histories.

```sh
os-physics examples/extension.json --fields anchors/pull/reaction_N,fields/stress_Pa/0
```

串联两段各长 10 mm，截面 100 mm²，弹性模量分别为 1、2 GPa，泊松比为零。
合成例拉长 1.5 µm 时端面需 10 N，轴向应力 100 kPa。solid 或 assembly 的
structure 可用 prescribed_m 列出顶点自由度和全局位移（米），fixed 仍为零。
parts 锚点用 displacement_m 指定三分量，null 表示该项不指定。热历程内不变。
重建后共享自由度取值冲突时报错。二阶单元两端同分量受约束时中点自动取均值，
包括两孤立销之间的边。锚点 reaction_N 仅合计指定分量，含对应边中点，
重叠锚点的反力不能重复相加。

### Spatially varying tractions / 非均匀面力

`solid.tractions` also accepts a triangle paired with three xyz traction
vectors (Pa) in the same vertex order. The solver interpolates them
linearly and integrates the load exactly against linear or quadratic
displacement. Quadratic vertex loads can have either sign. A named
`parts` exterior face may specify `traction_Pa` as an object with
`origin_m`, `value_Pa`, and a 3 × 3 `gradient_Pa_m` (Pa/m). Each row
differentiates one traction component along x, y, z. Rebuilding evaluates
the law at snapped locations in the undeformed model frame,
t(x) = value + gradient · (x − origin). Loads keep their original directions.

`solid.tractions` 允许三角形按顶点顺序配三个 xyz 牵引向量（Pa），线性
插值后与一次或二次位移形函数精确积分。二次元顶点载荷可正可负。
`parts` 外表面锚点的 `traction_Pa` 可按上式指定原点、该点牵引和三行
三列的梯度（Pa/m），每行对应一个分量沿 x、y、z 的导数。重建后按
合并节点的未变形模型坐标求值，载荷方向不随形变旋转。

```sh
os-physics examples/bending.json --fields anchors/mirror/mirror/path_gradient
```

Two 10 mm cubes bonded along x have E = 1 and 2 GPa and zero Poisson
ratio. Opposite end tractions produce σxx = g(y − 5 mm), g = 10⁷ Pa/m.
Each end has zero force and moment magnitude g(0.01 m)⁴/12.
The strain integrates to a tip rotation magnitude g Σ(L/E), giving
a reflected y path slope of −300 ppm and zero residual. Remove
`--fields` for the compiled loads, displacements and stresses. This
synthetic small-strain check assumes a perfect bond.

两个沿 x 粘接的 10 mm 立方体弹性模量分别为 1 和 2 GPa，泊松比为零。
两端反向牵引给出上述纯弯曲应力，每端合力为零。沿长度积分得到末端
转角大小 g Σ(L/E)，反射光程 y 梯度 −300 ppm，残余为零。去掉
`--fields` 可取展开载荷、位移与应力。仅合成、小应变、完美粘接。

### Temperature-dependent expansion / 温变膨胀

In a `solid` material (including solids solved through `assembly` or
`parts`), add `"alpha_law":{"slope_per_K2":3e-7,"range_delta_K":[-20,40]}`.
At d = temperature minus stress-free reference in K, the tangent coefficient
is `alpha_per_K` + slope × d. Integrated isotropic strain is α₀ d + slope × d²/2.
The interval includes zero and must cover every element vertex at each
mechanical evaluation. Thermal-only samples between requested poses do
not evaluate this law. Elastic constants remain fixed. For linear temperature
the solver projects d² onto linear polynomials by tetrahedron moments,
preserving virtual work for both displacement orders. Centroid stress
uses d² at the centroid. This option applies to small-strain static
mechanics only.

在 `solid` 材料（含 `assembly`、`parts` 的实体）加入上述 `alpha_law`。
d 为相对无应力基准的温差 K，切线膨胀系数为基准值加斜率乘 d，自由
应变按上式积分。有效区间要包含零及每次力学求解的单元顶点温差，
未取位姿的纯热样本不检查该定律。弹性常数不变。线性温度场的平方用
四面体矩投影，保留两种位移阶次的虚功，中心应力仍用中心温差平方。
限小应变静力。

```sh
python benchmarks/offset_mirror.py --dilatation --constant
python benchmarks/offset_mirror.py --dilatation --emit | os-physics - --fields anchors/heater/mirror
```

Synthetic offset mirror, ν = 0.22 and 0.31. Changing slopes from zero
to +3 and −6 × 10⁻⁷/K² changes the final y path gradient from −8.699
to −7.386 ppm and residual from 92.93 to 77.55 nm at fixed discretization.
No material calibration or mesh error bound.

偏置合成镜面泊松比为 0.22、0.31。斜率从零改为 +3、−6 × 10⁻⁷/K²，
固定离散下末态光程 y 梯度从 −8.699 变为 −7.386 ppm，残余从 92.93
变为 77.55 nm。未做材料标定或网格误差界定。

### Rotated expansion axes / 旋转热膨胀主轴

```sh
os-physics examples/principal.json --fields anchors/end/mirror/path_gradient
python benchmarks/offset_mirror.py --oriented
python benchmarks/offset_mirror.py --oriented --reverse
```

Static solids including `parts` and `assembly` may replace a material's
scalar `alpha_per_K` with `principal_expansion`. Its `axes` are three
right-handed orthonormal **rows** in the model frame (orthogonality
tolerance 10⁻¹⁰). Its `alpha_per_K` gives three principal tangent values.
Optional `alpha_law.slope_per_K2` then takes three slopes along the same
axes by default. To orient slopes independently, supply alpha_law.axes
and optionally alpha_law.rotvec_rad, including for a scalar reference
expansion. For each term with row matrix R and integrated principal
strains e, add Rᵀ diag(e) R to the free strain. Shear entries double
only in the engineering strain vector. Elasticity defaults to isotropic.
Use separate materials for regions with different orientations.

静力实体（含 `parts`、`assembly`）可用 `principal_expansion` 替代材料的
标量 `alpha_per_K`。其中 `axes` 每行是模型系中的一根主轴，要求右手
正交归一（正交容差 10⁻¹⁰）。内部 `alpha_per_K` 为三个主方向的切线系数，
外层可选 `alpha_law.slope_per_K2` 默认沿用这组主轴。可另给 alpha_law.axes
及可选 rotvec_rad 单独旋转三个斜率，参考膨胀也可为标量。各项自由应变
分别积分旋转后求和，仅工程剪应变向量的剪切项乘二。弹性默认为
各向同性，不同方向的区域用不同材料定义。

In the free mirror example a 10 K rise gives e = (210, 40, −10) microstrain.
The pins remove rigid motion so ∂u_y/∂x = 0 and ∂u_x/∂y = 2×0.8×0.6×170
ppm. The reflected y slope is −326.4 ppm. Reflecting the orientation
reverses the slope. In contrast the supported offset pulse above rotates
only the tip while retaining its mean coefficient. Changing its first
axis from (0.8, 0.6, 0) to (0.8, −0.6, 0) changes the final y gradient
from −7.8753 to −7.8255 ppm and residual from 74.90 to 77.26 nm.
Add `--emit` to either benchmark command to obtain the full input.
Synthetic only. The small difference is not resolved against mesh error.

自由镜面均匀升温 10 K，主应变为 (210, 40, −10) 微应变。去刚体约束令
∂u_y/∂x 为零，故反射光程 y 梯度为 −326.4 ppm，镜像主轴后反号。
偏置脉冲双支承例只改变末端材料方向，平均膨胀系数不变。第一轴从
(0.8, 0.6, 0) 变成 (0.8, −0.6, 0)，末态 y 梯度由 −7.8753 变成
−7.8255 ppm，残余从 74.90 变为 77.26 nm。基准命令加 `--emit` 可取
完整输入。仅合成，尚未从网格误差中分辨此微小差异。

### Rotated elastic solids / 旋转弹性材料

`os-physics examples/elastic_axes.json --fields stress_Pa` gives −2.88 MPa
xy shear at complete restraint. The principal normal stresses are −12, −6
and −3 MPa. The example is synthetic. Use `elasticity` in place of top-level
E_Pa and nu. Its axes are right-handed orthonormal rows independent of
thermal expansion axes. Choose either

- E_Pa = [E1,E2,E3], nu = [ν12,ν23,ν31], G_Pa = [G12,G23,G31].
  νij is minus the transverse strain along j divided by axial strain under
  uniaxial stress along i. Reciprocal νji = νij Ej/Ei.
- stiffness_Pa as a symmetric positive definite 6×6 matrix in local
  11,22,33,12,23,31 order. It maps engineering strains (double the tensor
  shear) to physical stresses. Use the same order for rows and columns.

The strain transformation T gives global stiffness Tᵀ D T by virtual work.
The law is constant, small-strain and shared by tetrahedral statics and
linear solid modes. Assign density separately for dynamics. Check sensitivity
near singular compliance. Temperature-dependent expansion can coexist in
static analyses. Stiffness itself does not vary with temperature.

用 elasticity 代替外层 E_Pa、nu，axes 每行是模型系中的材料轴，要求右手
正交归一，可与膨胀方向不同。正交各向异性按 1、2、3 输入杨氏模量，
按 12、23、31 输入泊松比和剪切模量。νij 表示沿 i 单向受力时 j 向收缩
与 i 向伸长之比，反向由互易性确定。一般材料可给 6×6 对称正定刚度
stiffness_Pa，行列均按 11、22、33、12、23、31，输入工程剪应变，
输出真实剪应力。合成全约束例 xy 剪应力 −2.88 MPa。限恒定刚度、
小应变，实体模态另需密度，静力可叠加变温膨胀。接近奇异时需核查灵敏度。

### Interior traction / 内面牵引

```sh
python benchmarks/skew_conduction.py --restrained --emit 2 --jumps 1 | os-physics - --fields structure/traction_jumps
```

Set traction_jump_count on solid, assembly.structure or parts to return
the largest RMS traction mismatches (0 disables). For each conforming
interior face use the normal n pointing from cell 1 to cell 2. Integrate
(σ₁−σ₂)n for jump_N and its squared norm for the area-weighted rms_Pa.
Reconstruct strains on the face, including P2 displacement gradients
and integrated temperature-dependent expansion. The aggregate uses all
shared faces. No shared faces gives null RMS. Internal constraints or
singular loads can produce real jumps. This diagnostic excludes nonmatching
contact and boundary residuals and supplies no bound on stress error.
The synthetic example gives 1.016 MPa between cells 20 and 46, while
the whole mesh gives 0.366 MPa, falling to 0.116 MPa at n=4.

在 solid、assembly.structure 或 parts 设 traction_jump_count，可按均方根
输出牵引差最大的若干共形内面，默认 0 关闭。法向从前单元指向后单元，
前减后牵引差积分为 jump_N，模平方按全部共面面积加权得均方根，
无共面时为 null。直接重建面上的二阶位移梯度和变温自由应变。
合成斜棱柱单元 20 与 46 间为 1.016 MPa，整体 0.366 MPa，n=4 时整体
0.116 MPa。内约束或奇异载荷可导致真实跳跃，不覆盖错位接触及外边界，
也不提供应力误差界。

### Force and moment on a cut / 截面合力与力矩

```sh
python benchmarks/crystal_rail.py --emit 2 | os-physics - --fields structure/force_sections,heat_sections
```

Set force_sections on solid, assembly.structure or parts. Each named
plane uses the [heat section convention](skew_conduction.md#directed-section-powers--截面双向功率)
in the undeformed model frame. Its normal n defines the traction σn.
Integrate this vector for force_N and (x−origin_m) × σn for moment_Nm.
The chosen minus or plus trace only resolves a coincident face. It does
not reverse n. The integration includes quadratic thermal stress and
uses the reference geometry, with no contact or discrete spring forces.
Compare both traces against independent equilibrium where possible.

In the synthetic sloped midsection, the exact heat transfer is zero,
the y force is −2450 N and the moment about (0, 0.005, 0) m is
(16.3333, 0, −14) N m. The n=2 minus/plus heat flux integrals are
−0.968/+7.749 mW, and the y forces −2466.16/−2465.07 N. The trace
difference alone underestimates the force error.

在 solid、assembly.structure 或 parts 设 force_sections，沿用热截面参数。
在未变形坐标系按法向 n 积分 σn 和 (x−origin_m) × σn。
重合面用 side 选取哪侧的应力，不改变法向。包含二次热应力，
不计接触或离散弹簧。合成斜中截面解析传热 0 W、y 力 −2450 N，
关于 (0, 0.005, 0) m 的力矩 (16.3333, 0, −14) N m。
n=2 两侧为 −0.968/+7.749 mW、−2466.16/−2465.07 N，
仅用两侧差异会低估力误差。

For a separate balance compare nodal_force_N and nodal_moment_Nm.
Sum the negative continuum internal forces (elastic stiffness times
displacement less the integrated thermal load, before adding springs)
at negative-side vertices and quadratic midpoints. For side plus include
on-plane nodes in this sum, for side minus exclude them. Take moments about
origin_m. At equilibrium this equals external loads and reactions on the
complementary nodes, including support forces. Compare section_minus_nodal_N
and section_minus_nodal_Nm with mesh refinement. A nodal partition also
splits distributed loads at their equivalent nodal locations. It can differ
from a geometric cut even with exact integration. In the example both nodal
y forces are −2465.832 N. The two stress integrals differ from this by
−0.330 and +0.761 N. Include base reactions when checking moments.

另列 nodal_force_N、nodal_moment_Nm。按负侧顶点和二阶边中点汇总连续体
内力的负值，含积分自由应变，刚度不含支承弹簧。side 为 plus 时计入面上
节点，minus 时不计。平衡时等于互补节点上的外载与反力，核对力矩时须计入
底面支承。分布力按等效节点划分，可能与几何切割不同。例中节点法 y 力均为
−2465.832 N，截面积分分别比它多 −0.330 和 +0.761 N。随网格加密检查差值。

## Pressure on faceted walls · 曲面分片压力

```sh
python benchmarks/bore.py
python benchmarks/bore.py --emit 2 16 2 | os-physics - --fields displacement_m/0
```

For each tractions entry use `[[i,j,k], {"pressure_Pa":100000}]` or give
three pressure values in the same order as the face nodes for linear
variation. Positive pushes inward toward the tetrahedron's opposite vertex
regardless of face winding. Negative pulls outward. Reference normals stay
fixed. Repeated entries add. A plain xyz vector still means global traction.

The synthetic [annular insert](mesh.md#annular-spacers--环形隔圈)
has inner radius a = 10 mm, outer radius b = 20 mm and E = 70 GPa,
ν = 0.3. Set all axial displacements to zero, constrain tangential motion
at three datum vertices to remove rigid modes, and apply 100 kPa at the
bore. For a circular wall Lamé plane strain gives bore displacement
(1+ν)pa[(1−2ν)a²+b²]/[E(b²−a²)] = 27.2381 nm. Mean radial vertex readings
at 2×16 and 4×32 radial and angular intervals are 24.0573 and 26.3163 nm
for linear displacement, 26.5812 and 27.0698 nm for quadratic. Both use
straight facets. The discrepancy includes wall geometry and discretization.
Vertex means omit midpoints. This check does not resolve local stress.

tractions 每项可给三角形和 pressure_Pa 对象，标量均布或按面顶点顺序给三个值
线性变化。正值向实体内部，按对顶点判断，与绕序无关。负值向外。法向固定在
参考构形，重复施加会叠加。普通三元数组仍为全局牵引向量。
合成环件约束轴向位移及三个基准顶点的切向运动，内壁受压 100 kPa。上述平面应变
解析值 27.2381 nm。径向、周向由 2×16 加至 4×32 时，二阶孔壁顶点径向均值
从 26.5812 增至 27.0698 nm。均值未含边中点，仍有几何及剖分误差，不能据此确定
局部应力。

## Temperature-dependent stiffness · 变温刚度

```sh
python benchmarks/softening.py
python benchmarks/softening.py --emit 2 | os-physics - --fields structure/force_sections/mid
```

For static solid materials, including solids inside assembly, add
`"stiffness_law":{"slope_per_K":-0.02,"range_delta_K":[-1,11]}`.
Given temperature change d from the reference, the elastic tensor
is D(d) = (1 + b d) D(0). The scalar b applies to every entry,
including rotated shear terms. Ratios, Poisson coefficients and axes
remain fixed. Check both endpoints for positive scale and every
element vertex for range. This is instantaneous reversible elasticity
with prescribed temperature, without creep or mechanical heat feedback.
The law only applies to static solves. The constant-stiffness path
remains available by omitting the law.

Within each tetrahedron temperature is affine. With quadratic
displacements and affine tangent expansion the thermal load integrand
reaches degree four. The variable-stiffness path uses a 27-point
Gauss-Jacobi product in collapsed coordinates. The stress reported at
the centroid uses local stiffness. Section stresses and traction jumps
use stiffness at each surface point. Cubic stress needs degree four
for moments and degree six for squared traction differences.

Use the [restrained rail](identify.md#thermal-load-and-pointing-covariance--热载与指向协方差)
with 10 K rise across x, fractional stiffness slope −0.02/K and
additional y expansion slope 2×10⁻⁷/K². At X=x/L, the only stress
is σyy = −14 MPa (X − 0.15 X² − 0.01 X³). Integrating gives
−626.5 N and −4.113667 N m about z. Quadratic elements reproduce
both section and independent nodal results. Freezing stiffness adds
−96.833 N and −0.728 N m despite traction jump RMS below 10⁻⁶ Pa
in both quadratic solves. Linear elements with softening give only
−0.220 N force error but 1.094 MPa RMS jump. Synthetic only.

静态实体和装配内的静态实体可按上例添加 stiffness_law。温差 d 相对
参考温度，弹性矩阵整体乘 1+b d，旋转后的剪切项一同缩放。刚度比、
泊松比和主轴固定。区间须含零，端点缩放均为正，单元所有顶点须在区间内。
仅限给定温度的瞬时可逆弹性，不含蠕变或机械生热反馈。省略则保持恒刚度。

单元内温度线性插值，二次位移和线性变化的切线膨胀系数使热载被积函数
最高四次，按折叠坐标 27 点求积。形心应力按形心温度，截面和牵引按局部
温度。三次应力对应四次力矩及六次牵引差平方。

上述受约束支轨沿 x 温升 10 K，刚度相对斜率 −0.02/K，y 向膨胀斜率
2×10⁻⁷/K²。解析积分得 −626.5 N、绕 z 力矩 −4.113667 N m。二次单元的
截面和节点分区均复现。冻结刚度后分别偏 −96.833 N、−0.728 N m，两个
二次解的牵引差均方根却都小于 10⁻⁶ Pa。考虑软化的一阶解力误差仅
−0.220 N，牵引差均方根仍达 1.094 MPa。仅合成。

### Independent stiffness derivatives · 非比例刚度温变

```sh
python benchmarks/matrix_softening.py
python benchmarks/matrix_softening.py --emit 2 | os-physics - --fields structure/force_sections/mid
```

For independent temperature coefficients replace `slope_per_K` by
`slope_Pa_K`, a symmetric 6×6 derivative of the stiffness matrix in
Pa/K. Use xx, yy, zz, xy, yz, zx with engineering shear strains.
Default coordinates are structure xyz. To express the derivative in
its own frame add orthonormal row axes and optionally rotvec_rad to
stiffness_law. In assembly identification bind
`structure/materials/i/stiffness_law/rotvec_rad/j` for an angle correction.
Reference stiffness and reference expansion retain their own orientations.
D(d) = D₀ + d S uses the rotated derivative S. S may be indefinite.
Both endpoint matrices must be positive definite, which also covers every
intermediate temperature. Use only the measured or modelled linear range.

Prescribe all displacements zero and a linear 20 K rise across x in a
10 mm cube with E₀ = 70 GPa, ν = 0, α = 10⁻⁵/K. Rotate diagonal S
(−1,0.5,0,0,0,0) GPa/K about z. For ±30° the y section has identical
normal force −716.667 N and z moment −4.791667 N m, but x force
±86.603 N. At zero angle x force vanishes. Analytical shear stress is
−α d² (S₁₁−S₂₂) sin θ cos θ, using local diagonal entries here.
Traction jumps are negligible. Full volumetric restraint sustains a
reaction distribution inside the body, so a nodal cut need not agree
with the geometric section moment (difference +0.07036 N m for +30°
quadratic elements). Synthetic static test, no experimental evidence.

刚度各分量的温变速率不同时，以 Pa/K 为单位的 6×6 对称矩阵 slope_Pa_K
替代相对斜率 slope_per_K，排列及工程剪切约定同上。默认结构系，也可在
stiffness_law 内给独立正交主轴和旋转修正，参考刚度和膨胀各保留其方向。
导数矩阵本身可以不定，温区两端总刚度必须正定，线性插值保证中间正定。

10 mm 立方体全体约束，沿 x 线性温升 20 K，局部对角刚度导数
(−1,0.5,0,0,0,0) GPa/K 分别绕 z 转 ±30°。中间 y 截面法向力均
−716.667 N、绕 z 力矩均 −4.791667 N m，但 x 力分别为 ±86.603 N，
零偏转时为零。牵引差接近零。体内分布约束反力使节点分区力矩与几何
截面积分可有差异，+30° 二阶结果几何减节点为 +0.07036 N m。合成静力，
未实测。

## Surface strain gauges · 表面应变片

```sh
os-physics examples/gauge.json --fields fields/structure/strain_gauges
```

In solid use strain_gauges keyed by name. Supply a list of unique
exterior triangles in faces and a nonzero xyz axis in the structure frame
tangent to every triangle. In [parts](parts.md) replace faces with the name
of a face anchor under anchor. Use a window_m rectangle to localize it.
Each gauge averages with uniform area density. Overlap between gauges
is allowed. Axis normalization is automatic. Reversing axis preserves
the normal reading. Check area_m2 and centroid_m after rebuilding.

strain is total infinitesimal normal strain, free_strain the integrated
thermal contribution, elastic_strain their difference. stress_Pa projects
the stress tensor along the same direction. Tension is positive. Strains
are dimensionless. Multiply by 10⁶ for microstrain. Integrate the traces
of adjacent solid elements on the selected faces, including quadratic
displacement, temperature variation and rotated tensors. These are ideal
surface readings. No adhesive transfer, electrical drift, transverse
sensitivity, lead resistance or instrument compensation is included.

The synthetic 50 mm² rosette spans a bar constrained along x, with ν=0,
E=70 GPa and 200 microstrain free expansion. At 0°,45°,90° it reads
0,100,200 microstrain with −14,−7,0 MPa. Under pure engineering shear
200 microstrain the diagonal reads 100 microstrain and +7 MPa.

实体 strain_gauges 按名称给出不重复的外表面三角形 faces 和公共系面内方向
axis。parts 则用 anchor 指定命名外表面，可配合 window_m 矩形。各应变片可重叠，
方向自动归一化，反向不改变法向应变。按实际面积平均，重建后检查面积与形心。
strain 为总小应变，free_strain 为热自由应变，elastic_strain 为两者之差，
stress_Pa 为沿轴法向应力，拉伸为正。应变乘 10⁶ 得微应变。按相邻实体单元表面
迹积分，含二阶位移、温变及旋转张量。忽略胶层、横向灵敏度、导线电阻和电测温漂。
合成 50 mm² 应变花，轴向限长、泊松比零、自由膨胀 200 微应变，三方向依次读出
0、100、200 微应变，法向应力 −14、−7、0 MPa。工程纯剪切 200 微应变时 45°
读数 100 微应变、+7 MPa。

### Reconstruct principal strains · 重建主应变

```sh
os-physics examples/rosette.json --fields rank,strain,principal
```

Use kind rosette with two orthonormal xyz axes, in-plane directions and
dimensionless readings from coincident grids, a positive definite reading
covariance in strain squared, and source. All readings must refer to the
same strain field and footprint. Given direction cosines c,s, the row
[c²,s²,cs] acts on [ε11,ε22,γ12] with engineering shear. A whitened SVD
reports the rank and nullspace. Missing directions leave strain and
principal values null. Raw residuals are observed minus fitted. The
chi-square uses the full covariance. A just-determined grid cannot
independently test the assumed strain field.

The major axis angle runs from axis one toward axis two modulo π. For
d = (ε11−ε22,γ12), a user-selected radius_sigma covariance ellipse is
enclosed by a disk of radius R = radius_sigma × √λmax(Cov(d)). When
|d| ≤ R, withhold the direction. Otherwise the conditional angular bound
is asin(R/|d|)/2. This covers perturbations inside the specified ellipse.
By default it assumes exact directions and does not assign a coverage probability.
Common offsets shift both normal strains equally. In the example a 3
microstrain shared error cancels from d. Independent 1 microstrain
uncertainty at each grid gives R = 4.899 microstrain for radius_sigma=2,
and the y major axis has angular bound 0.01225 rad.

rosette 给两个正交单位轴、面内各栅方向、同一测区无量纲读数、正定读数协方差及
来源。应变向量第三项为工程剪切。白化后以奇异值分解求秩与零空间，缺秩则不报
完整应变和主值。残差为观测减拟合，卡方使用完整协方差。三栅恰定时无独立残差
自由度。主轴角由第一轴朝第二轴计，模 π。对上式差向量 d 按指定椭圆半径取包络圆；
圆含原点时不报主轴，否则给椭圆内扰动的角误差界。默认方向视为精确，不指定置信概率。
合成例共享偏置抵消，独立标准差各 1 微应变，两倍半径对应包络圆半径 4.899 微应变，
最大主轴沿 y，角误差界 0.01225 rad。

### Rotated gauge footprints · 旋转栅区

```sh
python benchmarks/gauge_placement.py
python benchmarks/gauge_placement.py --emit .001 | os-physics - --fields fields/structure/strain_gauges/diagonal
```

Optional footprint in each gauge specifies xyz center_m, positive length_m
along axis and width_m across it. The selected planar exterior faces must
cover this rectangle. Default coplanarity tolerance_m is 10⁻¹⁰ m. Clipped
triangle integration follows the same strain and stress laws as a complete
face. Inspect the resolved area and centroid. Do not reconstruct a single
tensor from displaced grids unless the strain field is sufficiently uniform.

The synthetic bar expands freely with dT/dx = 1000 K/m and α = 20×10⁻⁶/K.
Each 6 × 2 mm grid has zero elastic strain. Moving just the 45° grid
by +1 mm raises its average temperature by 1 K. Applying the coincident
formula 2ε45−ε0−ε90 would falsely report +40 microstrain shear. Reversing
the offset reverses the apparent shear. Check placement independently of
readout covariance.

应变片可加 footprint，按公共坐标给中心 center_m、沿轴长 length_m、横向宽
width_m。所选共面外表面必须覆盖矩形，默认共面容差 10⁻¹⁰ m，按裁剪后的三角形
积分并核对面积和形心。合成杆自由膨胀，温度梯度 1000 K/m，热膨胀系数
20×10⁻⁶/K。6 × 2 mm 的 45° 栅沿 x 单独移动 1 mm，平均温度增加 1 K。
套用共点公式会虚报 +40 微应变剪切，反向移动则反号。空间不均时须在读数
协方差之外独立检查贴片位置。

### Rosette angle calibration · 应变花方向标定

```sh
python -c 'import json; print(json.dumps(dict(json.load(open("examples/rosette.json")),angle_covariance_rad2=[[1e-4]*3]*3)))' | os-physics - --fields principal,angle_contribution
```

Optional angle_covariance_rad2 is the positive semidefinite matrix of
in-plane calibration errors (rad²), in grid order, independent of the
reading noise. Positive rotations go from axis one toward axis two.
For a full-rank fit, angle_jacobian_per_rad differentiates the fitted
strain at fixed readings, including the residual term in the weighted
normal equations. covariance adds angle_contribution to reading_covariance.
The fit, rank and chi-square remain conditional on nominal directions.
The disk now bounds only the linearized ellipse. Large rotations, a
change of rank or a moving footprint in a gradient require re-solving.
The shared 0.01 rad standard deviation here adds 4 microstrain shear
standard deviation and raises the angular bound to 0.02346 rad.

可选 angle_covariance_rad2 是依栅序排列的面内标定误差半正定协方差（rad²），
与读数噪声独立，正向由第一轴朝第二轴。满秩时固定观测对拟合应变求导，包含
冗余观测的残差项。总协方差为读数与角度两项之和。拟合、秩与卡方仍按标称方向
计算。包络圆只覆盖一阶椭圆，转角较大、秩变化或测区在梯度场中移动时需要重算。
本例三栅共用 0.01 rad 标准差，新增剪切标准差 4 微应变，角界升至 0.02346 rad。

### Guided motion · 斜向支承

```sh
os-physics examples/roller.json --fields reaction_N/3,displacement_m/3,residual_N
```

Each solid rollers entry fixes n·u = travel_m (default zero) on its
zero-based vertices. n is the normalized normal in frame coordinates.
A quadratic midpoint inherits a constraint if both endpoints belong to
the same entry. Use separate entries for disconnected pads to avoid
including intervening edges. Each row must remain independent after
Cartesian restraints. Local orthonormal bases eliminate the constrained
motion. residual_N measures the maximum absolute reduced force component,
and reaction_N includes support forces in global coordinates. These are
bilateral, frictionless linear restraints with no opening or sliding law.
In the synthetic case, vertex 3 moves 1 µm along (0.6,0.8,0), giving
44.4667 N along the same normal with zero tangential reaction.

solid 的 rollers 按零起算顶点组指定约束。normal 在模型坐标内归一化，
法向行程 travel_m 默认零。二次单元同组两端之间的边中点继承约束，分离的
支座应拆组以免跨区约束。扣除笛卡尔约束后各行仍须独立。局部正交基消元，
residual_N 为自由基下最大力分量绝对值，reaction_N 保留全局支反力。
双向无摩擦约束不含脱开或滑动定律。合成例顶点 3 沿 (0.6,0.8,0)
走 1 µm，法向反力 44.4667 N，切向为零。

### Guide loads on a heated part · 热态支承载荷

```sh
os-physics examples/guided.json --fields anchors/right/roller_resultant,anchors/right/reaction_N
```

A parts point, face or window anchor accepts roller with normal and optional
travel_m. Its roller_resultant gives the signed normal load, force on the
part and moment about the frame origin in undeformed coordinates. For
intersecting constraints the solver recovers each multiplier from the
reaction in the Cartesian free components. The solid roller_resultants
follow input order. cartesian_reaction_N and mid_cartesian_reaction_N
exclude guide forces. Total nodal reactions still include them.

For the heated synthetic bar, −EαΔT A = −1400 N in x. The guide carries
−2333.33 N along its normal, countered in y by a +1866.67 N stop.
Integrate nodal moments including quadratic midpoints. Treating the load
as centered can hide the discretization error from transverse restraint.

parts 的点、面或局部窗口锚可设 roller，给 normal 和可选 travel_m。
roller_resultant 报有符号法向力、作用在零件上的力及相对未变形坐标原点的矩。
交叉约束按笛卡尔自由分量分解，solid 的 roller_resultants 与输入同序，
cartesian_reaction_N 及二次中点对应字段已扣导向力，总节点反力仍含导向力。
本例轴向 −1400 N，斜向 −2333.33 N，横向限位 +1866.67 N。力矩需逐节点
求和并计入二次中点。假定合力作用在面心会掩盖横向约束引起的离散误差。

### Elastic guides and clearance / 弹性导向与间隙限位

```sh
os-physics examples/stop.json --fields anchors/right/stop_resultant,fields/structure/residual_N
```

For a named exterior face (including a window) give
`"stop":{"normal":[3,4,0],"stiffness_N_m3":5e12,"gap_m":1e-6}`.
For a solid, list these objects under `stops`, adding `faces` (vertex
triangles, each used once across stops). The normalized global direction
n points toward the stop. Positive clearance g is measured along n.
A fixed stop applies traction −k max(n·u−g,0)n per original surface area.
Zero gap still allows release. Omit gap for a bilateral elastic guide
with traction −k(n·u−r)n. Optional signed `rest_m` sets the fixed
stress-free displacement r along n, default zero. It excludes `gap_m`. Tangential slip is free. Restrain rigid modes
even when all unilateral stops open.

`stop_resultants` follow input order. Force acts on the solid, moment
uses undeformed coordinates about the frame origin. Work from the
undeformed state is initial minus current spring energy. With `rest_m`
the result includes `initial_energy_J` = k A r²/2 at zero displacement.
Otherwise initial energy is zero.
For a step subtract the two work readings. No dissipation, moving stop,
finite rotations or dynamics. As with foundations, constraint reactions
exclude the spring load. A damped active-set solve uses six positive
degree-four quadrature samples per triangle for P1 or P2. Active area
and peak compression are sampled. Refine the mesh near partial contact.
Check residual_N and stop_iterations (64 step limit).

The synthetic axially expanding bar has free normal travel 2.4 µm.
After 1 µm clearance, the load magnitude is
1.4e−6 / (1/5e8 + 0.6²/3.5e8) = 462.264 N. The force passes through
(20,5,5) mm and stores 0.213688 mJ.

具名外表面或窗口用 `stop`，实体用 `stops` 并逐组给出不重复的外表三角形
`faces`。全局单位方向 n 指向支座，沿 n 的间隙为 g。每单位原面积受力
−k max(n·u−g,0)n。零间隙可开离，省略间隙则双向受力。无摩擦，
所有单边支座脱开后仍需消除刚体自由度。各组支座对实体的力矩以原构形
坐标原点为基准，约束反力不含弹簧力。双向支座可用 rest_m 给出沿 n
的固定有符号无应力位移 r，默认零，与 gap_m 互斥。面力为 −k(n·u−r)n。
设置后 initial_energy_J 给出零位储能 k A r²/2。支座从零位到当前所做功为
初始储能减当前储能，区间功取两次读数之差。限小变形静力，无耗散。阻尼活动集迭代
最多 64 步，检查残差。一二阶单元均用每面六点四次精度积分，接触面积和
峰值压缩为采样值，部分接触须细化。合成杆自由法向位移 2.4 µm，
扣除 1 µm 间隙后法向力大小 462.264 N，过端面中心，储能 0.213688 mJ。

### Unresolved contact strips / 未分辨的接触窄带

Use [stop_bounds_depth](stop_bounds.md#audit-a-solved-solid--复算实体限位)
to reintegrate force, moment, energy and area at the computed displacement.
可用 [stop_bounds_depth](stop_bounds.md#audit-a-solved-solid--复算实体限位)
在计算位形上复算合力、力矩、储能和接触面积。

```sh
python benchmarks/stop_strip.py
python benchmarks/stop_strip.py --emit 4 | os-physics - --fields stop_resultants
```

Set `subdivisions` per stop from 0 (default) to 5 to split each triangle
into four at each level. This increases quadrature cost by 4 per level
without adding displacement unknowns. For unilateral stops the six
samples recover the quadratic Bernstein coefficients of n·u−g on each
subtriangle. Their convex hull encloses the polynomial. Sum areas
where every coefficient is positive for the lower estimate and where
any is positive for the upper estimate (`active_area_range_m2`).
`compression_ceiling_m` is the maximum coefficient clipped below at zero.
These diagnostics concern the computed displacement only, subject to
roundoff at touching. They cannot bound continuum errors or the change
in equilibrium under refinement.

A prescribed slope 0.001 leaves a compressed strip 0.4 mm wide along
a 10 mm edge. Linear pressure peaks at 2 MPa so the exact compression
is 4 N. Default sampling misses it entirely but reports a 0.4 µm
ceiling. Level four gives 4.050 N. Check successive levels as errors
can change sign.

各支座可设 `subdivisions` 为 0 至 5，默认 0。每级四分三角形，采样量
乘四，位移自由度不变。单边限位由六点还原二次 Bernstein 系数，全正和
至少一个正的子面面积和分别给出接触面积下、上估计，最大系数与零取大
估计压缩上限。仅针对当前离散位移，临界处受舍入影响，不约束重算后的
平衡或连续体误差。合成偏斜面沿 10 mm 边只有 0.4 mm 宽受压，峰值
2 MPa，解析合力 4 N。默认积分漏掉整条窄带，仍提示压缩上限 0.4 µm，
四级得 4.050 N。误差可能变号，应逐级复核。

### Stored energy and virtual work / 储能与虚功

```sh
os-physics examples/stop.json --fields fields/structure/elastic_energy/total_J,fields/structure/elastic_energy/virtual_work_J
```

Set `energy_audit:true` on a solid or parts model. Each static state
reports recoverable mechanical energy by cell and totals for the solid,
foundations and elastic stops. The 27-point volume rule integrates
½(ε−εₜ)ᵀD(ε−εₜ) through degree five under the supported temperature
laws. Engineering shear is paired with physical stress. The check uses
the final displacement as a virtual displacement. Internal virtual work
∫σ:ε equals applied load, constraint and spring virtual work combined.
Applied includes body, nodal and face loads. Constraints include guides.
For a unilateral stop with signed normal force F, gap g and energy U,
the virtual contribution is −2U+gF. Actual work from rest is −U.
These are static checks. They omit thermal storage, dissipation and
dynamic effects. A small imbalance alone cannot certify mesh accuracy.

In the heated coupon, axial strain energy is 0.109897 mJ and stop energy
0.213688 mJ. The virtual spring work is −0.889640 mJ. The 1 µm gap
enters the virtual calculation even though no spring force acts during
initial travel.

实体或命名装配开启 `energy_audit:true`，逐单元积分可恢复弹性能，另列地基、
限位和总储能。27 点体积分覆盖现有温变定律下最高五次的能量密度。用末态
位移作虚位移，内虚功应等于体力、节点载荷、面载荷、约束及弹簧虚功之和。
法向力 F 带符号，单边限位虚功 −2U+gF，实际从零位做功 −U。合成受热杆
实体储能 0.109897 mJ，限位储能 0.213688 mJ，弹簧虚功 −0.889640 mJ。
只核对静力，不含热储能、耗散和动力项，平衡残差不能证明网格精度。

### Resolve a moving pressure front / 平衡内切分接触区

For one unilateral stop on a P1 solid set `clip_P1: true` and omit
subdivision. Each Newton step clips the reference triangles at zero signed
travel. Integrating the consistent surface mass over the compressed polygons
gives the tangent (pressure vanishes on the moving edge). Resultants report
zero fixed samples and the integrated area. Interval switching uses the
symmetric difference of endpoint polygons, missing any intervening reversals.

With transient local `slope_W_m2K_Pa` feedback the iteration now relaxes
**signed** nodal pressures before clipping. Background applies across the whole
patch. Read `nodes`, `signed_pressure_Pa` and `nodal_heat_J` in matching order.
Negative values indicate clearance. Heat uses the last trial operator while
pressure reports the solved state within `tolerance_Pa`. This option does
not extend fixed-sample patch studies or higher-order solids.

Run `python -m benchmarks.cut_shoe`. The prescribed strip gives 992.25 N
and 63 mm² analytically. With free interior rows and reciprocal heat, starting
at 0 or 50 MPa gives 2.31911 J at four steps. Eight steps gives 2.37219 J.
Four transverse divisions at four steps gives 2.21415 J. Agreement across
starts establishes neither uniqueness nor spatial or temporal convergence.

单个一次实体单向限位可用 `clip_P1: true`，不做细分。牛顿迭代在参考三角面上
沿零间隙切分，压强在边界消失，切线取受压区一致质量矩阵乘刚度。固定采样数为零，
切换面积只取两端区域的对称差，不能发现区间内往返。瞬态局部反馈先松弛节点
有符号压强再切分，背景换热遍布整面。负值表示脱开，按 nodes 顺序读取节点热量。
热量取末次试算算子，压强取容差内平衡解。仅限上述模式。
合成条带解析值为 992.25 N、63 mm²。自由内行四步两初值取热均为 2.31911 J，
时间加密为 2.37219 J，横向加密为 2.21415 J。不能推断唯一性或时空收敛。

### Can the stored stop trace resolve opening? / 存储面场能否判定开离？

`os_physics.contact_range.contact_range(approach_m, gap_m, node_error_m=0,
gap_error_m=0)` takes six normal displacements in A,B,C,AB,AC,BC order
(vertices then edge midpoints). Give a common absolute error radius or six
independent radii, and an independent constant gap tolerance, all in metres.
It returns exact rational minimum and maximum excess over a straight P2
triangle and these error boxes. Each vertex shape changes sign at half its
barycentric coordinate range. Splitting there gives four quadratic envelopes
per bound. Test corners, edge stationary points and any isolated interior
stationary point. A positive minimum means compression throughout, a negative
maximum means separation throughout. Overlap with zero need not imply mixed
contact under uncertainty. This postprocess does not recompute equilibrium
or estimate the input errors.

按顶点 A、B、C 和边中点 AB、AC、BC 顺序输入六个法向位移，给出统一或逐节点
独立误差半径和独立常量间隙公差，单位米。在重心坐标 1/2 处分四片，逐片核对
二次上下包络的角点、边驻点及内部驻点，返回精确有理数极值。最小值正表示
全压紧，最大值负表示全开离。有误差时跨零不一定局部接触。仅适用于直边二次
面上给定的场，不估算装配或求解误差，也不重求平衡。

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_range
OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_range --offsets 25 --gap-error-m 4e-21
```

In the synthetic coupon at +25 binary spacings, the coupled field can
indicate opening or compression across libraries. The illustrative gap
budget removes both decisions. JSON endpoints are rounded after comparison.
合成试件 +25 浮点间距处，不同依赖下耦合场分别全开离和全压紧。示例间隙
公差使两种判断都未决。JSON 端点在判断后舍入。

### Uniform temperature and free expansion / 均温与自由膨胀

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_thermal`.
For the detached synthetic bar at 310 K, compare the exact constant
solution with stored element row sums, global row sums, the reduced
right hand side and the final solve. Propagate successive residual
differences through the same stored 18-node block by rational elimination.
The contributions sum exactly before output rounding. For the nominal
equal-volume mesh with zero Poisson ratio, axial virtual displacement x
gives mean end approach error 0.6 L α times volume mean temperature error.
This excludes mechanical assembly and local contact. Opposite errors can
cancel, so a smaller linear residual can worsen agreement with uniformity.

合成杆去掉限位，两端 310 K。依次检查单元行和、全局行和、约化右端及解，
将残差增量通过同一已存 18 节点自由块有理消元，输出舍入前逐点精确相加。
标称等体积剖分和零泊松比下，取轴向虚位移 x，端面平均接近量误差为
0.6 L α 乘体平均温度误差。不计力学装配和局部接触。相反误差能抵消，
线性残差更小也可能离均温更远。

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_local` to apply
each temperature error field alone as a small load. Compare the exact
extrema of the resulting stored quadratic traces and their face means.
The mean uses edge midpoints only, providing a check against axial virtual
work. `total` is the thermal effect. `load_rounding` compares that response
with subtracting assembled loads around 10 K, including solve roundoff.
`combined` includes the original mechanical load and stiffness defects,
before final displacement solve roundoff. Add the reference excess for
the +25 gap. No term includes contact feedback.

上述局部复算单独施加各温差小量，比较存储二次面场极值及仅用边中点积分的
端面均值，以轴向虚功核查。total 为热误差响应。load_rounding 是在 10 K
附近装配后作差相对直接小量响应的差异，含线性求解舍入。combined 包括原始
力学载荷和刚度缺陷，未计最终位移求解舍入。+25 间隙要加上参照余量。
均未恢复接触反馈。

### Sub-ulp contact corrections / 小于浮点间距的接触修正

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_coupled` keeps
the native solve including iteration failures. Starting from detached
displacement it separately takes four undamped Newton corrections, forming
exact rational residuals from stored stiffness, load, projection, gap and
spring weights. Inspect each residual and active set, then compare rounding
the displacement alone and also rounding the projection. This diagnostic
does not override convergence or remove assembly and quadrature errors.
The last iterate alone cannot certify the active set.

保留原解与迭代失败。另从脱开位移起算，按存储刚度、载荷、投影、间隙和
弹簧权重求精确有理残差，保留四次无阻尼牛顿修正。逐步检查残差及活动点，
再比较只舍入位移和额外舍入投影。诊断不改收敛判据，仍含装配和求积误差，
仅凭末次迭代不能认证活动集。

Add `--check` to test a **local root of the stored sampled equations**.
For the final active tangent A form a dense approximate inverse R. Rebuild
A exactly from the stored bulk matrix and active spring outer products.
Evaluate d = ‖I−AR‖∞ exactly using integer products of scaled dyadic
entries. If d < 1, the displacement correction for residual r is bounded
by ‖R‖∞ ‖r‖∞ / (1−d). Multiply by each projection row's absolute sum.
Only strict separation from zero at every sample sets `strict_signs`.
The fixed-set linear root then also solves the unilateral equations.
Comparisons precede JSON rounding. Dense storage limits this check to
small cases. No guarantee of global uniqueness, unsampled sign, accuracy
of input matrices or physical contact follows.

加 `--check` 检查**已存采样方程的局部根**。对末步活动切线 A 求稠密近似逆 R。
按已存刚度和活动弹簧外积精确重建 A，以二进制有理数缩放后整数乘加精确算
d = ‖I−AR‖∞。当 d < 1 时，残差 r 引起的位移修正上界为 ‖R‖∞ ‖r‖∞ / (1−d)。
分别乘投影行绝对和，全部采样点严格不跨零才确认该线性根也解单侧方程。
判断先于 JSON 舍入。仅适合小算例，不保证全局唯一、未采样处符号、
装配准确性或实际接触状态。

When strict signs hold, `check.gap_change` brackets the first sample to
reach zero under a uniform gap increase or decrease, with all other stored
inputs frozen. Solve the fixed-set equilibrium derivative and use the same
inverse bound on its residual. Divide absolute excess by the speed toward
zero, retaining every possible first point. Both directions give positive
distances in metres with outward-rounded endpoints. An empty point list
excludes a crossing along that ray, a null upper endpoint alone leaves its
existence unresolved. Stop at the first zero. A decrease is physically
admissible only up to the original gap. These are continuous parameters,
even when an interval contains no other binary64 gap.

严格符号成立后，固定其他已存输入，沿统一间隙增减方向重平衡。用相同逆界
控制活动集方程导数的残差，按余量绝对值除以趋零速度，保留全部可能最先到零
的采样点。两方向均输出正距离，单位米，端点向外舍入。空列表表示该方向
无过零点，仅上端缺失则存在性未决。只追到首个零，减小量不得超过原间隙。
参数连续，即使可保持同一活动集的区间内没有其他双精度间隙也照实记录。

`check.gap_change.box` also allows a scalar wedge in the initial gap,
a + b(2y/W−1) + c(2z/W−1), with W = 0.01 m and fixed spring axes. It
brackets the smallest common radius on |a|, |b| and |c| that allows a
sample to reach zero. For each sample add the absolute values of its three
rebalanced derivatives before comparing samples. This is neither a rotated
normal nor a stochastic tolerance. At +25 the synthetic sensitivity can
be far below one binary64 spacing. Treat it as numerical sensitivity only.

box 允许标量间隙增量 a + b(2y/W−1) + c(2z/W−1)，W 为 0.01 m，弹簧轴固定。
逐点将重平衡后三个偏导的绝对值相加，再比较采样点，夹住能首次到零的
最小共同半径，即 |a|、|b|、|c| 各自的上限。未旋转法向，不含概率假设。
+25 合成例远小于一个双精度间距，仅作数值灵敏度研究。

### Does the wedge change the total force? / 楔形间隙会改变总力吗？

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_force --gap-m 2.3e-6 --radii-m 1e-8 2e-8 5e-8`

For the same shared box, sum signed force derivatives over the active
samples before taking absolute values. At 2.3 µm the synthetic bar has
33.019 N compression. The two linear gradients nearly cancel in total
force but can release a point. A 20 nm radius encloses 26.415–39.623 N,
while the first possible switch is near 33.477 nm. The 50 nm case stays
unresolved. These are stored sampled equations with no material or
assembly rounding uncertainty included. The axial reference gives
−330.189 MN/m for a uniform gap shift in full contact.

对同一个间隙误差盒，按各参数先累加活动点有符号力导数，再取绝对值。
合成杆 2.3 µm 间隙对应约 33.019 N。两个梯度对总压紧力的影响接近抵消，
仍能使局部开离。20 nm 半径时约 26.415–39.623 N，首次可能切换约
33.477 nm，50 nm 未决。仅限已存采样方程，未计材料或装配舍入误差。
全接触轴向参照的统一间隙导数为 −330.189 MN/m。

### Across changes of contact / 跨越接触切换

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_switch --gap-m 2.3e-6 --radius-m 5e-8`

In the same synthetic 50 nm box the force lies between about 16.509 and
49.529 N for the stored 24-sample equations. The corners have 19, 20 or 24
active points. Their minimum exceeds 17.39 N, missing the flat +50 nm
case at 16.5094 N. This separate check does not extend the fixed-set
derivative past a switch.

Let B project displacement onto sample normals, S be diagonal spring
stiffness including area, H = B K⁻¹ Bᵀ, and h the detached excess vector.
Compression p in metres solves p = max(h−HSp,0). Require ‖HS‖∞ < 1.
For T = HᵀS also require P+N < 1, where P and N are separate maximum
row sums of the positive and negative parts. On any active subset the
iteration v = 1−Tv restricted to that subset preserves [0,1/(1−N)] and
contracts. Extend its fixed point by zero elsewhere. Then w = Sv ≥ 0
and (I+HS)ᵀw ≤ S1, with equality on the subset. Consequently wᵀh is a
lower bound on total force for every gap, tight on that active set.
Force is the maximum of these affine functions, so its maximum over the
box occurs at a corner. A rescaled feasible w bounds the minimum from
below. The flat case provides a separate attainable comparison.
The dense inverse defect and rational residuals enclose h and H. Each
corner iteration uses an a posteriori residual divided by 1−‖HS‖∞.
Failed screens stay unresolved. No continuum or fabrication guarantee.

同一 50 nm 误差盒的 24 点离散压紧力约在 16.509 至 49.529 N 之间。角点
有 19、20 或 24 点受压，最小仍超过 17.39 N，漏掉仅统一间隙增加 50 nm 的
16.5094 N。这里单独求解接触互补条件。按上式消去实体自由度，要求原迭代
收缩，且转置加权矩阵正负部分各自最大行和之和小于一。每个活动子集上
对偶迭代保持非负区间，补零给出总力的仿射下界，在对应活动集上取等。
总力为这些下界的最大值，故最大值可查角点，最小值另用可行对偶下界和
可达平面工况核查。逆缺陷及有理残差控制凝聚误差，角点残差除以一减收缩
系数控制迭代误差。筛查不通过保持未决。未覆盖连续域和制造误差认证。

For `benchmarks.replay_gap_switch`, repeat with `--subdivisions 0`, 1
and 2. The 24, 96 and 384 point rules give almost identical force bounds
over the entire box. Yet at the (+,+,+) corner the forces are 17.4502,
17.4178 and 17.4297 N. The active shares by spring weight are 86.17%,
82.65% and 82.11%. Equal stiffness per area makes these quadrature area
shares. Counts alone ignore unequal weights. These differences do not
bound the continuum error. This dense check limits depth to two.

固定实体网格，仅把接触求积分成 24、96、384 点。整盒力范围几乎相同，
但全正角点压紧力依次为 17.4502、17.4178、17.4297 N，按弹簧权重计受压
占比 86.17%、82.65%、82.11%。本例单位面积刚度相同，占比对应求积面积，
不能按点数直接估计。差值不界定连续域误差。稠密核查限两级细分。

### Integrate a fixed quadratic face / 固定二次面积分

`os_physics.contact_range.contact_moments(approach_m, gap_m, depth=10)`
takes the six values in the same order as contact_range and returns
rational bounds on positive area fraction and on mean positive excess
over the entire triangle. Split mixed Bernstein controls into four
children at edge midpoints. On a mixed leaf, clip the control mean for
the lower bound and average clipped controls for the upper bound. The
basis functions are nonnegative with equal integral. Zero excess over
a whole triangle counts as inactive. Work increases along the zero set.

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_patch` independently
solves the (+,+,+) corner on each rule, then freezes that displacement
and uses exact 3:4:5 projection and a linear gap on nominal equal-area
triangles. For 24 samples, 17.450155 N becomes 17.427534–17.427538 N.
At 384 samples, 17.429726 N becomes 17.429603–17.429607 N. JSON endpoints
are rounded to nearest. Reintegration does not rebalance the field.

按 contact_range 的节点顺序给六个值，返回正区面积占比及全片平均正压入量
的有理上下界。混号 Bernstein 控制值按边中点分四片。末级先平均再取正部
给下界，先取正部再平均给上界，利用非负基函数等积分。整片为零视为未接触。
上述合成全正角点逐级重平衡后固定每一位移场，按 3:4:5 法向和标称等面积
三角片重新积分。24 点总力由 17.450155 变为约 17.427536 N，384 点由
17.429726 变为约 17.429605 N。JSON 端点就近舍入。重新积分后未再平衡。

### Return the compression load / 压入载荷回传

`os_physics.contact_range.contact_matrix(excess_m, depth=8)` estimates
the six-by-six consistent P2 mass per unit triangle area on positive
excess. Multiply by the six nodal excesses, area and spring stiffness
per area to obtain the nodal compression load. Individual nodal entries
can be negative. Floating Bernstein controls identify mixed cells for
subdivision. The degree-four rule samples terminal cells, so a narrow
active strip can still be missed.

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_rebalance` starts
at the 24-point (+,+,+) field and updates displacement with this tangent.
Depths 2, 4, 6 and 8 give 17.429726, 17.429673, 17.429712 and 17.429712 N.
Check the full residual history, the independent fixed-field integration
and the supplied `--tolerance-N`. At most 64 undamped corrections are
taken. A small sampled residual alone cannot settle area or force error.

按上述六节点顺序输入压入量，返回正区每单位三角形面积的一致质量矩阵估计。
乘节点压入量、面积和单位面积刚度得到节点压紧载荷，个别节点值可为负。
按浮点 Bernstein 控制值细分混号区，末级四次求积仍会漏掉窄带。上述命令从
24 点全正角点解开始回传，2、4、6、8 级总力约为 17.429726、17.429673、
17.429712、17.429712 N。核对完整残差历程、独立固定场积分及自选力容差。
最多 64 次无阻尼修正，采样残差小不能单独判定面积或力的误差。

For contact_range and contact_moments, NumPy binary scalars use their
represented ratios and fixed-width integers are widened before arithmetic.
This preserves extended precision where available. contact_matrix remains
a binary64 estimate.
两个有理接口按 NumPy 浮点标量的已存比值转换，定宽整数先转任意精度，
避免中间乘积溢出。contact_matrix 仍按双精度估计。

### Check the force at each node / 核对各节点力

`os_physics.contact_range.contact_weights(excess_m, depth=10)` gives
rational lower and upper means of each signed basis function times
positive excess. On a positive cell the Bernstein product integral is
exact. Mixed leaves multiply bounds on each shape by bounds on mean
compression. Multiply by area and stiffness per area for scalar forces.

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_residual --depth 10`
compares the sampled equilibrium with the resulting full-face residual
on free coordinates, retaining the stored bulk matrix, nominal equal
triangle areas and exact 3:4:5 normal. At quadrature depths 0, 2 and 4
the sampled residual is below 2 pN in one run, but the integrated one
is about 24.87 mN, 0.786 mN and 14.6 µN. This tests a fixed displacement
on one mesh. It does not bound displacement or stress errors by itself.

上述接口对每个带符号形函数乘压入量正部求平均，返回有理上下界。全正片上
精确积分 Bernstein 乘积，混号末片用形函数范围乘平均压入量界。再乘面积和
单位面积刚度得到各标量力。上述命令以已存体刚度、标称等面积三角形和
精确 3:4:5 法向复核自由坐标残差。求积深度 0、2、4 时采样残差均可低于
2 pN，全片残差仍约 24.87 mN、0.786 mN、14.6 µN。只检查同一网格的固定位移。

### Equilibrium on the stored mesh / 已存网格上的平衡

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_energy --level 8 --depth 12`
uses the same (+,+,+) 50 nm wedge. The resulting total compression lies
in 17.42971066–17.42971244 N in one run. This includes the remaining
equilibrium error for exact face integration with nominal areas, rational
normal and gap, stored bulk stiffness and load. It excludes their assembly
error, volume discretization and uncertainty in the physical inputs.

For the symmetric part of free stiffness, an exact inverse defect gives
a lower bound λ on absolute eigenvalues. Check that its infinity distance
to a positive semidefinite Cholesky Gram matrix is smaller than λ by
integer dot products. This rules out negative eigenvalues even if stored
stiffness is slightly nonsymmetric. Let x be the Euclidean displacement
error, y the L² error in positive excess weighted by spring stiffness,
and r the integrated residual norm. The positive part obeys
(a₊−b₊)² ≤ (a₊−b₊)(a−b), hence λx²+y² ≤ rx. Thus x ≤ r/λ and total
compression error ≤ r√(total spring stiffness / λ)/2. A failed stiffness
check leaves the equilibrium bound unresolved. Dense inverse work limits
this diagnostic to small problems.

同一全正角点在一套环境下得到 17.42971066–17.42971244 N。用自由刚度对称
部分的逆缺陷界定特征值绝对值下限 λ，再用整数点积检查它到半正定矩阵的
无穷范数距离小于 λ，排除负特征值。利用正部映射的上述不等式，以节点位移
误差二范数 x、刚度加权压入误差 y 和全片残差二范数上界 r 得 λx²+y² ≤ rx。
给出位移与总力误差上界。只计已存体刚度和载荷、标称面积、有理法向及间隙
的面上积分和平衡误差，不含装配、体离散或实物误差。稠密核查仅适合小问题。

### Eight wedge corners / 楔形间隙八角点

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do python -m benchmarks.replay_gap_corners --shape 4 2 $n; done
```

At 2.3 µm nominal gap, signs apply to the shared offset and the centered
y and z profiles, each scaled by 50 nm. The ninth case holds the positive
offset and zeros both gradients. At update level 6 and audit depth 10,
its 16.50943 N falls below every corner on both synthetic meshes. For
positive offset, the four corner intervals lie inside 17.42969–17.45443 N
with one z layer and 17.41576–17.43604 N with two. All four negative-offset
corners are near 49.52830 N. For positive offsets with both gradients
positive, even the equilibrium contact fractions separate (0.82208–0.82307
versus 0.82549–0.82614). To enclose the fraction, shift the trial trace
both ways by 5/3 times the displacement norm bound, using the absolute
P2 shape sum and unit normal. These are fixed discrete problems with the
same exclusions as above. No bound over the whole input box follows.

合成算例以 2.3 µm 为标称间隙，共同偏置、中心化 y 和 z 梯度各取 ±50 nm。
第九种取正偏置、双零梯度，两网格均为约 16.50943 N，低于八个角点。
正偏置四角随 z 向一层改为两层从 17.42969–17.45443 N 变到
17.41576–17.43604 N 范围内。全正角点的平衡接触比例区间也不相交。
按二次形函数绝对值之和上界及单位法向，以位移范数界的 5/3 倍双向
平移压入场包络受压面积。上述存储方程的限制仍适用，不能界定整盒或体离散误差。

### Force throughout the wedge box / 楔形误差盒总力

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 1 2; do python -m benchmarks.replay_gap_box --shape 4 2 $n; done
```

Use the preceding profiles with all three coefficients varying continuously
from −1 to 1. For each fixed stored problem the free equation is
Ku + ∫Bᵀp = f, with normal trace Bu, gap g and pressure p = k(Bu−g)₊.
The spring law gives (Δp)²/k ≤ Δp(BΔu−Δg). For a spatially constant
change of gap, subtract the two equilibrium equations and test with Δu.
Thus Δg ΔF ≤ −λ‖Δu‖² − ∫(Δp)²/k ≤ 0 for total compression F.
The maximum occurs on the smallest-offset face of the box. Check strict
closure at its four corners with displacement error included. Their convex
combinations then solve the linear closed equations with positive pressure
everywhere, so the largest corner upper bound suffices. If strict closure
is unresolved, this procedure returns no box interval.

For the lower end, solve Kᵀw = mean(B)ᵀ and enclose the adjoint error
by the exact residual norm divided by λ. Since p/k ≥ Bu−g and p ≥ 0,

    F (1/(k area) + max(Bw)) ≥ wᵀf − mean(g).

Use a lower bound on the detached mean wᵀf, a P2 upper bound on Bw and
the largest mean gap, attained at a largest-offset corner by affinity.
All evaluations must use identical stored equations. This allows switching
inside the box without assuming that a corner minimizes force. The two
synthetic meshes both give 16.50943396–49.52830189 N rounded outward.
The enclosure concerns the specified discrete problems only. Their
agreement does not bound bulk discretization or assembly error.

三项系数各在 [−1,1] 内连续变化。利用压力正部映射及自由刚度对称部分的
正下界，均匀增大间隙时总压力不增。最小偏置面四角计入位移误差后若仍处处
受压，其凸组合也满足闭合方程，故可取四角最大上界。不能确认全闭则留作
未决。下界用平均接近量的转置伴随方程，按有理残差和 λ 限定伴随误差，
用二次迹的峰值、自由接近量下界和最大平均间隙代入上式。允许盒内开闭变化。
两套固定网格均得到 16.50943396–49.52830189 N，逐次核对存储方程一致。
此结论不涵盖体离散、装配或真实几何误差。

### Nominal bulk equations / 标称体方程

```sh
for n in 1 2; do OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_assembly --layers $n; done
```

Reassemble the coupon with exact subdivisions of the stored lengths,
ν = 0, E = 70 GPa and uniform 10 K rise. Axial free expansion u₀ uses the
stored expansion coefficient. The same face coordinates, spring, normal
and gap profiles are retained. Integrate the linear P2 gradients by the
tetrahedral moments ∫λᵢλⱼ = V(1+δᵢⱼ)/20 in rational arithmetic.
Let δ bound the stiffness difference in operator 2-norm by the larger
of the absolute row and column sums, λ bound stored coercivity from below
and S denote total spring stiffness. For nominal equilibrium u, test with
u−u₀. Pointwise pressure p contributes at most p(d−p/k) ≤ k(d₊)²/4
where d is free excess. Thus

    ‖u−u₀‖ ≤ max(d₊) √(S/(4(λ−δ))).

At u the stored residual is bounded by ‖Kstored u₀−fstored‖ + δ‖u−u₀‖.
Apply the preceding equilibrium error estimate. Over the entire wedge
box one run bounded the resulting force change by 0.59 and 3.17 nN for
one and two layers respectively. This compares two discrete operators
on the same connectivity. No uncertainty in physical inputs, mesh
convergence or continuum solution is included.

按已存边长精确等分，以零泊松比、70 GPa、均匀升温 10 K 及存储膨胀系数
重建标称自由伸长 u₀。保留面坐标、弹簧、法向与间隙。以四面体重心坐标
二阶矩有理积分，行列绝对和约束刚度差 δ。用标称平衡位移减自由伸长作
虚位移，按上式界定位移变化，再将存储方程残差传至总力。整盒一层和两层
算例的力差分别不超过 0.59、3.17 nN。只比较相同连接下的两组离散方程，
未涵盖物理输入误差、网格收敛或连续体解。

### Geometry tolerances / 几何公差

```sh
python -m benchmarks.replay_gap_geometry --size-um 1 --normal-ppm 10
```

In a separate synthetic control use exact decimal dimensions, the same
gap box and uniform axial strain 0.0002. Vary bar length L and square
side independently by ±1 µm and the x component n of the unit normal
by ±10⁻⁵ in the xy plane. The y displacement on the contact face remains
fixed. For an exactly integrated conforming elastic model containing
the axial linear field, ν=0, use x as an axial virtual displacement.
The mean normal approach falls by n²L times mean pressure P divided
by E. Thus cP ≥ d with c = 1/k + n²L/E and d = nL strain − mean gap.
Zero gradients attain the lower limit max(d,0)/c. It is nondecreasing
in length, and any positive interior extremum in n is a maximum.

Testing with the change from free expansion gives elastic work at least
n²LP²/E per area by projection onto the axial field. The pressure law
then yields cP² ≤ dP + σp σg − σp²/k ≤ dP + k σg²/4, using spatial
standard deviations. Each centered linear gap slope contributes its
squared amplitude divided by three to σg². Use the smallest c and
largest d for the upper root. The resulting 16.45377–50.94335 N includes
a flat witness near 49.58965 N, above the fixed-geometry maximum.
These illustrative tolerances exclude material changes, physical
surface errors outside the profiles and proof of solver convergence.

独立合成对照采用精确十进制尺寸和均匀轴向应变 0.0002，保留间隙盒。
长度和方形边长各独立变化 ±1 µm，xy 面单位法向 x 分量改变 ±10⁻⁵。
接触面 y 向固定，泊松比为零。对精确积分且含线性轴向位移的协调离散，
用轴向线性虚位移求平均压力下界，零梯度可达。按轴向投影限制弹性功，
再用压力和间隙的空间标准差得上述二次上界。范围为 16.45377–50.94335 N，
平间隙可达约 49.58965 N，超出固定几何最大值。仅为假设公差，
未包括材料变化、任意表面误差或求解器收敛证明。

### Full-face lift-off / 全片临界开离

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.replay_gap_liftoff --depth 9
```

Apply a spatially uniform gap of 2.4 µm plus 23 or 25 binary64 spacings.
Keep rational displacement corrections after solving for the midpoints
of the signed, integrated nodal residual intervals. Use the floating
contact tangent only to propose corrections. Bound remaining displacement,
force and area with the full-face residual, stored free stiffness and
rational 3:4:5 normal. Four corrections at +25 on one stack give
0.166570–0.166574 pN and 29.18–29.31% active area. Another gives
3.75153 pN with essentially full coverage. The axial free expansion
reference predicts separation in both cases. These are different stored
systems. The original native iteration failure at +23 and the +25
sampled sign disagreement remain. No claim about physical contact follows.

均匀间隙在 2.4 µm 基础上增加 23 或 25 个双精度间距。以有符号节点
积分残差区间中点求修正，位移更新保留有理数，浮点接触切线仅用于
提出修正。再用全片残差、存储自由刚度及有理法向约束剩余误差。
+25 时某环境得到 0.166570–0.166574 pN、29.18–29.31% 受压，
另一环境约 3.75153 pN、几乎全片受压。轴向自由热胀参照均为开离。
不同环境装配得到不同存储方程。+23 原生未收敛及 +25 采样判定差异
均保留，不能据此裁定实物接触。

### Last pressure / 最后开离

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_threshold
```

A uniform gap at or above the maximum detached normal approach permits
zero pressure. Below it the unique detached displacement would penetrate,
so equilibrium must carry pressure. Use two retained corrections, a
coercivity bound and exact P2 extrema. Offsets are in binary64 spacings
above 2.4 µm. One stored system gives a full-face threshold 32.28852.
At 24 and 384 samples the thresholds are 31.57276 and 32.12606 when
the third barycentric coordinate is reconstructed exactly from the
first two and the rational normal is used. With the stored projection
rows the corresponding values are 31.23197 and 33.45644. Thus offset
32 can miss contact and offset 33 can invent it. This isolates projection
and coverage effects before any rounding of the final displacement.
The native iteration may still fail. Another stack gives a full-face
threshold 58.71790, leaving bulk assembly differences in place.

均匀间隙不小于脱开解的最大法向接近量时可全开。反之若总压力为零，
唯一脱开解将穿透，矛盾。用两次保留修正、刚度下界与二次迹极值计算
临界值，单位是 2.4 µm 处双精度间距。某环境整面临界值 32.28852，
24 和 384 点使用前两个重心坐标精确补足第三项及有理法向时分别为
31.57276、32.12606，存储投影则为 31.23197、33.45644。+32 可漏检，
+33 可误报。另一环境整面为 58.71790。这里只分离采样覆盖与投影，
未消除体装配差异或原生迭代失败。

### Uncertain P2 pressure / 二次面压力公差

```python
from os_physics.contact_range import contact_envelope
result = contact_envelope([0]*6, 0, node_error_m=[1e-9, 0, 0, 0, 0, 0], depth=4)
print([float(x) for x in result["mean_m"]])
```

Supply normal approach in metres at A,B,C,AB,AC,BC and a uniform gap.
Use independent absolute nodal radii and a common gap radius
(`gap_error_m`). Rational bounds cover positive area fraction and mean
compression over the entire triangle. Multiply by area and constant
spring density for force. Integrate sign-dependent envelopes on four
equal triangles, with up to `depth` further splits on mixed cells.
For the upper mean, positive part is convex in the three vertex values
and monotone in all midpoint values. Check up to eight vertex corners
with the largest midpoint values and smallest gap. The lower mean also
uses the signed integral. A single uncertain vertex here gives 0 to
0.0625 nm, half the upper value from freely changing its sign across
the face. This bounds supplied traces without mechanical feedback.

按 A、B、C、AB、AC、BC 输入法向接近量及统一间隙，单位米。节点误差
半径可独立指定，另可给公共间隙误差半径。返回严格受压面积比例和全片
平均压入量的有理界。后者乘以面积和恒定单位面积弹簧刚度得到总力界。
先在四片上积分逐点包络。正部对顶点值凸、对边中点单调，平均上界另取
最小间隙和最大边中点值，至多枚举八个顶点组合。下界再用有符号均值。
单顶点示例为 0 至 0.0625 nm，逐点任意变号则上界加倍。未重算力学平衡。

### Line of action / 压力作用线

```python
from os_physics.contact_range import contact_centroid
face = [(-1, 0, 2), (1, 0, 2), (-1, 2, 2)]
print(contact_centroid(face, [0, 2, 0, 1, 0, 1], 1, depth=1)["centroid_m"])
```

Use three straight triangle vertices in one Cartesian frame in metres.
For a fixed normal and uniform positive spring density the example
pressure is proportional to positive x. The pressure centroid is
(1/2, 1/4, 2) m. Use the same error arguments as `contact_envelope`.
Integrate nonnegative distance to both ends of each coordinate range
against pressure envelopes, then intersect the two centroid bounds.
This avoids scaling a large coordinate origin by the uncertainty in
total force. If the lower mean is zero, `centroid_m` is `None`. The
coordinate intervals need not be jointly attainable.

三顶点在同一笛卡尔坐标系下以米给出。法向固定，单位面积弹簧刚度
恒正且均匀。示例压力与 x 正部成正比，压力中心为 (1/2, 1/4, 2) m。
误差参数同上。各轴分别从两端量取非负距离，对压力包络积分后取交，
避免总力误差乘上大坐标原点。平均压入量下界为零时不返回作用点。
各坐标区间端点未必能同时取到。

### Combining pressure patches / 跨片压力中心

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.replay_gap_liftoff --centroid --depth 8
```

Pass a list of mappings to `contact_resultant(patches, depth=...)`.
Each mapping supplies the arguments of `contact_centroid` except depth,
plus `spring_N_m` (area times spring density). Use a common frame, parallel
pressure directions and no duplicate triangles. A possibly loaded triangle
whose local force lower bound is zero keeps its full coordinate range.
At each coordinate endpoint, sort the local endpoints and check successive
splits between high and low force weights. A weighted mean decreases
as weights below the mean increase, and increases as weights above it
increase. No centroid is given if total force can vanish.

In the synthetic +25 example the stored equations on one stack place the
pressure center at y = 8.900–8.907 mm, z = 3.891–3.908 mm. Another places
it near y = 5.284 mm, z = 4.515 mm. Neither predicts a physical load
location for the nominally separated bar.

各片按上节参数另给面积乘弹簧密度 `spring_N_m`，共用 depth。所有三角形
采用同一坐标系且压力方向相同，每片只计一次。局部下界为零但可能承载
的片保留整片坐标范围。各轴按位置排序，顺次检查高低权重分界点，
利用增加均值以下权重使均值下降的性质。总力可能为零则不报中心。
+25 合成例的存储方程在两环境下分别给出约 (8.903, 3.899) 和
(5.284, 4.515) mm 的 (y,z) 压力中心，均不能解释为实物接触位置。

### Named pressure checks / 按名称复核压力

```sh
python -c 'import json; c=json.load(open("examples/stop.json")); c["pressure_checks"]={"right":{"depth":3,"gap_error_m":1e-9}}; print(json.dumps(c))' | python -m os_physics - --fields anchors/right/pressure_check
```

In a parts case request a final-field check per unilateral stop.
Supply integer `depth` and optionally nonnegative scalar radii
`node_error_m` (normal approach) and `gap_error_m` (common gap).
The check uses the stored final P1 or P2 field, binary64 triangle
areas and normalized direction, with exact products and outward
display rounding. P1 is elevated to P2, with the same radius allowed
at edge midpoints. Read the positive compression interval in N and
the pressure center intervals in m in the original frame. The example
gives about 461.764–462.764 N. The original sampled stop result and
convergence requirements are unchanged. The check excludes changes
of displacement due to a perturbed gap unless covered by the supplied
node radius. It does not estimate that radius or verify earlier snapshots.

在 parts 模型内指定单边限位名称和整数深度，可另给非负标量法向位移
误差半径与共同间隙误差半径。采用末态存储场、双精度三角形面积和
归一化方向，精确计算乘积并向外舍入。一次场升至二次，边中点也允许
相同误差半径。读取正压力合力区间（N）和原坐标系压力中心区间（m）。
示例约为 461.764–462.764 N。保留采样结果和收敛要求，不复核早期
快照。间隙变化导致的位移反馈须由调用方给出的节点误差覆盖。

### Normal impulse between snapshots / 快照间法向冲量

```sh
python -c 'import json; from benchmarks.stop_crossing import model; c=model(); c["thermal"]["snapshot_indices"]=[0,1,2]; c["pressure_checks"]={"right":{"depth":1,"time_panels":16}}; print(json.dumps(c))' | python -m os_physics - --fields anchors/right/pressure_check/history
```

For transient parts add positive integer `time_panels` to a named
pressure check. On each pair of adjacent saved thermal indices,
linearly interpolate the **displacements**. The integrated positive
compression is convex in interpolation time. Sum midpoint lower and
trapezoidal upper estimates over the requested number of equal panels,
including spatial and input bounds at each evaluation. The synthetic
20 s pulse gives 2216.98–2228.78 N s at 16 panels per interval. This
bounds the interpolated path only. Instantaneous re-equilibration can
give a different impulse. An omitted snapshot leaves adjacent intervals
in `missing_indices` and total `impulse_N_s` null.

给瞬态压力复核增加正整数 time_panels。相邻已存热历程索引间线性插值
位移，正压合力为时间的凸函数。各等分段中点下界和梯形上界均包含空间
与输入误差。合成 20 s 脉冲每区间 16 段得到 2216.98–2228.78 N s。
只适用于该插值路径，逐时重平衡可能不同。快照遗漏时列出相邻缺失区间，
总冲量留空。

### Which field should be interpolated? / 插值对象与冲量

`python -m benchmarks.stop_impulse` compares three paths on a 20 s
triangular temperature pulse. All thermal nodes have prescribed
temperature. At every instant divide the positive free excess by
1/(5×10⁸) + 0.36/(3.5×10⁸) m/N for the rebalanced load. This gives
2696.541 N s. Sampling just the two ends and peak gives 2220.681 N s
from interpolated displacement and 4622.642 N s from interpolated
force. Four integration panels bound the former by 2216.98–2264.16 N s,
excluding the instantaneous equilibrium result. Twelve equal steps per
half pulse include the exact engagement and release times, eliminating
both interpolation biases in this decimal model. Smaller integration
panels alone cannot restore a missed event.

合成三角温度脉冲作用 20 s，各热节点温度给定。瞬时自由压入量正部
除以串联柔度得到重平衡冲量 2696.541 N s。只采两端和峰值时，
位移插值得 2220.681 N s，力插值得 4622.642 N s。位移路径四段求积界
不包含重平衡结果。每半脉冲 12 等分时，十进制模型恰好采到接触与
开离时刻，两种插值偏差消失。单独加密求积无法找回遗漏事件。

## Cell-average thermal loading · 单元平均热载

For a P1 solid with temperature-independent stiffness and expansion, pass
cell_mean_K in tetrahedron order as an alternative to nodal delta_K. Use
changes from the stress-free temperature in K. Constant strain gradients
make the thermal load depend only on the volume mean. Returned stress_Pa
then represents **cell averages** (stress_location = cell_average).
Intra-cell temperatures are unavailable for local gauges, section forces,
or traction jumps. Use a resolved field for those requests. For energy_audit
also supply cell_variance_K2 from the same transfer. Each cell adds
V αᵀDα Var(ΔT)/2 to the energy of its mean field. This term cancels in
virtual work. Setting variance to zero assumes a constant rise per cell.

```python
from os_physics import mesh, solve, thermal_overlap
box = dict(size_m=[.02, .01, .01], frame="shoe")
a = mesh.solve([2, 1, 1], **box, axis_fractions={"x": [0., .2, 1.]})
b = mesh.solve([1, 1, 1], **box)
heat = thermal_overlap.solve(a, b, [max(x/.02-.2, 0.) for x,y,z in a["nodes_m"]], 1e6)
case = {k: b[k] for k in ("nodes_m", "tetrahedra", "frame")}
r = solve(dict(case, kind="solid", cell_mean_K=heat["cell_mean_K"],
               cell_variance_K2=heat["cell_variance_K2"], energy_audit=True,
               materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=1e-5)],
               material_ids=[0]*6, fixed=list(range(24))))
print(sum(s[0] for s in r["stress_Pa"])/6)  # -448000 Pa
print(r["elastic_energy"]["solid_J"])  # 7.168e-6 J
```

对刚度和膨胀系数不随温度变化的线性四面体，可按单元顺序提供
cell_mean_K，与节点 delta_K 二选一。输入为相对无应力温度的温差，
单位 K。应变梯度矩阵恒定，热载只取决于体平均温差。此时 stress_Pa
表示**单元平均应力**。局部测点、截面力和面牵引跳跃需要
更多单元内部信息。若请求 energy_audit，须同时提供同一传递的
cell_variance_K2。各单元在均温场能量上增加 V αᵀDα Var(ΔT)/2，
该项在虚功中抵消。方差填零等同假设单元内温升恒定。上例输入分段线性温升，全约束时六个等体积单元的
平均轴向应力为 −448000 Pa。

### Same moments, opposite surface stress · 相同矩与反号表面应力

Consider a free slender rectangular beam away from the ends, thickness
H = 2 mm, u = 2z/H. Let φ be odd and piecewise linear through (0,0),
(½,−5/6), (1,1) on the positive half. For ΔT = 10 ± 5φ K the mean
rise is 10 K and variance is 25·7/27 K². Integrals of φ against 1, u
and u² all vanish. Each tetrahedron of a single default target brick
has a quadratic slice area in u. Consequently even the six cell means
and six variances coincide between signs, as checked by transferring
four thermal layers in test_solid_cell_heat.py.

For a uniaxial plane-section reference, tensile positive, let angle brackets
denote thickness averages. With E = 70 GPa and α = 10⁻⁵/K, use
κ = α⟨zΔT⟩/⟨z²⟩ and σ = E[α⟨ΔT⟩ + κz − αΔT]. Both signs give zero
mean stress and curvature and 22.685185 J/m³ mean strain energy density.
At +z the stresses are −3.5 and +3.5 MPa, respectively, on opposite
sides of a synthetic +2 MPa tensile limit. The equal-variance affine
profile 10 + (5√7/3)u K is stress-free with κ = 0.04409586 m⁻¹.
Neither cell moments nor total energy can certify a particular surface.
This analytical example omits 3D end effects, warping and contact.

取自由矩形细梁远离端部的截面，厚 H = 2 mm，u = 2z/H。奇函数 φ 在
正半轴用折线连接 (0,0)、(½,−5/6)、(1,1)。两温升场 ΔT = 10 ± 5φ K
均值均为 10 K，方差均为 25·7/27 K²。φ 对 1、u、u² 的积分均为零，
单砖默认六个四面体的切片面积均为 u 的二次函数，因此两场逐单元均值、
方差也相同。测试从四个热层回传核对。

按单轴平截面参考，拉为正，尖括号为厚度平均。代入上式两场平均应力与
曲率均为零，平均应变能密度均为 22.685185 J/m³，+z 表面却分别为
−3.5 和 +3.5 MPa，对合成 +2 MPa 拉应力上限判断相反。等方差仿射对照
10 + (5√7/3)u K 无应力，曲率为 0.04409586 m⁻¹。单元矩乃至总能量都
不能认证指定表面应力。此解析例不含三维端部、翘曲或接触。

### Quadratic displacement and first thermal moments / 二次位移与温度一阶矩

For order=2, supply both cell_mean_K and cell_covariance_K from the same
[thermal transfer](mesh.md). Include cell_variance_K2 for energy_audit.
As for the linear element, use constant material properties and interpret
stress_Pa as a volume average. The strain operator B is now affine.
For four local vertices with operators Bᵢ, add V Σ cᵢ Bᵢᵀ D α to the load
from the cell mean. The temperature component orthogonal to affine fields
contributes no nodal work, but its variance contributes to elastic energy.
unresolved_variance_K2 reports Var(ΔT) − 20 Σ cᵢ² including any tiny signed
roundoff remainder. For consistency checks the sum of cᵢ must vanish
relative to their absolute sum, and the projected variance must not exceed
the supplied variance, allowing 512 double-precision epsilons of relative
roundoff. These checks do not bound spatial discretization error.

In the constrained kink example above add order=2 and
cell_covariance_K=heat["cell_covariance_K"]. For the axial virtual field
uₓ=x²/(2L), axial strain x/L, the load work should equal
V E α/(1−2ν) × (0.8³/3 + 0.2 × 0.8²/2). The test checks this using all
vertex and midpoint reactions. Total strain energy remains 7.168 µJ.

二次位移 order=2 时，从同一次传递提供 cell_mean_K 和 cell_covariance_K，
审计能量时另提供 cell_variance_K2。仍要求恒定材料，stress_Pa 为体平均。
应变矩阵 B 现在为仿射，在均温载荷上加 V Σ cᵢ Bᵢᵀ D α，其中 Bᵢ 取自四个
局部顶点。温场中与仿射场正交的部分不产生节点功，但其方差影响弹性能。
unresolved_variance_K2 报告 Var(ΔT) − 20 Σ cᵢ²，保留微小舍入余量的符号。
核对 cᵢ 和相对绝对值之和为零、投影方差不超过给定方差，允许 512 倍双精度
机器精度的相对舍入量，不能据此界定空间离散误差。

上文约束折线例增加 order=2、cell_covariance_K=heat["cell_covariance_K"]。
对轴向虚位移 uₓ=x²/(2L)、轴向应变 x/L，用顶点和中点全部反力核对上式
中的解析热载功。总弹性能仍为 7.168 µJ。

### Stress over a smaller volume / 子体积平均应力

```sh
python -m benchmarks.thermal_regions --emit 1 | os-physics - --fields thermal_regions/inner
python -m benchmarks.thermal_regions
```

With cell moments including variance, request named thermal_regions.
For each region give a zero-based cell index and barycentric, four rows
of four nonnegative coordinates summing to one in local vertex order.
The rows specify a positive-volume tetrahedron inside the cell. Read the
mean temperature change as rise_K ± radius_K and the six mean stresses
as stress_Pa ± radius_Pa in the usual order. All components share a
single temperature deviation multiplied by stress_per_K_Pa in Pa/K.
Do not combine different component extremes independently.

Normalize the cell volume to one. Write f for the volume fraction and
d for the barycentric centroid minus (¼,¼,¼,¼). The normalized region
indicator has squared norm 1/f. Subtract its projection onto constants
(P1 displacement), or all affine functions (P2 displacement). The
remaining squared norm is 1/f − 1 for P1 and 1/f − 1 − 20 d·d for P2.
Multiply its square root by the unresolved temperature standard deviation
to bound the regional mean error by Cauchy–Schwarz. For P2 the centre
includes 20 c·d and uses strain at the region centroid. Negative roundoff
remainders are clipped to zero in radii only. The bounds assume exact
moments and a fixed discrete displacement. They omit rounding, mesh
error and any temperature constraints beyond the moments. They give
no point or surface bound.

The synthetic clamped brick compares 10 ± φ K. At seven equally spaced
x positions, φ takes values (0,1,−4,6,−4,1,0) with linear interpolation.
This fourth difference of translated hats integrates to zero against
every cubic. Each target tetrahedron's slice integral of any affine
function is at most cubic, so both fields give identical P2 loads,
cell variances, reactions and energy (4.396 mJ). Region inner in cell
0 spans x/L from 1/2 to 7/12. Its vertex mean of φ is 4.75 K, exact
on that affine segment. With zero strain the xx stresses average
−20.65 and −7.35 MPa, on different sides of a synthetic 15 MPa
compression limit. The moments alone give −14 ± 18.247 MPa.

给出含方差的单元矩后可在 thermal_regions 中按名称指定子四面体。
cell 从零开始，barycentric 的四行分别为四顶点按单元局部顺序的
非负重心坐标，每行和为一，体积须正。平均温升为 rise_K ± radius_K，
六个平均应力分量为 stress_Pa ± radius_Pa。各分量共用同一个温度
偏差乘以 stress_per_K_Pa（Pa/K），不可独立拼接极值。

按单元体积归一化，f 为体积分数，d 为子域形心重心坐标各减 ¼。
子域指示函数除以 f 后平方范数为 1/f。去掉常量投影（一次位移）
或仿射投影（二次位移），余下平方范数分别为 1/f − 1 和
1/f − 1 − 20 d·d。开方乘以未解析温升标准差，由柯西不等式给出
均温误差界。二次位移下中心温升增加 20 c·d，应变取子域形心值。
仅计算半径时将负舍入余量截为零。假定单元矩精确、离散位移固定，
未计舍入、网格误差及矩以外的温度约束，不能用于点值或面值。

合成全约束砖块温升为 10 ± φ K。沿 x 七个等距点取
(0,1,−4,6,−4,1,0) 并线性插值。这是平移帽函数的四阶差分，与任意
三次多项式积分为零。目标四面体仿射函数的切片积分至多三次，故两场
的二次单元热载、单元方差、反力和能量（4.396 mJ）均相同。单元 0 的
inner 子域横跨 x/L 从 1/2 到 7/12，处于同一仿射段，φ 均值为
4.75 K。零应变下 xx 平均应力为 −20.65 和 −7.35 MPa，分处假设的
15 MPa 压缩门限两侧。仅凭单元矩得 −14 ± 18.247 MPa。

### Common temperature uncertainty across volumes / 多体积共用温度误差

```sh
os-physics examples/thermal_regions.json --fields thermal_region_weights/difference
```

Use thermal_region_weights to name linear combinations of the requested
regional means. Give signed dimensionless weights keyed by region name.
The same weights apply to temperature change and each stress component.
In the synthetic clamped tetrahedron, two volumes each occupy (3/4)³ of
the cell and overlap by (1/2)³. Independent temperature intervals give
a difference of 0 ± 2.632 K. A single field gives 0 ± 1.829 K, resolving
a 2 K illustrative limit. Normal stress differences lie within ±2.561 MPa.

For regions i and j in one cell, let hᵢⱼ be the fraction of cell volume
in their intersection. Form the inner product of the residual normalized
indicators as

    Gᵢⱼ = hᵢⱼ/(fᵢ fⱼ) − 1 − 20 dᵢ·dⱼ.

Omit the last term for P1 displacement. Use the square root of wᵀGw
in place of the single-region norm above. Opposite weights on the
same region cancel exactly in this norm. Compute intersections and the
quadratic form with rational arithmetic on binary coordinates normalized
by their row sums and on the given weights. Material calculations,
thermal moments, centres and final radii remain floating point. Cost
grows quadratically with the number of regions per cell. Across cells
add radii, allowing independent residuals. Report componentwise bounds,
without assuming their extrema occur together.

thermal_region_weights 按名称指定若干区域均值线性组合，每组按区域名
给出无量纲带符号权重。温升和应力各分量使用同一组权重。合成全约束
四面体中，两区域各占 (3/4)³，重合部分占 (1/2)³。独立区间给温差
0 ± 2.632 K，共用温场则为 0 ± 1.829 K，可判定满足示例 2 K 门限。
正应力差在 ±2.561 MPa 内。

同一单元中用交集占比 hᵢⱼ 按上式计算去投影后的指示函数内积。一次
位移省略末项。将上文单区域范数换成 wᵀGw 的平方根。同域反号等权
在范数中精确抵消。对按行和归一的二进制坐标及权重，交集与二次型
采用有理数运算。材料、温度矩、中心和最终半径仍为浮点计算。计算量
随每单元区域数平方增长。跨单元允许余量独立变化，半径相加。应力
各分量分别给界，未假定其极值同时出现。

### Where does the normal impulse act? / 法向冲量作用在哪里？

```sh
python -c 'import json; from benchmarks.stop_crossing import model; c=model(); c["thermal"]["snapshot_indices"]=[0,1,2]; c["pressure_checks"]={"right":{"depth":1,"time_panels":4,"impulse_center":True}}; print(json.dumps(c))' | os-physics - --fields anchors/right/pressure_check/history
```

For a named stop with `time_panels`, add `impulse_center: true` to request
Cartesian bounds in the original frame for the center of normal impulse.
Integrate pressure times each nonnegative barycentric coordinate using
the same temporal convexity bounds as for force. Sum by vertex. For each
coordinate and fixed total impulse, allocate the remaining allowable
weight to vertices in ascending or descending order. Check both total
limits and each change of marginal vertex. A zero lower impulse leaves
the center null. Missing snapshots leave the total and center null.

For pressure changing linearly from 1 to x on a unit right triangle,
the x coordinate of the impulse center is 3/8. Averaging the endpoint
centers gives 5/12. The synthetic bar above has uniform pressure and
the bounds enclose [20, 5, 5] mm. The estimate covers the same linearly
interpolated displacement path as the impulse. It excludes unsaved
dynamics, displaced geometry and force directions changing in time.

有 time_panels 时可在同一限位下指定 impulse_center 为真，求原坐标系下
法向冲量作用中心的逐坐标范围。用与合力相同的时间凸性界积分压力乘各个
非负重心坐标，按顶点累加。固定总冲量时，按坐标升序或降序分配剩余可用
权重，检查总量上下限和分配切换处。冲量下界为零时中心为空。缺失快照时
总冲量与总中心均为空。

单位直角三角形上压力从 1 线性变至 x，冲量中心的 x 坐标为 3/8，
直接平均两端中心则为 5/12。上述合成杆压力均匀，区间覆盖 [20, 5, 5] mm。
沿用冲量求解的位移线性插值路径，未计未保存的动态变化、变形几何及力方向变化。

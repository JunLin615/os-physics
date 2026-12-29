# A skew spreader with a known slope / 斜棱柱的解析斜率

```sh
python benchmarks/skew_conduction.py
python benchmarks/skew_conduction.py --emit 2 | os-physics - --fields balance_W,structure/displacement_m/18,structure/displacement_m/20
```

The synthetic block maps the unit cube to (x,y,z) = L(X,Y+Z/2,Z)
with L = 10 mm. Let F be this shear without L. Conductivity in W/(m K)
is (1+0.02d) F diag(2,3,4) Fᵀ for rise d = T−300 K. Choose the potential
U = d+0.01d² = Z(20+30X) K. Fourier flux is
−(60Z, 2(20+30X), 4(20+30X))/L W/m². Its divergence vanishes.
The inclined faces are insulated. The top supplies 1.4 W, the two x faces
supply +0.3 and −0.3 W respectively at X = 1 and 0. The base stays at 300 K.

Only z expands, with tangent coefficient α(1+0.02d), α = 10⁻⁵/K.
Integration gives free strain εzz = αU. The exact displacement

    u/(αL) = (−30 Z³/6, 0, (20+30X) Z²/2)

vanishes at the fixed base. Its shear strain cancels, so all stresses
and tractions vanish. Compare the z difference between X = 1 and 0
on the top Y = 0 edge divided by L. The exact slope is +150 ppm.

## Signed errors / 有符号误差

| subdivisions per edge | displacement order | slope ppm | conduction ppm | interpolation ppm | solid ppm |
| --- | --- | --- | --- | --- | --- |
| 1 | 1 | −43.395 | −19.620 | −3.191 | −170.584 |
| 1 | 2 | 92.232 | −49.830 | −13.590 | +5.652 |
| 2 | 2 | 131.322 | −15.725 | −4.139 | +1.186 |
| 4 | 2 | 144.855 | −4.186 | −1.134 | +0.176 |
| 6 | 2 | 147.639 | −1.896 | −0.517 | +0.052 |

Subtract successively the solution with analytic vertex temperatures,
the solution with exact eigenstrain load, and the continuum displacement.
The middle control uses the same stiffness with an independent five-point
degree-three rule for U times shape gradients. The continuum solution
is independent of both implementations. Max stress is the largest absolute
centroid component. The first-order peak grows from 2.05 to 6.03 MPa
at the first refinement despite improved slope. These errors apply to
this manufactured load and geometry only. No experimental data are used.

合成斜棱柱将单位立方体映射到 L(X,Y+Z/2,Z)，L = 10 mm。温升 d 使
导热矩阵与 z 向瞬时膨胀系数均乘 (1+0.02d)。由上式势函数 U 得无散度
热流，斜面绝热，顶面输入 1.4 W，左右面分别抽出和输入 0.3 W，底面
恒温 300 K 并固支。仅 z 向膨胀，应变 αU，上式位移剪应变抵消，解析
应力为零。取 Y=0 的顶边，两端 z 位移按 X 增大方向相减后除以 L。

依次用解析节点温度替代数值温度，再直接对连续体热应变与形函数梯度的
乘积作五点三次精确积分（仍用同一刚度），最后对照独立解析位移。相邻结果
相减得表中导热、温度插值、弹性离散三项。最粗一阶解虽功率平衡却反号。
一阶单元形心最大绝对应力分量首次加密从 2.05 增至 6.03 MPa，即使斜率
改善也须另核应力。仅为特定几何与非均匀载荷的合成误差，未实测。

## Rail reactions / 侧轨反力

```sh
python benchmarks/skew_conduction.py --restrained
python benchmarks/skew_conduction.py --restrained --emit 2 | os-physics - --fields structure/stress_Pa/0,structure/residual_N
```

Keep the same temperature and displacement target. Restrain global y on
the two inclined Y faces, and only x,z on the base. Use at least two
subdivisions so no quadratic edge spans both rails. Replace the expansion
vector by (−νβ, β, α−νβ)(1+0.02d), β = 2×10⁻⁵/K. The elastic strain
is (ν,−1,ν)βU. Hence only σyy = −EβU is nonzero, with zero divergence.
Integrate over the x,z projection of Y = 1 to obtain −2450 N along y,
acting through (x,z) = (4L/7, 2L/3). Count vertex and edge reactions
for quadratic displacement. At n = 2 the first-order force is closer
(−2442.51 vs −2466.09 N) despite worse maximum centroid stress component
error (6.11 vs 1.88 MPa). Quadratic n = 6 gives −2452.64 N and 0.414 MPa.
Here supports prescribe a global component, with no unilateral contact.

保留原温度和位移解析场。两斜面固定全局 y，底面仅固定 x,z。至少二等分，
避免二次元一条边横跨双轨。按上式同时改变三轴膨胀，只有 σyy = −EβU
非零且无散度。在 Y=1 面向 x,z 投影积分，y 向反力 −2450 N，作用线过
(4L/7, 2L/3)。二次元须计入边中点反力。n=2 时一阶总力更准，但形心最大
应力分量误差较大（6.11 对 1.88 MPa）。二阶 n=6 时 −2452.64 N、
0.414 MPa。此约束指定全局分量，未含单侧接触。

## Locate heat flux mismatches / 定位内面热流差异

```sh
python benchmarks/skew_conduction.py --emit 2 --jumps 1 | os-physics - --fields flux_jumps
```

Set positive integer flux_jump_count in assembly or parts.thermal
(default 0 disables) to rank interior faces in the final state and any
requested snapshots. The normal points from the first listed cell toward
the second. vertex_jump_W_m2 gives (q₁−q₂)·n evaluated at each shared
vertex using the common temperature and each adjacent material law and
gradient. jump_W integrates this signed field. rms_W_m2 uses its exact
mean square on each triangle, weighted by area across the whole mesh.
The aggregate covers all shared faces regardless of the requested count.
With no shared face the RMS is null. Only identical vertex triples count.
Gaps, nonmatching contact, boundary residuals and volume sources are outside
this diagnostic. Internal thermostats or embedded sources may cause genuine
jumps. Use it to plan local refinement alongside independent error checks.

For n=2 the global balance is within 2e−14 W, but cells 8 and 9 show
5705.58 W/m² RMS mismatch across their diagonal face. The 72 interior faces
have 2324.26 W/m² RMS overall.

在 assembly 或 parts.thermal 中设正整数 flux_jump_count，按均方根列出末态
与指定快照中差异最大的若干内面，默认 0 关闭。法向从首单元指向次单元，
按面顶点共同温度与两侧材料、温度梯度计算法向热流差（首减次）。
jump_W 为带符号积分，rms_W_m2 按三角形精确积分，整体汇总按全部内面
面积加权，无内面时为 null。仅计共享三顶点的面，未核对间隙、错位接触、
外边界残差或体热源。内部控温或内置热源也可造成真实跳跃。
n=2 时全局平衡差不足 2e−14 W，单元 8 与 9 的界面均方根却为
5705.58 W/m²，全部 72 个内面为 2324.26 W/m²。可辅助局部加密，仍需独立误差核查。

## Nonlinear cooling / 非线性冷却

```sh
python benchmarks/skew_cooling.py
python benchmarks/skew_cooling.py --emit 2 8 | os-physics - --fields temperature_K/26,intervals/7,flux_jumps/rms_W_m2
```

On the same skew geometry, set capacity to C(1+0.02d) with
C = 2×10⁶ J/(m³ K), so the enthalpy rise is CU. Set X=0 and Z=0
faces to 300 K, insulate the others and remove all heaters. The
shear transformation reduces the equation in U to diagonal diffusion.
Initialize U = 60 sin(πX/2) sin(πZ/2) K. This mode decays by exp(−r),
where r = (2+4)(π/(2L))² t/C. Initial excess energy integrates to
240CL³/π². At 12 s the corner X=Y=Z=1 is 320.48556 K and the
thermostats have extracted 28.62757 J.

Use (1+r/m)⁻ᵐ for the time-only implicit Euler solution in m steps.
Subtract the continuum result for time error. Subtract this time-only
solution from the computed fields for spatial error, including initial
energy quadrature and lumping. At m=32, n=6, time and spatial terms
are +0.213 and +0.968 K at the corner and −0.244 and −0.442 J for
extraction despite step imbalance below 10⁻¹² J. The analytic reduction
requires the two proportional laws and this boundary condition.

斜棱柱体积热容取 C(1+0.02d)，焓升 CU。X=0 和 Z=0 两面固定 300 K，
其余绝热，无加热。初始势函数取上式双正弦模态。在原单位立方坐标中
扩散矩阵对角化，12 s 后角点温度 320.48556 K，累计抽热 28.62757 J。
将解析衰减因子换成 m 步隐式欧拉因子，与连续解相减得时间误差。
数值解减该半离散参照得空间项，含初始能量求积和热容集总。
m=32、n=6 时，角温两项为 +0.213 和 +0.968 K，抽热误差 −0.244 和
−0.442 J，逐步能量不平衡仍小于 10⁻¹² J。解析变换依赖两种材料定律
的相同比例因子和上述特定边界。

### Misaligned crystal axes / 三组错开材料轴

```sh
python benchmarks/crystal_rail.py
python benchmarks/crystal_rail.py --emit 2 | os-physics - --fields structure/traction_jumps,flux_jumps
```

Keep the same nonuniform heat flux, nonlinear potential U, tilted rails and
exact continuum displacement. Set the target stress per U to −1.4 MPa/K
along y. Resolve that uniaxial stress into the rotated orthotropic axes,
apply reciprocal uniaxial compliances and three shear compliances, then
subtract this elastic strain from the prescribed total strain per U.
Diagonalize the remainder for expansion axes. Multiply those principal
values by 0.02/K to get the slopes. This synthetic construction separates
conduction, elasticity and expansion directions. It does not identify a real
material. Check the linear-potential quadratic patch in test_skew_conduction.

At n=6 the linear elements give −2451.59 N versus −2452.61 N for quadratic
elements (exact −2450 N). The closer resultant coexists with a poorer slope
127.54 versus 147.58 ppm (exact 150), and larger traction jumps 2.117 versus
0.049 MPa. Compare both quantities before relying on a support ranking.

保持原非均匀热流、变温势函数 U、斜轨与解析位移。每单位 U 指定 y 向
−1.4 MPa/K，应力旋入正交材料轴，用互易柔度和三个剪切模量独立求弹性
应变，从总应变中扣除后对角化得到膨胀主轴，切线斜率取主值乘 0.02/K。
这是导热、弹性和膨胀方向错开的构造解，未辨识真实材料。
n=6 一、二阶反力分别 −2451.59、−2452.61 N（解析 −2450），一阶更接近；
但倾角为 127.54、147.58 ppm（解析 150），内面牵引差为 2.117、0.049 MPa。
仅看总反力会误判局部精度。

## Directed section powers / 截面双向功率

```sh
os-physics examples/directional.json --fields fields/heat_sections
```

In assembly or parts.thermal give heat_sections as named infinite planes
in the undeformed structure frame. Each needs origin_m, nonzero normal
(normalized internally) and side. A cut through a cell integrates its
flux independently of side. On a coincident face select the material
on the positive half-space with "plus" or the negative one with "minus".
The normal still sets positive flux. Optional tolerance_m (default zero)
treats vertices within this distance as coplanar and projects their area.
Use only for coordinate roundoff. An empty section raises a diagnostic.

Inspect the area across all intersected bodies. No gap is filled and
overlapping volumes would count twice. Each polygon integrates the affine
flux of its cell using the actual section temperatures. forward_W and
reverse_W are nonnegative integrals split at zero, net_W is their signed
difference. The directional example at x=4 mm carries 0.1 W each way
across 200 mm². At z=10 mm the downward flow is 0.4 W. Snapshots include
the same outputs. Flux comes from the temperature gradient and can jump
across cells. Compare both traces and refine before using a cut as a
power budget. These integrals omit contact links and radiative exchange.

assembly 或 parts.thermal 的 heat_sections 按名称给未变形结构坐标系中的
无限平面。origin_m 为平面上一点，非零 normal 自动归一化并规定正向。
切过单元内部时不区分 side；与面重合时必须指定取法向正侧 plus 或负侧
minus 的材料热流。tolerance_m 默认零，仅用于将舍入误差内的顶点视为共面，
按投影面积积分。空截面会报错。面积汇总所有切到的实体，空隙不补，重叠
实体会重复计数。按单元截面实际温度重建仿射热流并在零点分开积分，
forward_W 和 reverse_W 均为非负值，净值为前者减后者。例中 x=4 mm 截面
200 mm²，两向各 0.1 W；z=10 mm 向下 0.4 W。快照同样可查。温度梯度
导出的热流可能跨单元跳跃，请比较两侧并加密核查。未含接触热路和辐射。

### Compare the nodal balance / 对照节点平衡

```sh
python -c 'import json; m=json.load(open("examples/assembly-pulse.json")); m.update(snapshot_indices=[1],heat_sections={"cut":{"origin_m":[0.0005,0,0],"normal":[1,0,0],"side":"plus"}}); print(json.dumps(m))' | os-physics - --fields snapshots/0/heat_sections/cut
```

nodal_cut_W sums bulk conduction matrix rows times temperature over
nodes on the negative side. Include on-plane nodes for side plus,
exclude for minus. This is the conductive export in the discrete nodal
balance. Compare to net_W via section_minus_nodal_W. The two sample
different regions. Nodes represent weighted volumes that may straddle
the plane, and the cut does not apportion distributed loads by geometric
volume. In the one-tetrahedron pulse, +x node 1 receives 0.75 W and
stores 0.375 W during the first step. Hence nodal_cut_W at x=0.5 mm
is −0.375 W, while the area integral is −0.28125 W. A difference can
arise even for an exact linear temperature under nodal forcing.

nodal_cut_W 为负侧节点在离散能量平衡中经实体导热输出的功率，即实体
导热矩阵乘温度后对负侧节点求和。side 为 plus 时计入面上节点，minus
时排除。section_minus_nodal_W 是几何通量积分减此值。节点权重可能跨面，
分布载荷也未按截面几何分割。单四面体脉冲首步，正侧节点 1 接收 0.75 W、
储热率 0.375 W，节点导热为 −0.375 W，几何积分为 −0.28125 W。
即使线性温度表达精确，节点加载下两者也可能有差异。

## Opposite thermal slopes · 反向变化的热容与导热率

```sh
python benchmarks/enthalpy_wave.py
python benchmarks/enthalpy_wave.py --emit 2 8 | os-physics - --fields heat_sections/plus/net_W,intervals/7
```

A synthetic travelling profile in the same sheared prism gives a continuous
reference without assuming proportional laws. Write u = T − 300 K and use SI
numbers below. Scale the reference conductivity tensor by 1 + 0.02u, while
the volumetric capacity is C(1 − 0.005u), C = 2×10⁶ J/(m³ K). Set
h(u) = u − 0.0025u², V = 4/(CL) and s = (z + Vt)/L with L = 0.01 m.
Invert by quadrature and bisection-assisted root finding

    s = ∫₀ᵘ (1 + 0.02w)/(20 + h(w)) dw .

Use this profile initially and at both z faces throughout 10 s. The other
faces are insulated by the tensor orientation. Vertical power is
−L²VC(20 + h(u)), whose negative spatial derivative per area equals
the time derivative of Ch(u). Integrate Ch over the volume for stored
energy and 10⁻⁵(u + 0.01u²) over z for unconstrained vertical lift
with the base fixed. In the continuum this displacement produces zero
stress. The profile travels toward −z. No mechanical heat feedback.

The exact final centre is 316.619778 K and midplane power −1.437169 W.
Stored energy increases by 9.572410 J and the top rises 2.040735 µm.
Errors are computed minus reference, except maximum absolute vertex lift
error on top. Signed traces use the same +z orientation.

| Cells per axis / 每向格数 | Steps / 步数 | Centre / 中心 mK | Minus, plus / 负正侧 mW | Stored / 储热 mJ | Lift / 升高 nm |
|---|---|---|---|---|---|
|2|8|−11.063|+114.63, −92.26|−87.27|22.58|
|4|8|+0.230|+54.71, −47.57|−18.68|6.42|
|4|32|−3.095|+54.78, −47.83|−22.59|6.17|
|6|32|−0.779|+35.70, −32.41|−9.34|2.90|

The unusually close 4-cell centre value at 8 steps deteriorates with
smaller time steps. All step imbalances stay below 10⁻¹² J. Neither
small imbalance nor a single sensor validates section flux. These
are discretization comparisons without measured validation or error bounds.

同一斜棱柱取温升 u，导热张量随温升乘 1 + 0.02u，体热容却乘
1 − 0.005u。按上式独立积分求逆得到沿 −z 行进的温度场，据此施加
初温和两端控温，侧壁由张量方向保证绝热。竖向功率沿 z 的负导数
除以面积等于焓密度 Ch 的时间导数。体积分得储热增量，沿 z 积分
自由热应变得固定底面下的无应力升高，无机械反馈。10 s 后中心
316.619778 K，中面功率 −1.437169 W，增储 9.572410 J，顶面升高
2.040735 µm。表内顶面为最大顶点绝对误差，其余为计算减参照，
两侧同取 +z。四格八步的中心温度误差很小，缩短步长后反而变大。
各步能量不平衡均小于 10⁻¹² J，不能据此或单点读数判定截面通量
精度。仅合成离散误差对照，无实测和误差上界。

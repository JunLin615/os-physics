# Optical sampling × physical mesh · 光学采样与物理网格交叉复算

With Physics installed, run from this checkout. Supply a read-only
[Photonics checkout](https://github.com/JunLin615/os-photonics/tree/927c434ccde92c9e6d19a51ff88529258ddf7140)
and Node. The study embeds the synthetic request from
[Photonics #49](https://github.com/JunLin615/os-photonics/pull/49).

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics
python benchmarks/spatial_budget.py
python benchmarks/spatial_budget.py --emit 8 2 | os-physics - --fields projection/mapped_W,balance_W,pose/rotation
```

The 500 nm pupil has four input cells. Changing subdivisions s from 1 to
8 changes heat quadrature from 4 to 256 points without changing the
incident spectrum. Integrate over one period. Collapse absorption to
z=0 in right-handed bench metres with illumination along +z. The plate
extends from the origin to (1.6, 0.4, 0.2) µm. Fix x=0 at 300 K and zero
motion. Other boundaries are insulated apart from the source and free
of traction. Assume k=150 W/(m K), E=130 GPa, ν=0.27 and α=2.6 ppm/K,
stress-free at 300 K. Use 4n × 2n × n bricks split into linear tetrahedra.
At the same 5 × 3 entrance locations fit a rigid pose with equal weights.
Signed tilt is atan2(Rxz,Rzz) of the rotated +z axis, positive toward +x.
Peak is the nodal maximum over each mesh.

| s | n | Tetrahedra | Peak K | Tilt µrad | Largest nodal load µW |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 48 | 369.2422 | 28.4966 | 542.196 |
| 8 | 1 | 48 | 368.9965 | 28.2763 | 303.955 |
| 1 | 2 | 384 | 370.5529 | 21.5379 | 576.132 |
| 8 | 2 | 384 | 369.0389 | 22.0906 | 82.972 |

All four map 1.402383858 mW with full coverage and zero missed watts.
Centroid (0.5851464744, 0.2, 0) µm. Maximum projection distance below
2.2e−22 m, covered centroid shift below 1.1e−21 m, absolute mapping error
below 2.2e−19 W, absolute thermal imbalance below 1.1e−16 W. Independent
zero absorption controls give 300 K within 2e−12 K and tilt below 3e−18 rad.

| Fine minus coarse | Peak K | Tilt µrad |
|---|---:|---:|
| Optical at n=1 | −0.2457 | −0.2204 |
| Optical at n=2 | −1.5140 | +0.5527 |
| Physical at s=1 | +1.3107 | −6.9587 |
| Physical at s=8 | +0.0424 | −6.1857 |
| Interaction (second row minus first) | −1.2683 | +0.7730 |
| Both together | −0.2033 | −6.4060 |

Optical refinement reverses its effect on tilt across meshes. The tilt
itself stays positive. The small diagonal peak change hides cancellation.
Two levels measure sensitivity only. Neither a convergence bound nor
independent uncertainty components follow from this table. Nodal peaks
can depend on point loading and proximity to the clamp. Check footprint
integration and further mesh levels before design use. The synthetic plate
omits film stiffness, thickness-resolved heating, thermal optical feedback
and size-dependent material behavior. No experimental calibration.

光学细分仅改变热源积分点，入射频谱不变。板从原点沿正方向延伸，尺寸
1.6 × 0.4 × 0.2 µm，光束沿 +z，吸收压到 z=0。x=0 面固定且恒温 300 K。
两网格在同一组 15 个入口面位置等权拟合刚体，转动后 +z 朝 +x 为正。
四组均完全覆盖，映射 1.402383858 mW。零吸收控制返回 300 K 和近零倾角。
物理网格加密后，光学细分对倾角的影响由 −0.2204 变为 +0.5527 µrad，
倾角本身仍为正。两因素同时加密只改变峰温 −0.2033 K，单因素变化却可达
1.5140 K。两档只反映敏感性，尚无收敛上界。应继续核对有限光斑积分、夹持
边界和加密序列。材料及几何为合成设定，未含膜刚度、深度分布、光热反馈
或尺寸效应，无实测。

## Finite footprint and element order · 有限面积与单元阶次

Run `python benchmarks/footprints.py` in the same environment. Keep every
subcell wattage but distribute it uniformly over its 400/s nm square
by [area integration](transfer.md). At s=1, n=2 the peak drops from
370.5529 to 368.8433 K. At s=8 the two reconstructions differ by 0.0216 K
on n=2. Sweep s=1,4,8 and n=1,2,4. The following rows use s=8 and
identical linear thermal fields for each pair of mechanical orders.

| n | Peak K | Linear tilt µrad | Quadratic tilt µrad |
|---:|---:|---:|---:|
| 1 | 368.9881 | +28.2770 | −1.7610 |
| 2 | 369.0173 | +22.0910 | −5.9478 |
| 4 | 369.0215 | +7.9147 | −7.6471 |

**Tilt sign remains unresolved.** Small changes in peak temperature coexist
with strong sensitivity to the displacement basis. The 15 sample points,
clamp and orientation are unchanged. Check alternative subdivisions and
through-thickness resolution before accepting either sign.

同一环境运行上方脚本，按每格 400/s nm 正方形均匀分配瓦数。s=1、n=2
时峰温由 370.5529 降至 368.8433 K。s=8 时，使用同一线性温度场、夹持和
15 个观测点，仅改变位移插值阶次即得到相反倾角符号。峰温变化小仍无法确定
倾角方向。应另查四面体剖分方向、厚度分辨率与独立参考解。

## Connectivity control · 剖分方向对照

Run `python benchmarks/tet_bias.py` with the same checkouts. Reflect only
the tetrahedron connectivity in z, preserving positive orientation. Keep
the s=8 finite footprints and physical boundaries fixed. Re-solving heat
changes individual nodal temperatures by up to 0.3061 K at n=2 and
0.1097 K at n=4. For a **mechanics-only** comparison apply the original
temperature vector to both displacement meshes, with identical node IDs.

| n | Order | Original tilt µrad | Reflected tilt µrad | Symmetric control magnitude µrad |
|---:|---:|---:|---:|---:|
| 2 | 1 | +22.091 | −17.679 | 19.877 |
| 2 | 2 | −5.948 | −7.817 | 0.934 |
| 4 | 1 | +7.915 | −14.704 | 11.305 |
| 4 | 2 | −7.647 | −8.136 | 0.245 |

For the independent control, average the imposed temperatures across
z-reflected node pairs and sample the middle plane. Reflection symmetry
of the material, geometry, clamp and imposed temperature requires zero
out-of-plane motion there in the continuum. The two discrete tilts have
opposite signs. Large linear-element bias can exceed the signal. Quadratic
elements reduce that bias here, but sign agreement on this one pair
does not bound total error. Avoid interpreting their mean as a reference.

保持原温度向量不变，仅反射 z 向四面体连接关系，一阶位移解的入口面倾角即
翻转。另将镜像节点温度取平均并观测中面，连续体按对称性应为零。离散解却
大小相同、符号相反。n=4 时一阶误差为 11.305 µrad，二阶降至 0.245 µrad。
该对照只隔离力学剖分偏差，不能给热源、导热与边界条件的总误差背书。

## Symmetric connectivity · 镜像剖分复核

Run `python benchmarks/mirrored.py` to apply [mirror_axes](mesh.md) "z"
with the same s=8 footprints. The midplane symmetry control now gives
absolute tilt below 4e−16 rad on both grids and orders in this run.
For the actual one-sided illumination, n=2 gives 369.0002 K and +2.751
or −6.310 µrad for linear or quadratic mechanics. At n=4 these become
369.0167 K and −3.171 or −7.743 µrad. Removing the artificial asymmetry
in the control still leaves substantial discretization error. Even the
linear sign changes with refinement. Keep the signed result unresolved.

使用 z 向镜像剖分，温度对称控制下两网格两阶次的中面倾角绝对值均小于
4e−16 rad。实际单侧受热时，n=2 的一、二阶倾角分别为 +2.751 和
−6.310 µrad，n=4 则为 −3.171 和 −7.743 µrad。控制误差显著下降，
单侧照明的一阶解随加密仍变号，倾角方向继续标为未确定。

## Independent hexahedra · 独立六面体对照

For a separate study environment install `python -m pip install scikit-fem==13.0.0`
in addition to Physics. Use the same Photonics checkout and settings above.
Run `python benchmarks/hex_reference.py` and
`python -m unittest discover -s tests -p test_hex_reference.py`.
This optional check uses scikit-fem for both the trilinear thermal
and triquadratic elasticity problems, with separate assembly, integration
and pose calculation. It reuses only the s=8 optical field from the
previous benchmark. Coordinates here use µm and k=150e−6 W/(µm K).
Common elastic modulus cancels for purely thermal loading. Every optical
cell lies inside one element face. Its center integrates bilinear basis
weights exactly under the assumed constant subcell flux.

A separate analytical check tests thermal equilibrium with the coordinate
x, which vanishes at the fixed-temperature end. Integrating the x gradient
gives the exact mean temperature rise at the opposite end as
Σ(Pᵢ xᵢ)/(k A), with A the cross section. The script checks this identity
as well as total watts. A uniform source reduces it to PL/(2 k A).

| Hex grid | Peak K | Signed tilt µrad |
|---|---:|---:|
| 4 × 2 × 2 | 368.9495 | −7.115 |
| 8 × 4 × 2 | 368.9798 | −8.043 |
| 8 × 4 × 4 | 369.0156 | −7.965 |
| 16 × 4 × 4 | 369.0081 | −8.249 |
| 16 × 8 × 4 | 369.0081 | −8.246 |

At fixed 8 × 4 in-plane resolution, doubling thickness subdivisions
changes tilt by +0.078 µrad. Next doubling x changes it by −0.284 µrad,
then doubling y by +0.004 µrad. On 16 × 4 × 4 only, adding a rigid
mechanical strip over the first 0.1 µm of the back surface without
changing thermal constraints gives −3.808 µrad. This fixture sensitivity
exceeds these individual refinement changes. The independent solution
supports a negative sign for the stated ideal clamp and agrees with the
mirrored quadratic tetrahedra to about 0.50 µrad at 16 × 8 × 4.
This spread is no error bound. Keep low-order sign predictions flagged.
All fields are synthetic and the optical and continuum assumptions remain
shared across discretizations.

可选安装 scikit-fem 13.0.0，用独立三线性导热、三二次弹性和位姿计算复核。
各光格与单元边界对齐，均匀格内热流按中心积分。另以 x 作试函数，核对远端
平均温升等于功率一阶矩除以导热率与截面积之积。固定平面网格加密厚度后，
倾角变化 +0.078 µrad，随后 x、y 依次加密，变化 −0.284、+0.004 µrad。
16 × 4 × 4 网格背面另固支 0.1 µm 宽条带，热边界不变，倾角由 −8.249
变为 −3.808 µrad。独立解支持理想夹持下负倾角，与相同分块数的镜像二阶
四面体差约 0.50 µrad。此差值不能充当误差上界，低阶预测仍有符号风险。
两种离散共用光学与连续体假设，均无实测。

## Backing stiffness and width · 背面支承刚度与宽度

Run `python benchmarks/elastic_strip.py` with the independent environment
above. Keep the thermostat and rigid root at x=0, the 16 × 4 × 4 Q1
temperature field and the 15 pose samples. Add a bonded, bilateral strip at
z=0.2 µm across all y from x=0 to w. Its traction in Pa is −k u in all
three directions for displacement u in metres. The code divides stresses
by E=130 GPa and converts µm to m. The synthetic k values correspond
to E/k lengths of 1, 0.1 and 0.01 µm. Null k fixes the entire strip.
Only the mechanical elements at x<0.4 µm are subdivided along x.
Nested Q1 interpolation preserves temperature within each child. Each
256-cell optical map covers the full pupil with zero missed cells,
1.402383858 mW input and thermal imbalance below 2e−17 W.

The consistent Q2 surface operator integrates a constant translation
and the squared norm of (x²,x²,x²) to check area and fourth moment.
At fixed thermal load f, increasing k reduces fᵀu (`load_work_J`).
That quantity excludes thermal self-energy. Tilt need not be monotone.
`solve_s` times the condensed sparse solve only. Assembly, thermal
solution and probes are excluded. Mesh sizes below refer to mechanics.

| w µm | k = 1.3e17 N/m³ | 1.3e18 | 1.3e19 | rigid / 固支 |
|---:|---:|---:|---:|---:|
| 0.1 | −7.383 | −4.740 | −3.699 | −3.958 |
| 0.2 | −5.446 | −6.380 | −10.328 | −12.408 |
| 0.3 | −6.869 | −17.895 | −25.054 | −28.024 |

Signed tilt in µrad at 25 nm root spacing, versus −8.249 without backing.
Among the three widths, minimum absolute tilt switches from 0.2 to 0.1 µm
between the first two stiffnesses on **all three grids**. For rigid
w=0.3 µm the 100, 50 and 25 nm results are −27.818, −27.872 and −28.024.
The final change grows. No error bound follows. For finite k, free DOFs
grow from 7,776 through 9,720 to 13,608, with 1.21, 1.53 and 2.15 million
stored entries. A single run took 0.48–2.22 s per finite-k solve on this host.
Measure effective support compliance and contact extent before choosing
width. This study excludes thermal leakage through the strip, detachment,
slip and relaxation. The rigid root remains a shared assumption.

保持 x=0 固支和恒温，背面全宽条带覆盖 x=0 至 w，牵引为 −k u，三向等刚度，
允许受拉。仅细分 x<0.4 µm 的力学网格，嵌套插值保持原温度场。256 格全部覆盖，
热平衡误差小于 2e−17 W。用平移与二次位移验证面积与四阶矩。表为根部间距
25 nm 下的有符号倾角（µrad），无条带为 −8.249。刚度从第一列增至第二列时，
三种网格下绝对倾角最小的宽度均由 0.2 变为 0.1 µm。0.3 µm 固支带随间距由
100、50 降至 25 nm 得 −27.818、−27.872、−28.024，末次变化反而增大。
有限刚度时自由度由 7776 增至 13608，存储项由 121 万增至 215 万。
计时只含凝聚后稀疏求解。选型前需独立测量柔度与夹持范围。未含条带漏热、
脱开、滑移和松弛，未验证根部固支，不能据此限定实物误差。

## Tetrahedral foundations · 四面体弹性支承

With the same read-only Photonics checkout and s=8 footprints, run

```sh
python benchmarks/foundation.py
python benchmarks/foundation.py --emit 0.2 1.3e17 | os-physics - --fields structure/foundation_force_N,structure/foundation_energy_J,projection/mapped_W,pose/rotation,balance_W
```

Use [distributed springs](solid.md#elastic-foundations--分布弹性支承) on the
z-mirrored 16 × 8 × 4 quadratic tetrahedral model. All 256 cells are
covered, with 1.402383858 mW mapped, 5.96e−16 W thermal imbalance
and 369.0167 K peak. Same bench coordinates and rigid root as above.
The independent hexahedra use the 25 nm local x spacing above and
coarser y spacing, with their own Q1 temperature solution.

| k N/m³ | width µm | tet µrad | hex µrad | tet − hex µrad |
|---:|---:|---:|---:|---:|
| 1.3e17 | 0.1 | −6.907 | −7.383 | +0.477 |
| 1.3e17 | 0.2 | −5.018 | −5.446 | +0.428 |
| 1.3e18 | 0.1 | −4.236 | −4.740 | +0.504 |
| 1.3e18 | 0.2 | −6.156 | −6.380 | +0.224 |

Both methods favor the wider strip at the lower stiffness and the narrower
one at the higher stiffness for absolute tilt. The gap depends on the
fixture, so a constant bias correction would distort the comparison.
The two stiffnesses do not locate a crossover or bound a design range.

同一光源、坐标、根部固支和观测点，z 镜像二阶四面体用分布弹簧，
256 格全覆盖，映射 1.402383858 mW，热平衡误差 5.96e−16 W。
独立六面体根部 x 向更细、y 向更粗，另解温度场。两者均在弱支承下宽带的
绝对倾角更小，强支承下窄带更小。差值随工装改变，不宜扣除固定偏差。
两档刚度不足以确定交叉点或设计区间。

## Compliant root · 根部柔度

Keep the x=0 thermostat but remove all fixed mechanical DOFs. Bond the
x=0 end to ground by the same isotropic spring law, independently of
the backing. Shared edges have zero area. Both discretizations integrate
over each face separately. Use the same optical checkout, bench coordinates
and surface readout. The hex comparison now uses 50 nm root spacing.
A separate two-sided compression test with two different springs and
a bar of known compliance checks load sharing and stored spring energy.

```sh
python benchmarks/root_compliance.py
python benchmarks/root_compliance.py --hex
python benchmarks/root_compliance.py --emit | os-physics - --fields projection/mapped_W,projection/unmapped_W,balance_W,pose/rotation,structure/foundation_force_N
python -m unittest discover -s tests -p test_foundation.py
```

L = 1.3e17 and H = 1.3e18 N/m³. Entries are signed tilt in µrad.

| root | backing | tet 0.1 µm | hex 0.1 µm | tet 0.2 µm | hex 0.2 µm |
|---|---|---:|---:|---:|---:|
| L | L | −0.614 | −1.075 | +3.588 | +3.214 |
| L | H | +4.259 | +3.646 | +7.221 | +6.922 |
| H | L | −5.358 | −5.852 | −2.259 | −2.683 |
| H | H | −1.215 | −1.745 | −2.398 | −2.632 |

With the same low backing stiffness and 0.2 µm width, increasing root
stiffness by ten changes the sign in both simulations. Merely checking
the net support force (below 4e−19 N here for tetrahedra) cannot detect
this. With the compliant L root, the narrower strip has smaller absolute
tilt at **both** backing stiffnesses. Thus even the previous reversal of
width preference depends on root compliance. Measure end and back
compliance separately, including tangential response. A single tilt
reading cannot distinguish the unknowns. Sign agreement here does not
bound uncertainties near zero. Heat still flows only to the thermostat.

保留 x=0 恒温，移除所有力学固定自由度。端面与背面各自通过三向等刚度弹簧
连接地基。光源、观测和坐标不变，六面体根部间距 50 nm。表内 L、H 分别为
1.3e17、1.3e18 N/m³，数值为 µrad。固定 0.2 µm 宽、低刚度背带，根部刚度
提高十倍时，两种解同时变号。四面体合支反力小于 4e−19 N，单靠力平衡看不出
这一变化。根部为 L 时，两种背带刚度下均为窄带绝对倾角较小，前述排序翻转
依赖根部约束。应分别测量端面和背面柔度及切向响应。一个倾角不能辨识全部
未知量，符号一致也不能限定近零误差。仍未包括背部散热。

## Backing shear transfer · 背面剪切传递

Keep the L root, 0.2 µm backing and L normal stiffness. Change only
the ratio of backing tangential to normal stiffness. Use the same
Photonics input and both grids from the compliant root study above.

```sh
python benchmarks/support_loads.py
python benchmarks/support_loads.py --hex 0
python benchmarks/support_loads.py --hex 10
python benchmarks/support_loads.py --emit 0 | os-physics - --fields structure/foundation_resultants,pose/rotation
```

| ratio | tet tilt µrad | backing Fx nN | Fz nN | My fN m |
|---:|---:|---:|---:|---:|
| 0 | +13.003 | 0 | −3.949 | +0.656 |
| 0.1 | +10.611 | −2.528 | −5.023 | +0.329 |
| 1 | +3.588 | −9.924 | −8.242 | −0.616 |
| 10 | −2.813 | −13.311 | −10.080 | −0.981 |

Moments refer to the bench origin. The script checks force and moment
cancellation between root and backing and checks stored energy partition.
The backing y moment changes sign before the sampled tilt does. The
resultant moment alone cannot predict pose in this deformable plate.
Independent hex tilt at ratios 0 and 10 is +12.600 and −2.986 µrad.
The endpoints bracket a change in sign under these synthetic assumptions.
No evidence places a real fixture within this stiffness range. Springs
can pull and do not enforce a friction limit.

保持 L 根部、0.2 µm 背带和 L 法向刚度。仅改变背带切向与法向刚度之比。
表列四面体解与背带对实体施加的载荷，力矩取实验台坐标原点。脚本核对两支承
合力、合力矩和储能分配。比值为 1 时背带 y 力矩已为负，倾角仍为正，不能单凭
力矩方向判断位姿。独立六面体在比值 0 和 10 时为 +12.600、−2.986 µrad。
这是合成范围内的变号，未证明真实夹具落在区间内。弹簧可受拉且没有摩擦上限。

## Fixed temperature and backing shear / 固定温度与背面剪切

```sh
python benchmarks/bath_bow.py
python benchmarks/bath_bow.py --n 4 --layers 4 --order 1 --shear 2e15
python benchmarks/bath_bow.py --n 4 --layers 4 --order 1 --shear 2e15 --plain
python benchmarks/bath_bow.py --shear 2e15 --emit | os-physics - --fields dofs,residual_N
```

Prescribe the exact steady linear temperature of the [asymmetric
slab](identify.md#separate-the-two-foundations--分开双面支承), with (307,301) K
baths and (24000,12000) W/(m² K) interfaces. Remove lateral confinement.
At y=0.5, z=1 mm take three readings of bench z motion at x=(0,0.5,1) mm.
Each half has small y rotation −Δu_z/Δx. Report right minus left
(delta_y_rad) and their mean (common_y_rad).

Omit shear to remove both supports and pin six rigid modes at three bottom
corners. For free thermal strain with gradient g along z the displacement
α[ΔT(0)r + g(zr − |r|² e_z/2)] plus rigid motion is stress-free.
Thus the differential angle is αg × 0.5 mm = −34.285714 µrad, reproduced
by quadratic tetrahedra. With shear specified, replace pins with distributed
normal stiffnesses (2,5) × 10¹² N/m³ and tangential stiffnesses
(shear,2e12) N/m³. Zero shear retains both normal supports and upper shear.
At n=6 and four layers, changing lower shear from 0 to 2e15 moves the
quadratic differential angle from −35.000 to −25.986 µrad.

Mirrored xyz connectivity, shear=2e15 N/m³, differential angles in µrad

| n × n | layers 层 | linear 一阶 | quadratic 二阶 |
|---:|---:|---:|---:|
|2 × 2|2|+26.940|−30.515|
|4 × 4|2|+15.731|−30.339|
|4 × 4|4|+0.393|−26.408|
|6 × 6|4|−6.498|−25.986|
|6 × 6|6|−11.269|−25.778|
|8 × 8|6|−14.501|−25.713|

For 4 × 4 × 4, plain connectivity changes linear differential to −6.073
and common to −1.827 µrad. Reflection symmetry requires zero common
rotation for these supported cases. Mirroring restores this symmetry
but leaves the linear differential sign unresolved. Even a force residual
below 4e−15 N here cannot establish accuracy. No independent supported
continuum solution, experimental calibration or error bound.

固定上述非对称板稳态解析温度，解除横向约束。顶面中线沿 x 每隔 0.5 mm
取三点实验台 z 位移，两段绕 y 小转角为负位移斜率，报告右减左及平均。
省略 shear 时仅约束三角点的六个刚体自由度，按上式自由热膨胀无应力，
二阶解复现差角 −34.285714 µrad。给 shear 时撤销定位点，双面法向
刚度同前，上表面切向刚度 2e12 N/m³，下表面切向刚度由 shear 指定。
6 × 6 × 4 二阶下，后者从零增至 2e15，差角从 −35.000 变为 −25.986 µrad。
表列强支承下 xyz 镜像剖分。4 × 4 × 4 改用普通剖分，一阶差角 −6.073、
平均 −1.827 µrad。镜像恢复理论零平均，差角仍可能变号，力平衡残差小于
4e−15 N 也不能判定精度。合成对照，受支承时尚无独立连续体解或误差上界。

### Interior versus full span / 中部与全跨

```sh
python -m pip install scikit-fem==13.0.0
OPENBLAS_NUM_THREADS=1 python benchmarks/bath_hex.py --n 8 --layers 6 --shear 2e15
python -m unittest discover -s tests -p test_hex_reference.py
```

Independent Q2 hexahedra solve the supported problem on a unit cube
with lengths and displacements divided by 1 mm and stresses by E.
They use thermal resistances in the ratio 1:4:2 to compute temperature
directly at quadrature points. Both meshes read the same three physical
points for each span. The inner span uses x=(0.25,0.5,0.75) mm. Use n
divisible by four for aligned vertices. Entries are differential angles
in µrad. All common angles were below 1e−16 rad in magnitude.

| lower shear N/m³ | n | layers | full tet | full hex | inner tet | inner hex |
|---:|---:|---:|---:|---:|---:|---:|
|0|4|4|−34.978|−34.966|−17.137|−17.110|
|0|8|6|−35.059|−35.068|−17.090|−17.094|
|2e15|4|4|−26.408|−25.981|−8.711|−8.312|
|2e15|8|4|−25.916|−25.729|−8.412|−8.232|
|2e15|8|6|−25.713|−25.744|−8.093|−8.108|

For constant curvature the inner angle would equal half the full angle.
At high shear on the last grid both methods give about 31.5% instead.
Specify the actual span before converting a measured slope difference
to a curvature. Agreement at these points gives no general error bound.

独立二次六面体用 1 mm 归一化长度与位移，用杨氏模量归一化应力，
在积分点按热阻比 1:4:2 计算温度。每个跨度均与二阶四面体取相同的
三个物理点，中部三点 x=(0.25,0.5,0.75) mm。面内格数取四的倍数。
表中为差角 µrad，平均角绝对值均小于 1e−16 rad。常曲率时半跨差角
应为全跨的一半，强切向支承下末行两种结果均约 31.5%。由差角推断
曲率前须核对实际跨度，点位吻合不代表一般误差上界。

## Area bow under full-face supports / 双面支承下的面平均弯曲

```sh
os-physics examples/guide_bow.json
OPENBLAS_NUM_THREADS=1 python -m benchmarks.guide_bow --n 4 --layers 4
OPENBLAS_NUM_THREADS=1 python -m benchmarks.guide_bow --n 6 --layers 4
```

guide_bow models a square of width W and thickness H with free sides.
Specify bottom then top temperature rise relative to the stress-free
state (K), interpolated linearly through thickness, and constant
isotropic material parameters. Each horizontal face has distributed
bilateral normal and tangential springs to ground, in N/m³. Both normal
densities must be positive. Either tangential density may vanish.
Assume infinitesimal static elasticity and no mechanical loads.

The measured quantity bow_rad is a weighted area average on z=H,

    B = −30/W × mean[P₂(2x/W−1) u_z],    P₂(r) = (3r²−1)/2 .

It rejects piston and rigid tilt. A quadratic profile with curvature
κ gives −κW/2, equal to the full-span slope difference in that case.
The weight samples the whole square, so it generally differs from
the three-point probe. For the tetrahedra integrate the same sensor
by a polynomial-exact 3×3 Duffy rule on each top triangle.

### Error calculation / 误差计算

Divide lengths and displacements by W, stresses by E and spring
densities by E/W. Form the generalized strain G(v) by stacking
C^(1/2) ε(v) in the volume and √k v on the supports. Use the
symmetric tensor norm counting shears twice. The two load vectors f
are thermal eigenstrain times C^(1/2), and the B sensor interpreted
as a top traction divided by √k. In either problem the exact generalized
strain is the orthogonal projection of f onto compatible fields.

For a polynomial trial g and any symmetric divergence-free stress S
with free sides, form

    r = f − g + ( C^(−1/2) S, −S n / √k ).

On a zero-stiffness component enforce zero traction and omit its
spring term. The parenthesized field is orthogonal to every compatible
field by integration by parts. The projection of r is the trial error.
Fit g by least squares on displacement polynomials and minimize the
remaining norm independently over admissible stresses. Only the quality
of these trials depends on the two solves.

Reflection parity allows odd x displacement in x and odd y displacement
in y, each even in the other in-plane coordinate. Vertical displacement
is even in both. For xy stress take odd side-vanishing bubbles in both
axes. For xz and yz use an odd bubble in the corresponding horizontal
direction and even polynomials in the other, enforcing the free shear
conditions in z. Integrate the negative divergence of these shears to
form the diagonal entries. Odd bubbles have zero integral so the other
lateral tractions also vanish. Include z-independent zz fields. Use
p+2 Gauss points per axis to integrate all squared polynomials through
degree 2p+2 exactly.

Use subscripts T and B for thermal and sensor problems. With projection
P, the unknown product of the two errors is ⟨r_T,P r_B⟩. Since 2P−I
is an isometry, the output interval has center and radius

    ⟨f_B,g_T⟩ + ⟨f_T−g_T,g_B⟩ + ⟨r_T,r_B⟩/2 ,
    ‖r_T‖ ‖r_B‖/2 .

trial_rad is the first term. The squared norms in physical units are
thermal_gap_J and observation_gap_per_J. The continuum estimate
assumes the prescribed temperature and supports and excludes floating
point errors.

正方形板宽 W、厚 H，侧面自由。下、上两面分别给相对无应力状态的
温升（开），厚度内线性插值。均匀各向同性、小应变静力，无机械外载。
双面各以分布式法向和切向弹簧接地（牛每立方米），法向须正，切向
允许为零。输出 bow_rad 为顶面竖位移按上式二次权重取面积平均，
剔除平移和刚体倾斜。恒曲率 κ 时等于原全跨差角 −κW/2，一般不能
替代三点传感器。各四面体顶面三角形按同一权重作 3×3 Duffy 求积。

以 W 归一化位移和坐标，以 E 和 E/W 归一化应力和弹簧密度。广义
应变 G 由体内应变乘弹性张量平方根及面位移乘弹簧密度平方根组成，
剪切项在张量范数平方中计两次。两组载荷 f 分别取热应变乘弹性张量
平方根，以及观测权重等效牵引除以弹簧密度平方根。精确广义应变是
载荷到相容场的正交投影。

以多项式位移给出相容试场 g，用对称、无散度、侧面自由的应力 S 按
上式构造余项 r。零刚度方向强制零牵引，省略对应面项。分部积分
表明应力修正与所有相容场正交，故 r 投影后就是试场误差。分别在
位移与平衡应力空间作最小二乘，求解精度只影响范围宽度。

按镜像对称，水平位移沿本轴奇、另一水平轴偶，竖向位移两轴均偶。
xy 剪应力沿两轴均取端点为零的奇函数，xz、yz 沿对应水平轴取同样
奇函数，另一轴取偶函数，并施加上下表面自由剪力条件。对剪应力
散度取负积分得到正应力，奇函数均值为零保证两侧牵引均为零。另加
沿厚度恒定的 zz 项。各轴 p+2 个高斯点精确积分最高 2p+2 次平方项。

两组误差内积为 ⟨r_T,P r_B⟩，其中 P 为相容投影。由 2P−I 保范得到
上式中心与半径。trial_rad 为中心首项，两组余项范数平方换回物理
单位即 thermal_gap_J 和 observation_gap_per_J。限指定温度和支承，
未计浮点舍入。

### Synthetic comparison / 合成对照

Use the supplied stiffnesses and vary degree with the same square.
In µrad the continuum interval at p=3 is [−75.20,+39.52], at p=6
[−24.77,−21.58], at p=8 [−23.94,−22.49]. With lower tangential density
zero the last becomes [−34.86,−34.68]. These estimates separate the
two supports for this sensor. At 4×4×4 the mirrored linear tetrahedra
give +0.132 for area and +0.393 for points. The area sign is wrong.
Mirrored quadratic tetrahedra give −24.270 for area, still beyond the
p=8 continuum interval, and −26.408 for points. At 6×6×4 the mirrored
linear area reading changes to −5.408. The point sign is still a
separate question.

保持输入支承不变，仅改次数。单位微弧度，三次连续体范围
[−75.20,+39.52]，六次 [−24.77,−21.58]，八次 [−23.94,−22.49]。
下表面切向刚度为零时八次为 [−34.86,−34.68]。该传感器能区分两种
支承。4×4×4 镜像一阶四面体面平均 +0.132，三点 +0.393，面平均
反号。镜像二阶面平均 −24.270 仍超出八次范围，三点 −26.408。
6×6×4 镜像一阶面平均变为 −5.408。三点符号问题仍需独立判断。

### Varying face support / 面内支承变化

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_bow.json").read_text())
for spread in (.05,.2,1.):
    for spatial in (False,True):
        shear = [[2e15*(1-spread),2e15*(1+spread)],[2e12,2e12]]
        box = dict(tangent_N_m3=shear,delta_K=[[6.1,6.2],[2.7,2.8]],spatial=spatial)
        print(spread, spatial, solve(dict(case,uncertainty=box))["uncertainty"])
```

In uncertainty give bottom and top intervals containing the nominal
values for any of normal_N_m3, tangent_N_m3 and delta_K. Each face's
temperature is uniform, with linear interpolation through thickness.
Each spring density is independently constant per face by default.
With spatial=True allow arbitrary variation within its interval at each
point. The two tangential directions still share one local density.
Use the returned uncertainty.bow_rad for the full family. Top-level
results continue to refer to the nominal inputs.

Linearity in temperature at any fixed support reduces the thermal box
to its corners. Keep the same compatible fields and static stresses
at varying stiffness. These trials need no symmetry of the exact solution.
For output sign s=±1 bound the signed center plus radius by replacing
the radius with

    [ c² ‖r_T‖² + ‖r_B‖²/c² ] / 4 .

Any c>0 suffices. Try the nominal optimum and geometric variations.
On one face and spring type write g for density divided by its reference,
X for trial displacement times the square root of reference density
and Z for static reaction divided by that root. Four times the change
in this signed upper bound is the integral of

    (g−1)|v|² + (1/g−1)|t|² ,
    v = c X_T − s X_B/c ,   t = c Z_T + s Z_B/c .

Convexity gives the larger endpoint at a,b for a constant g. For a
spatial g take the pointwise maximum. Its integral is bounded by the
mean of the endpoint integrals plus

    (b−a) ‖v−t/√(ab)‖ ‖v+t/√(ab)‖ / 2 .

This follows by factoring the difference before Cauchy-Schwarz.
If a=0 impose zero static shear on that face and keep only the first
term evaluated at b. At zero nominal shear with a positive upper end,
use half that upper end as the reference for this estimate.

uncertainty 允许分别给出下、上表面法向刚度密度、切向刚度密度和温升
的区间，须包含标称值。温升仍为各面均匀、厚度线性。刚度默认各面
常量，spatial=True 允许面内逐点变化，两切向分量共用当地密度。
完整范围看 uncertainty.bow_rad，顶层仍为标称结果。

支承固定时读数对温升线性，故只需温升区间各角点。支承变化时固定
位移和静力试场，无需真实解对称。对正负两个方向，以上式任意正 c
给出半径上界，尝试标称最优值及等比变化。g 为密度相对参考比，
X 为位移乘参考密度平方根，Z 为静力反力除以同一平方根。代入得上式
有向上界增量。常量 g 由凸性取两端较大值，空间变化时在积分内取大，
端点差先因式分解再用柯西不等式。若下限为零，约束该面静力剪力为零，
仅保留位移项并取上限。若标称切向密度为零而上限非零，区间估计用
上限一半为参考。

For ±20% lower shear variation and the indicated temperature intervals
the synthetic degree-six estimate in µrad is about [−25.52,−20.34]
for constant density and [−25.69,−20.18] for spatial variation.
Over [0,4×10¹⁵] N/m³ the spatial estimate widens to [−42.88,−14.16].
This still concerns the quadratic area sensor.

在上述温升范围和下表面切向密度 ±20% 时，合成六次结果（微弧度）
常量约 [−25.52,−20.34]，逐点变化约 [−25.69,−20.18]。允许
[0,4×10¹⁵] 牛每立方米的空间变化后约 [−42.88,−14.16]。
仍只适用于上述二次权重传感器。

### Three finite patches / 三个有限测区

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_bow.json").read_text())
for a,b,c in ((.4,.2,1.),(.4,.2,.2),(.25,.2,.2),(.49,.02,.02)):
    patch = [a*.001,b*.001,c*.001]
    out = solve(dict(case,patches_m=patch))
    print(patch,out["trial_rad"],out["bow_rad"])
```

Set patches_m to the center spacing, full x width and full y width
in metres. Average the upper-face vertical displacement on three
rectangles with equal dimensions. Their y centers are on the midline,
their x centers at W/2 plus −spacing, 0 and +spacing. Form twice
the middle reading minus the outer readings, divided by spacing.
For a quadratic surface this equals the point difference at those
centers. Widths must be positive. Overlapping patches are allowed.

With all lengths divided by W write the signed sensor as G(x) H(y).
H is the normalized y box. G is the signed combination of the three
normalized x boxes divided by spacing. Its zeroth and first moments
vanish. Thus the first and second primitives F,J starting at x=0
vanish at both sides. For a depth polynomial v rising from zero to
one with zero endpoint slopes take

    S_zz = v G H ,   S_xz = −v′ F H ,   S_xx = v″ J H .

This symmetric stress is divergence free, including traction continuity
at each jump. It supplies the sensor as an exact top normal traction,
zero on all other faces. Therefore its compliance-scaled volume field
can represent the sensor functional in the work calculation above.
Use cubic smoothstep through thickness and add corrections vanishing
with their slopes at both ends. Integrate on the actual box pieces.
Project to global polynomials and keep the complementary energy in
orthogonal y and x residuals, including all depth cross terms via QR.
The force discontinuities need no pixel approximation.

patches_m 依次给中心间距、沿 x 和 y 全宽（米）。三个等尺寸矩形
均位于上表面，y 中心在中线，x 中心为中点及向左、右各移一倍间距。
每片取竖位移均值，中间两倍减左右再除间距。二次曲面时等于对应
三个中心点的差角。宽度须正，允许重叠。

长度除以 W 后，把权重写成 G(x)H(y)，H 为归一化 y 窗，G 为三个归一化
x 窗的有符号组合除以间距。G 的零、一阶矩消失，从左起的一、二重
积分 F、J 两端均为零。沿厚度取两端斜率为零、从零升到一的多项式 v。
上式应力对称且无散度，跳跃处牵引连续，顶面仅有观测权重对应的法向
牵引，其余表面无牵引。因此可用相应体内应力表示观测功。厚度用三次
平滑过渡，加两端值和斜率均为零的修正。沿测区边界分段积分，投影到
整体多项式后分别保留 y、x 正交余项，以 QR 计入各厚度模式交叉项。
无需把牵引跳跃转成像格近似。

For synthetic centers 0.4 mm apart and 0.2 mm x width, degree six
gives [−31.14,−3.30] µrad over the entire y width. Narrowing y to
0.2 mm yields [−99.50,+63.40] µrad. Degree eight gives about
[−24.03,−10.37] and [−60.96,+25.00] µrad respectively. The narrow
case remains unresolved even though the two trial readings are close.

合成中心间距 0.4 毫米、x 宽 0.2 毫米，六次时沿 y 全宽约为
[−31.14,−3.30] 微弧度，沿 y 缩至 0.2 毫米后约 [−99.50,+63.40]。
八次分别约 [−24.03,−10.37]、[−60.96,+25.00]。试值彼此接近
仍不能据此确定窄窗符号。

### Three-dimensional temperature residual / 三维温度余项

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_bow.json").read_text())
for mean in (0.,.1):
    spec = dict(residual_rms_K=.1,residual_mean_K=mean)
    print(solve(dict(case,degree=4,uncertainty=spec))["uncertainty"])
```

Allow an additional temperature field of arbitrary shape and sign on
the entire volume. Supply residual_rms_K as its volume RMS upper bound
and optionally residual_mean_K as an independent absolute mean bound.
Both are in K relative to the interpolated temperature at each thermal
corner. Use uncertainty.bow_rad for the enlarged range, corner_bow_rad
for the original affine profiles. The extra field can break symmetry.
No heat equation or constitutive change is inferred from it.

By reciprocity, pair the thermal perturbation with the exact sensor
strain. That strain is g_B+r_B/2 plus an unknown field of norm ‖r_B‖/2
from the isometry above. Bound the latter for varying springs with the
same endpoint and spatial estimates. In the volume only the spherical
part of the known center couples to isotropic expansion. Separate the
normalized constant and zero-mean parts by orthogonality. Include the
full orthogonal stress tail of a patch sensor in the fluctuating bound.

Multiply the three norms by |α|√(3H/[W(1−2ν)]) to obtain the reported
mean, fluctuation and remainder gains A,B,C in rad/K. For RMS s and
absolute mean cap m the added error is

    max [ A t + B √(s²−t²) ] + C s,    0 ≤ t ≤ min(m,s).

The maximizer is s A / hypot(A,B) clipped to m when either gain is
positive. The residual budget itself does not certify the temperature
measurements.

可在每个仿射温升角点上附加任意形状和符号的三维温差场。给全体积
均方根上界 residual_rms_K，可另给平均值绝对上界 residual_mean_K，
单位均为开。附加场无需对称。各仿射场原范围见 corner_bow_rad，
扩展范围见 uncertainty.bow_rad。未假定温差场的热传导方程或材料变化。

由互易性，热应变扰动与观测问题的精确应变配对。后者等于 g_B+r_B/2
加范数为 ‖r_B‖/2 的未知场，支承变化仍以上述端点和空间界计入。中心场
仅体内球形部分与各向同性膨胀做功，按常量和零均值两部分正交分解。
测区牵引正交余项范数全部计入波动项。三项范数乘上式系数得平均、
波动及余项增益 A、B、C（弧度每开）。均方根 s 及平均值绝对上界 m
代入上式，极值点取 s A / hypot(A,B) 与 m 的较小值。温度误差上界
仍需独立依据。

### Signed grid transfer / 保留符号的温度网格传递

```python
from pathlib import Path
import json
from os_physics import solve
case = json.loads(Path("examples/guide_bow.json").read_text())
grid = dict(x_m=[0.,.0004,.001],y_m=[0.,.001],z_m=[0.,.001],
            increment_K=[[[-.1,.1]]*2]*3,node_error_K=[[[.005,.005]]*2]*3)
for spec in (dict(residual_grid=grid),dict(residual_rms_K=.1/3**.5+.005)):
    print(solve(dict(case,degree=4,uncertainty=spec))["uncertainty"])
```

For a known departure from the prescribed linear temperature, put a
rectilinear residual_grid in uncertainty. Each axis spans its full
dimension from zero in metres. Supply signed **increments** in K,
indexed x,y,z, trilinear in each cell. Optional node_error_K has the
same shape and gives absolute nodal allowances. common_error_K is an
additional absolute offset shared by all nodes. Add residual_rms_K
separately only for further errors, such as between-node curvature.

Integrate the spherical part of the reciprocal center against each
tensor hat, splitting at the actual grid knots. This gives signed
sensitivity_rad_K for the center. A common error multiplies the
absolute sum of weights, while independent errors use the individual
absolute weights. For the reflection remainder use the volume RMS
of the field with the worse common offset endpoint plus the RMS
of the trilinear nodal envelope. For the patch projection tail omit
the constant offset by orthogonality. Two Gauss points per cell per
axis integrate the squared trilinear fields. Use error_rad together
with increment_rad. Individual sensitivities omit the remainder.
The synthetic signed example shifts the center by +1.727 µrad with
1.764 µrad allowance and retains a negative upper estimate of about
−6.65 µrad. With only the indicated RMS allowance the sign is lost.

若已知偏离标称线性温升的空间分布，在 uncertainty.residual_grid
中给各轴从零至全长的米制网格及按 x,y,z 编号的有符号温差增量（开）。
各格内三线性插值。可另给同形状节点绝对误差 node_error_K 和全体
节点共用的偏置绝对值上界 common_error_K。另加 residual_rms_K 时只
计额外误差，如格内曲率。

按实际网格分段，将观测互易场中心的球形部分与各节点张量积帽函数
积分，得带符号的中心灵敏度。共用偏置乘权重总和的绝对值，独立误差
分别乘各权重绝对值。反射余项用共用偏置两端中较大的场均方根，再加
节点误差包络的均方根。测区投影余项与常量正交，无需计入共用偏置。
每格各轴两点高斯积分三线性场平方。须合用 increment_rad 和 error_rad，
单个灵敏度未计余项。合成例中心增量 +1.727 微弧度，附加半径 1.764
微弧度，上界约 −6.65 微弧度。仅给对应均方根时失去符号。

### Curvature between nodes / 格内曲率

```python
import json
from pathlib import Path
import numpy as np
from os_physics import solve

case = json.loads(Path("examples/guide_bow.json").read_text())
case.update(degree=4, patches_m=[.0004,.0002,.0002])
for n in (1,2):
    knots = np.linspace(0.,.001,n+1).tolist()
    grid = dict(x_m=knots,y_m=knots,z_m=knots,
                increment_K=np.zeros((n+1,)*3).tolist(),
                curvature_K_m2=np.broadcast_to([-1e6,1e6],(n,n,n,3,2)).tolist())
    data = solve(dict(case,uncertainty=dict(residual_grid=grid)))["uncertainty"]
    print(data["residual_grid"]["curvature"], data["bow_rad"])
```

Optional curvature_K_m2 has shape (nx,ny,nz,3,2) using **cell counts**.
For each cell give lower and upper bounds on the pure second derivatives
of the true temperature increment along x,y,z respectively, in K/m².
They must hold throughout the closed cell, including the lines used for
interpolation. Require continuity and piecewise C² regularity. Node
errors alone cannot establish these derivative limits. Avoid charging
the same curvature again in residual_rms_K.

Write I for linear interpolation along one axis. Expand the trilinear
defect as (1−Ix) + Ix(1−Iy) + Ix Iy(1−Iz). Each term has the form
−h² u(1−u) D/2 for cell length h and local coordinate u in [0,1].
The effective second derivative D stays within the specified bounds
because the preceding interpolations use nonnegative weights summing
to one. Mixed derivative bounds are unnecessary.

Integrate the midpoint terms against the reciprocal center polynomial.
For the center uncertainty use its norm times the RMS of the summed
half-width envelope. For the projection tail and reflection use the
full envelope from maximum absolute endpoints. Compute both RMS values
using mean 1/6 and variance 1/180 of u(1−u) with uniform volume weighting.
The curvature breakdown is already included in the grid shift and
error. The original grid rms_K still describes the trilinear input.
In the synthetic narrow patches above, halving all pitches reduces the
curvature allowance from 227.15 to 56.79 µrad. The full interval changes
from [−433.54,+399.71] to [−263.18,+229.35] µrad. Both signs remain
possible in these estimates. This exercise assumes zero increments at
every sampled node on each grid and makes no claim of mesh convergence.

可选 curvature_K_m2 的形状为 (nx,ny,nz,3,2)，前三项为各向**格数**。
逐格按 x、y、z 给真实温升增量的纯二阶导数下限、上限，单位 K/m²。
要求场连续且分格二阶连续可微，界在每格含边界的插值线上也成立。
节点误差不能推出这些界。不要在 residual_rms_K 重复计入同一误差。

按上式分解三线性插值误差，每项等于 −h² u(1−u) D/2，h 为格长，
u 为格内归一化坐标。前序插值的权重非负且和为一，故有效二阶导数
D 仍在相应区间内，无需混合导数界。用各区间中点与互易中心多项式
积分，再以中心场范数乘半宽包络的体均方根估计误差。测区投影尾项
和反射项改用端点绝对值最大值构成的完整包络。两种包络均先逐方向
相加，再按 u(1−u) 的均值 1/6 与方差 1/180 求均方根。curvature 已计入
网格总增量和误差，rms_K 仍仅描述三线性输入。合成三窄测区各向二分，
曲率附加半径从 227.15 降至 56.79 微弧度，总区间从 [−433.54,+399.71]
变为 [−263.18,+229.35] 微弧度，均未定号。两组分别假设全部节点增量为零，
无法由此推出网格收敛。

### One delay for two bow exposures / 热弯双窗共用延迟

```python
import json
from pathlib import Path
from os_physics import solve

case = json.loads(Path("examples/guide_bow.json").read_text())
case.update(degree=4,patches_m=[.0004,.0002,.0002])
t = [0.,.1,.35,.65,1.]
a,b = [[.5,1.],[.75,1.]],[[.25,1.],[.5,1.]]
def read(shutter,**kw):
    h = dict(times_s=t,delta_K=[[u,-u] for u in t],delay_s=[-.2,.2],
             shutter=shutter,**kw)
    return solve(dict(case,history=h))["history"]
print(read(a,reference=b))
x,y = read(a)["bow_rad"],read(b)["bow_rad"]
print([x[0]-y[1],x[1]-y[0]])
for v in (-.15,.65):
    print(v,solve(dict(case,delta_K=[v,-v]))["bow_rad"])
```

Pass history to guide_bow for a quasistatic reading on fixed springs.
The original top-level delta_K still gives the separate static check.
Each history.delta_K row specifies the total bottom and top temperature
changes in K at one strictly increasing time in seconds. Interpolate
linearly in depth and between saves. Optional acceleration_K_s2 rows
bound the absolute second time derivatives at the two faces on each
successive interval. This assumes continuous traces, twice differentiable
inside each interval. It does not cover spatial curvature, inertia,
changing supports or dynamic thermal feedback. Omit uncertainty.

Give shutter as increasing [time_s,gain] pairs with linear interpolation,
nonnegative gain and zero outside. Optionally subtract reference in the
same format. Both have unit area after normalization. Both move by the
same delay within delay_s (default [0,0]), entirely inside the history.
Use history.bow_rad for the mean or difference. The two history.delta_K
output rows enclose bottom and top means or differences separately.

Subtract the gains first. Split at every jump and zero crossing. For
each face add the integral of the absolute gain difference times
A(t−a)(b−t)/2 for acceleration bound A over thermal interval [a,b].
Two Gauss points per overlap integrate this cubic. Between alignments
of gain and temperature knots the resulting centers and allowances
are at most quartic in delay. Use their joint Bernstein controls and
all four temperature box corners. Optional positive integer subdivisions
adds a uniform delay partition before the alignment cuts. The elastic
center is linear in the two temperatures and the radius is a norm of
their combined residual, so the convex hull suffices. Floating-point
roundoff is not enclosed.

In this synthetic example the face differences stay at ±0.25 K under
common delay. The three-patch result spans [−11.15,+4.36] µrad. With
independent delays the bottom difference spans [−0.15,+0.65] K and the
top has opposite sign. Applying the same mechanics to these endpoints
gives [−28.99,+11.34] µrad. Simply subtracting separately bounded
readings gives [−46.83,+40.04] µrad. All three remain unresolved.

固定支承、准静态条件下给 guide_bow 增加 history。顶层 delta_K
仍用于单独的静态核查。history.delta_K 各行是 times_s 递增秒数对应的
下、上表面总温升（开），厚向仿射，时间分段线性。若轨迹连续且格内
二阶可微，可用 acceleration_K_s2 逐段给两面时间二阶导数绝对上界。
不计空间曲率、惯性、支承变化或动态热反馈，不与 uncertainty 同用。

shutter 各行为递增的 [秒数,非负增益]，段间线性，窗外为零。可另减
同格式的 reference，两窗各自归一化到单位面积。两窗共用 delay_s
区间内的偏移（默认 [0,0]），平移后须完全落在历程内。平均或均值差
见 history.bow_rad，两面对应的温升区间分别见 history.delta_K 两行。

先减增益，按跳点和零点切段。每个热时间段 [a,b] 对两面分别累加
增益差绝对值乘 A(t−a)(b−t)/2 的积分，A 为该面该段的二阶导数界。
每个重叠段两点高斯可积到三次。曝光与热节点对齐事件之间，中心和
误差项对偏移至多四次。用联合伯恩斯坦控制点及温度区间四角求界。
可设正整数 subdivisions 在对齐切分之前加均匀偏移分段。力学中心对
温度线性，半径为合并残差的范数，故可用凸包。未包围浮点舍入误差。

合成例共偏时两面温差固定为 ±0.25 K，三窄测区约 [−11.15,+4.36]
微弧度。各自偏移时下表面差为 [−0.15,+0.65] K，上表面反号，同一
力学映射作用于两端得 [−28.99,+11.34] 微弧度。分别求界再相减约
[−46.83,+40.04] 微弧度。三者都未定号。

### A shared three-dimensional pattern / 共用三维温场

Alongside the affine history add one separable temperature increment
`amplitude(t) × residual_grid(x,y,z)`. Give both keys inside history.
Use the static grid format, including optional curvature and nodal error.
One unknown spatial field, including its errors, persists through all saves.
Give a signed dimensionless amplitude at each time and optionally bound
its absolute second derivative per interval with amplitude_acceleration_s2
(in s⁻², default zero). Its interpolation and shutter follow the face
temperatures. The returned history.amplitude bounds its signed mean or
difference. The history.residual_grid budget is per unit amplitude.

Optional history.supports accepts normal_N_m3, tangent_N_m3 and spatial
as in uncertainty. The springs may vary across a face when spatial is
true but stay fixed through both windows. The static top-level calculation
still uses nominal springs. No evolving contact, thermal feedback or
independent spatial errors at different times are covered.

For every admissible fixed spring field and thermal pattern the reading
is linear in the two face changes and the amplitude. Apply the support
bounds at each joint Bernstein box vertex. Add the grid center multiplied
by that vertex's signed amplitude and its radius multiplied by the absolute
amplitude. Taking the hull covers the common delay without separating the
three channels in time. With two normalized shutters a constant pattern
amplitude cancels exactly, even with unknown cell curvature.

在 history 内同时给 residual_grid 与 amplitude，可在厚向仿射历程上
叠加一个可分离温场。网格、格内曲率和节点误差沿用静态格式，实际
空间分布含误差全程相同。amplitude 逐时刻给有符号无量纲系数，
可选 amplitude_acceleration_s2 逐段给二阶导数绝对界（s⁻²，默认零）。
插值和曝光与两面温度同步。输出 history.amplitude 为均值或均值差范围，
history.residual_grid 给单位幅值下的预算。

可在 history.supports 中按 uncertainty 的格式给 normal_N_m3、
tangent_N_m3 和 spatial。允许面内变化的弹簧在两窗内仍须保持不变。
顶层静态核查用名义弹簧。不覆盖时变接触、热反馈或每帧独立空间误差。

固定任一可行支承和空间场，读数对两面温升与幅值线性。逐个联合
伯恩斯坦区间顶点求支承界，叠加网格中心乘有符号幅值，半径乘幅值
绝对值，再取包络。三路共用同一偏移，两归一化窗相减时，恒幅项
即使有未知曲率也严格抵消。

```python
import json
from pathlib import Path
import numpy as np
from os_physics import solve

case = json.loads(Path("examples/guide_bow.json").read_text())
case.update(degree=4,patches_m=[.0004,.0002,.0002])
t = [0.,.1,.35,.65,1.]
axis = [0.,.0005,.001]
grid = dict(x_m=axis,y_m=axis,z_m=axis,increment_K=np.zeros((3,3,3)).tolist(),
            curvature_K_m2=np.broadcast_to([-1e6,1e6],(2,2,2,3,2)).tolist())
springs = {key:[[.9*k,1.1*k] for k in case[key]] for key in ("normal_N_m3","tangent_N_m3")}
for options in ({},dict(supports=dict(spatial=True,**springs))):
    for amp in ([1.]*5,t):
        h = dict(times_s=t,delta_K=[[u,-u] for u in t],delay_s=[-.2,.2],
                 shutter=[[.5,1.],[.75,1.]],reference=[[.25,1.],[.5,1.]],
                 residual_grid=grid,amplitude=amp,**options)
        out = solve(dict(case,history=h))["history"]
        print(bool(options),out["amplitude"],np.array(out["bow_rad"])*1e6,
              out["residual_grid"]["curvature"]["error_rad"]*1e6)
```

| Synthetic supports / 合成支承 | Constant / 恒幅 (µrad) | Linear ramp / 线性幅值 (µrad) |
|---|---|---|
| Nominal / 名义 | [−11.15,+4.36] | [−25.35,+18.56] |
| Spatial ±10% / 面内 ±10% | [−11.36,+4.58] | [−25.56,+18.78] |

The ramp mean difference is 0.25. The added radii are one quarter of
56.79 and 56.80 µrad respectively. Neither sign is resolved. The assumed
curvature bounds are synthetic and floating-point errors are excluded.

线性幅值均值差为 0.25，附加半径分别为 56.79 与 56.80 微弧度的
四分之一。均未定号。曲率范围为合成假设，未计浮点误差。

### Several thermal patterns on one clock / 多种温场共用时钟

Use history.patterns in place of history.residual_grid and its amplitude.
Each entry supplies a residual_grid and a nonempty list of traces. Each
trace has its own increasing times_s, signed amplitude and optional
amplitude_acceleration_s2 as above. All traces and the face temperatures
must cover both windows for every delay. Output history.patterns follows
input order and gives the summed amplitude interval and unit budget per
pattern. Keep the same spring field throughout.

Group traces only if they drive the **same physical pattern**, including
its spatial errors. Sum their linear interpolants on their combined knots
before taking absolute amplitudes. Keep each acceleration allowance on
its original intervals. An extra knot from a different sensor provides
no new sample of that trace. Different pattern entries allow independent
errors even with identical grids. The solver splits delay at alignments
for all traces and takes each pattern's extreme at each joint control
before summing. It need not enumerate all amplitude sign combinations.
Separate pattern budgets may overestimate shared mechanical errors.

把 history.residual_grid 和幅值改为 history.patterns 列表。每项给
residual_grid 与非空 traces，各历程自带递增 times_s、有符号 amplitude
和可选 amplitude_acceleration_s2。所有历程及两面温度均须覆盖全偏移
下的曝光。输出 history.patterns 按原顺序给出各项合计幅值范围和单位
预算。弹簧场全程固定。

只有驱动**同一实际温场**且空间误差也共用的历程才放在同一项内。
按节点并集先加分段线性幅值，再取绝对值。加速度误差仍按各自原始
时间段计算，另一测点多采一次并未细化这里的时程。不同项即使网格
相同也允许误差独立变化。偏移按全部历程的对齐事件切段，在每个联合
控制点上逐项取极值相加，无需枚举所有幅值符号组合。分项估计可能
放大共用力学误差。

```python
import json
from pathlib import Path
import numpy as np
from os_physics import solve

case = json.loads(Path("examples/guide_bow.json").read_text())
case.update(degree=4,patches_m=[.0004,.0002,.0002])
t = [0.,.1,.35,.65,1.]
axis = [0.,.0005,.001]
grid = dict(x_m=axis,y_m=axis,z_m=axis,increment_K=np.zeros((3,3,3)).tolist(),
            curvature_K_m2=np.broadcast_to([-1e6,1e6],(2,2,2,3,2)).tolist())
springs = {key:[[.9*k,1.1*k] for k in case[key]] for key in ("normal_N_m3","tangent_N_m3")}
s = [0.,.125,.375,.875,1.]
p = dict(times_s=t,amplitude=t)
q = dict(times_s=s,amplitude=[-v for v in s])
for groups in ([[p,q]],[[p],[q]]):
    h = dict(times_s=t,delta_K=[[u,-u] for u in t],delay_s=[-.2,.2],
             shutter=[[.5,1.],[.75,1.]],reference=[[.25,1.],[.5,1.]],
             supports=dict(spatial=True,**springs),
             patterns=[dict(residual_grid=grid,traces=g) for g in groups])
    out = solve(dict(case,history=h))["history"]
    print([g["amplitude"] for g in out["patterns"]],np.array(out["bow_rad"])*1e6)
```

Here the opposite ramps on one synthetic pattern cancel, giving
[−11.36,+4.58] µrad. Two separate patterns have mean differences
+0.25 and −0.25. Together they add 28.40 µrad to the radius and give
[−39.76,+32.98] µrad. Neither case establishes a sign.

合成反向斜坡作用于同一场时抵消，得到 [−11.36,+4.58] 微弧度。
不同场的幅值均值差分别为 +0.25、−0.25，共增加 28.40 微弧度半径，
得到 [−39.76,+32.98] 微弧度。两种情况均未定号。

### Changing supports during exposure / 曝光中切换支承

Use history.support_schedule instead of history.supports for prescribed,
piecewise constant springs. Each entry of states may override either
nominal pair (normal_N_m3, tangent_N_m3) and give its own supports
intervals and spatial flag inside supports. Increasing switch_s on the
thermal clock must lie inside history.times_s. Sequence gives one
zero-based state index per resulting interval and must use every state.
Reusing an index means exactly the same spring field returns. The top
level static check still uses its original nominal values.

The shutters move together relative to the switches. Split the delay
at switch alignments too. Clip the integration limits without resetting
the temperature interpolation error at switches. Sum signed exposures
for each state before applying its elastic bounds. At each joint
Bernstein control, sum over states before taking the delay hull.
In history.states, delta_K and amplitude are **contributions** with
the original shutter normalization, in input state order.

For a pattern with fixed amplitude at a control, form the sum of the
state sensor weights times their signed amplitudes. Apply node_error_K
to the absolute values of this sum and common_error_K to its absolute
total. This uses the same node errors through every switch. Compare
history.bow_rad with history.separate_node_bow_rad, which budgets those
errors separately. Both separate curvature and mechanical remainder
terms by state. When an amplitude has interpolation allowance at a
control, both separate its node errors there too.

在 history 中用 support_schedule 替代 supports，指定分段恒定的
弹簧场。states 每项可覆盖名义 normal_N_m3 或 tangent_N_m3，并可在
该项的 supports 内给相应区间与 spatial。switch_s 用温度时钟，
在 times_s 首尾之间严格递增。sequence 每段填一个从零开始的状态
索引，须用到全部状态。索引复用表示同一弹簧场恢复。顶层静态核对
仍用原始名义值。

两窗相对切换时刻共同移动，偏移也按切换对齐事件分段。只裁剪积分
范围，保留温度原采样段的插值误差。每个状态先合并各段带符号的
曝光，再应用弹性界。每个联合伯恩斯坦控制点先合计各状态，再对
偏移取包络。history.states 按输入状态顺序列出 delta_K、amplitude，
表示沿用原窗归一化的贡献量。

模式在某控制点幅值已知时，先按带符号幅值合计各状态灵敏度。节点
误差按合计后各项绝对值计算，公共偏差按总和的绝对值计算。这样
history.bow_rad 保留了跨支承状态的节点误差相关性，可与按状态
分算的 history.separate_node_bow_rad 对照。两者都按状态分算曲率和
力学余项。某模式在控制点有幅值插值余量时，该点也分算其节点误差。

```python
import json
from pathlib import Path
import numpy as np
from os_physics import solve

case = json.loads(Path("examples/guide_bow.json").read_text())
case.update(degree=4,patches_m=[.0004,.0002,.0002])
axis = [0.,.0005,.001]
grid = dict(x_m=axis,y_m=axis,z_m=axis,increment_K=np.zeros((3,3,3)).tolist(),
            node_error_K=np.full((3,3,3),.1).tolist())
grid["increment_K"][0][1][2] = 1.
swap = dict(tangent_N_m3=case["tangent_N_m3"][::-1])
for cuts in ([],[.5],[.5,.625]):
    schedule = dict(states=[{},swap] if cuts else [{}],switch_s=cuts,
                    sequence=[0,1,0][:1+len(cuts)])
    h = dict(times_s=[0.,1.],delta_K=[[0.,0.]]*2,delay_s=[-.2,.2],
             shutter=[[.5,1.],[.75,1.]],reference=[[.25,1.],[.5,1.]],
             support_schedule=schedule,residual_grid=grid,amplitude=[1.,1.])
    out = solve(dict(case,history=h))["history"]
    print([s["amplitude"] for s in out["states"]],np.array(out["bow_rad"])*1e6,
          np.array(out["separate_node_bow_rad"])*1e6)
```

| Switches (s) / 切换 | Signed contributions / 带符号幅值 | Shared (µrad) / 共用 | Separate (µrad) / 分算 |
|---|---|---|---|
| None / 无 | 0 | [0,0] | [0,0] |
| 0.5 | [−1,−0.2], [0.2,1] | [−249.69,+248.54] | [−257.01,+255.85] |
| 0.5, 0.625 | [−0.5,+0.5], [−0.5,+0.5] | [−124.85,+124.85] | [−128.50,+128.50] |

At a single swap the second weight is 1−4|delay| for delay in seconds.
These synthetic quasistatic ranges leave the switched sign unresolved.
They exclude switching dynamics, clock error in the switches themselves,
thermal feedback and roundoff.

仅交换一次时，第二状态权重为 1−4|偏移秒数|。合成准静态算例在
切换后仍未定号。未计切换动力学、切换时刻误差、热反馈和舍入误差。

### Inertia after a spring swap / 支承互换后的惯性响应

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_transient
PYTHONPATH=.:tests python -Werror -m unittest test_bow_transient test_bow_history test_guide_bow
```

Start at static equilibrium with zero velocity in examples/guide_bow.json.
Use the quadratic area sensor and the supplied linear temperature rise
through the thickness. Swap the two tangential springs at zero, keeping
displacement u, velocity and the two face temperature rises θ continuous.
The actuator supplies ½uᵀ(Knew−Kold)u, about 0.565 µJ at degree four.

Use density 2700 kg/m³, volumetric heat capacity 2.4 MJ/(m³ K),
conductivity 150 W/(m K), both face conductances 10⁴ W/(m² K) and
T₀ = 293.15 K. In SI units with consistent mass and capacity,

    M u″ + 10⁶ M u′ + Knew u = B θ
    C θ′ + G (θ−θinitial) = −T₀ Bᵀ u′

B integrates Eα/(1−2ν) times displacement divergence against the two
linear thermal functions. A constant applied load G θinitial maintains
the original profile at rest. The frozen control omits the reciprocal
heat term. The matrix exponential now integrates each exposure relative to
initial equilibrium. For deviations x and y of displacement and temperature
from the final static equilibrium, the reported energy is
½(xᵀKnew x + u′ᵀM u′ + yᵀC y/T₀). Its rate after the switch is
−10⁶u′ᵀM u′ − yᵀG y/T₀. Damping heat is discarded.

从示例的静平衡、零速度出发，沿厚度取线性温升，使用整面二次弓形
观测。零时互换切向刚度，位移、速度和两面温升连续。驱动器按上式
做功，四次空间约 0.565 µJ。材料及边界参数如上，使用一致质量及热容。
B 由体应变与两温度基函数积分得到，恒定热源维持静止时的初始温升。
冻结对照去掉可逆反馈项。矩阵指数现以初平衡点为基准积分曝光。
偏差能量仍以末静平衡点为基准，变化率见上式。未将阻尼耗散转为热源。

Mean change from initial bow in µrad, frozen → coupled / 相对初始弓形的
均值变化，微弧度，冻结 → 反馈

| µs | Degree 3 / 三次 | Degree 4 / 四次 |
|---|---:|---:|
| 0–0.25 | −77.48986 → −77.55431 | −75.64856 → −75.74107 |
| 0.25–1 | −75.88225 → −75.91671 | −75.72591 → −75.67808 |
| 1–4 | −78.44936 → −78.47351 | −75.87650 → −75.91824 |

At 4 µs the degree-four coupled face changes are −21.16 and +15.48 mK.
With unchanged supports all changes vanish. The static trials agree
within 10⁻¹⁴ rad. A separate DOP853 integration in absolute SI coordinates
checks the first degree-three exposure within 10⁻¹⁰ rad using the same
matrices. The second window's feedback contribution reverses sign across
degrees. These synthetic calculations leave spatial convergence, richer
thermal modes, switch duration and the earlier probe signs unresolved.

四次反馈解在 4 µs 两面温度变化为 −21.16 和 +15.48 mK。保持原支承
则变化全零。静态试解相差小于 10⁻¹⁴ rad。共用矩阵，在绝对 SI 坐标
中另用 DOP853 复核三次首窗，差小于 10⁻¹⁰ rad。第二窗反馈贡献随
阶次反号。合成对照未解决空间收敛、高阶热模态、切换耗时和原探头
符号问题。

### Independent thickness order / 独立厚向阶次

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.bow_thickness
```

Retain the linear temperature hats and add Pj−P(j−2) for j=2…q on
the mapped thickness interval [−1,1]. They vanish at both faces.
Their derivatives (2j−1)P(j−1) give diagonal conduction entries
4(2j−1)kL²/H. Retain the full capacity and coupling. Bubble coefficients
start at zero. Read end_delta_K for the two faces and end_bubbles_K
for the additional coefficients. The initial linear profile and its
steady driving remain fixed as q changes.

Second window mean, coupled minus frozen, µrad / 第二窗反馈减冻结均值，微弧度

| Displacement p / 位移阶次 | q=1 | q=2 | q=4 | q=6 |
|---|---:|---:|---:|---:|
| 3 | −0.03446 | −0.11240 | +0.03578 | +0.03579 |
| 4 | +0.04783 | +0.02191 | +0.07755 | +0.07755 |
| 5 | +0.09384 | +0.05058 | +0.09102 | +0.09009 |

At p=3 only changing the temperature order can reverse the sign.
At q=6 the third window still has opposite signs for p=3 and p=4.
The temperature field is laterally uniform. This check cannot
settle a local probe response or the effect of a finite switch time.

在原线性温度基上增加两端为零的上述多项式，保留完整热容与耦合矩阵。
初始附加系数为零，线性温升和维持该温升的热驱动不变。end_delta_K
仍为两面温升变化，end_bubbles_K 为附加系数。位移三次时只改温度阶次
就能使第二窗反号。温度六次时第三窗在位移三次与四次下仍异号。面内
温度仍均匀，不能确定局部探头响应或有限切换时长的影响。

### Finite spring swaps / 有限时长的支承互换

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_ramp
PYTHONPATH=.:tests python -Werror -m unittest test_bow_ramp test_bow_transient test_guide_bow
```

Use the preceding synthetic plate at q=6. From zero time increase the
fraction f of the spring swap linearly from 0 to 1 over the specified
duration. Use K(t) = Kold + f ΔK, ΔK = Knew − Kold. Keep the heater,
sensor and exposure times fixed. With displacement u = u₀ + x and
temperature change y from the initial state, compute the energy change

    ΔE = (xᵀKold x + f uᵀΔK u + u′ᵀM u′ + yᵀC y/T₀)/2.

This includes the potential of the constant thermal preload. Integrate
the actuator power f′ uᵀΔK u/2 and losses given above. At zero duration
charge the entire jump at u₀. Each window reports cumulative joules from
the start, with balance_J = ΔE + loss − work. DOP853 splits at the ramp
end and each window boundary. Time, displacement change, velocity and
temperature change units are µs, 10 nm, 0.01 m/s and mK internally.

沿用上节合成板，温度阶次六。两面切向刚度从零时刻同时线性交换，
保持热驱动、测区和曝光时刻。上式中 x 和 y 相对初态，储能变化计入
恒定热预载势能。按上式积分执行器功率与前述耗散，瞬切用初始位移
计算全部跳变功。各窗末列出从零时刻累计的焦耳数，平衡残差为储能
变化加耗散减做功。DOP853 在坡端及窗边界分段，内部尺度如上。

| p | Duration µs / 时长 | Coupled − frozen, three windows µrad / 三窗反馈减冻结 | Coupled work µJ / 反馈总功 |
|---|---:|---|---:|
| 3 | 0 | −0.03308, +0.03579, +0.04491 | +0.56231 |
| 3 | 0.125 | +0.03754, +0.08778, +0.02658 | +0.04594 |
| 3 | 0.5 | +0.04396, +0.07961, +0.00772 | −0.05398 |
| 3 | 2 | +0.09092, +0.06783, +0.01323 | −0.09129 |
| 4 | 0 | −0.10734, +0.07755, −0.02610 | +0.56453 |
| 4 | 0.125 | −0.06101, +0.16823, −0.08311 | +0.07571 |
| 4 | 0.5 | −0.01821, +0.02127, −0.02185 | −0.03681 |
| 4 | 2 | +0.03752, +0.01972, −0.02206 | −0.07714 |

At both orders the actuator absorbs net energy at 0.5 and 2 µs. The
first window changes sign at different sampled durations. The last still
disagrees across orders. Maximum absolute balance residual was below
1.1e−15 J. All window means differed by less than 3e−16 rad from the
instantaneous matrix exponential at zero duration or from tightening
relative tolerance 1e−9 to 1e−10 at finite duration (absolute tolerance
0.001 times relative in scaled variables). These are numerical checks
on shared matrices. In-plane temperature variation, spatial convergence
and local probe signs remain open.

两种位移阶次下，0.5 和 2 微秒时执行器均净吸收能量。首窗在不同的
采样时长下转正，末窗仍随阶次反号。最大绝对平衡残差低于 1.1e−15 J。
瞬切与矩阵指数比较，有限切换将相对容差由 1e−9 收紧至 1e−10，缩放后
绝对容差取其千分之一。各窗均值差均小于 3e−16 rad。以上共用离散矩阵，
面内温度变化、空间收敛和原探头符号仍未解决。

### In-plane temperature modes / 面内温度模态

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_plane
PYTHONPATH=.:tests python -Werror -m unittest test_bow_plane test_bow_ramp test_bow_transient test_guide_bow
```

Keep the same maintained thermal profile and q=6. Multiply each
through-thickness shape by Pᵢ(x)Pⱼ(y) on the mapped square, with i and j
independently even through `lateral_degree` = 0, 2 or 4. Reflection symmetry
excludes odd temperature modes. Keep the sides insulated and include the
lateral conduction gradients. The two temperatures in `end_delta_K` are
changes in face means from the initial state. At positive lateral order
`end_center_delta_K` evaluates the same changes at the two face centers.
The frozen control has no temperature change.

An independent tensor assembly of the B, C and G blocks uses
∫PᵢPⱼ dx/2 = δᵢⱼ/(2i+1) and Pⱼ′ = Σ(2i+1)Pᵢ for i < j with j−i odd.
Compare each maximum absolute discrepancy with the largest absolute
entry of the reference block. Mechanical modes and physical model
remain shared.

保持原热驱动、厚向六次。面内两轴独立取不超过 0、2、4 阶的偶次
勒让德多项式，与各厚向温度基相乘。由反射对称性排除奇次温度项。
侧壁绝热，计入面内温度梯度导热。end_delta_K 是两面均温相对初始
的变化，面内阶次非零时另报两面中心变化 end_center_delta_K。冻结
对照温度变化为零。按上述正交和导数公式另算 B、C、G 各块，逐块
取最大绝对差除以参考块最大绝对元。共用力学基与物理模型。

Coupled minus frozen in µrad, in window order / 各窗反馈减冻结，微弧度

| p | Lateral / 面内 | Instant / 瞬切 | 0.5 µs | 2 µs |
|---|---:|---|---|---|
| 3 | 0 | −0.03308, +0.03579, +0.04491 | +0.04396, +0.07961, +0.00772 | +0.09092, +0.06783, +0.01323 |
| 3 | 2 | +0.17104, +0.34053, +0.31014 | +0.22758, +0.32920, +0.27395 | +0.24476, +0.27474, +0.26090 |
| 3 | 4 | +0.17104, +0.34053, +0.31016 | +0.22758, +0.32921, +0.27397 | +0.24476, +0.27474, +0.26091 |
| 4 | 0 | −0.10734, +0.07755, −0.02610 | −0.01821, +0.02127, −0.02185 | +0.03752, +0.01972, −0.02206 |
| 4 | 2 | +0.00933, +0.35324, +0.19702 | +0.20040, +0.22646, +0.20517 | +0.19494, +0.26694, +0.20518 |
| 4 | 4 | −0.00361, +0.35346, +0.18664 | +0.19852, +0.21288, +0.19984 | +0.19255, +0.25902, +0.19758 |

With lateral heat modes the third window is positive at both p. Yet at
p=4 the instantaneous swap's first window changes sign **twice**.
For the 0.5 µs swap at p=4 and lateral order 4, top center and top
mean change by +26.91 and +20.76 mK at 4 µs. Across this table relative
matrix discrepancies stay below 2.0e−15, instantaneous DOP853 and
exponential means differ by less than 3.1e−16 rad, and coupled balance
residuals are below 9.5e−16 J in magnitude. These synthetic checks
leave the spatial error, the original P1 reversal and probe signs open.

加入面内温度模态后，两档位移阶次的第三窗均为正。但位移四次瞬切
首窗随面内热阶次提高**两次反号**。位移和面内热均四次，切换历时
0.5 µs 时，4 µs 上表面中心和面均温变化分别为 +26.91 和 +20.76 mK。
各组矩阵相对差低于 2.0e−15，瞬切 DOP853 与矩阵指数均值差低于
3.1e−16 rad，反馈能量平衡残差绝对值低于 9.5e−16 J。仅合成计算，
空间误差、原 P1 反例及原探头符号仍未解决。

### Piecewise mechanical space / 分片力学空间

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_piecewise
PYTHONPATH=.:tests python -Werror -m unittest test_bow_piecewise
```

Keep the preceding synthetic spring swap, thermal orders (6 through the
thickness, 4 laterally) and DOP853 time integration. In
`benchmarks.bow_piecewise.study(space, duration_us)` an integer selects
the previous global displacement degree. A tuple gives the numbers of
uniform cells along x, y, z with continuous triquadratic displacement.
Reflection pairs share one unknown, with opposite signs for the vector
component normal to a symmetry plane. The two faces retain distinct
tangential and normal springs. The measurement still integrates the
quadratic weighting over the whole upper face.

保持上述合成切换、厚向六阶及面内四阶热场和 DOP853 时间积分。
`space` 为整数时取原全局位移阶数，为三元组时按 x、y、z 给出
等分格数，采用连续三向二次位移。对称点共享自由度，对称面法向分量
异号。两面各自的切向、法向弹簧保留，读数仍按原二次权重积分整个上表面。

The element calculation forms products of one-dimensional Gaussian
integrals on each cell. For test direction i and trial direction j the
elastic block combines λ∂ᵢv ∂ⱼu, μ∂ⱼv ∂ᵢu and δᵢⱼ μ∇v·∇u. The heat
capacity and conductivity still use the global polynomial identities
above. Embedding the global quadratic displacement by nodal evaluation
on 1×1×1 and 2×1×3 cells checks the mass, two stiffnesses, coupling and
sensor against the independent global assembly at thickness 0.7 mm.

逐格用一维高斯积分的乘积组装，位移分量 i、j 的弹性块见上式。
热容及导热仍按原正交关系求得。厚度取 0.7 mm，将全局二次位移按
节点取值嵌入 1×1×1 和 2×1×3 网格，对照原全局组装的质量、两组刚度、
耦合和测量行。

With 2×2×2 cells, the same number of mechanical unknowns as p=4 gives
the following coupled minus frozen readings. Both axes and thickness
have five nodes. The largest absolute balance residual over both
histories and all swaps is below 1.39e−15 J. At the instantaneous swap,
window 1 changes sign relative to the global p=4 value above. The
finite swaps keep a positive first window for both spaces. Neither
the balance check nor matching signs bound the continuum error.

2×2×2 网格各轴五个节点，力学未知数个数与全局四阶相同。
下列为反馈减冻结。两路历程所有切换的最大绝对能量残差小于
1.39e−15 J。瞬切首窗相对上表全局四阶反号，有限切换的首窗两者均正。
闭合及同号均不能界定连续体误差，原 P1 及探头仍未决。

| Switch / 切换 (µs) | 0–0.25 µs (µrad) | 0.25–1 µs (µrad) | 1–4 µs (µrad) |
|---|---:|---:|---:|
| 0 | +0.19104 | +0.22919 | +0.21820 |
| 0.5 | +0.22710 | +0.29585 | +0.17947 |
| 2 | +0.22434 | +0.26012 | +0.21151 |

### Matched nodes / 同节点异分片

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_orders
python -Werror -c 'from benchmarks.bow_piecewise import study; print(study(6,0.))'
```

Keep the instantaneous swap above. In `study(cells, duration_us, orders=(px,py,pz))`
choose local degrees 1–4 independently, with equispaced nodes within each
cell. Each row below uses seven nodes per axis (280 mechanical unknowns
after reflection). Degree two uses three cells and degree three uses two,
so the comparison moves the element boundaries at fixed nodes. The
thermal expansion, sensor and time integrator stay fixed. Units are µrad,
coupled minus frozen.

保持上述瞬切。各轴独立选一至四阶等距节点。下表每轴七节点，
对称约化后共 280 个力学未知数。二阶分三格，三阶分两格，节点不变而
分片边界改变。热胀、测量行、时间积分保持一致。读数为反馈减冻结，单位 µrad。

| x,y degree / 面内阶 | z degree / 厚向阶 | 0–0.25 µs | 0.25–1 µs | 1–4 µs |
|---:|---:|---:|---:|---:|
| 2 | 2 | +0.15455 | +0.27313 | +0.19474 |
| 2 | 3 | +0.13137 | +0.28654 | +0.18928 |
| 3 | 2 | +0.13909 | +0.30423 | +0.19151 |
| 3 | 3 | +0.12109 | +0.31176 | +0.18742 |
| 6 (global / 全局) | 6 | +0.22317 | +0.25895 | +0.20018 |

The final row uses the independent global Legendre basis with the same
dimension. All five first windows are positive, yet the global result
flips from −0.00361 µrad at degree four. These synthetic comparisons
do not settle the sign under further refinement or for a local gauge.

末行改用同维数的独立全局勒让德空间。五组首窗全正，但全局读数相对
四阶的 −0.00361 µrad 反号。合成对照仍无法确定继续加密或改用局部测区后的符号。

### Fixed square pairs / 固定双测区

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_patches
```

Measure normal displacement on two uniform 0.1 mm squares on the top
face of the 1 mm synthetic plate. In coordinates centered on the face,
the square centers are (0,0) and (d,0). For each time window take the
change from initial equilibrium, averaged over time and area. Multiply
the second minus first displacement by −L/d² where L is the plate width.
For a quadratic displacement a x² + b y² + c the equal area moments
cancel, giving −L a, the same reading as the original whole-face fit.
Higher spatial terms need not cancel. The code integrates on each
intersected cell in physical coordinates. The instantaneous switch uses
matrix exponentials, thermal orders 6/4 and all mechanical coordinates.

合成 1 mm 板顶面布置边长 0.1 mm 的两个均匀方形测区。以顶面中心为原点，
测区中心为 (0,0) 与 (d,0)。对各窗相对初始平衡态的法向位移变化取时间和
面积均值，以第二块减第一块并乘 −L/d²，L 为板宽。对二次场 a x² + b y² + c，
两测区相同的中心二阶矩抵消，得到与整面拟合相同的 −L a。高阶项可能保留。
按物理坐标逐格积分。瞬切采用矩阵指数、热阶 6/4 和全部力学自由度。

First window, coupled minus frozen (µrad) / 首窗反馈减冻结（µrad）

| Cells per axis / 每轴格数 | Degree / 阶次 | Whole / 整面 | d = 0.25 mm | d = 0.40 mm |
|---:|---:|---:|---:|---:|
| 1 | 4 | −0.00361 | +0.01302 | +0.02363 |
| 2 | 2 | +0.19104 | +0.48695 | +0.38683 |
| 3 | 2 | +0.15455 | −0.06307 | +0.12331 |
| 2 | 3 | +0.12109 | +0.11661 | +0.15269 |

On the three-cell quadratic mesh, the two separations give opposite
signs. At d = 0.25 mm a DOP853 check of all three windows on this mesh
differs by less than 1.76e−15 rad for each history. Changing the mesh
still changes the sign. Agreement at 0.40 mm gives no continuum bound.

三格二次网格两个间距反号。对该网格 d = 0.25 mm 的两路历程用 DOP853
复算，三窗差均小于 1.76e−15 rad。换网格仍变号，0.40 mm 的同号结果
也不足以界定连续体误差。

### From static patches to dynamic readings / 原静力测区的动态读数

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.bow_three
```

`benchmarks.bow_three.compare(case, spaces)` accepts a nominal
`guide_bow` case with `patches_m` and pairs (uniform cell count, order).
Use the same three physical rectangles through the instantaneous swap
and at both static equilibria. Divide twice the central reading minus
both outer readings by d. For square gauges and the symmetric displacement
here, multiply the preceding pair result by 2d/L to recover this
normalization. The synthetic transient retains the fixed density, damping,
thermal properties and heat orders 6/4 above. Neither a support schedule
nor uncertainty inputs are accepted here.

传入带 `patches_m` 的标称 `guide_bow` 算例及（各轴等分格数，阶次）对。
瞬切和前后静平衡均取相同物理矩形。中间读数的两倍减去左右读数再除以
中心距 d。对方形测区和本例对称位移，可将上节双测区读数乘 2d/L 换算。
合成瞬态沿用前文固定密度、阻尼、热物性和热阶 6/4，不接收支承时程和
不确定性输入。

First-window coupled minus frozen in µrad, dimensions in mm /
首窗反馈减冻结（µrad），尺寸单位 mm

| d | x width / 宽 | y width / 宽 | 1×Q4 | 2×Q2 | 3×Q2 | 2×Q3 |
|---:|---:|---:|---:|---:|---:|---:|
| .40 | .20 | .20 | +.02060 | +.27508 | +.11010 | +.12691 |
| .25 | .20 | .20 | +.00910 | +.19974 | −.01448 | +.07685 |
| .40 | .20 | 1.0 | +.00451 | +.13306 | +.08750 | +.08155 |

The single-cell quartic equilibrium readings agree with the installed
degree-four static trials within 5.1e−19 rad. The static error intervals
still include zero for the first two rows before and after the swap.
The full-width final interval is [−93.56, −53.68] µrad rounded outward.
These intervals apply to static equilibrium only. The second row changes
sign with the mechanical space during the first exposure.

单格四阶前后平衡读数与安装版静力四阶试解相差小于 5.1e−19 rad。
前两行的切换前后静力区间仍含零，末行全宽的切换后区间向外取整为
[−93.56, −53.68] µrad。区间只适用于静平衡。第二行首窗随力学空间反号。

### Independent heat cells / 独立热网格

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_heat_cells
PYTHONPATH=.:tests python -Werror -m unittest test_bow_heat_cells
```

Hold the preceding d = 0.25 mm, 0.2 mm square three-patch measurement
and instantaneous switch. Choose mechanical and thermal cell counts
independently. The heat elements are continuous tensor polynomials.
Integrate on a common subdivision containing all cell ends, using
one more Gauss point per axis than the larger local degree. Use the
same thermal expansion matrix in both directions. The lateral basis
starts with unity and continues with zero-mean even nodal modes. The
thickness basis starts with two linear ramps, then the interior nodal
functions. Thus the first two coordinates remain face means. In this
study `end_bubbles_K` gives the lateral means of interior nodal
deviations from the line connecting the face means.

固定上节 d = 0.25 mm、边长 0.2 mm 的三测区及瞬切条件。热网格与
力学网格独立等分。连续张量多项式热元在包含全部格界的共同细分上积分，
各轴高斯点数为两局部阶次的较大者加一。双向共用热胀耦合矩阵。面内取
常数和零均值偶对称节点基，厚向取两条直线和内部节点基，前两个坐标
仍是两面均温。本例 `end_bubbles_K` 为厚向内部节点相对两面均温连线的
面均偏差。

| Heat cells × degree / 热格数与阶次 | 3×Q2 mechanics / 力学 (µrad) | 2×Q3 mechanics / 力学 (µrad) |
|---|---:|---:|
| 1×Q4 | −0.02348 | +0.05961 |
| 2×Q2 | −0.02013 | +0.10596 |
| 3×Q2 | −0.01138 | +0.09412 |
| 2×Q3 | −0.01711 | +0.10043 |

The first-window feedback change still reverses with mechanical space
on all four heat grids. The single-cell heat case agrees with global
thermal orders 4/4 to within 9.2e−18 rad in all coupled windows and
1.0e−13 K in the end face means. These synthetic differences provide
no continuum bound.

四种热网格下，首窗反馈改变量均随力学空间反号。单格热场与原全局
热阶 4/4 对照，各反馈窗均值差小于 9.2e−18 rad，各窗末两面均温差
小于 1.0e−13 K。合成差值不能界定连续体误差。

### Installed tangential switch / 安装版切向刚度瞬切

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 os-physics examples/bow_switch.json --fields switch/feedback_rad,switch/coupled/windows
```

Add `switch` to a nominal `guide_bow` case without `history` or
`uncertainty`. The installed solver uses the global displacement
degree, the original top-face bow sensor or `patches_m`, and the
instantaneous model above. Every key in the example's switch is
required. Keep the applied heat source fixed at G θinitial, so the
linear profile is maintained at rest. All material constants are fixed.

给无 `history`、`uncertainty` 的标称 `guide_bow` 算例添加 `switch`。
安装版采用全局位移阶次、原顶面弓形测量或 `patches_m` 三矩形测量及
上文瞬切方程。示例中 switch 内各项均必填。热源固定为 G θinitial，
以便静止时维持初始线性剖面。材料常数固定。

| Input / 输入 | Meaning / 含义 |
|---|---|
| tangent_N_m3 | New bottom and top shear spring densities at time zero, ≥0 / 零时刻新下、上切向弹簧密度，非负 |
| density_kg_m3, capacity_J_m3_K | Positive density and volumetric heat capacity / 正密度、正体积热容 |
| conductivity_W_m_K, film_W_m2_K | Positive conductivity and nonnegative common conductance per face area, insulated sides / 正热导率、两面相同非负换热系数，侧壁绝热 |
| reference_K, mass_per_s | Positive absolute reference temperature for reciprocal coupling and nonnegative mass damping rate / 反馈用正绝对参考温度、非负质量比例阻尼率 |
| thermal_degree, lateral_degree | Positive thickness order and even lateral order ≥0 / 正厚向阶次、非负偶数面内阶次 |
| ends_us | Increasing positive endpoints of contiguous exposures starting at zero, µs / 自零开始的连续曝光窗递增正端点，微秒 |

`switch.coupled` and `switch.frozen` report relative mean changes from
the initial trial in rad, end face mean temperature changes in K
(bottom then top), work and deviation energies in J. `final_static_rad`
uses the new springs at the initial temperature profile. With zero
damping or insulated faces this need not be a long-time limit.
`feedback_rad` subtracts frozen from coupled. The synthetic example gives
+0.009105, +0.249475 and +0.164892 µrad. Top-level `bow_rad` bounds
the original static quantity only. For spatial sensitivity compare
the independent meshes above. Dense state exponentials become expensive
at high orders.

反馈和冻结两路分别给出相对初始试解的窗均变化（rad）、窗末下上表面
均温变化（K）、切换功与偏差能量（J）。`final_static_rad` 是新支承在
初始温度剖面下的静平衡。零阻尼或绝热时未必是长期极限。
`feedback_rad` 为反馈减冻结，合成例为 +0.009105、+0.249475、
+0.164892 µrad。顶层 `bow_rad` 只界定原静力读数。空间敏感性见上文
独立网格对照。高阶稠密状态矩阵指数开销大。

To avoid cancellation in short exposures, integrate the displacement
change from rest with constant imbalance (Kold−Knew)uinitial. Evaluate the
three-box centered difference by the finite even Taylor expansion of
the interpolating polynomial. Neither operation supplies a floating-point
error bound. 为减小短窗消减，直接积分初始静平衡后的位移变化，保留常量
不平衡力。三矩形中心差以插值多项式有限偶阶泰勒展开求值。两者均未提供
浮点误差界。

### Linear switching time / 线性切换历时

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python - <<'PY' | os-physics - --fields switch/feedback_rad,switch/coupled/windows/2/balance_J
import json
from pathlib import Path
case = json.loads(Path("examples/bow_switch.json").read_text())
case["switch"]["duration_us"] = .5
print(json.dumps(case))
PY
```

Set optional `switch.duration_us` to a positive value to vary both
tangential spring densities linearly from their original to their new
values. Hold the latter after the ramp. Omit it or use zero for the
instantaneous solution. For a finite duration DOP853 stops at each
exposure end and at the end of the ramp if reached. Optional `rtol`
defaults to 1e−9 and must lie in [100 binary64 eps, 1). Absolute
tolerance is 0.001 times this value for states in units of 10 nm,
0.01 m/s, mK, µrad µs and µJ. The tolerances control the integrator
locally. Check sensitivity to tighter values.

可选 `switch.duration_us` 为正时，两面切向弹簧密度从原值线性过渡到
新值并保持。省略或取零时瞬切。有限历时采用 DOP853，在各窗末和经过
切换终点时分段。可选 `rtol` 默认 1e−9，范围见上。绝对容差为其千分
之一，状态单位分别为 10 nm、0.01 m/s、mK、µrad µs 和 µJ。容差只控制
局部积分，应收紧后对照。

For a ramp, the energy fields are cumulative at each window end.
`work_J` integrates ½uᵀK′u, `dissipation_J` integrates damping and
thermal losses. `balance_J` is `stored_change_J` plus loss minus work,
all relative to initial equilibrium with constant preload. The angular
and optional thermal means reset per window. The final static reading always
uses the target springs, even if the ramp outlasts all exposures.

有限历时逐窗末输出自初始平衡起算的累计能量。功为 ½uᵀK′u 的积分，
耗散含阻尼和热损耗。平衡残差为含恒定预载的储能变化加耗散再减功。
角度与可选温度均值按窗重新积分。即使最后一窗结束时还在切换，末静平衡读数
也采用目标刚度。

At 0.5 and 2 µs the example's first feedback changes are +0.07359
and +0.08279 µrad. Tightening `rtol` to 1e−10 changes all three feedback
readings by less than 4.7e−17 rad in both cases. The largest absolute
energy imbalance is below 4.23e−18 J. These are synthetic comparisons
on one space. 合成例 0.5 和 2 µs 的首窗反馈差分别为 +0.07359 与
+0.08279 µrad。收紧至 1e−10 后三窗变化均小于 4.7e−17 rad，能量
残差绝对值低于 4.23e−18 J。仅对同一离散空间成立。

### Does the sign persist during a ramp? / 切换过程中符号一致吗？

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.bow_grid_ramp`.
The synthetic benchmark reverses the tangential spring pair linearly.
It keeps the 0.25/0.2/0.2 mm patch geometry, initial linear temperature
and material constants of the previous example. Each column gives
coupled minus frozen in µrad over 0–0.25 µs, entirely within the ramp.
Cell counts are per axis, with continuous tensor polynomials in each cell.

合成对照保持上例的三测区、线性初温和材料常数，两面切向刚度线性交换。
格数为每轴格数，格内张量多项式跨格连续。下表为切换中首窗
0 至 0.25 µs 的反馈减冻结，单位 µrad。

| Mechanics / 力学 | Heat / 温度 | 0.5 µs ramp / 历时 | 2 µs ramp / 历时 |
|---|---|---:|---:|
| 3 Q2 | 3 Q2 | +0.11223 | +0.10042 |
| 3 Q2 | 2 Q3 | +0.11256 | +0.10107 |
| 2 Q3 | 3 Q2 | +0.12202 | +0.10229 |
| 2 Q3 | 2 Q3 | +0.12222 | +0.10235 |

All eight shifts are positive. The 3 Q2 mechanical step gave a negative
shift. The largest absolute energy imbalance here is below 2.75e−19 J.
The single-space results above are smaller. Agreement in sign here
leaves the continuum sign and the interval of shorter ramps open.

八组均为正，三格 Q2 力学瞬切时为负。能量残差绝对值均小于
2.75e−19 J。上文单格全局空间读数较小。连续体符号和更短历时
范围仍待核验。

### Material changes at fixed sensor locations / 测区固定时的材料变化

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.bow_properties`
uses two Q2 mechanical and three Q1 thermal cells per axis.
Keep the three rectangles fixed, the 0.5 µs ramp and the 0–0.25 µs
exposure. Change only one quantity at a time. These synthetic trials
are sensitive to discretization. The two columns in µrad give the
coupled change from rest and its difference from the frozen result.

每轴力学两格 Q2、温度三格 Q1。固定上述三矩形、0.5 µs 切换历时
和 0 至 0.25 µs 曝光。每次只改一项。以下合成试算仍依赖网格。
两列分别为反馈下相对初态的变化和反馈减冻结，单位 µrad。

| Change / 单项改变 | Coupled / 反馈 | Difference / 差值 |
|---|---:|---:|
| None / 原值 | −20.88563 | +0.13225 |
| Thickness / 厚度 0.9 mm | −21.99975 | +0.14413 |
| Young's modulus / 杨氏模量 77 GPa | −20.31365 | +0.13958 |
| Density / 密度 2970 kg/m³ | −21.21477 | +0.14694 |
| Heat capacity / 体积热容 2.64 MJ/(m³ K) | −20.89750 | +0.12038 |

`benchmarks.bow_grid_ramp.study` accepts density, volumetric heat
capacity, conductivity, film, mass damping and reference temperature
with the SI keywords of `switch`. It takes a static case and reverses
the two shear springs. A separate similarity check multiplies
lengths, times, modulus, expansion coefficient, imposed temperature
changes and absolute reference by s,t,e,b,c,d. Multiply spring density
by e/s, density by e(t/s)² and damping rate by 1/t. With h = eb²d,
multiply heat capacity by h, conductivity by hs²/t and film by hs/t.
The angles scale by bc, thermal responses by c and energies by es³(bc)².

该函数接收静态工况，交换上下切向刚度，密度、体积热容、热导率、
换热系数、质量阻尼率与参考温度沿用 `switch` 的 SI 参数名。
独立相似性核验将长度、时间、模量、膨胀系数、初始温差及绝对参考
温度依次乘以 s,t,e,b,c,d。弹簧密度、密度和阻尼率依次乘以
e/s、e(t/s)² 和 1/t。记 h = eb²d，热容、热导率和换热系数依次
乘以 h、hs²/t 和 hs/t。角度、温升与能量的比例应为 bc、c 和 es³(bc)²。

### Very close rectangles / 极小间距矩形

`PYTHONPATH=.:tests python -Werror -m unittest test_bow_patch_rows`
checks the piecewise three-rectangle sensor. With a 1 m face, 0.2 m
rectangle width and d = 1e−11 m, a prescribed top displacement
u = x²/(1 m) must yield −2e−11 rad. Direct binary64 quadrature and
subtraction on three Q2 cells previously gave zero, and on two Q3
cells even gave +8.87e−7 rad in one run. The nodal sensor in
`benchmarks.bow_three` now integrates each Lagrange polynomial with
rational endpoints from the round-trip decimal dimensions. It folds
reflection pairs, subtracts and divides by d before converting to
binary64. The subsequent field contraction and solve remain floating
point. The global Legendre switch retains its separate Taylor formula.

面宽 1 m、测区宽 0.2 m、半间距 d = 1e−11 m 时，顶面位移
u = x²/(1 m) 的解析读数为 −2e−11 rad。一次旧浮点求积相减
在三格 Q2 得零，两格 Q3 甚至为 +8.87e−7 rad。三矩形分片
节点观测行现按输入可往返的十进制尺寸转为有理数，逐格积分
拉格朗日基函数，合并镜像点、相减并除以 d 后才转双精度。
后续场点积和求解仍有浮点误差，全局勒让德切换仍用独立泰勒式。

### Installed independent grids / 安装版独立网格

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python - <<'PY' | os-physics - --fields switch/grid,switch/feedback_rad,switch/coupled/windows/0/balance_J
import json
from pathlib import Path
case = json.loads(Path("examples/bow_switch.json").read_text())
s = case["switch"]
del s["thermal_degree"], s["lateral_degree"]
s.update(grid=dict(cells=2, order=2, heat_cells=3, heat_order=1),
         duration_us=.5, ends_us=[.25])
print(json.dumps(case))
PY
```

Replace both global thermal orders by `switch.grid`. Specify positive
integer counts per axis for displacement and temperature (`cells`,
`heat_cells`) and integer polynomial degrees 1–4 (`order`, `heat_order`).
Each scalar applies on all axes. An xyz triple sets individual axes.
Integrate the coupling over common subcells and use its transpose
for feedback. The top-level `degree` still determines the original
static estimate. The switch has its own initial and final static trials.
Compare the grids with the same sensor and material inputs.

用 `switch.grid` 替换原两个全局温度阶次。位移和温度分别用
`cells`、`heat_cells` 指定每轴正整数格数，用 `order`、`heat_order`
指定 1 至 4 阶多项式。每项标量用于三轴，也可按 xyz 顺序传入三个值。在共同子格上
积分耦合项，反馈使用其转置。顶层 `degree` 仍控制原静力估计，
切换有自己的初末静力试解。网格比较时保持测区和材料输入相同。

Use zero or omitted duration for the instantaneous switch. A positive
duration interpolates to both specified target stiffnesses. The grid
reports end face means in `end_delta_K`, omitting the global Legendre
center and bubble diagnostics. Dense operators limit practical grid
sizes. The synthetic command gives +0.13225 µrad and a balance residual
near −1.2e−18 J on this grid. It gives no spatial error guarantee.

省略历时或取零为瞬切，正历时按指定两面目标刚度线性切换。
网格模式以 `end_delta_K` 输出窗末两面均温变化，不输出全局勒让德
中心值或气泡系数。稠密算子限制实际规模。上述合成例在此网格
得到 +0.13225 µrad，平衡残差约 −1.2e−18 J，未给出空间误差界。

### Vary only thickness resolution / 只改变厚度分辨率

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.bow_axis_switch`
keeps one cell in x and y for each field. Use `cells=[1,1,n]`
and `heat_cells=[1,1,m]`. Keep displacement Q3 and temperature Q2
on each axis. Use the three rectangles, 0.5 µs ramp and first 0.25 µs
exposure above. Values are coupled minus frozen, µrad.

两场在 x、y 均保持单格。位移用 Q3 和 `cells=[1,1,n]`，
温度用 Q2 和 `heat_cells=[1,1,m]`。固定上述三矩形、0.5 µs 切换
和 0 至 0.25 µs 曝光。表内为反馈减冻结，单位 µrad。

| n | m=1 | m=2 | m=3 |
|---|---:|---:|---:|
| 1 | +0.10904 | +0.12851 | +0.12899 |
| 2 | +0.10836 | +0.11410 | +0.11403 |
| 3 | +0.10760 | +0.11276 | +0.11250 |

At n=1, adding the third thermal layer increases the shift. At n=2
and 3 it decreases it. These synthetic changes depend on the other
field's resolution and leave in-plane discretization untested.
当 n=1，增加第三个温度格使差值增大，而 n=2 和 3 时减小。
单场加密的影响依赖另一场分辨率，本组合成对照未加密面内网格。

### Temperature on the displacement rectangles / 位移测区上的温度

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python - <<'PY' | os-physics - --fields switch/coupled/windows/0,switch/feedback_rad
import json
from pathlib import Path
case = json.loads(Path("examples/bow_switch.json").read_text())
s = case["switch"]
del s["thermal_degree"], s["lateral_degree"]
s.update(grid=dict(cells=[1,1,2], order=3, heat_cells=[1,1,3], heat_order=2),
         duration_us=.5, ends_us=[.25], patch_temperature=True)
print(json.dumps(case))
PY
```

For cases with `patches_m`, enable `switch.patch_temperature` to
read `end_patch_delta_K` at each exposure end. Each entry is an
area-mean change from the initial temperature in K on the bottom and
top faces, in that order. `center` uses the central rectangle and
`outer` applies to either lateral rectangle by symmetry. Both grids
and global polynomial modes support instantaneous and linear switches.
There is no sensor lag or loading in this diagnostic.

给定 `patches_m` 后可启用 `switch.patch_temperature`，在每个窗末
读出 `end_patch_delta_K`。各项按下、上表面顺序给出相对初温的面均变化，
单位 K。`center` 对应中央矩形，`outer` 对应镜像相同的任一外侧矩形。
独立网格及全局多项式均可用，支持瞬切和线性切换，诊断不计测温滞后
或传感器热负载。

In the synthetic example the top mean rises by 19.85 mK, the central
rectangle by 25.89 mK and either outer rectangle by 23.49 mK.
The 0.11403 µrad feedback shift averages over the preceding window.
These temperature changes are end values on one discretization.
上例顶面平均升高 19.85 mK，中央矩形升高 25.89 mK，外侧升高
23.49 mK。反馈差 0.11403 µrad 为窗均值，合成温升为单一离散空间
上的窗末值。

The same command also returns `mean_patch_delta_K`, the area and time
average relative to the initial temperature over each displacement
exposure. For a step, add rows to the matrix exponential that integrate
the face signals in mK µs. For a ramp use the same rows in the ODE,
resetting integrals at window boundaries, even when the switch ends
inside a window. These extra coordinates can affect adaptive time steps
and floating-point rounding. The example gives +22.56 and +20.28 mK
on the central and outer upper rectangles over the first 0.25 µs.

同一命令还输出 `mean_patch_delta_K`，按位移曝光窗计算相对初温的
面积及时间平均变化。瞬切在矩阵指数中增设积分行，线性切换在常微分
方程中积分同一组面信号，单位 mK µs。仅窗界清零，窗内切换结束时
保留积分。额外坐标可能改变自适应时间步与浮点舍入。上述合成例
首窗 0.25 µs 的中央和外侧上表面分别为 +22.56 与 +20.28 mK。

### Which temperature variation drives feedback? / 哪部分温升改变倾角？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_feedback_terms
python -m benchmarks.bow_feedback_terms --emit 2 2 | os-physics - --fields switch/coupled/windows/0/feedback_terms_rad,switch/feedback_rad
```

For a positive switch duration set `switch.split_feedback=true` on either
thermal basis. Each coupled window reports three mean angular contributions
in radians. At every instant split the coupled temperature change into
the linear interpolant of the two whole-face means (`face_linear`),
the residual cross-section mean profile (`interior`), and departures
from each cross-section mean (`lateral`). For each part θ solve
M q″ + D q′ + K(t) q = B θ from zero initial displacement and velocity
with the same ramp and damping. Carry all three states through window
boundaries, resetting only their exposure integrals. The three readings
sum to coupled minus frozen up to integration and rounding error.
They share one thermal history. Changing the thermal model requires
solving it again. Extra states can change adaptive time steps.

正历时切换时，两类温度基均可开启 `switch.split_feedback=true`。
每个耦合窗给出三项窗均倾角，单位 rad。将每一时刻的耦合温度变化分成
上下整面均值沿厚度的线性插值、截面均温与该插值之差、截面内相对均温的
横向变化。每项分别驱动相同刚度历程及阻尼的力学方程，从零位移和零速度
起算。跨窗保留三组响应状态，仅重置各自的曝光积分。除积分及舍入误差外，
三项之和等于反馈减冻结。三项共用一次温度历程，改变热模型需重新求解。
附加状态可影响自适应步长。

For the same 0.5 µs synthetic ramp and first 0.25 µs exposure use
Q3 displacement on n×n×2 cells and Q2 heat on m×m×3. Angles below
are in µrad. ΔT is the upper center minus outer exposure mean in mK.
固定上述合成切换与首窗，位移 Q3 用 n×n×2 格，温度 Q2 用 m×m×3 格。
表中角度单位 µrad，ΔT 为顶面中央减外侧的窗均温差，单位 mK。

| n | m | Face / 面均线性 | Interior / 厚度余项 | Lateral / 横向 | Sum / 合计 | ΔT |
|---|---|---:|---:|---:|---:|---:|
| 1 | 1 | −0.12325 | +0.11974 | +0.11753 | +0.11403 | +2.273 |
| 1 | 2 | −0.12325 | +0.11974 | +0.11753 | +0.11403 | +2.275 |
| 2 | 1 | −0.04680 | +0.06049 | +0.16659 | +0.18028 | +2.263 |
| 2 | 2 | −0.04680 | +0.06051 | +0.10951 | +0.12322 | −1.242 |

At n=2, refining heat reverses ΔT while the total angular feedback
stays positive. The lateral term changes by −0.05708 µrad. The largest
absolute discrepancy between the unrounded sum and `feedback_rad` is
below 9e−18 rad. This checks superposition only. Spatial error remains
open. n=2 时热网格加密让 ΔT 反号，反馈总角仍为正。横向项改变
−0.05708 µrad。未取整三项之和与 `feedback_rad` 的最大绝对差小于
9e−18 rad，仅核验线性叠加，空间误差未定。

### Which lateral axis reverses the thermometer contrast? / 哪一轴加密会改变温差方向？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.bow_heat_axes
python -m benchmarks.bow_heat_axes --emit 2 1 | os-physics - --fields switch/coupled/windows/2/mean_patch_delta_K
```

Keep the Q3 displacement grid at 2×2×2 and the Q2 thermal depth at
three cells. Vary only the heat cell counts along the sensor baseline
(x) and across it (y). Each run carries the state through the two halves
of the ramp into a held-out 0.50–0.75 µs exposure at fixed stiffness.
The first three rows of each numerical record refer to consecutive
0.25 µs exposures. ΔT is the top center minus outer mean (mK), and
F is coupled minus frozen (µrad). The last JSON line reports changes
in SI units for x alone, y alone and the mixed difference
f(2,2) − f(1,2) − f(2,1) + f(1,1), including the lateral angular term.

位移固定为 Q3 2×2×2，温度 Q2 厚度三格，仅改变测区连线方向 x 和垂直于
连线的面内方向 y 热网格。每次计算连续经过刚度切换的两个半程，保留状态
进入刚度固定后的 0.50–0.75 µs 留出窗。ΔT 是顶面中央减外侧窗均温差
(mK)，F 是耦合减冻结的窗均角 (µrad)。末行 JSON 以 SI 单位分别给出
仅加密 x、仅加密 y 的变化与上述混合差分，也适用于横向角度项。

| mx | my | ΔT 0–0.25 µs | ΔT 0.25–0.50 µs | ΔT 0.50–0.75 µs | F 0–0.25 µs | F 0.25–0.50 µs | F 0.50–0.75 µs |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | 1 | +2.263 | +2.200 | +2.291 | +0.18028 | +0.24232 | +0.25794 |
| 2 | 1 | -1.249 | -1.307 | -0.963 | +0.12377 | +0.17957 | +0.20026 |
| 1 | 2 | +2.138 | +2.095 | +2.205 | +0.17789 | +0.23703 | +0.25058 |
| 2 | 2 | -1.242 | -1.341 | -0.925 | +0.12322 | +0.17515 | +0.19387 |

In all three exposures, x refinement alone reverses ΔT, while F remains
positive on every grid. In the holdout the y effect on ΔT changes from
−0.086 to +0.038 mK after x refinement. The +0.124 mK mixed difference
matters even for its sign. Across the twelve readings, absolute angular
closure and coupled energy residuals stay below 1.1e−16 rad and 6.1e−19 J.
These synthetic checks leave spatial accuracy and the continuum sign open.

三窗仅加密 x 即使温差反号，反馈角始终为正。留出窗中，加密 x 前后，
加密 y 的温差效应从 −0.086 变为 +0.038 mK，混合项 +0.124 mK 足以
改变其符号。十二组读数的角度叠加与耦合能量残差绝对值分别低于
1.1e−16 rad 和 6.1e−19 J。合成对照，空间精度和连续体符号仍未确定。

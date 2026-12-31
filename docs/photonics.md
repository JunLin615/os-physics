# Beam to heat / 光束到热源

With OS Physics installed, run from its checkout. The optional first
command uses a separate read-only OS Photonics checkout and Node.
The verified [Photonics revision](https://github.com/JunLin615/os-photonics/tree/5e0d0d3a733a1bc69dbb1a4739cb42f4144f4efa)
ran with Node 24.22.3. No optical engine is needed to rerun saved output.

```sh
node ../os-photonics/os_photonics/cli.cjs < studies/beam.json > beam-result.json
os-physics --beam beam-result.json examples/assembly.json --fields temperature_K,balance_W,projection
```

Use `--beam -` for a pipeline. Python callers use
`os_physics.solve(os_physics.photonics.with_beam(case, calculation))`
after importing the submodule. This replaces absorption, retains beam
inputs in metadata, checks band coverage and watt ledgers (default 1e-10 W),
and checks centroid agreement (1 nm). Python callers can change tolerance_W
and tolerance_m. Assembly checks projection separately. Use identical bench
axes and origins, here +z into the material, +x along the point separation,
right-handed axes. Absorption in the finite film is collapsed to z = 0.

This synthetic 532 nm beam has 1 W incident. Reflection, transmission and
finite-film absorption are 0.130179, 0.484981 and 0.384840 W. Both points
are covered with zero projection distance. The absorption centroid is
x = 0.797678 mm. The one-cell balance check gives 341.509 K at node 1.
Do not use point-source temperatures to size hardware. See [assembly](assembly.md).

本仓目录下先用独立 Photonics 检出目录生成结果，也可直接读保存的结果。
--beam 替换装配输入中的吸收功率，核对各波段覆盖、功率收支与质心。右手
bench 坐标共同原点，+z 指向材料内部，+x 沿两点连线。薄膜吸收压缩到表面。
合成输入 1 W 中约 0.384840 W 被膜层吸收，两点均完全覆盖。此单元只检验
接口和功率守恒，点热源温度不能用于设备选型。

## Steady optical feedback / 稳态光热反馈

The optional `os_physics.feedback.iterate` accepts a batch optical callback.
With [Photonics 5f10640](https://github.com/JunLin615/os-photonics/tree/5f106407b2d78f96c9f4c89e22535d6ca9d3f9a0)
available on PYTHONPATH and Physics installed, run

```sh
python -m os_physics.feedback examples/assembly.json studies/beam.json studies/feedback.json
python benchmarks/feedback.py
```

Each ray uses one local film temperature. The complex index [n,k] changes
linearly from reference_K with user-supplied dn_per_K and dk_per_K within
range_K. Each step checks optical power, solves steady thermal and static
fields, samples the surface and relaxes temperatures. trace reports the
unrelaxed maximum temperature difference and thermal watt balance.
Lack of convergence, missing coverage and out-of-range temperatures fail.
The default stopping tolerance is 1e-7 K. Test other initial conditions and
refinement before extrapolating. No guarantee of uniqueness. The patch
locations, normals, layer thicknesses and beam directions remain fixed.
There is no lateral optical coupling between patches.

The second command fixes the z datum at the sink and the two off-axis face
vertices. It uses quadratic mechanics and a separate normal-incidence 600 nm
probe. Synthetic absorption changes from 0.384840 to 0.420602 W. The first
sample moves −0.351716 µm along z, giving an unwrapped −7.36632 rad reflection
phase contribution checked against 4π dz/λ. These point-load numbers are
for interface verification only. The single-cell restraint choice matters.

可选模块按每个采样点的温度更新复折射率 [n,k]，系数限给定温区内使用。
每步先核对光功率，再求稳态导热、热弹性位移和表面温度。松弛迭代默认
要求更新前最大温差不超过 1e-7 K。未收敛或超出温区时终止。固定照明位置、
法线、入射方向和膜厚，未考虑横向光学耦合或多解。第二条命令改变位移约束并
用二次单元计算另一束 600 nm 探针的反射相移。首点 z 位移约 −0.352 µm，
对应未折叠相移约 −7.37 rad。单元点载仅用于接口测试，全部为合成输入。

### Fixed nonparallel faces · 不平行固定面

With read-only [Photonics 7d4a079](https://github.com/JunLin615/os-photonics/tree/7d4a079)
on PYTHONPATH run `python benchmarks/angled_feedback.py`. In iterate or the
CLI law JSON give target_normals (outward), incident_directions (toward
the surface) and max_angle_deg together. Use one unit vector of each kind
per ray in bench axes and omit ray angle_deg. Incidence is acos(−n·d).
The supplied optical normal selects compatible wound faces for both heat
and temperature sampling via the [transfer](transfer.md) angle limit.
Polarization s/p refers to each local plane of incidence. Give integrated
watts per ray, without a second cosine correction. Each returned incident
power must agree within 1e−10 W. Surface output adds local_angle_deg and
incident_directions. The legacy thermo probe assumes parallel bench-z
patches and should not be applied directly to this result.

Synthetic perpendicular faces at 0° and 53.1301° gave 0.434410670 W,
thermal imbalance 1.50e−15 W and maximum update 6.27e−8 K. The optical
normals are fixed, independent of deformation. Users supply intersections,
winding and illumination. No ray tracing, visibility or polarization transport.

运行上述脚本可复核两垂直面光热反馈。材料律另给逐光线外法向 target_normals、
指向面的单位入射方向 incident_directions 和法向筛选角上限 max_angle_deg。
均用 bench 坐标，删去光线的 angle_deg。由负点积求入射角，s/p 取各自入射面，
输入已积分瓦数。加热与读温采用相同法向筛选。两面合计吸收 0.434410670 W，
均为合成对照。光线交点、法向和照明保持固定，未模拟遮挡或偏振传输。
仅适用于平行面的原 thermo 探针不可直接用于此结果。

### Ray audit · 逐光线核对

With input rays, `metadata/optical_audit` reports scope rays, count and
maximum point error in metres. The adapter checks heat points in input
order, bounds each integrated absorption by incident watts and independently
sums incident and absorbed watts per band. A single-band callback can omit
ray labels. These checks detect swapped bands even if total power and
centroid agree. An older calculation without input rays returns scope
aggregate and cannot establish those correspondences. For multiple rays
in one band, these checks alone cannot establish the optical response of
each ray. Retain the optical model and recompute as needed.

有入射光线时，按顺序比对热源位置、逐点吸收上界及各波段入射和吸收合计，
在 metadata/optical_audit 报告数量和最大位置误差。旧输入缺光线则标为
aggregate，仅能核对汇总信息。同波段多条光线的逐点光学响应仍须独立复算。

[Optical quadrature × thermoelastic mesh · 光热力双因素复算](spatial_budget.md)

## Volume absorption · 体吸收

With Physics installed, run the saved synthetic control offline or pipe a
new result from [Photonics](https://github.com/JunLin615/os-photonics/tree/2888d5106546c0d2e40797fa5423d370e2b8a925)
(Node 24.22.3). The example retains the sender input, output and revision.

```sh
os-physics examples/voxel.json
python benchmarks/voxel_depth.py
node ../photonics/os_photonics/cli.cjs < studies/voxelheat.json | python benchmarks/voxel_depth.py - --emit | os-physics - --fields projection,balance_W
```

Pass the full voxelheat calculation to kind voxel with mesh_frame bench,
nodes_m and tetrahedra. In assembly use absorption={"calculation":...}
and triangles=[] for steady or scaled transient loading. Both volume_only
and projected use the original volume. Unresolved status is rejected.
Keep identical right-handed bench origins and axes. The sender supplies
three full cube edges in metres, cell centres, integrated W and uniform
W/m³. No area or cosine factor is applied.

For each intersection of a cube with a linear tetrahedron, enumerate
feasible triples of boundary planes, triangulate the convex hull and
integrate affine shape functions by sub-tetrahedron centroids. coverage is
the fraction by volume for each source, including dark cells. Partial
coverage leaves unmapped_W unassigned. Assembly requires every fraction
within 1e−9 of unity. moment_error_W_m compares nodal and covered first
moments about the bench origin. Compare covered_moment_W_m with
source_moment_W_m separately for clipping. Use nearby origins. Slivers
below 1e−11 cell widths may be lost. Pairwise overlap checks within each
cube (threshold 1e−10 cell volumes) suit modest meshes, and do not verify
the full mesh away from the source.

The two 20 nm cubes give 3.87721563 pW at z = 6.873747 nm. With the
bottom at z = −10 nm held at 300 K, insulated sides and top, k = 1 W/(m K),
the 1D top rise is sum(P_i times distance from bottom)/(k area).
The benchmark reports the top area mean rise and worst nodal error.
For n=1,2,4 the mean matches 163.558 µK while peak errors are 9.95,
3.64 and 1.19 µK. The dimensions test unit conversion. Continuum
conduction and bulk properties at this scale are unvalidated.

上例既能离线复算，也能读取指定 Photonics 提交的完整合成结果。voxel
及装配均使用原始三维体源，保留统一右手 bench 米制坐标、完整边向量、
格心、逐格瓦数和均匀功率密度。逐格与线性四面体求交，在交集内积分
形函数。coverage 为各格体积覆盖率，未覆盖功率不重分配。装配要求含
零功率格在内均完整覆盖（容差 1e−9），传入 absorption={"calculation":...}
和空 triangles。分别核对裁剪前后及节点分配的一阶矩（W·m）。
局部重叠检查仅限热源内，适合小网格。宜选近原点，极薄交集可能丢失。
底面定温、其余绝热，顶面平均温升与一维解析值相合时，局部节点仍有
微开尔文量级误差。纳米尺度仅检验单位与映射，连续介质假设未经实测。

### Rotated volume · 旋转体源

```sh
os-physics examples/voxel_rotated.json --fields optical_audit,coverage,mapped_centroid_m,moment_error_W_m
python -c 'import json; print(json.dumps(json.load(open("examples/voxel_rotated.json"))["calculation"]["input"]))' | node ../photonics/os_photonics/cli.cjs
```

Same sender revision, iterative solver, translated optical origin and
rotated local z along (−0.8,0,0.6). The sheet would discard 9.874 nm
along that axis. On a separate bench-aligned mesh the volume centroid
is (992.701003, 2002, 3006.724248) nm. The receiver checks solver status,
extinction minus scattering minus absorption and watt conversion of the
reported cross-section residual. At zero irradiance only the sender can
check the original cross sections. Keep the optical input for independent
recomputation. Aggregate checks cannot identify all cell-wise errors.

同一提交的迭代解使用平移并旋转的局部坐标，投影至平面将丢失沿局部 z
的 9.874 nm。接收端查验求解状态、消光减散射与吸收的差、截面残差
折算瓦数。零辐照度下需依赖发送端检查截面，汇总检查无法排除所有逐格错误。

### Combined surface and volume heating / 表面与体吸收叠加

```sh
python benchmarks/hybrid_heat.py --n 2
python benchmarks/hybrid_heat.py --emit | os-physics - --fields source_W,balance_W
```

Offline pair [Photonics](https://github.com/JunLin615/os-photonics/tree/2888d5106546c0d2e40797fa5423d370e2b8a925)
(saved examples/voxel.json) and [Physics](https://github.com/JunLin615/os-physics/tree/de8adf00edf481b416cf9b717c989cdf4972402e).
Superpose an independent 1 pW synthetic heater on the 20 nm square at
bench z = 30 nm. Its y then x edge vectors point the source normal down.
The external heater adds 100 µK at the top, separate from the optical
ledger. For n=1,2, both voxel fractions differ from unity by less than
2e−15, volume first moment component errors stay below 2e−35 W m, and
unmapped surface power below 8e−29 W. Combined nodal power differs from
4.8772156343 pW (unrounded inputs) by less than 1e−27 W. Steady balance
error is below 6e−21 W. Mean rise agrees with 263.557886 µK within 1e−12 K
using the unrounded formula, while peak nodal errors are 9.95 and 3.64 µK.
This checks source transfer and the discrete calculation only. Bulk Fourier
conduction at these lengths has no experimental validation here.

使用上列提交对和仓内保存的体吸收结果。bench 坐标系顶面 z=30 nm 另加独立
1 pW 合成加热器，边向量先 y 后 x，法向朝下，额外温升 100 µK 不计入光学能账。
两种剖分体覆盖率距 1 小于 2e−15，表面漏映射小于 8e−29 W，总节点功率误差
小于 1e−27 W。平均温升约 263.558 µK，最大节点误差由 9.95 降至 3.64 µK。
仅核查映射与数值解，此尺度的体材料导热假设未经实测。

### Pulse train / 脉冲列

Use a clean [Photonics checkout](https://github.com/JunLin615/os-photonics/tree/8ffd619966f343b75bb95bbc871811e800daa81c)
at 8ffd619966f343b75bb95bbc871811e800daa81c with Node 18+ and installed Physics.

```sh
python benchmarks/pulse_energy.py ../photonics
python benchmarks/pulse_energy.py ../photonics --emit | os-physics - --fields history_K,intervals,metadata/pulse/interval_layer_J
```

Call `os_physics.photonics.with_pulse(case, calculation, width_m=..., counts=...,
layer_nodes=..., source=..., tolerance_J_m=...)` with a pulse or polarpulse CLI
calculation. List one node per layer from entrance to exit. Repeated nodes
collect several layers. Each interval gets constant extra power equal to
layer_J_m × invariant width × pulse count / elapsed seconds. Keep baseline
power_W independent. The adapter rejects existing extra power, unresolved
flux and energy imbalance. Small negative roundoff within caller tolerance
is set to zero. Review raw energies, spectral inputs and warnings in
metadata/pulse. Supply complete absorption into the modeled thermal mass.
This lumped interface makes no spatial projection or ultrafast prediction.

Synthetic 600 nm normal incidence, x polarized, +z through 140 and 90 nm
films, width 3 mm along y. Both layers feed one 0.002 J/K node coupled to
300 K by 0.004 W/K. Counts 200000, 250000, 0 over 0.2, 0.5, 1 s give
4.825944, 2.412972, 0 mW. Compare each endpoint against
T_eq + (T_start − T_eq) exp(−G Δt/C), T_eq = 300 K + P/G.
The scalar control uses the same polarization at normal incidence.
Never infer instantaneous absorption by subtracting delayed port envelopes.

以上命令复算正入射合成双层膜，沿 +z 从入射侧按层指定热节点，可重复。
每层每脉冲 J/m 只乘一次 y 向宽度和该段脉冲数，再除以区间秒数，
作为独立于基线的恒定附加功率。两层完全热化于同一节点，未作空间投影。
0.2、0.5、1 s 各段末为 300.397754、300.527648、300.071409 K。
无损控制全程 300 K。指定容差内负舍入项归零，原值和警告保留于
metadata/pulse。检查标量极限、每段能量和一阶解析解，不能从延迟端口
包络差推断层内瞬时热源或超快热响应。

## Is one centroid enough? / 只取中心点够吗？

With Physics installed and a read-only Photonics checkout alongside it
(tested with 95e52e8e412d2f349545aeb46c5c9f2adce7622f, Node 24.22.3), run

```sh
OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics python -m benchmarks.feedback_gauge
```

Use the steady feedback example above. The final P2 displacement is held
constant for the gauge. The three equally weighted edge midpoints integrate
every quadratic on a triangle exactly. Transfer those points plus the
centroid to the 600 nm normal-incidence probe. Compare its unwrapped
geometric shifts to 4π times the signed z displacement divided by wavelength.
The midpoint average is −3.351251 rad, agreeing with the independent
area fit at −160.0105 nm within 1e−10 rad. The centroid alone gives
−3.649855 rad. The accompanying x strain is 654.0 microstrain.
This is a spatial average of geometric phase on a uniformly weighted
synthetic triangle. Coherent field averaging, material phase and hardware
validation are outside this comparison.

安装 Physics，把只读 Photonics 检出放在同级目录，运行上方命令。
使用前述稳态反馈的二次位移场，测区保持末态。三角形三边中点等权
积分对二次多项式精确。把这三点和中心点传给 600 纳米正入射探针，
逐点以 4π 乘有符号 z 位移除以波长核对未折叠几何相移。三点均值
−3.351251 弧度，与测区面积拟合的 −160.0105 纳米换算后差小于
1e−10 弧度；单独取中心却得 −3.649855 弧度。x 向应变为 654.0 微应变。
仅限合成均匀权重三角形上的几何相位空间均值，未作相干光场平均、
材料相位或实物校验。

### Save the exchange / 保存跨仓输入输出

From sibling Git checkouts use a new file outside both trees. The first
command calls Photonics. The second runs with Physics alone.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PYTHONPATH=../os-photonics python -m benchmarks.feedback_exchange record ../gauge.json
python -m benchmarks.feedback_exchange replay ../gauge.json
```

The synthetic record includes both revisions and working tree flags,
Node version, inputs, ordered optical requests and responses, the
thermal iteration trace, transferred surface and gauge outputs. Replay
requires exact numeric equality of requests and these Physics results.
Even floating point variation between environments can cause a mismatch.
The optical replies are reused. This checks repeatability only.
Keep the separate geometric comparison above for the phase convention.

从同级 Git 检出运行，文件应在两仓外且不存在。首条 Python 命令实际调用
Photonics，第二条仅需 Physics。合成记录保存两仓提交与工作树状态、
Node 版本、输入、按序光学请求与响应、热迭代历程、传递面和测区输出。
回放逐项要求请求和上述结果数值相等，跨环境浮点变化也可能报差。
沿用原光学响应只能验证复现性，相位约定仍用上文几何公式核对。

### Film and reference-plane phase / 膜层和参考面相位

After recording the exchange above, run
`python -m benchmarks.feedback_phase ../gauge.json` with Physics alone.
The command replays the archive, then checks the last probe independently
from its temperatures and displacements. For one transparent layer in air
at normal incidence set a = (1−n)/(1+n), z = exp(4πind/λ). Summing internal
reflections gives r = a(1−z)/(1−a²z). Apply the specified index and thickness
laws at each temperature. Multiply r by exp(4πi u_z/λ) once for the bench
reference. Compare complex amplitudes at both planes, avoiding phase wraps.

In this synthetic record the principal angle of hot r divided by cold r
ranges from 0.00280415 to 0.00393119 rad across four samples. The maximum
absolute complex discrepancy is below 3e−15. Reflections below 1e−14 in
magnitude are treated as unresolved for phase. This checks a specified
optical model at the transferred points. It does not validate the thermal
field, material data or a coherent aperture average.

用上述存档运行该命令。先回放，再从末次探针的温度和位移独立计算。
正入射、空气两侧的单透明层按上式叠加多次内反射。按温度更新折射率和
膜厚，仅向实验台参考面换算一次几何相位，两处均比较复振幅。四个合成
采样点热态与冷态反射系数之比的主辐角为 0.00280415 至 0.00393119
弧度，复振幅最大绝对差小于 3e−15。反射振幅小于 1e−14 时相位未决。
此对照不验证温场、材料参数或相干孔径平均。

## Coherent face average / 面上相干平均

Use the saved gauge exchange above. Replaying reconstructs the assembly.
Only the optional last command needs a local Photonics checkout.

使用上节保存的合成记录，回放重建装配场。仅最后一条命令需要本地 Photonics。

```sh
python -m benchmarks.feedback_coherent ../gauge.json --weights 1 1 1
python -m benchmarks.feedback_coherent ../gauge.json --weights 1 4 1 --orders 4 8 16 24
PYTHONPATH=../os-photonics python -m benchmarks.feedback_coherent ../gauge.json --live
```

The three vertex weights define a linear, nonnegative field taper in face
order. Normalize its integral to one. Triangle quadrature uses a square
map with its Jacobian and n² Gauss nodes. Average complex reflection
including the hot film and bench displacement before taking the principal
phase. Suppress phase when the modulus is at most 1e−12 times the mean
modulus. At order 16 the uniform and tapered phases are 2.26340 and
1.91387 rad. For the taper the squared modulus of the mean complex field
(|〈r〉|²) is 0.00262105 while 〈|r|²〉 is 0.149400. These are normalized
field comparisons. They do not predict collected power or account for
diffraction. Live mode checks the single-layer formula point by point
against Photonics using the same temperatures and motion.

三个顶点权重按三角形顶点顺序给定，面内线性插值并归一化积分。方形映射含
雅可比，采用 n² 个高斯点。先平均含热膜响应和台架位移的复振幅，再取主相位。
若平均场模长不超过模长均值的 1e−12 倍，则相位未解。16 阶下均匀与非均匀
相位为 2.26340 和 1.91387 rad。后者 |〈r〉|² 为 0.00262105，〈|r|²〉为
0.149400。只比较归一化场，未计衍射或探测器收集功率。在线复核以同一温度
和位移逐点比较单层公式与 Photonics。积分加密差不构成误差上界。

### Gaussian field and surface area / 高斯场和曲面面积

```sh
python -m benchmarks.feedback_coherent ../gauge.json --orders 16 24 --waist-m .00025 --deformed
python -m benchmarks.feedback_coherent ../gauge.json --orders 24 --waist-m .00025 --floor .14
```

Multiply the linear taper by exp(−r²/w²) using reference distance from
the triangle centroid. The optional area factor is the norm ratio of
displaced P2 and original tangent cross products. Reject reversed normals
at sampled points. This transports a material illumination pattern, with
fixed incidence and no change to heating. The reported relative weight
is the integral relative to the original taper before renormalization.
At order 24 the deformed case gives −0.450593 rad. With reference area
the modulus ratio |〈r〉|/〈|r|〉 is 0.13747, so the illustrative floor
0.14 suppresses phase. Inspect complex changes across orders, especially
for narrow spots that quadrature may miss. The floor alone does not
detect underresolution.

在原面上按到三角形重心的距离 r，将线性场权乘以 exp(−r²/w²)。
可选面积修正取变形后二次面和原面切矢叉积的模之比，采样点法向翻转则拒绝。
照明图案随材料点移动，入射角及发热不变。相对权重为再次归一化前与原线性
积分的比值。24 阶变形面主相位 −0.450593 rad。原面模长比为 0.13747，
按示例门槛 0.14 不报告相位。需另核对各阶复振幅变化，窄斑可能漏采。

### Phase uncertainty / 相位不确定度

```sh
python -m benchmarks.feedback_coherent ../gauge.json --orders 24 --waist-m .00025 --deformed --relative-error .01
```

Suppose each complex sample can move independently by at most ε times
its modulus. With fixed normalized weights, the mean can move anywhere
in a disk of radius ε〈|r|〉. When that disk reaches zero the phase is
unresolved. Otherwise the tangent half-angle is asin(ε〈|r|〉/|〈r〉|),
measured on a circle about the nominal phase even across ±π. Here ε =
0.01 gives 0.07281 rad, and 0.14 leaves phase unresolved. These are
assumed deterministic limits on sampled fields. They exclude weight,
quadrature, heating and model errors unless separately accounted for.

假设每个复场采样可独立改变，变化模长不超过其自身模长的 ε 倍。
固定归一化权重时，均值在半径 ε〈|r|〉的圆盘内取值。圆盘包含原点
则相位未解，否则从原点引切线，半角为 asin(ε〈|r|〉/|〈r〉|)。
区间绕标称相位按圆周解释，允许跨 ±π。本例 ε 为 0.01 时半角
0.07281 rad，取 0.14 时未解。仅为采样场确定性假设，不自动包含权重、
积分、发热或模型误差。

### Shared gain and local deviations / 共同增益与局部扰动

For nominal waves fᵢ use fᵢ(1+c+eᵢ), with a single complex c and separate
complex eᵢ bounded in modulus by the two flags below. With fixed normalized
positive weights the exact mean disk radius is C|mean(f)| + E mean(|f|).
The common term cancels along with the signal. This additive model excludes
products of errors. Repeat without --fan to compare the single Duffy map
with three centroid-to-edge sectors. Compare relative_weight, mean_r and
field_radius across orders. Changes are empirical diagnostics only.

固定归一正权重下，共同复增益偏差乘以均值模，局部偏差乘以模的均值，
两项半径相加，不含乘积项。用同一归档分别保留及去掉 --fan，对比从重心
向三边积分与单次三角映射。检查照明积分、复均值、误差半径随阶次的变化。
差值仅供估计，未纳入相位界。合成算例，未实测。

```sh
python -m benchmarks.feedback_coherent ../gauge.json --orders 8 16 24 --waist-m .00013 --deformed --common-error .14 --relative-error .01 --fan
```

### Spatially correlated gain / 空间相关增益

```sh
PYTHONPATH=../os-photonics python -m benchmarks.feedback_exchange record ../g30.json
for flag in '' --fan; do
  PYTHONPATH=../os-photonics python -m benchmarks.feedback_coherent ../g30.json --orders 8 16 24 --waist-m .00013 --deformed --vertex-error .14 --relative-error .01 --integration-error 1e-6 $flag --live
done
```

Use a fresh archive path. The complex relative gain perturbation is the
sum of common, local and linearly interpolated vertex terms. The latter
use three independent complex disks. For normalized illumination average
E, nominal wave W and reference barycentric functions bᵢ, their contribution
to the mean error radius is the vertex tolerance times Σ|E[bᵢW]|.
This lies between fully common and pointwise gain radii at equal tolerance.

The optional absolute integration allowance ε assumes each of E[W],
E[|W|] and the three E[bᵢW] is accurate to ε, including normalization.
This adds ε(1 + common + local + 3 vertex) to the disk radius. It applies
to the phase budget only. Order changes are diagnostics, never proof
of ε. In the synthetic example the 16 to 24 change in these integrals
peaks at 2.59e−6 (single map) or 8.57e−7 (fan). At order 24 both give
−0.420798 ± 0.168249 rad under the assumed allowance. This does not
cover errors in the thermal or displacement solutions.

请用新归档路径。复增益扰动由共同项、逐点项及三个顶点的独立复圆盘线性
插值相加。用归一化照明平均 E、标称复场 W 及参考面重心坐标 bᵢ，
顶点项贡献为顶点容差乘 Σ|E[bᵢW]|。等容差时介于共用与逐点半径之间。
假设 E[W]、E[|W|] 及三个 E[bᵢW] 各自含归一化的绝对积分误差均至多 ε，
相位预算的半径再增加 ε(1 + 共同容差 + 局部容差 + 3 倍顶点容差)。
合成例从 16 阶到 24 阶最大变化分别为 2.59e−6 和 8.57e−7，
不能证明 ε。给定上述假设，24 阶相位均约 −0.420798 ± 0.168249 rad，
不含热学与位移求解误差。

### Gauss truncation at fixed fields / 固定场上的高斯积分截断

Use the archive from the previous section. The radius is dimensionless.
For this example the conservative test does not resolve phase through
order 96. At orders 128 and 160 the absolute truncation bounds per
normalized integral are 5.48e−9 and 2.52e−25 (rounded up), respectively.
These are exact-arithmetic bounds. They omit roundoff in the fields,
nodes, evaluation, accumulation and bound itself. Differences near
machine precision can exceed the latter estimate. With no extra
allowance the order 128 phase half-width is about 0.168241 rad.

```sh
python -m benchmarks.feedback_coherent ../g30.json --orders 24 48 64 96 128 160 --waist-m .00013 --deformed --vertex-error .14 --relative-error .01 --ray-radius 1.8
```

* For each barycentric point b continue from the centroid c along
  c + t(b−c) for complex |t| ≤ R, R > 1. A Taylor coefficient at degree
  k in t is a polynomial of degree at most k in b. Both positive
  triangle rules integrate through degree 2n−2 before the linear taper
  (the Jacobian costs one degree in one variable). Reserve one more
  degree for a vertex factor. The normalized tapered rules integrate
  the remaining Taylor polynomial through degree 2n−4.
* For the film use linear temperature and the normal-incidence formula
  in air. Bound the index and thickness deviations on the disk. If the
  loop phase varies by at most d, the loop factor varies by at most
  exp(d)−1. Exclude an index match, a reflection zero and a vanishing
  denominator. The continued modulus uses the analytic square root of
  r(t) times its conjugate-coefficient counterpart, bounded by the same
  film majorant. The geometric phase cancels from that modulus.
* Bound the P2 height change using the maximum linear and bilinear
  coefficients on the three vertex rays. Each displaced tangent is
  affine. If their cross product differs from the undeformed normal
  by at most a relative η with 2η + η² < 1, the squared analytic area
  ratio stays in a disk about 1 excluding zero. The square root has
  modulus at most 1 + η. Multiply by exponential bounds for the Gaussian
  and the phase change to get a common majorant M including the weight.
* Cauchy's coefficient estimate gives a uniform tail
  T = M R^(−(2n−3))/(1−1/R). The exact average and the quadrature are
  positive unit-mass operators, so each numerator and denominator error
  is at most 2T. Real-axis reflectivity amplitude and barycentric factors
  have modulus at most one. Subtract the normalized averages using the
  computed denominator D to obtain 4T/D. Add any separate user allowance.
  Failure of the analytic continuation check leaves phase unresolved.

沿重心 c 到重心坐标 b 的射线 c + t(b−c)，在复圆盘 |t| ≤ R 上估计。
t 的 k 阶系数关于 b 至多 k 次。两种正权三角形规则在映射雅可比后可精确
积分至 2n−2 次，再为线性照明和顶点因子各留一次。温度线性，膜层往返
相位变化上限 d 给出复指数变化上限 exp(d)−1。排除折射率匹配、反射零点
与极点后，反射模长可由复振幅与共轭系数函数乘积的解析平方根延拓。
二次高度由三个顶点方向的一次和双线性项控制。变形有向面积相对变化 η
满足 2η + η² < 1 时，面积比可解析延拓且模至多 1 + η。再乘高斯与相位
指数上界，得公共上界 M。柯西估计给出尾项 T = M R^(−(2n−3))/(1−1/R)，
分子分母各自积分误差至多 2T。实域振幅模与重心分量不超过一，用数值分母
D 得归一误差至多 4T/D，另加用户给定余量。延拓检查失败时保留未决。
沿用上节归档，96 阶仍未决，128 和 160 阶的截断上界分别约为 5.48e−9
与 2.52e−25。只限固定场和精确算术，未计浮点误差与模型误差。

### Off-center readout and signed gain / 离轴读出与有符号增益

Use the recorded g30 exchange above or record a fresh one at the same
path. Omit --live for offline checks.

```sh
for flag in '' --fan; do
  PYTHONPATH=../os-photonics python -m benchmarks.feedback_coherent ../g30.json --orders 12 24 36 --waist-m .00013 --center-bary .15 .65 .2 --deformed --gain-mode .14 -.14 0 --precision-check --live $flag
done
python -m benchmarks.feedback_coherent ../g30.json --orders 96 128 --waist-m .00013 --center-bary .15 .65 .2 --deformed --gain-mode .14 -.14 0 --ray-radius 1.8
```

The Gaussian center uses reference-face barycentric coordinates, possibly
outside the triangle. Only the readout shifts. Incidence remains normal
and heating stays fixed. Real translations preserve the previous Gaussian
majorant since the modulus of exp(−z·z) is at most exp(Im z·Im z).
Each repeated gain mode gives three real vertex gains multiplied by one
shared complex coefficient of modulus ≤ 1. Different modes vary independently.
For mode a and complex vertex moments M, add |a·M| to the disk radius and
ε times the sum of |aᵢ| for integration error. This permits anticorrelation.

At order 36 both rules give 1.067315 rad. The optional 50-digit check
uses a characteristic matrix expression and sums again at fixed binary
temperatures, displacements, layer inputs and normalized weights.
Observed differences below 1.2e−16 in these means exclude upstream
roundoff and quadrature. They provide no rigorous error bound. With
the analytic truncation test, order 96 remains unresolved and order
128 gives 1.067315 ± 0.079470 rad for this synthetic case.

高斯读出中心按原三角面重心坐标指定，允许落在面外。保持正入射和热源不变。
实平移不改变复延拓的虚部，沿用原高斯上界。每个 gain-mode 的三个有符号
顶点系数共用一个模不超过一的复因子，各模式独立。先和复矩点乘再取模，
积分误差另加系数绝对值之和乘 ε。两种积分在 36 阶均得 1.067315 弧度。
50 位特征矩阵复算固定浮点温度、位移、膜层输入与归一权重，平均复场差小于
1.2e−16，仅为样本，不涵盖上游舍入及求积。合成例解析截断检查在 96 阶
仍未决，128 阶得 1.067315 ± 0.079470 弧度。

### One temperature and gain calibration / 温度和增益共用校准量

```sh
python -m benchmarks.feedback_coherent ../g30.json --orders 24 36 --waist-m .00013 --center-bary .15 .65 .2 --deformed --calibration studies/gauge_calibration.json
```

Read calibration_only separately. At **fixed quadrature points, weights
and motion**, a real u in [−1,1] adds uT to the optical temperature and
multiplies reflection by 1+iug. T and g interpolate the two vertex triples.
This excludes other allowances, thermal re-equilibration, spatial truncation
and floating-point error. The phase shift is relative to u=0.

At order 36 the supplied signed gains keep the shift within ±8.512 µrad.
Changing all gain_imag signs in a copy reaches +348.747 µrad at one sampled
endpoint. Setting all three gains to zero reaches +178.112 µrad. These are
synthetic calibration assumptions.

On a complex circle of radius R about any real parameter in the interval,
|u| ≤ 1+R. Bound the film with the previous disk test enlarged by
(1+R) max |T| and the gain by 1+(1+R)|g|. The resulting mean bound M
gives |F″| ≤ 2M/R² by Cauchy. With N equal panels the chord interpolation
error is at most M/(RN)². Each chord plus its error disk lies in the
convex hull of its two endpoint disks. After rotating by minus the nominal
phase, require all disks in the right half-plane. Their tangent angles
bound the shift. Failed checks keep the samples and withhold the range.

单独读取 calibration_only。固定求积点、权重和位移，实数 u 在 [−1,1] 内，
给光学温度加 uT，同时给反射场乘 1+iug。T 和 g 均从三顶点插值。相对 u=0
的相位偏移不含其他误差、热场重平衡、空间积分截断及舍入。合成例 36 阶下
偏移在 ±8.512 微弧度内，反转三个增益符号后样本达到 +348.747 微弧度，
全置零时达到 +178.112 微弧度。在参数区间各点周围半径 R 的复圆上取模上界
M，柯西估计给二阶导上界 2M/R²。N 段等宽弦插值误差至多 M/(RN)²。
各弦及误差盘位于端点盘凸包内，按标称相位旋转到右半平面后用切角包围。
检查失败保留样本及未决原因。

### Spatial integration during calibration / 校准区间内的空间积分

```sh
python -m benchmarks.feedback_coherent ../g30.json --orders 96 128 --waist-m .00013 --center-bary .15 .65 .2 --deformed --calibration studies/gauge_calibration.json --ray-radius 1.8
```

With both options, calibration_spatial includes Gauss truncation.
For real |u| ≤ 1 enlarge the temperature disk on each complex spatial
ray by |mean(T)| + R max |T−mean(T)|, where R is the ray radius.
If ε bounds the normalized mean and each vertex moment uniformly,
add ε(1 + Σ|gᵢ|) to the quadrature curve's chord radius. Also widen
the relative angles by asin(ε/|F₀|) for the computed nominal mean F₀.
Order 96 remains unresolved. Order 128 with either rule gives a shift
within ±8.562 µrad. This conditional result holds for the prescribed
P1 temperature and P2 motion in exact arithmetic. Other user allowances
and uncertainty in the solved fields are excluded.

同时给出两项时，calibration_spatial 计入空间积分截断。对实数 |u| ≤ 1，
复空间射线上的温度圆盘半径增加 |mean(T)| + R max |T−mean(T)|，
R 为射线半径。归一平均及三个顶点矩的统一截断界 ε 给弦插值半径另加
ε(1 + Σ|gᵢ|)，标称复场 F₀ 自身还需加 asin(ε/|F₀|) 角误差。
96 阶仍未决，128 阶两规则的偏移均在 ±8.562 微弧度内。条件限给定
一次温场、二次位移及精确算术，不包含场解误差与其他用户余量。

### A shared path change / 共用校准量下的光程变化

```sh
PYTHONPATH=../os-photonics python -m benchmarks.feedback_exchange record ../g32.json
for flag in '' --fan; do
  python -m benchmarks.feedback_coherent ../g32.json --orders 128 --waist-m .00013 --center-bary .15 .65 .2 --deformed --calibration studies/gauge_motion.json --ray-radius 1.8 --precision-check $flag
done
```

Optional axial_m gives P2 changes in z at vertices 0,1,2 and midpoints
01,12,20 of the face. Multiply by the same u as the temperature and gain.
The normal-incidence phase adds u·4πδz/λ. Hold the nominal pupil weights,
including any nominal deformed area, fixed. On calibration circles of
radius R multiply the majorant by exp(R max |4πδz/λ|) at the rule nodes.
On spatial rays add the P2 height variation bound for δz. The 50-digit
endpoint check starts from the original nodal fields and rule coordinates,
with the same floating weights. It tests interpolation and film evaluation
but gives no uniform roundoff guarantee or field-solution uncertainty.

示例按面内顶点 0,1,2 及边中点 01,12,20 给出沿 z 的二次位移变化，
与温度和虚增益共用实参数 u，正入射相位增加 u·4πδz/λ。保持标称
光瞳及变形面积权重，不重算力热平衡。校准复圆上按指数模放大，
空间复射线上另加二次高度变化界。合成例 96 阶仍未决，128 阶两种
规则的精确算术条件区间均落在 [−265.166,265.025] µrad 内。
按原节点场和浮点求积坐标、权重用 50 位重算两端，平均复场差小于
3e−16。该抽查不保证全区间舍入误差，也不涵盖物理场求解误差。

### Rebuild the pupil / 重建光瞳权重

```sh
for flag in '' --fan; do
  python -m benchmarks.feedback_pupil ../g32.json studies/gauge_motion.json --orders 12 24 36 $flag
  python -m benchmarks.feedback_pupil ../g32.json studies/gauge_motion.json --orders 96 128 --bound-only $flag
done
```

For the same off-center Gaussian, rebuild Legendre nodes and weights,
triangle coordinates, taper, illumination, P2 tangents, normalization and
complex film response at 50 digits from floating input data. At orders
12, 24 and 36 the endpoint means with fixed nominal area differ from
the double calculation by less than 2.6e−16. Recomputing area at each
endpoint changes that comparison to about 6.7e−12 at order 36.
The latter includes a change of physical assumptions.

For an axial perturbation the tangent cross product N changes by u D
with D_z=0. Bound the lateral lengths of N and D by the largest lengths
of their degree-two Bernstein controls. Divide both by a positive lower
bound on |N_z| from controls of one sign to obtain s,d. The relative
change in |N| is at most ε=d(2s+d)/2 by differencing squared lengths.
For ε<1, renormalization adds at most 2ε max|1+iug|/(1−ε) to the
complex mean radius since the lossless film has |r|≤1. The nominal
reference is unchanged. This bound also covers the continuous surface.

相同离轴高斯照明下用 50 位从浮点输入重新生成节点、权重、三角形坐标、
光照、变形面积和归一化复场。固定标称面积，12、24、36 阶两种规则
端点差均小于 2.6e−16。若端点改用实际变形面积，36 阶差约 6.7e−12，
含模型变化。轴向扰动不改变面积向量的 z 分量。用二次伯恩斯坦控制值
界定横向分量和变化量，再用同号 z 分量下界归一化，按上式把面积变化
加入复场半径。本例增加约 1.13e−9。96 阶未决，128 阶两种规则的相移
均在 [−265.172,265.031] µrad 内。限精确算术及指定场，仍为正入射，
未计入角度变化或求解场误差。端点核验不保证其余参数处的舍入误差。

### Rebalance each stack / 逐个膜系重算热平衡

With a read-only Photonics checkout (tested at
`b43013ff2680fcdfdf8826e271a158f4d1bd3a30`, Node 24.22.3), from Physics:

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_stack --angles 0 45 70
```

The synthetic right tetrahedron uses the 532 nm s and p rays at separate
vertices. Add a 105 nm cap before the 80 nm absorber for the two-layer
case. Re-solve every temperature field with live calls. The independent
check uses tangential-field characteristic matrices at 45 decimal digits,
then a double precision root solve with the exact thermal conductances of
this single P1 element. At 45° two layers absorb 0.461751 W at 300 K and
0.514390 W on rebalancing. The two sampled vertices reach 330.8634 and
354.2321 K. Across six cases reflected, transmitted and absorbed powers
at the same optical temperatures differ by less than 3e−16 W per ray,
and temperatures by less than 8e−9 K. These are numerical comparisons,
not measurement uncertainties. Rays and angles stay fixed. No thickness
change, moving normals, root uniqueness or continuum accuracy is assumed.

只读 Photonics，逐角度及膜系实时重算。合成四面体的两个顶点分别受
532 nm 的 s 和 p 光照射。双层在 80 nm 吸收层前增加 105 nm 盖层。
独立用 45 位切向场矩阵与单元导热系数求双精度平衡根。双层 45° 时
吸收由 300 K 的 0.461751 W 变为 0.514390 W，两点温度 330.8634 和
354.2321 K。六例同温反射、透射和吸收逐光线差小于 3e−16 W，温度差
小于 8e−9 K。仅数值核对，固定入射位置、角度和膜厚，未证明根唯一，
未定界连续体误差，未经实测。

### Follow the local normal / 跟随变形面法向

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_normal --angles 0 45 70
```

At each outer iteration, converge the two-layer thermal feedback before
differentiating the displaced quadratic face. Keep the lab direction in
the xz plane and track the same material points, prescribing s or p in
each new local incidence plane. No ray walk, polarization transport or
film expansion. Compare vertex restraints alone (`free`) with the default
additional edge restraints. In the first case a compatible free expansion
at linear temperature rise d(X) is α[d(X)X − ∇d |X|²/2] plus translation.
Thus the second incidence angle increases by atan(α d₀/(1+α d₁)).
Use this relation in the independent thermal root. At 45° the second
vertex warms by another 2.548 mK (3.602 mK with edge restraints).
Trace and angle mismatch refer to sampled positions only.

每次先收敛双层热反馈，再从变形二阶面切向量重算法向。实验室方向
固定在 xz 平面，跟踪同一材料点，每次按局部入射面指定 s 或 p，
不含光斑走动、偏振输运和膜厚变化。仅约束顶点时，用线性温升的
相容自由膨胀解析式独立求平衡。45° 下第二点额外升温 2.548 mK，
加入默认边中点约束后为 3.602 mK。仅合成离散点对照。

At 70° this reverses to −19.871 / −28.252 mK. All three free cases
agree with the separate root within 7e−10 K. At 70° the second vertex
is cooler even though the incidence angle increased.
70° 时温差反号至 −19.871 / −28.252 mK。三组仅约束顶点的结果与
独立平衡根相差均小于 7e−10 K。

### Fixed laboratory rays / 固定实验室光线

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_walk --angles 0 45 70
```

Use the two-layer free gauge and reference intercepts (100,150) and
(700,200) µm on z=0. Project the current P2 face along each ray onto
the reference plane and solve for the material coordinates. An affine
projected displacement gradient with spectral norm below one at each
corner is sufficient for injectivity on the triangle. Check the solved
barycentric coordinates and keep a failed intercept unresolved. Return
the heat to the reference coordinates and recompute until the intercept
and angle stabilize. Each ray retains its incident watts and local s
or p label. No finite spot clipping or polarization transport.

Compared with following those material points, fixed rays change the
x-axis vertex temperature by −11.476, −19.764 and −27.332 mK at 0°,
45° and 70°. At 70° their material x coordinates move by −0.820 and
−0.855 µm. All three original corner pairs encounter an outside
intercept. Do not extrapolate or assign that ray to a nearby face.

双层自由试件，参考交点在 z=0 面的 (100,150)、(700,200) µm。
沿入射方向将变形二阶面投回参考面，反求材料坐标。投影位移梯度
为仿射函数，各角点谱范数小于一足以保证三角形内单射。核对重心
坐标，在参考位置重新加载热功率，迭代交点和角度。相对跟踪材料点，
0°、45°、70° 时 x 轴顶点温差为 −11.476、−19.764、−27.332 mK。
70° 时两条光线对应材料点 x 坐标变化 −0.820、−0.855 µm。原角点
两光线在三种角度均有越界，保留未决。仍指定入射功率和局部偏振，
未计有限光斑裁剪及偏振输运。

### Fixed linear polarization / 固定线偏振

```sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_linear --angles 0 45 70
python -m benchmarks.feedback_linear --azimuth -45 --angles 70
```

For both interior rays use a laboratory electric field cos φ times
(0,1,0) plus sin φ times (cos θ,0,−sin θ), where θ is the nominal
incidence. Project onto the local s direction perpendicular to the
deformed normal and ray. Send the two powers separately at the same
material coordinates, rebalancing the thermal field and the intercepts.
This superposition applies to absorbed power in isotropic films.
It cannot supply a coherent reflected field. At exact normal incidence
s and p have identical power coefficients.

Compare against retaining the original local power fractions while
updating intercepts and angles in both models. For φ=45° the x-axis
vertex changes by +0.112, −83.210 and −604.274 µK at 0°, 45° and 70°.
At 70° the two local s fractions are 0.499905 and 0.499873.
At φ=−45° the 70° shift reverses to +604.291 µK.

两个内部交点均取实验室线偏振，在变形面局部 s、p 方向投影后，
同一材料点分别传入两路功率，联立重求温场和光斑位置。仅适用各向
同性膜层的吸收功率，不输出相干反射场。对照也更新交点和角度，
但保持初始局部功率份额。实验室方位 +45° 时，0°、45°、70° 入射
的 x 轴顶点温差为 +0.112、−83.210、−604.274 µK。方位改为 −45°
后，70° 温差反向为 +604.291 µK。均为合成数值对照。

### Beam at an edge / 跨边缘光斑

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_spot --angle 45 --divisions 1 2 4 8 16
```

A synthetic uniform square on the lab z=0 plane covers x,y=420–580 µm.
Only half of 1 W is intercepted by the undeformed triangle. Subdivide
each edge into n equal parts and project each displaced facet along
the incident direction. Clip the projected area to the square, keeping
missed power separate. Return each clipped triangle's three samples
to the material plane. Use P2 normals there, local s polarization,
the two-layer stack and vertex restraints. Iterate the footprint.
In parallel compute the intercepted fraction on that same displacement
using the curved boundary from the x corner to the y corner. Split at
all square crossings and integrate the cubic width times y derivative.
This independent check concerns incident watts only. The largest
projection defect is sampled. No angular, field or optical quadrature
bound follows from the intercepted power check.

实验室 z=0 平面内 x、y 均在 420–580 µm 的均匀方斑共 1 W，
未变形时一半被截获。将每边等分，沿入射方向投影变形后各小面，
裁剪到方斑，单列未截获功率。每个裁剪三角形三点映回材料坐标，
采用二阶面法向、局部 s 偏振、双层膜及顶点约束，迭代光斑。
在同一变形下，另以二次曲边与方斑交点分段，直接积分宽度与
纵坐标导数之积。该独立对照仅核验截获瓦数。投影偏差只取样，
不能用此估计膜层吸收、角度、温场或光学求积误差上界。

At n=16 the facets intercept 0.502728 W, of which 0.245896 W is
absorbed. The curved boundary gives another 2.167 µW of incident
power. At n=1 the difference is 886.163 µW. The 16-division
sampled projection defect reaches 0.340 nm.
16 等分截获 0.502728 W，吸收 0.245896 W，曲边积分多截获
2.167 µW，单面时差 886.163 µW。16 等分采样投影偏差达 0.340 nm。

### Recompute hot thickness / 按温度更新膜厚

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../os-photonics OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_stack --expand
```

Pass one effective through-thickness coefficient per layer in
`thickness_expansion_per_K` to `os_physics.feedback.iterate` or its law
JSON. Each ray uses the original thickness in nm times 1+α(T−T_ref)
at every iterate. Omitting the array preserves fixed thickness.
An effective coefficient is a separate input. It is not inferred from
the structural material, in-plane strain or stress.

In the synthetic two-layer check use 30 and 10 ppm/K from front to
back. At 0°, 45° and 70° the x-axis vertex changes by +2.214, +21.144
and +26.300 mK relative to fixed thickness. Across six one- and
two-layer runs the independent matrix and thermal root differ by
less than 6e−16 W per ray and 9e−9 K. The angles are fixed here.

在反馈函数或 law JSON 中给 thickness_expansion_per_K，每层一个
厚度方向有效膨胀系数。按各光线局部温度从参考膜厚重新计算，
省略时保持原厚度。系数另行输入，不由结构材料、面内应变或应力
推断。合成双层从入射端依次取 30、10 ppm/K，0°、45°、70° 的
x 轴顶点相对固定膜厚升温 2.214、21.144、26.300 mK。固定角度的
六组单、双层算例和独立矩阵及热平衡根差小于 6e−16 W/光线和
9e−9 K，均为计算对照。

### A polarized square across a curved edge / 偏振方斑跨越曲边

```sh
export PYTHONPATH=../ph34 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -m benchmarks.feedback_curved
python -m benchmarks.feedback_curved --angle 70 --azimuth -45
```

Use the read-only os-photonics checkout 57a042101ab1d1e3f1d601c58cef1622ff36a5df
at ../ph34 with Node 24.22.3. The 1 W square spans 0.42–0.58 mm in x and y
on the reference plane. Split the projected quadratic diagonal at square
crossings, integrate horizontal strips with Gauss points in edge parameter and x,
then intersect each ray with the moving face. The projected area integrand is
at most cubic. Its polynomial primitive checks intercepted power. Recompute
local s and p powers for lab linear polarization and compare fixed thickness
with 30 and 10 ppm/K effective expansion. The independent residual uses
45-digit layer matrices on the same hits and a single P1 thermal tetrahedron.
It checks heat balance at the reported temperatures. It cannot bound continuum
error, rule out other equilibria or predict constrained film stress.

只读相邻 Photonics 检出，版本与命令见上。1 W 方斑在参考平面两轴均跨
0.42–0.58 mm。按投影二次边与方斑的交点分段，在边参数与横坐标上作高斯积分。
每轮更新曲面交点和局部偏振功率，未命中功率单列。45° 入射、实验室方位 45°，
三阶时双层有效膨胀系数从零改为 30、10 ppm/K，x 轴顶点升温增加约
2.3384 mK。用同组交点和 45 位膜矩阵独立核对单热单元的节点热平衡。
仅合成稳态对照，不含膜内约束应力，不说明连续场精度或解的唯一性。

### More than one optical equilibrium / 光热多稳态候选

```sh
PYTHONPATH=../ph34 PYTHONDONTWRITEBYTECODE=1 python -m benchmarks.feedback_roots
PYTHONPATH=../ph34 PYTHONDONTWRITEBYTECODE=1 python -m benchmarks.feedback_roots --intervals 1 --iterations 1
```

Use the same Photonics checkout as above. In the feedback law JSON or
`feedback.iterate`, supply `initial_temperature_K` as a scalar or one value per ray
inside `range_K`. This seeds only the numerical iteration. Material laws still
refer to the assembly reference temperature, also the default start.

For a synthetic 1 W ray at the origin, a 5 µm layer with n = 3.5 + 0.002i
and dn/dT = 0.005/K gives at least three steady balances. Bracket
60 K/W × absorbed watts − (T − 300 K) from 300 to 360 K with 45-digit
matrix optics, then test each root with the live solver. One large bracket
misses two solutions. Even a fine sign scan may miss tangencies or close pairs.
The reported iteration slope concerns half-relaxed fixed point iteration.
Physical transient stability is untested.

光热反馈定律可传标量或逐光线的迭代初温 initial_temperature_K，须在
range_K 内。材料基准温度不变，默认仍从该基准开始。合成单光线算例在
307.119145、310.858895、313.708183 K 附近均有平衡解，分别以独立矩阵
求根后送入实时联算复核。半松弛时从 300 K 到低支，从 311 K 到高支，
中支局部迭代斜率约 1.69。单区间求根漏掉两支，单轮预算对三个普通初值均
报告未决。变号搜索可能遗漏相切或密集的根，迭代斜率不能判定物理动态稳定性。

### Check for missed roots / 检查漏根

```sh
python -m benchmarks.feedback_isolate --depth 14 --watts .87
python -m benchmarks.feedback_isolate --watts .87 .88 1
```

For the preceding single-film example, independently sum internal reflections.
Write z = exp(2πi n d/λ), s = 1.5, D = (1+n)(n+s)+(1−n)(n−s)z²,
R = (1−n)(n+s)+(1+n)(n−s)z² and T = 4nz. Evaluate the balance
60 P (|D|² − |R|² − s|T|²) − ΔT |D|² and its derivative on temperature
intervals using mpmath.iv arithmetic with 35 decimal digits. Require |D|²
strictly positive. A monotone interval with strict opposite endpoint signs
isolates a root. Retain every inconclusive interval at the depth limit.
The result assumes valid interval operations and exact decimal inputs for
this scalar model. It excludes material uncertainty and spatial error.

固定单膜、正入射、单热单元。按上式独立求和多次反射，用温度区间
计算去分母后的热平衡和导数。分母模方须为正，单调且两端严格异号时
分离一根，预算内无法排除或分离的区间留在 unresolved。0.87 W、深度
14 时 312.4 K 附近仍有未决区间，深度 24 时仅分离一根。0.88 W 与
1 W 各分离三根。结果依赖区间运算与十进制输入假设，未核定分支转折点、
连续场误差或实物参数。

### A shared thermal path / 双点共用热路

```sh
PYTHONPATH=../ph34 PYTHONDONTWRITEBYTECODE=1 python -m benchmarks.feedback_pair
```

Split 1 W between the origin and the x vertex of the same right tetrahedron.
At x temperature t, the origin temperature is u = t − 60 Qx(t), in K for
absorbed watts. Scan the remaining balance u − 300 = 60 (Qx + Q0) with
0.1 K spacing. Report excluded grid points outside the 300–360 K law.
Check each sign change with independent layer matrices and live feedback.
For instantaneous optics, 1 MJ/(m³ K) and consistent capacity, compute
the largest eigenvalue of the linearized heat rate with two derivative
steps. An increasing thermal perturbation has positive growth in s⁻¹.
This local test omits transport delay, motion and nonlinear excursions.

1 W 分给原点与 x 轴顶点。先用顶点热平衡消去原点温度，再搜索另一式的
变号点。x 顶点分得 25%、50%、75% 时分别检出 3、1、3 个平衡候选。
25% 时三支最大线性增长率约 −74.57、+73.44、−275.97 s⁻¹。给定合成热容
和瞬时光学响应，仅表示该离散模型的小扰动行为。超出材料范围的采样点单列。
粗扫描可漏根，未核定根数、光学时延或大扰动稳定性。

### Perturb a steady branch / 热平衡扰动

```sh
python -m benchmarks.feedback_transient
python -m benchmarks.feedback_transient --share .75
python -m benchmarks.feedback_transient --max-step-s .25
```

Keep the two-ray power split fixed for 250 ms. Start each free temperature
1 mK above or below its equilibrium value. The same single-film Fresnel
formula updates absorbed watts throughout. Integrate the three free thermal
coordinates and absorbed and bath energies with Radau and DOP853. For
consistent capacity the heat removed at the fixed node equals the incoming
conduction minus the fixed row of C times the temperature rate. Compare
both methods at five samples. A trial stage outside the temperature range
leaves the calculation unresolved even if a smaller step could succeed.

合成双光线算例保持功率分配 250 ms。三个自由节点均从平衡温度加或减
1 mK 出发。对 25% 和 75% 分配的中支，负扰动向低温支演化，正扰动向
高温支演化。热浴移热扣除固定节点对应的一致热容行贡献。最大步长
1 ms 时两法五个时刻最大差约 0.135 µK，放宽到 250 ms 后显式试探越界，
保留未决。只检查给定离散热容与瞬时光学模型，离散采样不约束全程误差。

### How close can two roots be? / 两个根能有多近？

```sh
python -m benchmarks.feedback_fold --depth 32
```

Return to the single illuminated origin. Express the incident watts needed
for equilibrium as P(T) = ΔT |D|² / (60 A), where A is the absorption
numerator above. Search 300–360 K for stationary points with 0 < P ≤ 1 W.
The derivative numerator and its derivative use interval first and second
optical derivatives. Require positive denominators, monotonicity and a strict
sign change in the numerator. The reported power uses a mean-value bound
about the bracket midpoint. Retain any inconclusive intervals. This is a
numerical check conditional on interval arithmetic and exact synthetic inputs.

单点算例中把入射功率写成温度的函数，用区间一、二阶导数隔离驻点。
深度 32 时约 312.445549 K 处有极小值 0.8701068971 W。改为 0.870107 W，
独立膜矩阵在 312.444352 和 312.446746 K 附近找到两根，仅相隔
2.394 mK。变号扫描可能同时漏掉两者。结果限于给定十进制参数、
区间运算和单热单元，不表示实物具有相应精度。

### Opposite watt errors / 异号功率误差

Each feedback iteration reports `optical_defect_W` in its trace. For each ray
subtract reflected, transmitted and deposited watts from the requested
incident power. Sum the absolute residuals. Set `optical_budget_W` in the
feedback law or Python call to reject a step above a chosen limit.
Omitting the budget keeps the per-ray checks and reports the sum. A pair
of opposite 60 pW errors can pass the existing per-ray checks and cancel
in a signed sum while the absolute total is 120 pW. This diagnostic does
not measure spatial transfer error.

光热反馈逐光线计算请求入射功率减反射、透射及实际入热功率，取绝对值
后求和。每轮 trace 的 optical_defect_W 与热平衡分列。可在反馈定律中
用 optical_budget_W 指定总容差，省略时保留逐光线检查。异号的两个
60 pW 偏差可在有符号总和中抵消，按绝对值相加则有 120 pW。该项不检验
热源空间分布。

### Interval comparisons / 区间比较

For feedback_isolate and feedback_fold, a positive sign requires a strictly
positive lower endpoint and a negative sign a strictly negative upper
endpoint. Overlapping intervals can raise on direct comparison in mpmath
1.4. Retain ambiguous cells for subdivision or report them as unresolved.

区间严格正取下端点判别，严格负取上端点判别。mpmath 1.4 直接比较
重叠区间可能报错。不能区分时继续细分，达到深度后保留未决项。

### Finite spot turns / 有限光斑转折

See the [two-node turn study](pair_turn.md) for a sign scan that misses
two roots. With the same synthetic 5 µm layer, use a 0.16 mm square centered
on the diagonal of the 1 mm triangle at normal incidence. Vary incident
watts before clipping. Recompute intercepted area, material coordinates,
local s angles and P1 thermal loads from the quasistatic P2 surface at
every stage. The frozen control sets displacements to zero. Each ray
uses the local s convention, without transporting a common polarization.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.feedback_spot_turn --n 4 --h .001
python -m benchmarks.feedback_spot_turn --perturb
# Optional sibling checkout / 可选相邻检出
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=../ph35 python -m benchmarks.feedback_spot_turn --live --perturb
```

Solve the three heat balances and a zero Jacobian determinant near two
seeds. Inspect singular values and projections of the power derivative
and directional curvature onto the left null vector. Its sign is arbitrary.
At four subdivisions per edge, the frozen candidates at 1.612587 and
1.203805 W shift to 1.609609 and 1.200694 W. Report missed watts
separately. The curved fraction checks area only. The live check repeats
one optical and assembly solve at each candidate. The ±1 mK, 1 ms
DOP853 paths use instantaneous optics and consistent capacity. The free
row residual checks integration of the free equations only. This local
calculation cannot certify all branches, spatial accuracy or stability.

沿用合成 5 µm 膜，1 mm 三角形斜边中点处正入射 0.16 mm 方斑。
以裁剪前瓦数为参数，每一步由准静态二次位移重算截获面积、材料坐标、
局部 s 入射角和一次热载荷。未传输共用偏振方向。联立三节点热平衡与
雅可比行列式为零，查看奇异值和左零向量上的功率导数与曲率投影，
零向量正负任意。每边四分时，冻结的 1.612587、1.203805 W 两候选
随动后为 1.609609、1.200694 W。未截获功率分列，曲边只核对面积。
实时联算各做一次光热复核。全自由节点 ±1 mK 扰动积分 1 ms，采用
一致热容，仅核对自由行积分。未证明全部分支、空间精度或稳定性。

### Curved edge at a thermal turn / 转折附近的曲边截获

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_spot_turn --curved --n 2 3 4 --h .001 --facets 1 2 4 8 16
```

With --curved, n is the Gauss order on the clipped strips. Use the
quadratic edge and new material intersections in every residual,
derivative and optional perturbation. Keep local s polarization.
At order four the two moving candidates are near 1.60959027 and
1.20067531 W. Order two gives 1.60958676 and 1.20070243 W even
though both integrate intercepted area to roundoff. At the second
order-four candidate, freeze all temperatures. Faceted minus curved
interception is about −302.18, −21.75, −9.58, −3.49 and −0.74 µW.
The largest absolute nodal absorption differences at the two ends of
that sweep are 31.77 and 0.060 µW. These include quadrature and ray
placement error. No global branch or continuum claim follows.

指定 --curved 后 n 为裁切条带高斯阶数。残差、导数及可选扰动均用二次
曲边及重求的材料交点，保持局部 s 偏振。四阶随动候选约为 1.60959027、
1.20067531 W。二阶面积积分虽也只差舍入量，候选却为 1.60958676、
1.20070243 W。冻结第二个四阶候选的全温度，平面分片减曲边的截获差约
−302.18、−21.75、−9.58、−3.49、−0.74 µW。首末两档节点最大吸收功率
绝对差为 31.77 和 0.060 µW，包含求积和交点误差。仅合成单实体对照，
不能据此判断全域分支或连续体精度。

### Nested differences at a thermal turn / 热折返点的嵌套差分

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_feedback_edge_turn test_feedback_spot_turn test_feedback_turn_retry
python - <<'PY'
from benchmarks.feedback_spot_turn import turn
for h in (.002, .001, .0005):
    row = turn(2, [306., 309., 309., 1.6], h=h, curved=True)
    print(h, row["solver_attempts"], row["incident_W"], row["residual_W"])
PY
```

The outer root solver differences a determinant built from optical load
differences. If it stalls (status 4 or 5) at positive power with scaled
residual at most 1e−6, repeat once from the original seed using MINPACK
eps=1e−10 for the outer Jacobian. Keep the physical temperature step,
solver tolerance and success and residual checks unchanged. Inspect both
attempts, including failures. This is a local synthetic candidate.

外层求根对光载荷差分构成的行列式再差分。若停滞且功率为正、缩放残差
不超过 1e−6，从原初值仅重试一次，调整外层雅可比的差分参数。
保持内层温度步长、收敛容差、成功与残差检查不变。查看 solver_attempts
中的每次求解。上述合成算例在三档步长均约 1.60958676 W，未证明唯一性。

### Fixed detector and a lower bound on the peak / 固定探头与峰值下界

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.cube_probe
python -m benchmarks.cube_probe --counts 128 128 64
# Optional trusted checkout at 0541ccf08b6f969717395d1b1e863b5c5532d0ff and Node
python -m benchmarks.cube_probe --photonics ../os-photonics
```

[Photonics input](https://github.com/JunLin615/os-photonics/blob/0541ccf08b6f969717395d1b1e863b5c5532d0ff/examples/cube_conversion.json)
and [detector](https://github.com/JunLin615/os-photonics/blob/0541ccf08b6f969717395d1b1e863b5c5532d0ff/examples/cube_depth.py).
The offline synthetic templates in studies/cube_sources.json use unit
conversion in one region and zero in the other. Allocate 64% of 1 nW to
the first. The resulting conversion fractions are 0.049286 and 0.330949.
The optional command runs the other checkout's Node CLI, comparing both
mapped sources to the same piecewise constant input. Relative infinity
differences were below 2e−15 with Node 24.22.3.

The bench block spans [−20,60] × [−60,20] × [−20,20] nm. Conductivity
is 1 W/(m K), the lower z face is at 300 K and all others insulated.
Compare the mean rise in [−20,20] × [−20,20] × [0,20] nm against
3.958850306 ± 0.2 mK. Cell-centred finite volumes at 20 and 10 nm give
4.65754 and 4.26666 mK. Both exclude this split. An independent series
with 64×64×32 modes gives 4.12936 ± 0.00258 mK, inside the interval.
In [−20,−10] × [10,20] × [10,20] nm it gives 5.24679 ± 0.01459 mK.
The peak must be at least the latter box mean. This feasible example
therefore prevents certifying a 5 mK ceiling.

Use volume-normalized cosine modes laterally and half-integer sine
modes vertically. Integrate each mode over each source and probe box,
then divide by the sum of squared wave numbers. For omitted modes that
sum is at least the smallest first omitted squared wave number L.
Cauchy–Schwarz and Parseval bound the discarded contribution by
RMS(source)/(k L sqrt(probe volume fraction)). The radii cover series
truncation only. They exclude roundoff, optical discretization, material
uncertainty and any failure of continuum conduction at this scale.

按上游固定版本分别令两区之一完全转热、另一区不转热，保存离线合成
体热源。1 nW 中第一区占 64%，对应两转换比例约 0.049286、0.330949。
可选命令用可信检出直接复算两档输入。台架坐标、材料和探头如上，底部
300 K，其余绝热。20 和 10 nm 有限体积均将此分流排除。独立余弦与半整数
正弦级数给出探头均温升 4.12936 ± 0.00258 mK，符合观测。另一个固定
10 nm 立方体均温升 5.24679 ± 0.01459 mK，故有符合观测且超过 5 mK 的
情形。归一化体积内积下，用首个遗漏波数平方的最小值、热源均方根和
探头体积分数按上式限制余项。只计级数截断，不含浮点、光学空间离散、
材料或纳米尺度连续传热假设误差，不是实测。

### Worst feasible peak / 可行分流中的最高温升

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.cube_peak
python -m benchmarks.cube_peak --n 64 --cells 128
python -m benchmarks.cube_peak --n 96 --cells 160
```

Keep the preceding block, source templates, total and detector interval.
Linearly mix both endpoint probe enclosures. Intersect the lower and
upper lines with the detector limits. Full containment gives an inner
share interval, possible overlap gives an outer one. The pointwise
response is affine in share, so the maximum over space is convex.
An upper bound at both outer endpoints covers every feasible share.
Each inner endpoint supplies a feasible lower witness. A missing inner
interval cannot establish infeasibility.

For the positive Laplacian A with these mixed boundary conditions,
integrate exp(−sA)q over s from zero to infinity (k=1, s in m²).
Up to τ=12/L the maximum principle bounds the contribution between
0 and τ max(q). L=(π n / 80 nm)² is a lower bound on omitted eigenvalues.
For the rest the retained coefficients have factor exp(−τλ)/λ.
By Cauchy–Schwarz, omitted terms at any point contribute at most

```
RMS(q) exp(−τL/2) sqrt(8 product_i(1 + length_i/(2 sqrt(π τ)))) / L .
```

Use squared basis amplitudes at most 8, split exp(−2τλ) into two
factors and bound each 1D Gaussian sum by its zero mode plus its
integral. For the retained coefficients c, trilinear interpolation
from spacing h has error at most h² sqrt(8) sum(|c|λ)/8 by successive
linear interpolation and the second derivative bound. Subtract the
spectral radius from the largest grid sample for a lower bound. Add
all three radii for an upper bound. With n=96 the worst peak lies in
[5.4373, 5.4571] mK, rounded outward. As before this is a mathematical
model estimate excluding roundoff, optical errors and measured data.

沿用上节固定输入。把分流两端的探头包络线性组合，完全落入观测区间
得到内集，可能相交得到外集。每点温升对分流为仿射，空间最大值为凸函数，
故外集两端给出全部可行分流的上界，内集端点提供下界见证。内集空不能
判定无解。对正拉普拉斯算子用热半群积分，前段由最大值原理限制在零与
τ max(q) 之间，后段遗漏项用柯西不等式、基函数平方上界 8 和高斯和积分
上界按上式控制。保留项用三轴线性插值的二阶导数界，网格最大值减谱余项
得到下界，加上三项误差得到上界。n=96 时最坏峰值向外取整为
[5.4373, 5.4571] mK，仅针对上述数学模型，不含舍入和光学误差，非实测。

### Can a second volume reading settle 5 mK? / 再测一个体积够吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.cube_ambiguity
python -m benchmarks.cube_ambiguity --n 192 --cells 384
```

Retain the original detector interval. Consider one extra reading with
independent ±0.2 mK error, either repeating the detector or averaging
over a 10 nm cube adjacent to a top corner. Coordinates in the output
are in nm relative to the block's lower corner. The quantity below is
the greatest peak difference between two shares fitting the original
interval and a common extra reading. These are separate experiments.

| Extra box / 补测区域 | Corner in bench nm / 台架角点 | Ambiguity mK / 峰值差范围 |
|---|---|---|
| original | repeat / 重复 | [0.6108, 0.6196] |
| first | (−20,20,20) | [0.4059, 0.4183] |
| second | (60,−60,20) | [0.3930, 0.4053] |

The second corner has less worst-case ambiguity in the finer computation.
At 320 cells the two corner bounds still overlap. Even at 384 cells, for
the second corner, shares near 0.615695 and 0.559957 admit the same
3.7827464 mK reading while their peaks lie on opposite sides of 5 mK.
Use the unrounded witnesses in the output. This is synthetic, with the
same exclusions as above and no instrument resolution claim.

A lower bound on the absolute extra probe slope limits share separation
to twice the error divided by that bound. On the outer interval, use
the peak secant above and the temperature at a common witness point
below. The latter is affine, so it suffices to check vertices of the
pair square cut by the separation strip. For a lower witness, choose
an inner pair and explicitly check a common reading against both
series radii. Failure to find such a pair leaves only a zero lower
bound. Different outer witness points leave the comparison unresolved.

固定原观测区间，另一次观测独立误差 ±0.2 mK。三种补测各自单独进行。
表中为能同时满足原观测和同一补测读数的两个分流之间最大峰值差的包络。
用补测斜率绝对值下界限制分流间距。外集上以峰值割线为上界，共同空间
见证点温升为仿射下界，在分流对可行多边形顶点求差。内集上显式核验
同一读数及两个级数余项。网格 320 格时两角结果仍重叠，384 格时第二角
最坏歧义较小，但仍有共同读数对应 5 mK 两侧。见证请用输出完整精度。
仅合成对照，未证明实际探头可达此空间分辨率。

### Check film samples before projection / 投影前逐光线核对

With the read-only [Photonics checkout](https://github.com/JunLin615/os-photonics/tree/d923b4db4a2ad3efc85ff4fd85db709d5a736c7b)
at ../os-photonics, request detail and inspect the installed CLI:

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),summary=False)))' < studies/beam.json |
  node ../os-photonics/os_photonics/cli.cjs |
  os-physics --beam - examples/assembly.json --fields metadata/optical_audit,projection
```

For non-null samples supply one R,T,A triplet of film fractions per
ordered incident ray. Multiply by the incident watts. Check nonnegative
exit powers, energy closure, absorption against each heat point, then
reflection and transmission totals for each band, all with the existing
absolute watt tolerance. film_samples reports the count and worst local
discrepancy. The synthetic 532 nm input gives 0.3848402492 W mapped,
zero uncovered watts and zero projection distance. The largest local
discrepancy is about 4.44e−16 W on Node 24.22.3 and CPython 3.12.14.
This checks consistency only. Without detailed samples the previous
aggregate or incident-ray checks still apply. For three collinear
equally spaced rays, changing heat powers [0.25,0.5,0.25] W to
[0.375,0.25,0.375] W preserves total and centroid but changes the
local heat and fails the detailed check.

使用上方固定只读 Photonics 版本。samples 非空值时按入射光线顺序
逐条给出膜层 R、T、A 份额，乘入射瓦数后核对出射功率非负、能量
闭合、各点吸收与热源一致，再按波段核对反射和透射总量，沿用原瓦数
绝对容差。film_samples 报条数与最大局部差。合成例映射约
0.3848402492 瓦，未覆盖功率与投影距离均为零。仅核对一致性。
无明细时保留原汇总或入射光线检查。三个等距共线点按上例重分配
热量，总量和质心都不变，仍会被明细检查识别。

### Same beam, different arrival times / 同束光各点分时吸收

Use a clean read-only checkout at the revision below and installed Physics.

```sh
rev=cebabf54cf31d0c027f3bde8eefab2b121ea5a86
test "$(git -C ../photo56 rev-parse HEAD)" = "$rev" &&
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),summary=False)))' < studies/beam.json |
  node ../photo56/os_photonics/cli.cjs |
  python -m benchmarks.beam_events "JunLin615/os-photonics@$rev" |
  os-physics - --fields metadata/beam_events,history
```

`os_physics.photonics.beam_events` audits a beam as above and projects
each sample separately to exterior triangles. Multiply its absorbed watts
by the integral of its relative power (equivalent_s). Supply event times
independently of the optical calculation. Use assembly geometry, frame
and projection tolerance with **separate** dense thermal matrices on all
nodes, including bath conductance to a common reference. The assembly
boundary conditions and materials are unused. The returned thermal_pulses
case retains projection reports and the energy ledger. This assumes
linear absorption and instantaneous deposition for thermal purposes.

The synthetic 1 W beam with 1 ms equivalent time per point maps
0.3848402492 mJ. Independent nodes with C=0.002 J/K, G=0.004 W/K receive
their pulses at 0.25 and 0.75 s. At 1 s, q exp(−G(1−t)/C)/C gives rises
of 8.68663 and 93.09599 mK. Both projection distances and lost watts are zero.

用上方只读固定版本。逐点核对并投影到外表面三角形，将吸收瓦数乘以
各点相对功率的时间积分，时刻由调用方另给。沿用装配几何、坐标系和
投影容差，按全节点顺序另给稠密热容、热导矩阵（含到共同基准的热导），
不沿用装配材料与边界。输出可回放的热脉冲输入及逐点投影和能量账。
假定线性吸收、瞬时热化。合成例两点各等效 1 ms，映射约 0.38484 mJ，
距离和丢失功率均为零。独立节点分时受热，1 秒时温升约 8.69、93.10 mK。

### Finite illumination histories / 有限照明时程

```sh
rev=de45f3fbeec056cd155564edd5ad4cc2ea44c973
test "$(git -C ../photo57 rev-parse HEAD)" = "$rev" &&
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),summary=False)))' < studies/beam.json |
  node ../photo57/os_photonics/cli.cjs |
  python -m benchmarks.beam_events "JunLin615/os-photonics@$rev" --bounded |
  os-physics - --fields metadata/beam_events,history/0/end_range_K
```

Optional support_s gives one [start,end] in seconds per ray. offsets_s
then specifies the energy centroids. The normalized power density
integrates to one. Multiply it by equivalent_s and the audited absorbed
watts for instantaneous heating power. Set max_rate_per_s per ray to
cap that density. No incident waveform or timing evidence comes from
the optical report. With the same projected energies as above, synthetic
half-second supports and 4/s ceilings give end rises of 8.7774–9.3289
and 94.0687–99.9788 mK (rounded out). The centroid impulse remains a
reference and need not be feasible under a finite ceiling.

每条光线可给秒计的 support_s 起止窗，offsets_s 此时是能量重心。
归一功率密度积分为一，乘 equivalent_s 和已核对的吸收瓦数得到瞬时
入热功率。max_rate_per_s 可限制该密度。光学报告不提供时序证据。
同样投影能量下，合成半秒窗、每秒 4 的密度上限给出末温升约
8.7774 至 9.3289、94.0687 至 99.9788 mK。重心瞬时脉冲仍作参考，
未必满足有限功率约束。

### Does the interval include its limiting pulses? / 区间包含极限脉冲吗？

From the previous bounded illumination pipeline, save the JSON emitted by
benchmarks.beam_events before calling the thermal solver. Recheck with

```sh
python -Werror -m benchmarks.beam_bounds < ../events.json
```

For independent initially cold nodes with one nonzero ray per heated
node, compare the reported end rise and integrated rise with independent
scalar controls. The reference uses the **recorded joules**, including
any upstream rounding. A miss means the entire reference bracket is
outside the reported interval. A partial overlap is unresolved. Compare
the margins, since printing the rounded midpoints can hide a miss.
outward contains binary64 bounds for the scalar problem only.

In Python call `os_physics.pulse_reference.scalar_pulse(C,K,Q,T,[a,b],m,r)`
with capacity in J/K, conductance in W/K, heat in J, times in s and the
normalized density ceiling in 1/s. The unit mass needs width 1/r. The
minimum end rise uses that width centered on m. For the maximum, split
the width between the left and right edges to preserve the same mean.
The terminal kernel exp((t−T)K/C) is convex. Subtract the secant through
the two switching times. Its expectation is fixed for the affine part,
and the remainder is nonpositive inside and nonnegative outside. Filling
the center or the edges to the ceiling therefore attains the two extrema.
For K>0 use C ΔT + K ∫ΔT dt = Q for the integrated range. For K=0 the
integral depends only on the mean time. The reference brackets exp(−x)
by odd and even Taylor sums on [0,1/2] with outward rational rounding
after each squaring. For x≥256 use [0,2⁻²⁵⁶]. Pass the returned dictionary
and end_K or integral_K_s to outward_range for directed float endpoints.

For the fixed synthetic Photonics input at
[1b30b43](https://github.com/JunLin615/os-photonics/tree/1b30b437632fa0c22aa44cb77374e494916ee816)
the ordinary floating result missed both centered end rises and both
edge-pulse integrals by tiny amounts. The largest end discrepancy was
about 2.75×10⁻¹⁷ K. The original results remain available. The scalar
reference does not certify a coupled network, optical inputs or timing.

保存上例光束转脉冲命令的 JSON，在送入热求解器前用上述命令复核。仅限
初始温升零、相互独立且每个受热节点只有一束非零输入。采用已记录的
焦耳数。按归一密度上限 r 满功率持续 1/r 秒，居中和分占两端的两种
波形保持同一能量重心。末温升核为凸函数，扣除两个切换时刻的割线后，
中间非正、外侧非负，割线均值固定，所以两波形分别取极值。积分用能量
平衡复算，零热导时只取决于重心。指数按上式用有理数夹逼。miss 表示
参考区间完全落在原范围之外，部分相交为未决。舍入后的中点可能掩盖
差异，应查看余量。固定合成例两束的居中末温升及两端波形积分都略微
漏界。outward 给标量参照向外舍入的端点，未认证耦合热网、光学或时序。

### Do the rays share a waveform? / 两束光共用波形吗？

Run `python -Werror -m benchmarks.beam_pair < ../events.json` on the
bounded input above. Only the two heated nodes are used, in ray order.
This changes the thermal model, keeping the recorded joules and timing.
Compare the first minus second end rise (K), its time integral (K s)
and total final storage (J). The floating readout coefficients encode
one second or one J/K where needed. A true miss means the entire
extremum bracket lies beyond that floating endpoint. Compare before
rounding the reported fractions to JSON numbers.

`os_physics.pulse_reference.pair_reference` takes identical per-node
capacity C, identical bath conductance b, link conductance h and one
cold segment. The difference obeys C D′+(b+2h)D=P₁−P₂. Stored energy
obeys S′+(b/C)S=P₁+P₂, so b=0 preserves the injected energy exactly.
Use shared=True for one density translated to all centroids. Within
one channel the kernels in relative time are multiples of the same
exponential plus constants (affine at zero rate). Their sum therefore
still has its extrema at the center and edge schedules. Sum each
schedule before ordering. Independent pulses order before summation.
These marginal bounds do not imply that separate channels attain
their limits together. Unequal capacities or bath rates can mix modes
and require another argument.

对上文有界输入运行同一命令。按射线顺序取两个受热节点，保持焦耳数
和时序，另设相同节点热容 C、相同对浴热导 b、互导 h。报首减次末温差、
温差积分和最终总储能。原浮点读数按一秒或一焦耳每开尔文换算，输出前
若整个有理极值区间越过对应浮点端点，记为 miss。初温升零，单段。
按上式分离差模与储能，绝热时储能精确等于输入。shared=True 把同一
波形平移到各重心。每个通道相对时间核是同率指数加常数，零率时为
仿射函数。共用波形先按居中和两端分别求和再排序，独立波形先排序
再求和。各通道极值未必同时实现，不能直接推广到热容或浴速率不同的情形。

### Different cooling rates / 两节点散热速率不同

From a checkout of the fixed Photonics revision in ../photo67 run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
rev=1b30b437632fa0c22aa44cb77374e494916ee816
test "$(git -C ../photo67 rev-parse HEAD)" = "$rev" &&
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),summary=False)))' < studies/beam.json |
  node ../photo67/os_photonics/cli.cjs |
  python -m benchmarks.beam_events "JunLin615/os-photonics@$rev" --bounded |
  python -Werror -m benchmarks.beam_asymmetric
```

Use os_physics.pulse_pair.asymmetric_pair for two cold nodes with
capacities c,d in J/K, bath rates p,q (bath conductance divided by
capacity), link h in W/K and nonnegative heating. Write S=cT₁+dT₂,
D=T₁−T₂ for stored energy and rise difference. Then

    D′ + kD = P₁/c − P₂/d + (q−p)S/(c+d)
    k = (pd+qc)/(c+d) + h(1/c+1/d).

The signed input uses the scalar schedules above. To bound the last term,
positivity brackets storage after a unit impulse by exponentials with
rates max(p,q) and min(p,q). Convolving either with rate k at age u gives
u times the mean of exp(−ru) over rates between k and that bath rate.
This mean decreases with age. Use each support's age endpoints for the
mean factor and the known centroid for u. The correction keeps its sign
and vanishes at equal bath rates. The resulting interval may be loose.

保留合成光束的焦耳数、重心与时窗，另取两节点热容 2、4 mJ/K，
互导 2 mW/K，初温升零。p、q 是各自对浴热导除热容。上式温差
方程中，有符号输入沿用标量极值。热输入非负，单位脉冲储能夹在
最大与最小浴速率的指数之间。与速率 k 的指数卷积得脉冲年龄 u
乘两速率间 exp(−ru) 的均值。后者随年龄递减，可用时窗端点约束，
u 本身取已知平均年龄。修正项保留符号，同速率时为零，端界未必可达。

| Bath mW/K / 对浴热导 | Shared waveform D at 1 s, mK / 共用波形末温差 |
|---|---|
| 4, 8 | [−35.968,−30.111] |
| 4, 4 | [−53.442,−36.313] |
| 4, 12 | [−32.251,−13.157] |

### Keep both thermal modes / 保留两种热模态

In the same command compare modal_difference_K with end_difference_K.
For each unit-density pulse the difference kernel has two exponentials.
Let a=p+h/c, b=q+h/d. The rate separation is
√((a−b)²+4h²/(cd)), and the sum is a+b. Bracket the separation
on a 2⁻⁸⁰ /s grid. If its lower bound is zero retain the storage
enclosure. Otherwise solve for both amplitudes using the initial
difference and its derivative immediately after the impulse.

For each rate interval [l,u], pulse time s in [A,B] and final time T,
factor out exp(l(s−B)). The remaining factor is bounded between
exp(−l(T−B)−(u−l)(T−A)) and exp(−l(T−B)). Multiply by the signed
amplitude interval. Use the lower and upper coefficients separately
to form pointwise envelopes. Sum equal relative-time kernels before
bounding their expectations for a shared waveform. Intersect with
the storage enclosure. Shared final ranges for bath pairs (4,4) and
(4,12) mW/K tighten to [−44.562,−40.984] and [−30.047,−21.945] mK.

同一命令比较 modal_difference_K 与 end_difference_K。由两衰减率之和
与差求各速率范围，再用单位脉冲后温差和导数求带符号幅度。若速率差
下界为零则沿用储能界。否则提取上式指数，剩余因子在整个支撑区间
取界，分别用系数下端和上端生成逐点包络。共用波形先合并同一相对
时刻的核，再用曲率和二阶矩取界，最后与储能界求交。两组不同浴速率
下的共用末温差界如上，不保证端点可达。

### Floating slot propagation / 分时段浮点传播

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.beam_pair_roundoff`.
These are synthetic controls with capacities 1 and 2 J/K and pulses
of 1 and 2 J. For each relative half-second support the center schedule
powers the middle two eighth-second slots and the edge schedule the
other two. Propagate each slot by an augmented 3×3 matrix exponential.
Compare against modal_difference_K at the stored binary endpoints.
With NumPy 2.6.0 and SciPy 1.18.1 here, 36/54 binary results were
strictly inside, eight equalled an endpoint and ten were outside.
All 54 independent 70-digit calculations were inside the closed
bounds. The largest absolute binary discrepancy against that calculation
was below 3.63e−16 K. This numerical comparison does not certify expm.

合成对照热容为 1、2 J/K，两脉冲各 1、2 J。在各自半秒支撑区间内，
居中方案开中间两段，两端方案开其余两段，每段 1/8 秒。增广矩阵
指数逐段传播。本环境 54 个浮点结果有 36 个严格在界内，8 个等于
端点，10 个在界外。70 位独立计算均在闭区间内。两算法最大绝对差
小于 3.63e−16 K，无矩阵指数舍入误差保证。

### Shutter change on one heating history / 同一加热历程上的曝光变化

With the bounded beam events above, run
`python -Werror -m benchmarks.beam_asymmetric --exposure-s 0 .001 < ../events.json`.
Use the first millisecond after heating. For shared pulses at bath
conductances (4,4) mW/K the end and exposure intervals overlap, yet
the mean minus the end is positive, [43.302,48.608] µK. For (4,12)
mW/K it is [55.761,73.117] µK. These use the recorded synthetic ray
energies 7.786156213541542e−5 and 3.069786870616359e−4 J.
The thermal schedule and time constants are downstream assumptions.

用上文有限密度的合成光束事件，在停热后首毫秒取平均。对浴热导
(4,4) mW/K、共享波形时，末值与曝光温差范围相交，但曝光均值减末值
在 [43.302,48.608] µK 内。换成 (4,12) mW/K 后为 [55.761,73.117] µK。
光束等效能量见上，热输入时序与时间常数均由下游假设。

With the same events run
`python -Werror -m benchmarks.beam_asymmetric --exposure-s .001 .002 --reference-s 0 .001 < ../events.json`.
For the shared waveform the second millisecond mean minus the first
is enclosed by [86.454, 97.043] µK for (4,4) mW/K and
[111.187, 145.801] µK for (4,12) mW/K. These synthetic results use the
same two pulse energies. They compare post-heating shutters only.

用相同事件执行上式。共享波形时，停热第二毫秒平均温差减去首毫秒
平均温差，浴热导 (4,4) mW/K 得 [86.454, 97.043] µK，(4,12) mW/K
得 [111.187, 145.801] µK。沿用两束合成输入能量，只比较停热后曝光。

## Beam points on a cooled Cartesian face / 光线点功率到散热面

```sh
os-physics --run-example workflow/beam --fields steps/beam/fields/mapping,steps/heat/fields/temperature_K
os-physics --example analysis/beam_face > face.json
os-physics --analysis beam_face face.json --fields case,mapping,optical
```

The offline synthetic example bins 0.1 and 0.3 W into two patches on z−.
To substitute an actual program output, generate beam-result.json with the
first command at the top of this page, then run

```python
import json
from pathlib import Path
from os_physics import examples, solve
from os_physics.photonics import beam_face

job = examples.load("analysis/beam_face")
job["calculation"] = json.loads(Path("beam-result.json").read_text())
fields = beam_face(**job)
print(fields["mapping"])
print(solve(fields["case"])["temperature_K"])
```

[Photonics dbddfad](https://github.com/JunLin615/os-photonics/tree/dbddfada8c0d31569f14a1f400ef1fc3970abbda)
with Node 24.22.3 and studies/beam.json gave 0.3848402492 W and cell
temperatures 302.7022 and 304.9930 K. This is a synthetic coupling check.
Use one optical calculation in the grid frame on a free or cooled face without
existing absorption. In transient runs this single map repeats. The assembly
beam checks above apply. The plane gap must be within tolerance_m. Tangential
positions must lie inside the closed rectangle. Internal edges belong to
the increasing-coordinate cell. Patch indices are zero-based in axes order.
Powers add within each patch. Check centroid_shift_m (patch centers minus
input, power weighted, null for zero power). Pixel averaging cannot recover
subcell peaks. For extended rectangular pixels see [thermal](thermal.md).

离线例为合成数据，分别沉积 0.1 和 0.3 W。可替换 calculation 为上方光学
程序输出。仅用于同坐标系、尚未给吸收图的无散热面或对流、辐射冷却面。稳态或全时段固定热源。
核对功率、离面距离和覆盖范围。内边界归坐标增大侧，外缘纳入末格。
按 axes 顺序给从零开始的面片索引。同格累加，报告按功率加权的格心
相对光点的重心偏移。格内平均无法给出亚格温度峰值。

### Time-dependent scans / 多时段扫描

```sh
os-physics --run-example analysis/beam_series --fields absorbed_J,rise_K,mappings
os-physics --example workflow/scan > scan.json
os-physics --workflow scan.json scan.json --fields steps/coupon/fields/fields/snapshots/1/structure/displacement_m,steps/surface/fields/pose
```

Use `os_physics.photonics.beam_series` with a transient case. Supply a
dictionary of named beam calculation objects and one name per time interval
in schedule. Repeat names to hold an exposure or use null for darkness.
Each map is constant within its interval. On a grid select face. On an
assembly set triangles and leave primary absorption and power_scale unset.
An import_solid case can serve as structure with loads intact. Use
snapshot_indices to save mechanical fields. Named sources prefixed beam_
are added to existing heat sources. The assembly's own tolerance_m, if
present, controls mesh projection. Each distinct beam stores a scale
vector spanning all intervals, so reuse names for long dwells.

The synthetic workflow applies the same light separately to two receivers
with different geometry and cooling. Do not add their energies. Inspect
absorbed_J for beam energy alone, fields/intervals for the full heat ledger
and rise_K for changes since time zero. The coupon fixes the sloped face,
holds node 3 at 300 K and samples the illuminated base after cooling.
Recheck node numbering and observation points after remeshing. The surface
step separates rigid pose and residuals and reports missed point 4.
No optical feedback or interpolation between mechanical snapshots.

合成例以名称逐时段选取独立光学计算，重复名称可保持光照，null 为关光。
网格用 face，装配用 triangles，主热源留空，额外热源保留，beam_ 前缀用于
扫描。可直接绑定 import_solid 的 case，保留载荷。两接收体独立比较，能量
不可相加。absorbed_J 只计光束，fields/intervals 含其他热源，rise_K 相对
初温。试件斜面固定，节点 3 恒温 300 K，换网后复核编号和测点。
snapshot_indices 选择力学快照。冷却后输出受光面位姿与残差，漏点序号 4。
单向传递，区间内光源恒定，无快照间插值。可用以下脚本独立核对合成例。

With OS Photonics checked out next to this repository, run
`python -m benchmarks.scan_check` from the Physics root for an independent
three-node heat balance and constrained expansion check. The sibling
checkout is needed only for this check.

### Scan a clamped assembly / 扫描预紧装配

```sh
os-physics --run-example workflow/contact_scan --fields steps/mount/fields/case/metadata/beams/scan/absorbed_J,steps/mount/fields/result/history/1/structure/ties,steps/detector/fields/samples/1
```

Supply a beams dictionary to import_contact. Each name selects one
face [body, group], calculations and schedule as above, one name or null
per stage. An optional placement gives frame, target_frame, transform_source,
rotation and translation_m. Transform audited heat points once, using
target = rotation times input plus translation. The supplied optical
results must already represent absorption for the specified incidence.
Check registered points, nodal powers and centroid shifts under
case/metadata/beams. A missed point rejects the run. Multiple beams
add to the uniform stage heaters. The model projects on the original
mesh and holds the source on those material points during deformation.

The offline example applies 0.4 W for 1 s, moves the spot for 2 s,
then switches off for 7 s. A separate passive ray measures two virtual
targets. The two calculations from benchmarks.scan_check instead give
0.3848402492 W and 24.581 N tension at 3 s. The check compares the first
moment, insulated energy storage and tie constitutive equation. It uses
the computed end displacement, so it does not independently solve contact.

import_contact 可给 beams 字典。每束指定 face 为 [实体, 面组]，
calculations 与 schedule 沿用前述约定，每步一个名称或 null。
可用 placement 指定源、目标坐标系和有来源的旋转平移。先核对光学
结果，再对吸收位置变换一次，入射条件由光学侧给定。核对
case/metadata/beams 的位置、节点功率、重心偏差，漏点拒算。多束
与均匀面热源相加。热源附着于原网格材料点，无变形后重新追迹。
离线例 0.4 W 照射 1 s 后换点 2 s，关光 7 s。另以被动光线测虚拟
靶标。跨仓合成复算为 0.3848402492 W，3 s 张力约 24.581 N。
核对一阶矩、绝热储能和紧固件本构，端位移取求解值，未独立求接触。

## Replay hot coating hits / 热态膜系逐点复核

```python
from os_physics import examples, photonics
case = examples.solve("workflow/stack_scan")["steps"]["mount"]["fields"]["case"]
jobs = photonics.stack_requests(case)
# Send each job["request"] to OS Photonics in order.
# report = photonics.check_stacks(case, calculations)
```

Each native request uses a local bench with axes parallel to the assembly,
origin at the deformed hit (origin_m in frame), and one s-polarized ray at
zero. Retain job metadata for assembly coordinates, beam, stage, index and
temperature. Returned inputs must match. After checking point and band
balance compare all three powers separately. This checks converged hits,
without feeding external results back into iteration. With trusted sibling
checkouts run `python -m benchmarks.stack_check` from Physics. Synthetic
four-hit comparison with OS Photonics 0ec0d8edc5a5d4d9ff65658aa5530b1117c15662
and Node 24.22.3 gave maximum absolute difference 2.50e−16 W.

每个原生请求把局部台架原点移到变形后的交点，坐标轴与装配平行。
按序传入 request 并保留任务中装配系原点、光束、步号、光线序号及温度。
回传输入须一致。核对位置、波段热账后分开比较反射、透射和吸收功率。
仅复核收敛结果，不将外部求解嵌入迭代。同级可信检出可运行上述跨仓命令。
四个合成交点的最大绝对差约 2.50e−16 W，未用实测数据。

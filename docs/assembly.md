# Absorbed power to surface motion / 从吸收功率到表面运动

```sh
os-physics --fields temperature_K,balance_W,projection examples/assembly.json
```

Use a [solid](solid.md) structure without delta_K. Provide exterior triangles
and [integrated point power](transfer.md) in the same bench frame. The example
uses the [shared synthetic coordinates](https://github.com/JunLin615/os-photonics/issues/7).
A miss aborts the solve. Inspect coverage separately with transfer.
Each material has a scalar or [tensor](#directional-conduction--方向导热) conductivity_W_mK. fixed_K imposes
nodal temperatures. The rest of the boundary is insulated except for applied
power. The linear tetrahedron conduction matrix integrates conductivity times
shape-gradient dot products over volume. flux_W_m2 is the cell heat flux vector.
Positive sink_W means heat removed. balance_W is extraction minus declared input.
Temperature minus reference_K drives the static solve. observe selects node
indices for an equal-weight [pose fit](transfer.md).

One right tetrahedron with 1 mm legs reduces to three branches of 1/60 W/K.
One watt exits at node 3. Node 0 rises 60 K and node 1 another 45 K. The
1.125 µm x growth follows from mean rise of 56.25 K. This tests bookkeeping
and interpolation. Point loads and point sinks in a continuum give singular
fields. Use distributed patches and mesh refinement for physical predictions.
Depth-dependent absorption is lost on projection. The mechanical response is quasi-static without feedback.

算例与 Photonics 约定同一右手 bench 坐标、米制点位置及积分瓦数。投影漏点时
终止。四面体按材料索引指定标量或张量导热率，给定节点恒温，未加载边界绝热。
热流向量单位 W/m²，散热为正，平衡差为散热减声明的总功率。节点温度减参考
温度后单向传入静力学，观察节点等权拟合位姿。直角四面体三支热导均为
1/60 W/K，1 W 经节点 3 散出。仅用于合成接口校验，点热源和点散热存在奇异性，
请用分布面载并检查网格收敛。表面投影丢失深度信息，机械响应按准静态处理，未考虑反馈。

## Heater pulse · 脉冲加热

```sh
os-physics examples/assembly-pulse.json --fields history_K,intervals,pose_history
```

For transient conduction supply strictly increasing times_s starting at 0,
positive initial_K per node matching fixed_K, and volumetric capacity_J_m3K
per material. Each linear tetrahedron contributes one quarter of its total
heat capacity to each vertex. An insulated body can use an empty fixed_K.
Optional power_scale multiplies the same projected spatial pattern by a
nonnegative factor per interval, default 1. Include all switching times.
projection remains the unscaled reference. Implicit Euler takes one step per
interval. history_K includes time zero. Top-level fields describe the final
state and balance_W is extraction plus storage rate minus declared scaled
power. Each intervals row records input_J minus sink_J and stored_J as
imbalance_J, with endpoint extraction and the maximum free-node residual_W.
For selected time indices in pose_indices, pose_history reports quasi-static
fits relative to the same original geometry. Inertia and thermal feedback
are omitted. The mechanical time scale should be short compared with heating.

The synthetic example fixes node 0 at 300 K. Its three branches each have
a time constant of 10 ms. For a 1 W pulse of that duration, node 1 receives
0.75 W and the thermostat directly absorbs 0.25 W. One implicit step predicts
a 22.5 K rise, versus the continuous 45(1−exp(−1)) ≈ 28.45 K. The coarse
example deliberately exposes time error despite near-zero energy imbalance.
At 80 equal steps the discrepancy is below 0.11 K. Refine the mesh separately.

瞬态四节点单元将体积热容 capacity_J_m3K 乘单元体积后均分到各顶点。times_s
从零递增，逐节点初温 initial_K 须与恒温约束一致，绝热体可用空 fixed_K。
power_scale 逐时段缩放同一空间功率分布，默认 1。请显式加入开关时刻。每段
后向欧拉一步，history_K 含初值。projection 保留未缩放分布，末态 balance_W
为散热加储热率减输入功率。intervals 中 imbalance_J 为输入减散热与储能变化。
pose_indices 选择时刻编号，pose_history 相对初始几何进行准静态拟合，忽略惯性
与热反馈，适用于机械响应明显快于温变的场景。

合成例节点 0 恒温，节点 1 的时间常数为 10 ms。加热一个时间常数时，单步温升
22.5 K，连续解约 28.45 K。即使能量守恒，时间误差仍明显。改为 80 步后误差小于
0.11 K，还应单独检查网格加密误差。

## Nonmatching thermal interfaces · 非匹配网格热界面

```sh
python benchmarks/interface.py | os-physics - --fields thermal_interfaces,balance_W,temperature_K/0
python -m unittest discover -s tests -p test_interface.py
```

Place all bodies in one structure with independent node numbers. For
each thermal_interfaces entry give a and b (lists of exterior triangles
in global node numbers, both wound outward) and positive h_W_m2K.
Patches must coincide, be planar and have complete [overlap](overlap.md).
The optional per-interface tolerance_m bounds distance to the reference
plane, default 1e−10 m. An exterior face may belong to only one interface.
Mechanics still needs independent constraints on every body. This interface
models a constant thermal path with no mechanical tie or pressure feedback.

Each overlap quadrature sample gives a row B of side A shape functions
and negative side B functions. Add Bᵀ h w B to conduction for area weight
w. A common temperature gives zero exchange. At the final state heat_W
is positive A to B and max_jump_K is the largest absolute difference
at quadrature samples. intervals.interface_J records internal transfers
in input order using the backward Euler endpoint. These cancel from the
external energy ledger. Inspect plane and coverage errors separately.

The synthetic example joins a 2 × 2 grid to a 3 × 3 grid. Each slab
has thickness 0.01 m, area 0.0001 m² and conductivity 10 W/(m K).
With h = 1000 W/(m² K), all three resistances are 10 K/W. From a
1 W source to the 300 K sink, expect 330, 320, 310 and 300 K in order.
The transient test separately balances input, source-body storage and
interface exchange. No interface heat capacity or measured properties.

在一个结构中为不同实体独立编号。thermal_interfaces 逐项给两侧外向三角形
列表 a、b 和单位面积热导 h_W_m2K。要求共面、完全覆盖，面不可重复。用
重叠区积分组装两侧温差的热导矩阵。热流由 a 到 b 为正，max_jump_K 为积分点
最大绝对温差。瞬态每步 interface_J 按输入次序列内部交换能量，不能重复
计作外部散热。机械约束仍须各自给定，无机械绑定、压强反馈或界面储热。
算例两侧采用 2×2 和 3×3 网格，三段热阻各为 10 K/W，1 W 时依次为
330、320、310、300 K。数据为合成，另核对瞬态热源侧储能和界面传热。

## Independent baths / 独立热浴

Optional `thermal_baths` entries take outward exterior triangle `faces`,
constant positive `h_W_m2K` and positive `bath_K` (scalar or one value per
transient interval). No triangle may repeat across interfaces and baths.
Use `fixed_K: {}` for bath-only anchoring. For each triangle of area A,
integrate outward flux h(T−bath_K) with matrix hA(I+11ᵀ)/12. This is
independent of mechanical springs and pressure. Final `thermal_baths`
rows give area_m2, bath_K and signed extraction heat_W. Nodal sink_W
reports fixed-temperature reactions only. Interval bath_J in input order
is already included in total sink_J. An analytical unit cube with k=1,
baths 300 and 310 K and h=2 and 1 on opposite x faces gives T=302+4x K
and 4 W into the cold bath (test_baths.py).

可选 thermal_baths 逐片指定外向表面三角形 faces、正面热导 h_W_m2K 和正温度
bath_K（常数或每时段一个值）。与热界面间不得重复用面。仅由热浴定温时
传空 fixed_K。按上式对线性温度积分，与支承刚度、压力独立。输出各片面积、
末时段浴温和带符号散热功率，正值流出实体。sink_W 只含恒温节点反力，
时段总散热 sink_J 已含按输入顺序的 bath_J。单位立方体两侧串联热阻
0.5+1+1 K/W，温差 10 K 时向冷浴散热 4 W。

After the [spatial study](spatial_budget.md) setup with read-only Photonics
927c434ccde92c9e6d19a51ff88529258ddf7140, run

按[空间误差研究](spatial_budget.md)配置上述只读 Photonics 提交后运行

```sh
python benchmarks/bath_tilt.py
python benchmarks/bath_tilt.py --emit 0 | os-physics - --fields thermal_baths,balance_W
```

Same synthetic s=8 footprint and n=4 mirrored mesh, quadratic mechanics,
bench frame and 15 entrance gauges as support_loads.py. Replace the fixed
root thermostat with a 300 K bath at h=1e9 W/(m² K). Add a separate bath on
the 0.2 µm backing. Both areas are 8e−14 m². Root stiffness is 1.3e17 N/m³.
Backing normal and tangent columns are multiples of that value.

沿用同一合成光斑、网格、二阶力学及 bench 系入口面 15 个测点。端面改为
300 K 有限热导热浴，背带另设热浴。法向与切向刚度列为端面刚度的倍数。

| normal 法 | tangent 切 | backing h W/(m² K) | bath K | peak K | tilt y µrad |
|--:|--:|--:|--:|--:|--:|
|1|1|1e9|300|368.356|−14.711|
|10|1|1e9|300|368.356|−6.285|
|1|10|1e9|300|368.356|−21.857|
|1|1|1e8|300|382.349|−2.577|
|1|1|1e9|305|371.329|−12.288|
|1|10|1e8|300|382.349|−19.682|

Full coverage, 1.402383858 mW mapped, absolute balance below 7e−16 W.
At equal stiffness the weaker backing heat path raises peak temperature
yet reduces tilt magnitude. Stiffness effects depend on heat transfer.
These are discrete sensitivities without measured properties or a sign bound.

全部覆盖，映射功率 1.402383858 mW，平衡差绝对值小于 7e−16 W。等刚度下
背带热漏减小时峰温更高，倾角绝对值反而更小。刚度效应取决于热路。
仅为离散灵敏度，无实测参数和符号误差界。

## Two supported faces / 双面支承

```sh
python benchmarks/bath_slab.py
python benchmarks/bath_slab.py --emit 8 64 | os-physics - --fields structure/foundation_resultants,balance_W
```

Independent synthetic continuum check. A 1 mm cube, insulated on its sides,
starts at 300 K. Both z faces see a step to 305 K with h=24000 W/(m² K).
At t=0.1 s, half thickness L=0.5 mm, k=6 W/(m K), C=2.4 MJ/(m³ K),
Bi=hL/k=2 and Fo=kt/(CL²)=1. With z measured from the midplane, expand
(305−T)/5 in cos(μz/L). The boundary gives μ tan μ=Bi. Projecting the unit
initial value gives weights 4 sin μ/(2μ+sin 2μ), decaying as exp(−μ²Fo).
Use cos μ for either face and sin μ/μ for the volume mean. The first three
roots reproduce the twelve-root reference to relative 1e−12 here.

The faces rest on normal springs k₋=2e12 and k₊=5e12 N/m³ with no shear.
At zero Poisson ratio, axial strain is σzz/E + αΔT independently of
in-plane stresses. With no body force and free sides, the section-average
axial stress is constant. Integrating gives mean compressive pressure
p=2Lα〈ΔT〉/(2L/E+1/k₋+1/k₊) and mean z motions −p/k₋, +p/k₊.
For E=70 GPa and α=20 ppm/K, face temperature is 304.123997 K, volume
rise 3.489206 K and motions −48.848889 and +19.539555 nm. These are
area averages, without a uniform local-stress assumption.

Standard split, 2×2 in plane. Errors are computed minus reference.
The script also mirrors all three axes. Thermal surface means follow
from integrated bath powers. Refining time alone can expose a larger
spatial error previously hidden by cancellation.

| layers 层 | steps 步 | surface 表温 mK | volume 体均 mK | bottom 下表面 pm |
|---:|---:|---:|---:|---:|
|2|8|+10.57|+57.09|−799.2|
|2|64|+79.62|+156.08|−2185.1|
|4|64|+11.31|+22.50|−315.0|
|8|64|−4.18|−6.47|+90.6|
|8|256|+2.64|+5.28|−73.9|
|16|256|−1.07|−1.67|+23.4|

独立合成连续体对照。1 mm 立方体侧面绝热，初始 300 K，两端热浴阶跃至
305 K。按上述材料常数和半厚度，0.1 s 时 Bi=2、Fo=1。以中面为原点对
无量纲温差作余弦展开，由两侧换热条件求根，对初值投影后按指数衰减；
取端点及体平均即得表温和平均温升。此时前三根与十二根参考相对差小于
1e−12。泊松比为零，轴向应变与面内应力解耦，两端仅法向支承，无体力，
各截面平均轴向应力相同，沿厚度积分得上式平均压力和两面平均位移。
无需局部应力均匀。表中取面内 2×2、标准剖分，计算值减解析值，表温由
热浴总功率反推。脚本也计算三轴镜像剖分。粗网格下时空偏差可能抵消，
只加密时间后误差反增。无实测，不给局部应力或实际倾角误差界。

Each thermal bath also reports `mean_temperature_K` on the solid side at
the final time, using the integrated linear triangle weights. See
[fit bias](identify.md#discretization-bias-in-bath-fits--热浴辨识的离散偏差).
各热浴另报末时刻实体侧面积平均温度，按线性三角形积分，可用于上面的辨识偏差对照。

## Gray radiation · 灰表面辐射

```sh
os-physics examples/radiation.json --fields radiation,temperature_K,newton_iterations,balance_W
python -m unittest discover -s tests -p test_radiation.py
```

Each radiation entry gives outward exterior faces, emissivity in (0,1]
and positive surroundings_K, constant or per interval. A face can also
convect through thermal_baths, but cannot belong to an interface or
another radiation patch. Assume an unobstructed large black enclosure
with view factor one. No mutual irradiation or shadowing. Use a separate
absorptance model for illumination such as [voxel heat](photonics.md).

Outward flux equals emissivity times σ times (T⁴ − surroundings_K⁴),
σ = 5.670374419e−8 W/(m² K⁴). A 4 by 3 Gauss rule on the mapped triangle
integrates the degree-five P1 residual and tangent. Damped Newton starts
at reference_K for steady free nodes or the previous temperature for
implicit Euler, stops at relative correction 2e−13 and fails after 40
iterations or unsuccessful backtracking. Check residual_W and balance_W
for poor scaling. newton_iterations describes the last solve and appears
per interval too. radiation.heat_W and intervals.radiation_J are positive
outward, already included in balance_W and intervals.sink_J.

The synthetic 1 W load has the same linear nodal weights as uniform flux
on 0.005 m². The equilibrium fourth power is 300⁴ + 1/(0.8 σ 0.005),
giving 334.429520 K. This checks the discrete source and radiation law.
A real point source would give a nonuniform field. Tests separately check
a nonuniform triangle by polynomial integration and a two-step pulse by
scalar root finding with independent quadrature.

radiation 每项给出朝外三角面 faces、发射率 emissivity（大于零且至多为一）
和恒定或分时段的黑腔温度 surroundings_K。允许同面对流，禁止与传热界面
重叠或重复计入。只适用无遮挡、视因子为一的大黑腔，不计算面间互照。
线性温度场的四次方通量乘形函数后按五次多项式积分，稳态及后向欧拉用
阻尼牛顿法，每步查看迭代次数、残差与热账。向外为正，分面组辐射能量
已包含在总散热内。合成例离散热载荷等效于均匀面热流，预期 334.429520 K。
物理点热源不满足均温条件。另以非均温多项式与脉冲标量求根作独立对照。

## Affine conductivity · 线性温变导热率

```sh
python benchmarks/conductivity.py
python benchmarks/conductivity.py --emit | os-physics - --fields cell_conductivity_W_mK,newton_iterations,balance_W
```

With optional conductivity_law, specify one slope_W_mK2, reference_K
and inclusive range_K pair **per material**, e.g.
`{"slope_W_mK2":[0.02],"reference_K":[300],"range_K":[[290,400]]}`.
The conductivity_W_mK entries are the values at these material references.
The assembly reference_K still sets stress-free temperature. Use zero
slope for a constant material. Keep the law positive over the entire
interval. All four nodal temperatures must lie in it, including initial
and fixed temperatures. Shared nodes must satisfy both materials.
Reduce the load or obtain wider-range data if these bounds fail.

Linear tetrahedra have constant temperature gradients. For affine k,
the conductivity evaluated at the mean of the four nodal temperatures
integrates the cell stiffness exactly for this interpolant. The
nonsymmetric Newton tangent includes the derivative of that mean.
Damped steps must stay inside each interval. Failure to find a step
does not establish that no physical solution exists. Inspect the final
cell_conductivity_W_mK, cell-average flux_W_m2, balance_W and interval
residuals. Heat capacity, expansion and elastic properties remain fixed.

For a 1 cm cube, 1 W uniform face heating, opposite face at 300 K and
insulated sides, the exact hot-face rise D satisfies D + 0.01 D² = 100,
so D = 61.803399 K. On n=1,2,4,8 bricks per edge the worst face errors
are 4.668, 1.588, 0.458 and 0.131 K. Area means are much closer.
These synthetic coefficients have no material qualification.

可选 conductivity_law 按材料给导热率斜率、参考温度和有效温区。
conductivity_W_mK 是各自参考温度下的值，装配的 reference_K 仍用于热膨胀。
材料温区内导热率须为正，初值、恒温节点和共享节点均须满足各自温区。
四顶点均温对应单元平均导热率和平均热流，非对称牛顿切线包含温度导数。
迭代越界时回退，失败不能断言物理解不存在。热容、膨胀与弹性参数未随温度变化。
合成一厘米立方体顶面温升解析值 61.803399 K，八等分时最差节点仍偏差
0.131 K，勿只看面积均温或功率守恒。

## Finite thermometers · 有限面积测温

```sh
python benchmarks/thermometry.py
python benchmarks/thermometry.py --emit | os-physics - --fields thermometers
python benchmarks/thermometry.py --fit 3 > fit.json
python -m os_physics.identify fit.json
```

thermometers maps each name (no slash) to an independent planar sensor.
Give frame, nodes_m, triangles and nonnegative nodal response with a
nonzero integral. faces identifies the receiving outward exterior triangles
by global node numbers. Wind the sensor opposite the receiver. Use the same
reference frame. The full sensor area must be covered even where response
vanishes. Set tolerance_m for coplanarity, default 1e−10 m. Rebuild faces
after remeshing and keep the sensor coordinates fixed.

The [overlap](overlap.md) quadrature integrates the product of linear
response and temperature on each clipped triangle. Divide by the response
integral. Inspect area_m2, response_integral_m2, plane_error_m and effective
centroid_m. Normalized weights apply at indices for temperature_K and
history_K including time zero. These sensors are passive, with no thermal
mass, contact resistance or motion. Optional readout filtering is below.

[Identification](identify.md) accepts thermometers/name/temperature_K
or thermometers/name/history_K/i in kelvin and conductivity_W_mK/i
bindings in W/(m K). For the [same two-layer input](volume_compare.md)
the exact top temperature is uniform, 301.635579 K. A triangular response
centred at (4.5,3.5,30) nm reads high by 52.52, 24.65 and 10.36 mK for
1, 3 and 8 depth layers with one lateral brick. On three layers a fit to
that corner alone gives k=1.015069 instead of 1 with zero degrees of
freedom. The opposite corner predicts 54.18 mK low (−7.79 prediction
standard deviations with independent assigned 5 mK uncertainties).
This synthetic holdout changes position only, without a new heat pulse.
No experimental verification or general error bound.

thermometers 按名称给出独立平面传感器网格、公共坐标系、非负顶点响应
response 和外表面三角形 faces，传感器绕向与外表面相反。全域须覆盖，
重建时更新 faces 并保持测温位置不变。交集内积分线性响应乘温度，再按
响应积分归一化，报告面积、有效质心、权重、末温及含初值的温度历史。
未考虑探头热容、热阻和运动，时间滤波可选。上例三层网格的单角拟合残差接近零，
仍将导热率高估 1.51%，对角留出低估 54.18 mK。仅位置留出，合成不确定度
为独立的 5 mK，未实测。

### Temperature-dependent heat storage / 温变热容

For transient assembly, optional capacity_law takes arrays by material
index, e.g. `{"reference_K":[300],"range_K":[[280,350]],"slope_J_m3K2":[80000]}`.
In parts.thermal key each array by material name instead. capacity_J_m3K
is volumetric capacity at each law reference, independent of the stress-free
temperature. Add slope times the temperature increment from that reference.
Capacity must stay positive throughout each interval. Every vertex must be
in range for every adjacent material. At each tetrahedron vertex integrate
the affine capacity exactly in temperature using the midpoint value times
the temperature increment and one quarter of cell volume. Newton uses the
endpoint derivative. capacity_J_K reports the final nodal tangent.
Vertex lumping still approximates spatial integration. No latent heat.

```sh
python benchmarks/enthalpy.py
python benchmarks/enthalpy.py --emit | os-physics - --fields fields/thermometers/offset/history_K
```

The synthetic warm coupon gives 312.89729 K at switch and 306.32596 K
after cooling. Holding capacity constant raises the switch reading by
92 mK, omitting radiation by 85 mK. These are separate coarse-grid
sensitivities, neither additive contributions nor measurement accuracy.

瞬态 assembly 的 capacity_law 按材料编号提供上例各数组，命名装配的
thermal 内改用材料名映射。capacity_J_m3K 在各自参考温度给出，独立于
无应力温度。线性温变热容在整个声明区间须为正，共享点须同时满足相邻
材料温区。每个顶点分配单元体积的四分之一，用温度中点热容乘温差精确
计算该点焓差，以末端热容作牛顿导数。capacity_J_K 为末态节点切线热容。
空间积分仍有集中近似，不含潜热。合成预热件关断和冷却后分别为
312.89729 和 306.32596 K。单独取消热容温变或辐射，关断读数分别增加
约 92 或 85 mK。粗网格敏感性不能直接相加，也不能视为实测精度。

Run `python benchmarks/storage_reference.py` for an independent 1D control
of this same laterally uniform coupon. Cell-centred finite volumes use
harmonic interior conductance, an integrated half-cell conductivity at
each end, nonlinear wall balance and adaptive BDF restarted at switch.
The surface temperatures just before switch and after cooling are
313.46156 and 306.05943 K with 160 cells per material. Differences from
80 cells are under 0.24 mK. This is a refinement indicator only.

The 2×2×2 four-step-per-leg case above misses switch by −564 mK, exceeding
either material or radiation sensitivity. For 4×2×2 bricks per part,
16 then 64 steps per leg give +5.95 then +67.65 mK. With 4×4×4 and 64
steps the difference flips to −41.72 mK. A small error at one resolution
can mask time and transverse discretization effects at the offset sensor.

同例用独立一维有限体积复算，要求横向均匀。内部调和热导、两端半格
导热率积分、非线性壁面平衡，切换时重启自适应 BDF。每种材料 160 格
所得关断前和冷却后温度为 313.46156、306.05943 K。与 80 格相差不到
0.24 mK，仅作加密指标。原粗网格关断偏差 −564 mK，大于上述两项敏感性。
每件 4×2×2 格，每段由 16 加至 64 步，偏差由 +5.95 增至 +67.65 mK。
横向再加密至 4×4×4 格则变为 −41.72 mK。单档误差小可能源自相消。

### Offset thermal patches / 错位热界面

```sh
os-physics examples/partial.json --fields fields/thermal_interfaces/0/mean_jump_K,anchors/heater/mean_temperature_K,fields/balance_W
```

In parts.thermal.thermal_interfaces replace triangle arrays a and b by
face anchor names. Leave the parts mechanically separate and constrain
each. By default both patches must fully overlap. To integrate a partial
planar intersection give expected overlap_m2 (positive, relative agreement
within 1e−9). This also works for direct assembly inputs. Use anchor
expected_bounds_m to detect equal-area shifts. The remaining area is
insulated at this interface. The entire input faces are reserved, so
they cannot also receive bath, radiation or another interface.

Each side reports covered_fraction in triangle order and outward_W on
the listed global nodes at final time. These are consistent nodal heat
rates, positive leaving that body. The area mean temperature difference
mean_jump_K is signed a minus b. For the synthetic example only 80 mm² of
each 100 mm² face conducts. At 1000 W/(m² K), 1 W implies a 12.5 K mean
jump. Spreading also changes the heater temperature. A 2×3 against 3×2
mesh gives 343.0995 K there, a discretized estimate.

在 parts 的 thermal_interfaces（放在 thermal 内）中用面锚点名指定 a、b。
各体独立约束，不合并界面节点。默认要求双侧完全覆盖。可在此处或 assembly
中用 overlap_m2 指定预期交叠面积，相对差不得超过 1e−9。等面积移位可用
expected_bounds_m 另核。仅公共区域传热，未覆盖部分在此绝热，整片不能再用于
热浴、辐射或其他界面。各侧按三角形顺序报告覆盖率，按所列全局节点给末态
流出功率。合成例两片各 100 mm²，仅 80 mm² 导热，输入 1 W 后面积平均温差
（a 减 b）为 12.5 K。热扩散影响热端温度，当前离散估计 343.0995 K。

### Independent heaters / 多路热源

```sh
os-physics examples/heaters.json --fields source_W,intervals/1/source_J,temperature_K
python -m os_physics.export examples/heaters.json heaters.vtk
```

The original absorption and triangles define primary. Supply additional_sources
as a dictionary keyed by distinct names excluding primary and slash. Each
entry carries its own absorption, triangles (empty for voxel), and optional
power_scale per shared time interval. In parts.thermal use illuminated face
names instead of triangles and omit illuminated for voxel. All powers add,
including on shared faces. Check for duplicate energy. Uncovered samples
fail even if switched off. These are prescribed inputs without optical feedback.

With extra heaters, projection and power_scale still describe primary.
additional_projections retains each extra transfer and transient scale.
source_J in each interval lists absorbed joules by source.
source_W gives final applied watts by name. applied_power_W and the VTK
nodal_power_W field give the final summed nodal distribution. In the
synthetic example each heater delivers 10 mJ, first 1 W for 10 ms then
0.5 W for 20 ms on another face. Final node 2 is 343.35087 K under
backward Euler on these two steps. Refine time for physical interpretation.

主路仍使用 absorption、triangles 和 power_scale。additional_sources 按名称给
其余各路（保留 primary，名称不能含斜杠），每路独立指定吸收分布、接收三角形
和可选的逐时段倍率。共用时间节点。parts 的 thermal 中用 illuminated 面名；
体源在 assembly 传空三角形列表，在 parts 省略面名。同面重叠功率相加，注意避免
重复计入。即使关闭仍检查覆盖。无光学反馈。各步 source_J 给逐路吸收能量，
末态 source_W 给逐路功率，applied_power_W 和 VTK 的 nodal_power_W 为末态合计
节点功率。合成例两路依次加热 10 和 20 ms，各输入 10 mJ，需另查时间步误差。

### Graded interface conductance / 界面热导梯度

In a thermal_interfaces entry, add origin_m and gradient_W_m3K to
define h(x) = h_W_m2K + gradient_W_m3K · (x − origin_m) in the common
undeformed frame. Require positive h at the origin and throughout the
overlap. Each clipped triangle uses a 3×2 Duffy rule for the cubic
product of h and both linear basis functions. Inspect sample_m,
area_weights_m2, sample_h_W_m2K, jump_K and sample_W together.
integrated_W_K integrates h. mean_jump_K remains area weighted, so
multiplying it by integrated_W_K can miss correlations. The profile is
prescribed and has no pressure or opening feedback.

```sh
python - <<'PY' | os-physics - --fields fields/thermal_interfaces/0/mean_jump_K,anchors/heater/mean_temperature_K
import json
c = json.load(open("examples/partial.json"))
c["thermal"]["thermal_interfaces"][0].update(gradient_W_m3K=[0,1e5,0], origin_m=[.01,.002,0])
print(json.dumps(c))
PY
```

在未变形公共坐标系内以 origin_m 为基准，热导率沿空间按向量梯度线性变化。
交叠区域与基准点均要求正值。对裁剪三角形积分三次项。上例热导从
1000 增至 1800 W/(m² K)，平均温差 8.94953 K，热端 339.49404 K。
mean_jump_K 仍按面积加权，与总热导相乘未必等于热流。按相同索引可读
积分点位置、面积权、面热导、温差和功率。未模拟压力反馈和开离。

### Closed solid cavities / 实体闭腔辐射

```sh
python benchmarks/cavity.py
python benchmarks/cavity.py --emit | os-physics - --fields cavities/0/balance_W,cavities/0/geometry/max_correction,temperature_K/71
```

In assembly, each cavities entry takes source, faces (exterior triangles
pointing out of solid into the void), emissivity (scalar or per triangle)
and optional power and seed for [first-hit visibility](thermal.md#geometry-and-visibility--几何与遮挡).
Share vertex indices along closed edges. No face may also exchange with
another cavity, a thermal interface or external radiation. Convection is
independent. Use small opaque diffuse enclosures in the undeformed geometry.
Every triangle gets a uniform incident flux from the diffuse radiosity
solve using area means of T⁴. Integrate local emitted flux against P1
shapes and differentiate both terms in Newton's method. Inspect outward_W
per triangle, nodal_outward_W at listed nodes and interval cavity_J by
cavity then triangle. All are internal transfers. Include an external
thermal reference for steady operation.

The synthetic 50 mm heater inside a black 100 mm cavity at 300 K receives
1 W. With emissivity 0.6 its nodes span 316.64–316.76 K. The fixed wall
removes 1 W. Because the insert is convex and walls black, total emission
is insensitive to where rays hit the wall. The maximum view-factor
correction remains 0.03182 at 512 rays per triangle. Vary sampling and
refine triangles before using local wall loads. Dense exchange and
quadratic tracing cost limit scale.

assembly 的 cavities 逐项指定 source、指向空腔的实体外表面三角形 faces、
统一或逐面 emissivity，可选采样指数 power 和种子 seed。闭边共用顶点编号，
不与热界面、其他腔或外辐射重复。按面平均 T⁴ 求漫灰辐射度，入射热流在每个
三角形内均匀，局部发射仍按线性温度场积分。仅支持小型固定几何。
逐面、逐节点及各步 cavity_J 均为内交换，稳态另需热基准。合成例 50 mm
加热体受 1 W，100 mm 黑腔恒温 300 K，体节点 316.64–316.76 K。因凸体只见
等温黑壁，总热量无法检验壁上分布。每面 512 条射线的最大角系数修正仍达
0.03182，局部热量需另做采样和空间加密。

### Thermostat histories / 控温历程

```sh
python - <<'PY' | os-physics - --fields history_K,intervals/0/thermostat_J,intervals/1/thermostat_J
import json
c = json.load(open("examples/assembly.json"))
c.update(times_s=[0,.01,.02], initial_K=[300]*4, capacity_J_m3K=[2.4e6],
         fixed_K={"3":[300,320,290]}, power_scale=[0,0])
print(json.dumps(c))
PY
```

In assembly or parts.thermal each fixed_K value may be a temperature
at every times_s sample including the initial value. Constant values
can coexist. The initial value must match initial_K. Backward Euler
uses the end value for fluxes and includes storage on constrained nodes.
When any schedule is present, thermostat_J gives heat removed per step
at **all** fixed nodes in thermostat_nodes order. It is already in sink_J.
In the synthetic zero-source example node 3 supplies 3.91489 mJ then
removes 4.60254 mJ. These are ideal imposed temperatures with no controller
or contact dynamics.

assembly 或 parts.thermal 中 fixed_K 可按节点或锚点给出与 times_s 等长的
控温序列，首项与初温一致。可混用常数。后向欧拉以步末温度算热流，受控
节点也计储热。使用序列时，thermostat_J 按 thermostat_nodes 顺序列出全部
恒温和变温节点的逐步移出热量，已计入 sink_J。合成零热源例中第 3 号节点
先输入 3.91489 mJ，再移出 4.60254 mJ。未模拟控制器和接触动态。

### Prescribed surface flux / 指定表面热流

```sh
python - <<'PY' | os-physics - --fields fields/source_W,anchors/heater/mean_temperature_K
import json
c = json.load(open("examples/thermal_parts.json"))
t = c["thermal"]
del t["illuminated"]
t.update(absorption=None, additional_sources=dict(cooler=dict(surface_flux=dict(
    anchor="heater", source="synthetic cooler", inward_W_m2=-10000))))
print(json.dumps(c))
PY
```

Set absorption to null and omit illuminated (use empty triangles in
assembly) for a purely thermal boundary problem. Under additional_sources
each surface_flux uses a face anchor or, in direct assembly, faces with
outward winding. Positive inward_W_m2 heats the body. Optional xyz
gradient_W_m3 and origin_m give a signed linear profile in the structural
frame. Use the source's nonnegative power_scale schedule outside surface_flux.
The signed source_J and input_J include these applied loads. Their addition
to other fluxes is deliberate. Check for double counting. Inspect both
nodal_power_W and moment_W_m under additional_projections, since equal
heating and cooling can have zero total power. Prescribed extraction
does not model cooling hardware or limits.

无光源设 absorption 为 null，省略 illuminated，直接用 assembly 时 triangles
为空。additional_sources 中的 surface_flux 采用面锚点或直接指定外向 faces，
正号流入。可用全局梯度和基准点给线性分布，逐步非负倍率放在 surface_flux
外层。与其他输入相加，能账含符号。净功率为零也需看节点载荷与一阶矩。
例中从 100 mm² 抽出 1 W，两段串联热阻合计 30 K/W，冷端 270 K。
未模拟制冷能力限制。

### Gray wall audit / 灰壁核查

```sh
python benchmarks/gray_walls.py
python benchmarks/gray_walls.py --emit | os-physics - --fields cavities/0/emitted_W,cavities/0/absorbed_W,cavities/0/outward_W
```

Each face reports gross emitted and absorbed W excluding reflection.
Use outward_W for their signed difference, computed with a common
temperature offset in fourth powers to limit cancellation. In a 100 mm
synthetic cubic void with prescribed linear temperature and emissivity
0.15–0.90, the reference uses convex contour factors, exact polynomial
moments and successive reflections. With 64 then 32768 rays per triangle,
maximum face discrepancies are 9.666 then 0.164 mW despite global balance
within 1e-14 W. This checks one radiosity per triangle, leaving that
spatial approximation and wall temperature prediction untested.

逐面发射与吸收功率均不含反射，净外流请用抵消公共四次方项后的 outward_W。
合成 100 mm 立方空腔指定线性温度，发射率 0.15–0.90。以凸腔轮廓积分、
多项式精确矩和逐次反射为参照，每面 64→32768 条射线时，整体平衡误差
小于 1e-14 W，逐面最大差异仍有 9.666→0.164 mW。未检验每三角面单一
辐射度的空间近似及壁温预测误差。

## Directional conduction · 方向导热

[Nonlinear skew block and slope error · 非线性斜棱柱与斜率误差](skew_conduction.md)
[Section powers · 截面双向功率](skew_conduction.md#directed-section-powers--截面双向功率)

```sh
os-physics examples/directional.json --fields fields/temperature_K/44,fields/flux_W_m2/0,fields/flux_W_m2/95,fields/balance_W
```

In assembly or parts, each conductivity_W_mK and slope_W_mK2 entry
can be a scalar (times identity) or a symmetric 3×3 matrix in structure
xyz. For principal unit axes as rows of R, supply Rᵀ diag(k) R.
Expansion axes do not rotate conduction inputs. For K(T) = K₀ + S(T−T₀),
both endpoint matrices must be positive definite. The axes can vary with
temperature. The cell term integrates ∇Nᵢᵀ K ∇Nⱼ, with its exact temperature
derivative for Newton steps. Any tensor input makes cell_conductivity_W_mK
a list of final cell mean matrices. Snapshots use their own temperatures
for flux. Alternatively give conductivity_W_mK entries as objects with
right-handed orthonormal axes rows and three positive principal_W_mK values.
For slope_W_mK2, an object with its own axes and three signed
principal_W_mK2 values defines S independently. Either object can
also carry a structure-frame rotvec_rad correction. Explicit matrices
remain in structure xyz. See [identification](identify.md#principal-conductivity--主导热率).
surface_contact still requires scalar conductivity.

The synthetic block has T = 300 + 1000z K for z in metres. Fourier flux
is (−2000 + 200000z, 1000 − 100000z, −4000) W/m². Its divergence vanishes.
Each side exchanges zero net power despite a local reversal at 10 mm.
Check each cell at its centroid. The bottom removes 0.4 W and the top
reaches 320 K. This affine field is exactly representable by P1 elements.

assembly 或 parts 中，导热率及其温度斜率可分别按材料给标量（乘单位阵）
或结构 xyz 系的对称三阶方阵。主轴为 R 的各行时输入 Rᵀ diag(k) R，
不沿用膨胀主轴。线性温变导热矩阵在温区两端均须正定。采用任一矩阵输入后，
cell_conductivity_W_mK 按单元给末态平均矩阵，快照热流按当时温度计算。
也可用 axes 右手正交单位行向量及三个正 principal_W_mK 给参考导热率，
斜率也可用独立 axes 及三个带符号 principal_W_mK2 指定。两组轴各自可选
结构坐标旋转修正 rotvec_rad，直接输入矩阵仍按结构 xyz。surface_contact 仍限标量。合成块中 z 用米，温度 300 + 1000z K，
四侧净热量各为零，但局部热流在 10 mm 处反向。用上式逐单元在形心核对，
底面散热 0.4 W，顶面 320 K。此仿射温度场可由一次元精确表示。

### Refine radiosity alone / 单独细化辐射面

On an assembly cavity set `subdivisions` to a positive integer n (default 1).
Each input triangle becomes n² equal-area patches with its original emissivity.
Only radiative exchange is refined. New surface temperatures use the original
linear shape functions. Their transpose distributes loads to solid nodes.
For n > 1, geometry, subfaces_m and subface_outward_W use consecutive groups of
n² per original triangle. Other power and interval outputs retain original
indexing. Dense storage grows as n⁴, so use small cases. With rays, independently
refine power to separate sampling effects. In the gray_walls.py contour case,
n = 1,2,3 give −43.901, −29.465, −25.627 mW at the first listed node.
This spatial drift exceeds the ray discrepancy on the original mesh.

实体腔体 subdivisions 默认 1。正整数 n 将原面等分为 n² 个同发射率子面，
保持实体网格不变。插值温度并用转置分配热载荷。细化后 geometry、
subfaces_m 和 subface_outward_W 按原面顺序连续分组，其余功率和逐步能量
仍按原索引。稠密存储随 n⁴ 增长，适用小规模核查。射线数应独立加密。
gray_walls.py 轮廓积分 n = 1、2、3 的首节点外流分别为
−43.901、−29.465、−25.627 mW，空间漂移超过原网格射线采样差异。

## DC resistive heating · 直流电阻加热

```sh
os-physics examples/heater.json --fields fields/additional_projections/trace/terminal_W,anchors/middle/mean_temperature_K
```

In additional_sources use a named joule object with source, conductivity_S_m
per material and fixed_V by node (by material and anchor name respectively
in [parts](parts.md)). Use finite electrode voltages on conducting nodes.
Each electrically connected conductor needs a prescribed potential.
Shared vertices establish electrical continuity, including point connections.
Other boundaries insulate. Zero conductivity excludes a material, with null
potential at nodes touching no conductor. Thermal contact alone carries no
current. Avoid unintended shared vertices across separate circuits.

The reference DC solution uses P1 voltages. Each cell receives volume times
J·J/σ in watts, split equally among its vertices, J = −σ grad V. Inspect
additional_projections for cell power, current density in the structure frame,
electrode_A positive into the body, balance_A (sum over electrodes),
residual_A (largest free-node current imbalance), terminal_W relative to the
first prescribed voltage and balance_W (terminal minus volume power).
Interval power_scale multiplies heating only. For uniform voltage scaling
use its square. Electrical outputs always describe the unscaled drive.
Independent heat sources add in power. For electrodes acting together on one
conductor solve their potentials together to retain cross terms. Assumes
constant isotropic electrical properties, no thermoelectric effects or
feedback from temperature or deformation.

For the synthetic 20 mm strip, section 10 mm², σ = 2000 S/m, the resistance
is 1 Ω. A 1 V drive dissipates 1 W. With both ends held at 300 K and
k = 100 W/(m K), the 1D center rise σΔV²/(8k) is 2.5 K.

在 additional_sources 中给命名 joule 对象，含来源 source、各材料电导率
conductivity_S_m 和节点电势 fixed_V。parts 按材料名和锚点名输入。每个导电
连通区至少指定一处电势，共节点即导通，避免意外点连接。其余边界绝缘，热接触
不导电。电导率零表示绝缘，仅邻接绝缘体的节点电势为 null。线性四面体按
J = −σ grad V 求电流密度，体积分 J·J/σ 后均分到四节点。电极流入为正，
检查电极电流和、自由节点最大残差、相对首个指定电势的端口功率及其与体积分的差。
power_scale 仅缩放热功率，电压整体缩放时取平方，电场输出仍对应原驱动。
同一导体上同时工作的电极应合并求电势，避免漏掉交叉项。限恒定各向同性电导率，
无热电效应或温度、变形反馈。合成条带 1 Ω、1 V 发热 1 W，两端恒温 300 K，
一维解析中点升温 2.5 K。

## Resistivity feedback · 电阻率反馈

```sh
python benchmarks/heater_feedback.py | os-physics --analysis electrothermal - --fields iterations
```

Call `os_physics.project.run(request, "electrothermal")` for a steady parts or
assembly case. Select one joule source by heater name. Base electrical
conductivity applies at reference_K. Supply coefficient_per_K by material
(name map for parts or array for assembly). Each pass multiplies reference
resistivity by 1 + coefficient × (mean cell temperature − reference_K).
The shared range_K must cover all nodal temperatures including trial states.
The iteration starts at reference_K and relaxes cell temperatures. Check
iterations for maximum unrelaxed mismatch_K, peak_K and heater power_W.
An exhausted budget raises an error. Replaying resolved_case fixes those
cell_resistivity_factor values. Run the analysis again after a design change.
Other heat sources stay prescribed. Convergence neither guarantees uniqueness
nor demonstrates physical stability. Refine the mesh for strong gradients.

With 0.004/K the synthetic strip dissipates 0.993515 W and peaks at 302.48752 K.
A separate uniform 310 K control gives exactly 1/1.04 W within roundoff.

稳态 parts 或 assembly 指定单个焦耳热源 heater。电导率取 reference_K 时的值，
coefficient_per_K 按零件材料名或实体材料顺序给出。以单元平均温度按上式修正
电阻率，从参考温度开始松弛迭代，所有节点及试算温度均须在 range_K 内。
iterations 记录未松弛的最大温差、峰温和该热源功率。超出步数报错。resolved_case
固定各单元电阻率倍率，设计改变后须重新分析。其他热源保持给定。迭代收敛不能
证明唯一性或物理稳定性。合成条带取 0.004/K 时为 0.993515 W、302.48752 K，
另以均匀 310 K 校验功率 1/1.04 W。

[NAFEMS convection reference · 对流公开参照](convection_reference.md)

## Thermal straps · 导热带

```sh
os-physics examples/strap.json --fields fields/strap_W,anchors/a/mean_temperature_K,anchors/b/mean_temperature_K
```

A named thermal_straps entry specifies two distinct vertex indices a, b
and positive conductance_W_K. Heat rate is positive from a to b and
equals conductance times Ta−Tb. The connection has no mass or mechanical
stiffness. Use strap_W at the final state and strap_J for each time
interval (backward Euler). In [parts](parts.md), a and b name point
anchors or [isothermal](convection_reference.md) face anchors. List each
such face name once in thermal.isothermal_groups to constrain all its
free thermal vertices. This models an ideal spreader at the strap end.
Point-contact results can depend strongly on mesh resolution.

A section reports strap_cut_W by name, positive out of the negative
partition, and bulk_and_links_W sums the bulk nodal cut, ideal connections
and straps. The strap attaches to one representative vertex per isothermal
port. A cut splitting that port may depend on vertex choice in individual
terms. Use the sum. Other interface laws remain separate. These transfers
do not describe a spatial path. No bulk cut exists in an empty gap.

The synthetic example has two 10 K/W cubes and a 10 K/W strap in series.
At 320 and 290 K the two inner ends reach 310 and 300 K and the strap
transmits 1 W. An ideal short instead gives 1.5 W and two 305 K ends.

thermal_straps 每个命名连接给两个不同节点 a、b 及正热导 conductance_W_K，
从 a 到 b 为正，功率等于热导乘两端温差。忽略连接热容和刚度。strap_W 给末态
功率，strap_J 给每步后向欧拉热量。parts 端口按点锚名称或等温面名称给出，后者
需在 thermal.isothermal_groups 中列出，各面所有自由热节点等温，代表理想均热板。
点连接可能对网格很敏感。截面 strap_cut_W 从负侧向外为正，bulk_and_links_W
合计实体节点、等温组及导热带，其他界面定律另计。若截面切开等温端口，连接使用的
代表节点可改变分项，应看合计。仅表示节点划分，不能在空隙中直接切出实体截面。
合成例两块实体与导热带各 10 K/W，在 320、290 K 下端口为 310、300 K，传热
1 W。理想短接则为 1.5 W，两端均 305 K。

## Thermometer readout / 温度计示值

```sh
python benchmarks/probe_window.py
python benchmarks/probe_window.py --emit | os-physics - --fields fields/thermometers/slow/readout/windows/0/mean_K
```

Add a readout to any transient thermometer, or call
`os_physics.thermometer.readout(times_s, history_K, **spec)` on an
area-weighted temperature history. Use this spec for a passive indicator.

```json
{"source":"synthetic slow probe","tau_s":2,"windows_s":[[9.5,10],[10,10.5]]}
```

Surface history_K stays intact. readout.history_K solves τ dY/dt = T−Y
exactly for linear interpolation between supplied surface samples, starting
at T(0) unless initial_K is given. At zero tau_s use T directly and omit
initial_K. Windows can overlap within the trace. Each mean_K integrates
the continuous indicator, including partial steps. No probe heat loading
or correction of unresolved temperature changes is implied.

For a synthetic 310 K alarm on the 9.5–10 s mean, the bonded coupon
at two cells per edge and 16 steps per phase gives 310.898 K ideal,
310.742 K for 0.25 s and 309.437 K for 2 s. At three cells and 32
steps the readings remain on the same sides. The fast probe's change
between adjacent windows switches sign with refinement. Do not infer
the direction of the surface trend from it.

瞬态有限面积温度计可加上述 readout，也可单独输入面积加权温度历史。
原始 history_K 保留，readout.history_K 对分段线性温度精确推进一阶示值，
时间常数以秒计，初值默认跟随表面或以 initial_K 指定。零时间常数直接取
表面值，省略初值。时间窗可重叠，须位于记录内。mean_K 对连续示值积分，
包含不足整步的区段。探头不反作用于热场，不能恢复采样遗漏的变化。

合成粘接试块以 9.5–10 s 均值 310 K 为示例告警线。每边两格、每段十六步，
理想、0.25 s 和 2 s 探头分别为 310.898、310.742、309.437 K。
三格三十二步时仍只有慢探头漏报。快探头相邻两窗的变化随加密翻转，
不足以据此判断表面温度趋势。

### Prescribed pressure bath / 给定压强热浴

```sh
python -m benchmarks.shoe_assembly | os-physics - --fields thermal_baths,intervals/0/bath_J
```

An assembly bath accepts `h_W_m2K` as an object containing `signed_Pa`
(one signed trial pressure per global mesh vertex, positive in compression),
`slope_W_m2K_Pa` and optional `background_W_m2K` (default zero).
The [clipped operator](joint.md#clipped-pressure-operator--接触线切分)
interpolates before taking the positive part. Keep vertex ordering fixed.
The pressure field is prescribed for the entire run and does not respond
to deformation. Omit a fully open bath with zero background. The reported
area covers the entire patch and the temperature is conductance weighted.
The eight interval bath energies sum to 2.08470745 J for this synthetic block.

装配热浴的 h_W_m2K 可给出全局顶点顺序的有符号试压强 signed_Pa
（受压为正）、斜率 slope_W_m2K_Pa 和可选背景 background_W_m2K
（默认零）。先插值再取正部，网格变化需重新映射。压强全程给定，
未随变形更新。全开且无背景时省略该热浴。报告整片面积和热导加权
温度，合成试块八个时段合计取热 2.08470745 J。

### Moving pressure front / 移动压强前沿

For a linear displacement field, call
`os_physics.contact_heat.front(nodes_m, stop, displacement_m, temperature_K, bath_K, slope_W_m2K_Pa, background_W_m2K=0.)`.
Use one compiled unilateral stop on exterior triangles and P1 snapshots only.
The force acts on the solid, the moment is about the frame origin and
heat is positive to the bath. Clip signed travel on reference faces before
integrating pressure, half pressure times travel and local heat exchange.
The background acts even on detached regions. Do not pass P2 vertex values
without edge nodes as a representation of the quadratic field.

Run `python -m benchmarks.front_audit`. Free the interior y rows between
two prescribed edges in free_shoe. With two cells along x and y, four
implicit steps in one second and two face subdivisions, contact shrinks
from 63.258 to 62.314 mm². Reintegrating the same fields checks quadrature.
It does not recompute equilibrium. The heat ledger excludes reversible
thermoelastic heating. Spring work on the solid equals minus the change
in stored spring energy. Neither branch uniqueness nor stability follows.

上述函数只用于一阶位移快照与已编译的单边限位外表面。按参考面切分，
返回作用在实体上的力、相对坐标原点的力矩、弹簧储能与流向热浴的功率。
背景换热覆盖脱开区。二阶场不能只取顶点代入。合成算例放开两条规定边
之间的内部节点，每步更新压强。以下为四步结果，取热和功均为原积分减去
同场切分积分，功按弹簧储能减少量核对。热账未计可逆热弹热源。

| Depth / 细分 | Peak force error / 最大力差 N | Heat / 取热差 mJ | Work / 功差 µJ |
|---|---:|---:|---:|
| 0 | 7.650 | 22.526 | 0.7132 |
| 1 | 2.596 | −7.811 | −0.2322 |
| 2 | 0.160 | −0.251 | −0.0071 |

At depth two, doubling steps changes heat by +53.09 mJ. Doubling only
y cells changes it by −104.64 mJ. Heat balance below 1e−10 J and matched
feedback forces do not bound either error.
二级细分下，仅时间步数翻倍取热增加 53.09 mJ，仅横向格数翻倍减少
104.64 mJ。热账闭合和反馈力吻合不能界定上述误差。同场复算只检查积分，
未重新求平衡，分支唯一性与稳定性未知。

### Reversible heat along the recorded path / 沿已算路径的可逆热

Run `python -m benchmarks.front_reversible`. Interpret 1 MJ/(m³ K) as
constant-stress volumetric capacity. In small-strain reversible elasticity
the entropy derivative with respect to tensile stress at fixed temperature
equals thermal expansion (mixed derivatives of Gibbs energy). With only
axial expansion, heat supplied per volume is cσ dT + T αₓ dσₓₓ. Integrate
the omitted second term over straight segments of P1 cell-average
temperature and stress using midpoint absolute temperature. One y cell
fixes all displacements, giving dσₓₓ = −E αₓ dT and a positive correction
on cooling. With two y cells, two levels of subdivision and four steps,
the recorded bath extraction is 2.32217 J and sustaining that trajectory
would require another +16.43 mJ of heat input. At four y cells this is
+14.75 mJ. This diagnostic holds the path fixed. Predicting new temperatures
requires solving the modified balance. Never add spring work as heat here.

按恒应力体积热容解释输入，在小应变可逆弹性下，由吉布斯能混合偏导，
熵对应力的导数等于热膨胀系数。本例只沿 x 膨胀，每体积需供热
cσ dT + T αₓ dσₓₓ。按单元平均温度和拉正应力的分段直线路径，
以中点绝对温度积分当前求解器省略的第二项。横向一格时全部位移规定，
冷却时应力变化为 −E αₓ dT。横向两格、二级细分、四步时热浴取走
2.32217 J，维持原路径还需供热 16.43 mJ，横向四格时为 14.75 mJ。
此项只作路径诊断。预测温度变化需重新耦合求解，不将弹簧功作热源。

### Re-solve with stress heat / 耦合可逆热复求

```sh
python -m benchmarks.reciprocal_shoe
python -m benchmarks.reciprocal_shoe --emit | os-physics - --fields fields/intervals/0/stop_feedback/reversible_J
```

For transient local pressure feedback only, set
`stop_feedback.reversible_tolerance_W` to a positive absolute tolerance
to enable the preceding term. Omit to keep the original conduction model.
Use P1, constant elasticity and expansion, and constant-stress volumetric
heat capacity. Each iteration computes V Tmid α:Δσ/dt from centroid
temperatures and stresses, sharing it equally among four vertices.
The engineering shear expansion includes the factor two. Check positive
constant-strain capacity cσ − T α:D:α at the vertices. The iteration must
meet the pressure tolerance and the sum of absolute nodal power mismatches
(`heat_trace_W`). A failed step raises an error. Convergence does not
establish uniqueness. In each interval, input equals stored plus sink plus
`stop_feedback.reversible_J` up to imbalance. This is a heat equation
budget, excluding a separate accounting of mechanical work and free energy.

仅局部压强瞬态反馈支持上述开关，省略则沿用原导热方程。要求一阶位移、
常弹性与膨胀系数、恒应力体积热容。逐单元按形心温度中点值与应力增量
计算 V Tmid α:Δσ/dt，四节点均分。检查顶点恒应变热容为正。除压强容差外，
节点功率失配绝对值之和也须满足给定瓦数，未收敛报错，收敛未证唯一。
每段输入减储热、流出及 reversible_J 即余差。此热账未包含完整机械功和
自由能核算。

In the synthetic two-row (two y cells), four-step case, including this
term changes bath heat by −3.230 mJ, final compression by −0.09474 N and
nodal temperature by at most 13.66 mK. Doubling y resolution changes
the peak difference to 10.73 mK. Compare with spatial and time errors above.
合成横向两格四步，反馈后取热减少 3.230 mJ，末态压紧力减少 0.09474 N，
节点温差最大 13.66 mK，横向四格时为 10.73 mK。须与上文时空误差对照。

### Free energy during cooling / 冷却过程自由能

With both reversible local feedback and structural `energy_audit`, read
`intervals[i].stop_feedback.energy_change`. At each endpoint use centroid
stress σ and cell temperature T̄, plus lumped vertex temperatures T. Let
R denote reference temperature, c constant-stress volumetric capacity,
A = α:σ and E = σ:D⁻¹:σ/2. Average ⟨ ⟩ over the four vertices.
Integrate these densities over reference volumes and include conservative
spring storage in both energies.

* Helmholtz density E + c⟨T−R−T log(T/R)⟩
* Internal energy density E + c⟨T−R⟩ + T̄ A
* Entropy density c⟨log(T/R)⟩ + A

The elastic term here uses centroid quadrature consistently with stress
heat. The separate `elastic_energy.solid_J` integrates the full spatial
polynomial. For fixed constraints and constant external forces the first
law defect is ΔU − applied work + heat out − heat in. Expect the endpoint
stop work error plus solve residuals. Entropy change excludes the bath.

Run `python -m benchmarks.shoe_energy`. For one uniform temperature,
prescribed tilt and a 300 K bath, integrate (2−0.000056 T) dT/dt =
−0.3969 (T−300) analytically. At 4/8/16 steps, final errors are
39.78/20.19/10.17 mK despite first-law defects below 2 pJ.
The moving two-row case at four steps has ΔF = +59.50 mJ, ΔU = −2.3191 J,
and a 0.412 nJ defect versus 0.399 nJ endpoint work error. This second
comparison shares the equilibrium solution.

可逆局部反馈和结构能量审计同时打开时，逐段报告亥姆霍兹自由能、内能、熵及外力功。
上式取形心应力、形心温度及四顶点平均，能量含保守弹簧。形心弹性能与可逆热源一致，
区别于原结构审计的完整空间积分。固定约束和恒定外力下，第一定律余差为内能增量
减外力功加净流出热量，含端点接触功误差及求解余差。熵变不含热浴。
规定倾斜等温解析对照中四步末温误差 39.78 mK，余差小于 2 pJ。移动接触算例
四步余差 0.412 nJ，端点功误差 0.399 nJ，二者共用平衡解。

### Moving-front time reference / 移动接触时间参照

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_ode`. For the
specific synthetic coupon above, reuse only vertices and tetrahedra.
The reference assembles dense zero-Poisson-ratio P1 elasticity and conduction,
integrates barycentric moments on one corner or its complement, differentiates
static equilibrium for dσ/dT and adds the reversible term to the heat
capacity matrix. DOP853 advances temperatures and a bath heat integral.
Both methods use the same lumped storage and centroid coupling assumptions.

| y cells | Reference J | Reference N | 4-step minus reference J | 16-step minus reference J |
|---|---:|---:|---:|---:|
| 2 | 2.429521 | 964.692 | −0.110407 | −0.029215 |
| 4 | 2.312773 | 976.170 | −0.098623 | −0.025761 |

横向两格与四格只共用各自网格，独立重组零泊松比弹性与导热，按角三角形
或其补集的重心矩积分，隐式求导平衡方程，把应力热并入热容矩阵，再以 DOP853
推进温度和热浴积分。两法均采用集中热容和形心耦合。两格十六步末态节点最大
偏差仍为 0.144 K。表中仅分离此合成材料与几何的时间差，未证空间收敛。

### Can a warm shoe close its own gap? / 暖浴能自行闭合间隙吗？

```sh
python benchmarks/shoe_branches.py --emit | os-physics --analysis stop_starts - --fields pairs
python -m benchmarks.shoe_branches
```

Pass a local feedback parts or assembly `model` and distinct nonnegative
`initial_Pa` guesses. Each trial resets the *iteration*, leaving physical
initial conditions unchanged. Check `solved`, each trial and failed reasons
before reading pairwise maximum nodal differences across the whole history.
A missing pair is inconclusive. The run compares starts at the first step
and continues each trajectory, without exhaustive branch enumeration.

For the synthetic uniform bar with zero background and a 320 K bath,
the continuous solution stays detached at 300 K. But the first implicit
step admits additional roots. For rise x in K, the closed force is
F = (0.4e−6 x − 2e−6)/(1/5e8 + 1/3.5e8) N. Solve
2x = F [0.01 Δt (20−x) + 0.4e−6 (300+x/2)] with x > 5.
The second term accounts for compressive stress heat. At Δt = 1 s,
the extra roots are 306.0531 and 316.5307 K. The fixed-point trials
miss the middle root even when seeded at its pressure because the
reversible power guess starts at zero. At 0.25 s neither extra root
exists. Converged warm trajectories here are time discretization artifacts.

输入局部反馈装配或零件模型和不同非负压强初猜。仅重置首次迭代，物理初态不变，
后续沿各自轨迹推进。先核对成功数和失败原因，再看全时程各节点最大温差；
无配对不能推断唯一。零背景合成杆连续解保持脱开 300 K。按上式一秒隐式步
另有 306.0531、316.5307 K 两根。即使用中间根压强初猜，可逆功率初猜为零，
迭代仍漏过该根。四分之一秒步长两额外根消失。此处升温解来自时间离散。

### Local release time / 局部开离时间

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_restart`. The synthetic
cooling coupon has a 5.15 µm gap. Watch signed pressure at (20,5,0) mm.
Each segment starts with the accepted temperature field, recomputes static
stress and resets the pressure guess. This assumes autonomous loads and
memoryless mechanics. Failed solves and sign changes trigger bisection.
Rejected spans remain visible. A failed leaf ends the trial without a total.
The independent P1 assembly uses DOP853 event finding on the same mesh.
Neither method excludes missed even crossings or alternative branches.

On 2×2×1 cells the reference release is 0.597470 s. With eight base steps
and three local halvings the discrete bracket [0.625,0.640625] s misses it.
Earlier integration error persists. Doubling z alone moves the reference
to 0.669774 s. Doubling x or y alone yields no detected crossing by 1 s.
The reference heat changes from 1.73172 to 1.40164 J on joint doubling.
These differences give no continuum error bound.

合成冷却试件间隙 5.15 µm，在 (20,5,0) mm 观察有符号压强。
每段继承已接受温度，重求静力应力并重置压强猜测，仅适用恒定载荷和无记忆力学。
失败或变号即二分，保存被拒步骤，耗尽深度仍失败就中止该支且不给总量。
同网格独立组装和 DOP853 求得 2×2×1 格开离 0.597470 s。八步局部二分三次
所得 [0.625,0.640625] s 受前段误差影响，漏掉参照。仅加倍 z 变为 0.669774 s，
仅加倍 x 或 y 在 1 s 内未检出切换。三向一起加倍取热从 1.73172 降至 1.40164 J。
均未排除步内偶数次切换或其他解支，不能作为连续体误差界。

### Where did the edge open? / 边缘在哪里开离？

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_location` for all
eight combinations of 2 or 4 x and y cells and 1 or 2 z cells. At 1 s
interpolate signed pressure on the x=20 mm, z=0 edge before clipping.
The output retains disconnected positive spans, neutral segments and
isolated zeros. The reference is independent P1 time evolution on the
same connectivity. The implicit run uses four equal steps.

With 2×2×1 cells the zero is 48.181 µm past y=5 mm in the reference and
38.410 µm past it in the implicit run. Doubling only y moves the reference
to −121.465 µm relative to this mark. Doubling all axes gives −191.754 µm.
The shift across meshes exceeds the observed time differences. This is
a boundary trace, with no error bound for the interior front.

八档网格在 1 s 沿 x=20 mm、z=0 的边插值有符号压强，保留分离的接触段、
中性段和孤立零点。以 y=5 mm 为原点，2×2×1 格独立参照和四步隐式分别
为 +48.181、+38.410 µm。仅加倍 y 后参照变为 −121.465 µm，三向同时加倍为
−191.754 µm。这里网格间变化大于观测到的时间差，边缘读数不能约束内部前沿误差。

### Retry an ambiguous step / 多初值分段重启

```sh
python -m benchmarks.shoe_branches --restart | os-physics --analysis stop_starts - --fields complete,accepted,heat_J,attempts/0/reason
```

Optional `restart` applies to a transient assembly driven only by the local
shoe, with constant mechanical conditions. At each interval all supplied
pressure guesses start from the same accepted temperature field. Any
failure, maximum nodal temperature spread above `spread_K` or compression
spread above `spread_N` triggers halving, up to `depth` per original step.
Within both tolerances use the first trial. Only accepted leaves count
toward heat. Attempts retain failed and conflicting trajectories. If a
leaf remains unresolved, inspect `stopped_s` and the accepted prefix.
Snapshot and pose requests are omitted from these diagnostic substeps.

The example uses 0 and 15 MPa, 1 µK and 0.1 mN, depth two. Accepted attempt
indices [2,3,5,6] yield zero heat. The one-second trial also admits a
hot solution. The analytical middle root is missed. Agreement tests
neither certify uniqueness nor control time error on a common branch.

可选 restart 仅适用于局部限位单独驱动、机械条件恒定的瞬态装配。
每段从同一温度场按所有给定压强初猜复求。任一失败、节点温差超过 spread_K
或压紧力差超过 spread_N 即二分，每个原始步最多 depth 层。均在容差内时
取首支，仅累加接受叶步热量。保存失败和分歧，耗尽预算返回停止时刻和已接受前缀。
诊断子步忽略快照和位姿输出请求。示例 0 和 15 MPa，1 µK、0.1 mN，二层，
接受序号 [2,3,5,6]，取热为零。原一步可得高温解，解析中根仍漏检。
多起点一致不能证唯一，也不控制同支时间误差。

### Whole-history halving / 全程缩步

For an assembly with a single local stop bath, supply a scalar bath or
one temperature per original interval. Both retries and global halvings
inherit the parent interval's bath. Run from checkout with

```py
from benchmarks.shoe_branches import model, roots
from os_physics.stop_starts import compare
settings = dict(depth=2, spread_K=1e-6, spread_N=1e-4)
for seeds in ([0., 2e6], [0., 2e6, 15e6]):
    r = compare(model(2, 0.), seeds, restart=settings, halvings=2)
    print(roots(.5), r["changes"])
```

Each level restarts from the original temperature. Changes report peak
absolute differences at shared accepted endpoints in nodal temperature,
compression and cumulative heat. Inspect complete and same_partition.
A partial comparison covers only the shared prefix. Even distinct grids
can follow the same cold branch with zero difference despite three
analytic roots at half a second. The extra seed triggers retries and
can reproduce the next grid exactly. These are sampled differences,
without a continuous error bound or a uniqueness guarantee.

单个局部接触热浴可按原始区间给温度，局部重试和全程二分均继承原区间浴温。
各档从同一初温重算，在共同接受的步末比较节点温度、压紧力和累计热量的最大绝对差。
未完成时仅比较共有前缀。半秒步有三个解析根，两初猜沿冷支缩步仍可零差。
增加第三初猜触发局部重试后，实际步点又可能和下一档完全相同。
检查 complete 和 same_partition，采样差不能证明全时段误差上界或唯一性。

### Interior contact disagreement / 内部接触区域偏差

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_interior`.
The synthetic 2×2×1 cooling coupon uses a 5.15 µm gap. At every implicit
endpoint compare against dense DOP853 output with independently assembled
equations on the same tetrahedra. Clip each reference triangle by both
affine signed pressures to measure missed and extra contact separately.
Equal areas can still hide a moving front. The event uses linear pressure
interpolation at (20,5,0) mm. At 2, 8 and 32 steps the delay is 160,
38.6 and 9.98 ms. Peaks are sampled. Interior events between samples,
spatial error and independent material validation remain open.

合成冷却试块在每个隐式步末与同网格独立组装的 DOP853 稠密输出比较。
在未变形三角面上分别切分两组线性压强场，求交集后报告漏接和多接面积。
32 步时，温差峰值 0.0807 K 出现在 0.53125 秒，接触区域对称差峰值
0.00821 平方毫米出现在 0.78125 秒。边上节点用压强线性插值得开离时刻，
仍晚 9.98 毫秒。未排除步间漏检和空间误差，未实测。

### Release under global refinement / 全程加密与开离

For a clipped P1 assembly set `watch_node` to a global stop node in
`stop_starts` with `restart` and `halvings`. A pressure-sign disagreement
across starts now triggers retry even within the requested force and
temperature spreads. Initial pressure uses the mechanical snapshot at
the original temperature. Positive means closed. Compare ordered
transitions by direction. Only matching nonempty sequences on completed
runs produce shifts (fine minus coarse) from linear pressure interpolation.
Inspect the spans and partitions. Matching directions cannot exclude
missed pairs, tangencies or pressure errors near zero.

```py
from benchmarks.shoe_restart import coupon
from os_physics.stop_starts import compare
for gap in [5.15, 5.12, 5.11]:
    case, node = coupon(gap_m=gap*1e-6)
    r = compare(case, [0., 1e6], dict(depth=2, spread_K=1e-6, spread_N=1e-4),
                halvings=1, watch_node=node)
    print(gap, r["changes"][0]["events"])
```

对切分 P1 装配指定限位面全局节点 watch_node。初始压强来自原温度力学快照。
正值为接触。不同初猜接触状态不一致也触发局部重试。全程一变两步时，5.15 µm
间隙的开离线性插值提前 0.125555 秒，5.12 µm 从未检出变为检出，5.11 µm
两档均未检出。仅完整且方向序列一致的非空事件报告细减粗时差。方向相同仍可能
漏掉成对切换或相切，近零压强和相同步点须另查。

### Limit changes between runs / 限制相邻档变化

```py
from benchmarks.shoe_history import request
from os_physics.stop_starts import compare
r = compare(**request(halvings=3), limits=dict(temperature_K=.5, event_s=.1))
print(r["within_changes"], [d["unmet"] for d in r["changes"]])
```

Set any nonempty subset of temperature_K, compression_N, heat_J and
(with watch_node) pressure_Pa, event_s. With these settings halvings
is a budget. Stop at the first complete pair meeting the requested
absolute change limits. Every accepted coarse interval must retain its
endpoints and gain its midpoint. A changed event sequence at the watched
node blocks acceptance. An event limit needs at least one matched event.
Other differences use shared endpoints, taking the largest absolute
change across nodes for temperature, the watched node for pressure and
cumulative heat for energy. Inspect attempts and unmet when the budget
runs out. Changes may underestimate error even on fully halved grids.

给出 limits 时，halvings 限制全程二分次数。每个已接受粗步在细档均须保留端点并
增加中点，两档完整且所选变化量达标即停。监测节点事件序列变化会阻止通过，
指定事件时差门槛还要求至少一对事件。共同步末比较全节点最大温差、总压紧力差、
累计热量差和监测点压强差。示例一变两步时温度和时差均超门槛，两变四步通过。
耗尽预算检查 unmet 和尝试记录。两档变化仍可能低估误差，不能排除同支假一致。

### End-of-run clearance / 末态临界间隙

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_gap`.
For each gap recompute the whole synthetic cooling history, then
solve for zero signed pressure at (20,5,0) mm at one second. The
initial gap is spatially uniform. Retain trial pressures and loads,
including unbracketed cases. On the 2×2×1 mesh the independently
assembled DOP853 reference gives 5.088940 µm. One and two implicit
steps give 5.129296 and 5.112278 µm. At 5.12 µm a single step
therefore predicts contact at this node while two predict release.
The shoe as a whole still carries over 600 N at these roots. No
uniqueness, tangency or continuum guarantee follows from a sign bracket.

在 5 至 5.5 微米内改变均匀初始间隙，每次重算全程。求一秒末 (20,5,0) 毫米处
有符号压强的零点，保留试算值及未包围情形。2×2×1 网格独立组装积分为
5.088940 微米，隐式一步和两步为 5.129296 和 5.112278 微米，跨过 5.12 微米。
节点恰好开离时总压紧力仍超过 600 牛。变号区间不能排除多根或相切，也不能
确定连续体答案。

Doubling x, y or z separately moves the independent threshold by
+71.23, +215.91 or +17.54 nm. In this comparison even the sign of
contact at 5.12 µm is mesh dependent. Do not add these shifts to
estimate a joint-grid limit.

独立参照中，仅将 x、y、z 中一向加倍分别推移 +71.23、+215.91、+17.54 纳米。
5.12 微米时接触判断也依赖网格，不可将三项相加当作联合极限。

### Condensed coupon reference / 试块参照静力凝聚

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_condensed`.
The optional `condensed=True` in `benchmarks.shoe_ode.reference`
eliminates free mechanical coordinates except the shoe's normal
motion. The interior response to prescribed motion, thermal loading
and surface displacements is evaluated by a single block solve.
Recover the strain derivative with both direct thermal response and
the lift of the changing surface solution. The thermal system stays
dense. On 6×4×2 the repeated mechanical solves drop from 189 to 9
coordinates and peak final pressure difference is below 0.0001 Pa.
The two paths share element assembly, contact moments and time integration.
Timings vary, especially on small meshes.

独立试块参照可选静力凝聚，预求内部对约束位移、温度和接触面法向位移的响应。
恢复应变导数时保留温度直接贡献及接触面响应，热系统仍为稠密。
6×4×2 格反复求解的力学自由度由 189 减至 9，末态压强最大差低于 0.0001 Pa。
两路共享单元组装、接触积分及时间推进，仅核对消元。小网格未必提速。

### Joint release threshold / 联合加密的开离门槛

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_corners` to
cross all three refinements with the condensed mechanics and a
5–5.7 µm search. The three single-axis shifts plus the base give
5.393615 µm. Joint 4×4×2 gives 5.409957 µm, with xy, xz, yz and
xyz terms of +45.67, −18.06, −23.94 and +12.67 nm.
At 5.4 µm the single-axis sum would suggest an open node.
Check the signed value directly with full mechanics

```py
from benchmarks.shoe_restart import coupon, reference
model, node = coupon(4, 4, 2, gap_m=5.4e-6)
r = reference(model["structure"], gap_m=5.4e-6, watch=node)
print(r["signed_pressure_Pa"][r["nodes"].index(node)])
```

三方向两档交叉，采用凝聚力学，初始间隙搜索 5 至 5.7 微米。单轴增量相加
给出 5.393615 微米，联合网格为 5.409957 微米。在 5.4 微米处，单轴相加会
推断开离，联合网格用未凝聚力学复求得 +38.025 kPa，节点仍接触。
该对照共享时间积分和空间离散，不能确定连续体符号。

### Missed release and return / 漏检开离与复接

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_reversal`.
Use a 5.04 µm gap on 2×2×1. Switch the bath from 290 to 320 K
after 0.5 s. Restart the independent DOP853 integration at this boundary
with continuous temperature and cumulative signed heat. The watched
node opens at 0.472176 s and closes at 0.516149 s. One, two and four
implicit steps **per bath** all miss both events even though each
samples the half-second boundary. The signed pressures there are
+130.86, +55.19 and +9.04 kPa. Eight steps per bath first detect
the pair in this sweep. Linear interpolation estimates only 16.88 ms
open, increasing to 37.13 ms at 32 steps per bath versus 43.97 ms
in the reference. Missing events have no duration error estimate.

5.04 微米间隙，半秒时热浴由 290 切至 320 K。独立积分在切点重启，温度和
有符号累计热量连续。每段隐式 1、2、4 步虽都取到切点，却都漏检两次事件。
每段 8 步首次检出，线性插值开离时长仅 16.88 毫秒，32 步为 37.13 毫秒，
同网格独立参照为 43.97 毫秒。漏检不报告时长误差，仍可能有步内漏检。

### Check a missing event pair / 检查可能漏掉的成对事件

```py
from benchmarks.shoe_history import request
from os_physics.stop_starts import compare
data = request(gap_um=5.04, halvings=5)
data["model"]["times_s"] = [0., .5, 1.]
data["model"]["stop_feedback"]["bath_K"] = [290., 320.]
r = compare(**data, limits=dict(sign_factor=1.))
for d in r["changes"]:
    print(d["events"], d["unmet"], d.get("minimum_margin"))
```

Optional nonnegative `limits.sign_factor` multiplies the absolute
pressure change between runs at each shared accepted endpoint.
Subtract this allowance from the magnitude of the finer signed pressure.
Require a strictly positive minimum. From one to two steps per bath
both runs miss the pair, yet at 0.5 s the finer +55.19 kPa falls
short of the 75.67 kPa change. This heuristic flags fragile signs.
Use event_s as well when a time shift matters. A positive margin can
still miss events or repeat a wrong solution.

可选非负 sign_factor 乘共同步末两档压强差的绝对值，从细档压强绝对值中减去。
所有共同步末余量均须严格为正。每段一步到两步都未检出开离，但半秒时
细档压强 +55.19 kPa 小于变化量 75.67 kPa，因而继续缩步。该指标只提示符号
敏感性，不能排除漏检和同支误差。若关心切换时刻，另设 event_s。

### Fixed interior point / 固定面内点

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_point`.
In the independent reversal calculation set `point_m` instead of
`watch` in `benchmarks.shoe_ode.reference`. Solve for barycentric
weights in the undeformed yz plane and detect zeros of the signed
interpolant before clipping. At (20, 4.9, 3.7) mm, 2×2×1 gives
0.256699 and 0.692696 s, 4×4×2 detects neither and gives +663.52 kPa
at reversal. These are point samples, with no finite sensor area.

在热浴反转算例用 point_m 指定未变形面内位置，按 yz 平面重心坐标插值
有符号压强后判零。在 (20, 4.9, 3.7) 毫米处，2×2×1 格检出 0.256699 秒
开离、0.692696 秒复接，4×4×2 格均未检出且反转时为 +663.52 kPa。
这里只看材料点，未计有限传感面积。

For implicit histories give `stop_starts` one `watch_point` instead of
`watch_node`. Supply `point_m` in the assembly reference frame and
`tolerance_m` for projection onto the undeformed stop. Check the returned
projection, vertices and weights. The closest eligible triangle is used
with face order breaking ties. Inspect multiple_indices before using
a result near overlapping surfaces. Use a single unambiguous patch.
Interpolate signed pressure before clipping, including at the initial
snapshot. The node-based change limits also apply at this point.

```sh
python -m benchmarks.shoe_history --gap-um 5.04 --reversal-point | os-physics --analysis stop_starts - --fields levels/0/projection,levels/0/events,changes/0/events
```

隐式历程可用 watch_point 替代 watch_node，给出装配参考系下 point_m 和投影
容差 tolerance_m。检查未变形限位面的投影、顶点及权重。取最近合格三角形，
同距按输入顺序，遇 multiple_indices 核查重叠及歧义。含初始快照均先插值有符号
压强再判零。上例每段一步给出 0.345146 和 0.688044 秒，每段两步分别提前
49.03 和 1.96 毫秒。仍须对照独立积分和空间变化。

Inspect `projection.candidates` for all eligible faces, projected coordinates,
distances and weights. A shared edge can give identical interpolation on
two faces. Separate layers can give different readings. To compare, rerun
with `watch_point.triangle_index` set to one eligible zero-based index in
the stop's face list. The report retains the nearest index. Recheck after
remeshing. See [finite area and time windows](overlap.md).

查看 projection.candidates 的全部候选面、投影坐标、距离和权重。共边可给出相同
插值，分层面读数可能不同。可在 watch_point.triangle_index 指定限位面列表中
从零计的合格序号重算，报告仍保留最近面序号。重划网格后重新核查。另见
[有限面积时窗](overlap.md)。

### Pressure residual at apparent release / 表观开离时刻的压强残差

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_zeros`.
Use the same 2×2×1 P1 mesh, 5.04 µm gap and two half-second baths.
First compare roots of linearly interpolated independent DOP853 samples
to its dense event times. Then replace the samples by implicit endpoints,
keeping the same interpolation. Evaluate the independent signed pressure
at both estimated zeros. Pair only one opening and one return straddling
the bath switch. A missed pair stays visible. A single seed is used per
implicit run. Branch uniqueness and unsampled events remain unchecked.

At (20,4.9,3.7) mm with one step per bath, return errors +37.704 and
−42.356 ms partly cancel to −4.652 ms. Release is 88.447 ms late with
−129.05 kPa residual. With eight steps that residual is −15.10 kPa.

同格独立积分先按隐式时间点采样，线性过零与连续事件之差为插值项，再换成隐式
端点后过零时刻的增量为推进项。用独立积分复查两种零点的有符号压强。仅配对
热浴切换前开离、切换后复接各一次的情形。上述点每浴一步复接误差 +37.704 与
−42.356 毫秒抵消至 −4.652 毫秒，开离偏晚 88.447 毫秒，残差 −129.05 千帕，
每浴八步后为 −15.10 千帕。保留漏检，每次用一个初猜，未排除多支及步内事件。

### Contact windows on an assembly / 装配接触时窗

```sh
python -m benchmarks.shoe_exposure --emit | os-physics - --fields fields/stop_windows
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_exposure
```

For transient clipped P1 local feedback, supply named `stop_windows` in
assembly or parts.thermal. Each entry has the assembly `frame`, fixed
undeformed `nodes_m`, oppositely wound `triangles`, `tolerance_m` for
coplanarity and `window_s` endpoints. The entire sensor must lie on the
stop. Recover the initial pressure from equilibrium, then use converged
mechanical pressures at step ends with the [area integral](overlap.md).
No snapshot request is needed. This passive observation does not alter
heat flow.

In the synthetic reversal example, 0 and 1 MPa initial guesses give the
same rounded mean duration, 0.22288, 0.19380 and 0.18484 s at 1, 4 and
16 steps per bath. The independent same-grid result sampled at 16 intervals
is 0.18158 s. Other branches and unresolved spatial error remain possible.

瞬态局部 P1 切分反馈可在 assembly 或 parts.thermal 下设具名 stop_windows。
每项给出装配坐标系、未变形节点、与限位面反向的三角形、共面容差及起止秒数。
测区须完全落在限位面上。初压强来自初态平衡，后续用收敛步末力学压强作
[面积积分](overlap.md)。不必保存快照，不改热反馈。
合成反转例中 0 和 1 兆帕初猜每浴 1、4、16 步均得 0.22288、0.19380、0.18484 秒，
同格独立积分采样 16 段为 0.18158 秒，未排除多支及空间误差。

```sh
python -m benchmarks.shoe_exposure --restart | os-physics --analysis stop_starts - --fields changes/0/mean_duration_s,changes/0/unmet
```

With assembly restart, accumulate only accepted endpoints of the selected
trial. Report windows only for complete histories. With halvings, optional
`limits.mean_duration_s` checks the largest absolute change across windows.
Signed shifts are fine minus coarse in seconds. This test compares adjacent
time partitions. Pressure seeds still use the temperature, compression
and optional point-sign checks. They need not agree everywhere on a patch.

装配重启仅汇总已接受的选中试算端点，完整历程才输出测区读数。全程加密时可用
limits.mean_duration_s 检查各窗平均时长的最大绝对变化，另报逐窗细减粗秒差。
这只比较相邻档。不同初猜仍按温度、压紧力及可选的单点符号筛查，未保证整片一致。

### Local disagreement between starts / 初猜之间的局部接触差异

For clipped P1 assembly stops, optional `restart.spread_m2` compares
the positive sets of every pair of successful trials at each attempted
endpoint. A symmetric difference above this area triggers a retry
subject to the depth budget. Each level stores the reference surface,
trials store signed nodal pressures in that order. Optional
`limits.disagreement_m2` compares selected solutions on adjacent time
grids at common endpoints and checks the largest area. The full stop is
used, even with a smaller observation window. Equal total areas may
occupy different locations. Neither check rules out a missed branch.

```py
from benchmarks.shoe_history import request
from os_physics.stop_starts import compare
data = request(5.04)
data["model"]["times_s"] = [0., .5, 1.]
data["model"]["stop_feedback"]["bath_K"] = [290., 320.]
data["restart"]["spread_m2"] = 1e-10
print(compare(**data, limits=dict(disagreement_m2=1e-8))["changes"])
```

Neither level detects a switch at the watched node. At 0.5 s the contact
sets differ by 0.08584 mm², exceeding the illustrative 0.01 mm² limit.

装配 P1 切分限位可设 restart.spread_m2，在每个尝试步末比较各成功初猜的正压区。
对称差面积超限则按剩余深度重试。每档保留参考面，试算按其节点顺序保存有符号压强。
limits.disagreement_m2 检查相邻时间网格选中解在共同步末的最大对称差面积。
即使另设小测区仍比较整面，同面积可处于不同位置。上例两档监测节点均未检出
切换，0.5 秒时整面仍相差 0.08584 平方毫米，超过示例 0.01 平方毫米门槛。
不能排除漏支。

### Signed loads after remeshing / 重建后的有符号载荷

```sh
python -m benchmarks.remesh_pad | python -m os_physics - --fields temperature_K,source_W
python -m benchmarks.remesh_pad --shift-m .005 | python -m os_physics - --fields sink_W,structure/reaction_N,metadata/coverage
```

The synthetic 10 mm pad rotates about x to reverse the joint diagonal.
The fixed reference field is 2e6(y−0.005) W/m² inward and 2e7 y Pa
along x, with y in metres. With full coverage, signed input sums to
zero yet temperatures span 298.558 to 301.154 K. Translating by +5 mm
in y drops the cooling half. The sink removes 0.25 W and the support
reacts with −7.5 N along x. Inspect the original and missed loads
in metadata even when the new model balances.

For direct assembly inputs use a named additional_sources entry with
integrated_surface containing source, outward faces and nodal_power_W.
Supply one signed watt value per model node, zero outside the patch.
These are assembled P1 loads. Avoid multiplying by area again.
Optional power_scale belongs outside integrated_surface. Map the
[comparison](mesh.md#compare-the-actual-footprint--复核实际面域) tags
to the rebuilt indices before supplying loads_N to a linear solid.
Quadratic traction work would require separate edge loads.

合成 10 毫米垫块绕 x 旋转，接合面对角线换向。固定参考热流密度为
2e6(y−0.005) W/m²，沿 x 面力为 2e7 y Pa，y 以米计。全覆盖净热量为零，
稳态仍有 298.558 至 301.154 K。沿 y 正向平移 5 毫米漏掉冷却半面，热沉
移除 0.25 W，支座沿 x 反力 −7.5 N。新模型平衡时仍要核对原载荷和遗漏。
直接装配时在 additional_sources 的命名项中用 integrated_surface 指定来源、
外向面与按整网格节点排列的有符号瓦数，面外为零。已经按一次形函数积分，
勿重复乘面积，时程倍率放在外层。按重建标签映射节点力供一次实体使用，
二次位移另需边节点力。

### Quadratic work on clipped faces / 裁剪面的二次虚功

```sh
python -m benchmarks.remesh_pad --order 2 --shift-m .005 | python -m os_physics - --fields structure/residual_N,structure/mid_reaction_N
```

Use gmsh.compare_patch with traction_Pa and quadratic=True.
Scatter rebuilt_quadratic_loads_N by rebuilt_node_tags into loads_N.
Use rebuilt_midpoint_loads_N directly as midpoint_loads_N in the same
rebuilt solid. Each entry pairs two **zero-based model indices** with an
xyz force in N. Repeated loads add. Do not also apply rebuilt_loads_N.
Heat still uses P1. The lower level overlap option quadratic_b=True
returns quadratic_loads_N and midpoint_loads_N local to surface B.

At the corners and edge midpoints of each clipped triangle evaluate the
six parent quadratic functions. Their restrictions are quadratic, so
multiplying by the exact local loads of a linear traction integrates
every cubic work term. On the shifted half pad the work against virtual
x displacement y²/(1 m) is 0.00046875 J. This checks information beyond
net force and moment. It assumes a planar geometry and straight edges.

指定 quadratic=True 后把二次角点载荷按重建标签放入 loads_N，另将
rebuilt_midpoint_loads_N 直接传给同一二次实体的 midpoint_loads_N。
每项为两个从零计的模型节点下标与三向牛顿力，重复项相加。勿再加一次
线性载荷。热场仍用一次形函数。底层 overlap 指定 quadratic_b=True 后，
角点和边载荷下标均相对 B 面。裁剪子三角形的角点及边中点评价母面六个
二次形函数，乘局部线性面力的精确节点力，积分三次虚功。半面算例沿 x
给虚位移 y²/(1 米)，虚功 0.00046875 焦耳，另检验合力与力矩以外的信息。
限直边平面。

### A gradient with nonzero exact stress / 非零应力的解析温度梯度算例

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.remesh_bending
python -m benchmarks.remesh_bending --emit 2 1 2 | python -m os_physics - --fields balance_W,structure/residual_N
```

A cube of side L = 0.01 m receives 1 W through x=L with conductivity
10 W/(m K) and x=0 held at 300 K. The other faces are insulated.
Set G=1000 K/m, κ=0.01/m, E=70 GPa, ν=0.22 and α=8e−6/K.
Apply ±Eκ(y−L/2) along x on the positive and negative ends.
Each resultant is zero, each moment magnitude EκL⁴/12. Transfer from
a fixed 3×3 face grid. The exact temperature is 300+Gx and only
σxx=Eκ(y−L/2) is nonzero. The displacement is

```text
αG ((x²−y²−z²)/2, xy, xz)
+ κ (x(y−L/2)−Ly/2, (Lx−x²−ν(y²−Ly−z²))/2, −ν(y−L/2)z).
```

Differentiating gives zero shear and mechanical normal strains
κ(y−L/2)(1,−ν,−ν) after thermal subtraction. A rigid rotation fixes the
y displacement at (L,0,0). The three datum points remove rigid motion.
With 2 or 4 intervals along x and y and 1 or 2 along z, maximum P2 node
error including edges is below 2e−19 m in this run. Equal-volume
centroid stress RMS errors (Frobenius norm) are below 1.3e−7 Pa for P2
and 1.13–1.77 MPa rounded for P1. This polynomial control isolates load
transfer and approximation. It gives no bound for contact problems.

边长 10 毫米方块，x=0 恒温 300 K，x=L 输入 1 瓦，其余绝热，热导率
10 W/(m K)。两端沿 x 施加相反的线性面力，从固定 3×3 面网格传入。
各端合力为零，力矩大小 EκL⁴/12。温度 300+Gx，只有 σxx=Eκ(y−L/2)
非零。对上式求导并扣除热应变，剪应变为零，正应变为 κ(y−L/2)(1,−ν,−ν)。
刚体转动使 (L,0,0) 的 y 位移为零。面内 2、4 与厚度 1、2 交叉，二次
含边节点最大位移误差小于 2e−19 米。等体积单元重心应力张量误差均方根
二次小于 1.3e−7 帕，一次约 1.13 至 1.77 兆帕。多项式对照仅检验传递与
近似，不约束接触算例的误差。

### Local contact power residual / 接触局部功率残差

For transient pressure feedback (`slope_W_m2K_Pa`), optionally set
`stop_feedback.contact_tolerance_W` to a positive absolute limit. At each
trial temperature T compare nodal bath loads from the current mechanical
pressure and the pressure used in the heat solve. Report the sum of
absolute nodal differences in watts in `contact_trace_W`, including
thermostat nodes. The final `contact_mismatch_W` must meet this limit
alongside pressure and any reversible heat requirement. A failed iteration
limit raises an error. The ledger keeps the heat solve's actual loads.
Sampling or P1 clipping follows the mechanical rule. This diagnostic can
miss subelement cancellation and cannot bound temperature or branch error.

```sh
python -m benchmarks.stop_flux --pressure-only | os-physics - --fields fields/intervals/0/stop_feedback
python -m benchmarks.stop_flux | os-physics - --fields fields/intervals/0/stop_feedback
python -m benchmarks.stop_flux --sampled | os-physics - --fields fields/intervals/0/stop_feedback/contact_trace_W
```

At 25 MPa uniform pressure the synthetic face has conductance 1 W/K.
Its linear temperature varies from 300 to 310 K against a 305 K bath.
The deliberately loose 30 MPa limit admits zero trial conductance.
Both net heats are zero up to rounding, but the initial load mismatch
is 5/3 W. Integrating 10y−5 against the two endpoint hats over normalized
width gives −5/6 and +5/6 W. One pressure update recovers those loads.

瞬态局部压强反馈可增设正的 contact_tolerance_W。在同一迭代温度下，
分别用力学新压强和热求解所用压强计算热浴节点功率，含恒温节点。
contact_trace_W 保存逐次节点差绝对值之和，末项 contact_mismatch_W
必须与压强及可选的可逆热判据同时满足，迭代耗尽报错。热账仍用实际
热求解载荷。与力学采用相同采样或一次面裁切，仍可能遗漏单元内部
相消，不能限定温度或选支误差。合成均压 25 MPa 对应热导 1 W/K，
面温从 300 到 310 K 线性变化，热浴 305 K。故意放宽至 30 MPa 的
压强判据会接受零试算热导。两次净热均约零，但初次节点失配为
5/3 W。归一化宽度上线性温差乘两端帽函数积分各为 −5/6 和 +5/6 W，
一次压强更新后恢复。

### Seed and stopping criterion / 初压与迭代判据

```sh
python -m benchmarks.shoe_separatrix --screen | os-physics --analysis stop_starts - --fields complete,solved,trials/1,pairs/1
```

On a fixed clock, `stop_starts` accepts optional `tolerances_Pa` with at
least two distinct positive pressure tolerances. Supply one or more
distinct nonnegative starting pressures in `initial_Pa`. For each seed,
run all tolerances in order, overriding only the feedback pressure
criterion and seed. Preserve rejected trials. `complete` means every trial
returned, independent of their agreement. Inspect each interval's first
and final pressure mismatch and the pair flags `same_seed` and
`same_tolerance`. Trial indices start at zero. Keep restart and halving
studies separate to ensure the same physical clock. The synthetic
[repelling root](reproduce.md#repelling-implicit-iterate--排斥型迭代不动点)
can differ by 6.054 K even at one seed. No tolerance is recommended
from this sensitivity check. Other roots can still be missed.

在固定时钟上，stop_starts 可指定至少两个互异正压强容差 tolerances_Pa，
配合一个或多个互异非负初压 initial_Pa。逐初压按输入顺序遍历全部
容差，只覆盖迭代初压和压强判据。保留失败项，complete 表示全部完成，
不表示各解一致。查看每段首末压强失配与配对标记 same_seed、
same_tolerance。编号从零开始，重启和步长减半另行比较。合成排斥根
示例中同一初压仍可能相差 6.054 K。此检查不推荐具体容差，也不能排除漏根。

### Filter pressure-start differences / 初压试算的滤波差

```sh
python -m benchmarks.shoe_readout | os-physics --analysis stop_starts - --fields trials/0/readouts,pairs/0/window_difference_K,pairs/1/window_difference_K
```

For fixed-clock trials with thermometer readouts inspect each successful
trial's `readouts` and each solved pair's `window_difference_K` by
sensor and supplied window order. Subtract nodal histories (second
minus first) before applying the same patch response and lag. A
common prescribed initial indication cancels. In this synthetic
one-step stress test the thermometer starts at 302 K with τ=0.2 s.
For 1e−8 versus 0.01 Pa, the first 10 ns means both round to
301.99999995 K, yet the filtered difference is −5.0453e−16 K.
For [0,0.2] and [0.6,1] s the differences reach −0.160 and −3.659 K.
The artificial 3e−8 Pa comparison depends on the numerical stack.
This uses linear interpolation of the saved histories. It does not
establish physical switching or measurement resolution.

固定时钟下设置温度计读出，成功试算返回 readouts。各对成功试算
按第二次减第一次先求节点历程差，再加权滤波，指定的共同初始示值相消。
window_difference_K 按测区名与输入窗序给出。合成单步试验初始示值
302 K，τ=0.2 s。1e−8 与 0.01 Pa 对照，前 10 ns 的两个均值都舍入为
301.99999995 K，直接滤差得 −5.0453e−16 K。后两窗差为 −0.160、
−3.659 K。人为 3e−8 Pa 的结果依赖数值环境。仅限保存历程的线性
插值，不能据此说明物理换支或仪器分辨率。

### Open cavities and variable emissivity / 开腔与温变发射率

```sh
os-physics --run-example analysis/open_cavity --fields cavities
```

In assembly, surface_contact or import_contact, set a cavity's scalar
`surroundings_K` to enable a uniform black reservoir for all escaping rays.
List only participating surfaces. Any omitted wall acts as an opening,
even if it remains in the structural mesh. Use rays, outward solid winding,
and include all opaque obstructions. Back hits and zero sampled escape are
errors. Without this option closure remains mandatory. Standalone
`view_factors.solve(allow_escape=True, ...)` returns raw_escape and escape
fractions before and after symmetric area balancing. Each corrected row
plus escape sums to one. Vary power, seed and subdivisions to assess
visibility error, particularly for small ports (issue #2324).

Optional `emissivity_law` multiplies each base emissivity by a common table
of positive `scale` values at increasing `temperature_K` knots. Interpolate
linearly at each triangle's mean temperature, holding endpoint values
outside the table. Keep every resulting emissivity in (0,1]. Subdivision
uses subtriangle means. Each nonlinear evaluation solves dense diffuse
reflections again (cubic cost in triangle count) with geometry fixed
during Newton. The tangent includes changing emission and reflection.

Positive surroundings_out_W leaves the solids. Assembly intervals report
cavity_surroundings_J by cavity index, contact steps cavity_surroundings_W
and stream audits cavity_surroundings_J. These are included in total
rejection. Group exchange matrices add the reservoir as the last row and
column. The synthetic example replaces the right radiating wall by a 290 K
port while retaining its structural material. Over two intervals the
heater moves 15 mm toward it and net rejection through the port changes
from 1.138 to 1.294 W. No measurements are used.

在 assembly、surface_contact 或 import_contact 的腔内指定常数
surroundings_K，所有逃逸射线与同一黑体环境交换。仅列出辐射参与面，
结构网格仍保留但未列出的面按开口处理。用 rays、实体外法向，列全遮挡。
背面命中或未采到逃逸时报错。省略此选项仍须闭合。独立调用
view_factors.solve 时设 allow_escape=True 可查互易配平前后的 raw_escape
和 escape，后者与各行角系数和相加为一。小开口尤其应改变射线数、
种子和细分复核，见 #2324。

可选 emissivity_law 在递增 temperature_K 表上按各三角形或子面均温
线性插值公共倍率 scale，表外保持端值，乘基础发射率后须在 (0,1]。
牛顿内冻结几何，每次评估重新求稠密漫反射，计算量随面数立方增长，
切线包含发射与反射变化。面组矩阵末行末列为外界。向外为正，计入总排热，
装配区间与流式审计按腔号记 cavity_surroundings_J，接触逐步记
cavity_surroundings_W。合成例保留右壁结构，以 290 K 黑体口替代右壁辐射面，
加热块靠近 15 mm，两步外排 1.138 和 1.294 W，未使用实测。

### Several external radiation temperatures / 多外界与分区发射率

`os-physics --run-example analysis/cavity_zones --fields cavities/0`

Set surroundings_K to an ordered list of black reservoir temperatures.
Supply escape_fractions per triangle, one nonnegative row summing to
one, or group_escape_fractions per import_contact group. The shares
partition direct escape after geometry updates. They prescribe the
external radiance mix and do not trace directions outside. Each
reservoir must have positive sampled aperture. Each reciprocal return
row uses its own weighted escape area. With group_exchange, the last
rows and columns of net_to_W follow the temperature list. Column sums
there give port_net_W, including indirect exchange via gray reflections.
Sum these once for total heat rejection. field_store.audit integrates
the full matrix in cavity_pairs_J. Set emissivity_law per triangle as a
list, or group_emissivity_law by group. Null retains base emissivity.
Subtriangles inherit these settings and evaluate their own temperatures.

按顺序给黑体温度列表及每三角面或每组逃逸份额，各行非负且和为一。
几何变化后按指定份额分配直接逃逸，每个外界需有正采样面积，不追踪
腔外实际方向。发射率可逐面或逐组给温变倍率表，空项用原值，子面按
自身温度更新。开启 group_exchange 后，矩阵末尾按温度顺序追加各外界，
对应列和含灰壁反射的外界间净交换，合计一次即总外排。合成 270 K、
310 K 双外界下两步总外排约 1.13837、1.26723 W。需另核射线采样偏差。

### Directional surroundings / 外界方向分区

Run `os-physics --run-example analysis/cavity_sky --fields cavities/0/port_net_W`.
Give one nonzero port_directions xyz vector per surroundings_K in assembly
axes, omitting escape_fractions. Each escaping ray selects the nearest
direction by angle (first on ties). Include every opaque obstruction among
the oriented cavity triangles. Deformed geometry retraces first hits on
each geometry update while the sky stays fixed. raw_port_escape and
port_escape are fractions of **all** departing diffuse power before and
after reciprocal balancing. Scaling preserves the sampled split on each
patch. Inspect max_port_half_change and vary power and seed. By default each
port needs sampled visibility. No spectral or atmospheric attenuation model.

每个黑体温度配一个装配轴系非零向量，按逃逸射线与方向夹角最小分区，
并列取首项。遮挡面须纳入有向腔壁，变形更新时重新追踪，外界方向固定。
修正前后份额均以各面全部出射功率为分母，需核对半样本变化及采样收敛。
合成上下半球 270、310 K，首步向上净排 1.01950 W，向下净吸 0.08476 W。
默认各区均需采到逃逸射线，不含光谱或大气衰减。

### Changing temperatures and hidden ports / 时变外界与遮挡端口

For transient assembly, surface_contact or import_contact cavities, a
two-dimensional surroundings_K gives one row of positive Kelvin values
per times_s interval, one column per port. Use [[270], [310]] for one
varying bath. A flat list still specifies simultaneous constant baths.
The interval row is held throughout the implicit step, including geometry
updates. Assembly reports the final row. Named contact retains the whole
table. Downstream pulse and harmonic heat hold the selected preload row.

Use allow_dark_ports only when zero visibility is plausible. Ports with
zero sampled aperture keep their original positions and zero transfers
in net_to_W, even if all are hidden. Check geometry.unsampled_ports
(zero-based) and port_area_m2, or cavity_port_area_m2 in contact history.
Repeat with different ray counts and seeds. A missed small opening also
gives zero sampled area.

```python
from os_physics import examples, import_contact

job = examples.load("analysis/cavity_sky")
job["cavities"][0].update(port_directions=[[-1, 0, 0], [1, 0, 0]],
                          surroundings_K=[[370, 270], [250, 370]],
                          allow_dark_ports=True)
print(import_contact.solve(**job)["cavities"][0]["port_net_W"])
```

瞬态腔体可用二维 surroundings_K，按 times_s 区间逐行给各端口正温度（K），
单口用单列，扁平列表仍为多个恒温口。隐式步内及变形迭代保持该行，
assembly 输出末行，命名接触保留全表，后续脉冲与谐振发热沿用所选预载行。
仅在可能全遮挡时启用 allow_dark_ports。零采样面积端口保留位置及零交换，
可查几何审计的 unsampled_ports（从零编号）与 port_area_m2，或接触历史
cavity_port_area_m2。漏采小开口也会得零，需改变射线数和种子核查。
上例合成腔体仅向 +x 开口，−x 区两步均为零，+x 区由净排 1.957 W
转为净吸 4.638 W。

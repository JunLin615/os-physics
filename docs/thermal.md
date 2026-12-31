# Thermal networks

Use the synthetic [series example](../examples/thermal.json) or run

```python
from os_physics.thermal import solve
print(solve(power_W=[6, 0, 0], links=[[0, 1, 3], [1, 2, 1.5]], fixed_K={"2": 300}))
```

A 6 W source across 1/3 and 2/3 K/W in series gives 306, 304 and 300 K.
The sink extracts 6 W. All example data are synthetic.

* Each entry of power_W corresponds to one isothermal node, indexed from zero.
  Sum heat generation density times volume and inward flux times area in SI.
* Each link is [i, j, G] for G in W/K. Use kA/L for a homogeneous bar or
  1/R for a contact resistance in K/W. Optionally append slope (W/K²)
  and reference (K) for G + slope × (mean endpoint temperature − reference).
  This integrates an affine conductivity exactly along a source-free steady bar.
  Check applicability against material data independently.
* fixed_K maps indices to thermostat temperatures. Every steady connected
  component needs a thermostat or a cooling boundary.
* convection rows are [node, h times area in W/K, ambient K].
  radiation rows are [node, emissivity, area in m², surroundings K] for
  diffuse gray surfaces facing a large black enclosure at unit view factor.
* For a transient provide times_s starting at zero, initial_K matching thermostats,
  and capacity_J_K per node (mass times specific heat, positive on free nodes).
  Boundary conditions are constant. Each time interval takes one backward Euler
  step. Halve steps and compare the observable to assess first-order time error.

temperature_K and flows describe the final state. link_W is positive i to j,
environment_W positive to surroundings and sink_W positive into thermostats.
history_K includes the initial state followed by each transient state.
iterations counts sparse Newton updates per solve. residual_W is the worst
absolute free-node imbalance across converged steps, including storage.
Use small networks. Very stiff, poorly scaled or strongly nonlinear cases
may fail. Refine the spatial network separately to assess lumping error.

## Cartesian finite volumes

Run `os-physics examples/thermal-grid.json --fields temperature_K,residual_W`.
The synthetic slab gives two rows of 301, 303, 305 and 307 K. The input heat
flux of 1000 W/m² over 0.0001 m² supplies 0.1 W. Check the sum of environment_W
for the opposite face heat rejection.

Within grid specify shape [nx, ny, nz], spacing_m [dx, dy, dz] and k_W_mK.
Each conductivity, optional generation_W_m3 and transient capacity_J_m3K can
be scalar or flat per-cell data in index order x + nx × (y + ny × z).
Cell centers are returned under grid.centers_m in the named right-handed
Cartesian frame, with origin_m at the minimum corner (default zero).
Internal links use series half-cell resistances, assuming perfect interfaces by default.
Specify one boundary per whole face in faces (x-, x+, y-, y+, z-, z+).
Use temperature_K, inward flux_W_m2, h_W_m2K with ambient_K, or the radiating
face law below. Unspecified
faces are insulated. Temperature and film boundaries include the half-cell
resistance and contribute to environment_W. Additional top-level nodal data
act directly on centers. power_W output sums generation, imposed face fluxes
and extra nodal power. link_nodes gives endpoint pairs for link_W.
Use mesh refinement to check center temperatures. The uniformly heated slab
test against a quadratic profile shows fourfold error reduction on halving
cell size. This result concerns that test only.

## 热网络与三维规则网格

运行 `os-physics examples/thermal.json examples/thermal-grid.json --fields temperature_K`。
这些合成算例分别检验串联热阻与一维热流。节点从 0 编号，power_W 表示输入功率，
links 每行给两端编号与热导 W/K，可追加热导斜率 W/K² 和参考温度 K，
按端点平均温度线性修正。fixed_K 指定恒温节点。convection 给节点、对流系数乘
面积 W/K 和环境温度 K。radiation 给节点、发射率、面积 m² 和大黑腔环境温度 K。
瞬态另给初值 initial_K、热容 capacity_J_K 和从零递增的 times_s。每段时间采用一步
后向欧拉，history_K 保存各时刻结果。建议将时间步减半检查误差。

grid 内 shape 和 spacing_m 分别指定三向格数和步长。origin_m 为最小角点，
frame 为右手坐标系名称。单元中心 centers_m 以 x 最快、z 最慢排列。热导率 k_W_mK、
体热源 generation_W_m3 和体积热容 capacity_J_m3K 可以为常数或按此顺序给出。
内部界面按两个半单元热阻串联，默认理想接触。faces 内可给 x- 等整面设置
恒温、向内热流密度、对流换热或下文辐射边界，默认绝热。外部散热见 environment_W，
恒温节点散热见 sink_W，均向外为正。另给的节点功率会与体热源和表面热流相加。
峰值平衡残差 residual_W 仅反映迭代收敛，应另做网格加密检查。

## Convection and radiation at one exterior face / 同一外表面的对流与辐射

```sh
os-physics examples/thermal-surface.json --fields temperature_K,surface_exchange
```

For a Cartesian grid, set a whole face such as `grid.faces["x+"]` to
`{"emissivity":0.9,"surroundings_K":280,"h_W_m2K":10,"ambient_K":300}`.
Omit the last two fields for radiation alone. Use constant emissivity
in (0,1], positive temperatures and nonnegative h. Temperatures and h
can each be constant or supplied per interval for backward Euler.
The synthetic example switches a fan from 0 to 10 to 30 W/(m² K)
with a fixed 280 K black enclosure. Steady cases use scalars.

For each exterior cell face solve the massless surface balance

    (Tc − Ts)/R = A h (Ts − Tair) + A ε σ (Ts⁴ − Tsky⁴)
    R = Δx/(2 k A)

with cell temperature Tc, face temperature Ts and normal spacing Δx.
The two flows share a single half-cell resistance. Both are positive
outward and can have opposite signs. The radiating face sees a large
black enclosure at unit view factor. Use the existing enclosure model
for mutual radiation. Top-level nodal baths still act directly on the
cell center. Avoid applying the same surface twice.

For each such face, `surface_exchange` lists node IDs, face centers in
the grid frame, area per patch, final temperatures and separate rates.
`interval_end_K` follows `times_s[1:]` under each interval's conditions.
The cell balance includes both losses in `environment_W`. With
`path_energy`, use `radiation_start` and `convection_start` as zero-based
offsets into each interval's `paths.radiation_J` and `paths.convection_J`
for as many entries as there are nodes on that face. Convection entries
are omitted if h is always zero. Linear exponential propagation and
modal grid references do not support this nonlinear boundary.

在规则网格整面（如 x+）同时指定发射率、黑腔温度、对流系数和气温。
省去后两项即为纯辐射。发射率为 (0,1] 内常数，绝对温度为正，
对流系数非负。稳态用常数，后向欧拉瞬态的各温度和对流系数也可逐段
给出。示例将风冷系数由 0 切到 10 再到 30 W/(m² K)，黑腔保持 280 K。

按上式逐外表面单元求无热容的面温 Ts，Tc 为单元中心温度，Δx 为
法向格距。两条路径共用一个半单元热阻，向外为正，可异号。假设对
大黑腔视因子为一。面间辐射另用腔体模型。顶层节点边界仍直接作用于
单元中心，避免重复施加。surface_exchange 分面列出网格坐标系中的
面中心、节点编号、每片面积、末温与两种散热率。interval_end_K
按各时段条件给出段末面温，对应 times_s 去掉初值。两种损失已计入
environment_W。开启 path_energy 后按上述起始下标（从零计）
从每段路径热量数组中取该面的节点数项。全程无风冷时省略对流项。
此非线性边界不适用线性指数推进和网格模态参照。

### Absorbed power maps on a cooled face / 散热面上的吸收热流图

```sh
os-physics examples/thermal-absorbed.json --fields surface_exchange,intervals
```

Use `grid.faces["z+"]["absorption"]` with optional convection and/or
radiation. A static map for a 2 × 3 × 1 grid with
10 mm × 10 mm patches can be supplied as

```json
{
  "source": "Synthetic heat spot",
  "frame": "plate",
  "axes": "yx",
  "flux_W_m2": [[1000, 200], [0, 0], [0, 0]],
  "total_W": 0.12,
  "max_abs_error_W": 1e-12
}
```

* Supply **already absorbed**, finite, nonnegative cell-face averages
  in W/m². Without `edges_m`, every patch must match the thermal grid. Use its frame and
  origin, spacing and extent. The map carries the frame name and shape
  through its data. Check physical registration upstream. In this mode no resampling,
  reflection correction or power renormalization is applied.
* The first letter of `axes` indexes rows and the second columns.
  Both increase along the named Cartesian axes from their minimum
  coordinates, even on a minus face. For x± use yz or zy, for y± use
  xz or zx, for z± use xy or yx. Use explicit singleton dimensions.
* A single matrix repeats. For a switching source supply one matrix
  per interval as the outer dimension. Give the upstream `total_W`
  per map or a scalar common to all maps. The `absorption` report
  returns the area integral minus this target in `difference_W`.
  Optional `max_abs_error_W` rejects larger absolute discrepancies.
* Add the inward absorbed patch watts to the left side of the surface
  balance above. The reported `absorbed_W` and, with `path_energy`,
  `paths.absorbed_J["z+"]` follow the face report's **nodes** order.
  They already count toward input power and energy. Air and radiation
  remain separate outward paths. In the transient example the spot
  moves to the opposite corner and turns off, depositing 0.24, 0.24
  and 0 J in the three intervals.

面上给 absorption，可选对流、辐射或两者。上例为 2 × 3 × 1
网格、10 mm × 10 mm 面片的固定热流图。传入已吸收的非负有限面平均
热流密度，单位 W/m²。坐标系名称须与网格相同。未给 edges_m 时各面片必须一一对应，
上游核对原点、间距和覆盖范围。此处不重采样、不再扣反射或重调总量。

axes 第一字母为行、第二字母为列，均从最小坐标沿正向递增，负面也不翻转。
x± 取 yz 或 zy，y± 取 xz 或 zx，z± 取 xy 或 yx。保留长度为一的维度。
单矩阵重复使用，切换时最外层每时段一张图。total_W 给上游每图总功率
或共同标量。difference_W 为面积积分减去该值，可设 max_abs_error_W
拒绝绝对差超限的输入。

上式左侧加上向内吸收功率。末时刻 absorbed_W 和启用 path_energy 后
每段的 paths.absorbed_J 按结果面片的 nodes 次序排列，已计入总输入。
对流与辐射仍独立向外计量。瞬态示例的热斑移至对角后关断，三段分别
沉积 0.24、0.24、0 J。

### Signed external heat flux / 有符号外部热流图

```sh
os-physics --run-example thermal-flux --fields history_K,surface_exchange,intervals
```

Use `external_flux` on a grid face with the same keys and pixel rules as
`absorption`. Both flux density and total power are signed, positive inward.
Use either map or both for distinct sources. Omit both cooling laws to
exclude environmental exchange on that face. A steady system still needs
a thermal reference. Use backward Euler for transient maps. Set scalar
flux or prescribed temperature on other faces only. The massless surface
balance includes both maps on its left side. Final `external_flux_W` and
per-interval `paths.external_flux_J` use the same order and input accounting
as absorption. An inactive radiation law has no path entries.

The synthetic 100 J/K cell gains 300 J in 5 s, then loses 300 J in 10 s.
The half-cell resistance of 0.05 K/W gives interval-end surface temperatures
306 and 298.5 K while the center reaches 303 and 300 K.

规则网格面上 external_flux 的字段和像素规则与 absorption 相同，
热流密度与总功率均可带符号，向内为正。可分别或同时给出不同来源的两张图。
省去对流和辐射即无该面的环境换热，稳态仍需其他温度基准。瞬态图用后向欧拉法。
标量热流或指定面温仅可放在其他面。两图功率相加计入上式左侧。
末值 external_flux_W 和各段 paths.external_flux_J 沿用吸收图的次序及输入记账。
无辐射则省略相应路径项。合成例中热容 100 J/K，前 5 秒吸热 300 J，
后 10 秒放热 300 J。半格热阻 0.05 K/W，两段末面温分别为 306 和
298.5 K，中心温度分别为 303 和 300 K。

### Independent face clocks / 表面热流独立时钟

```sh
os-physics --run-example thermal-clocks --fields surface_exchange/x+,intervals
```

On a transient grid, each absorption or external_flux object may have
its own strictly increasing times_s spanning the solve. Supply law
`hold` with one map per source interval or `linear` with one map per
source time. Keep pixel geometry fixed. The source clock applies to
flux_W_m2 and total_W. Power and moment diagnostics in W and W m
and max_abs_error_W checks refer to original maps. After projection,
each patch receives its integrated heat divided by the solver step.
Inspect interval_J and the first moments in J m on that solver clock.
For rasters compare interval_J + interval_outside_J with interval_source_J.
Last-step loads are means. Even the interval-end surface temperature
uses the mean load. Refine the solve near events to resolve peaks.

Here each solver step intercepts 40 J of an 80 J synthetic pulse slice.
The reversible heater adds 40 J then removes 40 J. The insulated cell
stores 80 J in total, ending at 300.8 K.

瞬态网格各面 absorption 和 external_flux 可分别给覆盖求解区间的
严格递增 times_s。law 取 hold 时每源时段给一张图，取 linear 时
每源时刻一张。像素几何固定。flux_W_m2 和 total_W 采用源时钟，
W、W m 诊断及 max_abs_error_W 检查对应原始图。空间投影后按求解步
对每块面输入积分再取步均值。查看求解时钟上的 interval_J 和一阶矩
（J m），核对栅格的 interval_J 加 interval_outside_J 与 interval_source_J。
末步载荷及步末面温均使用步平均加载，峰值需加密时间步。

合成例每个求解步的光脉冲输入 80 J，其中 40 J 落在面内。
可逆加热器先加 40 J 再抽走 40 J。绝热单元共储热 80 J，末温 300.8 K。

### Nonmatching rectangular pixels / 非匹配矩形像素

```sh
os-physics --run-example thermal-raster --fields surface_exchange/z+/absorption,surface_exchange/z+/absorbed_W
```

Supply `absorption.edges_m` keyed by the two axis names. Use strictly
increasing pixel boundaries in the grid frame, including the outer edges.
For each supplied map the solver integrates piecewise constant irradiance
over rectangular intersections. Regions without pixels receive zero.
The example has one row and two columns on six thermal patches, depositing
0.17 W. No point, rotated or curved inputs are implied.

An overhanging raster fails unless you explicitly set `allow_spill: true`.
Completely disjoint maps always fail. Check `covered_area_m2` and the
power ledger. `mapping_residual_W` equals `integrated_W` on the face
plus `outside_W` minus the full pixel integral `source_W`. No rescaling.
If supplied, `max_abs_error_W` checks both full and deposited power
against `total_W`, even when spill is enabled.

在 absorption.edges_m 按轴名给出同坐标系的严格递增像素边界，包含两端。
各时段共用边界，按矩形交叠面积积分，未照处为零。例中一行两列覆盖六个
面片，总沉积 0.17 W。仅适用于轴对齐矩形常值像素。越界默认报错，显式
允许 allow_spill 后单列面外功率，完全错开仍拒绝。检查覆盖面积及映射残差
（面内加面外减源图功率）。不重新归一化。若给功率容差，源图和面内两项
均与上游声明比较。

For each absorption or external map inspect the Cartesian first moments
∫ r q dA (W m, xyz order in the grid frame). `source_moment_W_m` uses
all pixels, `covered_moment_W_m` clips them to the face and
`mapped_moment_W_m` uses thermal patch centers. `moment_change_W_m`
is mapped minus covered. These remain defined for zero net power.
`covered_area_m2` includes zero-flux pixels.

每张吸收或外部热流图均给出网格坐标系 xyz 顺序的一阶矩 ∫ r q dA，单位 W m。
source_moment_W_m 按整图计算，covered_moment_W_m 限面内覆盖区，
mapped_moment_W_m 按热网格面片中心计算。moment_change_W_m 为落格后减覆盖区，
即使净功率为零也有定义。covered_area_m2 包含热流为零的像素。

## Contact and heater pulses · 接触与脉冲加热

Run `os-physics examples/thermal-pulse.json --fields intervals,temperature_K`.
Optional grid.contacts rows [i, j, R] add area-specific resistance R in m² K/W
between face neighbors. Enter each pair once. The solver divides R by the
shared face area and adds it in series with both half-cells. A top-level
extra_power_W matrix adds one vector of constant nodal watts per interval to
baseline loads. Include switching times explicitly. The example applies 2 W
for 3 s then cools for 4 s. Each intervals record contains integrated
input_J minus environment_J, sink_J and stored_J as imbalance_J. Loss rates
use the endpoint as in backward Euler. A closed energy budget can coexist
with large time discretization error.

grid.contacts 每行给相邻单元编号与面接触热阻 m² K/W，每对填一次。求解时除以
共用面积再串联两个半单元热阻。顶层 extra_power_W 在基础热源上叠加逐时段恒定
的节点功率，每个时段一行，时间点应包含开关时刻。示例先加热 2 W 共 3 秒，再
自然冷却 4 秒。intervals 每段给出输入、环境散热、恒温节点散热、储能变化和收支
差额，单位 J。按后向欧拉取时段末散热率，能量守恒仍需配合时间步加密检查。

Run `os-physics --run-example thermal-solid-storage --fields grid/contacts`.
Each explicit contact reports the adjacent nodes in increasing grid coordinate
order and the corresponding link index. Final flow_W and jump_K are positive
from first to second. face_K removes each half-cell drop. The jump equals
flow_W times resistance_K_W. For transients interval_end_W and
interval_end_face_K follow times_s[1:] and give instantaneous values.

上述命令按网格坐标递增方向报告每个显式接触的节点、连接编号、面积与热阻。
末值 flow_W 与 jump_K 均以第一侧流向第二侧为正，温差等于功率乘以
resistance_K_W。face_K 扣除了各自半格温降。瞬态 interval_end_W 与
interval_end_face_K 按 times_s 去掉初值，给出各段末瞬时功率和两侧面温。

### Independent volumetric heater clocks / 独立时钟的体热源

```sh
os-physics --run-example thermal-logs --fields generation_history,grid/contacts,history_K
```

For a transient Cartesian grid, each named entry in top-level
`generation_history` gives a source description, grid frame, strictly
increasing times_s covering the solve, law and generation_W_m3 matrix.
Rows contain signed volumetric rates for every cell in grid order.
Use `hold` for one row per source interval or `linear` for one row per
source time. Each solver interval uses the integrated log divided by
duration, added to static generation and extra_power_W. Even exponential
propagation and modal checks see this averaged forcing. Include switching
times and refine the solver clock to resolve peak temperatures.

Inspect each source's interval_mean_W, interval_J and per-cell cell_J
over the solved span. In this synthetic insulated joint the pulse contributes
4 J and the moving heater 8 J. Stored energy follows the specific heat
table across 305 K.

瞬态规则网格顶层 generation_history 的每个具名热源给出来源 source、
网格坐标系 frame、严格递增且覆盖求解区间的 times_s、插值规律 law 和
generation_W_m3 矩阵。每行按网格次序给所有单元的带符号体热源。
hold 为每个源时段一行，linear 为每个源时刻一行。按求解步积分再除以
步长，叠加到静态体热源和 extra_power_W。指数推进及模态核对同样使用
步均值，分辨峰温时应纳入开关时刻并加密步长。结果按来源给出各步
均功率、输入热量及求解区间内各单元累计热量。合成绝热接头的脉冲与
移动热源分别输入 4 J 和 8 J，储热按温变比热表跨越 305 K 计算。

### Conductivity at cell centers / 单元中心温变导热率

```sh
os-physics --run-example thermal-conductivity --fields temperature_K,grid/contacts,grid/conductivity
```

Instead of a scalar or array, supply grid.k_W_mK as an object with
`source` and `csv_text`. Use T_K or T_C and k_W_mK columns with strictly
increasing temperatures and positive conductivities. All cells share
one isotropic law. Each residual evaluation interpolates linearly at
cell centers and updates both interior and exterior half-cell resistances.
The iteration holds k fixed during each linear correction and checks
the updated heat balance. Steep curves can stall. Cell centers must
remain within the table. Use backward Euler for transients. This is a
cellwise constant approximation. Refine the grid for steep gradients.

In table mode prescribed face temperature losses appear in
`surface_exchange` as fixed_face_W and in paths.fixed_face_J when
enabled, included in environment totals. In the synthetic slab, the
cold center rise u satisfies u(1+u/10) = 4. The interface drop is 4 K at
8 W. This checks the discrete equations.

规则网格 grid.k_W_mK 也可给含 source 和 csv_text 的对象。温度列 T_K
或 T_C 严格递增，k_W_mK 为正。所有单元共用一张各向同性表，每次计算
残差时按中心温度线性插值，更新内部及外表面的半格热阻。每次线性修正
固定导热率，再按更新值检查热平衡。陡峭曲线可能不收敛，中心温度必须
在表内。瞬态用后向欧拉。格内导热率视为常数，陡梯度需加密网格。

此模式下指定面温的散热率在 surface_exchange 的 fixed_face_W，
热量在开启路径记账后的 paths.fixed_face_J，均计入环境散热。合成板
冷端中心温升 u 满足 u(1+u/10) = 4，8 W 时接触温差 4 K，核对离散方程。

### Material partitions / 分区材料

```sh
os-physics --run-example thermal-materials --fields grid/conductivity,grid/contacts,intervals/2/paths
```

Choose `grid.materials` in place of `grid.k_W_mK`. Each named region gives
a nonempty list of cell indices `nodes` (x fastest) and its own `k_W_mK`
table as above. Cover every cell exactly once. For transients optionally
supply a constant positive `density_kg_m3` and a `cp_J_kgK` table with
source, csv_text and columns T_K or T_C and cp_J_kgK. Each cell mass is
density times volume. The temperature must satisfy both local tables.
Use zero constant capacity at these cells if supplying capacities for
others. Material storage precedes explicit solid_storage in sorted name
order. See grid.conductivity.materials for each storage_index. The same
cell-center approximation and backward Euler restrictions apply.

In the synthetic example, with rises p and b above 300 K, the integrated
heat changes from the start are p + 0.05 p² and b − 0.01 b² J respectively.
Reversing the heater moves the signed interface jump from +1.435 K in
the first step to −0.870 K in the last. Compare `interval_end_jump_K`
with the difference of the two reconstructed `interval_end_face_K` values.

用 grid.materials 替代 grid.k_W_mK。具名分区分别给出非空的节点列表
nodes（x 最快）和上述格式的 k_W_mK 表，全网格无重无漏。瞬态还可
同时给正的常密度 density_kg_m3 和 cp_J_kgK 表，后者含 source 与
csv_text，温度列 T_K 或 T_C，比热列 cp_J_kgK。质量取密度乘单元体积。
中心温度需满足本地两表范围。若另给常热容数组，这些位置填零。
材料储热组按名称排序，排在显式 solid_storage 之前，索引见
grid.conductivity.materials 各区 storage_index。格心近似及后向欧拉限制同上。

合成例两区相对 300 K 的温升为 p、b，累计储热分别为 p + 0.05 p²、
b − 0.01 b² J。换侧加热后界面温跳从首步 +1.435 K 变为末步 −0.870 K。
可对照 interval_end_jump_K 与 interval_end_face_K 两侧重建面温之差。

### Orthotropic spreaders / 正交异性均热板

```sh
os-physics --run-example thermal-orthotropic --fields grid/conductivity,grid/contacts,surface_exchange/z+/temperature_K
```

The grid-wide table or any material table can replace its single
conductivity column with three positive columns `kx_W_mK`, `ky_W_mK`,
`kz_W_mK` at common temperatures. The principal axes must coincide
with the grid axes. Each half-cell resistance uses the component normal
to that face, including at contacts and external boundaries. If any
region uses this form, inspect grid.conductivity.final_axial_W_mK
by axis and cell. Isotropic regions repeat the same value on each axis.
Rotated tensors with cross terms are unsupported.

In this synthetic example the upper spreader conducts twice as strongly
along x as along y. From the heated corner, adjacent centers reach
302.467 K along x and 302.377 K along y. The heated surface patch reaches
306.423 K, with 0.4 W leaving through the lower sink.

整网格或单区表均可将导热率列换成同温度点的三列正值 kx_W_mK、
ky_W_mK、kz_W_mK。材料主轴须与网格轴重合，不支持带交叉项的旋转张量。
内部、接触与外边界各半格热阻按面法向分量求取。任一区使用此格式时，
按轴与单元查看 grid.conductivity.final_axial_W_mK，各向同性区三轴相同。

合成上层均热板 x 向导热率是 y 向的两倍。受热角沿 x、y 两向的邻格
中心分别达到 302.467 K、302.377 K，受热面块为 306.423 K，
下层冷端散去 0.4 W。

## Tabulated conductivity · 温度相关热导率表

Run `os-physics examples/thermal-bar.json`. The optional bars array describes
source-free, constant-area, one-dimensional conductors. Each requires two
nodes, area_m2, length_m, increasing temperature_K samples, corresponding
positive k_W_mK samples and a source string. Each bar contributes a link
after grid and regular links. Heat from i to j is A/L times the integral
of k(T) from Tj to Ti. Integration splits at every table knot and assumes
linear interpolation. The synthetic example integrates 50 W across a
20 K difference. Evaluating only at 310 K would give 60 W.

There is no extrapolation. Fixed and initial temperatures must fall inside
all applicable tables. Newton trial temperatures are limited to the shared
interval. A stalled or unconverged solve needs investigation of loads,
data coverage and conditioning. Convergence checks both nodal residuals
(1e-10 W plus 1e-10 times absolute local power) and the Newton correction
(1e-9 K), or accepts exact balance. Bars have no distributed storage.
In transients they approximate quasi-steady links between lumped capacities.

bars 每行对象指定两端 nodes、截面积 area_m2、长度 length_m、递增温度
temperature_K、对应正热导率 k_W_mK 和来源 source。假定一维等截面杆内无热源，
逐段线性插值并积分。示例在 20 K 温差下传热 50 W，单取中点会高估为 60 W。
link_W 内这些杆排在网格与普通热连接之后。初温和恒温须落在关联材料表的共同
温区内，迭代限制在表内，禁止外推。停滞时应复核载荷、温区和数值尺度。瞬态
仅在节点储热，杆按准稳态处理。

## Solid heat storage from a table / 固体比热表与储能

```sh
os-physics examples/thermal-solid-storage.json --fields history_K,intervals
```

The synthetic two-cell plate receives 4 W for three seconds, then
cools across a resistive contact. The second cell has a convective
end face and a separate radiating area. The first cell passes the
305 K table knot during heating. Inspect `history_K` and compare
`intervals[].solid_J` with the input minus heat rejected. The
example uses a coarse time grid to illustrate the data flow.

For `kind="thermal"` use `solid_storage` with backward Euler. Each
group lists distinct `nodes` (grid cells use the same x-fast order),
a positive `mass_kg` **per node** or a vector in that order, a
`source` string, and inline `csv_text`. Use exactly two columns,
`T_K` or `T_C` and `cp_J_kgK`. Supply at least two increasing
temperatures, positive in kelvin, and positive specific heats.
For a grid, multiply density by cell volume to obtain each mass.
The result echoes the groups with temperatures converted to kelvin.

Each step stores m ∫ cp(T) dT between the previous and new temperatures,
integrating the linear pieces across all intervening knots. Newton uses
the endpoint heat capacity and can shorten steps near steep transitions.
All temperatures must remain inside the table and any applicable
conductivity range. This model covers sensible heat at fixed mass.
Latent heat, hysteresis and changes of state are outside its scope.

Omit constant heat capacities when tables cover all free solid nodes.
In mixed networks set `capacity_J_K` (or grid `capacity_J_m3K`) to
zero at each table node and positive on ordinary free nodes. Each
node can have only one solid or fluid inventory. The signed joules in
`solid_J` follow input group order and already count toward `stored_J`.
Enable `path_energy` for per-node values. Passive sliding feedback uses
the minimum tabulated heat capacity for its positivity check.

示例为合成双单元板，首单元加热 4 W 共 3 秒后停热，经接触热阻向另一
单元传热。后者端面对流，另有辐射面积。首单元升温跨过 305 K 表结点。
读取 history_K，逐段比较输入减去散热与 solid_J。粗时间步仅演示流程。

在 thermal 后向欧拉瞬态中添加 solid_storage。每组指定互异节点 nodes
（网格以 x 最快），mass_kg 是**每个节点**的质量或按节点排列的质量向量，
网格单元质量取密度乘体积。另给来源 source 和内嵌 csv_text，仅含 T_K 或
T_C 与 cp_J_kgK 两列。至少两行，绝对温度为正且严格递增，比热为正。
结果按组回传换成开尔文的表格。逐段储能为质量乘起止温度之间的比热
积分，跨表结点分段线性积分，牛顿迭代用末温热容，陡变处可缩短迭代步。
温度需落在比热与适用导热率表的共同范围，仅支持恒质量显热，不含潜热、
相变或滞回。

全部自由固体节点查表时可省略常热容。混合网络的查表节点将
capacity_J_K 或网格 capacity_J_m3K 置零，普通自由节点给正值。
同一节点只允许一份固体或流体储热模型。solid_J 按输入组顺序给出
有符号储能变化，单位 J，已计入 stored_J。开启 path_energy 可查各节点。
滑移被动反馈用表内最小热容检查正定性。

## Sparse direct solver · 稀疏直接求解

Run `os-physics examples/thermal-sparse.json --fields factorizations,residual_W`.
This synthetic 96-node slab uses one sparse LU for 16 equal steps. The solver
stores the last factorization within a single solve and only reuses it for
linear operators with identical time steps. Changes in power affect the
right-hand side. Radiation, nonzero conductance slopes or tabulated bars
require fresh factors on every Newton solve. factorizations counts these
decompositions, including any correction used to confirm convergence.
Full temperature history still costs nodes × time points. LU fill can make
large 3D problems memory intensive. Check scaling on representative grids.

示例含 96 个节点和 16 个等长时间步，线性系统复用一次稀疏 LU 分解结果。
仅在一次求解内保留最近一次分解，步长改变后按需重算。热源变化只影响右端项。
辐射、非零热导斜率或查表导热杆会触发逐次牛顿求解重新分解。factorizations
包含验证收敛时使用的分解。完整温度历史和三维稀疏消元填充仍会占用内存。

## Linear exponential steps / 线性指数推进

Set integrator to exponential for small transient networks with constant
conductances, fixed temperatures, convection and piecewise constant powers.
No radiation, bars or variable links. This uses a dense symmetric eigensolve
after capacity scaling. The integrated modal slopes give both endpoint and
interval-average temperatures, including isolated zero-rate modes. Energy
terms use interval averages, reported link and sink rates are instantaneous
at the end, and residual_W checks the interval-average nodal balance.
Default backward_euler remains sparse. See [warm-up timing](monitor.md).

小型线性瞬态网络可选 integrator 为 exponential，允许分段恒功率、固定温度
和对流。热容缩放后采用稠密对称特征值分解，含零衰减模态。时段能量按积分
均值计算，末端功率为瞬时值，残差检验时段平均热平衡。默认仍用稀疏后向欧拉。

## Sparse exponential action · 稀疏矩阵指数作用

For a linear transient use `integrator="sparse_exponential"` with the same
inputs and balance convention as exponential. For example, after installation

```sh
sed '2i\  "integrator": "sparse_exponential",' examples/thermal-sparse.json | python -m os_physics - --fields residual_W,factorizations
python -m unittest discover -s tests -p test_sparse_exponential.py
```

On a normalized step the free-node temperature increment obeys
u′ = A u + b with A = −Δt C⁻¹G and b = −Δt C⁻¹ times initial residual.
Append two scalar states with derivatives y′ = z and z′ = 0 and drive
u with b y. Unit initial y gives the endpoint change. Unit initial z
gives the mean change by integrating the same response over the step.
SciPy expm_multiply applies this augmented exponential to both vectors
without dense modes, LU or an inverse of G. Stiff systems with large
steps may require many sparse products. History and topology still cost
memory. Compare balances and step subdivision for numerical sensitivity.

The synthetic insulated unit cube uses 16³ cells, unit SI conductivity
and volumetric capacity. Starting at 300 K plus a 1 K product of cos(πx),
cos(πy), cos(πz), the continuum rate is 3π² per second by separation
([Neumann series background](https://web.math.ucsb.edu/~grigoryan/124A/lecs/lec18.pdf)).
Substitution into the centered face differences gives the discrete rate
12 n² sin²(π/(2n)). The test uses this latter rate to isolate propagation
error. All inputs are generated locally.

线性瞬态可用 sparse_exponential，输入和能量约定同 exponential。将常数与
线性斜坡并入稀疏系统，一次求出步末与步内平均温升，允许绝热零模态。
无需稠密模态分解，分解计数为零。大步长刚性系统的矩阵乘法次数可能很高，
完整历史和拓扑仍占用内存。上例以恒温边界和脉冲对照稠密解，另用 4096
单元绝热立方体余弦温度场的离散解析衰减率检验推进误差。均为合成验证。

## Mutual radiation / 面间辐射

Run `os-physics examples/thermal_cavity.json`. Each closed enclosure lists
isothermal face nodes, areas, constant opaque diffuse gray emissivities
and a sourced matrix F of outgoing fractions (row i to column j). Include
self-view for concave walls. Check visibility independently. Rows must sum to
one and AᵢFᵢⱼ = AⱼFⱼᵢ within 1e−12 (absolute closure, relative reciprocity).
Use a fixed black face to represent an opening. Avoid counting the same
area again under radiation. For small cavities a dense solve eliminates
radiosity J = εσT⁴ + (1−ε) FJ once. Each pairs_m2 triple gives two zero-based
local face indices and effective exchange area including reflections.
Corresponding final pair_W is positive from first to second. Only external
boundaries contribute to environment_W. Use steady or backward Euler.

合成同心球内外面积比 1:4，内球只见外球，外球自见 0.75。按内面积折算的
无量纲辐射热阻为 1/0.6 + 0.25(1/0.4 − 1)。外球恒定 300 K，内球输入 1 W
后稳态 328.89093 K。封闭小腔体按面给出节点、面积、发射率、角系数矩阵和来源，
检查行和与面积互易，遮挡和几何真实性需另核。漫灰不透明等温面，开口可用恒温黑面，
勿重复计入外界辐射。pairs_m2 按局部面序号列出含多次反射的有效面积，pair_W
为末态前面流向后面的瓦数。内交换不计入环境损失，仅支持稳态与后向欧拉。

### Geometry and visibility / 几何与遮挡

```sh
os-physics examples/view_factors.json --fields view_factors/0,max_half_change,max_correction
```

Use this case without kind or metadata as **geometry** in a thermal enclosure
in place of both area_m2 and view_factors. Keep nodes, emissivity and source.
The result includes the same audit under enclosures/0/geometry. Supply one
Cartesian frame, metre vertices, zero-based triangles wound toward the void
and a consecutive patch ID per triangle indexing nodes. Each patch shares
one temperature and radiosity. Split patches to study spatial error.

For each triangle, 2^power scrambled Sobol samples (default 1024, seed 0)
choose uniform origins and cosine-weighted directions. Only the closest
intersection counts, including hits on other triangles of the same patch.
We average by area, symmetrize intercepted areas and scale on both sides
until row areas agree. max_half_change compares raw fractions to the first
half of the rays. max_correction compares raw to balanced fractions, both
maximum absolute entry changes. Neither bounds error. Vary seed and power,
especially for small apertures. A missed pair in both directions stays zero.
Use small watertight meshes without intersections. Edge checks and escaped
or back-facing rays cannot certify topology. Cost grows quadratically in
triangle count at fixed power. Opaque diffuse walls only.

在热网络 enclosures 中可用示例去掉 kind、metadata 后的 geometry 替换面积与角系数，
保留 nodes、emissivity、source。米制同一坐标系，三角形右手法向指向空腔，
patch 从零连续编号，对应 nodes 顺序，分片内等温且辐射度均匀。
每三角形 2^power 条余弦分布射线只取首个交点。按面积加权后对称化并双侧缩放，
保留原始矩阵、半样本差和互易修正量。示例底面对顶面约 0.19946，
最大修正约 0.00139。合成内外立方体边长比 1/2 时，外壁到内壁应为 1/4。
仅限小型封闭无交叉漫灰腔体，需改变分片、采样量和种子复核。两向都漏采的路径
无法恢复，差值不代表误差上界，边和射线检查不能保证几何有效。

### Convex cavities / 凸腔

Set `"method":"contour"` in examples/view_factors.json, a network geometry
or an assembly cavity. This integrates log distance along pairs of oriented
triangle edges for a **single closed convex polyhedron**. Use inward normals.
It rejects reentrant geometry and internal shields. Use default rays there.
Power and seed have no effect on contour integration. Inspect
`max_closure_error` before reciprocal scaling and `max_correction` after it.
Neither bounds local flux error. Cost grows quadratically with face count.
The opposite unit square factor is 0.1998248956984.

在角系数模型、热网络 geometry 或实体 cavities 单项内指定
`"method":"contour"` 可对单个封闭凸多面体的向内三角面作双轮廓积分。
凹腔或内有遮挡物时请保留默认射线法。此法忽略 power 与 seed，
代价随面数平方增长。检查修正前最大行和偏差 max_closure_error 与
最大修正量 max_correction，两者均不能界定局部热流误差。

## Path energies / 逐路径热量

Set `path_energy: true` on a transient network to include
`intervals[i].paths`. For each directed pair in nodes, take signed
joules from link_J (links then bars) followed by enclosure_J (effective
radiative pairs). Positive values move from the first node to the second.
Exponential schemes integrate mean flux. Backward Euler uses the
end-of-step flux for the whole interval. The other vectors are per
node. input_J includes every thermal source. exported_J sums net
outward transfer to other nodes. Subtract it, environment_J, sink_J
and stored_J from input_J to recover imbalance_J. Keep this optional
for large grids as every interval retains the full path list.

瞬态热网可设 path_energy 为 true。每个区间 paths.nodes 按有向节点对排列，
能量顺次取 link_J（连接、导热杆）和 enclosure_J（闭腔等效辐射对），单位 J，
正值从首节点传到次节点。指数积分用区间平均通量，后向欧拉按步末通量。
其余数组按节点排列。输入热量减去向其他节点净输出、环境散热、恒温移热和
储热即为残差。每步保留全部路径，大网格需考虑存储开销。

## Air and radiation histories / 对流和辐射环境历程

```sh
os-physics examples/bath_history.json --fields history_K,intervals/0/environment_J,intervals/1/environment_J
```

For a transient nodal network, the last field of each convection or
radiation row can be a positive temperature in K or an array of one
positive value per interval. Each value is held constant to the next
time stamp. The first applies immediately after initialization.
Use constant emissivity and area. Fixed nodes retain
their given temperatures. Exponential schemes support varying air
temperature with constant conductances. Radiation requires backward
Euler. In sliding use the same format in network. The time refinement
analysis repeats each bath over its subintervals.

In the synthetic case two air streams with conductance 1 W/K each
give effective bath temperatures 310 then 290 K. With 2 J/K capacity
the time constant is one second. Starting at 300 K, T(1) equals
310 − 10 exp(−1) = 306.32121 K and T(3) equals
290 + (T(1) − 290) exp(−2) = 292.20883 K.
Heat to the environment is −12.64241 then +28.22474 J.

瞬态节点热网的 convection、radiation 每行末项可给正的开尔文常数或
按时间区间排列的正温度数组。每段恒定，首项从初始时刻生效。发射率、
面积及恒温节点保持不变。空气温度变化可用指数法，辐射采用
后向欧拉。滑移热网格式相同，加密分析对细分区间重复原值。此合成例
两股气流等效环境由 310 切至 290 K，时间常数 1 s，先吸热 12.64241 J，
再放热 28.22474 J。未实测。

### Fan switching / 风量切换

```sh
python -c 'import json; c=json.load(open("examples/bath_history.json")); c["convection"][0][1]=[0,2]; print(json.dumps(c))' | os-physics - --fields history_K,intervals/1/paths/convection_J
```

In a transient convection row, hA may also be a nonnegative W/K
value per interval. Zero turns off this path. The solver rebuilds
its linear operator when total hA changes at any node. Path energy
output adds convection_J and radiation_J with matching node lists
convection_nodes and radiation_nodes. Entries follow boundary rows
with generated grid baths first. Positive values remove heat.
For the example above the first stream is off initially. In the next
interval it removes 43.55934 J while the second adds 18.22033 J,
leaving the node at 287.33049 K. This prescribes film conductance.
Airflow, fan heating and natural convection require separate inputs.

瞬态 convection 的 hA 可按区间给出非负 W/K 值，零表示关闭该支路。
节点总热导变化时重新构建线性算子。启用路径能量后，convection_J 和
radiation_J 按边界行报告移热量，附对应节点，网格自动生成的边界排在前面。
上例首股气流先关闭，后移走 43.55934 J，同时另一股补入 18.22033 J，
末温 287.33049 K。热导为指定值，未预测气流、风机发热或自然对流。

## Series coolant streams / 串联冷却流道

```sh
os-physics examples/coolant.json --fields temperature_K,coolant_W
```

Use distinct fluid nodes in flow order for each coolant_streams row.
Set capacity_rate_W_K to positive mass flow (kg/s) times constant
specific heat (J/kg/K). Provide source and positive inlet_K, constant
or one value per transient interval. Connect solids to these fluid
nodes with links. Each fluid node represents a well-mixed volume with
outlet temperature equal to node temperature. For transient problems
include its actual heat capacity (J/K) once in capacity_J_K. Streams
sharing a node mix there and leave at the same temperature. Each
stream preserves its own prescribed flow. No pressure drop calculation,
phase change, plug flow delay or automatic direction choice.

For each stream, coolant_W lists capacity rate times each successive
temperature rise from inlet through outlet. A negative value warms
the node. Sum the row for the outlet minus inlet enthalpy rate.
These terms are already in environment_W. Intervals similarly contain
coolant_J within environment_J. Directed transport is nonsymmetric.
Use backward_euler or, for linear cases, sparse_exponential. The
symmetric dense exponential is unavailable for streams.

The example has two 4 and 6 W loads. At 2 W/K fluid temperatures rise
from 290 to 292 then 295 K. The 2 and 3 W/K solid links each drop 2 K.
Reversing node order gives 297 and 295 K on the solids, swapping which
is hotter. For two isolated 2 J/K fluid volumes initially at 300 K,
a 290 K inlet gives excesses 10 exp(−t) and 10 (1+t) exp(−t) K for
time t in seconds. See tests/test_coolant.py. Synthetic, no measurements.

coolant_streams 各行按流向列出不重复的流体节点。capacity_rate_W_K 为
正质量流量乘恒定比热，另给来源及正入口温度（常数或逐区间）。用热导
连接实体与流体。各容腔完全混合，出口等于节点温度，瞬态热容按实际容腔
逐节点给出一次。多流路共用节点时完全混合再按原流量分流。无压降、相变、
活塞流延迟或自动流向选择。逐段流体吸热率 coolant_W 已计入 environment_W，
区间热量同理，负值表示向节点供热。定向输运采用后向欧拉或线性问题的
稀疏指数法。例中 4 W 与 6 W 热源使流体由 290 升至 292、295 K，
两实体分别 294、297 K。改变流向后分别 297、295 K，温度排序反转。
合成参数，无实测。

### Flow interruption / 停流与重启

```sh
os-physics examples/coolant_restart.json --fields history_K,intervals/2/coolant_J
```

In transients, capacity_rate_W_K can also be a nonnegative value
per interval. Zero stops advection while the fluid retains heat capacity
and all explicit thermal links. To prescribe a reversal, use two
streams in opposite order with nonoverlapping active intervals.
Use the same physical nodes so stored heat is carried across the switch.
A direction change can preserve the diagonal of the thermal operator
while changing upstream influence. Both sparse schemes update this
coupling. Flow changes are instantaneous. No flushing or mixing beyond
the node model, and no automatic film coefficient adjustment.

In this synthetic example, 2 W heats the first isolated 2 J/K chamber
for two seconds to 302 K. After restart with the heater still on, the
excesses above 300 K at elapsed time s in seconds are
1 + exp(−s) and 1 + (s−1) exp(−s) K. Over the next second the stream
picks up 3.26424 J from chamber one and deposits 2 J into chamber two.
Net removal is 1.26424 J.

瞬态热容流率可逐区间指定为非负值。零表示停流，仍保留容腔热容和已指定
的热连接。如需反向，在同一组节点设置方向相反、启用时段互斥的两条流路，
保持储热连续。切换时即使对角项不变，也会更新上游影响。未模拟冲洗过程
或自动改变换热系数。合成例停流两秒后首腔达 302 K，保持加热并恢复流动，
一秒内流体从首腔吸热 3.26424 J，向次腔放热 2 J。

[Parallel and counterflow plate cooler · 顺流与逆流平板换热器](exchanger.md)

[Calibrated coolant records · 流体量热记录](calorimetry.md)

### Single-phase coolant enthalpy · 单相流体焓差与储热

```sh
os-physics examples/fluid_network.json --fields history_K,intervals
```

Use the same bounded `fluid` table as [calorimetry](calorimetry.md)
and supply `mass_rate_kg_s` in place of `capacity_rate_W_K`. Each
table-driven node belongs to exactly one stream. Independent streams
may use constant heat capacity rates. Steady flow requires a positive
scalar mass rate. For backward Euler, give a nonnegative scalar or
one rate per interval, a positive `inventory_kg` per mixed volume and
zero `capacity_J_K` there. Use separate nodes for walls. Inlet K may
vary per interval. Exponential propagation is unavailable for this law.

Integrating linear specific heat exactly gives H in J/kg. The stream
removes ṁ[H(T)−H(upstream)] W and the volume stores m[H(T)−H(old)] J.
The Jacobian uses cp at each endpoint. Passive contact bounds use the
table minimum cp. Temperature must stay inside the table. Flow is
prescribed at fixed pressure, with perfect local mixing, no phase change
and no hydraulic work. The interval transport uses end temperatures,
so time discretization still matters.

使用与[量热](calorimetry.md)相同的有界比热表，以质量流率替代热容流率。
每个变比热节点只属于一条流路，可与独立的定比热流路共存。稳态要求正流率。
后向欧拉允许逐段给定非负流率和入口温度，每个混合腔指定正的存液质量，
对应常热容填零，壁体另设节点。变比热不支持指数积分。按分段线性比热积分
求焓，流动带走质量流率乘以上下游焓差，储热为存液质量乘以本步焓变。
被动接触热容下界采用表中最小比热。限表内、定压、给定流量、单相完全混合，
忽略泵功。区间输运采用步末温度，仍需检查步长误差。

The synthetic example heats the first 1 g volume at 10.5 W during a
one-second stop. H(310 K)−H(300 K) = 10500 J/kg. At restart with the
heater on, the second 1 g volume gains 5.25 J and 5.25 J leaves the
loop over one backward Euler step of 1 s.
合成例停流一秒，首腔升至 310 K。持续加热，重启后按一秒步长复算，
次腔储热与出口净带走热量各为 5.25 J。

### Adiabatic feed mixing / 绝热合流

```sh
os-physics examples/fluid_mixer.json --fields history_K,intervals/0/mixers,intervals/1/mixers
```

A stream with a fluid table may replace inlet_K and mass_rate_kg_s
with feeds. Give at least two entries, each with source, inlet_K and
nonnegative mass_rate_kg_s. Use scalars or one value per interval.
All feeds use the same fluid at a common pressure. Before the first
volume, sum the rates and invert the mass-weighted specific enthalpy
to get the mixed inlet temperature. The junction has no storage or
loss. During a stop the inlet is null, and steady solves require
positive total flow. Temperatures always stay within the table.

Each mixers entry identifies the stream by zero-based stream_index.
feed_W (last state) and feed_J (interval) allocate net transport
in feed order as each rate times H(final outlet) minus H(feed),
multiplied by duration for energy. The sum equals the stream's total
coolant transfer. These are signed contributions to the same ledger.
For comparison with calorimetry, use a mixed inlet probe and total
mass flow.

In the synthetic example equal feeds at 300 and 320 K mix to
310.45361 K. The 2 g tank stores 11 J in the first second. The
feed contributions are +5.5 and −16.5 J. After a one-second stop,
the cold feed alone removes 5.5 J over the next second. No hydraulic
feedback, recirculation, reactions or measured data.

有比热表的流路可用 feeds 替代单入口温度和质量流率。至少两路，各给来源、
入口温度和非负质量流率，允许逐区间指定。相同流体、等压、绝热、合流点
无储热，按质量流率加权比焓再反求混合温度。全停时入口温度返回 null，
稳态总流率须为正，温度始终须在表内。mixers 按零基流路编号给出各支路
质量流率乘最终出口与各入口的焓差，末态为 W，逐段乘时长为 J。合计等于
流路净输运，勿重复计入。量热对照使用合流后温度与总流量。

合成例等流量 300 和 320 K 混合为 310.45361 K。2 g 存液首秒储热 11 J，
支路贡献 +5.5、−16.5 J。停泵一秒，单开冷路下一秒带走 5.5 J。
不计水力反馈、回流或化学反应，无实测。

## Does a thermometer cool the sample? / 探头会冷却试块吗？

```sh
python benchmarks/probe_loading.py
python benchmarks/probe_loading.py --emit .4 | os-physics - --fields history_K/1,intervals/0/paths/link_J
```

An insulated 2 J/K coupon at 300 K receives 2.6 W for 10 s then rests
for 4 s. Compare probes with heat capacity C = 0.01 or 0.4 J/K and
conductance G = C/(2 s). Both have the same bath time constant. Without
loading, the coupon reaches 313 K and a passive indicator reads 310.418 K
at switch-off. With loading, compare the coupon change relative to bare
and the indication relative to that changed coupon.

| C (J/K) | Coupon / 试块 (K) | Disturbance / 扰动 (K) | Lag / 滞后 (K) | Reading / 示值 (K) | Probe uptake / 探头吸热 (J) |
|---|---|---|---|---|---|
| 0.01 | 312.948 | −0.052 | −2.570 | 310.378 | 0.104 |
| 0.4 | 311.194 | −1.806 | −2.161 | 309.032 | 3.613 |

Only the smaller probe signals a 310 K threshold by switch-off.
Check against the stored 26 J and the independent scalar equation
for coupon minus probe temperature D, dD/dt = P/2 − G(1/2 + 1/C)D
in SI. Both nodes are assumed isothermal, with no wire losses.
Finite sensor area and thermal spreading need a separate spatial model.

合成绝热试块热容 2 J/K，从 300 K 加热 10 秒，功率 2.6 W，再停热 4 秒。
令探头热导等于热容除以 2 秒，两者恒温浴时间常数相同。关断时无负载试块
313 K，被动示值 310.418 K。上表分别列安装引起的试块温变和示值相对安装后
试块的滞后。只有小探头能在关断前达到示例 310 K 门槛。用总储能 26 J
和上述试块减探头温差的独立标量方程复核。假定两节点各自等温，无引线散热，
有限面积和热扩散需另作空间检验。

### Fixed volume thermometers / 固定体积测温

```sh
os-physics examples/cube_probe.json --fields grid_probes/sensor
```

In a thermal grid solve add `grid_probes` keyed by probe name. Each
`frame` must equal the grid frame. Specify `low_m` and `high_m` as
three coordinates in metres, fully covered. Endpoints within 1e−12
cell widths of a grid plane snap to it. Each resolved width must exceed
1e−10 cells. The reported `cells` use the x-fastest indexing of the
grid. Their weights are fractions of the requested box volume.
`temperature_K` averages piecewise constant cell values and `history_K`
includes the initial sample when transient. By default no sensor lag is implied.

For steady uniform conductivity with just one fixed-temperature face,
insulated elsewhere, optional `modes_xyz` gives an independent series
check. Specify three positive integer mode counts in x,y,z order. Use
only `grid.generation_W_m3` for sources. Omit network additions and
contact resistances. The fixed face can be any of the six. The series
treats each source cell as uniform, reports rise relative to that face,
and uses the [box-average tail estimate](photonics.md#fixed-detector-and-a-lower-bound-on-the-peak--固定探头与峰值下界).
Memory includes the product of the three mode counts. The radius excludes
roundoff, model and source errors. It does not bound the finite-volume
solution. In this synthetic case the cell average rises 4.658 mK and
the independent box average rises 4.129362 ± 0.000063 mK.

在 thermal 网格输入顶层按名称添加 grid_probes。每个探头使用与网格
相同的 frame，以米给出完全覆盖的 low_m、high_m 三维坐标。距格面
不超过 1e−12 格的端点对齐格面，各轴宽度须大于 1e−10 格。cells 按
x 最快排列，权重为各格占探头的体积分数。temperature_K 是分格常值
的体平均，瞬态 history_K 包含初始值，默认不含探头滞后。

稳态、均匀导热率、仅一面定温且其余绝热时，可指定 modes_xyz 三轴
正整数模态数，独立核对体均温。仅用 grid.generation_W_m3 给出分格
常值体热源，不附加网络或接触热阻。六面均可作为定温面。温升相对
定温面，截断半径仅限级数，不含浮点、热源与建模误差，也不限制有限
体积解。内存开销含三轴模态数乘积。合成例有限体积温升 4.658 mK，
独立级数温升 4.129362 ± 0.000063 mK。

### Pulse check on a physical box / 固定体积脉冲核对

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.cube_pulse | os-physics - --fields grid_probes/sensor
python -m benchmarks.cube_pulse --scale 2 --steps 8 | os-physics - --fields grid_probes/sensor
python -m benchmarks.cube_pulse --scale 2 --exact-grid | os-physics - --fields grid_probes/sensor
```

For transient `modes_xyz`, keep the same boundary and material restrictions,
set a uniform `grid.capacity_J_m3K` and start every cell at the fixed face
temperature. Optionally add `extra_power_W` per cell per interval. The
reference distributes each wattage uniformly over its cell in addition
to grid generation. `history_rise_K` and `history_radius_K` include time
zero. For each interval propagate each mode exactly for constant power.
With wave number squared λ the previous contribution decays by
exp(−kλΔt/c) and the steady contribution has weight one minus that.
For omitted modes bound both the previous decay and the new response
(1−exp(−kλΔt/c))/(kλ) at the first omitted lower bound on λ. For the
old tail only, floor the decay factor at exp(−500) to reduce underflow.
The radii exclude roundoff and are independent of the grid integrator.

At the end of the synthetic 1 ns pulse, the 10 nm grid with eight
backward Euler steps gives 3.463 mK. Exponential integration on that
same grid gives 3.581 mK. The independent series gives 3.476 ± 0.003 mK.
The closer backward Euler result contains opposing space and time errors.
The assumed capacity of 1 MJ/(m³ K) and continuum transport are synthetic.

瞬态级数沿用定温面与材料限制。网格体热容须均匀，初温处处等于该面温度。
可用 extra_power_W 给出每段每格附加瓦数，级数按在该格内均匀分布处理。
history_rise_K 和 history_radius_K 含零时刻。逐段按恒功率精确推进各
保留模态。前段余项衰减和新源响应随波数平方单调减小，均以遗漏项波数
平方下界估计；旧余项衰减因子下限取 exp(−500) 以减少下溢，不计浮点误差。
示例体热容 1 MJ/(m³ K)，合成 1 ns 脉冲结束时，10 nm 热网格八步后向
欧拉得 3.463 mK，同网格指数推进得 3.581 mK，独立级数为
3.476 ± 0.003 mK。后向欧拉较接近的结果包含时空误差相消。

### Filter startup on the same pulse / 同一脉冲的滤波初态

```sh
python -m benchmarks.cube_pulse --lag-s 5e-10 --scale 2 --exact-grid | os-physics - --fields grid_probes/sensor
python -m benchmarks.cube_pulse --lag-s 5e-10 --scale 2 --exact-grid --steps 4 | os-physics - --fields grid_probes/sensor
```

A positive `lag_s` on a transient grid probe requests a first-order
thermometer, initialized at the probe's first temperature. It adds no heat
load. `indicated_K` integrates the piecewise linear interpolant between
stored box averages. Even the exponential grid propagator gives only
the saved endpoints to this interpolation.

With modes enabled, `series.indicated_rise_K` integrates the filter
against each continuous retained mode. Put x=thermal decay rate times
step duration, y=duration/lag. The incoming mode weight is
y exp(−min(x,y)) (1−exp(−|x−y|))/|x−y|, using the continuous limit
at equal rates. The old indication weight is exp(−y), the new steady
target takes the remainder. Convolve the omitted response bounds with
the same positive kernel to obtain `indicated_radius_K`. Only series
truncation is covered. At 1 ns the 10 nm grid interpolant gives
2.033 mK for one interval and 2.462 mK for four. The synthetic series
indication stays at 2.414671 ± 0.000054 mK.

瞬态测区指定正的 lag_s 可计算无热负载一阶探头，初值为测区初温。
indicated_K 按保存时刻间线性插值积分，即使网格用指数推进也不额外
获取内部时刻。级数 indicated_rise_K 则直接按各保留模态的连续响应
卷积，衰减率相等取连续极限。相同正核卷积遗漏响应上界得到
indicated_radius_K，仅限级数截断。在 1 ns，10 nm 热网格每段一步与
四步的示值分别约 2.033、2.462 mK，合成级数示值保持在
2.414671 ± 0.000054 mK。

[Strip depth benchmark / 条带深度核对](panel_layer_strip.md)

### Constant cosine directions / 严格均匀方向

The series reports requested and effective counts in `modes_xyz` and
`effective_modes_xyz`. On an insulated pair of faces the basis along that
axis is cos(jπx/L). Each j>0 integrates to zero over the full length.
Hence a full-width box after endpoint snapping (`reduced_axes` value
`probe`) or an exactly invariant generation field and invariant extra
power in **every** interval (`source`) kills that factor of the input-output
product. This holds for each interval response and its linear lag convolution.
A partial probe is sufficient with invariant sources. The fixed-temperature
axis always retains its half-integer sine family.

With volume-normalized L² norms, project source and averaging kernel
onto constants on removed axes. Orthogonal projection cannot increase
the source RMS. The projected kernel has norm 1/√f where f multiplies
only the retained fractions. Each surviving omitted product has at least
one retained index ≥ its requested count. Its eigenvalue is at least the
minimum squared first omitted wavenumber on retained axes
(`omitted_lower_per_m2`). Cauchy–Schwarz therefore bounds the steady
tail by source RMS divided by k, this minimum and √f. Apply the same
decay and lag bounds above with this cutoff. See the
[strip comparison](panel_layer_strip.md). No approximate symmetry is assumed.

绝热轴上非零余弦模态全长积分为零。端点吸附后探头覆盖整轴，或基础热源和
每段附加功率各自沿轴严格不变时，源和测区的模态投影乘积为零，卷积后仍为零。
`reduced_axes` 记录依据，`effective_modes_xyz` 给出实际项数，定温轴始终保留。
按体积归一化，沿删去轴投影到常数不增加源均方根，测区核范数为保留方向
覆盖比例乘积的负二分之一次方。遗漏项至少有一个保留轴越界，故可用保留轴
首个遗漏波数平方的最小值作特征值下界，代入上述柯西不等式及瞬态界。
近似均匀不能据此降维。此界只计级数截断。

### Tail from cell jumps / 分格跳变截断界

Use unit coordinates on each retained axis. For an orthonormal sine
(δ=½) or nonconstant cosine (δ=0), integrate a step field on every
cell. Adjacent endpoint terms combine into jumps, with zero primitive
at insulated ends. The absolute coefficient at j≥m is bounded by
√2 V/[π(j+δ)], with V the sum of absolute jumps plus the absolute
value at the fixed end if present. Integrating the convex inverse
square over midpoint cells bounds the high-frequency norm by
√B RMS(V), B=2/[π²(m+δ−½)], taking RMS over the other coordinates.
For the normalized probe kernel the corresponding norm relative to
its full norm is at most √B times the number of interior box edges
plus any edge at the fixed end, all divided by √(axis coverage).

Partition missing products by the first out-of-range axis. On each
piece multiply the source and probe norm bounds (each capped by its
full norm), then sum and cap by the full norm product. This replaces
only the Cauchy numerator, preserving a common lower eigenvalue for
decay and heating. When raising that cutoff, recompute the transient
factor too. Dividing an existing transient radius by the eigenvalue
ratio can underestimate the tail.

保留轴坐标归一至单位区间。逐格积分，绝热端原函数取零，内端项合为跳变。
V 为绝对跳变之和，另计定温端绝对值。第 j 项系数绝对值至多为
√2 V/[π(j+δ)]，正弦 δ=½，余弦 δ=0。对平方倒数作中点积分放大，
从 m 开始的尾范数不超过 √B RMS(V)，其中 B=2/[π²(m+δ−½)]，均方根
取其余坐标。探头相对尾范数界为 √B 乘内部边数（贴定温端再加一）
除以该轴覆盖率平方根。按首个越界轴分组，分别取源与探头尾范数界和
各自总范数的较小值，再乘积求和，并用原总范数乘积封顶。只替换分子，
保留统一特征值下界。提高下界时须重算瞬态因子，直接按特征值比缩小
旧瞬态半径可能低估误差。

### Detector memory and variable windows / 探头记忆与变窗

```sh
python -m benchmarks.cube_pulse --lag-s 5e-10 --initial-indicated-k 300.001 --exact-grid --scale 2 | os-physics - --fields grid_probes/sensor/interval_mean_K,grid_probes/sensor/series/interval_mean_rise_K
```

With lag, set optional `initial_indicated_K` to a nonnegative reading
at the first save. This leaves the thermal field unchanged. Each
successive pair of saves gives one window, possibly of unequal length.
Combine adjacent means and radii with duration weights. The grid
interpolant gives `interval_mean_K` in absolute kelvin. The series
gives `interval_mean_rise_K` relative to the bath, with truncation
radius `interval_mean_radius_K`. The first synthetic 1 ns means above
rise by 1.20642 and 1.55390 mK respectively.

For F(u)=(1−exp(−u))/u, mean weights on old indication and incoming
thermal mode are F(y) and y[F(x)−F(y)]/(y−x), using the derivative
limit. The new target takes the remainder. At small rates integrate
xy exp(−xs−yt) on 0≤s,t, s+t≤u≤1 by Taylor expansion through degree
nine in the exponential. Positivity of averaging preserves the tail
comparison. An initial offset contributes its value times F(y) on
the first interval and decays by exp(−y) before the next one.

滞后测区可用 initial_indicated_K 指定首个保存时刻的非负示值，热场不变。
相邻保存点构成一窗，窗长可变，合并时按时长加权均值与半径。网格插值
interval_mean_K 是绝对温度，级数 interval_mean_rise_K 相对热浴，
interval_mean_radius_K 仅计截断。合成首窗 1 ns 分别升高 1.20642、
1.55390 mK。旧示值和原热模态的平均权重如上式，相等速率取导数极限，
余量分给新稳态目标。小速率用指数的九次展开积分。正权平均保持余项界。
初始偏移首窗贡献乘 F(y)，进入下一窗前衰减至原来的 exp(−y)。

### Windows between saves / 保存点之间的变窗

```sh
python -m benchmarks.cube_pulse --exact-grid --lag-s 5e-10 --initial-indicated-k 300.001 --scale 2 --window-s 7.5e-10 1.25e-9 | os-physics - --fields grid_probes/sensor/windows,grid_probes/sensor/series/windows
```

With `lag_s`, add `windows_s` as a nonempty list of [start,end] pairs
inside the history, in seconds. Overlaps are allowed. The grid uses
the same linear surface-trace filter as assembly thermometers on box
averages. In the series, intersect each window with each constant-power
interval. Propagate thermal and filter states to the intersection's left
edge, then apply the mean weights for its width. Average contributions
and truncation bounds by duration. This avoids subtracting long
integrals for a narrow gate. The synthetic 0.75–1.25 ns window spans
switch-off. The grid reports 300.002123 K and the series rise is
2.462090 ± 0.000047 mK. No additional grid saves enter the filter.

指定 lag_s 后可用 windows_s 给出非空的秒数起止对列表，须位于历程内、
窗长为正，可重叠。网格用与装配温度计相同的线性插值滤波。级数对每段
恒功率和窗口的交集先推进至左端，再按交集宽度计算均值权重，最后依时长
合成读数和截断界。窄窗无需相减两次长积分。合成 0.75–1.25 ns 窗跨过
关断，网格报 300.002123 K，级数温升 2.462090 ± 0.000047 mK。
未增加网格保存点。

For extreme positive probe lags, if duration divided by lag overflows,
use the zero-lag limit on that positive interval, retaining the
specified initial reading at the first knot. If an entire modal probe
radius update rounds to zero, fall back to the largest of the incoming
probe, thermal and target radii, using convexity. This may be very loose.
It does not account for general floating-point or subnormal errors.

正滞后极小时，若时长除以滞后溢出，该正时段使用零滞后极限，首点仍保留
指定初值。模态示值半径更新若整体舍入为零，利用凸组合退回到旧示值、
热状态和目标三项半径的最大值，可能很宽。未覆盖一般浮点及次正规数误差。

### Continuous time on the cell grid / 分格网格的连续时间解

```sh
python -m benchmarks.cube_pulse --exact-grid --grid-modal --lag-s 5e-10 --initial-indicated-k 300.001 --scale 2 --window-s 7.5e-10 1.25e-9 | os-physics - --fields grid_probes/sensor/grid_modal/windows
```

Request `grid_modal: true` on a grid probe independently of modes_xyz.
The same restrictions on faces, initial temperature and homogeneous
properties apply. Use a full orthonormal DST-IV along the fixed axis
(from that face), DCT-II on insulated pairs. The cell operator
eigenvalues are 4 sin²(θ/2)/d² for cell spacing d and θ equal to
π(j+½)/n or πj/n respectively. Transform source and cell weights and
propagate their products using the same continuous filter. The zero
radius counts only omitted modes on this finite grid. For the example
the gate rise is 2.53112 mK versus 2.12296 from saved grid interpolation
and 2.46209 from the continuum series. No sensor calibration is implied.

测区设 grid_modal 为 true 可独立请求全部分格模态，沿用级数的面边界、
初温及材料限制。自定温面起用正交 DST-IV，绝热方向用 DCT-II，特征值
见上式。变换热源和格点权重后作连续滤波。半径为零仅表示该网格没有
遗漏模态。上例温升 2.53112 mK，网格插值 2.12296、连续体级数
2.46209 mK，不能据此声称空间收敛或仪器已标定。

### Separate saved temperatures and interpolation / 分离保存温度与插值

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.cube_pulse --sampling-audit --lag-s 5e-10 --initial-indicated-k 300.001 --scale 2 --window-s 7.5e-10 1.25e-9 | os-physics - --fields grid_probes/sensor/grid_modal/sampling_audit
```

Set sampling_audit and grid_modal to true on a probe with lag_s and
windows_s. The generator above sets both flags. In K, save_deviations_K
is the solver trace minus the full grid modal trace at the same saves.
Filter its linear interpolant with zero initial indication to get
save_error_K per window. Filtering the absolute knot deviations gives
save_absolute_bound_K by positivity. This bounds only the contribution
of these save differences in exact arithmetic.

在有 lag_s 和 windows_s 的探头上同时开启 sampling_audit 和 grid_modal，
上述生成器会同时设置两项。save_deviations_K 是同一保存时刻求解值减
分格全模态值。以零初始示值滤波其线性插值，得到逐窗 save_error_K。
根据正性，对保存点差值的绝对值作相同处理可得 save_absolute_bound_K，
只在精确算术下限制该项。

The filtered linear interpolant through modal saves minus the
continuous grid indication gives interpolation_error_K. Their common
initial indication cancels before differencing. Add this term to
save_error_K for total_error_K. Separately subtract the bath and modal
rise from the reported window mean in kelvin, then subtract the total
to obtain closure_K. Arithmetic and spatial errors are outside this
decomposition. The synthetic pulse gives −0.42062 mK from the implicit
saves and −0.40817 mK from interpolation. Add --exact-grid and the
former falls below 1e−11 K in magnitude, the latter persists.

对模态保存值作线性插值滤波，减去连续时间分格示值，得到
interpolation_error_K。先消去共同的初始示值影响。加上 save_error_K
得 total_error_K。另用输出窗口绝对温度均值减浴温、模态温升及上述
总差，给出 closure_K。未包络算术与空间误差。合成脉冲的隐式保存项
为 −0.42062 mK，插值项为 −0.40817 mK。加入 --exact-grid 后前者
绝对值降至 1e−11 K 以下，后者保留。

### Bound interpolation without a second time grid / 单档网格的插值界

The same sampling audit reports interpolation_bounds_K. Each modal
temperature is a constant plus an amplitude times exp(−zu), with z
the decay rate times the save interval and u in [0,1]. The exponential
lies below its chord. Their maximum gap equals 1−q+q log(q) with
q=(1−exp(−z))/z, from setting the slope equal to the chord slope.
At small r=1−q sum rⁿ/(n(n−1)) from n=2 to 5 and bound the remaining
series by r⁶/(30(1−r)). Multiply the peak by the signed amplitude
and sum negative and positive terms separately. Filter both constant
bounds through every step with zero initial error, including steps
before each window opens. The positive kernel preserves order.

同一采样诊断另给 interpolation_bounds_K。以 u 表示段内归一化时间，
z 为衰减率乘保存间隔。模态温度等于常数加有符号幅值乘 exp(−zu)。
指数低于弦线，令导数等于弦斜率得最大差 1−q+q log(q)，其中
q=(1−exp(−z))/z。当 r=1−q 很小时，对 rⁿ/(n(n−1)) 从 n=2 求和
到 5，剩余项由 r⁶/(30(1−r)) 控制。最大差乘有符号幅值后分别累加
正负项。两条分段常数界均从零误差起滤波，保留开窗前各步的记忆，
由核的非负性保持次序。

The pulse above gives [−0.780,+0.167] mK rounded outward for the
−0.408 mK interpolation term. Its sign is unresolved from the bound
alone. Mode peaks need not coincide. This estimate assumes exact
arithmetic on the grid and does not enclose save deviations.

上例插值项 −0.408 mK 的界向外取整为 [−0.780,+0.167] mK。
仅用界无法判定符号，各模态峰值未必同时出现。只按分格精确算术估计，
不含保存温度偏差。

### Local heat pulses / 局部热脉冲

Run `os-physics examples/thermal_pulses.json`. Two 2 J pulses on opposite
nodes leave rises of 0.846783 and 1.153217 K after one second. Detaching
the nodes freezes the imbalance. Reversing pulse order swaps the rises.

Use a symmetric positive definite heat capacity matrix C (J/K), including
consistent mass, and symmetric positive semidefinite conductance K (W/K)
per segment. State is rise above one constant datum. Between pulses
C dT/dt = −K T. A signed nodal energy vector q changes T by C⁻¹q.
Each segment gives duration_s, offsets_s relative to its start and one
impulses_J row per offset. Include a boundary event only once. A pulse at
the end contributes to the end state but has zero integral in that segment.
The Python function `os_physics.thermal_pulses.advance` returns that state,
the time integral and C ΔT + K ∫T dt − Σq. Dense modal superposition assumes
well-conditioned matrices, tests passivity up to eigensolver roundoff and
does not resolve within-pulse peaks or nonlinear heat transfer.

上述合成例在相反节点各输入 2 J，1 秒后温升为 0.846783、1.153217 K，
断开后保持不变。对调脉冲次序则温升互换。热容矩阵对称正定（J/K，
可用一致质量），每段热导矩阵对称半正定（W/K），相对固定基准计温升。
每段给定秒数、相对段首时刻及对应的逐节点有符号能量（J）。边界脉冲
只输入一次，段末脉冲计入末态但不计入本段积分。输出末温升、段积分
及逐节点热账残差。稠密模态叠加要求矩阵条件良好，被动性检查留有
特征值舍入余量，不能分辨脉冲内峰值或非线性传热。

### Finite deposition intervals / 有限沉积时段

```sh
python -c 'import json,sys; d=json.load(sys.stdin); d["segments"][0]["support_s"]=[[0,1],[.5,.875]]; print(json.dumps(d))' < examples/thermal_pulses.json |
  os-physics - --fields history/1/end_range_K,history/1/integral_range_K_s
```

Add support_s to a segment with one [earliest, latest] pair per pulse
in segment seconds. offsets_s now gives each pulse's exact mean time.
Each signed spatial vector is distributed with one nonnegative unit
mass profile, independently across pulses. The old fields retain the
instantaneous-at-mean calculation, including its balance error.
Inspect end_range_K and integral_range_K_s for outer bounds under
arbitrary shapes. Propagate them across later switches.

At fixed decay rate λ, exp(−λ(duration−t)) is convex in deposition time.
Its mean lies between evaluation at the given mean and the mixture
of endpoints at that same mean. For the integrated response the
difference from the nominal kernel is the negative of that difference
divided by λ, with zero difference for the constant mode. Use a
second-order exponential remainder for small arguments. Enclosing
modal corrections independently loses correlation. These bounds omit
floating errors and do not bound instantaneous peaks within a segment.

每段可按脉冲顺序给出起止秒数，此时 offsets_s 为确切平均沉积时刻。
每个有符号空间向量用一个非负、单位质量的时间分布，各脉冲独立。
原字段仍为均值时刻瞬时沉积的计算及其热账。另报段末温升和段内
积分外包，跨后续热导切换传播。模态指数核对时刻为凸函数，期望
夹在均值处取值与同均值端点混合之间。积分核偏差等于末态核偏差
除以负衰减率，常数模态偏差为零。小参数用二阶余项。逐模态包络会
丢失相关性，未包舍入或段内瞬时峰值。

### Peak power with a fixed energy centroid / 已知能量重心与功率上限

For each pulse with support [a,b] give max_rate_per_s, a positive
normalized density ceiling R (peak watts divided by deposited joules
for a nonnegative scalar source). The mean μ must lie in
[a+w/2,b−w/2] with w=1/R. A single ceiling per pulse acts on its entire
spatial vector. Enter all ceilings as a list in the segment.

A convex kernel has its smallest expectation under the uniform interval
of width w centred on μ. For the largest, fill the two ends at R with
lengths (1−r)w and rw, where r=(μ−a−w/2)/(b−a−w). If the interval is
completely filled the profile is unique. Subtract the line through the
two internal switching points. Its integral is fixed by mass and mean,
and the remainder is nonpositive inside, nonnegative outside. Thus
saturating the indicated regions is extremal. Use the signed modal
combination as before. The instantaneous control can now lie outside
the feasible range. Physical evidence for a rate limit must be supplied
separately.

对每个给定支持区间的脉冲，按顺序给出归一化密度上限 R（每秒），
对非负标量源即峰值瓦数除以沉积焦耳数。整个空间向量共用一个时序。
均值必须离两端至少半个满功率宽度 w=1/R。凸核期望最小时饱和区
集中于均值两侧，最大时按上式分布在两端。扣除连接两个切换点的
直线，积分只差由质量和均值固定的量，余项内负外正，故相应饱和
分配达到极值。满窗时解唯一。瞬时控制例此时可以落在可行范围外。
功率上限需独立物理依据。

### Signed readouts across switches / 跨切换的有符号读数

`os-physics examples/thermal_readout.json --fields readouts`

Each named readout sums endpoint rises times dimensionless `end`
weights and integrated rises times `integral_per_s` weights (s⁻¹).
Supply one or both matrices, with segments as rows and nodes as columns.
The output in K compares impulses at their means (`instantaneous_K`),
separately bounded measurements (`separate_range_K`) and a common
history (`range_K`). For a mode with decay rate λ>0, conservation of
pulse mass makes the integral correction −1/λ times the endpoint
correction. Both vanish for λ=0 because the mean is fixed too. Propagate
later weights backwards through each segment before bounding that
segment's joint correction. Different modes can still overestimate the
range. This does not enclose floating point error.

本合成例中，热容为 2 J/K，热导从 2 切换至 4 W/K。每个命名通道
按段（行）和节点（列）给出段末温升权重（无量纲）或温升积分
权重（每秒），可同时给出。两者相加得到 K。固定脉冲总量时，
衰减率 λ>0 的积分修正等于段末修正的 −1/λ 倍。零模态因均值
也固定而两项修正均为零。将后段权重反传后再取界，保留同一脉冲
在各段的相关性。末温升加散热量除以热容恒为 1 K，分开取界却给出
约 0.9615 至 1.0385 K。两段末温差约 0.52993 至 0.56322 K。
跨模态仍可能保守，未包络浮点误差。

For max_rate_per_s = r the mean must be at least 1/(2r) from
each support edge. Check this on the stored binary inputs as rationals
before converting the extremal widths and mixing fraction to floats.
For example, binary64 1/6 lies below the allowed mean for a [0,1] s
support with r = 3/s. This check does not certify modal rounding.

密度上限 r 要求重心距支撑窗两端均至少 1/(2r)。用储存二进制输入的
有理值先判可行性，再把极端窗宽与分配比例转回浮点。例如 [0,1] 秒、
每秒 3 的上限下，双精度 1/6 略小于允许的最早重心。未认证模态舍入。

### Repeated pulse shapes / 重复热脉冲波形

```sh
os-physics examples/thermal_waveform.json --fields readouts
```

Set waveform_panels on a signed thermal_pulses readout to keep all modes
of a pulse on one unknown power profile. By default pulses vary independently.
To assert identical normalized histories relative to each pulse centroid,
supply waveform_ids as one list per segment, one string per pulse. Shared
IDs require matching relative time supports (exact stored differences)
and density ceilings. Supply explicit supports for all labelled pulses.
This assumption needs an independent basis. A shared trigger alone is
insufficient. The original range_K ignores this added constraint and is
retained alongside waveform_range_K.

The synthetic second pulse repeats the first after 1 s. Subtract
(1+exp(−1)) times the first endpoint reading from the second. Repeated
waveforms give zero analytically. Independent waveforms allow about
±0.07741 K. Treat last-bit residuals as numerical observations.

The adjoint combines the endpoint and integrated responses of each mode
at the same deposition time. Sum across occurrences before taking the
upper and lower hulls at zero relative mean. Bound linear interpolation
error on each panel of width h by h² times a second derivative bound
divided by eight. Equal decay rates can cancel in that bound. For a
density ceiling r, any affine function b+mt bounds the expectation of
a kernel from above by b plus r times the integrated positive part of
the kernel minus that line. A linear program proposes the line. Integrate
the positive residual on each interpolated panel, including interior
zero crossings, then add interpolation error. Reverse the sign for the
lower bound. Modal, floating-point and input errors are excluded.

在有符号读数设 waveform_panels，同一脉冲的所有模态共用一个未知功率
波形。各脉冲默认独立。waveform_ids 每段一列，每脉冲一个字符串。
同名表示相对各自重心的归一波形相同，要求显式支撑窗、相对端点差值
精确一致且密度上限相同。仅共用触发器不能证明同波形。range_K 保留
原估计，另看 waveform_range_K。合成例第二次脉冲重复第一次，第二末值
减第一末值的 1+exp(−1) 倍解析为零，独立波形则约 ±0.07741 K。

逐模态反传末值及积分，在同一相对时刻合并贡献，再在零均值处取上下包络。
线性插值误差不超过段长平方乘二阶导上界的八分之一，等衰减率可先抵消。
有密度上限 r 时，以任意直线截距加 r 乘超出直线的正部积分限制上界。
线性规划给出候选直线，按段含内部交点积分，再加插值误差。反号得下界。
不含模态、浮点或输入误差。

### A large linear background / 大线性背景

The signed waveform calculation removes the centroid tangent before
summing the modes. Its integral vanishes by the known first moment.
A zero-rate integrated response therefore contributes no shape error,
regardless of its weight. For decay rate r, relative time x and the
endpoint p with the largest exponential, use

```text
exp(−r p) (exp(r x) − 1 − r x) / r²
```

times the signed second derivative at p. Near zero use the second
exponential remainder function. Evaluate large arguments with shifted
exponents. Sum the signed coefficients of identical rates first.
A convex remainder has expectation between zero and the mean-preserving
endpoint mixture. Reverse this for a negative coefficient. Intersect
the sum of these limits with the joint hull. Without a density ceiling
and with one curvature sign the endpoint mixture and centroid are sharp.
At symmetric ends the mixture factors into half the squared exponential
difference divided by r². This stabilizes waveform shifts only. The
centroid reading and modal transform still have floating-point error.

Run `PYTHONPATH=.:tests python -m unittest test_thermal_waveform`.
For a unit exponential on [−0.5,0.5] with age 0.5 and r=1 the maximum
shift is 0.07740906. Adding a zero-rate integral weighted by 10³⁰ leaves
it unchanged. This numerical stress test uses synthetic kernel weights.

已知相对时间均值为零，先减去重心切线再叠加各模态。零衰减率的积分
响应无论权重多大均不引入形状误差。相同衰减率先合并有符号二阶导，
乘以上式。接近零用指数二阶余项，大参数按峰端平移指数。每个凸余项
的期望介于零与保均值的两端混合之间，负系数反向。将各项范围之和
与联合包络取交。曲率同号且无密度上限时两端混合与重心分别达到极值。
对称端点混合用指数差平方除以两倍衰减率平方。这里只改善波形差，
标称读数与模态变换仍有舍入误差。上述合成单位指数例加入权重为
10³⁰ 的零衰减率积分后，最大偏差仍为 0.07740906。

### Independent node reference / 独立节点参照

Set `diagonal_reference: true` on a thermal_pulses case to add
history/i/diagonal_reference with end_range_K and integral_range_K_s.
The ordinary floating fields and readouts remain unchanged. Use a
diagonal positive capacity and exactly diagonal nonnegative conductances.
Impulses can have either sign. Give either fixed impulse times or
supports with finite density ceilings. Use this for small checks, since
rational propagation can be expensive for long histories.

```sh
# events.json comes from benchmarks.beam_events with --bounded
python -c 'import json,sys;print(json.dumps(dict(json.load(sys.stdin),diagonal_reference=True)))' < ../events.json |
  os-physics - --fields history/0/diagonal_reference
```

Use the [scalar limiting pulses](photonics.md#does-the-interval-include-its-limiting-pulses--区间包含极限脉冲吗)
per nonzero entry, reversing bounds for cooling. Add the homogeneous
response of the previous temperature interval, keeping rational
endpoints until reporting. Each result encloses a single node and one
segment's final or integrated rise for the recorded data. Timing choices
are independent across events. The intervals do not encode correlations
between nodes, outputs or repeated waveforms. Do not infer a joint
schedule or a guarantee for a weighted readout.

在 thermal_pulses 输入顶层加 diagonal_reference=true，可在每段历史下
单独读取向外舍入的末温升与该段温升积分范围。原浮点场和读数保留。
热容必须正对角，各段热导必须非负对角，非对角项严格为零。支持有符号
瞬时脉冲，或给定支撑和有限密度上限的脉冲。制冷时交换上下界，加上
初态自由响应并以有理数向后传递。长历程成本可能较高。各事件独立
选择时序，单节点边界不包含跨节点、输出或重复波形的相关性，不能
由此认证联合时序或加权读数。

### Insulated pulse evolution / 绝热脉冲演化

For a known closed linear thermal network, call
`os_physics.thermal_pulses.advance_insulated(C,K,T,dt,offsets,energies)`
with the same arguments and return units as advance. The dense solver
evolves the nonuniform field in the kernel of 1ᵀC. The uniform part is
the initial energy plus all impulses divided by 1ᵀC1. For its integral,
weight each contribution by its remaining time. The returned nodal
balance residual still uses the supplied C and K. A row-sum check
rejects clear bath paths, but cannot distinguish a small physical leak
from assembly roundoff. Specify insulation only from the physical
boundary conditions. Floating field reconstruction can still lose bits.
No timing uncertainty is propagated by this call.

已知封闭线性热网可调用上式，输入输出单位同 advance。在容量加权零均值
空间演化非均匀场。均温分量取初始储能加各次脉冲能量除以总热容，
积分时分别乘以剩余时间。节点平衡残差仍用原矩阵。行和检查只能排除
明显的对浴通路，微小漏热可能与组装舍入混淆。须由物理边界确认绝热。
浮点重构仍有舍入误差，此调用不传播时序不确定性。

### Which heat readings close exactly? / 哪些热量读数可以独立求解？

```python
from os_physics.pulse_reference import mode_reference
chain = dict(capacity_J_K=[[2,1,0],[1,3,1],[0,1,2]],
             conductance_W_K=[[1,-1,0],[-1,2,-1],[0,-1,1]],
             initial_rise_K=[0,1,1], duration_s=1, offsets_s=[.5,.5],
             impulses_J=[[1,0,0],[0,0,1]], support_s=[[0,1],[0,1]],
             max_rate_per_s=[2,2])
print(mode_reference(**chain, weights=[1,1,1])["end_J"]["outward"])
print(mode_reference(**chain, weights=[1,0,-1], shared=True)["end_J"]["outward"])
```

For dimensionless column a=weights, check aᵀK=λ aᵀC exactly with λ≥0.
The energy reading H=aᵀCT then satisfies H′+λH=aᵀP even with a
nondiagonal capacity. In the example storage ends at 10 J, its integral
is 9 J s. For the antisymmetric mode λ=0.5/s and the two identical
waveforms cancel, giving −2 exp(−0.5) J. Independent densities need
not cancel. Use shared=True only for a single shape translated to every
centroid, with identical relative time supports and normalized ceilings.
The [two-node proof](photonics.md#do-the-rays-share-a-waveform--两束光共用波形吗)
applies to the resulting single rate. Read minimum and maximum for
rational brackets and outward for directed binary64 limits. A tiny
nonzero algebraic defect rejects the mode. This single-segment check
assumes a valid thermal problem and does not check passivity or certify
the rest of the field.

无量纲权重列 a 满足上式时，热量 H 可按单一衰减率独立求解，允许非对角
热容。示例总储能末值 10 J、积分 9 J s。反对称模态衰减率 0.5/s，两个
相同波形相消，余 −2 exp(−0.5) J。独立波形未必相消。shared=True 要求
相对支持和归一密度上限一致，所有脉冲只平移同一波形。minimum 和
maximum 给出有理极值夹逼，outward 为向外舍入端点。即使微小非零代数
残差也拒绝该模态。仅限单段，假设热网本身有效，不检验无源性或其余场。

### Follow energy through switches / 切换热导后跟踪热量

```sh
os-physics examples/thermal_modes.json --fields mode_references
```

Add named mode_references to thermal_pulses. Each specifies a fixed
weights vector as above and optional shared (default false). The rate
may change between segments but every left equation must still hold.
Within one segment shared couples all bounded pulses. Schedules in
distinct segments are independent. Use both support_s and max_rate_per_s
for finite pulses, neither for impulses. Each channel describes its own
timing assumption. Ordinary history fields stay unchanged.

Both end and integral depend monotonically on the incoming scalar
state. Carry the rational end interval to the next segment before
converting for display. The synthetic chain doubles conductance, then
disconnects all links. Its stored energies end at 10, 10 and 13 J.
The last integral is 11 J s because the final 2 J arrive at the
right endpoint. With common first-segment timing the signed final
energy is 1−2 exp(−1.5) J. Independent timing allows about
0.54925–0.55823 J. These are marginal ranges, excluding assembly error.

在 thermal_pulses 中增加命名 mode_references，各含固定 weights 和可选
shared（默认假）。每段都须满足左侧等式，速率可变。共用波形仅在段内，
各段独立。有限脉冲同时给出支持和密度上限，瞬时脉冲均省略。每通道
独立描述时序假设，常规历史不变。末值和积分对传入状态都单调，按有理
末值区间传递再向外舍入。示例先加倍热导再断开全部连接，储能依次为
10、10、13 J。末段最后 2 J 在右端注入，故该段积分为 11 J s。
共用波形时末段有符号热量为 1−2 exp(−1.5) J，独立时约为
0.54925–0.55823 J。仅给边际范围，不含组装误差。

### One repeated pulse shape across switches / 切换前后共用脉冲形状

```sh
python -Werror -m os_physics examples/shared_history.json --fields mode_references
```

For one exact left mode use shared_history=true alongside weights.
All finite pulses then use one normalized density in time relative to
their own centroid. Relative supports and ceilings must match exactly.
Instantaneous loads remain fixed. The older shared=true ties only
pulses in the same segment. The two flags are mutually exclusive.

On relative support [a,b] keep coefficients of exp(k(x−b)) for each
decay rate k. Propagate previous coefficients through each switch and
sum signed contributions at the same rate. Zero-rate affine terms use
the fixed mean. For a combined kernel f enclose its curvature on 16
equal panels and take global limits L and U. Apply the centered and
edge-loaded density comparisons to both convex functions
f−Lx²/2 and Ux²/2−f. Intersect with the independent-segment enclosure.
This brackets each reading separately even across an inflection.
Sharpness is not guaranteed. The synthetic example narrows final energy
from about [0.05286,0.06420] to [0.05687,0.06018] J. The second
segment integral does not tighten. Only the projected observable is
checked. Matrix and model errors are excluded.

在精确左模态 weights 旁设置 shared_history=true，要求所有有限时宽脉冲
相对各自重心的支持与速率上限完全一致，共用归一化密度。瞬时源固定。
原 shared=true 仅段内共用，两选项互斥。

逐衰减率保存上式指数核系数，切换时传播并合并同速率有符号项。零速率
仿射项直接用固定均值。将相对支持等分十六份包住组合核曲率，取全局上下界。
对上述两个凸函数用居中与两端加热界，再与各段独立范围求交。即使曲率
换号也逐读数包围，未保证最紧。合成例末能量范围收窄，第二段积分不变。
只检查指定投影，未计矩阵与模型误差。

### Nearly closed energy modes / 近闭合能量模态

Supply rates_per_s in one mode reference to request a residual budget.
Give one nonnegative trial decay rate per segment. Omitting the array
retains the exact closure requirement. Use small matrices. Exact rational
LDL checks symmetric positive definite C and symmetric positive
semidefinite K in every segment.

For y = aᵀCT, the scalar surrogate drops −rT with r = aᵀ(K−kC).
The homogeneous evolution contracts the C norm. Bound the temperature
norm by its initial value plus the sum of the C inverse norms of all
impulses through the current segment. This includes finite pulses
with nonnegative normalized density and signed energy vectors.
Multiply by the C inverse norm of r to bound residual power. Convolve
this constant bound with exp(−kt), carrying the previous endpoint error.
The reported integral is local to the segment. No guarantee extends
to other projections, mesh error or material uncertainty.

给一个模态增加 rates_per_s，逐段指定非负试算衰减率。省略仍要求严格
闭合。适用于小矩阵，用有理 LDL 检验热容对称正定和热导对称半正定。
标量替代方程忽略上式残差项。齐次演化在热容范数下不增，初始范数加上截至
本段所有脉冲的逆热容范数之和包住温升范数，包括非负归一密度与有符号能量。
再乘残差行的逆热容范数得功率上界。按指数核卷积，保留上段末误差。积分只计
本段。不覆盖其他投影、网格或材料误差。

```sh
python - <<'PY'
import json
from pathlib import Path
from os_physics import solve
case = json.loads(Path("examples/thermal_modes.json").read_text())
case["segments"][0]["conductance_W_K"][0][0] += 2**-15
case["mode_references"] = {"storage": dict(weights=[1]*3, rates_per_s=[0]*3)}
print(solve(case)["mode_references"])
PY
```

### Signed combinations across windows / 跨窗有符号组合

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.pulse_projection
```

In thermal_pulses use a named mode_references entry like

```json
{"terms":[{"weights":[1,0],"rates_per_s":[1,2]},{"weights":[0,-1]}],
 "window_gains":[1,-1]}
```

All terms and segments share one normalized relative pulse density.
Include signs in the dimensionless mode weights. Supply trial rates
only for terms needing a residual budget. Sum the exponential kernels
before bounding curvature. The end_J and integral_J_s entries describe
the current endpoint and current segment integral of the sum of the
energy projections. window_J_s accumulates segment integrals multiplied
by dimensionless gains (default all ones). Use zero to skip a segment
without resetting the state. Align window edges with segment boundaries.

joint intersects the resulting enclosure with separate, the sum of the
individual mode or segment intervals. residual_upper already enters joint
as a radius in the enclosing field's units. Residual errors are added with
absolute gains. A common density does not imply a common residual.
These are marginal intervals, without a guarantee of simultaneous
attainment, mesh accuracy or coverage of the floating solver's errors.

所有项与各段共用同一相对脉冲密度。正负号写入无量纲模态权重，只有
需要残差预算的项才指定逐段试算率。先合并指数核再约束曲率。end_J
和 integral_J_s 分别给出各能量投影之和的本段末值及本段积分。
window_J_s 按逐段增益累计积分，默认全一，填零可跳过一段且保留状态。
窗边界须与段边界对齐。joint 与分项、分段独立相加的 separate 求交，
已计入同单位的残差半径 residual_upper。残差按增益绝对值累加。
各区间端点未必能同时达到，不覆盖网格与浮点求解器误差。

For the first segment with no leak and density 2 on [0,¼] and [¾,1],
summing the following contributions separately for k=1 and 2 in
binary64 and subtracting gave 0.1701084397971513 J, below the lower
bound 0.17010843979715132 J. Keep this floating discrepancy distinct
from the high precision endpoint check in test_pulse_projection.

```python
from math import exp
def endpoint(k):
    return sum(2*(exp(-k*(1-b))-exp(-k*(1-a)))/k for a,b in [(0,.25),(.75,1)])
print(endpoint(1)-endpoint(2))
```

首段无漏热且两端各四分之一秒密度为 2 时，上式双精度相减比区间下界
低一个浮点间距。保留该差异，高精度端点另行检查。

### Window edges inside pulses / 窗边界穿过脉冲

For a signed projection, add windows_s with one local [start, stop] in
seconds per segment. Only window_J_s changes. Zero gain still skips a
segment without resetting temperature. The common relative density has
zero mean, so subtracting a linear term through the origin leaves the
expected kernel unchanged. Split 32 equal panels further at each causal
cutoff. Between cuts, bound the secant error by max |f″| times width
squared over eight. Fill panels in order of their extreme bounds up to
the density cap and total mass one. This relaxes the remaining centroid
constraint. Group residual rows with identical trial rate histories
before taking their dual norm. Different histories retain separate
budgets, including inherited errors. Use small networks and short histories.

给有符号投影增加 windows_s，每段指定一个以秒计的段内起止时刻。
仅改变 window_J_s。跳过某段仍用零增益，温度继续传播。相对密度均值
为零，可从核减去过原点的线性项。把 32 等分格再按因果截点切开，
逐格用二阶导绝对值上界乘格宽平方除八包围割线误差，按上下界分别排序，
在密度上限内填满单位总量，放松余下的重心约束。试算衰减率全历程相同
的残差行先相加再取对偶范数，其他项分别计入含继承误差的预算。
只宜用于小网络短历程。

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror - <<'PY'
from benchmarks.pulse_projection import case, solve
for leak in (0, 2**-15):
    data = case(leak)
    data["mode_references"]["difference"]["windows_s"] = [[.125,.625],[.375,.875]]
    print(solve(data)["mode_references"]["difference"][-1]["window_J_s"])
PY
```

### Different trial rates on the same temperature / 同一温场下的不同试算率

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror - <<'PY'
from benchmarks.pulse_projection import partial, solve
for coupled in (False, True):
    print(solve(partial(coupled=coupled))["mode_references"]["difference"][-1]["window_J_s"])
PY
```

For windows_s, grouped_upper keeps the budget above. adjoint_upper
propagates signed gains backwards from each prefix through all switches.
The multiplier of each residual row at time t is its remaining weighted
exposure to a unit perturbation there. Between window edges this multiplier
is affine in exp(k t), or linear in t at zero rate. On 16 panels per
segment split again at the gate edges, enclose it by its endpoint ranges.
Take the inverse capacity norm of the sum of midpoint-weighted residual
rows, add individual norm bounds times multiplier radii and multiply by
the panel duration and temperature norm bound. Use the smaller of the
two budgets. This bounds the projection error for the specified matrices.

For the two synthetic examples above the residual radius falls from
19.887 to 7.643 and from 125.557 to 15.529 µJ s respectively (rounded).
The second example adds a 2⁻¹⁵ W/K link in both segments and sums both
node energies. It also exposed a rational intersection endpoint in
end_J that prevented JSON output. Intersections now round outwards.

使用 windows_s 时，grouped_upper 保存上节预算。adjoint_upper 从每个
累计窗末反向传播有符号增益，求各残差行在任意时刻受单位扰动时对后续
曝光的贡献。窗边界之间该乘子是 exp(k t) 的仿射函数，零衰减率时为
时间线性函数。每段 16 等分后再按窗边界切开，用端点区间包住乘子。
各残差行乘区间中点后相加，取逆热容范数，再加各行范数乘相应半径，
乘格宽与温度范数上界。两种预算取小，只约束指定矩阵下的投影误差。

上述两组合成算例残差半径分别由 19.887 降至 7.643、125.557 降至
15.529 µJ s（四舍五入）。第二组两段均加 2⁻¹⁵ W/K 节点间热导并
求两节点能量和。这一输入还暴露了 end_J 交集有理端点无法输出 JSON
的问题，现已对交集向外舍入。

### Keeping the pulse centroid in a cut window / 跨脉冲窗的重心约束

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror - <<'PY'
from benchmarks.pulse_projection import partial, consistent, solve
for data in (partial(), partial(coupled=True), consistent()):
    print(solve(data)["mode_references"]["difference"][-1]["window_J_s"])
PY
PYTHONPATH=.:tests python -Werror -m unittest test_pulse_centroid test_pulse_projection
```

With windows_s, panel_joint keeps the previous combined panel-fill
interval. For each sign of the cumulative kernel use the same cuts and
curvature padding as above, retaining each sloping secant as an upper
envelope U. For any line α+βx the expected signed kernel is at most

    α + ceiling × ∫ max(0, U(x) − α − βx) dx.

This follows from unit mass, zero relative centroid and the density
ceiling. Search for a useful slope and intercept by bisecting the moment
and mass of the regions above the line in scaled floating point. Convert
the line to rational coefficients and integrate every positive trapezoid
or triangle exactly. Add the same residual budget and intersect with
panel_joint to get joint. A suboptimal line still gives a valid bound.

设相对时刻为 x，脉冲密度总量为一、重心为零。在原分格和曲率余量下，
用斜割线加余量构造累计核及其相反数的逐格上包络 U。减去任何直线
α+βx 的期望均只减去 α，剩余正部可用密度上限乘面积包围。按直线上方
区域的一阶矩与总量在缩放浮点坐标上二分选择斜率和截距。把直线转为有理
系数，逐格精确积分正部梯形或三角形。加入原残差半径后与保留的
panel_joint 旧区间求交得到 joint。直线无需最优。

| Synthetic case / 合成输入 | panel_joint (J s) | joint (J s) |
|---|---|---|
| Leak / 漏热 | [0.06856, 0.13832] | [0.07510, 0.13019] |
| Link / 耦合 | [−0.51069, −0.16255] | [−0.49114, −0.18204] |
| Link and capacity / 耦合与热容 | [−0.94741, −0.59968] | [−0.91658, −0.63495] |

In the last row add symmetric off-diagonal capacity 2⁻¹⁵ J/K, keeping
the unit diagonal. Extend segment two to 1.5 s with a 0.375–1.25 s
gate. Both pulses still use the first second. Check three densities
with 70-digit matrix exponentials on nodal energy, generator −K C⁻¹.
These checks concern fixed synthetic matrices. Prefix residual work
still grows quadratically in the number of segments.

表末组保留单位对角热容，非对角元均为 2⁻¹⁵ J/K。第二段延长为
1.5 秒，窗为 0.375 至 1.25 秒，两脉冲仍限于各段首秒。以节点能量
为状态、−K C⁻¹ 为生成矩阵，70 位矩阵指数核对三种密度。只核验给定
合成矩阵。全部前缀残差的计算量仍随段数平方增长。

### Cost of prefix residuals / 前缀残差成本

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.pulse_prefix
PYTHONPATH=.:tests python -Werror -m unittest test_pulse_prefix test_pulse_centroid test_pulse_projection
```

Within one projection, reuse the residual rows, inverse capacity norms
and local multipliers for identical segment duration, gate, gain,
conductance and trial rates. Reuse a backward result only with identical
future multiplier intervals as well. Apply the temperature norm bound
after lookup because it depends on the heat history. Both caches hold
at most 128 entries each. A zero final gain copies the preceding prefix
radius. The skipped segment still propagates later observations.

同一次投影内，段长、窗、增益、热导矩阵及试算率都相同时，复用残差行、
逆热容范数及段内乘子。后续乘子区间也完全相同时才复用反向传播结果。
温度范数界依赖输入历史，在查表之后相乘。两处缓存各最多 128 项。
前缀末段增益为零时沿用上一半径，计算更晚的窗仍经过该段。

Repeat the preceding two-segment capacity example for 1, 2 and 4 cycles.
Compare every rational radius with uncached propagation. Vary multiplies
each gain by 1+i/16 for zero-based segment i. Skip retains only gains
at i divisible by four. Below are eight-segment counts and one run of
process CPU time on Linux x86-64 CPython 3.12.14. Each run starts with
empty decay caches and times only the backward residual calculation.

| Pattern / 增益 | Preparations / 构建 | Propagations / 传播 | CPU s / 秒 |
|---|---:|---:|---:|
| Repeat / 周期 | 36 → 2 | 36 → 15 | 0.499 → 0.193 |
| Vary / 逐段变 | 36 → 8 | 36 → 36 | 0.450 → 0.460 |
| Skip / 稀疏 | 36 → 3 | 36 → 5 | 0.350 → 0.063 |

All 42 prefix radii agreed exactly. Changing gains left no backward
hits and took slightly longer in this run. Worst-case prefix visits
remain quadratic. Times vary and exclude forward projection and solver I/O.

重复上节非对角热容两段输入 1、2、4 周期。逐段变时增益乘 1+i/16，
稀疏时只保留编号 i 为四的倍数的增益，均从零编号。逐个有理数半径
与禁用复用的路径核对，42 项完全一致。表为八段单次进程 CPU 计时，
每次清空衰减缓存，仅含反向残差计算。逐段变时反向缓存无命中，本次
略慢。最坏前缀访问次数仍为平方量级。未计正向投影及求解器读写。

### Can an early window see the sign? / 早窗能确定符号吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.pulse_envelope
PYTHONPATH=.:tests python -Werror -m unittest test_pulse_envelope test_pulse_centroid test_pulse_projection
```

Keep the same partial gates, 32 pulse panels and centroid dual. In the
leak case raise only the first diagonal entry of the first conductance
matrix from 1+2⁻¹⁵ to 1+1/16 W/K. The first window [0.125,0.625] s
measures the integral of the first nodal energy minus the second.
With one unknown normalized pulse density the old interval crosses zero,
[−0.002010,0.053710] J s. The time-dependent error allowance gives
[0.006063,0.045637] J s. Separate pulse choices still span zero.
These are synthetic bounds on the specified network, with no sensor or
material uncertainty.

沿用局部窗、32 格脉冲剖分和重心对偶。漏热例只将第一段热导矩阵首对角元
从 1+2⁻¹⁵ 增至 1+1/16 W/K。首窗 [0.125,0.625] 秒累计节点一减节点二
的能量差。共用未知归一化脉冲密度时，原区间 [−0.002010,0.053710] J s
跨零，按时刻约束误差后为 [0.006063,0.045637] J s，分开选取仍跨零。
仅合成离散热网，不含材料或传感器误差。

For partial windows, `window_J_s.uniform_joint` retains the previous
centroid result. `envelope_upper` is the new residual radius in J s.
`residual_upper` takes the smallest of this, `adjoint_upper` and
`grouped_upper`. `joint` intersects the updated panel and centroid bounds
with the previous result. Values below are final prefix radii in J s.

| Synthetic input / 合成输入 | Grouped / 分组 | Adjoint / 原伴随 | Envelope / 分时 |
|---|---:|---:|---:|
| Leak / 漏热 | 1.989e−5 | 7.643e−6 | 4.508e−6 |
| Coupled / 耦合 | 1.256e−4 | 1.553e−5 | 1.058e−5 |
| Off-diagonal capacity / 非对角热容 | 3.980e−4 | 1.112e−4 | 7.875e−5 |
| Larger leak / 增大漏热 | 4.073e−2 | 1.566e−2 | 9.172e−3 |

For each segment find λ ≥ 0 with K−λC positive semidefinite. Use 12
rational bisections from zero to the smallest diagonal ratio, checking
each trial by exact LDL. A zero floor is valid for an insulated system.
The homogeneous solution contracts in the C norm by at least the decay
rate λ. On each adjoint panel [l,r] take the incoming norm times exp(−λl)
and add the inverse-C norms of the signed input vectors multiplied by
their attenuated masses. Combine vectors only with identical timing and
shared densities. For support [a,b], centroid m and rate ceiling R, a
bound on the mass when r ≥ a, with d = min(r,b)−a, is

    exp(−λ max(0,l−b)) min(1, Rd, (b−m)/(b−r), R(1−exp(−λd))/λ).

Use the centroid term only for r < m and omit the last term at zero
rate. The latter integrates the rate ceiling against the decay. Before
a the mass is zero. Instantaneous pulses use only the decay after arrival.
Re-evaluate at l = r = segment duration for propagation to the next
segment. Round norm upper bounds up on a 2⁻¹²⁰ grid. Multiply the cached
adjoint contributions panel by panel after lookup. Worst-case prefix
work remains quadratic and this adds a matrix check per distinct pair.

局部窗保留原重心结果 uniform_joint，分时半径 envelope_upper 与原伴随、
分组半径取小，再交原区间得到 joint。每段用 12 次有理二分和精确 LDL
检查 K−λC 半正定，绝热允许 λ=0。按 C 范数衰减段初温升，在每个伴随格
加已到脉冲的逆 C 范数贡献。同钟同密度的同刻输入先合并有符号向量。
上式对支撑 [a,b]、重心 m、限速 R 使用已到质量、重心和衰减积分约束。
早于 a 取零，仅 r<m 用重心项，零衰减省略最后一项，瞬时脉冲到达后只计
衰减。段末单独复算再向后传递，范数按 2⁻¹²⁰ 向上取整。缓存取出后
按格相乘。不同矩阵对增加检查成本，全部前缀最坏仍为平方量级。

### Can one heat pulse explain several windows? / 多个窗能由同一脉冲解释吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m os_physics examples/pulse_windows.json --fields window_fit
PYTHONPATH=.:tests python -Werror -m unittest test_pulse_fit
```

Use this synthetic calorimeter as an input template. Supply one
`mode_references` projection per instrument channel, each with `terms`
and one local `windows_s` pair per segment. A zero `window_gains`
entry omits the corresponding segment from that reading while retaining
its heat history. In `window_observations`, key each measurement by
the matching reference name. Supply its final accumulated `value_J_s`
and a nonnegative absolute `error_J_s` in J s. The intervals are closed
and may vary independently. For a single calorimeter of capacity C J/K,
multiply the observed mean rise in K and its error by C times the
exposure duration in seconds. Include baseline and calibration error in
the supplied budget as appropriate. One common normalized density is
translated to each timed pulse centroid, with identical relative support
and rate ceiling across segments. At least one timed pulse is required.

以合成量热仪输入为模板。在 mode_references 中为各通道设置 terms 和逐段
段内起止时间 windows_s，段增益 window_gains 取零能跳过该段读数并保留
热历史。window_observations 以通道名为键，填写最后累计值 value_J_s 和
非负绝对误差 error_J_s，单位 J s。各闭区间可独立取值。单节点量热仪的
窗均温升与误差以 K 计，分别乘热容和窗长，按需计入基线和标定误差。
至少需要一个有限时宽脉冲，所有此类脉冲将同一归一化密度平移到各自
重心，沿用同样的相对支撑和限速。

| window_fit.status | Interpretation / 含义 |
|---|---|
| compatible | A single density produces values inside every interval, including the trial-mode allowances. 共用密度见证含试算误差仍落在各观测区间内。 |
| excluded | A window misses its range or a signed combination separates all admissible densities from the data. 单窗不相交或有符号组合排除全部允许密度。 |
| unresolved | Neither check decides. Marginal overlap alone cannot establish a common fit. 未找到见证或分离方向，单窗均相交仍不足以下判断。 |

In the example, an insulated 1 J/K node receives 1 J over [0,1] s with
centroid 0.5 s and density at most 2/s. The integral up to t is the mean
of max(0,t−X) for pulse time X. At 0.5 s the central half achieves 1/16
J s. At 0.75 s the two outer quarters achieve 5/16 J s. With ±1/256 J s
errors both readings overlap individually. For the reported weights
(about −0.42943, +0.57057), the observed combination starts above 0.14755
J s and the model ends below 0.12381 J s. The gap exceeds 0.02374 J s.
Changing only the two error inputs to 1/16 J s admits the central pulse.

示例中绝热单节点热容 1 J/K，在 [0,1] 秒内输入 1 J，重心 0.5 秒，限速
2/s。至 t 的累计量是脉冲时刻 X 对 max(0,t−X) 的期望。中央半段可使
0.5 秒读数为 1/16 J s，两端各四分之一可使 0.75 秒读数为 5/16 J s。
各允许 ±1/256 J s 时单窗均相交，但按本次权重约 −0.42943 和 +0.57057
组合，观测下端高于 0.14755 J s，模型上端低于 0.12381 J s。仅将两项
误差输入改为 1/16 J s 后，中央半段可同时满足。

The witness search intersects constraints on a single rational mixing
weight `center_fraction` multiplying the central saturated density. Its
complement multiplies the edge density from scalar_pulse above. Integrate
each kernel analytically over both choices with rational decay brackets.
For exclusion a 32-bin midpoint linear program proposes weights. Recheck
their represented values against the continuous density with the panel
and centroid bounds and the sum of absolute weighted residual radii.
Only a strictly positive separation decides. The proposal may vary by
numerical stack. At a ceiling of 4/s the uniform density still gives
exact readings 1/8, 9/32 and 1/128 J s up to 0.5, 0.75 and 0.125 s,
but the mixture alone misses this witness. A witness does not establish
uniqueness. No material, sensor or spatial error is inferred automatically.

见证用有理数 center_fraction 混合中央饱和密度和两端饱和密度，其余
权重给两端，按上文 scalar_pulse 构造。逐窗解析积分并计入有理衰减界。
排除用 32 格中点线性规划建议权重，再按实际表示的权重用连续密度分格界、
重心对偶和绝对加权残差和复核。仅严格正间隔可排除。数值栈可改变建议
方向。限速 4/s 时均匀密度在上述两时刻及 0.125 秒可给出精确值 1/8、
9/32 和 1/128 J s，仅用混合族仍会返回未决。见证不保证唯一，不自动估计材料、
测量和空间误差。

If the mixture fails, try eight equal bins over the relative support,
initially uniform, then with masses proposed by a linear program.
Convert the proposal to fractions with denominators up to one million.
Check normalization, centroid and rate exactly. Integrate the kernel
over each bin, including the full trial-mode allowance in the weighted
prediction. Require the entire enclosure to lie inside every reported
interval. A failed proposal cannot exclude a continuous density.
Read `equal_bin_masses` as fractions of the pulse energy in time order.
Divide by bin width in seconds for the normalized rate per second.

混合族未找到见证时，将相对支撑等分八段，先试均匀分布，再以线性规划
建议各段质量并转为分母不超过一百万的分数。严格复核总量、重心与限速，
对各段解析积分并在加权结果中计足试算模态误差，要求所有预测范围整体
落入对应观测区间。试值失败不足以排除连续密度。equal_bin_masses 依次给出
各段能量占比，除以段长（秒）即归一化速率（每秒）。

```sh
python - <<'PY' | os-physics - --fields window_fit/witness
import json
with open("examples/pulse_windows.json") as f:
    case = json.load(f)
case["segments"][0]["max_rate_per_s"] = [4]
case["mode_references"]["short"] = dict(terms=[dict(weights=[1])], windows_s=[[0, .125]])
for name, value in zip(("early", "extended", "short"), (1/8, 9/32, 1/128)):
    case["window_observations"][name] = dict(value_J_s=value, error_J_s=0)
print(json.dumps(case))
PY
```

Each bin carries 1/8 J. The three predictions reproduce the exact values
above. 各段均为 1/8 J，三个预测值与上述精确观测一致。

### One calorimeter calibration across windows / 各窗共用量热仪标定

```sh
os-physics examples/pulse_calibration.json --fields window_fit
python - <<'PY' | os-physics - --fields window_fit/separator,window_fit/status
import json
with open("examples/pulse_calibration.json") as f:
    case = json.load(f)
case["window_observations"]["extended"]["value_J_s"] += 1/64
print(json.dumps(case))
PY
```

With `window_observations`, optionally provide `window_calibration` with
closed ranges `gain` (strictly positive, dimensionless) and `baseline_J`
(signed energy). For every observed channel i the calibrated prediction
in J s is gPᵢ + B Tᵢ. Here Pᵢ is its accumulated model reading and Tᵢ
is the sum of the window durations times their signed `window_gains`.
The energy baseline B is added after gain and before window weighting.
Use channels sharing this calibration. Keep independent reading errors
in `error_J_s`. Avoid including the same calibration uncertainty twice.
The raw `mode_references` remain uncalibrated. These parameters affect
readout only. Varying the physical heat capacity can also change dynamics
and requires recomputing the model.

可为 window_observations 配置共用 window_calibration，给出严格正增益
gain 与能量零位 baseline_J 的闭区间。通道 i 的预测为 gPᵢ + B Tᵢ，
单位 J s。Pᵢ 为原累计读数，Tᵢ 为各段窗长乘有符号 window_gains 后的和。
零位在增益之后、窗加权之前加入。仅用于共用此标定的通道。独立观测
误差放在 error_J_s 中，避免重复计入标定误差。mode_references 保留
原始预测。物理热容变化还会改变动态响应，须另行复算。

The synthetic rate limit of 1/s forces uniform density over one second.
The readings at 1/2, 3/4 and 1 s recover g = 9/8 and B = −1/16 J.
Increase the middle observation by 1/64 J s. Each window still overlaps
individually, but the weighted combination with weights (6,−8,3)/17
cancels both unknowns and separates by 1/136 J s. The computed weights
may differ. The solver checks its proposed direction against continuous
density bounds, applying the same gain and baseline after combination.

合成例限速 1/s，单位质量在一秒内只能均匀分布。首条命令由 1/2、3/4、
1 秒的读数恢复 g=9/8 和 B=−1/16 J。第二条仅将中间读数加 1/64 J s。
三窗均分别相交，但权重 (6,−8,3)/17 消去两参数，间隔为 1/136 J s。
数值建议权重可不同，复核使用连续密度界，在组合后再施加共同增益与零位。

For a witness, the LP absorbs gain into the mass of each component.
The eight `equal_bin_masses`, `center_fraction` and `edge_fraction`
in the output sum to one after rational reconstruction. Check the
normalized histogram component against the rate and centroid. At fixed
density eliminate the baseline by comparing every lower bound with
every upper bound as affine functions of gain. Recheck the full
prediction intervals. Search failure alone remains unresolved.

见证搜索将增益吸收到质量中，输出八段占比、中央占比与两端占比的有理
重组，总和为一。分段部分单独复核归一化限速与重心。在此密度下把每个
零位下界与上界配对消元，约束增益，再核对完整预测区间。仅搜索失败
仍为未决。

### Predict a held-out exposure / 预测留出窗

```sh
python - <<'PY' | os-physics - --fields window_fit/holdouts
import json
with open("examples/pulse_calibration.json") as f:
    case = json.load(f)
del case["window_observations"]["extended"]
for row in case["window_observations"].values():
    row["error_J_s"] = 1/1024
case["window_holdouts"] = ["extended"]
print(json.dumps(case))
PY
```

List distinct unobserved window references in `window_holdouts`.
After finding a compatible witness using only the observations, report
each calibrated model reading before and after conditioning on those
observations. Include a future instrument error separately. The intervals
are outer bounds. Their endpoints need not be attainable together.
An excluded or unresolved fit gives no holdout report.

For a held-out reading H and observed model outputs Y, propose weights
w from two histogram LPs. Enclose H + w·Y over continuous pulse densities
with the same gain and baseline, then subtract the interval for w·Y
from the observations. `contrast_weights` lists rational coefficients for
each improved endpoint. Without improvement keep the prior bound.
Here the uniform pulse implies H = ¾ Y₁ + ⅜ Y₂. The predicted reading
is 0.26953125 ± 9/8192 J s up to outward numerical padding.

将未参与拟合的窗名列入 window_holdouts，不可重复。仅用观测找到相容
见证后，输出各留出窗标定读数的先验界和条件界。未来观测本身的读数
误差需另计。各区间是外界，端点未必能同时达到。排除或未决时不输出预测。

以两次分段密度线性规划建议权重 w。先在连续密度及共用标定下包围
留出量 H 与观测模型量 Y 的组合 H + w·Y，再减去由观测区间得到的
w·Y 范围。contrast_weights 给出收紧各端点的有理权重，未改善时保留
先验界。此例均匀脉冲满足 H = ¾ Y₁ + ⅜ Y₂，解析预测为
0.26953125 ± 9/8192 J s，数值界还含向外余量。

### Cold two-node contrast / 冷态双节点温差

```sh
os-physics examples/pulse_pair.json --fields pair_reference,readouts/difference/waveform_range_K
```

For thermal_pulses with two initially cold nodes, one segment,
diagonal capacity and exactly symmetric conductance, use
`"pair_reference":{"shared":true}` for a common translated waveform
or false for independent inputs. This flag applies only to the
reference. Set waveform_ids separately on each floating readout.
Use a nonpositive off-diagonal conductance, nonnegative row sums
and nonnegative heat inputs with supports and rate ceilings. The
row sums are evaluated on the stored matrix without prior rounding.
See [unequal cooling rates](photonics.md#different-cooling-rates--两节点散热速率不同).
Only end_difference_K and modal_difference_K enclose the complete
first-minus-second end rise. The latter intersects both controls.
This synthetic example gives [−43.412,−39.946] mK after intersection.

thermal_pulses 两节点初温升零、单段、热容对角、热导严格对称。
热导非对角元非正，两行之和各自非负，按存储值精确求和。
各脉冲热量非负，需时窗和密度上限。pair_reference.shared 为真时
共用平移波形，为假时各自独立，浮点读数另设 waveform_ids。
完整的首减次末温差界见 end_difference_K 和 modal_difference_K，
后者取两种界的交集，本合成例为 [−43.412,−39.946] mK。

### Delayed two-node exposure / 双节点延时曝光

After installation run from the checkout

```sh
python -c 'import json; d=json.load(open("examples/pulse_pair.json")); d["pair_reference"]["exposure_s"]=[1,2]; print(json.dumps(d))' | os-physics - --fields pair_reference
```

Optional `exposure_s=[a,b]` in `asymmetric_pair` or the JSON pair reference
averages T1−T2 over a rectangular gate from a to b seconds **after** the
segment (0 ≤ a < b). Heat input stops, conductances and capacities stay
fixed. In this synthetic example the end interval [−43.412,−39.946] mK
becomes [−4.195,−4.071] mK in the delayed exposure. These are separate
marginal enclosures. Subtracting endpoints need not give attainable changes.

Each exponential mode at rate r gets the mean factor
exp(−ra)(1−exp(−r(b−a)))/(r(b−a)), with limit one at zero.
Bound it at both rate endpoints before combining common waveforms.
For equal bath decay rates only the difference mode contributes. For a
nonzero rate gap below the resolution of the modal decomposition, retain
the passive total-energy bound. No probe lag or uncertainty in the gate.

在段结束后 a 至 b 秒（0 ≤ a < b）对 T1−T2 做矩形窗平均。停止加热，
热导和热容不变。上述合成例末值 [−43.412,−39.946] mK，延时曝光均值
[−4.195,−4.071] mK。分别包围两个读数，端点之差未必可达。
各衰减模态按上式取窗平均，零速率因子为一。先按速率两端包围，再合并共用波形。
对浴衰减率相等时仅用差模，非零模态间隔过小时退回无源总能量界。
未计探头滞后及曝光计时误差。

`exposure_minus_end_K` encloses the exposure mean of T1−T2 minus
its value at segment end for **one** heating history. Subtract one
from each modal gate factor before bounding uncertain pulse times.
The unequal-rate calculation also intersects with the separate
interval subtraction. See [beam comparison](photonics.md#shutter-change-on-one-heating-history--同一加热历程上的曝光变化).

exposure_minus_end_K 给出同一加热历程的曝光平均温差减段末温差。
先从各模态窗因子减一，再对不确定的脉冲时序取界。对浴衰减率
不同时还与两边分别取界再相减的结果求交。

### Can two held-out readings occur together? / 两个留出读数能同时出现吗？

```sh
python - <<'PY' | os-physics - --fields window_fit/holdout_contrasts
import json
with open("examples/pulse_calibration.json") as f:
    case = json.load(f)
case["window_observations"] = {"early": {"value_J_s": 7/64, "error_J_s": 1/1024}}
case["window_holdouts"] = ["extended", "whole"]
case["window_holdout_contrasts"] = {"check": {"extended": 1, "whole": -3/8}}
print(json.dumps(case))
PY
```

For each named contrast supply finite dimensionless coefficients on
held-out windows, at least two nonzero. Keep the same pulse density,
gain and baseline when combining their response kernels and signed
exposure durations. The fit uses only observed windows. Compare the
combination of separate conditional intervals (`separate_J_s`) with
the joint prediction (`conditional_J_s`), which also intersects the
separate bounds. These are outer bounds in J s. A value inside cannot
establish joint feasibility. Include future reading errors separately.

In this synthetic uniform pulse, P(t) = g t²/2 + B t for numerical
times in seconds. P(.75) − ⅜ P(1) equals ¾ P(.5), giving the interval
[333/4096, 339/4096] J s up to outward rounding. P(.75) = 0.234375
and P(1) = 0.5 each fit an early reading of 7/64, using respectively
(g, B) = (¾, 1/32 J) and (9/8, −1/16 J). Together their contrast is
3/64 J s, outside the predicted interval even allowing the early error.

每个具名组合只引用留出窗，给出有限无量纲系数，至少两个非零。
合并响应核和带符号的有效时长时，共用脉冲密度、增益和零位。仅用
已观测窗拟合。separate_J_s 来自各留出窗条件区间分别加权，
conditional_J_s 为联合预测与前者的交集。二者均为外界，落在界内
不能证明联合可行。未来读数误差需另计。

此合成均匀脉冲满足 P(.75) − ⅜ P(1) = ¾ P(.5)，时刻单位为秒，
故联合预测为 [333/4096, 339/4096] J s，另有向外舍入。中窗读数
0.234375 与末窗读数 0.5 J s 各自可按上述两套标定匹配首窗 7/64 J s。
二者同时出现时组合为 3/64 J s，即便计入首窗误差也在界外。

### Holdout errors and baseline drift / 留出误差与零位漂移

Add this before printing the case in the preceding example, then select
`--fields holdout_check`. 在上例打印输入前加入下列内容，改选 `--fields holdout_check`。

```python
case["window_holdout_check"] = {
    "baseline_drift_J": 1/16,
    "readings": {
        k: {"value_J_s": x, "error_J_s": 1/1024, "space_error_J_s": 1/512}
        for k, x in (("extended", .234375), ("whole", .5))
    }
}
```

Supply all held-out readings. Bound each by P + g δ + D d + ε,
where P is the original conditional prediction, δ an independent
pre-gain spatial integration error, D the signed exposure in seconds,
d one additional common energy baseline shift for the held-out
readings and ε independent readout error. The three error inputs are
nonnegative absolute radii. Provide spatial bounds valid across the
pulse family. This calculation does not estimate mesh error.
For weights w the independent radius is Σ |wᵢ|(εmaxᵢ + gmax δmaxᵢ).
The drift coefficient is Σ wᵢ Dᵢ, which may cancel exactly. Each
window and contrast imposes a necessary drift interval when this
coefficient is nonzero. Intersect them with the allowed drift.
A zero coefficient permits a direct check. Rational strings retain
the represented coefficients and budgets. Positive gaps are rounded
down. The original fit stays unchanged. An empty intersection or
direct contradiction gives `excluded`. A remaining interval is
`unresolved`, since the bounds can admit different waveforms, gains
or errors. Missing conditional predictions give `unavailable`.

传入全部留出读数。按上式，P 为原条件预测，δ 为各窗独立的增益前
空间积分误差，D 为带符号的曝光秒数，d 为留出窗共用的附加零位
漂移，ε 为独立读出误差。三个误差输入均给非负绝对半径。空间界
需由调用者对全部波形给定，此处不估计网格误差。各独立误差按权重
绝对值相加，空间项乘最大增益。漂移按带符号时长组合，可完全抵消。
逐窗与逐组合求必要漂移区间，与允许范围求交，零时长直接核对。
有理数字符串保留系数及预算，正缺口向下舍入。原拟合不变。
交集为空或直接矛盾才排除。非空仍未决，各界可能使用不同波形、
增益或误差。无条件预测时此项不可用。

Here the separate windows survive. The contrast still misses by
103/16384 J s up to rounding, after deducting 3/128 J s for drift,
11/8192 J s for readout and 55/16384 J s for space.
本合成例两窗单独均未排除。组合扣除上述漂移、读出与空间预算后
仍差约 103/16384 J s。

### Compare two exposures / 同一历程的两次曝光

In `examples/pulse_pair.json`, keep the shared flag in pair_reference,
set exposure_s to [0.001, 0.002] and reference_s to [0, 0.001]. Inspect
`pair_reference/exposure_minus_reference_K`. Both windows use seconds
after heating stops. Subtract the reference mean of T1−T2 from the
exposure mean on **one** admissible pulse history. The windows may overlap.
For identical windows the result is exactly zero. For unequal rates,
enclose each gate gain separately on a modal rate interval and subtract
before integrating over uncertain source times. A difference of two
gains need not be monotone. This does not include timing error.

在上述算例 pair_reference 内保留 shared，设置 exposure_s 和 reference_s
如上。两窗都以停热时刻为零点，单位秒。输出同一允许脉冲历程上两窗
T1−T2 均值之差，前者减后者。允许交叠，相同窗差恒为零。对不等速率，
先在模态速率区间内分别包住两窗增益，作差后再对热源时间不确定性
积分。增益之差未必单调。未计时钟误差。

### Split at heat and cooling switches / 按热源与冷却切换自动分步

```sh
os-physics --run-example thermal-switches --fields times_s,history_K,switches/indices,switches/total,iterations,factorizations
```

For a transient grid, set top-level `split_at_switches: true` to insert
every interior knot from generation_history, absorption, external_flux
and cooling before integrating. Each face's h_W_m2K, ambient_K,
surroundings_K and prescribed temperature_K may independently use
`{"source":"Synthetic fan","times_s":[0,3,6],"law":"hold","values":[0,20]}`
(example for h). Cover the entire solve, with one value per interval.
Temperatures must be positive. Zero h turns off convection. The default
remains unsplit and accepts no independent cooling clocks. Existing
interval arrays, including extra_power_W and stream inputs, still use
the requested clock. Linear heat logs still supply substep means.

Top-level times_s, histories, probes and all interval fields use the
expanded clock. Select original saves with switches.indices. Inspect
switches.intervals and switches.total for signed J sums, including
per-path sums with path_energy. Count the steps, iterations and LU
factorizations before refining. Memory for saved temperatures grows as
cells times saves, with additional link histories for path_energy.
Independent knots do not control integration error between switches.
The synthetic 100 J pulse heats the center to 301 K. From 3 s, the
half-cell and film each add 0.05 K/W. Each one-second backward Euler
update gives (10 T + ambient)/11. At 6 s, 29.677 J remains stored.

瞬态规则网格顶层设 split_at_switches 为 true，在体热源、吸收图、外部热流图
及各冷却时钟的内部分点取并集后积分。每面换热系数、气温、辐射环境温度、
指定面温可各给一组上述 hold 数据。每段一个值，覆盖求解全程，温度为正，
换热系数为零表示停风。默认不分步，不接受独立冷却时钟。原按时段输入的
功率、流道等数组仍用原时钟，线性热源用子步均值。

输出时间、历程、探头和各段结果用细分时钟。按 switches.indices 提取原时刻，
switches.intervals 与 total 给原分段及总热账，启用 path_energy 可查各路径。
查看步数、迭代和分解次数。存储温度随格数和保存点数之积增长，路径另占空间。
切换间的积分误差需另查。合成脉冲 100 J 使格心升至 301 K，3 秒后半格和
膜热阻各为 0.05 K/W，后向欧拉每秒更新为（10 倍前温加气温）除以 11，
6 秒末仍储存约 29.677 J。

### Rotated spreaders on bonded grids / 旋转导热主轴的粘接分区

```sh
os-physics --run-example tensor_grid --fields fields/temperature_K,fields/flux_W_m2,fields/flux_jumps,fields/pose
```

Use tensor_grid for a [brick mesh](mesh.md) with one elastic material
and constant conductivity per named region. Assign every zero-based
brick once, x fastest. The [assembly](assembly.md) solver uses six P1
tetrahedra per brick and shared vertices across perfect bonds. Tensor
axes are right-handed orthonormal rows with optional active rotation
vector in the block frame. Use a scalar, symmetric positive definite
matrix or principal values in W/(m K). This keeps tangential heat flux.
The cell-centered thermal grid retains its separate diagonal law and
contact resistance model.

Use face names for a full mechanical clamp, a pose observation,
temperature constraints and signed inward surface fluxes. Other faces
are insulated. For transients add times_s, initial_K (uniform or nodal),
capacity_J_m3K per region and optional power_scale per flux per interval.
Request snapshot_indices for additional mechanical solves. Export the
returned case for independent assembly edits and replay. The synthetic
bonded case conducts 0.05 W to the clamp. Check discretization before
interpreting local peaks. For a uniform 45 degree spreader, adding
−300 and +300 W/m² on y− and y+ gives T = 300 + 100 x (metres),
with Fourier flux (−500, −300, 0) W/m².

tensor_grid 用命名区域分配弹性材料与常量导热张量，砖格从零开始，x 最快，
每格恰归一区。每砖六个线性四面体，界面共节点完美粘接。可给标量、
对称正定矩阵或导热主值与右手正交行轴，选填网格坐标系主动旋转向量。
保留切向热流。另一路格心 thermal 仍用对角导热与接触热阻。

按面名指定全固支、位姿观测、面温和向内为正的热流，其他面绝热。
瞬态给 times_s、均匀或逐点 initial_K、逐区 capacity_J_m3K，可选逐面逐段
power_scale。snapshot_indices 增加力学求解。返回的 case 可直接改作
assembly 输入复算。合成粘接例向固支端传热 0.05 W，局部峰值须核对剖分。
整块改为 45 度导热板并在 y−、y+ 面分别施加 −300、+300 W/m²，
解析温度和热流见上式。

### Resistive planes and local cooling / 界面热阻和局部散热

```sh
os-physics --run-example tensor-cooling --fields requested/total,cost,fields/thermal_interfaces
os-physics --example tensor-cooling > my-tensor.json
```

In tensor_grid, each interfaces entry cuts a full interior plane at
brick boundary index along axis (first interior index 1). Conductance
h_W_m2K is the reciprocal of area-specific resistance. Positive heat
flows from lower to higher coordinate. For a 500 W/m² inward flux on x+
and two 10 mm layers at 5 W/(m K), h = 1000 W/(m² K) gives 301 and
301.5 K at the joint with x− held at 300 K. Separate temperature nodes
share displacement via the exported assembly's bonded_nodes map.
Each entry gives the representative node. Its reaction includes all
copies. Use the returned mesh for nodal initial_K, including the appended
copies. This option uses constant elastic and expansion properties, fixed
DOFs, optional gravity and P1 cell mean temperature increments. No
compliance or thermal mass is assigned to the joint.

For each enabled [affine law](assembly.md), give reference_K, range_K
and slope in **every** region. conductivity_law takes slope_W_mK2,
capacity_law takes slope_J_m3K2. Name cooling patches by face and
optionally restrict them to touching bricks. Convection takes h_W_m2K
and bath_K, radiation takes emissivity and surroundings_K. For bath_K,
surroundings_K and flux power_scale use interval values or independent
hold logs (source, times_s, law, values) covering the run. Fixed temperature
histories interpolate linearly. Snapshot indices refer to the requested
clock. See requested/indices for their positions on fields/times_s.
The synthetic example uses five backward Euler steps and three mechanical
solves. Of 0.0875 J input, 0.060603 J remains stored. Internal interface_J
is separate from sink_J. Cost counts system sizes and iterations, excluding
factorization fill and wall time. Ledger closure does not establish accuracy.

tensor_grid 的 interfaces 沿 axis 在第 index 个内部分格面整面分开热节点，
从 1 计数。h_W_m2K 为单位面积热阻的倒数，低坐标流向高坐标记正。
两层各厚 10 mm，导热率均为 5 W/(m K)，左端 300 K，右端输入 500 W/m²，
界面热导 1000 W/(m² K) 时两侧解析值为 301 和 301.5 K。返回的 assembly
按 bonded_nodes 将每个节点映到代表节点，共享位移，反力汇总在代表节点。
逐点初温按返回网格编号，包括追加节点。机械侧限常弹性与热胀参数、固定
自由度及可选重力，以 P1 单元平均温差加载。界面无柔度和热容。

启用任一温变定律时，每区均给参考温度、温区和上述斜率。cooling 可指定
面及接触该面的部分砖格，对流与辐射可共存。浴温、辐射环境温度、热流
倍率可按请求区间给值或各用覆盖全程的保持型记录。固定面温历程线性插值。
快照按原请求编号，requested/indices 映到联合时钟。合成例用五个后向欧拉步、
三次力学求解，输入 0.0875 J，储热约 0.060603 J。内部界面传热不计入散热。
cost 统计规模和迭代数，不含分解填充或耗时。热账闭合不能证明离散精度。

### Switch a local fan / 独立切换局部风冷

```python
from os_physics import examples, solve
case = examples.load("tensor-cooling")
case["cooling"]["tip"]["h_W_m2K"] = dict(
    source="Synthetic fan", times_s=[0, 1, 3, 4], law="hold", values=[0, 100, 0])
out = solve(case)
print(out["cost"], out["requested"]["total"]["bath_J"])
```

Use a hold log or one nonnegative h per requested interval for a
spatially uniform patch. Zero turns convection off while radiation
continues. The exported assembly accepts a list on its resolved clock.
Changing h rebuilds the bath matrix even for identical step lengths.
With report_cost enabled, operator_cost counts these builds including
the initial schedule and reports peak stored entries and CSR bytes of
the full linear conduction operator with interfaces and baths. This
excludes storage terms, nonlinear corrections, other matrices and factors.

局部均匀换热系数可用保持型记录或每个请求区间一个非负值。零关停对流，
不影响辐射。导出的 assembly 用联合时钟逐段列表。即使步长不变，换热
系数变化也会重组边界算子。开启 report_cost 后，operator_cost 给出含初次
装配的时变边界重组次数，以及含界面和散热的全线性导热矩阵最大存储项数与
CSR 字节数。未计热容项、非线性修正、其他矩阵与分解内存。

## Store temperatures while solving / 求解中分步存温

```sh
os-physics --example thermal-switches > heat.json
python -m os_physics.thermal_stream fields heat.json --source synthetic --revision demo --frame local
```

```python
from os_physics import field_store, thermal, examples
r = thermal.stream("other", examples.load("thermal-switches"),
                   frame="local", source="synthetic", revision="demo")
print(r["journal_steps"], r["temperature_K"])
print(list(field_store.blocks("other/step-000000002", "temperature_K")))
```

Use a fresh directory and the grid frame. Each committed directory holds
one temperature vector, starting at zero time. Read row.json for time_s,
and after the initial step, interval energy including optional paths and
any cooling face temperatures. The original case stays in case.json.
Interrupted runs leave a readable prefix. No grid_probes.
The Python result omits history_K, interval paths, face and grid-contact
histories. Inputs, clock, interval summaries, solver operators and current
step still occupy memory. This journal is separate from frontier_store.

目录须新建，坐标系与网格一致。初态起逐步提交温度向量，含开关插入的时刻。
每步 row.json 记录秒钟，初态之后另有分段能量、可选路径账和冷却面温度。
中断保留已写步，不支持 grid_probes。返回值省去节点温度历史、
分段路径、冷却面与网格接触历史。输入、时间轴、分段摘要、求解算子及当前步
仍占内存。此目录与批算数据库独立。

Use --budget 2 for two new intervals, then repeat the command with
--resume and the same case, frame, source and revision. In Python use
budget=2 and resume=True. Count actual intervals including inserted
switches. Zero writes only the initial state on a fresh run. Resume checks
prefix files and restores the last temperature, cumulative scalar ledgers
and original clock indices. Keep the software environment unchanged and
use a single writer. Check complete and advanced. A paused run or an
already complete journal returns a compact summary without final rates.
Factorizations count this invocation. Peak residual is null when earlier
steps lack residual records.

首次加 --budget 2，原命令去掉预算加 --resume 即可续算。按含开关的实际
区间计数，零预算只提交初态。单写者，保持输入、来源、坐标系、版本和运行
环境一致。核验已提交文件后，从末温及原始时钟下标继续，保留分段能量摘要。
complete 表示完成，advanced 为新增区间数。暂停或已完成再调用仅返回摘要，
无终点瞬时通量。分解次数仅计本次，旧步缺残差记录时峰残差为空。

### Resume a pressure-driven circuit / 压差回路续算

```sh
os-physics --example analysis/thermal_loop > loop.json
python -m os_physics.thermal_stream circuit loop.json --analysis thermal_loop --source synthetic --frame bench --revision demo --budget 1
python -m os_physics.thermal_stream circuit loop.json --analysis thermal_loop --source synthetic --frame bench --revision demo --resume --time-budget-s 30
```

Use lens_cooling.stream_loop with the same options as thermal.stream.
The case carries both clocks. Each union interval commits temperature,
signed branch flow in original branch order, accumulated energy and peak
thermal residual. After the initial record, row.json also holds the
complete local thermal and hydraulic result under step. Restore both
temperature and flow for inertance. Inspect step.cooling.residuals_K and
junction_residual_W separately. The solver retains one interval of fields
plus the inputs and clocks. Directory size grows with the full local
records. Use trusted files with one writer and unchanged solver environment.

Both stream commands accept time_budget_s in Python or --time-budget-s
on the CLI. This per-call soft limit includes startup and prefix verification
after CLI input loading. Check elapsed_s and overrun_s. A zero limit permits
initialization. An interval started before expiry may overrun without bound.

接口 lens_cooling.stream_loop 与 thermal.stream 使用相同选项。两钟并集上
逐步提交温度、按原支路顺序的有符号流量、累计能量和热残差峰值，恢复时
流量参与惯性。初态之后 row.json 的 step 保留各局部热解和水力解，另查
混合残差与温度迭代误差。内存留输入、时钟和单步场，磁盘保留完整分步记录。
保持单写、可信文件和原运行环境。两类日志的软时限均从读入命令行输入后
独立计时，含初始化和前缀校验，零秒仍可建档。已启动区间可无界超时。

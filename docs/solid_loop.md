# Cooling across nonmatching solid grids / 异网格实体与冷却回路

```python
from os_physics import solid_loop
case = solid_loop.example()
result = solid_loop.solve(**case)
print(result["bodies"]["plate"]["temperature_K"])
print(result["steps"][-1]["thermal"]["surface_W"], result["totals"])
```

The synthetic heater deposits 2 W and 1 W into two cells for one second.
An independent six-volume residual in tests/test_solid_loop.py checks every
implicit step including the flow reversal at 0.5 s. At 2 s the two cells
reach 301.172 and 300.647 K. Heat from plate to base is 0.13752 W and
from base to liquid 0.17167 W. The intervening base has thermal storage.
Input 3 J equals stored 2.21430 J plus outward transport 0.78570 J to
rounding. Check the original imbalance_J and hydraulic junction_residual_W
separately. No measurements are involved.

* Give named bodies with [thermal grid](thermal.md) and initial_K per
  cell, x fastest. Use common frame and metres, disjoint interiors, exact
  coplanarity and opposite outward faces at joints. For variable properties
  use grid.materials with conductivity and specific heat tables and density
  for every cell. For constant storage give capacity_J_m3K. Grid contacts
  and constant generation_W_m3 are available. Omit grid.faces.
* Supply fluid network initial_K and capacity_J_K, optional power_W and
  links, and times_s starting at zero. Index fluid nodes locally from zero
  in network, jackets and [cooling](lens_cavity.md). Output numbering
  starts with bodies sorted by name, adding each body's offset to its local
  indices. Add auxiliary_offset to fluid indices. The two clocks, inertia
  and single-phase mixing rules follow lens_cooling.thermal_loop.
* A face is [body, side]. Give optional window_m as two ordered corners
  along the remaining global axes in xyz order. Require full coverage of
  every window. Prescribed total power_W per load interval distributes
  by overlap area, with signed error_W equal to applied minus requested.
  Heaters add. Interfaces use the entire common footprint. Jackets use
  a whole face or window. Do not overlap jackets or interfaces on a face.
  All unspecified surface area is insulated.
* Each patch has conductance equal to area divided by the sum of half-cell
  resistances per area and resistance_m2K_W or reciprocal h_W_m2K.
  Conductivity uses cell temperature in the face normal direction. Inspect
  surfaces in interface then jacket order. Each patch_range is half open
  in patch_area_m2 and step thermal.patch_W. Positive flow goes from
  face_a to face_b or solid to fluid. The same internal links in the
  interval paths ledger start at patch_start. Count the transfer once.
* The outer relaxed iteration checks maximum unrelaxed solid temperature
  change against tolerance_K. Each trial repeats the same interval from
  the previous accepted state. Inspect solid_residuals_K, coolant iteration
  and mesh and step sensitivity. Invalid table ranges and unresolved
  iterations raise errors. No curved patches, within-cell spreading,
  tank level or phase change.

合成例首秒热源按交叠面积分为 2 W 和 1 W，0.5 秒流向反转。
独立六控制体方程逐步复核，2 秒板温约 301.172 与 300.647 K。
板到底座传热 0.13752 W，底座到液体 0.17167 W，两者之差来自底座储热。
3 J 输入中储热 2.21430 J，向外输运 0.78570 J。另查原始热账差与混合点残差。
无实测数据。

各体共用坐标系，单位米，内部不相交。按热网格给初温，x 序号最快。
可用温变多材料表及密度，或常体积热容，保留网格内热阻和常体热源。
不填 grid.faces。流体按局部零基编号给初温、热容、可选功率和连接，
热钟从零起，水力输入沿用 thermal_loop。结果各体按名称排序加 offset，
流体加 auxiliary_offset。面由体名与外法向指定。矩形窗口沿剩余全局轴按
xyz 顺序给两个角，须完全覆盖。加热器逐段给总功率，可叠加。接触面须
严格共面反向，取全部公共区域，夹套取窗口或整面，传热面不得重复占用。

每片热导为面积除以两侧半格面热阻与接触面热阻之和。夹套侧用膜系数倒数。
法向导热率按格心温度计算。先界面后夹套，patch_range 为左闭右开，
正向从 a 到 b 或从实体到液体。热路径账中相同连接从 patch_start 起，
勿重复计入。每轮均从上个已接受状态重算本步，按松弛前最大实体温差判定。
检查温度表范围、迭代残差、步长和网格。限平面矩形，不解格内扩散细节、
液位或相变。

## Resume after a pump change / 泵换向前后续算

```python
from os_physics import solid_loop
case = solid_loop.example()
case["cooling"]["branches"][0]["inertance_Pa_s2_m3"] = 2e9
args = dict(source="synthetic", revision="local")
first = solid_loop.stream("solid-run", case, budget=1, **args)
last = solid_loop.stream("solid-run", case, resume=True, **args)
print(first["times_s"], last["advanced"], last["totals"])
```

Use a new local directory and one writer. Each accepted interval stores
the combined field, signed hydraulic state, cumulative totals and complete
step report. Resume verifies the prefix and rebuilds conductances from the
saved temperatures. Keep the same inputs, source, revision and environment.
budget counts new intervals. time_budget_s is checked between intervals.
The response contains the latest fields and mappings. Read individual
step-000000001/row.json files for earlier reports. Solver iterations within
an interrupted interval are repeated.

使用新的本地目录，单写者。每个收敛区间保存温度场、带符号流量、累计热账
和整步报告。续算核验前缀，按温度重建热导。保持输入、来源、版本和环境
不变。budget 只计新增区间，实耗限制在区间之间检查。首段到 0.5 秒，
续算再推进两步。返回最新场与映射，先前报告按步读 row.json。
中断区间内的迭代会重算。

## Inclined and folded sources / 斜面与折面热源

```python
from os_physics import solid_loop
case = solid_loop.example()
case["heaters"] = [dict(body="plate", power_W=[4,0],
    vertices_m=[[0,0,.01],[.03,0,.02],[0,.01,.01]])]
r = solid_loop.solve(**case)
print(r["heaters"], r["totals"])
```

Give one triangle per heater with total signed power per thermal interval.
Its vertices must lie in the named Cartesian body, in assembly coordinates.
The solver clips each sheet against cell planes and weights by true area.
The inclined synthetic triangle sends 3 W and 1 W into separate materials.
An internal sheet coinciding with a grid plane heats the positive side.
At an exterior boundary it heats the adjacent interior. Overlapping heaters
add. Check nodes, area_m2, applied_W and error_W. This is a distributed
source on the reference geometry. It creates no new conductance, cut cell
or internal boundary. Jackets and body joints still use rectangles.

每个加热器给一个三角形和热钟各段带符号总功率。三顶点按装配坐标置于
指定实体内，沿网格面裁剪，按真实面积分配。合成斜片跨两材料分别给
3 W、1 W。与内格面重合时给坐标正侧，外边界给内侧，重叠热源叠加。
另查节点、面积、实加功率和误差。只在参考几何内加源，不切分单元或
产生新热阻和内边界。夹套和体间接头仍用矩形。

## Faceted jacket / 折面夹套

Run `os-physics --analysis solid_loop studies/faceted_jacket.json --fields surfaces,patch_nodes,steps/0/thermal/surface_W`.
Give each triangle in jackets a body and vertices_m as for a heater,
one local fluid node and effective cell-to-fluid h_W_m2K. Each clipped
piece links its two global patch_nodes by h times actual area. Positive
patch_W goes into the fluid. Include conduction to the sheet in h.
Rectangular face jackets still add the solid half-cell resistance.
Triangulate curved channels externally and check coverage and convergence.
Embedded sheets add even where overlapping. They neither remove solid
volume nor detect overlap with other surfaces.

按热片方式给夹套三角形及局部流体节点。有效换热系数含格心至片面的热阻，
裁剪后按真实面积乘热导系数连接 patch_nodes 两端，正值流入流体。
矩形夹套仍另加半格热阻。合成两折面与三格基座交叠，每格有效面积
100√1.9 mm²。曲面需自行三角化并核对加密和覆盖，重叠片叠加，
未扣除流道体积，未检测与其余面的重叠。

### Audit embedded jacket triangles / 内置夹套面审计

Set `audit_m=1e-14` in the synthetic faceted_jacket example, or choose
the plane distance tolerance in metres for your geometry. Inspect
jacket_audit by body. Each pair of triangular jackets near the same
plane is clipped in projection, reporting overlap area on the later
triangle. Cost is quadratic. Verify very small slivers and near-parallel
surfaces independently. Rectangular jackets, heaters and interfaces are
outside this audit. For a closed consistently oriented surface with
exactly matched vertex coordinates and no reported overlaps, integrate
signed volume by the divergence theorem in each cell (x fastest).
Use outward normals. A null volume means a failed prerequisite.
Check for self-intersections and reversed or nested shells separately.
No volume is removed by this diagnostic. Duplicate sheets still conduct.

在折面示例加入 audit_m，按模型尺度指定平面距离公差。逐体两两检查近共面
三角夹套，重叠面积按后一片投影平面计，极小狭片和近似平行需复核。
不含矩形夹套、热源与接头。顶点精确相等、每条有向边有唯一反向边且未报
重叠时，按散度定理分格积分有符号体积，x 最快。法向取朝外，另查自交、
嵌套、翻面。条件不足返回空值。测试四面体跨三格，体积比 19:7:1。
仅审计，未扣除实体热容或导热，重叠仍累加。

### Remove an internal channel volume / 扣除内置流道

```python
import json
from os_physics import solid_loop
case = solid_loop.example()
del case["bodies"]["plate"]
case["bodies"]["base"]["grid"]["generation_W_m3"] = 1e6
p = [[.002,.001,.001],[.026,.001,.001],[.002,.007,.001],[.002,.001,.007]]
faces = [(0,2,1),(0,1,3),(0,3,2),(1,2,3)]
case.update(interfaces=[], heaters=[], audit_m=1e-14, subtract_jackets=True,
    jackets=[dict(body="base", node=0, h_W_m2K=100,
                  vertices_m=[p[i] for i in f]) for f in faces])
with open("cut.json","w") as file:
    json.dump(case,file)
print(solid_loop.solve(**case)["jacket_audit"])
```

Run `os-physics --analysis solid_loop cut.json --fields jacket_audit,totals`.
With subtract_jackets enabled, provide one outward convex closed triangular
shell per cut body strictly inside its box. Keep facets off coincident
internal grid planes. No fully removed cells or internal faces, embedded
heaters on the cut body or automatic sizing of coolant mass. Check shell
quality and choose audit_m small relative to all features. The tolerance
also applies to convex support planes. Verify thin cuts independently.

Storage (including tabulated mass) and volumetric generation scale with
solid_fraction. Sum signed triangle projections along each column to find
blocked face area. Scale internal conductance including contact by the
remaining area fraction reported with body-local indices. The synthetic
case removes 144 mm³, leaving 92% and 98.875% conducting area and 5.712 J
input over two seconds. Each cut cell still mixes to one temperature.
Center distances and the supplied effective film coefficient stay fixed.
Check grid sensitivity, especially near thin webs and split cells.

每个切除体内用一组外法向凸闭壳三角片，严格在盒内，避免与内部网格面共面。
audit_m 同时用于凸性检查，须远小于细部。不得整格或整面挖空，切除体不接
内置片热源，冷却剂质量由调用者指定。按剩余体积分数缩减热容、表格材料质量
与体发热。逐列累加有向投影面积，按剩余面比例缩减导热，含接触热阻路径。
节点编号为体内局部编号。合成例扣除 144 立方毫米，导热面积余 92% 和
98.875%，两秒输入 5.712 J。每格仍均温，中心距和有效膜系数不变。
薄壁或分裂格须另查加密与几何误差。

### Nonconvex channels made of whole cells / 整格非凸流道

```python
import json
from os_physics import solid_loop
case = solid_loop.example()
case.update(interfaces=[], jackets=[], heaters=[])
del case["bodies"]["plate"]
case["bodies"]["base"] = dict(
    initial_K=[300]*48, grid=dict(shape=[4,4,3], spacing_m=[.01]*3,
        k_W_mK=10, capacity_J_m3K=1e6, generation_W_m3=1e6),
    fluid_cells=[dict(cells=[21,22], node=0, h_W_m2K=2000, k_W_mK=1),
                 dict(cells=[26], node=1, h_W_m2K=1000, k_W_mK=2)])
case["network"].update(initial_K=[300,298], capacity_J_K=[8,4])
case["cooling"]["branches"][0]["nodes"] = [0,1]
with open("bend.json", "x") as out:
    json.dump(case, out)
print(solid_loop.solve(**case)["bodies"]["base"]["cell_nodes"])
```

Run `os-physics --analysis solid_loop bend.json --fields totals,surfaces,bodies/base/fluid_links`.
Use solid_loop.stream as above to resume. Supply the original full Cartesian
grid with valid properties and initial values. Each distinct interior fluid
cell replaces one solid completely, dropping its heat source, storage and
solid links. Boundary cells must stay solid to enclose the channel.
Each group mixes at its local network node. Specify liquid capacity and
initial temperature once in network, including any external volume.
The branch order and pressure losses are independent inputs. Verify the
physical connections and volume per node separately.

Wall patches follow regular jackets in surfaces. wall_cells pairs a local
solid with a liquid cell. Each common face uses the solid half-cell and
1/h in series. Adjacent liquids on different nodes conduct through two
half cells using their respective k values. Inspect fluid_links by link_index
in thermal.link_W, positive from first to second. Avoid duplicating that
path in network.links. Edge or corner contact alone transfers no heat.
Do not place solid contacts on liquid cells or embedded sheets in this body.
Global temperatures pack surviving solids first, then fluid nodes.
Use cell_nodes instead of adding offset to the original local cell index.
Body temperatures retain grid order including repeated liquid readings.

The synthetic bend removes 3 mL, exposing 9 and 5 cm² to the two nodes.
At 2 s the liquid reaches 300.02105 and 298.77884 K. Input 90 J splits
into 89.33572 J stored and 0.66428 J exported. tests/test_fluid_cells.py
checks a separate dense balance at each step including reversal.
Refine the grid and check the film coefficients independently. This
staircase geometry does not relax the convex triangular shell rules.

按原笛卡尔格给全套材料及初温。流体格限互异内部格，边界保留一层实体。
逐格删除原固体储热、发热和导热连接。每组按流体局部节点混合，初温与热容
在 network 给一次，计入外部容积。支路流序、压降及实际连通性需另核。
普通夹套后追加壁面，wall_cells 逐片给体内固、液格号，半格实体热阻
串联膜热阻。异节点相邻液格按各自导热率串联两半格热阻，
fluid_links 的 link_index 指向 thermal.link_W，正向从首格到次格，
勿在 network.links 重复。仅共棱或共点不导热。液格不可用固体接触，
本体不叠加内置三角片。全局先紧排剩余实体再排液体，各体仍按原格序
含重复液温，用 cell_nodes 取全局号。可按上文逐步存档续算。

合成 L 弯挖去 3 毫升，两节点壁面分别 9、5 平方厘米。两秒末液温约
300.02105、298.77884 K。输入 90 J，储热 89.33572 J，外输 0.66428 J。
独立稠密矩阵逐步核对含换向。需另查阶梯几何误差及膜系数。原三角闭壳
仍限凸形和部分切格。

### Nonconvex triangular channels / 非凸三角流道

Set `subtract_jackets="shell"` with `audit_m` and the same triangular
jackets as in cut.json. Use one strictly interior, outward, connected
closed manifold per body. Share vertices exactly. The shell mode checks
edge pairing, vertex fans and intersections using exact rational predicates
on the represented coordinates for triangle intersections. It uses no
welding or plane tolerance. The old convex and diagnostic modes keep their
floating plane tests (#2681). Do not combine with fluid_cells or internal
sheet heaters on the same body. Avoid contacts lost entirely to the cut.

A facet on a grid plane puts heat on its outward solid side and blocks
that portion of the shared conducting face. Inspect jacket_audit for
signed_cell_m3, face_fraction_before_rounding in grid link order and
empty_cells. Remaining fractions up to 1e-12 snap to zero. Compare
removed_m3 to signed_volume_m3. Volume and face clipping still use
floating point. Empty solid cells report null in cell_nodes and
temperature_K. Use cell_nodes for packed indices. Set fluid capacity
and effective film coefficients independently. Each surviving cell
has a single temperature even across disconnected solid fragments.

With an installed package, from the checkout run

```sh
PYTHONPATH=tests python -c 'import json,test_shell_channel as s; print(json.dumps(s.bend()))' > shellbend.json
os-physics --analysis solid_loop shellbend.json --fields jacket_audit/base/empty_cells,totals
```

The synthetic L prism removes 4 mL and exposes 18 cm². Cells 31, 32
and 36 vanish. Over two seconds 142 J supplies 141.01244 J of storage
and 0.98756 J net export. The test also shears the prism while preserving
its volume and checks the changed wall area independently.

沿用 cut.json 的夹套三角输入，指定 `subtract_jackets="shell"` 和 audit_m。
每体一个严格内部、外向、连通、共顶点的闭壳。查边配对、顶点扇与相交，
三角相交按输入数值精确有理计算，无焊接或面容差。旧凸壳和仅审计模式
仍用浮点面判定，见 #2681。同体不可加 fluid_cells 或内置片热源，
不可完全切掉固体接触。共面片向外侧实体传热，并扣去共享导热面积。
按原格检查 signed_cell_m3、原导热边序的 face_fraction_before_rounding
与 empty_cells。剩余比例不超过 1e-12 归零，比较 removed_m3 与
signed_volume_m3，切格积分仍为浮点。空格温度与 cell_nodes 为空，
用 cell_nodes 取压紧后编号。液体热容和有效膜系数另给，分裂格仍均温。
上例合成 L 形棱柱挖去 4 mL，壁面积 18 cm²，删除 31、32、36 格。
两秒输入 142 J，储热 141.01244 J，净输出 0.98756 J。另核剪切变形后体积和壁面积。

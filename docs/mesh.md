# Cuboid tetrahedra · 长方体四面体网格

Run `os-physics examples/mesh.json --fields frame,node_sets,faces`.
For a synthetic uniform expansion, constrain the normal motion of each
minimum face. This permits strain while removing rigid modes.

```python
from os_physics import solve
m = solve(dict(kind="mesh", shape=[2, 1, 1], size_m=[.04, .02, .01], frame="bench"))
solid = {k: m[k] for k in ("frame", "nodes_m", "tetrahedra")}
fixed = [3*i+j for j, axis in enumerate("xyz") for i in m["node_sets"][axis+"-"]]
r = solve(dict(kind="solid", **solid, fixed=fixed,
               materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=2e-5)],
               material_ids=[0]*len(m["tetrahedra"]), delta_K=[10]*len(m["nodes_m"])))
print(r["displacement_m"][-1])  # [8e-6, 4e-6, 2e-6] m, within roundoff
```

shape counts bricks per axis. size_m gives total side lengths in metres.
origin_m defaults to the zero vector at the minimum corner of a named
right-handed Cartesian frame. Node IDs and brick IDs start at zero,
x fastest and z slowest. By default each brick contributes six consecutive positive
tetrahedra around its minimum-to-maximum diagonal. Adjacent bricks share
consistent triangulations. faces holds outward triangles using the right-hand
rule and node_sets holds sorted node IDs. Labels x-, x+, y-, y+, z-, z+
identify the six sides. For assembly use a faces entry as triangles and
a node_sets entry for observe. Recompute nodal conditions by label after
refinement. Check that the selected side still represents the intended fixture.
Choose similar brick lengths where possible and check refinement sensitivity.
Static solids use sparse factorization. Check fill and memory as grids grow.

shape 表示三向分块数，size_m 为三向总长度（米），origin_m 为具名右手系下的
最小角点，默认零向量。节点和块均从 0 编号，x 最快、z 最慢。默认每块沿最小角点至
最大角点的对角线剖分为 6 个正向四面体。faces 保存朝外的三角面，node_sets
保存排序后的边界节点。x- 表示最小 x 面，其余类推。上例对三个最小坐标面分别
约束法向位移，允许均匀自由热膨胀。网格加密后按标签重新选点，复核安装位置。
尽量采用近等边长的块并检查加密误差。实体静力求解采用稀疏分解，加密时需检查填充和内存用量。

## Symmetry planes · 镜面对称剖分

Optional mirror_axes is a string of distinct axis letters, for example
"z" or "xy". Use even brick counts on those axes. Bricks in each upper
half reverse the corresponding local diagonal component. Triangle
connectivity changes on affected exterior faces too. Regenerate the face
lists for applied loads and contact. Node coordinates and numbering stay
fixed. Neighboring bricks agree on tangential flips, preserving conformity.
Use this option to match reflection planes of a geometry or diagnose
orientation bias. It applies no kinematic constraints. Empty string
preserves the original diagonal. Check [plate study](spatial_budget.md)
for residual sensitivity to the displacement basis.

可选 mirror_axes 如 "z" 或 "xy"，指定轴的砖格数须为偶数。各轴上半区
反转相应局部对角线分量，相邻格在共面切向保持一致。节点位置与编号不变，
外表面三角形可能改变，载荷和接触需使用新面表。此选项仅改变剖分，不施加
位移约束。空字符串保留原剖分。宜用独立对称工况检查，仍需核对单元阶次。

## Annular spacers · 环形隔圈

```sh
os-physics examples/annulus.json --fields node_sets,volume_m3,circular_volume_m3
python benchmarks/spacer.py
python benchmarks/spacer.py --emit 2 12 | os-physics - --fields metadata/volume_ratio,balance_W
```

Use kind annulus for a full hollow cylinder about +z. origin_m is the
bottom center. shape counts radial, angular (at least three), then axial
intervals, with radius the fastest node index. start_rad locates the first
ray from +x toward +y. The final sector connects to the initial nodes.
Use inner, outer, z- and z+ in faces and node_sets. Radii describe vertices.
Straight facets approximate both walls. volume_m3 uses actual tetrahedra,
circular_volume_m3 the ideal dimensions. Check angular and radial resolution
separately. No curved elements or automatic adaptation.

For the synthetic 10 to 20 mm spacer, height 5 mm, k = 10 W/(m K), insulated
ends and 310/300 K walls, the cylindrical reference 2πkhΔT/log(ro/ri)
gives 4.532360 W. Cold-end power at (radial, angular) counts (2,12),
(8,12), (2,48), (8,48) is 4.688966, 4.642070, 4.587907, 4.542016 W.
Energy balance alone cannot assess geometry or temperature error.

annulus 绕 +z 生成整周空心圆柱，origin_m 是底面中心。shape 依次为径向、
周向（至少三段）、轴向分段，径向编号最快。start_rad 从 +x 朝 +y 计弧度，
末段连接首段节点。faces 和 node_sets 用 inner、outer、z-、z+。半径指顶点，
内外壁均为平面片。volume_m3 是实体离散体积，circular_volume_m3 是理想体积。
上例内外径向坐标 10、20 mm，厚 5 mm，端面绝热，壁温 310、300 K，导热率
10 W/(m K)，圆柱解析热流 4.532360 W。上列四组冷端热流分别检查径向和周向
误差。热平衡不能代替几何与温度误差检验。

## Import tagged Gmsh solids · 导入带标签的 Gmsh 实体

```sh
python -m os_physics.gmsh examples/coupon.msh --frame bench --length-m .001
python benchmarks/import_coupon.py | os-physics - --fields metadata,reaction_N
```

Call `os_physics.gmsh.read(text, frame, length_m)` with metres per input
length unit and a shared right-handed coordinate system. No rotation or
unit inference. See the [Gmsh MSH 2.2 format](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format-version-2-_0028Legacy_0029).
Export ASCII 2.2 with exactly MeshFormat, PhysicalNames, Nodes and Elements.
Use positive linear tetrahedra, optional linear exterior triangles, one
physical tag and optionally one geometrical tag per element. Name every
physical group uniquely. All declared groups and nodes must be used.
Higher order, partitions, internal labelled interfaces and field data are
outside this reader. Check for global overlaps and unintended free surfaces
separately. The reader checks local incidence and orientation.

Indices follow file order, starting at zero. node_tags and cell_tags
preserve original IDs. Rebuild material_ids from cell_regions by name.
Inspect region_counts, node_sets and unlabelled_faces before assigning
loads. Labelled faces are oriented outward. Untagged exterior faces have
no automatic conditions. The [synthetic example](../benchmarks/import_coupon.py)
applies 100 kPa to a sloping triangle on a 10 mm tetrahedron. Reactions
sum to (5,5,5) N. Optional meshio independently reads the same fixture
in tests/test_gmsh.py.

输入坐标每单位对应的米数及公共右手系名称，程序不推测单位或旋转坐标。
仅支持上述四段 ASCII MSH 2.2 文本、正向线性四面体和可选外表面三角形。
每单元给物理标签和可选几何标签，各物理组名称须唯一且被使用，节点不得闲置。
不支持高阶、分区、带标签的内界面及场数据。检查局部邻接及朝向，全局重叠和
意外自由面仍需另查。节点与体单元从零按文件顺序编号，原编号保存在 node_tags
和 cell_tags。按 cell_regions 名称重建材料映射。施加载荷前核对分区计数、节点集
及未标记外面数，命名面已调为外向。合成 10 mm 四面体斜面施压 100 kPa，支反力
和 (5,5,5) N。可选 meshio 独立复读同一试件。

### Check placement after remeshing · 重建后复核定位

```sh
python -m os_physics.gmsh examples/coupon.msh --frame bench --length-m .001 --registration studies/coupon_registration.json
```

Supply placement and expected as optional read keywords or in the registration
JSON. Each axes row gives one local unit axis in the target frame, in xyz
order. Map a row position by (length_m × local) @ axes + origin_m. Only
right-handed rigid placements are accepted. Inputs for downstream loads,
constraints and material axes must already be in the target frame. Each
named patch reports area, area-weighted centroid and the integral of the
outward unit normal. Multiply the latter by negative uniform pressure for
net force. For selected names require area and centroid, optionally the
oriented area vector. Tolerances are absolute in m and m² and use Euclidean
distance for vectors. Equal moments can hide different shapes. Compare
triangles when footprint details matter.

可将 placement 和 expected 作为 read 关键字或定位 JSON 输入。axes 各行依次
给出局部 xyz 单位轴在目标系的分量，按上式先换单位再旋转平移。只接受右手刚性
定位。载荷、约束和材料轴仍须自行按目标系给出。各面组输出面积、面积形心及外法向
面积积分。后者乘负均布压力即合力。所选名称须核对面积和形心，可另核对有向面积。
容差用 m 和 m²，向量按欧氏距离判断。相同积分量仍可能对应不同轮廓，必要时逐面核对。

### Assemble separately meshed contact pairs · 独立网格双体接触

```sh
python benchmarks/import_pads.py | os-physics --analysis import_contact - --fields result/history/0/resultants,result/history/0/balance_W
```

Use `os_physics.project.run(request, "import_contact")`. Each named body
supplies mesh (read keywords including inline text, excluding the shared
frame), fixed_axes by surface and optional fixed_K by surface. Index materials
by physical volume name across all bodies. Material properties and constraints
are in the target frame. For pairs, label a and b by [body, surface] and
supply the [nonmatching contact law](surface_contact.md). Optional steady
thermal needs reference_K and conductivity_W_mK by material. Without stages the initial
equilibrium uses the given preloads without extra nodal loads or heating.
Each body needs independent restraints and a valid heat path if coupled.
The returned case replays through solve and accepts further steps. In
case.metadata.bodies add node_offset or cell_offset to that body's local
zero-based indices. Coincident nodes from different bodies remain distinct.

The synthetic two-pad fixture uses the same local mesh twice. Rotating one
body by π about z and translating it crosses the two interface diagonals.
Four clipped triangles transmit 10 N and 1 W. Changing the translation
requires checking the intersection again. Do not assume global clearance
or accurate local peak stress from the interface balance.

各实体在 mesh 内给出 read 所需参数及内嵌网格文本，公共 frame 在顶层给定。
fixed_axes 与可选 fixed_K 按面组名，材料按体组名，全用目标系。pairs 的 a、b
各为 [实体名, 面组名]，配合非匹配接触定律。可选稳态 thermal 给参考温度与按
材料名的导热率。省略 stages 时首步仅预载，每个零件均需独立约束，热耦合时须有散热路径。
输出 case 可用 solve 复算并增补后续步。各体局部索引加 metadata.bodies 下的
node_offset、cell_offset 得全局索引，重合节点不合并。合成例将第二件绕 z 转
半周再平移，界面对角线交叉，四个裁剪三角形传递 10 N、1 W。移动后需重新核对
交集，界面平衡不能证明全局无穿透或局部应力精度。

### Staged clamping · 分步夹紧

```sh
os-physics --example analysis/import_contact > clamp.json
os-physics --analysis import_contact clamp.json --fields reactions,result/history/0/resultants/0/mean_relative_m
```

Use `import_contact` as a workflow analysis or edit its optional ordered
`stages`. Each stage takes absolute `moves` and additive `loads` in the
shared frame. Omitted inputs reset to zero each step, friction history
persists. Example stage with a support shift and a total force spread
as uniform vector traction over a named face group:

```json
{"moves":[{"face":["cold","mount"],"translation_m":[-0.000003,0,0]}],
 "loads":[{"face":["hot","joint"],"force_N":[2,0,0]}]}
```

Move only axes in fixed_axes. Shared DOFs need consistent prescriptions.
For each stage, reactions sums constrained DOFs once per body, moments
about the frame origin on undeformed geometry. mean_relative_m averages
first minus second displacement over the whole paired area including
open samples. The synthetic example closes 3 µm across two pads and
one interface, each 10 MN/m, giving 10 N and 1 µm at the interface.
It then slides and opens. This models displacement-controlled clamping.
It does not resolve bolt threads or torque.

工作流可调用 import_contact。可选 stages 逐步指定公共系绝对位移 moves 和
按面组面积均布的合力 loads，步内力可叠加。省略项逐步归零，摩擦历史保留。
只可移动 fixed_axes 中的方向，共用自由度指定值须一致。reactions 逐步按实体汇总
约束反力，不重复计数，力矩按原几何相对坐标原点计算。mean_relative_m 是配对
面积上第一面减第二面的平均位移差，含分离区。合成例两个垫片与一个界面各
10 MN/m，闭合 3 µm 得到 10 N 和界面相对位移 1 µm，随后滑移和分离。
此处是位移控制夹紧，未建模螺纹或扭矩。

### Guided supports after registration · 配准后的具名导向约束

```sh
python benchmarks/registered_support.py | os-physics - --fields roller_resultants
```

Use os_physics.gmsh.solid_case(mesh, materials, supports, pressure_Pa, source,
order=1) with the result of read. Supply material data in the target frame
by volume name, inward pressure by face name and a list of constraints.
Each names a patch, a normal, its frame (local or target) and optional
travel_m. Placement rotates local directions without translating them.
See [guided motion](solid.md) for the bilateral model. Use independent
directions for a clamp. Quadratic supports reject edges joining two selected
vertices outside the named triangles. Check metadata.roller_patches for
result order. On the rotated synthetic coupon, 100 kPa yields net support
[−5,5,5] N and moment [−0.5,−2,1.5] N m about the bench origin for both
orders. This checks integrated balance only.

将 read 结果交给 solid_case，材料按体组名在目标系指定，内向压力按面名给 Pa。
各支承给 patch、normal、方向所在 frame 和可选 travel_m，局部方向只旋转。
夹持需给独立方向。二次支承若选中组外边的两端则拒绝转换。反力顺序见
metadata.roller_patches。合成试件旋转后加 100 kPa，两个阶次总支反力均为
[−5,5,5] N，相对台架原点的矩为 [−0.5,−2,1.5] N m，仅验证整体平衡。

### Registered elastic supports / 定位后的弹性支承

```sh
python benchmarks/registered_support.py --gap-m 1e-9 | os-physics - --fields stop_resultants,roller_resultants
```

In `gmsh.solid_case` a support with `stiffness_N_m3` selects a
[fixed elastic support](solid.md#elastic-guides-and-clearance--弹性导向与间隙限位)
on the actual tagged triangles. Specify patch, normal and frame just
as for a rigid guide. Optional gap_m activates unilateral behavior,
subdivisions refines integration, and travel_m is unsupported here.
Translation does not rotate or scale the normal. All gaps use metres
even when mesh coordinates use millimetres. The patch order for each
support type is stored separately in metadata.

The synthetic pressure coupon uses local (−1,−1,−1) mapping to bench
(1,−1,−1). With two subdivisions the P2 stop takes 4.843 N. Together
with the clamp guides this recovers (−5,5,5) N and (−0.5,−2,1.5) N m
about the bench origin. This one-cell equilibrium check cannot resolve
a continuum contact area or load distribution.

导入后在支承中给出 `stiffness_N_m3` 即按网格面标签施加固定弹性支承。
与刚性导轨一样指定面组、方向和坐标系。可给 `gap_m` 启用单边接触，
用 `subdivisions` 细化，不支持移动基准。间隙始终用米，方向只旋转。
元数据分别记录各类支承的面组顺序。合成试件二阶两级积分时限位承担
4.843 N，与夹具合计 (−5,5,5) N，关于台架原点合矩 (−0.5,−2,1.5) N m。
单单元仅核验平衡，不能据此判断接触面积或载荷分布精度。

### Check footprint spread / 核对面组分布

Each patch reports `covariance_m2`, the uniform area mean of
(x − centroid)(x − centroid)ᵀ in the target frame. The three edge
midpoints integrate these quadratics exactly on each flat triangle.
In a registration file add both `covariance_m2` and
`covariance_tolerance_m2` to an expected patch to limit the Frobenius
norm of the difference in m². For instance a centered 2 × 1 mm pad
parallel to xy has diagonal (4, 1, 0) × 10⁻⁶ / 12 m². Swapping the
width and height preserves area, centroid and net pressure force
but swaps the first two entries. Matching second moments still
allows different holes and boundaries.

每组输出目标系中以形心为原点、按面积平均的二阶矩矩阵
`covariance_m2`。平面三角形三边中点等权积分对二次函数精确。
在 expected 对应面组同时给出该矩阵与 `covariance_tolerance_m2`，
按差矩阵的 Frobenius 范数核对，单位 m²。平行 xy 的 2 × 1 毫米
矩形对角项为 (4, 1, 0) × 10⁻⁶ / 12 m²，交换长宽后面积、形心和
均布压力合力不变，前两项互换。相同二阶矩仍不能保证孔洞或边界一致。

```sh
PYTHONPATH=.:tests python -m unittest test_patch_covariance test_gmsh test_import_contact
```

### Compare the actual footprint / 复核实际面域

```sh
python -m os_physics.gmsh examples/coupon.msh --frame bench --length-m .001 > ../registered.json
python -m os_physics.gmsh examples/coupon.msh --frame bench --length-m .001 --compare ../registered.json --patch clamp
```

Save the first output to a fresh file. Substitute the rebuilt MSH on the
second line. Register both into the same frame before comparison. The two
planar surface groups must have the same outward orientation. Triangle
clipping reports common and one-sided areas in m². The face lists index
each group from zero. `within` requires every triangle on both sides to
meet the missing-area fraction tolerance (default 1e−10). CLI success
alone says only that the comparison ran. Noncoplanar geometry beyond the
distance tolerance is unsupported.

In Python use `gmsh.compare_patch(reference, rebuilt, "clamp", flux_W_m2=flux)`
on two read results. Supply a signed linear heat flux in reference node
order, including unused nodes. Pair rebuilt_node_tags with rebuilt_power_W
to apply integrated loads on the common area only. uncovered_W can cancel.
uncovered_bound_W integrates interpolated nodal magnitudes on the missed
reference area. No redistribution to newly exposed areas occurs. Moving
the synthetic clamp 5 mm along x retains ¼ of its area and 50 µW out of
200 µW at uniform 4 W/m².

首行保存到新文件，次行换成重建的网格。两组面需在同一坐标系中共面且外向
一致。逐三角形裁剪给出公共与各自独有面积，面号按组内从零计。
两侧每个三角形的漏覆盖比例均在容差内才有 within 为真，命令成功只代表
完成比较。平面距离超差时不支持。Python 可按原网格节点顺序给出有符号
线性热流密度，含未使用节点。按 rebuilt_node_tags 配对读取 rebuilt_power_W，
仅对公共区域积分。漏失净功率可相消，另给节点绝对值插值的漏失上界，
不向新增区域摊派。合成夹持面沿 x 移动 5 毫米后仅覆盖四分之一，均布
4 W/m² 的 200 微瓦仅保留 50 微瓦。

### Transfer nonuniform loads / 传递非均匀面载荷

Use the saved reference above. Replace the MSH argument with the new mesh.

```sh
python -m os_physics.gmsh examples/coupon.msh --frame bench --length-m .001 --compare ../registered.json --patch clamp --loads studies/coupon_loads.json
```

Pass either or both fields as keywords to compare_patch or in the loads file.
traction_Pa is a P1 xyz vector in the registered frame per reference mesh node.
Positive components act along positive axes. Pair rebuilt_loads_N with
rebuilt_node_tags. Moments use the frame origin. The reference integral uses
the full projected triangles. The uncovered moment subtracts the common
integral on the original surface. The balance fields check only the common
part, including any moment change due to tolerated out-of-plane offsets.
A zero missed force can hide a lost couple. The force bound integrates
interpolated nodal vector norms. Translating this synthetic mesh by +5 mm
in x keeps half of the 200 µW and 0.2 N ramps on one quarter of the area.

可在文件中或用 Python 同名关键字给出一个或两个场。traction_Pa 按原网格
节点顺序给出配准坐标系下的线性面力矢量，正号沿正轴。重建节点力按标签
对应，力矩绕坐标原点。原载荷在完整投影三角形上积分，减去原面公共区域
力矩得到漏失力矩。平衡残差只核对公共部分，含容许离面偏差造成的力矩变化。
漏失合力为零仍可能漏失力偶，力的上界按节点模长插值积分。合成网格沿 x
正向平移 5 毫米，四分之一面积保留了线性分布的 200 微瓦与 0.2 牛各一半。

### Loads across a fold / 折面载荷

```sh
python -m benchmarks.remesh_panels
python -m benchmarks.remesh_panels --emit 2 2 | python -m os_physics - --fields balance_W,structure/residual_N
```

Use `os_physics.gmsh.transfer_panels(reference, rebuilt, panels, quadratic=True)`
for named planar faces in a common frame. Each panel supplies its own
`traction_Pa` and/or inward `flux_W_m2` on the full reference node list.
Use disjoint face sets on conforming boundaries. Repeated triangles are
rejected, geometrical aliases with different connectivity across labels
are the caller's responsibility. Insert `structure_loads` into the rebuilt
structure and `additional_sources` into the assembly. Forces add on shared
corners and edges, while signed heat remains separate per panel. Partial
coverage raises unless `require_full=False`. Inspect every coverage record
before using clipped loads. This does not project onto a changed curvature.

合成例将六个面各自的 3×3 网格传至 2×2 或 4×4。各同名面须共面、同向，
同一坐标系下按原网格全节点分别给出面力或向内热流。不同面可在折边跳变，
角点和二次边力累加，热源分开保留。调用者应确保各面域内部互不重叠，
跨组只查重同节点三角形。默认拒绝缺面，允许裁剪后须逐面查 coverage。
不适用于曲率变化。导热率 10 W/(m K)，仅原点固定 300 K，解析梯度
G=(1000,−500,250) K/m。热位移为 α[(G·x)x−G|x|²/2] 加刚体转动，
再叠加主应力 (2,−1,0) MPa 的均匀弹性应变。总功率为零，热流一阶矩
为 (.01,−.005,.0025) W m。两档二次解重心应力分量最大误差均小于
3e−7 Pa，限此多项式对照。

### Rebuild from two MSH files / 从两份网格重建并复算

```sh
python benchmarks/import_loads.py | os-physics --analysis import_loads - --fields controls/mount/within,coverage/joint/within,result/temperature_K
```

Supply reference and rebuilt MSH text, length_m and optional placement or
expected geometry as for gmsh.read, sharing one frame. Supply panel values
in reference node order in that frame. Set materials and conductivity by
rebuilt volume name. Give fixed_axes (0,1,2), fixed_K and observe by surface
name. Each named plane used for a constraint or observation must retain its
footprint, even if require_full is false for loads. Quadratic constraints
apply only to edges in the selected surface triangles. The result includes
the generated assembly case, full solution, panel coverage and control
audits. Replay the analysis to check both registrations and the transfer.
The observation node set can change under refinement even with full coverage.

合成垫块两端的对角线换向。reference、rebuilt 均含原始 MSH 文本、
单位比例及可选定位或期望几何。面载荷按原节点顺序在公共坐标系给定。
材料及导热率按新网格体组指定，约束轴、定温及观测按面组指定。
即使允许裁剪载荷，也要求各约束和观测面完整覆盖。二次约束只加在
所选面真实边上。面积相同不保证观测节点相同。示例总热流为零，
温度仍为 298.558 至 301.154 K。保存分析可复核两次注册、面载荷、
约束覆盖、生成的装配输入及完整场。

### Pulses on rebuilt panels / 重建面上的热脉冲

```sh
python benchmarks/import_loads.py --steps 1 | os-physics --analysis import_loads - --fields result/history_K,continuous/lumped,continuous/consistent
```

The optional pulse object supplies times_s starting at zero, capacity_J_m3K
per rebuilt region and nonnegative power_scale per heated panel per interval.
Initial and thermostat temperatures equal reference_K. Traction stays fixed.
The assembly returns backward Euler temperatures and quasi-static mechanical
snapshots at all knots. Set compare_capacity to true on small systems for
two additional thermal histories. Dense generalized eigensolves use either
the lumped capacity or cv·V·(I+11ᵀ)/20 on each linear tetrahedron **before**
eliminating thermostat rows and columns. For each mode q′+λq=p, integrate
constant p analytically, including the interval mean and the λ→0 limit.
These thermal references do not replace the assembly's mechanical snapshots.
A consistent capacity need not preserve positivity of a temperature rise.

可选 pulse 给出从零开始的时间序列、各体组热容以及每个加热面的逐段
非负功率倍率。初温和恒温面均为 reference_K，面力不变。装配解保留
后向欧拉各时刻温场和准静态力学快照。小模型可开启 compare_capacity，
另用稠密广义特征分解，分别按集中和一致热容解析推进各模态并求区间
均温。先装配热容再消去定温自由度。一致热容不保证温升非负。合成例
加热和停热各 0.1 秒。每段取 1、4、16 步，节点索引 1 的关断温升
分别为 .092612、.095200、.095879 K。集中热容连续时间参考 .096109 K，
一致热容 .284875 K。不能用缩步差替代热容离散或空间误差。

### Panel alarms / 面域超温

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/import_loads.py --steps 1 | os-physics --analysis import_loads - --fields continuous/lumped/observation,continuous/consistent/observation
python -m benchmarks.panel_alarm --divisions 1 2 3 4 6
```

With compare_capacity enabled, observation reports the area average over
the registered observe triangles, giving each corner one third of its
triangle area. An optional pulse.alarm sets threshold_K, resolution_s,
allowance_K (default zero) and max_panels (default 4096 per forcing interval).
For fixed forcing each modal derivative is a constant times exp(−λt).
Sum the minima and maxima of individual increments over each time panel,
then widen by the supplied temperature allowance. Bisect undecided panels.
duration_s encloses time strictly above threshold. unresolved_local_s uses
seconds from each interval start. Resolution limits individual subdivisions,
not the total ambiguity. Conditional on the discrete model in exact arithmetic.
The example assumes 1e−10 K margin without proving a roundoff bound.

面平均按每个三角形面积的三分之一分配给各顶点。每段恒定热流下，
各模态增量单调，逐项取两端最小和最大值，再求和并向两侧加 allowance_K。
未能判断的时间段二分至分辨率或预算限制，保留相对该段起点的未决时段，
累计严格超过门槛的时长上下限。只在离散模型精确算术下成立，不保证总宽度
小于单格分辨率。示例假设温度余量 1e−10 K，未证明舍入界。

For the signed linear pulse, reflection about y=5 mm reverses the temperature
rise by uniqueness, so the exact whole-face average stays at 300 K.
At 300.03 K the unmirrored n=1 mesh reports 0 / 145.145 ms hot with
lumped / consistent capacity. At n=4 this changes to 61.967 / 36.751 ms.
At n=6 both give zero. Mirroring at n=2,4,6 gives zero in every case,
despite a local nodal span exceeding 2 K at n=6.

有符号热流关于 y=5 mm 反对称，反射后温升反号，由唯一性可知整面均温
恒为 300 K。门槛 300.03 K 时普通剖分 n=1 集中与一致热容分别报
0 / 145.145 ms，n=4 变为 61.967 / 36.751 ms，n=6 均为零。
镜像剖分 n=2、4、6 均为零，n=6 关断时局部节点温差仍超过 2 K。

### A thermometer crossing element boundaries / 跨单元的条带温度计

```sh
python -m benchmarks.panel_strip --divisions 1 2 4 6 --modes 256
```

Supply pulse.sensor with nodes_m in the registered frame and outward
triangles in faces. With compare_capacity enabled, the thermal observation
uses exact P1 area weights over this footprint. Inspect sensor_weights in
rebuilt node order. A sensor extending beyond the observe group fails its
coverage check even when clipped loads are allowed. The mechanical pose
still uses the observe group.

Independent continuum control for the 10 mm cube of side L, conductivity
k=10 W/(m K), capacity c=1 MJ/(m³ K). The x=0 thermostat stays at 300 K.
Apply inward flux g(y−L/2), g=2e6 W/m³ at x=L. Other sides are insulated.
For a step, expand the flux in cos(mπy/L). Only odd m contribute, with
coefficient −4gL/(mπ)². Multiply by the strip mean of the cosine and the
steady surface impedance L tanh(mπ)/(kmπ), subtracting the transient
impedance

```text
2L/(kπ²) Σ[n≥0] exp(−βD)/D,   D=(n+1/2)²+m²,   β=π²kt/(cL²).
```

The sine modes in x vanish at the thermostat and have zero derivative at
the loaded face. The axial tail from n=N is bounded by the steady impedance
times exp(−β(N+1/2)²), since the full positive series equals that impedance
at zero time. For fractional strip width w the cosine average is at most
2/(mπw) in magnitude. Summing the m⁻⁴ bound past N gives
8|g|L²/(3kπ⁴wN³). Add both step allowances after switch-off.

On the warm half the step derivative is positive and decreasing. It factors
into a positive decreasing axial exponential sum and the transverse heat
evolution of the flux. The latter is nonnegative by reflection and the
maximum principle. The initial linear profile is a supersolution with zero
midpoint value and positive outward derivative at the insulated end.
Order preservation therefore makes its evolution decreasing. A rectangular
pulse rises then falls on this half. Bisect each crossing, keeping the
remaining bracket if a series allowance straddles the requested level.
These tail estimates assume exact arithmetic.

pulse.sensor 给出公共坐标系下的 nodes_m 和外向三角形 faces。在
compare_capacity 模式下按交集积分温度，sensor_weights 按重建网格节点
排序。即使载荷允许裁剪，测区仍须完整覆盖。机械位姿继续使用 observe。
独立对照在横向作余弦展开，轴向用半整数正弦模态。按上式分别约束
两方向截断，关断后叠加两步误差。反对称热流在暖半侧的横向热演化
非负且递减，轴向阶跃导数为正指数和，故脉冲开启时升温、关闭后降温。
二分若被级数余量阻挡则保留括区，不含浮点误差。

条带覆盖 y=5.5–9.5 mm 及整个 z 宽度。100 ms 时解析温升
.55619285 K，截断余量小于 8.16e−8 K。200 ms 内超过 300.5 K 的
时长在 [20.92094,20.92171] ms。n=6 普通和镜像网格一致热容只报
9.527 和 9.421 ms，集中热容均为零。整面平均恢复对称后，局部读数
仍可能漏报。

### Concentrate layers near a heater / 热源附近加密

```sh
echo '{"kind":"mesh","frame":"bench","shape":[3,1,1],"size_m":[0.01,0.01,0.01],"axis_fractions":{"x":[0,0.5,0.9,1]}}' | os-physics - --fields nodes_m
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_grading
python -m benchmarks.panel_grading --normal 8 16 --transverse 8 16 --depth 1 --powers 2
python -m benchmarks.panel_grading --normal 8 --transverse 8 --depth 4 --powers 2
```

Optional axis_fractions maps x, y or z to strictly increasing coordinates
from 0 to 1 including both ends. Give one more coordinate than the number
of bricks in that direction. Unspecified axes remain uniform. On a reflected
axis coordinates must be symmetric about 1/2. Check element aspect ratios
and conditioning separately.

In the strip study, the physical x,y,z counts are normal, transverse and
depth. After registration the local mesh shape is normal, depth, transverse.
Use x/L=1−(1−i/n)^p with p=1 or 2, mirroring across the transverse midpoint.
At 8×8×2, the change from uniform to graded alters the predicted hot duration
from 0.406 to 13.858 ms with lumped capacity and 16.500 to 18.302 ms
with consistent capacity. At 16×16×1 with p=2 the results are 19.420 and
20.442 ms. Both still miss the continuum value near 20.921 ms.

axis_fractions 按轴给出从 0 到 1 的严格递增坐标，含首尾，长度比该轴
分段数多一。未指定轴保持均匀，镜像轴坐标须关于 1/2 对称。需另查单元
长宽比和病态性。条带算例按物理 x、y、z 分别给出法向、横向、深度，
注册前 shape 后两项互换。相同 8×8×2 预算下，法向从均匀改为二次
加密，集中热容超温从 .406 增至 13.858 ms，一致热容从 16.500 增至
18.302 ms。16×16×1 二次加密后分别为 19.420 和 20.442 ms，仍低于
连续体约 20.921 ms。不能由这些样本推出通用误差界。

### Independent quadratic strip reference / 独立二次条带对照

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_tensor --divisions 4 8 16 32 64
python -m benchmarks.panel_tensor --divisions 32 64 --exponent 1
```

For the same z-invariant problem, separate the x and y finite elements.
Use exact consistent 1D mass and stiffness matrices, zero temperature rise
at x=0 and natural boundaries elsewhere. Diagonalize each generalized
eigenproblem on the unit interval. A mode pair has rate
k(λx+λy)/(cL²). Project the linear flux with the y mass matrix. Both
the flux and the detector evaluate the x mode at x=L. Integrate the
linear or quadratic y basis over each intersection with the sensor.
Propagate modal amplitudes analytically on each constant-power interval.
Only the time subdivision and conditional duration accounting are shared
with the tetrahedral study. A small full matrix exponential checks both
endpoint fields at the gauge.

相同 z 不变问题只需两个方向的一维广义特征分解。横向用一致质量矩阵
投影热流，在测区交集积分一次或二次基函数。轴向在加热面求模态值，
各模态对按上式衰减。小规模用完整矩阵指数对照。时长判定沿用模态增量
细分法，假定 1e−10 K 余量。下表为二次法向加密下超过 300.5 K 的
合成时长，单位 ms。连续体 512 项截断参考为 [20.921295,20.921326] ms。

| Elements per axis / 每轴单元数 | Q1 (ms) | Q2 (ms) |
|---|---:|---:|
| 4 | 11.11837 | 20.93222 |
| 8 | 18.71997 | 20.99810 |
| 16 | 20.50742 | 20.92304 |
| 32 | 20.81228 | 20.92167 |
| 64 | 20.89352 | 20.92131 |

The Q2 error grows from 4 to 8 before falling. At 64 uniform elements
it still gives 20.91790 ms. Agreement on the graded grid does not bound
space or roundoff errors. 由 4 加到 8 时二次解偏差增大，均匀 64 单元仍为
20.91790 ms。加密网格上的吻合不足以界定空间及舍入误差。

### Convective face and finite probe / 面散热与探头响应

For `import_loads`, set optional `pulse.surface_h_W_m2K` to a positive
constant to cool the entire registered observation face to the reference
bath. Both the stepped assembly and continuous calculation include the
consistent surface matrix. With `compare_capacity=true`, positive
`pulse.probe_tau_s` also reports a passive first-order readout under
each continuous observation's `probe`. It starts at reference temperature
and obeys τ dp/dt = T_sensor − p across all intervals. The mean follows
by integrating this balance. The alarm encloses the filtered monotone
modal increments separately, including the mismatch at each restart.
It need not peak at switch-off. Bounds exclude floating point error.
The probe draws no heat. It does not alter the stepped solution.

在 import_loads 的 pulse 内给正数 surface_h_W_m2K，整个注册观测面
向参考温度热浴散热，时间步进和连续模态两边都装配一致面矩阵。
开启 compare_capacity 后还可给正数 probe_tau_s。连续观测下的 probe
从参考温度起按一阶低通响应，分段延续，均值由响应方程积分得到。
超温区间按各模态及起始示值差分别包围，关断后仍可能升温。
不计浮点误差，探头无热负载。下例用合成输入复算。

```sh
python benchmarks/import_loads.py --steps 1 | python -c 'import json,sys; d=json.load(sys.stdin); d["pulse"].update(surface_h_W_m2K=1000,probe_tau_s=.005); print(json.dumps(d))' | os-physics --analysis import_loads - --fields continuous/consistent/observation
```

### Can a probe peak after shutdown? / 停热后还会报警吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_robin --spectrum 128 256 --quadratic 8 16 32 64 --registered 4 8 16
python -m benchmarks.panel_robin --threshold .49915 --spectrum 256 512 --quadratic 32 64 --registered
```

Keep the signed pulse and strip above. Add h = 1000 W/(m² K) at x=L
and a 5 ms passive probe. In dimensionless x, the sine roots satisfy
u cos u + Bi sin u = 0 with Bi=hL/k. For each transverse cosine with
frequency y, the exact static surface impedance is L/k divided by
Bi+y coth y. Replace omitted positive axial step responses by this
static remainder and filter it. Each missing exponential contributes
at most its amplitude times min(1,1/(τ r_min)), by bounding the probe
kernel by 1/τ. Use the previous transverse bound (convection only
reduces each static impedance). Sum both errors after shutdown. Split
the signed on/off steps into monotone terms to bracket time, including
unresolved intervals. All tail estimates exclude roundoff.

The synthetic 0.45 K rise gives 24.942–24.967 ms at 256 modes per
axis (odd transverse indices only), about 24.955 ms with 64 quadratic
elements per axis, and 23.477 / 24.493 ms with lumped / consistent
capacity on 16×16×1 mirrored tetrahedral subdivisions. At 0.49915 K
the 64-element probe is below threshold at shutdown yet exceeds it for
88–89 µs later. The 256-mode bracket still includes zero.

沿用条带及正负热流，在受热面增加对流，探头时间常数 5 ms。
按正弦根和横向余弦分别展开，轴向余项以稳态阻抗补偿，漏掉的指数衰减
按最慢遗漏速率和探头核上界计入。停热后两项误差相加，不含舍入。
合成升温门槛 0.45 K 时，256 项给 24.942–24.967 ms，独立二阶 64 格
约 24.955 ms，镜像四面体 16×16×1 集中和一致热容为 23.477 和
24.493 ms。门槛改为 0.49915 K，二阶 64 格关断时尚未报警，随后却超温
88–89 微秒，256 项对照仍不能排除零时长。未实测或给出空间误差界。

At 512 modes the delayed event is resolved to 67–104 µs.
提高到 512 项后，延迟事件时长落在 67–104 微秒。

### Does a bead change the reading? / 探头吸热会改变读数吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_bead --divisions 4 8 16
python -m benchmarks.panel_bead --divisions 8 --lead .01
python -m benchmarks.panel_bead --divisions 4 --h 10000 --emit | os-physics --analysis import_loads - --fields loaded/consistent/observation
```

With an explicit sensor and capacity comparison, add `pulse.loaded_probe`
with positive `capacity_J_K`, positive `contact_W_m2K` and optional
nonnegative `lead_W_K` to the reference bath. The separate `loaded`
solution appends an isothermal bead to each solid temperature vector.
Its observation is the bead itself. Each interval reports the mean
contact surface temperature, heat into the bead, lead loss, storage
and residual in joules. Integrate h(T(x)−p) locally over the clipped
sensor, retaining the full triangle mass matrix. The corresponding
quadratic form is the integral of h(T(x)−p)². Background convection
still acts under the bead. No mechanical load or radiation is included.
`result` and `continuous` keep the unloaded controls.

At fixed 5 ms time constant C/(hA+G_lead), no lead loss and consistent
solid capacity, increasing h from 1000 to 10000 W/(m² K) changes the
synthetic 300.45 K alarm from 23.658 to 16.189 ms at 16×16×1.
The unloaded filter gives 24.493 ms. At 4×4×1 the higher h misses
the alarm entirely. This comparison varies C with h. It does not
establish a converged duration.

指定 sensor 并开启热容比较后，pulse.loaded_probe 可给等温探头热容
capacity_J_K、单位面积接触传热系数 contact_W_m2K 和可选引线热导
lead_W_K。引线接参考热浴。独立 loaded 计算将探头温度附在各温度
向量末尾，观测量为探头示值，逐段列接触面均温、流入热、引线散热、
储热与余差。对裁剪测区逐点积分温差，探头下仍保留背景对流，不含
机械载荷和辐射。原步进和连续结果保留为无负载对照。无引线时同步
改变接触系数和热容维持 5 ms 时间常数，16×16×1 一致热容下合成
超温时长由 23.658 降到 16.189 ms，无负载为 24.493 ms。粗网格
可完全漏报，尚未确定空间误差。

### Cross-check a loaded strip / 带负载条带的独立复算

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_bead_tensor --nx 4 8 16 --ny 8 10 16 20 24 32 40
python -m benchmarks.panel_bead_tensor --nx 16 --ny 20 40 --lead .01
```

An independent z-invariant Q2 assembly cuts the trace at the sensor ends.
Three Gauss nodes per clipped interval integrate all quartic products.
The physical depth is 10 mm, including in the bead contact integral.
At 10000 W/(m² K), no lead, 16 normal elements, and 16/20/24/32/40
transverse elements, the alarm spans 16.766/16.755/16.762/16.763/16.762 ms.
A 20-element grid puts both strip edges at element boundaries. That
alignment alone does not ensure agreement with finer grids. At 40
transverse elements the weaker 1000 W/(m² K) contact gives 24.133 ms,
falling to zero with 0.01 W/K lead loss and the same 5 ms time constant.
Capacity changes as above. A vanishing contact at fixed time constant
recovers the nonloading probe without a lead. The temporal classifier
is shared with the tetrahedral calculation. No spatial bound is inferred.

独立二阶张量积模型假定深度方向均匀，接触面积计入 10 mm 厚度。
按探头边界裁剪后每段用三点高斯积分。强接触无引线、法向 16 格时，
横向 16/20/24/32/40 格分别为 16.766/16.755/16.762/16.763/16.762 ms。
20 格恰好对齐探头边缘，仍有偏差。横向 40 格弱接触从 24.133 ms
降到带 0.01 W/K 引线的零时长，热容同步调整。无引线时接触趋零且
保持时间常数可恢复无负载探头。时长判定与四面体共用，无空间误差界。

### Is the strip exposed? / 探头下是否继续散热？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_bead --divisions 4 8 16 --h 10000 --shield
python -m benchmarks.panel_bead_tensor --nx 8 16 --ny 20 40 --h 10000 --shield
```

Set `pulse.loaded_probe.exclude_bath=true` with `surface_h_W_m2K`
to remove background convection only on the bead footprint in the
loaded calculation. The default is false. Prescribed flux and the
unloaded controls stay unchanged. P1 subtracts the clipped Robin block.
The Q2 comparison integrates the two remaining exposed intervals directly.
In the synthetic 16×40 Q2 example the alarm duration increases from
16.762 to 30.934 ms. At 16×16×1 consistent tetrahedra the corresponding
values are 16.189 and 30.129 ms. Neither boundary assumption is measured.

给定面散热系数时，可将 pulse.loaded_probe.exclude_bath 设为 true，
仅在带负载计算中去除探头覆盖部分的背景对流。默认 false。指定热流
及无负载对照不变。四面体减去覆盖面的散热矩阵，二阶模型独立积分
剩余两段。16×40 二阶算例从 16.762 增至 30.934 ms，16×16×1 一致
热容四面体从 16.189 增至 30.129 ms。两种假设均无实测支持。

### Does the bead bend the pad? / 探头会改变面倾角吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_bending --divisions 2 4 --check
python -m benchmarks.panel_bending --divisions 8 16
```

On the full x=L face report the signed regression slope of u_x against y
(negative z rotation for rigid motion). A virtual x traction 12(y−L/2)/L⁴
has zero resultant and unit negative z moment. One quadratic elastic solve
gives the thermal sensitivity by integrating Eα/(1−2ν) times the virtual
divergence against each P1 nodal shape. This linear map applies directly
to interval means. Static tractions cancel in the loaded minus bare
difference. Check with separate displacement solves and cubic-exact
face integration on the two coarser meshes.

For the synthetic strong contact without lead loss, 16×16×1 consistent
capacity, the bead changes the heating and cooling mean slopes by
−32.905 and −62.462 nrad with convection throughout. With shielding,
changes are −19.686 and −17.102 nrad. Only thermal loading is included.
The pad is clamped on x=0. One element through depth cannot establish
spatial accuracy.

取 x=L 全面上 u_x 对 y 的有符号回归斜率，刚体情况下等于绕 z 转角
的负值。零合力、负单位 z 力矩的虚拟面力求得二阶位移，按体积应变
与一次温度基积分得到温度影响系数。线性映射直接作用于区间均温，
相减消去静态面力。两档粗网格另用位移直接求解和面上三次精确积分。
强接触无引线、16×16×1 一致热容下，探头使通热和停热两段的平均
斜率分别变化 −32.905、−62.462 nrad。若阻断覆盖区散热，变化为
−19.686、−17.102 nrad。仅热负载，x=0 固支，厚度一层未能定界空间误差。

### Hold the section fixed / 固定热截面加密结构

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_depth --depth 1 2 4 8
```

Transfer the two interval means of loaded minus bare Q2 temperature
to coincident P1 vertices of the elastic mesh. The same x,y values are
used at every depth. Solve the complete 3D quadratic adjoint before
summing weights through z. With 16×32 thermal elements and an 8×8
mechanical section, the unshielded cooling shift in nrad is −59.562,
−59.291, −59.305 and −59.311 at 1, 2, 4 and 8 layers. At eight layers
the coarser 8×16 thermal mesh gives −59.356. This separates thermal
resolution from elastic depth but retains vertex interpolation error.

将独立二阶温场带负载与无负载之差的两段时间均值传至力学网格
重合顶点，各深度重复同一截面，三维二阶虚功求解后才沿 z 合并
权重。热 16×32、力 8×8、未屏蔽时，1/2/4/8 层的停热段变化为
−59.562/−59.291/−59.305/−59.311 nrad。8 层改热 8×16 为
−59.356 nrad。仍含温场顶点插值误差，非单调。

### How much does vertex transfer lose? / 顶点传温的损失

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_section --n 4 8 16 --depth 1 2 4
```

Match the thermal cells to mechanical bricks, then integrate the
biquadratic temperature change times the linear virtual divergence
inside each tetrahedron. Total degree is at most five. A 4³ Duffy rule
integrates it exactly in real arithmetic. At four depth layers,
n=4/8/16, the integrated cooling shift with shielding is
−17.154/−16.505/−15.829 nrad. Using only vertex temperatures biases
these changes by +8.901/+3.285/+0.739 nrad. At n=16 with no shielding,
the corresponding shift and bias are −61.041 and +0.250 nrad.
These figures isolate transfer error on each pair of spaces. They
do not bound discretization of either field.

热单元与力学砖对齐。每个四面体内对双二次温差与线性虚位移散度之积
直接积分，总次数至多五，4³ 点 Duffy 规则在实算术下精确。深度四层，
n=4/8/16，遮挡对流时停热段积分结果 −17.154/−16.505/−15.829 nrad。
仅取顶点时偏差 +8.901/+3.285/+0.739 nrad。未遮挡 n=16 的相应结果
为 −61.041 和 +0.250 nrad。只分离给定网格间的传递误差。

### Rear film and wire storage / 背面散热与导线储热

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_sink --nx 8 12 --ny 20 40
```

For the same synthetic cube replace the x=0 thermostat by a film to
300 K. Keep the front heat flux, mask front convection on the strip
(unless `--unshielded`), and keep bead contact at 10000 W/(m² K).
Split the 0.01 W/K lead to 300 K into two 0.02 W/K links. Put the
optional heat capacity between them, keeping the bead at 2.05 mJ/K.
At 12×40 Q2, 1000 W/(m² K) rear film, adding 2 mJ/K shortens time
above 300.45 K within 200 ms from 22.733 to 19.219 ms. An insulated
rear gives the same rounded durations, yet the latter bead rise
at 5 s changes from 2.097 to 2.400 mK. Modal intervals apply only
to the chosen discrete space. The wire has a single thermal mass.

同一合成立方体，背面改与 300 K 热浴有限换热。保持正面热流，
覆盖区屏蔽对流（可用 `--unshielded` 取消），接触系数 10000 W/(m² K)。
引线热导 0.01 W/K 分成两段各 0.02 W/K 串联，中点可加集中热容，
探头仍为 2.05 mJ/K。12×40 二阶，背面 1000 W/(m² K)，增加 2 mJ/K
使前 200 ms 内高于 300.45 K 的时长从 22.733 降至 19.219 ms。背面
绝热在该精度下时长相同，但带导线热容时 5 s 探头温升从 2.097 变为
2.400 mK。时间区间只适用于给定离散空间，导线无分布模型。

### Independent boundary calculation / 独立边界求解

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_transform --modes 64 128 256 --order 12 20 32
python -m benchmarks.panel_transform --modes 64 128 256 --order 20 --crossings
```

Expand the same case in transverse cosines, including the mean. For
Laplace variable s in 1/s use u²=(jπ)²+10s, B=h_rear/1000 and axial
admittance 0.1u(u tanh u+B)/(u+B tanh u) W/K before cosine normalization.
Integrate cosine products on the strip analytically, eliminate the
midpoint wire by its complex admittance and invert steps separately
with Euler-averaged trapezoids. At order 20 the 64/128/256 mode switch
rises are 0.487776/0.487781/0.487783 K. At 256 modes, 20→32 changes
the three reported rises by less than 1e−10 K. The 300.45 K bracketed
roots are 85.723 and 104.946 ms, about 4 µs farther apart than the
12×40 modal hot duration. Neither the Fourier tail nor inversion error
is bounded. A null entry means no endpoint bracket. Extra crossings
may occur in either phase.

同一工况沿横向展开余弦，含常数项。按上述导纳解析消去轴向，
条带余弦乘积精确积分，引线以复导纳消元。对两个阶跃分别梯形
反演并作欧拉平均。20 阶，64/128/256 项关断温升分别为
0.487776/0.487781/0.487783 K。256 项改为 32 阶，三处温升变化
均小于 1e−10 K。300.45 K 的夹根时刻为 85.723 和 104.946 ms，
间隔比 12×40 模态超温时长约多 4 µs。截断和反演误差未定界。
空值表示端点未夹根，两段均可能另有交点。

### Uniform wire / 均匀引线

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_transform --distributed --crossings --modes 64 128 --order 20
python -m benchmarks.panel_wire --nx 8 --ny 20 --cells 1 4 16 --steps 10 100 1000
```

Distribute the same 2 mJ/K over a laterally insulated wire with end
conductance G=0.01 W/K and far end fixed at 300 K. Its admittance
is G z coth(z) with z²=s C/G. The 128-mode brackets give 17.999 ms
between roots at 300.45 K. Independently attach consistent linear
elements to the Q2 bead and integrate both by backward Euler. The
bath reaction includes the off-diagonal capacity term. Positive
wire and film transfers leave the system. On 8×20, 16 wire cells,
10/100/1000 steps per phase yield 14.069/17.609/17.953 ms by linear
interpolation. At 1000 steps, one cell gives 19.011 ms. Balancing
energy cannot bound threshold error or resolve substep excursions.

将同样的 2 mJ/K 均匀分布在侧面绝热、远端定温 300 K 的引线上，
稳态热导仍为 0.01 W/K。按上述解析导纳，128 项下 300.45 K
两根相隔 17.999 ms。独立方法在二阶面板的探头上连接一致热容
线性单元，整体后向欧拉。定温端反力含非对角热容贡献，导线
和表面向外散热为正。8×20、导线 16 格，每段 10/100/1000 步
线性插值给出 14.069/17.609/17.953 ms。每段 1000 步、导线一格
给出 19.011 ms。能量平衡不能限制阈值误差或排除步内越界。

### Register a rear sink and wire / 登记散热面和引线

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_bead --divisions 4 8 --shield --lead .01 --wire .002 --sink 1000 --h 10000
python -m benchmarks.panel_bead --divisions 4 --shield --lead .01 --wire .002 --sink 1000 --h 10000 --emit | os-physics --analysis import_loads - --fields loaded/consistent/observation
```

For `import_loads`, set `pulse.sink` to
`{"group":"mount","h_W_m2K":1000}` and remove that thermostat
from `fixed_K`. The registered sink must use distinct triangles
from the observation and fixed temperature faces. This film to
`reference_K` applies to every solution, including the unloaded
assembly. The optional positive `pulse.loaded_probe.wire_J_K` adds
a midpoint mass only in the loaded calculation and requires positive
`lead_W_K`. Zero keeps the massless lead. The bead remains last in
the temperature vectors. Read `wire_history_K` and `wire_mean_K`
separately. Per interval `lead_J` flows from bead to wire and
`wire_bath_J` from wire to bath. Their difference balances
`wire_stored_J` up to `wire_residual_J`. At n=4/8 the consistent
300.45 K alarm lasts 1.830/15.539 ms, still far below the 12×40
Q2 midpoint model. Small energy residuals coexist with missed alarms.

对 import_loads，按上例设置 pulse.sink 并移除对应 fixed_K。
散热面随网格重建核验，不可与观测面、定温面共用三角形。它在
全部计算中向参考温度散热。pulse.loaded_probe.wire_J_K 为正时
在带负载解中加入引线中点热容，要求 lead_W_K 为正。零值保留
无质量引线。探头仍在温度向量末尾，引线另列 wire_history_K 和
wire_mean_K。逐段 lead_J 从探头进入引线，wire_bath_J 从引线至浴，
两者之差减 wire_stored_J 为 wire_residual_J。n=4/8 一致热容的
300.45 K 超温为 1.830/15.539 ms，仍明显低于 12×40 二阶中点模型。
能量余差很小仍可漏报。

### Partial depth / 局部深度覆盖

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_patch --ny 32 64 --nz 1 8 16 32 --registered 4 --depth 1 2 4
python -m benchmarks.panel_patch --ny 64 --nz 1 32 --span .25 .75
```

Hold the bead capacity, contact coefficient, midpoint wire, rear film
and flux fixed. Cover only half the depth. Orthogonal y,z cosines give
a diagonal axial response. Apply the rectangular footprint by left and
right moment matrices and eliminate the bead before each iteration.
Stop at a transformed equation residual norm below 1e−13 or report
failure. With 64 y modes a depth-constant field predicts 0.445819 K
rise at switch for both placements. With 32 z modes it gives 0.437095
for the edge half and 0.438533 K for the central half. The edge case
at 200 ms changes in the opposite direction, 0.184189→0.191376 K.
At n=4 consistent P1, increasing depth layers from one to four moves
the edge switch rise from 0.422914 to 0.408286 K. Neither the iteration
residual nor depth refinement alone bounds the spatial or time error.

探头热容、接触系数、引线中点模型、背面散热和热流均固定，只覆盖
一半深度。横向和深度正交余弦使轴向响应对角化，左右乘测区矩阵，
消去探头后迭代，变换域残差范数低于 1e−13 才接受，耗尽预算报错。
64 项横向、仅保留深度常数时，两种位置关断温升均为 0.445819 K。
深度 32 项时，边缘半幅和居中半幅分别为 0.437095 和 0.438533 K。
边缘工况 200 ms 温升却由 0.184189 增至 0.191376 K。n=4 一致
热容一次场加密深度 1→4 层，边缘关断值 0.422914→0.408286 K。
迭代余差和单独深度加密均无法定界时空误差。

### Source partition / 遮挡区热源分配

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_partition --quadratic 6 10
python -m benchmarks.panel_partition --span 0 .5 --nz 16
python -c 'from benchmarks.panel_partition import quadratic,compare; print(quadratic(10,20,0.,1.),compare(128,1,(0.,1.),0.,1.))'
```

Retain 0.25 W extraction on the cold half. Of the prescribed positive
0.25 W, integrate only the part inside the footprint and allocate
fractions directly to the bead or outside the system. Subtract both
from the local solid source. The convective mask stays fixed. For the
edge half-depth case (64×16), moving 10 mW from solid to bead changes
the switch rise from 0.437118 to 0.479834 K at unchanged net power.
Rejecting that 10 mW instead gives 0.400185 K. These switch readings
do not classify the entire interval. At full depth with all covered
power rejected, the switch rise is 0.056615/0.052774 K at 6×10/10×20
Q2, versus 0.052482/0.052364 K at 64/128 cosines. Source discontinuities
at the footprint need independent refinement. No measured partition.

冷半面保持抽热 0.25 W。从正半面 0.25 W 中积分出遮挡区功率，
分别按比例直接送给探头或排除在系统外，两者均从固体原位扣除。
对流遮挡不变。边缘半深度 64×16 项下，将 10 mW 从固体转至探头，
净功率不变，关断温升却从 0.437118 到 0.479834 K。若这 10 mW
未吸收则为 0.400185 K。单个关断值无法判定整个区间。全深度、
遮挡区热源全排除时，6×10/10×20 二阶关断温升 0.056615/0.052774 K，
64/128 项余弦给出 0.052482/0.052364 K。间断处仍需加密，无实测分配。

### Infer the covered source split / 反推覆盖区热源分配

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_inverse --allowance .00025
```

`os_physics.panel_partition.solve(source=..., responses_K=..., observations_K=...)`
uses a fixed linear model. For each reading name provide three pure
responses in order [solid, bead, rejected]. Give [low, high] only for
observed names in the same temperature reference. Every name shares
one split. The routine intersects the simplex and reading intervals
using rational arithmetic on supplied numbers, returns rounded vertices
in that order and outward-rounded ranges for fractions and readings,
including holdouts. The ranges are correlated. For small sets of
readings only, with cubic worst-case work. Incompatible data give
`feasible=false`. Forward errors must be assessed separately.

Synthetic 64×16 edge-half rises use 10% direct, 5% rejected.
With ±0.25 mK and a 32×8 model the switch alone allows roughly
5.60–49.25% direct. Adding 200 ms cooling gives 9.64–10.07%.
With depth held constant no split fits both. The 50 ms reading
is withheld until the third fit. These are model-conditional
intervals, without a measurement or a truncation guarantee.

固定线性模型。按读数名给出三种纯响应，顺序为全部送固体、全部
送探头、全部未吸收。只对已观测名称给同温标的上下限。所有读数
共享同一分配。程序按输入数值用有理数求约束交点，返回上述顺序
的舍入顶点以及向外舍入的各比例和读数范围，含留出。各范围相关，
最坏计算量为读数个数的三次方，适合少量读数。无解返回
feasible=false。正向误差另计。

边缘半幅 64×16 合成数据取直接 10%、未吸收 5%。±0.25 mK、
32×8 模型，关断值允许约 5.60–49.25% 直接加热，加 200 ms 读数后
为 9.64–10.07%。若深度只取常数项，则无共同解。50 ms 读数到
第三次拟合才使用。上述范围以指定模型为条件，无实测或截断保证。

### Cross slope from probe placement / 探头位置引起的深度方向倾斜

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_cross --n 2 --depth 2 --mirror --check
python -m benchmarks.panel_cross --n 4 --depth 2 4 --mirror
python -m benchmarks.panel_cross --n 4 --depth 2
```

Use the registered midpoint-wire case with all flux applied to the
solid. Fit u_x against bench z over x=L after subtracting the bare
response. This slope is positive for a rigid positive y rotation.
Compare low and high half-depth placements via half difference
(odd) and half sum (even). Mirror the depth connectivity to enforce
reflection symmetry. The centered half and even term should vanish.
With n=4, two layers and consistent capacity, cooling slopes are
+2.937 and +0.578 nrad without depth mirroring. Mirroring gives
±4.266 nrad, decreasing in magnitude to ±2.882 with four layers.
The two mirrored bead readings coincide despite opposite slopes.
Direct P2 solutions check the virtual load on n=2. Direction on a
coarse asymmetric mesh can be spurious. Magnitude remains unresolved.

采用登记的引线中点模型，热流全加给固体。在 x=L 全面扣除裸板响应，
拟合 u_x 对实验台 z 的斜率，正号对应绕 y 正向刚体旋转。低、高半深度
两种位置的半差为奇部，半和为偶部。镜像深度连接后，居中半幅和偶部
均应为零。n=4 两层一致热容，不镜像深度时停热段两斜率为 +2.937 与
+0.578 nrad。镜像后为 ±4.266，四层变为 ±2.882 nrad。镜像探头读数
相同而斜率相反。n=2 用直接二阶位移核对虚功。非对称粗网格可能
误判方向，幅值仍未定界。

### Recover the interior before bending / 先重建内部温场再算弯曲

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_axial --n 4 8 --depth 2 4 --thermal 8 16 --degree 0
python -m benchmarks.panel_axial --n 4 8 --depth 4 --thermal 16 --degree 1 2 3 4
```

Use the low half-depth placement above. Propagate the transformed
loaded minus bare surface temperatures into the interior with the
rear Robin condition. Multiply by the cross-slope adjoint and invert
the time integral of each step for the two interval means. Thermal t
means 4t by t cosine terms. Degree 0 selects P1 tetrahedral vertex
transfer. Positive p interpolates each brick on Chebyshev extrema.
Duffy quadrature integrates this polynomial times the P2 virtual
divergence through degree 3p+1. This exactness excludes interpolation,
spectral truncation, inversion, rounding and elasticity errors.

At 64×16 terms and four layers the n=4/8 cooling shifts are
−0.685/+1.474 nrad by vertex transfer but +2.214/+2.135 nrad
at p=4. At n=4 even p=1/2/3 gives +2.400/+1.857/+2.064 nrad.
Sign may depend on transfer. No error bound follows from agreement.

沿用低半深度位置。按背面有限散热条件将带探头与裸板之差从表面
向内部传播，乘深度斜率虚功权重，再反演阶跃时间积分得到两段均值。
热参数 t 对应 4t×t 项余弦。阶数 0 选一次四面体顶点传温，正阶 p
在每个砖内按切比雪夫极值点插值。Duffy 积分精确覆盖插值多项式
乘二阶虚位移散度的 3p+1 次，不包括插值、截断、反演、舍入和
力学误差。64×16 项、四层，n=4/8 停热变化顶点法 −0.685/+1.474 nrad，
p=4 时 +2.214/+2.135 nrad。n=4 的 p=1/2/3 为 +2.400/+1.857/+2.064
nrad。传递方法可改变符号，仍无误差界。

### One contact per experiment set / 多次实验共享同一接触

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_scenarios --emit | os-physics --analysis panel_partition - --fields models
```

Supply models_K instead of responses_K for a finite set of complete tables.
Each uses the same reading names and [solid, bead, rejected] column order.
The top-level feasible means at least one calibration fit. Keep the individual
sets, including empty ones. The fit predictions precede any holdouts_K.
Each joint_check intersects calibration and **all** held intervals at one
split and bias. Independent entry radii and require_all are unavailable in
this mode. An unlisted coefficient or depth has no coverage.

Synthetic half-depth patch as above, fixed bead capacity. Scale both
contact flows by h times the full face area before applying patch moments.
Train on 100 and 200 ms. Restart cold and switch off at 20 ms, reading at
20 and 40 ms. Same ±0.25 mK intervals and shared ±0.5 mK offset throughout.
Against 64×16 synthetic data, 11 of 12 tables fit training. Only h=10000
W/(m² K) with 4, 8 or 16 depth terms passes the joint check. At four
terms the training range 9.090–9.909% even misses the generating 10%.
The second pulse shares the numerical method. No measurement or bound
on discretization error follows.

用 models_K 给出多张完整纯响应表，每张保持同一接触系数和深度项数，
按固体、探头、未吸收排列。顶层 feasible 仅表示至少一张表可拟合标定；
分表保留预测与空集。joint_check 再要求同一分配和零偏同时满足所有留出
和标定区间。此模式不用独立半径和 require_all，不覆盖未列工况。

合成半深度探头固定热容，接触双向均用 h 乘全面积再施加覆盖矩。
100、200 ms 标定后，从冷态另做 20 ms 脉冲，20、40 ms 读数。
各读数 ±0.25 mK、共用零偏 ±0.5 mK。32 项横向、1/4/8/16 项深度、
h=9000/10000/11000 W/(m² K)，相对 64×16 合成参照，12 组中 11 组可拟合，
仅中间热导的 4/8/16 项联合相容。四项标定范围甚至遗漏生成值 10%。
第二次实验使用同一数值方法，无实测和离散误差认证。

### Independent volume check / 独立体离散

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_volume --count 24 32
python -m benchmarks.panel_volume --nx 16 --ny 40 --nz 8 16
python -m benchmarks.panel_scenarios --volume 16 40 16
```

The reference for both pulses can instead use tensor Q2 elements on
all axes, inserting patch knots in y and z and grading toward the front
in x. Diagonalize each unpatched axis with consistent capacity, including
both x films. Sum axial modes for the surface impedance. Replace the
covered film with contact and solve for all face modes, bead and wire by
GMRES. Invert each step on s=(2+iv)²/t with a trapezoid rule over
−8 ≤ v ≤ 8, count intervals per half. Compare with a full symmetric
generalized eigenproblem on a tiny mesh in test_panel_volume.

At 16×40×16 the synthetic rises at 100/200 and 20/40 ms are
0.461306/0.184833 and 0.165910/0.106563 K. With the same intervals
as above, 4, 8 and 16 depth cosines at h=10000 remain compatible,
but only the last joint bead interval contains the generating 10%.
The mesh, contour and iterative errors are not bounded.

也可用三轴二次单元生成两次脉冲的合成参照。横向和深度插入覆盖边缘，
法向朝前表面加密。两面散热、各轴一致热容广义模态给出未覆盖时的面阻抗；
覆盖区换为接触项，联立面模态、探头和引线。沿抛物线做梯形积分反演，
小网格另用全矩阵模态核对。16×40×16 合成参照下，热导系数 10000 的
4、8、16 项仍相容，联合直达比例约 9.500–9.713%、9.695–9.985%、
9.797–10.087%。仅最后一组包含生成值。网格、反演和迭代误差未定界。

### Equal integrated conductance / 总热导相同

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_contact
python -m benchmarks.panel_scenarios --volume 16 40 16 --reference-contrast .5 --depth 16 --contrasts -.5 0 .5
```

Use h(1+c) below the midpoint of the probe and h(1−c) above it, blocking
background convection on both halves. At h=10000 W/(m² K) this preserves
0.2 W/K. Fit the interface to a volume knot. With c=−0.5, 0 and +0.5 the
20 ms Q2 rises are 0.164320, 0.165910 and 0.163579 K. The 64×32 cosine
comparison differs by less than 8 µK across the four readings on these
three cases. One depth mode cannot detect this redistribution.

With c=+0.5 synthetic Q2 observations, all nine 32×16 tables fit both
training readings. All three contrasts at the middle h also pass the
two holdouts, yet the uniform model puts the bead fraction at just
9.063–9.309%. Conditioning on a wrong contact profile can exclude the
generating 10% even with four compatible indications. No continuum bound.

覆盖区沿深度等分，下半用 h(1+c)，上半用 h(1−c)，两区都遮挡对流。
h=10000 W/(m² K) 时总热导保持 0.2 W/K。体网格对齐分界。c 取 −0.5、
0、+0.5，20 ms 温升分别为 0.164320、0.165910、0.163579 K。三组四次
读数与 64×32 余弦对照差均小于 8 µK，单深度模态无法辨别分布。
以 +0.5 体解为合成参照，九组均能拟合标定；中间热导的三个分布也
能同时通过留出，但均匀模型直达比例仅 9.063–9.309%，遗漏生成值。
无连续域误差界。

### Which additional reading separates contacts? / 补测怎样区分接触分布？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_excitation
python -m benchmarks.panel_excitation --nz 32
python -m benchmarks.panel_excitation --relative .05
```

Use the four previous synthetic intervals for calibration. Hold h at
10000 W/(m² K). Start cold again, apply 100 mW directly to the bead
without panel heating, and keep the common thermometer bias. Subtract
the rejected response from the bead response to cancel the background
in the linear model. For **one** new reading widen the prediction by
its power tolerance and 0.25 mK readout tolerance. Maximize the smallest
pairwise signed interval gap on the six listed times before computing
the new Q2 value. A nonpositive gap cannot guarantee discrimination.

At ±1% power, 200 ms gives a minimum gap of 5.263 mK with 16 depth
terms and 6.188 mK with 32. The independent Q2 result 1.009622 K
retains only c=+0.5. At ±5% all candidate times have overlapping
predictions for at least one pair. All three survive at the selected
1 ms. This criterion omits model error and does not rank multiple
readings under a shared unknown power.

改用前四次合成读数作标定，固定平均接触系数 10000 W/(m² K)。另从冷态
只给探头直接加热 100 mW，保持温度计共偏。用直达与未吸收两解之差
消去背景。只补测一次，加入功率和 ±0.25 mK 读数容差，在六个候选
时刻最大化最小两两有符号间隔，再算新 Q2 留出。功率 ±1% 时选 200 ms，
16、32 个深度项分别给 5.263、6.188 mK 最小间隔。独立 Q2 为 1.009622 K，
仅保留 c=+0.5。功率 ±5% 时各时刻均有重叠，所选 1 ms 三组都保留。
未计模型误差，不能直接用于共用未知功率的多读数设计。

### Two readings from one pulse / 同次脉冲的两次示值

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_pair
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_pair --nz 32
```

Keep the unknown power scale fixed between readings. For each model,
the possible pair equals the scaled response vector plus a common
offset along (1,1) and a box of independent readout errors. The difference
of two such sets is a sum of segments. Test normals perpendicular to
each generator, including both coordinate axes, using rational arithmetic
on supplied binary numbers. A strictly positive support gap separates
the pair. Bias intervals are outward bounds from the previous calibration.
Negative gaps are overlap indicators, not distances between sets.

At ±5% power the best of 15 pairs is 20 and 100 ms. The minimum signed
gap with unit 1-norm normals is 3.168 mK for 16 depth modes, 3.258 mK
for 32. Q2 rises 0.484292 and 0.846375 K leave only c=+0.5 compatible.
This holds for the three specified profiles and tolerances. Unmodeled
power drift between samples could invalidate it.

同一脉冲两示值共用功率比例和零偏，另各有独立误差。两模型示值集合之差
为线段之和，对各生成方向的法向及两坐标轴做有理数投影。法向一范数
归一化，严格正间隔表示可分，负值只作重叠指示。零偏沿用标定外包区间。
功率 ±5% 下，15 组时刻中选 20 和 100 ms，16、32 个深度项最小间隔
为 3.168、3.258 mK。Q2 温升 0.484292、0.846375 K，仅 c=+0.5 相容。
限所列三种分布和容差，未考虑脉冲内功率漂移及模型误差。

### How much can heater power change? / 脉冲内功率能变多少？

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_drift
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_drift --nz 32
```

Let power change once immediately after the first reading. Both levels
are within ±5% of nominal. With nominal step response R and readings
at a < b, the two vectors multiplying the gains are (R(a), R(b)−R(b−a))
and (0, R(b−a)). For a gain jump cap d between 0 and 0.1, the admissible
gain errors equal a common segment of radius 0.05−d/2 plus two independent
segments of radius d/2. Each directed support gap is affine in d.
Intersect the overlap inequalities to find first_overlap, relative to
nominal power. It includes touching. The earliest pairwise overlap
limits discrimination among the three profiles.

At 20/100 ms the earliest overlap is near 0.561% and 0.576% for 16 and
32 depth terms. Of these 15 choices, 5/100 ms tolerates the largest
jump, but the estimates 1.011% and 0.972% straddle 1%. The decision is
unresolved. The switch is tied to the first reading in each design.
This excludes unknown switch times, time jitter and thermal model error.

允许在首次示值后立即跳变一次，前后都在标称功率 ±5% 内。设阶跃为 R，
第二次读数的后段贡献按 R(b−a) 计算，前段按差值保留记忆。跳变上限 d
相对标称功率计，共用误差半径 0.05−d/2，另加各段独立半径 d/2，
投影间隔随 d 线性变化。first_overlap 包含刚好接触。20/100 ms 的最早
重叠约 0.561%、0.576%。15 组中 5/100 ms 最耐跳变，16、32 个深度项
分别为 1.011%、0.972%，1% 判定未决。各方案的切换时刻随首读改变，
未计未知切换时间、触发偏差或热模型误差。

### Move the jump independently / 独立移动功率跳变时刻

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_drift --times .005 .1 --jumps 0 .001 .002 .003 .004 .005 .01 .02 .05 .09 .1 --ny 32 --nz 64 --volume 16 40 16
```

Use the same specified change time j in seconds for both hypotheses.
For each reading t the later gain multiplies R(t−j), zero for t≤j.
The earlier gain multiplies R(t)−R(t−j). With explicit jumps, steps_K
lists the two nominal steps followed by the two delayed steps.
At j = 4, 5 and 20 ms the first overlap moves from 1.264% to
0.962% to 1.008%. The endpoints allow only constant power over the
observed interval and all three synthetic profiles remain separate.
Repeat with different y and z cosine counts and vary one Q2 reference
count (x, y, z) at a time. Each reference regenerates all four
calibration observations. Check excluded before comparing pairs.
No claim covers unsampled times or independently unknown switch times.

两个假设采用同一个指定跳变时刻 j（秒）。每个读数 t 的后段系数为
R(t−j)，t≤j 时取零，前段为 R(t)−R(t−j)。显式指定跳变时，steps_K
先列两个原阶跃再列两个延迟阶跃。4、5、20 毫秒跳变的首次重叠分别约
1.264%、0.962%、1.008%。两端点相当于观测期间恒功率，三种合成分布
仍可区分。可分别改变 y、z 余弦项数和 Q2 参照三个方向之一的单元数。
每组参照重新生成四次标定观测，先核对 excluded 再比较剩余配对。
未覆盖未采样时刻或各假设独立未知的切换时间。

### Wire storage and bandwidth / 引线储热和读出带宽

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_drift --times .005 .1 --ny 32 --nz 16 --jumps .005 .02 --wire-J-K .002 --lag-s .003
```

Omit both flags for the original midpoint lead. Specifying capacity C
replaces it by a uniform wire of conductance G = 0.01 W/K to a fixed
bath. The modal solve uses G z coth(z), z² = s C/G. The reference
uses 64 consistent linear wire elements with the Q2 solid. Zero C gives
a static link. A nonloading readout multiplies the bead transform by
1/(1+s τ), with τ in seconds. Each run starts cold and regenerates
the four calibration readings under the same sensor assumptions.

For contrast +0.5 the nominal 5 ms rise is 0.1950 K originally,
0.1971 K with zero C, 0.1808 K with C = 0.002 J/K and zero lag,
and 0.0986 K with the flags above. Both distributed 0.002 J/K runs
retain only +0.5 at these resolutions. Empty pairs provide no jump
threshold. Recheck spatial and wire errors before inferring contact.

省略两项参数仍用原中点引线。指定热容 C 后改用远端恒温、热导
G = 0.01 W/K 的均匀线。模态解用 G z coth(z)，z² = s C/G，
Q2 实体参照连接 64 个一致热容一次线单元。C 为零时仅导热。
读出不加载探头，传递函数为 1/(1+s τ)，τ 单位秒。每次从冷态
开始，按同一传感器假设重新生成四个标定读数。

对比度 +0.5 的 5 毫秒标称温升，原模型约 0.1950 K，无储热约
0.1971 K，2 mJ/K 分布储热无滞后约 0.1808 K，再加 3 毫秒滞后约
0.0986 K。后两次在当前离散下都只剩 +0.5 相容，配对为空，没有
跳变门槛。推断接触前仍需复核空间和引线离散误差。均为合成输入。

### Refit identical observations / 同一观测下更换测温模型

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_mismatch --cells 16 64 256 --lags 0 .0029 .003 .0031
```

For each wire mesh, hold the four synthetic observations fixed. Use
the 16×40×16 Q2 reference with 10% deposited directly in the bead,
5% rejected, contrast +0.5, 2 mJ/K lead and 3 ms readout time constant.
Vary the fitted wire (midpoint, static, distributed), lag and contact
contrast. Keep the split and offset common across readings. The
training result uses the long pulse, joint includes the short one.
The minimax LP estimates the smallest necessary per-reading allowance
in kelvin. Use joint for the rational feasibility test at 0.25 mK.

At each wire resolution 33 of 36 models fit the long pulse, five
fit both. With 256 cells a 2.9 ms lag and contrast −0.5 admits about
9.386–9.683% bead heating, excluding the generating 10%. This fit
needs only about 82.5 µK allowance. The matched assumptions need
8.7 µK. Changing the reference wire from 16 to 64 then 256 elements
changes the short switch reading by about +28.18 then +1.76 µK.
These changes do not bound the remaining discretization error.

每档引线网格固定四个合成示值。16×40×16 Q2 参照中 10% 直接入珠、
5% 排出，对比度 +0.5，2 mJ/K 引线，读出时间常数 3 毫秒。拟合更换
引线（中点、静态、分布）、读出常数和接触分布，全部读数共用分配
和零偏。training 仅长脉冲，joint 加入短脉冲。minimax 线性规划估算
必要示值余量，用 joint 在 0.25 mK 处作有理约束判定。

每档 36 组中 33 组拟合长脉冲，5 组同时拟合。256 单元时 2.9 毫秒、
对比度 −0.5 可给出约 9.386–9.683% 入珠，排除了生成的 10%。所需余量
约 82.5 µK，匹配假设约 8.7 µK。引线 16 到 64 再到 256 单元，短脉冲
关断读数变化约 +28.18 和 +1.76 µK。不能据此界定剩余误差。

### Choose three times after refitting / 重拟合后择三次示值

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.panel_followup --times .001 .003 .005 .01 .02 .1
```

Use the five surviving hypotheses above with 256 wire elements in the
reference. The new experiment is a direct 100 mW heater on the cold
probe. Keep each calibration bias interval. Allow each hypothesis a
separate change time (4, 5 or 20 ms) and gains within ±5%. The best
of the 20 triples for delaying the first overlap is 10/20/100 ms,
about 0.468% of nominal power. Models 32 and 35 differ in lag (3.0
and 3.1 ms), with distinct 20 and 5 ms changes. A 1% jump allowance
can therefore hide a difference on every tested schedule.

Index fits from zero. Use subset(result["design"], row["indices"])
from benchmarks.panel_followup to form a panel_jump input for a row
of schedules. Inspect excluded and unresolved before interpreting any
ranking. Null first_overlap means separation over the listed scenarios.
This comparison excludes unsampled times and model discrepancy.

取上节 256 引线单元参照下五种相容假设，冷态直接向探头加热 100 mW。
沿用标定零偏区间，各假设可分别在 4、5 或 20 毫秒跳变，前后增益均在
±5% 内。20 种三次示值中 10/20/100 毫秒最耐跳变，首次重叠约 0.468%。
最先重叠的是读出常数 3.0 和 3.1 毫秒的第 32、35 号模型（从零计），
分别在 20 和 5 毫秒跳变。若允许 1% 跳变，所试每组都可能漏辨。
可用上式 subset 取出某行的 panel_jump 输入。先检查排除与未决项，
first_overlap 为空只表示列举情形下分离，未计未采样时刻和物理误差。

### Can all six readings separate the models? / 六次读数够吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_followup --times .001 .003 .005 .01 .02 .1 > ../followup.json
python -m benchmarks.panel_many ../followup.json
```

Use all six readings for the same five hypotheses. The program accepts
the saved followup report or its design table. The linear program uses
four gains, the bias difference and the jump limit. If needed, a second
program relaxes the jump to the full gain box and minimizes maximum
mismatch. HiGHS suggests active rows. Verify primal feasibility and
dual multiplier signs by rational elimination on the input numbers.
If neither basis is recovered, keep unresolved. For an overlap,
rational contains exact strings for the two gains per model (before
and after), two offsets and signed prediction differences. Splitting
each difference equally gives a common reading at the midpoint.

Of 90 model and timing pairs, 42 remain separate and 48 can overlap.
The smallest cap is still about 0.46779%, for models 32 and 35.
Their prediction differences in mK are approximately −0.41735,
+0.12010, +0.45285, +0.5, −0.5, −0.5. The three extra readings are
consistent with that same witness. These are finite timing choices
and exact input tables, without a bound on discretization error.

同五种假设联合使用六个示值。输入可为上一节完整结果或 design 表。
线性规划变量为四个增益、零偏之差和跳变上限。必要时放宽至整个增益
范围，另求最大读数差的最小值。HiGHS 提供候选活动约束，再按输入值
有理消元检查原始可行性和对偶乘子符号，未恢复保留 unresolved。
相容时 rational 依次提供两假设各自的前后增益、两个零偏及逐项有符号
预测差的精确分数字符串，取中点即共同读数。90 种模型和时刻配对中
42 种分离，48 种可重叠。最小上限仍约 0.46779%，32 和 35 号模型
预测差依次约 −0.41735、+0.12010、+0.45285、+0.5、−0.5、−0.5 mK。
新增三次读数也符合这组解。仅检验列举时刻与给定数表，离散误差未定界。

### Sample the early cooldown / 停热初段补测

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_mismatch --cells 256 --lags 0 .0029 .003 .0031 > ../cal.json
python -m benchmarks.panel_cooling ../cal.json --cuts .02 .05 .1
python -m benchmarks.panel_cooling ../cal.json --cuts .05 --times .005 .01 .02 .052 .055 .1
```

Use one saved calibration row. At switch-off c, subtract R(t−c)
from the nominal and delayed columns, taking R as zero at nonpositive
arguments. This removes the late power while keeping both histories.
The final columns in step_table are the cut steps, not additional gain
changes. Verify calibration coverage, distinct hypotheses and empty
unresolved lists or zero unresolved counts before interpreting reports.

With the original six times and switch-off at 20, 50 and 100 ms,
first overlap occurs near 0.397%, 0.604% and 0.468%. Keep 50 ms
switch-off and move the first two readings to 52 and 55 ms. Now
all 90 model and jump-time combinations remain separated even over
the full ±5% gain box. The smallest residual gap after both 0.25 mK
allowances is about 104 µK. This is conditional on the five fitted
models, nominal switch-off and listed gain change times. Check timing,
bandwidth and mesh error before relying on the difference.

输入一行已保存的标定结果。第 c 秒停热，标称和延迟两列同时减去
R(t−c)，非正时间取零，保留两段历史。step_table 末列对应停热，
不参与增益切换枚举。先检查标定覆盖、候选数和各层未决项。
原六次读数在 20、50、100 毫秒停热时分别约在 0.397%、0.604%、
0.468% 跳变处首次重叠。保持 50 毫秒停热，把最早两次读数移至
52、55 毫秒，全部 90 个配对在 ±5% 增益范围内仍分离。扣除双方各
0.25 mK 后最小余量约 104 µK。仅针对五种相容模型、指定停热时刻
和列举的跳变时间，仍需检查计时、带宽及网格误差。

### Between heater change times / 加热功率跳变时刻分格

```sh
python -m benchmarks.panel_cooling ../cal.json --cuts .05 --times .005 .01 .02 .052 .055 .1 --jumps .004 .005 .0075 .01 .0125 .015 .0175 .02 > ../eight.json
python -m benchmarks.panel_switch_bins ../eight.json
python -m benchmarks.panel_switch_bins ../eight.json --cap .01
```

With the same nominal cutoff, the eight listed switch times give
640 separated cases. For intermediate times assume a monotone direct
step response. Partition the two gain changes by sign. For each reading
and directed residual take the least possible mismatch over both
delayed-step intervals. This relaxes the common time within each model,
keeping both gains and offset common across readings. A positive minimum
after allowances separates the whole bin pair. A nonpositive result
is inconclusive. Keep basis failures separately.

Of 490 bin pairs, 390 separate over the full gain box. At a 1% jump
cap, 473 separate. The 17 remaining pairs involve lag settings 2.9/3
or 3/3.1 ms, all at contrast +0.5. Inspect calibration exclusions in
the input before interpreting the counts. These are conditional
numerical tests with fixed endpoint responses and no cutoff jitter.

同一停热时刻，八个列举切换时间给出的 640 组均分离。对中间时刻假定
直接阶跃响应单调。按两组增益变化的符号分区，对每个示值的正反向残差
分别取两延迟阶跃区间中的最小值。放松每个模型内部的共用时刻约束，仍
共用前后增益和零偏。扣除余量后严格为正才判整格分离，非正保留未决，
另记基恢复失败。490 个格对中全增益范围可分 390 个，限制跳变 1% 时
可分 473 个。剩余 17 个涉及 2.9/3 或 3/3.1 毫秒读出常数，对比度均为
+0.5。先检查输入的标定排除项。仅限给定端点响应，未计停热计时误差。

### Refine only undecided bins / 仅细分未决时间格

```sh
python -m benchmarks.panel_switch_refine ../eight.json --levels 1 --budget 400
```

The input must include the original calibration. Rebuild all tabulated
endpoints before adding new switch times. When their values disagree,
regenerate the record with the current numerical environment. Each
unresolved pair splits into four children. Inspect remaining for budget,
level, basis or model limitations, and check excluded and calibration_failures.
A zero count without competing models cannot show separation.

At a 1% cap the 17 undecided bin pairs produce 68 separated children.
The 541 final leaves have a smallest relaxed margin of only 1.16 µK.
This uses the supplied 32×16 modal data and assumes monotonicity
between exact samples. It does not bound errors in the step responses,
calibration, timing of the cutoff or the physical probe.

输入需含原标定，增加切换时刻前先复算并比对原阶跃表。若不一致，
需在同一数值环境重建记录。每个未决格对分为四个子格。查看 remaining
中的预算、层数、基恢复或模型限制，并核对 excluded 及 calibration_failures。
没有竞争候选时未决数为零不能说明分离。1% 跳变下 17 个未决格对产生
68 个可分子格，合计 541 个末格，最小放松余量仅 1.16 µK。仅限给定
32×16 模态表和精确采样间单调的假设。未界定阶跃计算、标定、停热
时间及真实探头误差。

### Refit on an independent mesh / 固定示值后换网格重拟合

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.panel_mismatch --cells 256 --lags 0 .0029 .003 .0031 > ../cal.json
python -m benchmarks.panel_mismatch --fixed ../cal.json --ny 64 --nz 32 --lags 0 .0029 .003 .0031 > ../modes.json
python -m benchmarks.panel_mismatch --fixed ../cal.json --fit-q2 16 40 16 --fit-cells 256 --lags 0 .0029 .003 .0031 > ../volume.json
```

Repeat the cooling and refinement commands above with each output as
the calibration input. Keep the original four synthetic readings,
allowance (unless overridden) and reference metadata. Specify the lag
list again to reproduce the same hypotheses. With --fit-q2 the three
element counts replace modal counts. Both the calibration columns and
all later steps use this volume mesh and the specified wire mesh. The
100 mW direct step sets the face source to zero while retaining contact,
bead, lead and the fitted first-order readout. The matched Q2 grid is
a consistency check since the synthetic observations used that grid.

将两份结果分别代入前述停热和细分命令。固定四个合成示值、原允许误差
（可显式修改）和参照信息。需再次给出滞后列表以保持假设集。--fit-q2
用三轴单元数替代模态数，标定各列及后续所有阶跃均用指定体网格及引线
网格。100 mW 直达阶跃把面源清零，保留接触、探头、引线和拟合的一阶
读出。同网格生成的合成示值只能用来核对该网格自洽性。

### Drift after calibration / 标定后的带宽和时序漂移

```sh
for record in ../modes.json ../volume.json; do
  python -m benchmarks.panel_jitter "$record"
  python -m benchmarks.panel_jitter "$record" --jitter .00005
  python -m benchmarks.panel_jitter "$record" --lag .00001
done
```

Check the weakest original leaf, models 32 and 35, with independent
cutoff drift or a change in the first-order time constant after calibration.
For gains a,b the rise is a R(t) + (b−a) R(t−jump) − b R(t−off).
Assume an increasing unfiltered step. Slower first-order filtering then
reduces each step sample. Bound the three terms separately using their
signs, retaining gains and bias across readings. A nonpositive relaxed
gap is inconclusive. The separate endpoint checks seek common readings
with a single timing and filter per model. They use exact differences
of supplied binary steps and move each outward-rounded calibration bias
bound one float inward for witnesses. Check unresolved entries too.

Without drift the 64×32 modal and 16×40×16 Q2 margins are 1.050 and
1.039 µK. A 12.5 versus 7.5 ms gain change with cutoff at 50.05 versus
49.95 ms allows overlap at about 0.537% jump on both grids. Holding
cutoff fixed but changing 3.0/3.1 ms to 3.01/3.09 ms gives overlap by
0.670%. Inspect rational gains, offsets and differences in endpoint_checks.
These synthetic counterexamples concern the six listed readings,
independent nuisance parameters and tabulated models. They establish
neither a minimum drift nor a bound on heat-model or hardware error.

取原最弱末格，模型 32 和 35 在标定后各自允许停热时刻偏移或一阶读出
时间常数改变。假定滤波前阶跃单调，时间常数越大则各阶跃示值越小。
按上述三项各自的符号放松端点，保留跨读数的增益和零偏。非正间隔仅为
未决。另查端点，每个模型统一时序和滤波，用输入二进制数精确相减，
向外取整的标定偏置范围各内移一浮点格以构造见证，仍须查看未决项。

无漂移时两种离散的余量为 1.050 和 1.039 µK。增益分别在 12.5 和
7.5 毫秒改变，若分别在 50.05 和 49.95 毫秒停热，两种离散均在约
0.537% 跳变时允许重叠。固定停热，仅把 3.0/3.1 毫秒读出常数改为
3.01/3.09 毫秒，跳变 0.670% 以内也能重叠。可查看 endpoint_checks
中的有理数增益、零偏及示值差。仅为给定六次合成示值、各假设独立参数
及数值表下的反例，未求最小漂移，未界定热模型或设备误差。

### Two more samples / 增加两次读数

```sh
for record in ../modes.json ../volume.json; do
  python -m benchmarks.panel_cutoff "$record"
  python -m benchmarks.panel_cutoff "$record" --jitter 0 --lag .00001
done
```

Add readings at 50 and 60 ms in the same experiment. For the original
weakest box only, bisect each hypothesis's cutoff range separately
whenever the relaxed gap is inconclusive. Each child retains a single
cutoff interval across all eight readings. Check remaining for budget,
depth or numerical limitations. The 50 ms reading can lie on either
side of actual cutoff. Nonpositive elapsed times give zero response.

With ±50 µs cutoff drift alone the initial relaxation is inconclusive,
but all 106 leaves separate after up to six subdivisions per axis. The
smallest gaps are about 0.190 and 0.182 µK. With ±10 µs lag drift alone,
the gaps are about 255 µK. These conditional figures assume monotone
steps and exclude numerical error. Joint drift and other boxes require
separate checks.

在同一实验增加 50 和 60 毫秒读数。仅复核原最弱格，放松余量未决时
分别二分两个假设的停热区间。子格内八次读数沿用同一停热区间。查看
remaining 中预算、深度或数值限制。50 毫秒既可能早于也可能晚于实际
停热，非正时长对应零阶跃响应。

仅停热漂移 ±50 µs，初格放松未决，沿两轴各至多细分六次后，106 个
末格均分离，最小余量分别约 0.190 和 0.182 µK。仅滞后漂移 ±10 µs
时余量约 255 µK。条件为阶跃单调，未计数值误差。联合漂移和其他格
仍须独立核对。

### Joint drift between endpoints / 联合漂移的内部反例

```sh
for record in ../modes.json ../volume.json; do
  python -m benchmarks.panel_jitter "$record" --lag .00001 --jitter .00005 --interior .049965 .050035 --times .005 .01 .02 .05 .052 .055 .06 .1
  python -m benchmarks.panel_jitter "$record" --lag .00001 --jitter .00005 --interior .049965 .050035 --times .003 .005 .01 .02 .05 .052 .055 .06 .065 .1
done
```

Use absolute seconds for additional cutoff times inside the specified
range. If the relaxation is inconclusive, interior_checks tests every
combination with at least one interior cutoff. It retains one cutoff,
lag and jump per hypothesis across readings. Check endpoint_checks and
interior_checks together, including unresolved cases.

For eight readings neither grid gives overlap at the 1% cap in the
64 endpoint cases. Both give two overlaps in the 192 additional cases.
At 3.01 and 3.09 ms lag, 50.035 and 49.965 ms cutoff, and 12.5 and
7.5 ms jump, overlap starts near 0.680%. Adding 3 and 65 ms removes
these sampled ambiguities on both grids. The full box remains unresolved.
The additional times were selected using these synthetic models.

额外停热时刻用区间内的绝对秒数。放松未决时，interior_checks 枚举
至少一个停热时刻在内部的组合，每种假设跨读数共用同一停热、滞后
和跳变时刻。连同 endpoint_checks 一起查看，保留未求解项。

八读数下，两个网格各 64 个端点组合均未在 1% 限制内重叠，但另
192 个组合中各有两个重叠。滞后 3.01 和 3.09 毫秒、停热 50.035
和 49.965 毫秒、跳变 12.5 和 7.5 毫秒时，约 0.680% 即可重叠。
用同批合成模型选出 3 和 65 毫秒两次补测，两个网格均排除这些抽样
歧义，全格仍未决。

### Continuous drift and a missed overlap / 连续漂移与漏检的重叠

```sh
export OPENBLAS_NUM_THREADS=1
for record in ../modes.json ../volume.json; do
  python -m benchmarks.panel_hull "$record"
  python -m benchmarks.panel_jitter "$record" --lag .00001 --jitter .00005 --interior .0499615 .0500385 --times .003 .005 .01 .02 .05 .052 .055 .06 .065 .1
done
```

Ten readings still allow overlap. Move the cutoffs to 50.0385 and
49.9615 ms with 3.01 and 3.09 ms lag and 12.5 and 7.5 ms jump.
The first overlap for those settings is about 0.78631% (modes) or
0.78621% (Q2). Check the rational witnesses in interior_checks.

For models 32 and 35 only, vary the lag, jump and cutoff continuously
and independently between the reported limits. Assume an unfiltered
step U with slope in [0,M], M = 0.1 W / (0.00205 J/K). This is the
driving-point response of a passive reciprocal heat model. With
positive heat capacity and nonnegative symmetric conductance its
unfiltered impulse response is a sum of nonnegative decaying modal
terms. The initial slope cannot exceed the power divided by the bead
capacity. Treat all sampled steps as exact for this comparison.

For lag τ, R(t,τ) is the integral of exp(−u) U(t−τu) over u ≥ 0,
with zero prehistory. The filter equation gives |R_tt| ≤ M/τ,
including a Lipschitz first derivative across onset. For R_τ, change
variables to v = τu and differentiate the kernel v exp(−v/τ)/τ²
against −U′(t−v). Thus |R_ττ| ≤ M/τ times the integral of
(2u+u²) exp(−u), giving 4M/τ. Linear interpolation in each coordinate
costs at most its second derivative bound times spacing squared / 8.
Add these errors using the smallest lag, weighting the full and stop
steps by at most 1.05 and the jump step by 0.01.

In each cutoff box, interpolated histories lie in the convex hull of
the timing corners, gain polygon vertices and bias endpoints. HiGHS
suggests reading weights. Normalize by their absolute sum and recompute
the minimum difference of projections with rational arithmetic. Subtract
both interpolation errors and both 0.25 mK allowances. A positive result
separates the entire box under the assumptions. Otherwise retain the
box, including missing data and solver failures. With four cells per
timing axis for jumps and cutoffs, both methods separate 13 of 16
cutoff pairs. The unresolved zero-based pairs [2,0], [3,0], [3,1]
include the demonstrated overlap in [3,0]. No allowance covers thermal
discretization, transform inversion, clock errors in sampling, physical
model mismatch or calibration error beyond the stated observations.

十次读数仍会重叠。滞后 3.01 和 3.09 毫秒、跳变 12.5 和 7.5 毫秒，
停热移至 50.0385 和 49.9615 毫秒，模态和 Q2 的最早重叠分别约为
0.78631% 和 0.78621%。见 interior_checks 中的有理数见证。

仅对模型 32 和 35，滞后、跳变和停热时刻在所给区间内独立连续变化。
假定未滤波阶跃斜率在 [0,M]，M 为 100 mW 除以 2.05 mJ/K。被动互易
热模型在同一点加热和读出，正热容、对称半正定热导使脉冲响应为非负
衰减模态之和，最大初始斜率受探头热容限制。此处把表中阶跃视为精确。
由一阶滤波方程及上面的卷积核求导，时间和滞后二阶导数绝对值分别
不超过 M/τ 和 4M/τ。各轴线性插值余项至多为对应导数界乘步长平方
除以八。取最小滞后，对起始、停止、跳变阶跃分别按 1.05、1.05、
0.01 加权求和。

每个停热格内，插值历程落在时序角点、增益多边形顶点和零偏端点的
凸包内。HiGHS 建议读数权重，按绝对值之和归一，用有理数复算两组
投影的最小差，扣除双方插值误差及各 0.25 mK 允许误差。正值才判
整格分离，其余保留，含缺表和求解失败。跳变及停热各分四格，两种
方法均排除 16 格中的 13 格。按零起始编号，[2,0]、[3,0]、[3,1]
未排除，其中 [3,0] 已有重叠见证。未计热离散、反演、采样钟差、
模型失配或给定观测以外的标定误差。

### Independently timed heater shutoff / 独立计时的停热观测

Use both [fixed-reading refits](#refit-on-an-independent-mesh--固定示值后换网格重拟合).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for k in modes volume; do
  python -m benchmarks.panel_clock "../$k.json" --clock .00001 > "../$k-clock.json"
done
```

The same ten synthetic readings now include a separate timestamp of
actual shutoff. Its unknown reading may differ by 10 µs from each model's
cutoff. Each cutoff still ranges over 50 ms ±50 µs. Each filter lag may
move by ±10 µs after calibration. Allow a single gain jump anywhere
in 4–20 ms, using the seven original bins. Use `--relative` for the gain
radius, `--cap` for the absolute jump limit and `--allowance` for the
error in K per thermometer reading (defaults 5%, 1% and 0.25 mK).

For each bin pair, combine all cutoff cells in one hull. Add the cutoff
time itself to every temperature vertex. A contrast with clock coefficient
q K/s must pay 2|q| times the timestamp uncertainty before division by
the sum of absolute temperature weights. The timestamp interpolates
exactly. Apply the previous thermal interpolation remainder and recompute
the support using rational arithmetic. Check `failed`, `excluded`,
`competing` and `remaining`. An empty set of checks gives no evidence.

同一组合成十示值另加停热时标，读数未知，各假设实际停热与该读数可差
10 µs。各自停热仍取 50 ms ±50 µs，标定后滞后可漂移 ±10 µs。增益在
原七格覆盖的 4–20 ms 内跳变一次。增益半宽、跳变上限和单次示值允许差
由 `--relative`、`--cap`、`--allowance` 指定，默认 5%、1%、0.25 mK。

每对跳变格涵盖全部停热格，凸包各顶点附上实际停热时刻。时标系数为
q K/s 时，先扣除 2|q| 倍时标不确定度，再按示值权重绝对值之和归一。
时标插值精确。沿用前述热插值余项，用有理数复核投影最小值。检查
failed、excluded、competing 和 remaining，空检查集不能证明分离。

On the 64×32 modal table, five of 36 models survive. All 490 bin pairs
separate, with the smallest margin 161.05 µK for models 32 and 35, both
jumps in 5–7.5 ms. At ±50 µs timestamp error 84 pairs remain undecided.
These figures retain the exact step sample assumption. Thermometer sample
times remain fixed. No actual hardware or continuous contact profile is tested.

64×32 模态标定后 36 个模型保留 5 个。490 对跳变格全部分离，最小余量
161.05 µK，模型 32 和 35 同在 5–7.5 ms 跳变。若时标允许误差为 ±50 µs，
84 对未决。仍假定阶跃采样值精确且测温时刻固定，未检验实物或连续接触分布。

### Step discrepancy budget / 阶跃差异余量

```sh
python -m benchmarks.panel_kernel_budget ../modes-clock.json ../volume-clock.json
python -m benchmarks.panel_kernel_budget ../volume-clock.json ../modes-clock.json
```

Use the first record's weights and step samples. At every timing vertex
allow each sample to vary independently in either direction by the largest
absolute step difference for that model across both records. Take the hull
of the two fitted bias intervals. For gain pair a,b the sum of absolute
step coefficients is a + |b−a| + b = 2 max(a,b). Deduct twice the largest
gain times the sum of the two models' radii, recomputing the projection
with rational arithmetic. Keep the interpolation assumptions above.
Require matching hypotheses and calibration survivors. This stress test
does not bound the physical kernel error or redo calibration over uncertain
kernels. New admissible models or larger bias ranges could change the outcome.

以第一份记录的投影和阶跃为中心。各时序顶点的每项阶跃可独立向两侧偏移，
半径取该模型两表的最大阶跃绝对差，零偏取两次拟合区间的包络。增益为
a、b 时，阶跃系数绝对值之和为 a + |b−a| + b = 2 max(a,b)。用有理数
重算投影差，扣除两模型半径和乘两倍最大增益。沿用上述插值条件，要求
模型及标定保留集相同。实际热核误差未必受两表差约束，也未在不确定热核下
重新标定，新增候选或零偏范围扩大都可能改变结果。

For models 27, 28, 29, 32 and 35 the radii are 110.94, 32.73, 24.23,
24.23 and 24.22 µK. Both directions separate 490/490 bin pairs with
minimum margins 59.29 and 59.27 µK for 32/35 in bins [1,1].

模型 27、28、29、32 和 35 的半径依次为 110.94、32.73、24.23、
24.23、24.22 µK。两个方向均分离 490 对，最小余量分别为 59.29 和
59.27 µK，均在 32/35、格 [1,1]。

### Redistribute contact at fixed conductance / 总热导不变的接触重分配

```sh
python -m benchmarks.panel_contact_clock ../cal.json
python -m benchmarks.panel_contact_clock ../cal.json --q2 16 40 16
```

Refit two hypotheses to the original four readings. Change the contact
coefficients on the two depth halves to 10000(1±c) W/(m² K), retaining the
mean. Use c = 0.51 at 3 ms nominal lag and 0.49 at 3.1 ms. After calibration
test both lag endpoints (±10 µs), jumps at 7.5 or 10 ms and cutoff at
50 ms ±9 µs. A common timestamp of 50 ms with ±10 µs allowance admits
both cutoffs. Inspect `pulse.endpoint_checks` for rational `common_K`,
the ten shared synthetic rises, and inspect failures. Missing witnesses
do not establish separation. This search assumes exact tabulated steps.
It does not apply the preceding stress budget to these new contacts.

用原四个示值重新拟合两个假设。探头接触区沿深度两半的系数取
10000(1±c) W/(m² K)，保持均值不变。标称滞后 3 ms 和 3.1 ms 分别取
c = 0.51 和 0.49。标定后检查滞后两端点（±10 µs）、7.5 或 10 ms
跳变、50 ms ±9 µs 停热。共同停热时标 50 ms 允许 ±10 µs 误差，
可容纳两个停热时刻。查看 pulse.endpoint_checks 中的有理数 common_K
（十个共同合成温升）及失败项。未找到见证不能说明分离。假定阶跃表精确，
此处未将前述差异余量用于新接触分布。

Both grids yield four witnesses in 64 endpoint cases. At 3.01/3.09 ms
lag, 50.009/49.991 ms cutoff and two 10 ms jumps, the required jump is
about 0.09895% (modes) or 0.09898% (Q2). Thus discrimination of the five
original models does not extend to even these two additional profiles.

两种网格各 64 个组合中均有四个重叠见证。滞后 3.01/3.09 ms，停热
50.009/49.991 ms，均在 10 ms 跳变，所需跳幅约为 0.09895%（模态）和
0.09898%（Q2）。原五个候选的可分性不能推广到这两个新接触分布。

### One witness across two kernels / 两种热核的共同见证

```sh
python -m benchmarks.panel_contact_clock ../cal.json > ../a-pulse.json
python -m benchmarks.panel_contact_clock ../cal.json --q2 16 40 16 > ../b-pulse.json
python -m benchmarks.panel_common_pulse ../a-pulse.json ../b-pulse.json
python -m benchmarks.panel_common_pulse ../a-pulse.json ../b-pulse.json --jump .0075
```

Hold each contact hypothesis's gain pair and offset fixed across the two
discretizations. Use the intersection of their fitted bias intervals with
endpoints moved inward. For each thermometer sample minimize the worst
pairwise width jointly over the ten samples. Recompute all predictions
as rationals at the proposed parameters. Use the midpoint of the four
predictions' range as the shared reading. Negative reserve is inconclusive.

At 10 ms the verified candidate leaves 33.188 µK within the thermometer
allowance. Independent step errors up to 17.245 µK around either grid
still admit these same readings, by the sum of absolute step coefficients.
At 7.5 ms the figures are 33.286 and 17.294 µK. These are conservative
rounded values. The calibration fractions may differ between grids.
This check does not vary the original calibration kernels or establish
a physical error bound.

每个接触假设在两种离散间保持前后增益及零偏相同。取拟合零偏区间交集，
端点向内移动。联合最小化十个时刻中最大的示值极差。候选参数下以有理数重算
四个预测，取极值中点作为共同示值，负余量仅表示未决。

10 ms 跳变时，所得候选在允许差内尚余 33.188 µK。由阶跃系数绝对值之和，
两网格任一阶跃再独立偏移至多 17.245 µK，原共同示值仍成立。7.5 ms 时两数
分别为 33.286 和 17.294 µK，均向下取整。原标定分流比例可随离散而异，
未扰动标定热核，未证明物理误差上界。

### Require the same calibration split / 固定标定分流比例

```sh
python -m benchmarks.panel_common_calibration ../a-pulse.json ../b-pulse.json
python -m benchmarks.panel_common_calibration ../a-pulse.json ../b-pulse.json --reserve .00003
python -m benchmarks.panel_common_calibration ../a-pulse.json ../b-pulse.json --reserve .000037
```

Rebuild the pure responses in the same environment as the pulse files.
Each contact hypothesis now uses one nonnegative split (solid, bead,
rejected) summing to one and one offset across both grids. Intersect
the eight calibration constraints using rational vertex enumeration.
Restrict the follow-up fit to the resulting offset intervals. At each
selected offset, interpolate between the extreme-offset vertices and
recheck all calibration residuals. The requested reserve in K covers
independent errors in each pure response because the split is convex.

With 20 µK calibration reserve the shared pulse still tolerates independent
17.245 µK step errors. At 30 µK this candidate gives 12.426 µK. At 37 µK
one calibration intersection is empty. Even without a reserve, requiring
both contact hypotheses to share the very same split **and** bias fails
on the supplied tables. The ambiguity therefore depends on which physical
quantities can vary between hypotheses. No actual error magnitude has
been inferred from these budgets.

在生成脉冲记录的相同环境中重算纯响应。每种接触假设在两网格上共用
一组非负且和为一的分流比例（实体、探头、拒收）及一个零偏。用有理数
枚举八个标定约束交集的顶点，把补测拟合限制到所得零偏范围。选定零偏后，
在两个极端零偏顶点间插值恢复比例，逐项复核残差。因分流为凸组合，
标定余量可覆盖每项纯响应各自独立的等幅误差。

要求标定余量 20 µK 时，共同脉冲仍容许独立阶跃误差 17.245 µK。提高至
30 µK，所得候选容许 12.426 µK。要求 37 µK 时至少一组标定交集为空。
若两个接触假设之间也要求分流比例和零偏全部相同，即便不留余量，
给定表也不可行。能否辨别取决于哪些物理量可以随假设改变。未用余量
推断实际误差大小。

### Observe the offset independently / 独立约束零偏

```sh
python -m benchmarks.panel_common_calibration ../a-pulse.json ../b-pulse.json > ../shared.json
python -m benchmarks.panel_split_readout ../shared.json --offset 0 .00001 .00005
```

Re-use the rebuilt calibration tables, **without** reserving any kernel
error. Impose one identical power split across contacts and meshes.
Allow a distinct offset per contact, constant across meshes. Minimize
their absolute difference under the original 0.25 mK reading allowance.
Then bound the difference by twice an independent offset observation's
allowance and minimize the largest absolute calibration residual. Both
linear programs verify primal and dual feasibility by rational arithmetic.
Failure to recover a basis stays unresolved.

A shared split needs at least 50.109 µK offset difference. An independent
offset observation can be common to both only with at least about 25.055 µK
allowance. At 0, 10 and 50 µK allowance, the minimum worst calibration
residuals are 274.630, 264.732 and 244.226 µK. Only the last fits. This
checks four calibration readings alone. A shared split is an additional
assumption. An independent offset observation cannot by itself impose it.

取重建的标定表，不预留热核误差。两种接触和两网格共用同一分流比例，
每种接触各有一个跨网格固定的零偏。先在原示值允许差 0.25 mK 下最小化
零偏绝对差，再把该差限制在独立零偏观测允许差的两倍以内，最小化标定
最大绝对残差。用有理数复核线性规划原问题与对偶可行性，未能恢复基时
保留未决。

相同分流至少需要 50.109 µK 零偏差。独立零偏观测的单侧允许差须达到约
25.055 µK 才可能同时匹配。若为 0、10 和 50 µK，最小最大标定残差为
274.630、264.732 和 244.226 µK，只有最后一项满足。仅核对原四个标定
示值。相同分流是额外条件，独立零偏观测本身无法保证。

### Finite fraction readout resolution / 有限精度的分流观测

```sh
python -m benchmarks.panel_fraction_readout ../shared.json
python -m benchmarks.panel_fraction_readout ../shared.json --reserve .00002
for k in solid bead rejected; do
  python -m benchmarks.panel_fraction_readout ../shared.json --channels "$k"
done
```

Allow separate nonnegative splits summing to one, fixed across grids per
hypothesis. Minimize the largest half difference across selected fractions.
This is the smallest uniform absolute error radius permitting a common
reading per channel. The channels are independently measured. Their noisy
readings need not sum to one. Test an independent offset reading at the
same time. Use exact rational checks on the suggested LP basis.

With no kernel reserve, any one fraction alone can coincide even at
identical offsets. Observing all three gives minimum radii 60.7684,
36.5141, 0.1328 and 0 parts per million of total power at 0, 10, 25
and 50 µK offset allowance. At 10 µK, reserving 20 µK for independent
calibration kernel errors raises this to 134.7929 parts per million.
This last test requires the **same** split to fit every allowed kernel
perturbation. It cannot rule out a fit to one particular kernel. No pulse
or actual sensor performance is inferred from these four-readout tests.

允许不同假设分别使用非负且和为一的分流比例，各自在两网格上固定。
最小化所选分流通道中最大的半差，得到允许各通道共同读数的最小统一
绝对误差半径。各通道独立观测，含误差的读数不必和为一。同时约束独立
零偏观测。对候选线性规划基作有理数复核。

不预留热核误差时，即使零偏相同，任意单通道单独观测都可能完全重合。
三通道同测时，零偏允许差为 0、10、25、50 µK，最小半径分别为总功率的
60.7684、36.5141、0.1328、0 ppm。零偏允许差 10 µK 且标定热核预留
20 µK 时为 134.7929 ppm。此时要求同一比例对全部允许扰动均能拟合，
不能据此排除某一特定热核下的拟合。仅核对原四示值，未判断后续脉冲或
实际传感器性能。

### Joint calibration and pulse / 标定与补测联合读数

```sh
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json
```

Use the same file order as when producing shared.json. Recheck the pure
response tables. The two hypotheses have separate splits, offsets, gains
and timing as in the 10 ms jump example. Each hypothesis keeps all its
parameters across both grids. At each pulse reading require the four
prediction intervals to intersect by imposing all pairwise differences.
First minimize the required offset allowance, without observing the split.
Then minimize the three-channel fraction allowance at each specified offset
allowance. Check the unresolved rows as well as the verified optima.

Allow each temperature sampling time in the follow-up pulse to move by h.
Each of the three step slopes is between 0 and M = 100 mW / (2.05 mJ/K).
The positive and negative coefficients in a R + (b−a) Rdelayed − b Roff
each have total magnitude max(a,b). Reserve 1.05 M h per prediction.
This is a sufficient uniform timing budget. It does not describe the exact
set of possible time errors. Calibration reading times stay fixed.

At h = 0, 0.1 and 0.5 µs the minimum independent offset allowances in this
budget model are 89.670, 101.012 and 146.380 µK. At 150 µK offset allowance
the minimum fraction radii are 465.686, 581.097 and 1048.764 ppm of total
power. These optima concern the specified lag and cutoff endpoints only.
Different timings may allow overlap at smaller allowances.

沿用生成 shared.json 时的文件顺序，复核标定纯响应表。按前述 10 ms
跳变反例，两假设各有各的分流、零偏、增益和时序，分别在两种网格上固定。
补测的每个时刻约束四组预测的所有两两差，要求四个区间有共同交点。
先不观测分流，最小化所需零偏允许差，再给定零偏允许差，最小化三通道分流
允许差。除已验证最优值外还要检查未决行。

补测各温度采样时刻允许独立移动 h，三个阶跃斜率均在 0 和
M = 100 mW / (2.05 mJ/K) 之间。脉冲三个系数 a、b−a、−b 中，正系数之和
与负系数绝对值之和均为 max(a,b)，故每个预测预留 1.05 M h。该统一余量
是充分条件，未给出实际时间误差的精确可达集合。原标定采样时刻固定。

h 取 0、0.1、0.5 µs，该余量模型中的最小零偏观测允许差为 89.670、
101.012、146.380 µK。给定 150 µK 零偏允许差，最小分流半径为总功率的
465.686、581.097、1048.764 ppm。这些最优值仅限指定滞后及停热端点，
其他时序仍可能在更小允许差下重叠。

### Independent switch times and kernel reserve / 异步跳变与热核余量

```sh
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --sample 0
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --sample .0000001 --reserve .00002 --step-K .000001
```

The two jump times follow hypothesis order. At an interior jump, evaluate
each grid's delayed step at the perturbed lag, with zero response before
the jump. Keep the original cutoff and lag endpoints. The second command
reserves 20 µK per calibration reading, 0.1 µs per pulse sample and 1 µK
per raw pulse step. The three absolute coefficients sum to twice the
larger gain, so each pulse prediction loses at most 2.1 µK of margin
from step errors in this example. These assumed error budgets test a
single witness against all such perturbations. They do not measure
kernel accuracy or resolve untested timings. Retain unresolved rows.

按假设顺序分别指定跳变时刻。格内跳变在各网格上用扰动后的滞后重算
延迟阶跃，跳变前响应为零。停热及滞后仍取原端点。第二条命令给每个
标定示值预留 20 µK，每次脉冲采样预留 0.1 µs，每个原始阶跃预留 1 µK。
三个系数绝对值之和是较大增益的两倍，本例阶跃误差至多占用每个脉冲
示值 2.1 µK 余量。上述假设检验同一组解能否承受全部指定扰动，
未测得热核精度，未覆盖其余时序，未决行仍需保留。

### Timing inside the calibration ranges / 标定范围内部时序

```sh
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --lag-position .95 -.95 --off-position .95 -.95 --sample 0 --offset .00015
```

Supply two signed fractions of the lag drift half-width and two of the
cutoff jitter half-width. Zero denotes each calibrated lag or the shared
timestamp, respectively. Defaults (+1, −1) reproduce the previous endpoint
selection. For an unrecorded timing pair, recompute all three steps on
each grid, including the initial rise. Check the resulting represented
cutoff against the independent timestamp allowance. Each row concerns
one timing pair only. Failure to recover an optimum leaves it unresolved.

按两假设顺序分别输入滞后漂移、停热抖动的有符号半宽比例，零各自对应
标定滞后及共同时间戳。默认 (+1, −1) 沿用原端点。若记录不含指定的
滞后与停热组合，在每个网格上重算全部三个阶跃，包括起始升温，并用
实际浮点停热时刻核对独立时间戳允许差。结果仅限指定组合，未能恢复
最优基的行保留未决。

### When the joint fit fails / 联合拟合失败时

Run the original `panel_joint_readout` example above. For each missing
optimum, retain `unresolved` and attempt a second LP. Remove the bounds
involving the quantity being minimized. Keep both absolute offset bounds,
the calibration and gain constraints and any specified offset difference.
Minimize half the maximum prediction spread over pulse samples. Check both
primal and dual feasibility using rational arithmetic on the input tables.
`pulse_deficit_K` is that minimum minus the remaining pulse radius.
A positive value proves incompatibility for this fixed timing and budget
model. Missing `budget_incompatible` means no verified second basis.
A nonpositive deficit does not recover the original optimum.

运行上文原始 `panel_joint_readout` 示例。若未得最优基，保留 `unresolved`，
另作线性规划，去掉与原目标变量相关的约束，保留两个绝对零偏界、标定、
增益约束及已指定的零偏差限。最小化所有补测时刻最大预测极差的一半，
用输入表对应有理数复核原始与对偶可行性。`pulse_deficit_K` 为该最小值
减去剩余脉冲允许半径。正值仅证明指定时序和余量模型下不相容。
缺少 `budget_incompatible` 表示第二次亦未获可验证基。非正缺口不能
代替原目标最优值。

### Local timing sensitivity of a pulse deficit / 脉冲缺口的局部时序敏感性

```sh
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --sample 0 --offset .00005 --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6
```

Start with nominal calibration tables and no reserves. After a failed
fit and verified second LP, allow perturbations to **reduce** its deficit.
The five radii are lag, cutoff, jump and sample shifts (s), then absolute
step error (K). Assume a causal unfiltered step of slope in [0,M] and a
first-order filter of lag τ. For unit exponential X, its pulse output
is the mean of the unfiltered pulse at t−τX. The unfiltered pulse has
slope magnitude at most M times the larger gain, so a lag shift costs
at most this slope times |Δτ| since E[X]=1. The same factor applies to
cutoff and sampling. The jump shift costs at most M times the gain change
cap times |Δjump|. Add the three-coefficient step cost. Every prediction
moves by at most this total, hence half the largest spread can fall by
at most the same amount even when all nuisance parameters are refitted.

The 17.915 µK example retains 3.254 µK after these allowances. Conditional
on the assumed step errors and slopes, this excludes common readings only
within the specified neighborhood intersected with admissible timings.
Calibration kernel errors remain outside this comparison. A nonpositive
remainder leaves overlap unresolved. No continuum accuracy is certified.

从未扣除余量的标称标定表起算。联合拟合失败且第二个线性规划复核成功后，
允许扰动**减小**缺口。五项半径依次为滞后、停热、跳变、采样移动量（秒）
及阶跃绝对误差（K）。假设因果未滤波阶跃斜率在 [0,M] 内，令 X 服从
单位指数分布，一阶滞后 τ 的输出等于未滤波脉冲在 t−τX 的期望。脉冲
斜率绝对值至多为 M 乘较大增益，因 E[X]=1，滞后变化、停热及采样均可
按该斜率计费。跳变移动量乘 M 和增益变化上限，再加三项阶跃误差代价。
每个预测最多移动上述总量，即使重新拟合，最大极差的一半也至多减少该量。

本例 17.915 µK 缺口扣除扰动后仍余 3.254 µK。仅在给定阶跃误差及斜率
假设下，排除指定邻域与允许时序交集内的共同读数。标定热核误差未计入，
非正余量仍未决，未认证连续体精度。

### Uncertain calibration responses / 标定响应不确定性

```sh
python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --offset .00005 --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6 --calibration-step-K .0001
```

Keep the nominal test and its failure. Recompute the neighborhood gap
separately, allowing every pure calibration response to differ by up to
e kelvin. Since the three weights are nonnegative and sum to one, the
weighted error cannot exceed e. Enlarge only the calibration constraints
by e to include all such fits. Sensor allowances, offset limits and the
stored tables stay unchanged. This outer approximation ignores possible
correlation between the response errors. In the example e = 100 µK and
the remaining margin still equals 3.254 µK. No such invariance is assumed
for other timings or offset bounds.

保留原始检验和失败记录，另算邻域缺口。允许每个标定纯响应改变至多
e K，三分流权重非负且和为一，故加权误差不超过 e。仅在辅助问题中
将标定约束向外扩 e，包含所有可能拟合，原传感器允许差、零偏界和存档
保持不变。该外包忽略误差间可能存在的相关性。示例取 e = 100 µK，
所余缺口仍为 3.254 µK，其他时序及零偏限制需另算。

### Two parallel readout paths / 双路径测温响应

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in 0 .0003 .0006; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --sample 0 --spread-s "$d"
done
```

Use the same three input files as above. Replace the single readout
filter by the mean of two parallel first-order filters with time constants
τ−d and τ+d in seconds. This preserves unit DC gain and mean delay τ.
The same d applies to both hypotheses, grids and experiments. The timed
pulse shifts both paths by the selected drift. Rebuild the three pure
calibration responses and all delayed steps before fitting. Average the
computed values as rationals. Stored observations and acceptance intervals
stay fixed. The neighborhood bound still applies for fixed d because a
common shift of both lags costs at most the same slope times that shift.
Any uncertainty in d itself is outside this budget.

沿用上面三份输入。将测温响应改为时间常数 τ−d 和 τ+d（秒）的两个
并联一阶滤波器的平均，保持单位静态增益与平均滞后 τ。两个假设、
两套网格及两次实验共用 d，补测时两路径按给定漂移一起移动。重新计算
标定三个纯响应及所有延时阶跃，以有理数平均计算值后联合拟合。
原观测及验收区间不变。固定 d 时两路滞后同移仍适用原斜率预算，
未计 d 自身的不确定性。

### Uncertain separation of the two paths / 双路径间距不确定性

```sh
for e in 0 1e-5 1.8e-5 1.9e-5 2e-5; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --offset .00005 --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6 --spread-uncertainty "$e" 100
done
```

After a failed nominal fit, allow the half separation d to change by at
most e seconds. For a causal unfiltered signal with slope magnitude at
most L, its filtered value g(τ) at fixed time is an exponential average.
Differentiating once with respect to τ introduces the weight −x exp(−x)
on the signal derivative at t−τx. Change variables to delay τx and
differentiate that weight with its Jacobian. This gives

    |g″(τ)| ≤ (L/τ) ∫₀^∞ x |x−2| exp(−x) dx ≤ 9L/(8τ).

The derivative of the symmetric pair with respect to d is half the
difference of its two lag derivatives. Integrating bounds the change by
9L e(2d+e)/(16 τmin), using the smallest positive path lag over the
neighborhood. Always cap by L e and use that alone near zero lag.
The supplied 100 K/s is a conditional slope assumption for each pure
calibration history. Enlarge only the auxiliary calibration fit by this
cost. Debit the pulse separately using the previous pulse slope bound.
At d=0, e=18 µs leaves 0.134 µK, while e=19 µs leaves −0.223 µK.
The latter remains unresolved. Neither value measures actual lag spread.

在标称拟合失败后，允许半间距 d 改变至多 e 秒。对未滤波斜率绝对值
至多为 L 的因果信号，一阶滤波值 g 对滞后求导即以 −x exp(−x) 为权
积分 t−τx 处的信号导数。换元为延迟 τx 后再对权及雅可比求导即得
上述二阶界。双路径平均对 d 的导数为两端滞后导数之差的一半。
取邻域最短路径滞后 τmin，积分得到变化至多 9L e(2d+e)/(16 τmin)，
与 L e 取小，接近零滞后时可单用后者。示例假设标定各纯响应斜率
绝对值不超过 100 K/s，仅外扩辅助标定拟合，补测按先前脉冲斜率另扣。
d=0 时 e=18 µs 尚余 0.134 µK，e=19 µs 余 −0.223 µK，后者仍未决，
均未测定实际路径间距。

### Calibration slope from heat flow / 从热流估计标定斜率

```sh
for e in 1.8e-5 1.9e-5; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --offset .00005 --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6 --spread-radius-s "$e"
done
```

For this ideal linear panel with a passive wire, estimate the unfiltered
slope separately for each pure calibration pulse. Clamp the bead at bath
temperature. Let K be the resulting solid conductance, f the signed
surface load and w the bead contact weighting. Expanding the clamped
thermal impulse response from f to w in capacity-normalized modes gives
an absolute time integral bounded by

    Σ |wᵢ fᵢ| / λᵢ ≤ √[(wᵀ K⁻¹ w)(fᵀ K⁻¹ f)].

Here λᵢ are positive decay rates. By superposition this response filters
the solid input into equivalent bead power, alongside direct power P.
For a unit bead power step, the coupled bead slope is a sum of decaying
exponentials with nonnegative weights by collocation. Its initial value
is at most 1/C for bead capacity C = 0.00205 J/K. Subtracting a delayed
copy for a rectangular pulse keeps the absolute slope within 1/C.
Thus add P to the displayed bound and divide by C.

On the unit cube, axial conduction and the bottom film in series cost
at least 0.05 W/K per unit area times the squared top temperature rise.
Add the local film or contact coefficient h. Completing the square on
the top face bounds each quadratic form for load v by ∫ v²/(0.05+h).
For contrasts +0.51 and +0.49 the largest rounded ceiling is 336 K/s.
At 18 µs the auxiliary calibration expansion increases to 20.535 µK.
The residual gaps at 18 and 19 µs still have opposite signs. These are
model estimates. Separate errors in computed tables and inversion of
the Laplace transform remain outside this slope argument.

对本例被动导线和线性板，按三种纯脉冲分别估计未滤波斜率。令珠温固定
于热浴，K 为此时固体热导矩阵，f 为有符号面载荷，w 为接触权重。
按热容归一模态展开从 f 到 w 的脉冲响应，绝对值时间积分至多为上式，
其中 λᵢ 为正衰减率。由叠加原理，此响应把固体输入转换为等效珠功率。
在完整系统上直接向珠施加单位功率阶跃，同点温升斜率为非负权重的衰减
指数和，初值至多为珠热容 C 的倒数。减去延迟副本后绝对值仍不超过
1/C。故上式加直接功率 P 后除以 C 即得斜率界。

单位立方体上，轴向导热及底面换热串联，单位面积至少贡献 0.05 W/K
乘以顶面温升平方。加上局部对流或接触系数 h，顶面配方得到各载荷 v
的二次型至多为 ∫ v²/(0.05+h)。两种对比度最大向上取整斜率为 336 K/s，
18 µs 时辅助标定外扩增至 20.535 µK，18 与 19 µs 的余量仍异号。
模型斜率推导未覆盖响应表计算及拉普拉斯反演误差。

### Fixed offset and split resolution / 同时固定零偏与分流观测精度

```sh
for r in 0 .0004 .00045; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --fraction "$r" --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6 --spread-radius-s 1e-5
done
```

Fix the radius of each independent fraction observation as a fraction
of total power. In both the original and expanded calibration fits,
the difference between hypotheses in each observed channel is limited
to twice that radius. Minimize the pulse reading radius over the
remaining nuisance parameters. The rational witness at this optimum
can exceed the original pulse budget. Compare the signed deficit with
zero before using it.

At 0, 400 and 450 ppm the respective nominal deficits are +20.229,
+1.240 and −0.977 µK. Even at zero fraction error, allowing calibration
refits and debiting the timing, step and path uncertainties above leaves
−0.412 µK. This leaves neighborhood separation unresolved. It does
not demonstrate a feasible perturbed thermal model.

以总功率为基准，固定各分流通道独立观测的半径。原标定与外扩标定均
约束两假设的各通道差不超过两倍半径，再求脉冲示值所需最小半径。
该最小值对应的有理数解仍可能超过原预算，应先检查有符号缺口。
0、400、450 ppm 三例标称缺口为 +20.229、+1.240、−0.977 µK。
即使分流精确，计入重拟合及时序、阶跃、路径不确定性后也只余
−0.412 µK。邻域内能否区分仍未决，未构造可行的扰动热模型。

### Causal sample budgets / 逐采样因果预算

```sh
for e in 9.7e-6 9.8e-6 9.9e-6 1e-5; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --fraction 0 --neighborhood 5e-8 5e-8 1e-5 5e-8 1e-6 --spread-radius-s "$e" --causal
done
```

Keep the uniform estimate. Separately refit after adding the two
predictions' individual allowances to each pairwise spread constraint.
A delayed step contributes neither timing nor step error if even the
latest sample precedes or meets its earliest onset. For positive maximum
age a and minimum path lag τ > 0 set z=a/τ. For unit exponential X only
X ≤ z can affect a reading. Multiply the time-shift bound by an upper
estimate of 1−exp(−z), the lag-shift bound by one of 1−(1+z)exp(−z).
Use age since pulse start for a common shift and the appropriate delayed
age for jump or cutoff. For z < 32, replace exp(−z) by its lower bound
(1−z/32)³² and round the cost factors upward. Use full factors beyond
that range or at zero minimum lag. Path separation uncertainty is still
debited uniformly.

With exact split observations and 9.8 µs half-separation uncertainty,
the uniform and causal remaining gaps are −0.175 and +0.021 µK.
At 9.9 µs both remain unresolved. Such small margins are conditional on
the supplied step accuracy and the assumed thermal model.

保留统一估计，另将每对预测各自的允许变化计入对应极差约束后重拟合。
最晚采样不晚于最早触发时，延时阶跃不贡献时序或阶跃误差。最大有效
时长 a 和最短路径滞后 τ 均为正时令 z=a/τ。只计单位指数变量 X≤z
的部分，时间移动乘 1−exp(−z) 的上估计，滞后变化乘 1−(1+z)exp(−z)
的上估计。共同移动按脉冲起点计算，跳变和停热按各自触发点计算。
z<32 时以 (1−z/32)³² 作指数下界并向上取整代价因子，超出范围或
最短滞后为零时用全额。路径间距仍统一扣除。分流精确且半间距变化
9.8 µs 时，统一和因果余量分别为 −0.175 和 +0.021 µK，9.9 µs 时
均未决。微小余量依赖给定阶跃精度及热模型。

### Calibration contour comparison / 标定反演路径对照

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.panel_contour_check ../shared.json ../a-pulse.json ../b-pulse.json
```

Keep each physical grid, wire model and single-lag transfer function.
Use the parabolic contour for the cosine grid and Euler-averaged
vertical contour for Q2, reversing the original choices. Compare both
pulses at switch-off and after cooling for three pure heat paths, two
contact hypotheses and two grids. Retain all differences. If any
inversion fails, skip the joint sensitivity estimate.

The largest difference among 48 entries is 0.085 nK rounded up, on the
cosine grid at the long switch-off for pure bead heating and contrast
+0.51. As a sensitivity test allow each calibration response to move
by the largest absolute difference. For the preceding exact-split case,
the causal gap at 9.8 µs drops from 20.882 to 20.815 nK. At 9.9 µs it
stays negative. The observed discrepancy cannot bound shared numerical
errors. Follow-up pulse accuracy remains a separate assumption.

固定各自空间网格、导线模型及单滞后传递函数。余弦网格改用抛物线
反演，Q2 改用 Euler 平均的竖直路径。逐项比较三种纯热路径、两种接触
假设、两个网格、两种脉宽的停热与冷却读数。任一反演失败则保留记录
并跳过联合灵敏度试算。48 项最大差异向上取整为 0.085 nK，位于对比度
+0.51、纯珠加热、余弦网格的长脉冲停热时刻。以最大绝对差作为各标定
响应的试验扰动，前述分流精确情形 9.8 µs 的因果余量从 20.882 降至
20.815 nK，9.9 µs 仍为负。差异不能包围共同数值误差，补测脉冲精度
另作假设。

### Follow-up contour comparison / 补测阶跃反演对照

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.panel_contour_check ../shared.json ../a-pulse.json ../b-pulse.json --pulse
```

Check the cold start, asynchronous jump and cutoff terms used in the
same fit. On each grid reuse the archived steps where applicable and
recompute the interior jump at the selected lag. Compare each term
against inversion on the opposite contour. Include causal zeros.
For the two grids and two hypotheses the largest absolute change
among 120 entries is about 0.074 nK, at the 65 ms start-step reading
on the cosine grid with +0.51 contrast. Add this discrepancy to the
existing 1 µK step uncertainty and retain the calibration allowance
from the preceding comparison. The 9.8 and 9.9 µs causal margins become
+20.663 and −97.344 nK. The latter remains unresolved. This compares
nominal schedules only and does not bound errors shared by both contours.

按同一拟合取冷启动、异步跳变与停热三项阶跃。复用可用的归档读数，
在选定滞后下重算内部跳变，再逐项与另一反演路径对照。含因果零值的
120 项中，最大绝对变化约 0.074 nK，出现在 +0.51 余弦网格 65 ms
启动阶跃。保留上项标定扰动，在已有 1 µK 阶跃误差上叠加这项差异，
9.8 和 9.9 µs 因果余量变为 +20.663 和 −97.344 nK，后者仍未决。
对照限于标称时序，未包围两条反演路径共同的误差。

### Inversion quadrature budget / 反演求积误差预算

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.panel_contour_check ../shared.json ../a-pulse.json ../b-pulse.json --quadrature
```

For both spatial models the static energy dominates 0.05 times the
squared face norm (axial conduction and sink in series) plus 0.01 times
squared bead rise (grounded wire). Thus the product A of static dual
norms for output and load is at most 10√(20/3+1) K for calibration
(face flux squared integral ≤1/3, bead power ≤0.1 W), 10 K for direct
heating. Double the calibration budget for cooling.

Set z=a+iv, s=z²/t. In energy coordinates each thermal resolvent factor
1/(1+sτ), τ≥0, is bounded by |z|/a by minimizing the denominator.
The readout lag adds one such factor. Including the step and Jacobian,
the inverse integrand is bounded by A exp(a²−v²)|z|/(πa²). For the
infinite trapezoid with spacing h=8/24, shift the positive and negative
Fourier modes to a=7 and 1/4. Integrate using |z|≤a+|v| and sum the
geometric series, giving A exp(a²)(2a+1)/(πa²(exp(2π|a−2|/h)−1))
per side. Bound both omitted tails including the full endpoints by
geometric decay exp(−16h) per step at a=2. Use rational upper bounds
with π>3.14, e<2.719 and lower Taylor sums for positive exponentials.

The resulting 5.588 and 0.998 pK ceilings assume exact parabolic
transform evaluations and arithmetic. Keep both contour differences
and the original 1 µK allowance. Conditional margins at 9.8/9.9 µs
become +20.656/−97.350 nK. Spatial, linear solve, floating-point and
physical model errors remain open.

两个空间模型的静态能量均不小于面温升平方积分的 0.05 倍（轴向和
冷端串联）加珠温升平方的 0.01 倍（导线接恒温端）。标定时面通量
平方积分不超过 1/3，珠功率不超过 0.1 W，故观测和载荷的静态对偶
范数之积 A 不超过 10√(20/3+1) K，直接加热时为至多 10 K。冷却按
两阶跃计。令 z=a+iv，s=z²/t，能量坐标下热响应及读出各带一个
模长至多 |z|/a 的因子。含阶跃和变量替换的被积函数上界见上式。
分别移至 a=7、1/4 估计正负频率混叠，a=2 时按几何级数计入截尾
和两端点。抛物线反演在变换值和算术精确时，标定及补测的求积误差
至多 5.588、0.998 pK。保留双路径差异及原 1 µK，9.8/9.9 µs 余量
分别为 +20.656/−97.350 nK。空间、线性求解、浮点与物理模型误差未决。

### Coupled follow-up clock / 补测共用时钟

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for r in 0 1e-9 5e-9; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --fraction 0 --neighborhood 5e-8 5e-8 1e-5 5e-8 1.00007503470284e-6 --spread-radius-s 9.8e-6 --calibration-step-K 9.029294081348021e-11 --causal --clock-rate "$r"
done
```

Multiply nominal follow-up sample, jump and cutoff times by one
factor in [1−r,1+r] per hypothesis. Keep the original independent
residuals in physical seconds and the preceding inversion costs.
Only ordered events are modeled. Scale the clock before perturbing
the lag and residual times. A step of nominal age a can move to age
a+r|a| before residuals. For the common rate derivative, each active
age is at most the sample time. Each sign of the step coefficients
sums in magnitude to at most the largest gain. With nonnegative
step slopes this costs at most (2000/41) times gain times sample
time times r in kelvin, reduced by the visible exponential mass in
the causal fit. The clock cost also enters the uniform estimate.
At 0, 1 and 5 parts per billion the conditional causal margins are
+20.656, +16.195 and −1.649 nK. The last is unresolved. Calibration
clocks and rate changes during a pulse are outside this comparison.

每个假设内补测采样、跳变和停热标称时刻同乘 [1−r,1+r] 内的系数，
再按物理秒计独立余差及滞后变化，保留上节反演代价。仅考虑事件有序
的情形。阶跃标称时长 a 最多变到 a+r|a|，另加余差。共用速率导数
中，已触发项时长不超过采样时刻，同号阶跃系数的绝对值之和不超过
最大增益。由非负斜率，统一代价为 2000/41 乘最大增益、采样时刻和
r，因果拟合再按可见指数质量缩减。速率变化 0、1、5 ppb 时条件余量
为 +20.656、+16.195、−1.649 nK，末项未决。未含标定钟差和脉冲内变速。

### One clock for calibration and follow-up / 标定和补测共用时钟

Add `--shared-clock` to the preceding command, with r in 0, 5e−10
and 1e−9. Carry the same rate radius into both calibration pulses.
For each pure channel multiply its energy slope ceiling by r times
the sum of the affected ages. At switch-off these ages are 100 or
20 ms. For cooling add 200 and 100 ms, or 40 and 20 ms, because the
spatial heating has both signs. With unknown split weights w, add the
linear form w·errors to both sides' allowances and refit. This outer
set allows each reading to move in either direction. It can include
changes no single clock could produce. Keep all previous budgets.
The causal margins become +20.656, +3.982 and −12.692 nK. The last
remains unresolved even though the follow-up-only test had a positive
margin at 1 ppb. These are conditional on the ideal slopes.

上节命令增加 `--shared-clock`，令 r 分别为 0、5e−10、1e−9。两次
标定也按同一速率半径计算。各纯路径的能量斜率上限乘 r 及受影响的
阶跃时长之和。停热时用 100 或 20 ms，冷却时因热源有正负两种符号，
用 200+100 或 40+20 ms。按待拟合分流权重对这些误差作线性加权，
增至上下两侧的容许范围后重新拟合。该外包允许各读数独立选取方向，
可含单一时钟无法产生的扰动。保留已有预算，因果余量为 +20.656、
+3.982 和 −12.692 nK。1 ppb 时仅扰动补测曾有正余量，加入标定后
未决。以上取决于理想模型的斜率上限。

### Late calibration ages / 标定后期的相对时间界

Keep the preceding shared-clock comparison. Also run it with
`--log-time` and rate radii 1e-9, 1.5e-9, 2e-9. Bound the same
calibration changes a second way and take the smaller bound per step.
Retain the axial series conductance 0.05, the grounded lead 0.01,
the uncovered film 0.1 and the two contact conductances in normalized
coordinates. Drop lateral gradients and eliminate each face point
against the bead. The inverse of the remaining bead coefficient
bounds the output dual norm squared. The load dual norm squared is
bounded by the face load quadratic form plus the same compliance
times the squared equivalent bead load. At contrast +0.51 the three
products of dual norms round upward to 12, 11, 10 K.

In static energy coordinates each relaxation mode with first-order
readout has a normalized step equal to the distribution function of
τX+λY with X,Y independent unit exponentials and τ,λ the two time
constants. Conditional on X/(X+Y), this sum is a scaled gamma variable
of shape two, so the derivative in log time is at most max x²exp(−x)
= 4/e². Zero time constants obey the same bound at positive times.
Cauchy–Schwarz bounds the absolute spectral weights by the dual norm
product. Multiply by 4/e² and r/(1−r) to enclose a clock change, also
for a convex mixture of lags. Causal margins are +7.761, +1.313 and
−5.134 nK, conditional on the ideal thermal model and earlier budgets.
The last case is unresolved.

保留前项共同钟差对照，另加 `--log-time`，速率半径取 1、1.5、2 ppb。
逐阶跃取原界和相对时间界中较小者。保留轴向串联、导线、外露膜和
两区接触热导，去掉横向梯度并逐点消去面温。剩余珠热导的倒数包围
输出对偶范数平方，面载荷二次型加上等效珠载荷平方乘该热阻，包围
载荷对偶范数平方。对比度 +0.51 时三项对偶范数乘积向上取整为
12、11、10 K。每个热模态与一阶滞后串联，归一化阶跃等于两个独立
单位指数变量按时间常数加权求和的分布函数。固定两变量占比后，
其和为缩放的二阶伽马变量，对数时间导数不超过 4/e²。由柯西不等式
以对偶范数乘积包围谱权绝对值之和，再乘 4/e² 和 r/(1−r) 即得时钟
扰动界，滞后凸组合亦适用。条件余量 +7.761、+1.313、−5.134 nK，
末项未决。仍依赖理想热模型和前述误差假设。

### Variable rate / 变速时钟

For the shared clock with log-time calibration, fix `--clock-rate 1e-9`
and add `--clock-drift 1e-8` or `--clock-drift 2e-8`. From each cold
start let the absolute fractional rate error vary within r+d t, with
d in inverse seconds. Require this envelope below one. Between nominal
times a and b the age error is at most |a−b|(r+d(a+b)/2). Use actual
onset and sample times in this expression, including cooling.

A rate perturbation at u before a follow-up sample changes only the
ages of events already triggered by u. In every such prefix the sum
of positive step coefficients and the absolute sum of negative ones
are each at most the maximum gain. Interpolate from nominal to perturbed
clock and integrate the resulting slope bound over u. Thus the pulse
clock cost uses the integrated envelope from start to sample once.
Keep lag and independent residuals. For d=0, 10 and 20 ppb/s the
conditional margins are +7.761, +0.775 and −6.211 nK. The envelope
does not constrain drift between experiments or describe measured clocks.

在共用时钟及标定相对时间估计上固定 `--clock-rate 1e-9`，增加
`--clock-drift 1e-8` 或 `--clock-drift 2e-8`。每次冷启动起，允许
相对速率误差的绝对值在 r+d t 内变化，d 单位为每秒，包络须小于一。
标称时刻 a、b 之间的时长误差至多 |a−b|(r+d(a+b)/2)，冷却时也按
实际触发及采样时刻计算。补测采样前 u 时刻的速率变化只影响已触发
的阶跃。任意此前事件序列中同号系数绝对值之和不超过最大增益，沿
标称至扰动时钟插值再对 u 积分，故补测只计一次起点至采样的包络积分。
保留滞后及独立余差。d 为 0、10、20 ppb/s 时条件余量为 +7.761、
+0.775、−6.211 nK。未约束实验间的漂移，无实测时钟依据。

### Collocated pulse decay / 珠体直接加热的衰减

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for e in 9.8e-6 9.9e-6 11e-6 12e-6 12.2e-6 12.3e-6 13e-6; do
  python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --fraction 0 --neighborhood 5e-8 5e-8 1e-5 5e-8 1.00007503470284e-6 --spread-radius-s "$e" --calibration-step-K 9.029294081348021e-11 --causal --clock-rate 1e-9 --shared-clock --log-time --clock-drift 2e-8 --direct-decay
done
```

Only the follow-up heats and observes the same bead. Normalize the
unfiltered 0.1 W step derivative by 0.1/C with bead capacity C.
The mass-normalized spectral expansion is then a nonnegative mixture
of exp(−a/τ) at age a. Its weights sum to at most one since the bead
alone contributes C to the capacity quadratic form. Add missing weight
at τ=0. Integrating over age gives a mean time constant bounded by
m=C times the static bead compliance bound above. For a>0 use
exp(−a/τ) ≤ τ/(τ+a) and concavity in τ to bound the mixture by m/(m+a).

For each integer x from 1 to 8, subtract x times the longest lag from
the earliest possible age. When the result a is positive, the derivative
on X≤x is reduced by at least a/(m+a) in normalized units. Weight this
reduction by the lower estimate of the exponential probability or first
moment for sample or lag shifts respectively. Retain the tightest bound
and intersect it with the previous causal factor for each step. Use
the largest factor over steps for a common shift and keep all previous
clock, separation, gain and numerical allowances.

仅补测在同一珠体加热和观测。按 0.1/C 归一化未滤波的 0.1 W 阶跃
导数，C 为珠热容。质量归一化谱展开中各指数量的系数非负，因珠体
贡献的热容二次型，系数和至多为一，缺量放在零时间常数处。按时长
积分得平均时间常数上限 m 为 C 乘静态珠热阻上限。由上式及凹性，
正时长 a 下混合响应至多 m/(m+a)。对整数 x=1 至 8，取最早有效时长
减 x 倍最长滞后，若所得 a 为正，则 X≤x 部分的归一化导数至少减小
a/(m+a)。采样和滞后变化分别按该部分的概率及一阶矩下限加权。
逐阶跃取最紧上界并与原因果界取小，共同移动取各阶跃中的最大因子。
原时钟、间距、增益和数值误差预算均保留。

With the 20 ppb/s envelope retained, 9.8, 9.9, 12.3 and 13 µs give
+3.335, +3.217, +0.023 and −1.040 µK conditional margins. The last
remains unresolved. This uses an ideal passive heat model and exact
collocation. It does not establish either assumption experimentally.

保留 20 ppb/s 包络，9.8、9.9、12.3、13 µs 条件余量分别为
+3.335、+3.217、+0.023、−1.040 µK。末项未决。依赖理想无源热模型
及加热和测温严格同位，均无实测确认。

### Partial relocation of direct heating / 珠体加热部分转移

Run the last command at e=9.8e-6 with `--spill-fraction 3e-6`
or `--spill-fraction 4e-6`. Allow this fraction of follow-up power
to move from the bead onto the shielded face with the calibration
patch profile. The full difference load f removes 0.1 W from the bead
and adds 0.05 W on each half. Superpose this error on the collocated
calculation at the actual gains, clocks and lags. Keep the calibration
model unchanged.

For a cold difference field T, capacity C, conductance K and load f u,
completing the square gives d(TᵀCT)/dt ≤ u² fᵀK⁻¹f/2. Bound the
load form by the relaxed static network above, retaining the signed
residual bead load. Divide by the bead capacity, integrate to the
earlier of latest sample and latest cutoff, then take the square root.
This peak bound also holds after the positive normalized readout
filter. At 0, 3 and 4 ppm of relocated power the conditional margins
are +3.335, +0.342 and −0.655 µK. The last case is unresolved. Other
heat profiles require their own load forms.

上条命令取 e=9.8e-6，增加 `--spill-fraction 3e-6` 或
`--spill-fraction 4e-6`。允许补测加热的一部分按标定斑块分布
转移至遮蔽面。完整差载荷 f 在珠体扣除 0.1 W，在两半区各加
0.05 W。按实际增益、时钟及滞后把该误差叠加于同位计算，标定不变。
初始差温为零，按上式配方并以松弛静态网络包围载荷二次型，保留
珠体等效载荷的符号抵消。除以珠热容，积分至最晚采样和最晚停热
中较早者再开方，正归一化滤波后仍适用。转移比例为 0、3、4 ppm
时条件余量为 +3.335、+0.342、−0.655 µK。末项未决，其他热源
分布须另算载荷二次型。

### Joint split resolution / 联合拟合所需的分流分辨率

With `--fraction` and `--causal` the preceding runs also report
`neighborhood.causal.split_boundary`. Restore the common fraction
radius as the objective. Use the enlarged calibration constraints
with their split-dependent allowances. Each pair of pulse predictions
may differ by twice the original reading radius plus both individual
causal budgets, including spread and relocated power. Require feasible
primal and dual solutions in rational arithmetic. Below the reported
minimum the outer set excludes a common reading. At or above it the
engineering decision remains unresolved because the enlarged set can
contain unattainable perturbations. A missing verified optimum also
stays unresolved.

For 0, 1, 2, 3 and 4 ppm of relocated power the three-channel
boundaries are 45.187, 30.203, 17.312, 4.422 and 0 ppm, rounded.
Use the exact comparison for decisions close to the boundary.

前述命令同时指定 `--fraction` 和 `--causal` 时，增加输出
`neighborhood.causal.split_boundary`。恢复以共同分流观测半径
为目标，保留按分流权重扩大的标定约束。每对补测预测的允许差为
两倍原读数半径加两项各自因果预算，含滞后间距及功率转移。以有理
算术核对原问题和对偶问题的可行性。低于最小值时外包可排除共同
读数，达到或超过时仍未决，因外包可能包含无法实现的扰动。未核实
最优值时也保留未决。转移 0、1、2、3、4 ppm 功率时，三通道边界
约为 45.187、30.203、17.312、4.422、0 ppm。临界时按精确比较判断。

At 3 ppm relocation, substituting `--fraction 4e-6` and
`--fraction 5e-6` into the earlier fixed-radius calculation gives
+32.648 and −44.736 nK, respectively. 转移 3 ppm 时，分别以 4、5 ppm
固定分流半径回代，条件余量为 +32.648、−44.736 nK。

### Which samples matter / 补测时刻选择

Use the collocated pulse command at e=9.8e-6 and `--fraction 0`.
Add `--sample-design` with `--spill-fraction` set to 0, 1e-6, 2e-6
or 3e-6. Delete every pairwise constraint for one sampling instant
and solve again. A verified failure of outer separation after deletion
makes that instant necessary for this test. Removing more rows could
only enlarge its feasible set. Check the required times alone, then
each single addition if necessary. A failed basis recovery does not
establish necessity. Keep unresolved sets when the search falls short.

For 0, 1 and 2 ppm of relocated power, 60 and 100 ms are necessary.
Either 10 or 20 ms completes a minimum triple. At 2 ppm the split
boundaries for these triples are 3.768 and 17.312 ppm. At 3 ppm only
the 20, 60 and 100 ms triple remains minimal in size and separating.
This selects from ten supplied times for the given outer criterion.
The conclusion does not extend to arbitrary timings, a new sensor,
or physical overlap of the two hypotheses.

取同位补测命令 e=9.8e-6 及 `--fraction 0`，加 `--sample-design`
并把 `--spill-fraction` 设为 0、1e-6、2e-6、3e-6。逐次删除同一时刻
全部成对约束并重求。若核实删除后外包不再分离，则该时刻对本判据
必要，因为继续删除只会扩大可行域。先检查必要集合，需要时再逐一
增加单点。未核实最优基不算必要性证据，搜索不足保留未决。
转移功率为 0、1、2 ppm 时，60 和 100 ms 必要，再加 10 或 20 ms
均构成最小三点组合。转移 2 ppm 时两组的分流边界分别为 3.768 和
17.312 ppm。转移 3 ppm 时，唯一能分离的最小组合为 20、60、100 ms。
只在给定十个时刻内按此外包判据选择，未覆盖任意时序或新传感器，
不据此判断两假设在物理上实际重叠。

### Nested P1 fields / 嵌套一次场

`from os_physics.mesh import refinement` then
`P = refinement([2, 1, 3], 2)` gives a CSR map to [4, 2, 6].
Apply `P @ coarse` to nodal scalars or vectors. Both grids must use
the same frame, origin and extents with default uniform unmirrored
tetrahedra. Sort each fine vertex's fractional brick coordinates to
locate its parent tetrahedron. Constant volumetric heat capacity then
gives Pᵀc_fine = c_coarse for lumped capacities, up to roundoff.
This preserves integrated P1 energy, with no guarantee on unresolved
gradients. A force or energy load is dual to a field and must not be
prolonged as a nodal temperature.

上述 CSR 矩阵把 [2, 1, 3] 节点标量或向量插值至 [4, 2, 6]。两网格
同坐标系、原点和尺寸，只适用默认均匀非镜像剖分。按细节点在粗砖中
的相对坐标排序定位父四面体。体热容恒定时，忽略舍入，矩阵转置乘细
网格集中热容等于粗网格集中热容，故保存一次温度场总热量。无法补回
未解析的梯度，节点力或热量载荷不能当温度直接插值。

### Unequal split sensor radii / 分流传感器的不同观测半径

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.panel_joint_readout ../shared.json ../a-pulse.json ../b-pulse.json --jumps .009 .008 --offset .00015 --fraction 4e-6 --neighborhood 5e-8 5e-8 1e-5 5e-8 1.00007503470284e-6 --spread-radius-s 9.8e-6 --calibration-step-K 9.029294081348021e-11 --causal --clock-rate 1e-9 --shared-clock --log-time --clock-drift 2e-8 --direct-decay --spill-fraction 3e-6 --channels bead rejected --channel-scales 2 1 --sample-design
```

List independent observed fractions in `--channels`. Their radii equal
`--fraction` times the corresponding positive scales (default one).
Unobserved fractions still participate in heat conservation. The
reported split boundary is in units of the common radius before
scaling. Use a specified offset for split studies.

With 3 ppm relocation any one of solid, bead and rejected observed alone
fails to separate the outer set even at zero split error. For solid and
bead, solid and rejected, bead and rejected, equal-scale boundaries are
2.345, 3.969 and 4.422 ppm. For bead and rejected with scales 2 and 1,
the boundary falls to 3.969 ppm. Thus the 8 and 4 ppm sensor radii in
the command leave separation unresolved. These are synthetic comparisons.

用 `--channels` 指定独立观测的分流，各观测半径为 `--fraction`
乘对应的正比例系数，默认系数为一。未观测分流仍参与热量守恒。
报告的边界为缩放前共同半径，研究分流时应指定零偏允许差。
转移功率 3 ppm 时，固体、珠体、拒收三项中仅测任一项，即使精确也
不能使外包分离。固体和珠体、固体和拒收、珠体和拒收三种组合等比例
边界依次约为 2.345、3.969、4.422 ppm。珠体和拒收按 2 和 1 缩放时
边界降为 3.969 ppm。上述命令下两项半径 8 和 4 ppm，仍未决。仅合成。

### Unknown relocation profile / 转移功率的空间分布未知

Use the collocated pulse command with e=9.8e-6, `--fraction 0`,
`--spill-fraction 3e-6` and `--spill-peak-W-m2 6500`. Also try
5000, 7000 and 9000. The peak limits the shape normalized to the
entire 100 mW on the 20 mm² patch. Multiply by the actual fraction
and gain to obtain the physical ceiling. The shape may vary in time.
Keep nonnegative flux with no loss of integrated power.

For each depth quarter, bound the integral of squared flux by peak
times power. The relaxed static energy bound is then affine plus
the square of an affine function in the first quarter's power.
Its maximum occurs at an endpoint. Report both permitted limiting
splits for each contact contrast. At 5000, 6500, 7000 and 9000 W/m²
the conditional margins are +611, +20, −174 and −945 nK. The last
two are unresolved. The original linear profile has peak 9000 W/m²
but only one distribution, with +342 nK margin. Results concern the
specified patch and thermal network assumptions only.

在同位补测命令中用 e=9.8e-6、`--fraction 0`、`--spill-fraction 3e-6`
和 `--spill-peak-W-m2 6500`，另取 5000、7000、9000。峰值按完整
100 mW 转移到 20 mm² 斑块归一化，乘实际转移比例与增益后才是物理
上限。允许形状随时间变化，要求通量非负且总功率守恒。每个四分之一
深度区内，以峰值乘功率包围通量平方积分，松弛静态能量界成为首区
功率的仿射函数加仿射函数平方，最大值在端点。逐对比度输出极限分配。
峰值为 5000、6500、7000、9000 W/m² 时条件余量约为 +611、+20、
−174、−945 nK。末两项未决。原线性分布峰值同为 9000 W/m²，仅计
该固定形状时余量为 +342 nK。限于给定斑块与热网络假设。

### Bounding the relocation shape / 转移热流的均方根和分区功率

At the preceding peak of 9000 W/m² add `--spill-rms-W-m2 5510`
and optionally `--spill-imbalance-W 0.02` or `0.03`. Both apply to
the normalized 100 mW source at every instant. The imbalance is the
absolute difference of powers in the two depth halves. For weak-side
power p, the integrated squared flux in unit coordinates must be at
least 10[p²+(0.1−p)²]. Use this to restrict p with outward rounding.
The weak side carries the larger weight in the relaxed quadratic
form. Assign it at most the total second moment budget less the
strong side's minimum 10(0.1−p)², also respecting the peak. This
bound and the magnitude of the residual bead load are nondecreasing
in p. Use the weakest-side maximum power for the upper estimate.

RMS alone with that peak gives −165 nK. Limiting the imbalance to
20 or 30 mW gives +22 or −59 nK. Only the former condition separates
the outer set. The profile constraints are synthetic assumptions.

上节峰值取 9000 W/m²，加 `--spill-rms-W-m2 5510`，另可指定
`--spill-imbalance-W 0.02` 或 `0.03`。每一时刻按 100 mW 归一化，
限制斑块内空间均方根以及两个半区功率差的绝对值。弱接触侧功率 p
按上述通量平方积分下界向外取整约束。弱侧在松弛二次型中权重较大，
分配给它的平方积分上限还要扣除强侧至少需要的 10(0.1−p)²，
并保留峰值限制。该上限与残余珠载荷绝对值均随 p 非减，故用弱侧
功率最大值求上界。只加均方根时余量 −165 nK，再限功率差为
20、30 mW 时分别 +22、−59 nK。仅 20 mW 情形可分离，条件均为合成。

`R, c = restriction(shape, factor, fine_capacity_J_K)` averages
temperature using the transpose of P weighted by the positive fine
capacities. Use the returned coarse capacities c = Pᵀc_fine.
Thus R preserves constants and cᵀR = c_fineᵀ. Averaging smooths
gradients, including affine ones. See the [round trip](surface_contact.md#round-trip--同源往返).
限制矩阵按细网格热容加权平均，使用返回的粗网格热容，保存常量和
总热量，但会平滑梯度，包括线性温度梯度。

`project, c = temperature_projection(shape, factor, fine_capacity_J_K)`
uses the same nested grids and coarse capacities. For a fine vector t
in K, `project(t)` solves (PᵀMP)u = PᵀMt with M the diagonal matrix of
fine capacities. The factorization is reused. Positive capacities and
shared vertices give full column rank to M½P. Thus every coarse P1
field is reproduced, including linear gradients. Testing the residual
against constants gives cᵀu = c_fineᵀt. This discrete least squares
fit can overshoot. Check extrema before using the returned field.

同一嵌套网格与热容约定下，调用 `project(t)`，传入细网格温度向量
（K）。以细节点热容为对角阵 M，用可复用分解求上述加权最小二乘解。
热容为正且顶点共有，M½P 列满秩。能再现粗网格上全部分片线性场，
包括线性梯度。残差与常数正交，故热量守恒。离散投影可能过冲，
使用前应核对极值。

### Held-out pulse margins / 留出补测的温度余量

Use the unequal split command above with all three channels at unit
scale (omit both channel options), `--fraction 0`, and replace
`--sample-design` with

```sh
--spill-peak-W-m2 9000 --spill-rms-W-m2 5510 --spill-imbalance-W 0.02 --holdout-s .02
```

Try 0.03 W and hold out 60 or 100 ms separately or together. Use
exact times from the pulse file. `neighborhood.causal.holdout` fixes
the retained samples at their original outer allowances including
timing, response and spatial heater costs. Minimize an extra signed
radius in K applied only at the withheld times. Each pairwise
difference gains twice that radius. One nuisance parameter vector
must fit the entire schedule. A positive optimum excludes a common
reading under these assumptions. Zero or negative leaves physical
separation unresolved. Negative values describe algebraic slack
and need not yield physical sensor radii. An impossible retained fit
or an unverified optimum returns unresolved. This synthetic design
test uses no independent measured data.

沿用上文不同分流半径的命令，删除两项通道选项以使用三通道等比例，
设 `--fraction 0`，将 `--sample-design` 换成上面的选项。另试 0.03 W
以及单独或同时留出 60、100 ms。时刻须与补测文件一致。保留时刻固定
原外包半径，包含时序、响应及加热分布代价。只对留出时刻最小化共同
附加半径（K），每对读数差计两倍，全时序共用一组干扰参数。正值在
给定条件下排除共同读数，非正值仍未决。负值表示代数松弛，未必对应
物理可行的传感器半径。保留集不可行或未核实最优基均报未决。仅为
合成设计比较，不含独立实测。

Free-reading extra radius (nK) / 自由读数附加半径（nK）

| Holdout ms / 留出毫秒 | 20 mW | 30 mW |
|---|---:|---:|
| 20 | +451.08 | −1217.10 |
| 60 | +95.87 | −258.67 |
| 100 | +29.91 | −80.69 |
| 60, 100 | +22.80 | −61.51 |
| 20, 60, 100 | +21.70 | −58.55 |

### Specified pulse readings / 指定留出读数

Replace `--holdout-s .02` with e.g.
`--observed-change .02 .391 --observed-change .06 .453`. These are
illustrative sensor readings in K above the nominal reference,
including bias. Each time in seconds must occur exactly once in
the schedule and can be supplied only once. In addition to the
free-reading margin, `causal.observed_holdout` compares these fixed
values to each hypothesis on both grids, then to both hypotheses
together. Retained samples, calibration and split still impose the
joint ambiguity constraints even in each separate comparison.
A positive extra radius rules out that fit in this conditional set.
The two individual optima may use different gains or offsets. An
overlap cannot validate a physical model or establish the actual
temperature history.

把 `--holdout-s .02` 换为上述两个指定读数选项。数值仅作示例，单位 K，
相对标称参考温度，含偏置。时刻单位秒，须在时间表中唯一且不得重复
指定。除自由读数余量外，分别检验两假设各自的双网格以及两者同时
拟合这些读数所需的附加半径。即使分开检验，保留样本、标定与分流
仍要求联合不可区分。正值仅排除此条件集合下的拟合。两项分开最优
可能使用不同增益或偏置，重叠不能验证物理模型或确定真实温度历程。

### Integrated relocation budget / 转移能量约束

Repeat the free 20 ms holdout with 30 mW imbalance and add
`--spill-energy-J 1.4e-8`. This independent assumption limits the
actual energy reaching the patch from the bead heater after gain,
over a whole pulse, in joules. Keep the instantaneous fraction and
normalized spatial constraints. Let u be relocated power divided by
100 mW and U the maximum gain times the fraction limit. For a causal
heating duration t, use ∫u² dt ≤ min(tU², UE / 0.1 W) in the thermal
energy estimate. A full-strength burst followed by zero can saturate
this integral bound, even for small average power. Each sample uses
a separate worst case, so the result can still overestimate errors
for one common history. Omitting this option keeps the old costs.

按 30 mW 半区差重跑 20 ms 自由留出，增加上述选项。E 是经增益后
整次脉冲从珠加热器实际转移至斑块的能量上限（J），属额外独立假设。
仍限制瞬时转移比例与归一化空间分布。设实际转移功率除以 100 mW
为 u，增益上限乘转移比例上限为 U，因果加热时长为 t，采用上式
约束热能估计中的平方积分。即使平均功率很小，满幅短脉冲仍可能
达到该积分界。各时刻分别取最坏值，对共同历程仍可能高估。不指定
此项时保留原代价。

### Retained samples alone / 仅凭保留样本的判别

In the integrated energy example try 0 and 5e−9 J. If the holdout
radius has no verified optimum, remove the withheld samples entirely
and minimize a common extra reading radius on the retained times.
A positive verified `retained_extra_radius_K` means that even
unlimited errors at the withheld times cannot restore a common fit.
The extra radius on those withheld samples remains undefined. Failed
basis recovery alone gives no exclusion. This diagnostic keeps every
original allowance unchanged in the study.

上条能量约束改试 0、5e−9 J。若留出半径未能核实最优值，去掉全部
留出时刻，求保留时刻共同附加读数半径的最小值。核实为正意味着
即使不限制留出误差也不能恢复共同拟合，留出附加半径仍无定义。
找不到最优基本身不构成排除证据。诊断不改变原研究的允许量。

For 0, 5, 6 and 7 nJ the retained samples alone require another
2283.95, 348.80, 168.20 and 2.11 nK respectively. At 8 nJ a common
retained fit exists. The 20 ms holdout then needs another 18.42 µK.
All are conditional on the stated synthetic energy and shape bounds.

0、5、6、7 nJ 时仅保留样本就分别还需 2283.95、348.80、168.20、
2.11 nK。8 nJ 时保留集已有共同拟合，20 ms 留出读数还需 18.42 µK。
均以给定合成能量与空间形状约束为条件。

### Energy boundary in one fit / 一次优化求转移能量边界

Add `--energy-limit` to the 30 mW imbalance, free 20 ms holdout
example. Keep the fixed split resolution. With q = √E (√J), bound
each relocation error by the lesser of its time-limited plateau and
a line in q. Round the slope upward and add 10⁻¹⁸ K on the line to
cover the pointwise root ceiling. Each pair of predictions then needs
four linear inequalities, one for each combination of limits. Minimize
nonnegative q, verify the primal and dual with rational coefficients
and square the optimum. `energy_boundary` uses the full schedule,
`retained_boundary` omits held-out times. Both use free readings,
regardless of any supplied observations or fixed energy for separate
tests. Below the boundary, no common fit exists under these assumptions.
Reaching it permits overlap of the enlarged error envelopes only.
An incompatible plateau or unverified basis remains unresolved.

在半区差 30 mW、自由留出 20 ms 的算例中加上该选项，固定分流精度。
用 q = √E，把每项转移误差界写成时长平台值和 q 的一次函数两者较小
者。斜率向上取整，直线另加 10⁻¹⁸ K 覆盖逐点开方进位。每对预测
对应四条线性不等式。最小化非负 q，用有理数核实原始和对偶解，再
平方。两项结果分别使用完整时序与保留时序，均为自由读数，与单独
指定的能量、读数检验分开。低于边界则在给定假设下不存在共同拟合，
达到边界仅意味着放大的误差外包允许重叠。平台仍不相容或最优基
无法核实时保留未决。

### Saturated energy limits / 能量增加至饱和

If no energy optimum was verified, repeat the fit with just the
constant ceilings on the relocation errors. A positive verified
`plateau_extra_radius_K` proves the envelopes remain separate at
arbitrarily large energy under the instantaneous limits. Otherwise
keep the failure unresolved. Try 20 and 30 mW imbalance.

`active` identifies exact equalities at one recovered solution.
The ordered difference uses zero-based prediction indices in
hypothesis-major, then grid order. Each energy flag indicates a
positive slope in √E on that side. False denotes a constant cap.
At the plateau the equalities include the extra reading radius.
Ties need not identify a unique limiting sensor or experiment.

若未核实能量最优值，只保留瞬时限制给出的转移误差常数上限，再求
共同读数半径。若核实额外半径为正，能量限额任意增大外包仍分离。
其余失败保留未决。可试 20、30 mW 半区功率差。等号行按一个已核实
解列出，左右预测从零开始编号，先按假设再按网格排列。两侧能量标记
为真表示该侧对能量平方根有正斜率，假表示常数上限。平台检验的等式
包含额外半径。并列等号不代表唯一决定性传感器或实验。

### Reading allowance sensitivity / 读数误差半径敏感性

In the energy boundary output, `support.by_time` groups nonzero
dual weights by time. Let z be the minimum square root of energy
(√J) or the plateau extra radius (K), as indicated by
`support.objective`. Increase the reading allowance on every
prediction at time i by dᵢ K. Holding the rest of the model
fixed, the new objective obeys z′ ≥ z − Σ wᵢdᵢ. The weight wᵢ is
twice the total multiplier of that time's pulse inequalities,
because each difference involves two readings. Omitted times have
zero weight for this particular verified dual. Use the lower
endpoint of z and the upper endpoints of weights for nonnegative
increases. For the energy objective, clip a negative bound to zero
before squaring. Ties can admit other duals. A basis change can
make the inequality strict.

能量边界结果按时刻汇总非零对偶权重。设 z 是能量平方根（√J）或
平台附加半径（K）的最小值。若时刻 i 各预测的读数半径同时增加
dᵢ K，其余条件不变，则新目标满足上式。每对读数差涉及两次半径，
故 wᵢ 是该时刻全部脉冲约束乘子之和的两倍。未列时刻仅在这组已
核实对偶解下权重为零。非负增量时用 z 下端点及权重上端点。能量
目标的负下界先截为零再平方。并列约束可能有多组对偶解，换基后
不等式可能严格成立。

### Time-dependent relocation / 转移功率随时间变化

Use the 30 mW, free 20 ms example at 10 nJ. Add
`--spill-window 0 .025 .5 --spill-window .025 .05 1`
or interchange the two scales. Each ordered disjoint interval is in
physical seconds after the pulse start. Its scale multiplies the
instantaneous fraction ceiling. Zero is assumed outside these windows
and heating still ends at the uncertain physical cutoff. The optional
schedule must already enclose any uncertainty in its edges.

Clip each interval at the latest causal age. For normalized power u
bounded by U on one interval, ∫u² dt ≤ U∫u dt. Spend the available
energy first at the largest U, filling its duration before proceeding
to smaller caps. Full-cap bursts attain this integral bound. Each
observation can use its own worst placement, so the common-history
uncertainty may still be smaller. The optional affine energy search
uses the largest causal peak for its slope and the full schedule for
the plateau. It can overestimate the direct integral at intermediate
energies when several caps differ.

30 mW、自由留出 20 ms、10 nJ 的例子中加上述选项，另试对调两个
比例。按实际脉冲开始后的物理秒给出有序不重叠区间。比例乘以瞬时
转移比例上限，其他时间按零处理，仍受实际关断时刻约束。窗口边沿
的可能误差须预先纳入给定范围。逐观测以因果时长截断各区间，按
归一化功率上限从高到低分配能量，优先填满较高区间的时长。满幅
短脉冲可达到上式积分界。各观测分别取最坏布置，共同历程误差可能
更小。可选仿射能量搜索用因果区间内最高峰值求斜率，用完整允许
时序求平台；多档上限时，中间能量下可能高估直接积分。

At scales (0.5, 1) and (1, 0.5), the full-schedule margins are
+805.30 and +752.65 nK, with 20 ms extra radii of 16.74 and
15.65 µK. The same energy limit does not fix the causal envelope.

比例依次为 (0.5, 1) 与 (1, 0.5) 时，全时序余量约 +805.30、
+752.65 nK，20 ms 附加半径约 16.74、15.65 µK。同一能量限额不能
唯一确定因果包络。

### One energy history per hypothesis / 每个假设共用一条能量历程

Add `--shared-spill 8` to the two-window 10 nJ example above. Compare
`shared_spill.extra_radius_K` with `remaining_K` and
`shared_holdout.extra_radius_K` with the original free holdout result.
The latter study keeps all other samples fixed. Each model can use a
different history but its grids and readings share it. Divide windows
at every latest causal age. For energy Eᵢ in a segment with normalized
power cap Uᵢ, its contribution to ∫u² dt is at most 10 Uᵢ Eᵢ in SI.
Bound each Eᵢ by duration × 0.1 W × Uᵢ and enforce the total budget.
For a prefix, divide its summed contribution by the original independent
maximum to give x. Bound the error fraction by 1 and (x/a+a)/2 for
a = 1/N, …, 1 with N tangent divisions. Zero independent costs stay
zero. Doubling N retains all previous inequalities. Only a positive
verified lower bound excludes overlap under these assumptions. Spatial
shapes, error signs and the actual filtered temperature response need
not be jointly attainable. No measured data are involved.

在上述双窗 10 nJ 例子加此选项，分别比较完整时序余量和自由留出附加半径。
留出时其余读数条件不变。两假设可有不同历程，各自两网格和所有读数共用
分段能量。按最晚因果时刻切窗，各段受归一化功率上限、时长及总能量限制。
前缀的平方功率积分上界除以原独立最大值得 x，用上述 N 条平方根切线及
原上限限制误差半径，原零误差保持为零。N 翻倍时保留原有约束。仅核实的
正下界支持条件分离。空间分布、误差符号和实际滤波温度响应未必可同时
实现。仅为合成计算。

With the same two windows and 10 nJ limit, set `--shared-spill 16`
and replace `--holdout-s .02` with
`--observed-change .02 .391 --observed-change .06 .453`.
In `shared_observed_holdout` the retained samples and specified changes
share the same energy variables within each model. Report the extra
reading radius in K separately for each hypothesis and jointly. A
positive lower bound excludes that fit under the retained constraints.
Separate minima may use different calibrations or allocations. These
illustrative numbers are synthetic, and overlap cannot establish a fit.

在同一双窗及 10 nJ 条件下改用 16 条切线和上述两个指定留出温差。
同一假设的保留读数和指定温差共用各段能量。分别及联合报告所需附加
半径（K）。正下界在保留集约束下排除相应拟合。分开最小时校准及
能量分配可能不同。仅为合成输入，外界重叠仍未决。

### Tangent error / 切线误差

`root_model_K` brackets the minimum extra radius with the square-root
constraint restored, keeping the original rounded cost coefficients.
At the verified LP solution, fix every segment energy and nuisance
parameter, then cap each error fraction at √x rounded down to a
multiple of 10⁻¹⁸. Add the largest remaining target violation divided
by two for prediction pairs or one for a specified reading.
`root_gap_upper_K` bounds the resulting relaxation gap. If any retained
constraint fails this repair, keep the lower bound and report
`root_upper_unresolved`. This bounds the tangent approximation only.
No spatial or temporal discretization error is included.

固定线性规划核实解的各段能量及干扰参数，将误差比例截到向下取整至
10⁻¹⁸ 的 √x。对预测对取剩余违反量的一半，对指定读数取全部，最大
非负值给出附加半径修补量及松弛间隙上界。若保留条件失效，仅保留下界
并标记上界未决。区间针对恢复平方根条件且沿用原舍入系数的模型，仅
评估切线近似，未计时空离散误差。

### Fixed calibration data across refinements / 固定校准数据加密

Reuse `cal.json` from the joint readout example without changing the
observations. Refine the transverse modes and the P1 wire separately.

```sh
python -m benchmarks.panel_contact_clock cal.json --modes 80 40 > modal80.json
python -m benchmarks.panel_contact_clock cal.json --q2 16 40 16 --wire-cells 512 > wire512.json
```

Keep the other record fixed in `panel_common_calibration` and
`panel_joint_readout`, regenerating the common calibration for each
pair. The default counts are 64 by 32 modes and 256 wire cells on
the Q2 path. The modal path uses distributed wire admittance.
Preserve skipped fits. The comparison does not bound the continuum
error or the inverse-transform error.

复用原校准观测，分别细化横向模态数和 P1 导线单元数。另一记录保持原样，
每对先重算共用校准，再做联合读数研究。模态路径默认 64×32 项并用分布
导纳，Q2 板路径默认导线 256 格。保留跳过的拟合。差值不能作为连续体
或逆变换误差上界。

To isolate the follow-up pulse from refitting, pair these files with
the default modal and Q2 runs respectively. Use 3 ms as the reference.

```sh
python -m benchmarks.panel_grid_change .003 a.json modal80.json
python -m benchmarks.panel_grid_change .003 b.json wire512.json
```

At each recorded lag, cutoff and gain jump time, subtract the original
response from the refined response. Hold both gains fixed across grids
and times and evaluate every vertex of the admissible gain polygon.
`contrast_change_K` subtracts the reference difference **before**
taking extrema. A fixed bias cancels. Reported intervals span sampled
timings only, excluding any refitting, relocation and clock drift
beyond the stored samples. In the synthetic example the largest raw
changes are about 98.37 µK for modal refinement and 0.334 µK for
wire refinement. A small tangent gap cannot certify spatial accuracy.

将默认模态及 Q2 结果分别与上述文件配对，以 3 ms 为基准。按存档滞后、
关断和增益跳变时刻，计算细档减原档。每对增益在两网格及各时刻固定，
遍历允许多边形的全部顶点。先扣除基准差再取极值，固定偏置相消。
仅覆盖离散时序，未含重拟合、热量转移及额外时钟漂移。合成原始读数
最大变化分别约 98.37 和 0.334 µK。切线间隙小不能证明空间精度。

## Nonmatching temperature grids · 非匹配温度网格

```sh
os-physics examples/thermal_overlap.json --fields source_J,target_J,difference_J,target_coverage_error
```

The thermal_overlap model accepts mesh parameters directly for source
and target. Supply the rise_K array in source node order, x fastest.
Use full grids when calling operators. This synthetic kink has an exact
volume-mean rise of 0.32 K and stores 0.64 J on each grid.

thermal_overlap 模型允许 source、target 直接传入网格参数。rise_K 按
源网格节点顺序给出，x 最快。调用 operators 时传完整网格。合成折线
温升的体平均为 0.32 K，两套网格各储热 0.64 J。

```python
from os_physics import mesh, thermal_overlap
box = dict(size_m=[.02, .01, .01], frame="shoe")
fine = mesh.solve([2, 1, 1], **box, axis_fractions={"x": [0., .2, 1.]})
other = mesh.solve([1, 2, 1], **box, mirror_axes="y")
rise = [max(x/.02 - .2, 0.) for x, y, z in fine["nodes_m"]]
r = thermal_overlap.solve(fine, other, rise, capacity_J_m3K=1e6)
print(r["source_J"], r["target_J"])  # both 0.64 J within roundoff
print(r["cell_mean_K"], r["target_coverage_error"])
```

Pass two unedited cuboid grids with identical frame, origin and size.
This Python operation accepts grading and mirrored splits. It clips source
tetrahedra against target barycentric half spaces, integrating P1 products
exactly apart from floating-point errors. The default nodal average preserves
the temperature range to roundoff. Set fit=True for the consistent L² fit
that reproduces affine fields but can overshoot. Both preserve total heat
for constant volumetric capacity. For linear thermal loads on constant-strain
tetrahedra, use cell_mean_K directly in target cell order. Averaging the
returned nodal values on each tetrahedron can give different loads. The
returned cell_variance_K2 combines centred volume moments of the clipped
temperature pieces. Keep it alongside the mean for [elastic energy](solid.md).

Check difference_J (target minus source) and both coverage errors, the largest
absolute fractional volume defect per cell on each mesh. These diagnostics
are not error bounds. For repeated snapshots, operators(fine, other) returns
CSR cross_m3 (target by source), gram_m3 (target mass), cell_mean, independent
source nodal volumes source_m3 and signed cell coverage errors. Work scales
with the number of candidate cell pairs and cut pieces. Test smaller grids
first when the axes have very different resolutions.

输入同一坐标系、原点和尺寸下两个未经修改的长方体网格，允许分级间距
和镜像剖分。此 Python 接口用目标四面体重心坐标半空间分割源单元，
对 P1 基函数乘积积分，除浮点误差外精确。默认节点平均保持温度范围。
fit=True 采用一致 L² 拟合，可再现仿射温场但可能越界。体积热容恒定时
两者均守热。常应变四面体的线性热载可直接用按目标单元排列的
cell_mean_K，若另取回传节点的单元均值，热载可能不同。cell_variance_K2
由各切块的温升中心矩按体积合并，可配合均值计算[弹性能](solid.md)。

核对 difference_J（目标减源）及两个覆盖误差（各自单元相对体积偏差
绝对值的最大值）。这些诊断不构成误差界。重复使用时可调用 operators，
取得交叉矩阵 cross_m3（目标行、源列）、目标质量矩阵 gram_m3、单元均值
矩阵 cell_mean、独立计算的源节点体积 source_m3 及有符号单元覆盖误差。
成本取决于候选单元对和切块数，轴向分辨率差异大时宜先试小网格。

### First moments of temperature / 温度一阶矩

cell_covariance_K gives four values per target tetrahedron in local vertex
order. With volume averages ⟨·⟩ and barycentric coordinates λᵢ these are
cᵢ = ⟨(λᵢ−1/4)(ΔT−⟨ΔT⟩)⟩. They sum to zero. The best affine L² fit on
that cell has vertex temperatures ⟨ΔT⟩ + 20cᵢ and variance 20 Σcᵢ², which
can be smaller than cell_variance_K2. These are local moments and do not
enforce continuity. Use them for thermal work against affine strain.
For repeated fields the CSR operator cell_covariance has row 4j+i for
vertex i of cell j. The single-field solver subtracts a cell-local
reference before accumulating moments to reduce cancellation.

cell_covariance_K 按目标四面体的局部顶点顺序给出四个数。以 ⟨·⟩
表示体积平均，λᵢ 为重心坐标，cᵢ = ⟨(λᵢ−1/4)(ΔT−⟨ΔT⟩)⟩，四项
之和为零。单元内仿射 L² 拟合的顶点温差为 ⟨ΔT⟩ + 20cᵢ，方差为
20 Σcᵢ²，可小于 cell_variance_K2。局部矩不要求跨单元连续，可用来
计算仿射应变下的热功。重复求解的稀疏算子 cell_covariance 第 4j+i 行
对应单元 j 的顶点 i。单场接口先减局部参考再累计，以减小消减误差。

### Check the original thermal field locally / 复核原热场局部读数

```sh
python -m benchmarks.thermal_regions --source --emit 1 | os-physics - --fields thermal_regions/inner
python -m benchmarks.thermal_regions --source --emit -1 | os-physics - --fields thermal_regions/inner
```

Pass thermal_overlap the same thermal_regions dictionary used in
[solid](solid.md#stress-over-a-smaller-volume--子体积平均应力). Each
subtetrahedron is cut against the original P1 source mesh. Inspect
coverage_error (sum of piece volumes divided by requested volume, minus
one) before using rise_K and variance_K2. These normalize by the actual
covered volume. The target nodal fit is unused. In the synthetic pair
the means are 14.75 and 5.25 K, both with variance 0.9375 K². Given
identical regions, source field and mechanical moments, add
stress_per_K_Pa times (source regional rise minus solid regional centre)
to the solid regional stress centre to recover the mean for this source
and fixed displacement. This comparison omits mesh and clipping errors.

在 thermal_overlap 传入与 solid 相同的 thermal_regions 字典。
把各子四面体按原一次热网格裁切。先查 coverage_error（各片体积和
除以请求体积再减一）。rise_K 和 variance_K2 按实际覆盖体积归一，
不依赖目标节点拟合。上述合成例的均值为 14.75 和 5.25 K，方差均为
0.9375 K²。确保区域相同且力学单元矩来自同一源场，用源区域温升
减去 solid 区域温升中心，乘 stress_per_K_Pa 再加区域应力中心，
可得该源场和固定位移下的平均应力。未计网格与裁切误差。

### Transfer and solve a solid in one call / 从温场传递直接求实体应力

```sh
os-physics examples/thermal_solid.json --fields mechanics/thermal_regions/inner,mechanics/thermal_region_weights/contrast,mechanics/elastic_energy/solid_J
```

Set mechanics on thermal_overlap for a one-way static [solid](solid.md)
solve with the target mesh. Supply target material_ids, materials and
fixed, and optionally other compatible solid arguments including order
and thermal_region_weights. Give thermal_regions only at the top level.
Geometry, frame and temperature arguments in mechanics are rejected.
Use temperature changes relative to the stress-free state.

The static loads use transferred cell moments, independent of fit.
Under mechanics the cell stresses remain averages. Each requested
volume and weighted combination keeps its moment-based centre and radius.
resolved_rise_K and resolved_stress_Pa instead evaluate mean changes and
stresses with the retained piecewise linear source temperature. The
displacement stays on the chosen mechanical mesh. Check regional and
mesh coverage. No estimate of discretization error or thermal feedback
is included.

The clamped example above gives −14 MPa mean xx stress in the full cell
and −20.65 MPa over the smaller volume. Their signed contrast is
−6.65 MPa. Replacing each rise by 20 K minus itself reverses the
contrast and retains the 4.396 mJ total elastic energy.

在 thermal_overlap 加入 mechanics，在目标网格上单向求静力。提供目标
material_ids、materials 和 fixed，可加 order、thermal_region_weights
等兼容的实体参数。thermal_regions 只在顶层给出。mechanics 不再接受
几何、坐标系或温度参数。温升以无应力状态为基准。

静力载荷取传递的单元矩，与 fit 无关。mechanics 下的单元应力仍为
平均值。各请求体积与加权组合保留基于矩的中心和半径，另用
resolved_rise_K、resolved_stress_Pa 给出保留原分段线性温场时的
平均温升与应力。位移仍在指定力学网格上求解。须查区域和网格覆盖，
未估计离散误差，也无温度反馈。全约束例中整单元 xx 平均应力为
−14 MPa，子域为 −20.65 MPa，差 −6.65 MPa。每个温升改为 20 K
减原值后差值反号，弹性能仍为 4.396 mJ。

### Peaks between mechanical nodes / 力学节点之间的峰值

```sh
os-physics examples/thermal_solid.json --fields mechanics/stress_extrema/cells/0,mechanics/stress_extrema/mean_difference_Pa
```

Set stress_extrema to true with mechanics to keep the clipping pieces
during the solve. This uses additional memory proportional to their
count. Each target cell reports min_Pa and max_Pa in xx, yy, zz, xy,
yz, zx order. principal_min, principal_max and von_mises_max each
include an attaining stress tensor and reference point in metres.
Ties can produce different locations. On an element boundary each
cell uses its own strain and material.

For constant material properties, P1 or P2 displacement gives at most
affine strain on a mechanical tetrahedron. Source temperature is affine
on a thermal tetrahedron. Thus each stress on their intersection is a
convex combination of vertex stresses. The largest principal stress,
negative smallest principal stress and von Mises stress are convex in
stress, so their maxima are attained at vertices too. The mean stress
reintegrated over pieces is checked against the cell result through
mean_difference_Pa, the largest absolute component discrepancy.

The clamped example has 10 K rise at all eight mechanical vertices yet
reaches 16 K at x = 10 mm, with −22.4 MPa minimum principal stress.
The stress is hydrostatic, so von Mises stress vanishes up to roundoff.
These are extrema of the discrete fields. Actual peaks, singularities,
clipping and mesh errors remain unbounded by this calculation.

配合 mechanics 设置 stress_extrema 为真，求解时保留裁切片段，额外
内存与片段数成正比。每个目标单元按 xx、yy、zz、xy、yz、zx 顺序
报告分量极值。最小与最大主应力、最大 von Mises 应力另附一处达到
极值的应力张量及参考点（米）。并列时坐标可变。单元交界两侧各用
本单元应变和材料。

常物性下，一次或二次位移的应变至多仿射，源温度在各热单元内仿射。
每个交片内的应力因此是顶点应力的凸组合。最大主应力、负最小主应力
及 von Mises 应力均为应力张量的凸函数，最大值也在顶点取得。
mean_difference_Pa 比较裁切片段重新积分的平均应力和原单元结果，
报告最大分量绝对差。

全约束例八个力学顶点温升均为 10 K，在 x = 10 mm 处却达 16 K，
最小主应力 −22.4 MPa。应力为静水型，von Mises 应力仅余舍入量。
结果只针对离散场，未约束真实峰值、奇异性、裁切和网格误差。

### Volume above a stress limit / 应力越限体积

```sh
os-physics examples/thermal_solid.json --fields mechanics/stress_extrema/covered_m3,mechanics/stress_extrema/above
```

For each named stress_limits entry supply six dimensionless components
in xx, yy, zz, xy, yz, zx order and a threshold above_Pa. This also
requests stress_extrema. Clip each piece where the dot product of these
weights with stress strictly exceeds the threshold. For normal stress
along a unit direction (a,b,c) use (a²,b²,c²,2ab,2bc,2ca).
Each reported fraction uses covered_m3. The centroid in reference
coordinates and mean excess over that volume are null at zero volume.
Threshold comparisons use computed values directly. Near a constant
plateau, roundoff can decide an entire piece.

The synthetic case tests axial compression with weights (−1,0,0,0,0,0)
and a 19.6 MPa threshold. Only the tip of the thermal peak exceeds
14 K. It takes one fifth of each of two adjacent layers in six.
Its volume fraction is 1/15, centroid (10,5,5) mm and mean excess
1.4 MPa.

stress_limits 各命名项给出六个无量纲 components（按 xx、yy、zz、
xy、yz、zx 顺序）与门限 above_Pa，同时启用应力极值。在每个交片
按权重与应力点积严格大于门限裁切。沿单位向量 (a,b,c) 的正应力取
(a²,b²,c²,2ab,2bc,2ca)。体积分数以 covered_m3 为分母，零体积时
参考形心和平均超出量为空。直接比较计算值，常量平台附近舍入可能
改变整片分类。合成例用 (−1,0,0,0,0,0) 检查轴向压缩 19.6 MPa 门限。
温升超过 14 K 的尖峰占六层中相邻两层各五分之一，体积分数 1/15，
形心 (10,5,5) mm，平均超出 1.4 MPa。

### Where can a stress peak occur? / 应力峰可能在哪里？

```sh
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),peak_band_Pa=1e-6)))' < examples/thermal_solid.json |
  os-physics - --fields mechanics/stress_extrema/cells/5
```

In the clamped isotropic example the analytic stress is hydrostatic,
−E α ΔT/(1−2ν) on each diagonal. Von Mises stress vanishes everywhere.
Different numerical builds picked different maximizing vertices with
normal stresses −22.4 and −14 MPa while reporting less than 4 nPa
von Mises stress. The original witness is still returned.

Set peak_band_Pa to a nonnegative allowance for points within that many
pascals of each **cell** extremum. For von Mises stress, maximum principal
stress and negated minimum principal stress the score is convex in the
affine stress field on each overlap tetrahedron. Its vertex interpolant
bounds it above. Keep all vertices and edge cuts of the interpolant
superlevel set, including isolated points. near_peak gives outer boxes
of coordinates and stress components, and counts surviving pieces.
Coordinates need not be jointly attainable. In this synthetic test the
1 µPa allowance recovers x from 0 to 20 mm and normal stress from
−22.4 to −8.4 MPa for von Mises, while peak compression remains near
10 mm. The allowance is a user input, with no certified rounding budget.

上述各向同性夹紧例的解析应力为静水应力，三个对角分量均为
−E α ΔT/(1−2ν)，处处等效应力为零。不同数值构建选出的峰值顶点
正应力分别为 −22.4、−14 MPa，等效应力却均不足 4 纳帕。原见证保留。
按单元指定距峰值的非负帕数，分别对等效应力、最大主应力和最小主应力
的相反数，利用凸性以叠合四面体顶点线性插值作上界。保留超水平集
顶点与边交点，含孤立点。输出位置、应力分量外包和候选片数，各分量
未必同时可达。例中 1 微帕范围下等效应力候选横跨全长，最大压应力
仍在 10 毫米附近。此范围由用户给出，未认证浮点误差。

### Stress value and display point / 应力值与显示点

For isotropic elasticity, von_mises_max now uses normal strain differences
before interpolation, minus the corresponding free strain differences.
Multiply these by 2μ and engineering shear strains after thermal correction
by μ. This cancels common pressure algebraically without a small-value cutoff.
General stiffness still uses the full tensor. The displayed point is one
maximizing vertex. tied_vertices gives the coordinate and stress ranges of
vertices tied in computed score, including duplicate representations.
A single computed location cannot establish physical uniqueness.
For isotropic elasticity tensor_peak retains the former witness computed
from rounded stresses. max_method_difference_Pa compares the methods at
matching vertices before maximizing the absolute difference. It excludes
displacement and mesh errors. In thermal_solid all six cells give exactly
zero by strain differences. The normal stress still varies with position.

各向同性弹性先在顶点取正应变差，再插值并扣除自由应变差，乘 2μ。
扣除自由剪应变后的工程剪应变乘 μ。公共静水项代数抵消，无小量门限。
一般刚度仍用应力张量。显示点只是一个极大顶点，tied_vertices 给出计算值
完全并列的顶点坐标与应力范围，含重复表示。单一显示点不能证明物理唯一性。
各向同性下 tensor_peak 保留原舍入张量见证，max_method_difference_Pa 先逐点
相减再取最大绝对差，未计位移和网格误差。thermal_solid 六格新算法均为零，
正应力仍随位置变化。

### Compare peak coordinates across builds / 跨数值环境比较峰值坐标

From the same checkout, use each Python environment in turn and save
a separate output. For example:

```sh
python -Werror -m benchmarks.thermal_peak_replay > ../first.json
# Select the second environment here.
python -Werror -m benchmarks.thermal_peak_replay > ../second.json
python -Werror -m benchmarks.thermal_peak_replay ../first.json ../second.json
```

With peak_band_Pa set, isotropic cells now include
von_mises_max/tensor_peak/near_peak computed from the rounded stress
tensors themselves. The separate strain-difference witness and box
remain available. The benchmark uses examples/thermal_solid.json and
compares each ordered pair of reports. Indices start at zero. changed
lists cells whose displayed points differ. outside_ties and outside_band
list remote witness points outside the local coordinate boxes for zero
and 1 µPa, respectively. There is no extra coordinate tolerance. Being
inside an outer box does not imply that the remote point is locally a
maximizer. A change of witness can be asymmetric under this test.
No allowance is applied to archive equality.

在相同检出版本用不同 Python 环境分别保存结果，再按上式比较。指定
peak_band_Pa 后，各向同性单元额外给出由已舍入应力张量计算的独立
近峰外盒。原应变差见证和外盒保留。脚本对合成 thermal_solid 逐有序对
核对，编号从零开始。changed 列出见证点改变的格，outside_ties 和
outside_band 分别列出对方点落在本地零带宽和 1 µPa 外盒之外的格。
不附加坐标容差，交换比较方向结果可不同。落在盒内不能证明该点在
本地也是峰值。档案相等判据保持不变。

### Near-peak volumes / 近峰体积

With peak_band_Pa, each near_peak also reports volume_inner_outer_m3.
This is the volume of a closed superlevel set relative to each mechanical
cell's own peak. A tied plane has zero volume, a constant field fills
the cell. The box alone cannot distinguish these cases.

For each overlay tetrahedron interpolate the four scores for an upper
field. For a lower field use f(r) − f(r−x) ≤ f(x), interpolating the
difference score at the vertices for each anchor r. Here f is maximum
eigenvalue, maximum eigenvalue of the negative stress, or a von Mises
norm, and x is the affine field used by that method. Intersect the
linear surrogates with the requested band by splitting edges at zero.
Keep the largest single inner region per piece to avoid double counting.
The other anchor regions may add volume. Floating arithmetic, mesh and
constitutive errors are outside the estimate.

设置 peak_band_Pa 后，每个 near_peak 给出相对本力学单元峰值的闭超水平集
内外体积，单位立方米。并列峰值面体积为零，常场占满单元。逐交叠四面体
插值顶点分数作上估，以每个顶点为锚，利用上式和差场分数插值作下估。
对最大主应力、负最小主应力和两种等效应力各自使用对应仿射场。按零点
切边取体积，每片只计最大单锚内域以免重计，可能漏掉其他锚的贡献。
未计浮点舍入、网格或本构误差。

```sh
python - <<'PY'
import json
from pathlib import Path
import numpy as np
from os_physics import solve
case = json.loads(Path("examples/thermal_solid.json").read_text())
for band in (0, 1e-6, 1e4):
    cells = solve(dict(case, peak_band_Pa=band))["mechanics"]["stress_extrema"]["cells"]
    for key in ("principal_min", "principal_max", "von_mises_max", "tensor_peak"):
        rows = [c["von_mises_max"] if key == "tensor_peak" else c for c in cells]
        print(band, key, np.sum([r[key]["near_peak"]["volume_inner_outer_m3"] for r in rows], axis=0))
PY
```

### Stress at a fixed material point / 固定材料点应力

For thermal_overlap with mechanics add named stress_points. Each
entry needs a zero-based target tetrahedron cell and point_m in the
undeformed mesh frame. At a shared boundary request each mechanical
side separately. The closed-cell membership and P1 source interpolation
use exact rational arithmetic on represented coordinates and nodal
values. No snapping is used. All containing source tetrahedra must agree.
The resulting temperature rise is rounded to float. Displacement gradients,
stress and invariants use floating arithmetic. The six stress components
are xx, yy, zz, xy, yz, zx in Pa. A point sample makes no peak claim.

```sh
python -Werror -m benchmarks.material_stress
python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),stress_points={"center":{"cell":0,"point_m":[.01,.005,.005]}})))' < examples/thermal_solid.json |
  os-physics - --fields mechanics/stress_points/center
```

给含 mechanics 的 thermal_overlap 增加具名 stress_points。每点给出从零
计数的目标四面体 cell 和未变形网格坐标 point_m。在共享边界上分侧指定
力学单元。按所存坐标与节点温度的有理值判定闭单元归属并做一次温度插值，
不吸附到边界。所有覆盖点的源单元必须给出相同温升。温升转浮点后计算
位移梯度、应力和不变量。六分量顺序同上，单位 Pa。固定点不代表峰值。

### Two materials under body load / 体载荷下的双材料

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror benchmarks/layer_stress.py
```

Run with each installed stack. Compare the unmodified JSON. This
synthetic 20 × 10 × 10 mm brick has two 10 mm segments with E of
70 and 35 GPa, zero Poisson ratio and density 1000 kg/m³. Clamp x=0,
apply −350000 m/s² along x and pull at 7 MPa on x=L. At zero rise the
exact axial stress in Pa is 350000000 x with x in metres. Continuous
piecewise quadratic displacement accommodates the change in modulus.
For each tetrahedron with j low-x vertices, the volume fraction within
350 kPa of its own maximum is the Beta(j,4−j) CDF at 0.1, since the
sum of those barycentric weights has that distribution. Each half
contributes 1e−7 m³. Compare principal maximum and both von Mises
estimates separately.

The heated case uses thermal_solid's temperature pattern with expansion
coefficients 10 and 20 ppm/K. At (10,0,0) mm the incident elements give
3.065 to 4.881 MPa von Mises at the same 16 K rise. Each vertex is
reported once per incident tetrahedron. Summing local peak bands does
not give the volume near the global maximum.

分别用各安装环境运行并比较原始 JSON。合成杆两段等长，弹性模量分别
70 和 35 GPa，泊松比为零。固定左端，上述体载荷和右端面力在零温升时
给出线性轴向应力，连续分段二次位移可表示模量跳变。每个四面体低 x 端
j 个顶点的重心权重和服从上述 Beta 分布，据此核对本单元最高值以下
350 kPa 范围的体积。两段各贡献 1e−7 m³。加热时沿用 thermal_solid
温升，两段膨胀系数为 10 和 20 ppm/K。界面同一点温升均为 16 K，
不同相邻单元的等效应力为 3.065 至 4.881 MPa。每个顶点按相邻单元
分侧记录。单元峰带体积求和与全局峰带含义不同。

### Thermal cells crossing a material interface / 热单元跨越材料界面

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_crossing`.
Keep the previous mechanical mesh and loads. Use three equal thermal
slabs along x with nodal rises 10,14,8,12 K, then bisect each slab
by linear interpolation. Only the latter grid has a plane at the
material interface. In the hot case take Poisson ratios 0.23 and 0.31.
For each vertex differentiate the three outgoing quadratic edges as
4u(mid)−3u(start)−u(end) in unit edge parameters. Solve for the
gradient, split symmetric strain into mean and deviator and apply bulk
and shear moduli. This checks stress recovery using the same solved
displacements. It does not independently verify equilibrium.

On the reference run the largest discrepancy in 48 six-component
readings was below 1.7e−8 Pa against this check and 2.8e−8 Pa between
grids. The 350 kPa local band volumes are much less resolved.
Summing the hot von Mises inner and outer volumes gives approximately
[9.397,92.285] and [10.182,90.724] mm³ respectively. The underlying
piece subdivision changed. These are sums over cell-specific thresholds.
With zero rise and zero Poisson ratios, all three volume comparisons
agree with the previous analytic per-cell values within 3e−21 m³.

保持上述力学网格与载荷。热网格沿 x 三等分，温升依次为 10、14、8、12 K，
再线性插值平分各段，只有后者对齐材料界面。热态两段泊松比取 0.23、0.31。
用顶点三条出边的二次方向导数独立重构位移梯度，分解体积与偏应变计算应力。
48 个分侧点的六分量与重构相差小于 1.7e−8 Pa，两网格间小于 2.8e−8 Pa。
沿用同一位移解，未独立检验平衡。分片改变后，各单元自身峰值以下 350 kPa
的等效应力体积内外界之和分别约为 [9.397,92.285] 和 [10.182,90.724] mm³。
冷态零泊松比三种逐单元体积与上述解析对照相差小于 3e−21 m³。

### Supporting planes for peak volumes / 峰带体积的支撑平面

With peak_band_Pa, compare near_peak.supported_inner_m3 with the
unchanged volume_inner_outer_m3. On each clipped tetrahedron take a
principal direction from each vertex and project the stress tensor
(or its negative for compression) along that direction. The Rayleigh
quotient is an affine lower estimate of the largest eigenvalue.
For von Mises use the dot product with each vertex's normalized
difference and shear vector, taking zero for a zero vector.
Clip these four linear estimates separately at the same cell threshold.
Retain the largest single volume per piece, since the regions can
overlap. Use the better of this sum and the previous inner estimate.
Floating point arithmetic and the solved field still affect the result.

Repeat the preceding command. For three and six thermal slabs the
new summed hot von Mises inner volumes are about 78.818 and 78.886 mm³.
The corresponding tensile values are 55.440 and 55.428 mm³.
The original outer estimates remain unchanged.

设置 peak_band_Pa 后可比较新增的 near_peak.supported_inner_m3 与保留的
volume_inner_outer_m3。逐交片用四个顶点的主方向分别投影应力张量，受压时
先取反。等效应力用差分与剪切向量的单位方向作投影，零向量取零。
每个仿射投影均给出下估计，分别切分后只取最大的一个体积，避免交叠重复。
逐片相加后与原内界取大。复算上一节，三格、六格的热态等效应力内界之和
约 78.818、78.886 mm³，拉伸主应力约 55.440、55.428 mm³。原外界不变。
仍受浮点舍入和位移离散误差影响。

### Two tails of one stress projection / 同一应力投影的两端

For von Mises near_peak.absolute_inner_m3 also considers the opposite
direction. If the cell threshold is positive, the two cuts
d·v ≥ threshold and −d·v ≥ threshold are disjoint. Add their volumes
for a fixed unit direction d. Maximize over directions within each
piece to avoid counting overlaps. At a nonpositive threshold the
whole volume qualifies. The principal stresses do not use this rule.

Run `PYTHONPATH=.:tests python -Werror -m unittest test_peak_volume`.
With two vertices at +1 Pa axial stress and two at −1 Pa, the fraction
at or above 0.5 Pa equivalent stress increases from the single-tail
5/32 to the exact 10/32. In the preceding layer_crossing study none
of the cold or hot volumes improved further. Floating point limits
still apply.

等效应力另报 near_peak.absolute_inner_m3。正门槛下同一方向的正负两端
不相交，可以相加。不同方向仍逐片取大，非正门槛取全体积。主应力不适用。
按上式复算，四面体两顶点轴应力 +1 Pa、另两点 −1 Pa，等效应力不小于
0.5 Pa 的体积分数从单侧内界 5/32 提高到解析值 10/32。上节双材料冷热
各组均未进一步收紧，仍有浮点限制。

### Trace a changed support volume / 定位主方向投影差异

Use four installations of the same code with the stacks from
[the replay](https://github.com/JunLin615/os-physics/issues/814#issuecomment-8232403528).
Run from the checkout. This synthetic diagnostic temporarily intercepts
one internal function. Run it in its own process.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in A B W C; do
  /tmp/check63$s/bin/python -Werror -m benchmarks.layer_axes > ../axes$s.json
done
for s in B W C; do
  /tmp/check63A/bin/python -Werror -m benchmarks.layer_axes --compare ../axesA.json ../axes$s.json
done
```

Read delta_m3 in order. On A, replace the input fields, scores, volumes
and old bounds together. Then substitute the other principal directions,
then the projected values, finally the other runtime's clipped result.
The increments depend on this order. They are diagnostic, excluding
roundoff certification. The three hot cells changing for B and W at
three slabs and the one at six slabs changed only at the direction step.
Before the repeated-vertex check, C had a different piece mask in one
cell of the three-slab run.
The A list for cell 3 includes a piece of about 3.08e−25 m³ at index 10.
Do not assume matching positions or discard it as zero.

按上述顺序，在 A 依次替换另一栈的场、分数、体积与原界，再替换主轴、
投影值、最后的截取结果。分项依赖顺序，仅用于定位。B、W 三格热态各
三处和六格各一处内界变化均发生在替换方向时。重合检查前 C 三格第 3 单元（从零计）
的分片掩码不同，A 第 10 片约 3.08e−25 m³，保留未决，不按序号强配或
把小体积当作零。脚本临时拦截内部函数，请独立进程运行。

### One repeated vertex / 重合的顶点

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_sliver`
in each of the preceding environments. For target 3 and source 8,
compare floating leaf 4 with its determinant recomputed by the 24
signed products on the same represented numbers. Rows 0 and 3 are
identical. The determinant is exactly zero, but the numerical
determinant is −2.7755575615628896e−18 on A/B/W and zero on C.
All initial barycentric coordinates and floating leaf coordinates
match across those stacks. That determinant alone changed.

The floating split produced seven leaves for this pair. Repeating
the split in rational arithmetic on frozen initial barycentric
coordinates gives six. Reconstructing those coordinates first from
the stored nodes as rationals also gives six. The latter computation
covers the exact volume of target 3 when summed over all sources.
These controls share the splitting algorithm. The raw floating
diagnostic retains zero and nonzero leaves alike.

按上式复算，目标 3、源 8 的浮点第 4 片（均从零计）第 0、3 行相同，
有理展开行列式严格为零。四栈的初始重心坐标和浮点叶坐标相同，仅此
行列式在 A/B/W 报 −2.7755575615628896e−18、C 报零。该对浮点切出
七片，冻结初始重心坐标后有理切分、按所存节点有理重建后切分均为六片。
后者汇总全部源单元严格覆盖目标 3。共用切分算法，保留原浮点零与非零叶片。

The first correction assigned zero
volume to a leaf with two identical local vertices before computing
the floating determinant. No small-volume cutoff is used. This does
not detect all coplanar configurations or establish exact geometry.
Repeat layer_axes above. Target 3 now has 13 retained pieces on all
four stacks at three slabs. All 24 hot principal support volumes per
stack are unchanged. The direction differences on B and W remain.
The raw layer_sliver control still reproduces the original discrepancy.

第一次修正先检查局部顶点是否完全相同，重合叶片体积为零。
没有设置小体积截断，不能据此识别所有共面情形。再运行 layer_axes，
三格目标 3 四栈均保留 13 片，各栈原 24 个热态主应力支撑内界均未改变。
B、W 的主方向差异仍在，layer_sliver 仍可复现原浮点反例。

### Four distinct vertices / 四个互异顶点

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.leaf_volume`.
Of 42 synthetic planar rectangles in barycentric coordinates (including
row swaps), raw LU on A gives 24 spurious positive absolute determinants.
All 42 perturbed controls survive. Clipped thermal overlap, subregion
and stress exceedance leaves now use integer minors after clearing
binary denominators. The returned fraction agrees with rounding the
independent 24-term rational expansion on all 84 controls and all
102/160 floating leaves of the three/six-slab problems. The two zero
leaves occur at three slabs. Rational clipping from stored nodes covers
each of the twelve targets in each run. The floating cuts themselves
can still move vertices, and final conversions and physical weights
can underflow. Region input conditioning checks are unchanged.

合成重心坐标矩形含行交换共 42 个，A 栈原 LU 绝对行列式误报正值 24 次，
另 42 个微扰薄片均保留。热交叠、子区域及应力超限裁切叶片改为清除二进制
分母后用整数余子式计算，最终舍入与独立 24 项有理展开一致，覆盖全部 84 例
及三、六格的 102、160 个浮点叶片。仅三格有两个零叶片。按所存节点有理
裁切，两组各 12 个目标都完整覆盖。浮点裁切仍可能移动顶点，末次换算与
物理权重仍可能下溢，输入子区域的病态检查保持原样。

### One peak for the entire mesh / 整体峰带

With `peak_band_Pa`, read `mechanics.stress_extrema.global_bands`.
The three scores are maximum principal stress, **negative** minimum
principal stress (no clipping at zero), and von Mises stress using the
cell's primary method. Subtract the difference between mesh and cell
peaks from the allowance. A negative remainder excludes that cell.
Each candidate lists its zero-based cell and volume interval. Within
each piece use the larger of the anchor and support lower estimates,
including opposite tails for norms. Sum volumes across interiors,
retaining both sides at material discontinuities. Storing the fields
until the global peak is known costs memory linear in overlay size.

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_crossing`.
For the cold rod a 350 kPa allowance below 7 MPa includes the last
1 mm, or 100 mm³, for tension and von Mises. The local bands sum to
200 mm³. In the heated rod the global von Mises interval is about
0.01121–0.39784 mm³ at three slabs and 0.01121–0.36476 mm³ at six.
Both contain only contributions from two candidate cells. These are
geometric estimates for the discrete field, excluding roundoff,
constitutive and spatial discretization errors.

指定 peak_band_Pa 后，global_bands 分别按最大主应力、最小主应力的相反数
（不截零）和逐格首选算法的等效应力计算。整体与本格峰值之差从带宽扣除，
余量非负的候选格给出从零计的编号与体积区间。逐叶取锚点及支撑内界的较大者，
范数计双尾。沿异材界面保留两侧，按内部体积相加。需要暂存场，内存随叶数
线性增长。上式冷杆 350 kPa 带在末端 1 mm，拉应力和等效应力整体体积
100 mm³，逐格局部带之和 200 mm³。热态等效应力三、六格均只有两个候选格，
整体约 0.01121–0.39784、0.01121–0.36476 mm³。限离散场几何估计，
未计舍入、本构及空间误差。

### Interface equilibrium and traction jumps / 界面平衡与面力跳跃

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_balance`.
On the same synthetic mesh, interpolate all ten Cartesian monomials of
degree up to two, integrate strain products by simplex moments and
solve a separate dense system. For each tetrahedron the fractional
axial position has a beta distribution with shape parameters given by
the numbers of right and left vertices. Conditional mean barycentric
weights divide each side's total equally. Split at physical temperature
knots and integrate the resulting degree-four or lower polynomials by
three Gauss points. This bypasses thermal overlay and production element
assembly. The material laws, loads, geometry and P2 space are shared.

On A, at three and six slabs, cold and hot, displacement differences
are below 7e−20 m and all six stress differences at 48 vertex copies
below 1.7e−7 Pa. Both solutions give ±350 N axial interface resultants
(700 N end load less 350 N right-half weight along −x), with free
residuals below 1.8e−12 N. Yet at the two interface triangles the
maximum absolute jumps in xx, xy, xz traction components on a common
+x normal are 6.672, 1.516, 1.516 MPa when hot, below 2e−8 Pa when
cold. Weak equilibrium still permits a large local discrepancy.

同网格上用十个笛卡尔二次及以下单项式插值，单纯形矩积刚度，独立稠密
求解。沿轴相对位置按右、左顶点数服从 Beta 分布，给定位置后两侧各自
均分重心权重。按实际温度折点分段，三点高斯积分至多四次多项式。
共用材料、载荷、网格和 P2 空间，另行组装力学和积分温场。A 栈三、六格
冷热态位移差小于 7e−20 m，48 份顶点六分量差小于 1.7e−7 Pa。
两解界面合力 ±350 N，自由残差小于 1.8e−12 N。但共用 +x 法向时，
两界面三角形上 xx、xy、xz 最大绝对跳跃热态约 6.672、1.516、1.516 MPa，
冷态小于 2e−8 Pa。弱平衡仍容许局部大偏差，尚需独立空间加密。

### Which direction to refine? / 细化哪个方向？

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_spatial`
uses the same three-slab thermal profile. Change only mechanical
subdivisions. Integrate the squared normal traction jump by triangle
moments, with a common +x normal. Keep every incident triangle at the
same physical corner and centre. The last axial grid aligns with both
thermal knots. Hot results on A follow. The last column uses the global
350 kPa band below each mesh's own von Mises peak.

| Grid / 网格 | Max jump / 最大跳跃 MPa | RMS / 均方根 MPa | Peak / 峰值 MPa | Volume / 体积 mm³ |
|---|---:|---:|---:|---:|
| 2×1×1 | 6.672 | 4.541 | 14.099 | 0.01121–0.39785 |
| 4×1×1 | 1.059 | 0.385 | 16.360 | 0.00211–0.76015 |
| 2×2×2 | 8.146 | 5.257 | 13.394 | 0.01026–0.04628 |
| 4×2×2 | 1.523 | 0.768 | 16.170 | 0.00161–0.01605 |
| 6×2×2 | 0.896 | 0.263 | 17.835 | 0.00038–0.00275 |

Cold volumes reproduce 100 mm³ on all five grids. Independent and
production interface stresses agree within 5.4e−7 Pa throughout.
Transverse refinement alone increases the RMS jump on both axial
grids. At the last grid centre the incident normal jumps still span
0.297–0.882 MPa approximately. The first and last hot volumes are
disjoint. Agreement of two assemblies on one mesh cannot settle the
peak, especially near corners.

固定三格热折线，只改力学网格，末档与两个热折点对齐。界面同取 +x 法向，
用三角形矩积分法向跳跃平方，固定角点和中心保留每个入射三角形。表为 A
栈热态，末列相对各网格自身等效应力全局峰值取 350 kPa 带。冷态五档
均复现 100 mm³，两组装界面应力分量差始终小于 5.4e−7 Pa。只细分横截面
反而增大两档轴向网格的均方根。末档中心法向跳跃仍约 0.297–0.882 MPa，
首末热态体积区间不相交。同网格组装相符无法确定峰值，尤其是角点附近。

### Refine the global band on fixed fields / 固定场下细分整体峰带

Supply a nonnegative integer `peak_bisections` with `peak_band_Pa`
(default depth zero). Only global estimates change. Split each unresolved
piece at the midpoint of its longest edge in the six-component field
used by its score, recompute the midpoint score, average child volume
fractions and intersect with the parent interval. Disjoint estimates
raise an arithmetic error. Read initial_m3 and evaluated_pieces per
candidate for positive depth. The latter counts active visits during
refinement including roots. Work and memory can double per level.

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_bands`.
After nine levels, the hot von Mises intervals above shrink to
0.01121–0.01297 and 0.01126–0.01283 mm³ (36 and 32 visits).
Each interval refers to one fixed discrete field. The discrepancies
between mechanical meshes in the preceding table remain.

有 peak_band_Pa 时可给非负整数 peak_bisections，默认零。只细化整体带。
对区间未闭合的片，在对应六分量场最长边中点二分，重算中点分数，取子片
体积分数均值与父区间求交。不相交报算术错误。正深度时每个候选格记录
初始区间和细分访问的活动片数（含根片），时间与内存每层可能翻倍。
上式九层后，原三、六格热态等效应力带缩至 0.01121–0.01297、
0.01126–0.01283 mm³，访问 36、32 片。固定离散场的细分无法消除上表
力学网格变化造成的差异。

### Rebind stress probes / 网格重建后重新定位应力测点

```sh
python -m benchmarks.layer_traces --emit | os-physics - --fields mechanics/stress_traces/center
```

With mechanics, pass named stress_traces such as
`{"center":{"frame":"plate","point_m":[0.01,0.005,0.005]}}`.
Use the undeformed target frame. Each sides list contains all closed
tetrahedra incident to that stored coordinate, ordered by cell number,
with material_id and the same readings as stress_points. Containment
uses exact rational tests on stored coordinates. A different frame
or outside point is rejected. No snapping or material averaging occurs.
Rebuild constraints, material assignments and tractions separately.
Each probe scans cell boxes, then checks candidate tetrahedra.

In the hot synthetic rod, the centre has four traces. Moving one float
left or right selects just two, all in the corresponding material.
The corner has eight. Within the second material there alone, axial
stress varies by over 4 MPa among cells. Changing the grid to 2×2×2
returns 24 centre traces. Cell numbers are local to each grid.

指定 mechanics 和上述 stress_traces，使用未变形目标坐标系。sides 按单元号
列出所有含该点的闭四面体，含 material_id 和原 stress_points 读数。先扫
单元包围盒，再按存储坐标有理判别。异坐标系或域外点报错，不吸附或按材料
平均。约束、材料分配及面力仍需另行重建。合成热杆中心四份读数，向左或右
移动一个浮点间隔只取对应材料两份。角点八份，仅第二材料内轴向应力差已超
4 MPa。改 2×2×2 网格中心取 24 份。单元号只在各自网格有效。

### Hold the stress threshold fixed / 固定应力门槛

For thermal_overlap with mechanics, pass `stress_thresholds` such as
`{"hot":{"criterion":"von_mises_max","at_least_Pa":14000000}}`.
Choose von_mises_max, principal_max or negative_principal_min.
The latter compares minus the smallest eigenvalue with the specified
signed threshold. Read `mechanics.stress_extrema.thresholds.hot`.
This closed comparison includes a constant field at equality. The
older stress_limits comparison for linear components remains strict.
Use peak_bisections to refine either absolute or relative volumes.

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_levels`
gives the following hot equivalent stress volumes in mm³ after six
bisections. Changing the mesh still matters with thresholds held fixed.
At 14 MPa on 4×1×1, the initial interval is about 0.670–63.464 mm³.

| Grid / 网格 | ≥14 MPa | ≥16 MPa |
|---|---:|---:|
| 2×1×1 | 0.00025–0.00037 | 0 |
| 4×1×1 | 1.295–1.933 | 0.00229–0.00326 |
| 2×2×2 | 0 | 0 |
| 4×2×2 | 0.549–0.681 | 0.00018–0.00026 |
| 6×2×2 | 2.883–3.585 | 0.13698–0.17851 |

上述 stress_thresholds 按给定应力直接比较，可选等效应力、最大主应力或
最小主应力的相反数，含等号。原线性分量 stress_limits 仍严格大于。
绝对门槛或相对峰带均可用 peak_bisections 细分。表为同一热杆细分六层
的等效应力体积（mm³）。4×1×1 的 14 MPa 原区间约 0.670–63.464 mm³。
固定门槛后网格影响依然明显，不能直接选型。

### One-sided section forces / 固定截面两侧面力

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.layer_sections --emit | os-physics - --fields mechanics/stress_sections
python -Werror -m benchmarks.layer_sections
```

In a thermal_overlap solve with mechanics, give each named stress_sections
entry the target frame, lower_m and upper_m (opposite undeformed corners,
one equal coordinate and two increasing coordinates), and side. Minus
takes the limit from smaller coordinates, plus from larger. Both return
the integral of stress times the **positive** axis unit vector in N in
xyz order, so subtract the two vectors to check traction continuity.
mean_stress_Pa uses xx, yy, zz, xy, yz, zx. For the outward force on the
upper body negate the vector. These are stresses recovered from the
displacement and source temperature, separate from nodal reactions.

The rectangle is clipped against both tetrahedral grids with rational
arithmetic on the supplied coordinates. Each polygon contributes its
area times the affine stress at its centroid (P1 temperature, P1 or P2
displacement, constant material per element). Incomplete coverage fails.
Elasticity, temperature transfer in the solve and final sums still use
floating point. Cost can grow as the product of candidate cell counts.
No uncertainty bound on the continuum solution follows from coverage.

在 thermal_overlap 的 mechanics 求解中，stress_sections 每个命名测区给出
目标 frame、未变形矩形的两对角 lower_m 与 upper_m（一坐标相等，另两坐标
递增）和 side。负号取坐标较小一侧，正号取较大一侧。两侧均按正坐标
法向给出 xyz 三分量积分力（N），上侧物体外法向力需反号。平均应力
顺序为 xx、yy、zz、xy、yz、zx，单位 Pa。按输入坐标用有理数对两网格
裁切，在各多边形重心积分分片仿射应力，覆盖不足报错。仅限逐单元
常材料、一次热场、一或二次位移。求解与最终数值仍为浮点，代价可达
两侧候选单元数量之积。结果是恢复应力积分，与节点反力分别报告。

Synthetic rod, interface at x = 10 mm. Full section force along x in N,
mean xx stress in MPa for the center [2.5,7.5]² and corner [0,2.5]² mm².
The last column uses the same corner at the clamp x = 0.
合成热杆界面全截面轴力、中心与角区轴向均应力。每对数值按负侧、正侧排列，
最后一列为夹持端同角区。冷杆五网格轴向均应力与解析解相差小于 3e−8 Pa。

| grid | full N | center MPa | corner MPa | clamp MPa |
|---|---|---|---|---|
| 2×1×1 | 556.34 / 120.71 | 5.135 / 1.357 | 5.923 / 0.620 | 3.108 |
| 4×1×1 | 340.09 / 333.91 | 3.389 / 3.290 | 3.741 / 2.932 | 5.678 |
| 2×2×2 | 536.07 / 44.41 | 4.632 / 0.416 | 7.121 / −0.263 | 0.966 |
| 4×2×2 | 366.83 / 297.27 | 3.500 / 2.786 | 3.659 / 2.459 | 1.411 |
| 6×2×2 | 345.98 / 343.27 | 3.462 / 3.188 | 3.414 / 3.313 | 2.174 |

Weak balance gives 350 N. Even with temperature knots aligned at six
axial cells, both integrated traces fall short and the center still
differs by 0.274 MPa. Keep the local sign unresolved under refinement.
弱平衡为 350 N。轴向六格对齐热折点后两侧恢复力仍偏低，中心差约
0.274 MPa。粗网格角区出现反号，不能据此判定局部拉压或空间收敛。

### Independent brick sections / 独立六面体截面

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_brick`.
Same synthetic rod, source knots, gravity, traction, clamp and rectangles.
The comparison uses tensor quadratic hexahedra with the same nodal lattice
as the tetrahedral model. It builds the isotropic weak form from products
of 1D derivative and mass integrals. Three-point Gauss rules split at
temperature knots integrate the loads and stiffness. One-sided derivatives
and partial face integrals recover the stress independently of the tetrahedral
transfer and section clipper. weak_N sums each half's interface residual.

下表用相同合成杆、热折点、重力、端面力、固定端和测区。张量二次六面体与
四面体模型共享节点位置。由一维导数和质量积分张量积组装，三点高斯积分
在热折点处分段。单侧导数与部分面域积分独立于四面体传热与裁切。
weak_N 为两半杆各自界面节点残量之和。列定义同上。

| grid | full N | center MPa | corner MPa | clamp MPa |
|---|---|---|---|---|
| 2×1×1 | 458.59 / 8.79 | 2.054 / 0.643 | 7.104 / −0.481 | −2.660 |
| 4×1×1 | 426.28 / 241.28 | 4.399 / 2.241 | 4.158 / 2.576 | −5.253 |
| 2×2×2 | 453.23 / 6.46 | 2.690 / 0.616 | 6.358 / −0.492 | −2.597 |
| 4×2×2 | 425.70 / 239.01 | 4.292 / 2.303 | 4.221 / 2.474 | −4.969 |
| 6×2×2 | 371.44 / 313.95 | 3.710 / 3.066 | 3.716 / 3.217 | −5.430 |
| 6×4×4 | 374.23 / 311.21 | 3.552 / 3.164 | 3.911 / 3.077 | −4.534 |
| 12×4×4 | 366.42 / 324.05 | 3.388 / 3.298 | 3.914 / 3.189 | −4.220 |

The cold axial means agree with the analytic values within 4e−8 Pa.
The hot weak resultants remain ±350 N but all five shared grids disagree
on the sign at the clamped corner. Neither discretization establishes
the continuum sign or bounds the spatial error.
冷杆轴向均值误差小于 4e−8 Pa。热杆弱反力仍为 ±350 N，但五组共同网格
夹持角区均与四面体反号。两种离散都未给出连续体符号或空间误差界。

### Clamp virtual work / 夹持端虚功

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_clamp`
rebuilds the loaded faces and clamps after changing the body diagonal.
For the whole clamp use a prescribed virtual axial displacement of unit
amplitude with shape w = 2[(y/L−½)²+(z/L−½)²], L = 10 mm. This quadratic
belongs to both trace spaces. radial_weak_N is minus the weighted sum
of clamp reactions, including edge nodes, expressed per unit displacement
along each Cartesian axis. radial_recovered_N integrates w times stress
on the positive x normal using degree-three triangle or tensor Gauss
integration. The unweighted versions use w = 1. The radial test covers
the entire end and has a different meaning from a corner average.

改变体对角线后重新绑定面载和约束。夹持端全域虚位移形状取上述二次权，
两种离散都能精确表示。radial_weak_N 取含中点的夹持节点反力加权和的
相反数，按三个方向单位虚位移折算为 N。radial_recovered_N 按正 x 法向
用三次精度三角公式或张量高斯积分加权面力。另报常权总力和四个独立角区，
全端面二次权与局部角区的物理含义不同。

| Hot grid / 热杆 | corner xx min…max MPa | total recovered x N | radial weak x N | radial recovered x N |
|---|---|---|---|---|
| 6×2×2 original P2 | −3.541…+2.174 | 86.83 | −116.50 | −10.84 |
| 6×2×2 yz P2 | +2.249…+2.249 | 270.84 | −113.59 | +78.58 |
| 6×2×2 xyz P2 | +2.246…+2.246 | 270.76 | −113.61 | +78.52 |
| 6×2×2 Q2 | −5.430…−5.430 | −75.11 | −109.45 | −115.56 |
| 6×4×4 Q2 | −4.534…−4.534 | −77.64 | −103.18 | −111.15 |
| 12×4×4 Q2 | −4.220…−4.220 | −39.81 | −101.21 | −112.78 |

The applied force cancels gravity so total weak force is zero.
Mirroring restores symmetry while the integrated force error grows.
Even the smoother weak quantity moves with refinement. The synthetic
data establish neither a spatial error bound nor a local stress sign.
外力与重力抵消，常权弱反力为零。镜像恢复了对称性，恢复面力总误差
反而增大。较平滑的虚功读数也随加密移动。仅合成对照，空间误差界与
局部应力符号仍未确定。

### Rational clipping on small grids / 小网格有理裁切

Pass `rational_clip=True` to thermal_overlap.operators or solve (JSON
`"rational_clip": true`). The default keeps the original floating cuts.
For whole-cell transfer the option forms barycentric coordinates from
the stored binary positions, splits edges and compares the two exact
volumes of every positive piece. It requires zero unallocated volume in
every source and target cell. rational_coverage reports the counts and
smallest piece in m³, rounded to float. Nonzero piece volumes or positive
cross-moment terms rounding to zero raise ArithmeticError. Subdivision
depends on direction. Even the smallest piece is not a physical feature
size. Fractions can be expensive. Whole-cell transfer moments, coverage diagnostics,
the mechanical solve and stress scores remain floating point. Geometric coverage gives no bound on these errors.

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_rational`
checks two slab grids, a change from 2×2×1 to 3×1×2, a graded mirrored
pair and adjacent binary breakpoints along x and y. Forward / reverse
piece counts are 100/97, 160/214, 1816/1558, 1649/1230 and 403/397.
The last reverse direction retains a 6.83e−134 m³ piece. On this run,
rational cuts still leave up to 3.98e−23 m³ difference between transposed
cross integrals and up to 6.78e−15 J imbalance for the synthetic affine rise.

在 thermal_overlap 的 operators 或 solve 中开启 rational_clip，可按已存储
二进制坐标有理裁切整格传热交叠体，默认仍用原浮点路径。每片分别按两侧
重心坐标核体积，逐格核源与目标剩余体积严格为零。rational_coverage 报告
数量与转为浮点的最小片体积。非零片体积或正交叉矩项下溢到零时报错。
上列命令复算两种分层、变网格、非均匀镜像和双轴相邻浮点断点。正反方向
划分不同，末组反向保留 6.83e−134 m³ 子片，不能解释成物理特征尺度。
有理运算较慢。整格覆盖误差读数、传热矩、力学解与应力分数仍用浮点，交叉矩转置差和热账差最高约 3.98e−23 m³ 与 6.78e−15 J。

### Can one meter explain both sections? / 两个测区能共用一套标定吗？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.layer_meter --emit 91.5 | os-physics - --fields mechanics/section_meter
python -Werror -m benchmarks.layer_meter
```

Use section_meter in a thermal_overlap model with stress_sections.
Record the reading provenance in source. Select a global component axis
(x, y or z) of **positive-normal force** for all sections. Give closed
gain and zero_N intervals, a nonnegative model_error_N for every named
section, and observations keyed by measured section. Each observation
has value_N and nonnegative error_N. Leave unmeasured sections out of
observations to predict them. The indicated reading is

    gain × (computed component + model deviation) + zero_N + reading error.

One positive gain and zero apply to all readings. The deviations and
reading errors range independently within their respective absolute
limits. This assumes an equivalent calibrated measurement without added
sensor stiffness. Internal cuts may require an indirect observation
model. Correlated model errors, overlapping footprints and sensor
perturbations need separate checks.

At fixed gain every reading bounds zero by two affine lines. Compare
every lower line with every upper line to restrict gain. Project at the
endpoints and all envelope kinks, using exact ratios of the supplied
numbers and computed floating forces. Compatible reports include an
exact rational calibration witness and outward-rounded held_out_N
intervals for each predicted indication **before** new reading error.
They are marginal ranges. The witness strings are fractions. For a
conflict each pair names a lower and an upper zero constraint, with
null for a prior range. Parallel bounds report a positive gap in N.
The calculation can take cubic time in the number of observations.

在 thermal_overlap 的 stress_sections 上加 section_meter。source 记录来源，
axis 统一选择正法向积分力的全局 x、y 或 z 分量。gain、zero_N 给共用正增益
和零位的闭区间，model_error_N 对每个测区给非负模型偏差半宽。observations
按已观测测区名给 value_N、error_N，分别为示值和读数误差半宽。示值为
增益乘（计算力加模型偏差）再加零位与读数误差。各区误差独立取值。
假定仪器等效测力且不扰动刚度，内部切面如何观测需另建模型，相关误差、
重叠区域和测量扰动需另核。

给定增益后每条观测产生零位上下直线，逐对消元得到增益范围。在端点和
包络折点投影，以输入及计算力的精确有理表示判定。witness 为分数字符串，
held_out_N 为未观测示值各自向外取整的范围，未加新读数噪声。冲突对依次
指零位下、上界来源，null 为先验，平行冲突给差额 N。最坏耗时随观测数立方增长。

In the synthetic cold rod, 4 and 83.5 N each fit separately, but their
common gain would have to fall below 0.98. Replacing 83.5 by 91.5 N
allows a full-section indication of 353.2202–354.7803 N. In the hot
rod the original pair fits only on 4×2×2 among the five grids. The
assumed 0.01 N deviations have no spatial error guarantee.
合成冷杆 4 与 83.5 N 分别可行，联合要求增益低于 0.98。改为 91.5 N 后
留出全截面示值为 [353.2202,354.7803] N。热杆原读数仅在五网格中的
4×2×2 联合可行。0.01 N 是假设半宽，不能据此排除真实设计。

### Required model discrepancy / 判定改变所需的模型偏差

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_margin`
checks the same twelve synthetic comparisons with an independent linear
program. section_meter.minimum_extra gives the smallest additional force
half-width that would make the observations compatible. Each section
may deviate independently by this extra amount. Original model_error_N,
reading errors, prior calibration and compatible remain unchanged.

For each lower and upper zero pair c + mg ≤ d + ng, an additional
half-width δ on each of the k observed rows in that pair gives
δ ≥ [(c−d)/g + m−n]/k. The prior zero interval alone needs no widening.
Minimize the upper envelope of these lines and zero over 1/g. The
extra_N interval encloses the exact rational exact_N. The gain and
zero_N strings witness the hypothetical enlarged model. A positive
δ measures disagreement conditional on these assumptions. It does not
estimate actual model uncertainty or establish a cause.

上列命令以独立线性规划核验原十二组合成输入。minimum_extra 计算要使
观测相容，各测区模型力半宽最少需额外增加多少，偏差方向可独立选择。
原 model_error_N、测量误差、标定先验和 compatible 判定保持不变。
对每对零位上下界按上式构造增益倒数的直线，k 为该对涉及的观测约束
数。最小化这些直线与零的上包络，得到 exact_N（精确分数）、extra_N
（外包区间）与假设扩展后的增益、零位见证。正值只量化条件冲突，
不能推断误差来源或实际模型精度。

| grid / 网格 | 83.5 N extra / 附加 N | 91.5 N extra / 附加 N |
|---|---|---|
| cold / 冷 2×1×1 | 3.076735 | 0 |
| hot / 热 2×1×1 | 32.846513 | 24.683248 |
| hot / 热 4×1×1 | 21.089587 | 21.089587 |
| hot / 热 2×2×2 | 20.287745 | 12.124480 |
| hot / 热 4×2×2 | 0 | 3.447620 |
| hot / 热 6×2×2 | 2.373578 | 6.295146 |

### Energy estimate for the weighted reaction / 加权反力的能量估计

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_work_bounds`
uses the same synthetic rod and radial clamp shape. Let V be the closed
space of elastic stresses generated by compatible strains with zero
clamp displacement. Use the compliance inner product and projection P
onto V. Take any conforming displacement u (zero clamp) and lift v
(prescribed radial x displacement on the clamp). Let σ(u) include
thermal strain and Cε(v) be purely elastic. Take equilibrated stresses
t for the physical loads and r for zero loads, with arbitrary clamp
tractions. Write A = σ(u) − t and B = Cε(v) − r.

For external work ℓ excluding reactions, the trial reading is
J₀ = ℓ(v) − ⟨σ(u), Cε(v)⟩ per unit amplitude. Equilibrium makes P A
the physical stress error and P B the correction to the homogeneous
elastic lift. Thus J − J₀ = ⟨P A, P B⟩. Since 2P−I is an isometry, the
center is J₀ + ⟨A,B⟩/2 with radius ‖A‖ ‖B‖/2. The direct evaluation
uses the base stress σxx = 350e6 x Pa for x in metres. Its zero clamp
traction allows J₀ to be evaluated by pairing the stress difference
with Cε(v). Compare the independent assembled residual weak_N.

Use Q2 trial fields. Minimize both mismatch norms over divergence-free
Airy additions on xy and xz planes, then also yz. Axial cubic Hermite
potentials have continuous value and slope and vanish with their slope
at the loaded end. Transverse bubbles have double boundary zeros.
Variation in the passive coordinate creates no divergence. Slabwise
yz stresses have no traction on x cuts. Integrate polynomial products
with 4×7×7 Gauss points per cell (degrees at most 6,12,12).

| hot / 热 | axial only N | xy, xz N | all planes N |
|---|---|---|---|
| 6×2×2 | [−158.34,48.89] | [−115.17,−86.06] | [−114.76,−86.16] |
| 6×4×4 | [−150.96,47.78] | [−107.05,−87.91] | [−106.60,−88.05] |
| 12×4×4 | [−147.28,46.06] | [−103.70,−89.29] | [−103.24,−89.44] |

The identity holds in exact arithmetic. The implementation uses floating
assembly, projection and quadrature. An initial three-point axial rule
underintegrated the squared cubics, and using the assembled reaction
gave a cold all-plane estimate [−8.94,−2.48] × 10⁻¹³ N missing analytic
zero. With four points and direct evaluation the cold interval includes
zero on this run. Increasing all three orders by one changed the 6×2×2
hot endpoints by less than 1e−7 N. The negative sign is numerical evidence
for this weighted reading only. No rounded interval certificate, point
stress or individual corner sign follows.

同一合成杆和二次径向权。以柔度内积把应力投影到夹持端零位移的相容
弹性应力空间。A 为含热应变试解应力减平衡应力，B 为单位径向虚位移
提升的弹性应力减零载平衡应力。投影 P 给出物理解与提升解的应力误差。
因 2P−I 为等距变换，试读数加 A、B 内积的一半为中心，两范数乘积
的一半为半径。Q2 位移配合三组平面 Airy 修正，轴向三次势保值保斜率，
横向泡函数边界双零，yz 应力沿 x 分片仍保持面力连续。表中仅轴向平衡
应力时跨零，加入修正后数值区间均为负。首轮轴向三点未积准六次项，
节点残量求和下冷杆区间漏掉零。改用每格 4×7×7 点及直接积分应力差，
本次冷态含零，加一阶核验 6×2×2 热态端点差小于 1e−7 N。未包浮点
舍入，仅针对该虚功量，不能确认角区均值或点应力符号。

### Exact check of the radial sign / 径向虚功符号的有理核验

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_exact_work`
takes the binary coefficients of the 6×2×2 displacement, lift and Airy
trials as exact rationals. The model uses the exact decimal dimensions
20×10×10 mm, a perfect bond at 10 mm, full clamp at x = 0, axial body
load −350 MN/m³ and end traction 7 MPa. The thermal rise is linear
between 10,14,8,12 K at exact thirds of the length. Isotropic E = 70,
35 GPa, ν = 0.23, 0.31 and α = 10, 20 ppm/K from left to right.
The cold control uses zero rise and ν = 0 in both halves.

Reconstruct each cell in local powers on [0,1]³. The nodal clamp lift
is checked exactly. Airy derivatives use h = 1/300 m, with shared
Hermite value and slope coefficients on adjacent slabs. Products
integrate by the three moment matrices 1/(i+j+1), clearing denominators
before integer contractions. Exact equilibrium of the constructed
stresses suffices regardless of candidate optimality. The output stores
the rational center and squared radius. Round the square root up to
a multiple of 2⁻¹⁰⁰ N and the endpoints outward.

For this ideal continuum the hot weighted reading is enclosed by
**[−114.756,−86.161] N** and the cold case by ±3.19e−13 N. An initial
cold replay mistakenly kept the hot Poisson ratios and returned
[−42.304,52.019] N, a different model. The corrected control and the
earlier floating miss are separate. These intervals do not cover corner
pressure, hardware uncertainty or differences in input geometry.

同一理想连续体按精确十进制参数重建。20×10×10 mm 杆在中点完美粘接，
左端全固定，轴向体力 −350 MN/m³、右端面力 7 MPa。热升在轴向三等分
端点为 10、14、8、12 K，分段线性。左、右 E 为 70、35 GPa，泊松比
0.23、0.31，热膨胀系数 10、20 ppm/K。冷态温升与两侧泊松比均为零。
将 6×2×2 浮点候选系数按二进制有理数读取，精确核位移边界，在每格重组
局部幂基多项式，以三方向矩阵 1/(i+j+1) 清分母后做整数积分。试应力平衡
与试位移相容即可，无需浮点候选最优。输出有理中心和半径平方，平方根
向上取至 2⁻¹⁰⁰ N 的倍数，端点向外取整。热态径向虚功折算力严格为负，
冷态含零。首次冷态误沿用热态泊松比，得到 [−42.304,52.019] N，已改回
原控制。此处不外推到局部角压、实物误差或其他几何。

### Smooth corner footprint / 角区平滑测量权

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_exact_work --corner`
keeps the exact decimal rod and uses a 6×4×4 displacement and lift trial.
At the low y,z corner set d = 2.5 mm and prescribe the virtual axial
motion w = max(1−y/d,0)² max(1−z/d,0)² on the clamp. It tapers with
zero slope at both interior edges. Reflect it to all four corners and
use their average. Symmetry of geometry, laws and loading makes the four
exact axial work readings equal. The trace is representable by Q2.
The effective area per corner is d²/9 = 1/1440000 m².

The hot virtual force lies in [−12.137,−5.325] N, giving a weighted
axial stress in [−17.477,−7.668] MPa on the positive x normal. Cold
zero is enclosed within ±1.35e−7 Pa. A uniform rectangular mean,
a point peak or a sensor that stiffens the clamp needs a different
analysis. The sign transfer from four corners to one requires the
stated reflection symmetries.

同一理想十进制杆，位移与提升试解用 6×4×4。左下角取 d=2.5 mm，
虚位移按上式在两条内部边上以零斜率消失，另三角镜像后取平均。
几何、材料和载荷都对称，故四角精确轴向虚功相等，可据此核单角。
单角有效面积 d²/9，热态正 x 法向加权轴向应力在 [−17.477,−7.668] MPa，
冷态 ±1.35e−7 Pa 内含零。均匀矩形平均、点峰值、改变支承刚度的传感器
及非对称工况均不在该结论内。

### Asymmetric thermal perturbations / 非对称温差扰动

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_scales`.
The two taper lengths can independently span one or two 2.5 mm
cells. Their product divided by nine is the effective area A.
Use symmetry **only** for the unperturbed reading. For the change,
take a single low-y, low-z corner lift v. Its exactly integrated
squared elastic norm B bounds that of the minimum-energy extension.
That extension is orthogonal to any displacement change vanishing
on the clamp. Thus at fixed loads and stiffness the stress reading
changes by at most

    max|δT| sqrt(B Σ volume × α² × 3E/(1−2ν)) / A.

This follows by pairing the eigenstrain increment with the extension
and using Cauchy–Schwarz. No thermal symmetry, spatial smoothness or
particular heat solver is needed. The ±10 mK is a synthetic input
bound everywhere in both materials. This does not include uncertainty
in their properties, the interface location or a changing constraint.

两轴衰减长度各取 1 或 2 个 2.5 mm 格，面积 A 取长度积的九分之一。
仅标称读数用镜像对称性。扰动采用左下单角提升，精确积分其弹性
范数平方 B，作为同边值最小能量提升的上界。该最小提升与夹持端
位移为零的变化正交，只剩热本征应变增量配对，柯西不等式给出上式。
假设两材料各处温差扰动不超过 10 mK，可非对称。固定力载荷、
材料参数、界面和约束。未给出实际温场误差保证。

| y × z mm | direct single corner / 直接单角 MPa | symmetric nominal / 标称 MPa | ±10 mK MPa |
|---|---|---|---|
| 2.5 × 2.5 | [−29.427,4.282] | [−17.477,−7.668] | [−18.127,−7.018] |
| 2.5 × 5 | [−18.992,0.579] | [−11.591,−6.822] | [−11.975,−6.438] |
| 5 × 5 | [−10.853,−0.779] | [−6.662,−4.970] | [−6.865,−4.767] |

### Moving the bonded joint / 移动粘接面

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_interface`.
Move only the planar joint, keeping the body force, prescribed spatial
temperature and clamp fixed. E, ν and α change sides together. Both
trials remain admissible since the displacement is continuous and
the stress has continuous normal traction even at a new internal cut.

In the two adjacent axial cells integrate the transverse coordinates
exactly. Each axial product is degree at most six. For local interface
coordinate r, add the integral of the left minus right law from 0 to r
in the right cell, or subtract it from r to 1 in the left cell. Convert
the resulting work center and two squared norms to degree-seven
Bernstein form over each allowed interval. Take separate extrema of
their control values before multiplying the norm bounds. This includes
all intermediate positions, without proving the extremes attainable.

只移动平面粘接界面，两侧弹性与膨胀参数随界面移动。体力、空间温升及
夹持不变。原位移连续，原平衡试应力在新切面法向连续。相邻两格先精确
积掉横向，再积轴向六次以内多项式。右格从 0 到 r 加左材料减右材料的
积分，左格从 r 到 1 减同一差。对中心及两范数平方分别取七次 Bernstein
控制值外界，覆盖区间内全部位置，不保证端点可达。

| joint position mm / 界面位置 | radial N / 径向 | 2.5 mm taper MPa / 平滑角区 |
|---|---|---|
| 10 ± 0.01 | [−115.300,−85.622] | [−17.697,−7.449] |
| 10 ± 0.1 | [−119.540,−81.430] | [−19.366,−5.784] |
| 10 ± 1 | [−143.798,−58.111] | [−28.341,3.104] |

At ±1 mm the corner sign remains unresolved. These synthetic intervals
exclude the asymmetric heating perturbation above and imperfect bonding.
±1 mm 时角区符号未决。本合成算例未叠加上节温差扰动，未计不完美粘接。

### One shared force error pattern / 共用截面力误差模式

```sh
python -m benchmarks.layer_meter --emit 83.5 --shared | os-physics - --fields mechanics/section_meter
```

Optionally supply section_meter.shared_mode_N, a signed coefficient M
for each section, including holdouts. Add s M to the force **before**
gain, with one unknown amplitude s in [−1,1]. Independent model and
reading errors retain their original meaning. For a few readings,
the solver enumerates exact vertices in reciprocal gain h, amplitude,
scaled zero h × zero_N and extra independent model allowance e ≥ 0.
Multiplying the reading intervals by h makes every constraint affine.
The original feasible set is the e=0 face. Linear-fractional holdout
extrema occur at its vertices since h stays positive. Incompatible
data return the minimum extra allowance and a relaxed witness.
Cost grows rapidly with observation count (up to four active planes
chosen among 7 + twice the observation count, then feasibility checks).

In the synthetic cold example, M is +4, −4 and 0 N on clamp+, center−
and full−. The formerly conflicting pair becomes compatible at
s in [0.76918,1], with full− in [343.75539,350.85773] N. This assumes
a specified pattern. It does not identify its physical cause.

可选 shared_mode_N 对每个截面（含留出）给出有符号系数 M，增益前
在力上加 s M，共用幅值 s 在 [−1,1]。原独立模型误差和示值误差不变。
按倒增益、幅值、缩放零位和非负额外独立误差枚举有理顶点，适合少量
观测。额外误差为零的面给出原问题可行域。留出示值分母为正，极值在
顶点取得。若冲突，报告最小附加误差及放宽后的见证。冷杆合成例依次
假定 +4、−4、0 N 后，两读数可相容，s 在 [0.76918,1]，全面留出
[343.75539,350.85773] N。该假设的物理来源仍待独立检验。

### Reverse clipping of thermal regions / 热测区反向裁切

With rational_clip enabled, thermal_overlap.solve also clips each
requested thermal_regions subtetrahedron against the source mesh.
The usual floating input and rank checks still apply. Normalize
each stored binary barycentric row exactly, check each piece volume
in both frames and require their sum to equal the region volume.
rational_pieces counts positive leaves. The P1 mean and variance
are now rational until final float conversion. Use only representable
outputs. A positive region volume or variance rounding to zero raises
ArithmeticError. This does not bound the solid discretization error.

开启 rational_clip 后，thermal_overlap.solve 对 thermal_regions
各子四面体反向裁切。保留浮点输入与秩检查，按二进制输入逐行有理
归一，两侧逐片核体积，覆盖总量必须精确相等。rational_pieces 报告
正体积片数。一次温场均值及方差最后才转为浮点，正测区体积或正方差
下溢到零时报错。未估计固体离散误差。

```py
from benchmarks.thermal_regions import source
from os_physics import solve
row = solve(dict(source(1), rational_clip=True))["thermal_regions"]["inner"]
print(row["rise_K"], row["variance_K2"])  # 14.75 K, about 0.9375 K²
```

### Exact mixed masses / 精确交叉矩

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_products`
accumulates each target/source basis product as an exact rational.
For each clipped tetrahedron with volume V and local basis values U,Vt
at its four vertices use V/20 times the vertex product sum plus
V/20 times the product of vertex sums. Check the total volume and
repeat with the two meshes exchanged. Exact transpose agreement holds
in all five synthetic cases. This shares the clipping kernel. It
checks assembly and direction, not an independent geometry algorithm.

按子四面体体积的 1/20 乘两组基函数的顶点乘积和与各自顶点和之积的
总和，逐项有理累加。核总体积及交换网格后的转置恒等。五例一致，
裁切内核共用，不能视为独立几何算法。下表为一次复算，比较默认浮点
及有理裁切后浮点积分。different 只数精确非零位置中与一次舍入不同
的项，spurious 单列理论为零的非零项。两路线均无遗漏。

| grid | exact nonzeros | different float / rational cuts | spurious float / rational cuts |
|---|---|---|---|
| 3 | 120 | 89 / 84 | 0 / 0 |
| 6 | 190 | 117 / 109 | 0 / 0 |
| cross | 280 | 222 / 244 | 0 / 0 |
| mirror | 285 | 207 / 201 | 2 / 0 |
| ulp | 187 | 159 / 128 | 14 / 0 |

Here different counts only exact nonzero positions differing from the
once-rounded value. Spurious counts nonzeros outside that support.
Neither path missed any exact nonzero. Maximum absolute differences
from exact values were below 4.963e−23 and 2.252e−23 m³ respectively.
两路径最大绝对误差依次小于 4.963e−23、2.252e−23 m³。仅限上述输入。

### Round once after assembly / 整体组装后一次舍入

For a small grid enable both rational_clip and exact_moments in
thermal_overlap.operators or solve. Use the stored binary inputs. The
source nodal integrals, target Gram matrix, mixed masses, mean and
centered barycentric operators are accumulated as rational numbers.
Nonzero matrix entries rounding to zero raise ArithmeticError. For solve,
cell_mean_K, cell_covariance_K and cell_variance_K2 are also integrated
before conversion to floats. Coverage errors refer to exact geometry,
not row sums after rounding. The sparse products, nodal fit, heat
accounting and downstream mechanics still use floating point.
The default and rational_clip alone keep their previous assembly.

小网格同时启用 rational_clip、exact_moments。对已存储二进制输入，
源节点积分、目标质量矩阵、交叉矩、均值和中心重心矩算子按有理数
整体累加，非零矩阵项转为零时报错。solve 的单元均温、协方差及
方差也在积分后才转为浮点。覆盖误差指精确几何，舍入后行和可能
有差。稀疏乘法、节点拟合、热账和后续力学仍有浮点误差。默认及
仅开 rational_clip 的组装方式保留。

```python
from benchmarks.layer_rational import grids, affine
from os_physics import thermal_overlap as t
options = dict(rational_clip=True, exact_moments=True)
for label, a, b in grids():
    m = t.operators(a, b, **options)["cross_m3"]
    n = t.operators(b, a, **options)["cross_m3"]
    assert (m != n.T).nnz == 0
    d = t.solve(a, b, affine(a), 1e6, fit=True, **options)
    print(label, m.nnz, max(abs(d["rise_K"]-affine(b))), d["difference_J"])
```

### Measure a smooth clamp footprint / 读取平滑夹持测区

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.layer_taper
python -m benchmarks.layer_taper --emit | os-physics - --fields mechanics/stress_sections/d11-00
```

In a stress_sections entry set taper_peak_m to one corner of the
rectangle in the same frame. In each transverse direction measure
fractional distance r from that corner to its opposite edge. Multiply
the two factors (1−r)². The geometric area_m2 stays unchanged,
effective_area_m2 is one ninth of it, mean_stress_Pa is weighted
and positive_normal_force_N is the integrated weighted traction used
by the meter. Without taper_peak_m the original uniform reading applies.
On each clipped triangle integrate the degree-four weight times each
affine basis exactly before floating stress evaluation.

在 stress_sections 的测区内用 taper_peak_m 指定同坐标系下的矩形顶点。
沿两轴从该角到对边分别量取相对距离 r，权为两个 (1−r)² 之积。
area_m2 保留几何面积，effective_area_m2 为其九分之一。应力为加权
平均，表计采用加权面力积分。省略时仍为均匀读数。每个裁切三角形
上精确积分四次权与一次基函数乘积，随后浮点评估应力。

Hot synthetic rod, 6×2×2 P2 tetrahedral grid. Range across four
corners vs the nominal ideal decimal continuum enclosure above, MPa.
热态合成杆，四角范围与上文理想十进制连续体外界对照，单位 MPa。

| y × z mm | P2 corners / 四角 | continuum / 连续体 |
|---|---|---|
| 2.5 × 2.5 | [−5.116,2.004] | [−17.477,−7.668] |
| 2.5 × 5 | [−4.494,2.054] | [−11.591,−6.822] |
| 5 × 5 | [−3.694,2.142] | [−6.662,−4.970] |

Every sampled range misses the corresponding enclosure. The local
stress trace still fails this comparison even when the sign agrees.
This is no certified discretization error for the binary geometry.
三种范围均与对应外界分离，即使同号也未通过局部应力对照。未对二进制
几何给出严格离散误差界。

### Can nodal reactions reproduce this footprint? / 节点反力能复现测区吗？

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_taper_work`
pairs the negative axial clamp reaction with two trace tests. Normalize
both by the **intended** effective area. For nodal interpolation on
P2 triangles the three vertex shape functions integrate to zero.
At 2.5 × 2.5 mm virtually all sampled weight lies on one vertex.
Its signed interpolated integral is zero to roundoff although the
reported work is large. Instead solve a continuous P2 surface mass
system for the L² projection. Integrate its load on clipped triangles
by a 5 × 5 Duffy rule, including the Jacobian. Projection preserves
the integral but can have negative lobes and extend beyond the patch.
relative_squared_error is one minus projected squared norm divided
by the intended squared norm (length product / 25).

在夹持面用负轴向反力分别配对两种试函数，均除以预期有效面积。
P2 三角形的三个角点形函数积分为零。2.5 mm 方区的节点权几乎只落
在角点上，插值后有符号面积近零仍可能报出大功。另在裁切三角形用
含雅可比的 5×5 Duffy 积分，解连续 P2 面质量方程求 L² 投影。其
积分守恒，但可能出现负瓣和支撑外溢。相对误差平方取一减投影范数
平方除以预期范数平方（两边长之积除以 25）。

| mm | P2 interpolated area ratio / 插值面积比 | P2 projected range MPa / 投影范围 | Q2 weak MPa / 虚功 |
|---|---|---|---|
| 2.5 × 2.5 | ≈0 | [−17.761,−11.419] | −13.479 |
| 2.5 × 5 | 0.75 | [−12.667,−9.131] | −9.773 |
| 5 × 5 | 0.9375 | [−7.347,−6.173] | −6.048 |

The P2 grid is 6×2×2. The independent 12×4×4 tensor Q2 trace
represents all three taper functions on the ideal grid. Its low-corner
weak values lie inside the earlier enclosures. Some projected P2
readings still fall outside. Neither comparison bounds the local peak.
P2 用 6×2×2。独立 12×4×4 张量 Q2 在理想网格可表示三种权，
低角虚功值均落在先前外界内，部分 P2 投影值仍在界外。未定点峰。

### Can two taper lengths be distinguished? / 能否分辨两种衰减长度？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_contrast`.
For the same nominal hot rod keep one primal displacement and stress
correction. Subtract the two virtual lifts and their corresponding
equilibrated corrections, first scaling each by the reference effective
area (2.5 mm squared divided by nine) over its own effective area.
Integrate the signed lift on the original 6×4×4 grid and divide the
enclosed force by the reference area. This spends the primal error
once. All three pairs have strictly ordered weighted stresses.

同一标称热杆沿用一个原位移场及平衡应力修正。按参考有效面积
（2.5 mm 平方除九）与各自有效面积之比缩放两组虚位移及配套平衡
修正，再相减。在原 6×4×4 格积分，所得力区间除以参考面积，原问题
误差只计一次。三对加权应力均可定序。

| first minus second, mm / 前减后 | MPa |
|---|---|
| 2.5×2.5 − 2.5×5 | [−6.666,−0.066] |
| 2.5×2.5 − 5×5 | [−11.054,−2.459] |
| 2.5×5 − 5×5 | [−5.142,−1.639] |

The first two individual stress intervals overlap, so independent
subtraction would not determine the first sign. The result assumes
one symmetric load and interface. It does not imply monotonicity at
all intermediate sizes. 前两种单独区间重叠，独立相减不能判断首组
符号。只对同一对称载荷和界面成立，未证中间所有尺寸单调。

### One moving interface with asymmetric heating / 移动界面与非对称温差

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_joint`.
For each flat interface the nominal problem remains symmetric across
the transverse midplanes. Enclose the nominal reading with the four-corner
average, then bound the response to an arbitrary pointwise temperature
error with the low-y, low-z lift. For the difference use the signed,
area-normalized combination in **both** calculations. The same error
field and interface apply to both readings.

Carry the squared norm of that single-corner lift as a fourth polynomial
in the interface calculation. Multiply its Bernstein upper bound by the
maximum of Σ V α² 3E/(1−2ν) at the two extreme cuts (affine volumes).
The square root divided by the reference area bounds sensitivity in Pa/K.
This is a synthetic continuum enclosure, conditional on the prescribed
temperature band everywhere, perfect bonding and the stated material laws.

每个平面界面位置的标称热场仍横向对称。标称值用四角平均，任意逐点
温差的影响用低 y、低 z 单角提升。比较两测区时，两步均用按面积归一的
带符号组合，界面和温差场共用。单角提升能量随界面位置的多项式取
Bernstein 上界，乘以两端位置热本征应变能量系数较大者（体积线性变化），
开方除参考面积得灵敏度上界。仅限合成连续体、指定逐点温差带、完美粘接
和既定材料，并非点峰应力。

| ±µm | ±mK | 2.5 mm square MPa / 方形 | square minus 2.5×5 mm MPa / 方减长 |
|---|---|---|---|
| 1 | 1 | [−17.565,−7.580] | [−6.717,−0.015] |
| 10 | 1 | [−17.762,−7.384] | [−6.849,0.117] |
| 100 | 10 | [−20.018,−5.132] | [−8.297,1.564] |
| 1000 | 10 | [−29.007,3.770] | [−14.286,7.539] |

An interval spanning zero leaves the sign open. 跨零未证明会换号。

### How much heat is in the returned vector? / 返回节点值实际携带多少热量？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_residual`.
With both rational options enabled, solve returns projection_audit.
For the stored binary64 temperatures, evaluate r = b − Gx exactly
from the rational mixed right-hand side b and consistent mass G.
Write D = diag(G1). Each P1 tetrahedron has G ≥ D/5 as quadratic
forms, so the error in the D norm is bounded by 5 times the inverse-D
norm of r. Divide by the square root of the smallest D entry to bound
every nodal error in K. For lumping use D in the residual and take
the largest absolute component of D⁻¹r. The reference is the same
discrete projection with exact arithmetic, excluding interpolation,
mesh, material and measurement errors.

The enclosure returned_heat_change_J uses −capacity × sum(r).
The two account errors bound the discrepancies between the old
floating ledgers and exact integration of their respective fields.
In synthetic case 6 with fit enabled the ledgers subtract to zero,
yet the returned field carries about 9.418e−16 J extra on this stack.

两项有理选项同开时，projection_audit 用未舍入矩阵和右端回代实际
返回的节点值。每个四面体的一致质量矩阵 G 至少为行和对角阵 D 的
五分之一（按二次型比较）。残差的 D 逆范数乘五再除以最小对角元
平方根，即得各节点误差上界。集中质量时直接取 D 逆乘残差的最大
绝对分量。参照为同一离散投影的精确算术解，不含插值、网格、材料
或测量误差。残差和乘负体积热容给出实际热量变化，另分列两端浮点
热账各自的误差上界。合成例 6 开拟合，本环境两账相减为零，返回场
实际多约 9.418e−16 J。

### Exact nodal projection for small controls / 小规模精确节点投影

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_projection`.
In thermal_overlap.solve add exact_projection=true to rational_clip=true
and exact_moments=true. With fit=false divide the rational mixed load
by the exact row mass. With fit=true use symmetric elimination with
positive rational pivots. Fill and integer growth can be expensive.
Check heat conservation **before** rounding each node to binary64.
Integrate source and rounded target temperatures exactly, then round
each ledger once. A nonzero node or heat rounding to zero is rejected.
difference_J still subtracts the two reported values. Inspect
projection_audit.returned_heat_change_J for the actual change. Synthetic
grid 3 with fit gives zero by subtraction here but about +3.13e−16 J
by integration. Mechanics still uses floating point.

thermal_overlap.solve 同时开 rational_clip、exact_moments 和
exact_projection。集中质量直接有理相除，fit=true 采用正主元对称
有理消元。消元填充及整数增长可能昂贵，仅供小网格核查。先核对
未舍入守恒，再按节点各舍入一次。分别精确积分源场和已舍入目标场，
各自舍入一次，非零节点值或热量舍入为零则报错。difference_J 仍是
两账之差，实际热差见 projection_audit.returned_heat_change_J。
合成例 3 开拟合，两账相减为零，实际约 +3.13e−16 J。力学仍用浮点。

### When zero variance is impossible / 不可能是零方差的情形

On any positive-volume intersection a nonconstant source P1 field
cannot be constant. With rational_clip the floating moment path now
rejects a zero cell variance in that case. For example a unit cube
with one corner at 1e−200 K rise and all others at zero previously
returned six zeros on the same mesh. The rational region mean and,
with exact_moments, cell means and covariances also reject nonzero
values that would round to zero. These checks do not bound relative
errors of surviving subnormal numbers or detect all lost addends.

源 P1 温场非常数时，任意正体积交集上的方差必为正。启用
rational_clip 时，浮点矩路径若在这种单元上得到零方差则报错。
例如单位立方体仅一角温升 1e−200 K，同网格旧路径给出六个零。
有理测区均温和 exact_moments 下整格均温及协方差若非零却舍入
为零也报错。未覆盖所有被吞掉的加数，也不保证次正规数的相对精度。

### Resolve the clamp and move the joint / 夹持端加密与移动界面

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_refine`.
Fit three axial Q2 cells to each material. Split the first interval
of each axis in half at each level. These are tensor grid planes,
so refinement also extends away from the low corner. Split thermal
integration at the original temperature knots. The clamp weights
remain nonnegative and exactly representable as Q2 traces. Compare
the reaction work with integration of the one-sided constitutive stress.

每种材料沿轴向各三格，界面随网格节点移动，温度折点固定并分段
积分。每级二分各轴首格，张量网格的加密面贯穿截面。低角非负权
可由 Q2 迹精确表示。下列 2.5 mm 方形合成结果按虚功与直接积分比较。

| level / 级 | joint mm / 界面 | DOF | work MPa / 虚功 | direct MPa / 直接 |
|---|---|---|---|---|
| 0 | 10 | 3159 | −13.809 | −10.778 |
| 1 | 10 | 5445 | −13.000 | −12.474 |
| 2 | 10 | 8619 | −12.680 | −13.052 |
| 2 | 9.9 | 8619 | −12.684 | −13.062 |
| 2 | 10.1 | 8619 | −12.676 | −13.043 |

Joint resultants balance within 2e−12 N here. The two readings change
order under refinement. Their last discrepancy exceeds the variation
over these three joint samples. This does not resolve the true joint
sensitivity. 界面合力不平衡小于 2e−12 N，两种读数次序随加密翻转，
末级差距大于三个界面样点间的变化，尚未分辨真实界面灵敏度。

### How much weight escapes the footprint? / 有多少权重落在测区外？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_positive`.
On the P2 clamp triangulation use continuous quadratic Bernstein functions
Bᵢ and coefficients ∫Bᵢw / ∫Bᵢ for the tapered weight w. These functions
are nonnegative and sum to one. The resulting trace stays in [0,1] and
preserves ∫w. At each edge midpoint take half its coefficient and one
quarter from each endpoint before pairing with nodal reactions. Integrate
the represented weight inside the original rectangle separately.

在 P2 夹持三角面用连续二次 Bernstein 基。以各基函数为权对原始衰减
函数求均值作为系数。非负基之和为一，故新权值在 [0,1] 且总积分不变。
边中点取边系数的一半加两端系数各四分之一，再与节点反力配对。
另对原矩形内的新权积分，检查外泄。合成 6×2×2 热杆四角范围如下。

| mm | outside / 测区外占比 | work MPa / 虚功 |
|---|---|---|
| 2.5×2.5 | 27.04–44.29% | −6.975…−2.679 |
| 2.5×5 | 18.40–28.97% | −5.713…−2.243 |
| 5×5 | 6.87–10.06% | −4.324…−1.647 |

Even the largest-magnitude 2.5 mm square reading misses the nominal
continuum interval. The represented footprint differs from the requested
one. 最小方区的虚功读数全在标称连续体界外，实际测区已改变。

### Is leakage unavoidable? / 测区外泄能否消除？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_leakage`.
Keep only the effective area, continuity and Bernstein coefficients
between zero and one. Integrate each quadratic basis function on the
ideal full face and clipped rectangle using rational barycentric moments.
An increment in coefficient buys local mass per unit area equal to
the ratio of those two integrals (local divided by full). Fill in
decreasing order of this ratio. Exchanging any available higher ratio
for a lower one cannot improve containment.

For two cells per transverse axis the 2.5 mm square necessarily loses
5/16 of its effective area at corners on the local diagonal and 1/8
at the other corners. The 2.5×5 mm footprint loses at least 1/16.
The 5 mm square permits zero loss. Four cells per axis permit zero for
all three footprints. These minima ignore shape error inside the
rectangle. They apply only to this coefficient constraint.

仅保持有效面积、连续性和 Bernstein 系数在零到一之间。对理想网格
用有理重心矩精确积分每个基函数，按区内与全域积分之比从高到低填充，
最后一个可部分填充。任何以低比值替换高比值的交换都不能减少外泄。
横向各两格，2.5 mm 方区在局部对角线上的角至少外泄 5/16，另两角
至少 1/8。2.5×5 mm 至少 1/16，5 mm 方区可零外泄。各四格时三种
均可零外泄。未约束区内形状，不能外推到所有非负二次迹。

### Can the centroid also be preserved? / 能否同时保持重心？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_centers`.
Keep bounded Bernstein coefficients and require zero leakage. Remove
every basis function with positive outside mass. The remaining masses
can each vary from zero to their full integral. With fixed total mass,
the possible centroids form a convex polygon, possibly a point or line.
The ordering of the basis centroids projected onto a direction controls
both greedy extrema. That ordering can change only at a normal to a
pairwise difference. Check both support values on every such normal
and on both axes, which also cover degenerate polygons.

For the 2.5 mm square at four cells per axis the desired centroid
is (1/4,1/4) in footprint widths from the corner. At the two diagonal
corners the projected coordinate y+z/3 cannot be below 2/5. The target
1/3 misses by 1/15. At eight cells all four corners permit both moments.
This does not settle the stress error.

系数仍限零到一。零外泄要求排除区外积分为正的基函数。其余基函数按
各自积分限定可分配质量。固定总质量，可行重心形成凸多边形。按方向
投影排序求两端极值，只有方向垂直于某对重心差时排序才可能改变。
逐一核对这些法向和两坐标轴，覆盖退化线段与点。横向各四格时，
2.5 mm 方区在局部对角线两角无法同时保持面积、零外泄及重心。
以测区宽度为单位，从角向内量得 y+z/3 至少 2/5，目标仅 1/3。
各八格时四角均可行，仍未确定应力误差。

### Which loads share the calibration error? / 哪些载荷共同影响标定？

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m benchmarks.layer_load_modes
python -m benchmarks.layer_load_modes --emit | os-physics - --fields mechanics/section_meter
```

For a few known error patterns use section_meter.shared_modes_N in
place of shared_mode_N. Map each mode name to a complete table of
signed force coefficients in N. Each amplitude independently ranges
from −1 to +1 and stays fixed across all observations and predictions.
The amplitude result contains marginal ranges by name. Inspect witness
for jointly feasible values. Exact vertex enumeration in reciprocal
gain, scaled zero, amplitudes and extra error grows combinatorially.

On the synthetic cold rod with zero Poisson ratios, a relative change
in right-end traction contributes 7 MPa times the change times section
area. The same relative change in axial acceleration contributes the
opposite amount scaled by the remaining length fraction. At ±1% each,
the 4 and 83.5 N observations still require about 2.202 N extra error.
At ±5% they allow a held-out full-section reading of 308.006–317.550 N.
This excludes load redistribution by lateral restraint or thermal gradients.

在 section_meter 中用 shared_modes_N 代替 shared_mode_N。每个名称对应
所有截面的有符号力系数（N）。每个幅度独立取 [−1,1]，跨观测和留出
保持一致。amplitude 给出各自范围，联合可行值见 witness。按增益倒数、
缩放零位、幅度及额外误差做有理顶点枚举，组合数增长快，宜用于少数模式。
零泊松比合成冷杆上，右端面力相对变化乘 7 MPa 和面积；轴向加速度
同幅相对变化取反号，再乘剩余长度占比。两项各 ±1% 时，4 与 83.5 N
仍需约 2.202 N 额外误差。各 ±5% 时整截面留出约 308.006–317.550 N。
未计侧限和温度梯度引起的重分布。

### Can the spread be matched too? / 能否同时保持展宽？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_width`.
Keep the 2.5 mm square, area, centroid, zero leakage and coefficient
bounds. Measure distance in units of the square width from its corner.
For the product taper E[y²+z²]=1/5. Integrate each Bernstein term by
repeating its two vertex indices in the triangle's list of vertices.
For one coordinate let s and q be the sum and sum of squares of the
five entries. Its weighted second moment is (s²+q)/30. A floating
linear program suggests constrained coefficients. Reconstruct three
free variables with exact arithmetic and require equality with a
rational dual bound. Output nonzero coefficients by vertex pair,
repeating a vertex for its square.

At four cells per axis, away from the diagonal, the attainable range
is [1/5,5/24]. On the diagonal the centroid still fails. At eight
cells the diagonal and opposite ranges are [49/288,299/1200] and
[251/1440,61/240]. Convex mixing can therefore match the radial
second moment. Individual components, correlation and reaction work
are not fixed by this condition.

2.5 mm 方区继续保持面积、重心、零外泄和系数范围。距离以边长为单位，
原权的径向二阶矩为 1/5。三角形三个顶点再添 Bernstein 项的两个顶点，
五项坐标和及平方和为 s、q，单轴二阶矩为 (s²+q)/30。浮点规划只选候选，
有理重建三项并要求原对偶同值。输出顶点对和非零系数。各四格时非对角
可达 [1/5,5/24]，对角重心仍失败。各八格两方向区间如上，凸组合可取
目标值，不保证两轴分量、相关性或反力功相同。

### Can one trace reconcile work and direct stress? / 同一权函数能否调和虚功与直接应力？

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_paired_work`.
Fix the square taper's area, both normalized centroid coordinates
and normalized radial second moment, with zero leakage and Bernstein
coefficients in [0,1]. At the clamp the source temperature is constant,
so the P2 displacement gives affine stress per incident triangle.
Integrate it against each Bernstein term using the first moments
above. Pair that same term with the vertex and midpoint reactions
and optimize the difference directly. Rational certificates apply
to the stored floating stresses, reactions and coordinates only.

For the high-z corner, stored 0.01 minus stored 0.0075 exceeds stored
0.0025 by about 4.337e−19 m. Strictly imposing the latter width excludes
whole basis functions with tiny outside support. With four transverse
cells the required area fails, and with eight the centroid fails.
The separate fitted case uses the two stored endpoints and renormalizes
the z coordinate accordingly. No snapping tolerance is used.

| Shape / 网格 | Low y,z direct minus work MPa / 低角 | Low y, high z fitted MPa / 端点适配 |
|---|---|---|
| 2×4×4 | centroid infeasible / 重心不可行 | [13.310,13.311] |
| 2×8×8 | [9.487,15.739] | [6.191,17.799] |
| 6×8×8 | [5.077,8.857] | [0.983,8.667] |

固定有效面积、双轴归一重心、归一径向二阶矩和零外泄，Bernstein 系数
限于 [0,1]。夹持面温度恒定，P2 位移给出分片仿射应力，按同一基函数
分别积应力、配对节点反力并直接优化两者之差。有理证据仅针对已存储
的浮点场和坐标。高 z 角两端点之差比单独给定宽度多约 4.337e−19 m，
严格零外泄会排除整项基函数，四格面积不可行、八格重心不可行。
表中另列按两端点定义并重新归一的结果。两种读数仍不能调和，
不据此断言连续体误差或点峰。

### Clamp-normal refinement / 夹持面法向细化

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_axial`.
Keep the 8×8 transverse grid and all four moment constraints above.
Bisect only the first axial interval, starting from six normalized
intervals. Even level zero uses normalized coordinates, so intermediate
nodes can differ from the original physical linspace by a rounding unit.
The 10 mm interface stays fixed. Regenerate cell IDs, probes, constraints
and end loads. The table gives outer ranges for direct minus work in MPa.

| Splits / 二分次数 | Low corner / 低角 | High z fitted / 高 z 端点适配 |
|---|---|---|
| 0 | [5.077,8.857] | [0.983,8.667] |
| 1 | [4.956,8.087] | [−0.088,6.023] |
| 2 | [5.263,8.437] | [−0.020,5.393] |
| 3 | [5.508,8.859] | [0.387,5.620] |

The high-z fitted ranges admit zero separately at levels one and two,
then exclude it again. The strict fixed-width centroid still fails at
every level. These finite-grid results give no convergence guarantee.

固定横向八格及四个矩条件，从轴向归一六等分起仅二分首层。
零级归一坐标与原物理等距坐标可相差一个舍入单位。10 mm 界面不动，
重建单元编号、探针、约束与端力。表列直接应力减虚功的外包范围
（MPa）。高 z 端点适配在一、二级各自可取零，第三级又排除零。
严格给宽仍各级重心失败，尚不能判定收敛。

### Sharing the fitted trace / 共用端点适配权重

`OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_shared_axial`
pairs levels one and two by exact normalized endpoint coordinates.
It checks equality of the moment matrices before adding the first
grid's zero-difference equality. On that face the second difference
lies in [7.763,135.672] kPa. Swapping the two arguments of
`compare` gives [−76.343,−24.763] kPa. Both exclude a common zero
for these stored fields. Neither bound applies if both equalities
are relaxed.

按有理归一端点坐标跨网格配对，先核验矩阵相同，再固定一级
直接应力减虚功等于零，二级差为 [7.763,135.672] kPa。
交换两级，一级差为 [−76.343,−24.763] kPa。对这两组已存场，
逐级可调和但没有共用零差权重。若两级均容许偏差，需另算。

### Joint absolute tolerance / 共同绝对容差

Run `OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.layer_minimax`.
Minimize the maximum absolute difference over one fitted trace.
Scale the epigraph variable by the larger of one pascal and the largest
absolute row sum. This bounds the scaled optimum by one. Each signed
inequality then has slack at most two, so dividing the slacks by two
gives the same box constraints as the coefficients. Check primal and
dual values exactly for the stored inputs. For levels 1–2 the optimum
is [5910.66775,5910.66776] Pa with opposite residuals. Including
level 3 gives [387877.04469,387877.04470] Pa, attained at the minimum
of the third difference. This diagnoses inconsistency, without changing
any acceptance rule.

同一高 z 端点适配权下最小化各级差值绝对值的最大值。
用各行绝对值和的最大值与 1 Pa 中较大者归一，最优量不超过一，
正负约束的松弛量除二也落在单位区间。对冻结数据精确核验原对偶。
一级与二级取相反残差，最优 [5910.66775,5910.66776] Pa。
加入第三级后由第三级下界主导，最优 [387877.04469,387877.04470] Pa。
仅诊断不一致程度，原判据不变。

### Fixed aperture under transverse refinement / 横向局部加密与固定测区

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.layer_transverse`.
Keep one normal split and the original fitted high-z aperture, including
its area, two centroid coordinates, radial second moment and zero leakage.
Bisect the two low-y and two high-z grid intervals, extending those cuts
through the rod. Refine only the mechanical target. Move the material
interface and its mesh plane together in the last two solves.

Binary midpoints need not lie on the original triangle diagonals.
Intersect both face grids in rational barycentric coordinates and integrate
the original quadratic weight times each affine normal stress on the
intersection triangles. For reaction work sample that same continuous
weight at fine P2 nodes. The absolute row sum for replacing the direct
weight by this nodal interpolant bounds the direct reading change by
6.05e−9 Pa here. It gives no bound on reaction recovery or continuum error.

| Successive synthetic cases / 依次加入合成算例 | Joint minimum maximum absolute difference / 共权最小最大绝对差 (Pa) |
|---|---|
| Original / 原网格 | 0 |
| Refined / 加密 | 280028.462319 |
| Refined −10 µm / 加密界面负移 | 280032.952019 |
| Refined +10 µm / 加密界面正移 | 280032.952019 |

Each case alone permits zero. Values rounded for display, for stored
fields only. These three interface positions do not bound intermediate
positions or point peaks.

固定一次法向二分、高 z 端点适配测区、面积、两重心坐标、径向二阶矩和零外泄。
只改力学网格，低 y 和高 z 各二分两格，切面延伸贯通全杆。后两次同时移动
材料界面与相应网格平面。浮点中点可能偏离旧对角线，按有理重心坐标裁切两套
三角形，在交集上积分原二次权与仿射法向应力的乘积。反力虚功按同一权在细网格
二次节点的值计算。直接应力若改用该节点插值，系数差绝对值和给出改变量上界
6.05e−9 Pa，未包围反力恢复或连续体误差。各例单独可取零，上表为冻结场共用
同一权的结果，显示值已舍入。三个界面位置不能包围中间位置，也不代表点峰。

### Reusing projected temperatures / 投影温度再输入

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Werror -m benchmarks.layer_reaction`.
On the synthetic two-layer rod, keep the nonmatching three-cell thermal
source and two-cell axial solid. Integrate exact overlap moments, then
switch only the reported P1 projection from sparse arithmetic to rational
solution rounded to binary. The original P2 mechanics use cell moments
directly and stay identical. To measure what a downstream user loses,
feed the projected nodal temperatures back on the mechanical grid and
recompute. Weight the clamp x reactions, including midpoints, by
(1−y/0.01 m)². The net force alone misses the redistribution because
+700 N face load and −700 N body load cancel.

| Cells per transverse axis / 横向格数 | Source / 原场 (N) | Lumped replay change / 集中投影变化 (N) | Fitted replay change / 一致投影变化 (N) |
|---|---|---|---|
| 1 | 35.223844 | −4.139155 | −5.202598 |
| 2 | 30.618065 | −3.863037 | −3.697478 |

The overlap audits count 100 and 1246 pieces. Here the two projection
arithmetic paths change replay readings by less than 6e−13 N.
Independent Cartesian quadratic assembly, using axial integration on
the original and tetrahedron second moments on replay, agrees within
1.2e−12 N per reaction component. These observed differences exclude
neither discretization errors nor dependency sensitivity elsewhere.

三格温场、轴向两格力学网格，以精确交叠矩求解。只将输出节点投影从稀疏
求解改为有理解后舍入，直接读取单元矩的原力学结果完全相同。再以返回的
节点温度作为力学网格上的新温场，按 (1−y/0.01 m)² 加权夹持面 x 反力
（含边中点）。端力与体力 ±700 N 相消，总力看不出上表变化。交叠审计
分别 100、1246 片。再输入时两种投影算术路径差小于 6e−13 N。
独立笛卡尔二次组装分别用轴向积分和四面体二阶矩，反力分量差小于
1.2e−12 N。仅为本环境观测，未排除离散误差或其他环境差异。

### Separate assembly and reaction arithmetic / 分离组装与反力算术

In two environments with the same checkout use one thread and run
`python -Werror -m benchmarks.layer_ledger > ../a.json`, changing the
filename to b.json on the second run. Then compare with
`python -Werror -m benchmarks.layer_ledger ../a.json ../b.json`.
Use only snapshots of the same synthetic 2×1×1 Cartesian reference.

For weight w, displacement u, reaction residual r = Ku−f and an extension
v agreeing with w on the clamp, write Δ for second minus first. The change
in wᵀr is exactly

    vᵀ(ΔK)u₂ − vᵀΔf + (vᵀK₁)Δu + (w−v)ᵀΔr.

The first transpose solve aims to make the third term small because
Δu vanishes on the clamp. The fourth uses only free residuals. Add the
change in scalar evaluation error to recover the displayed reading
difference. Exact fractions use the stored binary snapshots. Individual
terms depend on the extension and comparison order.

两环境相同检出、单线程各保存一次快照，按第二次减第一次比较。
只用同一合成 2×1×1 笛卡尔独立组装参照。上式依次为刚度、载荷、
伴随残差、自由残差项。权 w 在自由度为零，延拓 v 在夹持面与它相同，
按第一套转置方程求自由分量。夹持位移差为零。另加读数求值误差变化，
以冻结二进制数据的有理数逐项核平。分项取决于顺序和延拓。
此处不估计连续体误差，也未对生产稀疏组装作同样分解。

For the production sparse version of this same case, replace the
snapshot command with `python -Werror -m benchmarks.layer_sparse_ledger`.
Run it in a separate serial process. The diagnostic temporarily wraps
the assembly call to observe the final in-place thermal loads and verifies
that K u − f reproduces every returned reaction before export. Use the
same ledger comparison. For the system packages versus the A wheels
the observed change was +1.528e−12 N, including +1.421e−12 N from
free residuals. This identity does not isolate the internal solver step
responsible for a residual.

同例生产稀疏路径用上条命令替换快照命令，独立进程串行执行。临时包装组装
调用以观察原位更新后的热载荷，导出前核对全部反力，再沿用同一分账。
系统包 C 相对 A 轮子变化 +1.528e−12 N，其中自由残差项 +1.421e−12 N。
恒等式无法定位产生残差的具体求解步骤。

### Freeze both matrix and load / 同时冻结矩阵和载荷

For the small sparse snapshot above, run the first line on environment
A and the second in each comparison environment using the same files.

```sh
python -Werror -m benchmarks.layer_factor ../a.json > ../a_stages.json
python -Werror -m benchmarks.layer_factor ../a.json --reference ../a_stages.json
```

Rebuild CSR from the dense snapshot. Verify the replay displacement
against the installed scaled solver in each process. Compare numerical
entries of scaled operators, permutations, factors and solutions to A.
The signed ledger compares with the **snapshot**, which may come from
another environment. This is a small serial diagnostic with dense exports.

Freezing A inputs, B and W matched all stages. C matched scaling,
scaled matrix, scaled load and permutations but differed in 1325 lower
and 1244 upper factor entries. Replaying A on C changed the weighted
reaction by −2.345e−13 N. In the reverse direction, freezing C inputs
and replaying on A changed it by −1.990e−13 N. The different inputs
preclude treating these as additive corrections. This comparison
does not identify a particular library instruction or internal ordering.

从小型稀疏快照的稠密矩阵重建 CSR，各进程核对重放位移与安装版求解
一致。逐项差异相对 A 的中间量，有符号分账相对快照自身。冻结 A 输入，
B/W 各阶段相同。C 的缩放、缩放矩阵和载荷、置换相同，但下、上三角
因子各有 1325、1244 项不同。A 输入在 C 上重放加权反力改变
−2.345e−13 N，C 输入在 A 上重放改变 −1.990e−13 N。输入不同不能
相加，不据此定位具体库指令或内部顺序。仅小例串行诊断。

### Fixed-permutation substitution / 固定置换代回

For the same frozen input run the first stage command above on both A
and C, saving the full second export as c_stages.json. Compare C minus A.

```sh
python -Werror -m benchmarks.layer_triangular ../a_stages.json ../c_stages.json --digits 80
```

Keep the binary factors. Apply the row permutation to the scaled load,
solve lower then upper in decimal arithmetic and undo the column permutation.
Evaluate the weighted clamp reaction at four stages. First use the decimal
solution, then the exported inner solution, then stored displacements, then
the displayed reading. Report the first change between environments and
the changes of each successive increment. For frozen A, in N, these were
−6.48232e−14, −1.53239e−13, −2.74798e−15 and −1.36691e−14.
The displayed difference was −2.34479e−13. At 110 digits the converted
outputs agreed. This isolates the effect of the exported factors on one
reading. It gives no continuum error bound or internal instruction trace.

同一冻结输入在 A 和 C 分别按上节首条命令保存完整阶段，再执行上式。
保留二进制因子，按行置换缩放载荷，十进制前代、回代并还原列顺序。
依次用高精度解、导出内解、存储位移和显示值计算夹持加权反力。
上列四项依次为因子造成的读数差和代回、还原缩放、求值三个增量的
环境差（C 减 A，单位牛）。冻结 A 时代回项绝对值最大，80 与 110 位
转为浮点输出相同。仅限此读数，不推断库内部指令或连续体误差。

### Before scaling / 缩放之前

`python -Werror -m benchmarks.layer_unscaled ../a_stages.json --digits 80`
solves two dense systems by decimal partial pivoting. The first uses the
stored free stiffness and load, the second their stored scaled versions.
Map the second solution back with the stored diagonal. Compare both in
the original weighted reaction, then continue through the triangular
stages above. Repeat on C's own export and at 110 digits.

For the two **different** production snapshots, C minus A before scaling
was +1.92753e−13 N. Relative to their own unscaled solutions the displayed
errors were −1.13583e−12 N on A and +1.99083e−13 N on C. Subtracting the
former error from the latter and adding the unscaled difference recovers
+1.52767e−12 N. Small decimal residuals concern stored equations only.
They do not measure errors in assembly, spatial resolution or physics.

用十进制列主元消去法分别解存储的自由方程及缩放后方程。后者按存储
对角线还原，统一代入原反力公式，再接上节分账。用 A 和 C 各自生产
快照分别算 80 与 110 位。未缩放读数 C 减 A 为 +1.92753e−13 N。
显示值相对各自未缩放解的差，A 为 −1.13583e−12 N，C 为
+1.99083e−13 N。两差相减加回未缩放差，恢复 +1.52767e−12 N。
十进制残差仅检验存储方程，未量化组装、空间离散与物理误差。

### Reaction stability across grids / 网格间的反力稳定性

Run `python -Werror -m benchmarks.layer_force_band` with one BLAS thread.
Use the same high-z aperture, normalized area 1/9, centroid (1/4, 1/4),
radial second moment 1/5, no leakage and Bernstein coefficients in [0,1]
as layer_transverse. Every line adds a frozen solve and **reoptimizes**
one common set of coefficients. For n solves the first n difference_Pa
entries are direct minus work readings. The remaining n−1 are work
readings minus the first grid's work. Minimize the largest absolute
entry. The comparison is anchored to the first grid, not all pairs.
The signed x clamp force in N is minus the work reading times the
weighted area, since the outward normal is −x. A direct and weak
reading can agree on each grid while the force changes between grids.

上式沿用高 z 测区的归一化面积 1/9、重心 (1/4,1/4)、径向二阶矩 1/5、
零泄漏和 [0,1] 伯恩斯坦系数。每行加入一组冻结场后重新求共同权重。
前 n 项为各组直接应力减反力功读数，后 n−1 项为各组功读数减第一组。
最小化所有这些差的最大绝对值。以第一组为基准，未做所有两两对比。
夹持面外法向为 −x，因此加权 x 反力为功读数乘加权面积后取负。
各自应力与功相符仍可能出现网格间反力变化。未推断点应力峰值。

### Axial preload and elastic mounts · 轴向预紧与弹性支承

```sh
os-physics --run-example analysis/tie_preload --fields reactions,result/history/0/structure/ties,result/history/1/resultants
os-physics --example analysis/tie_preload > tie.json
os-physics --analysis import_contact tie.json --fields result/history/2/structure/ties
```

In import_contact each body may provide `foundations` keyed by surface
group with [solid spring parameters](solid.md#elastic-foundations--分布弹性支承)
excluding faces and travel_m. Use empty fixed_axes if springs alone
restrain every rigid mode. Reactions list foundation forces and moments
on each body separately from fixed DOFs. Every body needs restraint
even with slack ties and open contacts.

Optional top-level `ties` is a list of {a, b, stiffness_N_m}. Use two
[body, surface] addresses with disjoint nodes. Each stage's shortening_m
array sets absolute free-length reductions per tie in list order, all
zero if omitted. Repeat tightening values during subsequent service
loads. Use negative values for initial slack. The fixed axis n points
from centroid A to B. Tension equals k max(0, shortening + n·(uB−uA)),
with area mean displacements. The spring pulls A along n and B in the
opposite direction, distributed by area. Use compact bearing patches
because the tangent couples all bearing nodes. This approximates axial
fastener compliance in a 3D contact solve. No bending, shank geometry,
thread or torque relation. Thermal coupling is optional (below).
For direct surface_contact input, use top-level foundations with faces
and ties with triangle arrays in a and b. Put shortening_m in steps.

Synthetic test: the two pads and interface together have stiffness 10/3
MN/m. Each mount and the tie have 10 MN/m. Shortening by 5.5 µm pulls
the mounts together by 3 µm total. Tension is 25 N, balanced on each
pad by 15 N from its mount and 10 N from contact. Pulling outward with
5 N on each mount raises tension to 27.7273 N. The last step slackens
the tie.

import_contact 各体可用 foundations 按面组设置实体弹簧参数，省去 faces，
不支持 travel_m。弹簧能消除全部刚体模态时 fixed_axes 可为空对象。即使接触
全开且紧固件松弛，每个实体仍须约束充分。reactions 分列弹性支承和固定自由度
的反力及力矩。

顶层 ties 按序给出 a、b 两端 [实体名, 面组名] 和 stiffness_N_m，端点不可共用
节点。各步 shortening_m 按序给出自由长度缩短量，省略归零，保持预紧须重复给定，
负值表示留松量。方向 n 从 A 面形心指向 B 面形心，位移取面积平均，张力按上式
计算，两端沿轴反向均布。切线矩阵耦合两端所有节点，宜选紧凑面组。三维接触中
只近似紧固件轴向柔度，不计弯曲、杆身几何、螺纹、扭矩关系。紧固件热膨胀与
导热为可选项，见下文。直接调用 surface_contact 时顶层 foundations 用 faces，ties 的 a、b
用三角形数组，steps 中给 shortening_m。

合成例两垫片及界面串联刚度为 10/3 MN/m，各支承及紧固件刚度为 10 MN/m。
缩短 5.5 µm 时两端合计靠近 3 µm，张力 25 N 由各端支承的 15 N 和接触的
10 N 平衡。两端各外拉 5 N 后张力升至 27.7273 N。末步松开。

### Thermally active ties · 紧固件热耦合

```python
from os_physics import examples
from os_physics.project import run

case = examples.load("analysis/tie_preload")
case["ties"][0].update(alpha_per_K=1e-5, conductance_W_K=.02)
row = run(case, "import_contact")["result"]["history"][0]
print(row["structure"]["ties"][0], row["balance_W"])
```

With thermal enabled, each tie may have a constant axial expansion
coefficient and a nonnegative conductance, each default zero. Use area
mean temperatures TA, TB of the two bearing faces. The massless tie
conducts G(TA−TB) from A to B even when slack. Assume a linear temperature
profile. Subtract α L ((TA+TB)/2−reference_K) from imposed shortening at
each coupling iteration, using initial centroid distance L. Report
expansion_m at the mechanical iterate and bearings_K and heat_a_to_b_W
at the thermal solution. Inspect mismatch_K for their temperature tolerance.
In this synthetic case, 320 and 290 K give 0.6 W and 1 µm expansion on
20 mm, reducing the first-stage tension from 25 to 20.4545 N.

启用 thermal 后各紧固件可选常数轴向膨胀系数与非负热导，均默认零。端温 TA、
TB 取各面面积平均，紧固件无热容，松弛时仍按 G(TA−TB) 从 A 向 B 导热。
假定轴向温度线性，每轮耦合用初始形心距 L 按上式从缩短量中扣除热膨胀。
expansion_m 对应力学迭代，bearings_K 与 heat_a_to_b_W 对应热解，温差容限
见 mismatch_K。合成例端面 320 K 与 290 K，传热 0.6 W，20 mm 上热伸长
1 µm，首步张力从 25 N 降到 20.4545 N。

### Heating a clamped assembly · 夹紧装配的分段加热

```sh
os-physics --run-example analysis/tie_pulse --fields result/history/0/input_J,result/history/1/stored_J,result/history/2/structure/ties
```

For transient import_contact supply thermal.times_s from zero with one
interval per stage, capacity_J_m3K by material and initial_K by body
(uniform or list in local node order, consistent with fixed_K). In
steady or transient stages, heaters entries such as
`{"face":["hot","mount"],"power_W":2}` distribute signed total watts
uniformly by area. They add within the stage and reset each stage.
Temperatures use lumped heat capacity and backward Euler. Mechanics
remains quasi-static. The insulated synthetic example applies 2 W
for 1 s, 1 W for 2 s then zero for 7 s. Stored increments are 2, 2,
0 J. End-of-step tie tensions are 23.264, 22.176 and 22.956 N.
These depend on the time grid. Check refinement for design use.

瞬态 import_contact 的 thermal 中给 times_s，从零开始，每个阶段对应一个
时间段。按材料给 capacity_J_m3K，按实体给 initial_K，可均温或按局部节点
顺序列出，须符合 fixed_K。稳态与瞬态各步均可用 heaters 将带符号总功率按
面积均布，步内叠加，逐步重置。热解采用集中热容和后向欧拉，力学仍为准静态。
合成绝热装配先以 2 W 加热 1 秒，再以 1 W 加热 2 秒，最后停热 7 秒。分段
储热 2、2、0 J，步末紧固件张力 23.264、22.176、22.956 N。数值随时步变化，
设计时需检查加密。

### Tracking a tagged face · 逐步跟踪标记面

```sh
os-physics --run-example analysis/tie_pulse --fields observations/optic
```

Add optional named observations to import_contact. The supplied fixture
uses `"observations":{"optic":{"face":["hot","joint"],"datum":["cold","mount"]}}`.
Each output contains frame, reference points_m, outward triangles indexed
locally into points_m, corresponding global nodes and a history with
zero-based index and optional time_s at interval end. The first step
gives approximately 1.8611 µm relative translation in x. The observed
joint is a synthetic readout surface.

For each step, fit proper rigid transforms to both labelled groups over
reference area. A degree-two rule integrates the covariance and squared
residual of the linear triangles. Apply a transform as R x + t. Reconstruct
the observed deformed surface from points_m plus residual_m by applying
either the top-level transform alone or relative followed by datum. Do
not add displacement_m again. The full displacement and optional temperature_K
follow the same local vertex order. rms_m is area RMS vector residual.
A large datum RMS means the reference itself deforms appreciably. A
face transform describes only the selected patch. Check area and centroid
after remeshing. The mechanics remains small-motion.

import_contact 可按上例设置 observations。输出含公共 frame、参考点 points_m、
按这些点的局部序号排列的朝外 triangles、对应全局节点 nodes，以及逐步 history。
index 从零开始，瞬态 time_s 为段末时刻。合成例以接触面为读数面，首步相对
x 平移约 1.8611 µm。

两个面组分别按参考面积拟合刚体变换，二次精确积分求线性三角形的协方差与
残差平方。变换为 R x + t。将 points_m 加 residual_m 后，仅用本步顶层变换，
或先用 relative 再用 datum，即得变形面。不可再叠加 displacement_m。完整位移
与可选温度 temperature_K 均按局部顶点排列。rms_m 为矢量残差的面积均方根。
若基准残差大，基准本身形变显著。位姿只针对所选面组，改网格后请核对面积与
形心。力学求解仍限小位移。

### Keep a bench probe fixed across rebuilds / 重剖分后固定实验台测点

```sh
os-physics --run-example analysis/remesh --fields within,observations
os-physics --example analysis/remesh > audit.json
os-physics --analysis remesh audit.json --fields patches,solved
```

Use two static linear import_solid inputs in the same frame. The audit
compares the union of fixed_axes, pressure_Pa, traction_Pa and observation
patches, including their names, loading and axis sets and bidirectional
planar coverage. A missing or noncomparable patch fails the audit. A probe
uses the first triangle with a reconstructed point within tolerance_m
and returns local node indices, source tags and interpolation weights.
With solve_fields=true both solves run only on success. Check solved before
reading the two full fields and rebuilt minus reference probe displacements.
This checks surface registration only. Check gravity, bulk material and
interior geometry separately. No extra supports, dynamic cases or curved
elements. A shared edge gives the same continuous P1 displacement.

两份静态一次 import_solid 输入须共用坐标系。检查两侧固定轴、压力、
牵引和观测面组并集，核对名称、设置和双向平面覆盖，缺面或不可比
均不通过。测点按重构距离容差选首个合格三角形，保留节点索引、
原标签及插值权。合成例把一条边平分，权重从 0.3、0.2、0.5 变为
0.1、0.4、0.5，两次竖向位移均约 −5.95 nm。开启 solve_fields 且核对
通过后才求解。查看 solved 后再读全场与新减旧位移。另核重力、材料
和内部几何，暂不含额外支承、动力工况与曲面单元。

## Audit an assembly / 装配关联核对

```sh
os-physics --run-example workflow/assembly_audit --fields steps/audit/fields/changes,steps/audit/fields/patches
```

Pass two complete import_contact inputs to remesh as reference and rebuilt.
For each named planar P1 face on either side, inspect uses by input path
(including stage and pulse indices), missing tags and bidirectional coverage.
Declare deliberate edits with intended mapping exact input paths to new
values. To remove an entry specify the resulting parent object. List order
matters. Unused declarations, unexpected edits, displaced or missing faces
and local initial temperatures on reordered coordinates block solve_fields.
Each successful solve retains both histories. The synthetic case halves one
foundation stiffness. The check covers registered boundaries only. It cannot
certify interior material assignments, beam hits or contact convergence.

将两个 import_contact 输入作为 remesh 的 reference 和 rebuilt。按体名与平面标签
核对两侧覆盖，uses 给出约束、接触、连接耳、光束、观测与各步载荷的输入位置。
intended 用确切路径和预期新值声明主动变更，删除项请指定变更后的父对象。
列表按顺序核对。未用声明、意外修改、面域失配、节点坐标改变后仍用逐点初温
都会阻止可选的两次求解。合成例仅将一侧弹性地基刚度减半。只检查已引用
的 P1 边界，不验证内部材料分布、光线命中或接触收敛。

## Region coverage and gravity / 材料域与重力

```sh
os-physics --run-example analysis/remesh --fields regions/glass
os-physics --run-example workflow/assembly_audit --fields steps/audit/fields/regions
```

remesh compares P1 cells of the same material group in registered metres,
per body for assemblies. Both relative volume errors compare the shared
volume with the corresponding side. coverage_tolerance applies to each.
The check uses bounding boxes and convex intersections of barycentric
half spaces, assuming valid nonoverlapping tetrahedra. This can be
quadratic for changed meshes. tolerance_m still applies to surface
registration. A declared property change in an assembly does not waive
volume coverage. Inspect centroid_m, mass_kg and weight_N (null without
density) alongside the load settings.

Each import_contact stage also accepts volume_loads, for example
`[{"body":"cold","region":"pad","force_N_m3":[0,0,100000],"power_W_m3":500000}]`.
Each constant density integrates equally to the four P1 vertices per
cell, in addition to gravity, surface loads and beams. Inspect
case/metadata/volume_loads by zero-based stage. The 10 mm cube receives
0.1 N and 0.5 W. Loads follow the region when changing its subdivision.
No transfer of spatially varying initial state is implied.

按体和材料组在注册坐标系内求四面体凸交集，共同体积相对两侧的误差
均须满足 coverage_tolerance。仅适用于无重叠的有效 P1 网格，改网后
最坏为平方复杂度。tolerance_m 仍用于面定位。声明材料参数变化不能
跳过体积核对。查看质心、质量和重力合力，无密度时后两者为空。
上例逐阶段增加均匀体力和功率密度，每个单元均分给四顶点，和重力、
面载荷、光热叠加。10 毫米立方体共受 0.1 牛、0.5 瓦。按零起始阶段
查看体载荷记录。重新剖分后仍按区域积分，不转移逐点初场。

### Carry local heat and slip / 搬移局部热量与摩擦历史

```python
from copy import deepcopy
from os_physics import bench, remesh
a = bench.example(False)["assembly"]
a["thermal"]["initial_K"]["hot"] = list(range(300,308))
b = deepcopy(a)  # replace body meshes here, keep original initial_K as source
r = remesh.solve(a, b, transfer="continue", solve_fields=True)
print(r["previous_end_s"], r["transfer"]["hot"]["difference_J"])
```

For audited import_contact assemblies use transfer="initial" for the
source initial field or "continue" for its final temperatures and friction
memory. Keep both input initial_K entries identical. Inspect transferred_case.
The rebuilt clock starts at zero. Fixed-pair endpoint steps re-equilibrate
using nearest source anchors per pair, common normals and cumulative work
per pair. Inspect contact_transfer distances in metres. This does not
conserve local tractions. Keep capacities and ties unchanged, omit fixed_K.
Intersect like-material tetrahedra and integrate the P1 interpolant of
vertex enthalpies. For affine capacity_law use the same lumped storage as
the solver, with reference_K inside each valid interval. Correct the
interpolant to each cell mean and limit to material extrema. For each
tie bearing shift its projected bulk temperature to retain the old
area mean before combining energies and inverting nodal enthalpy.
Check tie_before_J and tie_after_J for redistribution between a body and
its half ties. before_J and after_J include both. Compare
intersection_J and assembled_J relative to reference_K. Shared vertices
redistribute energy locally while conserving the body total.

两案保留相同的原初温输入。通过几何、载荷与支点核对后，initial 搬移初温，
continue 用原末温和接触历史重启，重建时钟从零计。无定温，保持热容与拉杆不变。
支持线性变热容，公共参考温度须在各材料有效范围内。按同材料四面体交体积
积分节点焓插值，修正均值并限幅。两端各分一半拉杆热容，先平移端面温度
以保留原面积均温，再合并节点能量反解温度。总量含对应半杆，单元与半杆间
可再分配，另列 tie_before_J 和 tie_after_J。摩擦锚点按同一对内最近样点
搬移，保留每对累计功，在新网格重平衡，检查距离与力变化，不保证局部牵引守恒。

### Pair force on a new mesh / 新网格接触合力

```python
from copy import deepcopy
from os_physics import posts, remesh
a = posts.lift_off()["assembly"]
r = remesh.solve(a, deepcopy(a), transfer="transport", solve_fields=True)
b = r["fields"]["rebuilt"]["result"]
print(b["contact_transfer"]["pairs"], b["history"][0]["resultants"][1]["force_N"])
```

Use transport in place of continue for equal-area planar pairs with
unchanged laws. Target quadrature points in solver order take the
nearest remaining source areas until filled. Apply the same convex
weights to friction anchors, pressures and shears, preserving integrated
traction per pair to roundoff for equal areas. For a common tangential
stiffness, averaging anchors also averages the sum of tangential motion
and elastic shear divided by stiffness. Only that history and cumulative
work enter the next equilibrium. The normal law recomputes pressure
from the new gap. Compare before_N and after_N with the first rebuilt
resultants. Moments use the assembly origin. Inspect max_distance_m
and moment changes. This order-dependent assignment need not preserve
local peaks, moments or force after re-equilibration.

等面积平面接触对可用 transport。按新积分点顺序逐个取最近尚未用完的
原面积，同权平均摩擦锚点、压力与切应力，核对每对合力。以 0.25 和
0.75 平方米、压力 10 和 30 Pa 为例，转为 0.5、0.25、0.25 平方米后
压力分别为 20、30、30 Pa，法向合力仍为 25 N。新步仅继承锚点和累计功，
按间隙重求法向力。检查最远搬移距离、相对装配原点的力矩与重平衡后合力。
分配依赖顺序，不保证局部峰值、力矩或重平衡后合力不变。

### Face projection with moment balance / 面交投影与力矩守恒

```sh
os-physics --run-example analysis/remesh_contact --fields fields/rebuilt/result/contact_transfer/pairs
```

Use `transfer="projection"` with the same continuation restrictions as
transport. The installed synthetic case bisects edge 2–4 of the hot pad
and its incident tetrahedron, joint and foot triangles. Four bodies,
three frictional pairs and a separate tie core continue from the last
cooled state through a second heating and unloading cycle. The new
clock starts at zero. Inspect transfer by body and compare the mapped
pair loads with history[0].resultants **after** re-equilibration.

For each planar pair reconstruct a separate affine field on every
three-point integration triangle, intersect old and new triangles, then
integrate products with the new basis by a degree-two rule. The local
L² projection preserves constant and linear test integrals, hence force
and moment about the frame origin. Inspect source_skipped_m2 and
target_nearest_m2 for roundoff slivers (at most 64 machine epsilons of
pair area each). Source slivers are omitted and target slivers use nearest
samples. Coverage and integrated moments are checked. Projected tractions
are signed diagnostics. Near an opening they can show tension_Pa and
shear_excess_Pa above the compressive Coulomb bound. Only the projected
anchors and accumulated slip work carry contact history into equilibrium,
which enforces contact again and may change both force and moment.

用 projection 沿用 transport 的续算限制。合成四体台架将热垫 2–4 边及其
相邻四面体、接缝与底面三角形二分。三对摩擦接触、独立芯温从冷却末态续算，
新钟归零。按体检查热账，另比较投影与重平衡后首步的合力及力矩。

按每组三积分点重建独立仿射场，在新旧面交片上用二次精确规则积分，
局部 L² 投影保留零阶与一阶矩。每片面积不超过该对总面积乘以 64 倍机器
精度时，忽略原片、新片按最近样点填充，另报面积并核对覆盖与积分矩。
开离附近可能出现拉应力或超库仑限的切应力，查看 tension_Pa 和
shear_excess_Pa。投影牵引仅用于诊断。重平衡继承摩擦锚点和累计滑功，
重新施加接触律，合力和力矩可变。

### Compressive transfer / 受压与摩擦约束

```python
from os_physics import examples, remesh
case = examples.load("analysis/remesh_contact")
case["transfer"] = "coulomb"
r = remesh.solve(**case)
print(r["fields"]["rebuilt"]["result"]["contact_transfer"]["pairs"][1])
```

The optional coulomb mode adjusts the signed projection with the smallest
area-weighted squared traction change that retains each pair's force and
moment while enforcing compression and the Coulomb disk at every sample.
Six dual variables shift traction by a uniform vector plus a rotation
field before projection onto each cone. The solver checks the normalized
force and moment residual against 1e-10 using total area, its square root
and peak projected traction. A pressure center beyond the target sample
bounds is infeasible. Other unresolved solves need a different mesh or
signed projection. Swapping the two example meshes gives a hot seat
center at x = 8.667 mm beyond the last coarse sample at 8.5 mm.

tension_Pa and shear_excess_Pa describe the uncorrected projection.
Adjust anchors by the shear correction divided by tangential stiffness
to keep the projected relative tangential motion. Inspect coulomb for
peak correction, original and final shear storage, and the energy change
from the cone correction alone. Remapping energy changes are separate
from slip heating. Re-equilibration can still change the loads.

coulomb 模式在有符号投影后逐点施加非负压力和库仑圆盘约束，保持每对
合力和力矩，最小化按面积加权的牵引平方改变量。以六个对偶变量叠加
平移和转动场，再逐点投影到摩擦锥。按总面积、其平方根及原投影牵引峰值
归一化，检查合力与矩残差不超过 1e−10。若压力中心超过目标积分点范围，
受压解不可行。如对调上例两网格，热端压力中心 x 为 8.667 毫米，粗网格
积分点最远仅 8.5 毫米。其他未解情况可换网或单独检查有符号投影。

拉应力和超限量仍指修正前。锚点增加切应力修正值除以切向刚度，保留投影
切向相对位移。coulomb 列出修正峰值、原网与新网切向储能以及单独施加锥
约束的能量变化。搬移能量差不计入滑动发热，重平衡后载荷仍可变。

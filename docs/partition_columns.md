# Recede, resurface or replace / 退移、表面重置与实体替换

In partition_history, register a direction for each continuous skin on
the **next** advance after retreat or explicit rebuild.

```python
from os_physics import partition_contact
f = advance["follower"]
f.update(carry=True, history_axes={"bar":[0,0,-1]})
f["expected"] = partition_contact.registration(
    rebuilt, fixed=advance["fixed"], skins=f["skins"],
    loads_N=advance.get("loads_N"), cell_power_W=advance.get("cell_power_W"),
    identities=f.get("identities"), history_axes=f["history_axes"])
```

Use carry on the previous interval too. The axis points outward in the
undeformed material frame. Both skins must be single-valued graphs along
it. The caller asserts material continuity along each column regardless
of depth. Without an axis, only coincident, co-oriented facets match.
Review the indexed loads and supports before accepting registration.

For charted sources, skin_transfer reference areas are projected m².
chart.parent_faces gives one map per receiver, keyed by zero-based donor
face with the same material and identity, before partner filtering.
chart.before_m2 and after_m2 give true undeformed areas. The spring uses
projected area averaging, partner checks and the current Coulomb limit.
Current force, spring energy and heat flux still use physical areas.
heat records friction energy sent to source and partners in J by source
site since tracking began. It follows the same extensive fractions as
wear, even if the partner changes. It is never injected again. Older
checkpoints start this ledger on continuation. Thin split panels can
still fail coverage (#2763). See tests/test_partition_columns.py.

同一材料沿给定方向退移时，在下一段按上例注册。两张表面都须沿该方向
单值，方向使用未变形坐标。调用者确认跨深度连续，不给方向则仍用共面
规则。父面编号从零开始，按投影面积分配历史，当前受力与能量按真实
面积计算。分热记录随源面继承，不会再次加热。旧断点从续算时起计。

* Change per-face identities to reset only surface history. 改逐面身份只重置
  对应表面，实体温度、速度与内部变量照常转移。
* Use `replace=[["bar","A"]]` on an explicit rebuilt edit or partition_edit.solve
  to remove the entire named region and initialize its successor from fill,
  even with identical geometry. 同名整区替换时，旧料全扣、新料全补，测点
  换代并切断表面继承。整区替换不能在同一步使用
  retreat。不同材料仍按各自区域处理。

## Independent load clocks / 异步力与热源

```python
changes = [{"time_s": .125, "cell_power_W": [2,0,0]},
           {"time_s": .25, "loads_N": forces},
           {"time_s": .5, "cell_power_W": [0,3,0]},
           {"time_s": .875, "loads_N": zeros, "cell_power_W": [0,0,0]}]
f["load_changes"] = changes
f["expected"] = partition_contact.registration(
    rebuilt, fixed=advance["fixed"], skins=f["skins"],
    loads_N=advance.get("loads_N"), cell_power_W=advance.get("cell_power_W"),
    identities=f.get("identities"), history_axes=f.get("history_axes"),
    load_changes=changes)
```

Times are strictly increasing seconds inside one advance, relative to
its start. Each change replaces the complete array of the specified
channel for the **following** interval. Other channels hold. Initial
values are the advance inputs (default zero). Forces use material axes.
Registration checks the union of active cells and nodes. Combine
simultaneous changes in one row. Times must match exactly to share a knot.
The original substeps still specify the uniform motion samples. Interior
changes interpolate translations linearly and rotations along the shortest
arc. Specify start poses or continue a carried state for first-step motion.
Subdivide half turns before interpolation. Changes do not remap contacts.
Use contact_steps.elapsed_s and dt_s for the actual clock. The interval
reports the actual substep count, integrated input_J and dynamic work
including support_J if supports are defined. New steps also change time
discretization error. Refine the motion history independently.

一秒示例见 tests/test_partition_clock.py。按段内相对时刻升序给出整组
新力或功率，同时变化合写一行，未给通道保持。初始值取 advance。
力用材料坐标，原等步运动序列插入事件，平移线性插值，旋转走短弧。
需显式给初态或沿用前段，半圈转动先拆分。注册核对全段作用位置并集。
切换时延续接触和黏弹记忆，按实际步长计算热源、滑热、耗散与支承功。
仍需独立加密运动时间网格。

## Replace part of a solid / 局部实体换料

On an explicit rebuild use `replace_cells=[1,4]` in the edit or
`partition_edit.solve`. These distinct zero-based **rebuilt** tetrahedra
of existing body-material pairs receive only fill, including eigenstrain
and internal variables. Intersections with the original stock are counted
as removed. Do not also use whole-pair replacement on those pairs.
The same indices can be used directly in cad_reshape.reshape for the
thermal and displacement fields. Check the target mesh before selecting
indices. Keep the list with the edit, including on replay.

The shared P1 basis still mixes temperature, displacement and velocity
near the seam. Separate material names are needed for independent traces.
Inspect projected kinetic and elastic energy separately. A probe on a
same-material boundary between retained and renewed cells is ambiguous
and rejected. Carried contact history resets on new exterior facets of
the selected cells, with wear and heat ledgers bound to source sites.
A renewed partner breaks spring continuity. The next interval starts a
fresh surface history on those faces. No automatic machining is implied.

在显式重建中按重建后四面体零基编号给出 replace_cells。选中的新单元
完全使用补料，旧料交叠量计入扣除。相同体和材料不能同时指定整区替换。
温度、位移和速度仍按共节点投影，交界会混合。需独立温度时另立材料名。
新旧同材交界的测点有歧义，拒绝续接。所选单元外表不继承接触弹簧，
分热和磨损仍跟随源面。验证见 tests/test_partition_local.py，合成单纯形
换掉 1/24 m³，按 300 K 基准从 8 J 扣 2 J 补 5 J 得 11 J。

## Carry a named measurement or loading surface / 自动重绑测面与载荷

In partition_history name the reference exterior patches once. Each
patch belongs to one body and material. The rebuilt meshes may omit the
tracked labels. A label retained in the input must match the computed
triangles. Inspect history[i].surfaces for outward triples, true reference
area in m² and parent areas by **previous** triangle index. The detector
and load model both use these triangles. The restart mesh in segment_store
includes them even if the input mesh lacked labels.

```python
from os_physics import partition_surfaces
job["surfaces"] = {"top":["bar","A"], "end":["bar","B"],
                   "base":["seat","C"], "bottom":["seat","C"]}
advance["surface_loads"] = dict(
    fixed={"end":"xyz", "bottom":"xyz"},
    force_N={"top":[0,0,3]}, layer_W={"top":4},
    changes=[dict(time_s=.25,layer_W={"bottom":2}),
             dict(time_s=.75,force_N={})])
partition = partition_surfaces.bindings(job["surfaces"], observations, [1,2])
# archive_monitor.expose(path, partition=partition, ...)
```

Use surface_loads instead of fixed, loads_N and cell_power_W. For a
follower, supply tracked skins and omit expected, identities, supports
and load_changes. report_supports=True names each fixed patch for
dynamic work reporting and requires disjoint constrained DOFs.
force_N is total force in material axes with uniform reference traction.
layer_W assigns total power by patch area to incident tetrahedra as
**volumetric** heating. Check sensitivity to layer thickness. Changes
require a follower and replace the whole named map on that channel.
An empty map switches that channel off. The example supplies 1 J and
1.5 J in a second. See tests/test_partition_surfaces.py for the full
installed API, CLI, journal replay and two-plane measurement example.

Each source triangle must be covered by co-oriented facets to relative
area tolerance 1e-8 and vice versa. Plane tolerance is 1e-10 times the
largest source coordinate difference from its first vertex. This permits
folds, closed shells and changed triangulation on the same piecewise
planar footprint. It rejects missing or renewed stock, inconsistent
labels and partial facets. Use conforming, non-overlapping solids.
For explicit rebuilds, recessed or newly faceted surfaces need new registration.
Optical detector geometry must independently satisfy the optical model.

按初始外表面名称给出体与材料。各次重建可省略这些面组，保留时必须
与计算结果一致。按同向共面三角形双向交叠核对覆盖，允许折面、闭壳和
同一分片平面上的重新剖分。缺失、局部换料、跨面和冲突标签均拒绝。
只适用于共形无重叠实体，显式重建改变曲面离散需另行配准。输出外向
三角形及上一网格逐片交叠面积，存档重启与双面读数使用同一绑定。

surface_loads 替代自由度和编号载荷。随动接触使用跟踪面，不再手填
expected、identities、supports 和 load_changes。动态分支若设
report_supports，各支承约束自由度须互斥。力按材料轴给总牛顿数，
参考面上均布。layer_W 按面面积分给相邻单元作体热源，需核厚度。
异步变化仅用于随动接触，按通道整体替换，空字典关断。上例在一秒内
先后输入 1 和 1.5 J。测面仍需另满足光学几何要求。

## Opposing and folded retreat surfaces / 两侧与折面退移

A skin need not be single-valued along one direction. Partition its
reference faces by stable identities. On the incoming interval give
a direction **per identity** rather than a single vector per body.

```python
f["identities"] = {"bar":["lower","upper"]}  # in this mesh's face order
f["history_axes"] = {"bar":{"lower":[0,0,-1],"upper":[0,0,1]}}
f["expected"] = partition_contact.registration(
    mesh, fixed=advance["fixed"], skins=f["skins"],
    identities=f["identities"], history_axes=f["history_axes"])
```

Register the previous interval's identities too, using carry on both
intervals. After a cut, give one identity for every new triangle, even
on newly exposed materials. Each chart must be outward and single-valued
in both meshes. Every identity must be present on both sides. A projected
overlap within one chart is ambiguous and rejected. Different charts may
coincide in projection. The contact search uses actual positions. Spring,
wear and slip heat histories use same-chart overlap and matching material.
The transfer chart reports projected and physical reference areas and
the identities before and after. A seam is a history boundary. Check
unmatched areas, removed energy and sensitivity to seams and direction.
This requires known continuity along each chart axis, the same wear-layer
conditions as before and an explicit choice of face identities. Use
indexed registration, independently of surface_loads.

按旧、新网格相应面顺序指定逐片身份，在新段按身份给外向轴。各片组投影
仍须单值，允许组间重叠。缺失组、反向或组内多值均报错。仅跨同组同材
继承，缝边不互借。接触使用真实位置，历史按投影面积传递。核对未覆盖量、
移除能量和方向敏感性。材料连续性与新面分组须独立确认，切削仍需满足
原内层条件。此用法走显式注册。tests/test_partition_atlas.py 中两侧
各受压 100 Pa，滑行 5 mm，扣除弹性段后总滑功 0.096 J，合计退移
96 mL，重新搜索后两侧各保留超过 0.49 m²。

### Temperature-dependent sliding / 温变滑动

In advance.follower add a table per selected source and target. Each row
gives K, friction coefficient and fraction of heat entering the source.

~~~json
{"friction_tables":{"bar":{"seat":[[295,0.2,0.1],[310,0.05,0.85]]}}}
~~~

At each pressed quadrature point take the arithmetic mean of the two
interpolated skin temperatures. Interpolate both properties linearly,
rejecting out-of-range trials. Keep the ordinary pair mu as an upper
bound for transfer of spring history between meshes. The local law
replaces both constants during the solve. Repeat the table on each
interval that needs it. A decreasing coefficient may cause additional
return slip under stored elastic extension. Check constitutive validity
independently. No flash temperature or spring energy recovery model.

Each iteration uses the original incoming anchor and current geometry.
The thermal correction includes the fixed-geometry derivative of sliding
work and heat split, with the lower segment slope at interior knots.
Mechanical corrections use updated thermal strain. Geometry, contact
branch and friction forces are refreshed on the next iteration. Inspect
both residuals and refine in time. This iteration need not converge.

按热分离两侧的形函数插值得到接触点温度，再取算术均值。表中依次为
开尔文、摩擦系数和源面分热比例。压紧时逐次查表，试算越界拒绝。
原 mu 为切簧换网裁剪上限。各求解区间单独给表。热校正含固定几何
滑功与分热导数，力学修正后重搜接触。原残差判据不变。系数下降可使
原有切簧进一步滑动，未建闪温及弹性能回收模型。合成旋转、变步载荷
与六节点热切线差分见 tests/test_partition_friction.py。

## Automatically follow a generated cut / 自动跟随实体切削

Use the same named surfaces for several generated retreat edits, with
carry and surface_loads on each advance. List every material that may
appear on a mixed skin. A single material still means exactly that one.

```python
job["surfaces"]["top"] = ["bar", ["A", "B"]]
advance["surface_loads"].update(
    pressure_Pa={"top": 10}, layer_flux_W_m2={"top": 1},
    traction_Pa={"top": dict(origin_m=[0]*3, value_Pa=[0]*3,
        gradient_Pa_m=[[12,0,0],[0]*3,[0]*3])})
```

All loads add. Positive pressure points inward per facet. Traction equals
value plus gradient times position minus origin in parentheses. Both use
the edited reference mesh and material axes, fixed within the interval.
The consistent nodal force on vertex i integrates the affine traction as
area times (sum of three values plus value i) divided by 12. Flux deposits
power into the first cell layer. A clock change replaces just the named
channel maps. The other channels hold.

On generated cuts only, the solver follows clipped edges and tetrahedron
parents, including on a named subset of the wear skin. Inspect facet_m2,
materials, parent_cells and incident_faces. An edge or vertex may have
several incident facets. These are candidates for ancestry. Actual history
overlap is in the next skin_transfer chart. Auto columns follow connected
components sharing edges. columns.methods reports mean for the old
area-weighted outward direction. If this fails on either mesh, hemisphere
maximizes the minimum outward dot product with all old and new unit
normals subject to a unit box bound. Any component along a common tangent
is removed before normalization. This checks orientation only. Actual
projected overlaps are still checked on carry. Inspect the selected axes
and compare against independent material directions.
Each component must remain a single-valued graph. Missing faces,
ambiguous seams and undeclared exposures stop the run. Newly exposed
materials cannot borrow springs from a different material. For more
general chart choices use explicit registration as above. Explicit mesh
rebuilds still require unchanged footprints. Planar detector bindings
still need single-material labels. For a faceted curved gauge, inspect
mean_K, mean_displacement_m and mean_normal_m after each edit. These
are area means of the material-side P1 traces using local outward normals
and exclude base motion. See tests/test_partition_facets.py for a full
two-sided example with a journal restart between cuts.

连续退移各段都用 carry 和 surface_loads。允许露出的材料逐项列明。
基于切边端点与原单元追踪表面和子测区。新片在棱边、顶点可能有多个
候选父面，实际同材继承量见下一段 skin_transfer。以共边连通片的旧面
面积加权外法向建立投影。若新旧片组有反向或掠射面，则在单位盒内
最大化对新旧单位法向的最小内积，去掉公共切向分量后归一化。该方向
仍须与实际材料连续方向核对，每片组须保持单值。拒绝缺片、测区归属歧义
和意外露料。显式重建仍要求足迹不变。曲面测区按退移后分片参考面积
对材料侧温度、位移与局部外法向位移取均值，不含基座运动。平面探测器
仍限单材料。正压向内，仿射牵引按材料轴和参考坐标一致积分，热通量
按面积加到邻层单元。各通道累加，异步切换只替换指明的通道。

## Joint contact correction and opening heat / 热力联立与开离放热

```python
from os_physics import partition_contact, project
f = job["edits"][1]["advance"]["follower"]
f.update(release_heat=True, joint=dict(step_m=1e-7, step_K=.001, report=True))
result = project.run(job, "partition_history")
step = result["history"][1]["interval"]["contact_steps"][-1]
watts = [0.] * len(step["temperature_K"])
watts[0] = 1.
delta = partition_contact.linear_response(step, trace_W=watts)
```

These independent options default off. With release_heat, opening or
switching away from an active friction partner or its material destroys
the old tangential spring. Its stored energy is ½ times stiffness per area
times previous current area times squared extension. The source point and
the old target anchor receive this energy over the step, using the old
pair's split evaluated at the endpoint temperatures. Inspect
contact.openings, contact.released_J and interval.released_J. This adds
to the thermal balance and contact_J. Slip work, wear and cumulative
friction histories count sliding only. The assumption of complete local
thermalization requires independent justification. It precludes later
recovery of that spring. No heat is assumed for energy changes on mesh
projection, for disappearing material at edits or for normal unloading.
Subdivide for events inside a step. Split quadrature uses the incoming
spring reconstructed on the refined panels.

Joint Newton uses the full endpoint residual at frozen incoming history,
time increment, loads and prescribed base motion. Elasticity, expansion,
consistent inertia, transport of heat and Maxwell heating use analytic
blocks. Contact force and heat use two fresh searches per skin degree of
freedom with centered perturbations in metres and kelvin. This includes
shape, area, lever arm, slip, table dependence and release heat. The cost
can be high. Select increments for your lengths and temperatures and
repeat with different increments. A detected change of partner, target
facet, contact state, friction branch or table slope across these probes
stops the calculation. Stability at discrete probes cannot exclude a
switch between them. No differentiability is assumed at a switch.

With report enabled, jacobian is the full CSR derivative of mechanical
residual in N followed by thermal residual in W against nodal xyz in
material axes (m) then the ordered temperature traces (K). Fixed rows
include reactions. trace_nodes maps traces to geometric nodes, including
duplicates on material interfaces. linear_response applies loads_N and
prescribed_m shaped like displacement_m (prescribe on fixed axes only)
and trace_W shaped like temperature_K. Omitted increments are zero.
Results are first-order **increments** in material axes for this one step.
They include support reaction changes. They do not propagate history or
recompute a time path. See tests/test_partition_joint.py for a complete
two-sided perturbation check with a different nonlinear correction.

两个选项默认关闭，互相独立。release_heat 在开离、换伴或切换对侧材料
时销毁原活动切簧。按上一步当前面积和弹性伸长计算储能，假设全转热，
按旧配对及步末温度分给源点和旧锚点。释放量另列，计入接触总热，
不重复计入滑功、磨损及其累计量。该假设须另行论证，释放后不能再
恢复该弹簧。网格投影、切除材料和法向卸载不作此放热。分片积分使用
细分后的来簧重建，步内事件仍需加密。

joint 对固定入步历史、基座运动和时间步的步末热力残差联立校正。实体
刚度、热胀、一致质量、导热和黏弹热用解析块，接触按皮层自由度以米、
开尔文为单位双向扰动重搜，含面积、力臂、滑移与分热。计算量较高，
步幅须按模型复核。检测到差分跨支路即拒绝，有限采点不能保证中间无
切换。report 输出 CSR，行依次为材料轴力残差和热功率残差，列为节点
位移和各材料温度迹。linear_response 返回单步一阶增量及支承反力增量，
不传播前后时步。约束位移增量只可施加在固定自由度。

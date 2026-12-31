# Moving seats with wear / 移动接触面磨损反馈

Pass these options to `layer_contact.solve` with a timed stack and
one absolute travel and yaw map per stage. For example, add the following
to a four-stage job with a 40 mm square cap over a preloaded pad.

在四阶段定时算例中，40 mm 方盖板位于预压垫片上方。向
`layer_contact.solve` 传入以下选项。每步给绝对行程和转角。

```python
options = dict(carry_friction=True, allow_detach=True,
               travel_m=[{}, {"cap":[.01,0]}, {"cap":[.08,0]}, {"cap":[0,.01]}],
               yaw_rad=[{}, {}, {}, dict(base=1.5707963267948966,
                                         pad=1.5707963267948966,
                                         cap=1.5707963267948966)],
               reentry_rate_per_s=0.5,
               wear_m3_J=dict(upper=1e-12, lower=2e-12), wear_feedback=True)
```

Reentry searches the most recent coverage in upper material coordinates.
Shear rotates with the lower body and decays over elapsed sample time.
Unloaded coverage clears older shear. Unobserved motion adds no slip.
Use unseeded history without trace_normal. With project_shear=True
only retained sites receive the previous step's projected shear. Older
reentry memory fills separate sites. Add trace_entry=True to apply the
last covered chord to the recovered spring. Decay still uses sample times.
A same-step excursion through a hole starts relaxed on return.
The optional site_memory replay remains separate and contributes no heat.

重入按上体材料坐标回查最近覆盖，剪力随下体转动，按覆盖采样间隔衰减。
撤压清空，未观测行程不补滑功。重入要求无种子且关闭 trace_normal。可同时投影剪力和追踪入口，
投影仅作用于延续点，重入点单独恢复并施加最后一次进入后的弦行程。
衰减仍按采样时刻，同步穿孔再入默认松弛。test_reentry_projection_entry
合成返回 1200 mm²，仅恢复剪力时 −24 N，追踪反向行程后 +24 N，
扣除两倍弹性伸长后新增滑功、回热和两侧磨损折算功各为 0.3599904 J。
材料点 site_memory 独立回放，不另加热。

Each stage stores cumulative removed nodal volumes in material_wear_m3.
With feedback enabled, divide each side by its lumped full face area
(one third per triangle vertex) to obtain material_wear_depth_m.
The next step interpolates both depths on the new overlap and adds
their sum (history[0].wear_gap_m) to the gap. Departing samples use
the same depths on the old overlap. Pressure, Coulomb limit and
pressure-dependent conductance follow the new opening. An optional
interface gap_film adds k_W_mK / (depth_m + positive opening) in
parallel. Background conductance stays fixed. Only new slip heats the
bodies. Use small increments and independently calibrated coefficients.
This small-recession approximation preserves mesh, bulk properties,
normals and nominal overlap. Check mesh and time refinement.

每阶段将两侧累计节点磨损体积 material_wear_m3 除以完整表面节点面积
（三角形各顶点分摊三分之一），得到 material_wear_depth_m。需启用反馈。
下一步在新交叠面插值两侧深度并相加，作为附加隙 history[0].wear_gap_m。
离场点使用相同深度和旧交叠面。压力、摩擦限值与压力热导随之变化。
可选 gap_film 以导热系数除以膜厚加正开度，作为并联热导。背景热导固定，
只回热新增滑功。小磨损近似保持网格、体物性、法线和名义交叠不变。
系数需标定，检查空间和时间细化。

Synthetic checks / 合成核对（tests/test_travel_path.py）

- test_rotated_reentry — zero decay without wear, 90° return, −24 N
  along y and no new slip work / 无磨损、无衰减，转动重入，沿 y 方向
  −24 N，无新增滑功。
- test_worn_pressure_and_film — 0.196 J/m² and total recession
  0.294 or 0.882 µm give 41.2 or 0 kPa and 2.9504 or 1.189742 W/K
  / 两侧总磨损分别为 0.294、0.882 µm，压力与薄膜并联总热导如上。
- test_worn_departure — fully worn open before exit, zero departure
  heating / 离场前已磨损张开，离场热为零。

### Recede the mesh and transfer heat / 表面退移与热容转移

Call `state = layer_contact.worn_state(out["stages"][-1])` on a timed
travel result with wear_m3_J. Apply cumulative wear once to the placed
reference nodes, independently of wear_feedback. The upper and lower
surfaces recede along +z and −z respectively. Preserve P1 connectivity
and material indices. Reject cell collapse or inversion. Within each
layer intersect the old and retained tetrahedra and project temperature
rise with a consistent mass matrix. Inspect initial_K, lumped capacity_J_K
and layers. Energies use reference_K as zero, so removed_J can be negative.
The projection conserves integrated heat up to numerical error but may
overshoot local extrema. Requires constant volumetric capacities. Use
this snapshot for a new analysis. Rebuild contact, restraints and loads
before solving again. Do not also impose the old wear gap.

定时移动算例在选定步末对已放置的参考网格一次施加累计磨损，上体底面沿
+z、下体顶面沿 −z 退移。保持一次单元连接和材料编号，拒绝塌陷或翻转。
逐层对新旧四面体求交，用一致质量矩阵投影相对参考温度的温升。返回新网格、
节点温度和集中热容。分层核对移除能量、剩余能量及投影误差，参考温度以下
移除能量可为负。限常体积热容，局部极值可能过冲。此快照用于新分析，
续算需重建接触、约束与载荷，勿重复计入磨损间隙。test_worn_state 用
1000 K/m 解析温度梯度核对两侧不同深度的切除能量。

### Hold the worn joint / 保载续算

```python
from os_physics import solve, layer_contact
case = layer_contact.worn_case(out["stages"][-1], duration_s=1., refine=True)
held = solve(case)["history"][0]
print(held["resultants"], case["metadata"]["wear_transfer"])
```

Supply a timed travel stage with wear and carried friction, without
coolant streams. Keep the resolved nodal forces, prescribed displacements
and heating for another interval on a new clock. Check the loads before
reuse. Each worn face projects onto its original seat_z_m plane with +z
inward on the upper body. The interpolated geometric separation augments
the nominal gap once. This approximation ignores changes of normal,
area and the small moment arm between the two friction forces.
Ordered anchors and cumulative work persist. Re-equilibration can cause
new sliding when capacity falls. Only new sliding heats the bodies.
No further geometry update within this hold.

Optional refinement splits each affected tetrahedron into four at its
centroid, interpolating P1 temperature exactly. Exterior triangles and
existing node IDs remain fixed. Read metadata.layer_node_ids for the new
indices. This interior subdivision cannot restore inverted cells or
resolve finer surface detail. See issue #2576 for a thin intersection
failure before refinement.

输入有磨损与摩擦延续的定时行程步，暂不接冷却流。按新时钟保持已解析的
节点力、位移和热输入，续算前核对。以原座面投影配对，几何分离量只加一次，
不再传旧磨损隙。不修正法线、面积与切向力间小力臂。延续锚点和累计功，
容量下降导致重平衡时可新增滑功，仅新增部分发热，保载步内不再改形。
可选细分将受影响四面体按重心一分为四，线性插温，保持表面网格，按
layer_node_ids 查新层号索引。无法补救已翻转单元。合成 test_worn_restart
中总退移 0.294 µm，压力降至 41.2 kPa，重平衡新增约 1.55 µJ。

### Refine the contact faces and change loads / 接触面细分与变载续算

```python
from os_physics import examples, layer_contact
job = examples.load("analysis/layer_contact")
steps = job["stages"]
job.update(holes=[], shape=[1,1], carry_friction=True, travel_m=[{},{}],
           wear_m3_J=dict(upper=1e-9, lower=2e-9), stages=steps[:2])
job["thermal"]["times_s"] = [0.,1.,2.]
stage = layer_contact.solve(**job)["stages"][-1]
out = layer_contact.worn_path(stage, times_s=[0.,1.,2.], stages=steps[2:])
for s in out["stages"]:
    print(s["summary"][0]["seats"][1]["force_N"], s["result"]["history"][0]["imbalance_J"])
```

Use a timed wear stage with wear_bindings saved by solve. Supply complete
replacement moves, loads and heaters per interval from local time zero.
Each contact triangle and its incident tetrahedron split into three about
the face centroid. Original node IDs and baseline nodal powers persist.
New nodes interpolate the projected P1 temperature and prior elastic motion.
Rebuild restraints, guides, face loads and heaters by name. Update any
face_weights for the new node list. metadata.restart_adjustment_J measures
the change in projected heat on restoring fixed temperatures, including
roundoff. Inspect friction_history per seat for projected shear force and
first moments on retained overlap before equilibrium. material_work_J starts
at zero here. Cumulative seat work retains the old total.

Optional travel_m gives one absolute xy offset map per interval **relative
to the saved placement**. Unlisted layers return to that placement. By default hold yaw
fixed. reentry_rate_per_s reuses sampled history and any saved off-seat
regions. Refine the input clock to resolve crossings. Endpoint friction,
fixed recession throughout, constant heat capacities, fixture temperatures
only for baths, no cavities or coolant streams. The default subdivision leaves
original edges intact and does not establish mesh convergence.

给定时磨损步，需含新版本保存的 wear_bindings。时钟从零起，逐步重给
规定位移、力和加热。接触三角形及相邻四面体按面重心一分为三，保留旧节点
编号和基础节点功率。插值投影后温场及旧弹性位移，按面名重建约束、导向与
载荷，自定面权重须更新。恢复定温后与投影热量的差值含舍入误差，见
metadata.restart_adjustment_J。逐座查重平衡前保留区剪力合力与一阶矩。
材料功只累计续算增量，座账延续旧累计功。可给相对存档位置的逐步绝对
平移，未列层回存档位置，默认保持原转角。重入可恢复已存场外历史。端点模型须
自行细化时钟，续算内不再退移，限常热容和夹具定温，不接腔体或冷却流。
默认原边未细分，不能据此认定网格收敛。上例为合成弹性导向，移开后上座
法向力为零，压回约 69.47 N。test_wear_path 另核对双侧不同剖分的
−32 N 剪力、反向滑功以及离场再入后从 −24 N 衰减到 −12 N。

### Turn after edge refinement / 分边后转动

```python
out = layer_contact.worn_path(stage, times_s=[0.,1.,2.], stages=steps[2:],
    refine_edges=True, yaw_rad=[{"cap":.02},{}], reentry_rate_per_s=.5)
print(out["summary"][-1]["friction_history"][1])
```

Use the preceding example. With refine_edges, bisect every original seat
edge in a common order in all incident tetrahedra and named boundary faces.
Each triangle on the seat becomes four. This conforming nested refinement
retains the P1 recession surface. It does not remove old element boundaries.
Angles are positive about +z through each translated footprint center,
relative to the saved orientation at every step. Omitted names return to
their saved angle. The summary reports absolute yaw_rad. Use assembly axes
for prescribed motion and loads. The upper material carries the sample,
the lower axes transport shear. Resolve rotations with small input steps.
A single chord misses intermediate sliding and crossings.

With reentry_rate_per_s, friction_history evaluates reentry_initial_J and
reentry_stored_J on the same returning samples before equilibrium. Integrate
squared shear divided by twice tangential stiffness per area, before and
after exponential decay. The difference is reentry_relaxation_J, excluded
from sliding heat and wear. This estimate covers returning points only.
It does not measure all energy still away or projection losses. The
synthetic half-shear return in test_wear_path retains 0.6 µJ of 2.4 µJ.

沿用上例。refine_edges 按统一顺序二分全部原接触边，同步切分相邻四面体
与命名边界，每个座面三角形变成四片，保留一次退移曲面和原单元边界。
各步转角相对存档姿态，绕平移后各层中心的 +z 轴，未列层恢复存档角。
摘要为绝对角。规定位移与力按装配轴，材料点随上体，剪力随下体转动。
端点弦长不能解析中途穿越和滑动，须细化时钟。合成 40 mm 同心方片
相对转 45°，交叠面积为边长平方乘 (2√2−2)，按退移后 41.2 kPa 核对法向力。

设重入速率后，在相同返回样点按剪应力模平方除以两倍单位面积切向刚度积分。
重平衡前分别报告衰减前后储能和松弛损失，不计入滑功回热或磨损。
半衰剪力例由 2.4 µJ 降到 0.6 µJ。仅覆盖已重入样点，未计仍在场外的能量和投影损失。

### Account for shear while away / 离场材料储能

```python
from os_physics import examples, layer_contact
job = examples.load("analysis/wear_study")
job["continuation"]["reentry_rate_per_s"] = 0.5
r = layer_contact.wear_study(**job)
print(r["summary"][0]["friction_history"][1]["domain"])
```

Both layer_contact.solve and worn_path populate domain per seat when
reentry_rate_per_s is given. Initialize at the first accepted stage or the
supplied restart stage. Earlier uncovered history needs the saved regions below. Track
the median cells of previously compressed upper material in its own frame.
Subtract the current lower footprint, retaining cells over holes. Covered
but unloaded regions clear memory. away_m2 counts remembered area including
zero shear. At each endpoint the previous away energy plus newly departing
energy, both before this interval's decay, equals relaxation_J plus returned_J
plus away_J up to balance_error_J. Energy decays by exp(−2 rate Δt),
including the intervals of departure and return. cumulative_relaxation_J
sums these losses once. covered_J uses the new equilibrium, stored_J adds
away_J. sampling_error_J is reentry_stored_J minus the integrated returned_J.
Keep this diagnostic separate from slip heating and wear. The balance
covers the away ledger only. It excludes force work and projection on
retained contact. Refine motion and meshes. Thin polygon remnants and
sampling differences can persist (#2597). Long paths can fragment polygons.

两种入口给定重入速率后逐座输出 domain，始于首个已解步或给定续算步，
更早的场外历史不可恢复。上体受压中线区随材料移动，扣除当前下体覆盖，
保留落在孔内的部分。覆盖却卸载即清除旧记忆。away_m2 含零剪力记忆区。
上一步场外能量与本步离场能量之和，扣除本步松弛损失和衰减后返回能量，
余下为场外储能，另列数值残差。离开和返回均按整段时间衰减，能量指数为
剪力的两倍。stored_J 为重平衡覆盖区与场外之和。累计松弛损失仅统计一次，
不与重入采样账相加，不作滑功回热或磨损。采样差为返回样点储能减区域积分。
这里只核场外收支，不含保持接触区投影及外力功。长历程可能产生细片，须查
步长和空间分辨率。上例合成方片转 45°，离场 274.5166 mm²，初储能
0.549033 µJ，半秒后仍在场外 0.333005 µJ，松弛损失 0.216028 µJ。

### Restart during separation / 离场期间存档

Set reentry_rate_per_s on both the travelling wear seed and the continuation.
Save a complete seed stage as JSON, including wear_bindings.off_seat.
Each polygon uses metres in upper material axes relative to the footprint
center. Its remaining shear uses lower material axes in Pa. Preserve ordering,
fixtures and stiffness. The new rate applies from restart time zero. A more
recent geometric visit supersedes the saved polygon even if unloaded.
reentry_initial_J on an archived return uses the already relaxed shear at
restart. domain.cumulative_relaxation_J includes losses before restart.
Older stages without off_seat start with no outside memory. Omitting the
continuation rate resets off-seat memory. This supports one restart from
the original travelling stack into worn_path. It does not enable recursive
recession or eliminate quadrature error at polygon boundaries.

在行程磨损输入与续算中均设 reentry_rate_per_s，保存原行程完整步及
wear_bindings.off_seat。多边形按上体材料轴、相对中心给米坐标，已衰减
剪力按下体材料轴给帕。保持座序、夹具和刚度，续算速率从新零时刻生效。
较新覆盖优先，即使已卸载。重入初储能采用存档时已衰减剪力，累计松弛
包含之前损失。无此字段的旧档或续算未给速率时无场外记忆。限原行程至
worn_path 一次重建，仍有边界采样差。test_restart_off_seat 用合成零磨损
隔离续算影响，离场一秒后存档，再经一秒重入，网格分边且共同转过 90°，
剪力从 −32 N 沿 x 变为 −16 N 沿 y，累计松弛损失 2.4 µJ。

[Replace P1 solids on restart / 续算时替换一次实体网格](rebuild_p1.md)

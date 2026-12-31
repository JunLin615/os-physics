# Coupled moving contact / 随动接触平衡

After installation, from the checkout / 安装后在检出目录运行

```python
import json
from os_physics import follower_solid
with open("studies/follower_solid.json") as f:
    job = json.load(f)
steps = job.pop("steps")
state = None
for step in steps:
    result = follower_solid.solve(**job, steps=[step], restart=state)
    state = result["restart"]
    row = result["history"][0]
    print(row["contact"]["bodies"]["shoe"]["force_N"], row["residual_W"])
```

Pass the entire result of cad_shared.prepare as geometry, or give frame
and bodies keyed by name with mesh arguments for gmsh.read including
frame. Only embedded ASCII meshes are needed at solve time. Inspect the
resolved patches and node ordering before binding. For a core inside a
sleeve, see tests/test_cad_shared.py, test_follower. It generates a STEP
file with optional Gmsh, selects both shared cylindrical bands for each
skin and holds the exterior patches in the first band fixed. Use the
same local indices as gmsh.read. The node_pairs in the CAD report
describe the reference geometry only. Do not weld them.

Each body declares an ordered skin list of named groups. Triangles
concatenate in that order. All pairs use the same [search and conduction
laws](follower_contact.md). Include possible future partners. Use one
constant solid material per body, scalar conductivity and volumetric heat
capacity. Supply a stress-free reference_K and initial_K (scalar or nodal).
fixed_axes sets zero elastic displacements by group. Restrain each body
even out of contact. For each dt_s, loads by body may contain

- translation_m, absolute rigid translation from reference. All omitted
  loads including translation default to zero each step.
- forces_N and heaters_W by patch, totals distributed by reference area.
  loads_N and nodal_power_W are additional local nodal arrays.
- fixed_K by patch. The default is insulated except for heaters and contact.

Each backward Euler step uses lumped storage. Each iteration assembles
new normal penalty and heat transfer matrices on the current triangles.
One correction holds contact status, directions, areas, transfer weights
and conductances fixed. Solve for temperature then thermoelastic correction.
Recompute the exact discrete loads and heat on the new geometry. Stop
on maximum absolute free component residuals (defaults 1e−7 N and 1e−9 W).
Set controls.tolerance_N, tolerance_W, relaxation (0 to 1 excluding 0)
and max_iterations (default 40). Failure to converge raises ValueError.
Inspect iterations, unmapped_m2, candidates and changed_partner (compared
to the previous accepted body and face, including misses). Check search
radius, mesh, time and penalty sensitivity separately. An empty search
can satisfy residual tests despite missed contact.

current_m already includes translation and elastic displacement_m.
stress_Pa is cell centroid xx, yy, zz, xy, yz, zx. reaction_N is support
force, reference_moment_balance_Nm uses translated undeformed positions.
Contact moments use current positions. Positive thermostat_J and contact_J
enter the body. balance_J is stored minus heater, thermostat and contact
energy. No impact, swept collision, reversible mechanical
work heating or geometric stiffness. Use small strains and small elastic
rotations. Save the restart together with the ordered load prefix and
code revision. It binds geometry, body inputs, pairs and controls by
digest, without authenticating state, load history or environment.

The synthetic shoe translates between two blocks then opens. First and
second z forces are 11.7003 and 14.9834 N, with −0.251307 and +0.276522 W
into the shoe. Net storage is 0.1 J per second. With expansion disabled,
zero Poisson ratio, both faces held at their own block temperature and
3 µm overtravel, pressure is 3 µm divided by twice 10 mm / 1 GPa plus
1/(100 GPa/m), giving 100 kPa, 10 N and 0.3 W from hot to cold.

geometry 可直接给 cad_shared.prepare 全部结果，或按体给含坐标系的
gmsh.read 网格参数。求解只需内嵌 ASCII 网格。核对面组、节点身份和
坐标系。test_cad_shared 的 test_follower 用可选 Gmsh 生成圆柱和套筒
STEP，共享两带曲面，固定第一带外露面。各体按 skin 有序拼接组内
三角形，配对中列出可能的新伴体，节点保持独立，初始共享对不绑死。
每体一种常物性，给无应力温度、标量或逐点初温，固定面组的指定轴，
完全脱开时每体也须独立约束。

每步按体给相对原位的绝对平移、按参考面积分配的面组总力和热功率，
可叠加逐点载荷，逐组指定恒温。未给载荷或平移均取零，默认绝热。
集总热容后向欧拉，每次修正冻结当前接触分支、法向、面积、插值权重
和热导，先求热再修正热弹性。更新构形后重搜，核对自由分量最大力与
功率残差，超迭代数报错。检查未映射面积、候选数及相对上一步的换体换面。
完全漏搜也可能满足残差，须另查搜索半径、网格、步长及罚刚度。

current_m 已含平移和弹性位移。支承反力和力矩平衡按平移后参考构形，
接触力矩按当前构形。储热扣除加热、恒温及接触输入为热账余差。限小应变、
小弹性转角，不含冲击、步内碰撞、可逆功转热或几何刚度。
续算摘要绑定模型输入，另存可信状态、已算载荷、环境与代码版本。
合成例滑块依次接触两体再分离，前两步受力约 11.70、14.98 N，
净入热约 −0.251、+0.277 W，系统每秒储热 0.1 J。独立关闭热胀、
零泊松比恒温对照按三段串联柔度得 10 N，温差 5 K 传热 0.3 W。

## Friction on turning bodies / 转动体的随动摩擦

```sh
os-physics --analysis follower_solid studies/follower_slip.json --fields history/1/contact/slip_work_J,history/1/contact/bodies/shoe/friction_J,restart/cumulative_slip_J
```

In each body's step loads give an optional proper rotation matrix R (identity
by default). World position is R times (reference plus elastic displacement)
plus translation. Stress, fixed axes and elastic displacement use body axes.
Forces, reactions and moments use assembly axes. Release requires final R=I.

Add friction to a pair with tangential stiffness kt_Pa_m, Coulomb coefficient
mu and heat_to_source in [0,1]. A source quadrature point carries the old
target face and material weights. Reconstruct the old projection and elastic
extension in the current target edge frame. Transport extension by the
shortest normal rotation between facets and add the tangential chord to
the new projection. Return to the friction disk. A normal couple on the
target balances the penetration lever arm. Initial or changed bodies start
relaxed. Zero pressure or a search miss deactivates the anchor. For the same
body set reentry_rate_per_s to decay extension exponentially over the time
between pressed samples, then clip without slip. Omit to reset on reentry.
Refine steps and facets. Use a connected target path without distant jumps
between sheets on one body. No event location or geodesic integration.

New sliding distance times limiting force heats both traces in the given
split. Sample heat_W is conduction only. Body heat_W includes friction_J
divided by dt_s, residual.heat_W subtracts this generation. No relaxation
heat or complete mechanical energy balance. Restart anchors and cumulative
work advance only at convergence. Synthetic elastic slide gives 13.764 µJ,
including 4.129 µJ to the shoe. With all displacements restrained and heat
exchange disabled the same prescribed slide gives 6 N times 4 µm = 24 µJ.

各体逐步可给正交旋转矩阵 rotation，默认单位阵。先把参考位置加弹性位移
整体转动，再平移。应力、固定轴和弹性位移随体，力和力矩在装配系。
卸载导出末步须无整体转动。配对 friction 给切向刚度、摩擦系数和源侧分热比例。
按源面材料点保存目标面和插值权重，在当前目标材料边系恢复旧投影和弹性伸长，
跨面按最短法向转动输运，再加投影间切向弦长并裁到摩擦圆盘。目标面法向力偶
补偿穿透力臂。初次接触和换体松弛，失压或漏搜后重入默认重置，可按两次受压
采样间隔以 reentry_rate_per_s 指数衰减，裁剪不生热。同一伴体限连续路径，
避免跨片跳跃。需查步长与面片误差，无步内事件或测地线积分。

样点热流仅计导热，各体热流已含本步分得的滑功除以时长，热余差扣除总生热。
未计松弛热及完整机械能平衡。收敛后才提交锚点和累计功。合成弹性例滑功
13.764 微焦，滑块分得 4.129 微焦。全约束且关闭导热的独立对照为 24 微焦。

## Traverse several seats during one command / 一条指令内跨越接座

```python
from os_physics import examples, follower_solid
job = examples.load("analysis/follower_slip")
job.update(track_motion=True, steps=[job["steps"][0], job["steps"][-1]])
for b in job["bodies"].values():
    b["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
job["steps"][1].update(scans=4, event_s=.001)
r = follower_solid.solve(**job)
print(r["restart"]["cumulative_slip_J"])
print(sum(p["travel"]["dt_s"]*p["contact"]["closed_m2"] for p in r["history"][1:]))
```

Save job as JSON for `os-physics --analysis follower_solid job.json`.
Turn on track_motion from the first ordinary seating step. On selected
later steps supply scans and event_s. Interpolate translations linearly
and rotations along the shortest arc from the previous command. Specify
extra waypoints for longer turns. Omitted body poses return to identity.
All other loads and thermal restraints take their final values throughout
the command. Every trial solves the coupled problem from the last accepted
state. Bisect a scan interval on changes of target body, target facet
or gap closure at any source quadrature site. Commit fields, sliding work
and anchors only on acceptance. max_trials per command defaults to 1000.

History contains all accepted steps, including subdivisions. Sum stored_J
and slip_work_J over those rows. Each travel entry includes step duration,
end fraction, cumulative trials this command and events. Before and after
give target, facet and closure. At a body change, departing closed sites
count toward left_m2 at the old area, arriving ones toward entered_m2 at
the new area. This samples contact on the source mesh. Refine facets and
scans. A round trip within one scan can be missed. event_s limits accepted
switching step duration. It cannot certify continuous contact time or
pressure. Very short steps can lose thermal residual accuracy.

从首条普通就位指令开启 track_motion，后续按需指定扫描等分数和事件步时限。
绝对位置从上条末态直线插值，转动走最短弧，长转角请加途经点。省略位姿
回到原位，其余载荷与热边界全程按目标值。任一源积分点换体、换面或开闭
则二分，每次从已接受状态重新耦合求解，试算不提交摩擦锚点与滑功。
每条默认最多试算 1000 次。history 按接受子步展开，储热与滑功逐行累加。
travel 给子步时长、终点比例、本指令累计试算次数以及事件的前后目标体、
面号和闭合状态。换体时旧闭合面积计离场，新闭合面积计入场。限源面求积
点采样，须查网格、扫描密度与步长。步内往返可能漏判，二分宽度不能保证
连续接触精度，极小步可能损失热残差精度。

Synthetic rigid test / 合成全约束对照。20 mm 滑移 1 s，接触面积时间
积分 50 mm² s，每侧进出交接面积各 100 mm²。累计滑功 59.8108125 mJ，
低于连续滑移参照 59.928 mJ，按末端接触状态计算会漏掉边界小段。

## Change partitions under load / 受压状态换网

```python
from copy import deepcopy
from os_physics import examples, follower_remesh, follower_solid
job = examples.load("analysis/follower_slip")
steps = job.pop("steps")
for b in job["bodies"].values():
    b["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
rebuilt = deepcopy(job["geometry"])
for name in ("left","shoe"):
    rebuilt["bodies"][name]["mesh"]["placement"] = dict(
        axes=[[0,1,0],[-1,0,0],[0,0,1]], origin_m=[.01,0,0], local_frame="block")
state = follower_solid.solve(**job, track_motion=True, steps=steps[:2])["restart"]
request = dict(**job, restart=state, rebuilt=rebuilt)
mapped = follower_remesh.remesh(**request)
print(mapped["traction"]["shoe"])
continued = follower_solid.solve(**mapped["job"], steps=[steps[1]])
```

Save request as JSON for `python -m os_physics.follower_remesh request.json`.
Add new steps to the returned job. Recheck all loads and ports on the
new mesh. Only skin and restraint footprints are audited. Keep body names,
material domains, constitutive laws and frame fixed. Each body gets a
[thermal and displacement transfer](rebuild_p1.md). The next solve
re-equilibrates. Use a tracked restart with the original controls.

For friction each source must have a planar reference skin, fully pressed
against one unchanged body. Discontinuous linear projection on reference
triangle overlaps transports tangential spring extension, pressure and
shear in assembly axes. Compare projected_Pa (pressure and three shear
components) to the new geometric pressure and shear after tangent and
Coulomb clipping. New target material anchors start at the current projection.
Compare actual shear forces and moments about the frame origin on both
partitions. Clipping and a changed deformed surface may alter them.
Projection does not produce friction heat. Check mesh sensitivity before
using cumulative work. Open, mixed and decaying anchors are unsupported.

上例翻转接触双方网格对角线。逐体保持材料域、物性、坐标系和名称，
按原 controls 与带位姿断点调用。逐体迁移热量和弹性位移，下一步重平衡。
仅核查皮肤与支承的几何覆盖，须另查载荷端口。摩擦源限参考面共面、
全部受压且目标体不变。参考面交叠积分投影切向弹簧伸长、压力与剪力，
在新目标投影点重建材料锚。核查装配系下投影的压力和三个剪应力分量、
新几何压力以及切平面和摩擦圆盘裁剪后剪应力。变形面积变化与裁剪
可能改变剪力和关于原点的力矩，迁移本身不产生滑热。脱开、混合接触
及衰减锚点暂不迁移。合成对照换网后切向合力 −6 N，保持不动累计滑功
仍为 24 µJ。另以 0.1 mrad 扭转核对方形接触上的解析扭矩。

### Partial and mixed contacts / 部分接触与多伴体

Pass mixed=True to follower_remesh.remesh or follower_remesh.solve for
the alternative below. The strict default above is unchanged.

```python
from os_physics import examples, follower_remesh
job = examples.load("analysis/follower_remesh")
job["before"].append(dict(dt_s=1., loads=dict(shoe=dict(translation_m=[1e-5,0,.01]))))
r = follower_remesh.solve(**job, mixed=True)
print(r["mapping"]["traction"]["shoe"], r["mapping"]["ledger"])
print(r["after"]["history"][0]["contact"]["bodies"]["shoe"]["force_N"])
```

Split each planar reference triangle into three median regions. On each
new region average the elastic vector in assembly axes over the entire
area, assigning zero to missing or incompatible history. Use only the
new target's springs. Without a target retain the largest overlapping
partner by area (first name on ties). Keep one spring per site. Dormant
donors decay through the transfer clock, then resume decay from that clock
at reentry. Without a rate they reset. For a dormant spring use the largest
donor's material point to locate the new target tangent frame. Active sites
use the new projection and friction limit. Inspect carried, discarded and
fresh pressed areas in reference coordinates. Compare unmapped and pressed
areas and shear resultants on actual deformed surfaces separately. Spatial
averaging can reduce energy and change moments even for a single partner.
No conservation of spring energy or traction is assumed. Remapping adds
zero sliding work and heat. Subsequent contact rows give incremental
slip_work_J and each body's friction_J.

沿用原例，另传 mixed=True。合成滑块整面离场，翻网格后重入，剪力为
−6/e N。参考平面各三角按中线分三区，以交叠面积加权装配轴弹性伸长，
不匹配部分按零计，不跨伴体搬移。无目标时按最大交叠面积选单一伴体，
平手按名称取首个。离场锚按速率衰减到换网时刻，重入再续衰减，未指定
速率则重置。休眠锚用最大贡献区旧目标材料点定位切向基，受压锚用当前
投影与摩擦限。参考面携带、丢弃与新受压面积单列，另核变形后漏搜面积、
各伴体受压面积、剪力和力矩。平均可能损失弹性能和改变力矩。换网不增
滑功和摩擦热，后续逐步核对滑功与各体分热。仍需固定材料域。

### Archive accepted travel steps / 随动子步存档

```python
import json
from os_physics import examples, segment_store
job = examples.load("analysis/follower_slip")
for b in job["bodies"].values():
    b["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
first, *_, last = job["steps"]
job["steps"] = [first,dict(last,scans=3,event_s=.02),last]
with open("travel.json","x") as out:
    json.dump(job,out)
segment_store.create("travel.db",job,analysis="follower_stream",source="synthetic",revision="demo")
print(segment_store.advance("travel.db",revision="demo",budget=2))
```

```sh
python -m os_physics.segment_store sample travel.db 1 --field command
python -m os_physics.segment_store resume travel.db --revision demo
python -m os_physics.segment_store replay travel.db --revision demo
```

Use a new file per run. Alternatively start from travel.json with
--analysis follower_stream. This implies track_motion=True and excludes
release. Budget, summaries and indices count accepted steps. Read
history/0 in each result. command.cursor retains the original time and
poses, scan number, pending endpoints and trial count until command end.
A failed trial leaves prior steps readable. A trial limit remains binding
on resume. Only the current solve, stack and a few records need memory.
Check processed_commands against commands even after exact prefix replay.

本例三条指令，44 个接受步，第二条试算 81 次。用新库，自动跟踪位姿，
不联用卸载。预算和索引按接受步计。每步保留原始插值时刻与位姿、
扫描号、待算终点栈与已用试算次数，到指令末游标置空。试算超限续算
仍生效，已存前缀可读。仅当前求解、栈与少量记录常驻内存。严格回放
只核已存前缀，须另查已完成指令数。采样偏差仍见 #2664。

### Cut or replace a loaded body / 受载体切补与替换

```python
from copy import deepcopy
import json
from os_physics import examples, follower_remesh, follower_solid
job = examples.load("analysis/follower_slip")
steps = job.pop("steps")
names = job["bodies"]
for body in names.values():
    body["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
for pair in job["pairs"]:
    pair["friction"]["wear_m3_J"] = 1e-9
rebuilt = deepcopy(job["geometry"])
rebuilt["bodies"]["shoe"]["mesh"]["placement"] = dict(
    axes=[[1,0,0],[0,1,0],[0,0,1]], origin_m=[.005,0,0], local_frame="block")
edit = dict(bodies=names, pairs=job["pairs"], reference_K=300.,
            old_material=dict.fromkeys(names,"A"), new_material=dict.fromkeys(names,"A"),
            added_K=dict.fromkeys(names,302.), added_displacement_m=dict.fromkeys(names,[0.]*3))
state = follower_solid.solve(**job, steps=steps[:2], track_motion=True)["restart"]
request = dict(**job, restart=state, rebuilt=rebuilt, mixed=True, edit=edit)
with open("edit.json","x") as out:
    json.dump(request,out)
r = follower_remesh.remesh(**request)
print(r["transfer"]["shoe"]["added_J"], r["traction"]["shoe"]["wear"])
print(follower_solid.solve(**r["job"],steps=[steps[1]])["restart"]["cumulative_slip_J"])
```

Run `python -m os_physics.follower_remesh edit.json` for all fields. Alternatively
use `follower_remesh.from_archive("travel.db",1,rebuilt=rebuilt,edit=edit)` with
the accepted-step journal above. This verifies the header and selected row
only. It branches at the recorded time and pose. Supply a new schedule. The old
command cursor is provenance only. Recheck loads, restraints and orientation.

Keep the same reference frame. Provide complete replacement body and pair
tables, a common heat datum and fill fields per rebuilt body. Supply
added_poses keyed by newly named bodies only, with translation_m and rotation
as in loads. Existing names keep their poses. One constant material per body.
Changing properties requires a new ID. Changing ID or body name replaces all
material. cad_shared.reshape uses same-body tetrahedral intersections, lumped
heat and optional consistent P1 projection of displacement with constant fill.
The latter may overshoot across jumps. Inspect restraint_max_change_m after
enforcing zero axes. The next step restores equilibrium.

Reference median regions intersect on co-oriented facet pairs within
1e−10 m plane distance and 1e−10 normal dot defect. New or incompatible area
contributes zero extension in the full receiving region. Inspect sites for
its reference, overlapping and spring-carrying areas. Changing a friction
law, losing either material or cutting away a target anchor resets that share.
In traction, retained and lost split **old** shear forces and moments by
donor fractions, including dormant transfers of formerly active springs.
combined includes normal force for matching partner projections. Compare
after separately. Spring energies use current area including dormant sites.
Subtract discarded_J and relaxation_J from spring_before_J and add signed
projection_change_J (averaging, clipping and area changes) for spring_after_J.
None of these terms heats the bodies.

Set friction.wear_m3_J on any pair to store per-source
`[[body,face,quadrature],[slip_J,wear_m3]]` in restart.wear. Wear volume
is work times that pair's coefficient (zero when omitted), independent of
the heat split. It does not move the mesh. Transfers use donor area fractions
even after partner changes. unlocated_slip_J includes earlier removals and
untracked work in older archives. No missing history is inferred.

按上例执行模块或从 travel.db 的第 1 号接受步分支。只核表头和所选记录，
沿用绝对时间和位姿。原指令游标仅供追溯，重新给定后续步骤，复核载荷、
支承和面向。完整重给体表、配对、热量参考温度和逐体补料温度与位移。
新增名称须另给 added_poses，沿用 loads 位姿格式。同名体保持原位姿。
每体一种常物性材料，换物性须换编号，改名或换材视为整体替换。
同体四面体交集采用集总热投影和一致质量矩阵 P1 位移投影，跳变处可能
超调，核查约束清零修正量，下一步重平衡。

同向共面参考面片按中线区相交，面距和法向点积偏差容差分别为 1e−10 m
和 1e−10。新生和不兼容部分按零伸长计入整个接收区，逐点列面积、交叠
和携带面积。摩擦律变更、任一材料更换或锚点被切除时重置对应份额。
保留和丢失按旧样点占比拆分剪力和绕原点力矩，含转入休眠的旧受压弹簧，
combined 另计匹配伴体法向力。变形面积上的旧弹簧能减丢弃、松弛，再加
平均、裁剪及面积变化带来的有符号改变量，得到新能量。换网不发热。
任一配对给磨损系数即按源面样点记录累计滑功和磨损体积，磨损为滑功乘
该对系数，缺省零，不改变间隙。换伴体仍按材料面积迁移，往期已切除或
未记录位置的功单列。

Synthetic check / 合成核对。半幅切补各 0.5 mL，补入 1 J。24 µJ 滑功与
24 nL 磨损各半去留。旧剪力对应保留材料 −3 N，重新搜索为 −2.75 N，
绕 z 力矩 0.015 对 0.0129167 N·m。The half-width cut adds 1 J and retains
12 µJ of sliding history and 12 pL of wear. New shear differs from the uniform
half-area reference because contact is still sampled once per region (#2682).

### Move a material interface / 移动材料内界面

Use `partition_edit.solve` or `python -m os_physics.partition_edit edit.json` for
a conforming P1 solid in fixed material coordinates. Meshes carry `frame`, `nodes_m`,
`tetrahedra`, exterior `faces` (possibly empty) and parallel `cell_bodies`,
`cell_regions` (material IDs). A shared node stores one independent trace per
(body, material). Supply sorted global node IDs for each trace. Only the
intersection of identical pairs survives. This treats an advancing interface
as replacement with prescribed fill, without advection or latent heat.

`partition_edit.solve` 或 `python -m os_physics.partition_edit edit.json` 在固定材料坐标
切补共形 P1 网格。逐单元给出所属体和材料，外表标签可空。同一节点每个体和材料组合
各有一套独立场，按全局节点号升序。界面推进按换材处理，显式填充，不含对流或潜热。

```python
from os_physics import partition_edit
import json

def bar(h):
    return dict(frame="bench", faces={}, nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,h],[0,0,1]],
                tetrahedra=[[0,1,2,3],[3,1,2,4]], cell_bodies=["bar"]*2, cell_regions=["A","B"])

job = dict(reference=bar(.5), rebuilt=bar(.75), reference_K=300, capacity_J_m3K=dict(A=24,B=48),
    fields=dict(bar=dict(
        A=dict(nodes=[0,1,2,3], temperature_K=[302]*4, displacement_m=[[.1,0,0]]*4),
        B=dict(nodes=[1,2,3,4], temperature_K=[306]*4, displacement_m=[[0,.2,0]]*4))),
    fill=dict(bar=dict(A=dict(temperature_K=303, displacement_m=[.1,0,0]),
                       B=dict(temperature_K=301, displacement_m=[0,0,0]))),
    points=dict(gauge=dict(body="bar", material="B", point_m=[0,0,.625])))
with open("edit.json","w") as f:
    json.dump(job, f)
result = partition_edit.solve(**job)
print(result["totals"], result["lineage"])
```

In this synthetic simplex 1/24 m³ changes from B to A. 28 J − 12 J + 3 J =
19 J. Pass `fields` into the next edit. The mechanical initial guess uses
consistent projection, with no enforcement of bonding or re-equilibration.
Lumped temperature transfer preserves energy but can change retained readings
(#2689). Probe barycentric tolerance is 1e−10. A removed point has no after
value. A later addition at the same location begins a new history.

合成单纯形内 1/24 m³ 从 B 换为 A。热量 28 − 12 + 3 = 19 J。可把 `fields` 交给下一次改形。
位移一致投影仅作初猜，未施加粘结或重求平衡。温度集总投影守热量，保留点可能跳变
(#2689)。测点重心坐标容差 1e−10。切除点无后值，同处新增材料另起历程。

### Wear between load blocks / 载荷段间磨损退移

Use `follower_wear.solve` or `python -m os_physics.follower_wear wear.json`.
Each nonempty batch holds the reference mesh fixed through all accepted follower
steps. Supply a separately sourced coupon for each directed material pair. Its
removed source volume divided by sliding work gives m³/J. The code does not
verify provenance or extrapolation to a new operating regime. If the pair also
sets `wear_m3_J`, it must agree. All friction work still becomes heat. Removed
sensible heat is accounted separately. No fracture energy or debris reheating
is included.

用 `follower_wear.solve` 或 `python -m os_physics.follower_wear wear.json`。
每个非空载荷段内保持参考网格。每个有向材料对单列试片来源、磨损体积和滑功，
用其比值 m³/J。使用者核实来源和工况外推范围，若另设 `wear_m3_J` 须一致。
摩擦功全转为热，切除显热另计，不含断裂能或磨屑返热。

```python
from os_physics import examples, follower_wear
import json
job = examples.load("analysis/follower_slip")
steps = job.pop("steps")
for body in job["bodies"].values():
    body["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
job.update(reference_K=300, materials=dict(shoe="pad", left="rail", right="insert"),
           coupons=dict(pad=dict(
               rail=dict(source="synthetic coupon A", slip_J=2., removed_m3=2e-6),
               insert=dict(source="synthetic coupon B", slip_J=2., removed_m3=1e-6))),
           batches=[steps[:2], [steps[1]]])
with open("wear.json","w") as f:
    json.dump(job,f)
r = follower_wear.solve(**job)
print(r["history"][0]["cuts"], r["history"][1]["run"]["history"][0]["contact"]["bodies"]["shoe"]["force_N"])
```

These synthetic coupons magnify wear to check the geometry. 24 µJ removes
24 nL from 1 cm², so the face recedes 240 nm and 30 N drops to 27.6 N.
`sites` keeps separate partner contributions even at the same source sample.
Prior work without a site is reported separately and never debited again.
Each sample scatters volume by P1 shape, then divides by lumped area projected
along one outward direction per source (first face normal by default). Use a
single-valued surface with parallel side walls. Inverted cells, stale patch
checks or excessive cut/fill errors fail the edit. The entire renewed skin
loses its old shear springs, including unworn subareas. Each search still picks
one nearest partner per quadrature point at a time. `mapping` re-searches
immediately. The next batch re-equilibrates. To continue, pass geometry,
bodies, pairs, controls and restart from `job`, the same materials, coupons
and datum, returned `directions` and `pending_m3` and new batches. Do not change
node identities between calls. Inspect `unresolved` for motion too small to
change coordinates (#2694). Check sensitivity to batch length and mesh (#2696).

合成试片放大磨损以核对几何。24 µJ 在 1 cm² 上切除 24 nL，退移 240 nm，
30 N 降至 27.6 N。`sites` 逐样点分伴体保留贡献，未定位旧功单列且不重复扣除。
样点体积按 P1 形函数分配到节点，除以沿指定外向单位向量（默认首面法向）
投影的集总面积。需单值表面及平行退移方向的侧壁。单元翻转、原面校验失效或
切补体积超差会报错。更新整个表皮时释放全部旧切簧，包括未磨损子区。
每个积分点同一时刻仍选一个最近伴体。`mapping` 立即重搜，下一段再平衡。
续算传回 `job` 的 geometry、bodies、pairs、controls、restart，原材料、试片、
基准温度，以及返回的 `directions` 和 `pending_m3`，另给新载荷段，保持节点身份。
`unresolved` 列出不足以改变坐标的退移 (#2694)。应检查段长、网格敏感性 (#2696)。

### Share the same nominal area / 同一名义面积的多伴体

For unresolved interleaved seats, give **all** directed pairs of a source
positive `area_fraction` values summing to one. Each triangle quadrature then
runs all partner searches at the same point. The allocated area weights
normal force, shear, stiffness, heat and wear exactly once. A missing
partner leaves its share unmapped. No automatic redistribution is made.
Without fractions the original nearest-partner model applies. The fractions
represent prescribed subgrid coverage and do not reconstruct true overlap.

对未解析的交错支承，给同一源的所有有向对设置正 `area_fraction`，和为一。
每个积分点同时向各伴体搜索。法向力、剪力、刚度、热和磨损均按所占面积计一次。
未命中份额保留为空，默认仍取最近伴体。份额为外给的亚网格覆盖，不重构实际交叠。

```python
# Continue from wear.json above / 接上例
with open("wear.json") as f:
    shared = json.load(f)
for pair, weight in zip(shared["pairs"], (.25,.75)):
    pair["area_fraction"] = weight
for step in shared["batches"][0]:
    step["loads"]["right"] = dict(translation_m=[-.02,0,0])
shared["batches"] = shared["batches"][:1]
with open("shared.json","w") as f:
    json.dump(shared,f)
block = follower_wear.solve(**shared)["history"][0]
print(block["ledger"], block["mapping"]["ledger"], block["cuts"])
```

The two coincident synthetic receiver skins represent distinct fractions.
They receive 4.2 and 12.6 µJ. The shoe receives 7.2 µJ. Total work stays
24 µJ and requested wear is 15 nL (#2696). The history key `quadrature`
is three times the sorted partner index plus `local_quadrature`. Each
share has an independent spring. Use mixed remeshing with unchanged partner
IDs and fractions. `unlocated_after_J` includes missing earlier work locations
and newly removed site histories. It is part of cumulative work and adds
no new heat.

合成重合受面表示不同份额。伴体分别接收 4.2 和 12.6 µJ，滑块接收 7.2 µJ。
总滑功仍为 24 µJ，目标切量 15 nL (#2696)。历史键 `quadrature` 为伴体名称
排序后零基序号的三倍加 `local_quadrature`。每份独立切簧。用 mixed 换网并
保持伴体和份额。`unlocated_after_J` 包括早先失去定位的功和本次切除区域旧功，
已含于累计功，不再生热。

## Sliding against a bonded laminate / 粘结分区的外表滑移

From a checkout with the installed package, put tests on PYTHONPATH.
The synthetic example uses three tetrahedra, two materials in one bar
and a separate cold seat. It runs through the regular partition_history
analysis and its CLI.

```python
from test_partition_contact import case
from os_physics import project
job = case()
step = job["edits"][1]["advance"]
r = project.run(job, "partition_history")
i = r["history"][1]["interval"]
print(i["materials"], i["contact_steps"][-1]["contact"]["slip_work_J"])
```

On the mesh entering advance, supply follower.skins mapping body to
one exterior face label, follower.pairs as in follower_solid, and
optionally translations_m (one absolute body translation map per equal
substep, metres, omitted bodies stay at zero). Fixed xyz DOFs constrain
elastic motion relative to that placement. Orientations are inferred
from owning cells. Before accepting the load case, save
`partition_contact.registration(mesh, fixed=..., skins=..., loads_N=...,
cell_power_W=...)` in follower.expected. This checks exact coordinates,
incident labels, constraint axes, powered cells and skin connectivity.
Reinspect and regenerate after a changed registration. It cannot
establish design intent, external CAD identity or load magnitude.

Backward Euler on independent thermal traces includes internal interface
conduction, contact heat and slip dissipation. A single displacement per
mesh node enters the current skin search on every equilibrium correction.
Set max_iterations, relaxation, tolerance_N and tolerance_W inside follower.
Read trace_nodes to map temperature_K and per-body contact arrays to global
nodes (repeated at interfaces). contact_J is net inward energy including
friction. Here 100 Pa over 0.5 m² gives 50 N. At μ=0.2 and 0.2 mm elastic
travel, 5 mm translation dissipates 0.048 J. Both bodies are restrained
for this check. The second test releases one normal DOF.

Small elastic strain, quasistatic mechanics, absolute translations,
endpoint search and one-sided quadrature only. Springs persist between
substeps of this interval and start empty on each new advance. No
automatic event localization or across-edit traction history. Check
step and mesh sensitivity, particularly #2682 and #2664.

安装后把 tests 加到 PYTHONPATH 即可运行。合成三单元例中，杆内两种材料
共用位移、分开温度，外侧与冷座接触。follower.skins 指定各体一个外表面
标签，pairs 沿用 follower_solid。各等长子步给绝对平移（米），约束针对
平移后的弹性位移。核准载荷时保存 registration 到 expected，复核受载、
受约束及接触位置、相邻材料、加热单元和固定方向。变化后重新核查，
不能据此证明设计意图或载荷幅值。每次平衡修正都重搜外表，热传导和
摩擦生热同步更新。trace_nodes 给出热自由度对应节点，界面可重复。
全约束算例法向力 50 N，滑移发热 0.048 J。第二项检查释放一个法向自由度。
限小应变准静态及单侧步末积分，切簧仅在本次 advance 内延续，未跨改形，
无自动开闭定位。另查步长、网格及 #2682、#2664。

### Inertial continuation / 惯性续算

Opt into dynamic partition contact by including memory in **all** material
fields and fills. For a four-node, one-cell region use

```python
field["memory"] = dict(velocity_m_s=[[.01,0,0]]*4,
    eigenstrain=[[1e-4,0,0,0,0,0]],internal=dict(age_s=[6]))
fill["memory"] = dict(velocity_m_s=[0,0,0],
    eigenstrain=[0]*6,internal=dict(age_s=3))
```

Velocity follows the local node list. Eigenstrain (xx yy zz xy yz zx,
engineering shear) and named passive scalar variables follow the region's
cells in mesh order. Fill values are spatial constants. The edit projects
velocity with consistent P1 mass and averages cell data over same-material
intersections and new fill. Internal variables have no evolution law here.
Using a zero eigenstrain fill on one third of the new volume reduces uniform
100 microstrain to 66.667 microstrain. On each follower advance give
rho_kg_m3 per material and keep placement fixed throughout the motion.
The solver joins projected displacement and velocity in the mass metric
with fixed DOFs suppressed. Backward Euler updates elastic motion with
consistent inertia and thermal and eigenstrain loads. Read kinetic_J and
momentum_Ns separately from the thermal balance. Projection and integration
can dissipate mechanical energy. No transfer of exterior friction anchors.
See test_partition_memory for analytic and segment restart checks.

全部材料场与补料加 memory 后启用动力接触。速度按材料节点顺序，预应变
（工程剪切）与具名被动变量按该区单元顺序，补料给常量。同材交集上速度
用一致质量投影，单元变量体积平均，未加演化律。补入三分之一零预应变
材料后，原 100 微应变降至 66.667。各材料给密度，保持基座位置不变。
约束投影后按一致质量、后向欧拉和预应变荷载推进，投影及积分可能耗能。
动能与动量另列，外皮切簧仍不跨改形。

### Competing partners and two-sided chips / 伙伴竞争与双边切屑

Set `competition="minimum_gap"` on **all** pairs of a source, omitting
area_fraction, to select the smallest signed gap at each material sample.
A nearer open sheet no longer masks an engaged seat. Use opposing skins
representing a local envelope and restrict search_m to exclude unrelated
layers. The default still minimizes absolute distance. Ties use target
name then face index. These point samples do not integrate a partner
boundary crossing the interior of a face exactly.

```python
from os_physics import examples, project
job = examples.load("analysis/follower_wear")
job["coupons"]["pad"]["rail"]["target_removed_m3"] = 1e-6
job.update(retain_uncut=True, directions=dict(shoe="local", left="local"))
batch = project.run(job, "follower_wear")["history"][0]
print(batch["ledger"], batch["target_sites"]["left"])
```

The optional target volume belongs to the same sourced coupon and slip
work as removed_m3. Scatter it with each accepted target shape, including
partner changes. Slip heat is booked once. With this synthetic 2 J coupon
the 24 µJ step requests 24 nL on the shoe and 12 nL on the seat. Read
chip_J as signed sensible heat removed relative to reference_K, already
included in the cut balance. The example loses about 0.736 nJ. These
ledger fields are enabled for target wear or retain_uncut.

Local direction uses the current material mesh's area-weighted vertex
normal. The projected nodal area gives first-order sweep. Check actual
volume and side wall motion through the intersection report. Bent facets
can move a free rim laterally, rejecting the batch at volume_rtol. No
topology change. retain_uncut uses mixed overlap transfer on surviving
patches. Entirely sub-tolerance cuts (≤1e−10 m) renew the skin, mixed
positive depths straddling this threshold are rejected. Check the overlap
tolerance on shallow facets. In test_follower_chips the seat losing
material releases its spring and the other retains −3 N and 9 µJ.
See #2694, #2696, #2682 and #2664 for existing limits.

同一源的所有伙伴可指定 minimum_gap，取消面积份额，按每个材料样点的
最小有符号间隙选伴。只适合局部包络，须限制搜索距离；默认仍按绝对
间隙，面内伙伴边界积分仍有误差。试片可同时给出对面切量，按各次实际
投影重心坐标分配，滑移功只计一次。合成例 24 微焦分别切去 24 和 12 nL，
切屑相对基准温度带走约 0.736 nJ，已含在切除热账。local 按面积加权
顶点法向和一阶扫掠量退移，曲面边缘可能横移，须通过实际交体积检查。
retain_uncut 按公共面积延续未切区状态，全低于或等于 1e−10 m 时整皮
更新，正切深跨越该容差时拒绝。未更改原数值边界判据。

### Recut bonded partitions / 分材改形延续

In partition_history set advance.follower.carry to true on **both**
sides of each edit. A missing interval or a disabled carry breaks the chain.
The edit's skin_history records the last pre-cut surfaces and poses.
The next interval projects at that placement before applying its first
translation. Read contact_steps[0].skin_transfer by source and materials
for median reference area, spring loss, relaxation and signed projection
change. These diagnostics are separate from slip heat and removed sensible
heat. Keep source names, body placements, fraction lanes and the identity
of each (body, material) pair stable. A replacement needs a new label.
Target survival uses material points, source survival uses coplanar overlap
with the existing 1e−10 m tolerance. Static incoming welds use the mean
of displacement traces with prescribed components zeroed. Dynamic welds
use the consistent mass metric. This is a geometric transfer before the
next equilibrium or dynamic update, with no relaxation solve at the edit.

translations_m gives absolute endpoint translations per body, with zero
for omitted bodies. Omitting the whole series holds the start placement.
At the first interval supply start_m and start_velocity_m_s by body or
default to the first pose and zero speed. Continued intervals inherit both.
Subsequent speed uses backward differences. displacement_m and velocity_m_s
are relative to the translating base, while current_m, absolute_velocity_m_s,
kinetic_J and momentum_Ns include its motion. No finite rotational drive.
In tests/test_partition_skin.py a synthetic half-area cut retains 0.5 mJ
and dissipates another 0.5 mJ over 0.1 mm. Replacing the seat resets the
spring. See #2689 #2670 for separate transfer accuracy limitations.

在相邻两个区间的 advance.follower 同设 carry=true。缺段或停用会断开。
skin_history 保存改形前末态，下一段先按该位置传递，再施加首个平移。
在 contact_steps[0].skin_transfer 查看源侧各材公共面积、切簧损失、
松弛和投影能量变化，与滑热、切屑显热分账。保持源名、体、份额及材料
身份，换材须改名。源侧共面中分区交叠，目标核对材料点，沿用 1e−10 m
容差。静态在共节点取传入位移平均并清零固定分量，动力用一致质量投影，
改形时不另求松弛。首段 start_m、start_velocity_m_s 按体给定，默认首个
位置及零速，续段自动继承。translations_m 为各步终点绝对平移，缺体
取零，整表省略为保持起点，差分计算速度。位移速度相对基座，当前位置、
绝对速度、动能动量含基座运动，不含大转动。合成半面积切除保留 0.5 mJ，
再滑 0.1 mm 耗散 0.5 mJ，换座则切簧重置。

### Partition relaxation / 分材松弛

With material memory and density enabled, set
`advance.follower.relaxation_laws={"A":{"fraction":0.75,"tau_s":0.5}}`.
For material A supply six memory.internal entries viscous_xx, viscous_yy,
viscous_zz, viscous_xy, viscous_yz, viscous_zx in engineering strain,
one per local cell, plus scalar values for fill. Repeat laws each dynamic
interval. Omitting a law gives instantaneous elasticity and freezes its memory.
The instantaneous isotropic stiffness D splits into fraction b in a Maxwell
branch and 1−b in parallel. For total strain less thermal and eigenstrain e,
backward Euler gives z' = z + (1−r)(e−z), r = τ/(τ+Δt), stress
D[(1−b)e + br(e−z)]. This condensed tangent enters equilibrium, including
thermal loads. Only accepted substeps commit z. The heat solve iterates
with full dashpot dissipation using endpoint stress, lagging its derivative.

Read contact_steps[].constitutive in global cell order. Per cell before_J
plus strain_work_J equals elastic_J plus dissipated_J plus backward_euler_J.
The last term is algorithmic loss, excluded from heat. Work uses changes
in e. This is a local constitutive balance, excluding inertial discretization,
work of supports, remap jumps and reversible thermoelastic heating.
See tests/test_partition_relax.py for a constrained hold and one free DOF.

启用密度与记忆后按上例逐区间声明材料的单支 Maxwell 松弛，省略则用
瞬时弹性并冻结该记忆。六个工程黏应变按各材料单元序给数组，填充值
为标量。瞬时各向同性刚度按比例分成松弛支与并联支。凝聚切线含热载，
子步收敛后才写回。末态黏性耗散全量入热，迭代时滞后其导数。按全局
单元顺序查 constitutive，初储能加扣除热应变和预应变后的应变功等于
末储能、黏耗和后向欧拉离散损失之和。离散损失不入热。此局部账不含
惯性离散、基座功、重映射跳变与可逆热弹耦合。

### Constrain wear to side walls / 双侧沿壁退移

In follower_wear set directions to {"shoe":"walls","left":"walls"}
for wall-constrained wear on both sides of the installed example with
target_removed_m3 enabled. For each skin vertex the solver projects its
area vector onto the shared tangent space of all adjacent exterior faces
outside the cut, retaining each side triangle in its original plane.
The direction stays fixed during one batch. The solver iterates depths
using the time-averaged projected nodal area along straight paths, via
Simpson integration of quadratic area vectors. Read outward and
sweep_iterations on each cut. Actual volume checks still use intersections.
A junction of three independent wall normals is rejected, as are folded
or unresolved sweeps. This option preserves connectivity. It cannot
retriangulate a warped rim or certify against self-intersection. In
test_follower_chips the bent tapered example removes 7 µL by independent
tetrahedron determinants, and two bent contacting skins pass volume_rtol.

启用对面切量后在 follower_wear 的 directions 中给源与目标分别设
walls。沿非切削外表三角面公共切向空间投影面积向量，按固定方向直线
退移，同时重建原平面内的侧壁三角形。用辛普森积分沿途二次面积向量，
迭代深度，nodal_area_m2 为平均投影面积。交体积检查仍保留。三个独立
侧面法向锁死顶点、折叠或迭代未收敛时拒绝。不改拓扑，不支持翘曲侧壁
重新剖分，不保证无自交。合成弯面斜壁用四面体行列式独立核得切量
7 微升，双侧弯面接触通过原体积阈值。

### Partition edit and motion energies / 分材改形与运动能账

For a memory-bearing partition_edit.solve pass energy, or put it on each
desired edit in partition_history. Use the dynamic material dictionary
including positive rho_kg_m3, E_Pa and nu (or elasticity), optional scalar
alpha_per_K, the corresponding relaxation_laws for Maxwell branches and
base_velocity_m_s by body for the instant of the edit (zero by default).
These are explicit audit inputs. Keep them consistent with the solved
state and supply properties for both the removed and added materials.
For example, with a single isotropic material and no Maxwell branch

    energy = dict(material=dict(A=dict(E_Pa=1e7,nu=.25,rho_kg_m3=1200)),
                  base_velocity_m_s=dict(bar=[.004,0,0]))

Read materials/body/material/energy. chip_enthalpy_J is the existing
removed_J relative to reference_K. Kinetic energy uses the affine velocity
and consistent mass over intersections. Equilibrium and Maxwell storage
use the cell mean temperature and constant strain on each side of the
edit. Uniform fill has zero displacement gradient. projection_loss_J
equals retained plus added minus projected. A negative result denotes a
gain, possible for elastic energy. These terms are diagnostics before
the next weld and constraint projection. Neither projection nor chips
automatically heat the body. Other internal variables have no assigned
energy. Auditing repeats intersection integration.

Each dynamic contact step reports structure/work in joules. End forces
(applied, constraint and contact) act over absolute displacement. Subtract
stress work on total strain increments, kinetic energy change and the
backward Euler velocity increment energy to obtain imbalance_J. Reaction
work includes prescribed base motion. Contact work differs from friction
heat. The internal term includes thermal strain work, and the separate
constitutive ledger uses mechanical strain. See tests/test_partition_energy.py.

含记忆的 partition_edit.solve 可传 energy，partition_history 在所需改形步
逐项给出。提供切除和补入各材料的动力学 material 表、相应 Maxwell
支路的 relaxation_laws、改形瞬间各体 base_velocity_m_s（默认零），与求解
状态保持一致。逐体逐材查看 energy。chip_enthalpy_J 即相对 reference_K
的 removed_J。仿射速度在交叠体上一致质量积分，平衡和 Maxwell 弹簧
按单元平均温度及常应变储能，均匀补料位移梯度为零。投影损失等于保留
加补入减投影后能量，弹储可增。计算重复交叠积分，在下一次粘结与约束
投影之前，不将投影损失或切屑自动转为本体热源。其他内变量没有赋能。
动态步 structure/work 以末步外载、约束与接触力乘绝对位移，减总应变应力功、
动能增量和后向欧拉速度增量能得到余差。约束功含基座运动，接触功需与摩擦热
分开，内功含热应变功，本构账另用机械应变。

### Rotating bases / 转动基座

In advance.follower give rotations as one mapping of body names to proper
3×3 local-to-world matrices per substep. Each map is absolute. Omitted
bodies use identity. Supply start_rotations={} to start at identity
(default first pose). Without a rotation schedule the start pose is held.
The origin is the rotation center. For a pivot p include p−Rp in the
translations_m command. Bodies sharing nodes must agree on both commands.

Position is R(x+u)+t. Strain, stress, applied loads, fixed axes,
displacement_m, velocity_m_s and reaction_N use the material frame.
current_m, world_reaction_N and absolute_velocity_m_s are world values.
base_displacement_m is Rx+t−x, also used when replaying partition archives.
Small material strains remain required. Contact uses current geometry.

The dynamic update differences absolute position and then absolute
velocity, so acceleration includes changes of orientation and deformation.
Supply previous_rotations and rotation_dt_s for a moving start, otherwise
initial angular motion is zero. carry saves the two orientations and dt
for the next interval. An energy audit on an edit can use the same
rotations (single final map), previous_rotations and rotation_dt_s
reported by structure. The incoming absolute velocity for point x is
the base translation speed plus Rprev times the local velocity plus
(R−Rprev)(x+u)/dt. The end-force work on this rotational chord is
reported separately as work.rotation_J for internal nodal forces.
It is a discrete frame term and is not converted to heat. Refine the
time step to assess angular resolution. See tests/test_partition_spin.py.

在 advance.follower 中给 rotations，每个子步一张体名到三阶正交正向矩阵的表，
从随体系转至全局。每步绝对指定，缺省体取单位阵。start_rotations={} 从单位阵
起步，默认从首姿起步，不给转动表则保持起姿。绕点 p 时平移指令加 p−Rp。
共节点体指令应相同。位置 R(x+u)+t。材料小应变、应力、载荷、约束轴、
位移、相对速度及反力用随体系，current_m、world_reaction_N 及绝对速度用
全局系。档案重放使用基座位移 Rx+t−x。接触用当前构形。
绝对位置和速度连续差分。给 previous_rotations 及 rotation_dt_s 指定初始转动，
缺省初始转速为零。carry 保存两帧姿态及时距。改形 energy 可给 structure 中
相同三项，rotations 只取末帧表。初始绝对速度等于基座平移速度加前帧旋转的
局部速度再加 (R−Rprev)(x+u)/dt。内节点力对转动弦位移的离散功单列于
work.rotation_J，不转为热源。需加密步长核对角分辨率。

### Cut through a creased wall / 切过折面侧壁

In follower_wear use directions={"shoe":"clip"} for a body whose rim is
locked by three independent side normals. This option changes connectivity.
It supports a single named wearing patch with nonnegative wear at each patch
node, no fully consumed cell, inward edges to the next layer, and one
geometric entity per physical group. Use named loads and supports. Rebind
indexed data after a cut. The input geometry is preserved by solve.

Assign each patch vertex a negative level equal in magnitude to its nominal
nodal depth times a common multiplier. At each adjacent interior vertex
use the mean inward edge projection along the incident patch vertex normals.
Clip each affected tetrahedron at the affine zero level. Fit the multiplier
to total chip volume by integrating the discarded tetrahedra. Thus depth_m
reports nominal depth, not a pointwise erosion guarantee. The smallest
global vertex fixes face diagonals on both sides. Surviving tags and physical
groups persist. Read parent_cells and cut_edges in old zero-based indices.
Subsequent temperature transfer and volume tolerances still apply.
Slivers, repeated growth of cell count and incomplete wear coverage can
limit continued cutting. Check mesh and batch sensitivity separately.
See tests/test_follower_clip.py for a 7 µL crease cut and renewed contact.

三条独立侧壁法向锁死时可给 follower_wear 的 directions={"shoe":"clip"}。
单个命名磨损面组允许部分节点零磨耗，不能整单元耗尽，入体边指向内部，
每个物理组只含一个几何实体。用命名载荷和约束，切后按编号的数据需重绑。
源点标量取负名义深度乘统一系数，相邻内点取各入体边沿对应点内法向投影
的平均值。在一次标量场零面分割四面体，按弃置体积求系数。depth_m 仅为
名义值，保证总体积，不保证逐点深度。最小全局顶点决定共享面对角线。
保留未切实体标签和物理组，parent_cells 及 cut_edges 用原零基编号。
原热场迁移及体积阈值仍有效。薄片、单元增长或局部无磨耗可能限制续切，
需另核网格和批长敏感性。见 tests/test_follower_clip.py 的 7 µL 折壁切除与重搜。

### Wear through a rotating material history / 转动分材历程内退移

Use the synthetic job from tests/test_partition_wear.py after installation.
From outside the repository, set PYTHONPATH to its tests directory.

~~~sh
python -c 'from test_partition_wear import history; import json; print(json.dumps(history()))' > wear.json
os-physics --analysis partition_history wear.json --fields history/1/retreat/cuts/bar/removed_m3
python -m unittest test_partition_wear test_follower_clip
~~~

For a carried follower interval replace the edit's rebuilt mesh with
`"retreat":["bar"]` listing the source bodies to cut. Optional
`"energy":"follow"` uses the actual terminating base velocity, rotation
pair, duration and material laws for the edit audit with dynamic memory.
For named supports, set advance.follower.supports to disjoint lists of
fixed DOFs keyed by support, covering all fixed DOFs. Read structure.work.supports
for reaction components and endpoint travel in the current material axes,
and contact.pairs for slip work, both heat shares and wear per directed pair.
Support work and frictional heat have separate budgets.

Only the current interval's accepted increments enter each cut, scattered
with the actual source shapes in reference coordinates. The clip algorithm
above identifies intersections at zero depth with the original vertex.
For multiple cuts each report uses the preceding mesh's indices. The overall
retreat.parent_cells maps directly to the input mesh. Child vertices inherit
affine fields from their parent tetrahedron and cell constants persist.
Thermal stress uses cell means so the energy audit still reports changes
of elastic storage under subdivision. New skin starts fresh when there is
no coplanar overlap. Recheck retreat.rebuilt before registering the next
load case. Inspect contact_steps[0].initial for incoming bonded coordinates,
base displacement and trace temperatures before advancing. Thin children can
block the next solve. Nonzero nominal depths at or below 1e-10 m are rejected.

安装后在仓库外令 PYTHONPATH 指向 tests。分材历史启用 carry 后，改形处以
`"retreat":["bar"]` 指定按序退移的源体，替代 rebuilt。动态记忆可加
`"energy":"follow"`，自动接入末步基座速度、两帧转动、时距和材料律。
advance.follower.supports 按支承名无重无漏分配固定自由度，查看
structure.work.supports 的当前材料轴反力分量及弦位移，contact.pairs
另列每对滑功、两侧分热及磨耗。仅用本段接受增量，按实际源面形函数
分到参考节点，零深度交点保留原节点。每次切削按前一网格编号，总表
retreat.parent_cells 追溯至本段输入。子单元直接限制父单元线性场，
继承单元常量。热应力采用单元均温，细分引起的弹储变化仍单列。
无共面交叠的新表面重置切簧。按 retreat.rebuilt 检查下段绑定，
contact_steps[0].initial 给步前粘结坐标、基座位移和温度迹。
薄片可能阻碍下步求解，拒绝不超过 1e-10 m 的正名义深度。
合成双支承按间隙两侧解析面积核首段滑功 46.656 mJ，连续两段分别
切除 46.656 和约 86.515 mL。结果仅演示算法，未标定材料。

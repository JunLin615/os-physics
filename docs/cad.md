# STEP to thermoelastic fields / STEP 到热弹性场

Install Physics and optional Gmsh (tested with 5.0.0 and system libGLU).
Use trusted solids. For the public [sleeve](https://github.com/JunLin615/os-mech/blob/4aaa65afc94c96e04954efefe855059d5789a540/examples/sleeve.json)
export once with OS Mech at that commit in its environment. Only the
STEP file crosses into Physics. Run in fresh output paths.

安装 Physics 及可选 Gmsh，测试环境有系统 libGLU。限可信实体。
公开阶梯套筒在上述版本 Mech 环境中导出一次。仅 STEP 传入 Physics。
在新路径运行以下命令。

~~~sh
os-mech run ../os-mech/examples/sleeve.json --step sleeve.step
# Physics environment
python -m pip install . gmsh
python -m os_physics.cad sleeve.step > catalog.json
python -m os_physics.cad sleeve.step docs/sleeve.json > solved.json
~~~

For another part inspect with cad.prepare(path). Copy selected face
objects into geometry.groups by role as in [the job](sleeve.json).
Call cad.solve(path, **job) or cad.prepare(path, **job["geometry"]) for
a mesh compatible with gmsh.read and import_solid. Only meshing requires
Gmsh. Use one process per session. Replay solved["case"] with os_physics.solve.
The importer requests mm, matching surface type, area, bounding box
and area center in the STEP frame before placement. Each must identify
one unused face within absolute tolerances. Never bind by index.
These checks cannot prove topology equivalence. Review changed files
and use geometry.expected for additional registered mesh checks
including oriented area. Check case.metadata.cad for file hash,
CAD and mesh volumes, face assignments, discrete patch areas and counts.

新零件先用 cad.prepare(path) 枚举面，按用途把面对象复制到各组。
导入统一为毫米，在定位前按类型、面积、包围盒和面积形心唯一匹配，
超出绝对容差、歧义或重复均拒绝。不要依赖编号。不能证明拓扑等价，
文件变动须复核。可用 geometry.expected 加验定位后的有向面积等。
审计保存文件摘要、两种体积、标签、网格面面积和规模。剖分独占一个
进程，导出 case 可脱离 Gmsh 用 os_physics.solve 复算。

Group power is distributed over its discrete area. Pressure acts inward
on outward triangles, vector tractions and fixed axes use the target frame.
Use geometry.placement with local_frame, row axes and origin_m. Returned
surfaces use SI in that frame. Each history row reconstructs the physical
surface as (points_m + residual_m) @ rotation.T + translation_m.
Use this once or use points_m + displacement_m. Relative pose uses
the datum group. This returns a faceted surface, without rewriting the STEP.

按离散面积均布总功率。正压向内，牵引向量及固定轴按目标系。
定位用行轴及米制原点。返回米制曲面按上述位姿和残差重建一次，
或直接加总位移。相对位姿相对 datum。不回写 CAD 曲面。

Synthetic steady example with size_mm 3, seat heating 2 W and outer
convection gives 522 nodes, 1443 tetrahedra, 3931.78 mm³ versus Mech
3934.84 mm³, peak 300.179 K and seat residual RMS 12.98 nm. Changing
seat radius from 11.5 to 11.7 mm rejects the old binding. P1 geometry
and stress need refinement. No measurements or contact in this job.

合成稳态内壁加热 2 W、外壁对流。522 点、1443 单元，离散体积
3931.78 mm³，Mech 为 3934.84 mm³。峰温 300.179 K，内壁残差
RMS 12.98 nm。座半径由 11.5 改为 11.7 mm 后拒绝旧绑定。
线性几何与应力仍需加密，无接触和实测。

## Return to a Mech mesh / 回传到 Mech 网格

Run `os-mech observe ../os-mech/examples/sleeve.json > packet.json`
on the same design. Select the cylinder in that specific observation
(face 5 in the run above, instance None). Retain its observation_id
with the selection. Supply the solved target frame in Mech world axes.
Check both exports came from the same design separately.

同一设计另导出观测，选该次观测中的圆柱面，记录其 observation_id。
本次单件实例为 None，第 5 号面。求解目标坐标系须与 Mech 世界系一致。
仍需独立核对两次导出的设计来源。

~~~python
import json
from pathlib import Path
from os_physics import cad
packet = json.loads(Path("packet.json").read_text())
solved = json.loads(Path("solved.json").read_text())
selection = dict(observation_id=packet["observation_id"], instance=None, face=5)
row = cad.return_face(solved, "seat", packet, **selection,
                      tolerance_m=.00025, max_angle_deg=15)
print(row["complete"], row["mapping"]["max_distance_m"])
~~~

All 98 vertices and both sets of triangle centers pass here. Maximum
vertex projection distance is 90.62 µm. At 1 µm only four vertices
pass. Any missed vertex or center withholds render and optics. Center
checks include normal agreement. Sampled area counts each triangle at
its centroid, without guaranteeing continuous coverage. The physical
displacement adds to original CAD vertices, preserving the chord offset.

本例两侧三角形心及 98 个顶点全覆盖，顶点最大投影距离 90.62 µm。
门槛收至 1 µm 仅四个顶点通过。形心还检查法向，任一缺失不交付
显示与光学对象。按形心计面积不能证明连续覆盖。位移只加在原始
CAD 顶点上一次，保留弦差。

## Pulse and export pairing / 脉冲与导出配对

After reviewing the two exports together, record their binding once.
Keep it in the JSON job across reruns. A changed STEP byte, observation
content or instance now requires review. This records a human assertion
of shared origin and cannot establish it from geometry alone. Unbound
jobs retain the original geometric checks.

人工复核两次导出后将绑定存入 JSON 任务，后续沿用。若 STEP 字节、
观测内容或实例变化须重新复核。绑定记录来源声明，无法自行证明同源。
未绑定任务仍执行几何检查。

~~~python
job = json.loads(Path("docs/sleeve.json").read_text())
job["binding"] = cad.bind("sleeve.step", packet, instance=None)
job["transient"] = dict(times_s=[0, .5, 1], initial_K=300, capacity_J_m3K=2.4e6,
                        power_scale={"seat": [1, 0]}, snapshot_indices=[0, 2])
cycle = cad.solve("sleeve.step", **job)
hot = cad.return_face(cycle, "seat", packet, index=1, **selection,
                      tolerance_m=.00025, max_angle_deg=15)
print(hot["time_s"], cycle["result"]["intervals"])
~~~

Use positive volumetric heat capacity, initial kelvin uniform or per
node and one power factor per interval for each modulated group.
All times receive quasistatic mechanical solves by default. With a
snapshot list, index selects the saved row in that order (1 s above).
Temperatures remain available at all times. No structural inertia.
The synthetic insulated cylinder in tests/test_cad.py checks 1 J
stored against the volume and capacity, then zero net heating.

体积热容取正值，初温统一或逐点设置，各调制组按区间给功率倍率。
默认每个时刻求准静态结构响应，指定快照后按保存顺序从零编号，
例中第 1 号是 1 秒。温度仍保存全部时刻。不含结构惯性。合成绝热
圆柱校验体积热容对应的 1 J 储热和后续零净加热。

## Placed solids / 多实体定位

Use Python `cad.assemble(frame="bench", instances=instances, **job)`.
Supply the same materials, pairs, thermal, stages, observations and
other options as `import_contact.solve`. Replace bodies with instances.
Each instance has step (file path), geometry (groups, size_mm, optional
placement and expected), region (material name distinct from its face
names), fixed_axes, optional fixed_K, foundations and binding. Reuse a
file at several poses or mix files. Select one solid per instance.
Only signature-selected groups enter the contact mesh as named faces.
Unselected exterior triangles remain on the volume boundary. Inspect
case.metadata.cad_instances and case.metadata.bodies for both local
and placed geometry. Check for interference separately. Coincident nodes
are independent and only explicit pairs link faces. For return_face,
group is the observation name, index zero is the first completed stage.

Python 多体入口沿用 import_contact.solve 的材料、接触对、热学、
阶段及观测设置。以 instances 替代 bodies。每个实例给 STEP
路径 step、含面组及剖分尺寸的 geometry、与面组不重名的材料名
region、约束 fixed_axes，可选定温、弹性支座及来源绑定。可重复使用
同一文件，也可混用多份。仅签名匹配的面可按名引用，其余仍为体边界。
复核本地及定位后坐标，干涉须另查。重合节点不焊接，接触对须显式
声明。回传时 group 用观测名，编号零代表首个已完成阶段。

See `Step.test_instances` in tests/test_cad.py for a complete synthetic
job. It stacks two 4 mm cubes from one STEP file with separate materials,
checks 0.32 J/K combined capacity and 0.1 J retained after a pulse,
and maps the joint at 0.2 s onto a synthetic observation.
完整合成例将同一 STEP 的两个 4 mm 立方体赋不同材料并叠装，
检查总热容 0.32 J/K、脉冲后储热 0.1 J 和 0.2 秒接触面回传。

## Local surface heaters / 局部曲面加热

For a stationary heater occupying only the part of the sleeve seat
inside a world-axis box, replace the whole-group power in the steady
job. Coordinates use the placed frame in metres.

在稳态套筒任务中用定位后坐标系的米制包围盒截取内壁，替换整面热源。

~~~python
job = json.loads(Path("docs/sleeve.json").read_text())
job.pop("power_W")
job["windows"] = dict(strip=dict(group="seat", power_W=2,
    lower_m=[.010, -.002, .004], upper_m=[.013, .002, .006]))
heated = cad.solve("sleeve.step", **job)
print(heated["case"]["metadata"]["windows"]["strip"]["area_m2"])
~~~

Each named source spreads its specified total power over the intersection.
Overlaps add. Pulse factors use the source name. Check the actual area
and centroid before accepting the flux after a geometry change.
`cad.window(nodes_m, faces, lower_m, upper_m)` clips each triangle in
reference coordinates and integrates its linear shape functions.
Use nodal_area_m2 divided by area_m2 for an area-mean thermometer.
By default this integrates the supplied facets, including back-facing ones inside
the box. It does not model projected illumination, shadowing, a moving
source or the exact analytic CAD surface. Empty intersections fail.

功率按实际交集面积均布，重叠相加，瞬态倍率用源名。几何改变后须复核
面积与形心。独立接口逐三角形在参考坐标中裁剪并积分线性形函数。
节点面积除以总面积可用于面平均测温。默认包括盒内背向面，未计投影、
遮挡或移动，不代表解析 CAD 曲面。交集为空时报错。

## One STEP assembly / 单文件多实体装配

For multiple solids, `cad.prepare(step)` returns `solids` and a `tree`
from Gmsh slash-separated labels. Blank paths stay at the root. Use
indices for browsing only. Copy a reviewed row's `solid` into
`geometry.solid` and select groups from its own `faces`. The label,
volume, center and bounds must match exactly and uniquely. Reinspect
after changing kernels. Each mesh excludes siblings. STEP positions
are already applied. The tree cannot recover omitted assembly metadata
or distinguish embedded slashes. For a multi-solid binding supply the
same signature to `cad.bind`. Optionally supply the Mech assembly report
to check assembly, pose, part, frame and label suffix against the
observation. Review the initial STEP pairing separately because the
report identifies a file by name without a content hash.

多实体时按 Gmsh 的斜杠分隔标签浏览 tree，空路径归根，编号仅供浏览。
将一行的 solid 复制到 geometry.solid，仅从该行 faces 挑选面。标签、
体积、形心与边界框须精确唯一匹配，换内核后需复核。仅剖分选中实体，
已含 STEP 姿态。无法恢复丢失的装配信息或区分标签内的斜杠。多实体
绑定须给同一 solid，可给 Mech 装配报告核对装配、姿态、零件、坐标系
及标签后缀。报告只记文件名，首次配对仍须复核。

Run [cad_stack.py](cad_stack.py) with the public Mech revision above,
using absolute paths to each environment's installed command in a fresh
directory. The script reposes two copies of the public gripper jaw.
用上文 Mech 版本和独立安装的 Physics，在新目录中运行。脚本将公开
夹爪重新定位为上下叠装。

~~~sh
# P is the absolute path to the Physics checkout, M to Mech
python "$P/docs/cad_stack.py" "$M/examples/gripper.json" > stack.json
os-mech assembly stack.json --step stack.step > report.json
os-mech observe stack.json > packet.json
python "$P/docs/cad_stack.py" > returned.json
~~~

Actual Mech exports with synthetic material, preload and heating.
Two 16 mm³ jaws store 0.1000 J from 1 W for 0.1 s. At 0.2 s the peak
is 302.8974 K and cap face 4 passes both center checks and all four
vertices at 1 nm. This is a sampled return, without measurements.
实际 Mech 导出，合成材料、预紧和热源。两件各 16 mm³，1 W 加热
0.1 s 储热 0.1000 J。0.2 s 峰温 302.8974 K，上件第 4 面双侧形心
与四顶点均过 1 nm 门槛。仅采样回传，无实测。

## Directional windows / 定向曲面窗

On the sleeve job above, replace the window to heat the outside wall
from +X. The ray vector points along propagation. Use absorbed irradiance
per normal projected area for a fully absorbing patch or supply
`power_W` instead to prescribe the total after shadowing.

沿用套筒任务，将热源换成从 +X 照向外壁，方向向量沿传播方向。
完全吸收时给垂直光线投影面上的辐照度。也可改给 power_W，指定
扣除遮挡后仍需分摊的总功率。

~~~python
job["windows"] = dict(strip=dict(group="wall", irradiance_W_m2=5e4,
    ray_direction=[-1, 0, 0], lower_m=[-.02, -.02, .004], upper_m=[.02, .02, .006]))
lit = cad.solve("sleeve.step", **job)["case"]["metadata"]["windows"]["strip"]
print(lit["power_W"], lit["projected_area_m2"], lit["projected_centroid_m"])
~~~

Outward triangles facing the source are clipped by the box, then by
each upstream opaque shadow including blockers outside the box. Power
uses projected P1 weights. The original area and centroid fields refer
to visible surface area. Standalone `cad.window` uses its own faces as
blockers unless given a complete `opaque_faces` list including self.
The solver uses the selected solid's entire exterior. A fully shadowed
window raises the empty-window error. Static parallel rays, no scattering,
sibling solids or exact CAD curvature. Cost grows with receiver times
blocker count and fragment count. Check mesh and grazing sensitivity.

先按盒裁剪朝向光源的外表面，再减去上游遮挡，含盒外遮挡物。
功率按投影面积的线性形函数积分分配，原面积及形心指可见实际表面。
独立调用默认仅本组遮挡，可通过 opaque_faces 给出含自身的完整列表。
求解器使用选中实体的全部外表面。全遮挡按空窗报错。仅静态平行光，
未计散射、其他实体和精确曲率。计算量随接收面与遮挡面数量乘积、
裁剪碎片数增长，须复核剖分与掠射敏感性。

### Moving shadows across instances / 多实例运动遮挡

For cad.assemble or import_contact.solve with thermal data, add a windows
mapping to each illuminated stage. For example, in tests/test_cad.py
Step.test_instances, add the following before solving.

```python
job["stages"][0]["windows"] = dict(
    lamp=dict(face=["b","top"], lower_m=[-.01]*3, upper_m=[.01]*3,
              ray_direction=[0,0,-1], irradiance_W_m2=62500))
```

The box and parallel rays stay in assembly axes. Each thermal iteration
reclips the displaced P1 receiver against the box and every upstream
tetrahedral boundary, including unlabelled faces on other solids. Only
the receiver absorbs. Use absorbed irradiance per projected area.
Overlapping sources add. Inspect result/history/0/windows/lamp for nodal
watts and projected centroid. A fully hidden or missed receiver returns
zero and null centroid. No reflections or diffraction. By default skip
integration over motion within the step. Check mesh size, time sampling and convergence
near shadow edges. The all-face search suits small meshes.

热分析每个受光步可按上例设置命名窗口。光线和窗口固定在装配轴系，
热迭代按实体位移更新裁切和遮挡，计入所有实体未命名外面。仅指定面
按投影面积吸热，多个源相加。完全遮挡或未命中时功率为零、质心为空。
两个合成 4 mm 方块上下叠放，上表面 1 W、被挡下块顶面 0 W。上块顶面
向右移 10 微米，窗口右界取 4 mm 后接收 0.9975 W。全外面检索适合小网格，
无反射、衍射，默认不开步内扫动积分，阴影边缘需核对剖分、时间采样和收敛。

### Return moving jaws / 运动双爪回传

After the public gripper export above, run
`python "$P/docs/cad_stack.py" --moving > moving.json`.
Use cad.return_history on a transient assembly with observed group names
mapped to instance and packet face. Each time carries its windows and
individually checked surfaces. Verify complete before consuming all faces.
Use either physical render coordinates or residuals plus pose once.

With Mech 4aaa65af and synthetic loads the upper jaw moves 10 µm at
its top. A rigid rectangular exposure would give 125000 W/m² × 4 mm ×
10 µm = 5 mW. With deformation the lower top receives 1.971 µW then
4.98093 mW. The two 0.1 s inputs sum to 0.498290 mJ stored. Both faces
pass at both times with 1 nm projection tolerance. Peak 300.20286 K.
Inspect mesh and contact assumptions before interpreting the initial
leak under preload. Fixed contact pairing, endpoint illumination only.

沿用上文公开装配导出运行命令。按观测组指定实例与包内面号，逐步同步窗口和
面形，检查 complete 后取实际坐标，或只组合一次位姿和残差。合成载荷使上爪
顶面平移 10 微米。刚体矩形参照为 5 毫瓦，考虑形变时下爪顶面两步分别接收
1.971 微瓦、4.98093 毫瓦，储热 0.498290 毫焦，峰温 300.20286 K。
双面两步均通过 1 纳米投影检查。预紧时初始漏光需复核网格与接触假设。
固定接触配对，只按步末照明，无实测。

### Integrate an exposure / 步内遮挡积分

After exporting the two jaws, run
`python "$P/docs/cad_stack.py" --moving --sweep > swept.json`.
The preload still uses endpoint lighting. For the second transient stage
the receiving window sets `sweep_intervals=2`. At each thermal iteration
all nodes move linearly from the previous committed state (initially
undeformed unless restarted) to trial equilibrium. Two Gauss points
per equal subinterval integrate the visible nodal areas, with constant
irradiance over that step. Multiply the mean power_W by duration for
absorbed energy. The centroid integrates spatial moments along the path,
so it may lie away from the final surface. Inspect samples for fractions,
weights and projected areas. Use cad.swept_window directly for two
sets of matching nodes in metres. Refine intervals and thermal steps
for short eclipses or curved trajectories. No substep mechanical solve.

在双爪导出后运行上方命令。预紧步沿用末态照明，第二步窗口设置
sweep_intervals=2。每轮热迭代从上次提交位置（首次默认未变形，续算
用恢复位置）向试算末态直线插值全部节点。步内辐照度不变，各等分区间
取两点高斯积分，平均 power_W 乘步长得吸热量。质心由沿途空间矩求得，
可能不在最终面上。samples 含相对时间、权重和投影面积。也可用两套
同序米制坐标单独调用 cad.swept_window。短暂遮挡或弯曲路径需加密
积分和热步，步内不另求力学平衡。

Using a fresh Mech 4aaa65af gripper export and synthetic loads, mean
power in the second step is 2.49110 mW versus the rigid ramp estimate
of 2.5 mW. Total stored energy is 0.249307 mJ, agreeing with both
exposures within 4e-15 J. Peak 300.10185 K. Both faces pass the
1 nm sampling check at both times. No physical measurements.

实跑 Mech 4aaa65af 重新导出的双爪与合成载荷。第二步平均 2.49110 mW，
刚体匀速参照 2.5 mW。总储热 0.249307 mJ，和两步吸热相差小于
4e-15 J。峰温 300.10185 K，两面两步均通过 1 纳米采样检查，无实测。

### Rebuild planar ports and supports / 重建平面端口与支承

Save the output of `cad.prepare("original.step", **job["geometry"])` as
`reference` before rebuilding. For example, extend a 4 mm cube along Z
to 6 mm while retaining its bottom clamp and raising its loaded top port.

重建前保存上述剖分结果为 reference。例如 4 mm 立方体沿 Z 加长到 6 mm，
底部夹持不动，顶面载荷端口随之上移。

~~~python
from os_physics import cad_rebuild
audit = cad_rebuild.rebind(reference, "long.step", size_mm=1,
                           translation_m={"port": [0, 0, .002]})
print(audit["roles"], audit["conflicts"])
if audit["within"]:
    result = cad.solve("long.step", **dict(job, geometry=audit["geometry"]))
~~~

Unlisted groups stay fixed in the placed frame. Each role must be
one outward planar footprint, possibly split across STEP faces. Review
`selected` tags only in the rebuilt file. The returned geometry uses
fresh signatures. Check optional `proposed_groups` against the inferred
assignment to detect swapped roles. Pass a reviewed rebuilt `solid`
for multi-solid STEP. The original placement and expected checks carry
over unless explicitly replaced. For cad.assemble, copy the returned
groups, solid, placement, expected and size into the instance and keep
frame at assembly level. Recheck all bindings, world windows, contact
and interferences separately. Do not reuse nodal data after remeshing.

未声明的组保持定位后位置。每组须为同向共面区域，可由多个 STEP 面组成。
selected 编号仅用于复核本次文件，输出采用新签名。可传 proposed_groups
检出错绑，多实体传复核后的 solid。默认继承定位与 expected 检查，可显式
替换。装配时复制 groups、solid、placement、expected 和尺寸到实例，frame
仍放在装配层。另查来源绑定、固定空间窗口、接触和干涉，换网格后勿复用节点数据。

`tolerance_m` bounds plane error, `coverage_tolerance` bounds each
triangle's uncovered fraction on both sides. Inspect common, lost
and added areas before accepting a change. Coincident geometry cannot
establish design intent. Ambiguous signatures still fail at import.
No rotation inference or curved matching. Synthetic test_cad_rebuild
checks 1 W over 16 mm² with conductivity 100 W/(m K), base 300 K,
peak 303.75 K and reaction 0.16 N under 10 kPa. Width changes of
±1 mm expose 4 mm² missing or excess on each end and withhold geometry.

前者限制平面偏差，后者限制双侧逐三角形未覆盖比例，须复核交集和增减面积。
几何重合不能证明设计意图。歧义签名仍在导入时报错，不推断转动或匹配曲面。
合成试验端面 16 mm²、加热 1 W、热导率 100 W/(m K)、底面 300 K，
峰温 303.75 K，10 kPa 下反力 0.16 N。宽度变化 ±1 mm 检出每端
4 mm² 缺失或多余，不交付绑定。

### Review rotated roles and run named cases / 旋转后复核角色并成批求解

For the same 4 → 6 mm bar, turn the rebuilt local Z axis towards
world X and translate its base by 10 mm. Give each reference role a
proper rotation (row axes, identity by default) and a translation in
the placed frame, so `x_new = x_old @ axes + translation_m[role]`.
For rotation around c add `c - c @ axes` to the translation.
Placement positions the rebuilt STEP independently. Pressure follows
the new inward normal. Traction, gravity, fixed axes, expected patch
checks and windows remain in the target frame.

同一根加长杆将局部 Z 转向全局 X，底部平移 10 mm。重建件用 placement
定位。旧件各面组在定位后坐标系内先按行轴矩阵旋转（默认不转），再平移。
绕 c 转时平移量加上 `c - c @ axes`。压力随内法线，牵引、重力、约束轴、
几何检查与窗口均沿目标坐标系解释。

~~~python
from os_physics import cad_rebuild

axes = [[0, 0, -1], [0, 1, 0], [1, 0, 0]]
base = dict(source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
            fixed_axes=dict(clamp=[0, 1, 2]), fixed_K=dict(clamp=300), reference_K=300,
            conductivity_W_mK=100, datum="clamp", observe=["port"])
jobs = dict(warm=dict(base, power_W=dict(port=1), pressure_Pa=dict(port=1e4)),
            hot=dict(base, power_W=dict(port=2), traction_Pa=dict(port=[0, 0, 1e4])))
packet = cad_rebuild.review(reference, "long.step", jobs,
    placement=dict(local_frame="stock", axes=axes, origin_m=[.01, 0, 0]),
    rotation_axes=dict(clamp=axes, port=axes),
    translation_m=dict(clamp=[.01, 0, 0], port=[.012, 0, 0]))
print(packet["audit"], packet["sha256"])
for name, entry in packet.get("cases", {}).items():
    print(name, entry["job"], entry["surface_force_N"], entry["windows"])
# After review, supply the separately recorded digest.
results = cad_rebuild.batch("long.step", packet, approved_sha256=approved_digest)
~~~

Review each job with its role coverage, surface forces (excluding
gravity), window powers and transient schedules. Keep the approved
SHA-256 separately. This checks consistency only. A rejected role
yields no digest. Invalid load bindings raise before solving. The
JSON packet includes full mesh cases, so use modest batches. Each
case returns `output` as in cad.solve or an `error` for model failures.
Synthetic steady peaks are 303.75 and 307.5 K. Reactions are 0.16 N
along +X and −Z respectively.

逐项复核覆盖、面力（不含重力）、窗口功率和时序，单独记录审核通过的
SHA-256，仅用于一致性检查。角色未通过则无摘要，错绑载荷在求解前报错。
JSON 包含每项完整网格，适合小批次。逐项查看 output 或模型失败的 error。
合成稳态峰温分别为 303.75 和 307.5 K，反力均为 0.16 N，沿 +X、−Z。

### Share one reviewed mesh / 共用审核网格

Pass `shared_mesh=True` to cad_rebuild.review before approval. The digest
covers the common mesh, tags, CAD audit and every case. batch returns this
mesh once, keeping loads, constraints and fields per job. Use
`cad_rebuild.expand(result, name)` on a successful row to obtain a separate
CAD output for further processing. This reduces repeated geometry in JSON.
Each job still assembles and solves independently.

审核前设 shared_mesh=True，公共网格、标签、CAD 审核记录与全部工况共同校验。
批算结果只存一份公共几何，载荷、约束与场分开。成功行用 expand 恢复独立
结果副本。各工况仍独立组装求解。合成 4 mm 方块 1、2 W 得 302.5、305 K。

### Rebind a complete cylindrical wall / 重关联整圈圆柱壁

For a role named wall pass the following to rebind or review.

```python
cylinders = dict(wall=dict(axis_m=[[0,0,0],[0,0,.006]], radius_m=.002, side="outer"))
```

Specify endpoints in the final assembly frame, side outer or bore. Both
registered meshes must have Cylinder faces, vertices on the requested
radius within tolerance_m, consistent winding and full unwrapped area
within coverage_tolerance. Only end rims may be free after combining
pieces. Inspect original_wall and coverage. Separate CAD faces in the
same role share total power by facet area and use one pressure law.
The chart area verifies selection. The solver still uses flat triangles.
Exclude partial walls, openings, overlapping solids and independently
loaded sectors merged into one face.

按最终装配坐标给轴端点、半径和外壁 outer 或孔壁 bore。旧新网格都须为
圆柱面，核对顶点半径、方向、展开面积和整圈端缘。可多片合为同一角色，
按三角面积分摊总功率，共用压力定律。展开面积只作覆盖审核，求解仍按弦面。
不支持局部壁、开孔、重叠实体或独立受载扇区合面。test_cylinder 核对
24π mm² 展开面积，1 W 下按弦面面积 A 复核 300 + 1/(1000 A) K。

### Sector registration and partition loads / 扇区配准与分区载荷

Add `start_radial=[1,0,0], span_rad=1.5*np.pi` to a cylinder in
cad_rebuild.rebind or review. Specify the first unit radius in placed
axes and sweep by the right hand rule around the oriented axis. Both
meshes must cover the declared rectangular chart. Free edges may lie
on either rim or either generator. A shifted sector with the same area
fails. See test_sector in tests/test_cad_rebuild.py for 18π mm².

For a merged CAD face, register its union as one role and place separate
nondirectional windows on it in cad.solve or cad_rebuild.review jobs.

```python
windows = dict(left=dict(group="port", lower_m=[0,0,.003], upper_m=[.001,.004,.005],
                         pressure_Pa=1e4, power_W=.25),
               right=dict(group="port", lower_m=[.001,0,.003], upper_m=[.004,.004,.005],
                          traction_Pa=[0,0,1e4], power_W=.75))
```

Use pressure inward on each facet or a traction vector in the placed
frame. Power is optional. Clip on the reference mesh, integrate P1
forces and check each window's force_N and moment_Nm about the placed
origin. Group loads and overlapping windows add. Inspect the areas,
centroids and bounds before approval. No automatic inference of lost
partitions. The 4 mm cube in test_partition_loads gives 302.5 K and
reaction moment (−0.16,0.28,0) mN m on two meshes.

按放置后坐标给圆柱扇区的起始单位径向和右手转角。两网格展开后须覆盖
整块指定区域，允许端部和两条母线为自由边。相同面积错角仍拒绝。合面
先按联合面配准，再按上例设置不同窗口。各窗给沿分片内法向的压力或
装配轴牵引向量，可另加总功率。按参考网格裁剪并积分一次形函数，
力矩关于装配原点。组载荷与重叠窗口相加，审核时逐窗查面积、形心、
边界和力矩。原有分区需手动指定。两种网格反力矩与解析值一致。

### One review for several bodies / 多体共同审核

```python
# Use the cad.assemble job with these changes per instance.
for name, item in job["instances"].items():
    item.pop("geometry")
    item.update(reference=references[name], registration=registrations[name])
packet = cad_rebuild.review_assembly(**job)
# Inspect audits, placed and inputs before recording the approved digest.
paths = {name:item["step"] for name,item in job["instances"].items()}
out = cad_rebuild.run_assembly(paths, packet, approved_sha256=approved)
```

Supply previously prepared references in the same frame. Each registration
contains rebind keywords including any target placement and solid selection.
A failed role withholds the whole digest. Preserve JSON key order and inspect
all load stages, material and contact choices. The digest identifies the ordered
packet including meshes. It does not certify constraints, resolve contact or
authenticate the reviewer. At execution every file must match its reviewed
bytes. The solve uses stored meshes without remeshing. See test_assembly_review
in tests/test_cad_rebuild.py for a two-body thermal contact example.

各实例用同框旧网格和 rebind 配准参数替代 geometry，按需给新位姿和实体。
任一角色未通过则全组无摘要。保留 JSON 键序，核对各体面组、网格、物性、
接触与各步载荷后记录摘要。摘要只标识输入，不证明约束充分或接触成立。
执行前逐个核对 STEP 字节，使用冻结网格求解。两体例接触面高 4 mm，
加热 0.1 秒后停热，合计储热 0.1 J。错误配准、换件或改摩擦系数均拒绝。

### Recover assembly loads after a face merge / 装配合面后恢复分区载荷

In review_assembly add `partitions={"port":["left","right"]}` to one
instance's registration. Register port as a whole with the same axes
and translation. Use a fresh group name. Give expected checks on the
union if replacing prior expectations. Keep stage loads and heaters on
the original names, e.g. `dict(face=["b","left"],force_N=[0,0,-1])`.
Use port for constraints, observations and contacts. The union must
pass the ordinary planar coverage audit. Each original footprint is then
intersected with the actual final mesh and integrated against its linear
shape functions. Inspect audits.b.restored for area, centroid, node tags
and weights. The approved packet uses face_weights in ascending mesh
node index order, normalized to one for each total force or power.
Never reuse weights after remeshing. For restraints use conformal mode below.

在多体审核的单个实例 registration 中指定合并关系，整个新组统一配准，
原有几何期望如需替换则按新组给出。分步力与热源沿用旧名，约束、观测和
接触用新组。先核对平面并集覆盖，再将各旧分区与最终网格求交，按一次
形函数积分。审核面积、质心、节点标签和归一权重，换网格须重算。仅适用
分区均布力与热源。test_restore_partition 用 Gmsh 将合成 4 mm 方顶面
从 1+3 mm 分区合为单面。左区 −1 N 产生 (−2,0.5,0) mN m，右区
2 W 作用 0.1 秒，双体共储热 0.2 J。

### Restore partial restraints and contact / 恢复局部约束与接触

For an instance with old planar roles left and right merged into port,
use the previous assembly example with these edits before review.

```python
cap = job["instances"]["b"]
cap["registration"].update(partitions={"port":["left","right"]}, conformal=True)
cap.update(fixed_axes={"left":[0,1,2]}, fixed_K={"left":300})
job["stages"][0]["heaters"] = [dict(face=["b","right"], power_W=2)]
packet = cad_rebuild.review_assembly(**job)
print(packet["placed"]["b"]["imprint"]["left"])
```

Check the union in audits, then inspect each child's final common area,
uncovered facets and node tags in placed before approval. Registration,
expected geometry and shifts use the union name. Use the original child
names for all solver inputs, including datum, observations and contacts.
Shared edge nodes belong to both sides and must have compatible prescribed
values. To pair two partitions with distinct laws, split both mating faces
and use each contact triangle once. The same registration keywords work
in cad_rebuild.review for a single solid or rebind followed by cad.solve.
Use the original split reference for subsequent rebuilds.

Gmsh fragments the selected solid in memory with registered reference
triangles before meshing. Check cost and mesh quality, especially for fine
references and small features near CAD tolerances. This retains old triangle
edges and can add nodes. Require one intact solid and matching planar
footprints on the final mesh. Curved partitions are unsupported.

合并面用并集名给配准、位姿和几何期望。开启 conformal 后，用已配准的
旧三角形在内存中分割目标实体表面，再剖分并逐区检查覆盖。审核时查看
audits 的并集与 placed 各分区的交叠面积、漏面和节点标签。所有求解
输入使用旧分区名，包括固支、定温、基准、观测与接触。共边节点的规定位移
和温度须兼容。两区不同接触律要对两侧都分区，避免重复使用同一接触三角。
单体 review 或 rebind 后接 cad.solve 同样适用。后续重建仍从原分区
参考件开始。限平面，须保持单个完整实体。保留旧三角边会增加网格开销，
细小特征需查 CAD 容差和网格质量。

Synthetic checks / 合成核对（Gmsh 5，tests/test_cad_rebuild.py）
* test_conformal 用 4 mm² 左区固支定温，12 mm² 右区加热 2 W，
  0.1 秒末右区最高约 311.154 K，左区保持 300 K。
* test_conformal_single 单体右区受压 10 kPa，反力 0.12 N，
  关于装配原点的反力矩 (0.24,−0.30,0) mN m。
* test_conformal_contact 对侧绕 x 轴转半圈，两区独立预压，均完全覆盖。

### Persistent load and constraint targets / 持久识别载荷与约束目标

Keep a manifest from each external export alongside the STEP. For example,
suppose a 4 mm cube becomes 6 mm tall. The exporter renames both groups.
The original job still uses clamp and port, including in loads and probes.

```python
from os_physics import cad, cad_rebuild
before = dict(instance_id="mount-7", step_sha256=old_digest,
              role_ids={"clamp":"F1", "port":"F2"})
reference = cad.prepare(old_step, groups=old_groups, size_mm=3, identity=before)
after = dict(instance_id="mount-7", step_sha256=new_digest,
             role_ids={"fixed":"F1", "hot":"F2"})
packet = cad_rebuild.review(reference, new_step, {"load":job}, identity=after,
    proposed_groups={"fixed":bottom_faces, "hot":top_faces},
    translation_m={"port":[0,0,.002]})
print(packet["audit"], packet["sha256"])
```

Use externally recorded file SHA256 values and unique, stable string IDs
for the instance and its roles. Each group takes a list of signatures from
the corresponding STEP catalog. Supply solid selection for multi-solid files.
The ID join translates the new selectors to the original solver namespace.
The proposed faces must independently agree with the geometric coverage
test. Inspect identity.external_names, roles and the resolved case before
approval. Successful geometry carries the manifest under the original
names into the next prepare. In review_assembly pass the new manifest and
proposed_groups in each registration. Distinct instances need separate IDs.

The importer cannot authenticate IDs or infer edit history from STEP.
Check the exporter and assignments independently. One role may select
multiple faces. Combining several roles into one via partitions or imprint
needs separate review without this mode. The manifest identifies targets,
leaving the actual load values and time histories for case review.

每次导出时另存文件摘要、实例与面组持久 ID。用原名定义求解输入和配准，
按新名提供新文件各面的特征列表。先按 ID 关联，再独立检查几何覆盖。
成功后 geometry 保留原角色名和新文件标识，可再交给 prepare。装配用各体
registration，实例 ID 不可重复。身份或几何不符则不签发可执行摘要。
限一一对应角色，同角色可含多面。多角色合并及重印另行审核。
需自行核查外部标识来源，不能从 STEP 自动识别编辑历史或证明标识真实。
载荷数值与历程仍须审核。合成 test_persistent_roles 中顶面 1 W 与 10 kPa
在改名增高后得峰温 303.75 K、支反力 0.16 N。同名互换 ID 会被拒绝。

[Shared curved STEP bands / 多体共用曲面分带](cad_shared.md)

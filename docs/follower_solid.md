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
energy. No friction, impact, swept collision, rotation of bodies, mechanical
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
小弹性转角，不含整体转动、冲击、步内碰撞、摩擦、功转热或几何刚度。
续算摘要绑定模型输入，另存可信状态、已算载荷、环境与代码版本。
合成例滑块依次接触两体再分离，前两步受力约 11.70、14.98 N，
净入热约 −0.251、+0.277 W，系统每秒储热 0.1 J。独立关闭热胀、
零泊松比恒温对照按三段串联柔度得 10 N，温差 5 K 传热 0.3 W。

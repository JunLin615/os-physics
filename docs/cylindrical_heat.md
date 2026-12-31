# P2 thermal contact on a cylinder / 圆柱面二阶热接触

In `os_physics.quadratic_heat.solve` pass this entry in `contacts`, or
replace `contacts` in an interval of `loads`. Supply distinct, outward-wound
boundary triangles for the two bodies. Pressure is prescribed for that
interval. Use one finite value per global mesh vertex, of which only side
A (`faces`) is read. Mid-edge temperatures remain independent unknowns.

在 `os_physics.quadratic_heat.solve` 的 `contacts` 中加入下项，或在
`loads` 中按时间段替换整个接触列表。两个物体各用独立节点、朝外绕序的
边界三角形。每段给定压力，全网格每顶点填一个有限值，仅使用 A 侧
（`faces`）。边中点温度独立求解。

```python
contact = dict(nonmatching=True, faces=inside_faces, other=outside_faces,
               cylinder=dict(origin_m=[0., 0., 0.], axis=[0., 0., 1.],
                             radial=[1., 0., 0.], radius_m=2.),
               h_W_m2K=dict(signed_Pa=pressure, slope_W_m2K_Pa=4.,
                            background_W_m2K=1.))
```

Use orthogonal unit vectors for the axis and zero-angle radial direction.
Contact vertices must lie on the cylinder within `tolerance_m` (default
1e−10 m). Faces can cross the angular seam and either patch can wrap around the full circumference. Each triangle
must span less than half a turn. Intersect triangles in arc length and
axial distance, using the same barycentric coordinates for the P2 traces.
Partial coverage requires the expected `overlap_m2` on this developed
surface. Bulk cells retain affine geometry and chord volumes. Check
geometric convergence separately. The solver assumes contact registration
and does not solve for mechanical pressure or gaps.

轴向与零角径向采用正交单位向量，接触顶点须落在圆柱面容差
`tolerance_m`（默认 1e−10 m）内。允许跨接缝、整圈及两侧错位分片，单片角宽小于半周。
按弧长和轴向距离展开相交，以展开后三角形重心坐标计算二阶温度。
部分覆盖需给出预期展开面积 `overlap_m2`。体单元仍采用仿射几何与弦面
体积，需另查几何收敛。接触配准与压力由调用方给定，不解机械压力和间隙。

Omit `cylinder` for planar patches. Both geometries support a constant
positive h or h = background + slope × max(0, signed pressure). Clip the
linear pressure before integrating P2 products. In `history`, `contact_W`
is positive from A to B. Read `contact_coverage["0"]` for the first contact.
`pressure_integral_N` integrates compression as a scalar over the common
area. Surface normals vary, so this integral differs from a vector resultant.

省去 `cylinder` 可计算平面。两种几何均可用正常数热导或背景热导加斜率
乘以正压力。先按线性压力裁剪再积分二阶形函数乘积。`history` 中
`contact_W` 正向为 A 到 B，首对覆盖见 `contact_coverage["0"]`。
`pressure_integral_N` 为共同区域压应力的标量积分，曲面法向变化时需与
矢量合力区分。

Run / 复算 `PYTHONPATH=.:tests python -m unittest test_cylindrical_heat`.
Synthetic two vs six faces, one radian, height 1 m, p = 2z − 1 Pa with z in
metres. Area 2 m², pressed 1 m², conductance 4 W/K. Tests integrate h z²
and h z⁴ analytically and check transient transfer against stored heat.
合成两面对六面，角宽 1 rad，高 1 m，压力随高度线性变化。面积 2 m²，
受压 1 m²，热导 4 W/K。以解析积分核对二次温差与四次乘积，以接收体
储热核对瞬态传热。

The full-ring test offsets seven outer panels from four inner panels. Rotating
the chart leaves the transfer unchanged. The scalar compression integral
is π N over 2π m² of active area on a 2 m radius cylinder.
整圈合成测试采用四块内板与错开七块外板。旋转展开基准不改变传热，
半径 2 m 时受压面积 2π m²，压力标量积分 π N。

## Mechanical history / 结构历程

```python
from os_physics import quadratic_heat, surface_contact

solid = surface_contact.solve(structure, patches, steps)
loads = []
for i in range(len(steps)):
    law = quadratic_heat.surface_pressure(
        solid, frame="bench", patch_index=0, step=i,
        kn_Pa_m=patches[0]["kn_Pa_m"], slope_W_m2K_Pa=4.)
    loads.append(dict(contacts=[dict(contact, h_W_m2K=law)]))
# quadratic_heat.solve(..., loads=loads, times_s=...) with one interval per step
```

Use the same reference frame and side A faces in the same order and
winding. Select a vertex patch or interior_level=0. Each face retains
its own signed pressure from effective gaps and the original stiffness.
This preserves the zero crossing even where pressure samples are clipped.
The scalar compression integral is conserved by scaling chord pressures
by chord area / developed area before clipping to the thermal footprint.
The background acts over developed area. The transfer is one-way and
piecewise constant in time. It carries neither shear heating nor
displacement feedback. Check contact_coverage for source step and patch.

采用同一参考系，A 侧各面及顶点顺序和绕向须一致。选择顶点采样或
interior_level=0，按原刚度与有效间隙逐片恢复带符号压力，保留开闭边界。
先按弦面与展开面面积比换算，再裁剪至热接触区，使标量压力积分守恒。
背景热导按展开面积计算。各段单向传递，不含摩擦热和位移反馈。
contact_coverage 记录来源步和接触区。

Synthetic tilted support / 合成倾斜支承。A 2 µrad tilt after opening
leaves half the sector active (1 m²). Compression is sin(0.5) N and
conductance 4 sin(0.5) W/K for both sampling rules.
抬离后转动 2 µrad，两种采样均得 1 m² 受压，压力积分约 0.479426 N，
热导约 1.917702 W/K。

## Thermal expansion feedback / 热变形压力反馈

~~~python
out = quadratic_heat.feedback(thermal, structure, patch, steps, vertex_indices,
    frame="bench", slope_W_m2K_Pa=0.1, tolerance_K=1e-7, relaxation=1.)
~~~

Use a transient quadratic_heat.solve input with one nonmatching contact.
Omit h_W_m2K and loads. Give a P1 surface_contact structure without
delta_K, a single frictionless patch and one absolute mechanical step per
interval. Map each structural vertex to the matching thermal vertex by
index, preserving the exact coordinates and side A connectivity. Use
the same stress-free reference_K. Expansion uses vertex temperatures
only. Mid-edge values participate in conduction and storage.

Each trial solves mechanics anew, transfers signed pressure and solves
heat from the previous accepted field. Stop on maximum absolute vertex
temperature mismatch. Reduce relaxation for oscillation. Inspect
history entries for mechanical_delta_K, mechanical fields, mismatch_K,
coupling_iterations and both temperature arrays. Pressure source step
is local to each single-step solve. Fixed geometry, affine cells and
fixed pairings. Check for multiple equilibria separately.

瞬态温场仅设一个非匹配接触，省去给定热导和分步热载。结构为单个无摩擦
一次接触区，按结构顶点顺序给热网格下标，坐标和 A 面连接须一致。
每段给绝对力学输入，按顶点温度相对共同参考温度求热胀，压力回传后从
上一接受温场重算本段，以映射顶点最大温差判停。边中点参与传热与储热。
压力来源步号为段内单次求解编号。仍为固定配对和仿射体，未保证解唯一。

test_expanding_support uses 3 W/m³ and 5 J/(m³ K) on a synthetic sector.
With expansion disabled it heats by 1.2 K in 2 s with zero transfer.
At 1 µm/(m K), heat flow rises from 0.102125 to 0.337362 W. The test
also compares integrated pressure with the mechanical reaction.
合成扇区关闭热胀后两秒升温 1.2 K，接触热流为零。开启热胀后两步传热
0.102125、0.337362 W，另核对机械反力与传热侧压力积分。

## Two curved elastic bodies / 双侧曲边热弹性

```python
# With tests on PYTHONPATH, or supply your own mesh and load schedule.
from test_cylindrical_heat import Curved
from os_physics import curved_contact
job = Curved().case()
for level in (0, 1):
    r = curved_contact.solve(**job, interior_level=level)
    print(r["trace_mismatch_m"])
    for s in r["history"]:
        print(s["contact_W"], s["contact_couple_N_m"], s["imbalance_W"])
```

Use outward faces and other as above with separate vertices. All lengths in m.
Contact edge midpoints are projected onto the cylinder. Other edges stay
straight. Geometry, displacement and temperature share quadratic tetrahedra.
Nodes are vertices then lexicographically sorted edges (mid_edges).
fixed lists zero-based xyz degrees, three per node, held at zero. Restrain
each body even when open. Use constant isotropic materials as shown in
Curved.case. Each step accepts full nodal loads_N (N×3), cell generation_W_m3
or a scalar, uniform gap_m and preload_Pa. Defaults are zero. Exterior
surfaces are insulated. Thermal expansion uses reference_K.

On each developed overlap triangle, subdivide into 4**interior_level
triangles with three samples each. Evaluate compressive pressure as the
positive part of preload plus stiffness times outward relative approach
minus stiffness times gap. Apply opposing nodal forces by transpose and
the same sampled pressure to the conductance law. Solve static equilibrium
to tolerance_N and repeat the backward Euler step until all nodal changes
from the mechanical trial meet tolerance_K. Friction defaults to zero. No remapping.
Volume quadrature uses volume_order Gauss points per axis (≥5). Positive
Jacobian checks at vertices and quadrature sites cannot certify the interior.

The traces agree in the ideal chart. Their physical interpolants can differ.
Check maximum sampled separation trace_mismatch_m and artificial net
contact_couple_N_m about the reference geometry. Refine angular meshes
as well as integration. At level zero the coarse synthetic example gives
0.096863 and 0.340953 W from A to B with 16.2 mm mismatch at radius 2 m.
These values demonstrate coupling only.

两体分别约束，即使开离仍须稳定。接触边中点投影到圆柱，其余边保持直线，
几何、位移与温度共用二次四面体。先列顶点，再按边下标字典序列中点。
fixed 按每点 xyz 零基自由度固定为零。常物性见 Curved.case。各步给全节点
三分量力、各单元或统一体热源、统一间隙与预压，缺省为零。外表面绝热。
按展开交叠三角逐级四分，每子片三点取预压加刚度乘相对法向趋近量减间隙
对应的压力，截去负值，同点回传两体载荷与热导。先按力残差判平衡，再按
全部节点温差判反馈。后退欧拉，每次从上一接受场重算。默认无摩擦、固定配对。
体积分每轴至少五点，仅检查顶点和积分点雅可比行列式。展开配准不保证
两侧多项式位置相同。检查最大采样错距及由此产生的净接触力偶，另需加密
周向网格。粗例半径 2 m 时错距 16.2 mm，传热结果仅说明耦合流程。

## Multiple patches and exterior baths / 多接触区与外热浴

```python
job = Curved().split()  # synthetic fixture in tests/test_cylindrical_heat.py
job["baths"] = [dict(faces=[[4, 0, 1]], h_W_m2K=2., bath_K=[310., 290.])]
job["steps"] = [dict(preload_Pa=[1., 2.]), dict(preload_Pa=1., gap_m=[0., 1e-5])]
for s in curved_contact.solve(**job)["history"]:
    print(s["contacts"], s["bath_W"], s["imbalance_W"])
```

Append dictionaries to additional_contacts, each with faces, other, cylinder,
kn_Pa_m, slope_W_m2K_Pa and optional background_W_m2K and overlap_m2.
Each exterior triangle can occur only once across all contacts and baths.
Shared contact edges must project consistently. Gap and preload are either
uniform or ordered by contact, original first. contact_samples gives lengths
in the concatenated sample arrays. Each step reports individual contacts
and totals, including the algebraic sum of A-to-B flows. Baths use constant
positive h, a constant or per-interval temperature and P2 surface area
quadrature at volume_order. Positive bath_W leaves the solids. Unspecified
exteriors remain insulated. The synthetic two-zone case heats then cools,
with bath powers −12.553669 and +14.975498 W as the second zone opens.

在 additional_contacts 中逐项给出 faces、other、cylinder、kn_Pa_m、
slope_W_m2K_Pa，可选 background_W_m2K 和 overlap_m2。各外三角面在
接触与热浴中只能使用一次，共边投影须一致。间隙和预压可统一或逐区给出，
原接触居首。contact_samples 给出拼接采样数组的各段长度。各步输出分区和
汇总值，传热按各区 A 到 B 代数相加。热浴系数为正常数，浴温统一或逐段给，
按 volume_order 对二次曲面求积。bath_W 正值表示流出实体，未指定外表绝热。
合成双区算例先升温后降温，第二接触区开离，热浴功率 −12.553669、+14.975498 W。

## Common rigid motion / 共同刚体运动

Use `curved_contact.solve(**job, common_point=True)` for infinitesimal
rotation consistency across mismatched traces. Supply absolute step
`fixed_m` in the order of unique fixed degrees of freedom (default zero).
Both P2 displacements are advanced to their physical midpoint using each
parent's affine corner displacement gradient. Transposing this corrected
jump for reactions transfers moments to the parent nodes too. The thermal
traces and trace_mismatch_m remain unchanged. The default False reproduces
the original uncorrected results. Check mesh sensitivity, particularly for
thin parents. The correction neither tracks finite rotations nor changes
registration.

In test_common_rotation, adding a common translation and (1, −2, 3) µrad
rotation at the restraints under 2 Pa preload changed the synthetic signed
pressure by at most 0.044834 Pa before correction and about 1.2e−13 Pa after.

各步 fixed_m 按唯一固定自由度顺序给绝对位移，缺省为零。common_point=True
用两侧母单元角点的仿射位移梯度，将二次位移分别延拓到两采样位置的中点。
对修正后跳量取转置传力，也将力矩传回母单元节点。热迹线和原始错距不变。
默认 False 复现旧结果。仅适用小转角与固定配准，薄单元尤其要核对网格敏感性。
合成例预压 2 Pa，支承共同平移并转动 (1, −2, 3) µrad，带符号压力最大变化
从 0.044834 Pa 降至约 1.2e−13 Pa。

## Sliding heat / 滑动回热

`curved_contact.solve(**job, common_point=True, mu=.5, kt_Pa_m=1e9, heat_fraction_a=.3)`
sets the first interface. Set these options independently on additional
contacts. For positive mu give positive tangential stiffness. The trial
shear on B adds stiffness times the tangential A-minus-B motion since
the last accepted step, starting from zero displacement and shear.
Project onto the disk of radius mu times compressive pressure. Only the
plastic increment slip_m generates heat at the end traction. A gets
heat_fraction_a (default half), B gets the rest. Check input_W +
friction_W against storage_W + sum(bath_W). force_on_a_N includes
shear. Opening resets the spring without converting its stored energy
to heat. Fixed pairs, small slip and endpoint states only. Split intervals
at contact changes and reversals. Check time resolution.

上述选项仅设置首区，各追加区独立给定。摩擦系数为正时需正切向刚度。
从零位移和零剪力开始，B 侧试剪应力以上一接受步为基准，叠加刚度乘 A 相对
B 的切向位移增量，再投影至半径为摩擦系数乘压应力的圆盘。仅塑性滑距
slip_m 按步末摩擦力回热，A 分得 heat_fraction_a（默认一半），其余给 B。
核对体热源加摩擦热与储热加各浴散热，A 合力含剪力。开离清空弹簧，不把
残余弹性能计入热。仅适用固定配对、小滑移、步末状态，应在开闭和换向处
分步并检验时间分辨率。

Synthetic test_friction_cycle / 合成测试：1 m², 2 kPa, axial positions
0.5 → 2 → −1 µm give B shear 500 → 1000 → −1000 Pa and heat 0 → 1 → 1 mJ.
Opening then closing in place resets shear. 轴向往返后原位开闭，剪力归零。

## Imported quadratic geometry / 导入二次几何

Supply `curved_edges=[dict(edge=[4, 0], point_m=[x, y, z]), ...]` to
curved_contact.solve. Give the absolute midside node in the model frame,
once per edge in either orientation. All incident cells and baths share
it. Omitted noncontact edges are straight. Supplied contact nodes must
agree with the projected cylindrical midpoint within tolerance_m, and
the projection takes precedence there. For height graphs see below. In test_imported_edges a synthetic 0.15 m radial
bow removes 0.05 m² from a 1 m² planar triangle, reducing bath
conductance from 2 to 1.9 W/K as predicted by the quadratic edge integral.

curved_edges 按无向顶点对逐条给出模型坐标系内的边中节点绝对位置，
邻接单元及热浴共用，未指定的非接触边保持直线。接触边须在 tolerance_m
内符合圆柱投影，采用投影值。高度图接触见下文。合成平面三角形一边径向弯入
0.15 m，面积由 1 减为 0.95 m²，热浴热导由 2 降至 1.9 W/K，符合解析积分。

## Contact spring work / 接触弹簧做功

Read `row["energy"]` and each `row["contacts"][i]["energy"]` in joules.
Normal spring energy integrates p²/(2 kn) with clipped pressure p.
normal_work_J uses end pressure times the change in signed pressure / kn,
including preload and gap commands. Shear work uses end shear times
the tangential jump increment. For either spring, work equals the change
in stored energy plus the time discretization defect. For shear add
friction_J and shear_reset_J to that sum. Only friction_J heats the solids.
Initial displacements, commands and springs are zero. This ledger covers
the interface, excluding bulk and fixture work.

每步及各区 energy 以焦耳计。法向储能积分正压平方除以两倍刚度，做功取
步末正压乘带符号压力增量除以刚度，包含预压和间隙的指令变化。切向做功
取步末剪力与相对切向位移增量内积。做功等于储能增量加时间离散差额，
切向还需加滑动热及开离清零的能量。仅滑动热回传温场。初始位移、指令、
弹簧储能均为零。仅核算界面，不含体内与夹具做功。

Synthetic test_spring_work / 合成测试。Over 1 m², 2 µm travel in 0.25 s
gives 2 mJ shear work, 0.5 mJ stored, 1 mJ heat and 0.5 mJ defect.
开离清零 0.5 mJ，未再计热。

## Switching inside a step / 步内开闭

`curved_contact.solve(**job, max_step_s=.5, event_refinements=4)` first
divides each command interval uniformly into steps of at most 0.5 s.
Whenever a sampled pressure changes between positive and nonpositive,
discard the trial and solve both halves in order, up to four bisections
per base step. Either option can be used alone. Defaults disable both.
Mechanical loads, prescribed motion, gap and preload interpolate linearly
from zero at the initial time through the commanded endpoints. Bath
temperatures and generation remain constant per command interval.

Each history row is an accepted substep. Use zero-based interval to match
commands, and start_s and time_s for integration. opening_samples and
closing_samples give zero-based indices into signed_Pa. Initial pressure
is assumed zero. These brackets indicate discrete state changes and may
miss switches with equal endpoint states. Refine max_step_s independently
to check slip, thermal history and energy defects. Unresolved coupled
trials still raise an error. Pairing remains fixed.

上述选项先将每个指令区间等分为不超过 0.5 秒的小步。采样压力在正与非正间
切换时，丢弃试算结果，依次重算前后半步，每个小步最多二分四层。两项可
独立使用，默认均关闭。力、约束位移、间隙及预压从初值零起，依各端点指令
线性插值。热浴与体热源在原指令区间内保持常值。

history 每行对应一个接受子步，interval 为原指令零基下标，用 start_s 至
time_s 积分。opening_samples 和 closing_samples 是 signed_Pa 的零基下标。
初始压力取零。两端状态相同时可能漏检，须另行缩短基础步核对滑移、热历程
及能量差额。耦合未解仍报错，接触配对保持固定。

Synthetic test_switch_refinement / 合成测试。A −2 → +2 → −2 kPa ramp
at 1, 2, 3 s brackets closure and opening at 1.5 and 2.5 s within
31.25 ms. 重放显式子步核对温度、剪力与回热，拒绝步不重复计入。

## Nonmatching height graphs / 非匹配高度图接触

```python
from runpy import run_path
from os_physics import curved_contact
job = run_path("tests/test_graph_contact.py")["saddle"]()
r = curved_contact.solve(**job)
print(r["area_m2"], r["history"][0]["force_on_a_N"], r["history"][0]["contact_W"])
```

Set cylinder=None and graph_axis to a unit vector in the assembly frame.
An additional contact can supply its own graph_axis and omit cylinder.
Supply absolute curved_edges points on both sides. Contact midside nodes
can depart from the chord midpoint only along graph_axis. Omitted points
keep the midpoint. Each outward triangulation must project without folds
or duplicate coverage onto the plane normal to that axis. For partial
coverage give overlap_m2 in the projected plane. A quadratic Bernstein
control bound on the mismatch over every clipped triangle must fit
tolerance_m. This conservative check can reject a close fit. Use gap_m
for a clearance command. Pairing stays fixed during the solve.

A-side P2 tangents give the outward normal and surface area correction
for both sides. Increase interior_level for curved area and heat flux.
In the synthetic example, two opposite diagonals cover the unit square
at z = 0.1x + 0.2xy in metres. Fully restrained at 2 kPa, the integral
of pressure times (0.1+0.2y, 0.2x, −1) gives (400, 200, −2000) N.
A 1 W source heats A for 1 s. Levels 0, 2 and 3 transfer 0.3512503,
0.3513602 and 0.3513606 W to B. Check B storage by integrating its
temperature independently. This tests fixed geometry and time step only.

主接触取 cylinder=None，graph_axis 为装配系单位向量，附加接触可以各选
高度轴并省略 cylinder。两侧用 curved_edges 给绝对边中点，只许沿高度轴
偏离弦中点，省略则保持弦中点。外向三角面在垂直于高度轴的平面内投影须
无折叠、无重复覆盖。局部配对的 overlap_m2 指投影面积。逐裁剪三角形用
二次 Bernstein 控制点估计两侧几何差上界，超过 tolerance_m 则拒绝，
保守检查可能误拒，指令间隙用 gap_m。求解期间配对不变，法线与两侧积分
面积取 A 侧二次曲面切向量计算，实际曲面面积由 area_m2 返回。

合成双曲抛物面采用相反对角线，单位方形投影上的全约束合力为
(400, 200, −2000) N，二级积分面积约 1.02786442 m²。首秒输入 1 W，
向 B 传热约 0.3513602 W，与独立积分 B 体储热率一致。只核对给定几何
和时间步，未验证大滑移或几何随动。

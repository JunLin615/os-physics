# A warm joint that can open / 可开合的热预紧装配

```sh
os-physics --example mesh_contact > mount.json
os-physics --run-example mesh_contact --fields interfaces/0/history/3/a,response/steps/5/on_base_N_s,detector/exposures/0/reading_rad
```

Use [mesh_pulse](mesh_project.md) for bonded shared nodes. Here each body
has independent nodes even at identical coordinates. In mount use
[import_contact](hot_modes.md) inputs. Give a local MSH with length_m
and optional placement, or native nodes_m, tetrahedra, cell_regions and
named exterior faces in the common frame, all zero based. The same native
format with frame also works in follower_solid geometry. Its current-surface
search is separate from this small-motion fixed material pairing.

Select a zero-based transient stage. The static solution balances the
original forces and tightening. Each segment supplies **additional** face
loads in N, **total** heaters in W, optional base_m_s2 and angular_rad_s2
about pivot_m. Retain the preload restraints, baths and ties. Heater and
force totals use area weights unless face_weights are specified. Use
constant material properties and positive planar overlap. Fixed temperatures,
cavities and nonlinear thermal laws cannot be passed to this pulse.
The pulse starts at zero elapsed time with zero velocity.

共节点粘结用 mesh_pulse。这里各体节点独立，坐标可以重合。mount 沿用
import_contact，支持带尺度和放置的 MSH，也可给公共坐标系下的米制节点、
四面体、单元材料名和命名外表面，均从零编号。同一原生格式加 frame 可用在
follower_solid 的当前面搜索；本入口限小运动、固定材料配对、正面积平面交叠。
选择从零编号的瞬态预紧步，保留约束、热浴、连接件及已平衡的力。
每段 loads 为增量牛顿，heaters 为该段总瓦数，默认按面积分配。基座给线加速度
及绕 pivot_m 的角加速度。脉冲从零时刻、零速度开始。限常物性，无定温、
腔体或非线性热物性。

```python
from os_physics import examples, solve, solid_pulse
job = examples.load("mesh_contact")
result = solve(job)
pulse = result["pulse"].copy()
steps = pulse.pop("segments")
a = solid_pulse.solve(**pulse, segments=steps[:3])
b = solid_pulse.solve(**pulse, segments=steps[3:], restart=a["restart"])
assert b["steps"] == result["response"]["steps"][3:]
```

Each interface uses the sample_indices of response.steps[].stops.
Both sides report endpoint contact traction, adjacent cell stress, total
relative and inertial displacement including preload, and absolute acceleration.
conducted_in_J is signed into that body. slip_heat_J is half the physical
sliding dissipation on each side. Numerical shear loss stays separate.
on_base_N_s is the incremental impulse on the base. Choose near and far
from mount.observations. The fixed beam sees the full inertial displacement
once. Inspect residual_m and relative pose in inertial_observations.
For continuation supply response.restart with new named segments and
restrict any exposure to that interval. Reusing pulse directly avoids
recomputing the preload.

接口按 sample_indices 对应 stops 积分点，逐侧给末态牵引、相邻单元应力、
含预紧的相对及惯性位移、绝对加速度。conducted_in_J 流入为正，滑移热各半，
剪切离散损失单列。on_base_N_s 是基座增量冲量。近远测区引用 observations，
固定束只叠加一次惯性运动。姿态、相对运动和残差见 inertial_observations。
传 response.restart 和后续命名段可续算，曝光窗须位于续算区间。直接用
pulse 可省去预紧复算。

Synthetic 11 µs exposure / 合成曝光约 (−17.95, 96.16) µrad.
The open fourth segment conducts 0.200 µJ via background conductance.
With zero background the same interval is insulated. Reclosure slip heat
remains step sensitive [#2921](https://github.com/JunLin615/os-physics/issues/2921).
第四段完全开离后背景传热约 0.200 微焦耳，去掉背景后为零。复接触滑移热
尚未收敛。These are sampled numerical results / 仅为采样数值结果。

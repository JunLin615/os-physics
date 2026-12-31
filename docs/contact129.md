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

## Continue after a partner change / 换伴后保留各体

```sh
python - <<'PY'
import json
from os_physics import examples
j = examples.load("analysis/follower_slip")
j["steps"] = j["steps"][:2]
j["coupled_pulse"] = dict(rho_kg_m3={k:2700 for k in j["bodies"]},
    segments=[dict(dt_s=1e-6), dict(dt_s=1e-6,
        loads=[dict(face=["shoe","z-"], force_N=[100,0,0])])])
json.dump(j,open("paired.json","w"))
PY
os-physics --analysis follower_solid paired.json --fields pulse | python -c 'import json,sys; json.dump(json.load(sys.stdin)["pulse"],sys.stdout)' > coupled.json
os-physics --analysis solid_pulse coupled.json --fields steps/1/slip_J,steps/1/on_base_N_s
```

Use coupled_pulse instead of release to retain all bodies. Include optional
viscous_s by body, sparse_modes and named observations as above. Final rigid
placement moves the reference mesh. Elastic offsets and stress rotate once.
The stopped bases keep their final poses. Give incremental mechanical forces
and total heating. Initial temperatures carry over, thermostats disconnect.
Each cell expands from its own handoff temperature. All sites must have a
partner. The projection, normal and area freeze for the pulse. Use only for
small motion that preserves the partner and projected triangle. Contact can
open or reclose. Constant contact conductance scales with closed time,
and pressure conductance with mean pressure. Active elastic shear and
heat fractions carry over. Pulse opening resets shear, without follower
reentry memory or wear evolution. In Python, call
`mesh_contact.traces(pulse, j["pairs"], response)` to sample the participating
pairs. Side a is the source. In this synthetic pulse, 30% of 144.50 nJ
sliding heat returns to the shoe.

选 coupled_pulse 保留全部实体，与单体 release 互斥。可按体设 viscous_s，
可给 sparse_modes 和命名观测。末次放置变换参考网格，弹性位移和应力只旋转
一次。各体保留末态位姿，载荷给增量，热源给总量，撤去恒温器。各单元从
交接温度起算热应变。所有积分点须有伙伴，脉冲内冻结投影、法向和面积，
仅适用于不换伴且投影不跨三角面的微动。允许开合，常热导按闭合时长计，
压力项按平均压力计。保留活动剪力和热分配，开离清零剪力，不续算重入记忆
或磨损。traces 返回参与配对的两侧场，a 为源侧。合成脉冲约 144.50 纳焦
滑移热中 30% 回到滑块。

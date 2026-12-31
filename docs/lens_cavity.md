# Finite mirror returns / 有限次外部反射

Extend the [single reflection](lens.md) setup as follows.

在已有镜片算例配置外部平面镜，可单独设置镜面反射次数和内部反射阶数。

```python
from os_physics import examples, solve, instrument
case = examples.load("lens_clamp")
case.pop("stress_optic")
case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0, gravity_m_s2=[0.,0.,0.])
case["refraction"] = dict(
    source="synthetic", index=1.5, reflections=True,
    origins_m=[[.002,.001,-.001]], directions=[[0,0,1]],
    return_plane_z_m=-.001, transmission_plane_z_m=.01, return_orders=2,
    external_mirror=True, mirror_bounces=3, mirror_radius_m=.008, max_visits=39,
    path_optic=dict(wavelength_m=500e-9, coefficient_per_Pa=0., max_difference_Pa=1.e6))
ref = solve(case)["refraction"]
out = instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]],
                                include_returns=True)
print(len(out["reentry_indices"]), out["incident_W"], out["incoherent_W"])
```

The ideal conducting plane at transmission_plane_z_m has an optional
circular radius about x=y=0. Defaults are infinite radius and one bounce.
Inspect mirror_action at each plane arrival. Escaped rays miss the mirror,
truncated rays would continue beyond mirror_bounces, and reflected rays
feed the next generation. These intermediate powers are never extra outputs.
Every return undergoes a fresh solid trace. The default max_visits=4096
bounds mirror launches per original ray per geometry and wavelength. Exceeding
it raises an error. For N internal orders allow up to (N+1)^b visits at
generation b and sum over generations.

Use include_returns=True for interference with the lens-only returns.
Provide spatial modes in arrival list order for separated parallel rays.
Each reentry_indices list contains the visit orders followed by the upstream
arrival index. A one-element list identifies a lens-only path. Visits are
breadth first, ordered by initial transmission then successive downstream
return indices. The example has 39 visits, 117 external and three lens-only
arrivals. Vary both truncations independently. Finite coherent sums can
exceed incident power. The default mirror is lossless. This model excludes
aperture diffraction and infinite resonator convergence.

可选的圆形理想导体镜以 x=y=0 为中心，默认无限大、反射一次。
镜面到达记录 mirror_action 分别标出越界逸出 escaped、次数截断 truncated
和进入下一轮的 reflected。中间功率不能另算输出。每次反射后重新追迹实体。
每条入射线在每个几何和波长下默认最多访问镜面 4096 次，超额报错。
内部 N 阶时，第 b 轮至多 (N+1)^b 次，预算需按各轮求和。

include_returns=True 时先列原镜片回程，再按反射轮次、初透射阶和后续
下游返回阶依次列出各次上游到达，分离的平行光束按此顺序给出空间模式。
reentry_indices 在每条访问 orders 后追加上游到达阶，单元素指镜片自身回程。
例中 39 次镜面反射产生 117 路外腔返回，加镜片自身 3 路。分别改变两种
截断检查收敛，有限项相干和可能超过入射功率。默认镜面无损。未计孔径衍射
或无限腔收敛。合成平板正入射由 test_mirror_reentry 对照几何级数，
同时检查偏轴逸出和非整周期光程。

## Mirror heat and directional power / 镜面吸热与方向功率

```python
case["refraction"]["mirror_absorptance"] = .36
ref = solve(case)["refraction"]
for coherent in (False, True):
    budget = instrument.lens_cavity(ref, 0, power_W=1., coherent=coherent,
                                    jones_xyz=[[1,0],[0,0],[0,0]])
    print(budget["absorbed_W"], budget["upstream"]["power_W"], budget["residual_W"])
    print(budget["reflected"]["flux_xyz_W"])
```

Use a constant opaque mirror absorptance A in [0,1] across wavelengths.
Each reflection multiplies the ideal conductor field by sqrt(1−A).
A=1 terminates an intercepted path with mirror_action absorbed.
The incident port includes only actual interactions. Read point_m and
absorbed_W in its rays for point heat loads. No spot area or temperature
is inferred. The reflected port reports the new launches, including
those subsequently missing the lens. Each flux_xyz_W sums ray power
times propagation unit vector in the trace frame. These vectors describe
direction in W. Use scalar power_W for energy accounting.

The residual subtracts upstream power (including prompt returns), escaped
power, truncated arrivals before the next interaction and mirror heat
from launch power. It includes missing internal orders and uncollected
light. Inspect the trace for misses and stops. Default accounting adds
powers. Coherent accounting sums fields within each port, requiring
coincident parallel arrivals. Its signed residual diagnoses finite sums,
with no interference between the retained and discarded orders included
in the balance. For the synthetic example above, heat and upstream
power are 0.349473 and 0.650417 W by power addition, or 0.360138 and
0.640676 W with coherent residual −0.000814 W. The lossless coherent
upstream result remains 1.001024 W at 1 W input.

不透光镜的吸收率 A 在各波长相同，范围 0 到 1。理想导体反射场每次乘
sqrt(1−A)，全吸收时标记 absorbed 并停止。incident 只含实际参与作用的
到达，在 rays 读取 point_m 和 absorbed_W 作为点热源，光斑面积与温度
须另给模型。reflected 包括反射后错过镜片的光。flux_xyz_W 为各路功率
乘追迹坐标系单位传播向量之和，单位 W。收支用标量 power_W。

residual_W 从入射扣除含原镜片返回的 upstream、逸出 escaped、下次
作用前截断的 truncated 与镜面吸热。缺失内反射阶和未收集光都可能影响
差额，脱靶和遮挡见追迹。默认加功率，相干模式要求同一端口各路重合且
平行，端口内叠加场，收支不含保留项与舍弃项间干涉。上述合成算例吸热
与上游功率分别为 0.349473 和 0.650417 W，相干时为 0.360138 和
0.640676 W，差额 −0.000814 W。无损镜相干回程仍为 1.001024 W，
超过 1 W 入射。

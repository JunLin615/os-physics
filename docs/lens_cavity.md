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
exceed incident power. This model excludes aperture diffraction, thermal
absorption in the mirror and infinite resonator convergence.

可选的圆形理想导体镜以 x=y=0 为中心，默认无限大、反射一次。
镜面到达记录 mirror_action 分别标出越界逸出 escaped、次数截断 truncated
和进入下一轮的 reflected。中间功率不能另算输出。每次反射后重新追迹实体。
每条入射线在每个几何和波长下默认最多访问镜面 4096 次，超额报错。
内部 N 阶时，第 b 轮至多 (N+1)^b 次，预算需按各轮求和。

include_returns=True 时先列原镜片回程，再按反射轮次、初透射阶和后续
下游返回阶依次列出各次上游到达，分离的平行光束按此顺序给出空间模式。
reentry_indices 在每条访问 orders 后追加上游到达阶，单元素指镜片自身回程。
例中 39 次镜面反射产生 117 路外腔返回，加镜片自身 3 路。分别改变两种
截断检查收敛，有限项相干和可能超过入射功率。未计孔径衍射、反射镜
吸热或无限腔收敛。合成平板正入射由 test_mirror_reentry 对照几何级数，
同时检查偏轴逸出和非整周期光程。

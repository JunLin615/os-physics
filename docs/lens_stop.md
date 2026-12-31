# Coupled interception / 镜座步内光热重追

After a local installation run this synthetic case. A fixed +z ray at
the rim of a hexagonal barrel hits the contact side in step one and
misses in step two. Only the selected surface is visible to this source.

本地安装后可运行以下合成算例。六边形背筒边缘处有一条沿 +z 的固定光线，
第一步命中接触侧，第二步脱离。此热源只看见选中的面。

```python
from math import sqrt
from os_physics import examples, solve

job = examples.load("lens_seat")
job.update(shape=[3,6,1], seat_bands=2, order=2)
job["refraction"]["quadratic"] = True
job["seat"]["moves_m"] = [[5e-6,0,1e-6], [-5e-6,0,1e-6]]
job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
    radial_bands=1, sector_splits=1, capacity_J_m3K=2e6, initial_K=300.,
    conductance_W_m2K=500., material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
stage = dict(source="synthetic", pitch_m=[.0002,.0002], pixel_W=[[[.4]]])
beam = dict(stage=stage, port=0, frame="cell", geometry="coupled",
            origin_m=[.0149-.001/sqrt(3),.0009,-.01],
            targets=dict(barrel_contact=.75), max_hits=2)
job["thermal"].update(order=2, times_s=[0,1,3], sources=dict(beam=dict(solid_stop=beam)))
result = solve(job)
for row in result["contact"]["history"]:
    stop = row["solid_stops"]["beam"]
    print(row["time_s"], sum(stop["absorbed_W"]), stop["escaped_W"],
          stop["unresolved_W"], row["imbalance_J"], len(row["mismatch_K"]))
```

Each thermal iteration intersects the current P2 displacement trace using
vertices and edge midpoints and reflects about the local tangent plane.
The accepted end geometry sets the power for the whole backward Euler
interval. The two intervals absorb 0.3 and 0 W, respectively, giving 0.3 J
in the field store audit. A constant reference-area flux per hit triangle
loads its three edge midpoints equally. Friction heat remains separate.

每轮热迭代按当前二阶位移的顶点和边中点求曲面交点，按局部切平面反射。
后向欧拉整段采用收敛的步末状态，吸收功率依次为 0.3 和 0 W，场存档核账
合计 0.3 J。每片按参考面积均布热流，等效热载荷由三个边中点平分。
摩擦热单列。

For standalone instrument.solid_stop pass displacement_m, mid_edges and
mid_displacement_m together. Use small deformations and transverse rays.
Projection must be contractive for every candidate face. A ray cannot
immediately return to the same face. No diffraction or swept crossing
time is modeled. Refine time steps and pixel sampling at edges, where
a switching hit may prevent thermal convergence. See tests/test_lens_stop.py
for a polynomial height and reflection check.

独立调用 instrument.solid_stop 时同时给 displacement_m、mid_edges 和
mid_displacement_m。限小变形和非掠射，所有候选片投影都需满足收缩条件。
不处理同片连续反射、衍射或步内扫过的精确时刻。边缘命中切换可能使热迭代
不收敛，应细化时间和像素采样。tests/test_lens_stop.py 含多项式高度与
反射方向解析对照。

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
Projection must be contractive on faces other than the last hit. For
that face, expand the P2 patch at the reflection, cancel the launch
root and solve a cubic for the direction in material coordinates.
Compare the nearest forward return with other hits. This assumes
isolated transverse roots. Avoid near tangencies and coincident edges.
In tests/test_lens_stop.py a synthetic parabolic mirror takes a ray
from x=0.7 to x=0.2 m on one face, absorbing 1.5 of 2 W. Adding a
tilted collector intercepts it first at x=0.425 m.

独立调用 instrument.solid_stop 时同时给 displacement_m、mid_edges 和
mid_displacement_m。限小变形、非掠射与孤立根，避免共边命中。除上次命中
片外，候选片投影均需满足收缩条件。在上次交点展开二阶曲面，消去起点根，
解材料坐标方向的三次方程，将最近前向回交与其他片命中比较。
tests/test_lens_stop.py 的合成抛物面中，光从 x=0.7 m 反射至同片
x=0.2 m，2 W 中吸收 1.5 W。加入倾斜接收面后先在 x=0.425 m 截获。

## Edge refinement / 边缘分步

Continue the example above with a different final position.

接上例，改变末位置并指定二分轮数。

```python
job["seat"]["moves_m"][1][0] = -3e-6
job["thermal"]["stop_refinements"] = 2
result = solve(job)
print(result["case"]["metadata"]["stop_refinement"])
print([row["time_s"] for row in result["optical_history"]])
```

A change in any sampled ray's face sequence between solved endpoints
bisects the interval. Each round interpolates support translations,
small rotations and prescribed displacements linearly, then replays
the full contact and heat history. Here the final clock is 0, 1, 2,
2.5, 3 s. The exit lies in the remaining sampled bracket [2,2.5] s.
Backward Euler deposits 0.6 J of beam energy, excluding slip. The
resolved case stores the final steps for direct replay. This cannot
detect crossings before the first solved pose or excursions between
identical endpoint paths. Supply intermediate commands for those.
Refine pixels and times independently. No diffraction or exact event
time is modeled. Each coarse solve must itself converge.

任一采样光线在相邻已解时刻的命中片序列改变时二分该段。每轮线性插值
支座平移、小转角和指定位移，并重算整段接触和热历史。上例最终时钟为
0、1、2、2.5、3 s，脱离区间缩至 [2,2.5] s。后向欧拉光束输入 0.6 J，
滑功另计。解析后的工况保留最终子步，可直接复算。首个已解姿态前的扫过、
两端路径相同的中途穿越需手动加点。应独立细化像素和时间，未模拟衍射
或精确事件时刻。粗步本身也需收敛。

## Hidden interception / 两端未命中的扫过

Use `thermal.stop_sweep_s` to cap the time spacing **between supplied
poses** even when both ray paths are empty. This inserts equally spaced
commands before solving. Combine with optional `stop_refinements` for
subsequent path-change bisections. Continue the first example as follows.

即使两端光路都没有命中，`thermal.stop_sweep_s` 也会限制**相邻给定姿态之间**
的时间间隔。求解前均分插入指令，之后可用 `stop_refinements` 二分路径变化
区间。接第一个算例运行以下代码。

```python
beam["origin_m"] = [.014899, -.0000997, -.01]
job["seat"]["moves_m"] = [[0., -6e-6, 1e-6], [0., 6e-6, 1e-6]]
job["thermal"].update(stop_sweep_s=1., stop_refinements=1)
result = solve(job)
audit = result["case"]["metadata"]["stop_refinement"]
print(audit["sweep_s"], audit["remaining_brackets_s"], audit["energy"]["beam"])
```

A corner crosses the beam. Both 1 and 3 s miss. The 2 s probe hits,
leaving brackets [1.5,2] and [2,2.5] s after bisection. Only the final
history contributes to the ledger. Of 1.2 J incident, 0.15 J heats
the barrel, 1.05 J escapes and 0 J is unresolved. This is a synthetic
backward Euler estimate. Choose a sweep spacing shorter than the
shortest excursion of interest and check by reducing it. Events wholly
between samples can still be missed. There is no pose at the initial
time, so the first interval is unchanged.

背筒一角扫过光束，1 和 3 s 均未命中，2 s 命中。二分后剩余区间为
[1.5,2]、[2,2.5] s。仅最终历史记账。入射 1.2 J 中背筒吸收 0.15 J，
逸出 1.05 J，未决 0 J。这是合成算例的后向欧拉估计。采样间隔应短于
所关心的最短事件，并减小间隔复核。采样之间仍可能漏检。初始时刻
没有给定姿态，第一段保持原样。

## First command / 首段指令

For a fresh run starting with zero prescribed translation and rotation
of all supports, opt into `thermal.stop_from_zero` with `stop_sweep_s`.
The first interval is then subdivided on the same spacing rule.
The zero pose supplies interpolation data only. No initial static
equilibrium or heat load is solved there. The interval up to the first
sample still uses its end state. Excluded for remesh continuations.

若所有支承均从零平移和零转角开始，可在新算例中同时启用
`thermal.stop_from_zero` 和 `stop_sweep_s`，首段就会按同一间隔规则分步。
零位只作为插值起点，未在初始时刻求静平衡或热载荷。第一采样点之前
仍用该点的步末状态。重划网格续算时不可启用。

```python
beam["origin_m"] = [.014899, -.0000959, -.01]
job["seat"]["moves_m"] = [[0., 8e-6, 2e-6]]
job["thermal"].pop("stop_refinements", None)
job["thermal"].update(times_s=[0,1], stop_sweep_s=.25, stop_from_zero=True)
result = solve(job)
print(result["case"]["metadata"]["stop_refinement"]["energy"]["beam"])
```

Only the 0.5 s sample hits, depositing 0.075 J in this synthetic case.
该合成算例仅 0.5 s 采样点命中，吸收 0.075 J。

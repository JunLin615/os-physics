# Shared pump and finite return tank / 共享泵与有限热容回流箱

A pump feeds two parallel channels with a 1:2 flow split. Each branch uses
a different wall. The tank cools even during the two seconds with the pump
off. All inputs below are synthetic.

共享泵驱动两条并联流路，分流比为 1:2，各支路接不同壁面。停泵两秒期间回流箱
仍向冷浴放热。以下输入均为合成数据。

```python
from os_physics import examples, hydraulic

job = examples.load("analysis/layer_contact")
branches = [
    dict(a=a, b=b, segments=[dict(face=[wall, 0, "all"], h_W_m2K=800.,
                                   initial_K=t, capacity_J_K=.4)])
    for a, b, wall, t in [("tank", "split", "base", 300.),
                          ("split", "tank", "cap", 307.),
                          ("split", "tank", "pad", 297.)]]
branches[0]["pump"] = dict(head_Pa=[200., 0., 0., 200.], curve_Pa_s2_m6=0.)
laws = [dict(seed_K=300., temperature_K=[280., 320.],
             resistance_Pa_s_m3=[r, r]) for r in (1e9, 3e9, 1.5e9)]
result = hydraulic.couple(
    job, {"tank": {"pressure_Pa": 0.}}, branches, 2e6, laws,
    return_tanks={"tank": dict(initial_K=301., capacity_J_K=2.,
                               bath_K=291., conductance_W_K=.2)},
    tolerance_K=1e-9)
print(result["hydraulic"]["flow_m3_s"])
for step in result["return_tanks"]["tank"]:
    print(step["return_K"], step["supply_K"], step["imbalance_J"])
```

Place tanks at any branch nodes in a closed component with one gauge port. Omit both bath
parameters for an insulated tank. The four basic tank inputs are constant and
positive. By default mixing is instantaneous, with no stratification, hydraulic storage
or external makeup. For each backward Euler step the tank update satisfies

闭合回路仅设一个压力参考点，可在任意支路节点设置回流箱。绝热箱同时省略冷浴
温度与热导。四个基本参数均为正常数。默认假设瞬间完全混合，无分层、水力蓄积或外部
补液。后向欧拉更新满足

```text
C (T - T_old) / dt = sum_i cv |q_i| (T_out,i - T) - UA (T - T_bath)
```

Only incoming flows contribute to the sum, including reversed branches.
The mixed return temperature is null at rest. With travel, the tank advances
on every geometry substep and pump command boundary. The maximum temperature
mismatch includes the tank update target_K and actual supply_K used by the
wall solve. Check the tank imbalance_J separately from the layer ledger.
For slow convergence try smaller time steps or more iterations. No independent
pump or temperature measurements were used.

仅计入实际回流，包括反向流动的支路。停流时混合回温为 null。运动时按几何
子步与泵指令边界更新。温度最大偏差包含回流箱更新值 target_K 与壁面求解实际
采用的供液温度 supply_K 之差。箱体 imbalance_J 与壁面热账分别检查。收敛慢时
可缩短时间步或增加迭代次数。未使用独立泵或温度实测数据。

## Two tanks in one reversing loop / 同一换向回路内的双箱

Continue the example above. Add an insulated tank at the split, leaving
its pressure free. Orient all branches from tank to split and drive the
parallel pair in the third interval. The zero-based `return_branches`
list tracks each tank's active feeds. Each step lasts one second here.

接上例。分流点增加绝热箱，由水力平衡求该点压力。所有支路正向均改为从
tank 到 split，第三段由两条并联支路驱动。`return_branches` 列出各箱
实际流入的支路编号，从零计。此例每步一秒。

```python
for branch in branches[1:]:
    branch.update(a="tank", b="split",
                  pump=dict(head_Pa=[0., 0., 200., 0.], curve_Pa_s2_m6=0.))
tanks = dict(tank=dict(initial_K=301., capacity_J_K=2.,
                       bath_K=291., conductance_W_K=.2),
             split=dict(initial_K=295., capacity_J_K=.75))
loop = hydraulic.couple(job, {"tank": {"pressure_Pa": 0.}}, branches,
                        2e6, laws, return_tanks=tanks, tolerance_K=1e-9)
for i, row in enumerate(loop["layer"]["result"]["history"]):
    hot, cold = [loop["return_tanks"][name][i] for name in ("tank", "split")]
    heat_J = sum(s["heat_out_W"] for s in row["coolant_streams"]) * 1.
    residual_J = heat_J - hot["storage_J"] - cold["storage_J"] - hot["bath_out_J"]
    print(hot["return_branches"], cold["return_branches"],
          hot["supply_K"], cold["supply_K"], residual_J)
```

The insulated tank stays at 296.054627 K during the stop and receives
branches 1 and 2 after reversal. With the inputs above the maximum
absolute difference between channel heat gain and both tanks' storage
plus bath loss was 2.73e-11 J rounded up.

停泵时绝热箱保持在 296.054627 K，换向后由支路 1 和 2 供液。
上述算例中，流道净增热量与双箱储热加冷浴散热之差的绝对值最大为
2.73e-11 J（向上取整）。

## Layered tanks and balanced makeup / 分层与等量补排液

Continue the reversing loop. The second tank now has three layers and a
cold feed opposing circulation across its last interface. The first tank
remains well mixed and receives warm makeup. Each feed displaces an equal
volume of fluid with the same volumetric heat capacity.

沿用双箱换向回路。第二箱改为三层，冷补液在最后一个层间界面与循环流反向。
第一箱保持完全混合并补充温液。每次补液都排出等体积、体积热容相同的流体。

```python
tanks["split"] = dict(
    layers=[dict(initial_K=t, capacity_J_K=1.) for t in (295., 300., 305.)],
    axial_W_K=[.1, .2], makeup=dict(inlet_layer=2, bleed_layer=1,
                                   flow_m3_s=1.5e-7, temperature_K=290.))
tanks["tank"]["makeup"] = dict(flow_m3_s=5e-8, temperature_K=308.)
run = hydraulic.couple(job, {"tank": {"pressure_Pa": 0.}}, branches,
                       2e6, laws, return_tanks=tanks, tolerance_K=1e-9)
for i, row in enumerate(run["layer"]["result"]["history"]):
    a, b = [run["return_tanks"][name][i] for name in ("tank", "split")]
    net_J = sum(s["heat_out_W"] for s in row["coolant_streams"]) * 1.
    residual_J = net_J - sum(r["storage_J"] + r["bath_out_J"] - r["makeup_gain_J"]
                             for r in (a, b))
    print(b["layer_K"], b["interface_m3_s"], residual_J)
```

Use two or more ordered mixed layers, each with the basic tank parameters
and its own optional bath. Adjacent conductance `axial_W_K` defaults to
zero. Supply a nonnegative scalar or one value per interface. The common
`return_layer` and `supply_layer` default to first and last even on reversal.
Makeup `inlet_layer` and `bleed_layer` default to those same indices (zero
based). Specify nonnegative `flow_m3_s` and positive `temperature_K` as
constants or per pump interval (`flow_times_s`, otherwise thermal stages).
Zero flow suspends replacement. These externally imposed flows affect
thermal storage and temperature feedback without adding hydraulic head.

各层分别采用基本箱参数，可独立接冷浴。至少两层，相邻层间热导
`axial_W_K` 默认为零，可给非负标量或逐界面指定。回流和供液分别默认在首层和
末层，换向时位置不变，使用 `return_layer` 与 `supply_layer` 指定。补液和排液
位置 `inlet_layer`、`bleed_layer` 默认与上述两项相同，从零编号。
非负流量和正温度可给常数或按泵指令区间指定（未给 `flow_times_s` 时用热阶段）。
流量为零时暂停补液。外部补排影响储热和温度反馈，不引入额外压头。

For each interface, sum the signed volume flows crossing it before
upwinding. Positive `interface_m3_s` points to the next layer. The last
interface above carries −5e−8 m³/s while circulating and −1.5e−7 m³/s at
pump stop. Solve advection and conduction together by backward Euler.
All layers enter convergence. `makeup_gain_J` equals `makeup_m3` times
volumetric heat capacity times inlet minus bleed temperature. Add it to
`return_gain_J` in the tank balance. This example leaves level tracking and buoyancy off.

各界面先合并有符号体积流量，再按净流向取上游温度，正值指向下一层。上例末界面
循环时为 −5e−8 m³/s，停泵时为 −1.5e−7 m³/s。用后向欧拉联立求解平流和导热，
全部层温参与收敛判断。补液体积乘体积热容再乘补、排液温差得到
`makeup_gain_J`，与 `return_gain_J` 一同计入箱体热账。本例未启用液位跟踪和浮力混合。

## Filling, draining and buoyancy / 液位蓄积与浮力混合

Run after the first example, with the pump stopped. This synthetic tank
fills through its bottom, then drains there. Its free surface rises from
15 to 20 mm and falls back to 15 mm. The 313 K feed overturns the three
layers to (300 + 301 + 302 + 313) / 4 = 304 K.

接第一例，将泵停下。合成箱从底部补液再由底部排出，液面从 15 mm 上升到
20 mm 再回到 15 mm。313 K 补液引发三层混合，得到 304 K。

```python
branches[0]["pump"]["head_Pa"] = 0.
store = dict(
    area_m2=1e-4, buoyancy=True,
    layers=[dict(initial_K=t, capacity_J_K=1.) for t in (300., 301., 302.)],
    makeup=dict(flow_m3_s=[5e-7, 0., 0., 0.], temperature_K=313.,
                bleed_layer=0, bleed_m3_s=[0., 5e-7, 0., 0.]))
run = hydraulic.couple(job, {"tank": {"pressure_Pa": 0.}}, branches,
                       2e6, laws, return_tanks={"tank": store}, tolerance_K=1e-9)
for r in run["return_tanks"]["tank"]:
    print(r["level_m"], r["layer_K"], r["buoyancy_J"], r["imbalance_J"])
```

Give constant horizontal `area_m2` to enable independent nonnegative
`makeup.bleed_m3_s` on the same clock as makeup (default equal flow).
Use liquid capacities only, with initial volume C/cv. The last layer stores
all net inflow, including in a single mixed tank. Read `layer_m3`,
`level_m` from the bottom and `bleed_m3` each step. By default the model rejects
top layer exhaustion. By default overflow and pressure head feedback are off.
Bath conductance stays constant. Circulating branches still balance at the node.
Using 0 K as energy reference, storage is Δ(cv V T) and makeup gain is
cv (V_in T_in − V_bleed T_bleed), in J.

给定恒定水平截面积 `area_m2` 后可独立指定非负排量 `makeup.bleed_m3_s`，
与补液共用时钟，默认等量。各层热容只含液体，初始体积为 C/cv，顶层承担全部
净流入，单层混合箱也适用。每步读各层体积 `layer_m3`、距底液位 `level_m`
及排出量 `bleed_m3`。默认顶层排空时报错。溢流和液位压头反馈默认关闭，冷浴热导不变，
节点循环支路仍流量平衡。以 0 K 为参考，储热为 Δ(cv V T)，补排净输入
为 cv (补液量 × 补液温度 − 排液量 × 排液温度)，单位均为 J。

For liquids whose density decreases with temperature, order layers bottom
to top and set `buoyancy=True` for instantaneous convective adjustment.
Each implicit step pools hotter lower neighbours with cooler upper ones,
sums their balances and re-solves until stable. Pools reset each step.
`buoyancy_J` reports additional upward heat per interface at the target
solution (5 and 2 J on filling above). This closure resolves neither
mixing time nor jets. Here density affects only the stability criterion.

若密度随温度升高而下降，按自下而上顺序给层，并设 `buoyancy=True`。
每个隐式步把下热上冷的相邻层合并，合计热账后重解至稳定。下一步重新分层判断。
`buoyancy_J` 为目标解各界面额外向上传热量，上例补液时为 5、2 J。假定瞬间
调整，未解析混合时间或射流，此例中密度仅用于稳定性判定。

## Finite pressure boundaries and overflow / 有限液量压力边界与溢流

Use the first example's job, first branch and first resistance law. Two
synthetic columns initially stand at 20 and 10 mm. Pressurizing the
second surface reverses the flow. Its overflow at 10.5 mm limits the
first rise. The base pressure difference in step one is
100 − 5 − 1e8 q Pa, giving q = 95/1.1e9 m³/s. Of this first second's
transfer, 5e−8 m³ stays and the rest spills.

沿用首例工况、第一支路和第一条阻力律。两合成液柱起始高 20 和 10 mm。
第二箱液面加压后换向，溢流口将首步液位限制在 10.5 mm。首步底部压差为
100 − 5 − 1e8 q Pa，所以 q = 95/1.1e9 m³/s。第一秒流入量中
5e−8 m³ 留在箱中，余量溢出。

```python
link = branches[0].copy()
link.pop("pump")
ports = dict(tank=dict(pressure_Pa=0.), split=dict(pressure_Pa=[0., 200., 0., 0.]))
tanks = {name: dict(area_m2=1e-4, gravity_m_s2=10.,
                    density=dict(temperature_K=[280., 320.], kg_m3=[1000., 1000.]),
                    initial_K=t, capacity_J_K=c)
         for name, t, c in (("tank", 310., 4.), ("split", 295., 2.))}
tanks["split"]["overflow_m"] = .0105
run = hydraulic.couple(job, ports, [link], 2e6, laws[:1],
                       return_tanks=tanks, tolerance_K=1e-9)
for j, q in enumerate(run["hydraulic"]["flow_m3_s"][0]):
    a, b = [run["return_tanks"][n][j] for n in ("tank", "split")]
    channel = run["layer"]["summary"][j]["coolant_streams"][0]
    print(q, b["level_m"], b["overflow_m3"],
          channel["heat_out_W"]*1. - a["storage_J"] - b["storage_J"] - b["overflow_out_J"])
```

Set positive `gravity_m_s2`, `area_m2` and `density` on each hydrostatic
tank and give a pressure-only port at its node. The imposed pressure acts
at the surface. Reported port pressure includes `hydrostatic_Pa` =
g Σ ρᵢ Vᵢ / A. By default all bases are at the datum. Thermal return and draw layers
represent internal routing at a single bottom manifold. Other reservoirs
may have prescribed pressure and temperature. Omit any extra gauge in this
component. A single tank alone in a balanced loop changes the pressure
reference without driving circulation.

每个静压箱给正值 `gravity_m_s2`、`area_m2` 和密度表 `density`，
并在该节点设置仅给压力的端口。给定值作用于液面，输出端口压力包含
`hydrostatic_Pa` = g Σ ρᵢ Vᵢ / A。默认箱底均在基准面，回流和供液层代表单一
底部总管内的热流分配。其他储液边界可指定压力和温度。本连通分量不再另加
参考压力点。单箱平衡回路只改变压力基准，不能单靠液位驱动循环。

At each thermal iteration solve end-of-step volume and branch flows together,
including inertia and pump curves. Positive `net_supply_m3_s` drains the
tank. `return_gain_J` includes incoming minus outgoing channel enthalpy
at the actual unequal rates. Optional `overflow_m` works with any level
model, even without gravity. It removes excess volume at the implicit top
temperature. Subtract `overflow_out_J` separately from the heat balance.
By default the rim is an ideal limit with no discharge delay or substep onset search.

每次热迭代联立求步末体积与支路流量，计入惯性和泵曲线。
`net_supply_m3_s` 正值为流出，`return_gain_J` 按实际不等流量计
流道回流焓减供液焓。任何液位模型都可设 `overflow_m`，超量按步末
顶层温度溢出，热账另扣 `overflow_out_J`。溢流口默认为理想限高，无流出
延迟，未在步内搜索首次溢流时刻。

Use positive piecewise-linear density samples in kg/m³ covering all layer
temperatures, including intermediate iterates. With `buoyancy=True` mix
when density increases upward, even for a nonmonotonic table. The density
law affects stability and pressure only. Volume and volumetric heat capacity
are conserved under mixing. There is no thermal dilation or gravitational
work term in the thermal ledger.

正密度表按温度分段线性插值，单位 kg/m³，须覆盖各层及迭代温度。
启用 `buoyancy=True` 后若密度向上增加即混合，可用非单调表。
密度律只影响稳定判定和静压。混合保持体积及体积热容，不计液体热膨胀，
热账不含重力功。

## Vertical lines and finite discharge / 高差与有限溢流

Continue the two-column example. Both bottom lines connect to a common
datum. Set signed base elevations in metres (positive upward) and prescribe
each vertical line's mean density. The pressure at the datum equals surface
pressure plus the liquid column term plus `elevation_head_Pa` =
g × line density × base elevation. Keep any imposed reservoir pressures at
this same datum. The connecting line has no separate thermal storage.

接双液柱例。底部引流管通向同一基准面，给各箱底高程（米，向上为正）
和各自竖管的平均密度。基准面压力为液面压力加箱内静压，再加
`elevation_head_Pa`（重力加速度 × 竖管密度 × 箱底高程）。其他储液
边界也在该基准面给压力。竖管不另计储热。

```python
tanks["tank"].update(base_m=.002, line_density_kg_m3=1000.)
tanks["split"].update(base_m=-.001, line_density_kg_m3=1000.,
                      overflow_m2_s=1e-4)
run = hydraulic.couple(job, ports, [link], 2e6, laws[:1],
                       return_tanks=tanks, tolerance_K=1e-9)
for row in run["return_tanks"]["split"]:
    print(row["surface_m"], row["overflow_m3"], row["imbalance_J"])
```

With a positive coefficient `overflow_m2_s` the outlet discharges at
that coefficient times max(level_m − overflow_m, 0), evaluated implicitly.
The level may start or end above the outlet. Place it in the top layer.
This linear model assumes unlimited freeboard and no backpressure.
For one-second steps half the excess remains here. The first flow is
127.5 / 1.15e9 m³/s, then reversal stops the spill.

设正系数 `overflow_m2_s` 后，流出量率为系数乘步末液位高于溢流口的
部分。初末液位均可高于溢流口。口位应在顶层。此线性模型不限制上方
余高，不计背压。本例一步一秒，超量留下一半，首步流量为
127.5 / 1.15e9 m³/s，次步反向后停止溢流。

## Crossing layer boundaries / 液位跨层与复浸

Opt in with `expose_layers=True` in a layered tank with `area_m2`.
Continue the first example with the pump off. Only 2.5 mm of liquid
remains after the first step. Refill restores all three layers.

带截面积的分层箱设 `expose_layers=True` 后可跨层排液和补液。接首例并停泵。
首步液深降至 2.5 mm，补液后恢复三层。

```python
branches[0]["pump"]["head_Pa"] = 0.
store = dict(area_m2=1e-4, expose_layers=True,
             layers=[dict(initial_K=t, capacity_J_K=1.) for t in (290., 300., 310.)],
             makeup=dict(flow_m3_s=[0., 0., 1.25e-6, 0.], inlet_layer=2,
                         temperature_K=304., bleed_m3_s=[1.25e-6, 0., 0., 0.]))
run = hydraulic.couple(job, {"tank": {"pressure_Pa": 0.}}, branches,
                       2e6, laws, return_tanks={"tank": store}, tolerance_K=1e-9)
for row in run["return_tanks"]["tank"]:
    print(row["surface_layer"], row["layer_K"], row["imbalance_J"])
```

Layer boundaries stay fixed. Each step routes ports above the liquid to the
last wet layer (`surface_layer`, zero based). This assumes floating pickups.
Mix the full contents of newly dry cells into that layer before evaluating
withdrawals. Dry temperatures and densities are null, their bath and axial
conductances vanish, and `interface_m3_s` includes volume swept downward.
Rewetting fills from the specified inflows with no residual heat in dry
cells. The example gives [300, null, null] K then [302, 304, 304] K on refill.
Use smaller intervals to resolve crossing times. Empty tanks and air
entrainment remain unsupported.

层间边界固定。高于液面的端口随液面移至最高有液层（`surface_layer`，从零
计），假定浮动取液。新露出层的全部余液先混入该层再计算排液。干层温度、
密度为 null，停用其冷浴和轴向热导，`interface_m3_s` 含向下转移的液量。
复浸时干层无余热，按实际流入补液。本例露层后为 [300, null, null] K，
回填后为 [302, 304, 304] K。缩短时间步可细查跨层时刻。暂不支持整箱
排空和吸入空气。

## Fixed pickup and automatic cutoff / 固定取液口与停泵联锁

Use the first example with a constant 200 Pa head command. This separate
mode inserts layer, pickup and bleed crossings into the coupled time grid.
It applies to a balanced loop with one gauge, no inertia and no hydrostatic
model for this tank. Give heights above the bottom in metres.
The tank may be mixed or layered. Layer exposure is automatic. Omit
`supply_layer` and `bleed_layer`. A port on a layer boundary draws from above.

沿用首例，将泵指令设为恒定 200 Pa。此模式将跨层、供液口及排液口事件插入
耦合时间网格。适用单压力参考点、无惯性的平衡回路，此箱不设静压。
高度从箱底起算，单位米。可用混合箱或分层箱，自动处理露层。省略
`supply_layer` 与 `bleed_layer`。恰在层间边界的端口从上层取液。

```python
branches[0]["pump"]["head_Pa"] = 200.
store = dict(area_m2=1e-4, pickup_m=.0075,
             layers=[dict(initial_K=t, capacity_J_K=1.) for t in (290., 300., 310.)],
             makeup=dict(flow_m3_s=[0., 0., 2e-6, 0.], bleed_m3_s=[2e-6, 2e-6, 0., 0.],
                         temperature_K=304., inlet_layer=2, bleed_m=0.))
run = hydraulic.couple(job, {"tank": {"pressure_Pa": 0.}}, branches,
                       2e6, laws, return_tanks={"tank": store}, tolerance_K=1e-9)
for t, stop, row in zip(run["times_s"][1:], run["pump_interlock"], run["return_tanks"]["tank"]):
    print(t, stop, row["level_m"], row["air_m3"], row["imbalance_J"])
```

When any fixed pickup is dry through an interval (`pickup_dry`), all pumps
drop to zero head. Idle losses still apply. The lines stay filled and
restart immediately on rewetting. The external drain at `bleed_m` (default
zero) runs independently. At its opening it draws up to the available feed.
`air_m3` is unmet suction volume at tank conditions, without gas transport
or gas heat. Empty storage has null temperatures and no bath exchange.
The synthetic example stops at 0.375 s, empties at 0.75 s and restarts at
2.375 s. The drain takes 1.5 mL liquid and 2.5 mL air.

任意固定供液口在整段露出（`pickup_dry`）时所有泵压头归零，仍有空转损耗。
管路保持充液，复浸后立即重启。外排口 `bleed_m`（默认零）独立运行，
液面停在排口时最多抽取同期补入量。`air_m3` 是箱内条件下未吸到液体的抽吸
体积，不模拟气体输运与换热。空箱温度为空，停用冷浴。合成例 0.375 秒停泵，
0.75 秒排空，2.375 秒重启，排口抽液 1.5 mL、吸气 2.5 mL。

### Overflow between pump commands / 泵指令间的溢流

With `pickup_m`, optionally set `overflow_m` and keep `bleed_m` at or below
the rim. A perfect overflow caps the liquid at the rim. For finite
`overflow_m2_s`, the excess volume X above the rim satisfies
dX/dt = fill − bleed − k X, with k = overflow_m2_s / area_m2.
This mode integrates volume analytically between crossings, even across
extra thermal samples. The heat ledger uses that interval's spill volume
and the implicit top temperature. For example, use a 1 m² tank initially
1 m deep, rim at 2 m, k = 1/s and 1 m³/s fill. The level reaches the rim
at 1 s, then wets a 2.5 m pickup at 1 + ln(2) s.

启用 `pickup_m` 后可给 `overflow_m`，要求排液口 `bleed_m` 不高于溢流口。
理想限高时多余来液直接排出。给定有限 `overflow_m2_s` 后，高于溢流口的
体积 X 满足 dX/dt = 补液流量 − 排液流量 − k X，其中 k 为泄流系数除以截面积。
事件间按解析解更新体积，含额外热采样点。溢流热量按分步溢出体积与隐式顶层
温度计算。例如截面 1 m²、初深 1 m、溢流口 2 m、k 为 1/s、补液 1 m³/s，
液面在第 1 秒到达溢流口，1 + ln(2) 秒后到达 2.5 m 供液口。

### Vented gravity drain / 通气箱重力排液

Reuse the first example's pump, branches and thermal inputs.
沿用首例的泵、支路和热输入。

```python
branches[0]["pump"]["head_Pa"] = 200.
store = dict(area_m2=1e-4, pickup_m=.0025,
             layers=[dict(initial_K=t, capacity_J_K=1.) for t in (299.,301.)],
             vented_drain=dict(effective_m2=2e-6, gravity_m_s2=8.,
                               height_m=0., roof_m=.02))
run = hydraulic.couple(job, {"tank":{"pressure_Pa":0.}}, branches, 2e6, laws,
                       return_tanks={"tank":store}, tolerance_K=1e-9)
for t,row in zip(run["times_s"][1:],run["return_tanks"]["tank"]):
    print(t,row["level_m"],row["headspace_m3"],row["outlet_end_m3_s"],row["imbalance_J"])
```

Give discharge coefficient times small opening area as effective_m2.
Both surfaces see ambient pressure. Above the opening at height_m, flow
is effective_m2 times sqrt(2 g head). The square root of head falls linearly.
Layer, pickup and outlet crossings split the solve. Thermal steps use the
actual drained volume and implicit outlet layer temperature. Fixed pickup
restrictions apply. No simultaneous makeup or overflow. Constant hydraulic
density, negligible surface speed and no gas heat or entrainment.

合成例初深 10 mm，液头平方根每秒下降 0.04 m½，1.25 秒触发停泵，
2.5 秒排空。有效面积为小孔面积乘流量系数。小孔与液面同为环境气压，
跨层、取液口及排口分步，按分步实际排液量和隐式层温计热。headspace_m3
为箱顶以下气体体积，vent_in_m3 为本步通气补入量，独立于抽吸缺液 air_m3。
沿用固定取液口限制，不同时补液或溢流。水力密度恒定，忽略液面速度、
气体换热与夹气输运。

## Sealed receiver with a moving liquid level / 密闭变液位容器

```python
from os_physics import sealed_tank
case = sealed_tank.example()
for row in sealed_tank.solve(**case)["steps"]:
    print(row["level_m"], row["gas_Pa"], row["flow_m3_s"], row["imbalance_J"])
closed = sealed_tank.solve(**dict(case, lines=[]))
```

This independent model uses **absolute pressures** everywhere. Set the rigid
roof height and initial liquid depth above the same bottom datum. The ideal
gas inventory nR equals initial pressure times headspace divided by initial
gas temperature. Its constant heat capacity is nR/(gamma−1). Give the liquid
a constant density and volumetric heat capacity. Liquid, gas and wall each
have one temperature. Give constant pair conductances in W/K. The wall
exchanges heat with a bath. bath_K, signed wall_power_W and each line's
reservoir pressure_Pa and temperature_K are scalar or per interval.

Supply zero or more lines at the bottom datum, with positive linear
resistance R, optional quadratic drag D and inertance I. Positive q enters
the receiver. The coupled solve at each endpoint satisfies

```text
p_reservoir − p_bottom = R q + D |q| q + I (q − q_old)/dt
V_liquid = V_old + dt sum(q)
p_bottom = nR T_gas / V_gas + density gravity level
```

Each pressure trial first compresses or expands the gas adiabatically,
multiplying T by (old gas volume / new gas volume)^(gamma−1). Its energy
change is gas_work_in_J. Then at fixed volume solve all three temperatures
by backward Euler with upwind enthalpy. The liquid leaves at its new mixed
temperature. Incoming temperature is the specified reservoir value.
Check pressure_error_Pa and imbalance_J separately. The latter subtracts
gas work, advected sensible heat and net wall input from total storage.
The liquid temperature reference for storage and transport is 0 K.
Hydraulic dissipation, kinetic and gravitational energies are outside
this thermal balance. No entrained gas, phase change, liquid dilation,
emptying event or wall compliance. A failed bracket or dry step requires
inspection. This model assumes a single operating point.

In the synthetic example the level rises from 100 to 107.491 mm after
1 s at 110685.38 Pa gas pressure. Flow reverses in the next second.
The time split has real error even with small balance residuals. In
tests/test_sealed_tank.py the first second with line inertia removed gives
310.429565 K by independent continuous integration. Absolute gas temperature
errors for 8, 16, 32 and 64 steps are 0.5045, 0.2589, 0.1312 and 0.0660 K.

独立模型统一用**绝对压强**。箱底为基准，给刚性箱顶高度和初始液深。
理想气体封闭，nR 为初始气压乘气腔体积除以初始气温，定容热容为
nR/(gamma−1)。液体密度和体积热容恒定，气、液、壁各自均温，
两两之间给定常热导。浴温、壁面有符号加热功率、各液路外端压强和温度
可给常数或逐段值。空列表表示封闭液路，液位不变。多支路以流入为正，
按上式联立求解阻力、惯性、静压和气压。

每个试算先按气体绝热关系计算变容功，再按新体积后向欧拉联立换热。
流出按步末混合液温，流入按外端温度。储热之和扣除气体受功、净输运
显热及壁面净输入即热账差，液体储热和输运以 0 K 为基准。另查压差残余。
不计水力耗散回热、动能与重力势能，未解夹气、相变、液体热膨胀、
排空事件和壁面柔度。假设单一工作点。合成首秒气压 110685.38 Pa，
液面升至 107.491 mm，次秒反流。去惯性后与连续积分独立核对，
首秒 8 步至 64 步气温绝对差从 0.5045 K 降至 0.0660 K，须检查时间步。

### Bottom manifold in a thermal network / 热网密闭底部总管

```sh
os-physics --analysis thermal_loop studies/sealed_loop.json --fields steps/0/cooling/sealed,steps/1/cooling/sealed
```

In thermal_loop or solid_loop add cooling.sealed using sealed_tank inputs.
Replace lines with a port name shared by any number of branches. Exclude
that name from ports. Supply absolute reservoir pressures. Reuse the circuit
source and heat_capacity_J_m3K. Schedule wall_power_W and bath_K on thermal
intervals. Each combined step solves bottom pressure against the whole
network, iterating the mixed supply temperature with the cooling controls.
The synthetic tee fills through two branches at 36.776 mL/s each, reaching
110467.94 Pa gas pressure. The second command reverses both branches.
The journal restores liquid, gas and wall states with branch inertia.

Positive sealed.flow_m3_s enters the tank, in branch_indices order. Network
totals still exclude the tank. Add the three tank storage terms to stored_J
and add external_J, gas_work_in_J separately to external input. Advective
transfer across the manifold is internal. Inspect supply_error_J (tank
discharge energy minus supplied energy), junction residuals and pressure
error. One well-mixed tank, always submerged bottom connections, no phase
change or cavitation test. Check sensitivity to steps (#2608) and scaling
(#2612). Trial states can fail material or iteration limits.

thermal_loop 和 solid_loop 可在 cooling.sealed 给密闭箱参数，用 port 替代
lines，分支共用此口，勿再列进 ports。水库给绝对压力，沿用回路来源和体积
热容，壁功率及浴温按热钟给。两钟并集逐步联解底压、全网流量和混合供温，
断点保留气液壁状态和管路惯性。合成三通每支流入 36.776 mL/s，首秒气压
110467.94 Pa，次秒均反流。按 branch_indices 顺序列流量，入箱为正。
网络总账另加气液壁储能、外热与压缩功，箱口平流属内部交换。检查供液
能差、混合残差及压力误差。限单混合箱、底口始终浸没，无相变或气蚀检查。
步长和量级问题见 #2608、#2612，试探态仍可能超物性表或不收敛。

### Sealed float valves / 密闭浮阀

Run `os-physics --analysis thermal_loop studies/level_network.json --fields steps/1/cooling/valve_steps`.
Instead of port, supply ports_m mapping each port name to its elevation
above the tank floor, plus positive reopen_m. Each port starts open above
its elevation. On descent it isolates all attached branches at that height,
in both directions. It reopens after rising by reopen_m above the port.
Maintain a pressure reference in every remaining connected component.
Use absolute piezometric pressures (static + ρgz, Pa) referenced to the floor
throughout the hydraulic network. Inspect static_Pa for actual liquid or
gas pressure at each port. A branch between two tank ports appears twice
with opposite signs in flow_m3_s.

For each crossing bracketed by the endpoints, solve again for the duration
that reaches the threshold. Advance storage, inertia and heat through the
pieces under valve_steps, which contain their own thermal and cooling rows.
The outer sealed and network rows describe the final piece. Sum tank
energy and inspect volume_error_m3 on individual pieces. Totals include
all network intervals. Restart at command/load boundaries. A closed branch
ends at zero flow and retains its thermal cells. Inertial stop losses use
the existing discrete energy ledger, without water hammer or gas uptake.
Check convergence by subdividing commands. Nonmonotonic excursions within
one step can go undetected. A trial outside the tank or material range,
or over 64 pieces, may require smaller steps. See #2608 and #2612.

用 ports_m 代替 port，按箱底标高给各浮阀高度，另给正回差 reopen_m。
初值高于阀口则开，下降到口时双向隔断，回升超过阀口一个回差再开。
隔断后各子网仍须有压力基准。全网输入输出按箱底基准用绝对测压管压力
p+ρgz，另列各口实际静压 static_Pa。跨两箱口的支路在流量中正反各列一次。
合成三通高阀 102 mm、回差 1 mm。按端点夹住的越口重新求步长，
逐段核对 valve_steps 内的箱体能量与液量残差。外层箱体为最后一段，
网络总账含所有子段。停流保留管内热容，惯性停止项按离散能量处理，
无水锤及夹气。步内折返可能漏检，试算越界或超 64 段需加密。

### Stratified receivers / 分层多气腔

Run `os-physics --analysis thermal_loop studies/chamber_loop.json --fields steps/1/cooling/sealed`.
Use cooling.sealed.tanks with common gas_K, liquid density and gravity.
Each base_m is measured from one datum. Roof, level and port heights
are relative to that base. Use absolute gas pressures and reservoir
piezometric pressures at the datum. Each receiver supplies liquid at
gas pressure plus density times gravity times absolute surface height.
The implicit solve couples levels, gas pressure and the ordinary liquid
branches. Inspect volume_error_m3, gas_error_J and supply_error_J separately.
Adjacent equal-volume layers (bottom first) exchange by mix_W_K and
implicit upwind displacement relative to moving boundaries. The layer
storage is separate from network totals. For a closed circuit sum both.

Liquid branches touching dry ports stop. Optional gas_links between two dry
ports transfer ideal gas inventory PV = nRT at conductance_m3_s times
pressure difference, positive from a to b. An empty bypass thus carries
gas only. The original thermal nodes still store heat during isolation.
Gas temperature is maintained externally. PV reports inventory, excludes
bath heat and compression work accounting. No two-phase front, entrainment,
line clearing, buoyancy sorting or water hammer. Port layers and wetness
freeze at interval entry. Refine both clocks for crossings. Keep each active
junction connected to a pressure boundary. Resume at command boundaries.

合成双箱按统一基准给底座标高，各箱顶、液位与端口高度相对自身底座。
气压取绝压，液支路按自由面总压联立，首秒 35.337 mL/s，停泵后反流
20.389 mL/s。等体积层由下往上排列，按移动层界面的相对流量隐式迎风输热，
层间另有混合热导。箱内储热与原热网分列。干口阻液，双干口可经独立
气路吸气，首秒冷箱吸入 PV 约 0.590 J。等温气体由外界维温，PV 只表存量，
未作气体功热账。阻液支路仍保留原节点热容，不解析夹气、排空前沿、
浮力翻层或水锤。端口干湿和所属层按步首采样，须加密检查。

### Switch a gas bypass to liquid / 气路转液路再恢复

```python
from os_physics import examples, lens_cooling
job = examples.load("analysis/chamber_loop")
s = job["cooling"]["sealed"]
s.update(reopen_m=.0005,event_scans=2)
s["tanks"]["warm"]["ports_m"]["air"] = .102
s["tanks"]["cold"]["ports_m"].update(vent=.02,v2=.15)
s["gas_links"][0]["a"] = "v2"
for step in lens_cooling.thermal_loop(**job)["steps"]:
    for p in step["cooling"]["valve_steps"]:
        a = p["cooling"]["sealed"]
        print(p["end_s"],a["changed_ports"],a["gas_transfer_PV_J"])
```

With positive reopen_m, open to liquid on rising through port height
plus that band. Stop liquid when falling to port height. Gas links need
both floats in the dry state, including inside the hysteresis band.
Use event_scans (default one) probes over each remaining interval to find
the first bracket across tanks. Refine the minimum signed margin and
restart from each accepted event. Crossings within 1e−11 times each roof
height at the event are grouped. Only the per-piece ledgers are additive.
Inspect wet during each piece and open_after for the next. Restart files
carry open_after at command boundaries. Refine scans for missed reversals
and refine time steps separately. An invalid full trial can still require
a shorter command. A missed tangency, two crossings between probes or
layer changes inside a piece remain possible.

合成双箱启用 0.5 mm 回差，暖箱升至 102.5 mm 时转为液路，约 0.509210 s，
降至 102 mm 恢复干气路，约 1.057646 s。气路两端均须处于干态。
event_scans 默认一次，每次对剩余区间扫描，跨箱取最早变号区间的最小余量根。
各箱按自身顶高的 1e−11 归并同时事件。逐段查看切换前后状态和热账，命令边界
可续算。双穿越、相切仍可能遗漏，段内层号保持，扫描密度与积分步长需分别检查。

### Separate gas temperatures / 多气腔功热账

```python
from os_physics import examples, lens_cooling
job = examples.load("analysis/chamber_loop")
s = job["cooling"]["sealed"]
s["gamma"] = 1.4
s["tanks"]["warm"].update(gas_K=320, gas_liquid_W_K=.1,
                          gas_bath_K=295, gas_bath_W_K=.5)
for row in lens_cooling.thermal_loop(**job)["steps"]:
    r = row["cooling"]["sealed"]
    print(r["gas_transfer_enthalpy_J"], r["tanks"]["warm"]["gas_K"])
```

Or export the example, edit cooling.sealed as above and run
`os-physics --analysis thermal_loop job.json --fields steps/0/cooling/sealed`.
Specify one ideal gas with constant heat capacity ratio gamma > 1.
The common gas_K becomes a default initial temperature. Each tank may
override it and exchange heat with the highest liquid layer or a fixed
bath via positive constant conductances. Initial inventory nR = PV/T
gives heat capacity nR/(gamma−1) at constant volume, updated with flow.

Each step first compresses the starting gas adiabatically to the final
volume, then transports gas and exchanges heat at that volume. Signed
gas_transfer_PV_J equals dt times conductance times final pressure drop.
Divide by final upstream temperature for transferred nR and multiply the
PV transfer by gamma/(gamma−1) for enthalpy. Inspect gas_inventory_error_J_K
and gas_imbalance_J per tank. To the network storage add stored_J and
gas_stored_J for each tank. Add gas_work_in_J and gas_bath_in_J to input.
Top-layer heat and gas enthalpy are internal. Sum per valve piece once.
Check step sensitivity even when all ledgers close. No recovery of line
losses, phase change or pressure wave model. The synthetic first second
transfers 1.947591 J of enthalpy from warm to cold and ends at 312.980266 K
in the warm headspace.

给全组同一种理想气体的定比热比 gamma > 1。共用 gas_K 改为默认初温，
各箱可另给初温、顶层液体热导及定温浴与热导。定容热容随存量 nR = PV/T
更新，为 nR/(gamma−1)。先按步初气量绝热压缩或膨胀至新体积，再定容
隐式输气换热。步末压差乘气导和时长为有向 PV 输运，除以步末上游气温
得 nR 输运量，PV 输运乘 gamma/(gamma−1) 得焓流积分。逐箱检查气量和
能量余差。网格储热另加各箱液体与气体储热，外输入另加气体受功和浴热。
顶层换热和箱间焓流属于内部交换。浮阀按子段累加，须另核步长误差。
无管损回热、相变或压力波。合成首秒暖箱向冷箱传焓 1.947591 J，
暖箱气温降至 312.980266 K。

### Empty and refill a metered line / 计量支路排空和再充液

```python
from os_physics import examples, lens_cooling
job = examples.load("analysis/chamber_loop")
job["network"]["times_s"] = [0,1,2,3]
job["cooling"]["branches"][0]["pump"]["head_Pa"] = [10000,0,10000]
s = job["cooling"]["sealed"]
s.update(gamma=1.4,reopen_m=.0005,priming_lines=[dict(
    pickup="tap", receiver="cold", capacity_m3=5e-7,
    fill_m3_s=2e-6, drain_m3_s=1e-6)])
s["tanks"]["warm"]["ports_m"]["tap"] = .1015
for step in lens_cooling.thermal_loop(**job)["steps"]:
    for p in step["cooling"]["valve_steps"]:
        print(p["end_s"],p["cooling"]["sealed"]["priming_lines"])
```

These are separate positive displacement lines. Keep ordinary hydraulic
branches for pressure-driven paths. Each line starts empty. While wet the
meter takes fill_m3_s from the pickup layer. Liquid reaching beyond the
line capacity enters the top layer of the receiver. When dry the feed stops
and a controlled purge sends remaining liquid to the same destination at
up to drain_m3_s. The gas space communicates freely with the receiver roof,
which supplies gas on draining and takes it back on refilling. Positive
gas_draw_m3 increases line gas volume. Receiver gas volume, work and nR
include this space. Add each line's stored_J to the liquid ledger.

Assume adequate drive head, no pump heat, one adiabatic mixed liquid volume
per line and no bubbles. Metering uses valve pieces. Filling and emptying
are capped within the piece using its implicit temperatures, without
inserting separate capacity events. Refine time steps for thermal accuracy.
At 2 s the synthetic 0.5 mL line holds 0.08221 mL. It empties before the
next pickup opening at 2.16143 s, then delivers 1.17714 mL by 3 s.

独立计量支路初始空管，湿口按指定流量吸液，充满后多余液量进入接收箱顶层。
露口后停止吸液，按给定排量上限将余液送入同一箱。管内空腔与接收箱顶部直通，
排空吸气、再充排气，gas_draw_m3 为正表示吸气。接收箱气量、气体体积和功
已含管内气相。液体热账另加各管 stored_J。假设驱动力足够、无泵热、管内液体
绝热均混，无夹气。普通压差支路仍独立。按浮阀子段内限容和隐式温度计算，
未另插满管和排空事件，须核步长。合成例两秒时余液 0.08221 毫升，
2.16143 秒再次吸液前已排空，随后至第三秒送达 1.17714 毫升。

### Pressure-driven drain and refill / 压差支路回流排空与再充

```python
import json
from os_physics import examples, lens_cooling
job = examples.load("analysis/chamber_loop")
job["network"]["times_s"] = [0,1,2,3,4]
s = job["cooling"]["sealed"]
s.update(gamma=1.4,moving_layers=True)
s["tanks"]["cold"]["ports_m"]["low"] = .0495
s["tanks"]["warm"]["ports_m"]["high"] = .14
job["cooling"]["branches"][0].update(front_m3=1e-5,
    pump=dict(head_Pa=[10000,0,0,4000],curve_Pa_s2_m6=1e9,drive_efficiency=.8))
with open("pressurefront.json","x") as file:
    json.dump(job,file)
for step in lens_cooling.thermal_loop(**job)["steps"]:
    print(step["cooling"]["sealed"]["fronts"]["0"])
```

Run `os-physics --analysis thermal_loop pressurefront.json --fields steps/3/cooling/sealed/fronts`.
Use front_m3 for the volume of a horizontal, constant-area vented line
after the flooded thermal nodes. Give a linear branch resistance, optional
pump and two distinct tanks. Keep b a dedicated dry spill port above the
liquid throughout. Its datum pressure equals receiver gas pressure plus
the hydrostatic lift to b. The receiver gas includes the unfilled line.
A dry a closes the branch. No inertance, resistance law or heat_to_segments
on this branch. The extension starts empty, mixes adiabatically, spills
excess into the top layer and drains backwards under reversed pressure.
fill_fraction is the liquid length fraction. At depletion an implicit
valve raises resistance to limit reverse volume to the initial stock.
Inspect blocked_branches for closure and fronts by string branch index.
The hydraulic resistance heat already includes throttle_J. Add stored_J
to the thermal ledger exactly once. The separate drive_input_J accounts
for electrical loss, drag, resistance, throttle and endpoint pressure and
lift work. spill_drop_J is a subsequent fall from b to the liquid surface.
Losses are external. Endpoint pressure work differs from integrated gas
boundary work. Split the latter into tank_boundary_J and line_boundary_J
on a linear volume path before gas exchange. Inspect boundary_residual_J.
With gamma this split is already included in gas_work_in_J.

Set moving_layers for all tank ports to integrate time shares as equal
volume layers pass each height along a linear level path. The same
port_layer_weights mix outlet temperature and split signed layer feeds.
Use final layer temperatures and constant flow within each valve piece.
Refine time even with closed ledgers. At 1 s steps the synthetic line
fills, drains, stays empty, then reaches 4.518 mL at 4 s. At 0.125 s
steps with commands unchanged it reaches 2.821 mL (#2684, #2608).

在常充液换热节点后接等截面水平通气管，front_m3 给总容积。支路线性阻力，
可带泵，两端分属不同箱。b 是专用干口且全程高于液面，按接收箱气压与
口高折算压头，未充管段归该箱气腔。a 露口则关断。该支路不接惯性、
变阻律或损耗回热。初始空管，绝热均混，充满后多余液体落入顶层，
反压时向 a 回流。fill_fraction 给液柱长度占比，排空步隐式节流限量。
按支路编号字符串查 fronts，关断见 blocked_branches。阻力热已含 throttle_J。
热账另加一次管内 stored_J。驱动输入按电损、泵阻、管阻、节流及步末压差功
与提升功分列，spill_drop_J 单列出流后落差，损耗不回热。步末压差功与
气体变容积分分开。换气前沿线性体积路径拆箱与管的气体受功，检查
boundary_residual_J。给 gamma 时气体受功总额已在 gas_work_in_J 内。

moving_layers 按液面线性路径求等体积分层扫过各口的时长权重，
port_layer_weights 同时用于出液混温和分层进出流。每个浮阀子段用
步末层温及恒流，热账闭合仍须细化时间。合成例 1 秒步长依次充满、
排空、止流和再充至 4.518 mL。保持指令时刻、步长改为 0.125 秒，
4 秒余液 2.821 mL，见 #2684、#2608。

### Submerged ends and trapped gas / 两端浸没与夹气

Use a sealed chamber loop with gamma. The following adds a parallel
pressure-driven line between two submerged ports. Ordinary jacket branches
still carry flow through the thermal network. All numbers are synthetic.

在带 gamma 的双箱回路中，给两个浸没口并联一条压差管。原有夹套支路仍
流经热网络，参数均为合成数据。

```python
import json
from os_physics import examples, lens_cooling
job = examples.load("analysis/chamber_loop")
c = job["cooling"]
c["branches"][0]["pump"].update(reversible=True, head_Pa=[1000,-1000])
c["sealed"].update(gamma=1.4, moving_layers=True, trapped_lines=[
    dict(capacity_m3=1e-4, elevation_m=.13, gas_K=300, gas_Pa=100000,
         gas_bath_K=310, gas_bath_W_K=.03,
         legs=[dict(port=p, liquid_m3=3e-5, reserve_m3=5e-6, temperature_K=295,
                    resistance_Pa_s_m3=4e8, gas_liquid_W_K=.1,
                    pump=dict(head_Pa=h, reversible=True, curve_Pa_s2_m6=1e11,
                              drive_efficiency=.8))
               for p,h in zip(["low","high"], [[5000,-5000],[-3000,3000]])])])
with open("pocket.json","x") as f:
    json.dump(job,f)
for step in lens_cooling.thermal_loop(**job)["steps"]:
    print(step["cooling"]["sealed"]["trapped_lines"][0])
```

Run `os-physics --analysis thermal_loop pocket.json --fields steps/0/cooling/sealed/trapped_lines`.
Keep both ports submerged throughout. Each flow q points **from its own tank
toward the pocket**. Front fractions measure distance from that end in a
horizontal, uniform bore. Use absolute gas pressures and elevation_m relative
to the tank base datum. At every trial tank head, solve for the common
pocket pressure P using constant gas inventory and the two leg equations

```text
tank_head + pump_head - P - rho*g*elevation = R*q + curve*q*abs(q) + valve_drop
gas_volume = capacity - sum(initial_liquid + q*dt)
```

A valve limits reverse flow to keep the positive reserve_m3. No gas venting,
water hammer, dissolved gas or bubble transport. The optional pump uses a
constant drag curve and drive efficiency. Opt in to signed head commands on
flow_times_s with reversible=true, also supported on ordinary hydraulic
branches. Negative drive_input_J means regeneration. Opposing pressure can
reverse a positive drive. Here the main branch starts at −4.09731 mL/s.
The pocket legs start at +8.51161 and −7.93023 mL/s, then reverse.

The gas first changes volume adiabatically, then exchanges heat implicitly
with each mixed column and an optional bath. First step gas_work_in_J and
gas_bath_in_J are 0.0587372 and 0.360337 J. Add gas_stored_J and each
column's stored_J to the chamber and network ledgers. Deduct gas work and
external bath input once. Check mechanical_residual_J separately. Drive,
drag, resistance and valve losses stay outside the thermal model.
end_work_minus_integral_J compares final pressure work with integrated
compression work and need not vanish.

To cool finite hardware, give a leg wall_node and positive wall_W_K. The
node is local to the auxiliary network (joint index auxiliary_offset plus
wall_node). The contact is iterated against the network's convection term.
Compare wall_in_J against the corresponding network heat loss and inspect
wall_coupling_error_J. This is internal exchange in the combined balance.
For example append 320, 2 and 0 to the three network arrays initial_K,
capacity_J_K and power_W, then add wall_node=3, wall_W_K=1 to the first leg.

两口须始终浸没。各液柱以本箱流向夹气为正，front_fraction 从各自管端
量起。等径水平管用统一高程基准及绝对气压。每次箱压试算联立两柱压降与
定气量方程，反向节流保留正 reserve_m3，未解排气、水锤、溶气或气泡输运。
泵阻和效率恒定，reversible=true 可按流动时钟给正负扬压，普通支路也支持。
drive_input_J 为负表示回收。正扬压也可能倒流，例中主支路首秒
−4.09731 mL/s，夹气两端 +8.51161 和 −7.93023 mL/s，下一步均换向。

夹气先等熵变容，再与均混液柱和可选热浴隐式换热。首秒受功 0.0587372 J，
浴热输入 0.360337 J。合计热账另加夹气及各柱储热，扣一次气功和外浴输入。
单查机械功余差，驱动损失、泵阻、管阻和节流不回热。步末气压功与变容积分
之差单列。液柱可用 wall_node 和 wall_W_K 接有限热容壁，节点编号从辅助网络
零号起，按换热项迭代，核对 wall_in_J、网络失热和 wall_coupling_error_J，
合账算内部交换。例中可给 initial_K、capacity_J_K、power_W 各追加 320、2、0，
首柱加 wall_node=3、wall_W_K=1。

Run `python benchmarks/trapped_line.py` for a separate symmetric fill.
A continuous DOP853 integration gives 307.02334 K at 1 s. One and eight
steps give 306.34238 and 306.94986 K. Stroke error is nonmonotone (#2698).
另一个对称充液例的独立连续积分在 1 秒得 307.02334 K，单步和八步分别
306.34238 和 306.94986 K，行程误差非单调。仍须细化时间。

### Segment a closed jacket / 闭壳夹套分段

With the checkout tests directory on PYTHONPATH, run in a fresh directory.
把检出目录的 tests 加入 PYTHONPATH，在新目录运行。

```python
import json
from os_physics import solid_loop
from test_shell_channel import bend
job = bend()
for face in job["jackets"]:
    del face["node"]
job.update(shell_segments={"base":[dict(node=i,cells=v)
                                  for i,v in enumerate([[33,32],[31],[36,41]])]})
job["network"].update(initial_K=[300]*3,capacity_J_K=[None]*3)
job["cooling"]["branches"][0]["nodes"] = [0,1,2]
with open("channel.json","x") as f:
    json.dump(job,f)
result = solid_loop.solve(**job)
print(result["jacket_audit"]["base"]["segments"])
```

Run `os-physics --analysis solid_loop channel.json --fields steps/1/cooling/shell_segments`.
For subtract_jackets="shell", assign each resolved void cell exactly once
(x fastest, before packing). Each segment must be connected through open
grid faces. Successive segments of a branch in one shell must touch through
an opening. Use a unique local branch node per segment with null capacity.
The solver integrates that segment's liquid volume, multiplies by
heat_capacity_J_m3K and clips each wall patch on both sides. Check
unassigned_m3 for sub-threshold void fractions (≤1e−12). Thin connections
and disconnected pieces within a cell require grid refinement. Only the
segmented wall path excludes zero-width upper endpoint strips (#2695).

The synthetic bend gives 6, 4, 6 J/K and wall areas 7, 4, 7 cm².
Segment rows follow actual flow order per branch. other_net_J includes
links, other sources and numerical residual after subtracting advection
and wall input from storage. The network still needs a hydraulic topology,
resistances and film data. It solves pressure-driven splits and mixing
(see test_shell_segments.test_split_and_reverse), without resolving local
velocity or deriving resistance from the shell.

subtract_jackets="shell" 下按未压缩、x 最快的格号分段，每个可分辨液格
恰分一次，段内及同壳同支路相邻段须有连通液面。段对应独立支路局部节点，
热容填 null，按液体体积乘体积热容计算。壁面双侧切格，低于或等于
1e−12 的液体份额见 unassigned_m3。薄连接及格内多片需加密。仅分段壁路径
排除上端点零宽碎片。合成 L 弯热容 6、4、6 J/K，壁面 7、4、7 cm²。按实际流向
列段，other_net_J 为储热扣平流和壁热后的其他热源、热链及余差。仍须给拓扑、
阻力和膜系数，按压差分流混温，不求局部流速或由壳反算阻力。

### Purge and refill a segmented line / 分段管排气与复灌

Use the ordered segments from the bend above. With tests on PYTHONPATH,
run outside the checkout after installation.

```python
import json
from test_line_cycle import case
from os_physics import line_cycle
job = case()
with open("line.json","x") as f:
    json.dump(job,f)
for row in line_cycle.solve(**job)["steps"]:
    print(row["time_s"], row["mode"], row["mechanical_residual_J"])
```

Run `python -m os_physics.line_cycle line.json`. Each command holds absolute
head_Pa at line elevation, inlet feed_K and two wet flags for duration_s.
For a dry end give ambient_Pa. Split at prescribed port changes. The two
resistance_Pa_s_m3 entries are lumped end losses independent of fill.
Positive port volumes enter the line. With two immersed ends, purge=false
and a pocket, integrate adiabatic pV^gamma and the two pressure-driven
strokes, including independent integrated resistance power. Loss of a
submerged liquid seal stops this model. Purge or an uncovered port opens
a dedicated gas passage to ambient_Pa and ambient_K. vent_energy_in_J
is the net energy required for this ideal reset and gas exchange.
A float closes the passage when full. Through-flow then uses the sum
of resistances until a dry inlet takes in air. No tank feedback, gas
entrainment, gravity along the line, inertia or dissipation heating.

Order stations by branch position. Segment volume and wall area come
from the clipped shell. Supply separate wall capacities and initial
temperatures. Liquid plugs translate before implicit heat exchange,
assuming uniform wall area per station volume and insulated dry walls.
Refine command times for thermal splitting and to track intermediate
temperatures. The synthetic bend expels its gas at 1.661945 s, reverses,
empties at 5 s and fills again at 8 s. Expansion and refill gas work
are −0.4 and +0.4 J. These are prescribed-boundary checks. Time errors
in chamber-coupled lines (#2684, #2698) still apply there.

按支路顺序传闭壳切格所得分段，另给各壁热容和初温。每段指令给管高处绝对
压头、入口温度和两口浸没标志，露口压头等于环境压，按外给露口时刻切步。
体积以流入为正，两端集中阻力不随充液率变化。双浸没未排气时夹气绝热，
独立积分阻耗，水封失效时报错。排气或露口时专用通气道接环境温压，
vent_energy_in_J 含瞬时均压调温和换气净能量。满管浮阀关闭，按总阻力
双向流动，露口吸气后退液。先平移液塞再按段末湿壁隐式换热，段内单位
体积壁面积恒定，干壁绝热，需加密时间核对。合成 L 弯在 1.661945 秒排尽气体，
换向后第 5 秒排空，第 8 秒复满，气功 −0.4、+0.4 J。不回算箱压和液位，
忽略气泡、沿程重力、惯性和耗散回热，原密闭箱联算偏差保留。

#### Inventory-operated pickups / 按库存开闭取液口

```python
from test_line_cycle import finite
from os_physics import line_cycle
for s in line_cycle.solve(**finite())["steps"]:
    print(s["time_s"], s["wet"], s["reservoirs"], s["exchange_error_J"])
```

To determine wet states and inlet temperatures within a command, omit
wet and feed_K from every command and give two reservoirs. Supply initial
wet, temperature_K and liquid_m3. Choose separate falling expose_m3 and
rising immerse_m3 pickup trips below capacity_m3. Set volumes from the
actual tank geometry and level switches. Use regulated absolute wet
head_Pa including any static head compensation. A dry port switches to
ambient pressure. Reservoirs mix the returning plugs after each resolved
stroke. A sealed stroke splits at a flow reversal or pickup trip. Output
wet describes the preceding interval, reservoirs the end state. Check
port_in_J and reservoir_stored_J with opposite signs. Overflow or more
than 256 strokes per command stops the solve. Use shorter commands to
resolve return mixing. No headspace pressure dynamics or stratification.

In the synthetic 26 mL inventory, 1 mL/s uncovers the left pickup after
1 s, the line drains by 1 mL, refills at 2.5 s and spills until the
pickup immerses at 3.5 s. Return mixing warms the 290 K right reservoir
before it supplies the refill.

可选 reservoirs 给两箱初始 wet、温度和液量，各指令省略 wet 和 feed_K。
用实际几何把露口与再浸没液位换为 expose_m3 和 immerse_m3，后者较大，
均低于 capacity_m3。湿口压头由外部稳压并补偿静压，干口接环境。夹气段
定位换向与触发事件。每段结束将回液与箱液均混，wet 表该段状态，
reservoirs 表段末。端口入热与箱储热反号。溢流或每指令超过 256 段报错。
按时间加密复核混温，不解箱内气压与分层。合成总量 26 mL，1 秒露口，
排出 1 mL，右箱由 290 K 升温后反供，2.5 秒满管，3.5 秒左口再浸没。

#### Compliant pressure boundaries / 箱压与液柱联立

```python
from test_line_cycle import backed
from os_physics import line_cycle
for s in line_cycle.solve(**backed())["steps"]:
    print(s["pressure_budget"], s["mechanical_residual_J"])
```

Give one or both finite reservoirs gas_Pa (absolute), gas_K, area_m2
(constant), base_m relative to the line and hydro_Pa_m (density times
gravity). Use null for each such command head_Pa entry. Set optional
pump_Pa to two signed pressure increments, zero on regulated ends.
Keep each gas-backed port submerged. A regulated companion may uncover
and reimmerse. All gas spaces share gamma. Each tank gas is isolated
and adiabatic. Its instantaneous pressure follows pV^gamma with gas
volume equal to capacity_m3 minus liquid_m3. Add hydrostatic head from
the current free surface and pump pressure. Output head_Pa refers to
the start of each stroke. Check pressure_budget for integrated pump
work, gravity release and gas compression, against stroke resistance
and line gas work. No pump efficiency or gas heat exchange in this mode.

The two 40 mL headspaces in backed() exchange liquid under a 2 kPa
drive difference. The original static test at 2 s failed at 1.49154 Pa
remaining drive. Independent quadrature of total resistance divided
by instantaneous drive over swept volume gives 2 s. Retain that
transient test and hold for 6 s to check equilibrium to 0.005 Pa.
See test_line_cycle.GasBacked for a third sealed pocket, a vented
purge and a mixed regulated/adiabatic pickup transition.

一个或两个有限箱可给绝对气压、气温、恒截面积、相对管线的箱底高程
与密度乘重力加速度。对应指令 head_Pa 项填 null，pump_Pa 可给两个有符号
扬压，稳压端填零。密闭端需保持浸没，另一稳压端可露口再浸。各气腔共用
gamma，箱气按总容积扣实时液量作绝热变容，联立自由液面静压和管内压差。
输出压头为段初值，单查泵功、重力释能和箱气受功与管阻、管气功。不计泵效
和气体换热。合成两箱各有 40 mL 气体，扬压差 2 kPa，2 秒末原静平衡
判据失败，仍余 1.49154 Pa。按行程独立积分总阻力除实时压差得到 2 秒，
保留瞬态核对，另保持至 6 秒按 0.005 Pa 检查平衡。

#### Closed gas bypass and finite tank walls / 密闭气路与有限热容箱壁

With the installed package and checkout tests on PYTHONPATH, run in a fresh
directory. The command-line equivalent is
`python -m os_physics.line_cycle bypass.json`.

安装后在新目录运行，PYTHONPATH 加入检出目录下的 tests。上方命令可直接复算。

```python
import json
from os_physics import line_cycle
from test_line_gas import cycle
job = cycle()
with open("bypass.json","x") as out:
    json.dump(job,out)
for row in line_cycle.solve(**job)["steps"]:
    print(row["time_s"],row["mode"],row["gas_network"])
```

Set gas_network=true for **two** closed gas-backed tanks. Use null heads
and purge=false. Keep the ambient inputs for compatibility, with no
ambient gas exchange. A dry pickup switches off its pump and hydrostatic
head. A dedicated bypass connects its headspace directly to a partial
line's gas volume even if liquid remains in the end leg. The dry liquid
port closes until full. A full line spills to a dry receiver at its gas
pressure. Reverse suction admits gas and disconnects the liquid column
at that end. Two dry ends on a full line hold the liquid stationary.
A submerged empty leg has a nonreturn seat. No entrained gas, bubble
motion, liquid inertia, stratification or gas-path pressure loss.

Gas groups mix instantaneously, conserving total nR and internal energy
U=pV/(gamma−1). Within a stroke integrate dU=−p dV+UA(Twall−T)dt over
each connected group, redistributing by volume. Optional tank wall_K,
wall_capacity_J_K and gas_wall_W_K describe an insulated finite wall
exchanging heat only with that gas. At filling the entire pocket gas
returns to the exposed headspace. Inspect gas_network arrays in left,
right, pocket order (wall_in_J has just the two tanks, positive to gas).
stored_J includes all three gas spaces once. bypass_energy_in_J is the
line share after deducting line gas work. Check energy_error_J,
inventory_error_J_K and mechanical_residual_J separately. Liquid-wall
heat transfer still uses operator splitting. Refine time at fixed commands.

The synthetic left pickup opens at 0.0353954 s, the line refills at
0.532387 s, the pickup immerses at 0.559600 s and wall heating reverses
flow at 1.57851 s. See test_line_gas for the mirrored run, fixed-volume
two-capacity exponential, free mixing and insulated comparison.

双密闭箱设 gas_network=true，两端压头填 null，purge=false，保留环境输入但
无外部换气。露口停止本端泵与静压项，专用旁通直接连箱气和非满管气腔，
即使该侧尚有液柱。露口液路关至满管，满管可按箱气压接收溢流，反吸时
本端引气。满管两端均露则液体静止。浸没侧液柱耗尽后止回。不解夹气、
气泡、惯性、分层和气路压损。

连通瞬间按总 nR 和内能守恒均混，逐段联立压力功和箱壁换热，按体积分配。
箱可选 wall_K、wall_capacity_J_K 与 gas_wall_W_K，有限热容壁只与箱气换热。
满管时气体全回露口箱。gas_network 下三项数组依次为左箱、右箱和管气，
wall_in_J 只列两箱，以气体吸热为正。stored_J 已包含全部气体，旁通入管净能
bypass_energy_in_J 已扣气功。分查能量、气量与机械功残差。液壁换热仍分步，
须保持指令时刻加密时间。合成例 0.0353954 秒左口露出，0.532387 秒满管，
0.559600 秒再浸没，1.57851 秒箱壁加热引起倒流。另核对镜像、定容双热容
指数解、自由混合和绝热解。

#### Moving liquid heat transfer and restart / 移动液塞换热与重启

```python
from os_physics import line_cycle
from test_line_gas import cycle
opts = dict(frame="bench",source="synthetic",revision="wet1")
job = dict(cycle(),continuous_wet=True)
a = line_cycle.stream("log",job,budget=1,**opts)
b = line_cycle.stream("log",job,resume=True,**opts)
assert a["steps"]+b["steps"] == line_cycle.solve(**job)["steps"]
```

continuous_wet integrates heat along plug paths, including transit before
discharge. Invert dense volume histories for crossing times. Within each
station relax exponentially at h A/(cv V) toward its implicit end wall
temperature. Integrate over initial plug volumes split at start and end
station boundaries with eight-point Gauss quadrature. Solve all finite
walls together and retain mean temperatures per split plug. wet_m2_s
is the quadrature estimate of area integrated over time. Near zero flow
check it against geometric bounds. At full flow just before the thermal
reversal above the first station gives 0.000713069 vs 0.000713234 m² s
from full area times duration. Refine commands to check quadrature,
wall lag and return mixing (#2714). No measured coefficients here.

stream writes each completed stroke to a new journal directory including
gas state, tank inventories, ordered plugs, walls and remaining command
time. Use one writer. Keep inputs and provenance identical on resume.
budget limits new strokes and steps contains only newly completed rows.

continuous_wet 沿液塞轨迹换热，含排出前的行程。反解体积连续插值求跨段时刻，
各段按 h A/(cv V) 指数趋近隐式末壁温。按首末段界切分初始体积，以八点高斯
积分联立各段有限壁温，保留各小塞平均温度。wet_m2_s 是湿面积时积的求积值，
接近停流时需核对几何界。上述热逆转前满管首段得 0.000713069，按面积乘时长
为 0.000713234 平方米秒。须加密时间核对求积、壁温滞后及回流混温，见 #2714。
无新增实测。stream 逐行程写入气体、箱库存、有序液塞、壁温和指令剩余时间。
单写者使用新目录，恢复时维持输入和来源不变，budget 限制新增行程，steps 只含新增段。

#### A lined solid assembly / 带内衬的整机固体冷却

```python
import json
from test_lined_cycle import specimen
from os_physics import line_cycle
job = specimen()
with open("lined.json","x") as out:
    json.dump(job,out)
for r in line_cycle.solve(**job)["steps"]:
    print(r["time_s"],r["solid"]["to_liner_J"],r["solid"]["imbalance_J"])
```

With tests on PYTHONPATH inspect specimen(), or run the compiled input
with `python -m os_physics.line_cycle lined.json`. Call
`solid_loop.lined_cycle(line, bodies=..., frame=..., jackets=..., shell_segments=..., audit_m=..., interfaces=..., heaters=...)`
to generate this input. Give the line without segments. Use one closed
segmented shell with consecutive nodes from zero in path order. Use the
solid_loop geometry, constant solid properties, nonmatching interfaces
and one heater value per command. Jacket h_W_m2K now couples the solid
cell to the liner over the full area, even while dry. Give distinct
liner capacities and initial wall temperatures in the line, and line
h_W_m2K for the liquid film. Exclude liner mass from solid properties.
The sparse implicit step couples solid cells, liners and plug response.
Check liner storage plus wall_to_liquid_J against solid.to_liner_J per
station. Solid temperatures follow packed cell order in solid.bodies.
Use line_cycle.stream with the compiled frame for stroke restart.
The synthetic plate and cut base receive 180 J over 2.5 s, including
2.5 J from a heater. The final plate cell reaches 304.896642 K.
No thermal feedback into hydraulic resistance or liner axial conduction.

用上方编译接口，line 省略 segments。单一闭壳，节点从零按流向递增。沿用
solid_loop 的几何、恒物性固体与非共形界面，各指令给一次加热功率。
夹套 h_W_m2K 连接固体格心与内衬，干区仍全接触。管路另给内衬热容、
初温及液膜 h_W_m2K，内衬质量不计入固体。稀疏隐式联立固体、内衬和液塞，
逐段检查内衬储热加壁面传液热等于 solid.to_liner_J。固体温度按 solid.bodies
中的压缩格序输出。按编译坐标系用 line_cycle.stream 逐行程重启。合成板与
切格底座在 2.5 秒获得 180 J，含表面加热 2.5 J，板末格 304.896642 K。
不计内衬轴向导热与温度对流阻的反馈。

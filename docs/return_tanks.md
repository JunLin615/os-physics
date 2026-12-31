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
`level_m` from the bottom and `bleed_m3` each step. The model rejects
top layer exhaustion. There is no overflow, pressure head feedback or
change in bath conductance. Circulating branches still balance at the node.
Using 0 K as energy reference, storage is Δ(cv V T) and makeup gain is
cv (V_in T_in − V_bleed T_bleed), in J.

给定恒定水平截面积 `area_m2` 后可独立指定非负排量 `makeup.bleed_m3_s`，
与补液共用时钟，默认等量。各层热容只含液体，初始体积为 C/cv，顶层承担全部
净流入，单层混合箱也适用。每步读各层体积 `layer_m3`、距底液位 `level_m`
及排出量 `bleed_m3`。顶层排空时报错。未模拟溢流、液位压头反馈或冷浴热导
变化，节点循环支路仍流量平衡。以 0 K 为参考，储热为 Δ(cv V T)，补排净输入
为 cv (补液量 × 补液温度 − 排液量 × 排液温度)，单位均为 J。

For liquids whose density decreases with temperature, order layers bottom
to top and set `buoyancy=True` for instantaneous convective adjustment.
Each implicit step pools hotter lower neighbours with cooler upper ones,
sums their balances and re-solves until stable. Pools reset each step.
`buoyancy_J` reports additional upward heat per interface at the target
solution (5 and 2 J on filling above). This closure resolves neither
mixing time nor jets. Density affects only the stability criterion.

若密度随温度升高而下降，按自下而上顺序给层，并设 `buoyancy=True`。
每个隐式步把下热上冷的相邻层合并，合计热账后重解至稳定。下一步重新分层判断。
`buoyancy_J` 为目标解各界面额外向上传热量，上例补液时为 5、2 J。假定瞬间
调整，未解析混合时间或射流，密度仅用于稳定性判定。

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
parameters for an insulated tank. All four tank inputs are constant and
positive. Mixing is instantaneous, with no stratification, hydraulic storage
or external makeup. For each backward Euler step the tank update satisfies

闭合回路仅设一个压力参考点，可在任意支路节点设置回流箱。绝热箱同时省略冷浴
温度与热导。四个参数均为正常数。假设瞬间完全混合，无分层、水力蓄积或外部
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

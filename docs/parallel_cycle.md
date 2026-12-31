# Parallel jacket cooling / 多夹套共固体冷却

Run from an installed environment. The fixture is synthetic. / 安装后在仓外复算，试件为合成输入。

```sh
root=$PWD
cd "$(mktemp -d)"
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_parallel_cycle import pair; import json; print(json.dumps(pair()))' > pair.json
python -m os_physics.parallel_cycle pair.json > steps.json
python - <<'PY'
import json
from os_physics import parallel_cycle as pc
case = json.load(open("pair.json"))
args = dict(source="synthetic",revision="two-jackets-1")
a = pc.stream("run",case,budget=2,**args)
b = pc.stream("run",case,resume=True,**args)
rows = a["steps"]+b["steps"]
assert b["complete"] and rows == json.load(open("steps.json"))["steps"]
print(sum(r["solid"]["input_J"] for r in rows))
PY
```

Use `parallel_cycle.compile_case(lines, times_s=..., bodies=..., frame=..., jackets=...,
shell_segments=..., audit_m=..., interfaces=..., heaters=...)`. Start from
[closed gas line inputs](return_tanks.md) with gas_network enabled and omit solid and segments.
Give each independent pair of finite tanks one connected triangular shell in its own body.
Use consecutive global liner nodes in line order from zero. Connect bodies by thermal joints.
An optional axial_W_K list on each line specifies conductance between consecutive liners.
All circuits share a volumetric liquid heat capacity and final time. Solid loads follow times_s
from zero, while each pump follows its own commands. Preserve compiled ordering and geometry.

在 [密闭气路](return_tanks.md) 输入中启用 gas_network，省去 solid 和 segments，各支独立双箱、
每个切格体一个连通三角闭壳。按管路顺序从零连续编号内衬节点，固体之间由接触热阻连接。
每支可用 axial_W_K 逐对给相邻内衬轴向热导。各支液体体积热容一致、结束时间相同，
泵各有独立命令，固体按从零开始的 times_s 加载。保留编译后的排序与几何。

Call `solve(**case)` or `stream` as above. Each accepted stroke ends at the first gas,
level, flow, control or solid load event or the optional case max_step_s. The exposed pickup
uses the line gas bypass. All liner equations and solids are solved together by backward
Euler after eliminating the moving liquid temperatures. A journal commits the shared field,
columns, reservoirs, command positions and gas states together. Budget counts accepted strokes.

用 solve 或上例 stream。每步取气路、液位、流向、泵和固体加载事件中最早者，
也可在 case 内加 max_step_s 限步。露口沿用气旁路。消去移动液塞温度后联立全部内衬和固体，
后向欧拉推进。每个断点同时保存固体场、各支液柱、回箱、命令位置及气体状态，预算按整步计。

At stroke start both resistances scale by exp(log_resistance_per_K × (T − reference_K)).
Defaults are zero slope and 300 K. T is the volume mean liquid temperature in the line,
or the average tank temperature if empty. For a layered reservoir supply lower_m3 below
the exposure volume, lower_K, upper_K and the consistent mean temperature_K. Returns enter
the upper layer. The fixed-volume stirred lower pickup is replenished from above. The inlet
uses its exact stroke-average draw temperature. Optional mix_W_K relaxes the difference
after transport. Refine max_step_s for lagged resistance, inlet averaging and splitting.

每步起点取管内液体体积平均温度 T，空管取两箱均温，双端流阻乘以上式因子，默认斜率零、
参考温度 300 K。分层箱给出低于露口体积的 lower_m3、lower_K、upper_K 及一致均温 temperature_K。
上层接收回流并补给定容充分混合下层，入口采用该步抽取的解析平均温度。输运后可按 mix_W_K
衰减层间温差。用 max_step_s 加密核对流阻滞后、入口平均和分裂误差。

The synthetic pair has 144 active solid cells and six liners. Trips at about 0.034697 and
0.035395 s precede the separate pump changes at 0.45 and 0.50 s. Over 0.6 s, input is 42.6 J
and pump work is 9.238 mJ. Peak absolute thermal_error_J (source less solid, liner and liquid
storage including tanks) was 7.15e-12 J or less. Peak absolute mechanical_error_J (pump plus
gravity less resistance loss and gas and gas-wall storage) was below 5.36e-14 J.
Resistance losses leave the model. These balances do not bound time or geometry error.

合成双支 144 个固体单元、六个内衬，约 0.034697 和 0.035395 s 先后露口，0.45 和 0.50 s
分时换泵工况。0.6 s 输入 42.6 J，泵功 9.238 mJ。逐步热源减固体、内衬和全部液体储能最大绝对差
约 7.14e−12 J，泵功加重力功减阻耗、气体与气壁储能最大绝对差约 5.36e−14 J。
阻耗外排。守恒差不能代表步长和几何误差。

No common hydraulic manifold, buoyant overturning, water hammer or bubble entrainment.
Preserve #2714, #2698, #2695, #2684, #2681, #2608 and #2612.
未建公共液压集管、浮力翻层、水锤和气泡夹带。原精度问题保留。

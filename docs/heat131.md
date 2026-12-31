# Hold a mount at temperature during a pulse / 脉冲期间保留恒温面

Use a noneditable install (`uv pip install .`) outside the source tree.
仓外运行以下合成预紧装配，固定受热件的安装面并保留两条物性曲线。

~~~sh
python - <<'PY'
import json
from os_physics import examples
job = examples.load("mesh_contact")
mount = job["mount"]
mount["bodies"]["hot"]["fixed_K"] = dict(mount=310)
law = dict(reference_K=300, range_K=[290,330])
mount["thermal"].update(capacity_law=dict(pad=dict(law, slope_J_m3K2=1000)),
                        conductivity_law=dict(pad=dict(law, slope_W_mK2=.2)))
with open("held.json","x") as f:
    json.dump(job, f)
PY
os-physics held.json --fields pulse/thermal/fixed_K,response/steps/0/thermostat_out_J,response/steps/0/heat_iterations,response/steps/5/thermal_residual_J
~~~

Named paired faces carry fixed_K and both optional affine laws from the
mount. For moving followers set follower.hold_fixed=true to keep the last
step's loads[body].fixed_K (default releases thermostats). Give either
law under follower keyed by body instead of material. These follower
slopes start at pulse handoff. The static follower still uses constant
properties. Use scalar base conductivity. In exported solid_pulse thermal
data fixed_K keys are decimal node strings and law parameters are arrays
in material order. These inputs are checked on restart.

成对装配沿用预紧的恒温和可选线性温变物性。随动模式设 follower.hold_fixed
为真可延续末步各体载荷中的 fixed_K，默认断开。温变律放入 follower，
按体名给出，仅脉冲期间生效。基准热导率取标量。导出后 fixed_K 键为
节点编号字符串，物性参数按材料顺序排列。重启核对这些输入。

The split heat solve holds each prescribed end temperature exactly.
thermostat_out_J is the nodal extraction included in rejected_J.
Iterate backward Euler conduction at cell mean temperature and integrate
affine lumped capacity at each vertex using midpoint temperature.
Check heat_iterations and thermal_residual_J. Trials outside either
range or unresolved after 40 iterations (maximum change 1e-11 K)
raise errors. Affine laws require unsplit P1 temperatures. No cavity
or circulating coolant export.

分步热解在步末严格恒温，逐节点抽热为正，包含在 rejected_J 中。
后向欧拉导热按单元均温迭代，顶点集总热容按温度中点积分。核对迭代
次数和热残差。试算越界或 40 轮后最大温变仍大于 1e-11 K 时报错。
温变律要求未分裂的一次四面体温场，未导出腔体与循环冷却。

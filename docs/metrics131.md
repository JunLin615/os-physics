# Compare variable-length fields / 比较变长场与历程

Install with `uv pip install .` and run outside the checkout. This synthetic
mount compares two viscous time constants and two heater settings.
非编辑安装后在仓外运行，比较合成支承的两种黏性时间和两档加热功率。

~~~sh
python - <<'PY'
import json
from os_physics import examples
job = dict(base=examples.load("mesh_contact"),
           designs={"off":{}, "damped":{"viscous_s/pad":1e-7}},
           scenarios={"normal":{}, "warm":{"segments/0/heaters/0/power_W":8}},
           metrics=dict(
               peak=dict(path="fields/response/steps/*/temperature_K/*",
                         unit="K", reduce="max", goal="min"),
               slip=dict(path="fields/response/steps/*/slip_J",
                         unit="J", reduce="sum", min=0),
               angle=dict(path="fields/detector/exposures/*/reading_rad",
                          unit="rad", reduce="max_norm", goal="min",
                          require_true=["fields/detector/exposures/*/detected"])))
job["base"]["viscous_s"] = {"pad":0.}
with open("compare131.json","x") as f:
    json.dump(job,f)
PY
os-physics --analysis frontier compare131.json --fields frontier,designs/off/cases/normal
~~~

Use one * per nonempty list axis in a reduced metric. Choose min, max,
max_abs (magnitude), max_norm (Euclidean length of equal-width vectors),
last (one list axis), or sum (e.g. interval energies). Paths in reductions
locate the first tied extreme and its original signed sample in the full
select result. Count includes every terminal sample. This checks saved
samples only. Summing powers does not integrate time. To compare physical
probes across meshes, transfer fields to the same registered locations first.

带 reduce 的路径每个星号展开一层非空列表。可取最小、最大、最大绝对值、
等长向量最大欧氏范数、末项（只展开一层）或求和（如逐段热量）。
reductions 保留样本数，极值并列时给首个原始样本和 select 全场内路径。
只查已存样本，功率求和不能代替时间积分。跨网格比较同一测点需先做空间配准。

A missing, null or malformed sample anywhere makes that metric missing.
Optional require_true paths must all resolve to Boolean true, including every
expanded entry. Use them to gate a reading on detection or convergence.
Inspect metric_errors. The journal supports the same job, including workflow
fields. Keep guards and reductions unchanged when screening archived values.

任意样本缺失、为空或类型错误，该指标记缺测。可选 require_true 中所有路径
展开后须逐项为布尔真，适用于探测成功或收敛条件。查 metric_errors。磁盘
批算同样支持流程输出，重筛存档时须保持原判据路径与归约方法。

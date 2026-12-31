# Stops and suspended return / 阀碰停与罐悬浮回流

Extend [mobile input](flow130.md) in `coolant_waves`. Both options work
independently. Omit both to retain free travel and immediate capture of gas
by tank cushions. Values below are synthetic, in SI.
沿用 [mobile 输入](flow130.md)。两个选项可独立使用。都省略时仍是自由行程，
气泡入罐即并入气垫。以下为合成 SI 数据。

~~~python
case["cell_carrier"]["valves"][0].update(
    restitution=.5, capture_m_s=.01, position_m=.000999, speed_m_s=.1)
case["cell_carrier"]["cushion_kg"] = [1e-6, 1e-6]
case["tanks"][1]["suspended_kg"] = [1e-8, 2e-8]
~~~

## Stroke and energy / 行程与能量

Supply both restitution (0 through 1) and nonnegative capture speed
on each valve needing hard stops. Read `jacket.cell_carrier.impacts`
for time from this jacket window start, incoming and outgoing speeds,
signed impulse **on the support**, and collision heat. Reverse the speed
and scale by restitution, setting it to zero at or below the capture
threshold. A resting valve stays put under outward midpoint forcing
and releases under inward forcing. The valve's support_N_s includes held
reaction. Check piston momentum change against actuator plus pressure
impulse minus support_N_s. Heat the first pipe cell by lost piston
kinetic energy (impact_J), separate from loss_J and mixing_J. Throttle
heat_J is already in loss_J.

需碰停的阀同时给恢复系数（0 至 1）和非负捕获速度。在
`jacket.cell_carrier.impacts` 读窗内时刻、碰前后速度、**支座所受**
有向冲量和撞热。反弹速度大小为入射速率乘恢复系数，不超过捕获阈值则
置零。贴边静止时按中点合力决定保持或脱离。阀的 support_N_s 含保持反力
冲量。活塞动量增量等于执行器和压差冲量减去该项。动能损失 impact_J
加热管首格，另计于 loss_J 和 mixing_J 之外，节流 heat_J 已含于 loss_J。

Bracket on shortened implicit solves at window end and the predicted
velocity turn. Recompute donors, exchange, variable inertia and work
at each split. When split, use `cell_carrier.segments` for per-stroke
kinetic and impulse checks. Outer midpoint_m3_s and drop_Pa are time
averages, integrated fields are sums. The jacket thermal network and
acoustic coefficient update retain the original window. Reduce jacket
step for unresolved turns, changes in holding force, or multiple
reversals. The probes may miss short excursions. More than 128 strokes
per window fails explicitly.

按窗末和预测速度转向点探测，用缩短的隐式联解定位碰撞。分段重算供侧、
换热、变惯量及功。分窗时逐段动能和冲量查 `cell_carrier.segments`，
外层 midpoint_m3_s 和 drop_Pa 是时间平均，积分量为总和。夹套热网和
声学系数仍按原窗更新。短时越界可能漏检，转向、保持力改变或反复换向
需细化夹套步长。每窗超过 128 段显式报错。

## Reservoir / 储罐

Give one fixed positive cushion gas mass per tank. Both suspended
classes and the cushion share pressure and gas temperature, separate
from liquid temperature. Dispersed volume equals free gas volume
times the suspended fraction of total gas mass. Withdraw only the
well-mixed liquid and dispersed gas. Every arriving bubble remains
suspended. Check `jacket.tanks.suspended_kg` plus pipe inventory per
class. This mode omits captured_kg. No phase slip, settling, tank wall
heat or gas separation. The reversal step sensitivity in #2928 remains.

每罐给固定正气垫质量。两类悬浮气体与气垫同温同压，气温独立于液温。
总气体体积乘悬浮质量占比得气泡体积。出罐只取混匀液体和悬浮气泡，
流入气泡全部悬浮。逐类核对 `jacket.tanks.suspended_kg` 与管内质量之和，
此模式无 captured_kg。未接气液滑移、沉降、罐壁换热或分离。
保留 #2928 换向步长敏感性。

## Outside the checkout / 仓外复算

After non-editable install, set root to this checkout.
非编辑安装后将 root 指向仓库，在仓外运行。

~~~sh
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_coolant_stops import *; print(json.dumps(returning()))' > flow131.json
os-physics --analysis coolant_waves flow131.json --fields history/0/jacket/cell_carrier/impacts,history/19/jacket/tanks,history/19/jacket/transport/lines/0/final_m_s,history/19/jacket/cell_carrier/energy_error_J
python -m unittest test_coolant_stops test_coolant_mobile test_coolant_cells
~~~

First upper stop at 9.95068 µs releases 3.82472 µJ. At 1 ms face
speeds are −0.287249, −0.300246 and −0.090607 m/s. No measurements.
首次上限碰撞时刻、放热和 1 ms 三面速度见上，未用实测。

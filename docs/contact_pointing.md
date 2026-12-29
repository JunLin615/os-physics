# Thermal release and pointing · 热致分离与指向

```sh
python benchmarks/contact_pointing.py
python benchmarks/contact_pointing.py 8 | os-physics - --fields history/3/temperature_K,history/3/pressure_Pa,history/4/pressure_Pa
python -m unittest discover -s tests -p test_contact_pointing.py
```

Use the synthetic [cooling cube](surface_contact.md#transient-storage--瞬态储热)
with only node 1 free in x and temperature. Take the rotation from +z
toward +x of the line from 1 to 5 in the bench frame, A = atan2(−u, L).
This local two-point proxy includes deformation. It does not predict an
optical beam or measure rigid-body attitude.

For L = 0.01 m and ν = 0 the two incident tetrahedra have gradients
(1,0,−1)/L and (1,−1,0)/L at node 1. Its stiffness is EL/2 and thermal
force E L² α θ/12 for excess θ = T−300 K and α = 6e−5/K.
Free travel f = 1e−7 θ m meets gap g = 5e−7 m at θ = 5 K.
The spring stiffness is kn L²/3, two thirds of the structural stiffness.
Thus u = f − 0.4 max(f−g,0) and p = 6000 max(θ−5,0) Pa at that node.
With 1 J/K and conductance 1/15 + 0.01 max(θ−5,0) W/K, cooling from 310 K gives

- 1/θ = 0.7 exp(t/60) − 0.6 until t* = 60 ln(8/7) = 8.011884 s.
- θ = 5 exp(−(t−t*)/15) afterwards.

Independently solve the scalar backward Euler equation at each step,
using the positive quadratic root while closed and linear decay when open.
Compare angles in order from exact time to scalar backward Euler to the
analytical angle at the solver temperature to the angle from displacements.
Successive signed differences are time_rad, coupling_rad and equilibrium_rad.
The last includes any mechanical lag. At 4, 8, 12 and 16 s each of the last
two terms was below 7e−14 rad in magnitude. Per-step imbalance stayed below
4e−14 J. Passes count coupling iterations over the entire run.

| Δt (s) | ΔT at 8 s (K) | time at 8 s (µrad) | ΔT at 12 s (K) | time at 12 s (µrad) | passes |
|---:|---:|---:|---:|---:|---:|
| 2 | .37282 | −2.237 | .35340 | −3.534 | 52 |
| 1 | .19684 | −1.181 | .18482 | −1.848 | 87 |
| .5 | .10131 | −.608 | .09464 | −.946 | 150 |
| .25 | .05142 | −.309 | .04790 | −.479 | 262 |

Opening increases sensitivity from about 6 to 10 µrad/K. Smaller temperature
error at 12 s coincides with larger angle error. The first zero pressure
appears one step after 8 s. The reported interval brackets a discrete
state change only. This comparison isolates time error on one fixed mesh,
without validating spatial resolution, slip, thermal laws or hardware.

合成冷却立方体仅节点 1 的 x 位移和温度可变。在 bench 系取节点 1 到 5
连线由 +z 朝 +x 的转角，含局部变形，不能当作刚体姿态或实际光束读数。
两相邻单元给出刚度 EL/2、热力 E L² α θ/12，接触刚度为前者的 2/3。
温升 θ 降到 5 K 时脱开，上式给出连续时间精确解。独立后向欧拉法在闭合时
取二次方程正根，分离时用线性衰减。由精确时间解、标量后向欧拉解、求解器
温度对应的解析角度、位移读数依次作差，分出时间、耦合和力学残差（含滞后）。
四个共同采样时刻后两项分别小于 7e−14 rad，单步能量残差小于 4e−14 J。
表中列出步长、8 秒和 12 秒温差与时间离散角误差、累计耦合次数。
脱开后灵敏度绝对值从约 6 增至 10 µrad/K，因此温差减小而角误差增大。
首次零压出现在 8 秒后一时间步，区间只描述离散状态变化。固定网格研究
未验证空间误差、滑移、热接触定律或样机。

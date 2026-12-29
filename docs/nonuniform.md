# Nonuniform heater / 非均匀热源

After installation, run from the repository root / 安装后在仓库根目录运行

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/nonuniform.py
python -c 'import json; from benchmarks.nonuniform import heater; print(json.dumps(heater(8,64)))' | python -m os_physics - --fields temperature_K,residual_W
```

This synthetic verification uses an insulated 20 × 10 × 2 mm plate, initially
300 K. Coordinates start at the minimum corner of the plate frame. For
conductivity k = 8 W/(m K), volumetric heat capacity C = 2 MJ/(m³ K), and
q₀ = 10 MW/m³, solve C ∂T/∂t = k ∇²T + q₀(1 + 0.8 φ).
The heating is uniform through thickness. The cosine product has zero mean
and zero normal derivative at each wall. Substitution gives

    φ = cos(πx/Lx) cos(πy/Ly)
    λ = (k/C) [(π/Lx)² + (π/Ly)²]
    T = 300 + (q₀/C) [t + 0.8 φ (1 − exp(−λt))/λ].

Use exact cell averages for both load and reference. Each cosine at the
cell center is multiplied by sin(π/(2N))/(π/(2N)) for N cells along that axis.
For the finite-volume equations each squared wavenumber (π/L)² becomes
[2 sin(π/(2N))/h]² with h = L/N, by applying the centered second difference
to a cosine with even reflection at insulated ends. This yields a separate
exact-in-time solution on each grid without using solver matrices.

At 2 s the plate stores 8 J and the mean is 310 K. Compare maximum absolute
temperature differences over cells. Space compares discrete exact to continuum,
time compares computed to discrete exact, combined compares computed to
continuum. The first three rows use exponential integration with time error
below 1e−9 K. The rest use backward Euler.

| Grid / 网格 | Δt (s) | Space / 空间 (K) | Time / 时间 (K) | Combined / 总误差 (K) |
|---|---:|---:|---:|---:|
| 8 × 4 | 2 | 0.08008 | <1e−9 | 0.08008 |
| 16 × 8 | 2 | 0.02221 | <1e−9 | 0.02221 |
| 32 × 16 | 2 | 0.005695 | <1e−9 | 0.005695 |
| 16 × 8 | 0.125 | 0.02221 | 0.08680 | 0.06459 |
| 16 × 8 | 0.0625 | 0.02221 | 0.04395 | 0.02174 |
| 16 × 8 | 0.03125 | 0.02221 | 0.02211 | 0.0000920 |
| 16 × 8 | 0.015625 | 0.02221 | 0.01109 | 0.01111 |

Spatial and temporal errors approach second and first order respectively.
At 64 steps the slow discrete decay and backward Euler's underestimated
heating response nearly cancel. Halving the step again increases combined
error. Refine each axis independently. This smooth test supplies no error
bound for localized spots, contacts, nonlinear cooling or real hardware.

本合成算例取 20 × 10 × 2 mm 绝热板，板坐标系原点在最小角点，初温 300 K。
热导率为 8 W/(m K)，体积热容为 2 MJ/(m³ K)。体热源为 10 MW/m³ 乘以
(1 + 0.8 φ)，沿厚度均匀。上式余弦乘积均值为零，边界法向导数为零，
代入热传导方程即得解析温度。热源和参考温度都按单元精确平均，各方向
中心余弦值乘 sin(π/(2N))/(π/(2N))。绝热端偶延拓后作中心差分，离散
波数为 2 sin(π/(2N))/h，N 为该方向格数，h 为步长。由此独立求得空间
离散后时间精确的解，无需调用求解矩阵。

2 秒后储能 8 J，平均温度 310 K。表中取所有单元温差绝对值的最大值。
空间误差比较离散解析解与连续解，时间误差比较计算值与离散解析解，
总误差比较计算值与连续解。前三行指数推进显示空间近二阶收敛，其余
后向欧拉显示时间近一阶收敛。64 步时空间离散低估衰减率，时间离散
低估受热响应，两项几乎抵消。再减半时间步反而增大总误差，应独立加密。
此光滑解不能给出局部光斑、接触、非线性散热或真实样机的误差界，未用实测。

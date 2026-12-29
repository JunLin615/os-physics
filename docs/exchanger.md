# Flat plate cooler / 平板换热器

```sh
os-physics --analysis exchanger studies/exchanger.json --fields continuous_no_axial_W,mixing_error_W,axial_change_W,exchanged_W,imbalance_W
```

Use `os_physics.exchanger.solve(**study)`. Supply dimensions in m,
wall conductivity W/(m K), film coefficients W/(m² K), positive hot and
cold stream capacity rates (mass flow × specific heat) in W/K, inlet
temperatures in K and the source of these assumptions. Set arrangement
to parallel or counter and cells to a positive integer. The model field
is a standalone thermal case. Nodes are hot fluid, cold fluid and wall
midplane blocks, each in physical order from hot inlet to hot outlet.
A counterflow cold stream visits its block in reverse order.

Assume steady 1D streams, uniform films, constant properties, insulated
ends and no external loss. Each mixed cell connects to its wall midplane
through a film and half the wall in series. With axial_conduction,
adjacent midplanes also conduct through the wall cross section. This
is a thin-wall approximation with one through-thickness wall unknown.
No pressure drop, bypass, phase change or flow correlations.

For area A, film coefficients h and wall thickness d, conductance
UA = A / (1/h_hot + d/k + 1/h_cold). The independent continuous
control omits axial conduction. Integrating the two stream energy
equations with heat transfer per unit length UA (T_hot − T_cold)/L
gives the following effectiveness for x = UA/C_min and r = C_min/C_max.

* Parallel flow gives (1 − exp(−x(1+r))) / (1+r).
* Counterflow gives (1 − z)/(1 − r z) with z = exp(−x(1−r)).
  Equal rates give x/(1+x).

Multiply by C_min times inlet difference to obtain continuous_no_axial_W.
Subtract this from the mixed network without axial conduction to get
mixing_error_W. The change from enabling axial conduction on that
same grid is axial_change_W. The sum gives exchanged_W. imbalance_W
is heat released by the hot stream less heat absorbed by the cold one.

|Flow 流向|Cells 格数|Continuous control W|Mixing error W|Axial change W|Exchanged W|
|---|---:|---:|---:|---:|---:|
|Parallel 顺流|16|18.9923|−0.2843|−0.0450|18.6629|
|Parallel 顺流|64|18.9923|−0.0705|−0.0495|18.8723|
|Counter 逆流|16|23.2049|−0.7528|−1.0852|21.3669|
|Counter 逆流|64|23.2049|−0.1924|−1.1668|21.8457|

输入长度、宽度、壁厚（m），导热率、两侧膜换热系数、两股流体的质量流量
乘比热（W/K）、入口温度（K）和来源。按热侧入口至出口方向排列热流体、
冷流体和壁中面三组节点，逆流时冷侧按反序访问。model 可交给 thermal
独立复算。每格完全混合，液膜与半壁热阻串联，axial_conduction 可启用
相邻壁中面的轴向导热。稳态薄壁，两端绝热，恒物性，无压降、旁流或相变。
上式由连续能量方程积分得到无轴向导热参照。混合误差为同样关闭轴向导热时
离散减连续，轴向变化为同网格开启减关闭。例如逆流 16 格两项均为负，
加密到 64 格混合偏差减小，但壁轴向影响增大。上表只改变算例流向与格数。
无轴向参照不能证明开轴向时已收敛。合成未实测。

## Continuous axial conduction / 连续轴向导热

```sh
os-physics --analysis exchanger studies/exchanger.json --fields axial_reference/status,axial_reference/exchanged_W,axial_reference/discrete_error_W,axial_reference/max_abs_wall_error_K
```

With axial conduction enabled, set axial_reference_tolerance to request
an independent SciPy collocation solution. Use axial coordinate x/L,
temperatures relative to the cold inlet divided by the inlet difference,
and axial heat flux Q divided by C_min times that difference. Let H
and C be the total hot and cold conductances to the wall midplane,
K = k × width × thickness / length, and s = +1 for parallel, −1 for counter.
With h, c, w the normalized hot, cold and wall temperatures,

    h′ = −H(h−w)/C_hot
    c′ = s C(w−c)/C_cold
    w′ = −Q C_min/K
    Q′ = [H(h−w)−C(w−c)]/C_min

Fix h(0)=1 and c=0 at the cold inlet. Set Q=0 at both ends.
The collocation mesh starts at nine points independently of the
network. reference_max_nodes defaults to 1000. Check axial_reference.status
before using its output. An unresolved solve returns diagnostics only.
The residual tolerance controls the normalized ODE defect. Check
output sensitivity separately.

For the supplied counterflow example, tolerances 1e−5, 1e−7, 1e−9
with a 3000-node allowance take 49, 214 and 988 nodes. The continuous
duty changes from 22.01147223 to 22.01147225 W. This indicates a
−1.193429 W axial effect in the continuous model. With axial conduction
enabled, the discrete minus continuous errors for 16 and 64 cells are
−0.644550 and −0.165756 W. Maximum wall midplane errors at cell centers
are 0.28635 and 0.07545 K. Both discretizations share the same
thin-wall and mixed-film assumptions.

启用轴向导热后指定 axial_reference_tolerance 可独立求连续边值解。上式按
长度、入口温差及小热容流率乘入口温差归一化，两端轴向热流为零。初始
九点网格不依赖热网，默认最多 1000 点。先查求解状态，未收敛只报诊断。
容差控制方程残差，另查工程量变化。逆流例连续换热量约 22.01147225 W，
较无轴向情形减少 1.193429 W。含轴向时，16 与 64 格离散偏差分别为
−0.644550、−0.165756 W，壁中面格心最大温差分别为 0.28635、0.07545 K。
两种解使用相同的薄壁和换热膜假设，无实验校准。

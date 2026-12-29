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

# Exchange fixture loads / 夹具热流互换

From the checkout with dependencies installed / 安装依赖后在仓库运行

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_transfer --plane 1 --layers 1 --depth 2
PYTHONPATH=.:tests python -m unittest test_fixture_transfer
```

Use the [synthetic fixture](fixture_choice.md) at 17.21 nm gap, 299.02 K
bath and 300.1 K top. The relative modulus slope is −0.002/K at 300 K.
Q2 uses bricks throughout. P1 denotes linear tetrahedral temperature with
P2 mechanics. Both use the original bench frame. Tilt is left minus right
vertical displacement divided by 8 mm. The two frozen experiments keep
mechanical contact active without updating the thermal boundary.

* **temperature_nrad** samples the coupled temperature at target nodes.
  P1 values at Q2 nodes follow the tetrahedral body diagonal partition.
  The target interpolant can differ between nodes.
* **flux_nrad** replaces all bottom cooling by specified outward watts
  from the source solution. Integrate the 2500 W/(m² K) background on
  the source face and add 0.4 times pressure in Pa times local temperature
  excess in K times active area in m² at contact samples. Each sample
  contributes its watts times target basis values to the load. Unit sum
  and linear reproduction conserve power and both first moments, even
  though some Q2 weights can be negative. Solve conduction again, then
  freeze that field. The P1 source uses final pressure, which differs
  slightly from the last thermal iterate. Compare power_W with coupled_W
  and shoe_W with coupled_shoe_W separately.

| Source → target / 来源 → 接收 | Temperature / 冻结温场 (nrad) | Flux / 冻结热流 (nrad) |
|---|---:|---:|
| Q2 → Q2 | 18.5511 | 18.5511 |
| Q2 → P1 | 19.8217 | 12.8048 |
| P1 → P1 | 13.0516 | 13.0516 |
| P1 → Q2 | 12.1889 | 18.8584 |

Same-grid rows check replay. Coordinate reproduction checks the transfer
independently. This coarse study conserves discrete loads only. Source
quadrature need not resolve target element cuts. Increase plane, layers
and P2 stop subdivision depth separately before interpreting a tilt limit.

使用[合成夹具](fixture_choice.md)，间隙 17.21 nm，浴温 299.02 K，
顶面 300.1 K，300 K 处模量相对斜率 −0.002/K。Q2 为二次砖元，
P1 表示线性四面体温场配二次结构。沿原实验台坐标取左减右竖向位移除以
8 mm。两种冻结都保留力学接触，关闭热反馈。

冻结温场时在接收节点采样，P1 按体对角线剖分插值，节点之间仍有差异。
冻结热流时按源网格积分底面背景散热，再累加接触点的 0.4 倍压强乘温差和
面积所得瓦数。各点按接收形函数分配，重新求温度再解结构。形函数和为一且
能重现线性坐标，故总功率与两个一阶矩守恒，Q2 局部权重可负。P1 末次压力
与热求解使用的压力略有偏差，分别核对全底面和接触区功率。

同网格为回放，坐标重建可独立核对传递。此粗网格仅保证离散守恒，源积分点
未必分辨接收单元切线。仍需分别加密面内、厚度和 P2 接触细分，不能据此
判定倾角门槛或推断实测精度。

# Local turns in the warm step / 暖接触首步的局部折返

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_turn --divisions 1 2 3
python -m benchmarks.shoe_turn --spacing-K .25
```

For the [synthetic coupon](shoe_tree.md), keep the initial state at 300 K
and bath at 320 K. Prescribe one corner at (20,10,0) mm and solve all
nodal balances for the remaining temperatures and either the consistent
capacity fraction f or the step duration. The warm coarse solution supplies
a P1 initial guess on each mesh. Sweep down in corner temperature, bracket
the first sampled reversal, optimize inside the bracket, then check both
sides at ±0.01 K. JSON lines retain trials and unresolved attempts.
Use `--fraction` to change f for the duration sweeps.

[合成试件](shoe_tree.md)从 300 K 起步，浴温 320 K。指定 (20,10,0) mm
角点温度，由全部节点平衡求其他温度及一致热容占比 f 或步长。
各网格初猜由粗网格暖解按 P1 插值。角点温度递减扫描，取首个采样折返区间，
区间内优化后以 ±0.01 K 验证两侧趋势。逐行 JSON 保留试算和未解。
步长扫描时可用 `--fraction` 更改 f。

| Nodes 节点 | Fixed 固定 | Local extremum 局部极值 | Corner 角温 K |
|---|---|---|---|
| 8 | 2.5 s | max f = 0.32619609 | 314.148877 |
| 8 | f = 0 | min 2.008244 s | 313.800271 |
| 27 | f = 0 | min 4.037935 s | 316.103760 |
| 64 | f = 0 | min 4.556011 s | 316.654315 |

Halving the 0.5 K sweep spacing gave the same displayed extrema for
8 and 27 nodes. Production elasticity and clipped pressure integration
with separately assembled element balances gave maximum absolute
nodal residuals below 1e−9 J at these four states. This cross-check uses
the same mesh and physical laws. It checks substitution only. At the
fraction maximum one node exceeds the bath by 0.875 K. The finer warm
turns lie above 2.5 s. Other branches, multiplicity, physical reachability
and mesh convergence remain open.

扫描间隔从 0.5 K 减半，8 和 27 节点所列极值在显示精度内相同。
改用生产弹性与裁剪压力积分，逐单元另组热账，四个状态代入后节点残差
绝对值均小于 1e−9 J。共用网格与物理定律，仅交叉核对代入结果。
占比极大处最高温超浴约 0.875 K。细网格本支局部最短步长超过 2.5 秒。
其他分支、根重数、可达性和空间收敛仍未确定。

### Consistent capacity / 一致热容

`OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_turn --fraction 1 --divisions 1 2 3`

Use the last three JSON lines for the duration sweep. The first line
still varies the mixture at 2.5 s. At full consistent capacity the
warm-branch minima are 4.213919, 4.978963 and 5.001313 s on 8, 27
and 64 nodes. Substituted nodal residuals are below 6×10⁻¹⁴ J. The
coarse turn exceeds the bath by 0.569 K. Neither finer turn does so at
the nodes. The difference from lumped capacity persists on 64 nodes
(about 0.445 s). This is a comparison of discrete implicit steps.

上方命令最后三行才是步长扫描，第一行仍在 2.5 秒下改变热容占比。全一致
热容下，8、27、64 节点的暖支局部最短步长为 4.213919、4.978963、
5.001313 秒。节点代入残差低于 6×10⁻¹⁴ J。粗网格折返处最高温超浴
0.569 K，较细两档该状态未见节点超浴。64 节点与集中热容仍差约
0.445 秒。这里只比较离散隐式步。

### After switching baths / 换浴后

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_switch
python -m benchmarks.shoe_switch --samples 256 --rtol 1e-9 --subdivisions 1
```

Keep each of the three lumped 2.5 s initial roots fixed. Only the
following 290, 320, 290 K holds (0.25 s each) use the selected consistent
fraction. The warm root starts at a maximum of 320.8223 K. Its hottest
node temperature drops through **320 K** during the first cold hold.
The crossing time changes even though the starting field is identical.

固定集中热容 2.5 秒所得三个初始根，后续 290、320、290 K 各保持
0.25 秒才用指定的一致热容占比。暖根初始最高温为 320.8223 K。
即使起点相同，首次冷浴中节点最高温降至 **320 K** 的时刻仍不同。

| f | Exit 脱离超温 ms | First hold endpoint error 首段末温度最大绝对误差 K (1 / 4 / 16 steps) |
|---|---|---|
| 0 | 3.528503 | 4.293 / 1.358 / 0.363 |
| 0.5 | 2.595957 | 5.356 / 1.728 / 0.469 |
| 1 | 1.413738 | 6.427 / 2.036 / 0.555 |

DOP853 dense output brackets changes of max nodal temperature relative
to 320 K on 128 equal intervals per hold. Brent refinement reports
hold-local seconds. Doubling samples and tightening relative tolerance
from 1e−7 to 1e−9 preserves the displayed times. Same-sign endpoints
can hide crossings. Sampled above_K and below_K measure departures
outside the range of the hold's initial nodes and current bath combined.
Implicit rows use substep endpoints. The reference uses the stress
tangent and shares the discrete mechanics. Neither calculation validates
spatial accuracy or the physical attainability of an initial root.

DOP853 稠密输出每段等分 128 份，节点最高温相对 320 K 变号时
用 Brent 法细化，时间从本段起点计秒。采样加倍、相对容差从 1e−7
收紧至 1e−9 后表列时刻不变。同号端点仍可能漏检。above_K 和
below_K 记录采样时超出本段初始节点与当前浴温整体范围的幅度，
隐式法只采各子步末。参考解用应力切线，双方共用离散力学，
未证空间精度或起始根可达。

### Two solutions near the duration minimum / 最短步长附近的两解

```sh
for n in 1 2 3; do
    python -m benchmarks.shoe_split_turn --fraction .5 --divisions "$n"
done
```

For each mesh, add 10, 1, 0.1 and 0.01 ms to its own local minimum.
Solve at fixed duration on each side, seeding from the outer sweep
and then from the preceding solution. Reject wrong-side convergence,
retain failures, and substitute each candidate back into the separately
assembled nodal balance. The two paths are classified by the x+, y+, z−
corner. A smaller corner temperature need not mean every node is colder.

每种网格以自身局部最短步长为基准，分别增加 10、1、0.1、0.01 ms。
从外侧扫点开始，沿两侧各自以上一解为初值，在固定时长重新求解。
按 x+、y+、z− 角点区分两支，拒绝收敛到另一侧的解，保留失败记录，
另组节点热账代入核查。角点较冷不代表所有节点都较冷。

| Nodes 节点 | Local minimum 局部最短步长 s | Corner separation at +10 µs 角点温差 K |
|---:|---:|---:|
| 8 | 2.844426 | 0.033299 |
| 27 | 4.484999 | 0.022082 |
| 64 | 4.773439 | 0.014837 |

Only the eight-node model exceeds the bath on these sampled paths.
The 10 µs comparison uses different absolute durations on different
meshes. It does not establish convergence, stability, root completeness
or reachability under a time-resolved heating schedule.

本次采样仅八节点模型超浴。各网格增加 10 µs 后绝对步长不同，不能据此
证明空间收敛、稳定性、根已找全或在细时间加热下可达。

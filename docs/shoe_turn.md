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

# Two heated nodes / 双热节点

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_pair_turn --n 16 --dynamic
```

Synthetic 1 W normal-incidence heater from feedback_pair. For x-node
temperature t, x share f and absorbed power A(t,f), the origin temperature
is u=t−60 A(t,f). Solve the remaining heat balance and its centered t
derivative together. The unconstrained numerical search can extrapolate
during iterations. Count failed seeds and exclude candidates outside the
law. Recheck the neighbors by a separate transfer matrix. A 17 by 17
seed grid with 0.1 mK derivative step finds four candidate shares near
0.266726, 0.372504, 0.382017 and 0.634920. At the first minus 1e−7,
a 0.1 K sign scan misses roots near 310.10516 and 310.10918 K.
The dominant thermal rates have opposite signs. The optional 10 ms
DOP853 paths start with ±1 mK on all free nodes. No sign change in a
half window does not exclude roots. Neither search completeness nor
long-time attraction is established.

沿用 feedback_pair 合成 1 W 正入射。以 x 节点温度消去原点温度，
联立热平衡与其温度中心差分。无约束搜索中间可外推，报告失败种子及
定律域外候选数。17×17 初值，差分步长 0.1 mK，得到四个候选转折。
在首个分配比例减 1e−7 处，0.1 K 变号扫描遗漏相隔约 4 mK 的两个解。
独立传输矩阵复核，两解最大热增长率异号。可选所有自由节点同时扰动
±1 mK 后积分 10 ms。半窗无变号仍可能漏根，未证明完整性或长期吸引性。

## Check a fixed split / 固定分配比例查漏

```sh
python -m benchmarks.feedback_pair_isolate --share .26672579 .26672599 --depth 20
python -m benchmarks.feedback_pair_isolate --share .26672579 --budget 1
```

For each supplied decimal share, bisect t in 300–360 K. Evaluate
absorption by subtracting the substrate flux from the net entrance flux
inside the layer. This cancels large oscillating terms before enclosing
values and slopes with mpmath interval arithmetic. With q = 60 A(t,f),
r = 60 A(u,1−f), the residual u−300−q−r has derivative
(1−q′)(1−r′)−q′ where primes differentiate each site's own temperature.
Use the midpoint and the slope interval to check near tangencies.
Clip u to the law domain for exclusion only. Count a bracket only
when the entire box stays inside, the slope excludes zero and the ends
have opposite signs. At an exact subdivision endpoint or multiple root
the result can remain unresolved. Inspect both unresolved (depth)
and unvisited_K (budget).

The first split gives three brackets near 310.10516, 310.10917 and
315.60473 K. The second gives one near 315.60473 K. Neither run
leaves pending boxes. These are numerical checks at specified splits
for a synthetic steady model. They do not certify the continuous
parameter domain or stability.

对指定十进制分配比例，在 300–360 K 二分 x 温度。用膜内入口净通量
减去透入基底的通量，先消去振荡项再用 mpmath 区间求值。上式两导数
分别对各点自身温度求取。近切处用中点与整段导数范围复核。原点温度
裁入物性范围只用于排除。仅当整段在域内、斜率不含零且端点异号时才
记录单根区间。恰落在切点或分格端点时仍可未决。分别查看达到深度
的 unresolved 和预算用尽时的 unvisited_K。上述两比例分别得到三个和
一个区间，无剩余格。只核对合成稳态固定比例，未认证连续参数域或稳定性。

## Search both coordinates / 双坐标查漏

```sh
python -m benchmarks.feedback_pair_boxes --levels 24 --budget 10000
```

Start with t in 300–360 K and share f in [0,1]. Write P for 60
times the absorbed watts at 1 W. Then u=t−f P(t) and
F=t−300−2f P(t)−(1−f)P(u). A smooth interior turn in f requires
F=0 and ∂F/∂t=0. Exclude cells by the law domain, balance and slope.
When the whole cell stays in the law, use the center value plus both
partial derivative intervals times the coordinate offsets. Bisect
both axes together. retained and unvisited use [t_low, t_high,
f_low, f_high]. The latter are pending, even if retained is empty.

At 24 levels, 3645 boxes were checked and 14 leaves remain in four
touching groups of 2, 5, 6 and 1 cells. None were unvisited. Each
group spans about 5.96e−8 in share. These are candidate regions in
the synthetic model. Adjacency and a zero-containing interval do
not establish root count, existence, or a global branch diagram.
Check law boundaries separately.

从 300–360 K 和分配比例 [0,1] 出发，P 为 1 W 入射时吸收瓦数乘 60。
光滑内部转折需同时满足热平衡 F 和温度偏导为零。按物性域、平衡和
偏导排除；整格在域内才用中心值和两方向偏导区间约束。两轴同时二分。
retained 和 unvisited 依次列温度下上端和比例下上端，未访问格仍待查。
24 层检查 3645 格，保留 14 格，按触边或共角聚成 2、5、6、1 格的四组，
无未访问格。每组比例跨度约 5.96e−8。只给合成候选区域，邻接和含零
不能证明根的存在、唯一或分支完整性。物性域边界还需另查。

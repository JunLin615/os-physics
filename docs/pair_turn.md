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

### Local contraction / 局部收缩核对

```sh
python -m benchmarks.feedback_pair_local --levels 24
python -m benchmarks.feedback_pair_local --levels 32
```

Expand each surviving cluster hull by its own width on each side.
For H=(F, ∂F/∂t), use the original incident-minus-outgoing flux
formula through second derivatives. Choose a fixed nonsingular C
near the inverse center Jacobian. Bound the image of z−C H(z) from
its center value and I−C H′ over the enlarged box. contracted requires
strict inclusion and a scaled infinity norm below one, using the
box radii as coordinate scales. Together these test for a unique
local zero in that box under the interval assumptions. simple checks
that the share derivative and second temperature derivative both
exclude zero. It is only meaningful for a located root.

At level 24 the middle two boxes fail contraction (norm bounds 2.19
and 1.85). At level 32 the scan checks 4089 boxes with 13 retained
and none unvisited. The four disjoint enlarged boxes all pass both
tests, with norm bounds below 0.009. The shares are near 0.2667258911,
0.3725039221, 0.3820173661 and 0.6349204179. Inspect the original
leaves and enlarged boxes for overlap before counting. This numerical
check uses mpmath interval functions and the synthetic single-film
law. It does not verify physical stability or branches entering
through a boundary of the material law.

每组外框两侧各扩一倍本方向宽度。对 H=(F, 温度一阶偏导) 改用入射减
出射通量公式至二阶导数。取固定非奇异矩阵 C 近似中心雅可比逆，用中心
像和全框 I−C H′ 约束 z−C H(z)。以各半宽为尺度，像严格落在框内且
无穷范数界小于一时 contracted 为真，按所用区间假设检验局部唯一解。
simple 只检查比例偏导与温度二阶偏导均不含零，需结合已定位的根解释。

24 层中间两框未通过，范数界约 2.19、1.85。32 层检查 4089 格，保留
13 格，无未访问格，四个不相交扩框均通过两项检查，范数界均低于
0.009。计数前核对原格和扩框有无重叠。只核对 mpmath 区间函数和合成
单膜模型，未验证物理稳定性及从物性域边界进入的分支。

### Temperature boundaries and gaps / 温度边界和转折间隔

```sh
python -m benchmarks.feedback_pair_domain --levels 32
```

For a physically admissible steady pair, u−300 is a convex combination
of P(t) and P(u), and t−u=f P(t). On 16 equal temperature intervals
the numerical enclosure gives 6.203–15.737 K for P. Thus u stays
between 306.203 and 315.737 K, and t between 306.203 and 331.474 K,
strictly inside the law. A simple interior zero persists locally by
the implicit function theorem. Under the interval assumptions, the
root count can only change through a multiple zero in the remaining
candidate regions. The five intervening share ranges have midpoint
counts 3, 1, 3, 1 and 3 in order of increasing share. The code
suppresses that comparison if the scan is incomplete or boundary
exclusion fails. A null count leaves the sample unresolved. These
checks do not identify stable operating branches in a real device.

物性域内稳态解的 u−300 为 P(t)、P(u) 的凸组合，且 t−u=f P(t)。
温度等分 16 段得 P 约在 6.203–15.737 K，故 u 在 306.203–315.737 K，
t 在 306.203–331.474 K，均在物性域内部。隐函数定理给出内部单根的
局部延续。按上述区间假设，根数变化还需经过保留区域中的重根。按
分配比例递增，五段间隔中点的根数为 3、1、3、1、3。扫描不全或
温度边界排除失败时跳过比较，根数为空表示样点未决。不能据此确定
实际器件的稳定工作支。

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

### Same absolute step and repeated switches / 相同步长与反复换浴

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_absolute --step-s 5 --divisions 1 2 3
python -m benchmarks.shoe_absolute --step-s 5 --divisions 1 2 --cycles 3 --hold-s .025
```

With f = 0.5, start 1 ms above each local turn. Double the excess
until reaching the requested absolute duration, shortening the last
increment as necessary. The solves all start physically at 300 K.
Only the numerical seed carries over. Check both sides by substitution
at every increment. The detached 300 K solution persists analytically
since both pressure and temperature gradients vanish. Find it alongside
the warm branches in `target`. Durations at or below the local minimum
leave the two warm paths unresolved. This search cannot rule out other
roots, branch jumps or inaccessible states.

一致热容占比 0.5，从各自折返以上 1 毫秒出发，每次将超出时长翻倍，
最后一步按指定绝对时长截断。每次物理初温仍为 300 K，只传递数值初猜。
两支每步均另组热账代入。脱开时压力和温度梯度均为零，故 300 K 恒为解。
在 `target` 中并列查看三支。时长不超过局部最小时两条暖支保留未决。
不能排除其他根、跳支或不可达状态。

| Nodes 节点 | Corner K 角温 lower / upper | Contact mm² 接触面积 lower / upper | Peak above 320 K 超浴 K lower / upper |
|---:|---:|---:|---:|
| 8 | 308.3652 / 318.5734 | 47.014 / 100 | 0 / 0.36057 |
| 27 | 312.2645 / 317.9782 | 76.680 / 100 | 0 / 0 |
| 64 | 315.3304 / 317.7327 | 94.766 / 100 | 0 / 0 |

The second command restarts each accepted field once, with three 290/320 K
pairs and one last 290 K hold. Each hold lasts 25 ms. The eight-node
upper branch crosses down through 320 K at 0.9541 ms in the first hold.
No further crossing was detected at the sampling resolution above.
The table compares the final nodal temperatures against DOP853 by
maximum absolute difference, on the same mesh with shared mechanics.
Inward heat is integrated over the seven holds only. Interrupted paths
keep completed holds. No mesh convergence or measurement is implied.

第二条命令从各个已接受解重启一次，连续三对 290/320 K 后再接一段
290 K，每段 25 毫秒。八节点高温支最高温首次在冷浴 0.9541 毫秒处
降过 320 K，上述采样精度下未见后续穿越。下表为末时刻节点温度与
共用同网格力学的 DOP853 对照的最大绝对差。入热仅累计七段换浴。
中断时保留已完成段。未证空间收敛，非实测。

| Nodes 节点 | Path 路径 | DOP853 heat J 入热 | Error K 误差 1 / 4 substeps per hold 每段子步数 |
|---:|---|---:|---:|
| 8 | lower | −0.45455 | 0.222 / 0.059 |
| 8 | upper | −5.20748 | 1.431 / 0.401 |
| 27 | lower | −0.93456 | 1.102 / 0.306 |
| 27 | upper | −2.51056 | 1.522 / 0.436 |

### Time above 320 K / 超温时长

In the repeated bath command above inspect switch.reference entries under
each root. hot_duration.duration_s brackets time with any node above 320 K
on the degree-seven DOP853 interpolant. On each accepted step, recover
Bernstein coefficients at eight cosine-spaced samples. A channel with all
coefficients above the threshold proves a hot interval. If all channels
stay below or equal, discard it. Otherwise bisect to depth 20 or retain
ambiguity inside the coefficient guard. The 1e-10 K guard is illustrative.
The bracket assumes exact arithmetic with coefficients inside that guard.
It excludes ODE and spatial errors. Sampled crossings can miss two events.

换浴命令中每个初根的 switch.reference 按段给出任一节点超过 320 K 的
时长区间。每个 DOP853 步用八个余弦分布点重建七次 Bernstein 系数，
按凸包判定，跨阈值的区间二分至 20 层，保留未解时长。假定精确运算且
系数误差在示例 1e−10 K 余量内，未保证舍入、时间或空间离散误差。
可独立调用 os_physics.polynomial_exposure.exposure，输入分段多项式
向量函数与分段时间，重叠超温只计一次。

### Compare time integrators / 换浴时间积分对照

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_tolerance
```

From the same detached and two warm discrete starts after a synthetic 5 s
implicit step, alternate 290, 320 and 290 K for 25 ms each. Compare DOP853
and Radau at relative tolerances 1e−6 and 1e−9 with maximum steps of one
hold and one eighth of a hold respectively. This changes both settings
together. Signed differences use the fine Radau run as comparator.
Failed holds stop that run and preserve previous holds. On the upper branch
with eight nodes, the first hot duration above 320 K is 0.9540584–0.9540607 ms
for fine DOP853 and 0.9540601–0.9540606 ms for fine Radau (rounded outward).
Intervals cover only degree seven and three dense outputs respectively,
assuming a 1e−10 K coefficient allowance. Steps within 32 floating point
spacings are fully undecided (3.47e−18 s tails occurred with DOP853).
Both methods share the same spatial and contact model. Neither verifies
reachability, spatial convergence or time error bounds for the ODE.

合成 5 秒隐式步后固定脱开及两个暖支初态，依次换至 290、320、290 K，
各保持 25 毫秒。DOP853 与 Radau 分别采用相对容差 1e−6、1e−9，
同时将最大步长从整段减为八分之一，差值以细 Radau 为基准。
失败保留已完成各段。八节点上支首段超过 320 K 的时长，细 DOP853 为
0.9540584–0.9540607 毫秒，细 Radau 为 0.9540601–0.9540606 毫秒。
仅包围各自七次和三次稠密插值，假设系数余量 1e−10 K。32 个浮点间距
以内的短步整段未决，曾见 DOP853 末步仅 3.47e−18 秒。共用空间和接触
离散，不证明初态可达、空间收敛或微分方程的时间误差界。

### Separate tolerance and step cap / 分离容差与步长上限

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_tolerance --crossed
```

Each method now runs all four combinations of the two tolerances and two
step caps above. In each completed hold, cap_change and tolerance_change
subtract the looser setting with the other factor fixed. The interaction
is the cap change at tight tolerance minus that at loose tolerance.
Take the largest absolute nodal temperature change **after** forming
each signed contrast. Energy differences use cumulative inward heat,
and hot duration differences use interval subtraction. Missing holds do
not participate. These are paired numerical changes with a shared spatial
model, without an exact solution as reference.

For the upper branch's first 25 ms, DOP853 takes 3 and 10 steps at loose
tolerance or 4 and 10 at tight tolerance. The cap changes the final nodal
temperature by up to 2.71e−9 and 1.17e−11 K respectively. Radau takes
45 steps under either cap at tight tolerance. Its hot duration change
when tightening tolerance lies between −0.227 and +1.504 ns at either
cap. This interval includes zero.

每种时间积分方法交叉运行两种容差与两种步长上限。固定另一项后取严减宽，
交互项为严格容差下的步长上限效应减去宽容差下的效应。先逐节点作有符号差，
再取温差绝对值最大值。能量按累计流入量作差，超温时长用区间减法。
缺失段不参与，共用空间模型，未以精确解为基准。上支首段 25 毫秒，
DOP853 在宽容差下分别走 3、10 步，严容差下 4、10 步。收紧步长上限
使末温最多改变约 2.71e−9、1.17e−11 K。Radau 在严容差下两种上限均走
45 步，两种上限下收紧容差的超温时长变化区间均为 −0.227 至 +1.504 ns，
包含零。

### Actual switch timing / 换浴时刻偏差

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_schedule --offset-s .001
```

Keep the final observation at 75 ms. Shift each of the nominal 25 and
50 ms switches independently by −1, 0 or +1 ms. Each hold restarts the
integrator at its actual boundary, passing the final temperature and
cumulative heat forward. The maximum step stays at 3.125 ms. For each
initial branch the first row is nominal. Compare completed schedules
at their common final time. The final hot duration sums all three holds.
If the nominal run fails the other runs retain their absolute results.

On the upper branch, switching early then late lengthens the warm hold
to 27 ms and adds 0.126532 J relative to nominal. The maximum absolute
final nodal difference is 0.362476 K. The opposite shifts remove
0.124349 J. On the lower branch the largest sampled absolute temperature
change is 0.079079 K (rounded up). All detached cases remain at 300 K.
The upper branch's hot duration still lies within 0.9540584–0.9540607 ms
on these interpolants. Its hot excursion ends before either switch.
These are nine schedules per branch, without an enclosure between samples.

固定末次观测为 75 毫秒，25 和 50 毫秒两次换浴各自提前 1 毫秒、
准时或延后 1 毫秒。在实际换浴时刻重启积分，延续温度和累计热量，
步长上限固定 3.125 毫秒。各支第一行为标称，统一在末时刻比较，
超温总时长累加三段。标称失败仍保留其他排程的绝对结果。
上支先早后迟使暖浴延长至 27 毫秒，累计流入比标称多 0.126532 J，
节点末温最大绝对差 0.362476 K。相反偏移少 0.124349 J。下支所采排程
末温最大绝对差约 0.079079 K，脱开支均保持 300 K。上支超温在首次换浴前
结束，所采插值超温总时长仍在 0.9540584–0.9540607 毫秒内。
每支仅取九种排程，未包围其间连续取值。

### Crossing during a pulse train / 重复换浴与阈值穿越

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_schedule --cycles 3
python -m benchmarks.shoe_schedule --cycles 3 --method Radau
```

Use three 320 K pulses in a 290 K bath. Set nominal hold h to 0.96 ms,
close to the first downward crossing on the synthetic upper branch.
Pulse i starts at (2i+1)h + d − w/2 and ends at (2i+2)h + d + w/2,
counting from zero. Cross centre delay d = 0, ±20 µs with full width
change w = 0, ±40 µs. Repeat the same pair on every cycle. Override
the magnitudes with `--delay-s` and `--width-change-s`. All runs end at
7h and carry the state and heat across switches. Compare the signed
interaction F(d,w) − F(d,0) − F(0,w) + F(0,0) at this final time.
For temperature take the maximum absolute nodal contrast afterwards.

With DOP853 the nominal upper branch reaches nodal maxima 319.997779,
320.004801 and 319.649333 K at the first three boundaries after start.
The time with any node above 320 K totals about 1.624224 ms. Delaying
all pulses by 20 µs or shortening them by 40 µs separately gives about
0.9540605 ms. Together they also give 0.9540605 ms, with a positive
interaction of 0.670164 ms. The largest final temperature changes
from nominal over nine schedules are about 0.043078 K (upper) and
0.006542 K (lower). The detached branch stays at 300 K.

在 290 K 冷浴中重复三次 320 K 暖浴，标称保持时间 h 为 0.96 毫秒，
接近合成上支首次向下穿越。第 i 次暖浴从 (2i+1)h + d − w/2
至 (2i+2)h + d + w/2，i 从零开始。共同中心延迟 d 取 0、±20 微秒，
全宽变化 w 取 0、±40 微秒，各周期重复同一对偏差。可用
`--delay-s`、`--width-change-s` 指定幅值。跨换浴延续状态和热量，
统一在 7h 取交互项 F(d,w) − F(d,0) − F(0,w) + F(0,0)，
温差先逐节点计算交互项再取绝对值最大值。

DOP853 标称上支前三段末的节点最高温为 319.997779、320.004801、
319.649333 K。至少一个节点超过 320 K 的总时长约 1.624224 毫秒。
共同延后 20 微秒、单独缩短 40 微秒或两者同时发生，均约 0.9540605
毫秒，交互项为正，约 0.670164 毫秒。九组排程相对标称的节点末温
最大变化约为上支 0.043078 K、下支 0.006542 K，脱开支保持 300 K。

Across the 27 cases, any two endpoints of the corresponding DOP853
and Radau duration intervals differ by less than 0.346 ns (relative
tolerance 1e−9, maximum step 120 µs). These are samples on the same
eight nodes with half-consistent capacity. Duration bounds cover the
dense interpolants under the coefficient guard. They exclude solver
and spatial errors. Initial root reachability remains open.

27 组对应排程中，两种积分器超温时长区间任意两个端点之差均小于
0.346 纳秒（相对容差 1e−9、步长上限 120 微秒）。只采样相同八节点、
半一致热容模型。时长区间仅覆盖系数余量假设下的稠密插值，未计入
积分误差及空间误差。初态可达性未决。

### Delays that show a return above threshold / 再次超温的延迟见证

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_reentry
python -m benchmarks.shoe_reentry --method Radau
```

Inspect the first warm pulse only. Sample centre delays −20, 0 and +20 µs,
keeping the width fixed at 960 µs. Bisect adjacent delays with opposite
signs of the maximum nodal temperature minus 320 K at the start (edge 0)
or end (edge 1) of the pulse. Retain every trial, including incomplete
holds. A margin of 1e−9 K or less in absolute value has sign zero and
cannot support an opposite-sign pair. This guard is an input assumption.

After 12 rounds both integrators give the same upper-branch delay pairs
in µs, rounded to six decimals, (−5.942383, −5.937500) at entry and
(12.949219, 12.954102) at exit. Ten of 27 upper-branch trials start
above threshold, drop below it by pulse entry and rise above it by exit.
Neither other branch shows this at the three initial delays. The search
can miss changes between equal signs or near a failed or ambiguous sample.
It does not establish a unique transition or bounds on the continuum model.

仅考察首次暖浴，固定宽度 960 微秒。中心延迟先取 −20、0、+20 微秒。
用暖浴开始（边 0）或结束（边 1）时节点最高温减去 320 K 的符号，
对相邻异号样本的延迟取中点。保留每次试算，包括未完成的换浴。
绝对差不超过假设余量 1e−9 K 时记零，不作异号依据。

细分 12 轮后，两种积分器的上支异号延迟对相同，以微秒计，
开始为 (−5.942383, −5.937500)，结束为 (12.949219, 12.954102)。
上支 27 次中有 10 次从初始超温降到入暖浴时低于阈值，出暖浴时
又超过阈值。其余两支的三个初始样本均未见该现象。同号之间、
失败或符号未决样本附近仍可能漏检，未证明唯一性或连续体误差界。

### Does a finer mesh still show the return? / 加密后还会再次超温吗？

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_pulse_mesh --divisions 2 3
for n in 2 3; do python -m benchmarks.shoe_reentry --divisions "$n"; done
```

Use one implicit 5 s warm step and half-consistent capacity on all
meshes. Restart with 290, 320 and 290 K for 960 µs each. In each
branch, `native` uses a root solved on the current mesh. The separate
`transferred` control prescribes the coarse P1 temperature field on
that mesh without solving the warm step again. Check `substitution_J`
before interpreting a restart as a step solution. It measures the maximum
absolute nodal energy residual in a separate assembly. The geometric
area above bath temperature on the shoe face ignores contact status.

`maxima_K` gives the nodal maximum initially and after each completed
hold. A hot, cold, hot sequence at the first three entries witnesses a
return. A zero upper duration on the dense interpolants excludes hot time
only under the stated coefficient assumption. Missing roots remain
unresolved. Opposite signs at the pulse edges alone cannot count all
crossings. The second command varies the centre delay on native fields.

各网格都用半一致热容和 5 秒隐式暖步，此后按 290、320、290 K
各保持 960 微秒。各支 native 在本网格求根，transferred 对照直接
指定粗网格 P1 温场，不重新求暖步。查看 substitution_J 所列独立组装
的节点能量残差绝对值最大值，判断能否当作暖步解。鞋面高于浴温的
几何面积不区分接触状态。

maxima_K 依次列出初始和各完成段末的节点最高温。前三个值相对阈值
依次为高、低、高时可见再次超温。超温时长上限为零仅在稠密插值和
系数余量假设下排除超温。未找到根时保留未决。单靠两端符号不能统计
全部穿越。第二条命令在本网格求得的初态上改变暖浴中心延迟。

| Nodes 节点 | Initial peak, native lower / upper 本网格下支、上支初始最高温 K | Transferred upper hot time, first hold 传入上支首段超温 µs | Transferred upper residual 传入上支残差 J |
|---:|---:|---:|---:|
| 8 | 317.093264 / 320.360567 | 954.060 (native 本网格) | <1e−9 (native 本网格) |
| 27 | 319.834652 / 319.518621 | 469.749 | 1.778006 |
| 64 | 318.949363 / 319.098634 | 328.609 | 1.997932 |

Both warm roots were found on both finer meshes. The 27-node lower
branch peaks higher than the upper branch because the labels refer to
one corner. All native nodal maxima at both warm edges stay below 320 K
at delays −20, 0 and +20 µs on these meshes. At nominal delay the entire
warm pulse has zero upper hot duration on both finer meshes, even when
prescribing the same coarse upper field (initial hot area 2.78616 mm²).
The transferred warm fields fail the fine warm-step balance. Only the
coarse upper case witnesses a return. For both warm branches the
trailing cold hold on the finer meshes retains about 1.08e−19 s of
unresolved duration from a narrow final step. The warm-pulse status
does not discard this ambiguity. No convergence or reachability follows.

两档细网格均找到两条暖支。分支按指定角点分类，27 节点下支的最高温
反而高于上支。中心延迟 −20、0、+20 微秒时，两档细网格本网格初态
在暖浴两端的节点最高温均低于 320 K。标称时间下，即使指定相同粗网格
上支温场（初始超温面积 2.78616 平方毫米），两档细网格的整个暖浴段
超温时长上限也为零。传入的暖支温场不满足细网格暖步平衡。只有粗网格
上支见到再次超温。两档细网格暖支末段冷浴仍有约 1.08e−19 秒的窄步
未决，单列暖浴段状态时仍保留这项余量。未证明收敛或初态可达。

### Preparing the initial field / 初态可达条件

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do python -m benchmarks.shoe_reach --divisions "$n"; done
python -m benchmarks.shoe_reach --method Radau
```

With only a 320 K bath, a uniform 300 K start stays detached. Both
conduction and contact heat vanish. The gap is strictly positive, so the
local smooth ODE has the constant solution and cannot leave it. The warm
5 s implicit roots do not describe this preparation.

For a separate synthetic control allow **signed** P1 heating and cooling
throughout the volume. Prescribe a linear ramp r(t) in nodal rise from
zero to each root. The time-only source density q in W/m³ solves

    M q = C_eff(r) r' + H r − B(r) (20 − r).

M is the consistent volume mass matrix, even when sensible capacity is
blended. C_eff includes reversible stress work. The full-rank M allows
one actuator per node. Evaluate q on the prescribed trajectory at every
solver call and advance a separate state from 300 K with that input.
Report 17 samples, integrated external and bath heat (positive inward),
then switch off q and restart from the computed endpoint. The replay
shares mechanical operators with the inverse. Small sampled discrepancies
check consistency only. Local actuator limits, bandwidth, stability and
attainability with heaters alone remain open.

For 960 µs holds compare nominal pulses with individual centre delays
(0, 20, −20) µs and full width changes (0, −40, 40) µs. Each vector
sums to zero. Change them with `--delays-s` and `--widths-delta-s`.
The exposure counts only the subsequent pulse train.

单靠 320 K 热浴，均匀 300 K 起步有正间隙，导热项和接触热流均为零，
局部光滑方程的唯一解维持原温。两条 5 秒隐式暖支均不能由此起步得到。

另设合成体内分布式双向调温，每节点可独立加热与制冷。向各解线性升温
（或降温），按上式反算仅随时间变化的 P1 体功率密度。M 为满秩一致体积
矩阵，与热容混合比例无关，有效热容含可逆应力功。每次求导都在指定路径
上计算输入，从 300 K 正向积分另一个状态。保留 17 个样本及体源、热浴
净输入热量，关闭体源后以实际积分终值换浴。正逆计算共用力学算子，
样本误差只核对一致性，未证实器件功率、带宽、稳定性或单向加热可行性。
换浴后才计超温，标称保持 960 微秒，另逐周期改变中心时差 (0, 20, −20)
微秒及全宽 (0, −40, 40) 微秒，两项累计变化都为零。

| Upper branch 上支 · nodes 节点 | Sampled q 采样值 MW/m³ | External / bath 体源与浴 J | Peak absolute change at final time 末温最大绝对变化 µK |
|---:|---:|---:|---:|
| 8 | −58.36…15.95 | −1.17629 / 20.96112 | 250.879 |
| 27 | −47.68…12.67 | 9.02299 / 5.69412 | 417.246 |
| 64 | −36.10…18.14 | 10.16949 / 3.30558 | 552.475 |

DOP853 sampled ramp errors stay below 6e−13 K across both warm roots.
The 8-node upper hot duration stays near 1.624224 ms in both schedules
(also Radau). Nominal fine warm branches retain 4.34e−19 s unresolved.
These schedules do not bound all timings.

两暖支 DOP853 采样温差均小于 6e−13 K。8 节点上支两种时序超温
均约 1.624224 毫秒，Radau 也如此。标称细网格暖支保留约 4.34e−19 秒
未决，所列时序不覆盖全部时差。

### A single heater from cold / 从冷态单面加热

```sh
export OPENBLAS_NUM_THREADS=1
for n in 1 2 3; do python -m benchmarks.shoe_heater --divisions "$n"; done
python -m benchmarks.shoe_heater --divisions 3 --method Radau
python -m benchmarks.shoe_heater --divisions 4 --holds-s .00125
```

Start uniformly at 300 K. On the coupon side of the stop, a synthetic
heater covers the entire x = 20 mm face, including the open region.
Use 25 kW/m² for 5 s with a 320 K bath. Each triangle assigns one third
of its watts to each vertex. Ignore added mass, stiffness and thermal
resistance. The heater supplies 12.5 J independently of the contact
area. `cumulative_inward_J` measures only bath input and restarts from
zero after preparation. With the heater switched off, apply 290 K,
then 320 or 325 K, then 290 K, for equal holds. Compare the nodal
maximum to 320 K. A reentry witness requires hot, cold, hot at the
first three endpoints with a 1e−7 K guard. A hot entry alone cannot
exclude a later dip. Keep dense exposure intervals for every hold.

合成试件从均匀 300 K 开始，x = 20 毫米整面有加热器，包括间隙区。
热浴 320 K 下以 25 kW/m² 加热 5 秒，每个面三角形将功率均分至三顶点。
忽略附加质量、刚度和热阻。体外供热 12.5 J 与接触面积无关。
cumulative_inward_J 仅计热浴输入，预热结束重新从零累计。关闭加热器，
等时长依次换浴 290 K、320 或 325 K、290 K。节点最高温相对 320 K
前三个端点依次高、低、高且差值超过 1e−7 K 才判再次超温。入暖浴仍热
不能排除后续下探，每段均保留稠密插值超温区间。

| Nodes 节点 | After heating 加热后 | After 1.25 ms cold 冷浴后 | Then 320 K 暖浴后 | Instead 325 K 改用较暖浴后 |
|---:|---:|---:|---:|---:|
| 8 | 3.111369 | 2.769068 | 2.762120 | 2.817233 |
| 27 | 0.515053 | 0.198319 | 0.189648 | 0.235706 |
| 64 | 0.286643 | −0.003284 | −0.012316 | 0.020586 |
| 125 | 0.229640 | −0.057793 | −0.070273 | −0.032638 |

Values are peak excess in K. For 64 nodes both DOP853 and Radau
give about 1078.224 µs hot during the 1250 µs, 325 K hold. At 960 µs
the warm entry is still hot. With 125 nodes the longer warm interpolant
has zero upper hot duration for either bath under the coefficient guard.
The return remains mesh dependent. This is a reachable heated trajectory
in each discrete model. It does not establish reachability of a specific
implicit root or convergence in space.

表列最高温减 320 K，单位 K。64 节点、1250 微秒、325 K 暖浴期间，
DOP853 与 Radau 均得超温约 1078.224 微秒。缩至 960 微秒时入暖浴仍热。
125 节点长窗两种暖浴的插值超温时长上限在系数余量假设下均为零。
再次超温仍依赖网格。各离散模型可由单面加热达到所列状态，未证明
某个隐式根可达或空间收敛。

### Separate sensible capacity and its discretization / 分离材料热容与热容离散

```sh
export OPENBLAS_NUM_THREADS=1
for n in 2 3 4; do python -m benchmarks.shoe_heater_capacity --divisions "$n"; done
for n in 2 3; do python -m benchmarks.shoe_heater_capacity --divisions "$n" --fractions .5 --capacities 950000 1050000; done
python -m benchmarks.shoe_heater_capacity --divisions 2 --fractions .5 --capacities 1050000 --method Radau
```

For each synthetic case repeat the entire 2.5 W preparation from 300 K.
Scale only the sensible term by the volumetric capacity in J/(m³ K)
relative to 10⁶. The consistent fraction f blends lumped and consistent
matrices at fixed total capacity. Reversible stress work still uses the
same material law. After switching off the heater apply 290, 325, 290,
325 and 290 K for 1250 µs each. Restart from the same prepared endpoint
with warm centre delays (+150, −150) µs and full width changes (−40, +40)
µs. Both histories spend 2500 µs warm in 6250 µs.

Each entry in `edge_returns` is a zero-based pulse number with a hot,
cold, hot witness at the preceding cold entry and the two warm edges,
using the same 320 K threshold and 1e−7 K guard. Missing witnesses
do not exclude interior crossings. Inspect hold-specific interpolant
durations and unresolved steps, also when only a prefix completed.

每组从 300 K 重算 2.5 W 加热全过程。相对 10⁶ J/(m³ K) 按体积热容缩放
显热项，保持可逆应力功材料定律。固定总热容下用一致比例 f 混合集中与
一致矩阵。停热后以 290、325、290、325、290 K 各保持 1250 微秒。
从同一预热终态再算暖浴中心时差 (+150, −150) 微秒、全宽变化 (−40, +40)
微秒。两时程均在 6250 微秒内有 2500 微秒暖浴。edge_returns 从零计数，
在前一冷浴起点及暖浴两端以相同 320 K 门槛和 1e−7 K 余量检查高低高。
空表不能排除内部穿越，须查看各段插值时长和未决，失败时保留已完成段。

| Nodes 节点 | f | Nominal hot time 标称超温 ms | Shifted hot time 改时后超温 ms |
|---:|---:|---:|---:|
| 27 | 0 | 6.183737 | 6.184362 |
| 27 | 0.5 | 3.921822 | 5.027188 |
| 27 | 1 | 2.657890 | 1.256697 |
| 64 | 0 | 2.789550 | 2.460113 |
| 64 | 0.5 | 2.432508 | 1.230158 |
| 64 | 1 | 0.779871 | 0.779871 |
| 125 | 0 | 1.729169 | 1.164374 |
| 125 | 0.5 | 0.948507 | 0.948507 |
| 125 | 1 | 0.624080 | 0.624080 |

With 125 nodes the lumped nominal first pulse crosses from −15.972 to
+10.867 mK. The half-consistent case stays below at both edges.
125 节点集中热容标称首窗由 −15.972 升至 +10.867 毫开，半一致热容
在两端都低于门槛。

Table entries are approximate DOP853 interpolant durations for 10⁶
J/(m³ K). On 64 nodes the first pulse witnesses a return at f = 0.5
for nominal timing and at f = 0 for shifted timing. Keeping f = 0.5
and changing the material to 0.95 or 1.05 MJ/(m³ K) moves the nominal
first warm entry/exit excess to +52.655/+74.772 or −65.118/−30.074 mK.

On 27 nodes at 1.05 MJ/(m³ K) and f = 0.5, the second pulse changes
from −76.699/−27.091 to −48.479/+18.417 mK with the timing change.
DOP853 and Radau both give a return and about 3.849618 ms total hot
time on the shifted history. These are reachable samples for the
assumed preparation. They do not bound all clocks or meshes.

表中为 10⁶ J/(m³ K) 下 DOP853 插值超温时长近似值。64 节点首个暖浴，
标称时序在 f = 0.5 出现再次超温，改时后在 f = 0 出现。固定 f = 0.5
将体积热容改为 0.95 或 1.05 MJ/(m³ K)，标称首个暖浴两端相对门槛
变为 +52.655/+74.772 或 −65.118/−30.074 毫开。

27 节点、1.05 MJ/(m³ K)、f = 0.5 时，第二暖浴两端随改时从
−76.699/−27.091 变为 −48.479/+18.417 毫开。DOP853 与 Radau
均在改时后再次超温，总超温约 3.849618 毫秒。可达样本只针对所设
预热方案，未覆盖全部时序和网格。

### A frozen pressure stroke / 冻结压力下的滑移前沿

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_front --divisions 2 --levels 0 2 4 6
python -m benchmarks.shoe_front --divisions 3 --levels 0 2 4 6
```

Repeat the positive heater study above. At preparation and each completed
hold end, solve the normal contact problem again with the solid solver.
Compare contact area to the thermal path and normal force to the assembled
reaction. Each snapshot starts a **separate** uniform 0.3 µm tangential
ramp from zero shear at frozen pressure and fixed pairing. With tangential
stiffness k = 10¹² Pa/m and friction μ = 0.2, the sliding band at the end
is 0 < p < kD/μ = 1.5 MPa for travel D. Clip each signed P1 pressure
triangle on both lines. Integrate μp(D−μp/k) on the band for dissipation
and min(μp,kD)²/(2k) on the contact for stored energy. For constant speed,
`mean_sliding_m2` integrates the sliding fraction 1−μp/(kD) over the band.
Each centroid level quarters each triangle once more, keeping the same
pressure field. No tangential feedback, re-pairing or heating by friction
is included. Do not sum these independent strokes as a cycle.

对上节正热源可达路径，在预热和各已完成换浴段末用实体求解器重算
法向接触，分别复核路径接触面积与装配反力。每个时刻**独立**从零剪力
出发，冻结压力和配对，匀速切向移动 0.3 µm。切向刚度 10¹² Pa/m，
摩擦系数 0.2。按带符号一次压力的零线与 1.5 MPa 等值线裁剪三角形，
在两线间积分摩擦耗散，另算接触区弹性储能和行程内平均滑移面积。
重心法每级将三角形一分为四，压力场不变。未反馈切向力和摩擦热，
不能把这些独立行程相加当作循环耗散。

First nominal warm exit, 27 nodes, synthetic inputs, 1 MJ/(m³ K).
第一段标称暖浴结束，27 节点合成输入，体积热容 1 MJ/(m³ K)。

| f | Centroids 0 / 2 / 4 / 6 重心滑移面积 mm² | Clipped 裁剪 mm² | Dissipated 耗散 µJ |
|---:|---:|---:|---:|
| 0 | 50 / 52.344 / 52.197 / 51.904 | 51.869 | 0.82488 |
| 0.5 | 75 / 60.156 / 57.813 / 57.574 | 57.586 | 0.90614 |
| 1 | 75 / 60.938 / 60.693 / 60.864 | 60.913 | 0.95069 |

For f = 0.5 the nominal five holds give [3.92182216, 3.92182261] ms
above 320 K on the dense interpolants. Unresolved intervals and failed
holds remain in the output. Clipping resolves the spatial integral only
for each supplied pressure field. It cannot bound mesh or trajectory error.

半一致热容时，标称五段插值历程超过 320 K 共 [3.92182216, 3.92182261] ms。
保留各段未决区间与失败。裁剪只核对给定压力场的空间积分，无法界定
网格和轨迹误差。

### Pressure history and reversal / 压力历程与换向

```sh
export OPENBLAS_NUM_THREADS=1
for n in 2 3; do
  python -m benchmarks.shoe_stroke_history --divisions "$n" --levels 0 2 4 6 --samples 1 2 4 8
done
for f in 0 1; do
  python -m benchmarks.shoe_stroke_history --fraction "$f" --levels 4 6 --samples 4 8
done
```

Start relaxed after the same 5 s preheat. Prescribe successive tangential
end positions 0.3, 0, 0.3, 0, 0.3 µm from zero, one straight stroke per
1.25 ms nominal hold (290/325/290/325/290 K). At each pressure sample
solve normal equilibrium from the dense thermal trajectory. Interpolate
**signed** pressure linearly in time at fixed material centroids. Carry
shear between strokes. Clip the interval to positive pressure, dropping
open travel. During contact the trial shear and both Coulomb limits are
affine. If the trial ends outside, let e be the absolute excess and m the
initial distance to that same side of the cone. The sliding fraction of
the contact interval is e/(e+m). Integrate the traction on the two linear
pieces for input work, multiply sliding distance e/k by mean sliding
traction magnitude for dissipation, and check the difference against
the change in shear spring energy. Release includes unloading to zero.

相同正热源预热 5 秒后，从零剪力、零位置出发，五个标称 1.25 ms 浴段
（290/325/290/325/290 K）分别匀速走到 0.3、0、0.3、0、0.3 µm。
从热历程插值重求法向平衡，在固定材料重心点间逐时段对带符号压力作
时间线性插值，跨段保留剪力。只计正压段，开离时卸载到零。接触内试算
剪力和两侧摩擦上限均呈线性，若末端超限 e，起点离同侧上限 m，则
接触时段的滑移比例是 e/(e+m)。分两段积分剪力算输入功，以滑移距离
e/k 乘滑动期间平均剪力绝对值算耗散，二者之差与切向弹簧储能变化核对。

Eight intervals per hold and level six / 每浴段八等分，面细分六级：

| Nodes 节点 | f | Dissipated 耗散 µJ | Sliding area integral 滑移面积时间积分 mm² ms |
|---:|---:|---:|---:|
| 27 | 0 | 1.481400 | 68.987 |
| 27 | 0.5 | 1.712404 | 87.037 |
| 27 | 1 | 1.858539 | 100.453 |
| 64 | 0.5 | 1.943679 | 66.612 |

On 27 nodes at f=0.5, changing eight intervals to one gives 1.712433 µJ.
Keeping eight but using level zero gives 2.136589 µJ. These synthetic
comparisons retain interpolant hot-time intervals for each hold. Fixed
pairing, imposed relative motion and one-way pressure exclude feedback
from friction forces or heat. No continuum or measurement bounds follow.

27 节点半一致热容时，八等分改为每段一步得 1.712433 µJ；保持八等分
改用未细分的重心得 2.136589 µJ。合成对照保留各段插值超温时长区间。
固定配对、给定相对运动、压力单向传递，未计摩擦力和热的反馈。
这些差异不能给出连续体或测量误差界。

### Sliding heat partition / 滑移产生的热如何分配

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_partition --samples 1 2 4 8
python -m benchmarks.shoe_partition --divisions 3 --samples 1 4
```

Apply one thermal correction to the preceding synthetic strokes. Transfer
each sample's dissipated joules with the transpose of P1 interpolation.
This preserves the total and the two in-plane first moments. Exclude
stored spring energy. Deposit a specified share on the coupon as constant
power in each pressure interval. Leave the remainder outside the coupon.
The base path uses relative tolerance 10⁻⁹. Start all corrections after
the same preheat, including a zero-share control on identical restart
intervals. The corrected solve uses relative tolerance 10⁻¹⁰ by default.
It updates normal contact, reversible work and bath heat but retains the
original friction source. The reported hot-time differences subtract
opposite interval endpoints on the dense interpolants, excluding ODE and
spatial error. This single correction does not establish convergence of
the coupled problem or determine a physical partition coefficient.

给前述合成行程作一次热修正。用一次插值矩阵的转置分配积分点耗散，
保留能量与面内一阶矩，排除弹簧储能。每段按给定份额以恒定功率
注入试块，其余留在试块外。原历程相对容差 10⁻⁹。修正与零份额对照
共享预热终态和分段重启时刻，默认相对容差 10⁻¹⁰。更新法向接触、
可逆功与浴热，沿用首次算得的摩擦热源。超温时差按插值区间相反端点
相减，不含积分和空间误差。单次修正不能证明耦合收敛或确定真实热分配。

For 27 nodes, half-consistent capacity and face level four, full deposition
extends the interpolated hot duration by approximately 121.68, 122.10,
121.19 and 120.82 ns for 1, 2, 4 and 8 equal substeps per hold. At eight
substeps, depositing half instead gives [60.359, 60.443] ns. Differences
need not decrease monotonically. The explicit zero-share contrast also
retains its two-sided interval subtraction allowance.

27 节点、半一致热容、面细分四级，每段 1、2、4、8 等分时，全量入热
使插值超温时长约增加 121.68、122.10、121.19、120.82 ns，变化不单调。
八等分改为一半入热时增加 [60.359, 60.443] ns。零份额自身对照同样保留
区间相减的双侧余量。

```sh
for f in 0 1; do
  python -m benchmarks.shoe_partition --fraction "$f" --samples 4 --shares 1
done
```

Four substeps per hold, full deposition relative to zero. Each row
regenerates the entire preparation and dissipation history.
每段四等分，全量相对零入热，各行独立重算预热及耗散历程。

| Nodes 节点 | f | Deposited 入热 µJ | Final nodal change 末温变化 µK | Hot time change 超温时差 ns |
|---:|---:|---:|---:|---:|
| 27 | 0 | 1.481484 | −0.149 to 5.014 | 1.36 to 1.38 |
| 27 | 0.5 | 1.712717 | −0.928 to 7.316 | 121.15 to 121.23 |
| 27 | 1 | 1.859643 | −4.978 to 15.095 | 13.69 to 13.71 |
| 64 | 0.5 | 1.943680 | −1.349 to 13.967 | 112.54 to 112.62 |

Rounded values. Positive source increments do not guarantee positive
nodal changes in this discrete calculation, including the lumped case.
Check work and bath responses separately before attributing the effect.
表中数值取近似。即使采用集中热容，此离散计算的正入热增量也未让每个
节点都升温。归因前仍需分别核对可逆功和浴热响应。

### Which term cools a node? / 哪一项带来节点降温？

```sh
export OPENBLAS_NUM_THREADS=1
for f in 0 .5 1; do python -m benchmarks.shoe_balance --fraction "$f"; done
```

Keep the 27-node case and compare full deposition with zero on the
respective computed histories. Integrate the signed nodal energies from
the source, bath, internal conduction and reversible work. On each
accepted step use Gauss quadrature of orders two and four separately.
Recalculate mechanical equilibrium at the quadrature nodes. For each
element use ∫T dσ = T₁(σ₁−σ₀) − ∫(σ−σ₀) dT, differentiating the thermal
interpolant and avoiding the mechanical tangent. Include the reversible
term with the sign of energy **entering** sensible storage. Solve the
same sensible capacity matrix against each energy change to decompose
the end temperature difference. This is accounting on two trajectories,
not an experiment with any feedback disabled.

固定 27 节点，分别沿全量入热与零入热的实际计算历程，对热源、热浴、
内部导热及可逆功的节点能量带符号积分。每个接受步独立作两点、四点
高斯积分，在积分点重求力学平衡。单元功按上式分部积分，用温度插值
导数避开力学切线，按进入显热为正计可逆项。以各项能量差分别求解
同一显热热容矩阵，分解终温差。这是两条历程间的热账，不能解释为
关掉某种反馈的独立实验。

Minimum nodal change, four-point quadrature, µK / 最低节点温差，四点求积，µK：

| f | Node 节点 | Source 热源 | Bath 热浴 | Conduction 导热 | Reversible 可逆项 | Total 合计 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 0.00014 | −0.15714 | 0.00773 | 0.00040 | −0.14888 |
| 0.5 | 2 | −0.74828 | −0.20252 | 0.02452 | −0.00179 | −0.92807 |
| 1 | 4 | −5.24150 | 0.15527 | 0.11301 | −0.00522 | −4.97843 |

The largest nodal balance mismatch was below 2.5×10⁻¹³ K for both rules.
With diagonal capacity the bath term dominates the negative difference.
With off-diagonal capacity even a nonnegative source can give a negative
component after inversion. Neither result establishes continuum cooling.

两种求积下最大节点热账温差均小于 2.5×10⁻¹³ K。集中热容时该负温差
由浴热项主导；非对角热容下，即使输入热量非负，解出的热源温度分量
也可为负。两者都不能证明连续体降温。

### Recompute friction heating / 迭代重算摩擦热

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_recouple
```

At each iteration restart at the same positive-heater preparation, apply
the candidate nodal heat in each interval, solve the normal equilibrium
again at every edge and redo the **whole** shear history from its relaxed
start. Return the specified share of the new loss to the same nodes. Test
the sum of absolute source differences across nodes and intervals in J.
Two equal totals with different locations need not pass. The seeds scale
the first uncorrected heat estimate for iteration only. A scale above one
is a numerical start, not a heat fraction. Inspect every `runs` entry,
including `unresolved`, its residuals and the hot duration intervals.
Small source residual alone does not establish uniqueness or trajectory
accuracy. Prescribed relative motion, fixed material pairing and absence
of tangential force feedback still apply.

每次从同一正热源预热终态重启，按时段与节点注入候选热量，逐端点
重算法向平衡，再从零剪力重算**整个**切向历程。将新耗散按给定份额
返给原节点，对全部节点及时段的入热差取绝对值再相加，以焦耳计。
即使总量相同，位置变化仍可使检验失败。初值倍数仅作用于迭代起点，
超过一也不表示热分配份额大于一。检查各初值历程、残差、未决状态
及超温时长区间。小热源残差不能证明解唯一或时程准确。仍假定相对
运动给定、材料配对固定，切向力未反馈。

Default synthetic run, 27 nodes, half-consistent capacity, two pressure
intervals per hold and level four. Initial multipliers 0, 1 and 4 reached
the 10⁻¹⁴ J source criterion in 3, 2 and 3 iterations respectively.
Each returned about 1.712721 µJ and gave an interpolated hot time in
[3.92194435, 3.92194440] ms. At eight nodes with one interval per hold,
level zero misses all slip while level one gives positive dissipation.
A fixed point of the coarse rule can therefore omit a heat source.

默认合成算例 27 节点，半一致热容，每段两个压力区间，面细分四级。
初值倍数 0、1、4 分别经过 3、2、3 次迭代达到 10⁻¹⁴ J 热源判据。
各自入热约 1.712721 µJ，插值超温时长在 [3.92194435, 3.92194440] ms。
八节点、每段一步时，未细分的重心完全漏掉滑移，细分一级则有正耗散。
粗积分的固定点可能漏掉热源。

### Compliant drive / 柔性驱动

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_recouple --drive-N-m 1e7
```

With a series spring of stiffness K in N/m, the stroke specifies the
driver command d. At each pressure endpoint solve for F = K(d−x), with
x the contact travel. Balance F against the integral of the updated
signed shear, carrying each spring through reversals. The friction cap
bounds F and the residual increases strictly with F at fixed pressures.
Only irreversible work feeds the heat iteration. Inspect `spring_J`
separately from contact storage and check `force_residual_N`. The initial
heat guesses still scale the prescribed-motion calculation in `trials`.
The compliant solutions are in `runs`. Only endpoint equilibrium is
enforced. Pressure and contact travel are interpolated linearly between
endpoints, so refine time near slip and detachment. Fixed pairs, scalar
travel and a normal solid solve without shear loads remain assumptions.

给定串联刚度 K（N/m）时，行程指定驱动端位置 d。在每个压力端点求
F = K(d−x)，x 为接触侧位置。用更新后有符号剪应力的面积分平衡 F，
换向时保留各弹簧历史。摩擦上限给出 F 的区间，给定压力时残差随
F 严格递增。只有不可逆功参与迭代收热。分别检查驱动弹簧储能
`spring_J`、接触储能和力残差 `force_residual_N`。热源初值仍按
`trials` 中给定位移的结果缩放，柔性驱动结果见 `runs`。仅端点满足
平衡，段内线性插值压力与接触侧位置，滑移和开离附近应缩步。
仍为固定配对、单轴行程，实体法向求解未施加切向载荷。

In the synthetic run above, multipliers 0, 1 and 4 took 2, 2 and 3
iterations, respectively. All deposited about 0.805 nJ and the largest
absolute force residual was below 1.1×10⁻¹⁴ N. The reduction from the
prescribed 1.713 µJ is specific to this stiffness and discretization.

上例为合成计算，初值倍数 0、1、4 分别经 2、2、3 次迭代，入热均约
0.805 nJ，最大绝对力残差小于 1.1×10⁻¹⁴ N。相对给定位移的 1.713 µJ，
降幅只适用于当前刚度与离散。

### Transfer shear history / 剪切历史转移

```sh
python -m benchmarks.shoe_remap
```

On a common material plane use counterclockwise triangles in metres
and one constant state per old triangle. `history(..., save=True)`
returns final shear, cumulative absolute slip and cumulative loss per
area. `transfer` splits these states on the common refinement, retaining
the source and destination indices. Averaging opposite shear values on a
destination can erase stored energy. Pass the split states as `initial`
with the same tangential axis, stiffness, friction, initial command and
pressures as at the split. The restarted loss counts only new dissipation.
Uncovered cells beyond the relative area tolerance give `unresolved`.
Inspect both coverages. No law is assumed for the missing area or for
sliding onto another material. This is a remeshing test, with no changing
surface orientation or thermal solve.

在同一材料平面使用逆时针三角形，单位米，旧单元内状态常值。
`history(..., save=True)` 保存终态剪应力、累计绝对滑移和单位面积
累计耗散。`transfer` 按公共细分拆分状态，保留两套单元索引。
在新单元上平均反向剪应力会丢失储能。重启时将拆分状态传给
`initial`，沿用分割时的切向轴、刚度、摩擦系数、驱动端位置和
压力。重启段只计新增耗散。检查两侧覆盖，单元未覆盖比例超过容差
时标为 `unresolved`。未规定缺失区域或换到另一材料的演化定律。
此项仅检验重剖分，未转动曲面或求解热场。

Flipping the diagonal on a synthetic 10 mm square preserves 8.111 µJ
storage and 3.333 µJ prior loss. Reversal adds 3.667 µJ, matching the
uninterrupted 7 µJ total. / 合成 10 mm 方片更换对角线，保留 8.111 µJ
储能和 3.333 µJ 既有耗散。反向新增 3.667 µJ，与连续计算合计 7 µJ 一致。

### Slip times under a spring drive / 柔性驱动滑移起点

```sh
python -m benchmarks.shoe_drive_events
```

For constant positive pressures and one linear command ramp, rank the
patches by contact travel to yield in the ramp direction. Between events,
multiply contact travel by one plus the sticking stiffness divided by
drive stiffness to find command travel. Integrate drive force against
command travel for an independent work check. The synthetic two-patch
example starts sliding at 428.571 and 1114.286 µs during a 1250 µs ramp.
One interval reproduces the 11.52 µJ loss but overestimates the sliding
area integrated over time by 43.7%. With 32 intervals the excess is
1.7%. Constant-pressure agreement in energy cannot resolve when the heat
appears. Changes in pressure or opening require separate checks.

恒定正压力、单段匀速驱动时，按沿运动方向到达滑移所需接触行程排序。
事件间接触行程乘以一加粘着刚度与驱动刚度之比，得到驱动行程。
按驱动行程积分驱动力，独立检查功。合成双区在 1250 µs 内分别于
428.571 和 1114.286 µs 开始滑移。单步复现 11.52 µJ 耗散，但滑移
面积的时间积分偏高 43.7%，32 步仍偏高 1.7%。恒压下能量一致无从
确定热量出现时间，压力变化或开离还需独立检查。

### Losing contact under a fixed command / 保持驱动端位置时开离

```sh
python -m benchmarks.shoe_unload
```

For a single uniform patch of area A the drive extends by Aτ/K under
shear τ. Thus the command minus accumulated signed slip changes with
shear at compliance 1/kₜ + A/K while closed. Apply the affine return law
to the command using this compliance. Discard open travel and separate
the two stored energies at each endpoint. This reduction assumes linear
command and signed pressure per interval, with neither inertia nor
bulk shear. It shares the local friction law with the endpoint solver.
Multiple patches with different pressures generally cannot be reduced
this way because the drive responds to their combined force.

单块均匀接触面积 A、剪应力 τ 时，驱动弹簧伸长 Aτ/K。闭合期间
驱动行程扣除有符号滑移后，随剪应力变化的柔度为 1/kₜ + A/K。
用此柔度和驱动行程做仿射返回，略去开离时的行程，端点分别核算
两处储能。假定每段驱动位置、有符号压力均线性变化，无惯性和实体
剪切。此方法与端点法共用局部摩擦定律。多块压力不同时驱动响应
合力，一般不能逐块等效。

The synthetic hold dissipates the initial 12.5 µJ in each spring as
pressure drops, then re-engages elastically. Endpoint equilibrium with
1, 2 and 4 intervals per segment gives 22.5, 33.333 and 25 µJ despite
closing each local work balance. Four happens to align with both yield
and opening. / 合成算例保持驱动位置并降压，两处各 12.5 µJ 储能
全部耗散，重新接触后保持弹性。端点平衡法每段 1、2、4 步耗散分别
为 22.5、33.333 和 25 µJ，局部功均平衡。四步恰好对齐屈服和开离。

### Changing pressure on several patches / 多区变压

```sh
python -m benchmarks.shoe_drive_rates
```

For a common linear command and individually affine signed pressures,
split at every opening or entry. On each closed patch touching a Coulomb
bound, restrict the elastic shear rate to stay inside the moving cap.
Balance the sum of force rates with the drive spring, then advance to
the first new bound. Rates use normalized time, so the force-rate
residual has units N. The event budget and indistinguishable event times
can leave an unresolved prefix. Inspect drive work and both spring
energies via the balance residual. This synthetic calculation takes
prescribed pressures and a common fixed tangential direction. The
thermal iteration above still uses endpoint equilibrium.

驱动端线性运动，各区有符号压力分别线性变化。在开离或接触处切段，
触及库仑边界的闭合区限制弹性剪应力变化率，保持在移动上限以内。
按力变化率与驱动端平衡，再推进到首次触边。时间已归一化，故变化率
残差单位为 N。事件预算耗尽或事件时间无法区分时保留未决前缀。
用平衡残差检查驱动功和两类储能。此合成计算给定压力，共用固定
切向轴。前述温度迭代仍采用端点平衡。

With the driver held fixed, patch one starts unloading at 250 µs,
induces sliding on patch two at 357.143 µs and opens at 500 µs.
Total dissipation is 10 µJ. / 固定驱动端，一区在 250 µs 开始卸载，
在 357.143 µs 引起二区滑移，500 µs 开离。合计耗散 10 µJ。

### Event heat iteration / 事件耗散迭代

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_recouple --drive-N-m 1e7 --event-limit 1000 --seeds 0
```

Set `--event-limit` to resolve the moving caps during every heat
iteration. Carry shear between steps, integrate each patch loss over
its mechanical pieces and distribute to thermal nodes. The limit counts
pieces per pressure step. If exhausted, the incomplete path stays
unresolved and contributes no candidate update. In `loss.steps`,
`end_s` is measured since the start of stroking. Within each step,
`intervals` use local time. Power is still averaged over that entire
pressure step. Vary `--n` for the remaining pressure and thermal error,
and `--level` for contact sampling.

给定 `--event-limit`，每次热迭代都解析移动摩擦边界。剪应力跨步
保留，各区在力学分段上累计耗散，再分给热节点。预算按单个压力步
内的分段数计。超限时保留未决前缀，拒绝用残缺路径更新热源。
`loss.steps` 中 `end_s` 自驱动开始计时，步内 `intervals` 使用局部
时间。热功率仍在整个压力步内平均。改变 `--n` 检查压力和热误差，
改变 `--level` 检查接触采样。

At 27 nodes and two steps per hold, the final event calculation
required 15 to 52 pieces per step. Its heat input was 0.804807 nJ,
versus 0.804835 nJ with endpoint balance and the same zero seed.
Both source residuals were below 5×10⁻¹⁸ J. / 合成 27 节点、每浴两步，
末轮每步用 15 至 52 段。事件法入热 0.804807 nJ，同样零初值的端点法
为 0.804835 nJ。两者热源残差均小于 5×10⁻¹⁸ J。

### Power within a step / 步内功率

```sh
python -m benchmarks.shoe_power
```

Detailed rate intervals expose `start_W` and `end_W` per patch. Slip
speed is constant and the pressure is affine on each piece. Keep the
one-sided powers distinct at a jump. For the preceding two-patch example
send all 10 µJ into one synthetic 1 mJ/K sensor with a 10 W/K link to a
fixed bath. Integrate the exponential response to each linear power ramp
and check interior maxima by differentiating the thermal equation. The
peak rise is 3.691 mK at 406.662 µs. Averaging across 1 ms gives only
1.000 mK at the end, yet the actual model rise there is already down
to 0.01865 mK. This is a one-way lumped check with no feedback to pressure.

详细力学分段给出各区 `start_W` 和 `end_W`。每段滑移速率恒定，压力
线性变化，跳变处保留两侧功率。上例两区的 10 µJ 全部输入合成传感器，
热容 1 mJ/K，至定温浴热导 10 W/K。逐段对线性功率积分指数响应，
微分热平衡方程查找段内极大值。峰值温升 3.691 mK，出现在 406.662 µs。
全程 1 ms 平均功率只给出末端 1.000 mK，此时分段模型已经降到
0.01865 mK。该项仅为单向集中参数核验，无压力反馈。

### Return timed heat to the solid / 分时返热至实体

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_ramps
python -m benchmarks.shoe_ramps --method Radau
```

From the same preheat, start both trials with zero friction power.
Iterate the pressure-step averages and the piecewise linear sources
separately. Transfer both one-sided powers to nodes and restart the
thermal integrator at each mechanical break in the timed trial. To
compare consecutive sources on changing event grids, merge the knots
and integrate absolute power differences per node, splitting at sign
changes. Sum over time and nodes to test against 10⁻¹⁴ J. Inspect
`status` and each `iterations` entry. The drive is 10⁷ N/m, returning
all friction heat to the solid. Pressures still interpolate linearly
between thermal samples. Bulk shear loading is omitted.

从相同预热终态及零摩擦功率开始，分别迭代压力步平均功率和分段
线性功率。分时算例将跳变两侧功率分别传给热节点，在每个力学
分段重启热积分。前后两次事件网格可不同，取时间节点并集，逐点
积分功率差绝对值，在变号处切分，全部时段与节点相加后与
10⁻¹⁴ J 比较。查看 `status` 和各轮 `iterations`。驱动刚度 10⁷ N/m，
摩擦热全部输入实体。压力仍在热采样间线性插值，未考虑实体剪切载荷。

Eight synthetic nodes, one step per hold, level two. Both integrators
took two iterations and gave about 0.521497 nJ. The largest absolute
change at pressure endpoints from resolving power was 1.12×10⁻¹¹ K
(DOP853) and 1.13×10⁻¹¹ K (Radau). Absolute states including preparation
differed between integrators by up to 1.23×10⁻⁷ K. Even close agreement
of the changes leaves their accuracy unresolved.

合成八节点、每浴一步、面细分两级。两种积分器均迭代两次，入热约
0.521497 nJ。分时返热相对平均返热的压力端点最大绝对温差分别为
1.12×10⁻¹¹ K（DOP853）和 1.13×10⁻¹¹ K（Radau）。含预热的绝对温度
在两种积分器之间差至 1.23×10⁻⁷ K。虽温差接近，其准确度仍未决。

### Compare temperatures between events / 分段内温度对照

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.shoe_ramp_holdout
python -m benchmarks.shoe_ramp_holdout --n 2 --samples 16
```

Reuse one DOP853 preheat state across the two heat treatments and both
integrators. Hold out a 295, 330, 300 K bath sequence. Compare all eight
nodes at the same 32 sample times per 1.25 ms hold, even when mechanical
events shift. Sample numbers start at one and node indices at zero.
The first command takes one pressure step per hold. Both integrators
found the largest sampled absolute change at sample 27 on node 7, with
timed minus averaged power giving about −0.621 nK. The largest absolute
endpoint change was only 0.00574 nK. The two solvers differed by less
than 0.0013 nK on these samples.

两种热源处理、两种积分器共用一个 DOP853 预热终态。另取 295、330、
300 K 热浴留出序列。即使力学事件时刻改变，每段 1.25 ms 仍按相同
32 个时刻比较全部八节点。采样从 1 计，节点从 0 计。首条命令每段
一个压力步，两种积分器都在第 27 次采样的 7 号节点取得最大绝对
温差，分时减平均约 −0.621 nK。端点最大绝对温差仅 0.00574 nK。
这些采样上两种积分器相差小于 0.0013 nK。

With two pressure steps the same sample and node gave −0.506 nK.
Pressure interpolation and power averaging both change with subdivision.
These sampled differences leave spatial and continuous-time accuracy
unresolved. / 每段两个压力步，同一采样和节点变为 −0.506 nK。细分
同时改变压力插值和功率平均，采样差异无法定界空间或连续时间误差。

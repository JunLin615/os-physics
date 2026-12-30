# Pressure guesses inside a bath / 浴内子步试压

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_tree` after local
installation. Each line describes one synthetic study. At every substep
restart each solved parent twice, with 0 and 50 MPa initial guesses.
Carry temperature and reconstruct elastic stress. There is no preload
change or frictional memory. Keep even nearly identical paths separate.

安装后从仓库根目录运行上方命令，每行一组合成算例。每个已解父状态在下一
子步都尝试零与 50 MPa 两种迭代初压，继承温度并重建弹性应力，不变更预载，
无摩擦记忆。近似重合的路径也分别保留。

| Case / 工况 | Step / 步长 (s) | Complete paths / 完整路径 | Largest sibling temperature difference / 同父最大温差 (K) |
| --- | ---: | ---: | ---: |
| Uniform warm / 恒温暖浴 | 0.5 | 4 | 11.331788 |
| Uniform warm / 恒温暖浴 | 0.25 | 16 | 0 |
| Reversal / 换浴 | 0.25 | 16 | 2.17e−10 |

For the [uniform coupon](assembly.md#can-a-warm-shoe-close-its-own-gap--暖浴能自行闭合间隙吗)
with no background conduction, the detached continuous solution stays
at 300 K. After a detached first half second, trials 2 and 3 end at 300
and 311.331788 K. Both guesses miss the 308.835676 K intermediate root
from independent axial force and heat balance (`shoe_branches.roots`).
Starting hot on the numerical branch instead gives about 317.596812 K
at 1 s. No such split was seen with quarter steps.

均温试件脱开后无背景导热，连续解保持 300 K。前半秒脱开后，编号 2 和 3
的后半秒试算分别得到 300 和 311.331788 K。按独立轴向力与热量平衡还应有
308.835676 K 中间根，两种初值都漏掉了它。若第一步已落在高温数值分支，
末温约 317.596812 K。步长缩至四分之一秒时未见分叉。

For the [reversal](shoe_alignment.md) (2×2×1, 5.04 µm gap, 290 then
320 K), sibling signed pressures differ by at most 3.09e−5 Pa. Yet the
largest whole-face disagreement over 0.25–0.75 s is 38.253 mm² ms
against an independently assembled same-mesh DOP853 reference sampled
eight times per bath. Sampling and spatial errors remain.

换浴试件（2×2×1，间隙 5.04 µm，先 290 后 320 K）同父有符号压强差不超过
3.09e−5 Pa，但与独立组装的同网格 DOP853 参照（每浴八段）相比，
0.25–0.75 s 全接触面最大差异仍达 38.253 mm² ms。采样与空间误差仍在。

`explore` counts all attempted edges against `max_trials` before solving
(2 + 4 + 8 + 16 = 30 for four binary steps). Indices into `trials` start
at zero. Failed trials have no children. Sibling peaks compare endpoint
nodes, signed differences take second minus first, heat is positive to
the bath. SI units throughout. A finite seed tree cannot certify uniqueness.

`explore` 求解前按完整树核对 `max_trials` 预算（四步二叉共 30 次）。
`trials` 编号从零开始，失败节点保留且不再分叉。同父峰值取步末节点最大
绝对差，有符号差取后减前，向浴传热为正。输出采用国际单位。有限试压树
不能证明唯一性。

## Where does the missed root go? / 漏根如何延续？

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_continuation`.
In the uniform coupon only, let s and t be successive rises above 300 K,
and F(t) = 0.4e−6 max(t−5,0)/(1/5e8+1/3.5e8) in N. Balance in joules is

    2(t−s) − 4e−7 [300+(s+t)/2] [F(t)−F(s)] = 0.01 Δt F(t)(20−t).

Keep the open solution when admissible and solve the engaged quadratic in
t−5 for nondecreasing temperatures up to 320 K. Near a repeated root
the discriminant check raises an unresolved error. Two 0.5 s steps give
five scalar paths. The middle first root 308.835676 K leads to 316.745839 K.
Each P1 comparison restarts from the scalar predecessor and seeds the
endpoint pressure. At the first middle root P1 returns 300 K even with
that seed, missing 315.879 N. Its next independent restart agrees within
2e−9 K. Four 0.25 s steps retain only 300 K, consistent with zero heat
transfer across the initial gap. These roots concern implicit discretization.

仅限均温试样，s、t 为相邻时刻相对 300 K 的温升，F 为牛顿，方程各项为焦耳。
分离时保留可行的开离解，接触时解关于 t−5 的二次方程，限单调升温至 320 K，
近重根报未解。两个半秒步有五条标量路径，中间根 308.835676 K 延续到
316.745839 K。每步均用标量前态独立重启 P1，按终态压强初始化，第一步中间根
仍回到 300 K，少 315.879 N。下一步独立重启相差小于 2e−9 K。这条路径未由
P1 连续复现。四个四分之一秒步只剩 300 K，与初始间隙无传热一致。

## Partial contact near a fold / 局部接触与近重根

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_folds`. Keep the
same synthetic coupon, now holding the left face at 300 K and tying
only the right face thermally. For a right rise t in K, let f be the
fraction of right vertices in each tetrahedron, V its volume in m³ and
σ its axial stress in Pa. Independent dense P1 mechanics uses the clipped
triangle moments of `shoe_ode`. The free face has 1 J/K lumped capacity,
0.05 W/K conduction to the left and F N compressive load. Its step is

    dt = [t + Σ V f (300 + f t/2) 2e−5 σ] / [0.01 F (20−t) − 0.05 t].

Differentiate equilibrium on the positive contact region. The moving
boundary term vanishes there because pressure is zero along the cut.
Bracket a stationary step in the 312–317 K interval, then solve on
either side. The 1.520535833 s minimum at 314.126049 K is numerical.
Multiplicity at tangency and intervals without sign changes remain
unresolved. At 10 µs above this estimate the contacting roots are
314.113675 and 314.138431 K. Substitution into the production solid and
face operators gives free-plane residuals below 1e−10 J. The zero seed
stays at 300 K and the 50 MPa trial fails to converge in 100 iterations. At 0.1 s
above the estimate that trial reaches 315.367647 K. This checks a
single implicit step on six tetrahedra. No claim of complete enumeration,
mesh convergence or physical jump follows. The continuous detached
solution stays at 300 K.

运行上方命令。合成试件左面恒定 300 K，仅右面等温。t 为右面温升，f 为各
四面体中右面节点的比例，V 为体积，σ 为轴向应力。右面集中热容 1 J/K，
向左热导 0.05 W/K，压紧力 F。独立组装稠密 P1 力学，沿用 `shoe_ode`
三角形截面积分。切线上压力为零，平衡求导时移动边界项消失。在 312–317 K
内估计步长极小值为 1.520535833 s（314.126049 K），两侧分别求根。
相切重数与未变号区间保留为未解。增加 10 微秒后两接触根为 314.113675 和
314.138431 K，代回主程序实体及面传热算子，自由面热量残差均小于 1e−10 J。
零初压停在 300 K，50 MPa 初压在 100 次内未收敛。增加 0.1 秒时后者得到
315.367647 K。仅核对六个四面体的一步离散，未证明根枚举完整或网格收敛。
连续脱开解保持 300 K，不能据此推断实际跳变。

### Following the split / 双根后续

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_paths`.
Take each of the two roots 10 µs above the estimated fold as the start
of a separate second step. Use the **change** in stress and the midpoint
temperature across this step in the reversible term. The two right-face
temperatures start 0.024756 K apart. After 0.05 s the gap grows to
0.025100 K. Choosing 0.20 s instead gives 315.945071 and 315.966269 K,
only 0.021198 K apart. These durations are alternatives. For each of the
six restarts the production solve from zero pressure guess agrees within
1e−8 K. It receives the prior temperature from the independent dense
calculation. This does not demonstrate continuous recovery of either
contact branch from 300 K. The detached solution persists.

采用折点上方 10 微秒的两个根，分别作为第二步初态。可逆项用这一
步的应力增量和中点温度。右面温差从 0.024756 K 变为步长 0.05 秒时的
0.025100 K。若改用 0.20 秒，则分别为 315.945071 和 315.966269 K，
相差 0.021198 K。各步长为替代方案。六次主程序零初压重启与稠密
计算相差均小于 1e−8 K。重启温度由独立计算给定，尚未从 300 K
连续复现这两条接触路径，脱开解仍然存在。

### Continuous seeded solves / 给定试算场后连续复算

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_seeded
python -m benchmarks.shoe_seeded --emit lower | os-physics - --fields history_K
```

For a local `clip_P1` stop with zero `initial_Pa`, supply an optional
`stop_feedback.first_trial_K` vector of positive nodal temperatures in
assembly order. This guesses the **end** of the first interval to initialize
signed pressure and, when enabled, reversible power. The initial temperature,
stress, storage ledger and iteration tolerances stay unchanged. Remove the
vector before running the scalar pressure study. Inspect the recorded trial,
pressure and heat mismatches and energy balance before interpreting a path.

With either independent root as the first estimate, the production solve
starts at 300 K and runs both intervals continuously. All six second
endpoints agree within 1e−8 K. Giving the solver the first root checks its
consistency only. Perturbing either estimate by ±0.001 K leaves all four
trials unresolved after 100 iterations. No automatic root discovery or
physical selection follows.

局部截面接触 clip_P1 且 initial_Pa 为零时，可按装配节点顺序给出正温度
向量 first_trial_K，估计第一步末态，用以初始化有符号压力及可选可逆功率。
初温、初应力、储热账和收敛门槛不变。比较标量初压前先移除此向量。
应检查试算场、压力与热残差和能量平衡。给定任一独立根后，主程序从
300 K 连续推进两步，六个末态偏差均小于 1e−8 K。首步仅验证根的一致性。
将各根扰动 ±0.001 K，四次均在 100 次内未解，尚不能自动找根或判定物理路径。

### Searching without supplied roots / 未知根值的搜索

```sh
python -m benchmarks.shoe_search
python -m benchmarks.shoe_search --dt-s 1.520535832640562
```

For the same fixed-left coupon only, evaluate the right-plane heat residual
using production mechanics and face integration. On the default 312–317 K
interval both endpoint values are positive (2.57 and 5.12 J). A bounded
minimum search finds −92.79 µJ inside. Split there and bracket both roots,
then feed each candidate into a continuous solve with another 0.1 s step.
The temperatures agree with the separate dense calculation to 1e−8 K.
At the shorter step above the estimated minimum lies inside the 1e−9 J
tolerance and multiplicity remains unresolved. Choose `--tolerance-J`
according to numerical uncertainty. This search assumes a single valley
within the chosen bounds. It cannot exclude other roots or identify a
physical jump. The detached 300 K solution remains available.

仍限左面恒温的同一试件。用主程序的力学和面传热算子求右面热残差。
默认 312–317 K 两端均为正（2.57 和 5.12 J），区间内寻得极小值
−92.79 微焦。由此分段夹根，再分别连续推进至下一步（0.1 秒），
与另行组装的稠密结果相差小于 1e−8 K。上方短步算例极小值在
1e−9 J 容差内，重数未解。可按数值不确定性修改容差。搜索假定
所选区间只有一个谷底，不能排除其他根或判定物理跳变。仍有 300 K 脱开解。

### Both faces free to warm / 两端均可升温

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_free`. Remove the
left thermostat and retain one temperature per end face. Each plane has
1 J/K lumped capacity. The 0.05 W/K axial heat flow now enters the left
balance and leaves the right, cancelling in the total. Project centroid
reversible work to the two planes with complementary tetrahedral weights.
Differentiate the clipped elastic equilibrium with respect to **each**
plane temperature. Seek a zero of both residuals and the determinant
of their 2 × 2 tangent. The resulting local fold estimate is 1.239282777 s
at 300.807216 and 313.751356 K.

At an extra 10 µs, solve the left balance for each trial right temperature,
then bracket either side of the estimated turn. The two contacting pairs
are (300.806283, 313.735812) and (300.808162, 313.766909) K. Passing each
as a first trial to the production assembly gives the same temperatures
within 1e−8 K. The 300 K detached solution persists. The determinant test
does not certify multiplicity or completeness. Endpoints within 1e−9 J
and brackets without sign changes remain unresolved. The same six
tetrahedra, tied faces and implicit step are still assumed.

取消左端恒温，各端面各用一个温度自由度，集中热容均为 1 J/K。
轴向热导 0.05 W/K，对两面热账贡献相反。按单元两侧节点份额分配
可逆热，分别对两端温度求接触平衡导数。联立两项残差和二阶切线矩阵
行列式为零，局部折点估计为 1.239282777 秒，温度 300.807216、
313.751356 K。步长增加 10 微秒后，对每个右面试温先解左面热平衡，
再在转折两侧夹根。两对接触温度如上，送入主程序试算后相差均小于
1e−8 K。仍有 300 K 脱开解。行列式条件不能证明重数或根的完整性，
端点残差在 1e−9 J 内或未变号时仍报未解。限同一六四面体等温端面隐式步。

### Untied contact temperatures / 非等温接触面

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_face`. Keep the six
tetrahedra, 300 K start and 320 K bath. Remove both face ties. Assemble
eight independent heat balances with lumped storage, centroid reversible
work and conduction. The dense reference uses exact cubic barycentric
moments on the compressed portion to integrate pressure times two basis
functions. Apply this matrix to the **nodal** bath differences. Summing
by plane at tied trial temperatures recovers the preceding two balances.

At 2.5 s three seeds yield detached, partial (79.4031 mm²) and full
(100 mm²) contact. Partial contact spans 307.702–319.657 K at the shoe.
Full contact reaches 320.822 K despite a global imbalance below 1e−9 J.
The consistent face matrix mixes neighboring temperatures. A positive
nodal inward load does not imply inward flux at that vertex. Retain this
overshoot as a discretization warning. Substitution as first trials in
the production solver agrees within 1e−8 K. At 1.5 s both warm trials
remain unresolved. No proof of root completeness, physical accessibility
or space/time convergence follows from these synthetic implicit steps.

运行上方命令。保留六个四面体、300 K 初温和 320 K 热浴，解除两端
等温约束，分别平衡八节点的集中储热、重心可逆热和导热。独立稠密
计算用受压区三次重心矩对压力乘两个基函数积分，再作用于逐节点温差。
等温试值下按面求和可还原上节两式。

2.5 秒步三组初猜得到脱开、部分接触（79.4031 平方毫米）和全面接触
（100 平方毫米）。部分接触面温为 307.702 至 319.657 K。全面接触
总账误差小于 1e−9 J，仍有节点达到 320.822 K。面矩阵耦合相邻温度，
节点积分载荷为正不能说明该顶点局部吸热。保留超温作为离散误差警示。
代入主程序作首步试值，温差小于 1e−8 K。1.5 秒两组升温初猜均未解。
合成隐式步不能证明已找全根、物理上能到达或时空已收敛。

### Change baths after the untied step / 非等温初步之后换浴

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_face_cycle`.
Start separately from each of the three 2.5 s discrete solutions above.
Switch the bath to 290, 320 and 290 K for 0.25 s each. Subdivide each
hold into 1, 2 or 4 equal steps. Carry all eight temperatures and recover
the previous elastic stress for the reversible term, using the mean of
both endpoint absolute temperatures in each element. Seed the dense
solve with its last state and substitute each result into the production
step. An unresolved row terminates that path.

The detached branch stays at 300 K. Final contact areas on the initially
partial branch are 56.73, 42.03 and 33.61 mm², with net inward heat
−1.824, −2.267 and −2.476 J. On the initially full branch they are
100, 99.65 and 96.08 mm². The first step and mesh are fixed. Small
substitution errors do not establish time convergence, uniqueness,
physical reachability or removal of the initial bath overshoot.

按上方命令，从 2.5 秒的三个离散解各自出发，热浴依次切换到 290、320、
290 K，各保持 0.25 秒，每段分别等分 1、2、4 步。传递八个温度，重算
上一步弹性应力，可逆项取单元两端时刻绝对温度均值。稠密求解从上一步
开始，将各步结果代回生产算子，未解则停止该路径。脱开支保持 300 K。
初始部分接触支末面积依次为 56.73、42.03、33.61 mm²，累计向内热量
−1.824、−2.267、−2.476 J。初始全接触支末面积为 100、99.65、96.08 mm²。
首步和网格固定，代回误差小不能证明时间收敛、唯一性、物理可达性或
首步温度超调已消除。

### Continuous time after the switch / 换浴后连续时间对照

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_face_rates`.
Keep the initial roots and spatial mechanics above. Differentiate
elastic equilibrium on the clipped face, including the resulting
stress Jacobian in the thermal capacity matrix. Integrate temperature
and cumulative inward heat by DOP853, restarting at each switch.
Relative tolerances 1e−6 and 1e−9 give final areas within 0.00003 mm².
The tighter run gives 0, 25.21144 and 83.67842 mm² and net heat
0, −2.67313 and −7.74105 J. Even four implicit steps per hold
overestimate the partial branch area by about 8.40 mm². This changes
the time integrator only. The same clipped mechanics and coarse mesh
remain, and the initial 2.5 s roots are imposed.

按上方命令对裁剪接触面的力学平衡求导，将应力导数计入热容矩阵。
DOP853 积分温度和累计向内热量，每次换浴重新启动。相对容差
1e−6 与 1e−9 得到的末面积相差不到 0.00003 mm²。较严容差下三支末面积
为 0、25.21144、83.67842 mm²，净热量为 0、−2.67313、−7.74105 J。
每段四个隐式步仍高估部分接触支约 8.40 mm²。仅独立比较时间积分，
沿用相同裁剪力学、粗网格及指定的 2.5 秒初始解。

### Transfer to a finer mesh / 传递至细网格

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_face_mesh`.
Take each synthetic eight-node root at 2.5 s and split every edge of
the brick into 1, 2 or 3 equal parts. Interpolate within the original
P1 tetrahedra. This preserves the volume integral of temperature and
therefore sensible heat at constant capacity. Recompute elastic equilibrium
on each mesh. Stored elastic energy and stress may change. The 0.82231 K
overshoot on the full branch persists by construction. The part of the
right face above 320 K covers 2.82898 mm² at every resolution, computed
by clipping each triangle at the bath temperature.

Start the preceding DOP853 bath cycle from these **imposed** temperatures
(`transferred`, relative tolerance 1e−7). Areas in mm² are shown at
transfer and after the three holds. The detached solution stays at 300 K.

以下面积单位为平方毫米，分别列出传递后重平衡与三次换浴后的结果。
脱开解保持 300 K。

| Nodes / 节点 | Partial start / 部分初态 | Partial end / 部分末态 | Full start / 全面初态 | Full end / 全面末态 |
|---:|---:|---:|---:|---:|
| 8 | 79.403 | 25.211 | 100 | 83.678 |
| 27 | 81.563 | 56.872 | 100 | 98.579 |
| 64 | 80.288 | 78.109 | 100 | 100 |

Separately, `retry` uses the transferred temperatures as initial guesses
for the 2.5 s step from 300 K. The two warm guesses stall at 27 nodes
with maximum nodal residuals 0.176 and 0.164 J. At 64 nodes both approach
the detached solution and the solver reports failure on this run
(SciPy 1.18.1). Failed candidates are retained without continuing them.
Solver status may vary. Neither absence of warm roots nor spatial
convergence follows. The time integration reuses the same spatial model.
Tests check uniform compression against axial compliance in series and
a partial patch against production stress and clipped heat integration.

运行上方命令，将合成八节点 2.5 秒解按原四面体分片线性插值到各边
等分 1、2、3 份的网格。常热容下保持显热积分，弹性平衡重新求解，
应力及弹性能可变。全面接触支的 0.82231 K 超调随插值带入，逐三角形
按浴温裁剪，右面超过 320 K 的区域均为 2.82898 平方毫米。
`transferred` 用指定温场开始上节 DOP853 循环，相对容差 1e−7。

`retry` 另以插值温场作初猜，从 300 K 重求 2.5 秒首步。两组暖初猜在
27 节点停滞，最大节点残差分别为 0.176 和 0.164 J。64 节点均趋近
脱开解，本次求解器仍报告失败。保留失败候选并停止相应重求路径。
求解状态可能随环境变化，不能排除暖解，空间收敛仍未确定。时间积分
沿用相同空间模型。测试以杆与挡块串联柔度核对均温压缩，另用生产
算子对照部分接触下的应力和裁剪热流。

### Same initial heat, different capacity / 同初始显热与不同热容矩阵

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_capacity --divisions 1 2 3
```

Transfer the same partial root and keep the contact, reversible work
and DOP853 integration unchanged. Replace only the diagonal sensible
heat capacity with the consistent P1 matrix. Element entries are
10⁶ V (1+δᵢⱼ)/20 J/K for volume V in m³. Row sums agree, giving
12.41285349 J relative to 300 K on all meshes. The independent integral
of (x/L)² checks the quadratic form. Cumulative inward heat minus sensible
change is reported as inferred reversible work, without a separate work
integration.

| Nodes / 节点 | Final area, lumped / 集中末面积 mm² | Consistent / 一致末面积 mm² | Cumulative heat, lumped / 集中累计入热 J | Consistent / 一致累计入热 J |
|---|---:|---:|---:|---:|
| 8 | 25.211 | 55.101 | −2.67313 | −2.22792 |
| 27 | 56.872 | 74.873 | −2.25572 | −2.11520 |
| 64 | 78.109 | 87.470 | −2.14099 | −2.04117 |

The gap narrows but neither sequence demonstrates spatial convergence.
The coarse initial root itself still uses lumped capacity.

传递同一部分接触初态，仅将显热项的集中热容替换为上式一致矩阵。
保持接触、可逆功和积分方法相同。矩阵行和相同，各网格相对 300 K 的
显热均为 12.41285349 J。用 (x/L)² 的独立体积分核对二次型。累计入热
减显热变化给出反推的可逆功，未单独积分该功。两列面积差缩小，尚未
证明空间收敛。初始粗格隐式根仍用集中热容。

### Integrate reversible work / 沿历程积分可逆功

```sh
python -m benchmarks.shoe_work
python -m benchmarks.shoe_work --scheme consistent
python -m benchmarks.shoe_work --rtol 1e-10 --panels 256
```

For the partial root sample the dense DOP853 trajectory within each
0.25 s hold. Recompute stress and sum α V times average absolute
element temperature times stress increment over each panel. This
bypasses the stress tangent and does not infer work by subtraction.
It shares the mechanical solver and temperature trajectory. Compare
cumulative inward heat minus sensible change minus this work.

With consistent capacity on eight nodes the final 64-panel work is
0.011474514 J. Using only hold endpoints leaves a 6.60e−8 J imbalance,
versus 1.66e−11 J with 64 panels per hold. With lumping, the final
imbalance changes from +1.62e−10 to −6.83e−10 J between 32 and 64
panels. At relative tolerance 1e−10 it is −6.63e−10 J with 256 panels.
The residual is not monotone. These checks do not isolate the remaining
integration and mechanical errors.

取部分接触支每段 0.25 秒的连续插值温度历程，重算应力。逐小段按单元
绝对温度均值乘应力增量、热膨胀系数与体积求和，避开应力切线和热账反推。
共用力学求解与温度轨迹。以累计入热减显热变化再减该功核算残差。
八节点一致热容每段 64 等分，累计功 0.011474514 J，残差由仅用换浴端点的
6.60e−8 J 降至 1.66e−11 J。集中热容 32 和 64 等分残差为 +1.62e−10、
−6.83e−10 J，相对容差 1e−10 时 256 等分仍为 −6.63e−10 J。变化不单调，
尚未分离积分与力学误差。

### Separate the time step from the force residual / 分离时间步与力残差

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_work --panels 128 --rtol 1e-10 --max-step-s .01 --tolerance-N 1e-11
```

Keep the initial root fixed. On the eight-node lumped history cap
each DOP853 step at 250, 10 and 2.5 ms. Final signed imbalances with
128 work panels per hold are −6.0983e−10, +7.1374e−11 and +7.0479e−11 J.
The last two areas differ by less than 1e−9 mm². The force threshold
is the Euclidean norm on free coordinates during the history and
stress reconstruction. Changing it from 1e−10 to 1e−11 N left the
reported imbalance unchanged at the displayed precision. At 2.5 ms,
halving the panel count to 64 gives +2.8195e−10 J. This isolates a
step-size effect for one trajectory. It provides no general error bound.

保持初始根不变，集中热容八节点换浴过程分别限步 250、10 和 2.5 毫秒，
每段功积分 128 等分。末态有符号热账差依次为 −6.0983e−10、+7.1374e−11、
+7.0479e−11 J，后两者末面积差小于 1e−9 mm²。换浴与应力重算时自由坐标
力残差二范数门槛从 1e−10 收到 1e−11 N，所列热账差在显示精度内不变。
2.5 毫秒限步改为 64 等分，热账差为 +2.8195e−10 J。仅说明该条历程的
步长效应，不构成一般误差界。

### Changing capacity in the first step / 改变首步热容

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_blend --steps 16
```

At a fixed 2.5 s first step mix the two sensible capacities as
(1−f) C_lumped + f C_consistent. Every solve starts physically from
300 K. Only the nonlinear initial guess comes from the preceding solve.
The detached state continues to f=1. The initially partial state exceeds
the bath by 0.118 K at f=0.125 and 0.575 K at f=0.25. Both warm sequences
stall at f=0.375 near 0.04 J maximum nodal residual.

To pass a turn in f, prescribe temperature at zero-based node 3 instead.
Solve eight balances for the seven other temperatures and f. Sampling
17 temperatures between the two warm lumped roots gives f near zero
at both ends and a sampled maximum 0.326157 at 314.192 K. The maximum
nodal residual stays below 2e−12 J on this run. Fractions within 1e−10
of an endpoint can stray outside [0,1] by roundoff. This sampled path
suggests a fold. It neither locates the exact turning point nor excludes
other warm roots. These are implicit solutions, not a physical heating
trajectory.

首步固定 2.5 秒，以 f 线性混合集中与一致显热矩阵。物理初态始终为
300 K，仅将上个解用作非线性初猜。脱开解延续到 f=1。原部分接触支在
f=0.125、0.25 时分别超浴 0.118、0.575 K。两个暖初猜均在 f=0.375
停滞，最大节点残差约 0.04 J。

改指定从零编号的节点 3 温度，用八个平衡方程求另七个温度与 f。
两个集中热容暖根之间取 17 点，两端 f 接近零，采样最大值为 314.192 K
处的 0.326157，最大节点残差小于 2e−12 J。端点保留 1e−10 的浮点
容差。采样提示折返，未定位精确折点或排除其他暖根。隐式解列不能
证明实际加热可达。

### Restart the first untied interval / 从冷态重算非等温首段

```sh
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.shoe_face_replay
OPENBLAS_NUM_THREADS=1 python -Werror -m benchmarks.shoe_face_replay --relaxation .5
```

Start all eight nodes at 300 K and use the three 2.5 s endpoints
only as first trial fields. Use the native solver for 1, 2 and 4
equal steps with a 320 K bath. Recompute the eight nodal balances
by dense mechanics. Also insert the arithmetic midpoint of each step,
recover its contact and stress, and test both half balances in joules.
The straight path is a diagnostic. The separate refined solves are
free to change it.

At either relaxation the two warm single steps import 12.400 and
18.258 J. Their largest absolute local residuals are below 1e−12 J.
The straight paths leave half-step defects of 2.164 and 3.489 J,
with midpoint contact areas 0 and 10.075 mm² respectively. The refined
runs import zero heat and stay within 1e−9 K of the detached constant
solution. This continuous solution follows directly from the open
gap, zero gradients and zero stress change. The test checks synthetic
branch selection on this mesh. It cannot exclude other discrete roots.

各次从八节点 300 K 出发，三组末温只作首步初猜。主求解器分别走一、
二、四步。稠密力学另算逐节点热账，并在每步两端的算术中点重算接触
和应力，检验两段能量。两种松弛下一步暖根吸热 12.400 和 18.258 J，
逐节点余量小于 1e−12 J，但沿直线插值的半步余量达 2.164 和 3.489 J。
独立细分则均无吸热，回到开隙、无温差、无应力变化的恒定冷解。
仅检验该合成网格上的选根，无法排除其他离散根。

### Compare nodal starts through the installed analysis / 安装版比较节点初猜

```sh
python -m benchmarks.shoe_face_replay --emit 1 | os-physics --analysis stop_starts - --fields solved,pairs
python -m benchmarks.shoe_face_replay --emit 2 | os-physics --analysis stop_starts - --fields solved,pairs
```

On a fixed assembly grid supply `first_trials_K` in place of the
pressure list. Each distinct field contains one positive absolute
temperature per node in assembly order. Use a clipped P1 stop with
zero initial pressure and omit the model's single first trial.
Only the first iteration changes. All trials start from the same
physical state. Supply two or more fields, or one or more with
`tolerances_Pa`. Failed solves remain in trials. Pairs cover solved
histories only. Adaptive pressure restart remains separate. In the synthetic example all three trials solve on
both grids. The largest pair difference changes from 20.822 K and
341.740 N to below 3e−11 K and zero force difference. Agreement
after one refinement does not establish uniqueness.

在固定装配网格上用 first_trials_K 取代压力列表，按装配节点顺序给出
不同的正绝对温度场。使用切分一阶接触面，初压为零，模型内省去
单个首步初猜。只改迭代初猜，物理初态相同。至少两组场，联合压力
容差扫描时允许一组。失败仍记录，仅配对已解历程。不与自适应压力重启合用。示例的一步最大差为 20.822 K 和 341.740 N，
两步时小于 3e−11 K 且力差为零，不能由此证明唯一性。

### Follow the same first guess through refinement / 同一首步初猜逐级加密

```sh
python -m benchmarks.shoe_face_replay --emit 1 | python -c 'import json,sys; print(json.dumps(dict(json.load(sys.stdin),halvings=2)))' | os-physics --analysis stop_starts - --fields complete,changes
```

With first_trials_K and positive integer halvings, solve each grid
from the original initial state. Reuse each field as a guess for the
first endpoint, whose time changes. Bisect every interval, repeat its
bath temperatures and source factors, and linearly interpolate fixed
temperature histories. Each level reports its own failures. Changes
use only guesses solved on both adjacent levels. Complete means all
trials solved, without implying convergence or uniqueness.

Compare temperatures and compressive forces at common endpoints.
The reported time, node and signed difference locate the largest
absolute temperature change. All changes are fine minus coarse.
For stop heat, add both child energies before subtracting the parent.
Positive heat leaves the body. In the example the two warm guesses
change by −19.657 and −20.822 K on the first refinement and their
outward energies increase by 12.400 and 18.258 J as heating disappears.
Neither comparison checks between-grid peaks.

以相同的物理初态在各档独立求解。同一初猜用于各档首步末端，该时刻
随网格改变。间隔内保持热浴和热源系数，固定温度历程按线性插值。
保留各档失败，只对相邻两档都解出的初猜比较。complete 仅表示全部
试算成功。温度和压力合力用共同时刻，限位流出热量先合并两个子步。
细减粗，一次折半后两个暖初猜的最大温差分别为 −19.657 和 −20.822 K，
加热消失，流出热量增加 12.400 和 18.258 J。不检查保存点间峰值。

### Which warm guess repels the iteration? / 哪个暖解排斥迭代？

```sh
python -Werror -m benchmarks.shoe_face_iteration --probe
python -Werror -m benchmarks.shoe_face_iteration --perturbation 1e-5
python -Werror -m benchmarks.shoe_face_iteration --dt 1.5
```

At the cold start, solve the eight-node equation for the next iterate y
from trial x, both as rises. Let C be lumped capacity, H conduction,
B(x) the compressed-face heat transfer matrix, W(x) reversible energy,
and D the step duration. At a fixed point x=y the linearization is

    (C + D(H+B)) dy = D dB (20−x) − dW.

Use the mechanical tangent and integrate pressure variation against
the fixed driving temperature on each compressed subtriangle. The cut
moves, but pressure vanishes at its edge. Differentiate both midpoint
temperature and stress in W. The production iteration actually updates
pressures and reversible loads. Its nonzero eigenvalues at unit relaxation
are the same because reversing the product of the two derivative maps
preserves them. Half relaxation maps λ to (1+λ)/2, including extra
zero modes in the pressure and load space.

At 2.5 s the three spectral radii are .001262, 1.943794 and .421081.
Central differences at 0.0001 K agree within 2e−10 per entry. The
partial root has a positive leading eigenvalue above one even after
half relaxation. Normalize its eigenvector to +1 at the largest absolute
component. Changing only the first guess by −0.0001 and +0.0001 K times
this vector sends the native solve to cold and full contact in 20 and
40 iterations respectively on the tested stack. Both signs around
full contact return to full contact. These are iteration properties.
The continuous detached solution and the unresolved warm searches
at 1.5 s remain unchanged.

对八节点末温试值到下一次试值的映射求导。在受压子三角形上积分压力
变化乘以固定的温差，移动边缘压力为零。可逆能量同时计入中点温度
和应力导数。生产迭代按相反次序更新压力与可逆载荷，非零特征值相同。
2.5 秒时部分接触解的主特征值为 +1.943794，半松弛后仍大于一。
主向量绝对值最大分量归一为 +1，仅将首步初猜沿此方向加减 0.0001 K，
负向回到冷态，正向进入全接触。全接触解附近两向均回到暖解。仅描述
数值迭代，不代表真实升温；1.5 秒两次暖解搜索仍未决。

# A missed change between baths / 浴温之间遗漏的变化

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.tank_law
python -m benchmarks.tank_law --emit | python -m os_physics.tank_checks
PYTHONPATH=.:tests python -m unittest test_tank_law
```

Use `os_physics.tank_law.bath_weights(times_s, training_K, holdout_K)` for
`weights` or `wall_weights` in [tank_scale](calorimetry.md). For normalized
interval midpoint u on the full clock span, each extreme bath gets three
coefficients weighted by (1−u)², 2u(1−u), u². Supply bounds on six
coefficients per fitted fraction, cold first then hot. The middle coefficient
controls curvature. Interpolate linearly in bath K, with the held run last.
This uses piecewise constant interval powers. It rejects extrapolation and
does not infer whether the data constrain all coefficients.

The synthetic study trains at 300 and 320 K, holding out **all** 310 K
temperatures and indications. It uses independent temperature ODE integration
from `benchmarks.tank_scale.observations`, direct polynomial inputs, two
linear meter baselines and external standards. Power errors have assumed
pairwise correlation 0.3. No random draws are added. The emitted request
replays the third row through the same solver.

| Case / 算例 | Held power score / 留出功率分数 | Export error J / 净输运偏差 J | Probe RMSE K / 探头均方根误差 K |
|---|---:|---:|---:|
| Polynomial / 多项式 | <1e−12 | <1e−8 absolute | <1e−8 |
| Hidden / 隐含变化 | <1e−12 | +1.48713 | 0.02662 |
| Hidden with extra checks / 加测 | 2094.99 | +1.48713 | 0.02662 |

With b=(bath_K−310)/10 the hidden case adds (1−b²) times −0.10 to efficiency
and +0.05 to wall fraction on odd zero-based intervals. Training data stay
identical. Checks at 0, 6, 12 and 15 miss every change because the heater
is off at 15. Adding interval 5 exposes +0.832 W total and −0.19467 W wall
prediction errors without refitting on checks. Rank 21/21 and the local
export standard deviation 0.133 J describe the assumed law only.

将上述函数的返回值作为效率或壁面分配权重，按最低、最高浴温各设三个
有界系数。在全程归一化区间中点 u 取二次 Bernstein 权重，中间系数控制
曲率。按浴温线性插值，末行为留出浴，拒绝外推。区间功率分段恒定，秩需另查。

训练浴为 300 和 320 K，310 K 的温度和双表示值全部留出。由直接多项式和独立
温度常微分方程生成合成记录，双表含线性零漂和外部基准，功率误差假定两两
相关 0.3，未加随机扰动。第二条命令以同一求解器回放第三行。

令 b=(浴温 K−310)/10，奇数段效率和壁面比例各增加 −0.10 和 +0.05 乘以
(1−b²)。训练记录不变。从零编号，0、6、12、15 段均漏检，末段停热。
加测第 5 段时总表和壁面表预测偏差为 +0.832 和 −0.19467 W，留出值始终
不参训。秩 21/21 和净输运局部标准差 0.133 J 仅适用于假定规律。

## Where to check next / 在哪里补测

```sh
python -m benchmarks.tank_design --budget 2 --tolerance-W 0.06
python -m benchmarks.tank_design --budget 4 --total-only
PYTHONPATH=.:tests python -m unittest test_tank_design
```

Use the 310 K synthetic bath above with **one contiguous change**. There
are 28 distinct windows on powered intervals 0, 4, 5, 6, 10, 11, 12.
Extending a window through intervening unpowered periods has no effect.
Raise wall fraction by 0.05, with or without a 0.10 efficiency drop.
For each of these 56 cases the independent temperature ODE gives
`export_delta_J` (changed minus nominal over 16 s) and the balance residual
for the change in stored, exported and lost energy less supplied heat.
Meter deltas include gain. Identical baseline drift cancels.

Keep checks 0, 6, 12, 15. Each additional check uses both meters in one
powered interval. `--total-only` uses the total meter throughout. A change
is missed if every absolute indication difference is at most the supplied
tolerance in W. `missed` indexes `records` from zero. All designs are sorted
by largest missed absolute export change (zero if none), then miss count,
then interval indices. At 0.06 W the original pairs miss 12 cases (up to
1.55094 J). Adding 4 and 10 or 4 and 11 leaves four (0.773119 J). Four
extra pairs detect all 56, while total alone misses 28 (0.437917 J).
This finite comparison assumes exact nominal predictions, no noise and
no refitting. It gives no probability or bound for other changes.

在上述 310 K 合成浴中假设一次连续变化。七个加热段形成 28 个不同窗口，
停热期间延伸不影响输入。壁面份额上升 0.05，效率不变或下降 0.10。
用独立温度积分求 56 种情形相对标称的 16 秒净输运变化和能量平衡残差。
示值差含增益，共同零漂抵消。保留第 0、6、12、15 段，每补一段读取双表，
`--total-only` 则全程只看总表。所有示值差绝对值均不超过给定瓦数即漏检。
`missed` 是从零开始的记录索引。按最大漏检绝对输运变化、漏检数、段号升序
列出全部方案。门槛 0.06 W 时原双表漏 12 种，最大 1.55094 J。补第 4、10
或 4、11 段都剩四种，最大 0.773119 J。补四段双表均检出，仅总表仍漏
28 种，最大 0.437917 J。标称值已知，无噪声，未重拟合，不能推断漏检概率
或其他变化的误差上界。

### Checking when the heater is off / 停热时补测

```sh
python -m benchmarks.tank_timing --budget 4 --delay-s 1
python -m benchmarks.tank_timing --budget 4 --delay-s 1 --all-intervals
```

Compare the same 56 changes to a nominal record on the **same** shifted
clock. Each pair averages one second from the selected integer second
plus a single unknown trigger shift shared by both meters and all checks.
Assume zero change outside the run. Each meter has its own fixed residual
zero within ±0.10 W and each reading an additional ±0.02 W error.
A possible miss requires all differences within ±0.06 W simultaneously.
For either shift sign each average is affine in delay. Intersect all
pairwise constraints on each meter's zero, then both meters' feasible
delay ranges. Closed ranges in seconds correspond in order to the
`missed` indices. The two signs can meet at zero.

With ±1 s trigger uncertainty the four additional powered checks leave
up to 1.562915 J undetected. Among all 495 schedules, adding 3, 5, 7, 10
reduces this to 0.785087 J. A shifted off-window can see adjacent heating.
The comparison assumes rectangular windows, common timing and bounded
errors. Independent trigger jitter and refitting are outside it.

同样 56 种变化与同样移时的标称记录比较。从所选整秒加共同偏移开始，
双表积分一秒取均值。试验外变化为零，各表固定残余零偏 ±0.10 W，
各次另有 ±0.02 W 误差。全部差值同时落入 ±0.06 W 才可能漏检。
正负延迟分别处理，平均值随延迟线性变化。每块表各次允许的零偏区间
需两两相交，再取两表共同延迟范围。闭区间（秒）与 missed 逐项对应。
触发偏移 ±1 秒时，加四个加热段仍可漏 1.562915 J。允许停热段后，
495 种安排中补第 3、5、7、10 段可降至 0.785087 J，因为移时可覆盖
相邻加热。限共同移时、矩形窗和有界误差，未计独立抖动或重新拟合。

### If every reading can shift / 每次读数分别移时

```sh
python -m benchmarks.tank_timing --budget 4 --all-intervals --delay-s 1 --independent-readings
python -m benchmarks.tank_timing --budget 12 --all-intervals --delay-s 1 --independent-readings
```

Allow a separate rectangular-window shift for every meter and check.
Keep one residual zero per meter. The possible averaged change at each
check fills the interval spanned by the two extreme shifts and zero shift.
Intersect the resulting zero ranges per meter. `zero_ranges_W` follows
the order of `missed`. The adversarial shifts may reorder readings or
make their windows overlap. No probabilities are assigned.

At ±1 s, even checking every interval leaves 34 changes compatible with
a miss, up to 2.980822 J. Of the 495 schedules with four additions, 45
match that same set, including 4, 5, 10, 11. The previous shared-trigger
choice 3, 5, 7, 10 now misses 40 (up to 3.677745 J). For record 32 the
only changes are at 5, 6, 10, 11. Move checks 5 and 10 back one second,
6 and 11 forward one second, leaving all others unchanged. Both meters
then see zero change everywhere even with perfect zero and no noise.

每块表每次可分别移时，仍共用各表自己的固定零偏。单次窗口均值范围
由两个极限偏移与零偏移共同确定。逐表求各次允许零偏的交集，结果按
漏检序号列出。允许时序互换和窗口重叠，无概率假设。偏移 ±1 秒时，
即使每段都查也可漏掉 34 种，最大 2.980822 J。补四段的 495 种安排中，
含 4、5、10、11 在内的 45 种达到同样的漏检集合。原共同触发方案
3、5、7、10 可漏 40 种，最大 3.677745 J。记录 32 只改变 5、6、10、11
四段。把 5、10 两次提前一秒，6、11 两次推迟一秒，其余不变，即使
零偏与噪声均为零，两表也全程看不到变化。

### Consecutive windows / 逐段不重叠采样

```sh
python -m benchmarks.tank_windows
python -m benchmarks.tank_windows --gap-s 0
```

Check all sixteen intervals with one-second integrations. Each meter has
its own clock and zero. Prevent overlap within a meter by requiring
nondecreasing window shifts. Total internal dead time is the last shift
minus the first. Limit it with `--gap-s`. The first and last windows
can extend outside the experiment, where the change is zero. Split the
ordered shifts at zero in all 17 ways and solve a linear feasibility
problem per split. Report a witness for each possible miss including
shifts, averages before zero and noise, and one fixed zero. Numerical
failures remain in `unresolved`. The largest change found excludes them.

For ±1 s shifts, the previous meter bounds and 2 s of allowed total
dead time, 26 of 56 cases can escape detection (up to 1.562915 J).
Record 32 no longer escapes. With no internal gaps only two remain
(up to 0.785087 J). These counts concern this discrete synthetic library.

每块表分别连续测满 16 个一秒窗口，允许各表时钟和零偏不同。为使同表
窗口无重叠，移时序列必须非递减。末项减首项即内部总空档，受 gap-s
限制。首尾可超出试验，外部变化为零。枚举 17 种正负分界，分别求线性
可行解。各漏检记录给出一组移时、未加零偏和噪声的平均变化及共同零偏。
计算失败单列，最大已找到变化未计未解项。沿用上文表误差、±1 秒移时
和 2 秒总空档时，56 种中可漏 26 种，最大 1.562915 J，记录 32 已排除。
不留内部空档时仅余两种，最大 0.785087 J。限上述合成变化集合。

### Required timing accuracy / 对时要求

For each meter minimize the largest absolute shift. Since shifts are
nondecreasing, the earliest and latest shifts suffice. Independent meter
clocks make the larger of their minima the threshold `required_s` for
that change. `first_possible_s` is the smallest such threshold. A null
value means no miss within the search bounds or an unresolved optimization.
Check `unresolved` to distinguish the two.

At zero dead time, records 1 and 0 can first escape at 0.496319 and
0.807692 s respectively. Both change only interval 0. With a single
indication change A in W, untouched windows constrain the usable zero
to 0.08 W. Another 0.08 W is allowed on the changed reading, giving a
minimum late shift of 1−0.16/|A| seconds for |A| > 0.16. Record 0 needs
that shift for the total meter (|A| = 0.832). Across all 56 scenarios
even with 2 s total dead time, the smallest threshold stays at 0.496319 s.
At equality a miss is possible. Run
`python -m benchmarks.tank_windows --delay-s .49` for a stricter bound.

各表最小化最大绝对移时。因移时非递减，只需约束首尾。两表时钟独立，
取两者最小值中较大者作为该变化可漏检的门槛 required_s。全体最小门槛
first_possible_s 为空时，检查 unresolved 来区分无漏检与求解失败。
无空档时，记录 1、0 分别从约 0.496319、0.807692 秒起可能漏检，
两者仅改变首段。未变化窗口限制零偏最多抵消 0.08 W，变化窗口又允许
0.08 W。故单次变化幅值 |A| 超过 0.16 W 时，至少推迟 1−0.16/|A| 秒。
记录 0 总表示值变化幅度为 0.832 W。允许 2 秒内部总空档后，全部
56 种变化的最低门槛仍约 0.496319 秒。等号也可能漏检，上方命令取
更严格的 0.49 秒界限。

### Repeated changes / 两次变化

Run `python -m benchmarks.tank_windows --runs 2`. Choose four of the
eight boundaries of seven powered intervals. Each selected stretch
raises the wall fraction by 0.05 and independently lowers efficiency by
0 or 0.10. At least one unchanged powered interval separates them.
Integrate both changes in a single thermal history, retaining the same
zero per meter and the same total gap budget throughout.

With the default bounds, 104 of 280 synthetic histories can be missed.
The smallest timing bound allowing a miss is 0.509385 s. Record 93 shifts
export by −1.796839 J, the largest magnitude found. Its first stretch
covers powered indices 0 and 4 with reduced efficiency, the second 11
and 12 with unchanged efficiency. Each total-meter pulse is 0.832 W
in magnitude, so shifting early and then late by 1−0.16/0.832 s leaves
0.16 W before the fixed zero correction. This library excludes adjacent
law switches and does not estimate probabilities.

上方命令从七个加热段的八个边界中取四个，构成两次变化，中间至少
保留一个正常加热段。每次壁面份额增加 0.05，效率各自下降 0 或 0.10。
整段连续积分，各表沿用各自同一零偏和总空档约束。默认条件下 280 种
合成历程中 104 种可漏检，最低移时门槛约 0.509385 秒。记录 93 导出热量
变化 −1.796839 J，绝对值最大。第 0、4 段降低效率，第 11、12 段效率
不变。总表两次 0.832 W 的变化可分别提前和推迟 1−0.16/0.832 秒，
扣零偏前各剩 0.16 W。未覆盖紧邻的规律切换，未估计发生概率。

### Resetting two meters / 双表分次校零

```sh
python -m benchmarks.tank_windows --runs 2 --total-resets 1 4 7 10 13 --wall-resets 1 4 7 10 13 --jump-w .01
PYTHONPATH=.:tests python -m unittest test_tank_resets test_tank_windows test_tank_excursions
```

Specify the zero-based **reading indices** starting new offsets separately
for each meter. The first offset starts at reading 0. A reset permits a
change in additive indication error before the specified reading. It does
not reset time, interrupt the thermal evolution or grant extra dead time.
Each offset stays within ±bias_W. The optional jump limit bounds the
absolute difference between successive offsets in watts. Zero jump recovers
a fixed offset. Omit the limit to allow any two admissible offsets.

For each meter with resets, add each value in `zeros_W` to the corresponding
segment of `averages_W` in a miss witness. Absolute results must fit within
noise_W + tolerance_W. A meter with no resets retains the scalar `zero_W`.
The offsets show feasibility under the specified reset log. Actual
calibration errors remain unknown. No window straddles a reset.

分别为两表指定新零偏开始生效的读数编号，从 0 起计，初段默认从第 0 项开始。
校零发生在读数之间，不重置时钟、不打断热历程、不增加总空档预算。各段零偏
绝对值至多为 bias_W，jump-w 限制相邻两段零偏之差的绝对值，单位瓦。设为
零即全程固定零偏，省略则仅限制各段幅值。复核漏检时，逐段将 zeros_W 中
的零偏加到 averages_W，绝对值应不超过噪声界加容差。未校零的表仍输出单个
zero_W。此处以给定校零记录为条件，仅说明零偏可行性，不能确定真实校准误差。

### Can one reset log explain the miss? / 一块表校零就足够吗？

```sh
python -m benchmarks.tank_windows --runs 2 --indices 0 --total-delay-s .8 --wall-delay-s .15 --total-resets 1 5 6 --wall-resets 1 5 6 --jump-w .01
PYTHONPATH=.:tests python -m unittest test_tank_selected
```

Select distinct record IDs to integrate only those changes, preserving
their original IDs. All summary statistics then refer to that subset.
The individual delay bounds override the default `delay_s` and appear
in `meter_delay_s`. Compare each meter's own `required_s` with its bound.
The pair value gives the common cap needed for this witness.

Record 0 changes intervals 0 and 5, reducing exported heat by 1.558205 J.
With both logs the change can escape detection. Remove either log and
it cannot. The limiting pulses have absolute amplitudes 0.832 W (total)
and 0.194668125 W (wall). Each neighbouring quiet segment includes an
untouched reading, limiting its zero to 0.08 W. The jump allows another
0.01 W and the pulse reading allows 0.08 W more. For amplitude A the
required shift is at least 1−0.17/A seconds. Shifting early at 0 and
late at 5 attains both bounds within the 2 s gap budget. The minima
are 0.795673 and 0.126719 s. Without resets replace 0.17 by 0.16,
giving 0.807692 and 0.178088 s, each exceeding its own clock allowance.

用 indices 选择互异记录号，仅对所选变化积分，保留原编号，汇总也只含该子集。
总表和壁面表分别限移时 0.8、0.15 秒，覆盖默认值，见 meter_delay_s。
应分别核对各表 required_s，联合值为这组解所需的共同移时上限。

记录 0 改变第 0 和 5 段，导出热量减少 1.558205 J。双表按上方记录校零时
可漏检，删任一表的校零记录就能排除。相邻平静段都有未受影响的读数，零偏
最多 0.08 W，加上跳变 0.01 W 和脉冲读数余量 0.08 W，可掩盖 0.17 W。
总表与壁面表的制约脉冲幅值 A 各为 0.832 和 0.194668125 W，最小移时
1−0.17/A 秒分别为 0.795673、0.126719 秒。第 0 段提前、第 5 段推迟可
实现该下界，总空档未超 2 秒。无校零时改用 0.16 W，最小移时分别增至
0.807692、0.178088 秒，均超出对应上限。

For a complete finite comparison omit `--indices 0` above. Run once with
both reset lists, once without each list in turn and once without either.
At revision 78b7031 the four 280-case runs returned 1, 0, 0 and 0 possible
misses, with no unresolved records. Only record 0 passed with both lists.
The counts describe an enumerated set, without probability weights.

去掉上方的 `--indices 0`，分别保留两表、仅总表、仅壁面表或均不保留校零
列表。固定 78b7031，每组 280 例，依次可漏检 1、0、0、0 例，无未解。
双表校零仅记录 0 可漏检。枚举集合未赋概率权重。

### One trigger per meter pair / 每对读数共用触发

```sh
python -m benchmarks.tank_windows --shared-clock --runs 2 --indices 0 --total-delay-s .8 --wall-delay-s .15 --total-resets 1 5 6 --wall-resets 1 5 6 --jump-w .01
```

With `--shared-clock`, corresponding windows have identical starts.
Offsets may still change between pairs in nondecreasing order. Both
delay limits apply to every shift. The linear program stacks both sets
of overlap constraints on the same time variables, keeping the meter
zeros and reset jumps separate. Both reported required times now
describe the joint optimum. The 0.15 s wall limit excludes the miss
above. Increase it to 0.8 s and the common minimum is 0.795673 s.

Even equal limits can give different decisions. For consecutive
one-second differences [1,0] W and [0,1] W, zero outside the record,
exact readings and no bias, independent clocks can shift by −1 and
+1 s respectively with no internal gaps. Shared windows must skip both
seconds together, requiring a 2 s gap. These are feasibility checks
conditional on known reset positions and rectangular windows.

启用共钟后，每对窗口同起点，两对之间仍允许偏移非递减。两表移时
上限同时生效。线性规划共用时间变量，零位和校零跳变各自约束。两表
给出的最小移时均指联合最优值。壁面表限 0.15 秒时排除上述漏检，改为
0.8 秒时共需 0.795673 秒。

即使两表时差上限相同，结论也可能改变。连续两个一秒功率差分别为
[1,0] 和 [0,1] 瓦，区间外为零，无噪声、容差和零偏。独立时钟各移
−1 和 +1 秒即可全漏，无内部空档；共钟须同时跳过两秒，需要 2 秒空档。
结论以指定校零位置和矩形窗口为前提。

### Bounded separation of paired starts / 双表触发时差上限

```sh
python -m benchmarks.tank_windows --skew-s .645674 --runs 2 --indices 0 --total-delay-s .8 --wall-delay-s .15 --total-resets 1 5 6 --wall-resets 1 5 6 --jump-w .01
```

Use `--skew-s S` to impose |total shift − wall shift| ≤ S seconds on
every pair. Each meter retains its own delay bound, nonoverlap, gap
budget and zero history. Enumerate both shift sign changes independently
(up to (n+1)² linear programs for n pairs). Both `required_s` values
give the joint minimum of the largest absolute shift across both
meters. Inspect `shifts_s` for the actual starts relative to nominal.
Zero separation reproduces shared-clock feasibility. At or above the
sum of the delay limits, the two timing constraints decouple. This
model assumes rectangular windows and given reset logs, with no
probability or clock-rate model.

For synthetic record 0 the total meter requires at least 1−0.17/0.832 s
at a pulse. The wall meter can shift by at most 0.15 s. Subtraction gives
a necessary separation of 0.6456730769… s. It is attainable by using
the total meter minimum and 0.15 s on the wall meter, both early on
reading 0, on time for 1–4 and late from 5 onward. The example allows
a miss of −1.558205 J. Reducing S to 0.645672 s excludes it.

用 `--skew-s S` 限制每对窗口起点的绝对时差不超过 S 秒。两表各自保持
移时上限、窗口不重叠、总空档预算和校零记录。分别枚举偏移变号位置，
n 对最多求解 (n+1)² 个线性规划。两表的 `required_s` 都是双表最大
绝对偏移的联合最小值，实际相对标称起点的偏移见 `shifts_s`。S 为零时
等价于共钟，达到两表移时上限之和时等价于独立计时。仅考虑矩形窗口和
给定校零记录，未建立概率或钟速模型。

合成记录 0 中总表制约脉冲至少需移时 1−0.17/0.832 秒，壁面表最多
移时 0.15 秒，故相对时差上限至少要有 0.6456730769… 秒。总表取上述
最小值、壁面表取 0.15 秒，两表第 0 次提前、1–4 次准时、从第 5 次起
推迟即可达到下界。上例可漏检 −1.558205 J，S 减至 0.645672 秒则排除。

### Minimum feasible skew / 最小可漏检时差

`python -m benchmarks.tank_skew_limit --indices 0` brackets the smallest
permitted maximum separation for which a change can hide. Omit the
indices to retain all 280 two-excursion records. Use the reset and
delay settings above. A meter that excludes the change even with
independent timing excludes the pair. Otherwise each independent
minimum absolute shift minus the other delay limit bounds the
required skew from below. The greatest difference between corresponding
shifts of the independent witnesses gives an upper bound. Bisect using
joint feasibility and retain the actual feasible pair. Each witness
reports the largest shift for its timing optimization, separate from
the relative threshold. Check `unresolved` before interpreting an
exclusion. The default width is 1 μs subject to numerical LP tolerance.

上方命令按前节校零与移时设置求可漏检所需最小相对时差上限，省略索引可保留
全部 280 条双变化记录。单表独立计时就能排除的工况，联合约束下也能排除。
各表独立最小最大绝对移时减去另一表允许移时给出下界。两组独立见证逐对
移时差的最大绝对值给出上界。按联合可行性二分，保留可行见证。见证里的
最大移时与相对时差门槛分开报告。默认区间宽度 1 微秒，受线性规划容差
限制，未解项不能算作排除。

### Trigger period and reset duration / 触发周期与校零耗时

```sh
for p in 2000 602365 602366; do
  python -m benchmarks.tank_windows --skew-s .66 --runs 2 --indices 0 --total-delay-s .8 --wall-delay-s .15 --total-resets 1 5 6 --wall-resets 1 5 6 --jump-w .01 --reset-s .001 --period-ppm "$p"
done
```

Each exposure lasts exactly one second. Adjacent starts are one second
apart plus a fixed reset pause and a variable excess of 0 to p microseconds.
Nonoverlap permits only longer periods. The two contributions are reported
as `reset_pauses_s` and `period_excess_s` and both consume the gap budget.
Omitting p leaves the excess uncapped locally. A shared trigger pauses once
if either meter resets. Separate triggers pause only on their own resets,
even with zero allowed skew. Incompatible timing logs raise a configuration
error before testing power. This model excludes clock errors in gate width.

Synthetic record 0 allows a miss only in the last of these three trials.
Readings 2 and 3 see no pulse, limiting the middle zero to 0.08 W in
magnitude. Thus pulse readings 0 and 5 must each shift at least
1−0.17/0.832 s, and readings 1 and 4 can shift at most 0.16/0.832 s
towards those pulses. Monotonicity forces the first pulse early and
the second late. Subtracting the 1 ms pause gives a necessary excess
of 1−0.33/0.832−0.001 s (602365.38… ppm). The last reset before reading
6 raises the minimum maximum shift to 0.796673… s. The extreme period
is a sensitivity check, with no measured oscillator data.

每窗固定一秒，相邻起点间隔为一秒加固定校零暂停和 0 至 p 微秒的可变
余量。不重叠条件只允许周期延长。暂停和余量均计入总空档，分别见
`reset_pauses_s` 和 `period_excess_s`，未指定 p 则不单独限制每步余量。
共用触发时任一表校零均暂停一次。独立触发只在本表校零时暂停，即使
相对时差上限为零也如此。与计时限制矛盾的日志会先报配置错误。
未考虑曝光宽度受钟速影响。

合成记录 0 仅最后一档允许漏检。总表读数 2、3 无脉冲，中间零偏绝对值
至多 0.08 W，故 0、5 各需移时至少 1−0.17/0.832 秒，1、4 向这两个
脉冲最多移动 0.16/0.832 秒。移时非递减要求前一脉冲提前、后一脉冲
推迟。扣除 1 毫秒暂停，周期余量至少 1−0.33/0.832−0.001 秒。
读数 6 前再次暂停，最小最大移时增至 0.796673… 秒。极端周期仅用于
敏感性分析，无实测钟速数据。

### Least excess period / 最小额外周期

```sh
python -m benchmarks.tank_cadence
python -m benchmarks.tank_cadence --skew-s .645
```

With the preceding two-meter limits, minimize one upper bound on all
successive start differences minus 1 s and the specified reset pause.
Keep both shift caps and enumerate the two sign splits. Independent
meter exclusions are distinguished from joint incompatibility. For
record 0, skew up to 0.66 s admits 602365.385 ppm, matching the pulse
bound above. At 0.645 s both meters separately allow a miss, but no
joint solution exists. Here required_s is the largest absolute shift in
the returned witness, which need not minimize shift. The fixed 1 s
windows exclude integration time errors.

沿用上节双表限制，枚举各表移时的符号切分，最小化所有相邻起点间隔扣除
1 秒与复位暂停后的最大值。保留两表移时上限。记录 0 在时差允许 0.66 秒时
得到 602365.385 ppm，与上述脉冲下界一致。缩到 0.645 秒时单表均可漏检，
联合无解。此处 required_s 取返回方案中的最大绝对移时，未再优化移时。
固定 1 秒积分窗，未计窗宽误差。

### Integrating clocks / 计时也改变窗宽

```sh
python -m benchmarks.tank_width --indices 0
PYTHONPATH=.:tests python -m unittest test_tank_width
```

Each meter has its own constant physical period w ≥ 1 s. The integration
width equals w, with an additional idle pause at each reset. Limit both
start and end errors to the supplied delays (at most one second), and
apply skew to both. A zero offset z in W contributes wz joules per
window. Use wz as a variable so the zero, reset jump and reading limits
remain linear in w. Enumerate where each clock's ordered endpoint errors
switch sign. Inside each region the piecewise constant power integrates
to an affine function of initial shift and period. Minimize the larger
period excess. Recheck witnesses by intersecting windows with unit bins,
with zero power outside the record. Solver failures remain unresolved.

两表分别用未知恒定周期 w ≥ 1 秒连续积分，校零另停顿，窗口两端均检查时差。
以零偏与周期的乘积为变量，枚举端点偏差变号位置，在线性约束下最小化
较大的周期增量。按实际重叠时间复核，记录外功率为零。合成记录 0
仅总表就排除漏检。与前节相比，周期也固定、端点都受限，不能单归因于窗宽。
独立对照为居中的一秒 1 W 脉冲，零偏为零，每窗均值至多 5/11 W，
两个窗平分 1 J 时最短周期为 1.1 秒。未含快钟、时变速率或实测。

For synthetic record 0 the total meter alone excludes a miss. Period
constancy and endpoint limits also differ from the fixed-width case.
The isolated 1 J pulse test attains 1.1 s at 5/11 W by equal splitting.
No fast clocks, variable rates or measured data.

### Switching integrating periods / 快慢钟分段切换

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.tank_rates --indices 0 --cuts 1 5 6 --widths-s .8 .9 1 1.1 1.2
PYTHONPATH=.:tests python -m unittest test_tank_rates test_tank_width
```

Both synthetic meters integrate continuously between the same 1 ms
reset pauses before readings 1, 5 and 6 (zero-based). Each chooses its
own period in physical seconds per nominal second. The period sets both
the integration width and cadence. Use `--cuts` with no values for
constant periods. A cut alone introduces no pause or change of zero.
Retain endpoint error limits 0.8 and 0.15 s, paired skew 0.66 s at both
ends, zero magnitude 0.1 W, reset jump 0.01 W and reading radius 0.08 W.
The input differences in W are constant on unit bins and zero outside.
Record 0 still excludes a miss throughout the continuous 0.8–1.2 s range
under these cuts.

For each endpoint error d, integrate its correction as left power times d
plus the power jump times max(d, 0). Binary signs permit repeated crossings.
Minimize the largest absolute period deviation in ppm. The finite menu
enforces zero energy = period × zero in each window by binary selection.
The continuous relaxation uses the four linear bounds of this product
over its input rectangle. Its lower bound alone cannot establish a miss.
Only infeasibility of the relaxation excludes the whole interval.
A menu exclusion can leave intermediate periods open. Recheck returned
schedules using actual window overlaps. Results depend on solver
tolerances. Solver or witness failures remain unresolved.

In the test with a 1 W pulse from 1 to 2 s, no reset, zero bias, 0.6 s
endpoint limits and 5/11 W reading radius, at most two windows share
the joule because a window inside the pulse would read 1 W. Their
combined width must reach 2.2 s. Periods 1.1, 1.1, 0.9 s starting at
0.4 s attain the 100000 ppm bound. A constant period of at least 1.1 s
would drift beyond an endpoint limit when splitting either way.
These extreme settings illustrate sensitivity only.

两表各自按档位调整周期，单位为每标称秒对应的实际秒数，积分窗宽随周期变化。
第 1、5、6 条读数前各暂停校零 1 ms（从零计数）。单独切换周期不改零点，
空的 `--cuts` 保持恒定周期。总表、壁表的窗口两端误差分别限于 0.8、0.15 秒，
对应端点相差至多 0.66 秒。零偏限 0.1 W，校零跳变量限 0.01 W，读数限差
0.08 W。每秒功率差恒定，记录外为零。按上述分段，合成记录 0 在连续
0.8 至 1.2 秒范围内仍排除漏检。

允许端点偏差多次变号，最小化最大绝对周期偏差（ppm）。离散档位按实际周期
乘零偏计入能量，连续周期用乘积的四条线性界放宽约束。下界不保证可达，
离散无解也可能遗漏中间周期。仅放宽模型无解才排除整个区间。逐窗按实际
重叠时长复核见证，受求解容差限制，失败保留未决。无校零、零偏为零、
两端限差 0.6 秒时，1 至 2 秒的 1 W 脉冲最多分给两窗，否则中间整窗均值
为 1 W。每窗至多 5/11 W 需要合计至少 2.2 秒。首窗从 0.4 秒开始，
周期取 1.1、1.1、0.9 秒达到 100000 ppm 下界。恒定周期无法同时满足
端点限差。极端参数仅用于合成敏感性对照，未实测。

### Subdivide period ranges / 连续周期分格

```sh
python -m benchmarks.tank_rates --indices 0 --panels 4
PYTHONPATH=.:tests python -m unittest test_tank_panels
```

`panels` splits the continuous range between the first and last allowed
periods into equal intervals. Each meter segment selects one interval,
keeping every period in that interval available. For width w in [l,h],
zero z bounded by B in magnitude, and zero energy e = wz, impose
|e−lz| ≤ B(w−l) and |e−hz| ≤ B(h−w). This tightens the outer set
without changing the finite menu. Infeasibility excludes continuous
solutions subject to solver tolerances. A feasible relaxation may
still lack a physical witness.

In the synthetic three-window test, a 0.2 s pause at both resets
and ±0.1 s endpoint limits force a 0.8 s middle window. Instantaneous
power is 0.1, 0.05 and 0.1 W on consecutive seconds, zero outside.
The middle mean is 0.05 W, and both outer means are at least 0.09 W.
With no residual tolerance, hiding this requires a zero jump of at least
0.04 W. For 0.7–1.1 s allowed periods a single relaxation leaves 0.039 W
undecided. Four panels exclude it. Periods 1, 0.8 and 1 s attain 0.04 W.

将连续周期区间等分，每表每段独立选一格，保留格内全部周期。窗宽 w 在
[l,h] 内、零偏 z 绝对值至多 B 时，零偏能量 e=wz 满足上述两式。
分格收紧外界，离散档不变。无解可在求解容差内排除连续解，有解仍需见证。
三窗合成例两次暂停各 0.2 秒，端点限差 ±0.1 秒，中窗必为 0.8 秒。
连续三秒功率依次 0.1、0.05、0.1 W，记录外为零。中窗均值 0.05 W，
外窗均值至少 0.09 W。残差限值为零时至少需 0.04 W 零偏跳变。
周期允许 0.7–1.1 秒时，单格对 0.039 W 未决，四格可排除。
1、0.8、1 秒三窗可达 0.04 W。

### Can a period between settings actually hide a change? / 档位之间真的能漏检吗？

```sh
PYTHONPATH=.:tests python -m unittest test_tank_witness test_tank_rates test_tank_panels
python -m benchmarks.tank_rates --indices 0 1 2 3 --panels 4
```

`minimum` now reuses the relaxation's period values, rounded to 1 ps,
plus the nominal second, clipped to the permitted range. Reassign these
candidates across segments and meters, refit the initial delays and zeros
and enforce the exact zero-energy product on that finite set. Check each
actual window by overlap, with absolute tolerance 1e−8 in seconds and
watts. The better verified schedule from this search and the original
menu supplies `continuous_witness` and `continuous_upper_ppm`.
The lower value comes from the relaxation. Bounds are numerical and
can differ by solver tolerances. Failed candidate searches leave other
periods open. Only infeasibility of the relaxation excludes all periods.

With only 0.7 and 1.1 s on the menu in the three-window reset example
above, neither setting can realize the forced 0.8 s middle width. At
0.04 W jump the interior search recovers 1, 0.8, 1 s and −0.09, −0.05,
−0.09 W on the pulse channel. This meets the 200000 ppm lower bound.
At 0.039 W one panel remains unresolved, four exclude a miss. The four
synthetic records in the second command all exclude a miss at four panels.

将放宽解的周期舍入到皮秒，加入标称一秒，裁至允许区间。在两表各段
重新分配这些候选值，重求初始时差和零偏，强制零偏能量乘积成立。
按实际重叠逐窗核查，秒与瓦均采用绝对容差 1e−8。候选集与原档位
中较优的已核查时序给出连续问题的可达上界，放宽模型提供下界，数值
受求解容差影响。搜索失败仍可能有其他解，只有放宽模型无解才排除全区间。

上节三窗例只给 0.7 和 1.1 秒两档，均无法实现中窗 0.8 秒。跳变量限
0.04 W 时找到脉冲通道周期 1、0.8、1 秒及零偏 −0.09、−0.05、−0.09 W，
达到 200000 ppm 下界。改为 0.039 W 时一格保留未决，四格排除。
第二条命令的四个合成记录均在四格时排除漏检。

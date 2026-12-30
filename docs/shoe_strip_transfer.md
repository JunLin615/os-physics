# Two thermal bodies on a rocking path · 摇摆路径上的双体换热

Replay the last 1 ms of the #78 three-position elastic shoe calculation.
Start both temperature rises at zero. The 20 × 10 × 10 mm shoe uses one
subdivision per axis and linear tetrahedra. The 10 × 10 × 1 mm platen
uses linear triangles and a uniform through-thickness temperature. Both
use lumped storage, 1 MJ/(m³ K), 10 W/(m K) and insulated outer boundaries.

回放 #78 弹性垫块三个位置中最后 1 ms。两侧温升从零开始。20 × 10 × 10 mm
垫块各方向一格，线性四面体。10 × 10 × 1 mm 平板用线性三角形，厚度方向等温。
两侧均用集中热容，体热容 1 MJ/(m³ K)，导热率 10 W/(m K)，外边界绝热。

Each shoe quadrature point follows its interpolated relative displacement
in platen material coordinates, including the elastic component. Positive
pressure times area times 0.01 W/(K N) sets the conductance, including
during stick. Split at opening, entry and triangle crossings. Map both
temperature endpoints of each active segment to the enclosing time bin.
Exchange enters the two balances with opposite signs. Internal conduction
uses the end temperature. Split computed friction work equally and spread
each bin's platen share uniformly in active time. The frozen control fixes
only the platen sampling and deposition coordinates at ramp start.

每个垫块积分点按含弹性分量的相对位移在平板材料坐标中移动。正压力乘面积及
0.01 W/(K N) 得热导，黏着时也换热。按开离、进入和跨三角形切分。
接触子段端温用所属时间格的两端温度插值。两侧交换热量反号，体内导热用末温。
摩擦功各分一半，每格平板份额沿正压时段均匀沉积。冻结对照只锁定平板侧的
换热和沉积位置。未覆盖的热量与热导时间积分别保留。

```sh
export PYTHONPATH=.:tests OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m unittest test_shoe_strip_transfer test_shoe_strip_track test_track_exchange test_contact_track test_strip_pulse
python -Werror -m benchmarks.shoe_strip_transfer
```

| Time bins 时间格 | Shoe quadrature level 积分级 | Plate divisions 每边格数 | Moving shoe out 垫块净流出 (pJ) | Final plate nodal peak, moving minus frozen 末态板节点峰温差 (pK) |
| --- | --- | --- | --- | --- |
| 2 | 0 | 4 | −1.44235 | +18.171 |
| 4 | 0 | 4 | −1.15683 | +17.324 |
| 4 | 1 | 4 | −1.87272 | +4.368 |
| 4 | 0 | 8 | −1.50090 | −4.233 |

The peak difference changes sign with the platen mesh. Quadrature also
changes the friction work from 12.279 to 13.116 nJ. All eight paths
retain the original pairing violation. No missing exchange or deposition
was recorded at sampled points. The field does not feed back into the
motion, and power within each bin is approximate. These synthetic replay
results leave joint convergence and physical slip history unresolved.

峰温差随平板网格换号。积分加密也使摩擦功从 12.279 变为 13.116 nJ。
八组均保留原配对超限，采样点未报未覆盖换热或沉积。温度尚未反馈至运动，
格内热功率仍为近似。合成回放不能确认联合收敛或真实滑移历程。

## Heat returned to the mechanics · 温度反驱力学

Run in the same environment / 沿用上面的环境。

```sh
python -Werror -m unittest test_shoe_strip_feedback test_shoe_strip_balance test_shoe_strip_transfer test_strip_pulse test_strip_ramp test_shoe_strip_track test_track_exchange test_contact_track
python -Werror -m benchmarks.shoe_strip_feedback
```

Use the same last 1 ms and a 300 K shoe. Change the initial platen
temperature by ΔT from 300 K. Feed the computed final shoe rises into
the tetrahedra as thermal strain, solve the last equilibrium again and
repeat from the original thermal initial state. Keep the previous two
mechanical states cold and use force quadrature level 1. The first trace
row omits thermal expansion. Differences below subtract that row from the
last one. A negative x force change increases compression.

沿用最后 1 ms，垫块初温 300 K，平板初温相对 300 K 改变 ΔT。把垫块末温升
转成四面体热应变，重新求末态平衡，再从原初温计算热历程。前两力学状态保持
冷态，力积分级固定为 1。下表变化为末次减首次（首次无温度反馈），x 力
变化为负表示压紧增强。

On each active bin chord, add returned shear divided by tangential stiffness
to the total relative offset at each end. Shear is zero at a pressure
crossing. This gives the plastic offset in the small-rotation spring model.
A sticking point keeps the same platen coordinate. The first row uses the
old total offset for comparison. Heat level controls both deposition and
exchange. Q is net heat leaving the shoe via the interface.

每格正压段两端用总相对位移加返回剪应力除以切向刚度，过零处剪应力为零。
所得小转动弹簧模型塑性偏移在黏着时保持平板坐标不变。首行沿用总位移作
对照。热积分级同时控制沉积和交换。Q 为垫块经界面净流出热量。

| ΔT (K) | Bins 格 | Heat level 热级 | Plate divisions 板格 | Q (µJ) | ΔFx (mN) | ΔWork (pJ) |
| --- | --- | --- | --- | --- | --- | --- |
| +10 total 总位移 | 2 | 0 | 4 | −226.482556 | −2.132568 | −13.036 |
| +10 | 2 | 0 | 4 | −226.482561 | −2.132568 | −13.036 |
| −10 | 2 | 0 | 4 | +226.255067 | +2.129251 | +12.986 |
| +10 | 4 | 0 | 4 | −226.483352 | −2.132606 | −13.037 |
| +10 | 2 | 1 | 4 | −227.982972 | −2.146435 | −1.590 |
| +10 | 2 | 0 | 8 | −226.357407 | −2.131392 | −13.029 |

All six synthetic runs reached a maximum nodal update below 1e−12 K
in four evaluations. An exhausted budget returns converged=false and
retains trial fields. All six exceed the old pair limit despite full
sampled thermal coverage. The plastic chord approximates curved slip,
and the platen is mechanically rigid. Only the last endpoint is rebalanced.
The heat quadrature effect dominates the chart change here. Neither
continuous-time convergence nor a unique physical branch follows.

六组合成算例均四次求值后最大节点更新低于 1e−12 K。耗尽预算时
converged=false，保留试算场。六组热采样都覆盖，但原配对均超限。
塑性弦段近似弯曲滑移，平板力学刚性，只在末端重平衡。此处热积分
影响大于坐标修正，时间连续收敛与物理解唯一性均未确定。

[Rebalance along the stroke · 分段重平衡](shoe_strip_path.md)

## Local heat balance · 逐步局部热账

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m benchmarks.shoe_strip_ledger
python -Werror -m unittest test_shoe_strip_local
```

Use `replay(..., local=True)["local"]` or read each segment's heat →
local from `path(..., local=True)`. Bin times are relative to that
segment. Array order follows the shoe xyz and platen yz coordinates
in metres. Start and end values are temperature rises. At each node,
the residual in joules is capacity times rise change, plus outward
conduction and contact exchange, minus friction input. Conduction
uses endpoint pair differences with the backward Euler matrix. These
are discrete nodal balances. Uncovered heat and exchange weight stay
separate from both bodies.

在 replay 或 path 传 local=True。每段 heat 下的 local 给出分段内相对时间，
两边节点按米制坐标排序，初末温度均为温升。各节点残差（焦耳）为热容乘
温升变化，加导热流出和接触换热流出，减去摩擦输入。导热按后向欧拉
步末节点温差复核。仅核对离散节点，未覆盖热量和换热权重另记。

With [two expanding bodies](shoe_strip_compliance.md) and a platen
coefficient of 1 µ/K, both synthetic runs find the coldest platen node
at (0, 7.5) mm after 1 ms. Doubling thermal bins per mechanical step
from one to two lowers its reading by 13.15 µK despite nodal residuals
below 5e−17 J. In the last 0.25 ms, 27.713 µJ leaves this node by
contact, 63.574 nJ enters by conduction and only 0.605 nJ arrives from
friction. Time and mesh errors and excessive partner offsets remain open.

[双面热胀](shoe_strip_compliance.md)中平板取 1 µ/K。两次合成计算在 1 ms
末最低温平板节点均位于 (0, 7.5) mm。节点残差小于 5e−17 J，每力学步
热格由一增至二，该点仍降了 13.15 µK。最后 0.25 ms 内接触流出
27.713 µJ，导热流入 63.574 nJ，摩擦输入仅 0.605 nJ。时空误差及配对
超限仍待解。

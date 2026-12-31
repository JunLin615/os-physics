# Parallel jacket cooling / 多夹套共固体冷却

Run from an installed environment. The fixture is synthetic. / 安装后在仓外复算，试件为合成输入。

```sh
root=$PWD
cd "$(mktemp -d)"
export PYTHONPATH="$root/tests" OPENBLAS_NUM_THREADS=1
python -c 'from test_parallel_cycle import pair; import json; print(json.dumps(pair()))' > pair.json
python -m os_physics.parallel_cycle pair.json > steps.json
python - <<'PY'
import json
from os_physics import parallel_cycle as pc
case = json.load(open("pair.json"))
args = dict(source="synthetic",revision="two-jackets-1")
a = pc.stream("run",case,budget=2,**args)
b = pc.stream("run",case,resume=True,**args)
rows = a["steps"]+b["steps"]
assert b["complete"] and rows == json.load(open("steps.json"))["steps"]
print(sum(r["solid"]["input_J"] for r in rows))
PY
```

Use `parallel_cycle.compile_case(lines, times_s=..., bodies=..., frame=..., jackets=...,
shell_segments=..., audit_m=..., interfaces=..., heaters=...)`. Start from
[closed gas line inputs](return_tanks.md) with gas_network enabled and omit solid and segments.
Give each independent pair of finite tanks one connected triangular shell in its own body.
Use consecutive global liner nodes in line order from zero. Connect bodies by thermal joints.
An optional axial_W_K list on each line specifies conductance between consecutive liners.
All circuits share a volumetric liquid heat capacity and final time. Solid loads follow times_s
from zero, while each pump follows its own commands. Preserve compiled ordering and geometry.

在 [密闭气路](return_tanks.md) 输入中启用 gas_network，省去 solid 和 segments，各支独立双箱、
每个切格体一个连通三角闭壳。按管路顺序从零连续编号内衬节点，固体之间由接触热阻连接。
每支可用 axial_W_K 逐对给相邻内衬轴向热导。各支液体体积热容一致、结束时间相同，
泵各有独立命令，固体按从零开始的 times_s 加载。保留编译后的排序与几何。

Call `solve(**case)` or `stream` as above. Each accepted stroke ends at the first gas,
level, flow, control or solid load event or the optional case max_step_s. The exposed pickup
uses the line gas bypass. All liner equations and solids are solved together by backward
Euler after eliminating the moving liquid temperatures. A journal commits the shared field,
columns, reservoirs, command positions and gas states together. Budget counts accepted strokes.

用 solve 或上例 stream。每步取气路、液位、流向、泵和固体加载事件中最早者，
也可在 case 内加 max_step_s 限步。露口沿用气旁路。消去移动液塞温度后联立全部内衬和固体，
后向欧拉推进。每个断点同时保存固体场、各支液柱、回箱、命令位置及气体状态，预算按整步计。

At stroke start both resistances scale by exp(log_resistance_per_K × (T − reference_K)).
Defaults are zero slope and 300 K. T is the volume mean liquid temperature in the line,
or the average tank temperature if empty. For a layered reservoir supply lower_m3 below
the exposure volume, lower_K, upper_K and the consistent mean temperature_K. Returns enter
the upper layer. The fixed-volume stirred lower pickup is replenished from above. The inlet
uses its exact stroke-average draw temperature. Optional mix_W_K relaxes the difference
after transport. Refine max_step_s for lagged resistance, inlet averaging and splitting.

每步起点取管内液体体积平均温度 T，空管取两箱均温，双端流阻乘以上式因子，默认斜率零、
参考温度 300 K。分层箱给出低于露口体积的 lower_m3、lower_K、upper_K 及一致均温 temperature_K。
上层接收回流并补给定容充分混合下层，入口采用该步抽取的解析平均温度。输运后可按 mix_W_K
衰减层间温差。用 max_step_s 加密核对流阻滞后、入口平均和分裂误差。

The synthetic pair has 144 active solid cells and six liners. Trips at about 0.034697 and
0.035395 s precede the separate pump changes at 0.45 and 0.50 s. Over 0.6 s, input is 42.6 J
and pump work is 9.238 mJ. Peak absolute thermal_error_J (source less solid, liner and liquid
storage including tanks) was 7.15e-12 J or less. Peak absolute mechanical_error_J (pump plus
gravity less resistance loss and gas and gas-wall storage) was below 5.36e-14 J.
Resistance losses leave the model. These balances do not bound time or geometry error.

合成双支 144 个固体单元、六个内衬，约 0.034697 和 0.035395 s 先后露口，0.45 和 0.50 s
分时换泵工况。0.6 s 输入 42.6 J，泵功 9.238 mJ。逐步热源减固体、内衬和全部液体储能最大绝对差
约 7.14e−12 J，泵功加重力功减阻耗、气体与气壁储能最大绝对差约 5.36e−14 J。
阻耗外排。守恒差不能代表步长和几何误差。

The independent-tank model excludes water hammer and bubble entrainment.
Preserve #2714, #2698, #2695, #2684, #2681, #2608 and #2612.
独立回箱模型未建水锤和气泡夹带。原精度问题保留。

## One pair of tanks for all jackets / 多夹套共用双箱

```sh
# Same installed environment and tests path as above / 沿用上面的环境与测试路径
python -c 'from test_manifold_cycle import manifold; import json; print(json.dumps(manifold()))' > common.json
python -m os_physics.parallel_cycle common.json > common-steps.json
```

For shared headers, compile each line with its liner inputs, liquid heat capacity, optional
temperature coefficient, one scalar resistance_Pa_s_m3 for the entire branch, and one
initial station_K per filled segment. Put the gas and drive inputs only on the resulting
case, under manifold. Supply reservoirs (two closed wet tanks with exposure thresholds),
gamma, optional total header_Pa_s_m3 and commands. Each command has duration_s, two pump_Pa
increments and optionally one conductance_fraction per branch from 0 (closed) to 1.
The installed solve and stream interfaces are unchanged.

共用集管时，各支编译输入保留内衬数据、液体体积热容、可选温度系数，并给整支单个流阻
resistance_Pa_s_m3 与各满液分段初温 station_K。仅在编译结果的 manifold 中给双湿口密闭箱
reservoirs 及露口阈值、gamma、可选集管总流阻 header_Pa_s_m3 和 commands。
每条命令给 duration_s、两个 pump_Pa 增量和可选的逐支 conductance_fraction，零关闭、一全开。
沿用 solve 和 stream。

Flow divides in proportion to conductance, fixed during one stroke. All open lines share
the same pressure drop. The two headers have no storage. One tank pair supplies the total
draw and receives the summed outlet enthalpy. With all valves shut, gas walls and filled
jackets still exchange heat locally. At pickup exposure the result flags pickup_exposed
and saves the event. By default the simulation stops there. See the optional bypass below.

各支按本步冻结的流导分流，开启支路两端压降相同。集管无储量，双箱按总取液量供液，
按出口总焓回流。全关期间气壁和满液夹套仍分别换热。露口时保存事件，返回 pickup_exposed，
默认到此停止。可选气旁路见下。

Either model accepts convective_adjustment=true on a layered tank. Assuming positive thermal
expansion, a hotter bottom at stroke end triggers instantaneous energy-conserving mixing.
overturn_J is heat shifted upward internally. Refine max_step_s for event lag.
This approximation omits stratified pressure corrections and finite plume dynamics.

两种模型的分层箱均可设 convective_adjustment=true。假定热膨胀系数为正，步末下热上冷时
瞬时守恒混合，overturn_J 表示内部向上传热。加密 max_step_s 检查翻层延迟。
未计分层静压修正和有限时间羽流。

Synthetic result over 0.6 s / 合成 0.6 s 结果：

| quantity / 量 | value / 数值 |
|---|---|
| Signed left draw by command / 各命令左端有符号抽量 | +0.307244, 0, −0.355385 mL |
| Branch ratios / 分流比 | 2:1, closed / 全关, 1:2 |
| Pump work / 泵功 | 1.987886 mJ |
| Maximum absolute heat and mechanical residuals / 热与机械最大绝对残差 | 3.60e−12 J, 2.14e−14 J |
| Peak discrepancy between integrated hydraulic loss and independent six-point Gauss integration of header and branch losses per dense interval / 阻耗与逐密集输出区间六点高斯独立积分的最大差 | 6.78e−18 J |

## Continue after pickup exposure / 露口后续算

```sh
# Installed environment and tests path as above / 沿用前述安装和测试路径
python -c 'from test_manifold_bypass import *; print(json.dumps(vented()))' > vent.json
python -m os_physics.parallel_cycle vent.json > result.json
python -m unittest test_manifold_bypass
```

Set `manifold.gas_bypass=true` with expose_m3 < immerse_m3 ≤ initial liquid_m3 on both
tanks. Use only for a vented header with these valves. At exposure the affected pump
and hydrostatic head disengage. The exposed tank's gas and every jacket void share
pressure and temperature even when liquid flow is shut off. Each jacket has one
moving liquid front. An empty seat blocks gas from entering the wet tank. During
refill only full jackets spill. At immerse_m3 a float closes the spilling branches
to further return flow until all fronts arrive. The vent then closes and the pump
can restart. A closed liquid valve may delay restart indefinitely.

双箱均满足露口体积 < 再浸体积 ≤ 初始液量，设 `manifold.gas_bypass=true`。
仅用于具备下述阀件的回路。露口端停泵并脱开液柱静压。该箱气体与各夹套空隙共温共压，
即使液阀关闭也保持气路。各支单一液面，排空时止回防止向湿箱鼓泡。回灌时仅满支可溢流，
到再浸体积时浮阀阻止继续溢流，待全部充满才关闭气旁路并允许重新开泵。液阀持续关闭可阻止复位。

The equivalent piston moves by the wet port draw. Its opposite gas volume includes
the dry tank headspace and all moving voids. pressure_budget at the dry end measures
their combined compression. gas_network.stored_J and gas_nR_in_J_K split the changes
into left tank, right tank and total jacket voids. connected_ends applies during
the stroke. reservoirs.wet and branch gas_m3 describe its end. A front event lists
branch_events even if the float or pickup also switches. Use stream as above.
Flow resistance represents fixed restrictions plus the lagged liquid temperature
factor. Header resistance acts on total wet side flow. No two-fluid momentum,
entrainment, gas-line pressure loss or trapped bubbles are modeled.

等效活塞按湿端抽量运动，另一侧气体包含露口箱顶空与各夹套空隙。露口侧 pressure_budget
计合并压缩功。gas_network 内 stored_J、gas_nR_in_J_K 依次分列左右箱与夹套空隙合计变化。
connected_ends 作用于本步，reservoirs 的 wet 和支路 gas_m3 为步末值。即使浮阀或泵状态
同时切换，液面抵达仍记入 branch_events。沿用上文 stream 续算。各支按固定节流件及滞后温阻，
集管流阻作用于湿侧总流量。未计双流体动量、夹气、气路压降与困气。

In the synthetic layered example, exposure, first fill, float and restart occur at
9.643, 221.306, 238.279 and 284.745 ms. Pump work over 0.6 s is 8.00738 mJ.
Peak absolute heat and mechanical residuals are 9.37e−12 and 2.64e−14 J.
The reversed, insulated test checks the independent law p V^γ = constant on each
side through empty seats and refill. These balances do not establish time convergence.

合成分层例在 9.643、221.306、238.279、284.745 ms 依次露口、首支充满、浮阀截流、
再浸复位。0.6 s 泵功 8.00738 mJ，热与机械最大绝对残差 9.37e−12、2.64e−14 J。
换侧绝热例按两侧独立解析式 p V^γ 恒定核对排空和再充。收支闭合不保证时间收敛。

## Layer pressure and hydraulic heating / 分层静压与阻耗回热

```sh
# Same environment / 同上
python -c 'from test_manifold_energy import recovery; import json; print(json.dumps(recovery()))' > recovered.json
python -m os_physics.parallel_cycle recovered.json > recovered-out.json
python -m unittest test_manifold_energy
```

On a layered manifold tank, give positive expansion_per_K and density_reference_K
together to scale hydro_Pa_m in each layer by 1 − expansion_per_K × (T − density_reference_K).
The base_m leg carries lower liquid. Upper thickness varies as liquid leaves or enters.
Both density ratios must stay positive. They affect only the head, at stroke-start
temperatures. Use small relative density changes and check time refinement. This
Boussinesq approximation omits changes in stored potential due to mixing and heating.

在集管分层箱同时给正值 expansion_per_K 与 density_reference_K，逐层将 hydro_Pa_m
乘以上述正密度比。base_m 段为下层液体，上层厚度随进出变化。仅静压采用步初层温修正，
限密度小幅变化并需检查步长。此近似未计混合和加热改变密度所引起的重力势能变化。

Optional manifold.loss_to_liner is a matrix with one row for the common header,
then one per branch. Columns follow global liner order. Each row distributes
nonnegative fractions of the independently integrated pressure loss to liner nodes
in the same implicit solve. The remainder leaves as rejected_J. Omit the matrix
for all losses external. loss_to_liner_J gives the energy delivered at each node.
system_error_J is pump plus hydrostatic work and solid heating, less rejected
energy and changes in gas, gas walls, solid, liner and all liquid storage.
It uses pressure work at the model boundaries. It does not test pump efficiency.

可选 manifold.loss_to_liner 矩阵首行为集管，其后逐支，列按内衬全局编号。
每行按非负比例将独立积分的阻耗分配到本步隐式联立的内衬，行和不超过一，
余量 rejected_J 外排。省略矩阵时全部外排。loss_to_liner_J 为各节点收到的能量。
system_error_J 计泵功加静压功及固体热输入，减外排与气体、气壁、固体、内衬和全部液体
储能增量。只计模型边界压功，不检验泵效率。

Synthetic example / 合成例：left initial head / 左端初压 103992 Pa,
liner heating / 回热 4.28414 mJ, rejected / 外排 1.37193 mJ,
maximum absolute system_error_J / 系统残差最大绝对值 8.74e−12 J (rounded up / 向上取整).

## Finite gas lines and individual jacket temperatures / 有限气阻和逐支气温

```sh
# Same installed environment and tests path as above / 同上
python -c 'from test_manifold_vents import *; print(json.dumps(finite()))' > finite.json
python -m os_physics.parallel_cycle finite.json > result.json
python -m unittest test_manifold_vents
```

With gas_bypass enabled, optionally supply manifold.vents in branch order. Each entry describes
a permanent positive clearance_m3, initial absolute gas_Pa, gas_K and conductance_J_K_s_Pa.
When both pickups are wet these plenums are sealed. When one pickup is exposed,
each gas space expands by its branch gas_m3 and exchanges ideal gas with the exposed tank,
even with liquid valves closed. The signed rate of nR into a plenum equals conductance
times tank minus plenum pressure. Enthalpy travels with the donor temperature,
γ T/(γ−1) per unit nR. Use for linear restrictions at modest pressure differences
with negligible gas inertia, well mixed gas in each cavity and adiabatic jacket gas walls.
Two simultaneously exposed tanks are unsupported.

设 gas_bypass 后可按支路顺序给 manifold.vents。各支给固定正余隙 clearance_m3、
初始绝压 gas_Pa、气温 gas_K 和正气导 conductance_J_K_s_Pa。双湿口时各余隙密封。
单侧露口后，各支气体体积为余隙加 gas_m3，液阀关闭仍与露口箱交换气体。
流入支路的 nR 速率为气导乘箱与支路压差，焓按上游温度及上述公式输送。
限小压差线性节流、忽略气路惯性、各腔内均匀、夹套气壁绝热。双侧同时露口拒算。

For this option every command specifies vent_mode during exposure. Use drain for checks
allowing liquid to leave each jacket toward the submerged end, refill for the opposite
direction or hold for liquid isolation. Full jackets in refill discharge directly against
exposed tank pressure. The float still limits spill and waits for the last front.
These directed valves exclude crossflow between jackets. The solver finds the conducting
legs at shared header pressure, uses each front history for wet heat transfer and reports
share as a stroke volume fraction. The previous bypass remains available by omitting
vents and vent_mode. During exposure gas_network.stored_J, gas_nR_in_J_K and piston_work_in_J
list both tanks then each branch. vent_enthalpy_in_J lists signed branch imports.
The vent field in each branch holds the updated gas state for restart.

此选项要求每条指令给露口期间的 vent_mode。drain 只许夹套排至湿端，refill 反向，
hold 关闭液路。回灌时满支直接对露口箱气压排液。浮阀仍限制溢流并等待末支充满。
定向止回排除了支间对流。按共用集管压力求开通支路，逐支按液面历程算湿壁换热，
share 为本步流量体积分数。省略 vents 和 vent_mode 可复算原模型。露口期间
gas_network 中的储能、nR 与活塞功先列双箱再列各支，vent_enthalpy_in_J 逐支列净输入焓。
支路 vent 保留续算气态。

Synthetic / 合成例：exposure, first fill, float and restart / 露口、首支充满、浮阀、复位
9.643, 219.144, 235.884, 278.365 ms. At 0.2 s / 0.2 秒时支路气温 289.773, 309.135 K.
Pump work / 泵功 7.82475 mJ. Independent check / 独立解析校核：rigid adiabatic donor /
刚性绝热供气腔 p/p₀ = (n/n₀)^γ. These checks do not establish time convergence /
时间步误差仍须另查 #2714、#2698。

## Finite overturn after return / 回灌后的有限时间翻层

```sh
python -c 'from test_manifold_plume import plume; import json; print(json.dumps(plume()))' > plume.json
python -m os_physics.parallel_cycle plume.json > result.json
python -m unittest test_manifold_plume
```

On a density-corrected manifold tank, set overturn_m3_s ≥ 0 and disable
convective_adjustment. After withdrawal or top return, a hotter lower layer drives
a prescribed equal-volume exchange in both directions for the stroke duration.
overturn_m3 is one direction's volume. With lower and upper volumes L and U,
the upper-minus-lower contrast decays at (1/L + 1/U) times the sum of this
rate and mix_W_K divided by volumetric heat capacity (only the conductance
is divided). The tank and step mixing_potential_J give the change in
mean-subtracted gravitational energy during this exchange, including conduction.
For area A, the change is −ρgβ L U/(2A) times the contrast change.
The opposite energy enters sensible heat uniformly and both thermal_error_J
and system_error_J (if present) include the potential change. Unstable mixing
releases heat and stable diffusion draws heat. This split model omits potential
changes caused by uniform heating and advection. Refine max_step_s for changing
levels. Supply the turnover rate independently. There is no resolved plume velocity.

分层静压箱可设非负 overturn_m3_s，关闭瞬时 convective_adjustment。
每步先完成抽液或顶部回灌。下层偏热时按给定流率双向等体积交换，
overturn_m3 为单向累计交换量（本步）。层温差按两层体积倒数和乘
（翻层流率 + mix_W_K / 体积热容）指数衰减。逐箱及整步 mixing_potential_J
记录本步交换与导热造成的相对均温密度分布势能增量，按上式计算。
显热均匀补回相反数并入热账和系统账。未计均温变化和进出液所致势能变化。
需独立给定翻层流率，未解羽流速度场，液位变化时须细化时间步。

Synthetic fixed-volume inversion / 合成定容倒置例：16 K × exp(−1.6 t/s),
12.3421 µJ released in 0.6 s / 0.6 秒释放 12.3421 微焦，独立核对两层质心。

## Opposing flows and two gas cushions / 支间反流与双端气垫

```sh
# Installed package and tests path as above / 安装后按上文设置测试路径
python -c 'from test_manifold_cushions import cushions; import json; print(json.dumps(cushions()))' > cushions.json
python -m os_physics.parallel_cycle cushions.json > result.json
python -m unittest test_manifold_cushions
```

For a sealed accumulator jacket, supply manifold.cushions, omit gas_bypass
and vents, and keep both tank outlets submerged. A central partition divides
the jacket into equal volumes. Each end contains a liquid column from its
own header and an independent gas cushion against the partition. Such a
jacket can charge or discharge at either end and has no through flow. Include
ordinary full lines for through cooling. This replaces the float and check
valves only on equipment with these separate chambers. For a jacket that
drains on exposure and spills on refill use the earlier float model.

密封蓄液夹套用 manifold.cushions，省略 gas_bypass 和 vents，两箱吸口
均须淹没。中隔板等容分成两半，各自从集管到隔板依次为液柱、独立气垫。
两端可各自进出液，隔板不通液，可混接满管支路贯流冷却。仅此分腔设备
可替换前述浮阀和止回约束。露口排空与回灌溢流仍用原浮阀模型。

* plenum has positive volume_m3, gas_Pa (absolute) and gas_K. Two nonnegative
  tank_conductance_J_K_s_Pa connect the tank gases to this finite plenum.
  In ends give one entry per jacket, null for full, otherwise a pair in tank
  order. Each end specifies positive liquid_m3 below half capacity, gas_Pa,
  gas_K and conductance_J_K_s_Pa to the same plenum. Use the previous linear
  gas throttling law. station_K initializes the liquid where present.
* plenum 给正容积 volume_m3、绝压 gas_Pa 与气温 gas_K。两项非负
  tank_conductance_J_K_s_Pa 将箱气接至有限共腔。ends 按夹套排列，
  满管给 null，分腔按箱序给两端正值 liquid_m3（小于半容量）、gas_Pa、
  gas_K 和至共腔的 conductance_J_K_s_Pa。沿用上文线性节流，初液温按 station_K。
* Each header takes half header_Pa_s_m3 on its own net flow. Each half
  jacket takes half the branch resistance. Solve for all signed flows together.
  Resistance and layer density are frozen per stroke. Gas arrays list tanks,
  then split ends in branch order, then the plenum. Signed enthalpy imports
  omit the plenum whose import is minus the sum. Branch share is null.
  An observed sign change splits the stroke. seal ends integration when a
  liquid column empties or a pickup emerges. Check complete and gas_network.event.
* 每侧集管以本侧净流量计一半总管阻力，每半支取原支阻力一半。各流量
  联立带符号求解，每步冻结阻力与层密度。气态数组依次为两箱、分腔各端、
  共腔，净输入焓省略共腔（其值为负和）。支路 share 为空。检测换向则分步，
  液柱排空或吸口露出则以 seal 停算，查 complete 和 gas_network.event。
* Separate withdrawal and return paths communicate through the tank.
  Withdraw withdrawn_m3 from below before adding returned_m3 on top and
  mixing. Use finite overturn or conduction, no instantaneous adjustment.
  At jacket elevation zero, potential_change_J integrates density times g
  times layer centroid height over the actual tank volumes. advection_heat_J
  restores the difference between released potential and hydraulic work
  after accounting for mixing heat, including the density change of this
  uniform correction. system_error_J includes potential and rejected losses.
* 独立抽回液通道经箱体连通。先从底层取 withdrawn_m3，再在上层加入
  returned_m3，随后有限翻层或导热，不用瞬时调整。夹套高度为零，
  potential_change_J 按实际层容积、密度、重力和质心高度算势能变化。
  advection_heat_J 在扣除已有混合热后将释放势能与静压功之差均匀回热，
  含修正引起的密度变化。system_error_J 包括势能及外排损耗。

Synthetic first reversal / 合成首次换向 6.145 ms. Left volumes / 左端流入量
−11.063, +9.434 µL. Plenum / 共腔 100823.553 Pa. Check max_step_s and
separate discretization sensitivity. A crossing pair inside a gas solver
step can escape detection. No gas entrainment, liquid inertia, direct jet
short circuit or water hammer. 需检查步长与离散敏感性，同一气体内步两次
过零可能漏检。未解卷气、液体惯性、射流短接与水锤。

### Independent return checks / 独立回液止回

Set cushions.return_checks to true only for separate return diffusers that
stay submerged below expose_m3. A tank reaching expose_m3 disconnects
its pump and blocks withdrawal on **each** liquid leg. Its returns still
see the tank gas and liquid static head. Both pickups may be exposed at
once. Then through legs close, while either or both end cushions may still
return liquid. Reopen independently at immerse_m3 above expose_m3 and at
most the initial volume. Gas pipes stay open. A jacket losing its own
liquid seal still stops the solve. The level switches are ideal and have
no time delay. Refine the time step for missed short reversals and check
the stroke count for repeated switching.

仅在另设回液扩散口且该口低于露口液位、持续淹没时启用
cushions.return_checks。到 expose_m3 停该端泵并逐支禁止抽液，
回液仍承受气压和液体静压。两箱同时露口时贯流管关闭，
两端气垫仍可各自向箱回液。各箱到 immerse_m3 独立复位，
复位值高于露口且不高于初始液量。气路常通。夹套自身液封
丧失仍停止。理想液位开关不含时延，需加密核对短时换向及频繁启停。

gas_network.isolated_pickups lists the zero-based isolated tanks **during**
a stroke, switched_pickups those toggled at its end. 逐步列出步内隔离的
箱号与步末切换的箱号，从零起算。Synthetic / 合成复算：

```sh
python -c 'from test_manifold_cushions import returns; import json; print(json.dumps(returns()))' > returns.json
python -m os_physics.parallel_cycle returns.json > result.json
```

Right then left exposure / 右、左露口 0.709, 0.838 ms. First left reset /
左侧首次复位 1.393 ms after / 回灌量 3 µL. This is a level balance
check, not experimental validation. 只核对液量，未做实测。

## Unpartitioned jackets and return jets / 无隔板夹套与回灌射流

With the package installed, run outside the checkout with its tests on
PYTHONPATH. 安装后在仓外运行，将检出目录的 tests 加入 PYTHONPATH。

```sh
python -c 'from test_manifold_slugs import train; import json; print(json.dumps(train()))' > train.json
python -m os_physics.parallel_cycle train.json > result.json
python -m unittest test_manifold_slugs
```

Choose one manifold layout from the actual plumbing. 按真实管路选一项。

| Input / 输入 | Equipment / 设备 |
|---|---|
| gas_bypass, optional vents | Exposed tank supplies gas, refill interlock waits for all full. 露口箱供气，全部补满才解锁。 |
| cushions | Partitioned half jackets with separate gas pressures, stop on seal loss. 隔板两侧独立气压，失封停止。 |
| slugs | Horizontal unpartitioned lines. Every gas gap vents freely to one finite common volume. Separate submerged returns stay available. 水平无隔板，各气隙无阻连同一有限共腔，另有常浸没回液口。 |

For manifold.slugs supply the same plenum and two tank_conductance_J_K_s_Pa
as cushions. Input plenum.volume_m3 is rigid space alone. The initial
gaps_m3 is one list per line, each a sequence of separated increasing
[start, end] volume intervals measured from the left in m³. Use [] for a
full line and [[0, capacity]] for an empty one. Liquid takes station_K.
Output slugs.plenum.volume_m3 includes all gaps. Gas arrays list left,
right and plenum. Compare gas_network.volume_error_m3 with branch
volume_error_m3 and inspect both power and energy residuals.

manifold.slugs 沿用气垫的 plenum 和两项 tank_conductance_J_K_s_Pa。
输入 plenum.volume_m3 只含刚性空间。gaps_m3 逐支给有序且分离的
气隙 [起点,终点] 列表，坐标为从左端累计体积（立方米），满管 []，
空管 [[0,容量]]，液温取 station_K。输出共腔容积已含全部气隙，
气态数组依次为左箱、右箱、共腔。分查 gas_network 与各支路的
volume_error_m3 及功热余差。

Each port restrictor takes half the line resistance, independent of
liquid length. Both ends can drain into the tanks, seat when empty,
then prime again. Gas pressure is uniform between gaps. An isolated
liquid slug therefore stays still while exchanging heat with the walls.
An advancing end captures it in parcel order. The last gap closing
restores through flow. Event rows list admissions at the **start** and
branch_events (empty, join, fill) at the **end** under gas_network.
The journal preserves the command latch, gaps, liquid parcels and gas state.

每端节流器取一半支路阻力，与液长无关。两端都可排液入箱、排空止回、
重新引液。孤立液塞两侧等压，静止并与内衬换热。端柱追上时按原序接回，
最后气隙闭合即恢复贯流。gas_network.admissions 是步初引气，
branch_events 是步末排空 empty、接回 join 或充满 fill。
逐步日志保留指令是否执行、气隙、液塞与气态。

* A command may give admit_m3, one interior coordinate or null per line.
  It cuts a full line or an attached column once at command entry. The
  new gap starts at zero volume and must open under the solved heads.
  Admission in a detached slug or a nonopening cut is unsupported.
* 指令可给 admit_m3，逐支填内部体积坐标或 null。在指令开始时一次性
  切开满管或端柱，新气隙从零体积按压差张开。不支持切开孤立液塞
  或压差不足以张开的引气。
* In slugs, optional float_conductance_J_K_s_Pa adds a bypass per exposed
  tank. When leaving the both-wet state, optional exposure_taps_m3 triggers
  the same admission on specified full lines. Use null to skip a line.
  Like return_checks, exposure blocks that tank's supply and immersion
  restores it independently. See float_vent() for a synthetic left trip,
  jacket fill and level reset at 7.968, 15.106 and 16.307 ms.
* slugs 可给 float_conductance_J_K_s_Pa，逐箱露口时叠加旁通气导。
  从两端浸没转为露口时，exposure_taps_m3 可对指定满管触发同样引气，
  null 跳过。按独立止回规则逐端停供、再浸复位。合成 float_vent()
  左端露口、充满与复位时刻依次为 7.968、15.106、16.307 毫秒。
* For tanks with finite overturn, jet_entrainment ≥ 0 adds equal exchange
  in both directions after top return. jet_exchange_m3 is the prescribed
  ratio times gross returned volume. Contrast gains the factor
  exp(−jet_exchange_m3 × (1/L + 1/U)). The same potential and sensible
  heat balance applies, including advection corrections in slugs and cushions.
* 有限翻层箱可给非负 jet_entrainment，顶部回灌后双向等量交换。
  jet_exchange_m3 为该系数乘总回液量，层温差额外乘上式的指数因子。
  沿用势能与显热账，slugs 与 cushions 包括平流修正。

Synthetic train() drains the first jacket at 109.337 ms and refills both
by 232.144 ms. A separate symmetric case checks 53.14353336 ms against
independent integration of resistance divided by the adiabatic head
difference. Refine max_step_s for thermal splitting and possible missed
paired reversals. No measured entrainment, local jet trajectory, inertia,
capillarity, bubble transport, or water hammer.

合成 train() 首支在 109.337 毫秒排空，232.144 毫秒两支均充满。
另一对称例按阻力除以绝热压头差独立积分核对 53.14353336 毫秒。
需细化 max_step_s 检查热分步误差和成对换向漏检。无实测卷吸系数，
未解局部射流轨迹、惯性、毛细、气泡输运或水锤。

# Solid vibration / 实体振动

```sh
os-physics examples/solid_modes.json --fields mass_kg,frequency_Hz,relative_residual
python -m unittest discover -s tests -p test_solid_modes.py
```

Use the [solid](solid.md) frame, xyz nodes, four-node tetrahedra, materials
and fixed DOFs. Give positive density in kg/m³ for each member material.
Request the lowest `modes` (default one). Each mass-normalized `mode_shapes`
entry is a node-by-xyz array in kg⁻¹ᐟ². Signs and bases within repeated
eigenspaces are arbitrary. The consistent element mass has blocks
ρV(1+δij)I/20. `relative_residual` is the norm of Kφ−ω²Mφ divided by
the sum of term norms on free DOFs. It measures algebraic accuracy.
Refine the mesh to assess physical discretization error.

沿用[实体](solid.md)坐标系、节点、四节点四面体、材料与固定自由度，各材料密度须为正。
`modes` 指定最低阶模态数，默认一阶。振型按节点 xyz 输出，采用一致质量矩阵归一化，
单位 kg⁻¹ᐟ²，符号和重根空间内的基底可变。`relative_residual` 为自由分量特征方程
残差范数除以两项范数之和。另需加密网格检查离散误差。

For a common translating base the participation matrix is ΦᵀMR, with R
translating **all** nodes along x, y or z. `effective_mass_kg` gives its
entrywise square by mode and direction. Constraints and omitted modes can
reduce the directional sum below total mass. Supply `drive_Hz` and a single
global xyz peak acceleration `base_m_s2` for a harmonic sweep. Use exp(+iωt)
phasors with the same dimensionless `damping_ratio` for each retained mode
(default zero). Output relative displacement (m) and absolute acceleration
(m/s²) by frequency, node and axis. Increase mode count until responses
stabilize, including all repeated modes. Omitted modes contribute nothing
to relative response, even near their resonances.

共同平动基座的参与系数为 ΦᵀMR，R 沿 xyz 平移所有节点，含约束节点。各模态、各方向
的有效质量为参与系数的平方。约束与截断会使方向质量和低于总质量。扫频需提供
`drive_Hz` 与全局 xyz 峰值加速度 `base_m_s2`，采用 exp(+iωt) 相量。各保留模态
使用相同阻尼比，默认零。相对位移和绝对加速度按频率、节点、方向输出。
请完整保留重根模态，增加阶数检查响应收敛。截断模态的共振不会出现在计算中。

Synthetic checks include a unit tetrahedron (200 kg, fixed base, shear
pair at 10.066 Hz and axial mode at 17.435 Hz) and a 1 m fixed-free rod
with transverse motion blocked and ν=0. Refining from 2 to 16 axial segments
reduces first-frequency error against √(E/ρ)/(4L) from 2.51% to 0.037%.
Dense linear small-vibration model without prestress or contact.

合成算例包括底面固定的 200 kg 单位四面体和横向约束、泊松比为零的 1 m 固支自由杆。
杆沿长度由 2 段细化到 16 段时，一阶频率相对解析解的误差由 2.51% 降至 0.037%。
仅限小型线性微振动模型，不计预应力与接触。未经实测。

## Check truncation against direct response / 模态截断与直接解对照

```sh
python -m os_physics.base_response studies/base_sweep.json
```

From Python call `os_physics.base_response.sweep(**study)`. Supply source,
the six geometry/material/support keys from solid_modes inside structure,
one base acceleration vector (peak m/s²), drive frequencies in Hz and
retained mode counts. Set nonnegative Rayleigh coefficients a = mass_per_s
(s⁻¹), b = stiffness_s (s). Damping acts on relative velocity. On free DOFs

    [K − ω²M + iω(aM + bK)] u = −(M_full R)_free a_base
    ζ_j = (a + b ω_j²)/(2 ω_j).

Use direct complex solves as the reference on the **same mesh**. For
each modal truncation, max_error_m and max_accel_error_m_s2 give the
largest absolute complex component differences per frequency over all
nodes and axes. Output arrays use the phasor convention above. Compare
retained_mass_kg with available_mass_kg (all free modes) componentwise.
Avoid cutting through clustered modes. Counts splitting numerically equal
squared frequencies (relative difference ≤ 1e−10) are rejected.

In the synthetic example, axial displacement at the apex is
−50/(240000 − 20ω² + 88iω) m. Keeping the two shear modes misses
5.19 mm at 17.435 Hz, while retaining all three agrees within 1e−14 m.
The full spectrum and dense solves at each frequency limit this diagnostic
to small models. Refine the frequency grid and spatial mesh separately.
Rayleigh coefficients are synthetic here. No measured damping, rotating
base, mount compliance or contact changes are represented.

Python 可调用 `os_physics.base_response.sweep(**study)`。在 structure 内给出
实体模态所需的六个几何、材料及支承字段，另给来源、基座峰值加速度向量
(m/s²)、频率 (Hz) 和保留阶数列表。非负瑞利系数 a 为 mass_per_s (s⁻¹)，
b 为 stiffness_s (s)，阻尼作用于相对速度。按上式在同一网格直接复数求解，
各阶数的位移与绝对加速度误差分别取每个频点所有节点和方向的复数差值
模的最大值。各向保留质量与全部自由模态的可用质量比较，频率平方相对差
不超过 1e−10 时禁止拆分，邻近模态仍需自行检查。

合成算例只保留两个剪切模态时在 17.435 Hz 漏掉轴向响应 5.19 mm，三阶
全保留与直接解相差小于 1e−14 m。全谱及逐频稠密直接解适用于小模型。
仍需检查频率采样与空间离散。阻尼系数未经实测，不含基座转动、支承柔度或接触变化。

## Translating base history / 基座平动时程

```sh
python -m os_physics.base_response studies/base_pulse.json
```

Call `os_physics.base_response.history(**study)` for a structure initially at
rest relative to its support. Use times_s starting at zero and one xyz
acceleration in m/s² per time, interpolated linearly. Optional count keeps
the lowest modes (default all). The same Rayleigh model applies. Each
mass-normalized mode advances displacement q, velocity v, modal force f
and its interval slope by a matrix exponential,

    q′ = v,  v′ = f − (a + b ω_j²)v − ω_j²q,  f′ = slope,  slope′ = 0.

Output arrays follow time, node, xyz. Acceleration is absolute.
Kinetic energy uses relative velocity. Energies cover retained modes only.
Sparse input samples can miss peaks between times. Add samples along
the same ramps to resolve peaks, and separately check the physical input
bandwidth, mesh, modal truncation and damping. Dense full eigensolve even
for reduced output. No initial offset, independent support motion or
time-dependent contacts.

The synthetic triangular 0.1 m/s² pulse ends at 20 ms. Total relative
mechanical energy then decreases from 48.10 µJ to 33.86 µJ at 100 ms.
For an independent check apply axial acceleration t (SI), zero damping
and ω = √12000 rad/s. The apex response is −2.5(t − sin(ωt)/ω)/ω² m.

用 `os_physics.base_response.history(**study)` 计算相对支承从静止开始的响应。
times_s 从零开始，每个时刻给出三轴加速度 (m/s²)，时刻之间线性插值。count
可选，默认保留全部模态。沿用上述瑞利阻尼，逐阶对位移、速度、广义力和
区间力斜率组成的状态作矩阵指数推进。输出顺序为时间、节点、xyz。加速度为
惯性系中的有符号分量，动能由相对速度计算，能量仅含保留模态。
沿原斜坡插入采样点可检查漏峰，输入带宽、网格、模态截断和阻尼仍需单独
核对。截断仍计算稠密全谱，不支持初始偏移、各支座独立运动或时变接触。

合成三角脉冲峰值 0.1 m/s²，20 ms 结束，此时相对机械能 48.10 µJ，至
100 ms 降至 33.86 µJ。另用上式无阻尼、单位斜率轴向加速度的解析响应核查。

## Sparse direct sweeps / 稀疏直接扫频

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/sparse_sweep.py
python -c 'import json; from benchmarks.sparse_sweep import cantilever; print(json.dumps(cantilever()))' > /tmp/physics-cantilever.json
python -m os_physics.base_response /tmp/physics-cantilever.json
```

Use `os_physics.base_response.sparse_sweep(**case)` or replace counts in
the sweep input with observe, a nonempty ordered list of unique zero-based
node indices. Each phasor array in direct has dimensions frequency ×
selected node × xyz, including support nodes if requested. All other
frequency inputs and the relative Rayleigh damping law are unchanged.
max_residual_N is the largest magnitude of the complex free-DOF force
imbalance at each frequency. stiffness_nnz and mass_nnz count free system
nonzeros. There is no modal truncation or dense eigensolve on this path.

The solver checks static support stability and factors the scaled
complex dynamic stiffness separately per frequency. It only retains the
requested responses between frequencies. Assembly buffers and sparse LU
fill still consume memory. A tiny pivot can flag ill-conditioning, but a
small residual alone cannot certify accuracy near a resonance. Check
frequency spacing, physical damping and mesh refinement independently.

The synthetic cantilever has 3456 linear tetrahedra and 2520 free DOFs.
At 0, 1000 and 1200 Hz the largest force imbalance was below 3e−13 N,
and zero-frequency relative displacement agreed with an independent
static gravity solve to within 2e−20 m at the two selected nodes. These
are sample numerical comparisons on one mesh without measurement data.

在扫频输入中将 counts 换为 observe，按顺序指定不重复的零起始节点编号，
或调用 `os_physics.base_response.sparse_sweep(**case)`。direct 内各相量
按频率、所选节点、xyz 排列，可含支承节点。其余输入及相对瑞利阻尼
与上述扫频一致。max_residual_N 为逐频自由分量复数力残差的最大模，
stiffness_nnz、mass_nnz 分别为自由系统刚度与质量矩阵非零元数量。

该路径先检查静态支承稳定性，逐频缩放并分解复数动态刚度，无需稠密
特征值求解或模态截断。跨频点只保留所选响应。组装缓冲与稀疏分解填充
仍占内存。小主元可提示病态，共振附近残差小也不能保证响应准确，应
另查频率间隔、实际阻尼和网格。合成悬臂含 3456 个线性四面体、2520 个
自由度，三个频点最大力残差低于 3e−13 N，两个观测节点的零频相对位移
与静力重力解相差小于 2e−20 m。仅为单网格数值对照，未使用实测。

### A small force residual near an undamped pole / 无阻尼共振附近的微小力残差

In `studies/base_sweep.json`, set ρ to 1224 kg/m³, fix DOFs 9 and 10
in addition to 0–8 and set both damping coefficients to zero. Use
A = (0,0,0), B = (0,0,1) m/s² as in the phasor convention below.
The remaining tip coordinate has stiffness 240000 N/m and mass 20.4 kg.
At √(14400000/1224)/(2π) Hz there is no bounded harmonic solution.
With `observe=[3]` the earlier sparse solve gave +438086664192i m
with zero computed force residual on one build. The dense sweep
rejected that frequency.

For positive frequency and zero damping, the sparse sweep now also
tests the computed nonzero response direction x. With D = diag(M)
and r = (K − ω²M)x, the distance from ω² to the nearest generalized
eigenvalue satisfies, in exact arithmetic,

    min_j |λ_j − ω²| ≤ √(r* M⁻¹ r / (x* M x)) ≤ √(2 r* D⁻¹ r / (x* M x)).

The first bound follows by expanding x in mass-normalized modes.
The second uses M ≥ D/2 for each linear tetrahedron, preserved under
assembly and restriction. Reject if the final estimate is at most
10⁻¹² ω². This supplements the pivot check. Other responses can miss
a pole, especially when the load does not excite it. No rounding
error bound or spectrum search is implied.

在 `studies/base_sweep.json` 中设密度 1224 kg/m³，在 0–8 以外再固定
9、10 自由度，两项阻尼清零。按下文约定取 A = (0,0,0)、B = (0,0,1)
m/s²。顶点剩余自由度刚度 240000 N/m、质量 20.4 kg，在上述解析共振频率
没有有界谐响应。旧稀疏路径设 `observe=[3]` 一次得到 +438086664192i m，
计算力残差恰为零，稠密路径拒绝该频点。

现对正频、无阻尼、非零响应方向 x 增加上式检查。第一步将响应按质量
归一化振型展开，第二步利用线性四面体质量矩阵满足 M ≥ diag(M)/2，
组装并限制到自由分量仍成立。末项不超过 10⁻¹² ω² 时拒绝该频点，
原主元判据保留。此估计未计舍入，也未搜索全谱，激励未覆盖的共振
仍可能漏检。复算可用 `PYTHONPATH=.:tests python -Werror -m unittest test_sparse_sweep_pole`。

### Drive selected nodes independently / 多点独立时程加载

```sh
os-physics --analysis base_history studies/nodal_history.json --fields cell_stress/sampled_peak_Pa,cell_stress/sampled_peak_time_s,relative_m/10/4
```

A synthetic test piece is fixed at nodes 0–2. Apply a triangular 4 N
pulse in z at node 3 and a later 2 N pulse in y at node 4, then let it
vibrate freely. With all modes, the two sampled von Mises peaks are
3.35 and 7.22 Pa at 16 ms. At 20 ms node 4 moves +3.83 µm in y.
To compare direct time integration and add simultaneous base motion:

合成试件固定节点 0–2，节点 3 沿 z 加 4 N 三角脉冲，节点 4 稍后沿 y
加 2 N 三角脉冲，卸载后自由振动。全模态下两个单元的采样等效应力
峰值分别为 3.35 和 7.22 Pa，均在 16 ms。20 ms 时节点 4 沿 y 位移
+3.83 µm。可用以下代码对照直接积分，再叠加基座运动。

```python
import json
from pathlib import Path
from os_physics.base_response import history, sparse_history

case = json.loads(Path("studies/nodal_history.json").read_text())
modal = history(**case)
direct = sparse_history(**case, observe=[4])
print(modal["relative_m"][-1][4], direct["relative_m"][-1][0])
case["base_m_s2"] = [[0., 0., .01] for t in case["times_s"]]
combined = sparse_history(**case, observe=[4])
print(combined["cell_stress"]["sampled_peak_Pa"])
```

In both methods set `nodal_loads.nodes` to distinct zero-based vertex
indices and supply `nodal_loads.forces_N` indexed by input time, listed
node, then xyz in the structure frame. Values are applied forces in N,
including at time zero. Distribute a known resultant over its loaded
area before entry. Forces on fixed DOFs change only support reactions.
Omit both base inputs for stationary supports, or add either
`base_m_s2` or `acceleration_logs`. Forces interpolate linearly on
`times_s`. The returned load table includes any extra acceleration log
knots. Modal probes and omitted-mode estimates include the node forces.
Newmark work uses total effective force on relative motion. Check mesh,
step size and mode count before using local stresses near point loads.

两个入口的 `nodal_loads.nodes` 均为从零起算、不重复的顶点编号。
`nodal_loads.forces_N` 按输入时间、所列节点、结构系 xyz 排列，
单位 N，包含初始时刻。在输入前按受力面积分配合力，约束分量仅改变支承反力。
省略两种基座输入时支座静止，也可叠加 `base_m_s2` 或
`acceleration_logs` 之一。节点力在 `times_s` 之间线性插值，
返回力表含加速度日志插入的时间点。模态探针和省略模态估计均计入
节点力。Newmark 功按总等效力与相对运动计算。使用集中力附近的局部
应力前，应检查网格、时间步与保留阶数。

### What do the supports transmit? / 支承传递了什么力？

```sh
os-physics --run-example analysis/nodal_history --fields support_reactions/resultant_N,support_reactions/moment_Nm
```

Pass distinct `support_nodes` to either history solver. Each vertex must
have at least one fixed component. With no selection, a nonzero force on
a constrained DOF requests all supports automatically. Otherwise recovery
is off by default. The example sums nodes 0–2 and gives +4.20 N along z
at the 4 ms sample.

两个时程入口均可用 `support_nodes` 指定不重复的支承节点，每个节点
至少约束一个分量。省略时，约束方向有非零外力就自动输出全部支承，
否则默认不计算。上例合计节点 0–2，4 ms 采样时 z 向合力为 +4.20 N。

`support_reactions.forces_N` is support on solid at each returned time,
in listed node order and structure xyz. Free components are zero, see
`fixed_xyz`. Only the selected nodes enter `resultant_N` and the
right-hand `moment_Nm` about the structure origin at undeformed positions.
On constrained rows use M times absolute acceleration, plus Rayleigh
damping on relative velocity and stiffness on relative displacement, minus
applied nodal forces. Fixed loads do no relative work. If `truncated` is
true, these reactions use retained motion only. Check convergence in
mode count as omitted free-row dynamics can affect balance.

`support_reactions.forces_N` 为各返回时间的支承对结构作用力，按所列
节点及结构系 xyz 排列，自由分量填零，见 `fixed_xyz`。`resultant_N`
和 `moment_Nm` 仅合计所选节点，力矩按未变形位置相对结构系原点取右手方向。
在约束行上以一致质量乘绝对加速度，加上相对速度的瑞利阻尼力和相对位移的
弹性力，再扣除节点外力。约束上的外力不做相对功。`truncated` 为真时
仅用保留模态恢复反力，遗漏的自由行响应可能影响平衡，需核查阶数收敛。

### Which tetrahedra carry the largest transient stress? / 哪些单元的瞬态应力最大？

Select tetrahedra by zero-based row number in `structure.tetrahedra`.
Both `base_history` and `sparse_history` accept `stress_cells`, a nonempty
list without duplicates. Omit it to skip recovery. In the sparse solver
`observe` still selects the nodes to save. Stress uses all four vertices
of each requested cell even when those nodes are absent from `observe`.

在 `base_history` 和 `sparse_history` 中，用 `stress_cells` 指定
`structure.tetrahedra` 从零起算的行号，列表非空且不重复。省略时
不计算应力。稀疏时程中 `observe` 仍用于选择保存哪些节点，计算应力时
始终使用所选单元的四个顶点，无需逐一列入 `observe`。

```sh
python -c 'import json,pathlib; case=json.loads(pathlib.Path("studies/base_pulse.json").read_text()); print(json.dumps(dict(case,stress_cells=[0])))' |
  os-physics --analysis base_history - --fields cell_stress/sampled_peak_Pa,cell_stress/sampled_peak_time_s
```

```python
import json
from pathlib import Path
from os_physics.base_response import history, sparse_history

case = json.loads(Path("studies/base_pulse.json").read_text())
case["stress_cells"] = list(range(len(case["structure"]["tetrahedra"])))
for result in (history(**case), sparse_history(**case, observe=[0])):
    fields = result["cell_stress"]
    peaks = fields["sampled_peak_Pa"]
    i = peaks.index(max(peaks))
    print(fields["cells"][i], peaks[i], fields["sampled_peak_time_s"][i])
    for t, values in zip(result["times_s"], fields["stress_Pa"]):
        print(t, dict(zip(fields["components"], values[i])))
```

`cell_stress.stress_Pa` is indexed by time, selected cell and component
(xx, yy, zz, xy, yz, zx) in the structure frame. Each linear tetrahedron
uses its own elastic law and relative displacement. These are signed,
constant element stresses without smoothing, thermal preload or damping
stress. `von_mises_Pa` gives one scalar per time and cell. The sampled
peak and its first time refer to this scalar on the returned `times_s`.
The synthetic pulse gives 17.19 Pa at 20 ms with all modes and 14.95 Pa
at 100 ms with the coarse Newmark steps. Refine the time grid and mesh,
and check modal truncation before interpreting the largest sampled value.
The sampled maximum can miss an intervening peak.

`cell_stress.stress_Pa` 按时间、所选单元、分量 (xx, yy, zz, xy, yz, zx)
排列，沿用结构坐标系。按各线性四面体的弹性本构和相对位移计算单元常值
有符号应力，不平滑，不含热预载或阻尼应力。`von_mises_Pa` 给出各时刻
各单元的等效应力。峰值与首次达到时间只针对返回的 `times_s` 采样点。
合成脉冲中，全模态结果为 20 ms 时 17.19 Pa，粗步长 Newmark 结果为
100 ms 时 14.95 Pa。需加密时间与空间网格并检查截断，采样之间仍可能
出现更高峰值。

## Sparse base history · 稀疏基座时程

Add `"observe":[3,0]` to studies/base_pulse.json and run the base_response
command above, or call sparse_history in Python. The order of observe
defines the second axis of displacement, velocity and acceleration.
This selects average-acceleration Newmark (β=1/4, γ=1/2) on the full free
system with consistent mass, relative Rayleigh damping and zero initial
relative motion. Initial acceleration follows force equilibrium, including
mass coupling to prescribed nodes. step_factorizations counts effective
matrix decompositions only. The latest is reused for identical adjacent
time steps. Sparse LU fill can still dominate memory.

work_J accumulates mean effective base force dotted with relative
displacement increments. dissipated_J integrates damping loss from
interval-mean relative velocity. imbalance_J subtracts accumulated loss
and instantaneous relative kinetic and elastic energy from work.
max_residual_N gives free equilibrium error at each sample. Check
time resolution even when these ledgers close. No algorithmic damping
of unresolved high frequencies is applied.

Run `python benchmarks/base_transient.py`. For a triangular pulse on the
2520 free DOF synthetic cantilever, halving steps from 122.07 to 61.04
to 30.52 µs gives sampled peak absolute values of relative z tip motion
22.93, 24.48 and 24.84 nm. Each uses one effective factorization.
Compare against exact small modal cases with tests/test_sparse_history.py.

基座时程增加 observe 后按指定节点顺序输出，采用全自由度 Newmark 平均加速度法，
初始相对位移速度为零，加速度按平衡求出。仅复用相邻等长步的有效矩阵分解。
work_J 为等效基座载荷做功，dissipated_J 用步内平均速度计算阻尼耗散，
imbalance_J 为扣除耗散、相对动能和应变能的差额。逐点检查力残差，另需减半
步长核对峰值。三角脉冲算例的相对位移峰值随加密从 22.93 变为 24.84 nm。
未加入高频数值耗散，稀疏消元仍可能有较大填充。

## Independent support motion / 各支点独立运动

```sh
os-physics examples/support_drive.json --fields samples/2/input_W,samples/2/support_power_W,samples/2/imbalance_W
python -m unittest discover -s tests -p test_support_drive.py
```

Use kind support_drive with the six solid_modes structure fields above.
Each drive_Hz row has one peak complex displacement (prescribed_real_m,
prescribed_imag_m) per fixed DOF in input order (3 × node + xyz offset).
Zero means held still. Repeat frequencies for different phases. At zero
frequency use real inputs for statics. With exp(+iωt), D=(1+iωb)K−ω²M,
solve (Du)free=0 including the prescribed mass coupling. Reactions (Du)fixed
act on the solid. Output absolute xyz displacement in observe node order.
Each support component delivers mean power Re[conj(F)iωu]/2, possibly
negative. imbalance_W subtracts bω²uᴴKu/2 from their sum. Only internal
stiffness damping b (stiffness_s) is included. Use a stable linear mesh with
at least one free DOF. Check spatial and frequency resolution near resonances.
No contact switching or measured data.

The synthetic example first rotates rigidly about −y, then moves all three
supports along z at 10 Hz, then advances node 1 by 90°. The last case
excites shear near 10.066 Hz. With s=1+iωb the apex x amplitude follows
80000s(1−i)10⁻⁶/(80000s−20ω²) m from shear stiffness and consistent apex
mass. Its magnitude is 78.10 µm. Net input is 187.72 µW.

使用 support_drive 与上述实体结构字段。每行对应一个频率，以 fixed 自由度顺序
给定位移峰值实部与虚部（米），零表示静止，同频可比较不同相位。静力用零频
实数输入。按 observe 节点顺序输出绝对位移。反力为支点对实体的力，平均功率
可负，净输入减内部刚度阻尼耗散得到 imbalance_W。保留质量耦合，至少保留一个
自由分量且支承须稳定。合成例先绕负 y 刚转，再沿 z 同相激励，最后将节点 1
提前 90°，接近剪切共振，顶点 x 振幅 78.10 µm，净输入 187.72 µW。共振附近另查
频率间隔与网格，未模拟接触切换，未经实测。

### Two driven ends / 双端激励解析对照

```sh
python benchmarks/driven_rod.py
python benchmarks/driven_rod.py --emit 32 | os-physics - --fields samples/1/input_W
```

Synthetic 1 m rod along x, area 0.01 m², ν=0, transverse DOFs held,
E=1 MPa, ρ=1000 kg/m³, b=0.2 ms. End displacements A=1 µm and
B=0.5i µm. For E*=E(1+iωb) and k=ω√(ρ/E*), solving E*u″+ρω²u=0 gives

    u(x) = [A sin(k(1−x)) + B sin(kx)] / sin(k)
    F = 0.01 E* [−u′(0), u′(1)]
    P = Re(Fᴴ iω [A,B]ᵀ)/2.

At the undamped fixed-end fundamental (15.811388 Hz), P=62.5157 µW.
Even with an imbalance below 4e−20 W the four-segment model misses 86.7%
of that power. At 16, 32 and 64 segments the absolute relative errors
are 2.76%, 0.238% and 0.0303%. The largest nodal complex displacement
errors are still 5.59, 1.42 and 0.354 µm. Compare end resultants and
motion separately. Only axial spacing changes. This is a discrete
frequency comparison, with no inferred error bound or measurement.

合成 1 m 杆沿 x，截面 0.01 m²，横向锁定，泊松比零，弹性模量 1 MPa，
密度 1000 kg/m³，刚度阻尼 0.2 ms，端位移分别为 1 和 0.5i µm。
上式由纵波方程及端面外法向求得。在无阻尼固支基频处，连续体输入
62.5157 µW。四段网格功率差额小于 4e−20 W，仍低估 86.7%。轴向加密至
16、32、64 段，功率相对误差分别为 2.76%、0.238%、0.0303%，节点复位移
最大绝对误差仍有 5.59、1.42、0.354 µm。须分别检查端面合力与位移。
这里只比较离散频点，未给出误差上界，未经实测。

### Audit the driven modes / 支点响应模态检查

```sh
python -c 'from benchmarks.shutter import drive; import json; print(json.dumps(dict(drive(1,1200), audit_modes=4)))' | os-physics - --fields samples/0/audit
```

Optional audit_modes on support_drive retains the lowest fixed-support
modes beside the direct solve. Extend each complex prescribed motion
statically to all nodes as h, then project the free entries of ω²Mh
and add modal displacements to h. This reproduces statics even when
truncated. drive_minus_natural_Hz is signed, damping_ratio is per mode.
max_error_m compares the largest absolute component difference to the
direct phasor over all nodes. observed_error_m follows observe and xyz.
Near-full counts (at least free DOFs minus one) use dense eigenanalysis.
Avoid splitting clustered modes. Frequency proximity alone does not imply
participation. The synthetic example gives 2.26 nm maximum truncation
difference but a [separate spatial comparison](shutter.md#frequency-and-spatial-error--频率与空间误差)
at the far probe differs by 19.03 µm on the same coarse resolution.

给 support_drive 加 audit_modes 后，同时计算最低若干固支模态。先静力延拓
复位移得到 h，再投影 ω²Mh 的自由分量，把模态位移加回 h，截断后仍能恢复
静力。逐阶给出驱动减固有频率的有符号差和阻尼比。max_error_m 为所有节点
相对直接解的最大复分量差模，observed_error_m 按测点与 xyz 排列。保留数
达到自由度数减一时转稠密特征求解，避免截断密集模态。接近频率并不保证
参与明显。例中截断差仅 2.26 nm，粗网格与独立六面体的远点差却达 19.03 µm。

### Flexible anchors and phase / 柔性支点与相位

```sh
python benchmarks/drive_fit.py --segments 8 > fit.json
python -m os_physics.identify fit.json
python benchmarks/drive_fit.py --segments 8 --single > weak.json
python -m os_physics.identify weak.json
```

In support_drive, optional springs groups select global dofs from fixed.
The prescribed motion now drives the outer anchor of each selected DOF.
Assign stiffness_N_m per DOF, or include positive weights summing to one
to partition a group total. Springs are independent and lossless. Solve
(Du)ⱼ = Kⱼ(Uⱼ − uⱼ) on released components. Keep at least one original
free DOF. See below for modal damping with springs. Optional
delays groups multiply anchor phasors by exp(−iω delay_s). No duplicate
dofs within either list. Reactions act on the solid and power uses the
delayed anchor motion. The solid's own stiffness alone enters damping.

[Identify](identify.md) accepts springs/0/stiffness_N_m, stiffness_s and
delays/0/delay_s (positive estimates only, indices as needed). Observe
samples/0/displacement_real_m/0/0 or samples/0/reaction_imag_N/0, either
quadrature, respecting observe or fixed order respectively. Phase can wrap.
Check different starts and frequencies. A drive lag changes mechanical
excitation and differs from a [shutter offset](shutter.md).

Use the rod above with K=20000 N/m at left, right lag 3 ms and b=200 µs.
Generate independent observations from u=a cos(kx)+c sin(kx) satisfying
−E* A k c=K(LEFT−a), u(1)=RIGHT exp(−iω delay_s). Compare real and
imaginary parts at x=0, 0.5 m at 4 and 9 Hz, holding out 11 and 13 Hz.
Synthetic noiseless data with assumed independent 1 nm scales. Only axial
spacing changes. The 7 Hz midpoint alone gives rank 2 of 3 at n=8. The
two-probe fit has full local rank, yet the inferred damping and joint
holdout score depend strongly on the mesh. No measured accuracy claim.

| segments | K (N/m) | b (µs) | lag (ms) | holdout χ² |
|---:|---:|---:|---:|---:|
| 4 | 19836 | 12.37 | 3.657 | 66047 |
| 8 | 20046 | 136.23 | 3.173 | 8563 |
| 16 | 20055 | 175.11 | 3.047 | 1483 |
| 32 | 20035 | 189.35 | 3.014 | 301 |

support_drive 可选 springs 分组从 fixed 选全局 dofs，给定位移改为弹簧外端
激励。每个分量独立使用 stiffness_N_m，若给正权重 weights 且和为一则按权重
分配组总刚度。弹簧无损，阻尼仅作用于实体，保留至少一个原自由分量。柔性
支点模态阻尼见下文。delays 分组按上式给激励加时延，各列表内部自由度
不得重复。反力作用于实体，功率使用延迟后的外端运动。辨识路径见上，仅拟合
正参数，复位移和反力实虚部按 observe 和 fixed 排列。相位可能绕回，应变更
初值和频率核对，支点时延与曝光错时须分开处理。

沿用上文合成杆，左端刚度 20000 N/m，右端延迟 3 ms，刚度阻尼 200 µs。
用上式连续体解生成无噪声观测，假定各分量独立、尺度 1 nm。8 段仅用
7 Hz 中点复位移时秩为 2，无法分辨三个参数。改用左端和中点 4、9 Hz
实虚部，留出 11、13 Hz，局部满秩。仅沿轴加密，表中阻尼和联合留出
得分仍强烈依赖网格。未经实测。

### Modal coupling with lossless springs / 无损弹簧与模态耦合

```sh
python -c 'from benchmarks.drive_clock import model; import json; c=model([1200.]); c["springs"]=[dict(dofs=[i for i in c["structure"]["fixed"] if i%3==2],stiffness_N_m=1e7)]; print(json.dumps(dict(c,audit_modes=4)))' | os-physics - --fields samples/0/audit
```

With springs, audit_modes includes released DOFs. Let Φ be mass-normalized
undamped modes of the solid plus springs. Extend prescribed motions to h
by static equilibrium including the anchor loads. Let K denote only the
solid stiffness. Projecting on free components gives

    C = b Φᵀ K Φ
    [diag(ωⱼ² − ω²) + iω C] q = Φᵀ (ω² M − iω b K) h.

The dense coupled modal_damping_per_s replaces damping_ratio for springs.
Keep the count small to limit matrix storage and solve cost. For either
support type, exposure adds signed modal_minus_direct_rad per window.
The synthetic n=1 cantilever with nine 10 MN/m z springs at 1200 Hz gives
first-window differences of −436, −440, −3.48 and +0.425 nrad with 1,
2, 4 and 8 modes. Modal errors need not decrease monotonically. This is
a same-mesh test with fixed nodal supports, without experimental data.

有弹簧时 audit_modes 含释放的自由分量。用实体加弹簧求质量归一化无阻尼
模态 Φ，静力延拓 h 包含外端载荷，K 仅为实体刚度。按上式解耦合方程，
稠密阻尼矩阵 modal_damping_per_s 取代 damping_ratio。注意阶数带来的存储
和求解代价。两类支承均可加 exposure，逐窗输出模态减直接解的有符号角差。
合成 n=1 悬臂九根 z 向弹簧各 10 MN/m，1200 Hz 保留 1、2、4、8 阶第一窗
角差依次 −436、−440、−3.48、+0.425 nrad，未必单调。仅同网格对照，无实测。

### Distributed moving supports / 分布式运动支承

For support_drive, optional face_springs rows give three exterior triangle
`nodes`, Cartesian `axis` (0, 1 or 2) and three nonnegative `stiffness_N_m3`
values in node order, at least one positive. Use each face once per axis.
Include all corresponding DOFs in fixed with prescribed support motion,
without nodal springs there. Both the drive phasor and solid displacement
use linear interpolation. Integrate their difference against each test
function and the linearly varying stiffness exactly. The resulting coupled
elastic matrix acts on static lift, harmonic forcing, modal stiffness and
reactions. Springs are lossless. Use `python benchmarks/face_drive.py`.

在 support_drive 中逐个外三角形指定节点序列、笛卡尔方向和对应三个非负面刚度
（至少一个正值）。每面每方向一次，对应自由度均列入 fixed 并提供驱动，不叠加
节点弹簧。线性插值复幅值与面刚度，精确积分三次项，弹簧无耗散。合成 n=2、
1200 Hz、62.5 µs，偏置系数 −0.9 和 +0.9 的节点弹簧读数 −206.613、
−201.104 µrad，同剖分面积分 −206.991、−201.352 µrad。镜像差仍达
5.639 µrad，不能仅用支承离散解释与独立六面体的差异。未实测。

### First-mode frequency substitution / 替换首阶频率

With optional scikit-fem 13.0.0 and one BLAS thread, run
`python benchmarks/drive_detune.py`. To reproduce just the P1 engine case,
use `python benchmarks/drive_detune.py --emit | os-physics - --fields samples/1/exposures`.
Same node locations, y-mirrored P1 tetrahedra, Q1 and Q2 bricks, same linear
root bed (+0.9 grade), 1 µm drive, 60 µs lag and 90 µs far clock offset.
At both probes the independent P1 complex response is checked against
support_drive. In coordinates relative to the base, add
(ω²_Q2 − ω²_first) (Mφ)(Mφ)ᵀ to the stiffness only, with mass-normalized
first mode φ. Keep forcing, damping, drive frequency and shutters fixed.
Subtract the modified reading from the original for frequency_rad and
subtract Q2 from the modified reading for remaining_rad. The latter still
mixes mode shapes, participation, damping and higher modes. Probe errors
are complex magnitudes and do not add. This intervention assumes an
isolated first mode. Q2 is a numerical comparison, without measured data.

Synthetic n=2, 1200 Hz, 62.5 µs / 合成同节点对照，角度单位 µrad

| Element | First Hz | Direct | Modified | Q2 | Frequency | Remaining |
|---|---:|---:|---:|---:|---:|---:|
| P1 | 1243.447 | −186.676 | 70.410 | 72.909 | −257.086 | −2.498 |
| Q1 | 1123.054 | 99.245 | 72.491 | 72.909 | 26.754 | −0.418 |

按上面两条命令复算。y 镜像四面体、一次与二次六面体采用相同节点位置、
线性面支承和读出时序，另核对独立组装的 P1 两点复位移。基座相对坐标中
只把孤立首阶的无阻尼频率换成 Q2 的 1089.669 Hz，保留激励、阻尼与曝光。
原值减替换值给出频移贡献，替换值减 Q2 仍含振型、参与系数、阻尼和高阶差异。
P1 反号主要来自首频跨过驱动频率。测点误差为复数模长，不能直接相加。
仅数值比较，未经实测。

### Periodic support histories / 周期支点时程

`os-physics examples/periodic_drive.json --fields history/exposures,history/mean_input_W`

For support_drive replace drive_Hz and both prescribed arrays with
`periodic`. Supply N ≥ 2 rows of support_m (m, columns in fixed order,
spring anchors where applicable), sampled from zero every positive dt_s.
Omit the repeated endpoint. The period is N dt_s. The model assumes
steady response to the periodic trigonometric interpolant, including DC
and a pure cosine at Nyquist for even N **before** applying delays.
Unresolved higher frequencies alias. Refine the sampling, especially near
resonance. No startup or decay from arbitrary initial conditions.

Each samples row solves one real Fourier line including all inputs with
relative phases. Cost scales with floor(N/2)+1 sparse harmonic solves.
history gives times_s, displacement_m (time × observe × xyz), reaction_N
(time × fixed) and continuous period mean input and loss. To read full
motion, list all nodes in observe and omit exposure. With two aligned
probes, history/exposures integrates the tones over each exact window
before taking the angle, including between samples and across periods.
For the synthetic example, 25 ms and 100 ms give 0.086533 and 0.500000
µrad, mean input 3.83149 µW. These are synthetic, uncalibrated readings.

在 support_drive 里用 periodic 替代频率和两组规定位移。support_m 每行按
fixed 顺序输入支点位移（有弹簧时为外端，米），从零起每隔正 dt_s 一行，
共 N ≥ 2 行，周期 N dt_s，不重复末点。采用周期稳态三角插值，包括直流，
偶数点最高频在加时延前按纯余弦。高频会混叠，尤其近共振需加密复核。
没有任意初值的起动瞬态。每个频率同时求全部支点，需 floor(N/2)+1 次谐响应。
history 按时间输出观察点三向位移和支承反力，另有连续周期平均功率。
全场可列出所有节点并省去曝光。两个对齐观察点可跨周期精确积分各分量，
先叠加再取角。上例 25 和 100 ms 分别为 0.086533 和 0.500000 µrad，
平均输入 3.83149 µW，仅合成对照。

### Independent startup accelerations / 多支点独立起动

`os-physics examples/support_startup.json --fields history/exposures,history/imbalance_J`

For support_drive use transient in place of harmonic or periodic inputs.
Provide strictly increasing times_s from zero and support_m_s2 with one
acceleration per time and fixed DOF, applied to the outer end of each
spring or directly to the rigid support. Time shifts belong in these
samples. Omit delays and audit_modes. Supply absolute initial_m and
initial_m_s (node × xyz, default zero). Optional anchor_m and anchor_m_s
vectors in fixed order default to the corresponding initial fields and
must match them at rigid supports. A different initial spring extension
introduces stored energy. Use all nodes in observe for full fields.

Average-acceleration Newmark integrates both support and solid kinematics
in the named inertial frame. Acceleration bias can cause long-term drift.
The consistent mass couples prescribed acceleration to free DOFs. history
contains sampled displacement, velocity, acceleration, support motion,
reactions on the solid, cumulative input work (mean reaction times anchor
increment), solid damping loss, kinetic, solid and spring energies.
imbalance_J includes initial energy. Small balance errors do not establish
time resolution. Two aligned nodes support shutter integration on linear
segments within recorded times. Refine steps and resolve high modes.

Synthetic 5 ms startup gives 0.199399 µrad. Run
`python -m unittest discover -s tests -p test_support_history.py`.
For the undamped tetrahedron with uniform rigid root acceleration 1 m/s²,
relative free-tip z obeys 20 z″ + 240000 z = −50 in SI units. Nonzero
initial displacement and velocity give about fourfold error reduction
per step halving over 12 ms. No experimental calibration.

在 support_drive 中用 transient 替代频域或周期输入。从零起严格递增的 times_s
对应每行 support_m_s2，按 fixed 顺序给刚性支点或弹簧外端加速度，直接在采样中
体现时延，省去 delays 与 audit_modes。初始绝对位移和速度 initial_m、initial_m_s
按节点三列，默认零。anchor_m、anchor_m_s 按 fixed 顺序，默认取相应初值，
刚性分量必须一致。初始弹簧伸长可引入预载。observe 列出所有节点可取全场。

在惯性系对支点和实体同步做平均加速度 Newmark 积分，保留一致质量的已知加速度项。
加速度偏置会累积漂移。history 含三向运动、支点运动与反力、平均反力乘外端增量
累计的功、耗散、动能与两项弹性能，能量差计入初值。两对齐测点可在记录范围内
按线性插值积分曝光。能量平衡不能替代步长检查。上例 5 ms 得 0.199399 µrad。
无阻尼恒加速度解析例见上式，非零初位移和初速度，步长减半位移误差约降至四分之一。
仅合成验证。

## Quadratic inertia and compliant roots / 二阶惯性与柔性支承

```sh
python benchmarks/quadratic_modes.py --emit | os-physics - --fields frequency_Hz,mass_kg,relative_residual
python benchmarks/quadratic_modes.py --n 2
```

For solid_modes use order=2 on four-corner straight tetrahedra. After
the vertices, mode shapes and harmonic fields include one node per
mid_edges pair in the given order. As in solid, a midpoint inherits a
fixed component when both ends are fixed in that component. Use the
same foundations patches as solid for either order. Springs and fixed
components follow one common translating base. This option is specific
to solid_modes. For independent support_drive motion see below.

The consistent quadratic mass integrates degree-four products. For a
barycentric monomial of total degree four the volume mean is the product
of exponent factorials divided by 840. Vertex row sums are negative,
so diagonal row-sum lumping would be unsuitable. Low mode counts use
a sparse shifted eigensolve with order=2 or foundations. Requesting
all or all but one uses dense matrices.

Synthetic 120 × 30 × 20 mm cantilever with a **uniform** 90 MN/m root
in z, fixed x,y, no preload. The comparison needs scikit-fem for the
independent Q2 hexahedra. At n=1,2 the fundamental in Hz changes from
1527.55 to 1240.86 (P1 tetrahedra), 1092.52 to 1090.04 (P2 tetrahedra),
1095.74 to 1090.59 (Q2). Agreement for this uniform bed does not settle
the graded bed or validate measured behavior.

solid_modes 在四顶点直边四面体上可设 order=2。振型与谐响应先列
原顶点，再按 mid_edges 顺序列边中点。两端同一分量均固定时中点继承
该约束。两种阶次均可用 solid 的 foundations 面弹簧，弹簧及约束随
统一基座平移。独立多支点运动 support_drive 见下。

一致质量精确积分四次形函数乘积，四次重心坐标单项式的体积平均值
为各指数阶乘之积除以 840。顶点质量行和为负，不宜按行和集总。
二阶或带面弹簧时低阶模态用稀疏移位求解，取全阶或仅少一阶时用稠密矩阵。
合成悬臂根部固定 x、y，z 向均匀 90 MN/m，独立六面体对照需 scikit-fem。
n=2 一阶、二阶四面体与二阶六面体基频分别为 1240.86、1090.04、1090.59 Hz。
均匀支承的接近程度不能外推到梯度支承，未实测。

## Moving quadratic supports / 二阶运动支承

```sh
python benchmarks/graded_modes.py --emit | os-physics - --fields audit/natural_Hz,input_W,damping_W,exposures/0/linear_rms_rad
python benchmarks/graded_modes.py
```

Set top-level order=2 for support_drive. Keep structure.nodes_m and
tetrahedra as the original vertices and four-corner cells. Call
`os_physics.support_drive.quadratic_nodes(nodes_m, tetrahedra)` to
generate the coordinates used for fixed, observe and datum_nodes.
Original vertices come first, then midpoints of lexicographically sorted
undirected edges (mid_edges in the output). Specify every driven DOF
explicitly in structure.fixed, including midpoint components. Unlisted
components stay free. Input patterns and motion columns follow that
order, so endpoints and midpoints may move independently.

A face_springs row uses three original nodes with three corresponding
stiffness densities, interpolated linearly. Include all six support DOFs
on that axis in fixed. The spring matrix integrates products of degree
five on the face. See below for random element_fields.

For the synthetic +0.9 graded bed and the fixed nine-tap patches,
400–600 Hz at 25 Hz spacing, the first frequencies for P2 tetrahedra
and Q2 hexes with matching node locations are 1091.61 and 1089.67 Hz.
Readings are 0.83182 and 0.83347 µrad RMS. Four-mode P2 discrepancy
from direct is 0.193 nrad RMS. The Q2 comparison needs scikit-fem.
This off-resonance comparison gives no bound near the peak.

support_drive 顶层可设 order=2。structure.nodes_m 和 tetrahedra 仍用
原顶点和四顶点单元。用上述 quadratic_nodes 取得扩展坐标，先原顶点，
再按无向边的字典序列中点，输出 mid_edges。fixed、observe 和
datum_nodes 使用扩展编号。structure.fixed 显式列出全部驱动自由度，
包括边中点，未列出的仍自由。输入模式和运动列按 fixed 顺序排列，
中点和端点可独立运动。face_springs 仍用三个顶点及线性插值的三个
刚度密度，指定轴的六个自由度均须列入 fixed。面积分精确至五次。
随机 element_fields 见下。

合成 +0.9 梯度支承与固定九点阵，400–600 Hz 间隔 25 Hz。相同节点位置的
二阶四面体与二阶六面体基频为 1091.61、1089.67 Hz，读数均方根为
0.83182、0.83347 µrad。四模态相对直接解误差均方根为 0.193 nrad。
六面体对照需 scikit-fem。该远离共振的结果不能约束峰值误差，未实测。

### Stress inside a quadratic cell / 二阶单元内应力

```sh
python benchmarks/graded_stress.py
python benchmarks/graded_stress.py --emit | os-physics - --fields element_fields/vertex_von_mises_rms_Pa/145
```

With order=2 and cross_spectrum.element_fields=true, stress_rms_Pa and
von_mises_rms_Pa take the square root **after** averaging the squared
elastic stress over the tetrahedron. For affine fields a,b the volume
average of their product is (Σa Σb + Σab)/20 over the four corners.
Use this identity also for mean strain energy and damping.
centroid_von_mises_rms_Pa samples the centroid alone.
vertex_von_mises_rms_Pa follows the four original corners in each cell,
without smoothing between neighbors. The equivalent RMS is a convex norm
of a linear stress projection, so the cell maximum occurs at a corner.

At +0.9 grade the synthetic 400–600 Hz example gives 50.59 kPa at
vertex 63 in cell 145, 25.58 kPa at its centroid and 30.34 kPa volume
RMS. Cell and global loss differ by less than 2e−18 W across all three
grades. The maximum lies at the constrained boundary. A local concentration
may depend on mesh and clamp detail. No physical peak or fatigue limit
can be inferred from this RMS calculation.

order=2 且 cross_spectrum.element_fields=true 时，分量和等效应力都先做
平方的体积平均，再开方。线性场积的体积平均按上式由四角点求出，
应变能与阻尼耗散同理。另给形心和按单元局部顶点顺序排列的等效应力
均方根，相邻单元不平滑。等效均方根为应力线性投影的凸范数，故单元
最大值在角点取得。合成 +0.9 梯度下，单元 145 的顶点 63 为 50.59 kPa，
形心为 25.58 kPa，体积均方根为 30.34 kPa。三种梯度下单元与整体
耗散差均小于 2e−18 W。最大值在约束边界，对网格和夹持细节可能敏感，
不能据此推断时间峰值或疲劳极限。

### Pulse exposures on moving patches / 运动面片的脉冲曝光

```sh
python benchmarks/patch_startup.py
python benchmarks/patch_startup.py --emit | os-physics - --fields history/exposures
```

For support_drive transient histories use the same exposure.footprints
and datum_nodes as [random vibration](shutter.md). history.footprints
stores near and far mean z at each time. Fit a linear rigid displacement
to the chosen nodes at every time, report rigid_z_m at both centroids
in history.datum, and integrate the squared fit error with a duration-
normalized trapezoid for fit_rms_m. After independent shutter averaging,
rigid_difference_m and residual_difference_m add to difference_m.
Use the combined difference in atan2 against the centroid baseline.

A synthetic P2 startup excites translation and a delayed twist with
one sinusoidal cycle of acceleration each. The 90 µs offset applies to
two 200 µs exposures. With 32, 64, 128 steps the reading changes from
56.84 to 109.49 to 123.65 nrad despite energy imbalance below 5e−19 J.
The last run gives 2.707 nm rigid plus 6.566 nm residual. The time step
affects both the imposed history and the structural response. No temporal
error bound or measured accuracy follows from the energy check.

support_drive 瞬态可沿用随机振动的 exposure.footprints 和 datum_nodes。
history.footprints 按时间列近远平均 z。按所选节点逐时刻拟合微小刚体
运动，history.datum 给质心刚体 z，拟合误差平方按时间梯形积分并以时长
归一化后开方。独立曝光后刚体与残余位移差相加得总差，再与质心基线
求角。合成二阶启动用各一周期正弦加速度施加平动及延迟扭动。两窗均
200 µs，错开 90 µs。32、64、128 步的读数分别为 56.84、109.49、
123.65 nrad，能量不平衡均低于 5e−19 J。末档刚体 2.707 nm，残余
6.566 nm。时间步同时影响输入和结构响应，能量核查不能给出时间误差
上界或实测精度。

### Public cantilever and mode identity / 公开悬臂与振型辨识

```sh
python benchmarks/public_modes.py --n 2
python benchmarks/public_modes.py --emit | os-physics - --fields frequency_Hz,mass_kg
```

Inputs and six published P1 frequencies by index come from the Nx=400
table in J. Bleyer's [FEniCS modal example](https://comet-fenics.readthedocs.io/en/latest/demo/modal_analysis_dynamics/cantilever_modal.html).
Use an SI interpretation of the numerical example, 20 × 0.5 × 1 m,
100 kPa, ν=0, 0.001 kg/m³, x=0 clamped. Our independent P2 grids have
20n × n × 2n brick subdivisions split into tetrahedra. Compare bending
within each observed direction with Euler–Bernoulli roots. Estimate the
lowest torsional frequency from a quarter wave at speed √(GJ/(ρIp)),
using polar area moment Ip and the [rectangular torsion series, §4.3](https://proceedings.challengingglass.com/index.php/cgc/article/download/599/429/2028#page=10).
These one-dimensional models omit 3D clamp effects.

At n=2, P2 fundamental 2.01848 Hz compares with 2.04991 Hz published
and 2.01925 Hz beam theory. The sixth P2 mode has over 99.99% of squared
end-sample norm in twist at 66.227 Hz, versus 65.481 Hz in torsion
theory. The sixth published value 66.948 Hz has no shape correspondence
established here. Local modes seven and eight exchange dominant directions
from z,y to y,z as n goes from 1 to 2. A single simultaneous end sample
of the last three modal amplitudes has nullity two using mean y alone,
one with y and z, zero adding twist. The projections are orthonormal with
equal independent noise on each end node component, and mass-normalized
modal coordinates. At n=2 the three gains are 133.00, 131.63, 108.46
kg⁻¹ᐟ². This rank check excludes other modes, time evolution and calibration.

按上引公开算例的数值取 SI 单位，左端固支，独立二阶四面体网格
20n × n × 2n。n=2 基频 2.01848 Hz，公开一阶结果 2.04991 Hz，梁解
2.01925 Hz。本地第六阶 66.227 Hz 的端面采样平方范数逾 99.99% 为
扭转，矩形扭转四分之一波估计 65.481 Hz。公开第六项仅按序号比较，
未确认形状对应关系。加密后第七、八阶主方向由 z、y 换为 y、z。
对末三阶的单时刻幅值，仅测端面 y 平移时零空间维数为二，加 z 后为一，
再加扭转后为零。采用质量归一化振型、端面各节点分量独立等噪声和
正交归一投影，未含其他模态、时序或标定。公开数值参考，非实测。

### Recorded acceleration drives / 支承加速度记录

```sh
python benchmarks/acceleration_logs.py
python benchmarks/acceleration_logs.py --emit | os-physics - --fields history/acquisition/logs,history/exposures
```

In support_drive.transient replace support_m_s2 by a mapping of named
acceleration_logs. Use the [CSV calibration fields](correlate.md#calibrated-csv-traces--传感器-csv-标定与曝光)
with m_s2_per_unit replacing m_per_unit. Provide a dimensionless pattern
in fixed DOF order per log. Each trace must cover the entire requested
interval. The returned times include every in-range input knot in addition
to the supplied times_s. Superpose signed patterns after piecewise linear
interpolation. Call os_physics.sensor_log.acceleration_drive(times_s, logs,
count) independently with count equal to the number of support DOFs.

history.acquisition reports calibration and coverage, integrated
velocity_change_m_s and the final anchor position error in fixed order.
For a linear acceleration on a segment of length h, trapezoidal integration
of velocity overstates position by h²(a_end−a_start)/12 with sign.
anchor_integration_error_m sums those terms. No offset removal beyond
zero_raw or automatic drift correction is applied. This diagnostic
excludes the structural time error and sensor bias.

Synthetic translation and edge triangles start 125 µs apart. For 16,
32, 64 requested intervals the union grid has 22, 38, 70 samples and
the P2 exposure gives −369.47, −308.99, −288.55 nrad. The last maximum
absolute anchor error is 0.00484 nm. Further time refinement is needed.

support_drive.transient 可用命名 acceleration_logs 替换 support_m_s2。
按上述 CSV 校准格式把增益改为 m_s2_per_unit，每路给按 fixed 自由度
排列的无量纲 pattern。记录必须完整覆盖，区间内各路原采样点并入
times_s 形成实际时间网格。按分段线性插值叠加。history.acquisition
给校准、覆盖、速度增量和终点支承位置积分误差。每段按速度梯形积分
减去线性加速度精确积分，差为 h²(末加速度−初加速度)/12。按段累加，
不自动去漂移，不含结构时间误差及传感器偏差。合成三角脉冲错开
125 µs，16、32、64 档合并后分别为 22、38、70 个采样点，二阶曝光
读数为 −369.47、−308.99、−288.55 nrad。仍须时间加密，未实测。

### Separating pulse errors / 分离脉冲误差

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/pulse_audit.py --samples 32 --steps 128 --modes 24
python benchmarks/pulse_audit.py --samples 32 --steps 128 --emit | os-physics - --fields history/exposures/0/reading_rad
python benchmarks/pulse_audit.py --grade -.9 --far-offset-us 0
```

Use the [graded startup](#pulse-exposures-on-moving-patches--运动面片的脉冲曝光)
and retain its P2 mass, stiffness and lossless foundation. Input intervals
span the full 1/512 s history. Linearly interpolate the prescribed
accelerations onto an integer multiple of those intervals. The full solver
uses this new grid. Grade and far shutter offset default to +0.9 and 90 µs.

In the time reference project the same matrices onto the requested modes
of the supported solid plus both static anchor responses. Retain the full
projected mass and damping, including off-diagonal terms. Evolve displacement,
velocity, anchor position and velocity, and both patch integrals together.
Use matrix exponentials with two added oscillator pairs for the continuous
one-cycle sine bursts, or linear ramps and their slopes for recorded inputs.
Apply the shutter endpoints directly to the patch integrals. Compare this
to linear interpolation of exact patch samples, then to first-order
trapezoidal state integration equivalent to average-acceleration Newmark.
Take near minus far and atan2 at each stage.

Add the four signed differences to sine_reference_rad to obtain reading_rad.
Values below are in nrad for 24 modes. The final full minus reduced Newmark
difference is below 0.000005 nrad in these runs.

| Input intervals | Steps | Input | Exposure | Integration | Full reading |
|---:|---:|---:|---:|---:|---:|
|32|32|−1.639|−2.072|−67.888|56.839|
|32|64|−1.639|−0.495|−17.861|108.443|
|32|128|−1.639|−0.126|−4.502|122.171|
|32|256|−1.639|−0.032|−1.127|125.641|
|64|128|−0.412|−0.127|−4.546|123.353|
|128|128|−0.103|−0.128|−4.557|123.650|

Continuous sine references with 12, 24, 48 modes give 128.438007,
128.437959 and 128.437962 nrad. This checks modal sensitivity on one
mesh. It gives no spatial bound. Reversing the grade and synchronizing
the shutters gives −323.379 nrad at 32/128, with opposite input and
integration errors. Check individual terms before accepting apparent
agreement. The independent single spring–mass check in test_pulse_audit
uses a closed-form sine solution and its primitive. All inputs are synthetic.

沿用上文梯度弹性根 P2 算例，输入段数覆盖 1/512 秒全过程。固定输入折线，
以整数倍加密结构时间步。默认刚度梯度 +0.9，远端延迟 90 µs。时间参照
采用同一空间矩阵，保留支承系统模态和两种支座静响应，完整投影质量及
阻尼矩阵。对连续正弦和分段线性输入分别用增广矩阵指数同时推进位移、
速度、支座运动和两面片位移积分。按曝光端点差取均值，依次替换为精确
时刻样点的线性插值、梯形状态积分以及完整模型结果。每次均先近减远再
取角度。上述四个有符号差额加连续正弦参考即得到最终读数。

表列输入段数、积分步数、输入误差、曝光积分误差、结构积分误差和完整读数，
单位 nrad。24 阶时表中各行完整与降阶离散解之差小于 0.000005 nrad。
用 12、24、48 阶的连续参照见上。只核查同网格的降阶敏感性，无空间误差界。
反转梯度并同步曝光时，32/128 得 −323.379 nrad，输入与结构积分误差异号，
不能凭总差小说明收敛。另用单弹簧质量块的正弦解析解及原函数核验。未实测。

### Same pulse on Q2 hexahedra / 同一脉冲的二阶六面体对照

```sh
python -m pip install scikit-fem
OPENBLAS_NUM_THREADS=1 python benchmarks/pulse_spatial.py --n 1
OPENBLAS_NUM_THREADS=1 python benchmarks/pulse_spatial.py --n 2
```

Keep P2 fixed and assemble Q2 independently on 4n × n × n bricks.
Integrate the 90 MN/m graded foundation with the same two acceleration
patterns. Its translation, cross and twist stiffnesses divided by the
total are 1, grade/3 and 1/3. The same physical 3 × 3 taps on each top
patch have centroids 30 and 105 mm along x. Q2 uses shape interpolation
at these points, a full implicit midpoint solve and clipped segment
averages. Both meshes use the same reduced exponential time reference.
Defaults are 32 input intervals, 128 time steps, 24 modes and 90 µs delay.

| Mesh | Near nm | Far nm | Sine nrad | Input nrad | Exposure nrad | Integration nrad | Full nrad |
|---|---:|---:|---:|---:|---:|---:|---:|
| P2 | 182.171 | 172.538 | 128.438 | −1.639 | −0.126 | −4.502 | 122.171 |
| Q2 n=1 | 182.227 | 171.814 | 138.846 | −1.771 | −0.138 | −4.517 | 132.420 |
| Q2 n=2 | 182.185 | 173.150 | 120.466 | −1.537 | −0.119 | −4.492 | 114.318 |

Near and far columns are continuous sine averages. The full minus reduced
discrete correction is below 0.000005 nrad. The continuous P2 minus Q2
difference changes sign from −10.408 to +7.972 nrad, mostly from the
far patch. The two Q2 readings differ more than the time errors.
Spatial convergence remains unresolved.

固定 P2，独立组装 4n × n × n 个 Q2 六面体，根部 90 MN/m 梯度支座的
平动、交叉、扭转刚度归一值分别为 1、梯度除三、1/3。保持两组 3 × 3
面片的物理坐标和权重，Q2 按形函数插值，完整模型用隐式中点法和截断线段
均值，两网格共用降阶矩阵指数时间参照。表中依次为近、远面片连续正弦
曝光均值、正弦参考角、输入、曝光和结构积分误差、完整离散读数。
P2 减 Q2 连续读数差从 −10.408 变至 +7.972 nrad，主要来自远面片。
两档 Q2 差额超过时间误差。空间尚未收敛，未做实测。

### Which split changes the far reading? / 哪处加密改变远端读数？

`OPENBLAS_NUM_THREADS=1 python benchmarks/patch_resolution.py`

Use the previous continuous sine reference and identical taps. Hold two
Q2 bricks across each transverse axis. The common axial boundaries in
mm are 0, 15, 30, 60, 75, 90, 105, 120. Add one axial plane per trial
to go from 28 to 32 bricks. Recompute the 24-mode projection with both
static responses. Resolve the translation and delayed twist separately,
then verify their sum against simultaneous excitation. The columns are
changes from the 28-brick far mean, in nm.

| Added x (mm) | Translation | Twist | Total |
|---:|---:|---:|---:|
|7.5|+0.156299|−0.138167|+0.018131|
|45|+0.198679|+0.023823|+0.222503|
|112.5|+0.000537|+0.000089|+0.000626|

The 45 mm split recovers the uniform Q2 n=2 mesh. There P2 minus Q2
at the far patch is −0.65673 nm from translation and +0.04484 nm from
twist. A small net change at the root hides cancellation. The tip split
has little influence here. The starting intervals have different lengths,
and these local differences cannot identify the true error or certify
convergence. For a uniform bed, reflection symmetry makes the pure twist
mean vanish on each centered patch. The test checks that limit on a
nonuniform axial grid.

沿用连续正弦、相同面片。横截面固定 2 × 2，轴向共同边界见上，每次只加
一个截面，28 个单元变 32 个。重新求 24 阶和两种静响应，分开求平动和
延迟扭转，再与同步施加载荷的结果核对。表列相对共同网格的远端均值变化，
单位 nm。45 mm 处加密恢复均匀 Q2 第二档，此时远端 P2 减 Q2 分解为
平动 −0.65673 nm、扭转 +0.04484 nm。根部加密时两项部分相消，末端加密
影响较小。各段初始长度不同，仍无法判定真实误差或收敛性。均匀支座时
按镜像对称，纯扭转在两居中面片的均值均为零，用非均匀轴向网格核对。

### Far patch registration / 远面片定位误差

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/patch_registration.py
OPENBLAS_NUM_THREADS=1 python benchmarks/patch_registration.py --far-mm 30 24 0 3 --modes 36
```

Keep the same P2 and 32-brick Q2 models, support and exposure times.
Use --far-mm repeatedly for x length, y width, x offset and y offset in mm
relative to the nominal (105,15) mm center. The near patch stays fixed.
Keep all nine taps on the top face. Interpolate quadratic fields at the
new points on each mesh. The fixed tensor weights describe a discrete
array. No continuous-area integration or simulated sensor calibration.

For each mesh sampling_change_rad holds the x baseline at 75 mm while
resampling the far motion. Then baseline_change_rad updates that denominator
to the actual projected x separation. With y offset this apparent angle
also includes transverse motion. It cannot isolate rotation about y.
mesh_rad compares P2 minus Q2 at matching geometry. In contrast,
p2_minus_nominal_q2_rad deliberately compares mismatched patches to show
possible cancellation.

At 24 modes, reducing only length or width by 1 mm changes either reading
by less than 0.0001 nrad. Shifting x by −1 mm changes P2 by −0.077 nrad
from resampling and +1.735 nrad from the baseline. With width 29 mm,
a +0.5 mm y shift changes P2 by −1.355 and Q2 by −1.436 nrad relative to
nominal. At 36 modes the 24 mm wide patch shifted +3 mm in y gives
P2 minus nominal Q2 of −0.156 nrad. Comparing both at the shifted
geometry gives +8.461 nrad, versus +7.972 nrad at nominal geometry.
A small difference at unmatched coordinates cannot establish convergence.
All perturbations are synthetic.

固定 P2、32 单元 Q2、支座与曝光时序。可重复给 --far-mm，依次为 x 长度、
y 宽度、相对标称中心 (105,15) mm 的 x 和 y 偏移，单位 mm。近面片不变。
远端 3 × 3 点全部须在顶面内，按两种二次形函数分别插值，采用固定离散
权重。先按 75 mm 基线重采样，再按实际 x 间距修正分母。横向错位的
表观角包含横向位置变化的影响，不能单独辨识绕 y 旋转。

24 阶时仅缩短长度或宽度 1 mm，两种读数变化均小于 0.0001 nrad。
x 偏 −1 mm 时 P2 重采样项 −0.077 nrad，基线项 +1.735 nrad。宽 29 mm
且 y 偏 +0.5 mm 时，P2、Q2 相对标称变化 −1.355、−1.436 nrad。
36 阶、宽 24 mm、y 偏 +3 mm 时，错位 P2 减标称 Q2 仅 −0.156 nrad。
同一错位几何上的 P2 减 Q2 仍为 +8.461 nrad，标称几何上为 +7.972 nrad。
合成偏移可抵消网格差异，未证实收敛或实测准确度。

### Independent marks and pulse selection / 独立标记与脉冲选择

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_design.py
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_design.py --step-mm .05
```

Start with a 26 × 26 mm far array centered at (105, 15) mm. Its room
for inward and outward motion allows central differences. Use near minus
far z divided by the fixed nominal 75 mm, expressed in nrad, so unknown
registration is absent from the denominator. Fit four P2 derivatives
(length, width, x and y in mm) and one dimensionless coefficient on the
nominal Q2 minus P2 signal. This contrast diagnoses one known discrepancy
pattern. It cannot establish which mesh is correct.

Synthetic records come from directly sampling Q2 with changes (+0.3,
−0.4, +0.2, +0.45) mm. Assume independent 0.2 nrad reading and 0.05 mm
mark standard deviations, with no random draws. Compare one simultaneous
pulse, separate translation and delayed twist, and separate pulses with
both windows shifted by 0, −0.4 and +0.35 ms. Hold out +0.55 ms for
both pulses. Use --noise-nrad and --marker-mm to change the assumed
precision. The whitened singular value cutoff is 10⁻¹⁰ of the largest.
Null solutions are rank deficient. Reject geometry outside the face.
Reported standard deviations propagate noise at fixed model and design.
Holdout errors are fit minus synthetic change. Holdout standard deviations
cover fitted parameters alone.

With all four marks, the contrast standard deviation falls from 0.0303
to 0.0292 to 0.0165 across these schedules. The last estimate is 1.0032.
The held-out differences are +0.0026 and +0.0336 nrad for that fit.
Without marks, the six observations give rank five yet impossible dimensions
and sub-0.001 nrad holdout errors. Center plus width marks still leave a
42.7 mm standard deviation on length. For this model, measure both spans
independently and vary timing before relying on a good residual. These
are local sensitivities and assumed precisions, without hardware evidence.

标称远面片 26 × 26 mm，中心 (105,15) mm，允许双向差分。取近减远位移
除以固定 75 mm，单位 nrad。拟合 P2 长、宽、x、y 四个偏差以及标称
Q2 减 P2 信号的系数。该系数只跟踪这一种离散差异，无法判定哪个网格
正确。合成读数直接取 Q2 偏移 (+0.3, −0.4, +0.2, +0.45) mm 的结果。
读数及独立标记的假定标准差为 0.2 nrad、0.05 mm，无随机抽样。

比较单次合并脉冲、平动和延迟扭转分开施加、分开施加且双窗同时错开
0、−0.4、+0.35 ms。另留出 +0.55 ms 验证。四种标记齐全时，离散差系数
标准差依次为 0.0303、0.0292、0.0165，最后估计值 1.0032，留出误差为
+0.0026、+0.0336 nrad。无标记时六个观测虽满秩且留出误差不到
0.001 nrad，尺寸却越界。仅标中心及宽度时，长度标准差仍为 42.7 mm。
宜独立标记长宽并改变时序。以上仅是局部线性模型的合成设计检验。

### Holdout prediction intervals / 留出时序预测区间

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_design.py --level .95 > /tmp/registration.json
python benchmarks/coverage_check.py --draws 10000 --seed 94 < /tmp/registration.json
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_design.py --noise-nrad .01 --marker-mm .0025 | python benchmarks/coverage_check.py
```

Each full-rank solution reports prediction for the two +0.55 ms changes
relative to nominal P2, translation then twist. Assume independent Gaussian
errors with known standard deviations. Map whitened training errors to
the holdout pair with gain G. Marginal mean_intervals_nrad use GGᵀ.
For the next independent observation, next_intervals_nrad use
V = GGᵀ + σ²I. The shared fit induces correlation. Test both changes
jointly with the squared Mahalanobis distance and the two-dimensional
chi-square threshold. These intervals do not account for unknown model
bias. Discard fits outside the allowed face, even if they predict well.

For fixed noiseless holdout error b the expected_joint_coverage of the
next observation ellipse over repeated fits is the noncentral chi-square
CDF at that threshold, with noncentrality bᵀV⁻¹b. The replay draws both
training and future noise and refits independently, using normal equations
for its covariance. No rejection or conditioning on estimated geometry.

At 95% with all four marks, next-observation half-widths (nrad) shrink
from (1.038, 0.508) to (0.916, 0.468) to (0.611, 0.433) across the three
schedules. The last pair is (0.634, 0.463) with dimensions alone. The
three-time full-marker ellipse covers 94.83% in theory and 94.57% in
10,000 synthetic trials. Reducing both assumed standard deviations by 20
leaves the model mismatch intact. Coverage falls to 21.81% in theory and
21.45% in simulation. A narrower interval can miss systematic error.

对 +0.55 ms 留出的平动、扭转两项，报告相对标称 P2 的变化。假定独立
高斯噪声且标准差已知。均值边际区间只含拟合协方差 GGᵀ，下次观测另加
读数噪声，得到 V。共享拟合会引入相关性，两项联合检验采用二维卡方
阈值。区间未校正模型偏差，面片尺寸越界的拟合不可用于设计。给定无噪
留出误差 b，联合椭圆的期望覆盖率按非中心参数 bᵀV⁻¹b 计算。复算脚本
独立生成训练及未来噪声并重拟合，不按拟合后几何筛选。

95% 水平下，四个标记齐全时，三种时序的下次观测区间半宽依次为
(1.038, 0.508)、(0.916, 0.468)、(0.611, 0.433) nrad。最后一组仅标长宽
时为 (0.634, 0.463)。三时序、标记齐全的联合覆盖率理论 94.83%，一万次
合成重拟合为 94.57%。读数和标记标准差均降至原来的 1/20 后，模型偏差
仍在，理论覆盖率降至 21.81%，模拟为 21.45%。这些数值并非实测覆盖率。

### Where do the misses come from? / 留出偏差来自哪里？

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_bias.py
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_bias.py --modes 36
```

Keep the previous six readings, four marks, 75 mm scale and +0.55 ms
holdout. Freeze the P2 derivatives and nominal Q2(2) minus P2 column.
Generate synthetic records on Q2(n), with 4n × n × n hexahedra.
Q2(3) contributes no design columns. For a shift vector s, let Δ mean
shifted minus nominal sampling. Split the unmodelled signal into
ΔP2 − J s (P2 geometry linearization, J the first four columns),
nominal Q2(n) − nominal Q2(2), and ΔQ2(n) − ΔP2 (mesh and position
interaction). Refit each component with zero mark change, then subtract
its held-out values. The signed errors add. Independently propagate
training, mark and next-reading noise into three covariance matrices.

Expected joint coverage at a nominal 95% / 标称 95% 时的理论联合覆盖率

| Reading σ / nrad | Mark σ / mm | Q2(2) | Q2(3) |
|---:|---:|---:|---:|
| 0.2 | 0.05 | 94.83% | 87.87% |
| 0.2 | 0.0025 | 93.93% | 49.33% |
| 0.01 | 0.05 | 94.96% | 19.30% |
| 0.01 | 0.0025 | 21.81% | <0.001% |

At the lowest noise, the three twist biases (nrad) are −0.00004,
0 and +0.03363 on Q2(2), versus −0.00004, −0.26681 and +0.06052 on
Q2(3). Increasing from 24 to 36 modes changes both total holdout biases
by less than 0.00001 nrad at this noise. Reducing reading noise alone
lets the Q2(3) fit absorb discrepancy into y (0.298 mm vs 0.45 mm
injected). A single mesh contrast cannot support a precision claim.
Both grids use the same reduced pulse propagation. Spatial convergence
and hardware accuracy remain unknown.

沿用六读数、四标记、75 mm 标尺和 +0.55 ms 留出。固定 P2 导数和标称
Q2(2) 减 P2 列。Q2(n) 用 4n × n × n 个六面体生成合成观测，Q2(3) 不参与
设计矩阵。Δ 为偏移减标称，J 为前四列，s 为几何偏移。将未建模读数分成
ΔP2 − J s、标称 Q2(n) 减标称 Q2(2)、ΔQ2(n) − ΔP2。各自用零标记增量重拟合
再减去对应留出值，带符号偏差可相加。训练读数、标记、未来读数噪声的
协方差分别传播。

两种噪声均最低时，扭转三项偏差在 Q2(2) 为 −0.00004、0、+0.03363 nrad，
在 Q2(3) 为 −0.00004、−0.26681、+0.06052 nrad。24 阶增至 36 阶时，两项
留出总偏差各变化不足 0.00001 nrad。只减读数噪声时，Q2(3) 拟合把部分误差
吸收到 y 偏移中，注入 0.45 mm 却估为 0.298 mm。仅靠一个离散差方向无法保证
精度。两网格共用降阶脉冲传播，空间收敛尚未证实，无实测。

### Test the correction on a third grid / 第三网格留出检验

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/registration_transfer.py
```

Use only shifted Q2(4) to generate the six synthetic training and two
held-out readings. No Q2(4) result enters the design columns. The first
four parameters remain length, width, x and y changes in mm. At nominal
geometry, coarse uses Q2(2) − P2, fine uses Q2(3) − P2, and both uses
Q2(2) − P2 together with Q2(3) − Q2(2). Each has a free dimensionless
coefficient per contrast. The suffix _q3_slopes replaces the four P2
geometry derivatives with Q2(3) central differences. As before, the holdout is the +0.55 ms pair.

仅用偏移后的 Q2(4) 生成六个训练读数和两个留出读数，设计矩阵不使用
Q2(4)。前四个参数仍为长、宽、x、y 变化量（mm）。在标称几何上，
coarse 采用 Q2(2) − P2，fine 采用 Q2(3) − P2，both 同时采用
Q2(2) − P2 和 Q2(3) − Q2(2)，每列独立拟合无量纲系数。
带 _q3_slopes 的方案用 Q2(3) 中心差分替代 P2 几何导数。
留出时序仍为 +0.55 ms。

24 modes, 0.01 nrad and 0.0025 mm standard deviations, 95% joint target.
Errors are fitted minus synthetic at the noiseless inputs.
24 阶，标准差 0.01 nrad 和 0.0025 mm，目标联合覆盖率 95%。
误差取无噪输入下拟合减合成值。

| Model / 模型 | Translation / 平动 nrad | Twist / 扭转 nrad | Whitened residual norm / 白化残差范数 | Expected coverage / 理论覆盖率 |
|---|---:|---:|---:|---:|
| coarse | −0.02136 | −0.29809 | 95.12 | <0.001% |
| fine | +0.00279 | −0.00523 | 14.15 | 92.92% |
| fine_q3_slopes | +0.00273 | −0.05878 | 20.01 | 0.14% |
| both | +0.00086 | +0.02578 | 10.73 | 49.90% |
| both_q3_slopes | −0.00206 | +0.00335 | 1.20 | 94.19% |

For this pulse pair, adding the second contrast to the Q2(3) slope
model brings y from 0.423 to 0.451 mm (injected 0.45 mm). With P2
slopes the second contrast worsens coverage despite reducing the
training residual. The joint change helps here, still below 95%.
Comparing models on this pair makes it exploratory. Validate the
choice on a new offset and timing before relying on it. Shared modal
propagation and one synthetic grid cannot bound spatial error.

采用 Q2(3) 导数时，双列使 y 估计从 0.423 改到 0.451 mm（注入 0.45 mm）。
采用 P2 导数时，双列虽降低训练残差，覆盖率却下降。两项同时调整在此例有
帮助，仍未达到 95%。这对读数已用于比较模型，还需另留位置和时序验证选择。
各网格共用降阶传播，单个合成留出网格无法给出空间误差界。

### Moved array and unseen times / 移位阵列与新时序

```sh
python -m pip install scikit-fem
OPENBLAS_NUM_THREADS=1 python -m benchmarks.registration_holdout
```

Freeze the previous two contrasts, Q2(3) slopes and six Q2(4) calibration
values at 0, −0.4 and +0.35 ms. Assume a known rigid relocation of the
far array by (−6, +1) mm in x,y. Keep the same unknown length, width, x
and y errors (+0.3, −0.4, +0.2, +0.45 mm) and the same four fiducials.
Evaluate the local design columns at the moved nominal position. Use the
original 75 mm readout scale even after moving. Score four new readings
at −0.22 then +0.47 ms, translation before twist at each shift. Neither
test pair updates the fit. The Q2(5) mesh is unused in calibration.

固定前述双列校正、Q2(3) 导数和 0、−0.4、+0.35 ms 的六个 Q2(4)
训练读数。远端阵列沿 x,y 已知刚性移动 (−6, +1) mm，保留原四个标记
与相同的长宽和位置误差 (+0.3, −0.4, +0.2, +0.45 mm)。在新标称位置
重算设计列，示值仍按原 75 mm 归一化。在 −0.22、+0.47 ms 各先平动
后扭转，两对留出均不参与拟合。Q2(5) 网格全程未参与标定。

| Test / 留出 | Fitted minus synthetic in order / 拟合减合成值 nrad | Expected joint coverage / 理论联合覆盖率 |
|---|---|---:|
| Q2(4) | +0.00671, −0.00234, −0.00143, +0.00662 | 91.30% |
| Q2(5) | +0.23472, −0.14469, −0.64395, −0.07162 | <0.001% |

The joint 95% region now covers four variables. The Gaussian model
uses independent reading and marker standard deviations of 0.01 nrad
and 0.0025 mm, with shared fitted uncertainty. Intervals in
`prediction` refer to changes from local P2, `predicted_nrad` includes
that baseline. The +0.643 nrad shift on refining the second translation
is a deterministic numerical discrepancy. Both meshes share 24 modes
in count, static enrichment and propagation. Check truncation separately
before attributing the entire change to spatial resolution. No continuum
bound, relocation uncertainty or measured performance follows.

95% 联合区域现含四个量。独立高斯示值与标记标准差为 0.01 nrad 和
0.0025 mm，拟合不确定度共享。`prediction` 区间相对当地 P2 基线，
`predicted_nrad` 已加回基线。第二次平动细化改变 +0.643 nrad 属确定性
数值差异。两网格均取 24 阶，共用静态增广与传播方法，还需单独检查
截断误差才能区分空间误差。未给出连续体误差界，未计移位误差，未实测。

### Reference truncation at fixed fit / 固定拟合的留出截断误差

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_holdout > holdout.json
python -m benchmarks.registration_refinement holdout.json --modes 48
```

Use a record from the same checkout. Double only the reference mode
count. Keep the two static directions in each solve. Preserve predictions,
covariance and acceptance region from the saved calibration. Report
`modal_shift_nrad` as new minus saved reference on each mesh,
`grid_shift_nrad` as Q2(5) minus Q2(4) at the new count and
`interaction_nrad` as new minus saved grid shift. The last quantity
also equals the difference between the two modal shifts.

使用同一代码版本的记录，只将留出模态阶数加倍，每次仍补两个静态方向。
预测、协方差及接受区域保持原标定值。模态变化取同网格新参考减已保存参考，
网格变化取新阶数下 Q2(5) 减 Q2(4)，交互项取新旧网格变化之差，亦即两网格
模态变化之差。

For 24 to 48 modes the largest absolute modal change is 0.0000126 nrad,
and the largest absolute interaction is 0.000000118 nrad (rounded up).
Grid shifts remain −0.22801, +0.14235, +0.64252 and +0.07824 nrad.
Thus this mode increment cannot account for the large mesh discrepancy.
This comparison places no bound on omitted modes or finer meshes.

24 到 48 阶，模态变化绝对值最大约 0.0000126 nrad，交互项绝对值最大约
0.000000118 nrad。网格变化仍为 −0.22801、+0.14235、+0.64252 和
+0.07824 nrad。此次增阶无法解释较大网格差异，仍不能约束剩余模态
或更细网格误差。

### Directional refinement and time integration / 分方向细化与时间积分

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.registration_axes
```

Keep the synthetic moved holdout above and the same 24 modes plus two
static directions in count. Form all eight Q2 meshes with 16 or 20 cells
along x, 4 or 5 along y and 4 or 5 along z. Each single-axis change starts
at the coarse corner. Mixed differences remove all lower-order effects,
so the seven signed effects sum to the fully refined change. Each solve
recomputes its basis and interpolates the same physical taps.

保留上述合成移位留出、24 阶与两个静态方向。沿 x 取 16 或 20 格，沿 y
和 z 各取 4 或 5 格，组成八套 Q2 网格。单向变化从最粗网格起算，混合差分
扣除所有低阶项，七个带符号效应之和为全细化变化。每套网格重算基底，
插值相同的物理采样点。

On both diagonal endpoints, independently integrate the reduced structural
equations by average-acceleration Newmark. Drive with the closed-form
double integral of each finite sine, preserving the constant displacement
after the pulse. In pulse periods, this is A(τ − sin(2πτ)/(2π))/(2π)
with elapsed phase τ clipped to [0, 1] and scaled coordinates as above.
Split at drive and gate edges, use at most 1/steps period per step and
trapezoidal displacement integration for each exposure. This checks time
propagation and averaging only. Projection, taps and spatial operators
are shared. Neither test bounds the continuum error.

在最粗和最细两套网格，用平均加速度 Newmark 法独立积分降阶结构方程。
将有限正弦加速度解析积分两次，脉冲后保持位移。按上述缩放，位移为
A(τ − sin(2πτ)/(2π))/(2π)，τ 为起振后周期数，截到 [0, 1]。
在驱动及曝光端点分段，步长至多为周期的 1/steps，曝光位移用梯形求积。
只独立核对时间传播和平均，投影、采样与空间算子共用。两项检验均未给出
连续体误差界。

For the +0.47 ms translation, the +0.64252 nrad change includes +0.35777
from x alone, +0.21624 from y and +0.04655 from z. The xy interaction
alone (+0.01972) exceeds the assumed 0.01 nrad reading standard deviation.
Across both endpoint meshes and four readings the peak absolute time
difference drops from 0.09314 to 0.00589 to 0.000369 nrad for 512, 2048
and 8192 steps per period. A coarse integration could mask a grid effect.

+0.47 ms 平动变化 +0.64252 nrad 中，单独细化 x、y、z 分别贡献
+0.35777、+0.21624、+0.04655 nrad。仅 xy 交互项 +0.01972 nrad 已超过
假设示值标准差 0.01 nrad。每周期 512、2048、8192 步时，两端网格四读数
的时间差绝对值最大分别为 0.09314、0.00589、0.000369 nrad。粗时间积分
可能掩盖网格效应。

### Full-coordinate pulse check / 全自由度脉冲对照

From a checkout with scikit-fem (tested with 13.1.0), run
下列命令需在源码目录执行并安装 scikit-fem（测试版 13.1.0）。

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_full --n 4 --axes
python -m benchmarks.registration_full --steps 64 128 256 512
python -m benchmarks.registration_full --modes 48 --steps 256 512
python -m benchmarks.registration_full --n 4 --steps 64 128
```

On the same synthetic holdout, `--axes` keeps two counts fixed at their
starting values. Each axis reports two **successive** differences in the
24-mode result with both static directions. For x use 16→20→24 cells,
for y and z use 4→5→6. At +0.47 ms under translation, the second changes
are +0.18629, +0.12347 and +0.01894 nrad respectively. All three still
exceed the illustrative 0.01 nrad standard deviation. Interactions are
excluded here. These increments cannot be added to estimate a fine grid.

沿用合成留出算例，`--axes` 每次固定另外两轴的初始格数。每轴列出
24 阶含两个附加静态方向的两次**相邻**差分。x 取 16→20→24 格，y、z
取 4→5→6 格。+0.47 ms 平动下第二次变化依次为 +0.18629、+0.12347、
+0.01894 nrad，仍均超过示例标准差 0.01 nrad。此处未计交互，不能
直接相加推算全细网格读数。

Without `--axes`, solve M u″ + C u′ + K u = L b(t) from rest in SI units
on every free Q2 coordinate. K includes the spring bed, C uses only solid
stiffness. Evaluate each twice-integrated finite sine b at the five stages
of a fourth-order singly diagonally implicit Runge–Kutta step. Use multiples
of eight steps per period to hit all pulse edges. Factor M + d C + d² K
once for d = Δt/4. Integrate cubic Hermite interpolants of each tap's motion
over its own gate. Subtract the projected exponential result, keeping the
same mesh, assembly, taps and drive assumptions. This checks projection
and time propagation together, with no independent spatial discretization
in that subtraction. Read each vector by shift, then translation and twist.

不带 `--axes` 时以 SI 单位从静止求解全自由度 Q2 方程。K 含弹簧床，
C 只用实体刚度。四阶单对角隐式 Runge–Kutta 的五个阶段分别取两次
积分后的有限正弦基座位移。每周期步数取八的倍数以对齐脉冲端点。
d = Δt/4，每档分解一次 M + d C + d² K。用各测点位移和速度的三次
Hermite 插值按各自曝光窗积分，减去降阶指数传播读数。此差共用网格、
组装、测点与激励假设，联合检查投影和时间传播，未独立检验空间离散。
向量先按偏移排序，每组依次为平动、扭转。

For 8×2×2 cells (1225 free coordinates), the largest absolute difference
from the 24-mode result at 64, 128, 256 and 512 steps per period is
0.0005843, 0.0000372, 0.00000723 and 0.00000776 nrad. At 512 steps,
increasing to 48 modes changes the +0.47 ms translation discrepancy
from +0.00000067 to +0.00000376 nrad. Individual readings need not
improve monotonically. Neither reference bounds unresolved errors.

8×2×2 网格（1225 个自由度），每周期 64、128、256、512 步与 24 阶
对照的最大绝对差为 0.0005843、0.0000372、0.00000723、0.00000776 nrad。
512 步增至 48 阶时，+0.47 ms 平动差反从 +0.00000067 变为 +0.00000376
nrad，单项未必单调改善。两种参照均未给出未解误差界。

On the 16×4×4 baseline (7857 free coordinates), 64 and 128 steps give
peak absolute differences of 0.0005672 and 0.0000323 nrad. Even this
combined discrepancy at 128 steps is much smaller than the directional
changes above, for these pulse shapes and windows.

16×4×4 起始网格（7857 个自由度）64 与 128 步最大绝对差为 0.0005672
和 0.0000323 nrad。对这些脉冲和曝光窗，128 步的联合差远小于上述
单轴变化。

### Shorter pulse and exposure / 缩短脉冲与曝光

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.registration_band
python -m benchmarks.registration_band --n 3 --rates 65536
```

Repeat the synthetic full-coordinate check at 1024, 8192 and 65536 Hz.
Keep each drive at its own fixed peak acceleration (1 and 0.5 m/s²
multiplying the translation and twist patterns). The pulse, delay and
gate timing all scale inversely with frequency. Thus final support offsets
scale as 1/f². In cycles, near and far centers are (0.75, 0.84) during
motion and (1.50, 1.59) afterward. Use both pairs at width 1/4 and
repeat at 1/32, reporting translation then twist for each pair. Here
subtract the finest full result from each projection and each time grid.
The same two static directions supplement every mode count.

合成全自由度对照采用 1024、8192 和 65536 Hz。平动与扭转形状分别乘峰值
加速度 1 和 0.5 m/s²。脉冲长度、时延与曝光时序皆反比于频率，支点最终
偏移正比于 1/f²。以周期为单位，近远端窗口中心先取 (0.75, 0.84)，再取
(1.50, 1.59)，窗宽从 1/4 改为 1/32 后重复。每对窗口依次列平动、扭转。
此处各投影结果及时间网格读数均减去全自由度最细时间步结果。各阶数都
另含两个静态方向。

For the early narrow twist gate on 8×2×2 cells at 65536 Hz, the 128-step
full reading is 0.00009752 nrad. Going from 64 to 128 steps changes it by
only 3.2×10⁻¹² nrad. The 24-mode discrepancy +0.00000642 nrad amounts to
+6.59% of this small signal, dropping to −1.26% at 48 modes. At 1024 Hz
the peak 64-to-128 step change across all gates reaches 0.00138 nrad,
larger than any 24-mode discrepancy there. Two time grids alone cannot
resolve the projection error at every frequency.

8×2×2 网格在 65536 Hz 的早窄窗扭转读数为 0.00009752 nrad（128 步），
64 至 128 步变化绝对值仅 3.2×10⁻¹² nrad。24 阶差 +0.00000642 nrad
占这一微小信号的 +6.59%，48 阶为 −1.26%。1024 Hz 时两档步数的最大
变化达 0.00138 nrad，大于该频率全部 24 阶差。仅凭两档时间步，仍无法
分辨所有频率的投影误差。

On 12×3×3 cells the same 65536 Hz twist reading changes to 0.00009513
nrad, with discrepancies +7.95% and −0.99% at 24 and 48 modes. Report
absolute changes too, especially near cancellation. Neither grid
establishes continuum accuracy or validates the assumed damping law.

12×3×3 网格同一 65536 Hz 扭转示值变为 0.00009513 nrad，24、48 阶差
分别占 +7.95%、−0.99%。接近相消时尤其要同时检查绝对变化。两套网格
均未证实连续体精度，也未验证假设的阻尼定律。

See [fixed clocks and mixed spatial errors](registration_absolute.md)
for a twist exposure where 48 and 96 modes both give the opposite sign
to full coordinates. [固定时钟与空间交互](registration_absolute.md)给出
48 和 96 阶扭转曝光示值均与全坐标异号的算例。

### A single spring direction / 单向支承轴

A foundation with stiffness_N_m3 and [direction](solid.md#a-one-axis-spring-with-a-backing-offset--有基准偏移的单轴弹簧)
applies bilateral stiffness along that mesh-frame axis. The modal calculation
supports zero datum only. Omit travel_m. Each triangle is used once.

用 stiffness_N_m3 和 direction 指定沿网格坐标系某轴的双向弹簧刚度。
模态计算只支持零偏移，请省略 travel_m。每个三角形仅用一次。

## Independent phases of base translation / 基座各轴独立相位

`solid_modes`, `base_sweep` and `sparse_sweep` accept an optional global
xyz vector `base_imag_m_s2`. At every frequency the common translation
is driven by the same peak acceleration phasor A + iB (m/s²), where A
is `base_m_s2` and B is `base_imag_m_s2`. The physical acceleration is
A cos(ωt) − B sin(ωt). Omit B for the original real drive. A nonzero B
requires strictly positive frequencies. Run DC separately with A only.
All nodes share the translation. There is no base rotation.

三个入口均可给出全局 xyz 向量 `base_imag_m_s2`。各频率共用峰值加速度
相量 A + iB (m/s²)，实部 A 为 `base_m_s2`，虚部 B 为新增向量，省略时为零。
时域加速度为 A cos(ωt) − B sin(ωt)。B 非零时频率必须为正，零频单独
仅用 A 计算。所有节点共用同一平动，不含基座转动。

```python
import json
from pathlib import Path
from os_physics.project import run

case = json.loads(Path("studies/base_sweep.json").read_text())
case.update(drive_Hz=[10.], base_m_s2=[1., 0., 0.], base_imag_m_s2=[0., -1., 0.])
result = run(case, "base_sweep")
print(result["direct"]["relative_imag_m"][0][3])
```

For this synthetic circular drive the two shear modes share the transfer
function −2.5 / (4000 − ω² + 2.8iω) s². The y displacement phasor is
−i times the x phasor. Retain the pair together. In earlier
`solid_modes` runs, keeping only one shear mode could discard an
arbitrary direction. For example, in `examples/solid_modes.json`
with A = [1,1,0] at 0 Hz a one-mode run gave [0,−0.625,0] mm
at the tip. Both modes give [−0.625,−0.625,0] mm.

For harmonic response, `solid_modes` now computes one extra frequency
when available and rejects a split if the last retained and first
omitted squared frequencies agree within the same relative 1e−10
threshold as `base_sweep`. Increase `modes` to include the cluster.
This checks computed eigenvalues only. It cannot certify that a sparse
eigensolver found every repeated mode. Extra eigenpairs can change
roundoff and basis choices. Without a drive, individual mode shapes
remain available and their basis within a cluster is arbitrary.

此合成圆周激励下，两剪切模态共用上述传递函数，y 位移相量等于 x 位移
相量乘 −i。需一起保留两阶。旧版 `solid_modes` 仅取一阶可能丢失任意
方向。例如把 `examples/solid_modes.json` 的 A 改为 [1,1,0]，0 Hz
顶点单阶曾给出 [0,−0.625,0] mm，双阶为 [−0.625,−0.625,0] mm。

现有谐响应计算在有省略模态时多求一阶，与 `base_sweep` 共用判据。
若末保留阶与首省略阶的频率平方相对差不超过 1e−10，需提高
`modes` 以包含完整重根。仅检查已算出的特征值，无法证明稀疏求解器
未漏掉重根。多求一阶可能影响舍入与基选择。无激励时仍可单独提取
振型，重根空间内的基底可变。

## Harmonic forces and reactions / 谐载荷与支承反力

```python
from os_physics import examples
from os_physics.project import run
case = examples.load("analysis/base_sweep")
case.update(drive_Hz=[5., 10.], base_m_s2=[0,0,0], support_nodes=[0,1,2],
            nodal_loads=dict(nodes=[3,1], forces_N=[[0,0,2], [0,0,-1]],
                             forces_imag_N=[[0,0,4], [0,0,.5]]))
print(run(case, "base_sweep")["direct"]["support_reactions"]["resultant_imag_N"])
```

`base_sweep` and `sparse_sweep` add the same nodal force phasors to every
frequency, optionally together with base acceleration. Supply peak xyz
forces (N) in the structure frame, one row per listed vertex. Optional
`forces_imag_N` supplies the imaginary part under exp(+iωt). Use only real
forces for sweeps including zero frequency. Use a zero base for force-only
excitation. At 10 Hz the synthetic example gives −9.230 N in the imaginary
part of the z support resultant.

两个扫频入口均在每个频率施加相同的节点力相量，可与基座加速度叠加。
按节点顺序每行给出结构系 xyz 峰值力（N），可用 `forces_imag_N`
输入 exp(+iωt) 约定下的虚部。含零频时仅用实数载荷。纯力激励将基座
加速度设为零。合成示例在 10 Hz 的 z 向支承合力虚部为 −9.230 N。

The history rules for `support_nodes`, sign, moment origin and truncation
apply. Look under `direct/support_reactions` and each dense truncation for
`forces_real_N`, `resultant_real_N`, `moment_real_Nm` and matching
`imag` fields in drive order. Sparse `observe` selects motion independently.
Retained mass still describes base participation only.

`support_nodes` 的选择、符号、力矩原点与截断限制同支承时程。
在 `direct/support_reactions` 和各稠密模态结果内按扫频顺序读取节点力、
合力和力矩的实部与虚部。稀疏求解的 `observe` 独立选择运动输出。
保留质量仍仅描述基座参与。

### Stress through a harmonic cycle / 谐响应周期内的应力

```python
from os_physics import examples
from os_physics.project import run
case = examples.load("analysis/base_sweep")
case.update(drive_Hz=[2.,10.,20.], base_m_s2=[0,0,0], stress_cells=[0],
            nodal_loads=dict(nodes=[3], forces_N=[[1,0,0]], forces_imag_N=[[0,-1,0]]))
print(run(case, "base_sweep")["direct"]["cell_stress"]["cycle_peak_Pa"])
```

Select `stress_cells` as for histories in either sweep. Each `direct` or
truncated solution returns `cell_stress` with `stress_real_Pa` and
`stress_imag_Pa` by frequency, cell and component. `cycle_peak_Pa`
gives the maximum elastic von Mises stress over one steady cycle at
each separate frequency, or the static value at DC. Weight normal
differences by 1/√2 and shears by √3. The largest singular value of
the two columns (weighted real, negative weighted imaginary) maximizes
the norm over all cosine and sine pairs, preserving relative phases.
This rotating 1 N synthetic drive gives 10.82, 226.54 and 3.52 Pa.
`sampled_peak_Pa` and `sampled_peak_Hz` select the largest **sampled**
response per cell, first in input order on ties. Refine the frequency
grid around resonances. The calculation excludes static offsets and
simultaneous excitation at multiple frequencies.

两个扫频入口均可按时程方法指定 `stress_cells`。直接解和各截断解均在
`cell_stress` 内按频率、单元、分量输出应力相量实虚部。
`cycle_peak_Pa` 为各独立单频稳态周期内的最大弹性等效应力，零频则给静态值。
正应力差乘 1/√2，剪应力乘 √3，以加权实部和负虚部作两列，最大奇异值即
所有余弦和正弦组合中的最大范数，保留各分量相位关系。合成 1 N 旋转激励得到
10.82、226.54 和 3.52 Pa。`sampled_peak_Pa` 和 `sampled_peak_Hz` 仅在
输入频点中逐单元选最大值，平手取输入顺序首项。共振附近需要加密扫频。
不含静态偏置或多个频率同时激励。

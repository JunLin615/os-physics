# Steady force and heat feedback / 接触力与传热反馈

Run `os-physics examples/joint.json --fields thermal,mismatch_K`.
Combine one steady nodal [network](thermal.md), one [contact](contact.md)
load step and [section pairs](monitor.md). Each interfaces row gives
[contact index, thermal node i, thermal node j, background W/K, slope W/(K N)].
Conductance in parallel with existing links equals background plus slope
times compressive force. The source must identify the assumed law. Use
independent calibration within its applicable range for real designs.

Starting at reference_K, solve contact, update conductance and solve thermal
balance. Relax temperature towards the new equilibrium. trace records each
unrelaxed mismatch. The mechanical and thermal temperatures agree within
tolerance_K when returned. This procedure needs an anchored thermal network
even for the first contact state. Check convergence against relaxation and
tolerance. It does not trace changes in friction history, heating by slip,
or multiple solution branches. An unresolved iteration raises an error.

In the synthetic example the axial stiffness and stop are both 1 MN/m.
A 2 µm/K free extension gives 1 N/K compression in series. For rise d in K
the watt balance is d (1 + d) = 6, so d = 2 and the stop carries 2 N.
A 20 µm gap leaves only background cooling and d = 6.

每行接口依次为接触编号、两热节点、基础热导 W/K、热导斜率 W/(K N)。
热导等于基础值加斜率乘压紧力，与其他热连接并联。自参考温度起，依次计算
接触和热平衡，松弛更新温度直至未松弛的最大温差满足容差。初始状态也需
有效散热路径。仅限单步稳态，未追踪摩擦历史、滑动生热或多解。合成算例
串联等效压紧力为每升温 1 K 增加 1 N，6 W 对应温升 2 K。间隙增至
20 µm 后无接触，温升 6 K。工程应用需另行标定热导与压紧力关系。

## Steady solid stop and bath / 稳态实体限位与热浴

```sh
python benchmarks/stop_bath.py | os-physics --analysis stop_bath - --fields compression_N,heat_W,mismatch_N
python benchmarks/stop_bath.py --hot 1 100 | os-physics --analysis stop_bath - --fields compression_N,trace
```

Provide a steady thermal parts model, an exterior unilateral stop
anchor, law source, bath_K, background_W_m2K, slope_W_m2K_N and a
nonnegative force interval bracket_N. The trial bath coefficient
is uniform across that entire patch, background plus slope times total
compression. A zero coefficient omits this bath. Other cooling paths
must then keep the steady model well posed. The solver uses a bracketed
scalar root and verifies the final force mismatch against tolerance_N
(default 1e−7 N). The result includes the converged parts calculation,
the applied coefficient and trial history. Heat leaving is positive.
This is a hypothesized lumped law without local pressure mapping.

With one end at 310 K and a 300 K bath the synthetic bar settles at
81.692 N, 305.395 K at the stop and 0.23025 W removed. With the hot
330 K bath example, set the bracket to 0 1, 1 100 or 100 1000 N.
The three equilibria give 0, 4.9172 and 671.498 N respectively.
For compression F the end rise is (5000+300F)/(500+10F) K.
Apply the series compliance to 0.12 µm/K times the sum of end rises
minus the 2.6 µm gap. The quadratic displacement basis represents
the exact axial solution. A single axial P1 cell predicts partial
contact at 4.8052 N on the middle branch. Opposite endpoint signs
can isolate one solution, same signs cannot exclude a pair. No
uniqueness or dynamic stability is inferred.

输入稳态热装配、单边限位锚点、热浴温度、系数来源及压力合力区间。整片
换热系数取背景加斜率乘总压力，系数为零时移除此热浴，仍需其他散热路径。
按括区间求根并复核力残差，输出完整装配与试算记录，热流向外为正。假设
整片均匀换热，未逐点联立压力场。冷浴例得 81.692 N、305.395 K、散热
0.23025 W。热浴例分别用上述三个区间得 0、4.9172、671.498 N。二阶可
表示解析轴向位移，单格一阶却在中间解给出部分接触与 4.8052 N。端点
同号不能排除其间有两解，未判定唯一性或动态稳定性。

### Multiple branches / 多个平衡分支

```sh
python benchmarks/stop_bath.py --hot 0 1000 --scan | os-physics --analysis stop_bath - --fields count,solutions/1/response,solutions/2/response
```

Set `interior_N` to strictly increasing forces inside the bracket.
The scan returns `solutions` for sampled exact zeros and intervals with
opposite signs. It can miss tangencies, paired roots and roots adjacent
to a sampled zero. A count of zero only reports the scan outcome.
Repeat with a finer grid. To estimate sensitivity add
`"differences":{"load_N":0.01,"bath_K":0.001}`. For trial load F and
bath T let R(F,T) be the returned compression before enforcing R=F.
The response reports finite differences of R in F and T, with the
force span clipped at zero. Implicit dF/dT equals R_T/(1−R_F).
This estimate is null if the stencil crosses opening or R_F equals
one. Check step dependence near partial contact and near unit gain.
The synthetic middle branch gives −0.292 N/K, the upper +39.915 N/K.
Opposite signs do not determine dynamic stability.

给出括区间内严格递增的试算力列表。扫描保留采样零点和变号区间中的根，
可能漏掉相切根、成对根或紧邻采样零点的根，需加密复算。按上例给出力与
温度差分步长，输出试算反力对载荷和热浴温度的偏导及隐式耦合导数。力下限
截在零，跨越开离或增益为一时不报告耦合导数。部分接触和接近单位增益时
检查步长依赖。合成中间支与高载支分别为 −0.292、+39.915 N/K，无法
据此判定动态稳定性。

### Closing a heat path during a pulse / 热脉冲中的接触换热

```sh
python benchmarks/stop_feedback.py | os-physics - --fields fields/intervals/0/stop_feedback,anchors/right/stop_history
```

For a transient parts model add `thermal.stop_feedback` with
`stop` (anchor name), `source`, `bath_K` (constant or interval list),
`background_W_m2K`, `slope_W_m2K_N`, `bracket_N` and optional
`tolerance_N`. The assembly uses a zero-based stop index. At every
backward Euler step the engine solves for the end temperature and
compression together by bracketing the force. Use a bracket containing
one root, compare time steps, and check alternate brackets if heating
provides positive feedback. Each trial solves the structure. Constant
thermal coefficients, no radiation, single unilateral patch. This is
an additional path, so omit a duplicate ordinary bath. Positive
`stop_feedback.heat_J` means heat lost, already included in sink_J.

In the synthetic single-cell pulse the isothermal end has lumped
capacity 1 J/K. Let u and v be the old and new end rise, L the
prescribed left rise and F the compression. At a 20 s step,
(v−u)/20 = 0.05(L−v) − (0.01+0.0004F)v.
The independent quadratic gives 30.204, 70.178 and 0 N. The first
step releases 1.809 J to the bath. This isolates temporal coupling
on the stated spatial approximation.

瞬态装配在热输入中增加上述反馈对象，以限位名指定支座，展开后用零基编号。
每个后向欧拉步内联立步末温度与压力，每次试算均求静力。热浴温度可按区间
给定。选取单根区间并加密时间步，正反馈须核查其他根。限常热物性、无辐射、
一片单边支承。避免重复设置普通热浴，流出热量已计入总散热。合成单格等温端
容量 1 J/K，20 s 步长下独立二次方程得压力 30.204、70.178、0 N，首步向
热浴传递 1.809 J。仅核对指定离散模型的瞬态耦合。

### Time steps that change the branch / 时间步引起的分支变化

```sh
python benchmarks/hot_transient.py
python benchmarks/hot_transient.py --emit 1 --scan | os-physics -
python benchmarks/hot_transient.py --emit 8 --scan | os-physics - --fields fields/intervals/7/stop_feedback/compression_N
```

The middle command intentionally exits 2. Optional `interior_N` in
`stop_feedback` checks for sampled roots and sign changes at each time
step. Multiple candidates stop the calculation and report the affected
interval. Without extra probes the endpoints can silently pick a branch.
Even a scan cannot exclude missed roots. Refine time and force grids.

For the one-cell thermal approximation with a 330 K bath, end rise y
obeys y′=0.05(10−y)+0.001 F(30−y) and F=max(0,0.12e−6(10+y)−2.6e−6)/
(1/5e8+0.36/3.5e8). On the compressed branch, factor this quadratic
to integrate the ratio of distances to its two roots. At opening,
continue with exponential cooling. The unstable rise 11.79077 K
separates attraction to 10 K and 28.61399 K **in this lumped model**.
Starting at 12 K, the continuous reference at 10 s is 610.272 N.
One step admits three solutions including zero. Eight and sixteen
steps give 639.416 and 627.628 N. These are time errors on a fixed
spatial discretization.

中间命令预期退出码 2。瞬态反馈可在力区间内指定额外试算点，逐步检查采样
零点和变号；发现多个候选则中止并报告区间。端点可能选错分支，增加试算点
仍需加密时间步。单格近似下闭合段为二次微分方程，开离后指数降温。不稳定
温升 11.79077 K 分隔两个吸引域，仅针对该集中参数模型。初温升 12 K，
10 s 时连续参照 610.272 N。单步有三解含零载，8 步、16 步分别得
639.416、627.628 N。未校验空间误差。

### Axial diffusion check / 轴向扩散复核

```sh
python benchmarks/hot_space.py
python benchmarks/hot_space.py --emit 2 8 | os-physics - --fields intervals/7/stop_feedback/compression_N
```

Keep each transverse station isothermal and use the same initial linear
temperature, 12 K rise at the end and 10 K at the fixed base. For n
axial cells an independent rod has conductance 0.05n W/K per segment,
capacity 2/n J/K per interior station and half at the ends. Compute
compression from the trapezoidal mean rise. The reference integrates
these balances by adaptive BDF. A separate discrete reference eliminates
the rod with a tridiagonal solve, leaving one quadratic for the unknown
end heat input per step. Reject multiple admissible roots.

At 10 s with two cells and eight steps, the quadratic and 3D calculations
both give 524.36339 N. The continuous-time sequence for 1, 2, 8, 32 and
64 cells gives 610.272, 478.791, 432.029, 429.316 and 429.181 N.
At 64 cells, 16 and 64 steps still give 456.942 and 436.472 N.
The axial reference excludes lateral gradients and uses the same
assumed law. The last change is not a rigorous error bound.

每个横截面保持等温。轴向 n 格的独立杆模型分段热导 0.05n W/K，内部
节点容量 2/n J/K，端点折半。用梯形平均温升算压力。自适应 BDF 作连续
时间参照，离散参照消去三对角热网后逐步解二次方程，多解时拒算。两格八步
与三维程序均为 524.36339 N。10 s 时从一格到 64 格的连续时间结果由
610.272 降至 429.181 N，64 格 16 步仍为 456.942 N。未计横向梯度，
末两档差值不能当作严格误差界。

### Local pressure and thermal gradients / 局部压力与温度梯度

```sh
python benchmarks/stop_patch.py | os-physics --analysis stop_patch - --fields heat_W,conductance_W_K,compression_N,trace
```

For steady thermal parts, `stop_patch` sets h at each stop quadrature
point to background_W_m2K plus slope_W_m2K_Pa times local compression
pressure. This slope is **per pascal**. To compare with the total-force
law multiply its slope by the full patch area. Specify an anchor, source,
bath_K and model. Default initial_Pa is zero. The initial thermal
problem needs a reference even when the stop is detached. The iteration
relaxes pressure (default 0.5) until the maximum point discrepancy is
within tolerance_Pa (default 0.01 Pa), up to max_iterations (default 80).
Check subdivisions, mesh, initial pressure and relaxation. Uniqueness
is not assured. A zero-transfer bath is omitted.

The returned points, pressure and area weights follow triangle order,
using ascending vertex numbers within each triangle. In the compiled
case a sampled bath records subdivisions and a row of coefficient
samples per face in the same six-point subtriangle rule. A stored
coefficient array belongs only to that mesh. The bath mean temperature
uses conductance weights, while the anchor mean uses area.

The prescribed synthetic tilt compresses half a 10 mm square.
Pressure rises linearly from zero to 25 MPa as temperature rises from
305 to 310 K. Against 300 K the 625 N load gives 0.25 W/K integrated
conductance and 2.08333 W flow. Spreading the same conductance over
the full face gives 1.25 W.

稳态局部模型用每帕斜率乘各积分点压强再加背景换热系数。整片总力模型的
斜率乘完整面积才可与之比较。默认从零压强开始，松弛系数 0.5，最多 80 次，
按最大点误差 0.01 Pa 判停。须核查网格、积分、初值和松弛依赖。开离时仍需
热参考。输出的压力、面积权重和各面换热系数均按三角形顺序，面内按顶点
编号升序应用细分六点规则。不可跨网格复用。热浴温度读数按热导加权，锚点
按面积加权。合成倾斜试件半面受压，总热导同为 0.25 W/K，按局部压力得
2.08333 W，均匀分布仅 1.25 W。

### Local transient feedback / 局部瞬态反馈

```sh
python benchmarks/local_pulse.py | os-physics - --fields fields/intervals/0/stop_feedback/heat_J,fields/intervals/1/stop_feedback/heat_J
```

Use the transient stop_feedback object with slope_W_m2K_Pa in place
of the total-force slope and omit the force bracket. Local iteration
settings match stop_patch. Each step starts at the previous converged
pressure, or initial_Pa for the first step. Inspect trace_Pa for local
convergence. The applied coefficient uses the trial pressure, which
differs from the returned pressure by at most tolerance_Pa. The fields
stop_samples give reference coordinates and integration areas for
pressure_Pa and sample_heat_J at each step. Positive heat leaves the
body. All thermal boundary rules for the linear transient solver above
still apply. This iteration can fail or select a branch under positive
feedback. Test sensitivity to initial pressure and step size.

With the same 625 N load and 305 K face average, reversing a 10 K
gradient changes one-second heat loss from 2.0833 J to 0.4167 J.
All temperatures are prescribed in this synthetic check. A free-end
test also recovers the uniform coefficient pulse for constant pressure
across the patch.

瞬态反馈改用每帕斜率，省略合力区间，迭代选项与局部稳态相同。首步用给定
初压，随后由上一步压强启动。检查逐步残差、时间步与初值依赖。热场采用
试算压强，和返回值之差受压强容差限制。stop_samples 提供积分点坐标系、
原坐标及面积，用于核对点压强和逐点散热。固定 625 N 和面平均 305 K 时，
反转 10 K 温度梯度使一秒取热由 2.0833 J 降至 0.4167 J。此例温度均给定，
另有自由端均压对照。限线性热网，正反馈下可能不收敛或落入不同分支。

### Free cooling / 自由冷却

```sh
python benchmarks/free_shoe.py
python benchmarks/free_shoe.py --emit | os-physics - --fields fields/intervals/0/stop_feedback/heat_J
```

Synthetic bench block, 20 × 10 × 10 mm. All temperatures start at
310 K and evolve freely for 1 s. The x+ shoe sees a 300 K bath. A single
element across y with prescribed end travel makes the P1 displacement
exactly 10 μm times Y = y/(10 mm). Hence h = 20000 max(Y−0.37,0)
W/(m² K). On the same tetrahedra an independent affine assembly clips
the contact integral at Y = 0.37, integrates each triangle by Gaussian
slices and computes extracted heat from lumped storage. The matrix
exponential removes time error on this mesh. The implicit reference
minus exponential isolates time error. Solver minus implicit isolates
contact quadrature up to roundoff. The uniform comparison preserves
0.3969 W/K total conductance.

At four x layers and eight steps the time error is −40.32 mJ. Depth 1
quadrature adds +11.82 mJ, depth 3 adds −0.102 mJ. The corresponding
maximum nodal differences from the implicit reference are 63.43 and
0.554 mK. Exact-time heat at 8, 16 and 32 layers is 1.8564, 1.7625 and
1.7277 J. At 32 layers smearing the conductance adds 0.2491 J. These
are mesh differences with coarse lateral resolution. Prescribed travel
does not exercise nonlinear feedback stability.

合成试块在台架系下为 20 × 10 × 10 mm，初温 310 K，所有温度节点自由演化
1 s。x 正面接 300 K 热浴。y 向一层，两端指定位移使一阶位移为
10 μm × Y，Y 为 y 除以 10 mm。换热系数为 20000 max(Y−0.37,0)
W/(m² K)。同一剖分上独立组装仿射基函数，在接触线切开三角面后分条高斯积分，
由集中热容储能求取热量。隐式解减矩阵指数解估计时间误差，程序解减独立隐式解
估计接触积分误差。四层八步时两项分别为 −40.32 和 +11.82 mJ（细分一级），
细分三级后后者为 −0.102 mJ，最大节点温差由 63.43 降至 0.554 mK。
厚向 8、16、32 层消除时间误差后为 1.8564、1.7625、1.7277 J。
32 层时保持总热导 0.3969 W/K 而均摊会多算 0.2491 J。横向仍粗，
这些差值不能界定连续体误差，指定位移也不能验证非线性反馈稳定性。

### Is 1.8 J removed in one second? / 一秒能取走 1.8 J 吗？

`python benchmarks/shoe_volume.py --target-J 1.8`

For the same synthetic block, invariance in z permits an independent
2D cell-centred finite volume solution. Integrate h over each face strip,
add the half-cell resistance in series and evolve by matrix exponential.
For uniform h, the insulated slab eigenvalues satisfy u tan u = hL/k.
At 128 × 64 the uniform result is 1.97247 J (−0.316 mJ vs series).
Local cooling is 1.43325 J, changing +1.085 mJ from 64 × 64.
The uniform assumption would pass this illustrative requirement while
the local law misses by 0.367 J. With the same imposed shoe travel the
3D solver at 16 x layers, one z layer, eight steps and depth 1 gives
1.7465, 1.5690, 1.4774, 1.4495 J for 1, 2, 4, 8 y cells. The remaining
difference includes time and spatial errors. No measured performance
or rigorous bound is inferred.

同一合成试块沿 z 不变，可用独立二维单元中心有限体积法。按面条带积分
换热系数，串联半格热阻，以矩阵指数推进。均匀换热平板可用
u tan u = hL/k 的特征根核对。128 × 64 网格均匀换热取热 1.97247 J，
比级数低 0.316 mJ。局部换热为 1.43325 J，比 64 × 64 高 1.085 mJ。
若要求一秒取热 1.8 J，均摊方案会判为通过，局部模型却差 0.367 J。
保持压头位移，三维求解取 x 向 16 层、z 向一层、八步、一级细分，
y 向 1、2、4、8 格分别得 1.7465、1.5690、1.4774、1.4495 J。
剩余差异仍含时空误差。未实测，未给出严格误差界。

### Clipped pressure operator / 接触线切分

`os_physics.contact_heat.operator(nodes_m, faces, signed_Pa, slope_W_m2K_Pa,
background_W_m2K=0.)` returns a sparse W/K matrix B. Use zero-based
triangles on a nonoverlapping surface and one **signed** trial pressure
per node, positive in compression. Supply stiffness times penetration
before truncating negative values. B @ (T − bath) gives nodal outward
watts for temperatures in K. Background applies everywhere. Each P1
face is clipped at zero pressure before integrating the positive pressure
times two linear basis functions with degree-four quadrature.

`python -m benchmarks.shoe_cut` gives 0.3969 W/K and 2.08470745 J on
four layers with eight implicit steps. Independent Gaussian slices
agree within 1e−9 K, retaining −40.32 mJ of time error. This prescribed
pressure operator is separate from the sampled mechanical feedback
iteration. It does not resolve curved quadratic contact fronts.

输入不重叠的零基三角面和逐节点有符号试压强（压缩为正，刚度乘侵入量，
保留负值），返回 W/K 稀疏矩阵 B。B 乘节点温度与浴温之差得到向外瓦数。
背景覆盖整面，接触项沿一阶零压线切分后用四次精度积分。上述命令四层八步
取热 2.08470745 J，与独立分条积分温差小于 1e−9 K，时间误差仍为
−40.32 mJ。给定压强算子独立于原采样反馈迭代，不适用于二阶曲线接触前沿。

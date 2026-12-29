# Screening a detector fixture · 探测器夹具筛选

After local installation use the [same finite plate](fixture_sign.md)
with 14 mm pad edge, 300.1 K top and the synthetic common underside
bath. The following commands run in the repository root.

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/fixture_choice.py --tilt-limit-rad 2e-8 --force-limit-N .023
python benchmarks/fixture_patch.py --gap-nm 17.21 --bath-K 298.98 --uniform --emit |
    os-physics --analysis stop_bath - --fields compression_N,heat_W
python benchmarks/fixture_patch.py --plane 2 --layers 2 --scan-K .02
```

The first command checks 298.98, 299 and 299.02 K against each law
(uniform over the shoe or local pressure), on both one and two layers
with the original 10 × 2 footprint and integration depth one. Each
candidate retains all 12 observations. Zero-based indices identify
the smallest margins to the two independent limits. Tilt uses the
absolute value of (left − right) vertical displacement divided by
8 mm in the bench frame. Compression is the integral of pressure on
the 16 mm² stop. Equality meets a limit. A failed solve aborts the
screen. Change the gaps with `--gaps-nm`, bath offset in K with
`--error-K`, and resolution with `--plane`, `--layers` or `--depth`.

| Gap / 间隙 (nm) | Peak absolute tilt / 最大绝对倾角 (nrad) | Peak compression / 最大压力 (mN) | Meets samples / 样本满足 |
|---|---|---|---|
| 16.5 | 42.369 | 24.2521 | No / 否 |
| 17.23 | 18.017 | 22.9759 | Yes / 是 |
| 18.0 | 47.602 | 21.6565 | No / 否 |

Only 17.23 nm meets both illustrative limits on the initial grid set.
Its limiting tilt comes from warm local cooling on two layers and its
limiting force from cold uniform cooling on one. The force margin is
just 24.1 µN. Decreasing the model gap to 17.21 nm in that cold case
gives 23.0106 mN, exceeding the limit. Such a perturbation probes
sensitivity of the effective contact model. It has no demonstrated
manufacturing interpretation. In the third command, doubling in-plane
resolution at 17.23 nm on two layers increases the warm local tilt
from 18.017 to 19.151 nrad. The 1.134 nrad shift exceeds the remaining
0.849 nrad margin. It is not an error bound. The sampled tilt sign remains
unresolved. Withhold selection pending model calibration, tolerance
data and refinement. No interval guarantees, probabilities or tests
on real equipment.

安装后在仓库根目录复算。采用[有限夹具](fixture_sign.md)，右支座
边界 14 mm，顶温 300.1 K。第一条命令对每种间隙保留 12 组读数，
包含底面共用热浴 298.98、299、299.02 K，均匀与局部换热，面内
10 × 2、厚度一层与两层，积分细分一级。分别取台架坐标下左右探针
竖向位移差除以 8 mm 的绝对值及 16 mm² 限位面压力积分。两项最小
裕量的样本序号从零开始，等于门槛算满足，求解失败则中止。可调
间隙列表、热浴偏移、面内倍数、厚度层数和积分细分。

初始网格组仅 17.23 nm 同时满足假设的 20 nrad、23 mN 上限。倾角
由高浴温、局部换热、两层控制，限位力由低浴温、均匀换热、一层
控制。力裕量仅 24.1 µN，后一工况将等效间隙减至 17.21 nm 就达到
23.0106 mN，已经越限。该扰动仅用于检查模型敏感性，不能当作可实现的
制造公差。第三条命令在 17.23 nm、两层时将面内网格加密一倍，
高浴温局部倾角从 18.017 增至 19.151 nrad，变化量 1.134 nrad 已超过
剩余裕量 0.849 nrad，变化量不能作为误差上界。倾角方向仍未定，
需标定接触模型、补充公差数据和继续细化
再选型。均为合成样本，未给出区间保证、概率或实测结论。

## Joint bath and clearance corners / 热浴与间隙联合作用

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_envelope
python benchmarks/fixture_patch.py --plane 2 --layers 4 --bath-K 299.02 --gap-nm 17.23
python benchmarks/fixture_patch.py --plane 2 --layers 4 --bath-K 299.02 --gap-nm 17.25
```

`benchmarks.fixture_envelope.corners` crosses gaps 17.23 ± 0.02 nm with
a common bath of 299 ± 0.02 K. The first command solves all four
corners with local pressure feedback. Use `--uniform` to change the law
or `--layers 2 4` to advance the thickness study. For each corner the
four rows A, B, C, D use 10 × 2 then 20 × 4 in plane, each with both
layer counts in ascending order. The three bilateral pads, shoe and
readout coordinates stay fixed. One extra subdivision on the coarse
footprint keeps the same physical shoe quadrature points and weights.
The pressure and temperature at those points can change.

`plane` is D − B, `thickness` is D − C and `mixed` is (D − B) − (C − A).
These signed differences measure shifts and interaction of mesh choices
for each physical setting. The refined ranges and zero-based peak
indices use only D across the four corners. No interpolation, probability
model or claim of bounded error. All runs share a solver.

`benchmarks.fixture_envelope.corners` 在 17.23 ± 0.02 nm 和共用热浴
299 ± 0.02 K 的四个角点分别计算局部压力换热。`--uniform` 可切换
均匀换热，`--layers 2 4` 可推进厚向细化。每角点 A、B 为 10 × 2，
C、D 为 20 × 4，每对按层数递增排列。三块双向支座、限位面、读数
坐标保持不变。粗面内网格多细分一级，使限位积分点和权重一致，
各点压力和温度可变。面内差 D − B、厚向差 D − C、交互差
(D − B) − (C − A) 均保留符号。只用四个 D 求细网格样本范围与
峰值序号（从零起）。全部为同求解器比较，无插值、概率或误差上界。

| Gap nm / 间隙 | Bath K / 热浴 | D nrad / 倾角 | D mN / 压力 | Plane nrad / 面内 | Thickness nrad / 厚向 | Mixed nrad / 交互 |
|---|---|---|---|---|---|---|
|17.21|298.98|−5.515|22.429|1.000|5.450|0.440|
|17.21|299.02|18.381|20.595|0.863|4.873|0.401|
|17.25|298.98|−3.971|22.362|0.996|5.434|0.440|
|17.25|299.02|19.921|20.528|0.860|4.858|0.400|

At the warm, larger gap corner the mixed shift alone exceeds the
remaining 0.079 nrad margin. Keeping 20 × 4 in plane and using four
layers at 299.02 K gives **20.043 nrad at nominal gap and 20.812 nrad
at 17.25 nm**. Both exceed the illustrative 20 nrad screen. Withhold
selection. The synthetic model has no measured calibration.

高浴温、大间隙角点仅交互差就超过剩余 0.079 nrad 裕量。保持面内
20 × 4，在 299.02 K 下增至四层，标称间隙及 17.25 nm 分别为
**20.043、20.812 nrad**，均超过假设门槛。合成模型未经实测标定，
继续暂缓选型。

## Reflected fixture / 反射夹具

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/fixture_patch.py --plane 2 --layers 2 --bath-K 299.02 --reflect x
python benchmarks/fixture_patch.py --plane 2 --layers 4 --bath-K 299.02 --reflect y
python benchmarks/fixture_patch.py --reflect x --bath-K 299.02 --emit |
    os-physics --analysis stop_patch - --fields compression_N,heat_W
```

Use `case(reflect="x")` or `case(reflect="y")` in
`benchmarks.fixture_patch` to mirror all in-plane constraints, pads,
thermal windows and probes about the plate center plane normal to the
chosen axis. The isotropic equations with z-normal stops and fixed
zero components are invariant. The probes keep their original names
even when their x ordering reverses. Always read (left − right) / 8 mm
using vertical displacement. This is a check of combined discretization
effects on the same solution branch. Both tetrahedron directions and
contact integration points relative to the plate can change. The
reflected solutions use the same code and are not independent validation.

反射轴指定中心面的法向。对称变换同时移动平面内约束、支座、热浴
窗口与探针。各向同性材料、竖向限位和零位移约束保持方程不变。
即使 x 顺序反转，探针仍保留原名，读数仍为原左减原右的竖向位移
差除以 8 mm。对同一解分支，这能检查综合离散影响。相对实体的
四面体方向和接触积分点都可能变化。同一程序反射复算不能替代独立验证。

Local law at 17.23 nm and 299.02 K, depth one. All tilts in nrad.
局部换热，17.23 nm、299.02 K、一级积分。表内均为 nrad。

| Grid / 网格 | Original / 原 | Reflect x / 反射 x | Reflect y / 反射 y |
|---|---|---|---|
| 20 × 4 × 2 | 19.151 | 20.014 | 19.100 |
| 20 × 4 × 4 | 20.043 | 20.667 | 20.001 |

Repeat the first command with `--depth 2`, with and without
`--reflect x`. The two-layer results become 19.934 and 19.206 nrad.
The x-reflected case moves back below 20 nrad. The four-layer results
at depth one exceed that limit in all three orientations, but the
smallest excess is only 0.0011 nrad. Recheck integration and spatial
resolution before drawing a physical conclusion.

首条命令增加 `--depth 2`，分别保留和去掉 `--reflect x`，
双层结果为 19.934 和 19.206 nrad，反射 x 后的结果重新低于
20 nrad。四层一级积分三个方向都越限，但最小超出量只有
0.0011 nrad。应继续收紧积分与空间离散，暂不能判定实物是否越限。

## Independent brick fixture / 独立六面体夹具

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_hex --plane 2 --layers 4 --order 16 --corners
python -m benchmarks.fixture_hex --plane 2 --layers 4 --order 16
python -m unittest discover -s tests -p test_fixture_hex.py
```

The synthetic local law above is solved independently with tensor quadratic
bricks for both temperature and displacement. The script uses NumPy and
SciPy alone. Three Gauss points per axis integrate the bulk and bilateral
pads. On each shoe face use `order` points per axis for both pressure
and heat. In SI units p = 10¹² max(−uz − gap, 0) and h = 2500 + 0.4p.
`Fixture(plane, layers, order).solve(gap_nm, bath_K, top_K, slope)`
reuses unit bulk responses. Given trial vertical shoe motion, solve for
extra cooling above the uniform background, then apply thermal loads and
upward contact forces. Start the root solve from the no-contact field.
A displacement mismatch above 1e−7 nm raises an error. Other branches
and contact strips missed by quadrature remain possible.

独立实现仅依赖 NumPy 和 SciPy。温度、位移均用张量二次六面体，
体内与双向支座每轴三点高斯积分，限位面压力与热流共用每轴
`order` 点。按上式 SI 单位局部定律，从无接触解出发，给定
限位面试探位移，先求背景之外的附加散热，再由单位响应叠加
热载荷与向上接触力。节点位移不一致超过 1e−7 nm 报错。
尚不能排除其他解或积分点漏采窄带。

Tilt in nrad for 17.23 nm and 299.02 K, omitting `--corners`.
标称间隙、暖浴算例，省略 `--corners`。

| plane | layers | order | tilt / 倾角 |
|---|---|---|---|
|1|2|8|20.763|
|2|2|8|21.045|
|2|2|16|21.090|
|2|4|16|21.170|

At the last resolution (20 × 4 × 4), gaps 17.21 and 17.25 nm give
−3.332 and −1.786 nrad at 298.98 K, 20.402 and 21.938 nrad at
299.02 K. Vertical force and heat imbalance stay below 1e−11 N and
1e−11 W. The warm nominal result exceeds all three depth-one tetrahedral
results above. These differences include thermal interpolation, contact
integration and elastic approximation. Keep the 20 nrad decision open.

最后一行网格在 17.21、17.25 nm 两间隙下，冷浴 298.98 K 得
−3.332、−1.786 nrad，暖浴 299.02 K 得 20.402、21.938 nrad。
竖向力与热流不平衡分别小于 1e−11 N、1e−11 W。暖浴标称间隙
结果高于上表四层一级积分三个四面体结果。差值包含温度插值、
接触积分与弹性近似影响。合成角点未给出误差界，20 nrad 选型仍待定。

### Starting motion and local derivatives / 初始位移与局部导数

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_roots --plane 2 --layers 4 --order 16
python -m benchmarks.fixture_roots --plane 2 --layers 6 --order 16
```

For the warm 299.02 K bath, top 300.1 K and gap 17.21 nm, start from
the free response or uniform vertical displacements of 0, −17.21 and
−40 nm. The four runs agree to 0.000001 nrad on each mesh. Through
thickness 4 → 6 changes tilt 20.402249 → 20.401505 nrad. At six layers
the local derivatives are +38.388 nrad/nm of gap and −591.114 nrad/K
of top temperature. Thus a 1 mK shift can matter more than this
thickness change. This does not settle the in-plane or sensor error.

With `tangent=True`, differentiate the pressure and the Robin system at
fixed active Gauss points, including the change of temperature due to
the extra heat load. Solve the linearized displacement residual for
each parameter before differentiating tilt. The condition number refers
to this displacement Jacobian. `nearest_switch_nm` measures the smallest
absolute signed travel among sampled points. At a tie use the detached
derivative. Neither this distance nor agreement of starts certifies a
smooth parameter range, full contact coverage or uniqueness.

暖浴 299.02 K，顶温 300.1 K，间隙 17.21 nm。自由响应与均匀 0、−17.21、
−40 nm 四种初值在各自网格内倾角相差不到百万分之一 nrad。厚向四到六层
为 20.402249 → 20.401505 nrad。六层间隙和顶温导数为 +38.388 nrad/nm、
−591.114 nrad/K。顶温 1 mK 的局部影响超过这次厚向加密。固定高斯点开闭状态，
对压强和热浴方程求导，再线性化位移残差并回代。条件数对应位移雅可比矩阵，
最近切换量为采样点有符号压入量的最小绝对值，恰好接触取开离侧导数。
不保证唯一性、光滑范围或面内精度，不能据此定型。

### Curved Q2 contact / 二次间隙曲线

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_curves`.
The independent brick model uses four thickness layers, a 17.21 nm gap,
299.02 K bath and 300.1 K top. The null order is the original 12×12
tensor rule. For each element, split x at the roots of the transverse
quadratic's discriminant and its two edge values. On each x slice, find
all positive intervals in y. Four Gauss points integrate the pressure
times two Q2 functions there (degree at most six). Rebuild the cuts after
each nonlinear solve and check the refreshed displacement residual.
The background Robin term still covers the entire shoe.

At outer order 20 the three in-plane resolutions give 20.21384,
20.41190 and 20.40227 nrad. On the middle mesh the uncut result is
20.44198 nrad. Agreement between orders 12 and 20 does not bound spatial
error. Finite precision can perturb tangencies. The initial uncut solve
may select a branch. No tangent is supplied for moving cuts.

四层独立六面体，间隙 17.21 nm，浴温 299.02 K，顶温 300.1 K。
按判别式和两边值的零点切分 x，再沿 y 解二次不等式，正区间四点积分。
每次非线性复求后重切并检查位移残差，背景换热保留整面。外层 20 阶时三档
面内网格倾角依次为 20.21384、20.41190、20.40227 nrad。中档未切分十二阶为
20.44198 nrad。积分阶数一致无法界定空间误差。切点受舍入影响，初始未切分解
可能影响分支，暂不提供移动切分的切线。

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_threshold --limit-nrad 20`
to bracket a **signed** tilt crossing over 300.098–300.102 K. At four layers,
the three curved-rule grids give 300.10036138, 300.10069645 and 300.10068005 K.
The middle grid without cutting gives 300.10074844 K. Both cut starts agree.
The code reports unresolved when the end values do not bracket a crossing,
a nonlinear solve fails or the final tilt misses by over 0.00001 nrad.
It cannot rule out multiple or tangential crossings.

以顶温 300.098–300.102 K 复求假设的有符号 20 nrad 交点。四层三档曲线切分
得 300.10036138、300.10069645、300.10068005 K，中档不切分为 300.10074844 K。
两种切分初值相符。端点未包围、求解失败或末次倾角差超过 0.00001 nrad 均报未解。
不能排除多交点或相切，不能据此选型。

### Crossed refinements / 联合加密

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_joint` for all
16 combinations of plane factor p (1,2), layers z (2,4), bath b
(299.015,299.025 K) and gap g (17.19,17.23 nm). Each contrast differences
the named high and low levels with remaining axes low. Missing vertices
give null for dependent terms. At 300.1 K the bath-gap mixed tilt change
is −0.002813 nrad. For the signed 20 nrad crossing, summing the two
mesh changes alone misses +10.78 µK. Shifting both temperatures together
allows free uniform expansion with zero normal motion on the bottom
and unchanged tilt. Thus the crossing follows the bath one for one,
within the root tolerance here. This property depends on these supports
and constant materials. Two levels do not establish spatial convergence.

合成夹具面内倍数、厚向层数、浴温和间隙各取两档。交互项为所列方向逐次高减低，
其他方向取低档，所需角点缺失则返回空值。顶温 300.1 K 时浴温与间隙交互
−0.002813 nrad。20 nrad 交点仅把两向网格变化相加会漏掉 +10.78 微开尔文。
本例等量平移两温度可自由均匀热胀，底面法向位移和倾角增量为零，交点随浴温
等量移动。这依赖支承和常物性，两档网格不足以证明收敛。

### Common temperature shift / 共同温移

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_expansion`.
In the independent Q2 fixture let θ = T − 300 K and integrate the local
expansion coefficient to obtain free strain 2×10⁻⁵ θ + β θ²/2 in each
direction (θ in K). `alpha_slope_per_K2` sets β. With stiffness fixed,
solve adjoints for normal motion, tilt and pad reaction. Four Gauss
points per volume axis integrate the squared Q2 temperature times the
adjoint divergence. Update these contributions inside each contact solve.
The uncut tangent includes the quadratic derivative.

A synthetic β = 2×10⁻⁸ K⁻² makes the signed 20 nrad crossing move by
1 K minus 1.0784 mK for a 1 K bath rise on the plane 2, four-layer grid
at 17.21 nm. With β = 0 the crossing moves by 1 K. Without contact,
shifting the temperature field by d adds only uniform free strain and
βdθ, providing a separate linear tilt check. Conductivity and elastic
moduli stay constant. No material calibration or global uniqueness test.

独立 Q2 夹具按局部温度积分线性膨胀系数，自由应变为 2×10⁻⁵ θ + β θ²/2，
θ 为相对 300 K 的温差。保持刚度不变，用法向位移、倾角与支承反力的伴随解，
体内各轴四点高斯积分温差平方乘伴随散度，接触迭代内更新。未切分切线包含二次项。
面内倍数 2、厚向四层、间隙 17.21 nm，假设 β 为 2×10⁻⁸ K⁻²，浴温升 1 K 时
有符号 20 nrad 交点比等量移动少 1.0784 mK，常膨胀系数时等量移动。无接触时
共同温移 d 仅增加均匀自由应变和 βdθ，可单独核查倾角。导热率及弹性模量恒定，
未标定材料或验证全局唯一性。

### Pad seating / 支座安装偏移

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_offset
python -m benchmarks.fixture_patch --rest-nm 0 .01 0 --gap-nm 17.21 --bath-K 299.02 --layers 2 --depth 2 --emit | os-physics --analysis stop_patch - --fields result/anchors/pad2/stop_resultant
```

Give three fixed stress-free offsets along −z in pad order, in nm.
In the Q2 calculation each offset drives a consistent surface load
and shifts the reaction datum. Moving all pads down by d and increasing
the shoe clearance by d leaves compression and tilt unchanged.

At plane factor 1, two layers, 17.21 nm gap and 299.02 K bath, pad 2
offsets −0.01, 0 and +0.01 nm give 19.9025, 20.1405 and 20.3785 nrad
on Q2 with curved cuts. The P2 tetrahedra with depth 2 and linear thermal
field give 17.2824, 17.5177 and 17.7530 nrad. Similar increments do not
resolve the 20 nrad decision. The offset range is synthetic.

按支座次序给出沿 −z 的三项固定无应力偏移，单位纳米。独立 Q2 计算同时修改
一致面载荷和反力基准。所有支座等量向下移动并等量增大限位间隙时，压紧力和
倾角不变。面内倍数 1、厚向两层、间隙 17.21 nm、浴温 299.02 K，第二支座
假设偏移 −0.01、0、+0.01 nm，曲线切分 Q2 倾角为 19.9025、20.1405、20.3785 nrad，
线性温场配二级细分二次四面体为 17.2824、17.5177、17.7530 nrad。增量接近仍
不能据此判断是否超过 20 nrad。

### Joint fixture contrasts / 夹具联合变化

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_factorial
python -m benchmarks.fixture_patch --modulus-GPa 66.5 --bath-K 299.015 --rest-nm 0 -.01 0 --gap-nm 17.21 --layers 2 --depth 2 --emit | os-physics --analysis stop_patch - --fields compression_N
```

Use all eight combinations of Young's modulus E = 70 ± 3.5 GPa,
bath 299.02 ± 0.005 K and second pad rest ±0.01 nm along −z. Poisson
ratio stays 0.25. Vary Young's modulus in both stiffness and thermal
stress, leaving pad stiffness fixed. These are synthetic alternatives
to the nominal 300 K modulus. Signs follow E, bath, rest. Each coefficient
is signed tilt times the corresponding product of signs, averaged
over all corners (half the difference of group means). Missing corners
suppress all contrasts. Report raw force, heat and signed readings too.

取杨氏模量 70 ± 3.5 GPa、浴温 299.02 ± 0.005 K 和第二支座沿 −z 偏移
±0.01 nm 的八种组合。泊松比固定 0.25，改变 300 K 合成模量时同时更新
体刚度和热应力，支座刚度不变。符号顺序为模量、浴温、偏移。各项系数
为有符号倾角乘相应符号积的八点平均，即两组均值差的一半。任何一项未解
都不计算对比系数，保留逐项力、热量速率和有符号读数。

| nrad | Mean / 均值 | E | Bath / 浴温 | Rest / 偏移 | E × bath / 模量与浴温 |
|---|---:|---:|---:|---:|---:|
| Q2 | 20.2563 | −2.9148 | 2.9576 | 0.2382 | 0.03418 |
| P2 | 17.6377 | −2.9795 | 2.9985 | 0.2354 | 0.03344 |

At the all-low corner the opposing main effects nearly cancel.
Q2 gives 20.006 nrad, P2 gives 17.413 nrad. The two discretizations
disagree about an illustrative 20 nrad limit at four corners.
The small interaction terms are numerical comparisons only. Refinement
of the thermal field and contact integration remains necessary.

三个输入均取下限时，模量与浴温主效应近乎相消。Q2 为 20.006 nrad，
P2 为 17.413 nrad。八个组合中四个对假设的 20 nrad 门槛判断不一致。
小交互项仅作数值对照，仍需加密温度场和接触积分。

### Local stiffness under a thermal gradient / 非均匀热场下的局部刚度

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_gradient
python -m benchmarks.fixture_patch --modulus-slope-per-K -.002 --gap-nm 17.21 --bath-K 299.02 --depth 3 --layers 2 --emit | os-physics --analysis stop_patch - --fields compression_N
```

Use synthetic E(T) = 70 GPa × [1 + b(T − 300 K)] at fixed ν = 0.25,
with constant expansion and independent pad stiffness. The P2 tetrahedra
use the linear temperature field. Independently, the Q2 bricks freeze the
local modulus at 4 × 4 × 4 Gauss points, rebuild stiffness and thermal
loads, and solve the coupled shoe again until the largest nodal temperature
change is ≤ 1e−10 K. This tests one fixed point from a constant modulus
start. Failures retain their settings. The 299–301 K law is checked at
nodes and Q2 volume integration points. Reported extrema are nodal.

合成模量按上式逐点变化，泊松比、膨胀系数和支座刚度不变。P2 四面体使用
线性温场。独立的 Q2 六面体在每单元 4 × 4 × 4 高斯点固定本轮模量，重组
刚度和热载荷，再解接触传热，直到节点温度最大改变量不超过 1e−10 K。
仅检查常模量初值所得分支，失败保留输入。299 至 301 K 适用范围检查节点
与 Q2 体积分点，输出温度极值限节点。

With two layers, gap 17.21 nm, bath 299.02 K and top 300.1 K, signed tilt
in nrad is as follows. 两层、间隙 17.21 nm、浴温 299.02 K、顶面 300.1 K
时的有符号倾角如下，单位 nrad。

| Contact integration / 接触积分 | b = 0 | b = −0.002/K |
|---|---:|---:|
| Q2 cut order / 曲线阶数 6 | 20.14095 | 20.14678 |
| Q2 cut order / 曲线阶数 12 | 20.14053 | 20.14636 |
| P2 depth / 细分 1 | 17.24741 | 17.25330 |
| P2 depth / 细分 2 | 17.51771 | 17.52360 |
| P2 depth / 细分 3 | 17.58002 | 17.58591 |

Both methods predict a shift near +0.0059 nrad. The final P2 subdivision
changes tilt by +0.0623 nrad, and the methods still disagree at 20 nrad.
Neither change bounds the error. 两法的温变模量增量都接近 +0.0059 nrad。
P2 最后一级细分仍改变 +0.0623 nrad。绝对值仍分列假设门槛 20 nrad 两侧，
这些变化量都不能作为误差上界。仅为合成数值对照。

### Joint refinement from two starts / 双初值联合加密

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_refine --method Q2
# Slower tetrahedral sweep / 较慢的四面体扫描
python -m benchmarks.fixture_refine --method P2
```

Keep the preceding synthetic gradient case at b = −0.002/K. Cross
in-plane multiplier p (1, 2), layers z (1, 2) and contact integration c
(Q2 cut order 6, 12 or P2 subdivision depth 2, 3). Each JSON line retains
one start and all eight trials. In `effects_nrad`, base is the coarse
corner, p is its signed change under in-plane refinement alone and pz
is the difference of those p changes between layer counts at coarse c.
Missing corners invalidate dependent differences. Open and 1000 Pa starts
use Q2 shoe displacements 0 and −18.21 nm at each modulus update, or P2
initial pressures in the heat law. Both Q2 starts begin with E = 70 GPa.

延用上节合成温度梯度，取 b = −0.002/K。交叉改变面内倍率 p（1、2）、
厚度层数 z（1、2）、接触积分 c（Q2 曲线阶数 6、12 或 P2 细分深度 2、3）。
每行保留一个初值和八组结果。base 为全粗网格值，p 为单独面内加密的
有符号增量，pz 为粗积分下两层与一层的 p 增量之差，缺项传递到相关差分。
Q2 每次模量更新都用 0 或 −18.21 nm 位移起算，对应脱开或 1000 Pa，
初始模量均为 70 GPa。P2 只指定换热迭代的初始压力。

| Q2 order 12 / 曲线阶数 12 | 1 layer / 一层 | 2 layers / 两层 |
|---|---:|---:|
| p = 1 | 18.55113 | 20.14636 |
| p = 2 | 18.82168 | 20.33809 |

Tilts in nrad agree within 1e−9 nrad between these starts across all Q2
trials. At p = 2 and z = 2, increasing cut order shifts tilt by only
−0.00000154 nrad. Thickness refinement still crosses 20 nrad. This
does not establish uniqueness, convergence or an error bound. For an
independent detached check at gap 1 µm, both discretizations recover
0.020 × 0.008 × 1.08 / (0.004/100 + 1/2500) W from a compressed start.

表中倾角单位 nrad。Q2 八组双初值之差均小于 1e−9 nrad。p = z = 2
时积分加密仅改变 −0.00000154 nrad，但厚度加密仍跨过 20 nrad。
不能据此断言唯一、收敛或误差上界。另设 1 µm 大间隙，两种离散从
压紧起点均回到脱开状态，热流符合上述一维串联热阻解析式。

## Review saved starts / 核对已保存的初值扫描

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.fixture_refine > scan.jsonl
python -m benchmarks.fixture_margins --limit-nrad 20 < scan.jsonl
```

Use the default study and a new output file. Each row compares 0 and
1000 Pa starts in that order. Integration index 0/1 denotes the lower/higher
setting within each method. Margin is the chosen limit minus absolute
tilt in nrad. Zero meets this inclusive limit. Missing trials and failed
solves are separate. Check complete even when observed_disagreement is
false. These are sampled sensitivities only.

用新文件保存默认扫描。每行依次列脱开和 1000 Pa 初值。积分编号 0、1
分别表示各方法的低、高积分设置。余量为指定门槛减倾角绝对值，单位 nrad，
零余量计为达标。缺项与失败分列，即使已算结果判断一致也需检查 complete。
这里只比较已取样的离散模型，不能保证连续体误差。

All 32 synthetic solves completed. Across eight paired corners per method,
the largest absolute change between starts was below 3e−13 nrad for Q2
and 1.36e−7 nrad for P2. At p = z = 2 and the higher integration setting,
Q2 and P2 give margins −0.33809 and +1.54671 nrad against 20 nrad.
These two starts do not resolve the discretization disagreement.

32 次合成求解全部完成。每方法八组配对中，初值引起的最大绝对变化
Q2 小于 3e−13 nrad，P2 小于 1.36e−7 nrad。面内倍率、层数均为 2
且采用较高积分设置时，20 nrad 门槛下 Q2、P2 的余量分别为
−0.33809、+1.54671 nrad。两初值一致到此精度仍无法消除离散方法分歧。

## Hold the displacement order fixed / 固定位移阶次

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_projection --plane 1 --layers 2
python -m benchmarks.fixture_projection --plane 2 --layers 1
python -m benchmarks.fixture_projection --plane 2 --layers 2 --tetra --limit-nrad 20
```

Use the preceding gradient case with an open start and Q2 displacement
at cut order 12. The three digits below are temperature degrees along
x, y and z. With L lifting coarse values to quadratic nodes by midpoint
averaging, the heat solve uses LᵀHL and Lᵀf, including the pressure-dependent
boundary load. The top reaction uses the same lifted test functions.
Thus a face-center heat load for 111 goes equally to its four corners.
The projected load preserves total power and first moments. Changing
in-plane order changes both the trace and interior interpolation.
Changing z alone keeps the same trace space.

沿用上节合成工况，脱开初值、Q2 位移、曲线阶数 12。下表三位数依次为
x、y、z 温度阶次。L 以端点均值补齐中点，热方程采用 LᵀHL 和 Lᵀf，
包括随压力变化的边界载荷，顶面反力也用相同的检验函数。111 下各角点
均分面中心热载荷，投影保持总功率及一阶矩。面内升阶同时改变边界与内部
温度插值，单独沿厚度升阶保持接触面插值空间不变。

| Mesh (p,z) / 网格 | 111 (nrad) | 112 | 221 | 222 |
|---|---:|---:|---:|---:|
| 1,2 | 20.20611 | 19.72631 | 20.62905 | 20.14636 |
| 2,1 | 17.61517 | 18.47331 | 17.99012 | 18.82168 |
| 2,2 | 20.42304 | 19.97202 | 20.79807 | 20.33809 |

At (2,2), `thermal_effects_nrad` gives +0.37503 in plane and −0.45101
through thickness from 111, with a mixed term −0.00896. These partially
cancel. The optional P2 displacement, P1 temperature tetrahedral solve
at depth 3 gives 18.45329 nrad. Even 111 differs by +1.96975 nrad.
A trilinear brick differs from affine tetrahedra, and the mechanical and
contact discretizations also differ. The 20 nrad decision remains open.
A failed corner keeps its diagnostic and dependent differences are null.

在 (2,2) 从 111 出发，面内、厚度温度升阶分别改变 +0.37503、
−0.45101 nrad，交叉项 −0.00896 nrad，存在部分抵消。可选的 P2 位移、
P1 温度四面体在细分深度 3 得 18.45329 nrad，与 111 仍差 1.96975 nrad。
三线性六面体与分片仿射四面体的温场空间不同，力学与接触离散也不同。
仍无法判定 20 nrad 门槛，失败试算保留诊断，相关差分置空。

## Freeze the temperature at common vertices / 冻结重合节点温度

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_frozen --plane 2 --layers 2
python -m benchmarks.fixture_projection --plane 2 --layers 3 --tetra
```

Keep the previous geometry, open brick start and modulus law. Solve the
Q2 brick with thermal orders 222, sample its temperature at coincident
tetrahedron corners, then solve P2 mechanics at depth 3 with these P1
temperatures. Only the brick supplies heat flow. Recomputed pressure
does not feed back into this frozen field. Between vertices the temperature
spaces differ. Failed stages retain their diagnostics.

沿用上节几何、六面体脱开初值和模量定律。先解 222 温场的 Q2 六面体，
将温度按坐标取到重合的四面体角点，再以该 P1 温场解细分深度 3 的 P2
力学问题。热流只来自六面体，重算压力不反馈到冻结温场。两种温度插值
在顶点之间仍有区别。失败阶段保留诊断。

At (2,2), disabling pressure-dependent heat transfer keeps contact active.
The exact heat flux is 1.08/(0.004/100 + 1/2500) W/m². Vertex temperatures
match the resulting affine profile within 3e−14 K. Brick and frozen tilts
are 18.43496 and 18.48017 nrad. With pressure feedback in the source, they
are 20.33809 and 21.04622 nrad. Replacing the coupled tetrahedral temperatures
(18.45329 nrad) with sampled values therefore shifts the P2 reading by
+2.59293 nrad. This crosses 20 nrad even with fixed P2 mechanics. Refining
thickness to three layers gives coupled Q2 and P2 readings of 20.41061
and 19.11915 nrad. The discrepancy persists. The frozen comparison does
not certify either coupled solution.

在 (2,2) 关闭压力换热增量后，接触仍存在。解析热流密度为
1.08/(0.004/100 + 1/2500) W/m²，角点温度与解析线性分布相差不足
3e−14 K，六面体与冻结四面体倾角分别为 18.43496、18.48017 nrad。
源场开启反馈后二者分别为 20.33809、21.04622 nrad。相对四面体自身耦合
结果 18.45329 nrad，单换温度节点就使 P2 读数升高 2.59293 nrad，
跨过 20 nrad。沿厚度加至三层时，耦合 Q2 与 P2 分别为 20.41061、
19.11915 nrad，仍有分歧。冻结对照不能验证任一耦合解的精度。

## Prescribed cooling / 固定热流

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.fixture_flux --order 2
python -m benchmarks.fixture_flux
python -m benchmarks.fixture_flux --layers 3
python -m benchmarks.fixture_flux --plane 3
```

On the same synthetic plate prescribe outward flux at z = 0 instead of
solving for contact. Insulate the sides and hold the top at 300.1 K.
Use SI coordinates, A = 5π/0.020, B = π/0.008, C = hypot(A,B) and
F(k) = sinh(k(0.004−z))/(k cosh(0.004 k)). An independent harmonic
solution for conductivity 100 W/(m K) follows.

同一合成板改为底面给定向外热流，侧面绝热，顶面恒温 300.1 K，热导率
100 W/(m K)。按上式定义 A、B、C、F，坐标用米。下式为给定热流和独立
解析温场，不解接触反馈。

```text
q = 2500 + 400 cos(Ax) (1 + cos(By))                       [W/m²]
T = 300.1 − (2500 (0.004−z) + 400 cos(Ax) (F(A) + cos(By) F(C))) / 100  [K]
```

Tensor Gauss integration on bricks and mapped square integration on
triangles use the same order per direction. Check total power 0.4 W,
shoe power 0.04−0.0128/π W over the last 2 mm, and x moment
0.004−800×0.008/A² W m. At (2,2) order 2 gives Q2 total error below
1e−12 W but shoe error +0.366 µW. At order 8 both loads and moment
match within 1e−12 in SI units on the meshes below. Maximum absolute
temperature error at shared corners still depends on the volume space.

矩形用张量高斯积分，三角形由正方形映射，每方向同阶。分别核对总功率、
末端 2 mm 鞋区功率和 x 一阶矩，解析值见上。网格 (2,2) 二阶积分时 Q2
总功率误差低于 1e−12 W，鞋区却偏高 0.366 µW。下表八阶积分时两项功率和
一阶矩误差按国际单位均低于 1e−12，共用角点最大绝对温差仍随空间离散改变。

| Mesh (p,z) / 网格 | Q2 (µK) | P1 (µK) |
|---|---:|---:|
| 2,2 | 33.56 | 3529.41 |
| 2,3 | 2.71 | 2495.27 |
| 3,2 | 39.69 | 3219.36 |

The sampling set changes under refinement. These corner errors do not
bound the coupled tilt. 加密时角点集合也变，不能借此给出耦合倾角误差上界。

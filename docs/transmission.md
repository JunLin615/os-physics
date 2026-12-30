# Transmitted optical path · 透射光程变化

```sh
os-physics examples/transmission.json --fields segments,samples/2
python -m unittest discover -s tests -p test_transmission.py
```

Wrap a [thermal parts case](parts.md) for one rectangular plate with z-normal
faces. Give one xy_m pair per ray in the same named frame, positive vacuum
wavelength_m, index at thermal.reference_K, constant dn_per_K, optical
range_K, source and optionally ambient_index (default 1, same on both sides).
Results preserve input order. Each ray crosses the full reference thickness
along +z. A ray outside the plate or any evaluated nodal temperature outside
the optical interval fails. Request snapshots through thermal.snapshot_indices.

Between fixed external planes the first-order single-pass change is

```text
dOPL = dn_per_K × integral(T − Tref) dz + (index − ambient_index) × (u_exit − u_entrance)
```

The first term uses exact linear integration along each intersected reference
tetrahedron. Shared face and edge traces count once. segments gives the number
of intervals used per ray. The second uses signed global z displacements
including quadratic edge contributions. Both are in metres. waves divides
the change by vacuum wavelength. Positive increases path. A rigid axial
translation cancels. Do not also add displaced interfaces in a downstream
model if using the total path. Keep the original case for the full fields.

This model assumes a uniform isotropic optical material, small displacements
and slopes, fixed rays and prescribed temperature sensitivity. It omits
anisotropic stress optics, bending of rays, diffraction, absorption feedback,
multiple reflections and products of index and geometry changes. It does
not infer optical data from the elastic material. Use interior rays with
clearance for physical beams. Boundary samples are mathematical traces.

The synthetic 4 mm plate at +10 K has dn/dT = 10⁻⁵/K, expansion 2×10⁻⁵/K
and index 1.5 in vacuum. Each term adds 400 nm or 0.8 waves at 500 nm.
For a linear gradient g along z from +0 to +20 K, the free solution
u_z = αg(z²−x²−y²)/2 has curved surfaces but the same thickness change.
Tests check off-node quadratic traces, rigid translation and equal ambient
and plate index during heating and cooling. No specimen measurements.

单块长方体平板用热装配 case，入射沿全局 +z。xy_m 逐点给公共坐标，波长为
真空米数。折射率 index 对应热参考温度，dn_per_K 为常数，须给适用温区和来源。
两侧环境折射率相同，默认 1。越界光线、超温均拒算。按原序输出末态及所选快照。
在外部固定参考面间按上式求单程一阶光程变化，正值表示增加。第一项沿四面体内
线性温度精确积分，共面、共边仅计一次。第二项以出入面 z 位移差计入厚度变化，
含二阶边节点，整体轴向平移抵消。下游若已采用总光程，不应再次叠加界面位移。
合成 4 mm 平板升温 10 K 时，两项各 400 nm，共 1.6 波。线性温度梯度下用上式
曲面解核查非节点位移。限均匀各向同性光学性质、小位移、小斜率、固定光线。
未计各向异性应力光学、光线弯曲、衍射、吸收反馈、多次反射或高阶交叉项。边界点仅作
数学迹值，实际光束需留口径余量。无实测。

## Weighted aperture · 加权口径

```sh
python benchmarks/window_readout.py
python benchmarks/window_readout.py --emit | os-physics - --fields readout/total/angle_rad,readout/total/rms_waves
```

Optional weights provide nonnegative relative ray powers including any
quadrature area factors. At least three noncollinear illuminated samples
are needed. The same plane fit applies at every requested snapshot.
readout.center_m is the weighted xy centroid. condition is the singular
value ratio of the weighted centered xy columns. A ratio ≥10¹² is rejected.
The piston is evaluated at the centroid. path_gradient is the slope of path
increase along x,y. Dividing by ambient_index gives the small transmitted
angle for the +z convention. Inspect per-ray residuals as well as RMS.
The total squared residual RMS equals the two component variances plus
twice cross_m2. This spatial covariance can be negative. It does not
describe uncertainty in the material measurements.

In the synthetic nine-point check the x gradient is 2000 K/m, thickness
4 mm, dn/dT = −8×10⁻⁶/K. Free expansion gives a thickness gradient
α × 2000 × 0.004. In vacuum the two angular contributions are −64 and
+80 µrad, giving +16 µrad. On the 2×2×2 mesh, quadratic displacement
reproduces this, while linear displacement gives (−11.66,−7.61) µrad
and 6.03 nm residual RMS. The sign depends on resolving the displacement.

weights 为各光线非负相对功率，含所需面积求积权。至少三个非共线有效点。
各快照在同一加权形心拟合平面，condition 为居中加权坐标矩阵奇异值比，
达到 10¹² 拒算。沿 x、y 的光程斜率除环境折射率给 +z 透射小角。总残差
均方等于两分项均方之和加两倍 cross_m2，空间协方差可负，不表示材料测量
不确定度。合成九点例沿 x 温度梯度 2000 K/m，厚 4 mm，自由膨胀与折射率
分项分别 +80、−64 µrad。2×2×2 网格二阶位移给 +16 µrad，一阶却给
(−11.66,−7.61) µrad 及 6.03 nm 残差均方根。需核查位移阶次和网格。

## Hydrostatic sensitivity · 静水压力敏感性

```sh
python benchmarks/pressure_window.py
python benchmarks/pressure_window.py --emit 1e-11 | os-physics --analysis ensemble - --fields comparison/effects/0
```

Optional pressure_optic requires source, dn_per_Pa and range_Pa. Use an
independent hydrostatic index derivative at fixed temperature and supply
the stress-free temperature derivative in dn_per_K. This adds a scalar
contribution to the path. It omits deviatoric effects, birefringence and
polarization. Do not use a temperature coefficient already including the
fixture's mechanical stress change. Only constant isotropic elastic and
expansion coefficients are accepted. Pressure is positive in compression,
p = −tr(σ)/3 = K(3αΔT − div u), with K the bulk modulus. Evaluate it at
both ends of every intersected segment using the appropriate element's
displacement derivatives and check the interval there. The linear pressure
integral is exact for this discrete field. Rays along shared interior facets
have ambiguous stress traces and must be moved off the facet. The readout
adds the pressure fit and its two residual cross terms. Include twice each
cross term when reconstructing total variance.

In the paired synthetic example, free dilation has p = 0. Axial restraint
with ν = 0 gives p = EαΔT/3. The locked design exceeds 50 µrad with
probabilities 0.75, 0.50 and 0 at assumed derivatives −10⁻¹¹, 0 and
+10⁻¹¹ Pa⁻¹ respectively. The free design remains at 0.25. This sensitivity
precludes a design recommendation without applicable material and fixture
data. These derivatives are deliberate hypothetical inputs.

可选 pressure_optic 须给来源、定温静水压力折射率导数 dn_per_Pa 和适用区间
range_Pa。dn_per_K 应为无应力温度导数，避免重复计入夹持应力。仅限常系数
各向同性弹性与膨胀，按上式以压缩为正。对每段两端在各自单元内求位移导数及
压力并检查温区和压力范围。沿内部共面段应力迹有歧义时拒算，需移动光线。压力
读数另含与热光、厚度分量的两项残差协方差。未计偏应力、双折射或偏振。
合成例自由膨胀时压力为零，泊松比为零且轴向锁定时为 EαΔT/3。假设压力系数
依次为 −10⁻¹¹、0、+10⁻¹¹ Pa⁻¹，锁定方案超过 50 µrad 的概率为 75%、50%、0，
自由方案均为 25%。缺少适用材料及夹持数据时无法据此选型。

## Finite Gaussian footprint · 有限口径高斯采样

```sh
python benchmarks/clipped_window.py
python benchmarks/clipped_window.py --emit 8 | os-physics - --fields aperture/through_fraction,aperture/centroid_m,readout/total/angle_rad
```

Use xy_m=null, omit weights and provide gaussian with center_m and
sigma_m (xy pairs for the intensity distribution in the same frame)
and order ≥ 2 per axis. A 1/e² intensity radius is twice sigma.
This is a passive probe. Heating still comes from the supplied thermal
case. through_fraction integrates the incident distribution over the
rectangular reference aperture. It excludes reflection and absorption.
clipped_fraction is its complement to floating precision. Extremely small
tails can round away. The analytical truncated centroid is centroid_m.
A tensor Gauss rule in conditional cumulative probability coordinates gives
order² rays, with normalized conditional_weights and centroid_error_m
(sampled minus analytical). An unresolved aperture raises an error.
Vary order to check other moments and the readout. The method omits
diffraction and vignette changes due to motion.

For the synthetic 10 mm square window centered on (5,5) mm and a probe
centered on (9,5) mm with σ=(2,1) mm, 69.1459% enters the aperture.
The incident mean x shifts to 7.98172 mm after clipping. From order 2 to
16 the centroid error falls from 78.98 to 1.25 µm. Piston changes from
128.971 to 127.728 nm while a linear path gradient gives 16 µrad throughout.

取 xy_m=null，省略 weights。gaussian 给出同坐标系光强中心与标准差 xy 二元组、
每轴求积阶数 order ≥ 2。光强 1/e² 半径为两倍标准差。探测光不参与热源计算。
through_fraction 只计几何口径内功率比例，不含反射吸收；极小尾部可能被舍入。
对截断累积分布求积，给出归一化条件权重、解析形心及采样减解析形心偏差。
窗口 10 mm 见方，探测中心 (9,5) mm、标准差 (2,1) mm 时进入 69.1459%，
通过形心 x 为 7.98172 mm。2 至 16 阶，形心偏差从 78.98 降至 1.25 µm，
活塞从 128.971 变为 127.728 nm，线性光程斜率对应角度始终为 16 µrad。
其余读数需独立检验求积误差。未计衍射和运动造成的遮挡变化。

## Surveyed optical paths · 测点光程核对

```sh
python benchmarks/window_survey.py | os-physics --analysis window_survey - --fields datum,raw_chi_square,chi_square,dof,residual_sigma_m
```

Supply window (transmission case with xy_m null and no aperture or weights),
matching frame and vacuum wavelength_m, source, kind synthetic or measured,
and csv_text with header `id,x_m,y_m,change_m,sigma_m`. Rows locate the
samples. Use signed unwrapped single-pass path changes in metres relative
to the same stress-free reference as the model and independent positive
one-standard-deviation errors. Include acquisition and calibration details
in source. Keep private observations local. The reader cannot authenticate
the stated source or infer missing phase cycles.

Each optional shared_m entry gives the signed shift in metres for a
one-standard-deviation perturbation, by ID. Modes are independent. Sum
their outer products and the diagonal independent variances. The raw
difference is observed minus final predicted. Use remove none (default),
piston or plane to choose which datum terms to subtract by generalized
least squares. Plane gradients are path slopes before any ambient-index
conversion. Datum covariance follows piston at the arithmetic xy center,
then x and y slopes if selected. Chi-square uses the full covariance.
The residual uncertainties are marginal after fitting, so do not sum
independently normalized residuals. RMS is unweighted. Coordinates and
the prediction are treated as exact. Removing a datum also removes physical
errors in that subspace. Inspect raw errors before drawing conclusions.
The dense covariance calculation is intended for sparse point surveys.

Four synthetic readings with 1 nm independent noise scale and 3 nm shared
offset recover 50 nm piston and gradients (2, −4) × 10⁻⁶. Piston variance
is 9.25 nm². A ±1 nm saddle remains, giving χ²=4 for one residual degree
of freedom. No random noise or laboratory data were used.

window 为 xy_m=null、无权重和光斑设置的透射工况。指定相同坐标系、真空波长、
来源、合成或实测类别。CSV 各行按上方表头给测点编号、坐标、相对同一无应力基准的
有符号解包裹单程光程变化、独立标准差，均用米。shared_m 按编号给各独立共同扰动
一个标准差产生的带符号偏移。完整协方差为独立方差对角阵与各偏移向量外积之和。
原差值为观测减末态预测。remove 可保留原差、去活塞或用广义最小二乘去平面。
协方差顺序为坐标算术中心活塞和可选 x、y 光程斜率。残差标准差为拟合后边际值，
不可独立累加求卡方。RMS 不加权。忽略坐标和预测误差，稠密矩阵适用于少量测点。
去平面也会丢掉对应物理误差，须核对原差。四点合成例恢复 50 nm 活塞和
(2,−4)×10⁻⁶ 斜率，活塞方差 9.25 nm²，剩余 ±1 nm 鞍形，卡方 4、自由度 1。
无实测，不补未知整周。

### Large common references / 大共模偏移

A shared mode with **exactly** the same signed response at every point
adds variance only to the piston when fitting a piston or plane. The
solver removes those modes before factoring the remaining covariance,
then adds their variance to the fitted piston. For the raw statistic,
only the whitened constant direction has increased variance. Without
datum removal, the common variance remains in the point uncertainties.
A nonuniform response still uses its full signed vector.

In the four-point synthetic survey, even a 0.1 m common standard
deviation should leave the 0.5 nm residual standard deviations and
χ² ≈ 4 unchanged after plane removal. Forming the full covariance
first previously gave spurious zeros on one installation. This
stress test is not an instrument uncertainty specification.

各点响应严格相等的共模只增加拟合常数项的方差。先去掉这些模式再分解
其余协方差，最后把方差加回常数项。原始统计量中只需调整白化后的常数
方向。不扣基准时各测点不确定度仍包含共模。非均匀模式保留有符号响应。
四点算例把共模标准差放大到 0.1 m，扣平面后仍应得到 0.5 nm 的残差
标准差和约 4 的 χ²。直接形成全协方差曾给出虚假零值。此为数值压力测试。

### Signed reference modes / 有符号标定模式

For a nonuniform shared component above ε⁻¹ᐟ⁴ times the smallest
independent standard deviation, where ε is double precision machine
epsilon, the solver switches arithmetic. Squaring that ratio can cost
more than half the available digits. It retains every signed component
and applies the covariance inverse in independent-noise units with an
extended-precision Woodbury calculation. The dense solve scales cubically
in the number of shared modes. Use this for sparse surveys. Rank checks
still apply. The switch changes neither acceptance criteria nor physical
inputs. It does not guarantee accuracy for every ill-conditioned design.

In the synthetic square, ±0.1 m proportional to centered x belongs wholly
to the plane. After removing that plane, χ² stays near 4 and each residual
standard deviation is 0.5 nm. An additional independent ±2 nm saddle
survives the fit. It changes χ² to 4/17 and the standard deviation to
√4.25 nm.

非均匀模式幅值超过最小独立标准差的 ε⁻¹ᐟ⁴ 倍时，平方后可能损失双精度
一半以上有效位。此时保留各项符号，在独立噪声单位下用高精度 Woodbury
公式计算。稠密求解成本随共享模式数的三次方增长，适合稀疏测点。仍检查秩，
不变更物理输入和验收准则，不能保证任意病态布局准确。方形四点按中心化 x
变化的 ±0.1 m 模式属于拟合平面，扣除后 χ² 约 4，残差标准差 0.5 nm。
再加入独立的 ±2 nm 鞍形模式，χ² 变为 4/17，残差标准差为 √4.25 nm。

### Unequal independent errors / 不等精度测点

For a fitted datum, the same extended precision applies when independent
standard deviations span more than ε⁻¹ᐟ⁴ or a computed residual variance
falls below √ε times its pre-fit variance excluding common piston.
In the square, write D for the diagonal of independent variances.
With only common calibration, the alternating corner contrast cancels
the plane and the common term. Each residual standard deviation equals
Dᵢ / √ΣD. At 10⁻¹⁷ m on NW and 1 nm elsewhere the NW result is
5.7735 × 10⁻²⁶ m. This synthetic stress test concerns arithmetic after
prediction. Subtracting the prediction can itself lose precision.

拟合基准时，若独立标准差之比超过 ε⁻¹ᐟ⁴，或计算的残差方差低于
扣除共模后拟合前方差的 √ε 倍，也改用高精度。方形四点只有共模标定时，
交错符号的角点组合抵消平面及共模，残差标准差为各自独立方差除以
独立方差和的平方根。NW 为 10⁻¹⁷ m、其余为 1 nm 时，NW 结果
5.7735 × 10⁻²⁶ m。仅为预测后的合成算术对照，减去预测值时仍可能损失精度。

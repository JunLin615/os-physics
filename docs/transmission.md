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
stress-optic response, bending of rays, diffraction, absorption feedback,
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
未计应力光学、光线弯曲、衍射、吸收反馈、多次反射或高阶交叉项。边界点仅作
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

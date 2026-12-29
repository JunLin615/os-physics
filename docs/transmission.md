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

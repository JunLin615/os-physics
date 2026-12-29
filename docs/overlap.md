# Nonmatching planar surfaces / 非匹配共面网格

```sh
os-physics examples/overlap.json --fields area_m2,b/moment_Nm,b/power_W,balance_W,balance_Nm
python -m unittest discover -s tests -p test_overlap.py
```

Pass the [example](../examples/overlap.json) to `os_physics.solve`.
Supply two compact triangle patches a and b in one right-handed xyz frame
(m). Orient triangles outward on both bodies, with opposite normals.
All vertices must lie within tolerance_m of a's first face plane (default
10⁻¹⁰ m). Areas are projected onto that plane. The solver rejects inconsistent
winding, poor triangle conditioning above 10⁸ and detected positive-area
overlap within either mesh above 10⁻¹¹ of the smaller triangle. Use separate
calls for different planes. Validate mesh topology and frame registration
upstream. Tiny geometric features and distant origins require care.

At a's nodes give the vector traction_Pa on b, and signed flux_W_m2
from a to b. Omitted fields default to zero. Alternatively replace the
flux with contact containing a_K, b_K at respective nodes and one constant
nonnegative h_W_m2K. The local flux is h(Ta−Tb). These are prescribed
fields. No contact search under deformation, pressure law, thermal equilibrium
or friction history is solved here.

The common footprint is clipped by triangle half-planes. Every resulting
subtriangle uses a quadratic-exact three-point rule to integrate products of
linear shapes and linear exchange density. Each side receives consistent
nodal loads_N and power_W, opposite signs at the same quadrature points.
Set samples=true to return subtriangles with a_face and b_face indices,
three barycentric rows per side and one weight_m2 **per row**.
Use the input triangles to recover the corresponding node indices.

Check per-face covered_fraction on **both** sides. By default any face
missing more than coverage_tolerance (relative, default 10⁻¹⁰) aborts.
Set require_full=false to inspect partial coverage. Only common area
contributes. No missing load is redistributed. On a, uncovered_force_N
and uncovered_W describe prescribed exchange outside b. The corresponding
bounds integrate interpolated nodal magnitudes to detect sign cancellation.
Uncovered contact heat is undefined without b's temperature. balance_N,
balance_W and balance_Nm sum the two sides of the common area only.
Moments use original node positions about the common origin, so slightly
offset surfaces can show a residual couple. Inspect plane_error_m too.

Synthetic check on a 10 mm square with different triangulations. A linear
z traction from 0 to 60 kPa along x gives 3 N at (6⅔, 5) mm, hence
(0.015, −0.020, 0) N m. Mean temperature difference 12.5 K at
1000 W/(m² K) yields 1.25 W. Tests translate and rotate the square, check
the two nodal power vectors under side reversal and cover partial overlap.

## 中文

两侧三角面片 a、b 用同一右手坐标系和米制紧凑节点表，均按外法向绕序，
两侧法向相反。投影到 a 的首个三角形平面，检查全部节点离面偏差、绕序、
三角形病态及同侧重叠。不同平面分开调用，预先核对坐标注册与拓扑。极细特征
和远原点可能造成精度损失。a 侧逐节点指定施于 b 的面力向量 Pa 和从 a 到 b
的热流密度 W/m²，默认零。热流亦可由两侧节点绝对温度与常数面热导系数给出。
只传递给定场，未求解变形后的搜索、接触压强、热平衡或摩擦历史。

逐对裁剪相交三角形，以三点二次精确积分计算两侧节点力和功率。同一点的
交换量符号相反。samples=true 返回每个子三角形对应的两侧面编号、各三行
重心坐标及每行面积权重。默认任一面漏覆比例超过 coverage_tolerance 就报错。
require_full=false 可检查局部覆盖，未覆盖处不补偿。检查双方逐面覆盖率，
a 侧另报漏覆的给定合力、功率及按节点模长积分的上界，以识别正负抵消。
对侧缺温度时不外推接触传热。守恒差只计公共区域，绕原点力矩使用原节点，
微小离面偏差仍可能产生力偶。合成例方形边长 10 mm，线性载荷给出 3 N 和
(0.015, −0.020, 0) N m，平均温差 12.5 K 对应 1.25 W，无实测数据。

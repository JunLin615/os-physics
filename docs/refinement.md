# A stress-free thermal gradient / 无应力温度梯度

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/gradient.py` after installation.
A 10 mm synthetic cube receives 1 W uniformly on +z, integrated by triangle
centroids. The opposite face is held at 300 K. For k = 10 W/(m K), the rise
is g z with g = 1000 K/m. The exact displacement is

    u = α g [xz, yz, (z² − x² − y²)/2]

Its symmetric gradient equals α g z times the identity. Thus every stress
component vanishes. Normal symmetry at x = 0 and y = 0 plus one z constraint
at the origin remove rigid modes without obstructing this solution.

| Tetrahedra | Max temperature error K | Nodal vector RMS error µm | RMS stress tensor norm MPa |
| ---: | ---: | ---: | ---: |
| 6 | 5.7e-14 | 1.22 | 4.37 |
| 48 | 1.2e-13 | 0.408 | 3.47 |
| 384 | 1.2e-12 | 0.114 | 1.99 |

Values from linear elements on a15dbe7. RMS stress uses the Frobenius norm
of each cell centroid tensor. Equal cell volumes here. Temperature accuracy
alone cannot validate stress. At 384 cells the residual numerical stress
still approaches 2 MPa. Check refinement against the specific load and target.

合成的 10 mm 立方体顶面均匀吸收 1 W，底面恒温，侧面绝热。解析位移的
对称梯度等于各向同性自由热应变，真实应力为零。两对称面限制法向位移，
原点限制 z 向。线性单元能精确表示线性温度，不能精确表示二次位移。
384 个单元时单元中心应力张量范数的均方根仍接近 2 MPa。应按工程目标
单独核查应力收敛。上表为数值对照，未使用实测数据。

## Quadratic mechanics / 二次位移

Set order to 2 inside structure, or run `os-physics examples/solid_gradient.json`
for a single tetrahedron. The last benchmark row uses 48 cells and shared
mid-edge degrees of freedom. With the same linear temperature field the
quadratic solution reduces nodal RMS error to 1.3e-20 m and centroid stress
RMS to 4.6e-8 Pa in this polynomial test. This exactness does not generalize
to arbitrary heating. See [constraints](solid.md).

同一线性温度场下，48 个二次单元将节点位移均方根误差降至约 1.3e-20 m，
中心应力均方根降至约 4.6e-8 Pa。该多项式解恰好能被表示，任意载荷仍需加密复核。

For a separately resolved spatial and temporal error budget see the
[nonuniform heater / 非均匀热源的空间与时间误差](nonuniform.md).

## Patterned surface heating / 非均匀表面加热

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/patterned_face.py
python -c 'import json; from benchmarks.patterned_face import heated_cube; print(json.dumps(heated_cube(4)))' | python -m os_physics - --fields balance_W,projection/mapped_W
```

Take the 10 mm cube above with the same α, k and bottom temperature. Use
normal rollers at x=0, y=0 and z=0, all other displacement components free.
Heat the top with inward flux Q(1 + 0.8 cos(wx)), Q = 10⁴ W/m², w = π/L.
Side walls are insulated. For each equal-area top triangle use the three
permutations of barycentric (2/3,1/6,1/6), with a third of the area each.
Pass integrated watts at bench-frame locations in metres. Reflection about
x=L/2 cancels the cosine in the total load, giving 1 W without rescaling.
The harmonic temperature rise satisfies all four side conditions and the
specified bottom temperature and top derivative,

    ΔT = Q/k [z + 0.8 cos(wx) sinh(wz)/(w cosh(wL))].

Three independent virtual fields (x,0,0), (0,y,0), (0,0,z) are admissible.
No mechanical work is applied, so each volume-average normal stress vanishes.
With homogeneous isotropic elasticity, mean vertical strain equals α times
volume-average ΔT. Integrating through thickness from the supported bottom
gives area-mean top displacement α Q L²/(2k) = 1 µm. Compute it by triangle
integration of the linear field. Separately fit a rigid motion at the same
nine top sites (x,y independently 0, L/2 or L), then take the range of the
remaining local z displacement.

| Tetrahedra / 四面体 | Nodal RMS error / 温度均方根误差 K | Max error / 最大温差 K | Mean growth error / 平均伸长误差 nm | Nine-site residual PV / 九点残余峰谷值 nm |
|---:|---:|---:|---:|---:|
| 48 | 0.3350 | 0.9790 | −14.92 | 263.8 |
| 384 | 0.0927 | 0.4276 | −4.69 | 371.9 |
| 3072 | 0.0214 | 0.1470 | −1.28 | 432.7 |

All power samples mapped, with balance below 10⁻⁹ W. These synthetic
comparisons include load quadrature error. The nine-site range still
changes by 61 nm on the last refinement and has no independent reference
here. Neither full-aperture shape accuracy nor hardware performance follows.

沿用上面的合成立方体、材料热参数和底面恒温。三个坐标零面只限制法向
位移，其余自由。侧面绝热，顶面向内热流密度为 Q(1 + 0.8 cos(wx))，
Q = 10⁴ W/m²，w = π/L。各等面积三角形用重心坐标 (2/3,1/6,1/6)
的三种排列，每点取三分之一面积，以 bench 系米制坐标传入积分瓦数。
关于 x=L/2 对称抵消余弦项，共 1 W，全覆盖，收支差小于 10⁻⁹ W。
上式满足稳态导热方程和边界条件，温度误差包含面载积分误差。

沿各轴单独均匀拉伸的三个虚位移均满足约束，外力虚功为零，因此三个
法向应力的体平均各为零。均质各向同性材料的平均竖向应变等于膨胀系数
乘体平均温升。底面竖向位移为零，得顶面平均伸长 1 µm，用三角形积分
核对。另在顶面横纵坐标各取 0、L/2、L 的固定九点扣除刚体运动，
取残余 z 向峰谷值。最后一次加密仍变化约 61 nm，该指标尚无独立真值。
此处不能推断全口径面形精度或样机性能。

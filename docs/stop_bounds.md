# Quadratic stop face / 二次限位面

```sh
os-physics examples/stop_bounds.json --fields active_area_m2,compression_N,energy_J
```

[Example](../examples/stop_bounds.json) · [Moving fixture](fixture_layer_split.md#initial-cut-integration--初始裁切积分) · [Solid](solid.md)

Use `kind: stop_bounds` or call `os_physics.stop_bounds.solve` for a
single flat triangle with straight sides and known reference area
`area_m2`. Supply signed normal penetration in metres at vertices 0,
1, 2, then edge midpoints 01, 12, 20. For a stationary plane use normal
displacement **toward** the stop minus the initial gap. Pressure is
`stiffness_N_m3` times positive penetration. No force balance, slip,
change of normal or deformed area is computed.

Each scalar result gives lower and upper integration estimates. Area
counts strictly positive penetration. Compression is a positive force
magnitude. Energy integrates half the spring density times squared
positive penetration. For any six-vector v the true tangent quadratic
form lies between vᵀ lower v and vᵀ upper v from `tangent_N_m`.
Entries need not be ordered. With six exact zero penetrations the
entire face is at the kink and there is no unique two-sided tangent.

Increase `depth` (default 4) to bisect each mixed triangle's sides
again. Bernstein coefficients screen fully active or open regions.
On remaining pieces, shift the linear vertex interpolant by bounds on
the quadratic defect and clip. Integrate the quadratic shape products
on these two polygons. The lower cut omits at most the intervening
strip, where penetration is bounded by twice the defect allowance.
The estimates assume the specified P2 field and exclude roundoff,
measurement and interpolation errors.

For the synthetic right triangle use local coordinates x,y in units of
10 mm. Penetration in µm is 0.01 − (x−0.3)² − (y−0.3)². All six nodes
are open but an interior disk is active. Radial integration gives
π mm², 5π mN and π/6 × 10⁻¹⁰ J. At depth 7 the force interval is
15.7073–15.7095 mN (rounded outward).

用 `kind: stop_bounds` 或 `os_physics.stop_bounds.solve` 计算一个
直边平三角形。给出参考面积 `area_m2` 及以米为单位的有符号法向穿透，
按顶点 0、1、2，再边中点 01、12、20 排列。固定平面时用朝向限位的
法向位移减初始间隙。压力等于 `stiffness_N_m3` 乘穿透正部。不求解力
平衡、滑移、法向变化或变形后面积。

标量结果依次为积分下、上界。面积只计严格正穿透，压力合力报正值。
储能对弹簧刚度密度乘穿透正部平方的一半积分。`tangent_N_m` 中对
任意六维向量 v，真实切线二次型位于 vᵀ lower v 与 vᵀ upper v 之间，
矩阵元素不一定逐项有序。六点穿透全零时整个面处于折点，双侧切线
不唯一。

加大 `depth`（默认 4）以继续对混合三角形各边二分。以伯恩斯坦系数
筛出全闭或全开区域，对其余区域按二次偏差界平移顶点线性插值后
裁切，在两个多边形上积分二次形函数乘积。下裁切遗漏区域位于两者间
的窄带内，穿透至多为两倍偏差界。估计针对给定 P2 场，不含舍入、
测量及插值误差。

合成直角三角形局部坐标 x、y 以 10 mm 为单位，穿透为
0.01 − (x−0.3)² − (y−0.3)² µm。六点全开而内部圆盘接触。径向积分
得 π mm²、5π mN 和 π/6 × 10⁻¹⁰ J。深度 7 合力区间向外取整为
15.7073–15.7095 mN。

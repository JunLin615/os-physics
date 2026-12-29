# Relative motion over irregular footprints / 不规则测区的相对运动

    os-physics --analysis patch_motion studies/patch_motion.json --fields relative

Use a planar P1 surface and two independently triangulated footprints
with opposite winding to the surface, in one right-handed xyz frame.
Supply displacements in m by time, node and component. The [overlap](overlap.md)
rule integrates the squared error of a uniform small rigid fit exactly on
each clipped triangle. Inspect coverage per face, coplanarity discrepancy
(default tolerance 1e−10 m), rotation condition number and residual vector
RMS. Missing area beyond the overlap tolerance (1e−10 of any face) or
unresolved rotation leaves relative motion null.

Translations refer to area centroids. Subtract the reference translation
and its rotation crossed with the centroid separation at each sample.
Window statistics integrate the linear interpolant componentwise.
In the synthetic example z slopes at the end are 2 and 8 nm/m. The
additional 6 nm/m acts over 1/3 m from the hinge to the sensor centroid,
giving 2 nm relative motion and −6 nrad about y. A linear ramp halves both
means. No finite rotations, curved surfaces or temporal reconstruction
above the sampled bandwidth are assumed.

在同一右手系给出平面一次三角网格和两个独立剖分的测区，测区绕序与原面相反。
位移按时间、节点、xyz 分量排列，单位 m。按均匀面积拟合小刚体运动，检查逐面覆盖、
共面误差、转动条件数和残余位移向量均方根。任一面漏覆比例超过 1e−10 或转动
无法分辨时相对量置空。逐时扣除基准质心平移与基准转角叉乘两质心间距，再分量
积分时间线性插值。合成折面末时刻附加斜率 6 nm/m，测区质心距折线 1/3 m，
相对 z 位移 2 nm，绕 y 转角 −6 nrad，全窗均值各减半。未模拟大转角、曲面或带外波形。

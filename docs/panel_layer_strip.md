# Strip depth at fixed physical thickness / 固定物理厚度的测温条带

```sh
export OPENBLAS_NUM_THREADS=1
for n in 16 32 64; do
  python -m benchmarks.panel_layer_strip --nx "$n" --cells "$((n/16))"
done
python -m benchmarks.panel_layer_strip --emit | os-physics - --fields grid_probes/strip
```

The synthetic 10 mm cube starts at 300 K. Clamp x=0, insulate the other
faces except for a signed flux 2e6(y−0.005) W/m² at x=L (y in m).
Read y/L=0.55–0.95 across all z at 10, 55 and 100 ms during heating.
Each uniform outer layer of thickness fL multiplies axial mode j by
sinc((j+½)f), normalized with π. Use the odd cosine coefficients for
the smooth lateral ramp. Bound each omitted axial sinc by
1/(πf(j+½)), then integrate the convex inverse power over midpoint
cells. Bound the lateral remainder by the absolute steady surface sum.
Radii cover series truncation only.

合成算例采用 10 mm 立方体，初温和 x=0 恒温均为 300 K。其余面绝热，
仅在 x=L 加面热流 2e6(y−0.005) W/m²，y 以米计。条带覆盖 y/L 的
0.55–0.95 和整个 z，加热中取 10、55、100 ms。对每层厚度 fL，
轴向半整数模态乘归一化 sinc((j+½)f)。横向用线性载荷的奇次余弦系数。
轴向尾项各 sinc 用 1/(πf(j+½)) 控制，再将凸函数按中点积分放大。
横向用稳态表面绝对和控制。半径只含级数截断。

At 100 ms the surface rise is 0.556193 K. Averaging the sensor over
625 µm gives 0.418576 K. Spreading the source too gives 0.384473 K.
With 20 lateral steps the box series gives 0.384056 ± 0.000303 K.
Grid rises of 0.414151, 0.391955 and 0.386249 K approach this interval.
All three exceed the series enclosure. Holding cells=1 instead changes both
physical layers as the mesh changes. No sensor inertia or calibration data.

100 ms 表面温升为 0.556193 K。仅探头铺至 625 µm 得 0.418576 K，
热源也铺开后为 0.384473 K。横向改为 20 级阶梯，盒级数为
0.384056 ± 0.000303 K。网格值 0.414151、0.391955、0.386249 K
逐渐接近该区间，三次均高于级数区间。若始终只占一格，两层实际厚度
均随网格改变。未计探头惯性，无实测标定。

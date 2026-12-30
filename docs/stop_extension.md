# Independent end extension / 独立端面热胀

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_extension --axial 3 --steps 64 --gap-nm 428
python -m benchmarks.stop_extension --axial 3 --steps 64 --shape 2 2 --depth 1
PYTHONPATH=.:tests python -Werror -m unittest test_stop_extension
```

This synthetic coupon has only axial free strain varying along x.
Its primitive is a stress-free displacement compatible with the supports.
All points on the stop plane move by the same integral. Superpose that
motion on the discrete 0.5 N traction and elastic contact response by
scaling a uniform expansion load. This equivalence holds for the end
plane only. It does not recover interior stress.

For normalized x coordinate u the rise is t − 20p u(1−u) plus odd sine
terms with coefficients c. The initial p and c are zero, later p is one.
Interpolate all coefficients between saves. The integrals of sin(k u)
and u(1−u) sin(k u) are 2/k and 4/k³ for odd multiples k of π.
Orthogonality gives the mean square of the sine sum as half the squared
coefficient norm. Integrate 17.5 T − 2 T² in microstrain before converting
to displacement. Compare extension and [volume](stop_volume.md) at the
same gap. Keep [time interpolation](stop_chord.md), series truncation,
contact sampling and mechanical mesh errors separate.

合成杆仅沿轴向自由膨胀，应变只随轴坐标变化，积分位移满足约束且无应力。
整个限位端面具有相同热位移，可按积分应变缩放均匀膨胀载荷，叠加到
离散的 0.5 N 面力和弹性接触响应上。端面等效不适用于内部应力。
将温升写为常数、抛物线和奇次正弦之和。初值各系数置零，保存时刻间
线性插值。利用正弦正交性分别积分温升和平方，得到平均热应变。

64 步、轴向三格、横向各一格、428 nm 间隙，volume 临界值约 429.081 nm，
extension 约 425.033 nm，判定相反。横向各两格且接触细分一级时分别为
428.943 和 425.321 nm。两组均固定时间插值，不能作为连续域验收。
At 64 steps with three axial cells the volume and extension predictions
straddle 428 nm for both commands. The mechanical response remains discrete.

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

### Contact missed at a common extension / 相同端移下的漏检

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_extension_face --gap-nm 425.08
python -m benchmarks.stop_extension_face --gap-nm 425.08 --emit | os-physics - --fields stop_resultants/0/normal_force_N
python -m benchmarks.stop_extension_face --axial 6 --transverse 4 --gap-nm 428
```

Find an interior local maximum of the 128-mode extension between 5 and
9 s, near 7.03133 s. The 706.576 nm extension corresponds to a uniform
rise of 3.160 K on the lower root of the strain law. Use it only for end
motion and stop equilibrium. The normal is (3,4,0)/5. The free P1
projection reaches 425.10148 nm at a vertex on the 3×1×1 mesh. At
425.08 nm gap both 12 and 48 samples miss the loaded corner. Clipping
the affine projection on every triangle and rebalancing gives 11.677 µN
compression (negative normal force). At 428 nm the 6×4×4 mesh is
detached for all three rules at this instant. With gap 425 nm and
4×4 transverse cells the clipped force changes from 18.93 to 32.52 to
37.80 mN for 3, 6 and 12 axial cells. The synthetic test isolates contact
sampling at fixed displacement. It cannot certify continuum engagement,
a global peak, interior stress or thermal feedback.

在 5 至 9 秒间搜索 128 模态热胀的局部峰，约在 7.03133 秒。端移
706.576 nm 对应热应变定律较小根的均匀温升 3.160 K，仅用于端面运动
与接触平衡。法向为 (3,4,0)/5。3×1×1 网格自由投影在顶点达到
425.10148 nm。间隙 425.08 nm 时，12 和 48 个采样点均漏掉受力角区。
逐三角形裁切一次投影并重平衡得压缩力 11.677 微牛，法向力为负。
间隙 428 nm 时，6×4×4 网格三种积分均脱离。改为 425 nm 并固定横截面
4×4 格，轴向 3、6、12 格的裁切压力合力为 18.93、32.52、37.80 毫牛。
合成算例仅分离固定端移下的采样影响，不能判定连续域接触、全局峰、
内部应力或热反馈。

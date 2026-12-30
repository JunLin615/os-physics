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

### Duration without sampling time / 连续时间接触时长

```sh
python -m benchmarks.stop_duration
python -m benchmarks.stop_duration --transverse 2
```

Restrict attention to 6–8 s, the 128-mode temperature and the same end
equivalence. A detached solution with no positive excess satisfies the
unilateral law. Otherwise zero force is impossible, since it would
recover that same detached solution. For clipping, strict excess at
one P1 vertex implies positive area by continuity. For sampling, test
only the integration points. Neither argument locates the loaded patch
after rebalancing.

Let S_j be the sum of the positive sine coefficients at 6 s times
their decay rates to power j. For rise T in K, 1−S₀ ≤ T ≤ 8+S₀,
T′ ≥ 1−S₁ > 0 and |T″| ≤ S₂. The strain curvature in microstrain/s²
is (17.5−4T)T″−4(T′)². Bounding this expression above gives negative
axial acceleration throughout. Bracket the unique maximum and solve
on its two sides. These floating calculations exclude series truncation
error and roundoff near tangency. Endpoints refer only to the stated
window. No finite force threshold is applied.

At 425.08 nm, clipping predicts positive force from 6.995929 to
7.066676 s (70.747 ms). Sample depths 0, 1 and 2 give 0, 0 and
32.101 ms. With two cells per transverse axis the clipped duration
becomes 253.009 ms. Mechanical convergence remains open.

仅考察 6 至 8 秒、128 模态温场及上述端面等效。自由解无正超量时
满足单边条件。若有正超量，零力将使位移恢复为同一自由解，自相矛盾。
一次面顶点严格为正时，连续性保证受压面积非零。采样模型只检查积分点。
这不提供重平衡后的受力区域。用 6 秒各正弦系数乘衰减率的 j 次幂再
求和得 S_j，按上式限制温升和前两阶导数，得到全段严格负的轴向加速度
上界，分别在唯一峰两侧求根。浮点结果不含级数截断及近切舍入误差。
仅判定正力，未施加测力门槛。间隙 425.08 nm 时裁切得 70.747 毫秒，
采样细分 0、1、2 级分别得零、零、32.101 毫秒。横向各两格时裁切
变为 253.009 毫秒，力学网格仍未收敛。

# Independent continuation times / 独立选择后续步长

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_adaptive`.
Keep the [implicit prefix and candidate root](shoe_rejections.md) through
each attempted endpoint. Restart DOP853 separately from each root to 1 s.
It chooses its own steps. The suffix has continuous temperature T (K),
outgoing heat rate 0.01 F(T−320) W and force F = a max(T−305, 0) N,
where a = 0.4e−6/(1/5e8 + 1/3.5e8) N/K. When engaged the capacity is
C(T) = 2 − 0.4e−6 a T J/K due to stress feedback.
For 305 < u ≤ v < 320 check elapsed time and outgoing heat from u to v by

    dt = [C(305) log((v−305)/(u−305)) − C(320) log((320−v)/(320−u))]/(0.15 a)
    Q = −(v−u) C((u+v)/2)

| First half-second root / 首半秒根 (K) | Final / 末温 (K) | Total / 总热量 (J) | Fixed partition minus adaptive / 固定步点减自适应 (K) |
|---:|---:|---:|---:|
| 300 | 300 | 0 | 0 |
| 308.83568 | 318.26775 | −36.39961 | −0.74378 |
| 311.33179 | 319.13226 | −38.11976 | −0.84472 |

For the two heated tails the elapsed time residuals were below 6 ps at
relative tolerance 1e−10 and 3 ns at 1e−7. Log ratios lose accuracy near
equilibria. The synthetic uniform bar remains detached from 300 K when
integrated continuously throughout. Restarting from a discrete root changes
the initial condition. These alternatives do not establish physical
multistability. No measurements were used.

运行上方命令，保留每个隐式试算终点前的已选历史和该步候选根，各自从该根以
DOP853 自适应续至 1 秒。等温合成杆闭合时计入应力反馈，上式用分离变量及
热容积分核查时间与流出热量，平衡点附近对数比可能损失精度。首半秒两升温根
后续时间残差在相对容差 1e−10 和 1e−7 下分别小于 6 皮秒和 3 纳秒。
从 300 K 全程连续积分保持脱开，从离散根重启改变了初值，不说明物理多稳态。
未实测。

`adaptive.heat_J` covers only the suffix. `total_heat_J` includes the
prefix and attempted step, and is omitted if the selected history fails
(two iterations in the last run). 后续热量不含前缀和试算步，总热量包含二者，
末例限两次迭代导致已选历史失败，不报总量。

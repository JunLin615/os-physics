# Pressure guesses inside a bath / 浴内子步试压

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_tree` after local
installation. Each line describes one synthetic study. At every substep
restart each solved parent twice, with 0 and 50 MPa initial guesses.
Carry temperature and reconstruct elastic stress. There is no preload
change or frictional memory. Keep even nearly identical paths separate.

安装后从仓库根目录运行上方命令，每行一组合成算例。每个已解父状态在下一
子步都尝试零与 50 MPa 两种迭代初压，继承温度并重建弹性应力，不变更预载，
无摩擦记忆。近似重合的路径也分别保留。

| Case / 工况 | Step / 步长 (s) | Complete paths / 完整路径 | Largest sibling temperature difference / 同父最大温差 (K) |
| --- | ---: | ---: | ---: |
| Uniform warm / 恒温暖浴 | 0.5 | 4 | 11.331788 |
| Uniform warm / 恒温暖浴 | 0.25 | 16 | 0 |
| Reversal / 换浴 | 0.25 | 16 | 2.17e−10 |

For the [uniform coupon](assembly.md#can-a-warm-shoe-close-its-own-gap--暖浴能自行闭合间隙吗)
with no background conduction, the detached continuous solution stays
at 300 K. After a detached first half second, trials 2 and 3 end at 300
and 311.331788 K. Both guesses miss the 308.835676 K intermediate root
from independent axial force and heat balance (`shoe_branches.roots`).
Starting hot on the numerical branch instead gives about 317.596812 K
at 1 s. No such split was seen with quarter steps.

均温试件脱开后无背景导热，连续解保持 300 K。前半秒脱开后，编号 2 和 3
的后半秒试算分别得到 300 和 311.331788 K。按独立轴向力与热量平衡还应有
308.835676 K 中间根，两种初值都漏掉了它。若第一步已落在高温数值分支，
末温约 317.596812 K。步长缩至四分之一秒时未见分叉。

For the [reversal](shoe_alignment.md) (2×2×1, 5.04 µm gap, 290 then
320 K), sibling signed pressures differ by at most 3.09e−5 Pa. Yet the
largest whole-face disagreement over 0.25–0.75 s is 38.253 mm² ms
against an independently assembled same-mesh DOP853 reference sampled
eight times per bath. Sampling and spatial errors remain.

换浴试件（2×2×1，间隙 5.04 µm，先 290 后 320 K）同父有符号压强差不超过
3.09e−5 Pa，但与独立组装的同网格 DOP853 参照（每浴八段）相比，
0.25–0.75 s 全接触面最大差异仍达 38.253 mm² ms。采样与空间误差仍在。

`explore` counts all attempted edges against `max_trials` before solving
(2 + 4 + 8 + 16 = 30 for four binary steps). Indices into `trials` start
at zero. Failed trials have no children. Sibling peaks compare endpoint
nodes, signed differences take second minus first, heat is positive to
the bath. SI units throughout. A finite seed tree cannot certify uniqueness.

`explore` 求解前按完整树核对 `max_trials` 预算（四步二叉共 30 次）。
`trials` 编号从零开始，失败节点保留且不再分叉。同父峰值取步末节点最大
绝对差，有符号差取后减前，向浴传热为正。输出采用国际单位。有限试压树
不能证明唯一性。

## Where does the missed root go? / 漏根如何延续？

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_continuation`.
In the uniform coupon only, let s and t be successive rises above 300 K,
and F(t) = 0.4e−6 max(t−5,0)/(1/5e8+1/3.5e8) in N. Balance in joules is

    2(t−s) − 4e−7 [300+(s+t)/2] [F(t)−F(s)] = 0.01 Δt F(t)(20−t).

Keep the open solution when admissible and solve the engaged quadratic in
t−5 for nondecreasing temperatures up to 320 K. Near a repeated root
the discriminant check raises an unresolved error. Two 0.5 s steps give
five scalar paths. The middle first root 308.835676 K leads to 316.745839 K.
Each P1 comparison restarts from the scalar predecessor and seeds the
endpoint pressure. At the first middle root P1 returns 300 K even with
that seed, missing 315.879 N. Its next independent restart agrees within
2e−9 K. Four 0.25 s steps retain only 300 K, consistent with zero heat
transfer across the initial gap. These roots concern implicit discretization.

仅限均温试样，s、t 为相邻时刻相对 300 K 的温升，F 为牛顿，方程各项为焦耳。
分离时保留可行的开离解，接触时解关于 t−5 的二次方程，限单调升温至 320 K，
近重根报未解。两个半秒步有五条标量路径，中间根 308.835676 K 延续到
316.745839 K。每步均用标量前态独立重启 P1，按终态压强初始化，第一步中间根
仍回到 300 K，少 315.879 N。下一步独立重启相差小于 2e−9 K。这条路径未由
P1 连续复现。四个四分之一秒步只剩 300 K，与初始间隙无传热一致。

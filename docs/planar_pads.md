# Planar guide brakes / 二维导轨静锁

Use the [stage motion](stage_stack.md) input with unilateral guide pads on a
horizontal travel axis. In Python set the following before calling
`solve(job)`, with one command per time knot. Use separate groups for
separately controlled pads. Each pad belongs to one group only.

在[位移台运动](stage_stack.md)的水平轴上使用单边支承，调用
`solve(job)` 前按以下方式设置。每个时刻填一个指令，独立控制的垫分组，
同一垫只能加入一个组。

```python
job["motion"]["pad_brakes"] = dict(bank=dict(
    stage="X", pads=["0", "1", "2", "3"], command=[1., .25, 0.],
    lock=dict(planar=True, static_mu=.4, kinetic_mu=.1)))
```

Both horizontal slip components vanish on each held pad. The static force
disk has radius command × static_mu × current normal force. With redundant
rows, solve the acceleration balance by SVD, then minimize the largest disk
utilization over the null space using SLSQP. This is one load-sharing
convention. Individual static reactions can be nonunique. Release an
overloaded disk and re-evaluate the others. During sliding, kinetic_mu replaces
static_mu and the force opposes local slip, regularized within the existing
1e−10 m/s capture speed. Breakaway and arrest appear once per switching pad.
At the exact static limit roundoff can change which pads release. Check both
sides of the limit. Use these groups separately from scalar locks and
standalone brake constraints. Each pad retains its elastic support.

静锁时垫的两个水平滑速都为零。静摩擦盘半径为指令乘以 static_mu 和当前
法向力。冗余约束先用奇异值分解求加速度平衡，再在零空间以 SLSQP 最小化
各盘利用率的最大值。此分配约定下逐垫静反力仍可能不唯一。释放超限盘后
重新平衡其余垫。滑动时改用 kinetic_mu，力与局部滑速反向，沿用
1e−10 m/s 捕获速度以内的正则化。释放与重新静锁按垫记录。恰达静摩擦极限
时舍入可能影响释放，应检查极限两侧。不可混用单向锁或独立制动约束。
垫的弹性支承仍然存在。

Read `motion.samples[i].pads.X["0"].lock` for `slip_xy_m_s`,
`friction_xy_N`, `static_N`, `kinetic_N`, `sticking`, `loss_W` and `loss_J`.
The group at `pad_brakes.bank` reports resultant force and moment about the
stage centre. Run `PYTHONPATH=.:tests python -m unittest test_pad_brakes.PlanarPads`.
In the synthetic yaw test, opposed 2 N drives 80 mm apart demand 0.16 N m.
Four pads at 80 mm radius under 10 N total normal force release at half
command (6.67 µs). The kinetic torque at quarter command is −0.02 N m.

上述逐垫输出给出滑速、摩擦力、静动限值、静锁和产热，组输出含合力和对台体
中心的力矩。合成偏航试验中，两股相反的 2 N 力间隔 80 mm，力矩 0.16 N m。
四垫半径 80 mm，总正压力 10 N，指令降至一半时释放（6.67 µs），降至
四分之一时动摩擦力矩为 −0.02 N m。

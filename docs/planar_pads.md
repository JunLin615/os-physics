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
sides of the limit. Combine with scalar pad locks on other pads. Keep separate from
standalone brake constraints. Each pad retains its elastic support.

静锁时垫的两个水平滑速都为零。静摩擦盘半径为指令乘以 static_mu 和当前
法向力。冗余约束先用奇异值分解求加速度平衡，再在零空间以 SLSQP 最小化
各盘利用率的最大值。此分配约定下逐垫静反力仍可能不唯一。释放超限盘后
重新平衡其余垫。滑动时改用 kinetic_mu，力与局部滑速反向，沿用
1e−10 m/s 捕获速度以内的正则化。释放与重新静锁按垫记录。恰达静摩擦极限
时舍入可能影响释放，应检查极限两侧。其他垫可用单向锁，不可混用独立制动约束。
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

## Mixed pad groups and corner lift / 混合静锁与角垫抬离

```python
job["motion"]["pad_brakes"] = dict(
    bank=dict(stage="X", pads=["1", "2"], command=[1., 1., 1.],
              lock=dict(planar=True, static_mu=.4, kinetic_mu=.1)),
    guided=dict(stage="X", pads=["0", "3"], command=[1., 1., 1.],
                lock=dict(static_mu=.4, kinetic_mu=.1)))
```

The minimax balance uses the absolute fraction of capacity for each scalar
line and the norm for each disk. It recomputes the split when a corner lifts.
A stalled SLSQP line search retries with a scaled objective and matching
tolerance. A failed balance still raises an error. Inspect the lock force
separately from the guide spring force.

Run `PYTHONPATH=.:tests python -m unittest test_pad_brakes.MixedPads`.
In this synthetic case, initial roll and pitch rates of 0.4 and ±0.3 rad/s
open pad 2 or 3 at 13.034 µs. The first lift agrees with free roll and pitch
of the four compressed springs. The three remaining pads sustain the 1 N drive
without net yaw torque. In a separate level run, a 2 N drive releases all
four when both commands decrease to half.

最小化最大利用率时，单向锁按力的绝对值与容量之比，二维锁按合力大小与容量
之比。角垫离开后重新分配。SLSQP 线搜索停滞时同步缩放目标和容差重试，
平衡未决仍报错。应分别查锁止力与导轨弹簧力。

上述合成测试中，初始滚转与俯仰角速度分别为 0.4 和 ±0.3 rad/s，垫 2 或
3 在 13.034 µs 脱离，时间与四弹簧均受压时的双轴自由振动解吻合。
余下三垫承受 1 N 驱动，净偏航力矩为零。另一个水平工况中，驱动为 2 N，
两组指令同时降至一半时四垫释放。

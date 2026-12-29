# Continuing rejected roots / 延续被拒绝的解支

Run `OPENBLAS_NUM_THREADS=1 python -m benchmarks.shoe_rejections`.
Use the [uniform synthetic bar](assembly.md#can-a-warm-shoe-close-its-own-gap--暖浴能自行闭合间隙吗)
with zero background conductance, initial 300 K, bath 320 K, two 0.5 s
steps and at most one bisection per step. The continuous solution stays
detached. The extra hot branches come from the implicit time discretization.

For previous and next rises y and x in K, let
F(x) = max(0, 0.4e−6 x − 2e−6)/(1/5e8 + 1/3.5e8) N. Independently solve

    Q = 0.01 Δt F(x) (x − 20)
    2 (x − y) + Q = 0.4e−6 [300 + (x + y)/2] [F(x) − F(y)]

Q is heat leaving the bar in J. The right side includes the change in
compressive stress. Test the detached root and solve the engaged quadratic
in 0 ≤ x ≤ 20. Pair each solved trial with its nearest root by temperature
and report signed trial minus root differences. Inspect these differences
before assigning branches. Numerical roots near coalescence need extra care.

Each attempt starts at the selected prefix. Keep its original span even
when rejected. Continue each scalar root on the accepted endpoints strictly
after that span, branching again where appropriate. Path heat excludes the
prefix. Total changes include it and subtract the selected history. There
is no new adaptive controller on the alternatives.

* With 15 then 0 MPa, spreads 1 µK and 0.1 mN, both half steps trigger
  `spread`. The four accepted quarters stay at 300 K and zero heat.
  At 0.5 s the unvisited middle root 308.83568 K and rejected hot root
  311.33179 K lead to 317.52397 and 318.28754 K at 1 s. Their cumulative
  heats are −34.91984 and −36.43919 J.
* With deliberately loose 30 K and 1500 N spreads the first trial is
  selected without splitting. Reversing seed order changes final temperature
  from 317.59681 to 300 K. The first cold root has three continuations.
* With only two iterations the failed start triggers `unresolved_start`.
  No complete partition or final total is reported.

合成等温杆初温 300 K，热浴 320 K，背景热导为零，连续解保持脱开。取两个半秒步，
每步最多二分一次。升温解由时间离散产生。上式中 y、x 是前后温升，F 为压紧力，
Q 为流出热量（焦耳），右端计入压应力变化。独立检查脱开根和温升 0 至 20 K
内闭合支二次方程的实根。按温度最近配对，查阅试算减根的温度、力、热量差，
重根附近需另行核实。

每次从已选前缀开始，保留原试算区间，对每个根沿该区间之后的已接受步点继续
分支，不重新自适应。路径热量不含前缀，总量差含前缀并减去选中历史。依次给
15、0 MPa 初猜，容差 1 微开及 0.1 毫牛时，两半秒步均因分歧被拒，四个四分之一
秒步保持 300 K、零热量。首步漏掉的中根和被拒热根分别延续至 317.52397、
318.28754 K，累计流出 −34.91984、−36.43919 焦耳。故意放宽到 30 K 和 1500 N
时直接取首支，颠倒初猜顺序使末温由 317.59681 变为 300 K。首步冷根有三种后续。
限两次迭代时初猜失败，保留未完成记录，不给末态总量。仅限本合成模型，未实测。

[Adaptive continuation from each candidate / 逐根自适应延续](shoe_adaptive.md)

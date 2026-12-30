# Two heated nodes / 双热节点

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.feedback_pair_turn --n 16 --dynamic
```

Synthetic 1 W normal-incidence heater from feedback_pair. For x-node
temperature t, x share f and absorbed power A(t,f), the origin temperature
is u=t−60 A(t,f). Solve the remaining heat balance and its centered t
derivative together. The unconstrained numerical search can extrapolate
during iterations. Count failed seeds and exclude candidates outside the
law. Recheck the neighbors by a separate transfer matrix. A 17 by 17
seed grid with 0.1 mK derivative step finds four candidate shares near
0.266726, 0.372504, 0.382017 and 0.634920. At the first minus 1e−7,
a 0.1 K sign scan misses roots near 310.10516 and 310.10918 K.
The dominant thermal rates have opposite signs. The optional 10 ms
DOP853 paths start with ±1 mK on all free nodes. No sign change in a
half window does not exclude roots. Neither search completeness nor
long-time attraction is established.

沿用 feedback_pair 合成 1 W 正入射。以 x 节点温度消去原点温度，
联立热平衡与其温度中心差分。无约束搜索中间可外推，报告失败种子及
定律域外候选数。17×17 初值，差分步长 0.1 mK，得到四个候选转折。
在首个分配比例减 1e−7 处，0.1 K 变号扫描遗漏相隔约 4 mK 的两个解。
独立传输矩阵复核，两解最大热增长率异号。可选所有自由节点同时扰动
±1 mK 后积分 10 ms。半窗无变号仍可能漏根，未证明完整性或长期吸引性。

# A brief change of layer / 短时换层

Use [front layers and swept partners](dyn127.md) as before. If the
standard probes see no hidden state, the search now tries relative depth
extrema. For each target retained at both ends, compare its vertices to
those of other possible targets on the same source face. Project the
difference onto the reference normal. For quadratic Bézier controls a,c,b
the interior turning fraction is (c−a)/((c−a)−(b−c)) when the two slopes
have opposite signs. Check the actual clipped partner, multiplicity and
loading at that time before shortening a trial.

This gives the depth turn for translation parallel to a fixed common
normal. With tilts it supplies candidates only. Each additional probe
reclips the patch. Dense competing layers can be costly. Multiple short
excursions, changing overlap and continuous motion of a boundary within an
unchanged partner set still need step refinement. Trial times do not
replace event brackets.

沿用多层扫掠入口。当常规探测未命中时，取首尾都在的目标，与同一源面可能
覆盖的其他目标逐顶点比较沿参考法线的深度差。二次曲线相邻控制差异号时，
在极值点复核实际裁剪后的伙伴、重数和受载状态，命中再缩步。沿固定公共法线
平移可直接得到深度转折，倾斜时仅作候选。逐点重裁剪，密集多层可能较慢。
多次短窗、覆盖变化和伙伴集合内连续移动的分界仍须加密。试算时刻不能代替
事件夹界。

~~~sh
# Outside the checkout with a noneditable install
export OPENBLAS_NUM_THREADS=1 PYTHONPATH="$ROOT/tests"
python -m unittest test_stage_depth_turns test_pulse_layers
python -c 'import json,test_stage_depth_turns as t;print(json.dumps(t.command()))' >turn.json
os-physics --analysis event_pulse turn.json --fields steps/0/events,steps/0/pieces/0/result/steps/0/stops/sweep_trials/0/witness_s
~~~

Synthetic 100 µs trial, 23.47 µm initial depth deficit. All 17 uniform
samples miss the excursion. The additional probe at 46.99239 µs finds it.
合成试步长 100 微秒，初始层差 23.47 微米，含两端 17 个等距点均漏检。
极值探测 46.99239 微秒命中，重算切入和退出夹界分别为 45.4206 至
45.4264 微秒和 48.5582 至 48.5647 微秒。

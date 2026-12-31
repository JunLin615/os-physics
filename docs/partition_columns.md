# Recede, resurface or replace / 退移、表面重置与实体替换

In partition_history, register a direction for each continuous skin on
the **next** advance after retreat or explicit rebuild.

```python
from os_physics import partition_contact
f = advance["follower"]
f.update(carry=True, history_axes={"bar":[0,0,-1]})
f["expected"] = partition_contact.registration(
    rebuilt, fixed=advance["fixed"], skins=f["skins"],
    loads_N=advance.get("loads_N"), cell_power_W=advance.get("cell_power_W"),
    identities=f.get("identities"), history_axes=f["history_axes"])
```

Use carry on the previous interval too. The axis points outward in the
undeformed material frame. Both skins must be single-valued graphs along
it. The caller asserts material continuity along each column regardless
of depth. Without an axis, only coincident, co-oriented facets match.
Review the indexed loads and supports before accepting registration.

For charted sources, skin_transfer reference areas are projected m².
chart.parent_faces gives one map per receiver, keyed by zero-based donor
face with the same material and identity, before partner filtering.
chart.before_m2 and after_m2 give true undeformed areas. The spring uses
projected area averaging, partner checks and the current Coulomb limit.
Current force, spring energy and heat flux still use physical areas.
heat records friction energy sent to source and partners in J by source
site since tracking began. It follows the same extensive fractions as
wear, even if the partner changes. It is never injected again. Older
checkpoints start this ledger on continuation. Thin split panels can
still fail coverage (#2763). See tests/test_partition_columns.py.

同一材料沿给定方向退移时，在下一段按上例注册。两张表面都须沿该方向
单值，方向使用未变形坐标。调用者确认跨深度连续，不给方向则仍用共面
规则。父面编号从零开始，按投影面积分配历史，当前受力与能量按真实
面积计算。分热记录随源面继承，不会再次加热。旧断点从续算时起计。

* Change per-face identities to reset only surface history. 改逐面身份只重置
  对应表面，实体温度、速度与内部变量照常转移。
* Use `replace=[["bar","A"]]` on an explicit rebuilt edit or partition_edit.solve
  to remove the entire named region and initialize its successor from fill,
  even with identical geometry. 同名整区替换时，旧料全扣、新料全补，测点
  换代并切断表面继承。局部换料须先划为独立材料区。不能在同一步使用
  retreat。不同材料仍按各自区域处理。

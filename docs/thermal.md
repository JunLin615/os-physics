# Thermal networks

Use the synthetic [series example](../examples/thermal.json) or run

```python
from os_physics.thermal import solve
print(solve(power_W=[6, 0, 0], links=[[0, 1, 3], [1, 2, 1.5]], fixed_K={"2": 300}))
```

A 6 W source across 1/3 and 2/3 K/W in series gives 306, 304 and 300 K.
The sink extracts 6 W. All example data are synthetic.

* Each entry of power_W corresponds to one isothermal node, indexed from zero.
  Sum heat generation density times volume and inward flux times area in SI.
* Each link is [i, j, G] for G in W/K. Use kA/L for a homogeneous bar or
  1/R for a contact resistance in K/W. Optionally append slope (W/K²)
  and reference (K) for G + slope × (mean endpoint temperature − reference).
  This integrates an affine conductivity exactly along a source-free steady bar.
  Check applicability against material data independently.
* fixed_K maps indices to thermostat temperatures. Every steady connected
  component needs a thermostat or a cooling boundary.
* convection rows are [node, h times area in W/K, ambient K].
  radiation rows are [node, emissivity, area in m², surroundings K] for
  diffuse gray surfaces facing a large black enclosure at unit view factor.
* For a transient provide times_s starting at zero, initial_K matching thermostats,
  and capacity_J_K per node (mass times specific heat, positive on free nodes).
  Loads and boundaries are constant. Each time interval takes one backward Euler
  step. Halve steps and compare the observable to assess first-order time error.

temperature_K and flows describe the final state. link_W is positive i to j,
environment_W positive to surroundings and sink_W positive into thermostats.
history_K includes the initial state followed by each transient state.
iterations counts dense Newton updates per solve. residual_W is the worst
absolute free-node imbalance across converged steps, including storage.
Use small networks. Very stiff, poorly scaled or strongly nonlinear cases
may fail. Refine the spatial network separately to assess lumping error.

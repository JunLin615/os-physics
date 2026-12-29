# Planar frames

[Example](../examples/frame.json) uses synthetic properties for a 1 m cantilever
with a 10 mm square section. Pass its fields except `kind` to
`os_physics.frame.solve(**case)`. A 1 N downward tip load gives −2 mm vertical
displacement and −3 mrad rotation. With two members the first frequency is
8.184 Hz. Check mesh convergence for each mode of interest.

* `nodes_m` lists global (x,y) coordinates. Each node has three DOFs
  (x, y, counterclockwise rotation about z). `fixed` lists **zero-based scalar
  DOF numbers** constrained to zero, e.g. [3,4,5] clamps node 1.
* `elements` lists straight members between two node indices. Provide Young's
  modulus (Pa), area (m²), centroidal second moment about z (m⁴) and density
  (kg/m³) as in the example. Optional `alpha_per_K`, `delta_K` and
  `gradient_K_m` default to zero. These prescribe expansion coefficient,
  centroid temperature rise from stress-free state and transverse temperature
  gradient along local y (local x from first to second node rotated +90°).
  Split members to approximate longitudinal variation.
* Optional `loads` gives one global [N,N,N·m] row per node. Optional
  `gravity_m_s2` is a uniform global acceleration pair. Both default to zero.
* Results give global [m,m,rad] displacement and [N,N,N·m] support reaction
  per node (free entries show equilibrium residual), mean tensile-positive
  axial stress per member excluding bending, and local end actions on each
  member in [N,N,N·m] order repeated for both ends.
* Optional `modes` requests the lowest undamped frequencies in Hz and
  mass-normalized shapes (mode, node, DOF), with arbitrary sign. The
  generalized eigenproblem uses consistent mass and unloaded stiffness.

Dense, linear Euler–Bernoulli finite elements with rigid joints suit small
models of slender members under small rotations. No shear distortion, rotary
inertia, geometric stiffening, buckling, joint slip or 3D effects. The example
and analytical checks are computational, without experimental calibration.
Run `python -m unittest discover -s tests -p test_frame.py` from the checkout.

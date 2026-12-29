# SI transfer cases

Run both independent synthetic examples with
`python -m os_physics examples/transfer_power.json examples/transfer_pose.json`.
In Python, pass each JSON dictionary to `os_physics.solve`. Use right-handed
Cartesian xyz in metres. Record the origin and axis conventions behind the
`frame` name with the project, and the generating method or data reference
in `source`. The examples use a bench frame with origin at the first node,
+x along the second node and +z out of the plate. No device data are used.

## Absorbed power

The proposed input from an optical model is `frame`, `source`, `points_m`,
one nonnegative **integrated** `power_W` per point and independent `total_W`
(relative sum tolerance 1e-10). Integrate W/m² over physical patches upstream.
Add `kind: transfer`, `operation: power`, `mesh_frame`, `nodes_m` and zero-based
`triangles` from the receiving surface. Transform coordinates before transfer.
The code checks matching frame names. The caller must verify their definitions.

For each sample the nearest valid orthogonal projection onto a face within
`tolerance_m` (default 1 nm) supplies linear shape weights. Ties use the first
face. Specify a single receiving surface without overlapping faces. The direct
search costs O(points × faces). `triangle_indices` contains null for misses.
`max_distance_m` is the maximum accepted projection error, null if none.
`point_coverage` counts mapped samples, independent of power.

Check `uncovered_indices` and `unmapped_W` before applying `nodal_power_W` in
the same node order. Misses stay unassigned. `balance_error_W` equals
mapped plus unmapped minus declared input. Even exact balance can mask
incomplete coverage or coarse source quadrature. The example deposits
[2, 1, 2] W, preserving 5 W and first moment [0.1, 0.2, 0] W m.

## Pose and surface residuals

For `operation: pose`, pair each reference xyz in `points_m` with its physical
`displacement_m`. Use at least three noncollinear points with known correspondence.
Equal-weight least squares fits a proper rotation R and translation t.
With column vectors, deformed xyz equals R (reference xyz + residual_m) + t.
The residual is expressed in reference axes. Its vector RMS is `rms_m`.
Project onto reference normals for signed sag. The fit covers supplied
samples only. Irregular sample density biases the fit toward dense regions.

An optional `datum` contains the same pair of arrays for a reference assembly.
`relative` gives inverse(datum transform) composed with the component transform
in initial bench coordinates. Apply datum once if returning to the bench.
The synthetic detector moves 2 µm in z, including 1 µm common motion, with a
1 µm RMS saddle. No display magnification enters the fit.

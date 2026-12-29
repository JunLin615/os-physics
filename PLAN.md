# OS Physics development plan

[Project home](README.md) · [中文开发计划](PLAN.zh-CN.md)

## Goal

A researcher, engineer or general-purpose agent should be able to start with a part or assembly, describe materials, heat sources, loads, constraints and operating conditions, and predict temperature, displacement, stress, surface shape and vibration. Users should be able to compare designs, explain what drives performance and pass fields and deformed geometry to other engineering tools.

OS Physics is for scientific instruments and general thermal and structural problems. It should serve a single bracket, a heat spreader or a complete optical instrument. A program should be able to run a local solve without a display, network access or another OS engine.

## What a beam monitor should tell us

Suppose the incoming beam stays fixed. A monitor estimates pointing from two sensor planes at different optical distances. Its reading changes as the instrument warms up. An engineer wants to compare mounting the monitor on a post with mounting it directly on a base.

- **Trace the reading back to the assembly.** Locate the mounting reference, supports, optics and sensors in a common frame. Describe heat sources, cooling, contacts and loads. Compare uniform heating with a gradient across the support and solve for temperature over space and time.
- **Separate motion from deformation.** Report translation and rotation of the instrument relative to the bench, changes in relative pose between internal parts and residual optical surface deformation after removing rigid motion. Preserve the transforms so a downstream model counts each motion once.
- **Predict what the instrument reads.** Return the poses and surface shapes to an optical model and estimate the apparent shift with the beam held fixed. Compare drift, settling time and sensitivity to mounting conditions. A standalone mechanical analysis can still report reference tilt and relative sensor displacement.
- **Make the prediction testable.** Identify useful observations, such as temperatures on opposite sides of the support, tilt relative to an independent reference and relative motion of the sensors. Show how uncertainty in contact thermal resistance or support stiffness affects the design decision.

The same approach can assess lens deformation under clamping, sag in stacked translation stages, changes in line of sight under vibration and the effect of a cooling design on warm-up time.

## Physical scope

| Engineering question | Capabilities to develop |
| --- | --- |
| Where does the heat go? | Steady and transient heat transfer, volumetric sources, surface flux, thermal contact resistance, convective and radiative boundaries, temperature-dependent materials |
| What moves or deforms under load? | Elasticity, gravity, preload, constraints, contact and friction, assembly loads and deformation |
| How does temperature affect mechanical and optical performance? | Nonuniform thermal expansion, thermal stress, residual film stress and substrate bow, transfer of temperature, stress and surface shape to optical analyses |
| How does a structure respond to disturbances? | Modes, damping, harmonic and transient response, base excitation and vibration transmission to critical components |

## Architecture and interfaces

**Engineering models** preserve geometry and assembly relationships, materials, units, coordinate frames, loads, boundary conditions and observation locations. Geometry may come from a standalone definition, a mesh or [OS Mech](https://github.com/JunLin615/os-mech). After a geometry change, the user should be able to tell whether loads and constraints still act at the intended locations.

**Discretization and solution** connect meshes, constitutive models, contacts, field transfer and numerical solvers. Teams can combine established finite element kernels with specialized methods. Choose one-way transfer or coupled iteration according to the problem. Record the assumptions that influence the answer, convergence evidence and computational cost.

**Results and field transfer** provide both full fields and the engineering quantities needed for a decision. Check total power when mapping absorption onto a thermal mesh. When transferring deformation to an optical surface, report the reference frame, coverage, fit residuals and unmapped regions. Keep physical displacements separate from any magnification applied for display.

**Programmatic access** should support local Python, command-line use and other clients. An agent should be able to discover capabilities, edit load cases, compare variants in batches, query a few key readings and retrieve complete fields on demand. Help the caller identify missing inputs, insufficient constraints and numerical convergence problems.

[OS Photonics](https://github.com/JunLin615/os-photonics) can supply absorbed power distributions. Film stress needs independent process data or measurement evidence. [OS Optics](https://github.com/JunLin615/os-optics) can use poses, surface shapes and optical responses derived from material laws to assess system performance. [OS Render](https://github.com/JunLin615/os-render) can show fields and deformation. Standalone examples can exercise each exchange while preserving units, provenance and mapping error.

## Evidence users can rely on

Another user should be able to reproduce a conclusion and assess whether the model answers the original question. A one-dimensional conductor can check heat balance. Free and restrained expansion distinguish displacement from thermal stress. A cantilever provides references for deflection and natural frequencies. For an assembly, ask whether the decision survives changes in mesh, time step, contact assumptions and material data. Report numerical convergence and prototype measurements separately.

These questions describe the intended product. Teams choose tools, interfaces and work order as research, computations and experiments inform the design. Analytic comparisons, independent numerical checks and parameter studies can continue when a prototype is unavailable. Follow the work through until users can independently compare designs, assess error and apply the results to instrument design.

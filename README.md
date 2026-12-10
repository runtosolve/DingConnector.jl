# DingConnector.jl

A radial-spring fastener connector with Pinching4 hysteresis for finite element models,
following the Ding user element used in Abaqus diaphragm models (KPNT = 1, KORIENT = 1).

```julia
using DingConnector
c = Connector((dof_xi, dof_yi), (dof_xj, dof_yj), inputs; axial_dofs = (dof_zi, dof_zj), k_axial = 2.9e7)
set = ConnectorSet([c]; tangent_floor = 1e-3)
K = connector_residual_and_tangent!(r, set, u)     # adds internal forces to r, returns sparse tangent
commit_connectors!(set, u; track = true)           # accept a converged increment
```

* `inputs` is a `Pinching4Model.Inputs` (backbone and hysteresis parameters).
* `track = true` lets the stored spring direction follow the slip, so the sign of the
  deformation changes only on a real reversal. `track = false` is the UEL rule.
* `tangent_floor` bounds the tangent used in the stiffness matrix on softening branches.

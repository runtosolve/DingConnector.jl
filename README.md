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

## Cyclic loading

```julia
set = ConnectorSet(connectors; cyclic = true)      # zero_slip = 5e-4 (length units of the model)
```

A radial spring is made for loading in one direction. Under load reversal it needs a signed deformation, and taking
the sign from a stored direction makes the force jump when the slip turns across that direction; near zero slip the
direction of the slip is arbitrary while the spring still carries its pinched force, and the transverse stiffness
`F/|s|` of the radial law is negative when the force opposes the slip. With `cyclic = true` a spring is radial while it
loads on the first branch of its backbone, and from its first commit past the first backbone point, or its first
unloading, it acts on the line of its slip: Pinching4 along
the line, an elastic spring across it. The line is held during an increment and turned onto the slip at each commit
(not within `3 zero_slip` of zero slip). Monotonic slip on any path gives the radial spring, cyclic slip on a straight
line gives the uniaxial Pinching4 response exactly. Turning the line changes the force a little, so the difference is
carried over the commit and faded out smoothly within `10 zero_slip` of the committed slip: the force at the start of
an increment is the force at the end of the last one. While that carried force fades the tangent is slightly
unsymmetric (use an unsymmetric solver); its symmetric part is positive definite wherever the Pinching4 tangent is. `connector_cyclic_state(set)` returns the deformation and force of each spring for output.

`trial!` of a `Pinching4State` starts from the committed state, work variables included, so trials that are not
committed (earlier Newton iterations, probes) leave no trace when the damage parameters are active.

## With Ferrite.jl

Loading Ferrite.jl alongside DingConnector.jl enables an extension so that fasteners are defined by
grid node numbers and assembled into a Ferrite matrix:

```julia
using Ferrite, DingConnector

ud = node_dofs(dh, :u)                       # ud[c, n] = global dof of component c at node n
set = ConnectorSet([
    Connector(ud, node_i, node_j, inputs; plane = (1, 3), axis = 2, k_axial = 2.9e7,
        k_axial_compression = 0.0, axial_smoothing = 0.002),   # tension-only along the fastener
])

# the fasteners couple nodes that share no element: add them to the sparsity pattern
sp = init_sparsity_pattern(dh); add_sparsity_entries!(sp, dh); add_connector_entries!(sp, set)
K = allocate_matrix(sp)

# in the Newton loop, after the element assembly into K and r
connector_residual_and_tangent!(K, r, set, u)
# when the increment has converged
commit_connectors!(set, u; track = true)
```

`node_dofs` works for first-order Lagrange fields, also when the field lives on several
`SubDofHandler`s. `Connector(table, i, j, inputs; plane, axis)` and the in-place
`connector_residual_and_tangent!(K, r, set, u)` do not need Ferrite: any nodal dof table and matrix work.

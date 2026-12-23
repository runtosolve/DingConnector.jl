# DingConnector.jl

A fastener element for finite element models in Julia: screws, pins and welds between sheets, with the pinched hysteresis, strength loss and stiffness loss of the OpenSees Pinching4 law. One element per physical fastener, assembled into any residual and tangent through global DOF numbers, with an extension for [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl) meshes.

![Two sheets joined by three screws, cycled in shear](docs/assets/lap_joint.png)

*Two sheets joined by three screws and cycled in shear: a plane-stress Ferrite model whose only coupling between the sheets is the connectors ([`examples/lap_joint.jl`](examples/lap_joint.jl)).*

## Background

The element is the radial spring of Chu Ding's Abaqus user element for screw-fastened cold-formed steel connections:

> Ding, C. (2015). *Monotonic and Cyclic Simulation of Screw-Fastened Connections for Cold-Formed Steel Framing*. M.S. thesis, Virginia Polytechnic Institute and State University.

That user element is Fortran code compiled into Abaqus. [DingConnectorUEL.jl](https://github.com/runtosolve/DingConnectorUEL.jl) writes its source and input-file blocks for Abaqus jobs; DingConnector.jl is the same element written natively in Julia, so that it can be used in Julia finite element codes such as [RunMyFEA](https://github.com/runtosolve/RunMyFEA.jl). The force-deformation law is the [Pinching4Model.jl](https://github.com/runtosolve/Pinching4Model.jl) translation of the OpenSees `Pinching4` material, verified against OpenSees.

## The element

A connector joins node i and node j through two translational DOFs each, the plane of the connected sheets. With `d = u_j − u_i` the relative in-plane displacement (the slip), the deformation is the slip length, the force comes from the Pinching4 backbone and hysteresis rules at that deformation, and it acts along the slip: a radial spring, isotropic in the plane. The tangent is the consistent derivative, so Newton converges quadratically. An optional linear spring on a third DOF pair models the fastener axis (tension-only if wanted). The sign of the deformation under load reversal follows the user element's rule by default; see the cyclic form below for a better one.

![Backbone and radial force](docs/assets/monotonic.png)

*Left: the backbone of two example calibrations, a power-actuated pin and a sidelap screw. Right: the force on node j when the slip grows in six directions follows the backbone and stays along the slip ([`examples/monotonic.jl`](examples/monotonic.jl)).*

## Installation

```julia
using Pkg
Pkg.Registry.add(RegistrySpec(url = "https://github.com/runtosolve/RunToSolveJuliaRegistry"))
Pkg.add(["DingConnector", "Pinching4Model"])
```

## Use

```julia
using DingConnector
import Pinching4Model

# Pinching4 parameters: four backbone points each way, pinching ratios and damage (see Pinching4Model.jl).
inputs = Pinching4Model.Inputs(Float64[], "energy",
    0.0005, 0.0962, 0.1651, 0.6700,  -0.0005, -0.0962, -0.1651, -0.6700,      # slips
    776.9, 1942.1, 1553.7, 631.7,    -776.9, -1942.1, -1553.7, -631.7,        # forces
    0.76, 0.077, 0.069,  0.76, 0.077, 0.069,                                  # pinching
    0.3, 0.2, 0.1, 0.1, 0.5,  0.3, 0.2, 0.1, 0.1, 0.5,  0.3, 0.2, 0.1, 0.1, 0.5,  10.0)   # damage

# one fastener between the in-plane dofs (1, 2) of node i and (3, 4) of node j, plus an axial spring on dofs 5 and 6
c = Connector((1, 2), (3, 4), inputs; axial_dofs = (5, 6), k_axial = 2.9e7)
set = ConnectorSet([c]; cyclic = true)

u = zeros(6); u[3] = 0.05                        # node j slips 0.05 along x
r = zeros(6)
K = connector_residual_and_tangent!(r, set, u)   # adds the internal forces to r, returns the sparse tangent
commit_connectors!(set, u)                        # accept a converged increment
connector_forces(set), connector_deformations(set)
```

The residual convention is `r = f_int − f_ext`: the connector adds its internal forces. `connector_residual!(r, set, u)` adds the forces alone, and `connector_residual_and_tangent!(K, r, set, u)` adds the tangent into an existing matrix whose sparsity pattern holds the entries listed by `connector_dof_pairs(set)`. Trial evaluations at any number of displacement vectors start from the last committed state and leave no trace, damage included, until `commit_connectors!` accepts one.

`ConnectorSet(connectors; tangent_floor = 1e-3)` keeps the tangent used in the stiffness matrix above a fraction of the initial stiffness on softening branches, where the exact tangent is negative; the forces are unchanged.

## Cyclic loading

![Cyclic slip on a line](docs/assets/cyclic.png)

*A fastener with damage cycled with growing amplitude along a line at 35° to the x axis. The force along the line is the uniaxial Pinching4 response to the last digit ([`examples/cyclic.jl`](examples/cyclic.jl)).*

A radial spring is made for loading in one direction: under reversal it needs a signed deformation, and taking the sign from a stored direction, as the user element does (`cyclic = false`), makes the force jump when the slip turns across that direction, leaves the direction of a vanishing slip arbitrary while the spring still carries its pinched force, and gives a negative transverse stiffness whenever the force opposes the slip. `ConnectorSet(connectors; cyclic = true)` removes all three. The spring stays radial while it loads on the first branch of its backbone; from the first commit past the first backbone point, or its first unloading, it acts on the line of its slip, Pinching4 along the line and an elastic spring across it, and the line is turned onto the slip at each commit (not within `3 zero_slip` of zero slip, default `zero_slip = 5e-4`). Monotonic slip on any path gives the radial spring, cyclic slip on a straight line gives the uniaxial Pinching4 response exactly, and the force at the start of an increment is always the force at the end of the last one. While the small force difference of a turned line fades out the tangent is slightly unsymmetric, so use an unsymmetric linear solver. `connector_cyclic_state(set)` returns the deformation and force of each spring on its line.

![A slip that turns after yield](docs/assets/slip_path.png)

*A slip that runs to 0.08 in along x and then turns by 120°. Left: the connector force in the cyclic form follows the path. Right: the force magnitude along the path for the user element's rule and the cyclic form; both carry the backbone strength on the second leg, and the cyclic form unloads and reloads smoothly through the turn ([`examples/slip_path.jl`](examples/slip_path.jl)).*

## With Ferrite.jl

Loading Ferrite.jl alongside DingConnector.jl enables an extension so that fasteners are defined by grid node numbers and assembled into a Ferrite matrix:

```julia
using Ferrite, DingConnector

ud = node_dofs(dh, :u)                       # ud[c, n] = global dof of component c at node n
set = ConnectorSet([
    Connector(ud, node_i, node_j, inputs; plane = (1, 3), axis = 2, k_axial = 2.9e7,
        k_axial_compression = 0.0, axial_smoothing = 0.002),   # tension-only along the fastener
]; cyclic = true)

# the fasteners couple nodes that share no element: add them to the sparsity pattern
sp = init_sparsity_pattern(dh); add_sparsity_entries!(sp, dh); add_connector_entries!(sp, set)
K = allocate_matrix(sp)

# in the Newton loop, after the element assembly into K and r
connector_residual_and_tangent!(K, r, set, u)
# when the increment has converged
commit_connectors!(set, u)
```

`node_dofs` works for first-order Lagrange fields, also when the field lives on several `SubDofHandler`s. `Connector(table, i, j, inputs; plane, axis)` and the in-place `connector_residual_and_tangent!(K, r, set, u)` do not need Ferrite: any nodal DOF table and matrix work. In RunMyFEA, `connector_contribution(set)` wraps a set as a contribution to an incremental problem, with its history committed, restored and checkpointed by the solver.

## Examples

The scripts in [`examples`](examples) make the figures above; run them in an environment that also holds `CairoMakie` and `Ferrite`:

| Script | Shows |
|:--|:--|
| [`monotonic.jl`](examples/monotonic.jl) | Backbones of two calibrations; the radial force in six slip directions |
| [`cyclic.jl`](examples/cyclic.jl) | Cyclic slip on a line reproduces the uniaxial Pinching4 response |
| [`slip_path.jl`](examples/slip_path.jl) | A slip that turns after yield, user-element rule against the cyclic form |
| [`lap_joint.jl`](examples/lap_joint.jl) | Two plane-stress sheets joined by three screws, cycled in shear with Ferrite |

## Tests

```julia
using Pkg
Pkg.test("DingConnector")
```

The tests check the Pinching4 state against whole-history responses of Pinching4Model (monotonic, cyclic, discarded trials with damage active), the radial force and its consistent tangent against finite differences in many directions, load reversal onto the negative branch, the tracked and the user-element orientation rules, the tension-only axial spring, the Ferrite DOF table and sparsity pattern, and the cyclic form: the uniaxial response on lines at several angles, the radial response on monotonic paths, strength after a turn, no force jump at any commit, and reversal below the first backbone point.

## Dependencies

| Package | Used for |
|:--|:--|
| [Pinching4Model.jl](https://github.com/runtosolve/Pinching4Model.jl) | The Pinching4 force-deformation law |
| SparseArrays, LinearAlgebra | The sparse tangent |
| [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl) (optional) | Node DOF tables and sparsity patterns |

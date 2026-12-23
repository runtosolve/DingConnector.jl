"""
    DingConnector

A fastener (screw, pin, weld) element for finite element models in Julia: the radial
spring of Chu Ding's Abaqus user element (Ding 2015, Virginia Tech M.S. thesis) with the
Pinching4 force-deformation law of Pinching4Model.jl. The Abaqus user element itself
(Fortran, `KPNT = 1`, `KORIENT = 1`) is what DingConnectorUEL.jl writes input files for;
this package is its native Julia counterpart.

The element joins two nodes through two translational dofs each (the plane of the
connected sheets). Its deformation is the length of the relative in-plane displacement,
its force acts along that displacement, and the force comes from the Pinching4 backbone
and hysteresis rules. An optional linear spring acts on a third dof pair (the fastener
axis).

The package works on global dof numbers and a global displacement vector, so it can be
used with any code that assembles a residual and a tangent.

With Ferrite.jl loaded, the extension adds `node_dofs(dh, field)` (the dof table of a
nodal field), so that connectors are defined by node numbers,
`Connector(node_dofs(dh, :u), node_i, node_j, inputs; plane = (1, 3), axis = 2)`, and
`add_connector_entries!(pattern, set)` for the sparsity pattern of the global matrix.
"""
module DingConnector

using LinearAlgebra
using SparseArrays
import Pinching4Model
const P4 = Pinching4Model

export Pinching4State, trial!, commit!
export Connector, ConnectorSet, connector_residual!, connector_residual_and_tangent!,
    commit_connectors!, connector_deformations, connector_forces, connector_cyclic_state, connector_pair_state, connector_orientations, backbone,
    node_dofs, add_connector_entries!, connector_dof_pairs

include("pinching4_state.jl")
include("connector.jl")

"""
    node_dofs(dh, field = :u) -> Matrix{Int}

Dof table of a nodal field of a Ferrite `DofHandler`: entry `[c, n]` is the global dof of
component `c` at grid node `n` (0 where the field does not live). For first-order Lagrange
fields. Needs Ferrite.jl to be loaded.
"""
function node_dofs end

"""
    add_connector_entries!(pattern, set)

Add the couplings of the connectors to a Ferrite sparsity pattern, so that a matrix from
`allocate_matrix(pattern)` can hold the connector tangent
(`connector_residual_and_tangent!(K, r, set, u)`). Needs Ferrite.jl to be loaded.
"""
function add_connector_entries! end

end

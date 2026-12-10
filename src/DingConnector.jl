"""
    DingConnector

A fastener (screw, pin, weld) element for finite element models in Julia: the radial
spring of Chu Ding's Abaqus user element (Ding 2015, Virginia Tech M.S. thesis; the
`U101` element written by DingConnectorUEL.jl with `KPNT = 1`, `KORIENT = 1`), with the
Pinching4 force-deformation law of Pinching4Model.jl.

The element joins two nodes through two translational dofs each (the plane of the
connected sheets). Its deformation is the length of the relative in-plane displacement,
its force acts along that displacement, and the force comes from the Pinching4 backbone
and hysteresis rules. An optional linear spring acts on a third dof pair (the fastener
axis).

The package works on global dof numbers and a global displacement vector, so it can be
used with Ferrite.jl or any other code that assembles a residual and a tangent.
"""
module DingConnector

using LinearAlgebra
using SparseArrays
import Pinching4Model
const P4 = Pinching4Model

export Pinching4State, trial!, commit!
export Connector, ConnectorSet, connector_residual!, connector_residual_and_tangent!,
    commit_connectors!, connector_deformations, connector_forces, backbone

include("pinching4_state.jl")
include("connector.jl")

end

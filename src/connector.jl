# The radial-spring connector (Ding UEL, KPNT = 1, KORIENT = 1, tangent stiffness).
#
# With d = u_j - u_i the relative displacement in the connector plane and l0 the initial
# in-plane offset of the two nodes (zero when node j sits on the fastener axis above
# node i, as in the diaphragm models):
#
#   l      = l0 + d,   len = |l|,   c = l / len          current spring vector, direction
#   δ      = sgn · (len - |l0|)                           signed spring deformation
#   F, k   = Pinching4(δ)                                 force and tangent
#   f_j    = sgn · F · c,   f_i = -f_j                    internal nodal forces
#   K_jj   = k c⊗c + (sgn · F / len)(I - c⊗c)             consistent tangent
#
# sgn follows the UEL's displacement-based quadrant rule: the direction of the spring the
# first time it deforms is stored, and a later deformation whose displacement points
# against it (c0 · d < 0) is negative, so a load reversal runs down the negative Pinching4
# branch instead of re-loading the positive one.
#
# The UEL adds (sgn · F / len) I as its geometric term; the projector (I - c⊗c) used here
# is the exact derivative. The two differ along c only.

"""
    Connector(dofs_i, dofs_j, inputs; l0 = (0.0, 0.0), axial_dofs = (0, 0), k_axial = 0.0, k_axial_compression = k_axial)

One fastener between node i and node j.

* `dofs_i`, `dofs_j`: global dof numbers of the two in-plane translations at each node.
* `inputs`: `Pinching4Model.Inputs` (backbone and hysteresis parameters).
* `l0`: initial in-plane offset of node j from node i.
* `axial_dofs`, `k_axial`: optional linear spring along the fastener axis (the `Spring2`
  that accompanies each UEL in the Abaqus models), between one dof of each node.
* `axial_smoothing`: elongation over which the tension stiffness grows from zero to `k_axial` (quadratic
  force), to remove the kink of a tension-only spring. Default 0.
* `k_axial_compression`: stiffness when the axial spring shortens (`u[j] - u[i] < 0`). Defaults to
  `k_axial`; set it to 0 for a tension-only spring, where bearing is carried by contact instead.
"""
mutable struct Connector
    dofs::NTuple{4, Int}
    l0::NTuple{2, Float64}
    axial_dofs::NTuple{2, Int}
    k_axial::Float64
    k_axial_compression::Float64
    axial_smoothing::Float64         # elongation over which the tension stiffness builds up (tension-only springs)
    p4::Pinching4State
    k0::Float64                      # initial stiffness of the backbone
    oriented::Bool                   # committed: has the spring direction been stored?
    orient::NTuple{2, Float64}
    # last evaluation
    deformation::Float64
    force::Float64
    direction::NTuple{2, Float64}
end

function Connector(dofs_i, dofs_j, inputs::P4.Inputs; l0 = (0.0, 0.0), axial_dofs = (0, 0), k_axial::Real = 0.0, k_axial_compression::Real = k_axial, axial_smoothing::Real = 0.0)
    return Connector(
        (dofs_i[1], dofs_i[2], dofs_j[1], dofs_j[2]), (Float64(l0[1]), Float64(l0[2])),
        (axial_dofs[1], axial_dofs[2]), Float64(k_axial), Float64(k_axial_compression), Float64(axial_smoothing), Pinching4State(inputs),
        inputs.stress1p / inputs.strain1p, false, (1 / sqrt(2), 1 / sqrt(2)), 0.0, 0.0, (0.0, 0.0),
    )
end

"A set of connectors, assembled together."
struct ConnectorSet
    connectors::Vector{Connector}
    orient_tol::Float64
    tangent_floor::Float64
end

"""
    ConnectorSet(connectors; orient_tol = 1e-9)

`orient_tol`: the deformation above which a connector's direction is stored at a commit
(the UEL stores it at the first non-zero deformation).
`tangent_floor`: if positive, the spring tangent used in the stiffness matrix is not allowed below
`tangent_floor` × the initial stiffness (forces are unchanged). This trades the quadratic
convergence on softening branches for a Newton iteration that does not cycle at the backbone peak.
"""
ConnectorSet(connectors::Vector{Connector}; orient_tol::Real = 1.0e-9, tangent_floor::Real = 0.0) = ConnectorSet(connectors, Float64(orient_tol), Float64(tangent_floor))
Base.length(s::ConnectorSet) = length(s.connectors)

# Evaluate one connector. Returns (f_j, K_jj) as tuples: (fx, fy), (kxx, kxy, kyx, kyy).
function _evaluate!(c::Connector, u::AbstractVector, floor::Float64 = 0.0)
    dx = u[c.dofs[3]] - u[c.dofs[1]]
    dy = u[c.dofs[4]] - u[c.dofs[2]]
    lx = c.l0[1] + dx; ly = c.l0[2] + dy
    len = hypot(lx, ly)
    len0 = hypot(c.l0[1], c.l0[2])
    if len < 1.0e-14
        # zero-length spring: no direction of its own. A virgin spring has no force and an
        # isotropic initial stiffness; a spring with history keeps its stored direction.
        F, k = trial!(c.p4, 0.0)
        floor > 0 && (k = max(k, floor * c.k0))
        c.deformation = 0.0; c.force = F
        c.oriented || (c.direction = (0.0, 0.0); return (0.0, 0.0), (c.k0, 0.0, 0.0, c.k0))
        ox, oy = c.orient
        c.direction = (ox, oy)
        return (F * ox, F * oy), (k * ox * ox + c.k0 * (1 - ox * ox), (k - c.k0) * ox * oy, (k - c.k0) * ox * oy, k * oy * oy + c.k0 * (1 - oy * oy))
    end
    cx = lx / len; cy = ly / len
    δ = len - len0
    sgn = 1.0
    if δ >= 0
        ox, oy = c.oriented ? c.orient : (cx, cy)
        (ox * dx + oy * dy < 0) && (sgn = -1.0)
    end
    δ *= sgn
    F, k = trial!(c.p4, δ)
    floor > 0 && (k = max(k, floor * c.k0))
    c.deformation = δ; c.force = F; c.direction = (cx, cy)
    g = sgn * F / len
    f = (sgn * F * cx, sgn * F * cy)
    K = (k * cx * cx + g * (1 - cx * cx), (k - g) * cx * cy, (k - g) * cx * cy, k * cy * cy + g * (1 - cy * cy))
    return f, K
end

function _assemble!(r, set::ConnectorSet, u::AbstractVector, I, J, V)
    for c in set.connectors
        f, K = _evaluate!(c, u, set.tangent_floor)
        d = c.dofs
        if r !== nothing
            r[d[1]] -= f[1]; r[d[2]] -= f[2]; r[d[3]] += f[1]; r[d[4]] += f[2]
        end
        if I !== nothing
            Kl = (K[1], K[2], K[3], K[4])
            for a in 1:2, b in 1:2
                v = Kl[2 * (a - 1) + b]
                push!(I, d[2 + a]); push!(J, d[2 + b]); push!(V, v)
                push!(I, d[a]); push!(J, d[b]); push!(V, v)
                push!(I, d[2 + a]); push!(J, d[b]); push!(V, -v)
                push!(I, d[a]); push!(J, d[2 + b]); push!(V, -v)
            end
        end
        if c.k_axial != 0
            i, j = c.axial_dofs
            e = u[j] - u[i]; sm = c.axial_smoothing
            if e < 0
                ka = c.k_axial_compression; fa = ka * e
            elseif e < sm                          # quadratic start of the tension branch (C1)
                ka = c.k_axial * e / sm; fa = c.k_axial * e * e / (2 * sm)
            else
                ka = c.k_axial; fa = c.k_axial * (e - sm / 2)
            end
            if r !== nothing
                r[i] -= fa; r[j] += fa
            end
            if I !== nothing
                append!(I, (i, j, i, j)); append!(J, (i, j, j, i)); append!(V, (ka, ka, -ka, -ka))
            end
        end
    end
    return
end

"""
    connector_residual!(r, set, u)

Add the internal forces of the connectors at displacements `u` to `r` (residual
convention `r = f_int - f_ext`).
"""
connector_residual!(r::AbstractVector, set::ConnectorSet, u::AbstractVector) = (_assemble!(r, set, u, nothing, nothing, nothing); r)

"""
    connector_residual_and_tangent!(r, set, u) -> K

Add the internal forces to `r` and return the tangent stiffness of the connectors as a
sparse `ndofs × ndofs` matrix.
"""
function connector_residual_and_tangent!(r::AbstractVector, set::ConnectorSet, u::AbstractVector)
    I = Int[]; J = Int[]; V = Float64[]
    _assemble!(r, set, u, I, J, V)
    return sparse(I, J, V, length(u), length(u))
end

"""
    commit_connectors!(set, u; track = false)

Accept the state at the converged displacements `u`: commits the Pinching4 history of
every connector and stores its direction the first time it deforms.

With `track = true` the stored direction follows the spring: at every commit it is reset to
the current direction of positive deformation. The sign of the deformation then changes only
when the slip turns by more than 90° within one increment (a reversal), not when it rotates
gradually away from the direction it happened to have when it first deformed. The UEL rule
(`track = false`) flips the sign, and with it the force, as soon as the slip is more than 90°
from that first direction, which in a model with a clamping step is set by noise.
"""
function commit_connectors!(set::ConnectorSet, u::AbstractVector; track::Bool = false)
    for c in set.connectors
        _evaluate!(c, u)
        commit!(c.p4)
        if abs(c.deformation) > set.orient_tol
            if !c.oriented
                c.orient = c.direction
                c.oriented = true
            elseif track && c.l0 == (0.0, 0.0)
                s = c.deformation < 0 ? -1.0 : 1.0
                c.orient = (s * c.direction[1], s * c.direction[2])
            end
        end
    end
    return set
end

"Signed deformation of each connector at the last evaluation."
connector_deformations(set::ConnectorSet) = [c.deformation for c in set.connectors]
"Spring force of each connector at the last evaluation (signed like the deformation)."
connector_forces(set::ConnectorSet) = [c.force for c in set.connectors]

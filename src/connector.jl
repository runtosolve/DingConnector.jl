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
    p4t::Pinching4State              # not used
    k0::Float64                      # initial stiffness of the backbone
    oriented::Bool                   # committed: has the spring direction been stored?
    orient::NTuple{2, Float64}
    line::NTuple{2, Float64}         # committed: unit vector of the line of the slip (cyclic form)
    # last evaluation
    deformation::Float64
    force::Float64
    direction::NTuple{2, Float64}
end

function Connector(dofs_i, dofs_j, inputs::P4.Inputs; l0 = (0.0, 0.0), axial_dofs = (0, 0), k_axial::Real = 0.0, k_axial_compression::Real = k_axial, axial_smoothing::Real = 0.0)
    return Connector(
        (dofs_i[1], dofs_i[2], dofs_j[1], dofs_j[2]), (Float64(l0[1]), Float64(l0[2])),
        (axial_dofs[1], axial_dofs[2]), Float64(k_axial), Float64(k_axial_compression), Float64(axial_smoothing), Pinching4State(inputs), Pinching4State(inputs),
        inputs.stress1p / inputs.strain1p, false, (1 / sqrt(2), 1 / sqrt(2)), (1 / sqrt(2), 1 / sqrt(2)), 0.0, 0.0, (0.0, 0.0),
    )
end

"""
    Connector(dofs::AbstractMatrix{<:Integer}, node_i, node_j, inputs; plane = (1, 2), axis = nothing, kwargs...)

One fastener between two nodes, from a nodal dof table (`dofs[c, n]` = global dof of
displacement component `c` at node `n`, e.g. `node_dofs(dh, :u)` with Ferrite.jl).
`plane` gives the two components the spring acts in, `axis` the component of the axial
spring (`nothing`: none). The other keywords are those of `Connector(dofs_i, dofs_j, inputs)`.
"""
function Connector(dofs::AbstractMatrix{<:Integer}, node_i::Integer, node_j::Integer, inputs::P4.Inputs; plane = (1, 2), axis = nothing, kwargs...)
    d(c, n) = (v = dofs[c, n]; v > 0 || throw(ArgumentError("node $n has no dof for component $c")); Int(v))
    axial = axis === nothing ? (0, 0) : (d(axis, node_i), d(axis, node_j))
    return Connector((d(plane[1], node_i), d(plane[2], node_i)), (d(plane[1], node_j), d(plane[2], node_j)), inputs; axial_dofs = axial, kwargs...)
end

"A set of connectors, assembled together."
struct ConnectorSet
    connectors::Vector{Connector}
    orient_tol::Float64
    tangent_floor::Float64
    sign_smoothing::Float64          # not used
    sign_length::Float64             # `zero_slip` of the cyclic form
    pair::Bool                       # `cyclic`
end

"""
    ConnectorSet(connectors; orient_tol = 1e-9, tangent_floor = 0, cyclic = false, zero_slip = 5e-4)

`orient_tol`: the deformation above which a connector's direction is stored at a commit
(the UEL stores it at the first non-zero deformation).
`tangent_floor`: if positive, the spring tangent used in the stiffness matrix is not allowed below
`tangent_floor` × the initial stiffness (forces are unchanged). This trades the quadratic
convergence on softening branches for a Newton iteration that does not cycle at the backbone peak.

`cyclic = true` selects the form of the zero-length spring for load reversals. A radial spring takes the sign of its
deformation from a stored direction, and its force from the direction of the slip: under reversal the force jumps when
the slip turns across the stored direction, the direction of a vanishing slip is arbitrary while the spring still
carries its pinched force, and the transverse stiffness F/|s| is negative and unbounded when the force opposes a small
slip. The cyclic form removes all three:
* while the spring loads on the first branch of its backbone it is the radial spring, which is isotropic there and
  needs no direction;
* at the first commit past the first point of the backbone, or at which the spring has unloaded (Pinching4 unloads on
  its own path from any point), the spring takes the line l of its slip. From then on the Pinching4 spring acts
  on that line, deformation δ = l·s (signed), force F(δ) l, and an elastic spring across the line, of stiffness
  |F/δ| of the state when the line was last turned (between 1% and 100% of the initial stiffness), carries the slip
  that leaves the line during an increment;
* at every commit with |s| > 3 `zero_slip` the line is turned onto the slip, keeping its sense. Below that the line
  stays where it was.
For a monotonic slip on any path this is the radial spring with its direction one increment behind; for a cyclic slip
on a straight line it is the uniaxial Pinching4 response, exactly. `commit_connectors!` ignores `track` for these
springs. `connector_cyclic_state` returns what each spring carries.

`pair` and `sign_length` are earlier names of `cyclic` and `zero_slip`; `sign_smoothing` is no longer used.
"""
function ConnectorSet(connectors::Vector{Connector}; orient_tol::Real = 1.0e-9, tangent_floor::Real = 0.0, cyclic::Bool = false, zero_slip::Real = 5.0e-4,
        pair::Bool = cyclic, sign_length::Real = zero_slip, sign_smoothing::Real = 0.0)
    return ConnectorSet(connectors, Float64(orient_tol), Float64(tangent_floor), Float64(sign_smoothing), Float64(sign_length), pair)
end
Base.length(s::ConnectorSet) = length(s.connectors)

# Evaluate one connector. Returns (f_j, K_jj) as tuples: (fx, fy), (kxx, kxy, kyx, kyy).
function _evaluate!(c::Connector, u::AbstractVector, floor::Float64 = 0.0, η::Float64 = 0.0, ℓ::Float64 = 0.0, pair::Bool = false)
    dx = u[c.dofs[3]] - u[c.dofs[1]]
    dy = u[c.dofs[4]] - u[c.dofs[2]]
    if pair && c.oriented && c.l0 == (0.0, 0.0)
        # Radial spring for cyclic loading, with its axis fixed during an increment. The Pinching4 spring acts on the
        # line l of the slip at the last commit: deformation δ = l·s (signed), force F(δ) l. Across the line an elastic
        # spring of stiffness kt = |F|/|δ| of the state at the last commit (the transverse stiffness
        # of a radial spring, taken positive; between 1% and 100% of the initial stiffness) carries the slip that leaves it.
        # At every commit with |s| > 3ε the line is turned onto the slip (keeping its sense), so
        # - monotonic slip on any path: the radial spring, with the direction one increment behind;
        # - cyclic slip on a straight line: the uniaxial Pinching4 response, exactly;
        # - near zero slip the line stays where it was: no direction is taken from a vanishing slip;
        # - within an increment the force is a smooth function of the slip; the tangent is consistent, and unsymmetric
        #   only by the fading carried force (its symmetric part is positive definite wherever the Pinching4 tangent is).
        lx, ly = c.line
        δ = lx * dx + ly * dy; τ = -ly * dx + lx * dy
        F, k = trial!(c.p4, δ); floor > 0 && (k = max(k, floor * c.k0))
        kt = c.orient[1]                       # set at the last commit
        T = kt * τ
        fx = F * lx - T * ly; fy = F * ly + T * lx
        # carried force g: what the commit took away when it turned the line and reset the transverse stiffness, so that the
        # force at the start of an increment is the force at the end of the last one. It fades as the slip moves away from
        # the slip e it was committed at, with weight (1 - (|s - e| / 10ε)²)², which is smooth at both ends.
        kxx = k * lx * lx + kt * ly * ly; kxy = (k - kt) * lx * ly; kyx = kxy; kyy = k * ly * ly + kt * lx * lx
        ex = dx - c.p4t.Cstrain; ey = dy - c.p4t.Cstress; L2 = max(10 * ℓ, 1.0e-12)^2
        q = 1.0 - (ex * ex + ey * ey) / L2
        if q > 0
            gx = c.p4t.Tstrain; gy = c.p4t.Tstress; a = -4.0 * q / L2
            fx += q * q * gx; fy += q * q * gy
            kxx += gx * a * ex; kxy += gx * a * ey; kyx += gy * a * ex; kyy += gy * a * ey
        end
        fn = hypot(fx, fy); sg = δ < 0 ? -1.0 : 1.0
        c.deformation = δ; c.force = sg * fn; c.direction = fn > 0 ? (sg * fx / fn, sg * fy / fn) : (lx, ly)     # force on node j = force × direction
        return (fx, fy), (kxx, kxy, kyx, kyy)
    end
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
    sgn = 1.0; w = 1.0
    if δ >= 0
        ox, oy = c.oriented ? c.orient : (cx, cy)
        p = ox * dx + oy * dy
        p < 0 && (sgn = -1.0)
    end
    δ *= sgn
    F, k = trial!(c.p4, δ)
    floor > 0 && (k = max(k, floor * c.k0))
    c.deformation = δ; c.force = F; c.direction = (cx, cy)
    k *= w
    g = sgn * w * F / len
    f = (sgn * w * F * cx, sgn * w * F * cy)
    K = (k * cx * cx + g * (1 - cx * cx), (k - g) * cx * cy, (k - g) * cx * cy, k * cy * cy + g * (1 - cy * cy))
    return f, K
end

function _assemble!(r, set::ConnectorSet, u::AbstractVector, I, J, V)
    for c in set.connectors
        f, K = _evaluate!(c, u, set.tangent_floor, set.sign_smoothing, set.sign_length, set.pair)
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
                fa = c.k_axial * e * e / (2 * sm)
                ka = max(c.k_axial * e / sm, 1.0e-3 * c.k_axial)   # floor: an unloaded spring still restrains its nodes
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
    connector_residual_and_tangent!(K, r, set, u) -> K

Add the internal forces to `r` and the tangent stiffness to the matrix `K` in place. For a
sparse `K` the entries must be in its pattern (see `connector_dof_pairs`, `add_connector_entries!`).
"""
function connector_residual_and_tangent!(K::AbstractMatrix, r::AbstractVector, set::ConnectorSet, u::AbstractVector)
    I = Int[]; J = Int[]; V = Float64[]
    _assemble!(r, set, u, I, J, V)
    if K isa SparseMatrixCSC
        rows = rowvals(K); nz = nonzeros(K)
        for k in eachindex(V)
            rng = nzrange(K, J[k]); p = searchsortedfirst(view(rows, rng), I[k])
            (p <= length(rng) && rows[rng[p]] == I[k]) || throw(ArgumentError("entry ($(I[k]), $(J[k])) is not in the sparsity pattern of K"))
            nz[rng[p]] += V[k]
        end
    else
        for k in eachindex(V); K[I[k], J[k]] += V[k]; end
    end
    return K
end

"All (row, column) pairs of the global matrix that the connectors couple."
function connector_dof_pairs(set::ConnectorSet)
    out = Tuple{Int, Int}[]
    for c in set.connectors
        for a in c.dofs, b in c.dofs; push!(out, (a, b)); end
        if c.k_axial != 0 || c.k_axial_compression != 0
            for a in c.axial_dofs, b in c.axial_dofs; push!(out, (a, b)); end
        end
    end
    return out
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
# Cyclic form, at a commit, after the line has been set: the stiffness across the line becomes |F| / max(|δ|, 3ε) of the
# committed state (the transverse stiffness of a radial spring, taken positive, and bounded near zero slip so that a slip
# across the line there builds no more than the force the spring carries; between 1% and 100% of the initial stiffness),
# and the difference between the force the spring had and the force its new line and stiffness give at the same slip
# is carried (see `_evaluate!`). The carried force and the slip it belongs to are kept in the spare state `p4t`.
function _carry!(c::Connector, set::ConnectorSet, u::AbstractVector, fc)
    dx = u[c.dofs[3]] - u[c.dofs[1]]; dy = u[c.dofs[4]] - u[c.dofs[2]]
    c.orient = (clamp(abs(c.p4.Cstress) / max(abs(c.p4.Cstrain), 3 * set.sign_length, 1.0e-12), 0.01 * c.k0, c.k0), 0.0)
    c.p4t.Cstrain = dx; c.p4t.Cstress = dy; c.p4t.Tstrain = 0.0; c.p4t.Tstress = 0.0
    fn, _ = _evaluate!(c, u, 0.0, set.sign_smoothing, set.sign_length, set.pair)
    c.p4t.Tstrain = fc[1] - fn[1]; c.p4t.Tstress = fc[2] - fn[2]
    _evaluate!(c, u, 0.0, set.sign_smoothing, set.sign_length, set.pair)        # recorded deformation, force and direction
    return c
end

function commit_connectors!(set::ConnectorSet, u::AbstractVector; track::Bool = false)
    for c in set.connectors
        prev = c.p4.Cstrain
        fc, _ = _evaluate!(c, u, 0.0, set.sign_smoothing, set.sign_length, set.pair)
        commit!(c.p4)
        if set.pair && c.oriented && c.l0 == (0.0, 0.0)
            dx = u[c.dofs[3]] - u[c.dofs[1]]; dy = u[c.dofs[4]] - u[c.dofs[2]]; r = hypot(dx, dy)
            if r > 3 * set.sign_length && r > 0          # turn the line onto the slip, keeping its sense
                sg = dx * c.line[1] + dy * c.line[2] < 0 ? -1.0 : 1.0
                c.line = (sg * dx / r, sg * dy / r)
            end
            _carry!(c, set, u, fc)
            continue
        end
        # in the cyclic form the spring stays a plain radial spring while it loads on the first branch of its backbone
        # (isotropic, no direction needed) and takes the line of its slip at the first commit past the first point of the
        # backbone, or at the first commit at which it has unloaded: Pinching4 unloads on its own path from any point,
        # so that from then on it carries a force at zero slip, which a radial spring cannot direct
        cyc = set.pair && c.l0 == (0.0, 0.0)
        if cyc ? (abs(c.deformation) > c.p4.inputs.strain1p || (!c.oriented && c.deformation < prev && prev > set.orient_tol)) : abs(c.deformation) > set.orient_tol
            if !c.oriented
                c.orient = c.direction; c.line = c.direction
                c.oriented = true
                cyc && _carry!(c, set, u, fc)
            elseif track && c.l0 == (0.0, 0.0)
                s = c.deformation < 0 ? -1.0 : 1.0
                c.orient = (s * c.direction[1], s * c.direction[2])
            end
        end
    end
    return set
end

"""
    connector_cyclic_state(set) -> n × 6 matrix

Committed state of every connector of a set in the cyclic form: deformation and force of the Pinching4 spring on the
line of the slip, 0, the force across the line, and the two components of the force of the connector on node j.
"""
function connector_cyclic_state(set::ConnectorSet)
    A = zeros(length(set.connectors), 6)
    for (i, c) in enumerate(set.connectors)
        fx = c.force * c.direction[1]; fy = c.force * c.direction[2]; lx, ly = c.line
        A[i, 1] = c.p4.Cstrain; A[i, 2] = c.p4.Cstress; A[i, 4] = -fx * ly + fy * lx; A[i, 5] = fx; A[i, 6] = fy
    end
    return A
end
const connector_pair_state = connector_cyclic_state      # earlier name

"Stored direction of each connector."
connector_orientations(set::ConnectorSet) = [c.orient for c in set.connectors]

"Signed deformation of each connector at the last evaluation."
connector_deformations(set::ConnectorSet) = [c.deformation for c in set.connectors]
"Spring force of each connector at the last evaluation (signed like the deformation)."
connector_forces(set::ConnectorSet) = [c.force for c in set.connectors]

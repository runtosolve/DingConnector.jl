using Test, DingConnector, LinearAlgebra
import Pinching4Model

function p4_inputs(Δ, F; d = Float64[], damage = false)
    r = (7.625445e-01, 7.665230e-02, 6.933533e-02)
    g = damage ? (0.3, 0.2, 0.1, 0.1, 0.5) : (0.0, 0.0, 0.0, 0.0, 0.0)
    return Pinching4Model.Inputs(
        d, "energy", Δ..., (-).(Δ)..., F..., (-).(F)..., r..., r...,
        g..., g..., g..., damage ? 10.0 : 0.0,
    )
end

# a power-actuated pin through 22 ga deck and a #12 sidelap screw, as calibrated for steel deck diaphragm models
const PAF = (Δ = [0.0004951, 0.0961536, 0.1651276, 0.6699982], F = [776.850, 1942.126, 1553.701, 631.717])
const SCREW = (Δ = [0.0069335, 0.1777538, 0.2383523, 0.5770474], F = [285.482, 713.704, 570.963, 142.741])

# Reference response from the incremental state interface used by the connector.
function drive(inputs, path; discard = false)
    s = Pinching4State(inputs)
    f = Float64[]
    for x in path
        discard && trial!(s, 2x + 0.01)          # a discarded trial must leave no trace
        F, _ = trial!(s, x)
        commit!(s)
        push!(f, F)
    end
    return f
end
interp(Δ, F, x) = (xs = [0.0; Δ]; fs = [0.0; F]; i = clamp(searchsortedlast(xs, x), 1, 4); fs[i] + (fs[i + 1] - fs[i]) * (x - xs[i]) / (xs[i + 1] - xs[i]))

@testset "Pinching4Model Real-array compatibility" begin
    inputs = p4_inputs(PAF.Δ, PAF.F)
    s = Pinching4State(inputs)
    @test s.envlpPosStrain isa Vector{Real}
    @test s.state3Strain isa Vector{Real}
    F, _ = trial!(s, 0.5 * PAF.Δ[1])
    @test F ≈ 0.5 * PAF.F[1]
    commit!(s)
    F, _ = trial!(s, PAF.Δ[2])
    @test F ≈ PAF.F[2]
    commit!(s)
    @test s.Cstrain == PAF.Δ[2]
    @test s.Cstress ≈ PAF.F[2]
end

@testset "Pinching4State: monotonic path, trials and cycles" begin
    for fst in (PAF, SCREW)
        inputs = p4_inputs(fst.Δ, fst.F)
        up = collect(range(0, fst.Δ[4]; length = 400))
        f = drive(inputs, up)
        @test f ≈ [interp(fst.Δ, fst.F, x) for x in up] rtol = 1.0e-10        # follows the backbone
        @test drive(inputs, up; discard = true) ≈ f
        @test drive(inputs, -up) ≈ -f                                          # symmetric backbone
        # a cycle: unloading is not along the backbone, reloading reaches the negative peak
        path = vcat(range(0, 1.2fst.Δ[2]; length = 100), range(1.2fst.Δ[2], -fst.Δ[2]; length = 200))
        g = drive(inputs, path)
        @test g ≈ drive(inputs, path; discard = true)
        @test g[150] < interp(fst.Δ, fst.F, path[150])                         # pinched unloading
        @test minimum(g) < -0.7 * fst.F[2]
        # with damage the cyclic envelope drops
        gd = drive(p4_inputs(fst.Δ, fst.F; damage = true), path)
        @test minimum(gd) > minimum(g)
    end
end

@testset "backbone and tangent" begin
    inputs = p4_inputs(PAF.Δ, PAF.F)
    @test backbone(inputs, PAF.Δ) ≈ PAF.F
    @test backbone(inputs, [0.5 * PAF.Δ[1]]) ≈ [0.5 * PAF.F[1]]
    for x in (0.0003, 0.05, 0.13, 0.4)        # tangent = slope of the backbone segment
        s = Pinching4State(inputs)
        F, k = trial!(s, x)
        h = 1.0e-7
        @test k ≈ (first(trial!(s, x + h)) - first(trial!(s, x - h))) / 2h rtol = 1.0e-5
    end
end

@testset "radial spring" begin
    inputs = p4_inputs(PAF.Δ, PAF.F)
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs; axial_dofs = (5, 6), k_axial = 1000.0)])
    u = zeros(6)
    # undeformed: isotropic initial stiffness
    r = zeros(6); K = Matrix(connector_residual_and_tangent!(r, set, u))
    k0 = PAF.F[1] / PAF.Δ[1]
    @test norm(r) == 0
    @test K[3:4, 3:4] ≈ k0 * I && K[1:2, 3:4] ≈ -k0 * I
    @test K[5:6, 5:6] ≈ [1000 -1000; -1000 1000]
    # the force follows the backbone in every direction, along the relative displacement
    for θ in (0.0, 0.7, 2.0, 3.5, 5.5), δ in (0.0002, 0.05, 0.09, 0.3)       # away from the backbone corners
        c = Connector((1, 2), (3, 4), inputs)
        s1 = ConnectorSet([c])
        u = [0.01, -0.02, 0.01 + δ * cos(θ), -0.02 + δ * sin(θ)]
        r = connector_residual!(zeros(4), s1, u)
        F = backbone(inputs, [δ])[1]
        @test r[3:4] ≈ F .* [cos(θ), sin(θ)]
        @test r[1:2] ≈ -r[3:4]
        @test connector_deformations(s1) ≈ [δ] && connector_forces(s1) ≈ [F]
        # consistent tangent
        r0 = zeros(4); K = Matrix(connector_residual_and_tangent!(r0, s1, u))
        h = 1.0e-8
        Kfd = hcat([(connector_residual!(zeros(4), s1, u + h * e) - connector_residual!(zeros(4), s1, u - h * e)) / 2h for e in eachcol(Matrix(1.0I, 4, 4))]...)
        @test K ≈ Kfd rtol = 1.0e-5
    end
end

@testset "load reversal uses the negative branch" begin
    inputs = p4_inputs(SCREW.Δ, SCREW.F)
    path = vcat(range(0, 0.3; length = 61), range(0.3, -0.3; length = 121), range(-0.3, 0.1; length = 81))
    ref = drive(inputs, path)            # the 1D spring along the same path
    dir = [cos(0.4), sin(0.4)]
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs)])
    fx = Float64[]
    for s in path
        u = vcat(zeros(2), s .* dir)
        r = connector_residual!(zeros(4), set, u)
        commit_connectors!(set, u)
        push!(fx, dot(r[3:4], dir))
        @test abs(r[3] * dir[2] - r[4] * dir[1]) < 1.0e-9       # force stays on the line of action
    end
    @test fx ≈ ref atol = 1.0e-8
    @test minimum(ref) < -0.7 * SCREW.F[2]                      # the negative branch was loaded
end

@testset "tracked orientation" begin
    # a tiny first slip along x (clamping noise), then a monotonic slip that turns to y
    inputs = p4_inputs(PAF.Δ, PAF.F)
    function run(track)
        set = ConnectorSet([Connector((1, 2), (3, 4), inputs)])
        u = [0.0, 0.0, 1.0e-6, 0.0]
        connector_residual!(zeros(4), set, u); commit_connectors!(set, u; track)
        F = Float64[]; δ = Float64[]
        for a in range(0.02, 0.4; length = 96)
            θ = min(a / 0.1, 1.0) * 100 * π / 180          # direction swings 100° from the first one
            u = [0.0, 0.0, a * cos(θ), a * sin(θ)]
            r = connector_residual!(zeros(4), set, u); commit_connectors!(set, u; track)
            push!(F, hypot(r[3], r[4])); push!(δ, connector_deformations(set)[1])
        end
        return F, δ
    end
    F, δ = run(true)
    @test all(>(0), δ)                                       # no sign change: the slip never reverses
    @test F ≈ [interp(PAF.Δ, PAF.F, a) for a in range(0.02, 0.4; length = 96)] rtol = 1.0e-8
    _, δu = run(false)
    @test any(<(0), δu)                                      # the UEL rule flips once the slip passes 90°

    # a true reversal still goes to the negative branch when tracking
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs)])
    for s in vcat(range(0.01, 0.2; length = 20), range(0.19, -0.2; length = 40))
        u = [0.0, 0.0, 0.6s, 0.8s]
        connector_residual!(zeros(4), set, u); commit_connectors!(set, u; track = true)
    end
    @test connector_deformations(set)[1] ≈ -0.2
end

@testset "tension-only axial spring" begin
    inputs = p4_inputs(PAF.Δ, PAF.F)
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs; axial_dofs = (5, 6), k_axial = 1000.0, k_axial_compression = 0.0)])
    r = zeros(6); connector_residual!(r, set, [0, 0, 0, 0, 0, 0.01])
    @test r[6] ≈ 10.0 && r[5] ≈ -10.0                         # node j pulled away: the spring resists
    r = zeros(6); K = connector_residual_and_tangent!(r, set, [0, 0, 0, 0, 0, -0.01])
    @test r[5] == 0 && r[6] == 0 && K[6, 6] == 0              # pushed together: nothing (contact's job)
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs; axial_dofs = (5, 6), k_axial = 1000.0)])
    r = zeros(6); connector_residual!(r, set, [0, 0, 0, 0, 0, -0.01])
    @test r[6] ≈ -10.0                                        # default: same stiffness both ways
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs; axial_dofs = (5, 6), k_axial = 1000.0, k_axial_compression = 0.0, axial_smoothing = 0.002)])
    r = zeros(6); K = connector_residual_and_tangent!(r, set, [0, 0, 0, 0, 0, 0.001])
    @test r[6] ≈ 1000 * 0.001^2 / 0.004 && K[6, 6] ≈ 500.0     # inside the smoothing length
    @test connector_residual_and_tangent!(zeros(6), set, zeros(6))[6, 6] ≈ 1.0     # tangent floor at zero elongation
    r = zeros(6); K = connector_residual_and_tangent!(r, set, [0, 0, 0, 0, 0, 0.01])
    @test r[6] ≈ 1000 * (0.01 - 0.001) && K[6, 6] ≈ 1000.0
end

using Ferrite, SparseArrays

@testset "Ferrite extension" begin
    grid = generate_grid(Quadrilateral, (2, 1))
    dh = DofHandler(grid); add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2); close!(dh)
    nd = node_dofs(dh, :u)
    @test size(nd) == (2, getnnodes(grid)) && sort(vec(nd)) == 1:ndofs(dh)
    cell = first(CellIterator(dh)); n1 = Ferrite.getnodes(cell)[1]
    @test nd[:, n1] == celldofs(cell)[1:2]
    # a fastener between two nodes that share no element
    xs = [n.x[1] for n in grid.nodes]; i = argmin(xs); j = argmax(xs)
    inputs = p4_inputs(PAF.Δ, PAF.F)
    c = Connector(nd, i, j, inputs)
    @test c.dofs == (nd[1, i], nd[2, i], nd[1, j], nd[2, j]) && c.axial_dofs == (0, 0)
    @test Connector(nd, i, j, inputs; plane = (2, 1), axis = 1, k_axial = 10.0).axial_dofs == (nd[1, i], nd[1, j])
    set = ConnectorSet([c])
    sp = init_sparsity_pattern(dh); add_sparsity_entries!(sp, dh); add_connector_entries!(sp, set)
    K = allocate_matrix(sp)
    u = zeros(ndofs(dh)); u[nd[1, j]] = 0.01
    r = zeros(ndofs(dh)); connector_residual_and_tangent!(K, r, set, u)
    r2 = zeros(ndofs(dh)); K2 = connector_residual_and_tangent!(r2, set, u)
    @test r ≈ r2 && K ≈ K2 && K[nd[1, i], nd[1, j]] != 0
    @test_throws ArgumentError connector_residual_and_tangent!(allocate_matrix(dh), zeros(ndofs(dh)), set, u)
end


@testset "a discarded trial that reverses the spring leaves no trace (damage active)" begin
    inputs = p4_inputs(PAF.Δ, PAF.F; damage = true)
    amps = [0.02, 0.06, 0.12, 0.25]
    tp = [0.0; reduce(vcat, [[a, -a] for a in amps]); 0.0]
    path = reduce(vcat, [collect(range(tp[i], tp[i + 1]; length = 201))[2:end] for i in 1:(length(tp) - 1)])
    function run(probe)
        s = Pinching4State(inputs); f = Float64[]
        for x in path
            probe && (trial!(s, 0.0); trial!(s, -x); trial!(s, 3x))      # trials of iterations that are thrown away
            push!(f, trial!(s, x)[1]); commit!(s)
        end
        return f
    end
    @test run(true) ≈ run(false) rtol = 1.0e-12
end

@testset "cyclic form" begin
    inputs = p4_inputs(PAF.Δ, PAF.F; damage = true)
    function drive2(path; cyclic = true)
        c = Connector((1, 2), (3, 4), inputs); set = ConnectorSet([c]; cyclic); u = zeros(4); f = NTuple{2, Float64}[]; Ks = NTuple{4, Float64}[]
        for (sx, sy) in path
            u[3] = sx; u[4] = sy
            r = zeros(4); K = connector_residual_and_tangent!(r, set, u)
            push!(f, (r[3], r[4])); push!(Ks, (K[3, 3], K[3, 4], K[4, 3], K[4, 4]))
            commit_connectors!(set, u; track = !cyclic)
        end
        return f, Ks
    end
    seg(tp, n = 300) = reduce(vcat, [collect(range(tp[i], tp[i + 1]; length = n + 1))[2:end] for i in 1:(length(tp) - 1)])
    amps = [0.003, 0.02, 0.06, 0.12, 0.3]
    x = seg([0.0; reduce(vcat, [[a, -a, a, -a] for a in amps]); 0.0])
    Fu = drive(inputs, x)
    for α in (0.0, 30.0, 77.0, 90.0, 200.0)                     # cyclic slip on a straight line: the uniaxial response
        f, = drive2([(s * cosd(α), s * sind(α)) for s in x])
        @test [q[1] * cosd(α) + q[2] * sind(α) for q in f] ≈ Fu atol = 1.0e-8
        @test maximum(abs(-q[1] * sind(α) + q[2] * cosd(α)) for q in f) < 1.0e-8
    end
    xm = collect(range(0, PAF.Δ[4]; length = 800))                # monotonic: the radial spring
    for α in (0.0, 45.0)
        p = [(s * cosd(α), s * sind(α)) for s in xm]
        fh, = drive2(p); fr, = drive2(p; cyclic = false)
        @test maximum(hypot(fh[i][1] - fr[i][1], fh[i][2] - fr[i][2]) for i in eachindex(p)) < 1.0e-8
    end
    for s0 in (0.005, 0.03), β in (15.0, 45.0, 90.0)             # a slip that turns after yield keeps the radial strength
        p = [[(s, 0.0) for s in range(0, s0; length = 101)]; [(s0 + s * cosd(β), s * sind(β)) for s in range(0, 0.3; length = 1201)[2:end]]]
        fh, = drive2(p); fr, = drive2(p; cyclic = false)
        @test maximum(hypot(q...) for q in fh) ≈ maximum(hypot(q...) for q in fr) rtol = 2.0e-3
    end
    # after yield and cycling: no force jump on paths that circle or just miss zero slip, and a positive definite tangent
    pre = [(s, 0.3s) for s in seg([0.0, 0.05, -0.05, 0.02])]
    k0 = PAF.F[1] / PAF.Δ[1]
    for path in ([(0.02 * cosd(a), 0.02 * sind(a) + 0.006 * cosd(a)) for a in 0:0.01:720],
                 reduce(vcat, [[(xx, 0.006 + 1.0e-5 * (-1)^k) for xx in (iseven(k) ? range(0.02, -0.02; length = 20001) : range(-0.02, 0.02; length = 20001))] for k in 0:3]))
        f, Ks = drive2([pre; path]); n = length(path); f = f[(end - n + 1):end]; Ks = Ks[(end - n + 1):end]
        jump = maximum(hypot(f[i][1] - f[i - 1][1], f[i][2] - f[i - 1][2]) / (k0 * hypot(path[i][1] - path[i - 1][1], path[i][2] - path[i - 1][2])) for i in 2:n)
        @test jump < 1.5
        @test all(K -> K[1] > 0 && K[1] * K[4] - ((K[2] + K[3]) / 2)^2 > 0, Ks[1:50:end])       # the symmetric part (a fading carried force adds a small unsymmetric part)
    end
    # consistent tangent
    c = Connector((1, 2), (3, 4), inputs); set = ConnectorSet([c]; cyclic = true); u = zeros(4)
    for (sx, sy) in pre; u[3] = sx; u[4] = sy; commit_connectors!(set, u); end
    for (sx, sy) in ((0.021, 0.004), (0.015, 0.009), (0.0193, 0.0061))
        u[3] = sx; u[4] = sy; r = zeros(4); K = connector_residual_and_tangent!(r, set, u); h = 1.0e-9
        for (col, d) in ((3, 3), (4, 4))
            up = copy(u); up[d] += h; um = copy(u); um[d] -= h; rp = zeros(4); rm = zeros(4)
            connector_residual!(rp, set, up); connector_residual!(rm, set, um)
            @test (rp[3:4] .- rm[3:4]) ./ 2h ≈ [K[3, col], K[4, col]] rtol = 1.0e-5 atol = 1.0e-3 * k0
        end
    end
    @test size(connector_cyclic_state(set)) == (1, 6)
end

@testset "cyclic form: the force at the start of an increment is the force at the end of the last one" begin
    inputs = p4_inputs(PAF.Δ, PAF.F; damage = true)
    c = Connector((1, 2), (3, 4), inputs); set = ConnectorSet([c]; cyclic = true); u = zeros(4); worst = 0.0
    seg(tp, n = 300) = reduce(vcat, [collect(range(tp[i], tp[i + 1]; length = n + 1))[2:end] for i in 1:(length(tp) - 1)])
    # yield, unload, then wander within 3 zero_slip of zero slip, off the line, and out again
    path = [[(s, 0.2s) for s in seg([0.0, 0.03, 0.001])]; [(0.001 * cosd(a), 0.0002 + 0.0012 * sind(a)) for a in 0:2:1080]; [(-s, 0.0002 + 0.3s) for s in seg([0.0, 0.02])]]
    for (sx, sy) in path
        u[3] = sx; u[4] = sy
        r = zeros(4); connector_residual!(r, set, u); commit_connectors!(set, u)
        r2 = zeros(4); connector_residual!(r2, set, u)                     # same displacements, after the commit
        hypot(sx, sy) <= 3 * 5.0e-4 && (worst = max(worst, hypot(r2[3] - r[3], r2[4] - r[4])))
    end
    @test worst < 1.0e-3                    # lb; was tens of lb with a stiffness that followed the committed state
end

@testset "cyclic form: reversal below the first backbone point" begin
    inputs = p4_inputs(PAF.Δ, PAF.F; damage = true); k0 = PAF.F[1] / PAF.Δ[1]; a = 0.6 * PAF.Δ[1]
    c = Connector((1, 2), (3, 4), inputs); set = ConnectorSet([c]; cyclic = true); u = zeros(4)
    # load to 60% of the first point, come back and pass zero slip off the line, twice
    path = [[(s, 0.0) for s in range(0, a; length = 201)]; [(a * cosd(t), 0.05a * sind(t)) for t in 0.25:0.25:720]]
    f = NTuple{2, Float64}[]
    for (sx, sy) in path
        u[3] = sx; u[4] = sy; r = zeros(4); connector_residual!(r, set, u); push!(f, (r[3], r[4])); commit_connectors!(set, u)
    end
    @test c.oriented
    jump = maximum(hypot(f[i][1] - f[i - 1][1], f[i][2] - f[i - 1][2]) / (k0 * hypot(path[i][1] - path[i - 1][1], path[i][2] - path[i - 1][2])) for i in 2:length(path))
    @test jump < 1.5
    # the uniaxial response on a straight line, at an angle
    x = reduce(vcat, [collect(range(p, q; length = 301))[2:end] for (p, q) in ((0.0, a), (a, -a), (-a, 1.5a), (1.5a, -3a), (-3a, 0.0))])
    c2 = Connector((1, 2), (3, 4), inputs); set2 = ConnectorSet([c2]; cyclic = true); g = Float64[]
    for s in x
        u[3] = s * cosd(40); u[4] = s * sind(40); r = zeros(4); connector_residual!(r, set2, u); push!(g, r[3] * cosd(40) + r[4] * sind(40)); commit_connectors!(set2, u)
    end
    @test g ≈ drive(inputs, x) atol = 1.0e-8
end

@testset "cyclic form: no force jump at a commit, on any path" begin
    inputs = p4_inputs(PAF.Δ, PAF.F; damage = true); k0 = PAF.F[1] / PAF.Δ[1]
    c = Connector((1, 2), (3, 4), inputs); set = ConnectorSet([c]; cyclic = true); u = zeros(4)
    seg(tp, n) = reduce(vcat, [[(tp[i][1] + (tp[i + 1][1] - tp[i][1]) * t, tp[i][2] + (tp[i + 1][2] - tp[i][2]) * t) for t in range(0, 1; length = n + 1)[2:end]] for i in 1:(length(tp) - 1)])
    # yield, come back to near zero slip, leave sideways in coarse steps, turn sharply, reverse, cross zero off the line
    path = seg([(0.0, 0.0), (0.04, 0.0), (0.0004, 0.0002), (0.0004, 0.004), (0.02, 0.004), (0.02, -0.03), (-0.05, 0.01), (0.001, 0.0012), (-0.001, -0.02), (0.08, 0.0)], 23)
    worst = 0.0; fmax = 0.0
    for (sx, sy) in path
        u[3] = sx; u[4] = sy
        r = zeros(4); connector_residual!(r, set, u); commit_connectors!(set, u)
        r2 = zeros(4); connector_residual!(r2, set, u)
        worst = max(worst, hypot(r2[3] - r[3], r2[4] - r[4])); fmax = max(fmax, hypot(r[3], r[4]))
    end
    @test worst < 1.0e-8
    @test fmax < 1.25 * PAF.F[2]                  # the force stays near the backbone
    # the tangent is consistent where a carried force is fading
    g = hypot(c.p4t.Tstrain, c.p4t.Tstress); h = 1.0e-9
    for (ox, oy) in ((2.0e-4, 1.0e-4), (-1.0e-3, 2.0e-3), (0.0, 0.0))
        v = copy(u); v[3] += ox; v[4] += oy; r = zeros(4); K = connector_residual_and_tangent!(r, set, v)
        for d in (3, 4)
            vp = copy(v); vp[d] += h; vm = copy(v); vm[d] -= h; rp = zeros(4); rm = zeros(4)
            connector_residual!(rp, set, vp); connector_residual!(rm, set, vm)
            @test (rp[3:4] .- rm[3:4]) ./ 2h ≈ [K[3, d], K[4, d]] rtol = 1.0e-4 atol = 1.0e-3 * k0
        end
    end
end

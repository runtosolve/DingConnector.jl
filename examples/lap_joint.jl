# Two sheets joined by three fasteners, cycled in shear: a plane-stress Ferrite model with the connectors
# as the only coupling between the sheets.
include("common.jl")
using Ferrite, SparseArrays, LinearAlgebra

# Two 2 in × 8 in sheets (plane stress, 0.03 in thick) overlapping over 4 in, with separate nodes.
L, b, t = 8.0, 2.0, 0.03
E, ν = 29.5e6, 0.3
nx, ny = 16, 4
function sheet(x0)
    g = generate_grid(Quadrilateral, (nx, ny), Ferrite.Vec((x0, 0.0)), Ferrite.Vec((x0 + L, b)))
    return g.nodes, g.cells
end
nodesA, cellsA = sheet(0.0)
nodesB, cellsB = sheet(L / 2)
nA = length(nodesA)
cellsB = [Quadrilateral(c.nodes .+ nA) for c in cellsB]
grid = Grid([cellsA; cellsB], [nodesA; nodesB])
dh = DofHandler(grid); add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2); close!(dh)
nd = node_dofs(dh, :u)

# three fasteners at the quarter points of the overlap, between coincident nodes of the two sheets
function node_at(nodes, x, y)
    findfirst(n -> isapprox(n.x[1], x; atol = 1e-9) && isapprox(n.x[2], y; atol = 1e-9), nodes)
end
inputs = fastener(SCREW.Δ, SCREW.F; damage = true)
fasteners = [(node_at(nodesA, x, b / 2), nA + node_at(nodesB, x, b / 2)) for x in (L / 2 + 1.0, L / 2 + 2.0, L / 2 + 3.0)]
set = ConnectorSet([Connector(nd, i, j, inputs) for (i, j) in fasteners]; cyclic = true)

# plane-stress stiffness of the sheets
λ = E * ν / ((1 + ν) * (1 - 2ν)); μ = E / (2(1 + ν)); λ̄ = 2λ * μ / (λ + 2μ)
C = SymmetricTensor{4, 2}((i, j, k, l) -> λ̄ * (i == j) * (k == l) + μ * ((i == k) * (j == l) + (i == l) * (j == k)))
cv = CellValues(QuadratureRule{RefQuadrilateral}(2), Lagrange{RefQuadrilateral, 1}()^2)
sp = init_sparsity_pattern(dh); add_sparsity_entries!(sp, dh); add_connector_entries!(sp, set)
Kel = allocate_matrix(sp)
let assembler = start_assemble(Kel), ke = zeros(8, 8)
    for cell in CellIterator(dh)
        reinit!(cv, cell); fill!(ke, 0)
        for q in 1:getnquadpoints(cv)
            dΩ = getdetJdV(cv, q) * t
            for i in 1:8, j in 1:8
                ke[i, j] += (shape_symmetric_gradient(cv, q, i) ⊡ C ⊡ shape_symmetric_gradient(cv, q, j)) * dΩ
            end
        end
        assemble!(assembler, celldofs(cell), ke)
    end
end

# sheet A clamped at x = 0, sheet B pulled at x = 1.5 L by a prescribed slip Δ(t)
ch = ConstraintHandler(dh)
left = Set(n for (n, node) in enumerate(grid.nodes) if n <= nA && node.x[1] ≈ 0.0)
right = Set(n for (n, node) in enumerate(grid.nodes) if n > nA && node.x[1] ≈ 1.5L)
add!(ch, Dirichlet(:u, left, (x, t) -> [0.0, 0.0], [1, 2]))
add!(ch, Dirichlet(:u, right, (x, t) -> [t, 0.0], [1, 2]))
close!(ch)

amplitudes = [0.01, 0.05, 0.1, 0.2]
turning = [0.0; reduce(vcat, [[a, -a] for a in amplitudes]); 0.0]
history = reduce(vcat, [collect(range(turning[i], turning[i + 1]; length = 41))[2:end] for i in 1:length(turning)-1])

u = zeros(ndofs(dh)); K = copy(Kel); r = zeros(ndofs(dh))
loads = Float64[]; snapshot = zeros(ndofs(dh)); snapshot_forces = NTuple{2, Float64}[]
peak = 7 * 40                                           # end of the excursion to +0.2 in
for (step, Δ) in enumerate(history)
    Ferrite.update!(ch, Δ); apply!(u, ch)
    for iter in 1:30
        copyto!(K, Kel); mul!(r, Kel, u)
        connector_residual_and_tangent!(K, r, set, u)
        apply_zero!(K, r, ch)
        norm(r) < 1e-6 * E * t && break
        u .-= K \ r
    end
    commit_connectors!(set, u)
    mul!(r, Kel, u); connector_residual!(r, set, u)
    push!(loads, sum(r[nd[1, n]] for n in right))       # force applied to sheet B
    if step == peak
        snapshot .= u
        append!(snapshot_forces, [(c.force * c.direction[1], c.force * c.direction[2]) for c in set.connectors])
    end
end

fig = Figure(size = (900, 520))
ax1 = Axis(fig[1, 1:2]; xlabel = "x (in)", ylabel = "y (in)", title = "Sheets at +0.2 in slip (displacements ×5, sheet B drawn above sheet A) and the fastener forces", aspect = DataAspect())
uplot = snapshot; scale = 5.0
for (cells, offset, color) in ((cellsA, 0.0, (:steelblue, 0.35)), (cellsB, b + 0.5, (:darkorange, 0.35)))
    for c in cells
        xs = [grid.nodes[n].x[1] + scale * uplot[nd[1, n]] for n in c.nodes]
        ys = [grid.nodes[n].x[2] + offset + scale * uplot[nd[2, n]] for n in c.nodes]
        poly!(ax1, Point2f.(xs, ys); color = color, strokecolor = :black, strokewidth = 0.5)
    end
end
for (k, (i, j)) in enumerate(fasteners)
    xi = grid.nodes[i].x[1] + scale * uplot[nd[1, i]]; xj = grid.nodes[j].x[1] + scale * uplot[nd[1, j]]
    lines!(ax1, [xi, xj], [b / 2, b + 0.5 + b / 2]; color = :black, linestyle = :dot, linewidth = 1)
    scatter!(ax1, [xi, xj], [b / 2, b + 0.5 + b / 2]; color = :black, markersize = 8)
    fx, fy = snapshot_forces[k]                          # force on sheet B; the opposite on sheet A
    arrows2d!(ax1, [xj, xi], [b + 0.5 + b / 2, b / 2], [fx, -fx] ./ 500, [fy, -fy] ./ 500; color = :firebrick, shaftwidth = 2, tipwidth = 8, tiplength = 8)
end
ax2 = Axis(fig[2, 1:2]; xlabel = "slip of the pulled edge (in)", ylabel = "joint force (lb)", title = "Joint response")
lines!(ax2, history, loads)
save(joinpath(ASSETS, "lap_joint.png"), fig; px_per_unit = 2)
println("lap joint: peak force ", maximum(loads), " lb, ", length(history), " increments")

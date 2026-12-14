module DingConnectorFerriteExt

using DingConnector, Ferrite

function DingConnector.node_dofs(dh::Ferrite.AbstractDofHandler, field::Symbol = :u)
    grid = Ferrite.get_grid(dh)
    nn = getnnodes(grid)
    table = Matrix{Int}(undef, 0, 0)
    found = false
    for sdh in dh.subdofhandlers
        field in Ferrite.getfieldnames(sdh) || continue
        found = true
        dr = dof_range(sdh, field)
        for cell in CellIterator(sdh)
            nodes = Ferrite.getnodes(cell); cd = celldofs(cell)
            length(dr) % length(nodes) == 0 || throw(ArgumentError("field $field is not a nodal (first-order Lagrange) field on this cell type"))
            nc = length(dr) ÷ length(nodes)
            isempty(table) && (table = zeros(Int, nc, nn))
            size(table, 1) == nc || throw(ArgumentError("field $field has a different number of components in different subdomains"))
            for (a, n) in enumerate(nodes), c in 1:nc
                table[c, n] = cd[dr[nc * (a - 1) + c]]
            end
        end
    end
    found || throw(ArgumentError("the DofHandler has no field $field"))
    return table
end

function DingConnector.add_connector_entries!(pattern::Ferrite.AbstractSparsityPattern, set::ConnectorSet)
    for (i, j) in connector_dof_pairs(set)
        Ferrite.add_entry!(pattern, i, j)
    end
    return pattern
end

end

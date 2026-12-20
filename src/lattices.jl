function _grid(names::Vector, dims::NTuple{N, Int}, periodic::Bool) where {N}
    all(>=(0), dims) || throw(ArgumentError("grid dimensions must be non-negative"))
    adj = [Int[] for _ in 1:prod(dims)]
    linear = LinearIndices(dims)
    stride = 1
    for d in 1:N
        len = dims[d]
        for I in CartesianIndices(dims)
            i = linear[I]
            if I[d] < len
                j = i + stride
            elseif periodic && len > 2
                j = i - (len - 1) * stride
            else
                continue
            end
            push!(adj[i], j)
            push!(adj[j], i)
        end
        stride *= len
    end
    foreach(sort!, adj)
    return _from_adjacency(names, adj)
end

"""
    grid(dims; periodic = false)
    grid(dim::Integer; periodic = false)

A hypercubic grid of size `dims`, with each vertex named by its coordinate tuple. A single
integer gives a chain on the vertices `1:dim`. `periodic = true` joins up the boundaries.
"""
function grid(dims::Tuple{Vararg{Integer}}; periodic::Bool = false)
    dims = map(Int, dims)
    return _grid(vec(map(Tuple, CartesianIndices(dims))), dims, periodic)
end
grid(dims::AbstractVector{<:Integer}; kwargs...) = grid(Tuple(dims); kwargs...)
grid(dim::Integer; periodic::Bool = false) = _grid(collect(1:Int(dim)), (Int(dim),), periodic)

"""
    chain(n)

The path on the vertices `1:n`.
"""
chain(n::Integer) = grid(n)

"""
    ring(n)

The cycle on the vertices `1:n`.
"""
ring(n::Integer) = grid(n; periodic = true)

"""
    comb_tree(dims::Tuple)
    comb_tree(tooth_lengths::AbstractVector{<:Integer})

A comb with `dims[1]` teeth of length `dims[2]`, or teeth of the given lengths. Vertex
`(jx, jy)` is the `jy`th vertex of tooth `jx`, and the `(jx, 1)` vertices form the backbone.
"""
comb_tree(dims::Tuple{Integer, Integer}) = comb_tree(fill(Int(dims[2]), dims[1]))
function comb_tree(tooth_lengths::AbstractVector{<:Integer})
    all(>(0), tooth_lengths) || throw(ArgumentError("tooth lengths must be positive"))
    nx, ny = length(tooth_lengths), maximum(tooth_lengths; init = 0)
    vs = [(jx, jy) for jy in 1:ny for jx in 1:nx if jy <= tooth_lengths[jx]]
    backbone = [(jx, 1) => (jx + 1, 1) for jx in 1:(nx - 1)]
    teeth = [(jx, jy) => (jx, jy + 1) for jx in 1:nx for jy in 1:(tooth_lengths[jx] - 1)]
    return Graph{Tuple{Int, Int}}(vs, vcat(backbone, teeth))
end

"""
    hexagonal_lattice(m, n; periodic = false)

A hexagonal tiling with `m` rows and `n` columns of hexagons, each vertex named by its
coordinate tuple. `periodic = true` tiles the torus instead. Follows the NetworkX generator
`hexagonal_lattice_graph`.
"""
function hexagonal_lattice(m::Integer, n::Integer; periodic::Bool = false)
    M = 2 * m
    rows, cols = 1:(M + 2), 1:(n + 1)
    if periodic && (isodd(n) || m < 2 || n < 2)
        throw(ArgumentError("a periodic hexagonal lattice needs m > 1, n > 1 and n even"))
    end
    vs = [(j, i) for i in cols for j in rows]
    col_edges = [(j, i) => (j + 1, i) for i in cols for j in 1:(M + 1)]
    row_edges = [(j, i) => (j, i + 1) for i in 1:n for j in rows if isodd(i) == isodd(j)]
    g = Graph{Tuple{Int, Int}}(vs, vcat(col_edges, row_edges))
    remove_vertex!(g, (M + 2, 1))
    remove_vertex!(g, ((M + 1) * (n % 2) + 1, n + 1))
    if periodic
        for i in 1:n
            merge_vertices!(g, [(1, i), (M + 1, i)])
        end
        for i in 2:(n + 1)
            merge_vertices!(g, [(2, i), (M + 2, i)])
        end
        for j in 2:M
            merge_vertices!(g, [(j, 1), (j, n + 1)])
        end
        remove_vertex!(g, (M + 1, n + 1))
    end
    return g
end

"""
    triangular_lattice(m, n; periodic = false)

A tiling by equilateral triangles with `m` rows and `n` columns of triangles, each vertex named
by its coordinate tuple. `periodic = true` tiles the torus instead. Follows the NetworkX
generator `triangular_lattice_graph`.
"""
function triangular_lattice(m::Integer, n::Integer; periodic::Bool = false)
    N = (n + 1) ÷ 2
    rows, cols = 1:(m + 1), 1:(N + 1)
    if periodic && (n < 5 || m < 3)
        throw(ArgumentError("a periodic triangular lattice needs m > 2 and n > 4"))
    end
    vs = [(j, i) for i in cols for j in rows]
    es = vcat(
        [(j, i) => (j, i + 1) for j in rows for i in 1:N],
        [(j, i) => (j + 1, i) for j in 1:m for i in cols],
        [(j, i) => (j + 1, i + 1) for j in 2:2:m for i in 1:N],
        [(j, i + 1) => (j + 1, i) for j in 1:2:m for i in 1:N],
    )
    g = Graph{Tuple{Int, Int}}(vs, es)
    if periodic
        for i in cols
            merge_vertices!(g, [(1, i), (m + 1, i)])
        end
        for j in 1:m
            merge_vertices!(g, [(j, 1), (j, N + 1)])
        end
    elseif isodd(n)
        remove_vertices!(g, [(j, N + 1) for j in 2:2:(m + 1)])
    end
    return g
end

"""
    heavy_hexagonal_lattice(nx, ny)

A heavy-hexagonal lattice with `nx` columns and `ny` rows of heavy hexagons: the hexagonal
lattice with an extra vertex in the middle of every edge. The hexagon corners sit at odd
coordinates and the extra vertices halfway between them.
"""
function heavy_hexagonal_lattice(nx::Integer, ny::Integer)
    g = rename_vertices(v -> (2 * v[1] - 1, 2 * v[2] - 1), hexagonal_lattice(nx, ny))
    for e in collect(edges(g))
        u, v = src(e), dst(e)
        middle = ((u[1] + v[1]) ÷ 2, (u[2] + v[2]) ÷ 2)
        remove_edge!(g, u, v)
        add_edge!(g, u, middle)
        add_edge!(g, middle, v)
    end
    return g
end

# g less every (even, even) vertex
_without_even_even(g::Graph) = subgraph(g, filter(v -> !all(iseven, v), vertices(g)))

"""
    lieb_lattice(nx, ny; periodic = false)

A Lieb lattice: the `nx` by `ny` square grid less its (even, even) vertices. `nx` and `ny` must
be odd, or even when `periodic`.
"""
function lieb_lattice(nx::Integer, ny::Integer; periodic::Bool = false)
    (periodic ? iseven(nx) && iseven(ny) : isodd(nx) && isodd(ny)) ||
        throw(ArgumentError("a Lieb lattice needs odd nx and ny, or even ones when periodic"))
    return _without_even_even(grid((nx, ny); periodic))
end

"""
    kagome_lattice(nx, ny)

A kagome lattice with `nx` columns and `ny` rows of three-site unit cells.
"""
function kagome_lattice(nx::Integer, ny::Integer)
    # a square grid with one diagonal per square is a triangular lattice, and the kagome
    # lattice is that less every (even, even) vertex
    g = grid((2 * nx + 1, 2 * ny + 1))
    add_edges!(g, ((i, j) => (i + 1, j + 1) for i in 1:(2 * nx) for j in 1:(2 * ny)))
    return _without_even_even(g)
end

"""
    penrose_tiling(ngenerations)

A Penrose rhombus (P3) tiling, deflated `ngenerations` times, filling the decagon inscribed in
the unit circle. The vertices are named by their (x, y) positions.
"""
function penrose_tiling(ngenerations::Integer)
    φ = (1 + sqrt(5)) / 2
    # Robinson triangles (kind, A, B, C): kind 0 halves a thin rhombus, kind 1 a thick one
    triangles = Tuple{Int, ComplexF64, ComplexF64, ComplexF64}[]
    for i in 0:9
        b, c = cis((2i - 1) * π / 10), cis((2i + 1) * π / 10)
        iseven(i) && ((b, c) = (c, b))
        push!(triangles, (0, 0.0im, b, c))
    end
    for _ in 1:ngenerations
        next = empty(triangles)
        for (kind, a, b, c) in triangles
            if kind == 0
                p = a + (b - a) / φ
                push!(next, (0, c, p, b), (1, p, c, a))
            else
                q = b + (a - b) / φ
                r = b + (c - b) / φ
                push!(next, (1, r, c, a), (1, q, r, b), (0, r, q, a))
            end
        end
        triangles = next
    end
    # the same point is reached along different deflation paths, so merge on a fine grid
    scale = 1.0e8
    seen = Dict{Tuple{Int, Int}, Tuple{Float64, Float64}}()
    function name(z)
        k = (round(Int, real(z) * scale), round(Int, imag(z) * scale))
        for di in -1:1, dj in -1:1
            haskey(seen, (k[1] + di, k[2] + dj)) && return seen[(k[1] + di, k[2] + dj)]
        end
        seen[k] = (round(real(z); digits = 8), round(imag(z); digits = 8))
        return seen[k]
    end
    # each triangle contributes its two legs C–A and A–B; the base B–C is the rhombus diagonal
    es = Set{NTuple{2, NTuple{2, Float64}}}()
    for (_, a, b, c) in triangles
        na, nb, nc = name(a), name(b), name(c)
        push!(es, minmax(nc, na), minmax(na, nb))
    end
    return Graph{NTuple{2, Float64}}((), (u => v for (u, v) in sort!(collect(es))))
end

"""
    interaction_graph(supports; vertices = unique(Iterators.flatten(supports)))

The graph on `vertices` with an edge for every pair in `supports`, a collection of collections
of vertices. Entries that are not pairs, such as the supports of single-site gates, add no edge.
"""
function interaction_graph(supports; vertices = unique(Iterators.flatten(supports)))
    g = Graph(collect(vertices))
    for vs in supports
        length(vs) == 2 && add_edge!(g, first(vs), last(vs))
    end
    return g
end

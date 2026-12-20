# Planar embeddings read off a straight-line drawing of the graph.
# Every dart u → v has one face on its left. Inner faces are traced counterclockwise, the outer
# face clockwise; around v the polygon alternates edge (v, uᵢ) and the face left of v → uᵢ.

"""
    PlanarEmbedding

A connected planar graph with a straight-line drawing: vertex positions, the counterclockwise
neighbour order around each vertex, and the faces. Inner faces are numbered `1:length(faces(emb))`,
the outer face is `0`. Build with [`planar_embedding`](@ref).
"""
struct PlanarEmbedding{V, G <: AbstractGraph{V}}
    graph::G
    positions::Dict{V, NTuple{2, Float64}}
    rotation::Dict{V, Vector{V}}           # neighbours of each vertex, counterclockwise
    faces::Vector{Vector{V}}               # inner faces as counterclockwise vertex walks
    outer::Vector{V}                       # the outer face's boundary walk (clockwise)
    dart_face::Dict{Tuple{V, V}, Int}      # face to the left of the dart u → v (0: outer)
end

graph(emb::PlanarEmbedding) = emb.graph
positions(emb::PlanarEmbedding) = emb.positions
faces(emb::PlanarEmbedding) = emb.faces
outer_face(emb::PlanarEmbedding) = emb.outer

# Positions of the vertices in the order of `names`: read off the names themselves when none are
# given, which then have to be (x, y) pairs of numbers.
function _positions(names::Vector, ::Nothing)
    all(v -> v isa Tuple && length(v) == 2 && all(x -> x isa Real, v), names) || throw(ArgumentError(
        "planar_embedding: the vertex names are not (x, y) coordinates; pass `positions` " *
            "(a dictionary vertex => (x, y)) explicitly"
    ))
    return NTuple{2, Float64}[(Float64(v[1]), Float64(v[2])) for v in names]
end
function _positions(names::Vector, positions)
    return NTuple{2, Float64}[(Float64(positions[v][1]), Float64(positions[v][2])) for v in names]
end

"""
    planar_embedding(g; positions)

Build the planar embedding of a connected graph from a straight-line drawing of it.
Errors if the drawing is not planar (crossing edges, a vertex on an edge, or coincident vertices).

# Arguments
- `g::AbstractGraph`: The connected graph.

# Keyword Arguments
- `positions`: Dictionary `vertex => (x, y)`. Defaults to the vertex names, which must then be 2-tuples of numbers.

# Returns
- `PlanarEmbedding`: The embedding.
"""
function planar_embedding(g::AbstractGraph{V}; positions = nothing) where {V}
    h = graph(g)
    is_connected(h) || throw(ArgumentError("planar_embedding: the graph is not connected"))
    names, adj = h.names, h.adj
    n = length(names)
    pos = _positions(names, positions)
    _check_drawing(names, adj, pos)
    # The work is done on vertex positions in the graph and on darts numbered 1:2E, the darts
    # out of vertex i being offset[i] .+ (1:degree), counterclockwise.
    rotation = [sort(a; by = j -> atan(pos[j][2] - pos[i][2], pos[j][1] - pos[i][1])) for (i, a) in enumerate(adj)]
    offset = zeros(Int, n)
    for i in 2:n
        offset[i] = offset[i - 1] + length(rotation[i - 1])
    end
    ndarts = 2 * h.nedges
    tail, head, reversed = Vector{Int}(undef, ndarts), Vector{Int}(undef, ndarts), Vector{Int}(undef, ndarts)
    @inbounds for i in 1:n, (k, j) in enumerate(rotation[i])
        d = offset[i] + k
        tail[d], head[d] = i, j
        reversed[d] = offset[j] + findfirst(==(i), rotation[j])
    end
    # Trace the face to the left of every dart: from u → v continue with v → w, w the neighbour of v
    # just before u in counterclockwise order (the sharpest left turn).
    walk_of = zeros(Int, ndarts)
    walks = Vector{Int}[]
    @inbounds for first_dart in 1:ndarts
        walk_of[first_dart] == 0 || continue
        walk = Int[]
        d = first_dart
        while walk_of[d] == 0
            walk_of[d] = length(walks) + 1
            push!(walk, tail[d])
            v = head[d]
            d = offset[v] + mod1(reversed[d] - offset[v] - 1, length(rotation[v]))
        end
        push!(walks, walk)
    end
    positions_by_name = Dict{V, NTuple{2, Float64}}(zip(names, pos))
    rotation_by_name = Dict{V, Vector{V}}(names[i] => names[rotation[i]] for i in 1:n)
    if n == 1
        return PlanarEmbedding{V, typeof(g)}(g, positions_by_name, rotation_by_name, Vector{V}[], V[only(names)], Dict{Tuple{V, V}, Int}())
    end
    # The outer walk runs clockwise (negative area; zero for a tree, whose one walk is the outer
    # face); every inner walk runs counterclockwise.
    areas = [_signed_area(w, pos) for w in walks]
    outer = argmin(areas)
    all(i -> i == outer || areas[i] > 0, eachindex(areas)) ||
        error("planar_embedding: more than one face walk is not counterclockwise")
    # inner faces are numbered in the order found, the outer face is 0
    number(w) = w == outer ? 0 : w - (w > outer)
    inner = Vector{V}[names[walks[w]] for w in eachindex(walks) if w != outer]
    dart_face = Dict{Tuple{V, V}, Int}()
    sizehint!(dart_face, ndarts)
    @inbounds for d in 1:ndarts
        dart_face[(names[tail[d]], names[head[d]])] = number(walk_of[d])
    end
    return PlanarEmbedding{V, typeof(g)}(g, positions_by_name, rotation_by_name, inner, names[walks[outer]], dart_face)
end

function _signed_area(walk, pos)
    area = 0.0
    @inbounds for i in eachindex(walk)
        p, q = pos[walk[i]], pos[walk[mod1(i + 1, length(walk))]]
        area += p[1] * q[2] - q[1] * p[2]
    end
    return area / 2
end

orientation(p, q, r) = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])

# r on the closed segment p–q (assumes collinear)
on_segment(p, q, r) = min(p[1], q[1]) <= r[1] <= max(p[1], q[1]) && min(p[2], q[2]) <= r[2] <= max(p[2], q[2])

# Planarity of the straight-line drawing: distinct points, no vertex inside an edge, no two edges
# crossing. Edges are bucketed on a uniform grid of cells about one typical edge length wide, so
# only nearby pairs are tested.
function _check_drawing(names, adj, pos)
    allunique(pos) || throw(ArgumentError("planar_embedding: two vertices share a position"))
    es = Tuple{Int, Int}[(i, j) for (i, a) in enumerate(adj) for j in a if j > i]
    isempty(es) && return nothing
    len(e) = hypot(pos[e[1]][1] - pos[e[2]][1], pos[e[1]][2] - pos[e[2]][2])
    h = max(sum(len, es) / length(es), eps())
    cell(p) = (floor(Int, p[1] / h), floor(Int, p[2] / h))
    function cells(p, q)
        (i1, j1), (i2, j2) = cell(p), cell(q)
        return Iterators.product(min(i1, i2):max(i1, i2), min(j1, j2):max(j1, j2))
    end
    edges_in = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (k, (a, b)) in enumerate(es), c in cells(pos[a], pos[b])
        push!(get!(() -> Int[], edges_in, c), k)
    end
    vertices_in = Dict{Tuple{Int, Int}, Vector{Int}}()
    for v in eachindex(pos)
        push!(get!(() -> Int[], vertices_in, cell(pos[v])), v)
    end
    none = Int[]
    for (k, (a, b)) in enumerate(es)
        p, q = pos[a], pos[b]
        for c in cells(p, q)
            for v in get(vertices_in, c, none)
                (v == a || v == b) && continue
                r = pos[v]
                iszero(orientation(p, q, r)) && on_segment(p, q, r) && throw(ArgumentError(
                    "planar_embedding: vertex $(names[v]) lies on the edge $(names[a]) – $(names[b])"))
            end
            for k2 in get(edges_in, c, none)
                k2 <= k && continue
                c2, d2 = es[k2]
                (c2 == a || c2 == b || d2 == a || d2 == b) && continue      # edges sharing an endpoint
                r, s = pos[c2], pos[d2]
                o1, o2, o3, o4 = orientation(p, q, r), orientation(p, q, s), orientation(r, s, p), orientation(r, s, q)
                if (o1 * o2 < 0) && (o3 * o4 < 0)
                    throw(ArgumentError("planar_embedding: the edges $(names[a]) – $(names[b]) and $(names[c2]) – $(names[d2]) cross"))
                end
            end
        end
    end
    return nothing
end

"""
    vertex_polygon(emb, v)

Get the polygon surrounding vertex `v` in the planar embedding.

# Arguments
- `emb::PlanarEmbedding`: The planar embedding.
- `v`: The vertex.

# Returns
- `Vector`: `(u, f)` pairs in counterclockwise order, one per incident edge, with `u` the neighbour
  across the edge and `f` the face between that edge and the next one (`0` for the outer face).
"""
function vertex_polygon(emb::PlanarEmbedding, v)
    return [(u, emb.dart_face[(v, u)]) for u in emb.rotation[v]]
end

"""
    face_vertices(emb, f)

The counterclockwise vertex walk of face `f` (`0`: the outer face, clockwise).
"""
face_vertices(emb::PlanarEmbedding, f::Integer) = f == 0 ? emb.outer : emb.faces[f]

"""
    face_of_dart(emb, u, v)

The face to the left of the directed edge `u → v` (`0`: the outer face).
"""
face_of_dart(emb::PlanarEmbedding, u, v) = emb.dart_face[(u, v)]

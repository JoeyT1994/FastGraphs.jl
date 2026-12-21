using FastSimpleGraphs
using Random
using Test

# Independent, slow references for the checks below
function reference_distances(g, s)
    dist = Dict(s => 0)
    frontier = [s]
    while !isempty(frontier)
        next = empty(frontier)
        for u in frontier, w in neighbors(g, u)
            haskey(dist, w) && continue
            dist[w] = dist[u] + 1
            push!(next, w)
        end
        frontier = next
    end
    return dist
end

function random_graph(rng, n, m)
    g = Graph(1:n)
    while nedges(g) < m
        u, v = rand(rng, 1:n), rand(rng, 1:n)
        u == v || add_edge!(g, u, v)
    end
    return g
end

function is_proper_coloring(g, layers, es = collect(edges(g)))
    seen = Set{Tuple{Any, Any}}()
    for layer in layers
        used = Set()
        for e in layer
            has_edge(g, e) || return false
            (src(e) in used || dst(e) in used) && return false
            push!(used, src(e), dst(e))
            push!(seen, (src(e), dst(e)))
        end
    end
    return length(seen) == length(es) && all(e -> (src(e), dst(e)) in seen, es)
end

struct Wrapped{V} <: AbstractGraph{V}
    inner::Graph{V}
end
FastSimpleGraphs.graph(w::Wrapped) = w.inner

petersen() = Graph(1:10, [[i => mod1(i + 1, 5) for i in 1:5]; [i => i + 5 for i in 1:5]; [i + 5 => mod1(i + 2, 5) + 5 for i in 1:5]])
complete(n) = Graph(1:n, [i => j for i in 1:n for j in (i + 1):n])

@testset "FastSimpleGraphs" begin
    @testset "Edge" begin
        e = Edge("a" => "b")
        @test e isa Edge{String}
        @test src(e) == "a" && dst(e) == "b"
        @test reverse(e) == Edge("b", "a") != e
        @test Edge((1, 1), (2.0, 1.0)) == Edge((1, 1) => (2, 1))
        @test hash(Edge{Any}(1, 2)) == hash(Edge(1, 2))
        @test length(unique([Edge([1], [2]), Edge([1], [2])])) == 1
        @test convert(Edge{Any}, Edge(1, 2)) isa Edge{Any}
        @test Pair(e) == ("a" => "b")
        @test sprint(show, e) == "\"a\" => \"b\""
    end

    @testset "construction and queries" begin
        g = Graph(["a", "b", "c", "d"])
        @test g isa Graph{String}
        @test nvertices(g) == 4 && nedges(g) == 0
        add_edge!(g, "a", "b")
        add_edge!(g, "c" => "b")
        add_edge!(g, Edge("b", "a"))
        @test nedges(g) == 2
        @test has_edge(g, "b", "a") && has_edge(g, "a" => "b") && !has_edge(g, "a", "c")
        @test !has_edge(g, "a", "zzz") && !has_edge(g, "a", "a")
        @test has_vertex(g, "d") && !has_vertex(g, "e") && !has_vertex(g, 1)
        @test vertices(g) == ["a", "b", "c", "d"]
        @test "c" in vertices(g) && !("q" in vertices(g))
        @test collect(vertices(g)) isa Vector{String}
        @test collect(edges(g)) == [Edge("a", "b"), Edge("b", "c")]
        @test eltype(edges(g)) == Edge{String} && length(edges(g)) == 2
        @test Edge("b", "a") in edges(g) && !(Edge("a", "c") in edges(g))
        @test Set(directed_edges(g)) == Set([Edge("a", "b"), Edge("b", "a"), Edge("b", "c"), Edge("c", "b")])
        @test neighbors(g, "b") == ["a", "c"] && isempty(neighbors(g, "d"))
        @test degree(g, "b") == 2 && degree(g, "d") == 0
        @test leaves(g) == ["a", "c"] && is_leaf(g, "a") && !is_leaf(g, "b")
        @test incident_edges(g, "b") == [Edge("b", "a"), Edge("b", "c")]
        @test incident_edges(g, "b"; dir = :in) == [Edge("a", "b"), Edge("c", "b")]
        @test length(incident_edges(g, "b"; dir = :both)) == 4
        @test vertextype(g) == String && edgetype(g) == Edge{String}
        @test vertex_index(g, "c") == 3 && vertices(g)[3] == "c"
        @test neighbor_indices(g, 2) == [1, 3] && isempty(neighbor_indices(g, 4))
        @test all(vertices(g)[neighbor_indices(g, vertex_index(g, v))] == neighbors(g, v) for v in vertices(g))
        @test_throws BoundsError neighbor_indices(g, 5)
        @test_throws ArgumentError neighbors(g, "nope")
        @test_throws ArgumentError add_edge!(g, "a", "a")
        @test_throws MethodError neighbors(g)
        @test add_edge!(Graph{Int}(), 1, 2) == Graph([1, 2], [2 => 1])
        @test sprint(show, g) == "Graph{String} with 4 vertices and 2 edges"

        @test Graph(3) == Graph([3, 1, 2])
        @test Graph(x for x in (:a, :b)) isa Graph{Symbol}
        @test Graph(Set([1, 2])) isa Graph{Int}
        @test nvertices(Graph([1, 1, 2])) == 2
        h = Graph{Any}([1, "a", (2, 3)])
        add_edge!(h, 1, "a")
        add_edge!(h, "a", (2, 3))
        @test neighbors(h, "a") == Any[1, (2, 3)]

        # the same edges in another vertex order, and coordinates given as floats
        g1 = Graph([(1, 1), (2, 1), (1, 2)], [(1, 1) => (2, 1), (1, 2) => (1, 1)])
        g2 = Graph([(1, 2), (1, 1), (2, 1)], [(2.0, 1.0) => (1.0, 1.0), (1, 1) => (1, 2)])
        @test g1 == g2 && g1 != remove_edge(g2, (1, 1) => (1, 2))
        @test_throws InexactError add_vertex!(copy(g1), (1.5, 2.0))
    end

    @testset "modification" begin
        rng = MersenneTwister(1)
        g = random_graph(rng, 30, 80)
        reference = Set(Set((src(e), dst(e))) for e in edges(g))
        # remove vertices and edges at random, tracking the edge set by hand
        for _ in 1:15
            v = rand(rng, collect(vertices(g)))
            remove_vertex!(g, v)
            filter!(e -> !(v in e), reference)
            e = rand(rng, collect(edges(g)))
            remove_edge!(g, e)
            delete!(reference, Set((src(e), dst(e))))
            @test !has_vertex(g, v) && !has_edge(g, e)
            @test Set(Set((src(e), dst(e))) for e in edges(g)) == reference
            @test nedges(g) == length(reference)
            @test all(issorted(a) && allunique(a) for a in g.adj)
            @test all(vertex_index(g, v) == i for (i, v) in enumerate(vertices(g)))
            @test all(has_edge(g, w, u) for u in vertices(g) for w in neighbors(g, u))
        end
        @test nvertices(g) == 15

        g = grid((3, 3))
        h = copy(g)
        @test add_edge(g, (1, 1) => (2, 2)) != g && g == h
        @test remove_vertex(g, (2, 2)) != g && g == h
        @test nedges(remove_vertex(g, (2, 2))) == 8
        @test nedges(add_edges(g, [(1, 1) => (2, 2), (1, 1) => (2, 1), (4, 4) => (1, 1)])) == 14
        @test has_vertex(add_edges(g, [(4, 4) => (1, 1)]), (4, 4))
        @test nedges(remove_edges(g, [(1, 1) => (2, 1), (2, 1) => (1, 1), (1, 1) => (3, 3)])) == 11
        @test nvertices(remove_vertices(g, [(1, 1), (3, 3)])) == 7
        @test nvertices(add_vertices(g, [(1, 1), (9, 9)])) == 10
        @test g == h
        remove_edges!(h, incident_edges(h, (2, 2); dir = :in))
        @test degree(h, (2, 2)) == 0 && nedges(h) == 8

        r = rename_vertices(v -> 10 * v[1] + v[2], g)
        @test r isa Graph{Int} && has_edge(r, 11, 12) && nedges(r) == nedges(g)
        @test_throws ArgumentError rename_vertices(v -> 1, g)

        s = subgraph(g, [(2, 2), (1, 1), (2, 1), (1, 2)])
        @test vertices(s) == [(2, 2), (1, 1), (2, 1), (1, 2)] && nedges(s) == 4
        @test s == grid((2, 2))
        es = [Edge((1, 1), (2, 1)), Edge((2, 2), (2, 3))]
        @test collect(edges(edge_subgraph(g, es))) == es
        @test_throws ArgumentError edge_subgraph(g, [(1, 1) => (3, 3)])

        m = merge_vertices(chain(5), [2, 3, 4])
        @test m == Graph([1, 2, 5], [1 => 2, 2 => 5])
        @test boundary_edges(g, [(1, 1), (2, 1)]) == [Edge((1, 1), (1, 2)), Edge((2, 1), (3, 1)), Edge((2, 1), (2, 2))]
        @test boundary_edges(g, [(1, 1)]; dir = :in) == reverse.(boundary_edges(g, [(1, 1)]))
        @test length(boundary_edges(grid((6, 6)), [(i, j) for i in 1:6 for j in 1:3])) == 6
    end

    @testset "dense name lookup" begin
        # the array lookup must agree with the dictionary after any sequence of changes
        function consistent(g)
            all(FastSimpleGraphs._code(g, v) == g.codes[v] == i for (i, v) in enumerate(vertices(g))) || return false
            d = g.dense
            d.active || return true
            return count(!=(0), d.table) == nvertices(g) && all(vertices(g)[c] isa vertextype(g) for c in d.table if c != 0)
        end
        g = grid((6, 7))
        @test g.dense.active && consistent(g)
        @test !has_vertex(g, (0, 1)) && !has_vertex(g, (7, 1)) && !has_vertex(g, (1, 8)) && !has_vertex(g, (-100, 3))
        @test !has_vertex(g, (typemin(Int), typemax(Int))) && has_vertex(g, (6.0, 7.0)) && !has_vertex(g, "a")
        @test copy(g).dense.table !== g.dense.table && consistent(copy(g))

        rng = MersenneTwister(7)
        g = grid((5, 5))
        for step in 1:400
            if rand(rng) < 0.5 && nvertices(g) > 1
                remove_vertex!(g, rand(rng, collect(vertices(g))))
            else
                v = (rand(rng, -2:9), rand(rng, -2:9))
                w = rand(rng, collect(vertices(g)))
                w == v ? add_vertex!(g, v) : add_edge!(g, v, w)
            end
            @test consistent(g)
            step % 50 == 0 && @test all(has_vertex(g, (i, j)) == haskey(g.codes, (i, j)) for i in -4:11, j in -4:11)
        end

        # far-flung names switch the table off, and enough new vertices bring it back
        g = grid((4, 4))
        add_vertex!(g, (10^6, 10^6))
        @test !g.dense.active && consistent(g) && has_vertex(g, (10^6, 10^6)) && has_vertex(g, (2, 2))
        remove_vertex!(g, (10^6, 10^6))
        foreach(i -> add_vertex!(g, (5, i)), 1:40)
        @test g.dense.active && consistent(g) && degree(g, (5, 40)) == 0
        sparse = Graph([(1, 1), (1000, 1000), (5, 5)])
        @test !sparse.dense.active && has_vertex(sparse, (5, 5)) && !has_vertex(sparse, (2, 2))

        # built one vertex at a time, as the constructors do
        g = Graph{Int}()
        foreach(i -> add_edge!(g, i, i + 1), 1:200)
        @test consistent(g) && g == chain(201)
        @test Graph(5:-1:1).dense.active && vertex_index(Graph(5:-1:1), 4) == 2
        @test Graph([-3, 7, 0]).dense.active && !has_vertex(Graph([-3, 7, 0]), 1)
        @test grid((3, 3, 3)).dense.active && heavy_hexagonal_lattice(3, 3).dense.active && kagome_lattice(3, 3).dense.active
        for h in (rename_vertices(v -> 2 .* v, grid((4, 4))), subgraph(grid((6, 6)), [(1, 1), (6, 6), (3, 2)]), spanning_forest(grid((4, 4))), first(forest_cover(grid((4, 4)))))
            @test consistent(h)
        end

        # every other kind of name stays on the dictionary
        for h in (Graph(["a", "b"]), penrose_tiling(1), Graph{Any}([1, (1, 2)]), Graph{Tuple{Int, Vararg{Int}}}([(1,), (1, 2)]), Graph([(1, "a"), (2, "b")]), Graph(Int8[1, 2]))
            @test !h.dense.active && all(has_vertex(h, v) for v in vertices(h))
        end
        @test has_vertex(Graph{Tuple{Int, Vararg{Int}}}([(1,), (1, 2)]), (1, 2))
    end

    @testset "traversal and distances" begin
        rng = MersenneTwister(2)
        for (n, m) in ((12, 11), (20, 30), (25, 60))
            g = random_graph(rng, n, m)
            dists = Dict(v => reference_distances(g, v) for v in vertices(g))
            connected = all(d -> length(d) == n, values(dists))
            @test is_connected(g) == connected
            @test is_tree(g) == (connected && m == n - 1)
            components = connected_components(g)
            @test sort(reduce(vcat, components)) == 1:n
            @test all(Set(c) == Set(keys(dists[first(c)])) for c in components)
            ecc = [connected ? maximum(values(dists[v])) : typemax(Int) for v in vertices(g)]
            @test eccentricities(g) == ecc
            @test eccentricity(g, 3) == ecc[3]
            @test center(g) == findall(==(minimum(ecc)), ecc)
            @test periphery(g) == findall(==(maximum(ecc)), ecc)
            @test radius(g) == minimum(ecc) && diameter(g) == maximum(ecc)
            for _ in 1:20
                s, t = rand(rng, 1:n), rand(rng, 1:n)
                path = shortest_path(g, s, t)
                if s == t || !haskey(dists[s], t)
                    @test isempty(path)
                else
                    @test length(path) == dists[s][t]
                    @test src(first(path)) == s && dst(last(path)) == t
                    @test all(has_edge(g, e) for e in path)
                    @test all(dst(path[i]) == src(path[i + 1]) for i in 1:(length(path) - 1))
                end
            end
        end
        @test !is_connected(Graph{Int}()) && is_connected(Graph(1)) && is_tree(Graph(1))
        @test center(Graph(1)) == [1]

        # the centre of a tree, against the general method
        for n in (2, 3, 8, 31)
            g = Graph(1:n, [rand(rng, 1:(i - 1)) => i for i in 2:n])
            ecc = eccentricities(g)
            @test is_tree(g) && center(g) == findall(==(minimum(ecc)), ecc)
            @test eccentricity(g, default_root(g)) == maximum(ecc)
        end
        @test center(chain(6)) == [3, 4] && center(chain(7)) == [4]
        @test center(grid((5, 5))) == [(3, 3)]
        @test default_root(grid((3, 3))) == (1, 1)

        g = comb_tree((3, 3))
        order = postorder_vertices(g, (2, 1))
        @test last(order) == (2, 1) && sort(order) == sort(collect(vertices(g)))
        es = postorder_edges(g, (2, 1))
        @test length(es) == 8 && all(has_edge(g, e) for e in es)
        @test src.(es) == order[1:8]
        # every edge points to a vertex that finishes later, so towards the root
        @test all(findfirst(==(dst(e)), order) > findfirst(==(src(e)), order) for e in es)
        @test postorder_edges(chain(4), 1) == [Edge(4, 3), Edge(3, 2), Edge(2, 1)]
        @test length(postorder_edges(grid((4, 4)), (1, 1))) == 15
    end

    @testset "trees and forests" begin
        rng = MersenneTwister(3)
        graphs = [grid((4, 5)), grid((3, 3, 3)), hexagonal_lattice(3, 3), random_graph(rng, 25, 70), random_graph(rng, 30, 20), complete(7), comb_tree((4, 3))]
        for g in graphs
            forests = forest_cover(g)
            @test sum(nedges, forests) == nedges(g)
            @test Set(Iterators.flatten(edges.(forests))) == Set(edges(g))
            for f in forests
                @test vertices(f) == vertices(g)
                # acyclic: edges = vertices - components
                @test nedges(f) == nvertices(f) - length(connected_components(f))
            end
            @test nedges(spanning_forest(g)) == nvertices(g) - length(connected_components(g))
            @test spanning_forest(g) == first(forests) || nedges(g) == 0

            seq = edge_sweep(g)
            @test length(seq) == 2 * nedges(g) && allunique(seq)
            @test Set(seq) == Set(directed_edges(g))
            # an edge is only used once every other edge into its source, within its tree, has been
            position = Dict(e => i for (i, e) in enumerate(seq))
            start = 0
            for f in forests, vs in connected_components(f)
                t = subgraph(f, vs)
                block = (start + 1):(start + 2 * nedges(t))
                @test Set(seq[block]) == Set(directed_edges(t))
                for e in seq[block], w in neighbors(t, src(e))
                    w == dst(e) || @test position[Edge(w, src(e))] < position[e]
                end
                start += 2 * nedges(t)
            end
            @test edge_sweep(g; root = t -> first(vertices(t))) isa Vector{<:Edge}
            @test Set(edge_sweep(g; root = t -> last(vertices(t)))) == Set(seq)
        end
        @test length(forest_cover(comb_tree((4, 3)))) == 1
        @test is_tree(spanning_tree(grid((4, 4))))
        @test_throws ArgumentError spanning_tree(Graph(2))
        @test isempty(edge_sweep(Graph(3)))

        g = grid((6, 6))
        for terminals in ([(1, 1), (6, 6)], [(1, 1), (1, 6), (6, 1), (6, 6)], [(2, 2), (2, 3), (5, 5)], [(3, 3)])
            t = steiner_tree(g, terminals)
            @test all(has_vertex(t, v) for v in terminals)
            @test is_tree(t) && all(has_edge(g, e) for e in edges(t))
            @test all(v in terminals for v in leaves(t))
        end
        @test nedges(steiner_tree(g, [(1, 1), (6, 6)])) == 10
        @test nedges(steiner_tree(g, [(1, 1), (1, 6), (6, 1)])) == 10
        @test nedges(steiner_tree(g, [(1, 1), (1, 6), (6, 1), (6, 6)])) <= 20
        @test_throws ArgumentError steiner_tree(Graph(3), [1, 2])
    end

    @testset "cycles" begin
        # reference: every edge subset, checked directly
        function reference_leafless(g, max_edges)
            es = collect(edges(g))
            found = Set()
            for mask in 1:(2^length(es) - 1)
                3 <= count_ones(mask) <= max_edges || continue
                sub = [es[i] for i in eachindex(es) if (mask >> (i - 1)) & 1 == 1]
                h = edge_subgraph(g, sub)
                (is_connected(h) && all(degree(h, v) >= 2 for v in vertices(h))) && push!(found, undirected(sub))
            end
            return found
        end
        undirected(es) = Set(Set((src(e), dst(e))) for e in es)
        rng = MersenneTwister(4)
        for g in (grid((3, 3)), complete(5), random_graph(rng, 8, 13), petersen())
            for max_edges in (4, 6, 9)
                subs = generalized_loops(g, max_edges)
                sets = [undirected(edges(h)) for h in subs]
                @test allunique(sets)
                @test Set(sets) == reference_leafless(g, max_edges)
            end
        end
        @test isempty(generalized_loops(comb_tree((3, 3)), 10))
        @test isempty(generalized_loops(grid((3, 3)), 2))
        @test length(generalized_loops(grid((4, 4)), 4)) == 9
        @test length(generalized_loops(grid((4, 4)), 6)) == 9 + 12

        g = grid((3, 3))
        @test length(cycles(g, 4)) == 4
        @test length(cycles(g, 6)) == 8
        @test length(cycles(g, 8)) == 13
        @test length(cycles(complete(5), 5)) == 10 + 15 + 12
        @test isempty(cycles(g, 3))
        for cycle in cycles(petersen(), 6)
            path = cycle_edges(cycle)
            @test allunique(cycle) && length(path) == length(cycle) >= 5
            @test all(has_edge(petersen(), e) for e in path) && dst(last(path)) == src(first(path))
        end
    end

    @testset "edge colouring" begin
        rng = MersenneTwister(5)
        maxdegree(g) = maximum(degree(g, v) for v in vertices(g); init = 0)
        bipartite = [grid((5, 6)), grid((3, 3, 3)), hexagonal_lattice(4, 4), comb_tree((5, 4)), grid((4, 6); periodic = true)]
        for g in bipartite
            layers = edge_coloring(g)
            @test length(layers) == maxdegree(g) && is_proper_coloring(g, layers)
        end
        others = [petersen(), complete(5), complete(6), complete(9), triangular_lattice(4, 6), ring(7), [random_graph(rng, 20, m) for m in (25, 60, 120)]...]
        for g in others
            layers = edge_coloring(g)
            @test maxdegree(g) <= length(layers) <= maxdegree(g) + 1
            @test is_proper_coloring(g, layers)
        end
        @test length(edge_coloring(complete(6))) == 5          # class one
        @test length(edge_coloring(complete(5))) == 5          # class two
        @test length(edge_coloring(petersen())) == 4           # class two
        @test isempty(edge_coloring(Graph(3)))

        g = grid((4, 4))
        layers = edge_coloring(g, 6)
        @test length(layers) == 6 && is_proper_coloring(g, layers)
        @test_throws ArgumentError edge_coloring(g, 3)
        @test_throws ArgumentError edge_coloring(petersen(), 3)
        @test_throws ArgumentError edge_coloring(complete(5), 4)
        @test is_proper_coloring(petersen(), edge_coloring(petersen(), 4))

        bonds = [Edge((2, 1), (1, 1)), Edge((1, 1), (1, 2)), Edge((3, 3), (3, 4))]
        layers = edge_coloring(g, bonds)
        @test length(layers) == 2 && is_proper_coloring(g, layers, bonds)
        @test length(edge_coloring(g, bonds, 4)) == 4
        @test_throws ArgumentError edge_coloring(g, [(1, 1) => (3, 3)])

        # the fallbacks, which the graphs above rarely reach
        for g in [others; bipartite]
            endpoints = [(vertex_index(g, src(e)), vertex_index(g, dst(e))) for e in edges(g)]
            k = maxdegree(g) + 1
            for table in (FastSimpleGraphs._color_misra_gries(endpoints, nvertices(g), k), FastSimpleGraphs._color_exhaustively(endpoints, nvertices(g), k))
                colors = [FastSimpleGraphs._edge_color(table, u, v, k) for (u, v) in endpoints]
                @test all(>(0), colors)
                @test all(allunique(colors[i] for i in eachindex(endpoints) if w in endpoints[i]) for w in 1:nvertices(g))
            end
        end
        @test isnothing(FastSimpleGraphs._color_exhaustively([(1, 2), (2, 3), (1, 3)], 3, 2))
        # a hub too large for a dense colour table
        star = Graph(1:5000, [1 => i for i in 2:5000])
        @test length(edge_coloring(star)) == 4999
    end

    @testset "generators" begin
        g = grid((3, 4))
        @test vertices(g) == vec([(i, j) for i in 1:3, j in 1:4])
        @test nvertices(g) == 12 && nedges(g) == 17
        @test collect(edges(grid((2, 2)))) == [Edge((1, 1), (2, 1)), Edge((1, 1), (1, 2)), Edge((2, 1), (2, 2)), Edge((1, 2), (2, 2))]
        @test all(has_edge(g, (i, j), (i + 1, j)) for i in 1:2, j in 1:4)
        @test all(has_edge(g, (i, j), (i, j + 1)) for i in 1:3, j in 1:3)
        @test grid([3, 4]) == g
        p = grid((4, 5); periodic = true)
        @test nedges(p) == 40 && all(degree(p, v) == 4 for v in vertices(p))
        @test nedges(grid((2, 5); periodic = true)) == 5 + 2 * 5
        @test nedges(grid((3, 4, 5))) == 2 * 4 * 5 + 3 * 3 * 5 + 3 * 4 * 4
        @test vertices(grid(4)) == 1:4 && nedges(grid(4)) == 3
        @test vertices(grid((4,))) == [(1,), (2,), (3,), (4,)]
        @test collect(edges(chain(4))) == [Edge(1, 2), Edge(2, 3), Edge(3, 4)]
        @test nedges(ring(5)) == 5 && has_edge(ring(5), 5, 1)
        @test nvertices(grid((0, 3))) == 0

        c = comb_tree((3, 2))
        @test vertices(c) == [(1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (3, 2)]
        @test is_tree(c) && has_edge(c, (1, 1), (2, 1)) && has_edge(c, (3, 1), (3, 2)) && !has_edge(c, (1, 2), (2, 2))
        c = comb_tree([1, 3, 2])
        @test nvertices(c) == 6 && is_tree(c) && degree(c, (2, 1)) == 3 && is_leaf(c, (2, 3))

        for (m, n) in ((1, 1), (2, 3), (3, 4))
            h = hexagonal_lattice(m, n)
            @test nvertices(h) == 2 * (m + 1) * (n + 1) - 2
            @test nedges(h) == 3 * m * n + 2 * (m + n) - 1
            @test is_connected(h) && all(2 <= degree(h, v) <= 3 for v in vertices(h))
            @test length(cycles(h, 6)) == m * n
        end
        h = hexagonal_lattice(3, 4; periodic = true)
        @test nvertices(h) == 2 * 3 * 4 && all(degree(h, v) == 3 for v in vertices(h)) && is_connected(h)
        @test_throws ArgumentError hexagonal_lattice(3, 3; periodic = true)

        t = triangular_lattice(2, 2)
        @test nvertices(t) == 6 && nedges(t) == 9
        t = triangular_lattice(3, 5)
        @test nvertices(t) == 14 && is_connected(t)
        @test length(cycles(t, 3)) == 15
        t = triangular_lattice(4, 6; periodic = true)
        @test all(degree(t, v) == 6 for v in vertices(t)) && nvertices(t) == 12
    end

    @testset "partitioned graphs" begin
        g = grid((3, 4))
        columns = Dict(j => [(i, j) for i in 3:-1:1] for j in 1:4)
        pg = PartitionedGraph(g, columns)
        @test graph(pg) === g
        q = quotient(pg)
        @test q isa Graph{Int} && Set(vertices(q)) == Set(1:4)
        @test q == chain(4)
        @test Set(partitions(pg)) == Set(Partition.(1:4))
        @test partition(pg, (2, 3)) == Partition(3)
        @test parent(Partition(3)) == 3
        @test partitions(pg, [(1, 2), (3, 2), (2, 4)]) == [Partition(2), Partition(4)]
        @test vertices(pg, Partition(2)) == [(3, 2), (2, 2), (1, 2)]
        @test subgraph(pg, Partition(2)) == Graph([(1, 2), (2, 2), (3, 2)], [(1, 2) => (2, 2), (2, 2) => (3, 2)])

        qe = partition_edge(pg, (2, 1) => (2, 2))
        @test qe == PartitionEdge(1 => 2) == PartitionEdge(1, 2) == PartitionEdge(Edge(1, 2))
        @test qe == PartitionEdge(Partition(1), Partition(2))
        @test src(qe) == Partition(1) && dst(qe) == Partition(2)
        @test reverse(qe) == PartitionEdge(2 => 1) != qe && parent(qe) == Edge(1, 2)
        @test Set(partition_edges(pg)) == Set(PartitionEdge.(edges(q))) && length(partition_edges(pg)) == 3
        @test partition_edges(pg, [(1, 1) => (2, 1), (1, 1) => (1, 2), (2, 1) => (2, 2)]) == [PartitionEdge(1, 2)]
        @test edges(pg, PartitionEdge(2 => 1)) == [Edge((i, 2), (i, 1)) for i in 3:-1:1]
        @test Dict(qe => 1)[PartitionEdge(1, 2)] == 1

        # queries fall through to the graph
        @test nvertices(pg) == 12 && nedges(pg) == 17 && vertices(pg) == vertices(g)
        @test neighbors(pg, (1, 1)) == neighbors(g, (1, 1)) && has_edge(pg, (1, 1), (2, 1))
        @test vertextype(pg) == Tuple{Int, Int}

        cp = copy(pg)
        @test graph(cp) == g && graph(cp) !== g
        @test sprint(show, pg) == "PartitionedGraph{Tuple{Int64, Int64}, Int64} with 12 vertices in 4 partitions"

        rows = PartitionedGraph(g, [[(i, j) for j in 1:4] for i in 1:3])
        @test quotient(rows) == chain(3)
        torus = PartitionedGraph(grid((4, 3); periodic = true), [[(i, j) for j in 1:3] for i in 1:4])
        @test quotient(torus) == ring(4)
        @test_throws ArgumentError PartitionedGraph(g, [[(1, 1)]])
        @test_throws ArgumentError PartitionedGraph(g, [collect(vertices(g)), [(1, 1)]])
    end

    @testset "more lattices" begin
        for (nx, ny) in ((1, 1), (2, 3))
            hex, heavy = hexagonal_lattice(nx, ny), heavy_hexagonal_lattice(nx, ny)
            @test nvertices(heavy) == nvertices(hex) + nedges(hex) && nedges(heavy) == 2 * nedges(hex)
            @test heavy isa Graph{Tuple{Int, Int}} && is_connected(heavy)
            @test all(degree(heavy, v) == (all(isodd, v) ? degree(hex, (v .+ 1) .÷ 2) : 2) for v in vertices(heavy))
            @test length(cycles(heavy, 12)) == nx * ny
        end
        l = lieb_lattice(3, 5)
        @test nvertices(l) == 15 - 2 && nedges(l) == 22 - 8 && !has_vertex(l, (2, 2)) && is_connected(l)
        l = lieb_lattice(4, 4; periodic = true)
        @test nvertices(l) == 12 && all(degree(l, v) == (all(isodd, v) ? 4 : 2) for v in vertices(l))
        @test_throws ArgumentError lieb_lattice(2, 3)
        @test_throws ArgumentError lieb_lattice(3, 3; periodic = true)
        k = kagome_lattice(2, 3)
        @test nvertices(k) == 5 * 7 - 2 * 3 && is_connected(k)
        @test maximum(degree(k, v) for v in vertices(k)) == 4
        @test length(cycles(k, 3)) == 2 * 2 * 3            # an up and a down triangle per cell
        @test all(Set(length.(cycles(k, 6))) .∈ Ref((3, 6)))

        p0, p = penrose_tiling(0), penrose_tiling(2)
        @test nvertices(p0) == 11 && nedges(p0) == 10
        @test p isa Graph{NTuple{2, Float64}} && is_connected(p)
        @test all(hypot(v...) <= 1 + 1.0e-6 for v in vertices(p))
        @test all(length(f) == 4 for f in faces(planar_embedding(p)))

        circuit = [("H", [1]), ("CX", [1, 2]), ("CX", [2, 3]), ("CX", [2, 1]), ("X", [4])]
        g = interaction_graph(c[2] for c in circuit)
        @test vertices(g) == 1:4 && collect(edges(g)) == [Edge(1, 2), Edge(2, 3)]
        @test vertices(interaction_graph([[1, 2]]; vertices = 3:-1:1)) == [3, 2, 1]
    end

    @testset "helpers" begin
        @test is_chain(chain(5)) && is_chain(Graph(1)) && is_chain(subgraph(grid((3, 3)), [(1, 1), (1, 2), (1, 3)]))
        @test !is_chain(ring(5)) && !is_chain(comb_tree((3, 2))) && !is_chain(Graph(2)) && !is_chain(grid((2, 2)))
        @test is_ring(ring(5)) && is_ring(grid((2, 2))) && !is_ring(chain(5)) && !is_ring(grid((2, 3)))
        @test !is_ring(Graph(1:6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])) && !is_ring(Graph{Int}())

        g = Graph(["b", "a", "c"], ["a" => "b", "c" => "a"])
        @test ordered_edge(g, "a", "b") == Edge("b", "a") == ordered_edge(g, Edge("b", "a"))
        @test all(ordered_edge(g, reverse(e)) == e for e in edges(g))

        g = grid((3, 3))
        @test collect_vertices(g, (1, 2)) == [(1, 2)]
        @test collect_vertices(g, [(1, 2), (2, 2)]) == [(1, 2), (2, 2)]
        @test collect_vertices(g, ((1, 2), (2, 2))) == [(1, 2), (2, 2)]
        @test collect_vertices(g, Edge((1, 2), (2, 2))) == [(1, 2), (2, 2)]
        @test collect_vertices(g, [Edge((1, 1), (2, 1)), Edge((3, 3), (3, 2))]) == [(1, 1), (2, 1), (3, 3), (3, 2)]
        @test_throws ArgumentError collect_vertices(g, (4, 4))
        @test_throws ArgumentError collect_vertices(g, [(1, 1), (1, 1)])
        @test_throws ArgumentError collect_vertices(g, 1)
        h = Graph{Any}([1, (1, 2), "a"])
        @test collect_vertices(h, (1, 2)) == [(1, 2)] && collect_vertices(h, [1, "a"]) == [1, "a"]

        layers = edge_coloring(g)
        @test restrict_edge_coloring(g, layers) == layers
        bonds = [Edge((2, 1), (1, 1)), Edge((2, 2), (2, 3))]
        restricted = restrict_edge_coloring(g, layers, bonds)
        @test sort(reduce(vcat, restricted); by = e -> vertex_index(g, src(e))) == [Edge((1, 1), (2, 1)), Edge((2, 2), (2, 3))]
        @test all(!isempty, restricted)
        @test_throws ArgumentError restrict_edge_coloring(g, layers[1:3])
        @test_throws ArgumentError restrict_edge_coloring(g, [reduce(vcat, layers)])
        @test_throws ArgumentError restrict_edge_coloring(g, [layers; [[first(first(layers))]]])
        @test_throws ArgumentError restrict_edge_coloring(g, [[Edge((1, 1), (3, 3))]])

        hex = heavy_hexagonal_lattice(2, 2)
        for by in (first, last)
            links = linking_edges(hex; by)
            @test !isempty(links) && all(by(src(e)) == by(dst(e)) && !has_edge(hex, e) for e in links)
            filled = add_edges(hex, links)
            groups = Dict{Int, Vector{Tuple{Int, Int}}}()
            foreach(v -> push!(get!(groups, by(v), []), v), vertices(filled))
            @test all(is_chain(subgraph(filled, vs)) for vs in values(groups))
            pg = PartitionedGraph(filled, Dict(k => sort(vs) for (k, vs) in groups))
            @test is_chain(quotient(pg))
        end
        @test isempty(linking_edges(grid((3, 3))))
    end

    @testset "planar embedding" begin
        g = grid((3, 3))
        emb = planar_embedding(g)
        @test graph(emb) === g && positions(emb)[(2, 3)] == (2.0, 3.0)
        @test length(faces(emb)) == 4 && all(length(f) == 4 for f in faces(emb))
        @test length(outer_face(emb)) == 8 && face_vertices(emb, 0) == outer_face(emb)
        polygon = vertex_polygon(emb, (2, 2))
        @test Set(first.(polygon)) == Set(neighbors(g, (2, 2))) && sort(last.(polygon)) == 1:4
        @test sort(last.(vertex_polygon(emb, (1, 1)))) == [0, last(only(filter(p -> p[2] != 0, vertex_polygon(emb, (1, 1)))))]
        # every edge has a face on each side, and they differ
        @test all(face_of_dart(emb, src(e), dst(e)) != face_of_dart(emb, dst(e), src(e)) for e in edges(g))
        @test all((2, 2) in face_vertices(emb, f) for f in 1:4)
        # Euler: V - E + F = 2 with the outer face
        for h in (grid((4, 5)), hexagonal_lattice(3, 3), kagome_lattice(2, 2), heavy_hexagonal_lattice(2, 2), comb_tree((3, 3)))
            e = planar_embedding(h)
            @test nvertices(h) - nedges(h) + length(faces(e)) + 1 == 2
        end
        @test isempty(faces(planar_embedding(Graph([(0, 0)]))))
        crossed = add_edges(grid((2, 2)), [(1, 1) => (2, 2), (1, 2) => (2, 1)])
        @test_throws ArgumentError planar_embedding(crossed)
        @test_throws ArgumentError planar_embedding(Graph([(1, 1), (5, 5)]))
        @test_throws ArgumentError planar_embedding(chain(3))
        named = planar_embedding(ring(4); positions = Dict(1 => (0, 0), 2 => (1, 0), 3 => (1, 1), 4 => (0, 1)))
        @test faces(named) == [[1, 2, 3, 4]] || length(only(faces(named))) == 4
    end

    @testset "wrapping a graph" begin
        w = Wrapped(grid((3, 3)))
        @test nvertices(w) == 9 && nedges(w) == 12 && degree(w, (2, 2)) == 4
        @test neighbor_indices(w, 5) == [2, 4, 6, 8]
        @test center(w) == [(2, 2)] && !is_tree(w) && vertextype(w) == Tuple{Int, Int}
        @test length(edge_sweep(w)) == 24
        @test length(edge_coloring(w)) == 4 && length(shortest_path(w, (1, 1), (3, 3))) == 4
        @test collect(edges(w)) == collect(edges(graph(w)))
    end
end

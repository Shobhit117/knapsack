using ArgParse

module KnapsackPQ
include("knapsack_dfs.jl")
using DataStructures, .KnapsackDFS

const TOL = 1e-6
const MAX_ITERS = 100000
const LOG_FREQ = 1000

# Node types:
#   'S' => root
#   'L' => branch x_i <= var_bound
#   'R' => branch x_i >= var_bound
#
# Status values:
#   'W' => waiting in the priority queue, not solved yet
#   'C' => solved/branched/pruned; can be released once descendants are done
#
# Important design choice:
#   Nodes only point to their parent. Parents do not point to children.
#   This avoids parent <-> child cycles and makes release/GC easier.
mutable struct Node
    node_type::Char
    node_status::Char
    branch_on::Union{Int64, Nothing}
    var_bound::Float64
    parent::Union{Nothing, Node}
    remaining_children::Int64
    upper_bound::Float64
    depth::Int64
end

function make_root_node()::Node
    return Node('S', 'W', nothing, 0.0, nothing, 0, Inf, 0)
end

function make_child_node(
    node_type::Char,
    branch_on::Int64,
    var_bound::Float64,
    parent::Node,
    inherited_bound::Float64,
)::Node
    return Node(node_type, 'W', branch_on, var_bound, parent, 0, inherited_bound, parent.depth + 1)
end

function queue_best_bound(pq::PriorityQueue{Node, Float64})::Float64
    isempty(pq) && return -Inf
    # DataStructures.peek returns the top key-priority pair.
    _, priority = peek(pq)
    return priority
end

function relative_gap(best_bound::Float64, best_obj::Float64)::Float64
    if !isfinite(best_bound)
        return Inf
    end
    return max(0.0, best_bound - best_obj) / max(1.0, abs(best_obj))
end

function release_node!(node::Node)::Nothing
    # The node is no longer needed by the search. Cut its parent pointer and
    # propagate the release upward if ancestors have no remaining live children.
    node.node_status = 'C'
    parent = node.parent
    node.parent = nothing

    while !isnothing(parent)
        parent.remaining_children -= 1
        if parent.remaining_children < 0
            error("remaining_children became negative; node release bookkeeping is inconsistent")
        end

        if parent.node_status == 'C' && parent.remaining_children == 0
            grandparent = parent.parent
            parent.parent = nothing
            parent = grandparent
        else
            break
        end
    end

    return nothing
end

function solve_node(
    node::Node,
    C::Float64,
    rank::Vector{Int},
    l::Vector{Int},
    u::Vector{Int},
    w::Vector{Float64},
    p::Vector{Float64},
)::Tuple{Float64, Union{Nothing, Vector{Float64}}}
    # A node stores only one bound change and a parent pointer.
    # We reconstruct the active bounds by walking up the parent chain.
    # No bounds are stored at the node.
    l_cpy = copy(l)
    u_cpy = copy(u)

    curr_node = node
    while !isnothing(curr_node)
        if curr_node.node_type == 'R'
            i = curr_node.branch_on::Int64
            l_cpy[i] = max(curr_node.var_bound, l_cpy[i])
        elseif curr_node.node_type == 'L'
            i = curr_node.branch_on::Int64
            u_cpy[i] = min(curr_node.var_bound, u_cpy[i])
        end
        curr_node = curr_node.parent
    end

    obj, x = solve_knapsack_lp(C, rank, l_cpy, u_cpy, w, p)
    node.upper_bound = obj
    return (obj, x)
end

function verify_solution(
    x::Vector{Float64};
    int_tol::Float64 = TOL,
)::Tuple{Bool, Union{Int64, Nothing}, Union{Float64, Nothing}}
    for i in eachindex(x)
        if abs(x[i] - round(x[i])) > int_tol
            return (false, i, x[i])
        end
    end
    return (true, nothing, nothing)
end

function update_incumbent_from_floor!(
    best_obj::Float64,
    best_sol::Vector{Float64},
    x::Vector{Float64},
    p::Vector{Float64},
)::Tuple{Float64, Vector{Float64}}
    # Flooring is feasible for bounded knapsack because it only decreases item
    # quantities and therefore cannot violate capacity or upper bounds.
    candidate = floor.(x)
    candidate_obj = sum(candidate .* p)
    if candidate_obj > best_obj + TOL
        return (candidate_obj, candidate)
    end
    return (best_obj, best_sol)
end

function solve_knapsack_bnb_pq(
    C::Float64,
    u::Vector{Int},
    w::Vector{Float64},
    p::Vector{Float64};
    rel_gap_tol::Float64 = TOL,
    max_iters::Int64 = MAX_ITERS,
    log_freq::Int64 = LOG_FREQ,
)::Tuple{Float64, Vector{Float64}}
    rank = sortperm(p ./ w, rev=true)
    N = length(u)
    l = zeros(Int, N)

    best_sol = zeros(N)
    best_obj = 0.0

    # Reverse ordering means larger priorities/upper bounds are dequeued first.
    pq = PriorityQueue{Node, Float64}(Base.Order.Reverse)
    root = make_root_node()
    enqueue!(pq, root, Inf)

    curr_iter = 0
    max_depth = 0

    while !isempty(pq)
        best_bound = queue_best_bound(pq)
        gap = relative_gap(best_bound, best_obj)
        if gap <= rel_gap_tol
            println("stopping because rel gap is less than tolerance: gap = $gap")
            break
        end

        node = dequeue!(pq)
        curr_iter += 1
        max_depth = max(max_depth, node.depth)

        obj, x = solve_node(node, C, rank, l, u, w, p)

        if isnothing(x)
            # Node infeasible.
            release_node!(node)
            continue
        end

        best_obj, best_sol = update_incumbent_from_floor!(best_obj, best_sol, x, p)

        is_integer_feasible, next_branch_on, branch_var_value = verify_solution(x)

        if is_integer_feasible
            if obj > best_obj + TOL
                best_obj = obj
                best_sol = round.(x)
            end
            release_node!(node)
        elseif obj > best_obj + TOL
            i = next_branch_on::Int64
            x_i = branch_var_value::Float64

            # This node has been solved and branched. It cannot be released to
            # its parent until both child subtrees have finished.
            node.node_status = 'C'
            node.remaining_children = 2

            left = make_child_node('L', i, floor(x_i), node, obj)
            right = make_child_node('R', i, ceil(x_i), node, obj)

            enqueue!(pq, left, obj)
            enqueue!(pq, right, obj)
        else
            # Bound is not good enough to improve the incumbent.
            release_node!(node)
        end

        if (curr_iter % log_freq) == 0
            best_bound = queue_best_bound(pq)
            gap = relative_gap(best_bound, best_obj)
            println("current iteration $curr_iter: best obj = $best_obj, best bound = $best_bound, gap = $gap, active nodes = $(length(pq)), max depth = $max_depth")
        end

        if curr_iter >= max_iters
            println("stopping because reached max iters")
            break
        end
    end

    if isempty(pq)
        println("search completed - optimal solution found")
    end

    return (best_obj, best_sol)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    s = ArgParseSettings()
    @add_arg_table! s begin
        "--file_name", "-f"
            help = "Input file name"
            arg_type = String
            required = true
        "--rel_gap_tol"
            help = "Relative MIP gap tolerance"
            arg_type = Float64
            default = KnapsackPQ.TOL
        "--max_iters"
            help = "Maximum number of processed nodes"
            arg_type = Int64
            default = KnapsackPQ.MAX_ITERS
    end

    parsed_args = parse_args(s)
    file_name = parsed_args["file_name"]
    N, C, u, w, p = KnapsackPQ.read_prob(file_name)
    @time obj, x = KnapsackPQ.solve_knapsack_bnb_pq(
        C, u, w, p;
        rel_gap_tol = parsed_args["rel_gap_tol"],
        max_iters = parsed_args["max_iters"],
    )
    cap_used = sum(x .* w)
    obj = sum(x .* p)

    println("Obj: $obj")
    println("Cap used: $cap_used")
end

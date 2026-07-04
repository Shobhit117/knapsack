using ArgParse

module KnapsackDFSImproved

using JuMP, HiGHS, DataStructures
export read_prob, solve_knapsack_highs, solve_knapsack_lp, solve_knapsack_bnb

const TOL = 1e-8

function read_prob(file_name::String)::Tuple{Int, Float64, Vector{Int}, Vector{Float64}, Vector{Float64}}
    data = readlines(file_name)
    prob = map(x -> parse.(Float64, split(x)), data)
    C = prob[1][1]
    N = length(prob) - 1
    mat = reduce(hcat, prob[2:end])
    u = round.(Int, mat[1, :])
    w = mat[2, :]
    p = mat[3, :]
    return (N, C, u, w, p)
end

function solve_knapsack_highs(C::Float64, u::Vector{Int}, w::Vector{Float64}, p::Vector{Float64})::Tuple{Float64, Vector{Int}}
    N = length(u)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, 0 <= x[1:N] <= u, Int)
    @constraint(model, sum(w[i] * x[i] for i in 1:N) <= C)
    @objective(model, Max, sum(p[i] * x[i] for i in 1:N))
    optimize!(model)
    sol = round.(Int, value.(x))
    return (objective_value(model), sol)
end

"""
Solve the bounded knapsack LP relaxation for the current mutable bounds `l` and `u`.
This does not copy `l` or `u`. It allocates only the returned LP solution vector `x`.
"""
function solve_knapsack_lp(
    C::Float64,
    rank::Vector{Int},
    l::Vector{Int},
    u::Vector{Int},
    w::Vector{Float64},
    p::Vector{Float64},
)::Tuple{Float64, Union{Nothing, Vector{Float64}}}
    N = length(rank)

    C0 = C
    fixed_profit = 0.0
    @inbounds for i in 1:N
        if l[i] < 0 || u[i] < l[i]
            return (-Inf, nothing)
        end
        C0 -= l[i] * w[i]
        fixed_profit += l[i] * p[i]
    end

    if C0 < -TOL
        return (-Inf, nothing)
    end

    x = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        x[i] = l[i]
    end

    obj = fixed_profit
    @inbounds for k in 1:N
        i = rank[k]
        remaining_ub = u[i] - l[i]
        if remaining_ub <= 0
            continue
        end
        take = min(C0 / w[i], remaining_ub)
        if take <= TOL
            break
        end
        x[i] += take
        C0 -= take * w[i]
        obj += take * p[i]
        if C0 <= TOL
            break
        end
    end

    return (obj, x)
end

mutable struct Node
    node_type::Char       # 'S' root, 'B' apply branch, 'C' callback restore
    branch_on::Int        # 0 for root
    new_lb::Int
    new_ub::Int
    old_lb::Int
    old_ub::Int
    depth::Int
end

function apply_node!(node::Node, l::Vector{Int}, u::Vector{Int})
    if node.node_type == 'B'
        i = node.branch_on
        l[i] = node.new_lb
        u[i] = node.new_ub
    elseif node.node_type == 'C'
        i = node.branch_on
        l[i] = node.old_lb
        u[i] = node.old_ub
    end
    return nothing
end

function incumbent_from_lp!(best_sol::Vector{Int}, best_obj::Float64, x::Vector{Float64}, p::Vector{Float64})
    # floor(x) is feasible for a max knapsack LP relaxation because it only reduces weight.
    cand_obj = 0.0
    @inbounds for i in eachindex(x)
        xi = floor(Int, x[i] + TOL)
        cand_obj += xi * p[i]
    end
    if cand_obj > best_obj + TOL
        @inbounds for i in eachindex(x)
            best_sol[i] = floor(Int, x[i] + TOL)
        end
        return cand_obj, true
    end
    return best_obj, false
end

function first_fractional(x::Vector{Float64})::Int
    @inbounds for i in eachindex(x)
        xi_round = round(x[i])
        if abs(x[i] - xi_round) > 1e-7
            return i
        end
    end
    return 0
end

function solve_knapsack_bnb(
    C::Float64,
    u_input::Vector{Int},
    w::Vector{Float64},
    p::Vector{Float64};
    abs_gap::Float64 = 1e-6,
    rel_gap::Float64 = 1e-6,
    max_nodes::Int = typemax(Int),
    time_limit::Float64 = Inf,
    log_freq::Int = 10_000,
)::Tuple{Float64, Vector{Int}, NamedTuple}
    rank = sortperm(p ./ w, rev = true)
    N = length(u_input)

    # These are the only mutable bound arrays used during the whole DFS.
    l = zeros(Int, N)
    u = copy(u_input)   # one defensive copy so the caller's vector is not mutated

    best_sol = zeros(Int, N)
    best_obj = 0.0
    root_bound = Inf

    stack = Stack{Node}()
    push!(stack, Node('S', 0, 0, 0, 0, 0, 0))

    nodes = 0
    pruned_by_bound = 0
    infeasible = 0
    integer_nodes = 0
    max_depth_seen = 0
    start_time = time()
    status = :unknown

    while !isempty(stack)
        if nodes >= max_nodes
            status = :node_limit
            break
        end
        if time() - start_time >= time_limit
            status = :time_limit
            break
        end

        node = pop!(stack)
        apply_node!(node, l, u)

        if node.node_type == 'C'
            continue
        end

        nodes += 1
        max_depth_seen = max(max_depth_seen, node.depth)

        obj, x = solve_knapsack_lp(C, rank, l, u, w, p)
        if x === nothing
            infeasible += 1
            continue
        end

        if node.node_type == 'S'
            root_bound = obj
            best_obj, _ = incumbent_from_lp!(best_sol, best_obj, x, p)
            println("Root LP bound = $root_bound")
            println("Initial incumbent = $best_obj")
        else
            best_obj, _ = incumbent_from_lp!(best_sol, best_obj, x, p)
        end

        # Bound pruning.
        if obj <= best_obj + abs_gap
            pruned_by_bound += 1
            continue
        end

        # For this DFS version, root_bound is a safe but weak global bound.
        # It gives a useful early stop when the root gap itself is already tiny.
        if isfinite(root_bound)
            gap = root_bound - best_obj
            if gap <= abs_gap || gap / max(1.0, abs(best_obj)) <= rel_gap
                status = :gap_limit
                break
            end
        end

        branch_on = first_fractional(x)

        if branch_on == 0
            integer_nodes += 1
            # x is integer feasible and obj > best_obj by the pruning check above.
            if obj > best_obj + TOL
                @inbounds for i in 1:N
                    best_sol[i] = round(Int, x[i])
                end
                best_obj = obj
            end
            continue
        end

        i = branch_on
        old_lb = l[i]
        old_ub = u[i]
        xi = x[i]
        down_ub = floor(Int, xi)
        up_lb = ceil(Int, xi)

        # Restore marker for the current variable after both children are done.
        push!(stack, Node('C', i, 0, 0, old_lb, old_ub, node.depth))

        # Push order controls DFS order because Stack is LIFO.
        # Right/up child is explored first here, matching your original push order.
        if up_lb <= old_ub
            push!(stack, Node('B', i, up_lb, old_ub, old_lb, old_ub, node.depth + 1))
        end
        if old_lb <= down_ub
            push!(stack, Node('B', i, old_lb, down_ub, old_lb, old_ub, node.depth + 1))
        end

        if log_freq > 0 && nodes % log_freq == 0
            gap = isfinite(root_bound) ? (root_bound - best_obj) / max(1.0, abs(best_obj)) : Inf
            println("nodes=$nodes best=$best_obj root_bound=$root_bound root_gap=$gap stack=$(length(stack)) depth=$max_depth_seen")
        end
    end

    if isempty(stack) && status == :unknown
        status = :optimal
    elseif status == :unknown
        status = :stopped
    end

    stats = (
        status = status,
        nodes = nodes,
        infeasible = infeasible,
        pruned_by_bound = pruned_by_bound,
        integer_nodes = integer_nodes,
        root_bound = root_bound,
        root_gap = isfinite(root_bound) ? (root_bound - best_obj) / max(1.0, abs(best_obj)) : Inf,
        max_depth = max_depth_seen,
        remaining_stack = length(stack),
        elapsed_sec = time() - start_time,
    )

    return (best_obj, best_sol, stats)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    s = ArgParseSettings()
    @add_arg_table! s begin
        "--file_name", "-f"
            help = "Input file name"
            arg_type = String
            required = true
        "--time_limit"
            help = "Time limit in seconds"
            arg_type = Float64
            default = Inf
        "--max_nodes"
            help = "Maximum B&B nodes"
            arg_type = Int
            default = typemax(Int)
        "--rel_gap"
            help = "Relative gap tolerance using root LP bound"
            arg_type = Float64
            default = 1e-6
    end

    parsed_args = parse_args(s)
    file_name = parsed_args["file_name"]
    (N, C, u, w, p) = KnapsackDFSImproved.read_prob(file_name)
    @time (obj, x, stats) = KnapsackDFSImproved.solve_knapsack_bnb(
        C, u, w, p;
        time_limit = parsed_args["time_limit"],
        max_nodes = parsed_args["max_nodes"],
        rel_gap = parsed_args["rel_gap"],
    )

    println("Obj: ", sum(x .* p))
    println("Cap used: ", sum(x .* w))
    println("Stats: ", stats)
end

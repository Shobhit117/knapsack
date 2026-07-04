# Branch-and-Bound Solver for the Bounded Knapsack Problem

This project implements two branch-and-bound algorithms for the **bounded knapsack problem** in Julia. Each item type has a weight, profit, and maximum available quantity. The goal is to choose integer quantities that maximize total profit without exceeding the knapsack capacity.

The repository contains:

- `knapsack_dfs.jl` - depth-first branch-and-bound using an explicit stack.
- `knapsack_pq.jl` - best-bound branch-and-bound using a priority queue.
- `generate_prob_instances.jl` - generates random problem instances.

## Problem formulation

For item types $i = 1, \ldots, n$, the solver handles

$$
\begin{aligned} \text{Maximize} &\quad \sum_{i=1}^{n} p_i \cdot x_i \\
\text{subject to} &\quad \sum_{i=1}^{n} w_i \cdot x_i \leq C \\
&\quad 0 \leq x_i \leq u_i \\
x_i \in \mathbb{Z}
\end{aligned}
$$

where:

- $C$ is the knapsack capacity.
- $u_i$ is the maximum quantity of item $i$.
- $w_i$ is the weight of item $i$.
- $p_i$ is the profit of item $i$.
- $x_i$ is the selected quantity of item $i$.

## Requirements

- Julia 1.x
- [ArgParse.jl](https://github.com/carlobaldassi/ArgParse.jl)
- [DataStructures.jl](https://github.com/JuliaCollections/DataStructures.jl)
- [JuMP.jl](https://jump.dev/JuMP.jl/stable/)
- [HiGHS.jl](https://github.com/jump-dev/HiGHS.jl)

Install the dependencies from the Julia REPL:

```julia
using Pkg
Pkg.add(["ArgParse", "DataStructures", "JuMP", "HiGHS"])
```

JuMP and HiGHS are used by the reference `solve_knapsack_highs` function in `knapsack_dfs.jl`. The custom branch-and-bound algorithms calculate their own LP-relaxation bounds.

## Input file format

An input file is plain text with the capacity on the first line and one item type on every remaining line:

```text
capacity
upper_bound weight profit
upper_bound weight profit
...
```

For example:

```text
20
3 4 7
2 6 11
5 3 4
```

This instance has capacity `20` and three item types. Up to three copies of the first item may be selected; each copy weighs `4` and earns a profit of `7`.

All generated values are integral, although the reader stores weights, profits, and capacity as floating-point numbers.

## Quick start

Run commands from the project directory. This is important because `knapsack_pq.jl` includes `knapsack_dfs.jl` using a relative path, and the generator writes to the relative `data/` directory.

Create the data directory if it does not already exist:

```powershell
New-Item -ItemType Directory -Force data
```

Generate the default random instances:

```powershell
julia generate_prob_instances.jl
```

This creates:

| File | Number of item types |
| --- | ---: |
| `data/prob2.txt` | 100 |
| `data/prob3.txt` | 250 |
| `data/prob4.txt` | 500 |
| `data/prob5.txt` | 1,000 |
| `data/prob6.txt` | 10,000 |

The generator does not set a random seed, so its output changes on each run and existing files with these names are overwritten.

### Run the depth-first solver

```powershell
julia knapsack_dfs.jl --file_name data/prob2.txt
```

The short form `-f` is also accepted:

```powershell
julia knapsack_dfs.jl -f data/prob2.txt --time_limit 60 --max_nodes 100000 --rel_gap 1e-4
```

Available options:

| Option | Default | Meaning |
| --- | ---: | --- |
| `--file_name`, `-f` | required | Path to the problem instance. |
| `--time_limit` | `Inf` | Maximum runtime in seconds. |
| `--max_nodes` | maximum `Int` | Maximum number of processed branch-and-bound nodes. |
| `--rel_gap` | `1e-6` | Relative optimality-gap tolerance based on the root LP bound. |

The script prints the root relaxation bound, initial incumbent, progress logs, runtime, objective value, used capacity, and final search statistics.

### Run the priority-queue solver

```powershell
julia knapsack_pq.jl --file_name data/prob2.txt
```

To specify stopping criteria:

```powershell
julia knapsack_pq.jl -f data/prob2.txt --rel_gap_tol 1e-4 --max_iters 100000
```

Available options:

| Option | Default | Meaning |
| --- | ---: | --- |
| `--file_name`, `-f` | required | Path to the problem instance. |
| `--rel_gap_tol` | `1e-6` | Relative gap between the best queued bound and incumbent. |
| `--max_iters` | `100000` | Maximum number of processed nodes. |

The script prints periodic progress, runtime, objective value, and used capacity.

## Choosing a solver

| Solver | Node selection | Main advantage | Main tradeoff |
| --- | --- | --- | --- |
| `knapsack_dfs.jl` | Last-in, first-out stack | Keeps relatively little search state in memory and supports a time limit. | Its reported global gap uses the safe but potentially weak root bound. |
| `knapsack_pq.jl` | Highest LP upper bound first | Maintains a tighter live global bound and can often prove optimality sooner. | The priority queue and parent chains can use substantially more memory. |

Use the DFS implementation when memory usage or a fixed time budget matters. Use the priority-queue implementation when a strong live optimality gap is more important.

## How the algorithm works

Both implementations follow the same high-level process:

1. Sort item types by decreasing profit-to-weight ratio.
2. Solve the node's LP relaxation greedily as a fractional knapsack problem.
3. Floor the LP solution to obtain an integer-feasible incumbent candidate.
4. Prune the node if its LP upper bound cannot improve the incumbent.
5. If the LP solution is integer, accept it as a feasible solution.
6. Otherwise, select the first fractional variable `x[i]` and create two branches:
   - `x[i] <= floor(x[i])`
   - `x[i] >= ceil(x[i])`
7. Continue until the search is exhausted or a configured stopping condition is reached.

The LP relaxation is solved without calling an external optimizer. After applying the node's lower bounds, the solver fills the remaining capacity greedily in profit-to-weight order. For a single-capacity bounded knapsack problem, this gives the exact LP-relaxation value and therefore a valid upper bound for branch-and-bound.

## Implementation notes

### Depth-first search

`KnapsackDFS.solve_knapsack_bnb` stores branch operations and restoration markers on a stack. It mutates one pair of lower- and upper-bound arrays throughout the search instead of copying full bound vectors for every node. It returns:

```julia
(best_objective, best_solution, statistics)
```

The statistics include the termination status, node count, infeasible nodes, bound-pruned nodes, integer nodes, root bound, root gap, maximum depth, remaining stack size, and elapsed time. A result stopped by `:time_limit`, `:node_limit`, or `:gap_limit` should be interpreted together with those statistics; only `:optimal` means the stack was fully exhausted.

### Best-bound priority queue

`KnapsackPQ.solve_knapsack_bnb_pq` prioritizes the open node with the largest inherited LP bound. Each node stores only its own bound change and a pointer to its parent; the active variable bounds are reconstructed when that node is solved. Parent references are released after descendant subtrees finish to allow garbage collection.

The function returns:

```julia
(best_objective, best_solution)
```

If `max_iters` is reached or the relative-gap tolerance triggers, the returned solution is the best feasible incumbent found so far and is not necessarily proven optimal.

## Using the modules from Julia

The solvers can also be called programmatically.

### DFS API

```julia
include("knapsack_dfs.jl")
using .KnapsackDFS

N, C, u, w, p = KnapsackDFS.read_prob("data/prob2.txt")
obj, x, stats = KnapsackDFS.solve_knapsack_bnb(
    C, u, w, p;
    time_limit = 60.0,
    max_nodes = 100_000,
    rel_gap = 1e-4,
)

println("objective = ", obj)
println("capacity used = ", sum(x .* w))
println("status = ", stats.status)
```

To solve the same instance with HiGHS as a reference mixed-integer model:

```julia
obj, x = KnapsackDFS.solve_knapsack_highs(C, u, w, p)
```

### Priority-queue API

```julia
include("knapsack_pq.jl")
using .KnapsackPQ

N, C, u, w, p = KnapsackPQ.read_prob("data/prob2.txt")
obj, x = KnapsackPQ.solve_knapsack_bnb_pq(
    C, u, w, p;
    rel_gap_tol = 1e-4,
    max_iters = 100_000,
)

println("objective = ", obj)
println("capacity used = ", sum(x .* w))
```

## Generating custom instances

Load the generator and call `generate_knapsack_problem` with the desired number of item types and output path:

```julia
include("generate_prob_instances.jl")
generate_knapsack_problem(50, "data/my_problem.txt")
```

Note that including the current generator also creates all five default instances because those calls are at the bottom of the file. If you want the file to act purely as a reusable module, wrap the default calls in the same direct-execution guard used by the solver scripts:

```julia
if abspath(PROGRAM_FILE) == @__FILE__
    generate_knapsack_problem(100, "data/prob2.txt")
    # Additional default instances...
end
```

## Project structure

```text
.
|-- data/
|   |-- prob2.txt
|   `-- ...
|-- generate_prob_instances.jl
|-- knapsack_dfs.jl
|-- knapsack_pq.jl
`-- README.md
```

## Output interpretation

- `Obj` is the total profit of the returned integer solution.
- `Cap used` is the total weight consumed and should not exceed the instance capacity.
- An incumbent is the best feasible integer solution found so far.
- An LP bound is an upper bound on the best integer objective available below a search node.
- A relative gap near zero indicates that the incumbent is close to the best known upper bound.

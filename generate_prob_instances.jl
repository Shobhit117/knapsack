function generate_knapsack_problem(n::Int64, file_name::String)
    u = 1 .+ round.(24 * rand(n))
    w = 1 .+ round.(19 * rand(n))
    p = 1 .+ round.(29 * rand(n))
    C = round(2*sum(u .* w)/5)
    data = map(x -> join(x, " "), eachrow(string.(reduce(hcat, [u, w, p]))))
    
    open(file_name, "w") do f
        println(f, string(C))
        for i in 1:n
            println(f, data[i])
        end
    end

end

generate_knapsack_problem(100, "data/prob2.txt")
generate_knapsack_problem(250, "data/prob3.txt")
generate_knapsack_problem(500, "data/prob4.txt")
generate_knapsack_problem(1000, "data/prob5.txt")
generate_knapsack_problem(10000, "data/prob6.txt")
using Random
using StatsBase, Plots
using Distributions
include("main_functions.jl")
include("main_updates.jl")


# INITIALISE diagram arg = max order
(diagram, stats) = initialise_diagram(20,12)
p_INS = diagram.p_INS
diagram.p_REM = 0.5
p_REM = diagram.p_REM
α = diagram.α
println(diagram.p_INS, diagram.p_REM, α)
diagram.debug = 1


function select_update(diagram::Diagram, stats::Statistics)
    functions = [extend_update!, insert_update!, remove_update!, swap_update!]
    rand_index = rand(1:length(functions))
    functions[rand_index](diagram, stats)
end

# Initialize the histogram
n_bins = 500
max_iter = 50
τ_max = diagram.τ_max

# Define the bin edges
bin_edges = range(0, τ_max, length=n_bins+1)

# Define the bin width
dτ = τ_max/n_bins

# Initialize bin counts
bin_counts = zeros(Int, n_bins)

#=
for i in 1:n_bins
    Tend = diagram.vertices[end].τ
    if Tend >= bin_edges[i] && Tend < bin_edges[i+1]
        bin_counts[i] += 1
        break  # Exit the loop after finding the correct bin
    end
end
=#

# Count the occurrences in each bin
for t in 1:max_iter
    # randomly select an updates 
    select_update(diagram, stats)
    it = Int.(floor( diagram.vertices[end].τ / dτ ))
    bin_counts[it+1] += 1
    if diagram.debug == 1
        for i in 1:length(diagram.vertices)
            if diagram.vertices[i].k_out != 0.0 || diagram.vertices[i].k_in != 0.0
                    print("-(",i, ">", diagram.vertices[i].index_ph,")-")
            else
                    print("--")
            end
        end
    end
end

bar(bin_edges[1:end-1], bin_counts, label="Histogram", xlabel="Bins", ylabel="Counts", title="Histogram of Time Values", legend=:topright)

#=
for i in 1:max_iter
  random_function(diagram, stats)
  
  τ = diagram.vertices[end].τ
  # Find the bin index for tau
  bin_index = searchsortedfirst(bins, τ)
  # Increment the count in the bin
  histogram.weights[bin_index] += 1
end

plot(histogram, 
    label="Count",  # Label for the y-axis
    title="Green's function 'distribution' against τ",  # Title of the plot
    xlabel="τ",  # Label for the x-axis
    ylabel="Count")

=#

println("EXTEND = ", stats.N_extend, " , ", stats.N_extend/max_iter * 100, " % ")
println("INSERT = ", stats.N_insert, " , ", stats.N_insert/max_iter * 100, " % ")
println("REMOVE = ", stats.N_remove, " , ", stats.N_remove/max_iter * 100, " % ")
println("SWAP = ", stats.N_swap, " , ", stats.N_swap/max_iter * 100, " % ")

using Random
using StatsBase, Plots
using Distributions
include("main_functions.jl")
include("main_updates.jl")
include("PhysicsFuncs.jl")
include("RandGenFuncs.jl")

# INITIALISE diagram: function = intialise(max_order, max_time, total_momentum)
(diagram, stats) = initialise_diagram(300,100,0)
println("TOTAL MOMENTUM = ", diagram.p)
println("MAX ORDER = ", diagram.n_max)
println("MAX TIME = ", diagram.τ_max)

# Initialise the probabilities with which to choose the INSERT and REMOVE updates
diagram.p_INS = 0.6
diagram.p_REM = 0.6
# Generate p_swap and p_extend with equal contributions
p_swap = 0.5
p_extend = 0.5

# Chemical potential
diagram.mu = -5.2

# Coupling constant
alpha_squared = 5
diagram.α = sqrt(alpha_squared)

# Initialize the histogram
n_bins = 1000
max_iter = 10000000
τ_max = diagram.τ_max
n_max = diagram.n_max
burn_in = 100000

# Define the bin edges
bin_edges = range(0, τ_max, length=n_bins+1)
bin_edges_order = range(0, n_max, length=n_max+1)

# Define the bin width
dτ = τ_max/n_bins

# Initialize bin counts
bin_counts = zeros(Int, n_bins)
bin_counts_order = zeros(Int, n_max+1)

# Burn in 
for t in 1:burn_in
    select_updates_with_weighted_probabilities(diagram, stats, p_swap, p_extend)
end

stats = Statistics(0,0,0,0,0,0,0,0)

# Count the occurrences in each bin
for t in 1:max_iter
    # randomly select an updates manually
    select_updates_with_weighted_probabilities(diagram, stats, p_swap, p_extend)
    n_i = Int.(diagram.n) 
    bin_counts_order[n_i+1] += 1
    #select_update_with_equal_probabiities(diagram, stats)
    it = Int.(floor( diagram.τ / dτ )) 
    bin_counts[it+1] += 1
    if diagram.n == 0 
        stats.N_0 += 1
    end
end

# Normalisation constant HOLSTEIN
C_0 = normalisation_zeroth_order_diagram_holstein(diagram)
N = C_0 / (stats.N_0 * dτ)

bar(bin_edges[1:end-1], bin_counts/maximum(bin_counts), label="Max order = $n_max, Max time = $τ_max", alpha=0.6, width=0.4, xlim=(0,100))
bar(bin_edges_order[1:end], bin_counts_order, label="Max order = $n_max, Max time = $τ_max", alpha=0.6, width=0.4)

println(" --- STATISTICS INFO ---")
println("EXTEND ACCEPTED= ", stats.N_extend, " , ", stats.N_extend/max_iter * 100, " % \n ")

println("INSERT PROPOSED= ", stats.N_ins_proposed, " , ", stats.N_ins_proposed/max_iter * 100, " % ")
println("INSERT ACCEPTED= ", stats.N_insert, " , ", stats.N_insert/max_iter * 100, " % ")
println("Acceptance probability= ", stats.N_insert/stats.N_ins_proposed, " \n ")

println("REMOVE PROPOSED= ", stats.N_rem_proposed, " , ", stats.N_rem_proposed/max_iter * 100, " % ")
println("REMOVE ACCEPTED= ", stats.N_remove, " , ", stats.N_remove/max_iter * 100, " % ")
println("Acceptance probability= ", stats.N_insert/stats.N_ins_proposed, " \n ")

println("SWAP PROPOSED = ", stats.N_swap_proposed, " , ", stats.N_swap_proposed/max_iter * 100, " % ")
println("SWAP ACCEPTED= ", stats.N_swap, " , ", stats.N_swap/max_iter * 100, " % ")
println("Acceptance probability= ", stats.N_swap/stats.N_swap_proposed, " \n ")

println("N_0 = ", stats.N_0)





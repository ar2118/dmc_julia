using Random
using StatsBase, Plots
using Distributions
include("PhysicsFuncs.jl")
include("RandGenFuncs.jl")
include("main_functions.jl")
include("main_updates.jl")

function checking(max_iter::Int64, maxorder, maxtime)

    # INITIALISE diagram: function = intialise(max_order, max_time)
    (diagram, stats) = initialise_diagram(maxorder,maxtime)

    # Initialise the probabilities with which to choose the INSERT and REMOVE updates
    diagram.p_INS = 0.5
    diagram.p_REM = 0.5
    p_swap = 0.5
    p_extend = 0.5

    for t in 1:max_iter
        select_updates_with_weighted_probabilities(diagram, stats, p_swap, p_extend)
        
        n = diagram.n
        n_max = diagram.n_max+2
        non_zero_vertices = collect(1:n+1)
        push!(non_zero_vertices, n_max)

        # PRINT DIAGRAM

        for i in 1:length(diagram.vertices)
            if diagram.vertices[i].k_out != 0.0 || diagram.vertices[i].k_in != 0.0
                    print("-(",i, ">", diagram.vertices[i].index_ph,")-")
            else
                    print("--")
            end
        end
        println("\n")

        # CHECK MOMENTUM
        
        for i in 1:length(diagram.vertices)
            if diagram.vertices[i].index_in > 0 && diagram.vertices[i].index_out > 0
                if diagram.vertices[i].k_in - (constant_c(diagram, i)*diagram.vertices[i].q + diagram.vertices[i].k_out) > 0.00000001
                    println("Momentum not conserved at vertex ", i)
                    return
                end
            end
        end

        # CHECK CONNECTIVITY

        for i in 1:(length(diagram.vertices)-1)
            if diagram.vertices[i].index_in > 0 && diagram.vertices[i].index_out > 0
                if diagram.vertices[i].index_out != non_zero_vertices[i+1]
                    println("connectivity problem (out)")
                end 
                if diagram.vertices[i].index_in != non_zero_vertices[i-1]
                    println("connectivity problem (in)")
                end
            end
        end

        # CHECK PHONON CONNECTIVITY

        for i in 2:(length(diagram.vertices)-1)
            if diagram.vertices[i].index_in > 0 && diagram.vertices[i].index_out > 0
                index_ph_i = diagram.vertices[i].index_ph
                index_ph_j = diagram.vertices[index_ph_i].index_ph
                if i != index_ph_j
                    println("disconnected phonon at vertex", i)
                    return
                end
            end
        end
            println("All good")
    end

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

    for i in 1:length(diagram.vertices)
        println("Vertex ", diagram.vertices[i].index_in, " --> [", i, "] --> ", diagram.vertices[i].index_out,
        "  --(k=", round(diagram.vertices[i].k_in, digits=3),
        ")-->",
        "--(k=", round(diagram.vertices[i].k_out, digits=3), ")-->  ",  "    (with phonon q=", round(diagram.vertices[i].q, digits = 3), " connected to ", diagram.vertices[i].index_ph, "),       τ = ", round(diagram.vertices[i].τ, digits = 3))
    end

end

checking(1000, 2, 50)
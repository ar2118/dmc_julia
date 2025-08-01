using Random
using Distributions
include("main_functions.jl")
include("RandGenFuncs.jl")
include("PhysicsFuncs.jl")

# INSERT UPDATE 
function insert_update!(diagram::Diagram, stats::Statistics)

    stats.N_ins_proposed += 1

    if diagram.debug == 1
        println("-- INSERT --")
    end

    # Condition on order of diagram 
    n = diagram.n
    n_max = diagram.n_max 
    if n == n_max
            if diagram.debug == 1
            println("Max order reached")
            end
        return 

    else

        # Choose an electron line at random
        arr = collect(1:n+1)
        i = rand(1:length(arr))
        push!(arr, n_max+2)
        indexL = arr[ i ]
        indexR = arr[ i + 1 ]
        P_choose_this_line = 1/(n+1)                                            ###################################

        # Choose τ_1, uniformly between τ_L and τ_R
        τ_L = diagram.vertices[indexL].τ
        τ_R = diagram.vertices[indexR].τ
        τ_1 = τ_L + rand() * ( τ_R - τ_L )
        P_choose_τ_1 = 1/(τ_R - τ_L)                                            ###################################

        # Get the momentum of the electron line before the phonon addition
        k = diagram.vertices[indexL].k_out
        w0 = 1

        # Choose τ_2 according to an exponential distribution
        τ_2 = inverse_exp_sampling(τ_1, τ_R, rand(), 1)
        ε = 1
        P_choose_τ_2 = (1/(1-exp(-ε*(τ_R-τ_1)))) * exp(-ε*(τ_2-τ_1))            ###################################
    
        # Generate a phonon with momentum q HOLSTEIN (uniform)
        q = generate_q_from_uniform()
        P_choose_q = 1/(2*π)                                                    ###################################

        P_proposal = P_choose_this_line * P_choose_τ_1 * P_choose_τ_2 * P_choose_q
        P_inver_proposal = 1/(n/2+1)
        weight_ratio = (diagram.α)^2/ (2*π) * exp(-(ϵ_holstein(k-q, diagram) + w0) * (τ_2 - τ_1)) / exp(-(ϵ_holstein(k, diagram) * (τ_2-τ_1)))
        R = P_inver_proposal/P_proposal * weight_ratio
        #R = acceptance_insert_holstein(k, q, τ_1, τ_2, τ_L, τ_R, diagram)
   
        
        #P_accept = weight_ratio * P_inver_proposal / P_proposal

        if diagram.debug == 1
            println("R_ins = ", R)
        end

        u = rand()
        if u <= R 

            # Add the first vertex and give it the correct momentum
            k_in_new = diagram.vertices[indexL].k_out
            k_out_new = diagram.vertices[indexR].k_in
            add_vertex!(diagram, indexL, indexR, τ_1)
            diagram.vertices[indexL+1].k_in = k_in_new
            diagram.vertices[indexL+1].k_out = k_out_new

            # Find where to add the second vertex
            secondlast = length(arr)
            insert!(arr, secondlast, n+2)
            indexL2 = indexL+1
            indexR2 = arr[indexL+2]

            # Add the second vertex and give it the correct momentum
            k_in_new = diagram.vertices[indexL2].k_out
            k_out_new = diagram.vertices[indexR2].k_in
            add_vertex!(diagram, indexL2, indexR2, τ_2)
            diagram.vertices[indexL2+1].k_in = k_in_new
            diagram.vertices[indexL2+1].k_out = k_out_new

            # Connect both vertices with the correct phonon momentum
            connect_vertices!(diagram, indexL+1, indexL+2, q)

            if diagram.debug == 1
                println("ACCEPTED")
            end

            stats.N_insert += 1

        else 
            if diagram.debug == 1
                println("REJECTED")
            end
        end
    end
end

# REMOVE update
function remove_update!(diagram::Diagram, stats::Statistics)
    
    stats.N_rem_proposed += 1

    if diagram.debug == 1
        println("-- REMOVE --")
    end

    # Condition on the order n
    n = diagram.n
    if n == 0
        if diagram.debug == 1
            println("zeroth order diagram, update REJECTED")
        end
        return nothing
    end

    # Choosing a phonon propagator to remove at random
    i1 = rand(2:n+1)

    # Only run update if phonon propagator is over a single electron propagator
    if diagram.vertices[i1].index_ph == i1+1 || diagram.vertices[i1].index_ph == i1-1

        # Find other propagator vertex
        i2 = diagram.vertices[i1].index_ph 

        # Order the indices
        index1 = min(i1, i2)
        index2 = max(i1, i2)

        P_choose_this_arc = 1/(n/2)                                     #############################################

        # Getting everything we need to calculate R
        τ_1 = diagram.vertices[index1].τ
        τ_2 = diagram.vertices[index2].τ
        τ_L = diagram.vertices[index1-1].τ
        arr = collect(1:n+1)
        push!(arr, n_max+2)
        ii = arr[index2+1]
        τ_R = diagram.vertices[ii].τ 
        q = diagram.vertices[index1].q
        k = diagram.vertices[index1].k_in
        w0 = 1

        P_choose_this_line = 1/(n-1)                                            ###################################
        P_choose_τ_1 = 1/(τ_R - τ_L)                                            ###################################
        ε = 1
        P_choose_τ_2 =(1/(1-exp(-ε*(τ_R-τ_1)))) * exp(-ε*(τ_2-τ_1))               ###################################
        P_choose_q = 1/(2*π)                                                    ###################################

        P_proposal = P_choose_this_line * P_choose_τ_1 * P_choose_τ_2 * P_choose_q
        P_inver_proposal = P_choose_this_arc
        weight_ratio = (diagram.α)^2 / (2*π) * exp(-(ϵ_holstein(k-q, diagram) + w0) * (τ_2 - τ_1)) / exp(-(ϵ_holstein(k, diagram) * (τ_2-τ_1)))

        R = P_proposal/P_inver_proposal * 1/weight_ratio
        #R = acceptance_remove_holstein(k, q, τ_1, τ_2, τ_L, τ_R, diagram)

        if diagram.debug == 1
            println("R_rem = ", R)
        end

        u = rand()

        if u <= R 

            # Carry out the update
            remove_arc!(diagram, index1, index2)
            stats.N_remove += 1
            if diagram.debug == 1
                println("ACCEPTED")
            end

        else
            if diagram.debug == 1
                println("REJECTED")
            end
        end

    else 

        if diagram.debug == 1
            println("REJECTED (encapsulates another propagator)")
        end
        nothing # Update is rejected if phonon arc encapsulates at least another

    end
end

# SWAP UPDATE
function swap_update!(diagram::Diagram, stats::Statistics)

    stats.N_swap_proposed += 1

    if diagram.debug == 1
        println("-- SWAP --")
    end

    # Reject if there are no vertices
    n = diagram.n
    if n == 0
        if diagram.debug == 1
            println("REJECTED: order zero")
        end
        return 
    end

    # Choose a random propagator with uniform probability
    index1 = rand(2:n) 
    index2 = index1 + 1

    # Reject if they are connected by phonon
    if diagram.vertices[index1].index_ph == index2 
        if diagram.debug == 1
            println("REJECTED: same phonon")
        end
        return 
    end

    # Getting the variables necessary for acceptance
    k = diagram.vertices[index1].k_out
    q_1 = diagram.vertices[index1].q
    q_2 = diagram.vertices[index2].q
    τ_1 = diagram.vertices[index1].τ
    τ_2 = diagram.vertices[index2].τ

    c_1 = constant_c(diagram, index1)
    c_2 = constant_c(diagram, index2)

    R = acceptance_swap_holstein(k, q_1, q_2, τ_1, τ_2, c_1, c_2)

    if diagram.debug == 1
        println("R= ", R)
    end

    u = rand()

    if u <= R 
        # Carry out the update
        swap_vertices!(diagram, index1, index2)
        stats.N_swap += 1
        if diagram.debug == 1
            println("ACCEPTED")
        end
    else
        if diagram.debug == 1
            println("REJECTED")
        end
    end

end

function extend_update!(diagram::Diagram, stats::Statistics)

    if diagram.debug == 1
        println("-- EXTEND --")
    end

    # Find second last vertex time
    n = diagram.n 
    τ_second_last = diagram.vertices[n+1].τ

    # Choose new time according to an exponential distribution
    τ_max = diagram.τ_max

    # Momentum of electron propagator
    k = diagram.p

    #=
    function inverse_exp_sampling(a, b, x)
        y = log(1 / (x * (exp(-b) - exp(-a)) + exp(-a)) )
        return y
    end
    τ_new = inverse_exp_sampling(τ_second_last, τ_max, rand())
    =#
    τ_new = inverse_exp_sampling(τ_second_last, τ_max, rand(), ϵ_holstein(k, diagram))
    

    #HAHN METHOD
    # Propose new time (omega = 1)
    #τ_new = τ_second_last - log(1-rand()) / (ϵ_holstein(k, diagram))
    
    # Acceptance is always 1, so accept new time
    if τ_new < τ_max
        diagram.vertices[end].τ = τ_new
        diagram.τ = τ_new
        if diagram.debug == 1
            println("ACCEPTED")
        end
        # Record statistics
        stats.N_extend += 1
    end

end
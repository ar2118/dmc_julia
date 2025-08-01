# Initialising everything
mutable struct Vertex
    k_in::Float64                       # Incoming branch
    k_out::Float64                      # Outgoing branch
    q::Float64                          # Phonon
    τ::Float64                          # Time index  
    index_in::Int64                     # Incoming index
    index_out::Int64                    # Outgoing index
    index_ph::Int64                     # Phonon index
end

mutable struct Diagram
    α::Float64                          # Coupling strength
    p::Float64                          # Total diagram momentum
    τ::Float64                          # Total diagram length
    τ_max::Float64                      # Maximum diagram length    
    n::Int64                            # Diagram order  
    n_max::Int64                        # Maximmum diagram order
    vertices::Array{Vertex, 1}          # ARRAY of vertices in diagram
    p_INS::Float64                      # Probability of choosing an insert update
    p_REM::Float64                      # Probability of choosing a remove update
    debug::Int64                        # DEBUG (0 = off, 1 = on)
    mu::Float64                         # Chemical potential mu
end

mutable struct Statistics
    N_insert::Int64                     # Number of times an arc is inserted
    N_remove::Int64                     # Number of times an arc is removed
    N_swap::Int64                       # Number of times vertices are swapped
    N_extend::Int64                     # Number of times the diagram is extended 
    N_ins_proposed::Int64               # Number of times INS is proposed  
    N_rem_proposed::Int64               # Number of times REM is proposed  
    N_swap_proposed::Int64              # Number of times SWAP is proposed  
    N_0::Int64                          # Number of zeroth order diagrams
end

function initialise_diagram(max_order, max_length, total_momentum)

    # Max order
    NMAX = max_order + 2

    P_total = total_momentum

    # Initialising the HEAD and TAIL of the diagram
    vHEAD = Vertex(
        0,          # k_in
        P_total,    # k_out
        0,          # q
        0,          # τ_i
        -1,         # index_in
        2,       # index_out
        0           # index_ph
    )
    vTAIL = Vertex(
        P_total,    # k_in
        0,          # k_out
        0,          # q
        1,          # τ_i
        1,          # index_in
        -1,         # index_out
        0           # index_ph
    )


    # Create an array of zeros for the vertices
    vertices_array = fill(Vertex(0.0, 0.0, 0.0, 0.0, 0, 0, 0), NMAX)

    # Assign vertex1 and vertex2 to the first and last positions
    vertices_array[1] = vHEAD
    vertices_array[end] = vTAIL

    diagram = Diagram(
    1.0,                # α
    P_total,            # p
    1.0,                # τ
    10.0,               # τ_max
    0,                  # n
    0,                  # n_max
    vertices_array,     # vertices
    0.5,                # P_ins
    0.5,                # P_rem
    0,                  # DEBUG OFF
    0.0                 # Chemical potential mu
    )
    
    stats = Statistics(
    0,                  # N_insert
    0,                  # N_remove
    0,                  # N_swap
    0,                  # N_extend
    0,                  # N_ins_proposed
    0,                  # N_rem_proposed
    0,                  # N_swap_proposed
    0                   # N_0
    )

    diagram.n_max = max_order
    diagram.τ_max = max_length

    return diagram, stats

end

function add_vertex!(diagram::Diagram, index_before::Int64, index_after::Int64, τ_new::Float64)

    if diagram.debug == 1
        println("FUNC index before and after are: ", (index_before, index_after))
    end

    τ_i = diagram.vertices[index_before].τ
    NMAX = diagram.n_max + 2

    if diagram.n  == diagram.n_max
        if diagram.debug == 1
            println("MAX ORDER REACHED")
        end
        return nothing
    else
        
        # Function to find the first non-zero vertex after the index = index
        function find_index_after_index(diagram::Diagram, τ_i::Float64, index)
            for i in index+1:NMAX
                if diagram.vertices[i].τ > τ_i && diagram.vertices[i].index_in != 0
                    return i
                end
            end
        end

        for i in 1:length(diagram.vertices)

            # Fix all phonon indices (if the phonon connection is after the new vertex then its index needs to += 1)
            if diagram.vertices[i].index_ph > index_before 
                diagram.vertices[i].index_ph += 1       
            end
            
        end

        # Shift elements after the vertex to be inserted - we make a GAP
        diagram.vertices[index_before+1:NMAX-1] = diagram.vertices[index_before:NMAX-2]

        # Create the new vertex
        k_new = diagram.vertices[index_before].k_out
        #println("both k_out and k_in according to function = ", k_new)

        #println("INDEX BEFORE AND AFTER AS THEY ARE STORED: ", (index_before, index_after))
        new_vertex = Vertex(k_new, k_new, 0, τ_new, index_before, index_after, 0)
        
        # Insert the new vertex in the GAP
        diagram.vertices[index_before+1] = new_vertex

        # Fixing index_out of the indices before the one we are adding (didnt have this problem before pre-allocation)
        for i in 1:length(diagram.vertices)
            t = diagram.vertices[i].τ
            index_out_new = find_index_after_index(diagram, t, i)
            #println("INDEX_OUT_NEW for index ", i, " is ", index_out_new)
            if diagram.vertices[i].index_out > 0 && diagram.vertices[i].index_in > 0
                diagram.vertices[i].index_out = index_out_new
                diagram.vertices[i].index_in = i-1
            end
        end

        # Fixing the in index of the NMAX vertex
        diagram.n += 1
        diagram.vertices[end].index_in = diagram.n + 1
    end    
end

function connect_vertices!(diagram::Diagram, index1::Int64, index2::Int64, q::Float64)

    # index2 must be after index1

    # Fixing the first index
    diagram.vertices[index1].q = q
    diagram.vertices[index1].index_ph = index2
    diagram.vertices[index1].k_out -= q

    # Fixing the last index
    diagram.vertices[index2].q = q
    diagram.vertices[index2].index_ph = index1
    diagram.vertices[index2].k_in -= q

end

function remove_arc!(diagram::Diagram, i1::Int64, i2_initial::Int64)

    NMAX = diagram.n_max + 2

    # Fix indices
    for i in 1:length(diagram.vertices)
        # Fix all indices to the right
        if i > i1 && diagram.vertices[i].index_in > 0
            diagram.vertices[i].index_in -= 1
        end
        if i > i1 && diagram.vertices[i].index_out > 0 && diagram.vertices[i].index_out < NMAX
            diagram.vertices[i].index_out -= 1
        end
        #=
        println("BEFORE INDEX PH CHANGES")
        for i in 1:length(diagram.vertices)
            if diagram.vertices[i].k_out != 0.0 && diagram.vertices[i].k_in != 0.0
                    print("-(",i, ">", diagram.vertices[i].index_ph,")-")
            else
                    print("--")
            end
        end
        =#
        if diagram.vertices[i].index_ph > i1 # Careful here
            diagram.vertices[i].index_ph -= 1
        end
        #=
        println("AFTER INDEX PH CHANGES")
        for i in 1:length(diagram.vertices)
            if diagram.vertices[i].k_out != 0.0 && diagram.vertices[i].k_in != 0.0
                    print("-(",i, ">", diagram.vertices[i].index_ph,")-")
            else
                    print("--")
            end
        end
        =#
    end

    # Shift all vertices to the right of the one we are removing, and fill the gap with empty vertex spots
    diagram.vertices[i1:NMAX-2] = diagram.vertices[i1+1:NMAX-1] 
    diagram.vertices[NMAX-1] = Vertex(0,0,0,0,0,0,0)
    #=
    println("AFTER FIRST SHIFT")
    for i in 1:length(diagram.vertices)
        if diagram.vertices[i].k_out != 0.0 && diagram.vertices[i].k_in != 0.0
                print("-(",i, ">", diagram.vertices[i].index_ph,")-")
        else
                print("--")
        end
    end
    =#

    i2 = i2_initial - 1

    # Fix indices
    for i in 1:length(diagram.vertices)
        # Fix all indices to the right
        if i > i2 && diagram.vertices[i].index_in > 0
            diagram.vertices[i].index_in -= 1
        end
        if i > i2 && diagram.vertices[i].index_out > 0 && diagram.vertices[i].index_out < NMAX
            diagram.vertices[i].index_out -= 1
        end
        if diagram.vertices[i].index_ph > i2 # Careful here
            diagram.vertices[i].index_ph -= 1
        end
    end

    # Shift all vertices to the right of the one we are removing, and fill the gap with empty vertex spots
    diagram.vertices[i2:NMAX-2] = diagram.vertices[i2+1:NMAX-1] 
    diagram.vertices[NMAX-1] = Vertex(0,0,0,0,0,0,0)

    # Change order by -2
    diagram.n -= 2

end

function swap_vertices!(diagram::Diagram, index1::Int64, index2::Int64)

    # METHOD: Switch both vertices (i <-> j), switch times, switch electron connectivity. Conserve momentum by being careful.
    NMAX = diagram.n_max + 2

    # Copying information from the vertices BEFORE the swap
    index_ph_old_1 = deepcopy(diagram.vertices[index1].index_ph)
    τ_old_1 = deepcopy(diagram.vertices[index1].τ)
    q_old_1 = deepcopy(diagram.vertices[index1].q)
    index_in_old_1 = deepcopy(diagram.vertices[index1].index_in)

    index_ph_old_2 = deepcopy(diagram.vertices[index2].index_ph)
    τ_old_2 = deepcopy(diagram.vertices[index2].τ)
    q_old_2 = deepcopy(diagram.vertices[index2].q)
    index_out_old_2 = deepcopy(diagram.vertices[index2].index_out)

    #println("Q_OLD_1 A = ", q_old_1)

    #println("The two OLD vertices are ", diagram.vertices[index1], " and ", diagram.vertices[index2])

    # Swap the two vertices in the array
    function swap!(arr, i, j)
        temp = arr[i]
        arr[i] = arr[j]
        arr[j] = temp
    end
    # Swap both vertices fully
    swap!(diagram.vertices, index1, index2)

    # Switching the times to stay time ordered
    diagram.vertices[index1].τ = τ_old_1
    diagram.vertices[index2].τ = τ_old_2
    # Change connectivity
    diagram.vertices[index1].index_in = index_in_old_1
    diagram.vertices[index1].index_out = index2
    diagram.vertices[index2].index_in = index1
    diagram.vertices[index2].index_out = index_out_old_2
    # We also need to fix the phonon indices of vertices that have not been swapped (e.g. if they are connected to vertices that have been swapped)
    diagram.vertices[index_ph_old_1].index_ph = index2 
    diagram.vertices[index_ph_old_2].index_ph = index1

    #println("Q_OLD_1 B = ", q_old_1)

    #println("The two new vertices are ", diagram.vertices[index1], " and ", diagram.vertices[index2])

    if constant_c(diagram, index1) == 1 && constant_c(diagram, index2) == -1  # If phonons cross after switch
        #println("CORRECT ONE")
        diagram.vertices[index1].k_out -= q_old_1
        diagram.vertices[index1].k_in -= q_old_1
        diagram.vertices[index2].k_in -= q_old_2
        diagram.vertices[index2].k_out -= q_old_2

    elseif constant_c(diagram, index1) == -1 && constant_c(diagram, index2) == 1 # phonons dont cross after switch
        #println("INCORRECT ONE (2)")
        diagram.vertices[index1].k_in += q_old_1
        diagram.vertices[index1].k_out += q_old_1
        diagram.vertices[index2].k_in += q_old_2
        diagram.vertices[index2].k_out += q_old_2

    elseif constant_c(diagram, index1) == -1 && constant_c(diagram, index2) == -1 # both phonons go backwards
        #println("INCORRECT ONE (3)")

        diagram.vertices[index1].k_out -= q_old_1
        diagram.vertices[index1].k_in -= q_old_1
        diagram.vertices[index2].k_in += q_old_2
        diagram.vertices[index2].k_out += q_old_2

    elseif constant_c(diagram, index1) == 1 && constant_c(diagram, index2) == 1 # both phonons go forward
        #println("INCORRECT ONE (4)")

        diagram.vertices[index1].k_out += q_old_1
        diagram.vertices[index1].k_in += q_old_1
        diagram.vertices[index2].k_in -= q_old_2
        diagram.vertices[index2].k_out -= q_old_2

    end
    #println("The two new vertices AFTER MOM TWEAK are ", diagram.vertices[index1], " and ", diagram.vertices[index2])


end
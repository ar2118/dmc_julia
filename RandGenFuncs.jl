include("PhysicsFuncs.jl")
include("main_functions.jl")
using Distributions

# Acceptance expression for INSERT for FROHLICH
function acceptance_insert_frohlich(k, q, τ_1, τ_2, τ_L, τ_R, n, diagram::Diagram)

    p_INS = diagram.p_INS
    p_REM = diagram.p_REM
    α = diagram.α

    ω = 1

    # Define W(X) and W(Y)
    W_X = - exp( ϵ_frohlich(k) * ( τ_R - τ_L ) )
    W_Y = - α ^ 2 * exp( ϵ_frohlich(k) * ( τ_1 - τ_L ) ) * exp( ϵ_frohlich(k) * ( τ_R - τ_2 ) ) * exp( ϵ_frohlich(k-q) * ( τ_2 - τ_1 ) ) * exp( ω * ( τ_2 - τ_1 ) ) 

    W_Y_dividedby_W_X = α ^ 2 * exp( ( -ϵ_frohlich(k-q) + ϵ_frohlich(k) - ω ) * (τ_1 - τ_2) )

    # Define P(X → Y) and  P(Y → X)
    P_XY = p_INS * 1 / ( (n+1) * (τ_R - τ_L) ) * ω * exp( -ω * (τ_2 - τ_1)) * ( (τ_2 - τ_1)/(2*3.14)  ^ 3/2) * exp( -q ^ 2 / 2 * (τ_2 - τ_1) )
    P_YX = p_REM / (n/2 +1)

    # Calculate R
    R = W_Y_dividedby_W_X * P_YX / P_XY

    return R
end

# Acceptance expression for INSERT
function acceptance_insert_holstein(k, q, τ_1, τ_2, τ_L, τ_R, diagram::Diagram)

    p_INS = diagram.p_INS
    p_REM = diagram.p_REM
    α = diagram.α
    n = diagram.n
    τ_max = diagram.τ_max
    w0 = 1

    
    numerator = p_REM * (n+1) * (τ_R - τ_L) * (1 - exp(-(τ_R - τ_1))) * α^2 * exp( -(ϵ_holstein(k-q, diagram) + ϵ_holstein(k, diagram)) * (τ_2 - τ_1) )
    denominator = p_INS * (n/2 + 1)

    R = numerator / denominator

    return R

end

# Acceptance expression for INSERT
function acceptance_remove_holstein(k, q, τ_1, τ_2, τ_L, τ_R, diagram::Diagram)

    p_INS = diagram.p_INS
    p_REM = diagram.p_REM
    α = diagram.α
    n = diagram.n
    τ_max = diagram.τ_max

    numerator = p_REM * (n-1) * (τ_R - τ_L) * (1 - exp(-(τ_R - τ_1))) * (α^2) * exp( -(ϵ_holstein(k-q, diagram) - ϵ_holstein(k, diagram)) * (τ_2 - τ_1) )
    denominator = p_INS * (n/2)

    R = denominator / numerator

    return R

end

# Acceptance expression for INSERT
#=
function acceptance_insert_holstein_old(k, q, τ_1, τ_2, τ_L, τ_R, n, diagram::Diagram)

    p_INS = diagram.p_INS
    p_REM = diagram.p_REM
    α = diagram.α

    ω = 1

    # Define W(X) and W(Y)
    W_X = - exp( ϵ_holstein(k, diagram) * ( τ_R - τ_L ) )
    W_Y = - α ^ 2 * exp( ϵ_holstein(k, diagram) * ( τ_1 - τ_L ) ) * exp( ϵ_holstein(k, diagram) * ( τ_R - τ_2 ) ) * exp( ϵ_holstein(k-q, diagram) * ( τ_2 - τ_1 ) ) * exp( ω * ( τ_2 - τ_1 ) ) 

    W_Y_dividedby_W_X = α ^ 2 * exp( ( -ϵ_holstein(k-q, diagram) + ϵ_holstein(k, diagram) - ω ) * (τ_1 - τ_2) )

    # Define P(X → Y) and  P(Y → X)
    P_XY = p_INS * 1 / ( (n+1) * (τ_R - τ_L) ) * ω * exp( -ω * (τ_2 - τ_1)) * 1 / (2 * pi)
    P_YX = p_REM / (n/2 + 1)

    # Calculate R
    R = W_Y_dividedby_W_X * P_YX / P_XY 

    return R
end
=#

function acceptance_swap_frohlich(k, q_1, q_2, τ_1, τ_2, c_1, c_2)

    a = ϵ_frohlich(k + c_1*q_1 - c_2*q_2) 
    b = ϵ_frohlich(k)
    c = (c_1 - c_2)

    R = exp( - ( a - b - c ) * ( τ_2 - τ_1 ) )

    return R
end

function acceptance_swap_holstein(k, q_1, q_2, τ_1, τ_2, c_1, c_2)

    a = ϵ_holstein(k + c_1*q_1 - c_2*q_2, diagram) 
    b = ϵ_holstein(k, diagram)
    c = (c_1 - c_2)

    R = exp( - ( a - b - c ) * ( τ_2 - τ_1 ) )

    return R
end

# Sampling from an exponential distribution of the form Ae^(-ϵx)

function inverse_exp_sampling(a, b, x, ϵ)

    A = ϵ / (exp(-ϵ*a) - exp(-ϵ*b))
    y = - 1/ϵ * log( exp(-ϵ*a) - ϵ*x/A )
    return y

end

# Generating a phonon from normal distribution

function generate_q_from_normal(m, μ, τ_1, τ_2)
    #m=0.0001
    #μ = 0
    sigma = m/sqrt((τ_2 - τ_1)^2)
    normal_dist = Normal(μ, sigma)
    q = rand(normal_dist)
end

function generate_q_from_uniform()
    q = rand()*2*pi - pi  
    return q
end

# Make the function to generate the constant c needed in R (see Hahn p.68)
function constant_c(diagram::Diagram, index::Int64)
    if diagram.vertices[index].index_ph > index
        c = 1
        return c
    else 
        c = -1
        return c
    end
end

function select_update_with_equal_probabiities(diagram::Diagram, stats::Statistics)
    functions = [extend_update!, insert_update!, remove_update!, swap_update!]
    rand_index = rand(1:length(functions))
    functions[rand_index](diagram, stats)
end

function select_updates_with_weighted_probabilities(diagram::Diagram, stats::Statistics, p_swap, p_extend)

    p_insert = diagram.p_INS
    p_remove = diagram.p_REM

    probabilities = [p_insert, p_remove, p_swap, p_extend]
    normalised_probabilities = probabilities/sum(probabilities)

    chosen_index = rand(Categorical(normalised_probabilities))

    # Return the selected function
    if chosen_index == 1
        insert_update!(diagram, stats)
        return
    elseif chosen_index == 2
        remove_update!(diagram, stats)
        return
    elseif chosen_index == 3
        swap_update!(diagram, stats)
        return 
    else
        extend_update!(diagram, stats)
        return 
    end

end

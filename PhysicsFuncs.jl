# Energy relation
function ϵ_frohlich(k)
    energy = k ^ 2 / 2
    return energy
end

function ϵ_holstein(k, diagram)
    mu = diagram.mu
    # 1 Dimension
    energy = - 2*cos(k) - mu 
    return energy
end

# Normalisation for zeroth order diagram HOLSTEIN
function normalisation_zeroth_order_diagram_holstein(diagram)
    k = diagram.p
    τ_max = diagram.τ_max
    y = ( 1 - exp(-ϵ_holstein(k, diagram)*τ_max) ) / ϵ_holstein(k, diagram)
    return y
end

# Normalisation for zeroth order diagram FRHOLICH
function normalisation_zeroth_order_diagram_frohlich(diagram)
    k = diagram.p
    τ_max = diagram.τ_max
    y = ( 1 - exp(-ϵ_frohlich(k)*τ_max) ) / ϵ_frohlich(k)
    return y
end

using Distributions, StatsBase, Plots, GLM, DataFrames


function plot_and_save_histogram()

    # Parameters
    τ_max = diagram.τ_max
    n_max = diagram.n_max
    mu = diagram.mu
    total_momentum = diagram.p
    coupling_const = round(diagram.α, digits=4)

    display(
    bar(bin_edges[1:end-1], 
        bin_counts/maximum(bin_counts), 
        title="Green's function versus \$ \\tau \$ \n \$ k= $total_momentum, \\mu = $mu, \\alpha = $coupling_const \$", 
        alpha=0.6, 
        width=0.4, 
        xlim=(0,100),
        fontfamily = "Times New Roman",
        xlabel="\$ \\tau \$", 
        ylabel="\$ G(k, \\tau) \$", 
        label="DMC Data"
        )
    )

    # Specify the folder and file name
    folder = "/Users/alexroger/Desktop/DMC/Plots"
    filename = "α$coupling_const μ$mu k$total_momentum HIST.pdf"
    # Combine the folder and filename to create the full path
    full_path = joinpath(folder, filename)
    # Save the plot to the specified folder
    savefig(full_path)
end

plot_and_save_histogram()


function fit_curve()

    # Parameters
    τ_max = diagram.τ_max
    n_max = diagram.n_max
    mu = diagram.mu
    total_momentum = diagram.p
    coupling_const = round(diagram.α, digits=4)
    τ_fit_start = 4
    τ_fit_end = 10

    bin_counts_normalised = bin_counts/maximum(bin_counts)

    log_bin_counts = [x != 0 ? log(x) : x for x in bin_counts_normalised]
    bin_centers = (bin_edges[1:end-1] .+ bin_edges[2:end]) ./ 2

    #Filter for values of τ after a specific value
 
    filtered_bin_centers = bin_centers[(bin_centers .>= τ_fit_start) .& (bin_centers .<= τ_fit_end)]
    filtered_log_bin_counts = log_bin_counts[(bin_centers .>= τ_fit_start) .& (bin_centers .<= τ_fit_end)]

    # Create a DataFrame for the data
    df = DataFrame(filtered_bin_centers=filtered_bin_centers, filtered_log_bin_counts=filtered_log_bin_counts)

    # Fit the linear model
    linear_model = fit(LinearModel, @formula(filtered_log_bin_counts ~ filtered_bin_centers), df)

    # Extract coefficients
    intercept = coef(linear_model)[1]
    slope = coef(linear_model)[2]

    println("Intercept: ", intercept)
    println("Slope: ", slope)

    # Generate the linear fit line
    fitted_line = intercept .+ slope .* filtered_bin_centers

    E_0 = round((diagram.mu - slope), digits=5)

    # Plot the original data and the fit
    display(plot(bin_centers, 
        fontfamily = "Times New Roman",
        log_bin_counts, 
        label="DMC data", 
        xlabel="\$ \\tau \$", 
        ylabel="\$ \\log{G(k, \\tau)} \$", 
        title="Log of Green's function versus \$ \\tau \$ \n \$ k= $total_momentum, \\mu = $mu, \\alpha = $coupling_const \$",
        legend=:topright))
    display(plot!(filtered_bin_centers, fitted_line, label="Linear Fit, \$ E_0 = \$ $E_0", color=:red, lw=2))

    # Specify the folder and file name
    folder = "/Users/alexroger/Desktop/DMC/Plots"
    filename = "α$coupling_const μ$mu k$total_momentum E$E_0.pdf"
    # Combine the folder and filename to create the full path
    full_path = joinpath(folder, filename)
    # Save the plot to the specified folder
    savefig(full_path)

    return E_0

end



plot_and_save_histogram()
E_0 = fit_curve()

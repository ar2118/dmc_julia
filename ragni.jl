using Plots

# Ragni theoretical results
c_ragni = [0, 0.2487, 0.51333, 0.78394, 1.055, 1.307, 1.5745, 1.8402, 2.11025, 2.3763, 2.6404, 2.906, 3.1671, 3.44369, 3.68578, 3.9532, 4.20969, 4.46079, 4.69307, 5.027]
e_ragni = [-2, -2.115, -2.2595, -2.374, -2.512, -2.6449, -2.777, -2.9362, -3.07609, -3.2424, -3.4025, -3.568, -3.74669, -3.95849, -4.113, -4.3385, -4.577, -4.8058, -4.995, -5.2598]

# Step 1: Manually input the values for the arrays
Energy = [-2, -2.02786, -2.11245, -2.25923, -2.47285, -2.57463, -2.71857, -2.87027, -2.999, -3.30037, -3.99654, -4.84, -3.63282, -4.4081, -5.26]  # Example values for Energy
coupling = [0, 0.25, 0.5, 0.75, 1, 1.095, 1.2247, 1.3229, 1.4142, 1.5811, 1.8708, 2.1213, 1.7321, 2, 2.2361]  # Example values for Coupling
coupling_squared = coupling.^2
# Step 2: Create the plot

scatter(
    coupling_squared, Energy,
    xlabel = "Electron-phonon coupling constant, \$ \\alpha  = |V_{e-ph}|^2 \\propto g^2 \$",  # Latex syntax for alpha
    ylabel = "Polaron ground state energy, \$ E_0 \$",  # Latex syntax for E_0
    title = "Energy vs Coupling ",
    label = "DMC",  # Legend label
    xlim = (-0.2, 6.2),
    ylim = (-5.5, -1.8),
    lw = 2,  # Line width
    markershape = :x,  # Shape of the markers
    markercolor = :black,  # Color of the markers
    grid = true,  # Enable grid
    legend = :topright,  # Position of the legend
    markerstrokewidth = 2,
    markersize=3
)

plot!(
    c_ragni, e_ragni,
    label = "DMC from Ragni's paper",
    markershape = :circle,  # Shape of the markers
    markercolor = :red,  # Color of the markers
    markersize = 1.5,
    markerstrokewidth=0,
    linecolor=:red
)

# Display the plot
function save()
    # Specify the folder and file name
    folder = "/Users/alexroger/Desktop/DMC/Plots"
    filename = "ragni comparison.pdf"
    # Combine the folder and filename to create the full path
    full_path = joinpath(folder, filename)
    # Save the plot to the specified folder
    savefig(full_path)
end
save()
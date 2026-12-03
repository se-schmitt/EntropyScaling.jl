# # `EntropyScaling.jl`: Example 1 - Using RES models
#
# Entropy scaling is a modeling method for transport properties which is based on fundamental equations of state (EoS). It uses the observation, that transport properties, when properly scaled, are a monovariate function of the residual entropy $s_r$. The latter is usually calculated with an EoS. `EntropyScaling.jl` works best in combination with [`Clapeyron.jl`](https://github.com/ClapeyronThermo/Clapeyron.jl) which provides a large variety of different equations of state (EOS). Additionally, we will use the [`CoolProp.jl`](https://coolprop.org/coolprop/HighLevelAPI.html) package to enable the loading of parameters for Multiparameter EoS, a class of EoS providing very precise property calculations. The `RefpropRES` model used in this example are based on these EoS.

# ## Setup
#
# Load the required packages.

using EntropyScaling, Clapeyron, CoolProp, CairoMakie

# A small helper for axis labels (italic value name + unit):
macro label_str(str)
    splt_str = string.(strip.(split(str, "/")))
    @assert (length(splt_str) == 2) "Only one '/' allowed!"
    valname, units = splt_str
    return rich(rich(valname, font = :italic), " / " * units)
end

# ### 1. Create the entropy scaling model
#
# In this example, we will calculate the viscosity and thermal conductivity of the refrigerant R134a based on the model from *Yang et al. (2021)*. First we need to create the entropy scaling model object:

model = RefpropRES("R134a")

# This automatically loads the CoolProp EOS through [`Clapeyron.jl`](https://github.com/ClapeyronThermo/Clapeyron.jl) and the respective entropy scaling parameters from *Yang et al. (2021)*. As displayed, there are parameters to calculate the viscosity and the thermal conductivity available for R134a.

# ### 2. Calculating transport properties
#
# The transport properties can be calculated through the functions [`viscosity(model, p, T, x=[1])`](@ref) and [`thermal_conductivity(model, p, T, x=[1])`](@ref). Similar functions exist for diffusion coefficients ([`self_diffusion_coefficient`](@ref) and [`MS_diffusion_coefficient`](@ref)). However, no parameters for the `RefpropRES` model for calculating diffusion coefficients are available.
#
# In this example, we calculate the viscosity and thermal conductivity of saturated vapor and liquid states at temperatures $T / T_c \in \{0.5, 0.52, \dots , 0.88, 0.9\}$.

Tc = first(crit_pure(model.eos))
Tx = Tc .* [0.5:0.02:0.9;]
px = first.(saturation_pressure.(model.eos, Tx))

# Now, we have $T-p$ states at which we can calculate the transport properties. As we want to calculate both liquid and vapor states, we need to provide the phase through the `phase` keyword. Internally, the density is first calculated at the $T, p$ state and then the function `EntropyScaling.ϱT_viscosity(model, ϱ, T, x=[1])` (equivalently for thermal conductivity) is called.

ηl = viscosity.(Ref(model), px, Tx; phase=:liquid)	# TODO -> fix broadcasting
ηv = viscosity.(Ref(model), px, Tx; phase=:vapor)

λl = thermal_conductivity.(Ref(model), px, Tx; phase=:liquid)
λv = thermal_conductivity.(Ref(model), px, Tx; phase=:vapor)


# ### 3. Plotting the results

fig = Figure()
ax_η = Axis(fig[1,1]; title="Viscosity R134a", ylabel=label"η / Pa s", yscale=log10)
hidexdecorations!(ax_η, grid = false)
ax_λ = Axis(fig[2,1]; title="Thermal conductivity R134a", xlabel=label"T / K", ylabel=label"λ / W m⁻¹ K⁻¹")
colorrange, colorscale =(1e3, 2e6), log10

scatter!(ax_η, Tx, ηl; color=px, marker=:utriangle, colorrange, colorscale)
scatter!(ax_η, Tx, ηv; color=px, marker=:diamond, colorrange, colorscale)
scatter!(ax_λ, Tx, λl; color=px, marker=:utriangle, colorrange, colorscale, label="sat. liquid")
scatter!(ax_λ, Tx, λv; color=px, marker=:diamond, colorrange, colorscale, label="sat. vapor")

Colorbar(fig[:,2]; colorrange, scale=colorscale, label=label"p / Pa", ticks=10.0.^(3:6))
axislegend(ax_λ; framevisible=false)
fig


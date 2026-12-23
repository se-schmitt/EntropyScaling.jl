# # Pre-parameterized models from literature
#
# Published entropy scaling parameters are included in the database of `EntropyScaling.jl`, so these models are created from the component names alone, incl.
#
# - **component-specific models** (fitted for each fluid): [`RefpropRES`](@ref) [yang_linking_2022,yang_entropy_2021](@cite), [`RefpropRES2025`](@ref) [martinek_entropy_2025](@cite)
# - **group-contribution models** (predictive, from functional groups): [`GCES`](@ref) [lotgering-lin_group_2015,hopp_thermal_2019](@cite)
#
# If no parameters are available for your fluid, you can [fit your own model](fitting.md).

# Load the required packages.

using EntropyScaling, Clapeyron, CoolProp, CairoMakie

# ::: details Setup

# A small helper for axis labels (italic value name + unit):
macro label_str(str)
    splt_str = string.(strip.(split(str, "/")))
    @assert (length(splt_str) == 2) "Only one '/' allowed!"
    valname, units = splt_str
    return rich(rich(valname, font = :italic), " / " * units)
end

# :::

# ## Component-specific model: `RefpropRES`
#
# The [`RefpropRES`](@ref) model is based on multiparameter EoS, a class of EoS providing very accurate property calculations. Their parameters are loaded through the [`CoolProp.jl`](https://coolprop.org/coolprop/HighLevelAPI.html) package. The EOS as well as the entropy scaling model require experimental data and, thus, they are only available for few components. 

# ### 1. Create the entropy scaling model
#
# In this example, we will calculate the viscosity and thermal conductivity of the refrigerant R134a with the [`RefpropRES`](@ref) model. First we need to create the entropy scaling model:

model = RefpropRES("R134a")

# This automatically loads the CoolProp EOS through [`Clapeyron.jl`](https://github.com/ClapeyronThermo/Clapeyron.jl) and the respective entropy scaling parameters from *Yang et al. (2021)*. As displayed, there are parameters to calculate the viscosity and the thermal conductivity available for R134a.

# ### 2. Calculating transport properties
#
# The transport properties can be calculated through the functions [`viscosity(model, p, T, x=[1])`](@ref) and [`thermal_conductivity(model, p, T, x=[1])`](@ref). Similar functions exist for diffusion coefficients ([`self_diffusion_coefficient`](@ref) and [`MS_diffusion_coefficient`](@ref)). However, no parameters for the `RefpropRES` model for calculating diffusion coefficients are available.
#
# In this example, we calculate the viscosity and thermal conductivity of saturated vapor and liquid states at temperatures $T / T_c \in \{0.5, 0.52, \dots , 0.96, 0.98\}$.

Tc = first(crit_pure(model.eos))
Tx = Tc .* [0.5:0.02:0.98;]
px, vlx, vvx = zeros(length(Tx)), zeros(length(Tx)), zeros(length(Tx))
for (i,Ti) in enumerate(Tx) 
    px[i], vlx[i], vvx[i] = saturation_pressure(model.eos, Ti)
end

# Now, we have $T-p$ states at which we can calculate the transport properties. As we want to calculate both liquid and vapor states, we need to provide the phase through the `phase` keyword. Internally, the density is first calculated at the $T, p$ state and then the function `EntropyScaling.VT_viscosity(model, V, T, x=[1])` (equivalently for thermal conductivity) is called.

ηl = viscosity.(model, px, Tx; phase=:liquid) 
ηv = viscosity.(model, px, Tx; phase=:vapor)

λl = thermal_conductivity.(Ref(model), px, Tx; phase=:liquid)
λv = thermal_conductivity.(Ref(model), px, Tx; phase=:vapor)
nothing #hide

# Alternatively, the `VT_` functions could be used, e.g. for ηl:

ηl = EntropyScaling.VT_viscosity.(model, vlx, Tx)
nothing #hide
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

# ## Group-contribution model: `GCES`
#
# If no [`RefpropRES`](@ref) parameters are available for a fluid, the [`GCES`](@ref) model can be used. Its parameters are predicted from the functional groups of the molecule.

# ### 1. Create the entropy scaling model
#
# In this example, we will calculate the viscosity of *n*-tetradecane with the [`GCES`](@ref) model. First, we determine its functional groups from the SMILES string using the package `GCIdentifier.jl`:

using GCIdentifier

components = get_groups_from_smiles("CCCCCCCCCCCCCC", gcPCPSAFTGroups)

# In contrast to `RefpropRES`, the component name alone is not sufficient, as the model needs to know which functional groups the molecule consists of. `components` therefore contains the name together with the number of each group (here 2 × `CH3` and 12 × `CH2`). With this, the model can be created:

model = GCES(components)

# The required `HomogcPCPSAFT` EoS is created automatically. It can also be passed explicitly, e.g. `GCES(components, HomogcPCPSAFT(components))`, but it has to be a homosegmented group-contribution PCP-SAFT, as the model uses its group parameters.


# ### 2. Calculating transport properties
#
# Again, we calculate the viscosity of saturated vapor and liquid states. As the group-contribution parameters were fitted without data close to the critical point, we only consider temperatures $T / T_c \in \{0.5, 0.52, \dots , 0.88, 0.9\}$.

Tc = first(crit_pure(model.eos))
Tx = Tc .* [0.5:0.02:0.9;]
px, vlx, vvx = zeros(length(Tx)), zeros(length(Tx)), zeros(length(Tx))
for (i,Ti) in enumerate(Tx) 
    px[i], vlx[i], vvx[i] = saturation_pressure(model.eos, Ti)
end

ηl = viscosity.(model, px, Tx; phase=:liquid) 
ηv = viscosity.(model, px, Tx; phase=:vapor)
nothing #hide

# Alternatively, the `VT_` functions could be used, e.g. for ηl:

ηl = EntropyScaling.VT_viscosity.(model, vlx, Tx)
nothing #hide

# ### 3. Plotting the results

fig = Figure()
ax_η = Axis(fig[1,1]; title="Viscosity n-tetradecane", ylabel=label"η / Pa s", yscale=log10)
colorrange, colorscale =(1e3, 2e6), log10

scatter!(ax_η, Tx, ηl; color=px, marker=:utriangle, colorrange, colorscale, label="sat. liquid")
scatter!(ax_η, Tx, ηv; color=px, marker=:diamond, colorrange, colorscale, label="sat. vapor")

Colorbar(fig[:,2]; colorrange, scale=colorscale, label=label"p / Pa", ticks=10.0.^(3:6))
axislegend(ax_η; framevisible=false)
fig
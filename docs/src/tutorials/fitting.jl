# # Fitting custom models to experimental data
#
# If no parameters are available for a fluid, a new model can be fitted to experimental data with the entropy scaling framework [`ESFramework`](@ref) [schmitt_entropy_2024](@cite). As the framework is based on molecular-based EoS, only few data points are required. In this tutorial, we fit viscosity models for *benzene* and *acetone* and combine them into a mixture model.

# Load the required packages.

using Clapeyron, EntropyScaling, CoolProp, CairoMakie

# ::: details Setup

# A small helper for axis labels (italic value name + unit):
macro label_str(str)
	splt_str = string.(strip.(split(str,"/")))
	@assert (length(splt_str) == 2) "Only one '/' allowed!"
	valname, units = splt_str
	return rich(rich(valname, font=:italic), " / "*units)
end

# :::

# ## Pure components
#
# ### 1. Create synthetic data
#
# For simplicity, we generate synthetic 'experimental' viscosity data with the [`RefpropRES`](@ref) model (see [Pre-parameterized models from literature](literature_models.md)). For both components, we use saturated liquid and vapor states at temperatures $T / T_c \in \{0.5, 0.52, \dots , 0.88, 0.9\}$.

begin
	subs = ["benzene", "acetone"]
	η_data = []
	p_sat = []
	colorrange, colorscale, T_lims =(1e3, 3e6), log10, (270.,520.)
	markers = [:circle,:star5]

	fig_raw = Figure()
	ax_raw = Axis(fig_raw[1,1]; title="Synthetic data", xlabel=label"T / K", ylabel=label"η / Pa s", yscale=log10, limits=(T_lims,nothing))
	for (i,sub) in enumerate(subs)
		_model = RefpropRES(sub)
		Tc = first(crit_pure(_model.eos))

		Tx = Tc .* [0.5:0.02:0.9;]
		px = first.(saturation_pressure.(_model.eos, Tx))

		ηl = viscosity.(Ref(_model), px, Tx; phase=:liquid) # calculate viscosity
		ηv = viscosity.(Ref(_model), px, Tx; phase=:vapor)

		eos_fit = PCPSAFT(sub) # calculate densities
		ϱl = 1 ./ Clapeyron.volume.(eos_fit, px, Tx; phase=:liquid)
		ϱv = 1 ./ Clapeyron.volume.(eos_fit, px, Tx; phase=:vapor)


		push!(η_data, [	# store data
			ViscosityData(Tx, nothing, ϱl, ηl, :liquid),
			ViscosityData(Tx, nothing, ϱv, ηv, :vapor)
		])
		push!(p_sat, px)

		scatter!(ax_raw, [Tx;Tx], [ηl;ηv]; color=[px;px], marker=markers[i], label=sub, colorrange, colorscale)
	end
	Colorbar(fig_raw[1,2]; colorrange, scale=colorscale, label=label"p/Pa", ticks=10.0.^(3:6))
	axislegend()
	fig_raw
end

# The data are stored as `ViscosityData` (see [`TransportPropertyData`](@ref)), which contains the temperature, density, viscosity, and phase.
#
# Note that we specify the density instead of the pressure. On the saturation curve, the coexisting liquid and vapor
# have the same temperature and pressure, so the state is only uniquely defined by the density. If only the pressure
# is given, the density is determined from $p$ and $T$ alone, which assigns the same density to both phases and
# corrupts the fit. The densities are calculated with the PCP-SAFT EoS, which is also used for fitting, so that
# densities and residual entropies are consistent.

η_data

# ### 2. Fit the entropy scaling models
#
# The parameters are fitted when the data are passed to the [`ESFramework`](@ref) constructor:

pure_models = [ESFramework(sub, PCPSAFT(sub), η_data[i]) for (i,sub) in enumerate(subs)]
nothing #hide

# ### 3. Plot the results
#
# The fitted models are evaluated along isobars and compared to the data:

fig_es = Figure()
ax_es = Axis(fig_es[1,1]; title="Fitted entropy scaling models", xlabel=label"T / K", ylabel=label"η / Pa s", yscale=log10, limits=(T_lims,nothing))
Tx_iso = [range(T_lims..., 100);]

for (i,sub) in enumerate(subs)
    for p_iso in p_sat[i][1:2:end]
        ηx_iso = viscosity.(Ref(pure_models[i]), p_iso, Tx_iso; phase=:stable)

        lines!(ax_es, Tx_iso, ηx_iso; color=p_iso, colorrange, colorscale)
    end
    T_exp = vcat([η_data[i][j].T for j in 1:2]...)
    p_exp = [p_sat[i]; p_sat[i]]
    η_exp = vcat([η_data[i][j].Y for j in 1:2]...)
    scatter!(ax_es, T_exp, η_exp; color=p_exp, marker=markers[i], label=sub, colorrange, colorscale)
end
Colorbar(fig_es[1,2]; colorrange, scale=colorscale, label=label"p/Pa", ticks=10.0.^(3:6))
axislegend(ax_es)
fig_es

# The scaled viscosity over the residual entropy is shown with [`plot_scaling`](@ref EntropyScaling.plot_scaling):

f_scale = plot_scaling(pure_models[1], η_data[1][1]; slims=(0,5), cprop=:T, label = "$(pure_models[1].components[1]) (5 parameters fitted)") # liquid
plot_scaling!(pure_models[1], η_data[1][2]; slims=(0,5), markercolor=:red)  # vapor
axislegend(position=:lt, framevisible=false)
f_scale

# ## Mixtures
#
# A mixture model is created from the fitted pure-component parameters, which are passed through `userlocations`:

_α(n) = [only(getproperty(pm.params[Viscosity()], n).values) for pm in pure_models]

mix_model = ESFramework(subs, PCPSAFT(subs);
    userlocations = Dict(Viscosity() => (;
        α0 = _α(:α0), α1 = _α(:α1), α2 = _α(:α2), α3 = _α(:α3), αln = _α(:αln))))
nothing #hide

viscosity(mix_model, 1e5, 300., [0.5,0.5]; phase=:stable)

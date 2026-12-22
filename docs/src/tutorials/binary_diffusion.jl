# # Binary diffusion coefficients
#
# The entropy scaling framework [`ESFramework`](@ref) [schmitt_entropy_2025](@cite) also models diffusion coefficients in mixtures. In this tutorial, we calculate the Maxwell–Stefan and Fick diffusion coefficients over the whole composition range for
#
# - the real mixture *n*-hexane + *n*-dodecane and
# - a binary Lennard-Jones (LJ) model fluid.

# Load the required packages.

using Clapeyron, EntropyScaling, CairoMakie

# ## Real mixture: *n*-hexane + *n*-dodecane
#
# ### 1. Create the entropy scaling model
#
# The model is based on the PC-SAFT EoS. The binary interaction parameters $α_2$ and $α_3$ were fitted to diffusion coefficients at infinite dilution (analogous to the [fitting tutorial](fitting.md)).

subs = ["n-hexane", "n-dodecane"]

model = ESFramework(subs, PCSAFT(subs);
    userlocations = Dict(
        DiffusionCoefficient() => (;
            α2 = [NaN  -4.0610;
                -2.5463 NaN],
            α3 = [NaN  -3.4267;
                -1.8070  NaN],
        ),
    ),
)
nothing #hide

# ### 2. Calculate diffusion coefficients
#
# The Maxwell–Stefan and Fick diffusion coefficients are calculated with [`MS_diffusion_coefficient`](@ref EntropyScaling.MS_diffusion_coefficient) and [`fick_diffusion_coefficient`](@ref EntropyScaling.fick_diffusion_coefficient) at three temperatures:

p = 1e5
temps = [298.15, 308.15, 323.15]
colors = [:blue, :red, :green]
compositions = collect(0.0:0.01:1.0)


fig_raw = Figure()
ax_raw = Axis(fig_raw[1,1]; title="$(subs[1]) (1) + $(subs[2]) (2), p = $(p / 10^5) bar",
            xlabel=rich(rich("x", font=:italic), subscript("1"), " / mol mol", superscript("-1")),
            ylabel=rich(rich("D", font=:italic), subscript("i"), " / 10", superscript("-9"), " m", superscript("2"), " s", superscript("-1")),
            xgridvisible = false, ygridvisible = false
                )
x_label = 0.2
idx = argmin(abs.(compositions .- x_label))

for (T, c) in zip(temps, colors)
    diff_data_fick = []
    diff_data_ms = []
    comp = []
    for x in compositions
        ms_diff = MS_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate Maxwell-Stefan diffusion coefficients
        fick_diff = fick_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate Fick diffusion coefficients

        push!(diff_data_ms, ms_diff[1,2])
        push!(diff_data_fick, fick_diff[1,1])
        push!(comp, x)
    end

    lines!(ax_raw, comp, diff_data_ms*1e9; color=c) # plotting
    lines!(ax_raw, comp, diff_data_fick*1e9; color=c, linestyle=:dash)

    if c == :blue
        y_pos = min((diff_data_ms .* 1e9)[idx], (diff_data_fick .* 1e9)[idx]) - 0.08
        va = :top
    else
        y_pos = max((diff_data_ms .* 1e9)[idx], (diff_data_fick .* 1e9)[idx]) + 0.06
        va = :bottom
    end

    text!(
        ax_raw,
        x_label,
        y_pos;
        text="$(T) K",
        color=c,
        align=(:center, va),
        fontsize=14,
    )
end

axislegend(
    ax_raw,
    [LineElement(color=:black), LineElement(color=:black, linestyle=:dash)],
    [rich(rich("Đ", font=:italic), " Maxwell-Stefan"), rich(rich("D", font=:italic), " Fickian")],
    position = :rb, framevisible = false
)
xlims!(0,1)
ylims!(1,4.0)
fig_raw

# ## Lennard-Jones fluid
#
# ### 1. Create the entropy scaling model
#
# For LJ fluids, the EoS has to be built with `molecular_units=true`, so that all inputs and outputs are in LJ units. The size parameter `sigma`, the energy parameter `epsilon`, the molar mass `Mw`, and the binary interaction parameter `k` are set through `userlocations`. The parameters $α_2$ and $α_3$ are taken from the literature [schmitt_entropy_2024](@cite).

subs = ["A", "B"]
eos = KolafaNezbeda(subs; molecular_units=true,
                    userlocations=(; sigma=[1.0, 1.0], epsilon=[0.9, 1.0], Mw=[1.0, 1.0], k=[0.0 -0.2; -0.2 0.0])
                    )

model = ESFramework(subs, eos;
    userlocations = Dict(DiffusionCoefficient() => (;
        α2 = [0  0;
            0  0],
        α3 = [NaN  -1.0;
            -1.0  NaN],
            )
        )
    ,)
nothing #hide

# ### 2. Calculate diffusion coefficients
#
# The diffusion coefficients are calculated as for the real mixture, with pressure and temperature in LJ units:

p = 0.13
temps = [0.79, 0.855, 0.92]
colors = [:blue, :red, :green]
compositions = collect(0.0:0.01:1.0)


fig_raw = Figure()
ax_raw = Axis(fig_raw[1,1]; title="$(subs[1]) (1) + $(subs[2]) (2), p* = $(p)",
            xlabel=rich(rich("x", font=:italic), subscript("1"), " / mol mol", superscript("-1")),
            ylabel=rich(rich("D*", font=:italic), subscript("i")),
            xgridvisible = false, ygridvisible = false
                )
x_label = 0.2
idx = argmin(abs.(compositions .- x_label))

for (T, c) in zip(temps, colors)
    diff_data_fick = []
    diff_data_ms = []
    comp = []
    for x in compositions
        ms_diff = MS_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate Maxwell-Stefan diffusion coefficients
        fick_diff = fick_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate Fick diffusion coefficients

        push!(diff_data_ms, ms_diff[1,2])
        push!(diff_data_fick, fick_diff[1,1])
        push!(comp, x)
    end

    lines!(ax_raw, comp, diff_data_ms; color=c) # plotting
    lines!(ax_raw, comp, diff_data_fick; color=c, linestyle=:dash)

    if c == :blue
        y_pos = min((diff_data_ms)[idx], (diff_data_fick)[idx]) - 0.005
        va = :top
    else
        y_pos = max((diff_data_ms)[idx], (diff_data_fick)[idx]) + 0.009
        va = :bottom
    end

    text!(
        ax_raw,
        x_label,
        y_pos;
        text="T* = $(T)",
        color=c,
        align=(:center, va),
        fontsize=14,
    )
end

axislegend(
    ax_raw,
    [LineElement(color=:black), LineElement(color=:black, linestyle=:dash)],
    [rich(rich("Đ*", font=:italic), " Maxwell-Stefan"), rich(rich("D*", font=:italic), " Fickian")],
    position = :rb, framevisible = false
)
xlims!(0,1)
ylims!(0.02,0.18)
fig_raw

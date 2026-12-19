# # `EntropyScaling.jl`: Example 3 - Binary diffusion coefficients
#
# Load all required packages. As in the first example, we will use `EntropyScaling.jl` in combination with `Clapeyron.jl` (see documentation [here](https://github.com/ClapeyronThermo/Clapeyron.jl)) and `Makie.jl` will be used for plotting.
# In this example, we calculate the Maxwell–Stefan and Fick diffusion coefficients for the real binary mixture *n-hexane* + *n-dodecane* and a LJ modelfluid over the whole composition range.

using Clapeyron, EntropyScaling, CairoMakie

# ## 0. Build ESFramework for real mixture
#
# We build the ESFramework for the real mixture *n-hexane* + *n-dodecane* using the PC-SAFT equation of state. The binary interaction parameters *$α_2$* and *$α_3$* for the diffusion coefficients were fitted on infinite dilution data (similar to the [fitting tutorial](fitting.md), but instead of viscosity the diffusion coefficients were fitted).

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


# ## 1. Calculate diffusion coefficients
#
# Caluclate the fickian and maxwell-stefan diffusion coefficients for the whole composition range at three different temperatures with the functions ['fick_diffusion_coefficient'](@ref EntropyScaling.fick_diffusion_coefficient) and ['MS_diffusion_coefficient'](@ref EntropyScaling.MS_diffusion_coefficient).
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
        fick_diff = fick_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate fickian diffusion coefficients
        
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

# ## 2. Calculate diffusion coefficients for LJ-fluid
#
# For Calculations of LJ modellfluids the argument `molecular_units=true` has to be set in the EOS. For LJ fluids the size parameter 'sigma', the energy parameter 'epsilon', the molar mass 'Mw' and the binary interaction parameters 'k' have to be set.
# The binary interaction parameters *α_2* and *α_3* were from the literature [schmitt_entropy_2024](@cite)).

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
        fick_diff = fick_diffusion_coefficient(model, p, T, [x, 1-x]) # calculate fickian diffusion coefficients
        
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

export RefpropRES

struct CritTCNParam{T} <: AbstractParam
    φ0::CL.SingleParam{T}
    Γ::CL.SingleParam{T}
    qD::CL.SingleParam{T}
    Tref::CL.SingleParam{T}
end

abstract type AbstractRefpropRESParam{P,T} <: AbstractEntropyScalingParam{P} end

struct RefpropRESParam{P,T} <: AbstractRefpropRESParam{P,T}
    n1::CL.SingleParam{T}
    n2::CL.SingleParam{T}
    n3::CL.SingleParam{T}
    n4::CL.SingleParam{T}
    ξ::CL.SingleParam{T}
    crit::CritTCNParam{T}
    ce::ChapmanEnskog
    prop::P
end

struct RefpropRES{E,P} <: RefpropRESModel
    components::Vector{String}
    params::P
    eos::E
    sources::Vector{String}
end

"""
    RefpropRES{E,P} <: RefpropRESModel

    RefpropRES(components, eos=nothing; userlocations=String[], ce_userlocations=String[], verbose=false)

Entropy scaling model based on Refprop EOS for the viscosity and thermal conductivity [yang_linking_2022,yang_entropy_2021](@cite).

# Parameters

- `n1::SingleParam`: component-specific *or* global (group) parameters
- `n2::SingleParam`: component-specific *or* global (group) parameters
- `n3::SingleParam`: component-specific *or* global (group) parameters
- `n4::SingleParam`: component-specific *or* global (group) parameters
- `ξ::SingleParam`: component-specific scaling parameter (`ξ = 1` for individual fits)
- `φ0::CL.SingleParam`: critical parameter (optional, only for thermal conductivity)
- `Γ::CL.SingleParam`: critical parameter (optional, only for thermal conductivity)
- `qD::CL.SingleParam`: critical parameter (optional, only for thermal conductivity)
- `Tref::CL.SingleParam`: critical parameter (optional, only for thermal conductivity)

!!! info
    The default CoolProp EOS is used here which does not necessarily match the choice of the
    original papers. This might lead to slight deviations from values in the original papers
    (especially for the thermal conductivity).

# Example

```julia
using EntropyScaling

model_pure = RefpropRES("R134a")
η_pure = viscosity(model_pure, 1e5, 300.; phase=:liquid)

model_mix = RefpropRES(["decane","butane"])
η_mix = viscosity(model_mix, 1e5, 300., [.5,.5])
```
"""
RefpropRES

db_model_path(::Type{RefpropRES}) = joinpath("RefpropRES", "RefpropRES_[PROP].csv")
const PARAMS_REFPROPRES = ["ξ","n1","n2","n3","n4","φ0","Γ","qD","Tref"]
const CE_YANG2021_PATH = joinpath(DB_PATH, "ChapmanEnskog", "ChapmanEnskogYang2021.csv")

function RefpropRES(components, eos=nothing; userlocations=Dict(), ce_userlocations=String[], verbose=false)
    _components = CL.format_components(components)

    _eos = _build_multifluid(_components, eos)
    
    params_dict = _get_empty_params_dict()
    for prop in [Viscosity(), ThermalConductivity()]
        _userlocations = prop in keys(userlocations) ? userlocations[prop] : String[]
        _params = CL.getparams(_components, [get_db_path(RefpropRES, prop, nothing)]; userlocations=_userlocations, ignore_missing_singleparams=PARAMS_REFPROPRES)
        components_missing = [all(_v.ismissingvalues[i] for (_,_v) in _params) for i in eachindex(_components)]

        if any(components_missing)
            verbose && @info "No RefpropRES $(name(prop)) parameters found for components: $(join(_components[components_missing],','))."
        else
            n1 = _params["n1"]
            n2 = _params["n2"]
            n3 = _params["n3"]
            n4 = _params["n4"]
            ξ = _params["ξ"]

            _ce_userlocations = isempty(ce_userlocations) ? CE_YANG2021_PATH : ce_userlocations 
            ce = ChapmanEnskog(_components; userlocations=_ce_userlocations, collision_integral=KimMonroe())
            crit = CritTCNParam(_params["φ0"], _params["Γ"], _params["qD"], _params["Tref"])

            params_dict[prop] = RefpropRESParam(n1,n2,n3,n4,ξ,crit,ce,prop)
        end
    end

    params = ParamVector(params_dict)
    ismissing(params) && error("No parameters found for components: $(join(components, ',')).")

    ref = ["10.1007/s10765-022-03096-9","10.1021/acs.iecr.1c02154"]

    return RefpropRES(_components, params, _eos, ref)
end

# Internal helper: build a MultiFluid EOS from component names
_build_multifluid(components, eos::CL.EoSModel; estimate_mixing=:off) = eos
function _build_multifluid(components, ::Nothing; estimate_mixing=:off)
    mixing = CL.init_model(CL.AsymmetricMixing, components, String[], false)
    eos = CL.MultiFluid(components; mixing, estimate_mixing)
    return eos
end

function scaling_model(param::RefpropRESParam, s, x=Z1)
    return exp(powerseries_scaling_model(param, s, x, (1.0, 1.5, 2.0, 2.5))) - 1.0
end

function scaling_model(param::RefpropRESParam{<:ThermalConductivity}, s, x=Z1)
    return powerseries_scaling_model(param, s, x, (1.0, 1.5, 2.0, 2.5))
end

function powerseries_scaling_model(param, s, x, g)
    Y⁺ = zero(Base.promote_eltype(s, x, g))
    for j in eachindex(x)
        Y⁺ += x[j] * (
            param.n1[j]*(s/param.ξ[j])^g[1] + 
            param.n2[j]*(s/param.ξ[j])^g[2] + 
            param.n3[j]*(s/param.ξ[j])^g[3] + 
            param.n4[j]*(s/param.ξ[j])^g[4]
        )
    end
    return Y⁺
end

function scaling(param::AbstractRefpropRESParam{P,TT}, eos, Y, T, ϱ, s, z=Z1; inverse=true, η=nothing) where {P,TT}
    k  = !inverse ? 1 : -1
    V = inv(ϱ)
    tp = transport_property(param)
   
    if tp == ThermalConductivity() && param isa RefpropRESParam
            each_ind = eachindex(z)
            λ₀   = [thermal_conductivity(param.ce, T; i) for i in each_ind]
            η₀   = [viscosity(param.ce, T; i) for i in each_ind]
            pure_eos = CL.split_model(eos)
            cₚ₀  = CL.VT_isobaric_heat_capacity.(pure_eos, 1e10, T)
            λ_int = thermal_conductivity_internal.(η₀, cₚ₀, CL.mw(eos))
            Δλ_c  = thermal_conductivity_critical(param.crit, eos, V, T, η, z)
            Y₀    = mix_CE(MasonSaxena(), param.ce, λ₀ .+ λ_int, z; YΦ=λ₀) + Δλ_c
            mass_frac_weighted_mixing = false
    elseif tp == ThermalConductivity() && param isa RefpropRES2025Param
            λ₀   = thermal_conductivity(param.ce, NaN, T, z)
            Δλ_c  = thermal_conductivity_critical(param.crit, eos, V, T, η, z)
            Y₀    = λ₀ + Δλ_c
            mass_frac_weighted_mixing = true
    else
        Y₀ = property_CE(tp, param.ce, T, z)
        mass_frac_weighted_mixing = false
    end

    base = BaseParam(P(),param.ce.Mw)

    if inverse
        return plus_scaling(base, Y, T, ϱ, s, z; inverse=true, mass_frac_weighted_mixing=mass_frac_weighted_mixing) + Y₀
    else
        return plus_scaling(base, Y - Y₀, T, ϱ, s, z; inverse=false, mass_frac_weighted_mixing=mass_frac_weighted_mixing)
    end
end

function VT_thermal_conductivity(model::RefpropRESModel, V, T, z::AbstractVector=Z1)
    param = model[ThermalConductivity()]
    s  = CL.VT_entropy_res(model.eos, V, T, z)
    sˢ = scaling_variable(param, s, z)
    λˢ = scaling_model(param, sˢ, z)
    η  = VT_viscosity(model, V, T, z)
    return scaling(param, model.eos, λˢ, T, sum(z)/V, s, z; inverse=true, η)
end

function thermal_conductivity_internal(η₀, cₚ, Mw)
    f_int = 1.32
    return f_int * η₀/(Mw*1e-3) * (cₚ - 5/2*R)
end

function thermal_conductivity_critical(crit, eos, V, T, η, z)
    RD   = 1.02
    ν_γ  = 0.63 / 1.239

    _missing = any(any(getproperty(crit,k).ismissingvalues) for k in (:φ0, :Γ, :qD, :Tref))
    (_missing || isnothing(η)) && return 0.0

    φ0, Γ, qD, Tref = (_dot(getproperty(crit,k), z) for k in (:φ0, :Γ, :qD, :Tref))

    ∂ϱ∂p      = ForwardDiff.derivative(xp -> CL.molar_density(eos, xp, T,    z; vol0=V), CL.pressure(eos, V, T,    z))
    ∂ϱ∂p_Tref = ForwardDiff.derivative(xp -> CL.molar_density(eos, xp, Tref, z; vol0=V), CL.pressure(eos, V, Tref, z))
    Δ∂ϱ∂p = ∂ϱ∂p - Tref/T * ∂ϱ∂p_Tref
    if Δ∂ϱ∂p < 0
        return 0.0
    else
        cₚ     = CL.VT_isobaric_heat_capacity(eos, V, T, z)
        cᵥ     = CL.VT_isochoric_heat_capacity(eos, V, T, z)
        _, pc, Vc = CL.crit_mix(eos, z)

        cᵥ_cₚ  = cᵥ / cₚ
        ϱr     = Vc / V
        φ      = φ0 * (pc*Vc * ϱr/Γ * Δ∂ϱ∂p)^(ν_γ)
        qDφ    = qD * φ
        ΔΩ     = 2/π * ((1-cᵥ_cₚ)*atan(qDφ) + cᵥ_cₚ*qDφ - 1 + exp(-qDφ/(1 + qDφ/3*(qDφ/ϱr)^2)))

        return cₚ*RD*kB*T / (6π*η*φ*V) * ΔΩ
    end
end

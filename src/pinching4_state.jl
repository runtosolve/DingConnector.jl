# A Pinching4 material point with committed and trial state, built on the functions of
# Pinching4Model.jl (the translation of the OpenSees Pinching4 material, which the Ding
# UEL also implements). `Pinching4Model.response` runs a whole displacement history at
# once; a finite element needs one trial evaluation at a time, and a commit when the
# increment has converged.

"""
    Pinching4State(inputs::Pinching4Model.Inputs)

State of one Pinching4 spring. Use [`trial!`](@ref) to evaluate force and tangent at a
trial deformation (any number of times, always from the last committed state) and
[`commit!`](@ref) to accept the last trial.
"""
mutable struct Pinching4State
    inputs::P4.Inputs
    DmgCyc::Int
    # envelope
    envlpPosStrain::Vector{Real}
    envlpPosStress::Vector{Real}
    envlpNegStrain::Vector{Real}
    envlpNegStress::Vector{Real}
    kElasticPos::Float64
    kElasticNeg::Float64
    energyCapacity::Float64
    # committed
    Cstate::Int
    Cstrain::Float64
    Cstress::Float64
    CstrainRate::Float64
    lowCstateStrain::Float64
    lowCstateStress::Float64
    hghCstateStrain::Float64
    hghCstateStress::Float64
    CminStrainDmnd::Float64
    CmaxStrainDmnd::Float64
    Cenergy::Float64
    CgammaK::Float64
    CgammaD::Float64
    CgammaF::Float64
    CnCycle::Float64
    # trial
    Tstate::Int
    Tstrain::Float64
    Tstress::Float64
    TstrainRate::Float64
    Ttangent::Float64
    dstrain::Float64
    lowTstateStrain::Float64
    lowTstateStress::Float64
    hghTstateStrain::Float64
    hghTstateStress::Float64
    TminStrainDmnd::Float64
    TmaxStrainDmnd::Float64
    Tenergy::Float64
    TgammaK::Float64
    TgammaD::Float64
    TgammaF::Float64
    TnCycle::Float64
    # shared work variables
    gammaKUsed::Float64
    gammaFUsed::Float64
    kElasticPosDamgd::Float64
    kElasticNegDamgd::Float64
    uMaxDamgd::Float64
    uMinDamgd::Float64
    kunload::Float64
    elasticStrainEnergy::Float64
    state3Strain::Vector{Real}
    state3Stress::Vector{Real}
    state4Strain::Vector{Real}
    state4Stress::Vector{Real}
    envlpPosDamgdStress::Vector{Real}
    envlpNegDamgdStress::Vector{Real}
    # the work variables as they were at the last commit. A trial starts from these, so that a trial that is not
    # committed (an earlier Newton iteration, a probe) leaves no trace: without it, a discarded trial that reverses
    # the spring leaves its damaged envelope and its unloading and reloading paths behind for the next trial.
    Cwork::Any
end

const _WORK = (:gammaKUsed, :gammaFUsed, :kElasticPosDamgd, :kElasticNegDamgd, :uMaxDamgd, :uMinDamgd, :kunload, :elasticStrainEnergy,
    :dstrain, :Ttangent, :state3Strain, :state3Stress, :state4Strain, :state4Stress, :envlpPosDamgdStress, :envlpNegDamgdStress)
_save_work!(s) = (s.Cwork = map(f -> (v = getfield(s, f); v isa Vector ? copy(v) : v), _WORK); s)
function _restore_work!(s)
    for (f, v) in zip(_WORK, s.Cwork)
        setfield!(s, f, v isa Vector ? copy(v) : v)
    end
    return s
end

function Pinching4State(inputs::P4.Inputs)
    eps_p, sig_p, eps_n, sig_n, kp, kn, ecap = P4.SetEnvelop(inputs)
    Cstate, Cstrain, Cstress, CstrainRate, lowCe, lowCs, hghCe, hghCs,
        Cmin, Cmax, Cenergy, CgK, CgD, CgF, CnCycle,
        Ttangent, dstrain, gKU, gFU, kpd, knd, uMax, uMin =
        P4.revertToStart(eps_p, sig_p, eps_n, sig_n, kp, kn)
    z6() = Real[0.0 for _ in 1:6]
    return _save_work!(Pinching4State(
        inputs, inputs.dmgtype == "energy" ? 0 : 1,
        eps_p, sig_p, eps_n, sig_n, kp, kn, ecap,
        Cstate, Cstrain, Cstress, CstrainRate, lowCe, lowCs, hghCe, hghCs, Cmin, Cmax, Cenergy, CgK, CgD, CgF, CnCycle,
        0, 0.0, 0.0, 0.0, Ttangent, dstrain, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        gKU, gFU, kpd, knd, uMax, uMin, 0.0, 0.0,
        z6(), z6(), z6(), z6(), Real[x for x in sig_p], Real[x for x in sig_n],   # damaged envelope = envelope (OpenSees revertToStart)
        nothing,
    ))
end

"""
    trial!(s::Pinching4State, deformation) -> (force, tangent)

Force and tangent stiffness at a trial deformation, starting from the committed state.
"""
function trial!(s::Pinching4State, strain::Real)
    _restore_work!(s)
    s.Tstate, s.TstrainRate, s.lowTstateStrain, s.lowTstateStress, s.hghTstateStrain, s.hghTstateStress,
        s.TminStrainDmnd, s.TmaxStrainDmnd, s.Tenergy, s.Tstrain, s.Tstress, s.TgammaD, s.TgammaK, s.TgammaF, s.TnCycle =
        P4.revertToLastCommit(
        s.Cstate, s.CstrainRate, s.lowCstateStrain, s.lowCstateStress, s.hghCstateStrain,
        s.hghCstateStress, s.CminStrainDmnd, s.CmaxStrainDmnd, s.Cenergy, s.Cstrain,
        s.Cstress, s.CgammaD, s.CgammaK, s.CgammaF, s.CnCycle
    )
    s.Tstate, s.Tenergy, s.Tstrain, s.lowTstateStrain, s.hghTstateStrain, s.lowTstateStress, s.hghTstateStress,
        s.TgammaF, s.TgammaK, s.TgammaD, s.dstrain, s.Ttangent, s.Tstress, s.state3Strain, s.state3Stress,
        s.state4Strain, s.state4Stress, s.kunload, s.elasticStrainEnergy, s.TminStrainDmnd, s.TmaxStrainDmnd,
        s.gammaKUsed, s.gammaFUsed, s.kElasticPosDamgd, s.kElasticNegDamgd, s.envlpPosDamgdStress,
        s.envlpNegDamgdStress, s.TnCycle =
        P4.setTrialStrain(
        Float64(strain), s.CstrainRate, s.Cstate, s.Cenergy, s.lowCstateStrain, s.hghCstateStrain, s.lowCstateStress,
        s.hghCstateStress, s.CminStrainDmnd, s.CmaxStrainDmnd, s.CgammaF, s.CgammaK, s.CgammaD,
        s.envlpPosStress, s.envlpPosStrain, s.kElasticPosDamgd, s.kElasticNegDamgd,
        s.state3Strain, s.state3Stress, s.kunload, s.state4Strain, s.state4Stress,
        s.Cstrain, s.uMaxDamgd, s.uMinDamgd, s.envlpNegStrain, s.envlpNegStress, s.kElasticPos, s.kElasticNeg,
        s.Cstress, s.DmgCyc, s.CnCycle, s.energyCapacity, s.inputs, s.Tstate, s.Tenergy, s.Tstrain,
        s.lowTstateStrain, s.hghTstateStrain, s.lowTstateStress, s.hghTstateStress, s.TgammaF, s.TgammaK,
        s.TgammaD, s.dstrain, s.Ttangent, s.Tstress, s.elasticStrainEnergy,
        s.TminStrainDmnd, s.TmaxStrainDmnd, s.gammaKUsed, s.gammaFUsed,
        s.envlpPosDamgdStress, s.envlpNegDamgdStress, s.TnCycle
    )
    return s.Tstress, s.Ttangent
end

"""
    commit!(s::Pinching4State)

Accept the last trial state (end of a converged increment).
"""
function commit!(s::Pinching4State)
    s.Cstate, s.CstrainRate, s.lowCstateStrain, s.lowCstateStress, s.hghCstateStrain, s.hghCstateStress,
        s.CminStrainDmnd, s.CmaxStrainDmnd, s.Cenergy, s.Cstress, s.Cstrain, s.CgammaK, s.CgammaD, s.CgammaF,
        s.kElasticPosDamgd, s.kElasticNegDamgd, s.uMaxDamgd, s.uMinDamgd,
        s.envlpPosDamgdStress, s.envlpNegDamgdStress, s.CnCycle =
        P4.commitState(
        s.Tstate, s.dstrain, s.TstrainRate, s.lowTstateStrain, s.lowTstateStress, s.hghTstateStrain,
        s.hghTstateStress, s.TminStrainDmnd, s.TmaxStrainDmnd, s.Tenergy, s.Tstress, s.Tstrain,
        s.TgammaK, s.TgammaD, s.TgammaF, s.kElasticPos, s.kElasticNeg, s.gammaKUsed, s.gammaFUsed,
        s.envlpPosStress, s.envlpNegStress, s.TnCycle
    )
    _save_work!(s)
    return s
end

"""
    backbone(inputs, deformations) -> forces

Monotonic backbone force at each deformation (a fresh spring loaded straight to it).
"""
backbone(inputs::P4.Inputs, d) = [first(trial!(Pinching4State(inputs), x)) for x in d]

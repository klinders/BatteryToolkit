module CathodeDissolution

using ModelingToolkit
using BatteryToolkit
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkitStandardLibrary.Electrical

function DiffusionCurrent(; name, s::BatteryToolkit.SolidParticleParameters,V, g)
    
    @parameters begin
        t
        # Rate constant in 1/s (j_diss is dϵₛ/dt). Off by default: dissolution used to be
        # wired to the anode potential and was therefore never active, so the old default
        # (6.24e-4) was never exercised; with Ediss = 4 V, i₀ ≈ 1e-12 gives ~1 %/yr LAM at 80 % SoC.
        i₀ = 0.0
        Ediss = 4
    end

    R = 8.314 # Universal gas constant
    F = 96485 # Faraday's constant
    N = g.el.Nx[1]

    @named T = RealInput(guess=298.15)
    @named Δϕₛ = RealInput()

    # Time derivative operator
    Dt = Differential(t)

    @variables begin
        j_diss(t)
    end

    η_diss = Δϕₛ.u - Ediss

    eqns = [
        # Scott Marquis thesis (eq. 5.92)
        # Exchange current density
        j_diss ~ -i₀*exp(F/(R*T.u)*η_diss),

    ]

    System(eqns,t; name=name,systems=[T, Δϕₛ])
end
    
end
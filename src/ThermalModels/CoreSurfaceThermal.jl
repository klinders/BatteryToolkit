using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks

"""
    CoreSurfaceThermal(; name, T₀=298.15, C_c=58.6, C_s=2.07, R_c=1.05, R_u=6.28)

Two-state (core/surface) lumped thermal model of a cylindrical cell, after [LinEtAl2014](@citet):

```math
C_c \\frac{dT_c}{dt} = Q + \\frac{T_s - T_c}{R_c}, \\qquad
C_s \\frac{dT_s}{dt} = \\frac{T_c - T_s}{R_c} + \\frac{T_a - T_s}{R_u}
```

All heat is generated in the core (the jelly roll), and it leaves through the can to the
ambient.

**Ports**
- `Q ::RealInput` heat generated in the cell in W (for example `cell.Q_heat` of [`SPMe`](@ref))
- `T_amb ::RealInput` ambient temperature in K
- `T ::RealOutput` the core temperature in K, to drive the electrochemistry

**Unknowns**
- `T_core`, `T_surf` in K, both starting at `T₀`

**Default parameters** (LG M50T 21700, from [LiEtAlPreprint](@citet))

The component properties are those of Table I of the reference.
- `C_c` (J/K) is the heat capacity of the electrode stack. The stack's volume-averaged ρc is
  2.87e6 J/(m³ K), and its volume is the foil area (0.1027/2 m², double coated) times the
  397.7 µm repeat unit, 2.04e-5 m³. Electrolyte, mandrel and top cap are not included, so
  this is a lower bound (the stack is 53 g); it only affects transients, not the steady
  temperature rise.
- `C_s` (J/K) is the heat capacity of the 160 µm can over the 5.31e-3 m² outer surface.
- `R_c` (K/W) is the radial conduction from the axis to the can under uniform heat
  generation, `1/(4π k_r H)`, with the series conductivity of the layers k_r = 1.17 W/(m K)
  and the electrode height H = 0.065 m. The reference measured a core-to-surface difference
  of 4 °C at the end of a 1C discharge, which this conductivity probably underestimates.
- `R_u` (K/W) is the convection to the ambient, `1/(h A)`, with the h = 30 W/(m² K) that the
  reference uses for its Binder thermal chamber (forced air), over the whole outer surface
  A = 5.31e-3 m².

The parameters are not tunable (`tunable=false`), so adding this component does not change
a system's tunable buffer. Change them with `remake` or by keyword.
"""
function CoreSurfaceThermal(; name, T₀=298.15, C_c=58.6, C_s=2.07, R_c=1.05, R_u=6.28)
    @parameters begin
        t
        C_c = C_c, [tunable = false, description = "Core heat capacity (J/K)"]
        C_s = C_s, [tunable = false, description = "Surface (can) heat capacity (J/K)"]
        R_c = R_c, [tunable = false, description = "Core-to-surface thermal resistance (K/W)"]
        R_u = R_u, [tunable = false, description = "Surface-to-ambient thermal resistance (K/W)"]
    end
    D = Differential(t)

    @named Q = RealInput()
    @named T_amb = RealInput()
    @named T = RealOutput(guess=T₀)

    @variables begin
        T_core(t) = T₀
        T_surf(t) = T₀
    end

    eqs = [
        C_c*D(T_core) ~ Q.u + (T_surf - T_core)/R_c
        C_s*D(T_surf) ~ (T_core - T_surf)/R_c + (T_amb.u - T_surf)/R_u
        T.u ~ T_core
    ]

    return System(eqs, t; systems=[Q, T_amb, T], name)
end

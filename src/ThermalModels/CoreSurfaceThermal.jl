using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks

"""
    CoreSurfaceThermal(; name, T₀=298.15, C_c=47.5, dC_c=0.2616, C_s=2.07, R_c=0.999, dR_c=-0.001484, R_u=13.8)

Two-state (core/surface) lumped thermal model of a cylindrical cell, after [LinEtAl2014](@citet):

```math
C_c(T_c) \\frac{dT_c}{dt} = Q + \\frac{T_s - T_c}{R_c(T_c)}, \\qquad
C_s \\frac{dT_s}{dt} = \\frac{T_c - T_s}{R_c(T_c)} + \\frac{T_a - T_s}{R_u}
```

with the core heat capacity and the core-to-surface resistance linear in the core temperature,
`C_c(T) = C_c + dC_c⋅(T − 298.15)` and `R_c(T) = R_c + dR_c⋅(T − 298.15)`. All heat is
generated in the core (the jelly roll), and it leaves through the can to the ambient.

**Ports**
- `Q ::RealInput` heat generated in the cell in W (for example `cell.Q_heat` of [`SPMe`](@ref))
- `T_amb ::RealInput` ambient temperature in K
- `T ::RealOutput` the core temperature in K, to drive the electrochemistry

**Unknowns**
- `T_core`, `T_surf` in K, both starting at `T₀`

**Default parameters** (LG M50 21700)

- `C_c`, `dC_c` (J/K, J/K²): heat capacity of the electrode stack, from the measured
  heat capacities and densities of the wet electrodes and separator and of the foils of
  [ORegan2022](@citet), as in PyBaMM's `ORegan2022` parameter set. The stack volume is the
  foil area (0.1027/2 m², double coated) times the 373.6 µm repeat unit of the Chen2020
  geometry, 1.92e-5 m³ (56 g). The line fits the result within 1 % from −10 to 60 °C (41.0,
  47.5 and 52.7 J/K at 0, 25 and 45 °C). Mandrel, tabs and top cap are not included.
- `C_s` (J/K): heat capacity of a 160 µm can over the 5.31e-3 m² outer surface, with the
  aluminium properties of Table I of [LiEtAlPreprint](@citet). O'Regan et al. do not cover
  the can.
- `R_c`, `dR_c` (K/W, K/W/K): radial conduction from the axis to the can under uniform heat
  generation, `1/(4π k_r H)`, with the electrode height H = 0.065 m and the series
  (through-plane) conductivity k_r of the repeat unit from the measured conductivities of
  [ORegan2022](@citet): 1.18, 1.23 and 1.26 W/(m K) at 0, 25 and 45 °C. The line fits within
  0.4 % from −10 to 60 °C.
- `R_u` (K/W): convection to the ambient, `1/(h A)` over the whole outer surface
  A = 5.31e-3 m². O'Regan et al. give no heat transfer coefficient. 13.8 K/W
  (h ≈ 13.6 W/(m² K)) is the lumped fit h = 16 W/(m² K) of [BrosaPlanellaEtAl2021](@citet)
  to their LG M50 discharges in a thermal chamber, corrected for the ~17 % more heat that
  their 2021 PyBaMM model probably produced: it ran ~1.5 K hotter than PyBaMM 23.5 with the
  same inputs, and PyBaMM 23.5 scales the stack heat by A⋅L/V_cell = 0.852. That correction
  is an inference, not a measurement; the cooling depends on the set-up, so calibrate `R_u`
  to the experiment where possible.

The parameters are not tunable (`tunable=false`), so adding this component does not change
a system's tunable buffer. Change them with `remake` or by keyword; `dC_c=0, dR_c=0` gives
constant values.
"""
function CoreSurfaceThermal(; name, T₀=298.15, C_c=47.5, dC_c=0.2616, C_s=2.07, R_c=0.999, dR_c=-0.001484, R_u=13.8)
    @parameters begin
        t
        C_c = C_c, [tunable = false, description = "Core heat capacity at 298.15 K (J/K)"]
        dC_c = dC_c, [tunable = false, description = "Temperature coefficient of the core heat capacity (J/K²)"]
        C_s = C_s, [tunable = false, description = "Surface (can) heat capacity (J/K)"]
        R_c = R_c, [tunable = false, description = "Core-to-surface thermal resistance at 298.15 K (K/W)"]
        dR_c = dR_c, [tunable = false, description = "Temperature coefficient of the core-to-surface resistance (K/W/K)"]
        R_u = R_u, [tunable = false, description = "Surface-to-ambient thermal resistance (K/W)"]
    end
    D = Differential(t)
    T_ref = 298.15

    @named Q = RealInput()
    @named T_amb = RealInput()
    @named T = RealOutput(guess=T₀)

    @variables begin
        T_core(t) = T₀
        T_surf(t) = T₀
    end

    # Expressions, not unknowns: as algebraic unknowns they made MTK 10 build an
    # initialization subproblem whose generated code fails
    C_core = C_c + dC_c*(T_core - T_ref)
    R_core = R_c + dR_c*(T_core - T_ref)

    eqs = [
        D(T_core) ~ (Q.u + (T_surf - T_core)/R_core)/C_core
        D(T_surf) ~ ((T_core - T_surf)/R_core + (T_amb.u - T_surf)/R_u)/C_s
        T.u ~ T_core
    ]

    return System(eqs, t; systems=[Q, T_amb, T], name)
end

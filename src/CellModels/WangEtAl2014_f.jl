using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkitStandardLibrary.Electrical

"""
    WangEtAl2014(; name, params::BatteryParameters, Q=0, R₀=1e-3)

Semi-empirical degradation model of [WangEtAl2014](@citet) wrapped in the same electrical
interface as [`SPMe`](@ref), so it can be used as a drop-in cell model in the pack models
and with `simulate`.

**Electrical part**

The cell is an open-circuit voltage source with a series resistance `R₀`. The electrode
stoichiometries follow from coulomb counting on the electrode capacities from `params`, so
the OCV curves, initial state and the meaning of `soc` (negative electrode stoichiometry)
are identical to the SPMe. Only the degradation description differs.

**Degradation part** (capacity loss in % of the nominal capacity)
- Cyclic:   ``dQ_{cyc}/dt = B(T)\\exp((dT+e)C_{rate})\\,|I|_{ref}/3600``, with ``B(T) = aT^2+bT+c``
- Calendar: ``Q_{cal} = f\\exp(-E_a/RT)\\sqrt{t_{days}}``, integrated as
  ``d(Q_{cal}^2)/dt = (f\\exp(-E_a/RT))^2/86400`` so it remains valid for a varying temperature
  (time-equivalent approach) and has no singularity at ``t=0``.

The Ah throughput is scaled to the reference cell of the paper (`Q_ref`), so the throughput
corresponds to the same number of equivalent full cycles.

**Arguments**
- `name` (optional) defaults to WangEtAl2014
- `params ::BatteryParameters` Parameter set used for the OCV curves, electrode capacities and voltage limits
- `Q ::Real` (optional) The capacity of the cell in Ah (defaults to `params.Q₀`)
- `R₀ ::Real` (optional) Series resistance of the cell in Ω

**Connectors and outputs** (same names as the SPMe)
- `p`, `n` electrical pins, `T` temperature input in K
- `v`, `i`, `soc`, `Q_loss` (Ah), `C_cell` (Ah), `LLI`, `Q_Ah`, `Qt_Ah`
"""
function WangEtAl2014(; name="WangEtAl2014", params::BatteryParameters, Q=0, R₀=1e-3)
    @parameters begin
        t # Time variable

        # Wang et al. (2014) model parameters
        Q_ref = 1.5 # Capacity of the reference cell in Ah
        a = 8.61E-6
        b = -5.13E-3
        c = 7.63E-1
        d = -6.7E-3
        e = 2.35
        f = 14876
        Ea = 24500 # Activation energy in J/mol
        R_cell = R₀ # Series resistance in Ω
    end
    Dt = Differential(t)

    if Q==0
        Q = Q_ref
    end

    R = 8.314 # Universal gas constant
    F = 96485 # Faraday's constant

    # Scale the electrode area to the capacity, same as in the SPMe
    A = params.Hcc*params.Wcc*params.n_el*(Q/params.Q₀)

    # Amount of lithium (in C) for a full stoichiometry swing of each electrode
    Cₙ_C = params.n.ϵₛ*params.e.Lₙ*A*params.n.c₊*F
    Cₚ_C = params.p.ϵₛ*params.e.Lₚ*A*params.p.c₊*F

    θₙ₀ = params.n.c₀/params.n.c₊
    θₚ₀ = params.p.c₀/params.p.c₊

    # Electrical ports
    @named p = Pin()
    @named n = Pin()
    @named T = RealInput(guess=298.15)

    @variables begin
        # Terminal voltage and current
        v(t), [guess=params.p.Uₖ(θₚ₀) - params.n.Uₖ(θₙ₀)]
        i(t)
        soc(t)

        U₀(t)
        θₙ(t) = θₙ₀ # Negative electrode stoichiometry
        θₚ(t) = θₚ₀ # Positive electrode stoichiometry

        Q_Ah(t) = 0
        Qt_Ah(t) = 0

        # Degradation
        c_rate(t)
        ah_throughput(t) = 0.0 # Ah throughput scaled to the reference cell
        cyclic_loss(t) = 0.0 # Cyclic loss in %
        calendar_loss_sq(t) = 0.0 # Squared calendar loss in %²
        calendar_loss(t) # Calendar loss in %
        Q_cyc(t) # Cyclic capacity loss in Ah
        Q_cal(t) # Calendar capacity loss in Ah
        Q_loss(t) # Total capacity loss in Ah
        C_cell(t)
        LLI(t)
    end

    T_K = T.u
    B = max(a*T_K^2 + b*T_K + c, 0) # Fit can become slightly negative around 298 K
    k_cal = f*exp(-Ea/(R*T_K))

    eqns = [
        ## Electrical ##
        v ~ p.v - n.v,
        p.i ~ i,
        n.i ~ -i,

        Dt(θₙ) ~ -i/Cₙ_C,
        Dt(θₚ) ~ i/Cₚ_C,
        soc ~ θₙ,

        U₀ ~ params.p.Uₖ(θₚ) - params.n.Uₖ(θₙ),
        v ~ U₀ - R_cell*i,

        Dt(Q_Ah) ~ i/3600,
        Dt(Qt_Ah) ~ abs(i)/3600,

        ## Degradation ##
        c_rate ~ abs(i)/Q,
        Dt(ah_throughput) ~ abs(i)/3600*Q_ref/Q,

        Dt(cyclic_loss) ~ B*exp((d*T_K + e)*c_rate)*abs(i)/3600*Q_ref/Q,
        Dt(calendar_loss_sq) ~ k_cal^2/(24*3600),
        calendar_loss ~ sqrt(max(calendar_loss_sq, 0)),

        Q_cyc ~ cyclic_loss/100*Q,
        Q_cal ~ calendar_loss/100*Q,
        Q_loss ~ Q_cyc + Q_cal,
        C_cell ~ Q - Q_loss,
        LLI ~ Q_loss/Q,
    ]

    # Stop the simulation at the voltage limits, same as the SPMe
    events = [
        [
            v ~ params.Vmin,
            v ~ params.Vmax,
        ]=>(abort!,(;))
    ]

    return System(eqns, t; name=name, systems=[p, n, T], continuous_events=events)
end

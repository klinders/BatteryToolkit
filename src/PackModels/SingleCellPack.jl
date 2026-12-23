using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkitStandardLibrary.Electrical
using DataFrames

"""
    SingleCellPack(; name, params=Chen2020(), config=(96,3), Qcell=5, cell_model=SPMe)

Create a single battery cell pack with configurable series/parallel arrangement.

Builds a ModelingToolkit system representing a battery pack of series-parallel connected cells.
Each cell is modeled using `cell_model`, by default the SPMe (Single Particle Model with Electrolyte).

# Keyword Arguments
- `name`: System name for ModelingToolkit (required)
- `params::BatteryParameters`: Parameter set for the cell model (default: Chen2020 parameters)
- `config::Tuple{Int,Int}`: Series and parallel configuration, `(n_series, n_parallel)` (default: 96 series, 3 parallel)
- `Qcell::Float64`: Nominal cell capacity in Ah (default: 5 Ah)
- `T::Union{Real,DataFrame}`: Temperature in K, constant or a DataFrame with columns `time`
  and `temperature` (default: 298.15 K). Without `thermal` this is the cell temperature;
  with `thermal=true` it is the ambient temperature.
- `thermal::Bool`: Solve the cell temperature with a two-state core/surface
  [`CoreSurfaceThermal`](@ref) model, driven by the cell's heat generation `cell.Q_heat`
  (default: false). The electrochemistry then sees the core temperature `thermal.T_core`;
  the can temperature is `thermal.T_surf`. All cells of the pack are identical and see
  the same ambient, so the model is that of one cell.
- `thermal_params::NamedTuple`: Keyword arguments for [`CoreSurfaceThermal`](@ref), e.g.
  `(R_u=10.0,)` (default: its LG M50 values)

# Returns
- ModelingToolkit system with inputs (Pin, Iin, Tin) and outputs (V, I)

# Input/Output Signals
- Inputs: `Pin` (power), `Iin` (current), `Tin` (temperature)
- Outputs: `V` (voltage), `I` (current)

# Example
```julia
params = OKane2022()
pack = SingleCellPack(name=:pack, params=params, config=(96,3), Qcell=5)

# With cell heating, at 10 °C ambient
pack = SingleCellPack(name=:pack, params=params, T=283.15, thermal=true)
```
"""
function SingleCellPack(;name, params=Chen2020(), config=(96,3), Qcell=5, T::Union{Real,DataFrame}=298.15,
    thermal=false, thermal_params=(;), kargs...)

    @parameters begin
        t # Time variable
    end

    D = Differential(t)

    @variables begin 
        Pin(t)=0, [input=true]
        Iin(t)=0, [input=true]
        V(t)
        I(t)
    end

    @named cell = cell_model(params=params, Q=Qcell) # Battery cell model
    @named power = RealInput(guess=0)
    @named current = RealInput(guess=0)

    if isa(T, Number)
        @named temp = ConstantTemperature(T=T)
        T0 = T
    elseif isa(T, DataFrames.AbstractDataFrame)
        @named temp = AmbientTemperature(T=T)
        T0 = T.temperature[1]
    else 
        @error "Temperature must be number or DataFrame"
    end
    
    @named source = Current()
    @named ground = Ground()

    eqs = [
        V ~ config[1]*cell.v
        I ~ config[2]*cell.i
        D(Pin) ~ 0
        D(Iin) ~ 0
        power.u ~ Pin
        current.u ~ Iin

        connect(source.n, cell.n)
        connect(source.p, cell.p)
        connect(ground.g, source.n)

        source.I.u ~ power.u/config[1]/config[2]/cell.v + current.u/config[2]
    ]
    systems = [cell, power, temp, source, ground]

    if thermal
        thermal_model = CoreSurfaceThermal(; name=:thermal, T₀=T0, thermal_params...)
        push!(eqs, connect(temp.output, thermal_model.T_amb))
        push!(eqs, connect(thermal_model.T, cell.T))
        push!(eqs, thermal_model.Q.u ~ cell.Q_heat)
        push!(systems, thermal_model)
    else
        push!(eqs, connect(cell.T, temp.output))
    end

    return System(eqs, t; systems=systems, name=name, kargs...)
end
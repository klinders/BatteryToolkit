using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkitStandardLibrary.Electrical
using DataFrames

"""
    SimpleEVModel(; name, params=Chen2020(), config=(96,3), Qcell=5)

Create a single battery cell pack with configurable series/parallel arrangement. The thermal model represents an EV 
with ambient temperature and solar irradiation from (WangEtAl2016)[https://www.sciencedirect.com/science/article/pii/S0378775316313052].


Builds a ModelingToolkit system representing a battery pack of series-parallel connected cells.
Each cell is modeled using the SPMe (Single Particle Model with Electrolyte) framework.

# Keyword Arguments
- `name`: System name for ModelingToolkit (required)
- `params::BatteryParameters`: Parameter set for the cell model (default: Chen2020 parameters)
- `config::Tuple{Int,Int}`: Series and parallel configuration, `(n_series, n_parallel)` (default: 96 series, 3 parallel)
- `Qcell::Float64`: Nominal cell capacity in Ah (default: 5 Ah)

# Returns
- ModelingToolkit system with inputs (Pin, Iin, Tin) and outputs (V, I)

# Input/Output Signals
- Inputs: `Pin` (power), `Iin` (current), `Tin` (temperature)
- Outputs: `V` (voltage), `I` (current)

# Example
```julia
params = OKane2022()
pack = SimpleEVModel(name=:pack, params=params, config=(96,3), Qcell=5)
```
"""
function SimpleEVModel(;
    name, 
    params=OKane2022(), 
    config=(96,3), 
    Qcell=5, 
    Ta::Union{Real,DataFrame}=298.15, 
    Qsol::Union{Real, DataFrame}=0, 
    kargs...)

    if isa(Ta, Number)
        @named temp = ConstantTemperature(T=Ta)
        T0 = Ta
    elseif isa(Ta, DataFrames.AbstractDataFrame)
        @named temp = AmbientTemperature(T=Ta)
        T0 = Ta.temperature[1]
    else 
        @error "Temperature must be number or DataFrame"
    end

    if isa(Qsol, Number)
        @named irradiation = ConstantIrradiation(Q=Qsol)
    elseif isa(Qsol, DataFrames.AbstractDataFrame)
        @named irradiation = SolarIrradiation(Q=Qsol)
    else 
        @error "Irradiation must be number or DataFrame"
    end

    @parameters begin
        t # Time variable
    end


    # Parameters from (WangEtAl2016)[https://www.sciencedirect.com/science/article/pii/S0378775316313052]
    # Aev from https://saemobilus.sae.org/papers/comparison-plug-hybrid-electric-vehicle-battery-life-across-geographies-drive-cycles-2012-01-0666#view
    @constants begin
        Kab = 4.343 # W/K
        Kac = 22.6  # W/K
        Kbc = 3.468 # W/K
        Mb = 182000 # J/K
        Mc = 101771 # J/K
        Qhvac = 0.0 # W
        Qbtms = 0.0 # W
        Aev = 0.068 # m^2
        Vcell = 2.42e-05 # m^3
    end

    D = Differential(t)

    @variables begin 
        Pin(t)=0, [input=true]
        Iin(t)=0, [input=true]
        V(t)
        I(t)

        Tc(t) = T0 # Cabin temperature
        Tb(t) = T0 # Battery temperature
    end

    @named cell = SPMe(params=params, Q=Qcell) # Battery cell model
    @named power = RealInput(guess=0)
    @named current = RealInput(guess=0)

   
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

        # Temperature coupling
        D(Tc) ~ (Kac*(temp.output.u - Tc) + Kbc*(Tb - Tc) + Qhvac + irradiation.output.u*Aev)/Mc
        D(Tb) ~ (Kab*(temp.output.u - Tb) + Kbc*(Tc - Tb) + Qbtms + cell.Qt_total*config[1]*config[2]*Vcell)/Mb 
        cell.T.u ~ Tb

        source.I.u ~ power.u/config[1]/config[2]/cell.v + current.u/config[2]
    ]

    return System(eqs, t; systems=[cell, power, temp, irradiation, source, ground], name=name, kargs...)
end
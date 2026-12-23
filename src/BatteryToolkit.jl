module BatteryToolkit

using ModelingToolkit
using ModelingToolkitStandardLibrary
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkitStandardLibrary.Electrical

include("ParameterSets/Base.jl")
include("helpers.jl")
include("ParameterSets/Chen2020.jl")
include("ParameterSets/OKane2022.jl")

export Chen2020, OKane2022, BatteryParameters

include("CellModels/SPMe/SPMe.jl")
include("CellModels/WangEtAl2014_f.jl")

export SPMe, WangEtAl2014

include("ThermalModels/ConstantTemperature.jl")
include("ThermalModels/AmbientTemperature.jl")
include("ThermalModels/CoreSurfaceThermal.jl")

export ConstantTemperature, AmbientTemperature, ConstantIrradiation, SolarIrradiation, CoreSurfaceThermal

include("experiment.jl")

export Experiment,AbstractStep,PowerStep,CurrentStep,DriveStep,RestStep,ChargeStep,step!, get_p0, get_i0

include("solvers.jl")
include("PackModels/SingleCellPack.jl")
include("PackModels/MultiCellPack.jl")
include("PackModels/SimpleEVModel.jl")

export SingleCellPack, MultiCellPack, SimpleEVModel, simulate

end  # module BatteryToolkit
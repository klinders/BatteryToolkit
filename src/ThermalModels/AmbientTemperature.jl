using DataInterpolations
using DataFrames

function AmbientTemperature(;name, T::DataFrame)
    @parameters t
    @named src = Interpolation(LinearInterpolation, T.temperature, T.time)
    @named clk = ContinuousClock()
    @named output = RealOutput(guess=T.temperature[1])

    eqs = [
        connect(clk.output, src.input)
        connect(output, src.output)
    ]
    return System(eqs, t; systems=[output, clk, src], name)
end

function SolarIrradiation(;name, Q::DataFrame)
    @parameters t
    @named src = Interpolation(LinearInterpolation, Q.irradiation, Q.time)
    @named clk = ContinuousClock()
    @named output = RealOutput(guess=Q.irradiation[1])

    eqs = [
        connect(clk.output, src.input)
        connect(output, src.output)
    ]
    return System(eqs, t; systems=[output, clk, src], name)
end
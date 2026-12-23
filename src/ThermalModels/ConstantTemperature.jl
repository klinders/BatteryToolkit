# using ModelingToolkit

function ConstantTemperature(;name, T)
    @parameters t
    @named output = RealOutput(guess=T)
    
    eqs = [
        output.u ~ T
    ]
    return System(eqs, t; systems=[output], name)
end

function ConstantIrradiation(;name, Q)
    @parameters t
    @named output = RealOutput(guess=Q)
    
    eqs = [
        output.u ~ Q
    ]
    return System(eqs, t; systems=[output], name)
end
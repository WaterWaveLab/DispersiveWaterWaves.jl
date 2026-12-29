# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Every physical wave model constructor (and the flat-bed ladder options) covered by docs/models.json.
using DispersiveWaterWaves
const SOLVERS = (:FiniteVolumeSolver, :ChebyshevDispersiveSolver, :CompactFDSolver, :SBPSATSolver)
ismodel(name) = begin
    name in SOLVERS && return false
    v = getfield(DispersiveWaterWaves, name)
    (v isa Type && !isabstracttype(v) && (v <: AbstractDispersiveProblem || v <: AbstractBreakingModel || name === :PressurizedLid)) ||
        (isuppercase(first(string(name))) && !(v isa Type) && name !== :DispersiveWaterWaves)
end
models = filter(ismodel, names(DispersiveWaterWaves))
foreach(println, models)
foreach(println, (:nonlinearity, :surface_tension, :β, :ε, :damping, :noise))

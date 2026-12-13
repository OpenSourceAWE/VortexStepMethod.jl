module VortexStepMethodNPZExt
using NPZ: npzread
import VortexStepMethod.AirfoilAero: read_npz

read_npz(path::String) = npzread(path)

end

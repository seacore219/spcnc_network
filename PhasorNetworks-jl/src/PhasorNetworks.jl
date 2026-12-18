# NEW FILE (not from PhasorNetworks.jl). The original src/PhasorNetworks.jl loads 25 files and
# ~30 heavy packages. This stand-in loads only the two transponder files, which are byte-identical
# copies of src/devices.jl and src/device_reservoir.jl from wilkieolin/phasornetworks.jl,
# branch spcnc, commit f815cb1f29302fc0bab1737d9b467328cb78b0a8. The `using` lines and the
# export list are the subset of the original imports.jl / PhasorNetworks.jl that those two files need.
module PhasorNetworks

import MLDataDevices
using MLDataDevices: get_device, gpu_device, cpu_device,
                     AbstractDevice, AbstractGPUDevice, CPUDevice
using KernelAbstractions
import Random
using Random: AbstractRNG, Xoshiro
using Statistics: mean

export
#devices
AbstractDeviceCell,
RFTransponder,
RFStepper,
NTronTransponder,
NTronStepper,
loop_time_constant,
resonance_frequency,
quality_factor,
phasor_equivalent,
cell_state,
cell_step,
cell_output,
cell_phasor,
cell_simulate,
cell_stepper,
stepper_to,
time_scaled,
DeviceReservoir,
random_reservoir,
reservoir_simulate,
reservoir_input!,
reservoir_bytes,
in_degree,
out_degree

include("devices.jl")
include("device_reservoir.jl")

end

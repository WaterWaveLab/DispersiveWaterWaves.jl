# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves
paddle = ActiveWavemaker(elevation=t -> 0.1, depth=1, gravity=4)
face = wavemaker_boundary(paddle, 0, 0.02, -0.04)
@assert face.η ≈ 0.12 && face.u ≈ 0.16
@assert face.u - 2*face.η ≈ -0.08
x = collect(0.0:4.0)
sponge = SpongeLayer(right_width=1, strength=1)
absorber = DispersionPML(width=1, strength=1)
a = apply_sponge!(ones(5), zeros(5), x, sponge, 1)
b = apply_pml!(ones(5), zeros(5), x, absorber, 1; c_p=1, c_g=-0.25)
@assert a.η[end] ≈ exp(-1) && b.η[end] ≈ exp(-2)
@assert a.η[3] == b.η[3] == 1
drive = FaradayForcing(amplitude=0.25, frequency=2)
field = EHDForcing(field_strength=1e6, permittivity=1e-9, depth=1)
g₀ = effective_gravity(drive, 4, 0)
shift = electric_dispersion_shift(field, 1)
@assert g₀ ≈ 5 && shift ≈ -tanh(1)
println("Paddle (η, u) = ", round.((face.η, face.u); digits=2))
println("Edge amplitudes = ", round.((a.η[end], b.η[end]); digits=6))
println("Gravity and shift = ", round.((g₀, shift); digits=6))

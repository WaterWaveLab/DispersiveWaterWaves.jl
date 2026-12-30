# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The pulse from the flume example, now in the classical Serre equations on
# all six grids. Elevation and velocity use units in which d = g = 1.
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers

function track(p, w, x, substeps; spectral=false, volumes=false)
    times = range(0., 9.; length=46)
    step = times[2]/substeps
    values() = (spectral ? surface_elevation(p,w,x) : surface_elevation(p,w)) ./ 1e-4
    y = zeros(length(x), length(times))
    y[:,1] = values()
    s = volumes ? nothing : TimeStepper(p,w; method=SSPRK33())
    for j in 2:length(times)
        if volumes
            evolve!(w,p,times[2]; step, method=SSPRK33())
        else
            for _ in 1:substeps
                step!(w,s,step)
            end
        end
        if spectral
            # An even elevation and an odd momentum variable enforce the two walls.
            @assert maximum(abs, imag.(w.η)) < 1e-12
            @assert maximum(abs, real.(w.q)) < 1e-12
        end
        y[:,j] = values()
    end
    @info "Final position of the highest sample" position=x[argmax(y[:,end])]
    (; x, y, times)
end

function flume_solutions(pulse; substeps=8, cells=48, elements=16)
    bounds = (0., 20.)
    wall = (; gravity=1., depth=1., bc=:wall)
    cubic = (; order=3, bounds, periodic=false)
    # On the doubled Fourier interval use an even elevation and odd velocity.
    h(x) = pulse(min(x,40-x))
    u(x) = sign(x * (20-x)) * h(x)  # zero at both ends, including the sampled origin
    p = SerreGreenNaghdi(PeriodicBoxDomain(40., 2cells+1; depth=1, gravity=1))
    first_grid = track(p,coefficients(p,h,u),range(0.,20.;length=201),substeps; spectral=true)
    function nodal(solver)
        track(solver,coefficients(solver,pulse,pulse),surface_nodes(solver),substeps)
    end
    cheb = ChebyshevUltraspherical(cells+1; bounds)
    second = nodal(ChebyshevDispersiveSolver(:sgn, cheb; wall...))
    fd = CompactFD(cells+1; bounds, periodic=false, order=6)
    third = nodal(CompactFDSolver(:sgn, fd; wall...))
    fv = FiniteVolume(cells; bounds, bc=:wall, reconstruction=:cweno, flux=:hllc,
                      dispersive_path=:elliptic)
    vol = FiniteVolumeSolver(fv; model=:sgn, depth=1, gravity=1)
    fourth = track(vol,fv_state(vol,pulse,pulse),surface_nodes(vol),substeps; volumes=true)
    cg = ContinuousGalerkin(elements; cubic...)
    fifth = nodal(ContinuousGalerkinSolver(cg; model=:sgn, wall...))
    dg = DiscontinuousGalerkin(elements; cubic...)
    sixth = nodal(DiscontinuousGalerkinSolver(dg; model=:sgn, wall...))
    (first_grid, second, third, fourth, fifth, sixth)
end

function compare_grids()
    # Preserve the original BBM experiment separately from the six Serre runs.
    table("ring", "x,ring,wall") do row
        for (x,η) in zip(surface_nodes(flume_wall), surface_elevation(flume_wall,flume_state))
            row(x,flume_ring(x,9.)/1e-4,η/1e-4)
        end
    end
    tracks = flume_solutions(flume_pulse)
    table("grids", "grid,time,x,eta_over_initial_height") do row
        for (i, a) in enumerate(tracks)
            @assert maximum(abs,a.y) < 2 && maximum(a.y) > 1.7
            @assert 16 < a.x[argmax(a.y[:,end])] < 18
            for j in eachindex(a.times), k in eachindex(a.x)
                row(i,a.times[j],a.x[k],a.y[k,j])
            end
        end
    end
end

# On eejit (GPU) or locally (CPU, e.g. MacBook): detected from the eejit scratch path
const remote = isdir("/scratch/tectonics/bert/Subduction2D")
const isCUDA = remote
const ASYNC_FIGURES = true # draw figures in a background thread while the next step runs
# Velocity faces outside the rock (ϕ = 0) are held at V = 0 by the variational solver. When the
# chain moves up, such a face becomes active and starts the next solve at V = 0, next to rock moving
# at cm/yr: in η ≈ 1e24–1e25 surface cells that is ~1e12 Pa of stress. 85–100% of the start-of-step
# residual sat on/next to these newly active faces (v0.406–v0.408 dumps). true: start them at the
# velocity of the face below instead.
const FILL_NEW_FACES = true

if remote
    working_dir = "/scratch/tectonics/bert/Subduction2D"
else
    working_dir = "/Users/5723272/SD/Subduction2D"
end

@static if isCUDA
    using CUDA
end

using JustRelax, JustRelax.JustRelax2D, JustRelax.DataIO

const backend = @static if isCUDA
    JustRelax.CUDABackend # Options: CPUBackend, CUDABackend, AMDGPUBackend
else
    JustRelax.CPUBackend # Options: CPUBackend, CUDABackend, AMDGPUBackend
end

using ParallelStencil, ParallelStencil.FiniteDifferences2D

@static if isCUDA
    @init_parallel_stencil(CUDA, Float64, 2)
else
    @init_parallel_stencil(Threads, Float64, 2)
end

using JustPIC
const backend_JP = @static if isCUDA
    CUDA.CUDABackend # Options: JustPIC.CPU, CUDA.CUDABackend, AMDGPU.ROCBackend
else
    JustPIC.CPU # Options: JustPIC.CPU, CUDA.CUDABackend, AMDGPU.ROCBackend
end
# GPU-safe copy for CellArrays (works around JustPIC 0.7.14 resample! scalar indexing)
Base.copy(x::JustPIC.CellArrays.CellArray) = typeof(x)(copy(x.data), size(x))

# Load script dependencies
using GeoParams, CairoMakie, LinearAlgebra, HDF5, PoissonGrids
include(joinpath(working_dir, "LocalModules/visualisation.jl"))
include(joinpath(working_dir, "LocalModules/VelocityBoxes.jl"))
include(joinpath(working_dir, "LocalModules/HelperFunctions.jl"))
include(joinpath(working_dir, "LocalModules/NonuniformGrid.jl"))

# Load file with all the rheology configurations
setup_file = "Subduction2D_setup.jl"
rheology_file = "Subduction2D_rheology.jl"
include(setup_file)
include(rheology_file)

# Velocity box application kernels -- needs @init_parallel_stencil (above)
# to have already run, and needs VelBox2D (from VelocityBoxes.jl, above).
include(joinpath(working_dir,"LocalModules/VelocityBoxKernels.jl"))

## SET OF HELPER FUNCTIONS PARTICULAR FOR THIS SCRIPT --------------------------------

# Give velocity faces that just became active (ϕ was 0, now > 0) the velocity of the face below.
# Index maps (2D staggered): Vy[i + 1, j] <-> ϕ.Vy[i, j]   and   Vx[i, j + 1] <-> ϕ.Vx[i, j].
# Repeated `npass` times so a stack of new faces fills upward from the rock.
function fill_new_faces!(V, ϕ, ϕVx_prev, ϕVy_prev; npass = 3)
    FILL_NEW_FACES || return 0
    Vx, Vy = V.Vx, V.Vy
    newVy = @views (ϕVy_prev[:, 2:end] .== 0) .& (ϕ.Vy[:, 2:end] .> 0)
    newVx = @views (ϕVx_prev[:, 2:end] .== 0) .& (ϕ.Vx[:, 2:end] .> 0)
    for _ in 1:npass
        @views Vy[2:(end - 1), 2:end] .= ifelse.(newVy, copy(Vy[2:(end - 1), 1:(end - 1)]), Vy[2:(end - 1), 2:end])
        @views Vx[:, 3:(end - 1)] .= ifelse.(newVx, copy(Vx[:, 2:(end - 2)]), Vx[:, 3:(end - 1)])
    end
    return sum(newVy) + sum(newVx)
end

import ParallelStencil.INDICES
const idx_k = INDICES[2]
macro all_k(A)
    return esc(:($A[$idx_k]))
end

function copyinn_x!(A, B)
    @parallel function f_x(A, B)
        @all(A) = @inn_x(B)
        return nothing
    end

    return @parallel f_x(A, B)
end

# Initial pressure profile - not accurate
@parallel function init_P!(P, ρg, z)
    @all(P) = abs(@all(ρg) * @all_k(z)) * <(@all_k(z), 0.0)
    return nothing
end

## END OF HELPER FUNCTION ------------------------------------------------------------

## BEGIN OF MAIN SCRIPT --------------------------------------------------------------
function main(
    li,
    origin,
    phases_GMG,
    T_GMG,
    igg;
    vertices = nothing,
    nx = 16,
    ny = 16,
    ref_grid = 0,
    version = nothing,
    t_end = 4.4,              # Myr: stop when the model time reaches this
    t_snapshots = (2.0, 4.0), # Myr: keep a full checkpoint at the first step past each time
    checkpoint_every = 100,   # steps between rolling checkpoints (overwritten; to continue a stopped run)
    restart_from = nothing,   # checkpoint folder to continue from, or nothing for a fresh start
)
    # Restart: read the checkpoint first; its step number decides the rheology, and its
    # dt, stokes, thermal and particles replace the initial state below.
    restart = !isnothing(restart_from)
    checkp = restart ? load_restart(restart_from; nx, ny, ref_grid) : nothing

    # Physical domain ------------------------------------
    ni = nx, ny            # number of cells
    di = @. li / ni        # grid step in x- and -y
    grid0 = Geometry(ni, li; origin = origin)
    di_min = @. li / ni       # grid steps
    # non-uniform grid with refinement
    grid = Geometry(
        PTArray(backend),
        vertices...
        )
    di_min = min(
        min(minimum.(grid.di.center)...),
        min(minimum.(grid.di.vertex)...),
    )
    (; xci, xvi) = grid # nodes at the center and vertices of the cells
    # ----------------------------------------------------
    # visualisation subroutine
    vis = prepare_visualisation(ni, do_vtk=true, pictures = true,  pvd_name = "Subduction2D", data_folder = "Subduction2D_SZU2019/data", JRversion = "Subduction2D_JRv0.8.2_QS", version=version, save_particle_points = false, vtk_every = 25,  particle_vtk_every = 25, picture_every = 25, keep_pvd = restart)

    let
        dx, dz = Array(grid.di.vertex[1]), Array(grid.di.vertex[2])
        ar = [dx[i] / dz[j] for i in eachindex(dx), j in eachindex(dz)]
        println("max cell aspect ratio dx/dz = ", maximum(ar), " at ", Tuple(argmax(ar)))
    end
    # Physical properties using GeoParams ----------------
    # the time loop switches to the full rheology at step 4; a restart past it starts there
    rheology = (restart && checkp.it >= 4) ? init_rheologies() : init_rheologies_start()
    dt = restart ? checkp.dt : 25.0e3 * 3600 * 24 * 365 # diffusive CFL timestep limiter
    dt_max = 25e3 * 3600 * 24 * 365 # diffusive CFL timestep limiter
    # ----------------------------------------------------

    # Initialize particles -------------------------------
    nxcell = 40
    max_xcell = 60
    min_xcell = 20
    # JustPIC's `init_particles` expects host coordinate vectors (its parameter is
    # named `xi_vel_cpu`) and uploads to the backend itself. With the refined grid,
    # `grid.xi_vel` already lives on the GPU, so hand it CPU copies to avoid scalar
    # indexing in `add_periodic_ghost_nodes`.
    particles = init_particles(
        backend_JP, nxcell, max_xcell, min_xcell,
        map(t -> Array.(t), grid.xi_vel)...;
        periodic = (false, false)
    )
    subgrid_arrays = SubgridDiffusionCellArrays(particles; loc = :center)
    # grid_vxi = velocity_grids(xci, xvi, di)
    # material phase & temperature
    pPhases, pT = init_cell_arrays(particles, Val(2))

    # particle fields for the stress rotation
    pτ = StressParticles(particles)
    particle_args = (pT, pPhases, unwrap(pτ)...)
    particle_args_reduced = (pT, unwrap(pτ)...)

    # Assign particles phases anomaly
    phases_device = PTArray(backend)(phases_GMG)
    phase_ratios = phase_ratios = PhaseRatios(backend_JP, length(rheology), ni)
    init_phases!(pPhases, phases_device, particles, xvi)
    # ### == Markerchain
    initial_elevation = -8.0e3
    n_chain = round(Int, nx+1)  # or whatever resolution you want for the interface
    chain = init_markerchain(backend_JP, nxcell, min_xcell, max_xcell, PTArray(backend)(xvi[1]), initial_elevation)

    # # chain = init_markerchain(backend_JP, nxcell, min_xcell, max_xcell, xvi[1], initial_elevation)
    air_phase = 2
    topo_y_vec = topo_y.(xvi[1] ./ 1.0e3) .* 1.0e3
    fill_chain_from_vertices!(chain, PTArray(backend)(topo_y_vec))
    @show extrema(Array(chain.h_vertices))
    @show size(Array(chain.h_vertices))
    @show extrema(topo_y_vec)
    # update_phases_given_markerchain!(pPhases, chain, particles, origin, grid.di, air_phase)
    # # end

    # Restart: replace the initial particles, particle fields (T, phase, stress) and marker chain
    if restart
        restore_particles!(particles, particle_args, chain, checkp.pdata)
        @show extrema(Array(chain.h_vertices))
    end
    update_phase_ratios!(phase_ratios, particles, pPhases)
    # ----------------------------------------------------
    ϕ = RockRatio(backend, ni)
    # update_rock_ratio!(ϕ, phase_ratios, air_phase)
    compute_rock_fraction!(ϕ, chain, xvi, grid.di.vertex)

    # STOKES ---------------------------------------------
    # Allocate arrays needed for every Stokes problem
    stokes = restart ? PTArray(backend, checkp.stokes) : StokesArrays(backend, ni)
    # previous-step rock fractions on the velocity faces, for fill_new_faces!
    ϕVx_prev, ϕVy_prev = similar(ϕ.Vx), similar(ϕ.Vy)
    size(stokes.V.Vy) == size(ϕ.Vy) .+ (2, 0) && size(stokes.V.Vx) == size(ϕ.Vx) .+ (0, 2) ||
        error("fill_new_faces!: unexpected sizes V $(size(stokes.V.Vx)), $(size(stokes.V.Vy)) vs ϕ $(size(ϕ.Vx)), $(size(ϕ.Vy))")
    # ----------------------------------------------------

    # TEMPERATURE PROFILE --------------------------------
    Ttop = 0 + 273
    Tbot = maximum(T_GMG)
    if restart
        thermal = PTArray(backend, checkp.thermal)
    else
        thermal = ThermalArrays(backend, ni)
        vertex2center!(thermal.T, PTArray(backend)(T_GMG); ghost_x = true, ghost_y = true)
    end

    thermal_bc = TemperatureBoundaryConditions(;
        # no_flux = (left = true, right = true, top = true, bot = true),
        no_flux = (left = true, right = true, top = false, bot = false),
        constant_value = (left = false, right = false, top = Ttop, bot = Tbot),
        # constant_value = (left = false, right = false, top = false, bot = false),
    )
    thermal_bcs!(thermal, thermal_bc)
    # ----------------------------------------------------

    # Buoyancy forces
    ρg = ntuple(_ -> @zeros(ni...), Val(2))
    compute_ρg!(ρg[2], phase_ratios, rheology, (T = thermal.T, P = stokes.P))
    # Lithostatic pressure: integrate ρg down each column into the cell-centered P.
    # `compute_lithostatic_pressure!` adds the -w/2 half-cell correction and tolerates
    # a scalar or a per-cell dz vector, so it works for both grid modes. A single
    # non-finite ρg cell no longer smears a NaN over the whole column the way the old
    # hand-rolled `reverse(cumsum(reverse(...)))` did.
    # (a restart keeps the checkpointed pressure and viscosity)
    if restart
    elseif ref_grid == 0
        compute_lithostatic_pressure!(stokes.P, ρg[2], di_min[2], igg)
    else
        # Non-uniform vertical spacing: pass the per-cell heights (length ny).
        compute_lithostatic_pressure!(stokes.P, ρg[2], grid.di.vertex[2], igg)
    end

    # Rheology
    args0 = (T = thermal.T, P = stokes.P, dt = Inf)
    viscosity_cutoff = (1.0e18, 1.0e24)
    if !restart
        compute_viscosity!(stokes, phase_ratios, args0, rheology, viscosity_cutoff)
        center2vertex!(stokes.viscosity.ηv, stokes.viscosity.η)
    end
    # ----------------------------------------------------

    # PT coefficients for thermal diffusion
    pt_thermal = PTThermalCoeffs(
        backend, rheology, phase_ratios, args0, dt, ni, minimum.(grid.di.vertex), li; ϵ = 1.0e-12, CFL = 0.7 / √2
    )

    # Boundary conditions (includes the internal velocity-box dirichlet region -- see VelocityBoxKernels.jl)
    flow_bcs = velocity_box_flow_bcs(
        stokes, grid, vel_boxes_2D;
        free_slip = (left = true, right = true, top = true, bot = true),
        free_surface = false,
    )
    flow_bcs!(stokes, flow_bcs) # apply boundary conditions
    update_halo!(@velocity(stokes)...)

    # visualization prep moved to LocalModules/visualisation.jl
    restart || centroid2particle!(pT, thermal.T, particles) # a restart keeps the particle temperatures

    # variational DYREL: ϕ (rock ratio from the marker chain) eliminates air rows
    # ϵ = 1e-2: solve_VariationalDYREL! measures an ABSOLUTE scale-normalised residual
    # (|R|/Pspan·lx), whereas solve_DYREL! measured the residual RELATIVE to the start of each
    # step. 1e-2 is roughly where the old solve_DYREL! runs ended (≈100–170 Pa/m), not stricter.
    dyrel = DYREL(backend, stokes, rheology, phase_ratios, ϕ, grid.di, dt; ϵ = 1.0e-2)

    dt₀ = similar(thermal.T)

    # Time loop
    t, it = restart ? (checkp.t, checkp.it) : (0.0, 0)
    checkp = nothing # free the host copy of the checkpoint (particles alone are ~1 GB)

    # per-step surface output in the SZU2019 marker-track layout
    surface_io = open_surface_track(joinpath(vis.vtk_dir, "surface_track.txt"); append = restart)
    # For asynchronous figure making
    fig_task = nothing
    while t < t_end * SECONDS_PER_MYR
        if it == 4
            rheology = init_rheologies()
        end


        # Rebuild flow_bcs' internal velocity-box dirichlet region so it picks up any
        # change to vel_boxes_2D; solve_VariationalDYREL! itself re-asserts the prescribed
        # value every DR iteration.
        flow_bcs = velocity_box_flow_bcs(
            stokes, grid, vel_boxes_2D;
            free_slip = (left = true, right = true, top = true, bot = true),
            free_surface = false,
        )
        update_halo!(@velocity(stokes)...)

        # Stokes solver ----------------
        args = (; T = thermal.T, P = stokes.P, dt = Inf)
        # nout, rel_drop, viscosity_relaxation and the iteration limits from the v0.415 sweep:
        # nout 5 was the only robust setting, and rel_drop 1e-1 halves the cost there.
        solver_kwargs = (;
            air_phase = air_phase,
            verbose_PH = true,
            verbose_DR = false,
            iterMax = 1.0e4,               # inner (DR) iterations per outer pass
            rel_drop = 1.0e-1,             # inner-solve residual drop per outer pass
            nout = 5,                      # residual check / pseudo-time-step refresh interval
            anderson_PH = 3,               # Anderson on P (v0.418–v0.421 sweeps: 0–4 unconverged steps per run vs 16–18 without)
            λ_relaxation_PH = 0.5,
            λ_relaxation_DR = 0.5,
            total_iterMax = 1.0e5,         # all iterations per time step
            viscosity_relaxation = 1.0e-2,
            viscosity_cutoff = viscosity_cutoff,
            free_surface = true,
        )

        t_stokes = @elapsed begin
            out = solve_VariationalDYREL!(
                stokes,
                ρg,
                dyrel,
                flow_bcs,
                phase_ratios,
                ϕ,
                rheology,
                args,
                grid,
                dt,
                igg;
                kwargs = solver_kwargs,
            )
        end

        println("Stokes solver time             ")
        println("   Total time:      $t_stokes s")
        # println("   Time/iteration:  $(t_stokes / out.iter) s")
        # show the solver log now, so a blown-up Stokes solve is visible before the thermal solve
        flush(stdout); flush(stderr)

        # rotate stresses
        rotate_stress!(pτ, stokes, particles, dt)
        # compute time step
        dt_plot = dt
        dt = compute_dt(stokes, di_min, dt_max)
        println("dt kyr= ", dt/365.25/24/3600/1000, "  finite = ", isfinite(dt), "  positive = ", dt > 0)
        # A dt below 1 yr means the Stokes solve produced runaway velocities (blown-up solve);
        # stop here instead of spending minutes in the thermal solver on garbage fields.
        dt_min = 1.0 * 3600 * 24 * 365.25
        if !(isfinite(dt) && dt ≥ dt_min)
            flush(stdout)
            error("Stokes solve blew up at step $(it + 1): dt = $(dt / (3600 * 24 * 365.25)) yr < 1 yr")
        end

        # surface h(t) with the strain rate, velocity and dt that move it this step (chain is advected below)
        write_surface_track!(surface_io, t, dt, chain, stokes, phase_ratios, grid, air_phase)
        rem(it, 25) == 0 && flush(surface_io)

        # compute strain rate 2nd invartian - for plotting
        tensor_invariant!(stokes.τ)
        tensor_invariant!(stokes.ε)
        tensor_invariant!(stokes.ε_pl)
        # ------------------------------

        # Thermal solver ---------------
        heatdiffusion_PT!(
            thermal,
            pt_thermal,
            thermal_bc,
            rheology,
            args,
            dt,
            grid;
            kwargs = (
                igg = igg,
                phase = phase_ratios,
                # stokes = stokes, # enables adiabatic heating: α T (P - P0) / dt
                iterMax = 1.0e5,
                nout = 1.0e2,
                verbose = false,
            )
        )
        thermal.T .= clamp.(thermal.T, Ttop - 50.0, Tbot + 50.0)


        subgrid_characteristic_time!(
            subgrid_arrays, particles, dt₀, phase_ratios, rheology, thermal, stokes
        )
        # Populate the ghost cells before interpolating to particles.
        @views dt₀[1, :] .= dt₀[2, :]
        @views dt₀[end, :] .= dt₀[end - 1, :]
        @views dt₀[:, 1] .= dt₀[:, 2]
        @views dt₀[:, end] .= dt₀[:, end - 1]
        centroid2particle!(subgrid_arrays.dt₀, dt₀, particles)
        subgrid_diffusion_centroid!(
            pT, thermal.T, thermal.ΔT, subgrid_arrays, particles, dt
        )
        pT.data   .= clamp.(pT.data, Ttop - 50.0, Tbot + 50.0)

        # ------------------------------
        # Advection --------------------
        # advect particles in space
        advection_MQS!(particles, RungeKutta2(), @velocity(stokes), dt)
        # advect particles in memory
        move_particles!(particles, particle_args)
        # Inject phase labels first, then initialize every newly injected particle field
        # through the regular centroid/vertex interpolation paths.
        inject_particles_phase!(
            particles,
            pPhases,
            (pT, pτ.τ_normal[1], pτ.τ_normal[2], pτ.τ_shear[1], pτ.ω[1]),
            (thermal.T, stokes.τ.xx, stokes.τ.yy, stokes.τ.xy, stokes.ω.xy),
        )

        # # advect marker chain
        # semi-Lagrangian update with slope limiter: stops the chain forming a near-vertical
        # cliff at the plate boundary (x ≈ 854 km). JustPIC defaults: max_slope_angle = 45°, conserve_mean = true
        semilagrangian_advection_markerchain!(
            chain, RungeKutta2(), @velocity(stokes), grid.xi_vel, xvi, dt
        )
        # advect_markerchain!(chain, RungeKutta2(), @velocity(stokes), grid.xi_vel, dt)
        update_phases_given_markerchain!(pPhases, chain, particles, origin, di, air_phase)
        update_phase_ratios!(phase_ratios, particles, pPhases) # always needed after advection/injection
        # ϕ must come from the marker chain (not phase ratios) for the variational solver
        copyto!(ϕVx_prev, ϕ.Vx); copyto!(ϕVy_prev, ϕ.Vy)   # previous-step fractions: keep BEFORE compute_rock_fraction!
        compute_rock_fraction!(ϕ, chain, xvi, grid.di.vertex)
        n_new = fill_new_faces!(stokes.V, ϕ, ϕVx_prev, ϕVy_prev)
        println("newly active velocity faces filled from below: ", n_new)
        # normally tens to a few hundred per step; ~all active faces means ϕ*_prev was not updated
        n_new > 0.05 * (length(ϕ.Vx) + length(ϕ.Vy)) && @warn "fill_new_faces!: $n_new faces flagged as new — is ϕVx_prev/ϕVy_prev being updated?"
        #     @show extrema(Array(chain.h_vertices))
        #     @show extrema(Array(xvi[1]))
        #     @show Array(chain.h_vertices)
        # end

        # Get flat views of the raw data
        phases_flat = pPhases.data[:]   # all particle phase values
        temps_flat  = pT.data[:]        # all particle temperatures
        index_flat  = particles.index.data[:]  # true = active particle
        air_mask = (phases_flat .== 2.0) .& index_flat
        pT.data[air_mask] .= 273.0

        particle2centroid!(thermal.T, pT, particles)
        thermal_bcs!(thermal, thermal_bc)
        thermal.T .= clamp.(thermal.T, Ttop - 50.0, Tbot + 50.0)

        # interpolate stress back to the grid
        stress2grid!(stokes, pτ, particles)
        # update phase ratios
        # particle_report(pT, particles, thermal, xvi; label = "end_of_time_step")
        let h = Array(chain.h_vertices), x = Array(chain.cell_vertices)
            s = atand.(abs.(diff(h) ./ diff(x)))
            println("chain max slope = ", maximum(s), "° at x = ", x[argmax(s)] / 1e3, " km")
        end


        @show it += 1
        t += dt
        # stdout is block-buffered when redirected to the Slurm log; flush so it updates every step
        flush(stdout); flush(stderr)

        # Checkpoints: a kept snapshot at the first step past each time in t_snapshots, and a
        # rolling one in vis.checkpoint (to continue a stopped run: RESTART_FROM=<run>/checkpoint)
        for ts in t_snapshots
            if t - dt < ts * SECONDS_PER_MYR <= t
                write_checkpoint(joinpath(vis.checkpoint, "snapshot_$(ts)Myr"), stokes, thermal, particles, particle_args, pPhases, phase_ratios, chain, t, dt, it; nx, ny, ref_grid, version)
            end
        end
        if rem(it, checkpoint_every) == 0
            write_checkpoint(vis.checkpoint, stokes, thermal, particles, particle_args, pPhases, phase_ratios, chain, t, dt, it; nx, ny, ref_grid, version)
        end
        ### PARAVIEW PLOTTING
        if it == 1 || rem(it, 25) == 0
            checkpointing_hdf5(vis.checkpoint, stokes, thermal.T, t, dt)
            # checkpointing_particles(vis.checkpoint, particles; phases = pPhases, phase_ratios = phase_ratios, particle_args = particle_args, particle_args_reduced = particle_args_reduced, t = t, dt = dt, it = it)

            # ppx, ppy = particles.coords
            # fname = joinpath(vis.figdir, "marker_$(lpad(it,6,'0')).h5")
            # HDF5.h5open(fname, "w") do file
            #     mg = HDF5.create_group(file, "MarkerGroup")
            #     mg["markx"] = Array(ppx.data[:])
            #     mg["marky"] = Array(ppy.data[:])
            #     mg["markt"] = Array(pPhases.data[:])

            #     modelg = HDF5.create_group(file, "ModelGroup")
            #     modelg["Model"] = [t]
            # end
        end
        (; η_vep, η) = stokes.viscosity
        save_marker_chain(
            joinpath(vis.vtk_dir, "chain_" * lpad("$it", 6, "0")),
            Array(chain.cell_vertices),
            Array(chain.h_vertices);
            pvd = joinpath(vis.vtk_dir, "MarkerChain.pvd"),
            t = t,
        )
        # save_marker_chain_hdf5(joinpath(vis.vtk_dir, "chain_$(lpad(it,3,'0'))"), chain; t = t)
        if vis.do_vtk && (it == 1 || rem(it, vis.vtk_every) == 0)
            velocity2vertex!(vis.Vx_v, vis.Vy_v, @velocity(stokes)...)
            # Reconstruct compact phase "shapes" on the grid from particle phase ratios.
            # CellArray data is (blocklen, nphases, nblocks): (ncells, nphases, 1) on GPU,
            # (1, nphases, ncells) on CPU. Fold to (ncells, nphases) for either layout.
            pv_raw = Array(phase_ratios.vertex.data)
            pv = reshape(permutedims(pv_raw, (1, 3, 2)), :, size(pv_raw, 2))
            phase_vertex = reshape([argmax(@view pv[c, :]) for c in axes(pv, 1)], size(phase_ratios.vertex))
            Rx_c = zeros(size(stokes.P))
            Rx_c = zeros(size(stokes.P))
            Ry_c = zeros(size(stokes.P))
            @views Rx_c[axes(stokes.R.Rx, 1), axes(stokes.R.Rx, 2)] .= Array(stokes.R.Rx)
            @views Ry_c[axes(stokes.R.Ry, 1), axes(stokes.R.Ry, 2)] .= Array(stokes.R.Ry)

            data_v = (;
                τII            = Array(stokes.τ.II),
                εII            = Array(stokes.ε.II),
                Vx             = Array(vis.Vx_v),
                Vy             = Array(vis.Vy_v),
                phase_vertex   = phase_vertex,
                ResT           = Array(thermal.ResT),
                log10_absResT  = log10.(abs.(Array(thermal.ResT)) .+ 1e-30),
                dτ_ρ           = Array(pt_thermal.dτ_ρ),
                log10_dτ_ρ     = log10.(abs.(Array(pt_thermal.dτ_ρ)) .+ 1e-30),
                θr_dτ          = Array(pt_thermal.θr_dτ),
            )
            data_c = (;
                # T_buffer   = Array(T_buffer),
                thermal_T = Array(thermal.T[2:end-1,2:end-1]),
                P   = Array(stokes.P),
                P0   = Array(stokes.P0),
                density = Array(ustrip.(ρg[2]) ./ 9.81),
                divV   = Array(stokes.∇V),
                η_vep   = Array(η_vep),
                Rx  = Array(Rx_c),
                Ry  = Array(Ry_c),
                Rmag = sqrt.(Rx_c .^ 2 .+ Ry_c .^ 2),
                log10_η     = log10.(Array(stokes.viscosity.η)),
                log10_η_vep = log10.(Array(stokes.viscosity.η_vep)),
                λ         = Array(stokes.λ),
                EII_pl    = Array(stokes.EII_pl),
                EVol_pl   = Array(stokes.EVol_pl),
                ε_vol_pl  = Array(stokes.ε_vol_pl),
                ΔPψ = Array(stokes.ΔPψ),
                τxx = Array(stokes.τ.xx),
                τyy = Array(stokes.τ.yy),
                τxy = Array(stokes.τ.xy_c),
                εxx = Array(stokes.ε.xx),
                εyy = Array(stokes.ε.yy),
                εxy = Array(stokes.ε.xy_c),
                εII = Array(stokes.ε.II),
                ΔT            = Array(thermal.ΔT[2:end-1,2:end-1]),
                adiabatic     = Array(thermal.adiabatic),
                dT_dt         = Array(thermal.dT_dt),
                H             = Array(thermal.H),
                shear_heating = Array(thermal.shear_heating),
            )
            velocity_v = (
                Array(vis.Vx_v),
                Array(vis.Vy_v),
            )
            path_vtk = joinpath(vis.vtk_dir, "vtk_" * lpad("$it", 6, "0"))
            save_vtk(
                path_vtk,
                (Array(xvi[1]), Array(xvi[2])),
                (Array(xci[1]), Array(xci[2])),
                data_v,
                data_c,
                velocity_v;
                t = t,
                pvd=joinpath(vis.vtk_dir, vis.pvd_name)
            )
            # Optional particle point-cloud output (large files).
            if vis.save_particle_points && (it == 1 || rem(it, vis.particle_vtk_every) == 0)
                save_particles(
                    particles,
                    pPhases;
                    fname = joinpath(vis.vtk_dir, "particles_" * lpad("$it", 6, "0")),
                    t = t,
                )
            end
            

        end

        if vis.pictures == true && (it == 1 || rem(it, vis.picture_every) == 0)
            # Make particles plottable
            p = particles.coords
            ppx, ppy = p
            pxv = Array(ppx.data[:] ./ 1.0e3)
            pyv = Array(ppy.data[:] ./ 1.0e3)
            clr = Array(pPhases.data[:])
            # clr      = pT.data[:]
            idxv = Array(particles.index.data[:])

            # --- New figure: velocity with limited range ---
            vmin = -0.1 / (365.25 * 24 * 3600)     # -10 cm/yr
            vmax = +0.1 / (365.25 * 24 * 3600)     # +10 cm/yr
            velocity2vertex!(vis.Vx_v, vis.Vy_v, @velocity(stokes)...)
            Vx_limited = clamp.(Array(vis.Vx_v), vmin, vmax)
            Vy_limited = clamp.(Array(vis.Vy_v), vmin, vmax)


            # --- ZOOM REGION ---
            xmin_zoom, xmax_zoom = 800, 1100
            ymin_zoom, ymax_zoom = -80, 0

            # --- FULL DOMAIN ---
            xmin_full = minimum(xvi[1]) * 1.0e-3
            xmax_full = maximum(xvi[1]) * 1.0e-3
            ymin_full = minimum(xvi[2]) * 1.0e-3
            ymax_full = maximum(xvi[2]) * 1.0e-3
            # host-side snapshot: everything make_figure reads, detached from the solver state
            T_h      = Array(thermal.T[2:end-1, 2:end-1])
            ρg_h     = (nothing, Array(ρg[2]))                       # make_figure only uses ρg[2]
            xvi_h    = (Array(xvi[1]), Array(xvi[2]))
            xci_h    = (Array(xci[1]), Array(xci[2]))
            stokes_h = (;
                τ         = (; II = Array(stokes.τ.II)),
                ε         = (; II = Array(stokes.ε.II)),
                viscosity = (; η = Array(stokes.viscosity.η), η_vep = Array(stokes.viscosity.η_vep)),
            )
            it_h, t_h, dt_h = it, t, dt_plot

            fig_task === nothing || wait(fig_task)        # at most one plot job in flight

            draw_figures = () -> begin
                make_figure(it_h, t_h, dt_h, xvi_h, xci_h, T_h, ρg_h, stokes_h,
                    Vx_limited, Vy_limited, pxv, pyv, clr, idxv,
                    xmin_full, xmax_full, ymin_full, ymax_full,
                    joinpath(vis.figdir, "full", "full_$(lpad(it_h, 2, "0")).png"), version = version)
                make_figure(it_h, t_h, dt_h, xvi_h, xci_h, T_h, ρg_h, stokes_h,
                    Vx_limited, Vy_limited, pxv, pyv, clr, idxv,
                    xmin_zoom, xmax_zoom, ymin_zoom, ymax_zoom,
                    joinpath(vis.figdir, "zoom", "zoom_$(lpad(it_h, 2, "0")).png"), version = version)
            end
            if ASYNC_FIGURES
                fig_task = errormonitor(Threads.@spawn draw_figures())
            else
                draw_figures()
            end

        end
    end
        # ------------------------------
    close(surface_io)
    fig_task === nothing || wait(fig_task)        # don't exit with a figure half-written
    return nothing
end

## END OF MAIN SCRIPT ----------------------------------------------------------------
version = get(ENV, "SLURM_JOB_NAME", "unknown_version")
# version = "v0.397_diffcreep600km"
println("version is $version")

# MODEL SETUP
nx, ny = 1049, 305
if !remote  # local CPU runs: half resolution (~2.9 x 2.6 km cells on the uniform grid), else too slow
    nx, ny = 524, 152
end
# nx, ny = 1049, 356  # 600 km depth

# Choose grid type: original uniform grid (ref_grid=0) or non-uniform logistic grid (ref_grid=1)
ref_grid = 1 # 0: original uniform grid, 1: non-uniform logistic grid

# GENERATE GRID
li, origin, phases_GMG, T_GMG, (xv, yv) = GMG_subduction_2D_with_coords(
    nx + 1,
    ny + 1;
    ref_grid = ref_grid,
)

# Initialize MPI grid (or not)
# Restart: RESTART_FROM=<checkpoint folder> (e.g. a stopped run's checkpoint/), else the
# `restart_from` folder that `new_run.sh -r` copies into the run folder, else a fresh start
restart_from = let d = get(ENV, "RESTART_FROM", "")
    if !isempty(d)
        d
    elseif isdir(joinpath(@__DIR__, "restart_from"))
        joinpath(@__DIR__, "restart_from")
    else
        nothing
    end
end
println("restart_from = $restart_from")

igg = if !(JustRelax.MPI.Initialized()) # initialize (or not) MPI grid
    IGG(init_global_grid(nx, ny, 1; init_MPI = true)...)
else
    igg
end

main(
    li,
    origin,
    phases_GMG,
    T_GMG,
    igg;
    vertices = (xv, yv),
    nx = nx,
    ny = ny,
    version = version,
    ref_grid = ref_grid,
    restart_from = restart_from,
);


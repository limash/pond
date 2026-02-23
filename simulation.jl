#!/usr/bin/env julia
using Oceananigans
using Oceananigans.Units
using ClimaOcean
using SeawaterPolynomials.TEOS10
using FjordSim
using FjordSim.FDatasets
using ArgParse
using Dates: DateTime

using Printf
using NCDatasets
using Oceananigans.BoundaryConditions
using Oceananigans.Utils
using FjordSim.Utils: compute_faces
import Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid

const FT = Oceananigans.defaults.FloatType

# ----------------------------------------------------------
# Command-line argument parser
# ----------------------------------------------------------
function parse_commandline()
    s = ArgParseSettings()
    @add_arg_table! s begin
        "--grid_path"
        help = "Path to the bathymetry NetCDF file."
        arg_type = String
        default = joinpath(homedir(), "FjordSim_data", "pond", "bathymetry_pond_25to70to50.nc")

        "--forcing_path"
        help = "Path to the forcing NetCDF file."
        arg_type = String
        default = joinpath(homedir(), "FjordSim_data", "pond", "forcing_pond_25to70to50.nc")

        "--results_path"
        help = "Directory where results are stored."
        arg_type = String
        default = joinpath(homedir(), "FjordSim_results", "pond")
    end
    return parse_args(s)
end

function ImmersedBoundaryGrid(filepath::String, arch, halo)
    ds = NCDataset(filepath)
    z_faces = ds["z_faces"][:]
    # depths from an nc file are for grid centers
    depth = ds["h"][:, :]
    latitude = compute_faces(ds["lat"][:])
    longitude = compute_faces(ds["lon"][:])

    Nx, Ny = size(depth)
    Nz = length(z_faces)
    # Size should be for grid centers,
    # but z, latitude and langitude should be for faces
    underlying_grid =
        # LatitudeLongitudeGrid(arch; size=(Nx, Ny, Nz - 1), halo=halo, z=z_faces, latitude, longitude)
        RectilinearGrid(size=(Nx, Ny, Nz - 1), extent=(50, 70, 25), topology=(Bounded, Bounded, Bounded), halo=halo)
    return underlying_grid
    # bathymetry = Field{Center,Center,Nothing}(underlying_grid)
    # set!(bathymetry, coalesce.(depth, 0.0))
    # fill_halo_regions!(bathymetry)
    # return ImmersedBoundaryGrid(underlying_grid, PartialCellBottom(bathymetry, minimum_fractional_cell_height=0.5); active_cells_map=true)
end

# ----------------------------------------------------------
# Main simulation setup
# ----------------------------------------------------------
function main()
    args = parse_commandline()
    println("Running simulation with:")
    println("  grid_path = $(args["grid_path"])")
    println("  forcing_path = $(args["forcing_path"])")
    println("  results_path = $(args["results_path"])")

    arch = CPU()
    grid = ImmersedBoundaryGrid(args["grid_path"], arch, (7, 7, 7))
    buoyancy = nothing  # SeawaterBuoyancy(FT, equation_of_state=TEOS10EquationOfState(FT))
    closure = (
        TKEDissipationVerticalDiffusivity(minimum_tke=7e-6),
        Oceananigans.TurbulenceClosures.HorizontalScalarBiharmonicDiffusivity(ν=15, κ=10),
    )
    # closure = ScalarDiffusivity(ν=1e-5)
    tracer_advection = (
        T=WENO(),
        S=WENO(),
        e=nothing,
        ϵ=nothing,
    )
    momentum_advection = WENO()  # VectorInvariant(FT)
    tracers = (:T, :S, :e, :ϵ)
    initial_conditions = (
        T = 20.0,
        S = 33.0,
    )
    # free_surface = SplitExplicitFreeSurface(grid, cfl=0.7)
    coriolis = nothing
    forcing = NamedTuple()
    # forcing = forcing_from_file(;
    #     grid=grid,
    #     filepath=args["forcing_path"],
    #     tracers=tracers,
    # )
    # tbbc = top_bottom_boundary_conditions(;
    #     grid=grid,
    #     bottom_drag_coefficient=0.003,
    # )
    boundary_conditions = NamedTuple()  # map(x -> FieldBoundaryConditions(; x...), tbbc)
    biogeochemistry = nothing
    # atmosphere = nothing
    # downwelling_radiation = Radiation(arch, FT;
    #     ocean_emissivity=0.96,
    #     ocean_albedo=0.1
    # )
    # sea_ice = FreezingLimitedOceanTemperature()
    results_dir = args["results_path"]
    stop_time = 30days

    # simulation = coupled_hydrostatic_simulation(
    #     grid,
    #     buoyancy,
    #     closure,
    #     tracer_advection,
    #     momentum_advection,
    #     tracers,
    #     initial_conditions,
    #     free_surface,
    #     coriolis,
    #     forcing,
    #     boundary_conditions,
    #     atmosphere,
    #     downwelling_radiation,
    #     sea_ice,
    #     biogeochemistry;
    #     results_dir,
    #     stop_time,
    # )
    isdir(results_dir) || mkpath(results_dir)

    println("Start compiling HydrostaticFreeSurfaceModel")
    ocean_model = HydrostaticFreeSurfaceModel(;
        grid,
        buoyancy,
        closure,
        tracer_advection,
        momentum_advection,
        tracers,
        # free_surface,
        coriolis,
        forcing,
        boundary_conditions,
        biogeochemistry,
    )
    println("Done compiling HydrostaticFreeSurfaceModel")
    set!(ocean_model; initial_conditions...)

    Δt = 1second
    ocean_sim = simulation = sim = Simulation(ocean_model; Δt, stop_time)

    # Print a progress message
    progress_message(sim) = @printf("Iteration: %04d, time: %s, Δt: %s, max(|w|) = %.1e ms⁻¹, wall time: %s\n",
                                    iteration(sim), prettytime(sim), prettytime(sim.Δt),
                                    maximum(abs, sim.model.velocities.w), prettytime(sim.run_wall_time))

    add_callback!(simulation, progress_message, IterationInterval(1))
    # simulation.callbacks[:progress] = Callback(progress, TimeInterval(1second))

    # ocean_sim = simulation.model.ocean
    # ocean_model = ocean_sim.model

    prefix = joinpath(results_dir, "snapshots_ocean")
    ocean_sim.output_writers[:ocean] = NetCDFWriter(
        ocean_model,
        (
            T=ocean_model.tracers.T,
            S=ocean_model.tracers.S,
            u=ocean_model.velocities.u,
            v=ocean_model.velocities.v,
        );
        filename="$prefix",
        schedule=TimeInterval(1second),
        overwrite_existing=true,
    )

    # conjure_time_step_wizard!(simulation; cfl=0.3, max_Δt=10seconds, max_change=1.01)
    run!(simulation)
end

# ----------------------------------------------------------
# Run script
# ----------------------------------------------------------
main()

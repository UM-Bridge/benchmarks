import Pkg
tempdir = mktempdir()
Pkg.activate(tempdir)
Pkg.add(["UMBridge"])
using UMBridge

# TO EDIT: Path to TerraDG on your machine, script can be executed from anywhere
# TerraDG_path = "C:/Users/laura/Desktop/work/codes/repositories/TerraDG.jl"
TerraDG_path="/home/dubois/Dokumente/Code/Inversion/TerraDG/TerraDG.jl"


Pkg.develop(path=TerraDG_path) # here an absolute path to the TerraDG installation, you can run the file from anywhere
using TerraDG

const CONFIG_FILE = TerraDG_path * "/src/earthquake.yaml"
const _base_config = TerraDG.Configuration(CONFIG_FILE)
# End time from the request config ("end_time"), default: end_time in earthquake.yaml
get_end_time(config) = Float64(get(config, "end_time", _base_config.end_time))

# Number of pressure sensor output steps up to the requested end time
n_output_steps(config) = floor(Int, (get_end_time(config) - _base_config.pressure_sensors_start) / _base_config.pressure_sensors_step) + 1

function run_simulation(theta, sensor_locations, bathymetry=nothing, end_time=_base_config.end_time)
    println("Julia threads available: ", Threads.nthreads())
    workdir = mktempdir()

    t0 = time()
    print("Reading input...")
    levelset_path = joinpath(workdir, "levelset.csv")
    open(levelset_path, write=true) do f
        write(f, "value\n")
        for val in theta
            write(f, "$(Int(val))\n")
        end
    end
    elapsed = time() - t0
    print("Reading done in ", elapsed, ".\n Start simulation...")

    # Run simulation, with explicit unique paths
    t1 = time()
    output_prefix = joinpath(workdir, "output", "plot")
    println(output_prefix)
    overrides = Dict(
        "level_set_filename" => levelset_path,
        "simulation" => Dict(
            "end_time" => end_time
        ),
        "output" => Dict(
            "pressure_sensors" => Dict(
                "locations" => sensor_locations
            )
        )
    )
    if bathymetry !== nothing
        overrides["bathymetry"] = bathymetry
    end 
    TerraDG.main(
        CONFIG_FILE;
        output_prefix=output_prefix,
        config_overrides=overrides,
    )
    print("Simulation done in ", time() - t1, ".\n Write output...")

    # Read pressure sensor output
    t2 = time()
    output = Float64[]
    open(output_prefix * "_pressure_sensors.csv", read=true) do f
        readline(f) # skip header
        for line in eachline(f)
            parts = split(line, ",")
            push!(output, parse(Float64, parts[4]))
        end
    end
    elapsed = time() - t2
    print("Writing done in ", elapsed, ".\n")

    rm(workdir, recursive=true, force=true) # cleanup

    return output
end


function get_sensor_locations(config)
    raw_locations = config["captors"]
    return [(Float64(l[1]), Float64(l[2])) for l in raw_locations]
end


function get_bathymetry(config)
    if !haskey(config, "bathymetry_file")
        return Dict("type" => "flat")   # default: flat seabed
    end
    file = abspath(TerraDG_path, config["bathymetry_file"])
    isfile(file) || error("Bathymetry file not found: $(file)")
    if endswith(file, ".csv")
        return Dict("type" => "points", "file" => file)
    end
    # yaml file: set its type explicitly, otherwise the "type" from
    # earthquake.yaml takes precedence when the configs are merged
    fromfile = TerraDG.YAML.load_file(file)
    return Dict("type" => get(fromfile, "type", "piecewise_linear"), "file" => file)
end


model = UMBridge.Model(
    name = "forward",
    inputSizes = [_base_config.grid_elements[1]],
    outputSizes = (config) -> [length(get_sensor_locations(config)) * n_output_steps(config)],
    evaluate = (input, config) -> [run_simulation(input[1], get_sensor_locations(config), get_bathymetry(config), get_end_time(config))]
)

UMBridge.serve_models([model], 4242)

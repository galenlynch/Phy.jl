const statement_r = r"^\s*([^=\s]+)\s*=\s*(.*)$"

const NumpyTypes = Dict{String, DataType}(
    "int16" => Int16
)

function spike_time_channels(dirstr::AbstractString)
    times = read_spike_times(dirstr)
    cluster_ids = read_cluster_ids(dirstr)
    cluster_waves = read_cluster_waveform(dirstr)
end

struct PhyParams
    dat_path::String
    n_channels_dat::Int
    dtype::DataType
    offset::Int
    sample_rate::Float64
    hp_filtered::Bool
end

"read params.py file, return PhyParams struct, or missing if failed to parse file"
function read_params(io::IOStream)
    @compat str_els = Vector{String}(undef, 6)

    # Read lines from file, extracting assignment values
    elcnt = 0
    while !eof(io) && elcnt < 6
        tmpstr = readline(io)
        m = match(statement_r, tmpstr)
        if m == nothing # Failed to match regexp
            return nothing
        else
            elcnt += 1
            str_els[elcnt] = String(m.captures[2])
        end
    end

    # Parse values
    dat_path, _ = NPZ.parsestring(str_els[1])
    nchan = parse(Int, str_els[2])
    dstr, _ = NPZ.parsestring(str_els[3])
    dtype = NumpyTypes[dstr]
    offset = parse(Int, str_els[4])
    sample_rate = parse(Float64, str_els[5])
    hp_filtered, _ = NPZ.parsebool(str_els[6])

    return PhyParams(
        String(dat_path),
        nchan,
        dtype,
        offset,
        sample_rate,
        hp_filtered
    )
end

function read_params(dirstr::AbstractString)
    open(joinpath(dirstr, "params.py"), "r") do io
        read_params(io)
    end
end

function read_spike_times(dirstr::AbstractString)
    dropdims(npzread(joinpath(dirstr, "spike_times.npy")), dims = 2)::Vector{UInt64}
end

function read_spike_templates(dirstr::AbstractString)
    dropdims(npzread(joinpath(dirstr, "spike_templates.npy")), dims = 2)::Vector{UInt32}
end

function read_template_features(dirstr::AbstractString)
    npzread(joinpath(dirstr, "template_features.npy"))::Matrix{Float32}
end

function read_template_feature_ind(dirstr::AbstractString)
    npzread(joinpath(dirstr, "template_feature_ind.npy"))::Matrix{UInt32}
end

function read_cluster_ids(dirstr::AbstractString)
    npzread(joinpath(dirstr, "spike_clusters.npy"))::Vector{Int32}
end

function read_cluster_waveforms(dirstr::AbstractString)
    npzread(joinpath(dirstr, "templates.npy"))::Array{Float32, 3}
end

function read_spike_ampl(dirstr::AbstractString)
    dropdims(npzread(joinpath(dirstr, "amplitudes.npy")), dims = 2)::Vector{Float64}
end

function read_cluster_groups(dirstr::AbstractString)
    abspath = joinpath(dirstr, "cluster_groups.tsv")
    CSV.read(abspath, delim = '\t')::DataFrame
end

function read_ch_map(dirstr::AbstractString)
    npzread(joinpath(dirstr, "channel_map.npy"))
end

function read_pc_features(dirstr::AbstractString)
    npzread(joinpath(dirstr, "pc_features.npy"))
end

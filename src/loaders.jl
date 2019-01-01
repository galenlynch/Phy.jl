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

function read_params(dirstr::AbstractString = pwd())
    open(joinpath(dirstr, "params.py"), "r") do io
        read_params(io)
    end
end

"""
    read_spike_times(dirstr::AbstractString = pwd()) -> Vector{UInt64}

Read `spike_times.npy` - `[nSpikes, ]` `Vector{UInt64}` giving the spike time of
each spike in samples. To convert to seconds, divide by sample_rate from
`params.py`.
"""
function read_spike_times(dirstr::AbstractString = pwd())
    dropdims(npzread(joinpath(dirstr, "spike_times.npy")), dims = 2)::Vector{UInt64}
end

function write_spike_times(
    spike_samps::AbstractVector{UInt64}, dirstr::AbstractString = pwd()
)
    npzwrite(joinpath(dirstr, "spike_times.npy"), reshape(spike_samps, :, 1))
end

"""
    read_spike_templates(dirstr::AbstractString = pwd()) -> Vector{UInt32}

Read `spike_templates.npy` - containing `[nSpikes, ]` UInt32 vector specifying
the identity of the template that was used to extract each spike.
"""
function read_spike_templates(dirstr::AbstractString = pwd())
    dropdims(
        npzread(joinpath(dirstr, "spike_templates.npy")), dims = 2
    )::Vector{UInt32}
end

function write_spike_templates(
    spk_templ::AbstractVector{UInt32}, dirstr::AbstractString = pwd()
)
    npzwrite(joinpath(dirstr, "spike_templates.npy"), reshape(spk_templ, :, 1))
end

function read_template_features(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "template_features.npy"))::Matrix{Float32}
end

function write_template_features(
    templ_feat::AbstractMatrix{Float32}, dirstr::AbstractString = pwd()
)
    npzwrite(joinpath(dirstr, "template_features.npy"), templ_feat)
end


function read_template_feature_ind(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "template_feature_ind.npy"))::Matrix{UInt32}
end

cluster_filename(dirstr = pwd()) = joinpath(dirstr, "spike_clusters.npy")
"""
    read_cluster_ids(dirstr::AbstractString = pwd()) -> Vector{Int32}

Read `spike_clusters.npy` - containing [nSpikes, ] `Vector{Int32}` giving the
cluster identity of each spike.

This file is optional and if not provided will
be automatically created the first time you run the template gui, taking the
same values as spike_templates.npy until you do any merging or splitting.
"""
function read_cluster_ids(dirstr::AbstractString = pwd())
    raw_arr = npzread(cluster_filename(dirstr))
    process_cluster_ids(raw_arr)::Vector{Int32}
end

process_cluster_ids(a::Vector{Int32}) = a
process_cluster_ids(a::Vector{UInt32}) = convert(Vector{Int32}, a)
process_cluster_ids(a::Matrix) = process_cluster_ids(dropdims(a, dims = 2))


function write_cluster_ids(
    spk_ids::AbstractVector{Int32}, dirstr::AbstractString = pwd()
)
    npzwrite(cluster_filename(dirstr), reshape(spk_ids, :, 1))
end

"""
    read_cluster_waveforms(dirstr::AbstractString = pwd()) -> Array{Float32, 3}

Reads `templates.npy` - which contains a `Float32` 3d array
`[nTemplates, nTimePoints, nTempChannels]` giving the template shapes on the
channels given in `templates_ind.npy`. For kilosort data, `templates_ind.npy`
is just `0:(n-1)` because the template is defined for all channels.
"""
function read_cluster_waveforms(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "templates.npy"))::Array{Float32, 3}
end

"""
    read_spike_ampl(dirstr::AbstractString = pwd()) -> Vector{Float64}

Read `amplitudes.npy` - a `[nSpikes, ]` `Vector{Float32}` with the amplitude
scaling factor that was applied to the template when extracting that spike.
"""
function read_spike_ampl(dirstr::AbstractString = pwd())
    dropdims(npzread(joinpath(dirstr, "amplitudes.npy")), dims = 2)::Vector{Float64}
end

function write_spike_ampl(ampl::AbstractVector{Float64}, dirstr::AbstractString = pwd())
    npzwrite(joinpath(dirstr, "amplitudes.npy"), reshape(ampl, :, 1))
end

function read_cluster_groups(dirstr::AbstractString = pwd())
    abspath = joinpath(dirstr, "cluster_group.tsv")
    CSV.read(abspath, delim = '\t')::DataFrame
end

function read_ch_map(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "channel_map.npy"))
end

function read_pc_features(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "pc_features.npy"))
end

function write_pc_features(pc_feat, dirstr::AbstractString = pwd())
    npzwrite(joinpath(dirstr, "pc_features.npy"), pc_feat)
end

"""
    whitening_mat(dirstr::AbstractString = pwd()) -> Matrix{Float32}

Reads `whitening_mat.npy` - which contains matrix `[nChannels, nChannels]`
whitening matrix applied to the data during automatic spike sorting.
"""
function read_whitening_mat(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "whitening_mat.npy"))::Matrix{Float32}
end

"""
    whitening_mat_inv(dirstr::AbstractString = pwd()) -> Matrix{Float32}

Reads `whitening_mat_inv.npy` - which contains matrix `[nChannels, nChannels]`
that is inverse of the whitening matrix applied during spike sorting.
"""
function read_whitening_mat_inv(dirstr::AbstractString = pwd())
    npzread(joinpath(dirstr, "whitening_mat_inv.npy"))::Matrix{Float32}
end

__precompile__()
module Phy

using NPZ, CSV, Missings, DataFrames, GLUtilities

export
    # Types
    PhyParams,

    # Functions
    cluster_ids_all_levels,
    cluster_times_by_level,
    get_sp_time_best_ampl_by_level,
    read_params,
    read_cluster_ids,
    read_cluster_waveforms,
    read_spike_ampl,
    read_spiketimes,
    read_cluster_groups,
    spike_time_channels

include("loaders.jl")
include("munging.jl")

# Precompilation
precompile(get_sp_time_best_ampl_by_level, (String,))
precompile(read_cluster_groups, (String,))
precompile(read_cluster_ids, (String,))
precompile(read_spiketimes, (String,))
precompile(read_spike_ampl, (String,))
precompile(read_cluster_waveforms, (String,))
precompile(read_params, (String,))
precompile(
    get_sp_time_best_ampl_by_level,
    (DataFrame, Vector{Int32}, Vector{UInt64}, Vector{Float64}, Array{Float32, 3}, Float64)
)
end # module

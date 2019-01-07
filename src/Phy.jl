__precompile__()
module Phy

using Compat, NPZ, CSV, Missings, DataFrames, GLUtilities

@static if VERSION >= v"0.7.0-DEV.2575"
else
    dropdims(
        X;
        dims = throw(
            UndefKeywordError("dropdims: keyword argument dims not assigned")
        )
    ) = squeeze(X, dims)
end

export
    # Types
    PhyParams,
    SpikeSet,

    # Functions
    all_templ_max_ampl_ch,
    cluster_ids_all_levels,
    cluster_times_by_level,
    get_sp_time_best_ampl_by_level,
    overlap_filter!,
    read_params,
    read_pc_features,
    read_cluster_ids,
    read_cluster_groups,
    read_cluster_waveforms,
    read_spike_ampl,
    read_spike_times,
    read_spike_templates,
    read_template_features,
    read_template_feature_ind,
    read_whitening_mat,
    read_whitening_mat_inv,
    read_ch_map,
    joined_templates_npy_files,
    join_overlapping_templs,
    join_overlapping_templs!,
    join_overlapping_templs_dir!,
    remove_regions!,
    spike_setdiff!,
    spike_setdiff_dir!,
    spike_time_channels,
    templ_prewhite,
    total_spike_amplitudes

include("loaders.jl")
include("util.jl")
include("munging.jl")

# Precompilation
precompile(get_sp_time_best_ampl_by_level, (String,))
precompile(read_cluster_groups, (String,))
precompile(read_cluster_ids, (String,))
precompile(read_spike_times, (String,))
precompile(read_spike_ampl, (String,))
precompile(read_cluster_waveforms, (String,))
precompile(read_params, (String,))
precompile(
    get_sp_time_best_ampl_by_level,
    (DataFrame, Vector{Int32}, Vector{UInt64}, Vector{Float64}, Array{Float32, 3}, Float64)
)
end # module

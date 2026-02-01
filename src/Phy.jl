module Phy

using CSV: CSV
using DataFrames: DataFrames, DataFrame, disallowmissing
using GLEphys: GLEphys, SpikeSet
using SignalIndices: absdiff, div_type, n_ndx, ndx_offset, ndx_to_t
using NPZ: NPZ, npzread, npzwrite

export
    # Types
    PhyParams,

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

end # module

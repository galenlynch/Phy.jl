function get_sp_time_best_ampl_by_level(searchdir::AbstractString)
    cluster_groups = read_cluster_groups(searchdir)
    sp_ids = read_cluster_ids(searchdir)
    sp_times = read_spiketimes(searchdir)
    sp_ampls = read_spike_ampl(searchdir)
    wavs = read_cluster_waveforms(searchdir)
    params = read_params(searchdir)
    if params == nothing
        return nothing
    else
        return get_sp_time_best_ampl_by_level(
            cluster_groups, sp_ids, sp_times, sp_ampls, wavs, params.sample_rate
        )
    end
end

function get_sp_time_best_ampl_by_level(
    cluster_groups::DataFrame,
    sp_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector{<:Integer},
    sp_ampl::AbstractVector{<:Number},
    wavs::AbstractArray{<:Number, 3},
    sample_rate::Number
)
    best_ampl, best_ampl_chan = all_templ_max_ampl_ch(wavs)
    good_ids = cluster_ids_by_level(cluster_groups, "good")
    mua_ids = cluster_ids_by_level(cluster_groups, "mua")
    good_times, good_ampls = get_sp_time_ampl_group(
        good_ids, sp_ids, sp_times, sp_ampl, best_ampl[good_ids], sample_rate
    )
    mua_times, mua_ampls = get_sp_time_ampl_group(
        mua_ids, sp_ids, sp_times, sp_ampl, best_ampl[mua_ids], sample_rate
    )
    good_best_channel = best_ampl_chan[good_ids]
    mua_best_channel = best_ampl_chan[mua_ids]
    return good_ids, good_best_channel, good_times, good_ampls,
    mua_ids, mua_best_channel, mua_times, mua_ampls
end

function get_sp_time_ampl_group(
    target_ids::AbstractVector,
    sp_ids::AbstractVector,
    sp_times::AbstractVector,
    sp_ampl::AbstractVector{A},
    cluster_ampl::AbstractVector{B},
    sample_rate::T
) where {A<:Number, B<:Number, T<:Number}
    S = div_type(T)
    nid = length(target_ids)
    @compat times = Vector{Vector{S}}(undef, nid)
    @compat ampls = Vector{Vector{promote_type(A, B)}}(undef, nid)
    for (i, id) in enumerate(target_ids)
        times[i], ampls[i] = sp_time_ampl(
            id, sp_ids, sp_times, sp_ampl, cluster_ampl[i], sample_rate
        )
    end
    times, ampls
end

function sp_time_ampl(
    target_id::Integer,
    sp_ids::AbstractVector,
    sp_times::AbstractVector,
    sp_ampl::AbstractVector,
    cluster_ampl::Number,
    sample_rate::Number
)
    mask = sp_ids .== target_id
    times = sp_times[mask] / sample_rate
    ampls = sp_ampl[mask] * cluster_ampl
    times, ampls
end

function cluster_time_ampl(
    target::Integer,
    sp_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector{<:Integer},
    sp_ampl::AbstractVector{<:Number},
    sample_rate::Number
)
    bm = sp_ids .= target
    times = st[bm] ./ sr
    ampls = sp_ampl[bm]
    times, ampls
end

function cluster_ids_all_levels(df::DataFrame)
    good_ids = cluster_ids_by_level(df, "good")
    mua_ids = cluster_ids_by_level(df, "mua")
    noise_ids = cluster_ids_by_level(df, "noise")
    good_ids, mua_ids, noise_ids
end

function cluster_ids_by_level(df::DataFrame, level::String = "good")
    disallowmissing(df[:cluster_id][df[:group] .== level])::Vector{Int}
end

function all_templ_max_ampl_ch(templates::AbstractArray{T, 3}) where T
    nt = size(templates, 1)
    @compat ampls = Vector{T}(undef, nt)
    @compat chs = Vector{Int}(undef, nt)
    for tno = 1:nt
        a, c = templ_max_ampl_ch(view(templates, tno, :, :))
        ampls[tno], chs[tno] = a, c
    end
    ampls, chs
end

function templ_max_ampl_ch(template::AbstractMatrix)
    ampls = Compat.maximum(template, dims = 1) -
        Compat.minimum(template, dims = 1) # ampl for each channel
    max_ch = argmax(dropdims(ampls, dims = 1))
    ampls[max_ch], max_ch # best amplitude, and corresponding channel
end

function get_sp_time_best_ampl_by_level(readdir::AbstractString)
    cluster_groups = read_cluster_groups(readdir)
    sp_ids = read_cluster_ids(readdir)
    sp_times = read_spiketimes(readdir)
    sp_ampls = read_spike_ampl(readdir)
    wavs = read_cluster_waveforms(readdir)
    params = read_params(readdir)
    get_sp_time_best_ampl_by_level(
        cluster_groups, sp_ids, sp_times, sp_ampls, wavs, params.sample_rate
    )
end

function get_sp_time_best_ampl_by_level(
    cluster_groups::DataFrame,
    sp_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector{<:Integer},
    sp_ampl::AbstractVector{<:Number},
    wavs::AbstractArray{<:Number, 3},
    sample_rate::Number
)
    best_ampl, best_ampl_chan = best_cluster_amplitudes(cluster_amplitudes(wavs))
    good_ids = cluster_ids_by_level(cluster_groups, "good")
    good_jl_idx = good_ids + 1
    mua_ids = cluster_ids_by_level(cluster_groups, "mua")
    mua_jl_idx = mua_ids + 1
    good_times, good_ampls = get_sp_time_ampl_group(
        good_ids, sp_ids, sp_times, sp_ampl, best_ampl[good_jl_idx], sample_rate
    )
    mua_times, mua_ampls = get_sp_time_ampl_group(
        mua_ids, sp_ids, sp_times, sp_ampl, best_ampl[mua_jl_idx], sample_rate
    )
    good_best_channel = best_ampl_chan[good_jl_idx]
    mua_best_channel = best_ampl_chan[mua_jl_idx]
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
    times = Vector{Vector{S}}(nid)
    ampls = Vector{Vector{promote_type(A, B)}}(nid)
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

function cluster_amplitudes(templates::AbstractArray{T, 3}) where T<:Number
    nclust, ntime, nchan = size(templates)
    ampls = Array{T, 2}(nclust, nchan)
    @inbounds for clustno = 1:nclust
        for channo = 1:nchan
            thismax = typemin(T)
            thismin = typemax(T)
            for timeno = 1:ntime
                el = templates[clustno, timeno, channo]
                thismax = max(thismax, el)
                thismin = min(thismin, el)
            end
            ampls[clustno, channo] = thismax - thismin
        end
    end
    ampls
end

function best_cluster_amplitudes(all_ampls::AbstractArray{T, 2}) where T
    nclust, nchan = size(all_ampls)
    nchan > 0 || throw(ArgumentError("need at least one channel"))
    best_idx = Vector{Int}(nclust)
    best_ampl = Vector{T}(nclust)
    @inbounds for clustno = 1:nclust
        thismax = all_ampls[clustno, 1]
        idxmax = 1
        for channo = 2:nchan
            el = all_ampls[clustno, channo]
            if el > thismax
                thismax = el
                idxmax = channo
            end
        end
        best_ampl[clustno] = thismax
        best_idx[clustno] = idxmax
    end
    best_ampl, best_idx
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
    disallowmissing(df[:cluster_id][df[:group] .== level])
end

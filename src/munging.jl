function get_sp_time_best_ampl_by_level(searchdir::AbstractString)
    cluster_groups = read_cluster_groups(searchdir)
    sp_templ_ids = read_spike_templates(searchdir)
    cluster_ids = read_cluster_ids(searchdir)
    sp_times = read_spike_times(searchdir)
    sp_ampls = read_spike_ampl(searchdir)
    wavs = read_cluster_waveforms(searchdir)
    params = read_params(searchdir)
    if params == nothing
        return nothing
    else
        return get_sp_time_best_ampl_by_level(
            cluster_groups,
            cluster_ids,
            sp_templ_ids,
            sp_times,
            sp_ampls,
            wavs,
            params.sample_rate
        )
    end
end

struct SpikeSet
    id::Int
    times::Vector{Float64}
    amplitudes::Vector{Float64}
    spike_channel::Int
end

function get_sp_time_best_ampl_by_level(
    cluster_groups::DataFrame,
    cluster_ids::AbstractVector{<:Integer},
    sp_templ_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector{<:Integer},
    sp_ampl::AbstractVector{<:Number},
    wavs::AbstractArray{<:Number, 3},
    sample_rate::Number
)
    best_ampl, best_ampl_chan = all_templ_max_ampl_ch(wavs)
    good_ids = cluster_ids_by_level(cluster_groups, "good")
    mua_ids = cluster_ids_by_level(cluster_groups, "mua")
    good_spikesets = get_sp_time_ampl_chan_group(
        good_ids,
        cluster_ids,
        sp_templ_ids,
        sp_times,
        sp_ampl,
        best_ampl,
        best_ampl_chan,
        sample_rate
    )
    mua_spikesets = get_sp_time_ampl_chan_group(
        mua_ids,
        cluster_ids,
        sp_templ_ids,
        sp_times,
        sp_ampl,
        best_ampl,
        best_ampl_chan,
        sample_rate
    )
    return good_spikesets, mua_spikesets
end

function get_sp_time_ampl_chan_group(
    target_ids::AbstractVector,
    cluster_ids::AbstractVector,
    sp_templ_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector,
    sp_ampl::AbstractVector{A},
    templ_best_ampl::AbstractVector{B},
    templ_best_chan::AbstractVector{C},
    sample_rate::T
) where {A<:Number, B<:Number, C<:Number, T<:Number}
    S = div_type(T)
    nid = length(target_ids)
    @compat spikesets = Vector{SpikeSet}(undef, nid)
    for (i, id) in enumerate(target_ids)
        spikesets[i] = sp_time_ampl_chan_cluster(
            id,
            cluster_ids,
            sp_templ_ids,
            sp_times,
            sp_ampl,
            templ_best_ampl,
            templ_best_chan,
            sample_rate
        )
    end
    spikesets
end

function sp_time_ampl_chan_cluster(
    target_id::Integer,
    cluster_ids::AbstractVector,
    sp_templ_ids::AbstractVector{<:Integer},
    sp_times::AbstractVector{R},
    sp_ampl::AbstractVector{S},
    templ_best_ampl::AbstractVector{T},
    templ_best_chan::AbstractVector,
    sample_rate::Q,
    channel_disagreement = :mode
) where {Q, R, S, T}
    nsp = Compat.mapreduce(Compat.isequal(target_id), +, cluster_ids; init = 0)
    @compat times = Vector{div_type(Q, R)}(undef, nsp)
    @compat ampls = Vector{promote_type(S, T)}(undef, nsp)
    best_chans = Dict{Int, Int}()
    out_idx = 1
    for (i, idno) in enumerate(cluster_ids)
        if idno == target_id
            times[out_idx] = sp_times[i] / sample_rate
            ampls[out_idx], this_best_chan = sp_ampl_chan(
                i, sp_templ_ids, sp_ampl, templ_best_ampl, templ_best_chan
            )
            best_chans[this_best_chan] = get(best_chans, this_best_chan, 0) + 1
            out_idx += 1
        end
    end
    n_best_chan = length(best_chans)
    n_best_chan == 0 && error("Did not find target id")
    if channel_disagreement == :error
        n_best_chan > 1 && error("Could not find a best channel")
        best_chan_out = keys(best_chans)[1]
    elseif channel_disagreement == :mode
        kvs = collect(pairs(best_chans))
        mode_idx = argmax([v for (_, v) in kvs])
        best_chan_out = kvs[mode_idx][1]
    else
        error("Invalid channel_disagreement flag")
    end
    SpikeSet(target_id, times, ampls, best_chan_out)
end

function sp_ampl_chan(
    sp_idx::Integer,
    sp_templ_ids::AbstractVector{<:Integer},
    sp_ampl::AbstractVector{<:Real},
    templ_best_ampl::AbstractVector{<:Real},
    templ_best_chan::AbstractVector{<:Integer}
)
    templ_idx = sp_templ_ids[sp_idx] + 1
    ampl = templ_best_ampl[templ_idx] * sp_ampl[sp_idx]
    ampl, templ_best_chan[templ_idx]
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

function templ_prewhite(
    templates::AbstractArray{<:Any, 3}, white_inv::AbstractMatrix
)
    orig_templates = similar(templates)
    n_templ, n_basis, n_ch = size(templates)
    for t_no = 1:n_templ
        for b_no = 1:n_basis
            orig_templates[t_no, b_no, :] = white_inv * templates[t_no, b_no, :]
        end
    end
    orig_templates
end

function remove_regions(
    regions::AbstractVector{<:NTuple{2, <:Number}},
    dirstr::AbstractString = pwd();
    outfile = joinpath(dirstr, "spike_clusters.npy"),
    force::Bool = false,
    chan_list::Union{BitSet, Nothing} = nothing
)
    isdir(dirstr) || throw(ArgumentError("$dirstr is not an accessible directory"))
    if ! force && isfile(outfile)
        throw(ArgumentError("File $outfile exists. Specify force = true to overwrite"))
    end
    params = read_params(dirstr)
    spk_tmpl_ndx = read_spike_templates(dirstr)
    spk_samples = read_spike_times(dirstr)
    spk_times = ndx_to_t.(spk_samples, params.sample_rate)
    tmpl_wavs = read_cluster_waveforms(dirstr)
    _, ch = all_templ_max_ampl_ch(tmpl_wavs)
    spk_ids = remove_regions(regions, spk_tmpl_ndx, spk_times, ch, chan_list)
    npzwrite(outfile, spk_ids)
end

function remove_regions(
    regions,
    spk_tmpl_ndx,
    spk_times,
    ch,
    chan_list::Union{BitSet, Nothing} = nothing
)
    exclude_chans = chan_list == nothing ? BitSet(ch) : chan_list
    nspk = length(spk_times)
    rm_ndxs = Vector{Int}(undef, nspk)
    rm_no = 0
    last_ndx = 0
    for (reg_b, reg_e) in regions
        ndx_b = searchsortedfirst(view(spk_times, last_ndx + 1:nspk), reg_b) + last_ndx
        ndx_e = searchsortedlast(view(spk_times, ndx_b:nspk), reg_e) + ndx_b - 1
        last_ndx = ndx_e
        for spk_no = ndx_b:ndx_e
            if ch[spk_tmpl_ndx[spk_no] + 1] in exclude_chans
                rm_no += 1
                rm_ndxs[rm_no] = spk_no
            end
        end
    end
    resize!(rm_ndxs, rm_no)
    tmpls_removed = unique(spk_tmpl_ndx[rm_ndxs])
    last_used_tmpl_no = maximum(spk_tmpl_ndx)
    tmpl_new_ndx_map = Dict(
        (o => last_used_tmpl_no + UInt32(i) for (i, o) in enumerate(tmpls_removed))
    )
    spk_ids = convert(Vector{Int32}, spk_tmpl_ndx)
    for i in rm_ndxs
        spk_ids[i] = tmpl_new_ndx_map[spk_ids[i]]
    end
    spk_ids
end

function joined_templates_npy_files(
    outdir::AbstractString,
    args...
)
    owndir = !isdir(outdir)
    owndir && mkdir(outdir)
    try
        (
            exp_amp,
            exp_pc_feat,
            exp_spk_samp,
            exp_spk_tmpl,
            exp_tmpl_feat,
            exp_spk_ids
        ) = joined_templates_npy_files(args...)
        npzwrite(joinpath(outdir, "amplitudes.npy"), reshape(exp_amp, :, 1))
        npzwrite(joinpath(outdir, "pc_features.npy"), exp_pc_feat)
        npzwrite(joinpath(outdir, "spike_times.npy"), reshape(exp_spk_samp, :, 1))
        npzwrite(joinpath(outdir, "spike_templates.npy"), reshape(exp_spk_tmpl, :, 1))
        npzwrite(joinpath(outdir, "template_features.npy"), exp_tmpl_feat)
        npzwrite(joinpath(outdir, "spike_clusters.npy"), exp_spk_ids)
    catch
        owndir && rm(outdir, recursive = true)
        rethrow()
    end
    nothing
end

function joined_templates_npy_files(
    dirstr::AbstractString,
    split_id::Integer,
    recipient_ids,
    overlap_samples = 61
)
    # The following files will need to be changed
    # amplitudes.npy
    # pc_features.npy
    # spike_times.npy
    # spike_templates.npy
    # template_features.npy
    # spike_clusters.npy
    amp = read_spike_ampl(dirstr)
    pc_feat = read_pc_features(dirstr)
    spk_samp = read_spike_times(dirstr) # dim dropped
    spk_tmpl = read_spike_templates(dirstr) # dim dropped
    tmpl_feat = read_template_features(dirstr)
    spk_ids = read_cluster_ids(dirstr)
    joined_templates_npy_files(
        split_id,
        recipient_ids,
        amp,
        pc_feat,
        spk_samp,
        spk_tmpl,
        tmpl_feat,
        spk_ids,
        overlap_samples
    )
end

function joined_templates_npy_files(
    split_id,
    recipient_ids,
    amp,
    pc_feat,
    spk_samp,
    spk_tmpl,
    tmpl_feat,
    spk_ids,
    overlap_samples
)
    offset = maximum(spk_ids) + 1
    spk_ids, new_spks = split_joined_templates!(
        spk_ids, spk_samp, split_id, recipient_ids, offset, overlap_samples
    )
    n_spk = length(spk_ids)
    n_new = length(new_spks)
    n_total = n_spk + n_new
    exp_spk_ids = copy_expand(spk_ids, new_spks, n_new, n_total)
    for i in 1:n_new
        exp_spk_ids[new_spks[i][1] + i] = new_spks[i][2]
    end
    exp_amp = copy_expand(amp, new_spks, n_new, n_total)
    exp_pc_feat = copy_expand(pc_feat, new_spks, n_new, n_total)
    exp_spk_samp = copy_expand(spk_samp, new_spks, n_new, n_total)
    exp_spk_tmpl = copy_expand(spk_tmpl, new_spks, n_new, n_total)
    exp_tmpl_feat = copy_expand(tmpl_feat, new_spks, n_new, n_total)
    return (
        exp_amp,
        exp_pc_feat,
        exp_spk_samp,
        exp_spk_tmpl,
        exp_tmpl_feat,
        exp_spk_ids
    )
end

function copy_expand(
    old::AbstractVector,
    newspk::AbstractVector{<:NTuple{2, <:Integer}},
    n_new,
    n_total
)
    new = similar(old, (n_total,))
    new_pos = 1
    old_pos = 1
    for i = 1:n_new
        n_copy = n_ndx(old_pos, newspk[i][1])
        copyto!(new, new_pos, old, old_pos, n_copy)
        old_pos = newspk[i][1] + 1
        new_end_i = ndx_offset(new_pos, n_copy)
        new[new_end_i + 1] = new[new_end_i]
        new_pos = new_end_i + 2
    end
    copyto!(new, new_pos, old, old_pos, n_ndx(new_pos, n_total))
    new
end

function copy_expand(
    old::AbstractMatrix,
    newspk::AbstractVector{<:NTuple{2, <:Integer}},
    n_new,
    n_total
)
    n_col = size(old, 2)
    new = similar(old, (n_total, n_col))
    new_pos = 1
    old_pos = 1
    for i = 1:n_new
        n_copy = n_ndx(old_pos, newspk[i][1])
        new[new_pos:ndx_offset(new_pos, n_copy), :] =
            old[old_pos:ndx_offset(old_pos, n_copy), :]
        old_pos = newspk[i][1] + 1
        new_end_i = ndx_offset(new_pos, n_copy)
        new[new_end_i + 1, :] = new[new_end_i, :]
        new_pos = new_end_i + 2
    end
    new[new_pos:n_total, :] = old[old_pos:end, :]
    new
end

function copy_expand(
    old::AbstractArray{<:Any, 3},
    newspk::AbstractVector{<:NTuple{2, <:Integer}},
    n_new,
    n_total
)
    # Change first dim to n_total
    dims = size(old)
    dims = collect(dims)
    dims[1] = n_total
    dims = tuple(dims...)

    new = similar(old, dims)
    new_pos = 1
    old_pos = 1
    for i = 1:n_new
        n_copy = n_ndx(old_pos, newspk[i][1])
        new[new_pos:ndx_offset(new_pos, n_copy), :, :] =
            old[old_pos:ndx_offset(old_pos, n_copy), :, :]
        old_pos = newspk[i][1] + 1
        new_end_i = ndx_offset(new_pos, n_copy)
        new[new_end_i + 1, :, :] = new[new_end_i, :, :]
        new_pos = new_end_i + 2
    end
    new[new_pos:n_total, :, :] = old[old_pos:end, :, :]
    new
end

function split_joined_templates!(
    spk_ids, spk_samples, split_id, recipient_ids, id_offset, overlap_samples
)
    nspk = length(spk_ids)
    nrecipient = length(recipient_ids)
    new_ids = id_offset .+ (1:(nrecipient + 1))
    new_spks = Vector{NTuple{2, Int}}(undef, nspk * (nrecipient - 1)) # Old index, new id
    new_spk_no = 0
    collisions = BitSet()
    sizehint!(collisions, nrecipient)
    for (i, id) in enumerate(spk_ids)
        empty!(collisions)
        if id == split_id
            j = i - 1
            while j > 0 && spk_samples[i] - spk_samples[j] <= overlap_samples
                add_collisions!(collisions, spk_ids[j], recipient_ids, nrecipient)
                j -= 1
            end
            j = i + 1
            while j < nspk && spk_samples[j] - spk_samples[i] <= overlap_samples
                add_collisions!(collisions, spk_ids[j], recipient_ids, nrecipient)
                j += 1
            end
            ok_ids = setdiff(1:nrecipient, collisions)
            nok = length(ok_ids)
            if nok > 0
                # Change the existing spike to the first new cluster id
                spk_ids[i] = new_ids[ok_ids[1]]
                for extra_spk_no = 2:nok
                    # Need to make new spikes for subsequent cluster ids
                    new_spk_no += 1
                    new_spks[new_spk_no] = (i, new_ids[ok_ids[extra_spk_no]])
                end
            end
        end
    end
    resize!(new_spks, new_spk_no)
    spk_ids, new_spks
end

function split_joined_templates(spk_ids, args...)
    split_joined_templates!(copy(spk_ids), args...)
end

function add_collisions!(collisions, this_id, recipient_ids, n_recipient)
    for i in 1:n_recipient
        if this_id == recipient_ids[i]
            push!(collisions, i)
        end
    end
    collisions
end

function find_overlap_templ(
    dirstr::AbstractString,
    clusterids::BitSet;
    outfile = joinpath(dirstr, "spike_clusters.npy"),
    force::Bool = false,
    backup::Bool = true,
    samps_to_overlap = 41
)
   isdir(dirstr) || throw(ArgumentError("$dirstr is not an accessible directory"))
    if ! force && isfile(outfile)
        throw(ArgumentError("File $outfile exists. Specify force = true to overwrite"))
    end
    params = read_params(dirstr)
    spk_tmpl_ndx = read_spike_templates(dirstr)
    spk_samples = read_spike_times(dirstr)

end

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
    spk_ids::AbstractVector{T},
    spk_samples,
    split_id,
    overlapping_ids,
    id_offset,
    overlap_samples
) where T<:Integer
    nspk = length(spk_ids)
    n_overlap = length(overlapping_ids)

    new_id_occluded = id_offset
    new_ids = Dict(
        (old => id_offset + i for (i, old) in enumerate(overlapping_ids))
    )

    # Old index, new id
    new_spks = Vector{NTuple{2, Int}}(undef, nspk * (n_overlap - 1))
    new_spk_no = 0
    collisions = Set{Tuple{Int, T}}()
    sizehint!(collisions, n_overlap)

    for (i, id) in enumerate(spk_ids)
        if id == split_id
            empty!(collisions)

            detect_collisions!(
                collisions,
                spk_samples,
                spk_ids,
                overlapping_ids,
                i,
                overlap_samples,
                n_overlap,
                nspk
            )

            coll_ids = map(t -> t[2], collect(collisions))
            ok_ids = setdiff(overlapping_ids, coll_ids)
            nok = length(ok_ids)
            if nok > 0
                # Change the existing spike to the first new cluster id
                spk_ids[i] = new_ids[ok_ids[1]]
                for extra_spk_no = 2:nok
                    # Need to make new spikes for subsequent cluster ids
                    new_spk_no += 1
                    new_spks[new_spk_no] = (i, new_ids[ok_ids[extra_spk_no]])
                end
            else
                spk_ids[i] = new_id_occluded
            end
        end
    end
    resize!(new_spks, new_spk_no)

    spk_ids, new_spks
end

function split_joined_templates(spk_ids, args...)
    split_joined_templates!(copy(spk_ids), args...)
end

function detect_collisions!(
    collisions::Set,
    spk_samples::AbstractVector{<:Integer},
    spk_ids::AbstractVector{<:Integer},
    overlapping_ids::AbstractVector{<:Integer},
    start_search_ndx::Integer,
    overlap_samples::Integer,
    n_overlap::Integer,
    last_ndx::Integer,
    first_ndx::Integer = 1
)
    # Check current spike
    add_collisions!(
        collisions,
        spk_ids[start_search_ndx],
        start_search_ndx,
        overlapping_ids,
        n_overlap
    )

    # Check preceding spikes
    j = start_search_ndx - 1
    while (
        j >= first_ndx &&
        spk_samples[start_search_ndx] - spk_samples[j] <= overlap_samples
    )
        add_collisions!(collisions, spk_ids[j], j, overlapping_ids, n_overlap)
        j -= 1
    end

    # Check succeeding spikes
    j = start_search_ndx + 1
    while (
        j <= last_ndx &&
        spk_samples[j] - spk_samples[start_search_ndx] <= overlap_samples
    )
        add_collisions!(collisions, spk_ids[j], j, overlapping_ids, n_overlap)
        j += 1
    end

    # Return the last spike within ov range
    j - 1
end

function add_collisions!(collisions, this_id, pos, overlapping_ids, n_overlap)
    for i in 1:n_overlap
        if this_id == overlapping_ids[i]
            push!(collisions, (pos, this_id))
        end
    end
    collisions
end

function join_overlapping_templs!(
    spk_ids::AbstractVector{T},
    spk_samples,
    overlap_ids,
    id_offset,
    preference_list = overlap_ids,
    overlap_samples = 61
) where T
    n_spk = length(spk_ids)
    n_overlap = length(overlap_ids)
    new_id_merged = id_offset
    new_ids_spilled = Dict(
        (old => id_offset + i for (i, old) in enumerate(overlap_ids))
    )
    preference_lookup = Dict((id => i for (i, id) in enumerate(preference_list)))
    collisions = Set{Tuple{Int, T}}()
    sizehint!(collisions, n_overlap)

    # Use a while loop to skip over processed spikes
    i = 1
    last_processed = 1
    while i <= n_spk
        if spk_ids[i] in overlap_ids
            empty!(collisions)
            # Find collisions, and skip over spikes that collided
            last_processed = detect_collisions!(
                collisions,
                spk_samples,
                spk_ids,
                overlap_ids,
                i,
                overlap_samples,
                n_overlap,
                n_spk,
                last_processed
            )
            i = last_processed + 1
            n_collide = length(collisions)
            if n_collide > 0
                sorted_collisions = sort!(
                    collect(collisions),
                    by = (t -> preference_lookup[t[2]])
                )

                # Assign "sorted" output ID to the best spike
                best_ndx = sorted_collisions[1][1]
                spk_ids[best_ndx] = new_id_merged

                # Assign spill-over ids to the other spikes
                for j in 2:n_collide
                    (other_ndx, other_id) = sorted_collisions[j]
                    spk_ids[other_ndx] = new_ids_spilled[other_id]
                end
            end
        else
            i += 1
        end
    end
    spk_ids
end

function spike_setdiff!(
    spk_ids::AbstractVector{T},
    spk_samples,
    target_id,
    overlap_ids,
    id_offset,
    overlap_samples = 61
) where T
    n_spk = length(spk_ids)
    n_overlap = length(overlap_ids)
    new_id_diff = id_offset
    new_id_collided = id_offset + 1
    collisions = Set{Tuple{Int, T}}()
    sizehint!(collisions, n_overlap)

    for (i, id) in enumerate(spk_ids)
        if id == target_id
            empty!(collisions)
            # Find collisions, and skip over spikes that collided
            detect_collisions!(
                collisions,
                spk_samples,
                spk_ids,
                overlap_ids,
                i,
                overlap_samples,
                n_overlap,
                n_spk,
            )
            spk_ids[i] = ifelse(isempty(collisions), new_id_diff, new_id_collided)
        end
    end
    spk_ids
end

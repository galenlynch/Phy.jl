function remove_regions!(
    regions::AbstractVector{<:NTuple{2, <:Number}},
    dirstr::AbstractString = pwd();
    outfile = joinpath(dirstr, "spike_clusters.npy"),
    chan_list::Union{BitSet, Nothing} = nothing
)
    isdir(dirstr) || throw(ArgumentError("$dirstr is not an accessible directory"))
    params = read_params(dirstr)
    spk_tmpl_ndx = read_spike_templates(dirstr)
    if isfile(outfile)
        spk_ids = read_cluster_ids(dirstr)
    else
        spk_ids = spk_tmpl_ndx
    end
    spk_samples = read_spike_times(dirstr)
    spk_times = ndx_to_t.(spk_samples, params.sample_rate)
    tmpl_wavs = read_cluster_waveforms(dirstr)
    _, ch = all_templ_max_ampl_ch(tmpl_wavs)
    remove_regions!(spk_ids, regions, spk_tmpl_ndx, spk_times, ch, chan_list)
    npzwrite(outfile, spk_ids)
end


function remove_regions!(
    spk_ids,
    regions,
    spk_tmpl_ndx,
    spk_times,
    ch,
    chan_list::Union{BitSet, Nothing} = nothing
)
    exclude_chans = chan_list == nothing ? BitSet(ch) : chan_list
    nspk = length(spk_times)

    # Find spikes to be removed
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

    spk_ids_removed = sort!(unique(spk_ids[rm_ndxs]))
    last_used_spk_id = maximum(spk_ids)

    tmpl_new_ndx_map = Dict(
        (o => last_used_spk_id + UInt32(i) for (i, o) in enumerate(spk_ids_removed))
    )
    for i in rm_ndxs
        spk_ids[i] = tmpl_new_ndx_map[spk_ids[i]]
    end
    spk_ids
end

"""
"""
function joined_templates_npy_files(
    split_id::Integer,
    recipient_ids::AbstractVector{<:Integer},
    outdir::AbstractString = pwd();
    overlap_samples = 61
)
    # The following files will need to be changed
    # amplitudes.npy
    # pc_features.npy
    # spike_times.npy
    # spike_templates.npy
    # template_features.npy
    # spike_clusters.npy

    owndir = !isdir(outdir)
    owndir && mkdir(outdir)
    try
        amp = read_spike_ampl(outdir)
        pc_feat = read_pc_features(outdir)
        spk_samp = read_spike_times(outdir) # dim dropped
        spk_tmpl = read_spike_templates(outdir) # dim dropped
        tmpl_feat = read_template_features(outdir)
        spk_ids = read_cluster_ids(outdir)
        (
            exp_amp,
            exp_pc_feat,
            exp_spk_samp,
            exp_spk_tmpl,
            exp_tmpl_feat,
            exp_spk_ids
        ) = joined_templates_npy_files(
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
        write_spike_ampl(exp_amp, outdir)
        write_pc_features(exp_pc_feat, outdir)
        write_spike_times(exp_spk_samp, outdir)
        write_spike_templates(exp_spk_tmpl, outdir)
        write_template_features(exp_tmpl_feat, outdir)
        write_cluster_ids(exp_spk_ids, outdir)
    catch
        owndir && rm(outdir, recursive = true)
        rethrow()
    end
    nothing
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
    spk_ids, new_spks = split_joined_templates!(
        spk_ids,
        spk_samp,
        split_id,
        recipient_ids;
        overlap_samples = overlap_samples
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

"First new ID is occluded, then next set is for each overlapping ID"
function split_joined_templates!(
    spk_ids::AbstractVector{T},
    spk_samples,
    split_id,
    overlapping_ids;
    overlap_samples = 61,
    id_offset = maximum(spk_ids) + 1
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

function split_joined_templates(spk_ids, args...; kwargs...)
    split_joined_templates!(copy(spk_ids), args...; kwargs...)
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

function join_overlapping_templs_dir!(overlap_ids, dirstr = pwd(); kwargs...)
    spk_ids = read_cluster_ids(dirstr)
    spk_samples = read_spike_times(dirstr)
    join_overlapping_templs!(spk_ids, spk_samples, overlap_ids; kwargs...)
    write_cluster_ids(spk_ids, dirstr)
end

function join_overlapping_templs!(
    spk_ids::AbstractVector{T},
    spk_samples,
    overlap_ids;
    overlap_samples = 61,
    id_offset = maximum(spk_ids) + 1
) where T
    n_spk = length(spk_ids)
    n_overlap = length(overlap_ids)
    new_id_merged = id_offset
    new_ids_spilled = Dict(
        (old => id_offset + i for (i, old) in enumerate(overlap_ids[2:end]))
    )
    target_set = Set(overlap_ids)
    cur_spk = 1
    collision_ndxs = Int[]
    in_collision = false
    for spk_no = 1:n_spk
        if in_collision
            if spk_samples[spk_no] - spk_samples[collision_ndxs[end]] <=  overlap_samples
                if spk_ids[spk_no] in target_set
                    push!(collision_ndxs, spk_no)
                end
            else
                resolve_collisions!(
                    spk_ids,
                    spk_samples,
                    overlap_ids,
                    collision_ndxs,
                    new_id_merged,
                    new_ids_spilled,
                    overlap_samples
                )
                if spk_ids[spk_no] in target_set
                    push!(collision_ndxs, spk_no)
                else
                    in_collision = false
                end
            end
        else
            if spk_ids[spk_no] in target_set
                push!(collision_ndxs, spk_no)
                in_collision = true
            end
        end
    end
    spk_ids
end

join_overlapping_templs(spk_ids, args...) = join_overlapping_templs!(copy(spk_ids), args...)

function resolve_collisions!(
    spk_ids,
    spk_samples,
    overlap_ids,
    collision_ndxs,
    new_id_merged,
    new_ids_spilled,
    overlap_samples
)
    ncol = length(collision_ndxs)
    if ncol == 1
        spk_ids[collision_ndxs] .= new_id_merged
    else
        merged_mask = falses(size(collision_ndxs))
        collided_mask = copy(merged_mask)
        for this_id in overlap_ids
            sel_mask = spk_ids[collision_ndxs] .== this_id
            merged_mask .|= sel_mask
            spk_ids[collision_ndxs[sel_mask]] .= new_id_merged
            merged_spk_times = spk_samples[collision_ndxs[merged_mask]]
            can_collide = .!(merged_mask .| collided_mask)
            can_collide_ndxs = findall(can_collide)
            isempty(can_collide_ndxs) && break
            for rel_spk_no in can_collide_ndxs
                spk_no = collision_ndxs[rel_spk_no]
                if any(absdiff.(spk_samples[spk_no], merged_spk_times) .<= overlap_samples)
                    collided_mask[rel_spk_no] = true
                    spk_ids[spk_no] = new_ids_spilled[spk_ids[spk_no]]
                end
            end
        end
    end
    empty!(collision_ndxs)
    spk_ids
end

"""
    spike_setdiff!

For spikes from id `target_id`, compare with spike times in from other ids
`overlap_ids`, and reassign to a NEW id for non-collided spikes, and a separate
id for collided ones.
"""
function spike_setdiff!(
    spk_ids::AbstractVector{T},
    spk_samples,
    target_id,
    overlap_ids,
    overlap_samples = 61,
    id_offset = maximum(spk_ids) + 1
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

function spike_setdiff_dir!(
    target_id,
    overlap_ids,
    dirstr = pwd();
    overlap_samples = 61
)
    spk_ids = read_cluster_ids(dirstr)
    spk_samples = read_spike_times(dirstr)
    spike_setdiff!(spk_ids, spk_samples, target_id, overlap_ids, overlap_samples)
    write_cluster_ids(spk_ids, dirstr)
end

function overlap_filter!(
    filter_spk_id::Integer,
    spk_ids::AbstractVector{<:Integer},
    templ_ids::AbstractVector{<:Integer},
    spk_samples::AbstractVector{T},
    spk_ampls::AbstractVector{<:Real},
    t_ampls::AbstractVector{<:Real},
    min_dt::Real = 0.001,
    samp_r::Real = 30000
) where T<:Number
    collision_samples = ceil(Int, min_dt * samp_r)
    merge_id = maximum(spk_ids) + 1
    spill_id = merge_id + 1
    collision_set = Int[]
    last_samp = zero(T)
    in_collision = false
    for (i, spk_id) in enumerate(spk_ids)
        id_match = spk_id == filter_spk_id
        if in_collision
            if spk_samples[i] - last_samp > collision_samples
                # Resolve collision set
                total_ampls = spk_ampls[collision_set] .*
                    t_ampls[templ_ids[collision_set] .+ 1] # templ_ids is zero-based
                victor_ndx = argmax(total_ampls)
                for j in 1:length(collision_set)
                    spk_ids[collision_set[j]] = ifelse(
                        j == victor_ndx,
                        merge_id,
                        spill_id
                    )
                end
                empty!(collision_set)
                in_collision = false
            end
        end
        if id_match
            last_samp = spk_samples[i]
            push!(collision_set, i)
            in_collision = true
        end
    end
    spk_ids
end

function overlap_filter!(
    filter_spk_id::Integer,
    dirstr::AbstractString = pwd(),
    args...
)
    outfile = cluster_filename(dirstr)
    templ_ids = read_spike_templates(dirstr)
    if isfile(outfile)
        spk_ids = read_cluster_ids(dirstr)
    else
        spk_ids = templ_ids
    end
    spk_samples = read_spike_times(dirstr)
    spk_ampls = read_spike_ampl(dirstr)
    templs = read_cluster_waveforms(dirstr)
    t_ampls, _ = all_templ_max_ampl_ch(templs)
    overlap_filter!(
        filter_spk_id,
        spk_ids,
        templ_ids,
        spk_samples,
        spk_ampls,
        t_ampls,
        args...
    )
    write_cluster_ids(spk_ids, dirstr)
end

function total_spike_amplitudes(
    template_ndx_raw::AbstractVector{<:Integer}, # 0-based
    spk_templ_scale::AbstractVector{<:Real},
    whitened_templates::AbstractArray{<:Any, 3},
    white_inv::AbstractMatrix{<:Real},
    spk_scale::Real = 0.195
)
    original_templates = templ_prewhite(whitened_templates, white_inv)
    template_amps, best_templ_chans = all_templ_max_ampl_ch(original_templates)
    template_amps .*= spk_scale
    # Convert to 1-based indexing
    template_ndx = template_ndx_raw .+ 1
    net_amplitudes = spk_templ_scale .* template_amps[template_ndx]
    best_chans = best_templ_chans[template_ndx]
    net_amplitudes, best_chans
end

function total_spike_amplitudes(dirstr::AbstractString = pwd(), args...)
    white_inv = read_whitening_mat_inv(dirstr)
    whitened_templates = read_cluster_waveforms(dirstr)
    template_ndx = read_spike_templates(dirstr)
    spk_templ_scale = read_spike_ampl(dirstr)
    total_spike_amplitudes(
        template_ndx, spk_templ_scale, whitened_templates, white_inv, args...
    )
end

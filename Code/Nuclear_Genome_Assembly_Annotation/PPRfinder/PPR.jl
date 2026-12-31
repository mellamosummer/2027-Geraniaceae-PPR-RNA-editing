using BioSequences

mutable struct PPR
    id::String
    sequence::LongAA
    motifs::Vector{Motif}
    hidden_motifs::Vector{Motif}
    bestsob::StringOfBeads
end

function addmotif(ppr::PPR, m::Motif)
    #bitscore filter
    if (m.type == "DYW" && m.score < 30); m.hidden = true
    elseif (m.type == "KPAKA" && m.score < 30); m.hidden = true
    elseif (m.type == "SS" && m.score < 10); m.hidden = true
    elseif (m.type == "RFL_CTD" && m.score < 50); return
    elseif m.score < 0; m.hidden = true; end
    if m.hidden
        push!(ppr.hidden_motifs, m)
    else
        push!(ppr.motifs, m)
    end
end

function infermotifs(ppr::PPR, s::StringOfBeads)
    #infer starts
    overlap = true
    while overlap
        overlap = false
        for i in length(s):-1:1
            m2 = s[i]
            if i > 1  #infer start with respect to preceding motif
                m1 = s[i - 1]
                limit = m1.alignment_end + 1
                if !inferstart(m2, limit)  #motifs overlap, so remove lowest scoring match
                    filter!(x -> x ≠ inferiormotif(m1,m2), s)
                    overlap = true;
                    break
                end
            else
                limit = 1
            end
            inferstart(m2, limit)
            if m2.inferred_start > m2.alignment_start
                println("inferred start exceeds alignment start for $(ppr.id) motif $(string(i+1))")
            end
        end
    end
    #infer ends
    for i in 1:length(s)
        define_end_by_start_of_next_motif = false
        limit = length(ppr.sequence)
        m1 = s[i]
        if i + 1 <= length(s)
            m2 = s[i+1]
            if m1.inferred_start + MAX_MOTIF_LENGTH > m2.inferred_start
                define_end_by_start_of_next_motif = true
                limit = m2.inferred_start-1
            end
        end
        if !define_end_by_start_of_next_motif
            canonical_length = canonicallengths[m1.type]
            if m1.type in ["P", "P1", "P2", "S1", "S2", "SS", "L1", "LL", "L2", "E1", "E2"]
                limit = min(limit, m1.inferred_start + canonical_length - 1)
            else m1.type in ["E+", "DYW", "KPAKA", "Smr", "RFL_CTD"]
                #leave limit at end of sequence
            end
        end
        inferend(m1, limit)
    end
end

function mergemotifs(ppr::PPR)
    length(ppr.motifs) < 2 && return
    sort!(ppr.motifs, by = m -> (m.type,m.alignment_start))
    dead_motifs = Motif[]
    live_motifs = Motif[]
    for (i,m2) in enumerate(ppr.motifs)
        i == 1 && continue
        m1 = ppr.motifs[i - 1]
        m1.type ≠ m2.type && continue
        m1_coverage = m1.hmm_end - m1.hmm_start + 1
        m2_coverage = m2.hmm_end - m2.hmm_start + 1
        m1_coverage >= canonicallengths[m1.type] && continue
        m2_coverage >= canonicallengths[m2.type] && continue
        m2_coverage = m2.hmm_end - m2.hmm_start
        hmm_coverage = m1_coverage + m2_coverage
        alignment_coverage = m2.alignment_end - m1.alignment_start
        ((hmm_coverage/canonicallengths[m2.type] > 1.5) || (alignment_coverage/canonicallengths[m2.type] > 1.5)) && continue
        #merge
        #println("merging $(ppr.id) $(m2.type)")
        new_motif = Motif(m1.hmm_start, m2.hmm_end, m1.alignment_start, m2.alignment_end, 0, 0, m1.score + m2.score, m2.type, false)
        push!(live_motifs, new_motif)
        push!(dead_motifs,m1)
        push!(dead_motifs,m2)
    end
    setdiff!(ppr.motifs, dead_motifs)
    union!(ppr.motifs, live_motifs)
end

function getbeststring(ppr::PPR, gapless_combos::Set{String}, gapped_combos::Set{String})::String
    #println(ppr.motifs)
    #println("hidden: ",ppr.hidden_motifs)
    sort!(ppr.motifs, by = m -> (m.alignment_start, m.score))
    sobs = StringOfBeads[]
    for m in ppr.motifs
        new_sob = [m]
        new_sobs = StringOfBeads[]
        infermotifs(ppr, new_sob)
        if isvalid(new_sob, gapless_combos, gapped_combos); push!(new_sobs, new_sob); end
        for sob in sobs
            if canaddmotif(sob, m)
                extended_sob = push!(copy(sob), m)
                infermotifs(ppr, extended_sob)
                #println(extended_sob, ' ', isvalid(extended_sob, gapless_combos, gapped_combos))
                if isvalid(extended_sob, gapless_combos, gapped_combos); push!(new_sobs, extended_sob); end
            end
        end
        append!(sobs, new_sobs)
        sort!(sobs, by = s -> score(s))
        # prune sobs to avoid running out of memory...
        if length(sobs) > 1000
            sobs = sobs[end-200:end]
        end
    end
    length(sobs) < 1 && return ""
    ppr.bestsob = last(sobs)
    #println("best: ",ppr.bestsob)
    #add hidden motifs
    empty!(sobs)
    push!(sobs, ppr.bestsob)
    for m in ppr.hidden_motifs
        new_sobs = StringOfBeads[]
        for sob in sobs
            if canaddmotif(sob, m)
                extended_sob = push!(copy(ppr.bestsob), m)
                infermotifs(ppr, extended_sob)
                #println(extended_sob, ' ', isvalid(extended_sob, gapless_combos, gapped_combos))
                if isvalid(extended_sob, gapless_combos, gapped_combos); push!(new_sobs, extended_sob); end
            end
        end
        append!(sobs, new_sobs)
    end
    sort!(sobs, by = s -> score(s))
    ppr.bestsob = last(sobs)
    #println("after adding hidden: ",ppr.bestsob)
    return beads(ppr)
end

function beads(ppr::PPR)::String
    buffer = ""
    p = 1
    for m in ppr.bestsob
        gap = m.inferred_start - p
        if gap > 0
            buffer *= string(gap) * "-"
        end
        p = m.inferred_end + 1
        buffer *= motiftype(m)
        if m ≠ last(ppr.bestsob)
            buffer *= "-"
        end
    end
    gap = length(ppr.sequence) - last(ppr.bestsob).inferred_end
    if gap > 0
        buffer *= "-" * string(gap)
    end
    return buffer
end

function guessclass(ppr::PPR)::String
    if hasmotiftype(ppr.bestsob, "P"); return "P"
    else; return "PLS"; end
end

function writemotifs(writer::IO, ppr::PPR)
    sob = ppr.bestsob
    for m in sob
        write(writer, join([ppr.id, string(m.inferred_start), string(m.inferred_end), string(m.score), ppr.sequence[m.inferred_start:m.inferred_end],
        ppr.sequence[m.inferred_start + 1], ppr.sequence[m.inferred_start + 4], ppr.sequence[m.inferred_end], motiftype(m)], "\t"), "\n")
    end
end
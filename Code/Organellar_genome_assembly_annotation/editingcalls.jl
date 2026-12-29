using BioSequences, ChloeInput, Serialization, FASTX, CSV, DataFrames, HypothesisTests, MultipleTesting

function poolcounts(samples::Vector{String})
    pooledcounts = nothing
    for s in samples
        println(s)
        mergedcounts = deserialize("$s.merged.counts")
        if isnothing(pooledcounts)
            pooledcounts = mergedcounts
        else
            for (ref,(fwd, rev)) in mergedcounts
                pooledcounts[ref][1] .+= fwd
                pooledcounts[ref][2] .+= rev
            end
        end
        unmergedcounts = deserialize("$s.unmerged.counts")
        for (ref,(fwd, rev)) in unmergedcounts
            pooledcounts[ref][1] .+= fwd
            pooledcounts[ref][2] .+= rev
        end
    end
    pooledcounts
end

function map_counts_to_segments(counts, segment_lengths::Dict{ChloeInput.Segment, Int})
    #map to segments
    segment_counts = Dict{ChloeInput.Segment, Matrix{Int}}()
    for (s, l) in segment_lengths
        segment_counts[s] = zeros(Int, l, 4)
        segment_counts[ChloeInput.flip_segment(s)] = zeros(Int, l, 4)
    end
    for (ref,(fwd, rev)) in counts
        segspan = ChloeInput.string2SegmentPathSpan(ref)
        path_position = 0
        for s in segspan.path
            seglength = segment_lengths[s]
            segment_range = range(start = path_position + 1, length = seglength)
            overlap = intersect(segspan.span, segment_range)
            if !isempty(overlap)
                destination =
                    range(start = overlap.start - path_position,
                        length = length(overlap))

                source_start = overlap.start - segspan.span.start + 1
                source_range =
                    range(start = source_start, length = length(overlap))

                # Forward counts keep the original path coordinates.
                segment_counts[s][destination, :] .+=
                    fwd[source_range, :]

                # Reverse counts use the flipped segment and reversed coordinates.
                reverse_destination =
                    range(start = seglength - destination.stop + 1,
                        length = length(destination))

                rev_chunk = reverse(rev[source_range, :])
                segment_counts[flip_segment(s)][reverse_destination, :] .+=
                    rev_chunk
            end
            path_position += seglength
        end
    end
    segment_counts
end

function counts2df(counts, segments::Dict{ChloeInput.Segment, LongDNA{4}})::DataFrame
    countsdf = DataFrame(organelle = String[], segment = ChloeInput.Segment[], position = Int[], ref = Char[], edited=Int32[], total=Int32[])
    for (seg, seq) in segments
        organelle = ""
        if occursin("_mt", seg.id); organelle = "mt"
        elseif occursin("_cp", seg.id); organelle = "cp"; end
        for (bcount, base) in enumerate(seq)
            total = sum(counts[seg][bcount,:])
            if total > 0 && base == DNA_C
                push!(countsdf, (organelle, seg, bcount, base, counts[seg][bcount, 4], total))
            end
        end
    end
    countsdf
end

function statsfilter(countsdf::DataFrame)
    filter!(x -> x.total > 0, countsdf)
    countsdf.binomial_edited = pvalue.(BinomialTest.(countsdf.edited, countsdf.total, 0.25); tail = :right)
    countsdf.binomial_unedited = pvalue.(BinomialTest.(countsdf.total - countsdf.edited, countsdf.total, 1.0 - 0.1); tail = :right)
    #use BenjaminiHochberg to adjust the individual p-value for each gene to keep the overall error rate (or false positive rate) to less than or equal to the user-specified p-value cutoff or error rate.
    countsdf.bBH = adjust(countsdf.binomial_edited, BenjaminiHochberg())
    countsdf
end





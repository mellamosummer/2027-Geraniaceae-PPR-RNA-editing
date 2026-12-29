function isforward(record::BAM.Record)
    if XAM.isread1(record)               # if it's read1
        if XAM.isreversestrand(record)         # and if it's reverse complement
            return true
        end
    elseif XAM.isread2(record)           # if it's read2
        if XAM.isforwardstrand(record)        # and it's forward
            return true
        end
    elseif XAM.isreversestrand(record)        # if it's single-end & reverse complement
        return true
    end
    return false
end

@inline function base_index(base)
    base == DNA_A && return 1
    base == DNA_C && return 2
    base == DNA_G && return 3
    base == DNA_T && return 4
    return 0
end

function rollback!(counts, seq, qual, refseq, startpos, baseQ_threshold, stoppos)
    refpos = startpos
    for pos in 1:(stoppos - 1)
        if qual[pos] < baseQ_threshold
            refpos += 1
            refpos > length(refseq) && return
            continue
        end
        t1nt = seq[pos]
        if t1nt == DNA_N
            refpos += 1
            refpos > length(refseq) && return
            continue
        end
        counts[refpos, base_index(t1nt)] -= Int32(1)
        refpos += 1
        refpos > length(refseq) && return
    end
end

function countbases(refseqs, next_record::BAM.Record, forward::Bool, baseQ_threshold::Int,
                    base_counts)
    refindex = BAM.refid(next_record)
    seq = BAM.sequence(next_record)
    qual = BAM.quality(next_record)
    refpos = BAM.position(next_record)
    refseq = refseqs[refindex]
    countsarray = forward ? first(base_counts[refindex]) : last(base_counts[refindex])

    for pos in eachindex(seq)
        if qual[pos] < baseQ_threshold
            refpos += 1
            refpos > length(refseq) && break
            continue
        end
        t1nt = seq[pos]
        if t1nt == DNA_N
            refpos += 1
            refpos > length(refseq) && break
            continue
        end
        refnt = refseq[refpos]
        if refnt == t1nt ||
           (forward && refnt == DNA_C && t1nt == DNA_T) ||
           (!forward && refnt == DNA_G && t1nt == DNA_A)
            countsarray[refpos, base_index(t1nt)] += Int32(1)
        else
            rollback!(countsarray, seq, qual, refseq, BAM.position(next_record),
                      baseQ_threshold, pos)
            return false
        end
        refpos += 1
        refpos > length(refseq) && break
    end
    return true
end

function initialize_counts(refseqs)
    base_counts = Vector{Pair{Matrix{Int32}}}()
    for ref in refseqs
        push!(base_counts, zeros(Int32, length(ref), 4) => zeros(Int32, length(ref), 4))
    end
    return base_counts
end

function count_chunk(refseqs, channel, mapQ_threshold, baseQ_threshold)
    base_counts = initialize_counts(refseqs)
    for records in channel
        for next_record in records
            if !passesmuster(next_record) || BAM.mappingquality(next_record) < mapQ_threshold
                continue
            end
            forward = isforward(next_record)
            countbases(refseqs, next_record, forward, baseQ_threshold, base_counts)
        end
    end
    return base_counts
end

function merge_counts!(destination, sources)
    for source_counts in sources
        for (index, source) in enumerate(source_counts)
            destination_matrix = first(destination[index])
            destination_matrix .+= first(source)
            destination_matrix = last(destination[index])
            destination_matrix .+= last(source)
        end
    end
end

function scanbam(refseqs::Array{LongDNA}, reader::BAM.Reader,
                 mapQ_threshold::Int, baseQ_threshold::Int)
    base_counts = initialize_counts(refseqs)
    chunk_size = 10_000
    channel = Channel{Vector{BAM.Record}}(max(2, 2 * Threads.nthreads()))

    workers = [
        Threads.@spawn count_chunk(refseqs, channel, mapQ_threshold, baseQ_threshold)
        for _ in 1:Threads.nthreads()
    ]

    producer = @async begin
        try
            chunk = BAM.Record[]
            while !eof(reader)
                next_record = first(reader)
                !BAM.isfilled(next_record) && continue
                push!(chunk, next_record)
                if length(chunk) == chunk_size
                    put!(channel, chunk)
                    chunk = BAM.Record[]
                end
            end
            isempty(chunk) || put!(channel, chunk)
        finally
            close(channel)
        end
    end

    fetch(producer)
    merge_counts!(base_counts, fetch.(workers))
    return base_counts
end

function passesmuster(record)
    XAM.issecondaryalignment(record) && return false
    XAM.isqcfail(record) && return false
    XAM.isduplicate(record) && return false
    XAM.issupplementaryalignment(record) && return false
    cigar = BAM.cigar(record)
    any(c -> occursin(c, cigar), ('I', 'D', 'N', 'S', 'H', 'P')) && return false
    return true
end

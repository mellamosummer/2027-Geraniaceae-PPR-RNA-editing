using ArgParse
using BioSequences
using BioAlignments
using XAM
using FASTX
using Serialization

include("countbases.jl")

function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table! s begin
        "--mapQ"
            help = "mapping quality threshold"
            arg_type = Int
            default = 0
        "--baseQ"
            help = "base quality threshold"
            arg_type = Int
            default = 30
        "--forwardorientation", "-f"
            help = "flag indicating reads (or first read in a pair) are the forward RNA strand, unlike the usual Illumina libraries"
            action = :store_true
        "--outfile","-o"
            help = "path to results file"
            arg_type = String
        "reference"
            help = "reference sequence(s) in fasta format"
            required = true
        "bam"
            help = "bam file; paired reads should be merged before mapping"
            required = true
    end

    return parse_args(s)
end

function main()
    parsed_args = parse_commandline()

    references = FASTA.Record[]
    open(FASTA.Reader, parsed_args["reference"]) do reader
        for record in reader
            push!(references,record)
        end
    end
    refseqs = Array{LongDNA}(undef,length(references))
    for (index,record) in enumerate(references)
        refseqs[index] = FASTA.sequence(LongDNA{4},record)
    end

    mapfile = parsed_args["bam"]
    reader = open(BAM.Reader, mapfile)

    mapQ_threshold = parsed_args["mapQ"]
    baseQ_threshold = parsed_args["baseQ"]

    out = parsed_args["outfile"]

    base_counts = scanbam(refseqs,reader,mapQ_threshold,baseQ_threshold)

    close(reader)

    outdict = Dict{String, Pair{Matrix{Int32}}}()
    for (record, counts) in zip(references, base_counts)
        outdict[identifier(record)] = counts
    end

    serialize(out, outdict)
end

main()

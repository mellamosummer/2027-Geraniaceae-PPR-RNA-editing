using ChloeInput, Chloe2M, Chloe2P, ChloeOutput, BioSequences, FASTX, Serialization, CSV, DataFrames

# location of data, incuding raw read data

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "Data"))
const RNASEQ_DIR = joinpath(DATA_DIR, "RNAseq")

# location of bbmap scripts and adaptor references; THIS WILL NEED TO BE CHANGED ON MOST SYSTEMS!

const BBMAP_DIR = joinpath(@__DIR__, "Applications", "bbmap")

#location to save results

const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "Results", "Organellar_genome_assembly_annotation"))


rnaseq = Dict("SRR32654232" => "G_maculatum", "SRR32654233" => "G_maculatum", "SRR32654234" => "G_maculatum", "SRR32654235" => "G_maculatum",
    "ERR13389734" => "G_molle", "ERR15951531" => "G_dissectum", "ERR14895959" => "G_pratense", "ERR18006339" => "G_robertianum",
    "ERR13493917" => "G_rotundifolium", "ERR17854931" => "E_cicutarium", "ERR18094454" => "E_moschatum", "SRR1862850" => "P_citronellum",
    "SRR1863580" => "F_sonchifolia", "SRR1864506" => "M_villosus", "SRR16179815" => "A_thaliana", "SRR37085697" => "G_radlkoferi",
     "SRR37085700" => "G_radlkoferi", "SRR37085691" => "G_flanaganii", "SRR37085693" => "G_sutherlandii", "SRR37085694" => "G_sutherlandii",
     "SRR37085695" => "G_sutherlandii", "SRR37085698" => "G_radlkoferi", "SRR37085699" => "G_flanaganii")

# 1. Download RNAseq reads

for accession in keys(rnaseq)
    run(`prefetch -O $RNASEQ_DIR $accession`)
    run(`fasterq-dump $(joinpath(RNASEQ_DIR, accession))`)
    mv("$accession_1.fastq", "..")
    mv("$accession_2.fastq", "..")
    rm(joinpath(RNASEQ_DIR, accession); recursive=true)
end

# 2. Trim and merge RNAseq reads

infiles = filter!(x -> occursin("fastq", x), readdir(RNASEQ_DIR))
accessions = unique(first.(split.(infiles, "_")))

for a in accessions
    ins = filter(x -> startswith(x, a), infiles)
    @assert length(ins) == 2
    if ~isfile(joinpath(RNASEQ_DIR, "$a.trimmed.fq.gz"))
        run(`$(joinpath(BBMAP_DIR, "bbduk.sh")) in1=$(ins[1]) in2=$(ins[2]) out=$(joinpath(RNASEQ_DIR, "$a.trimmed.fq.gz")) ref=$(joinpath(BBMAP_DIR, "resources", "adapters.fa"))
            ktrim=r k=23 mink=11 hdist=1 ftm=5 tpe tbo`)
    end
    if ~isfile(joinpath(RNASEQ_DIR, "$a.merged.fq.gz"))
        run(`$(joinpath(BBMAP_DIR, "bbmerge.sh")) in=$(joinpath(RNASEQ_DIR, "$a.trimmed.fq.gz")) out=$(joinpath(RNASEQ_DIR, "$a.merged.fq.gz")) outu=$(joinpath(RNASEQ_DIR, "$a.unmerged.fq.gz"))`)
    end
end

# 3. Prepare the reference sequences for mapping

mtfiles = filter!(x -> any(endswith.(x, [".fasta",".gfa"])), readdir(joinpath(DATA_DIR, "mitochondrial_genomes"); join = true))

for mtfile in mtfiles
    species = first(split(basename(mtfile), "."))
    println(species)
    graph = prepare_graph(mtfile; k = 301, circular = true, prefix = join([species[1],species[3:5],"_mt"],""))
    write_graph(joinpath(RESULTS_DIR, "mitochondria", "gfas", "$species.mt.chloe.gfa"), graph)
    spss = generate_paths(graph, 500; both_strands = false)
    FASTAWriter(open(joinpath(RESULTS_DIR, "mapping", "references", "$species.mt.unrolled.fa"), "w")) do outfa
        for path in spss
            seq = pathsequence(path, graph.seqs)
            write(outfa, FASTARecord(string(path), seq))
        end
    end
end

cpfiles = filter!(x -> any(endswith.(x, [".fasta",".gfa"])), readdir(joinpath(DATA_DIR, "plastid_genomes"); join = true))

for cpfile in cpfiles
    species = first(split(basename(cpfile), "."))
    graph = prepare_graph(cpfile; k = 301, circular = true, prefix = join([species[1],species[3:5],"_cp"],""))
    write_graph(joinpath(RESULTS_DIR, "plastids", "gfas", "$species.cp.chloe.gfa"), graph)
    spss = generate_paths(graph, 500; both_strands = false)
    FASTAWriter(open(joinpath(RESULTS_DIR, "mapping", "references", "$species.cp.unrolled.fa"), "w")) do outfa
        for path in spss
            seq = pathsequence(path, graph.seqs)
            write(outfa, FASTARecord(string(path), seq))
        end
    end
end

# 4. Combine the organelle references in a single file

unrolled = filter!(x -> occursin("unrolled.fa", x), readdir(joinpath(RESULTS_DIR, "mapping", "references"), join = true))
mt = filter(x -> occursin(".mt.", x), unrolled)
cp = filter(x -> occursin(".cp.", x), unrolled)

for (m, c) in zip(mt, cp)
    sp = first(split(basename(m), "."))
    run(pipeline(`cat $m $c`, stdout="$(joinpath(RESULTS_DIR, "mapping", "references", "$sp.organelles.fa"))"))
    rm(m)
    rm(c)
end

# 5. Map RNAseq reads with bbmap

for (a, target) in collect(rnaseq)
    ref = joinpath("mapping", "references", "$target.organelles.fa")
    if ~isfile(joinpath("mapping", "bams", "$a.merged.bam"))
        run(`$(joinpath(BBMAP_DIR, "bbmap.sh")) in=$(joinpath(RNASEQ_DIR, "$a.merged.fq.gz")) ref=$ref mappedonly=true ambiguous=random
            out=$(joinpath(RESULTS_DIR, "mapping", "bams", "$a.merged.bam"))`)
    end
    if ~isfile(joinpath("mapping", "references", "$a.unmerged.bam"))
        run(`$(joinpath(BBMAP_DIR, "bbmap.sh")) in=$(joinpath(RNASEQ_DIR, "$a.unmerged.fq.gz")) ref=$ref interleaved=t mappedonly=true ambiguous=random
            out=$(joinpath(RESULTS_DIR, "mapping", "bams", "$a.unmerged.bam"))`)
    end
end

# 6. Count mapped nucleotides with fpyrimid

for (a, target) in collect(rnaseq)
    println(a)
    ref = joinpath(RESULTS_DIR. "mapping", "references", "$target.organelles.fa")
    run(`julia -t 16 pyrimid.jl -o $(joinpath(RESULTS_DIR, "mapping", "counts", "$a.merged.counts")) $ref $(joinpath(RESULTS_DIR, "mapping", "bams", "$a.merged.bam"))`)
    run(`julia -t 16 pyrimid.jl -o $(joinpath(RESULTS_DIR, "mapping", "counts", "$a.unmerged.counts")) $ref $(joinpath(RESULTS_DIR, "mapping", "bams", "$a.unmerged.bam"))`)
end

# 7. Call edited sites

include("editingcalls.jl")

species2accs = Dict{String, Vector{String}}()
for (accession, species) in collect(rnaseq)
    accs = get(rnaseq,species,String[])
    push!(accs, accession)
    species2accs[species] = accs
end

table_1 = DataFrame(species=String[],cp_unedited=Int[],cp_edited=Int[],mt_unedited=Int[],mt_edited=Int[])
for (species, accs) in collect(species2accs)
    println(species)
    pooledcounts = poolcounts(accs)
    mtref = joinpath(RESULTS_DIR,"mitochondria","gfas","$species.mt.chloe.gfa")
    mtgfa = readGFA(mtref)
    cpref = joinpath(RESULTS_DIR,"plastids","gfas","$species.cp.chloe.gfa")
    cpgfa = readGFA(cpref)
    reflens = merge(mtgfa.lengths. cpgfa.lengths)
    mappedcounts = map_counts_to_segments(pooledcounts, reflens)
    df = counts2df(mappedcounts, merge(mtgfa.seqs, cpgfa.seqs))
    edits = statsfilter(df)
    CSV.write(joinpath(RESULTS_DIR, "mapping", "edit_sites", "$species.editing.tsv"), edits; delim = "\t")
    cp = filter(x -> x.organelle == "cp", edits)
    cp_edited = nrow(filter(x -> x.binomial_edited < 0.05, cp))
    cp_unedited = nrow(filter(x -> x.binomial_unedited < 0.05, cp))
    mt = filter(x -> x.organelle == "mt", edits)
    mt_edited = nrow(filter(x -> x.binomial_edited < 0.05, mt))
    mt_unedited = nrow(filter(x -> x.binomial_unedited < 0.05, mt))
    push!(summary, (species, cp_unedited, cp_edited, mt_unedited, mt_edited))
end
CSV.write("Table 1.tsv", table_1; delim = "\t")

# 8. Apply edits to the input genome sequences and run Chloe on the edited genomes

mtfiles = filter!(x -> endswith(x, ".gfa"), readdir(joinpath(RESULTS_DIR, "mitochondria", "gfas"); join = true))
for mtfile in mtfiles
    species = first(split(basename(mtfile), "."))
    graph = readGFA(mtfile)
    editfile = joinpath(RESULTS_DIR, "mapping", "edit_sites", "$species.editing.tsv")
    if isfile(editfile)
        apply_edits!(graph, editfile; threshold = 0.05)
    end
    annotation = Chloe2M.chloeone(graph)
    serialize(joinpath(RESULTS_DIR, "mitochondria", "annotations", "$species.mt.chloe"), annotation)
end

cpfiles = filter!(x -> endswith(x, ".gfa"), readdir(joinpath(RESULTS_DIR, "plastids", "gfas"); join = true))
for cpfile in cpfiles
    species = first(split(basename(cpfile), "."))
    graph = readGFA(cpfile)
    editfile = joinpath(RESULTS_DIR, "mapping", "edit_sites", "$species.editing.tsv")
    if isfile(editfile)
        apply_edits!(graph, editfile; threshold = 0.05)
    end
    annotation = Chloe2P.chloeone(graph)
    serialize(joinpath(RESULTS_DIR, "plastids", "annotations", "$species.cp.chloe"), annotation)
end

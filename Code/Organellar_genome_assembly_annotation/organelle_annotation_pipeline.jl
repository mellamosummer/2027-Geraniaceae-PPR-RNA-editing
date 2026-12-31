using ChloeInput, Chloe2M, Chloe2P, ChloeOutput, BioSequences, FASTX, Serialization, CSV, DataFrames, Statistics

# location of data, incuding raw read data

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "Data"))
const RNASEQ_DIR = joinpath(DATA_DIR, "RNAseq")

# location of bbmap scripts and adaptor references; THIS WILL NEED TO BE CHANGED ON MOST SYSTEMS!

const BBMAP_DIR = joinpath("/", "Applications", "bbmap")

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

infiles = filter!(x -> occursin("fastq", x), readdir(RNASEQ_DIR; join = true))
accessions = unique(first.(split.(infiles, "_")))

for a in accessions
    ins = filter(x -> startswith(x, basename(a)), infiles)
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
end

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

# 9. Manual corrections to Chloe annotations

# missing mitochondrial genes from P_citronellum
nad5_1 = Chloe2M.Feature([Chloe2M.Segment("Pcit_mt278+")], 348, 228, ["nad5_1"], "CDS", 1, 228, 3.1e-45)
nad5_2ab = Chloe2M.Feature([Chloe2M.Segment("Pcit_mt278+")], 576, 578, ["nad5_2a, nad5_2b"], "intron", 0, 0, 1.2e-9)
nad5_3579 = Chloe2M.Feature([Chloe2M.Segment("Pcit_mt278+")], 1154, 1764, ["nad5_3", "nad5_5", "nad5_7", "nad5_9"], "CDS", 1, 1764, 6.1e-243)
nad5 = [nad5_1, nad5_2ab, nad5_3579]

cox2_135 = Chloe2M.Feature([Chloe2M.Segment("Pcit_mt8-")], 1217, 810, ["cox2_1", "cox2_3", "cox2_5"], "CDS", 1, 810, 1.7e-66)
cox2 = [cox2_135]

mt_pseudogenes = [("A_thaliana" =>"rps14"), ("A_thaliana" => "sdh4"), ("G_flanaganii" => "rps7"), ("G_flanaganii" => "rps13"), ("G_flanaganii" => "rps14"), ("G_flanaganii" => "rps19"),
 ("G_radlkoferi" => "rps7"), ("G_radlkoferi" => "rps13"), ("G_radlkoferi" => "rps14"), ("G_radlkoferi" => "rps19"), ("G_sutherlandii" => "rps13"), ("G_sutherlandii" => "rps14"),
  ("G_sutherlandii" => "rps19"), ("M_villosus" => "rps13"), ("M_villosus" => "rps14"), ("M_villosus" => "sdh3"), ("F_sonchifolia" => "rps13"),
   ("F_sonchifolia" => "rps14"), ("F_sonchifolia" => "rps19"), ("E_cicutarium" => "rps14"), ("E_cicutarium" => "sdh4"), ("E_maritimum" => "rps12"),
    ("E_maritimum" => "sdh4"), ("E_moschatum" => "rps14"), ("E_moschatum" => "sdh4"), ("G_dissectum" => "rps4"), ("G_dissectum" => "rps19"), ("G_dissectum" => "sdh4"),
     ("G_maculatum" => "rps4"), ("G_maculatum" => "rps7"), ("G_maculatum" => "rps11"), ("G_maculatum" => "rps12"), ("G_maculatum" => "rps13"),
      ("G_maculatum" => "sdh3"), ("G_maculatum" => "sdh4"), ("G_molle" => "sdh4"), ("G_pratense" => "sdh4"), ("G_robertianum" => "rpl16"),
       ("G_robertianum" => "rps2"),("G_robertianum" => "rps4"), ("G_robertianum" => "rps12"), ("G_robertianum" => "rps19"), ("G_robertianum" => "sdh4"),
      ("G_rotundifolium" => "sdh4")]

chloefiles = filter!(x -> endswith(x, ".mt.chloe"), readdir(joinpath(RESULTS_DIR, "mitochondria", "annotations"), join=true))

for chloe in chloefiles
    species = first(split(basename(chloe), "."))
    println(basename(chloe))
    annotation = deserialize(chloe)
    if species == "P_citronellum"
        push!(annotation.annotations, nad5)
        push!(annotation.annotations, cox2)
    end
    todelete = Vector{Vector{Feature}}()
    for gene in annotation.annotations
        if (species => Chloe2M.gene(first(gene))) in mt_pseudogenes
            push!(todelete, gene)
        end
    end
    filter!(x -> x ∉ todelete, annotation.annotations)
    serialize(joinpath(RESULTS_DIR, "mitochondria", "annotations", "$species.mt.chloe"), annotation)
end

# missing plastid clpP1 genes from Geranium sp.
clpP1 = Dict(
    "G_dissectum" => [Chloe2M.Feature([Chloe2M.Segment("Gdis_cp42+")], 1008, 1002, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)],
    "G_maculatum" => [Chloe2M.Feature([Chloe2M.Segment("Gmac_cp30-")], 83, 1086, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)],
    "G_molle" => [Chloe2M.Feature([Chloe2M.Segment("Gmol_cp69+")], 23760, 876, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)],
    "G_pratense" => [Chloe2M.Feature([Chloe2M.Segment("Gpra_cp27-")], 126, 1074, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)],
    "G_robertianum" => [Chloe2M.Feature([Chloe2M.Segment("Grob_cp9+")], 47234, 849, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)],
    "G_rotundifolium" => [Chloe2M.Feature([Chloe2M.Segment("Grot_cp28+")], 972, 1008, ["clpP1_1","clpP1_3","clpP1_5"], "CDS", 1, 228, 9.1e-19)])

rps16 = Dict(
    "G_molle" => [Chloe2M.Feature([Chloe2M.Segment("Gmol_cp24-")], 755, 273, ["rps16_1","rps16_3"], "CDS", 1, 228, 9.1e-9)])

cp_pseudogenes = [("E_maritimum" => "infA"), ("G_molle" => "infA"), ("G_molle" => "rps19"), ("E_cicutarium" => "ycf1"), ("E_maritimum" => "ycf1"), ("E_moschatum" => "ycf1"), ("F_sonchifolia" => "ycf1"),
    ("E_cicutarium" => "ycf2"), ("E_moschatum" => "ycf2"), ("G_maculatum" => "ycf2"), ("G_pratense" => "ycf2"), ("G_robertianum" => "ycf2")]

chloefiles = filter!(x -> endswith(x, ".cp.chloe"), readdir(joinpath(RESULTS_DIR, "plastids", "annotations"), join=true))

for chloe in chloefiles
    species = first(split(basename(chloe), "."))
    println(basename(chloe))
    annotation = deserialize(chloe)
    if haskey(clpP1, species)
        push!(annotation.annotations, clpP1[species])
    end
    if haskey(rps16, species)
        push!(annotation.annotations, rps16[species])
    end
    todelete = Vector{Vector{Feature}}()
    for gene in annotation.annotations
        if (species => Chloe2P.gene(first(gene))) in cp_pseudogenes
            push!(todelete, gene)
        end
    end
    filter!(x -> x ∉ todelete, annotation.annotations)
    serialize(joinpath(RESULTS_DIR, "plastids", "annotations", "$species.cp.chloe"), annotation)
end

# 10. Extract features

function seqname(species::AbstractString, segment::Vector{Segment}, genename::AbstractString, idx::Int)
    species * "_" * join(segment, ",") * "_" * genename * "_" * string(idx)
end

function seqname(species::AbstractString, segment::AbstractString, genename::AbstractString, idx::Int)
    species * "_" * segment * "_" * genename * "_" * string(idx)
end

function parse_id(id::AbstractString)
    m = match(r"^([A-Z]_[a-z]+)_(.+)_([A-Za-z0-9-]+)_([0-9]+)$", id)
    species, segment, genename, copy = m.captures
end

function extract_features(organelle_dir::String)
    chloefiles = filter!(x -> endswith(x, ".chloe"), readdir(joinpath(organelle_dir, "annotations"), join=true))
    for chloe in chloefiles
        species = first(split(basename(chloe), "."))
        annotation = deserialize(chloe)
        seqs = annotation.gfa.seqs   # Dict{Segment, LongDNA{4}} for this genome
        for (i, g) in enumerate(annotation.annotations)
            if first(g).type == "CDS"
                mrna = Chloe2M.splice(g, seqs)
                genename = Chloe2M.gene(g)
                name = seqname(species, first(g).path, genename, i)
                FASTAWriter(open(joinpath(organelle_dir, "cdnas", "$genename.fa"), "a")) do outfa
                    write(outfa, FASTARecord(name, mrna))
                end
            end
        end
    end
    cdnas = filter!(x -> endswith(x, ".fa"), readdir(joinpath(organelle_dir, "cdnas"); join = true))
    for cdsfile in cdnas
        run(pipeline(`ginsi --thread 8 $cdsfile`, stdout = replace(cdsfile, ".fa" => ".ali")))
    end
end

extract_features(joinpath(RESULTS_DIR, "mitochondria"))
extract_features(joinpath(RESULTS_DIR, "plastids"))

# 11. Identify orthologous editing sites

include("orthosites.jl")

labelled_mt_sites = label_sites(joinpath(RESULTS_DIR, "mitochondria"))
write_orthosites(joinpath(RESULTS_DIR, "mitochondria"), labelled_mt_sites)

labelled_cp_sites = label_sites(joinpath(RESULTS_DIR, "plastids"))
write_orthosites(joinpath(RESULTS_DIR, "plastids"), labelled_cp_sites)


# Tables and Figures

species_order = ["A_thaliana", "G_radlkoferi", "G_flanaganii", "G_sutherlandii", "M_villosus", "F_sonchifolia", "E_moschatum", "E_maritimum", "E_cicutarium", "G_robertianum",
                    "G_molle", "G_dissectum", "G_rotundifolium", "G_pratense", "G_maculatum", "P_citronellum"]
species_rank = Dict(k => i for (i, k) in enumerate(species_order))

using CairoMakie

const inch = 96.0
const pt = 4 / 3           # 1 pt in CSS px (96 / 72)
const cm = inch / 2.54
const mm = inch / 25.4     # ~3.7795 CSS px per mm

custom_theme = Theme(
    Axis = (
        xgridvisible = false, ygridvisible = false, leftspinecolor = :white, rightspinecolor = :white, topspinecolor = :white, bottomspinecolor = :white,
        xticklabelrotation = π/2, xticklabelalign = (:right, :center), xticksvisible = false, yticksvisible = false, yticklabelalign = (:right, :center),
        xticklabelfont = :italic, yticklabelfont = :italic, yreversed = true
    )
)

include("Tables.jl")
table_editing_summary()

include("Figures.jl")
figure_genes_and_introns2()
figure_cp_orthosites()
figure_mt_orthosites()


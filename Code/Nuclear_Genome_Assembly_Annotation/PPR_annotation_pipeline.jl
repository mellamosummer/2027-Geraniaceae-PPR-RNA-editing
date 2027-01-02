using BioSequences, FASTX, CSV, DataFrames, Printf, NewickTree, Statistics

# location of data, incuding raw read data

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "Data"))
const GENOME_DIR = joinpath(DATA_DIR, "nuclear_genomes")

#location to save results

const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "Results", "Nuclear_Genome_Assembly_Annotation"))

genomes = filter!(x -> endswith(x, ".fa") || endswith(x, ".fna"), readdir(GENOME_DIR; join = true))

for g in genomes
    haplotype = splitext(basename(g))[1]
    # 1. 6-frame translation
    orfs_file = joinpath(RESULTS_DIR, "orfs", "$haplotype.orfs.fasta")
    if ~isfile(orfs_file)
        run(`julia orfinder.jl --logging debug --min_orf 672 -s FR -M -Z -o $orfs_file $g`)
    end
    # 2. hmmsearch
    domtbl = joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl")
    if ~isfile(domtbl)
        run(pipeline(`hmmsearch --noali --domtblout $domtbl PPR.hmm $orfs_file`; stdout = "$(joinpath(RESULTS_DIR, "hmmer", "$haplotype.out"))"))
    end
    # 3. PPRfinder
    beads_file = joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl.beads.txt")
    if ~isfile(beads_file)
        run(`julia PPRfinder/PPRfinder.jl $orfs_file $domtbl`)
    end
    # 4. predotar
    pred_file = joinpath(RESULTS_DIR, "predotar", "$haplotype.pred")
    if ~isfile(pred_file)
        run(pipeline(`java -jar "Predotar v. 1.03/predotar.jar" p $(joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl.pprs.fa"))`; stdout = "$pred_file"))
    end
end

# 5. construct rapid NJ tree of PPR sequences
include("ppr_tree.jl")
ppr_files = filter!(x->endswith(x, "pprs.fa"), readdir(joinpath(RESULTS_DIR, "hmmer"); join = true))
allpprnames = String[]
allpprs = String[]
for ppr_file in ppr_files
    haplotype = basename(ppr_file)[1:end-15]
    println(haplotype)
    beadsdf = readbeads(joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl.beads.txt"))
    filterEFs!(beadsdf)
    names, pseqs = readpeps(haplotype, ppr_file, beadsdf.protein)
    append!(allpprnames, names)
    append!(allpprs, pseqs)
end
D = kmer_cosine_distances(allpprs)
write_distance_matrix(allpprnames, D)
# construct nj tree with ccphylo
run(`ccphylo tree -i Dmatrix.phy -o $(joinpath(RESULTS_DIR, "PLS.nwk"))`)
rm("Dmatrix.phy")
# orthogroups were hand-picked from $RESULTS_DIR/PLS.nwk
# and saved as lists of protein IDs in $RESULTS_DIR/PLS.orthogroups.txt

# 6. Assign PPRs to orthogroups

haplotype_ogs = DataFrame(orthogroup = Int[], A_thaliana = Int[], G_flanaganii = Int[], G_radlkoferi = Int[], G_sutherlandii = Int[], E_cicutarium_hap1 = Int[], E_cicutarium_hap2 = Int[], E_maritimum = Int[], E_moschatum_hap1 = Int[], E_moschatum_hap2 = Int[],
    G_dissectum_hap1 = Int[], G_dissectum_hap2 = Int[], G_maculatum_hap1 = Int[], G_maculatum_hap2 = Int[], G_molle_hap1 = Int[], G_molle_hap2 = Int[], G_pratense_hap1 = Int[], G_pratense_hap2 = Int[], G_rotundifolium = Int[],
     G_robertianum_hap1 = Int[], G_robertianum_hap2 = Int[], P_citronellum_hap1 = Int[], P_citronellum_hap2 = Int[])

ogs = Dict{Int, Vector{String}}()
open(joinpath(RESULTS_DIR, "PLS.orthogroups.txt")) do intxt
    og = 1
    haplotype_counts = zeros(Int, ncol(haplotype_ogs) - 1)
    for line in eachline(intxt)
        if line == ""
            push!(haplotype_ogs, [og, haplotype_counts...])
            og += 1
            haplotype_counts = zeros(Int, ncol(haplotype_ogs) - 1)
            continue
        end
        if haskey(ogs, og)
            ogs[og] = push!(ogs[og], replace(line, " " => "_"))
        else
            ogs[og] = [replace(line, " " => "_")]
        end
        m = match(r"^([A-Z] [a-z]+)\.(hap[0-9])?", line)
        isnothing(m) && error("Line does not match expected format: $line")
        haplotype = replace(m.captures[1], " " => "_")
        if ~isnothing(m.captures[2])
            haplotype *= "_" * m.captures[2]
        end
        haplotype_count_index = findfirst(==(haplotype), names(haplotype_ogs)[2:end])
        if ~isnothing(haplotype_count_index)
            haplotype_counts[haplotype_count_index] += 1
        end
    end
    push!(haplotype_ogs, [og, haplotype_counts...])
end

# 7. Predict location of each orthogroup using 'winner-takes-all' approach based on Predotar predictions
# In case of a tie, the order of preference is mitochondria > plastids > other, based on the expected frequencies

id2og = Dict{String, Int}()
for (og, ids) in ogs
    for id in ids
        id2og[id] = og
    end
end

function readpreds(file::String)
    println(file)
    df = CSV.File(file; header=6, footerskip=2) |> DataFrame
    dropmissing!(df)
    select(df, [:Seq, :Prediction])
end

og_locations = zeros(length(ogs), 3)
pred_files = filter!(x -> endswith(x, ".pred"), readdir(joinpath(RESULTS_DIR, "predotar"); join = true))
for pred_file in pred_files
    pred_df = readpreds(pred_file)
    species = first(split(basename(pred_file), "."))
    haplotype = basename(pred_file)[1:end-5]
    for row in eachrow(pred_df)
        og = get(id2og, "$haplotype.$(row.Seq)", nothing)
        isnothing(og) && continue
        if occursin("mito", row.Prediction)
            og_locations[og, 1] += 1
        elseif occursin("plastid", row.Prediction)
            og_locations[og, 2] += 1
        else
            og_locations[og, 3] += 1
        end
    end
end
haplotype_ogs.location = zeros(Int, nrow(haplotype_ogs))
for (r, row) in enumerate(eachrow(og_locations))
    if row[1] > 0 && row[1] >= row[2]
        haplotype_ogs[r, :location] = 1
    elseif row[2] > row[1]
        haplotype_ogs[r, :location] = 2
    elseif argmax(row) == 3
        haplotype_ogs[r, :location] = 3
    end
end

# 8. Join information on known editing factors from Arabidopsis

atbeadsdf = readbeads(joinpath(RESULTS_DIR, "hmmer", "A_thaliana.domtbl.beads.txt"))
filterEFs!(atbeadsdf)
atnames, atpprs = readpeps("A_thaliana", joinpath(RESULTS_DIR, "hmmer", "A_thaliana.domtbl.pprs.fa"), atbeadsdf.protein)
knownEFs = CSV.File(joinpath(DATA_DIR, "known_PPRs_and_sites", "knownEFs.tsv")) |> DataFrame
atefs = filter!(x -> x.species == "Arabidopsis thaliana", knownEFs)
append!(atnames, String.(atefs.name))
append!(atpprs, atefs.sequence)
D = kmer_cosine_distances(atpprs)
write_distance_matrix(atnames, D)
run(`ccphylo tree -i Dmatrix.phy -o $(joinpath(RESULTS_DIR, "AtEFs.nwk"))`)
# the annotated PPR sequences corresponding to the known Arabidopsis editing factors were hand-picked from $RESULTS_DIR/AtEFs.nwk
# and saved as lists of protein IDs in $DATA_DIR/known_PPRs_and_sites/known_AtEFs.tsv
known_AtEFs = CSV.File(joinpath(DATA_DIR, "known_PPRs_and_sites", "known_AtEFs.tsv"))|> DataFrame
haplotype_ogs.knownEF = fill("", nrow(haplotype_ogs))
for ef in eachrow(known_AtEFs)
    og = get(id2og, ef.translation, nothing)
    haplotype_ogs[og, :knownEF] = ef.knownEF
end
haplotype_ogs = leftjoin(haplotype_ogs, select(known_AtEFs, [:organelle, :knownEF]); on = :knownEF)
haplotype_ogs.knownEF = replace.(haplotype_ogs.knownEF, "At" => "")

# 9. Tables and Figures

haplotype_order = ["A_thaliana", "G_radlkoferi", "G_flanaganii", "G_sutherlandii", "E_moschatum_hap1", "E_moschatum_hap2", "E_maritimum", "E_cicutarium_hap1", "E_cicutarium_hap2", "G_robertianum_hap1", "G_robertianum_hap2",
                    "G_molle_hap1", "G_molle_hap2", "G_dissectum_hap1", "G_dissectum_hap2", "G_rotundifolium", "G_pratense_hap1", "G_pratense_hap2", "G_maculatum_hap1", "G_maculatum_hap2", "P_citronellum_hap1", "P_citronellum_hap2"]
haplotype_rank = Dict(k => i for (i, k) in enumerate(haplotype_order))

CSV.write(joinpath(RESULTS_DIR, "Tables", "Table_PLS_orthogroups.tsv"), select(haplotype_ogs, haplotype_order, :); delim = "\t")

using CairoMakie

const inch = 96.0
const pt = 4 / 3           # 1 pt in CSS px (96 / 72)
const cm = inch / 2.54
const mm = inch / 25.4     # ~3.7795 CSS px per mm

custom_theme = Theme(
    Axis = (
        xgridvisible = false, ygridvisible = false, leftspinevisible = false, rightspinecolor = :white, topspinecolor = :white, bottomspinecolor = :white,
        xticklabelrotation = π/2, xticklabelalign = (:right, :center), xticksvisible = false, yticksvisible = false, yticklabelalign = (:right, :center),
        xticklabelfont = :italic, xlabelfont = :bold, ylabelfont = :bold
    )
)

include("Figures.jl")
figure_table_pls_summary()
figure_pls_orthogroups(select(haplotype_ogs, haplotype_order, :))
figure_known_PLS_orthogroups(select(haplotype_ogs, haplotype_order, :))
figure_known_PLS_known_sites(haplotype_ogs)





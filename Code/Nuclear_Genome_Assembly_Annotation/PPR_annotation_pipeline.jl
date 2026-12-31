using BioSequences, FASTX, Serialization, CSV, DataFrames, Statistics

# location of data, incuding raw read data

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "Data"))
const GENOME_DIR = joinpath(DATA_DIR, "nuclear_genomes")

#location to save results

const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "Results", "Nuclear_Genome_Assembly_Annotation"))

genomes = filter!(x -> endswith(x, ".fa") || endswith(x, ".fna"), readdir(GENOME_DIR; join = true))

for g in genomes
    haplotype = splitext(basename(g))[1]
    #6-frame translation
    orfs_file = joinpath(RESULTS_DIR, "orfs", "$haplotype.orfs.fasta")
    if ~isfile(orfs_file)
        run(`julia orfinder.jl --logging debug --min_orf 672 -s FR -M -Z -o $orfs_file $g`)
    end
    #hmmsearch
    domtbl = joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl")
    if ~isfile(domtbl)
        run(pipeline(`hmmsearch --noali --domtblout $domtbl PPR.hmm $orfs_file`; stdout = "$(joinpath(RESULTS_DIR, "hmmer", "$haplotype.out"))"))
    end
    #PPRfinder
    beads_file = joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl.beads.txt")
    if ~isfile(beads_file)
        run(`julia PPRfinder/PPRfinder.jl $orfs_file $domtbl`)
    end
    #predotar
    pred_file = joinpath(RESULTS_DIR, "predotar", "$haplotype.pred")
    if ~isfile(pred_file)
        run(pipeline(`java -jar "Predotar v. 1.03/predotar.jar" p $(joinpath(RESULTS_DIR, "hmmer", "$haplotype.domtbl.pprs.fa"))`; stdout = "$pred_file"))
    end
end

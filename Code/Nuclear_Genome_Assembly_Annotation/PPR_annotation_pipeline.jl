using BioSequences, FASTX, Serialization, CSV, DataFrames, Statistics

# location of data, incuding raw read data

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "Data"))
const GENOME_DIR = joinpath(DATA_DIR, "nuclear_genomes")

#location to save results

const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "Results", "Nuclear_Genome_Assembly_Annotation"))

genomes = filter!(x -> endswith(x, ".fa") || endswith(x, ".fna"), readdir(GENOME_DIR; join = true))
filter!(x -> ~endswith(x, ".pprs.fa"), genomes)
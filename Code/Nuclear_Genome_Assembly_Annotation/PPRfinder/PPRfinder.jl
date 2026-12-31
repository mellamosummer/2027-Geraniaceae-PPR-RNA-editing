
module PPRfinder

using FASTX
include("Motif.jl")
include("StringOfBeads.jl")
include("PPR.jl")

#=
     ARGS[1] protein sequence file (fasta)
     ARGS[2] --domtout table from HMMER3.2
=#

function main(ARGS::Vector{String})
     PPRs = Dict{String, PPR}()
     #read --domtout table
     println("reading $(ARGS[2])")
     open(ARGS[2], "r") do domtfile
          for line in eachline(domtfile)
               startswith(line, "#") && continue
               fields = split(line)
               p = get(PPRs, fields[1], nothing)
               if isnothing(p)
                    p = PPR(fields[1], LongAA(""), Motif[], Motif[], Motif[])
                    PPRs[fields[1]] = p
               end
               addmotif(p, Motif(fields))
          end
     end
     println("read $(length(PPRs)) PPRs")

     #read fasta sequence file
     println("reading sequences from $(ARGS[1])")
     FASTA.Reader(open(ARGS[1])) do reader
          for record in reader
               p = get(PPRs, split(FASTA.identifier(record))[1], nothing)
               if !isnothing(p)
                    p.sequence = FASTA.sequence(LongAA, record)
               end
          end
     end

     #read valid motif combinations
     gapless_combos = Set{String}()
     open(joinpath(@__DIR__, "gapless_motif_combinations.txt"), "r") do gaplessfile
          for line in eachline(gaplessfile)
               push!(gapless_combos, line)
          end
     end
     gapped_combos = Set{String}()
     open(joinpath(@__DIR__, "motif_combinations.txt"), "r") do gappedfile
          for line in eachline(gappedfile)
               push!(gapped_combos, line)
          end
     end

     io_motifs = open(ARGS[2] * ".motifs.txt", "w")
     io_pprs = open(FASTA.Writer, ARGS[2] * ".pprs.fa")
     io_beads = open(ARGS[2] * ".beads.txt", "w")
     for ppr in values(PPRs)
          println(ppr.id)
          if (!isnothing(ppr.sequence) && !isempty(ppr.motifs))
               mergemotifs(ppr)
               beads = getbeststring(ppr, gapless_combos, gapped_combos)
               sobscore::Float64 = score(ppr.bestsob)
               #if (hasadjacentmotifs(ppr.bestsob) || hasDYW(ppr.bestsob))
               #if (sobscore >= 40 && (hasadjacentmotifs(ppr.bestsob) || hasDYW(ppr.bestsob)))
                    write(io_beads, join([ppr.id, string(length(ppr.sequence)), beads, guessclass(ppr), string(sobscore)], "\t"), "\n")
                    write(io_pprs, FASTA.Record(ppr.id, ppr.sequence))
                    writemotifs(io_motifs, ppr)
               #end
          end
     end
     close(io_motifs)
     close(io_pprs)
     close(io_beads)
end

main(ARGS)

end #module


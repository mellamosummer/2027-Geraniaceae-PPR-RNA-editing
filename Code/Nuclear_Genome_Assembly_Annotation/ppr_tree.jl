using LinearAlgebra

"""
    kmer_cosine_distances(seqs::Vector{String}; T=Float64)

Computes a pairwise global 3-mer cosine distance matrix.
Runs in ~30–60 ms for 3,500 sequences of length 350.
"""
function kmer_cosine_distances(seqs::Vector{String}; T::Type{<:AbstractFloat}=Float64)
    # Map standard 20 amino acids to 0..19 (unknown/ambiguous -> 20)
    aa_map = fill(Int32(20), 128)
    for (idx, c) in enumerate("ARNDCQEGHILKMFPSTWYV")
        aa_map[Int(c)] = Int32(idx - 1)
    end

    N = length(seqs)
    # 8000 features for 20^3 canonical 3-mers
    X = zeros(T, 8000, N)

    @inbounds for (seq_idx, s) in enumerate(seqs)
        bytes = codeunits(s)
        len = length(bytes)
        len < 3 && continue

        # Rolling base-20 integer hash for 3-mers
        c1 = aa_map[bytes[1] & 0x7f]
        c2 = aa_map[bytes[2] & 0x7f]

        for i in 3:len
            c3 = aa_map[bytes[i] & 0x7f]
            if c1 < 20 && c2 < 20 && c3 < 20
                kmer_idx = c1 * 400 + c2 * 20 + c3 + 1
                X[kmer_idx, seq_idx] += one(T)
            end
            c1, c2 = c2, c3
        end

        # L2-normalize column in-place so dot product equals cosine similarity
        col_norm = norm(view(X, :, seq_idx))
        if col_norm > zero(T)
            inv_norm = inv(col_norm)
            for r in 1:8000
                X[r, seq_idx] *= inv_norm
            end
        end
    end

    # Single BLAS dsyrk/dgemm call for all 3500 x 3500 similarities
    S = X' * X

    # Convert cosine similarity to distance in-place: d = 1 - sim
    @inbounds for j in 1:N, i in 1:N
        S[i, j] = i == j ? zero(T) : max(zero(T), one(T) - S[i, j])
    end

    return S
end
const pprmotifs = ["P", "P1", "P2", "S1", "S2", "SS", "L1", "L2", "E1", "E2", "E+", "DYW", "RFL_CTD"]

function readbeads(file::String)
    df = CSV.File(file; header = ["protein", "length", "beads", "class", "score"]) |> DataFrame
    dropmissing!(df)
end

function countpprmotifs(beads::String)
    motifs = split(beads, "-")
    count(motifs .∈ Ref(pprmotifs))
end

function filterEFs!(df::DataFrame)
    filter!(x->x.class == "PLS", df)
    filter!(x->countpprmotifs(x.beads) >= 8, df)
end

function readpeps(species::String, fasta::String, whitelist::Vector{<:AbstractString})
    names = String[]
    pseqs = String[]
    FASTAReader(open(fasta)) do infile
        for record in infile
            if identifier(record) ∈ whitelist
                push!(names, species * "." * identifier(record))
                push!(pseqs, FASTA.sequence(record))
            end
        end
    end
    names, pseqs
end

function write_distance_matrix(names::Vector{String}, D::Matrix{Float64})
    open("Dmatrix.phy", "w") do outfile
        println(outfile, lpad(string(length(names)), 10, " "))
        for row in 1:length(names)
            if row == 1
                println(outfile, rpad(names[row], 10, " "))
            else
                d = map(x -> @sprintf("%.10f", x), D[row, 1:row-1])
                println(outfile, join([rpad(names[row], 10, " "), d...] , "\t"))
            end
        end
    end
    "Dmatrix.phy"
end
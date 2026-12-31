const MAX_MOTIF_LENGTH = 60

mutable struct Motif
    hmm_start::Int
    hmm_end::Int
    alignment_start::Int
    alignment_end::Int
    inferred_start::Int
    inferred_end::Int
    score::Float64
    type::String
    hidden::Bool
    function Motif(a::Int, b::Int, c::Int, d::Int, e::Int, f::Int, g::Float64, h::String, i::Bool)
        new(a, b, c, d, e, f, g, h, i)
    end
    function Motif(fields::Vector{SubString{String}})
        new(parse(Int, fields[16]), parse(Int, fields[17]), parse(Int, fields[18]), parse(Int, fields[19]), 0, 0, parse(Float64, fields[14]), fields[4], false)
    end
end

function inferstart(m::Motif, limit::Int)::Bool
    m.inferred_start = m.alignment_start-(m.hmm_start-1);
    if m.inferred_start < limit
        m.inferred_start = limit
        return false
    else 
        return true
    end
end

function inferend(m::Motif, limit::Int)
    m.inferred_end = limit
end

function motiflength(m::Motif)
    return m.hmm_end + Cextension(m);
end

function Nextension(m::Motif)
    return m.alignment_start - m.inferred_start
end

function Cextension(m::Motif)
    return m.inferred_end - m.alignment_end
end

canonicallengths = Dict("P" => 35, "P1" => 35, "P2" => 35, "S1" => 31, "S2" => 32, "SS" => 31, "L1" => 35, "L2" => 36, "LL" => 51,
    "E1" => 34, "E2" => 34, "DYW" => 136, "KPAKA" => 135, "Smr" => 80, "RFL_CTD" => 82)

function hmmcoverage(m::Motif)::Float64
    return m.hmm_end/canonicallengths[m.type]
end

function motiftype(m::Motif)::String
    if m.type == "DYW"
        return hmmcoverage(m) < 0.97 ? "E+" : "DYW"
    elseif m.type == "KPAKA"
        return hmmcoverage(m) < 0.97 ? "E+:KP" : "DYW:KP"
    end
    return m.type
end

function inferiormotif(m1::Motif, m2::Motif)::Motif
    if (m1.type == "DYW" && m2.type == "KPAKA")
        if (-0.45522599 * m1.score + 0.52263719 * m2.score - 5.28553775 > 0) #SVM model
            return m1
        else 
            return m2
        end
    elseif (m1.type == "KPAKA" && m2.type == "DYW")
        if (-0.45522599 * m2.score + 0.52263719 * m1.score - 5.28553775 > 0)
            return m2
        else
            return m1
        end
    elseif m1.score > m2.score
        return m2
    else
        return m1
    end
end


StringOfBeads = Vector{Motif}

function canaddmotif(s::StringOfBeads, m::Motif)::Bool
    #m.hidden && return false
    last(s).alignment_end >= m.alignment_start && return false
    return true
end

function hasadjacentmotifs(s::StringOfBeads)::Bool
    length(s) < 2 && return false
    for (i, m1) in enumerate(s)
        i == length(s) && break
        m2 = s[i+1]
        m2.inferred_start == m1.inferred_end + 1 && return true
    end
    return false
end

function hasDYW(s::StringOfBeads)
    for m in s
        (m.type == "KPAKA" || startswith(m.type, "DYW")) && return true
    end
    return false
end

function score(s::StringOfBeads)::Float64
    total = 0.0
    for m in s
        total += m.score
    end
    return total
end

function isvalid(s::StringOfBeads, gapless_combos::Set{String}, gapped_combos::Set{String})::Bool
    for (i, m1) in enumerate(s)
        i == length(s) && break
        m2 = s[i + 1]
        combo = m1.type * "." * m2.type
        #println(combo, ' ', combo ∉ gapless_combos)
        combo ∉ gapless_combos && return false
    end
    gap = Motif(0,0,0,0,0,0,0.0,"-",false)
    term = Motif(0,0,0,0,0,0,0.0,"*",false)
    for (i, m2) in enumerate(s)
        if i == 1
            m1 = term
        else
            m1 = s[i - 1]
        end
        if i == length(s)
            m3 = term
        else
            m3 = s[i + 1]
        end
        if (m1 != gap && m1.inferred_end + 30 < m2.inferred_start)
            m3 = m2
            m2 = gap
            if (m1 != gap && m1.inferred_end + 60 < m3.inferred_start)
                m3 = gap #double gap
            end
        end
        if (m2 != gap && m3 != gap && m2.inferred_end + 8 < m3.inferred_start)
            m3 = gap
        end
        combo = join([m1.type, m2.type, m3.type], ".")
        combo ∉ gapped_combos && return false
    end
    return true
end

function hasmotiftype(s::StringOfBeads, t::String)::Bool
    return length(findall(x -> x.type == t, s)) > 0 ? true : false
end

function beads(s::StringOfBeads)::String
    buffer = ""
    p = 1
    for m in s
        gap = m.inferred_start - p
        if gap > 0
            buffer *= string(gap) * "-"
        end
        p = m.inferred_end + 1
        buffer *= motiftype(m)
        if m ≠ last(s)
            buffer *= "-"
        end
    end
    buffer *= "-?"
    return buffer
end

function get_alignments(organelle_dir::String)
    alis = Dict{String, Dict}()
    refs = Dict{String, String}()
    alifiles = filter!(x -> endswith(x, ".ali"), readdir(joinpath(organelle_dir, "cdnas"); join = true))
    for f in alifiles
        gene = first(split(basename(f), "."))
        ali = Dict{String, LongDNA{4}}()
        FASTAReader(open(f)) do infa
            for r in infa
                id = identifier(r)
                species, segment, genename, copy = parse_id(id)
                ali[id] = sequence(LongDNA{4}, r)
            end
        end
        alis[gene] = ali
        potential_refs = collect(keys(ali))
        ref = findfirst(x -> startswith(x, "A_thaliana"), potential_refs)
        if isnothing(ref); ref = findfirst(x -> startswith(x, "F_sonchifolia"), potential_refs); end
        if isnothing(ref); ref = findfirst(x -> startswith(x, "M_villosus"), potential_refs); end
        if ~isnothing(ref)
            refs[gene] = potential_refs[ref]
        else
            println("No ref sequence for $gene")
            delete!(alis, gene)
        end
    end
    alis, refs
end

function get_annotations(organelle_dir::String)
    annotations = Dict{String, ChloeAnnotation}()
    annfiles = filter!(x -> endswith(x, ".chloe"), readdir(joinpath(organelle_dir, "annotations"); join = true))
    for annfile in annfiles
        species = first(split(basename(annfile), "."))
        annotations[species] = deserialize(annfile)
    end
    annotations
end

function pos2cdspos(gene::Vector{Chloe2M.Feature}, segment::Chloe2M.Segment, position::Int, segment_lengths::Dict{Chloe2M.Segment, Int})
    cdspos = 0
    for exon in gene
        exon.type == "CDS" || continue
        pathposition = position
        for s in exon.path
            if s ≠ segment
                pathposition += segment_lengths[s]
            elseif s == segment && pathposition ∈ range(start = exon.start, length = exon.length)
                return cdspos + pathposition - exon.start + 1
            end
        end
        cdspos += exon.length
    end
    return nothing
end

function cdspos2alipos(alis::Dict{String, Dict}, genename::AbstractString, cds::AbstractString, cdspos::Int)
    geneali = alis[genename]
    if ~haskey(geneali, cds)
        println(genename, "\t", cds, "\t", cdspos)
    end
    seq = geneali[cds]
    ntcount = 0
    poscount = 0
    while ntcount < cdspos
        poscount += 1
        if poscount > length(seq); println("cdspos2alipos: $cdspos beyond end of $cds"); end
        seq[poscount] == DNA_Gap && continue
        ntcount += 1
    end
    poscount
end

function alipos2cdspos(alis::Dict{String, Dict}, genename::AbstractString, cds::AbstractString, alipos::Int)
    geneali = alis[genename]
    seq = geneali[cds]
    aacount = 0
    poscount = 0
    while poscount < alipos
        poscount += 1
        if poscount > length(seq); println("alipos2cdspos: $alipos beyond end of $cds"); end
        seq[poscount] == DNA_Gap && continue
        aacount += 1
    end
    aacount
end

function cdspos2refpos(alis::Dict{String, Dict}, refs::Dict{String, String}, genename::AbstractString, cds::AbstractString, cdspos::Int)
    #get alignedpos from aligned sequence
    alipos = cdspos2alipos(alis, genename, cds, cdspos)
    #getrefpos from aligned ref sequence
    if haskey(refs, genename)
        return alipos2cdspos(alis, genename, refs[genename], alipos)
    else
        println("$cds not in refs")
        return nothing
    end
end

function siteid(alis::Dict{String, Dict}, refs::Dict{String, String}, cds::AbstractString, cdspos::Int)
    #println(species, "\t", cds, "\t", cdspos)
    species, segment, genename, copyno = parse_id(cds)
    codonbase = mod1(cdspos, 3)
    #println("codonbase: ", codonbase)
    refpos = cdspos2refpos(alis, refs, genename, cds, cdspos)
    #println("refpos: ", refpos)
    if isnothing(refpos)
        println("No refpos found for $cds $cdspos")
        return missing
    end
    ref_species, ref_path, ref_genename, ref_copy = parse_id(refs[genename])
    refseq = ungap(alis[genename][refs[genename]])
    length(intersect(refpos - codonbase + 1:refpos - codonbase + 3, 1:length(refseq))) < 3 && return missing
    edited_codon = refseq[refpos - codonbase + 1:refpos - codonbase + 3]
    if edited_codon[codonbase] ≠ DNA_T
        #println("site does not match a T in reference: $cds $cdspos")
        return missing
    end
    edited_aa = translate(edited_codon)
    unedited_codon = copy(edited_codon)
    unedited_codon[codonbase] = DNA_C
    unedited_aa = translate(unedited_codon)
    genename * "eU" * string(refpos) * string(unedited_aa) * string(edited_aa)
end

function label_sites(organelle_dir::String)
    organelle = basename(organelle_dir) == "mitochondria" ? "mt" : "cp"
    labelled_sites = Dict{String, DataFrame}()
    alis, refs = get_alignments(organelle_dir)
    for chloefile in filter!(x -> endswith(x, ".chloe"), readdir(joinpath(organelle_dir, "annotations"); join = true))
        chloe = deserialize(chloefile)
        genes = chloe.annotations
        species = first(split(basename(chloefile), "."))
        println("labelling editing sites in $(basename(organelle_dir)) in $species...")
        editfile = joinpath(RESULTS_DIR, "mapping", "edit_sites", "$species.editing.tsv")
        isfile(editfile) || continue
        edits = CSV.File(editfile) |> DataFrame
        filter!(x -> x.organelle == organelle, edits)
        vsiteid = Vector{Union{Missing, String}}()
        for edit in eachrow(edits)
            cds = nothing
            cdspos = nothing
            segment = Segment(edit.segment)
            for (i, gene) in enumerate(genes)
                haskey(refs, Chloe2M.gene(first(gene))) || continue
                first(gene).type == "CDS" || continue
                cdspos = pos2cdspos(gene, segment, edit.position, chloe.gfa.lengths)
                if ~isnothing(cdspos)
                    cds = seqname(species, Chloe2M.contigid(first(gene)), Chloe2M.gene(first(gene)), i)
                    break
                end
            end
            if isnothing(cds) || isnothing(cdspos)
                push!(vsiteid, missing)
            else    
                push!(vsiteid, siteid(alis, refs, cds, cdspos))
            end
        end
        edits.siteid = vsiteid
        labelled_sites[species] = dropmissing!(edits, :siteid)
    end
    labelled_sites
end

const UNALIGNED = Int8(-4)
const T_IN_GENOME = Int8(-3)
const SIGNIFICANT_UNEDITED = Int8(-2)
const NOT_SIGNIFICANT_UNEDITED = Int8(-1)
const NO_READS = Int8(0)
const NOT_SIGNIFICANT_EDITED = Int8(2)
const SIGNIFICANT_EDITED = Int8(4)

function unedited_references(organelle_dir::String)
    unedited = Dict{String, GFA}()
    uneditedgfas = filter!(x -> endswith(x, ".gfa"), readdir(joinpath(organelle_dir, "gfas"); join = true))
    for gfafile in uneditedgfas
        species = first(split(basename(gfafile), "."))
        gfa = readGFA(gfafile)
        unedited[species] = gfa
    end
    unedited
end

function getbaseatsite(organelle_dir::String, alis::Dict{String, Dict}, refs::Dict{String, String}, species::String, site::String)
    annotations = get_annotations(organelle_dir)[species].annotations
    unedited_refs = unedited_references(organelle_dir)[species]

    m = match(r"([A-Za-z0-9]+)eU([0-9]+)[A-Z][A-Z*]$", site)
    if isnothing(m); println(site);end
    genename = m.captures[1]
    refpos = parse(Int, m.captures[2])
    ref = refs[genename]
    alipos = cdspos2alipos(alis, genename, ref, refpos)
    ali = alis[genename]
    species_genes = filter(x -> startswith(x, species), keys(ali))
    isempty(species_genes) && return missing
    #bit dicey here as there may be multiple non-identical genes in the species
    bases_at_site = DNA[]
    for species_gene in species_genes
        myspecies, mypath, mygenename, mycopyno  = parse_id(species_gene)
        my_gene_idx = findfirst(
            x -> Chloe2M.gene(x) == mygenename && Chloe2M.contigid(first(x)) == mypath,
            annotations
        )
        isnothing(my_gene_idx) && continue
        myseq = Chloe2M.splice(annotations[my_gene_idx], unedited_refs.seqs)
        cdspos = alipos2cdspos(alis, genename, species_gene, alipos)
        cdspos ∉ 1:length(myseq) && continue
        push!(bases_at_site, myseq[cdspos])
    end
    isempty(bases_at_site) && return missing
    if any(x -> x == DNA_C, bases_at_site)
        return DNA_C
    elseif any(x -> x == DNA_T, bases_at_site)
        return DNA_T
    else
        return first(bases_at_site)
    end
end

function count_sites(labelled_sites::Dict{String, DataFrame})
    counts = Dict{String, Int}()
    for df in values(labelled_sites)
        edited = filter(x -> x.binomial_edited < 0.05, df)
        for site in eachrow(edited)
            ismissing(site.siteid) && continue
            if haskey(counts, site.siteid)
                counts[site.siteid] = counts[site.siteid] + 1
            else
                counts[site.siteid] = 1
            end
        end
    end
    counts
end

function write_orthosites(organelle_dir::String, labelled_sites::Dict{String, DataFrame})
    organelle = basename(organelle_dir) == "mitochondria" ? "mt" : "cp"
    alis, refs = get_alignments(organelle_dir)
    site_counts = count_sites(labelled_sites)
    #filter!(x -> x[2] > 1, site_counts) #optionally filter based on number of species with site
    orthosites = sort(collect(keys(site_counts)))
    
    orthositedf = DataFrame(siteid = orthosites, A_thaliana = fill(Int8(0), length(orthosites)), G_flanaganii = fill(Int8(0), length(orthosites)), G_radlkoferi = fill(Int8(0), length(orthosites)), G_sutherlandii = fill(Int8(0), length(orthosites)),
     F_sonchifolia = fill(Int8(0), length(orthosites)), M_villosus = fill(Int8(0), length(orthosites)), P_citronellum = fill(Int8(0), length(orthosites)),
     G_rotundifolium = fill(Int8(0), length(orthosites)), G_robertianum = fill(Int8(0), length(orthosites)), G_pratense = fill(Int8(0), length(orthosites)), G_molle = fill(Int8(0), length(orthosites)), G_dissectum = fill(Int8(0), length(orthosites)),
      G_maculatum = fill(Int8(0), length(orthosites)), E_cicutarium = fill(Int8(0), length(orthosites)), E_maritimum = fill(Int8(0), length(orthosites)), E_moschatum = fill(Int8(0), length(orthosites)), )
    
    for species in names(orthositedf)[2:end]
        println("identifying orthosites in $(basename(organelle_dir)) in $species...")
        for site in orthosites
            baseatsite = getbaseatsite(organelle_dir, alis, refs, species, site)
            if ismissing(baseatsite)
                orthositedf[orthositedf.siteid .== site, Symbol(species)] .= UNALIGNED
            elseif baseatsite == DNA_A || baseatsite == DNA_G
                orthositedf[orthositedf.siteid .== site, Symbol(species)] .= UNALIGNED
            elseif baseatsite == DNA_T
                orthositedf[orthositedf.siteid .== site, Symbol(species)] .= T_IN_GENOME
            else
                species == "E_maritimum" && continue
                df = labelled_sites[species]
                matched_sites = df[df.siteid .== site, :]
                for ms in eachrow(matched_sites)
                    if ms.binomial_edited < 0.05
                        orthositedf[orthositedf.siteid .== site, Symbol(species)] .= SIGNIFICANT_EDITED
                    elseif ms.binomial_unedited < 0.05
                        orthositedf[orthositedf.siteid .== site, Symbol(species)] .= SIGNIFICANT_UNEDITED
                    elseif ms.edited > ms.total/100
                        orthositedf[orthositedf.siteid .== site, Symbol(species)] .= NOT_SIGNIFICANT_EDITED
                    else
                        orthositedf[orthositedf.siteid .== site, Symbol(species)] .= NOT_SIGNIFICANT_UNEDITED
                    end
                end
            end
        end
    end
    CSV.write(joinpath(RESULTS_DIR, "mapping", "edit_sites", "$organelle.orthosites.tsv"), orthositedf; delim = "\t")
    orthositedf
end
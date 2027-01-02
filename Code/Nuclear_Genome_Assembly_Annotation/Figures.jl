
const  mt_color = colorant"#5E1E0E"
const  cp_color = colorant"#2B7D46" # darkened from #3DA35D for text contrast on white
    
function figure_table_pls_summary()
    summary = DataFrame(haplotype=String[],PPRs=Int[],P=Int[],Pmt=Int[],Pcp=Int[],PLS=Int[],PLSmt=Int[],PLScp=Int[])
    beads_files = filter!(x->endswith(x, "beads.txt"), readdir(joinpath(RESULTS_DIR, "hmmer"); join = true))
    for beads in beads_files
        hap = basename(beads)[1:end-17]
        mybeads = readbeads(beads)
        mypreds = readpreds(joinpath(RESULTS_DIR, "predotar", "$hap.pred"))
        df = innerjoin(mybeads, mypreds; on = :protein => :Seq)
        p = filter(x -> x.class == "P", df)
        pls = filter(x -> x.class == "PLS", df)
        push!(summary, (hap, nrow(df), nrow(p), count(occursin.("mito",p.Prediction)), count(occursin.("plast",p.Prediction)), nrow(pls), count(occursin.("mito",pls.Prediction)), count(occursin.("plast",pls.Prediction))))
    end
    summary = summary[[1,16,9,20,5,6,4,2,3,17,18,12,13,7,8,19,10,11,14,15,21,22], :]

    CSV.write(joinpath(RESULTS_DIR, "Tables", "Table_PPR_summary.tsv"), summary; delim = "\t")

    tbl = (
        cat    = repeat(1:nrow(summary), inner = 2),
        values = collect(Iterators.flatten(zip(summary.PLSmt ./ summary.PPRs, summary.PLScp ./ summary.PPRs))),
        grp    = repeat(1:2, outer = nrow(summary)),
    )

    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 80mm))
        ax = Axis(fig[1, 1], xticks = (1:nrow(summary), summary.haplotype), xticklabelsize = 7pt, yticklabelsize = 6pt,
             ylabel = "proportion of total PPRs", ylabelsize = 8pt, yticklabelpad = -5)
        colors = [mt_color cp_color]
        barplot!(ax,tbl.cat,tbl.values;dodge = tbl.grp, color = colors[tbl.grp])
        save(joinpath(RESULTS_DIR, "Figures", "Figure_PPR_summary.svg"), fig)
    end
end

function figure_pls_orthogroups(haplotype_ogs::DataFrame)
    location_order = Dict(1 => 1, 3 => 2, 2 => 3)
    location_sorted = sort(haplotype_ogs, order(:location; by = x -> get(location_order, x, typemax(Int))))
    m = zeros(nrow(location_sorted), ncol(location_sorted)-4)
    for (r, row) in enumerate(eachrow(location_sorted)), col in 1:ncol(location_sorted)-4
        if row[col] > 0; m[r, col] = row.location; end
    end
    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 226mm))
        ax = Axis(fig[1, 1], xticks = (1:ncol(haplotype_ogs)-4, names(haplotype_ogs)[1:end-4]), xticklabelsize = 7pt, yticklabelsize = 7pt,
             xlabel = "haplotypes", xlabelsize = 8pt, ylabel = "orthogroups", ylabelsize = 8pt)

        heatmap!(ax, m'; colormap = [:white, mt_color, cp_color, :silver],)
        
        save(joinpath(RESULTS_DIR, "Figures", "Figure_PLS_orthogrups.svg"), fig)
    end
end

function figure_known_PLS_orthogroups(haplotype_ogs::DataFrame)
    knownEFs = filter(x -> x.knownEF ≠ "", haplotype_ogs)
    location_sorted = sort(knownEFs, [:organelle, :knownEF])
    m = zeros(nrow(location_sorted), ncol(location_sorted)-4)
    for (r, row) in enumerate(eachrow(location_sorted)), col in 1:ncol(location_sorted)-4
        if row[col] > 0; m[r, col] = row.location; end
    end
    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 226mm))
        ylabels = rich.(location_sorted[location_sorted.organelle .== "Chloroplast", :knownEF], color = cp_color)
        append!(ylabels, rich.(location_sorted[location_sorted.organelle .== "Mitochondria", :knownEF], color = mt_color))

        ax = Axis(fig[1, 1], xticks = (1:ncol(location_sorted)-4, names(location_sorted)[1:end-4]), xticklabelsize = 7pt,
                yticks = (1:nrow(location_sorted), ylabels), yticklabelsize = 7pt, yreversed = true,
                xlabel = "haplotypes", xlabelsize = 8pt, ylabel = "orthogroups", ylabelsize = 8pt)

        heatmap!(ax, m'; colormap = [:white, mt_color, cp_color, :silver])
        
        save(joinpath(RESULTS_DIR, "Figures", "Figure_known_PLS_orthogroups.svg"), fig)
    end
end

function ticklabel_width(label, ax::Axis; axis::Symbol = :y)
    font_attr = axis == :y ? ax.yticklabelfont[] : ax.xticklabelfont[]
    size_attr = axis == :y ? ax.yticklabelsize[] : ax.xticklabelsize[]

    font = Makie.to_font(Makie.theme(:fonts), font_attr)
    bounds = CairoMakie.Makie.text_bb(
        String(label),
        font,
        Float32(size_attr),
    )
    return widths(bounds)[1]
end

# Maps (x_data, y_data) in an Axis directly to fig.scene pixel coordinates
function exact_fig_point(ax, x_data, y_data)
    return lift(ax.scene.viewport, ax.finallimits) do vp, lims
        nx = (x_data - lims.origin[1]) / lims.widths[1]
        ny = (y_data - lims.origin[2]) / lims.widths[2]

        if ax.xreversed[]
            nx = 1.0 - nx
        end
        if ax.yreversed[]
            ny = 1.0 - ny
        end

        px = vp.origin[1] + nx * vp.widths[1]
        py = vp.origin[2] + ny * vp.widths[2]
        return Point2f(px, py)
    end
end

function figure_known_PLS_known_sites(haplotype_ogs::DataFrame)

    function draw_connections(pprs, sites, axL, axR)
        for (i, ppr) in enumerate(pprs.knownEF)
            row_l = i
            rows_r = findall( ==(ppr), sites.name)
            if isempty(rows_r)
                println(ppr)
            end
            median_row_r = median(rows_r)
            # Because axBL has xreversed = true, its RIGHT spine is at x = 0.5!
            # axBR does not have xreversed, so its LEFT spine is also at x = 0.5.
            p1_spine = exact_fig_point(axL, 0.5, row_l)
            p2_spine = exact_fig_point(axR, 0.5, median_row_r)

            # Exact distance from spine to outer edge of each label
            pad_bl = axL.yticklabelpad[] + max_protein_label_width + 4
            pad_br = axR.yticklabelpad[] + max_site_label_width + 4

            pts = lift(p1_spine, p2_spine) do a, b
                [a + Point2f(pad_bl, 0), b - Point2f(pad_br, 0)]
            end

            lines!(fig.scene, pts, color = :silver, linewidth = 1.0)

            if length(rows_r) > 1
                top = exact_fig_point(axR, 0.5, first(rows_r))
                bottom = exact_fig_point(axR, 0.5, last(rows_r))
                pts = lift(top, bottom) do a, b
                    [a - Point2f(pad_br, 0), b - Point2f(pad_br, 0)]
                end
                lines!(fig.scene, pts, color = :silver, linewidth = 1.0)
            end
        end
    end

    haplotypedf = filter(x -> x.knownEF ≠ "", haplotype_ogs)
    speciesdf = select(haplotypedf, [:organelle, :knownEF, :A_thaliana, :G_radlkoferi, :G_flanaganii,:G_sutherlandii, :E_maritimum, :G_rotundifolium])
    speciesdf.E_moschatum = Int.(haplotypedf.E_moschatum_hap1 .| haplotypedf.E_moschatum_hap2 .> 0)
    speciesdf.E_cicutarium = Int.(haplotypedf.E_cicutarium_hap1 .| haplotypedf.E_cicutarium_hap2 .> 0)
    speciesdf.G_robertianum = Int.(haplotypedf.G_robertianum_hap1 .| haplotypedf.G_robertianum_hap2 .> 0)
    speciesdf.G_molle = Int.(haplotypedf.G_molle_hap1 .| haplotypedf.G_molle_hap2 .> 0)
    speciesdf.G_dissectum = Int.(haplotypedf.G_dissectum_hap1 .| haplotypedf.G_dissectum_hap2 .> 0)
    speciesdf.G_pratense = Int.(haplotypedf.G_pratense_hap1 .| haplotypedf.G_pratense_hap2 .> 0)
    speciesdf.G_maculatum = Int.(haplotypedf.G_maculatum_hap1 .| haplotypedf.G_maculatum_hap2 .> 0)
    speciesdf.P_citronellum = Int.(haplotypedf.P_citronellum_hap1 .| haplotypedf.P_citronellum_hap2 .> 0)
    transform!(speciesdf, 3:ncol(speciesdf) .=> ByRow(>(0)), renamecols=false)
    transform!(speciesdf, 3:ncol(speciesdf) => ByRow(+) => :presence_count)
    sort!(speciesdf, :presence_count)
    mt_pprs = filter(x -> x.organelle == "Mitochondria", speciesdf)
    mt_sort_order = Dict(val => i for (i, val) in enumerate(mt_pprs.knownEF))
    cp_pprs = filter(x -> x.organelle == "Chloroplast", speciesdf)
    cp_sort_order = Dict(val => i for (i, val) in enumerate(cp_pprs.knownEF))

    known_sites = CSV.File(joinpath(DATA_DIR, "known_PPRs_and_sites", "known_CDS_sites.tsv")) |> DataFrame
    ORGANELLE_RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "Results", "Organellar_genome_assembly_annotation"))
    mt_edits = CSV.File(joinpath(ORGANELLE_RESULTS_DIR, "mapping", "edit_sites", "mt.orthosites.tsv"); delim = "\t") |> DataFrame
    mt_sites = innerjoin(known_sites, mt_edits; on = :siteid)
    filter!(x -> x.name ∈ mt_pprs.knownEF, mt_sites)
    filter!(x -> x.knownEF ∈ mt_sites.name, mt_pprs)
    sort!(mt_sites; by = x -> get(mt_sort_order, x, typemax(Int)))
    cp_edits = CSV.File(joinpath(ORGANELLE_RESULTS_DIR, "mapping", "edit_sites", "cp.orthosites.tsv"); delim = "\t") |> DataFrame
    cp_sites = innerjoin(known_sites, cp_edits; on = :siteid)
    filter!(x -> x.name ∈ cp_pprs.knownEF, cp_sites)
    filter!(x -> x.knownEF ∈ cp_sites.name, cp_pprs)
    sort!(cp_sites; by = x -> get(cp_sort_order, x, typemax(Int)))

    species_order = ["A_thaliana", "G_radlkoferi", "G_flanaganii", "G_sutherlandii", "E_moschatum", "E_maritimum", "E_cicutarium", "G_robertianum",
                    "G_molle", "G_dissectum", "G_rotundifolium", "G_pratense", "G_maculatum", "P_citronellum"]

    fig = Figure(size = (170mm, 226mm))
    rowsize!(fig.layout, 1, Auto(nrow(cp_pprs)/(nrow(mt_pprs)+12)))
    axTL = Axis(fig[1, 1],
        xticks = (1:14, names(select(cp_pprs, species_order))),
        xticklabelsvisible = false,
        xticksvisible = false,
        yaxisposition = :right,
        yticks = (1:nrow(cp_pprs), cp_pprs.knownEF),
        yticksvisible = false,
        yticklabelalign = (:left, :center),
        yticklabelfont = :italic,
        yticklabelsize = 10,
        xreversed = true,
        yreversed = true
    )
    hidespines!(axTL)
    heatmap!(axTL, Matrix(select(cp_pprs, species_order))';
        colormap = [:white, cp_color],
        colorrange = (0, 1)
    )

    axBL = Axis(fig[2, 1],
        xticks = (1:14, names(select(mt_pprs, species_order))),
        xticklabelrotation = π/2,
        xticklabelalign = (:right, :center),
        yaxisposition = :right,
        yticks = (1:nrow(mt_pprs), mt_pprs.knownEF),
        xticksvisible = false,
        yticksvisible = false,
        yticklabelalign = (:left, :center),
        xticklabelfont = :italic,
        yticklabelfont = :italic,
        xticklabelsize = 12,
        yticklabelsize = 10,
        xreversed = true,
        yreversed = true
    )
    hidespines!(axBL)
    heatmap!(axBL, Matrix(select(mt_pprs, species_order))';
        colormap = [:white, mt_color],
        colorrange = (0, 1)
    )

    axTR = Axis(fig[1, 2],
    xticks = (1:14, names(select(cp_sites, species_order))),
    xticklabelsvisible = false,
    xticksvisible = false,
    yticks = (1:nrow(cp_sites), cp_sites.siteid),
    yticksvisible = false,
    yticklabelalign = (:right, :center),
    yticklabelfont = :italic,
    yticklabelsize = 9,
    yreversed = true
    )
    hidespines!(axTR)
    heatmap!(axTR, Matrix(select(cp_sites, species_order))';
        colormap = [:white, :silver, cp_color],
        colorrange = (-1, 1)
    )

    axBR = Axis(fig[2, 2],
    xticks = (1:14, names(select(mt_sites, species_order))),
    xticklabelfont = :italic,
    xticklabelrotation = π/2,
    xticksvisible = false,
    yticks = (1:nrow(mt_sites), mt_sites.siteid),
    yticksvisible = false,
    yticklabelalign = (:right, :center),
    yticklabelfont = :italic,
    xticklabelsize = 12,
    yticklabelsize = 9,
    yreversed = true
    )
    hidespines!(axBR)
    heatmap!(axBR, Matrix(select(mt_sites, species_order))';
        colormap = [:white, :silver, mt_color],
        colorrange = (-1, 1)
    )

    # Add extra column gap so the two sets of y-axis labels and the connecting line have room
    colgap!(fig.layout, 1, 40)
    max_protein_label_width = 0
    for protein in cp_pprs.knownEF
        max_protein_label_width = max(max_protein_label_width, ticklabel_width(protein, axTL))
    end
    for protein in mt_pprs.knownEF
        max_protein_label_width = max(max_protein_label_width, ticklabel_width(protein, axBL))
    end
    max_site_label_width = 0
    for siteid in cp_sites.siteid
        max_site_label_width = max(max_site_label_width, ticklabel_width(siteid, axTR))
    end
    for siteid in mt_sites.siteid
        max_site_label_width = max(max_site_label_width, ticklabel_width(siteid, axBR))
    end
    max_protein_label_width, max_site_label_width
    draw_connections(cp_pprs, cp_sites, axTL, axTR)
    draw_connections(mt_pprs, mt_sites, axBL, axBR)

    save(joinpath(RESULTS_DIR, "Figures", "Figure_known_PLS_known_sites.svg"), fig)
end
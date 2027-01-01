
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
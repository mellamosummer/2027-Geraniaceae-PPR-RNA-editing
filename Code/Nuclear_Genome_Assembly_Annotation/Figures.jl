
function readpreds(file::String)
    println(file)
    df = CSV.File(file; header=6, footerskip=2) |> DataFrame
    dropmissing!(df)
    select(df, [:Seq, :Prediction])
end


function figure_pls_summary()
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

    println(summary)

    tbl = (
        cat    = repeat(1:nrow(summary), inner = 2),
        values = collect(Iterators.flatten(zip(summary.PLSmt ./ summary.PPRs, summary.PLScp ./ summary.PPRs))),
        grp    = repeat(1:2, outer = nrow(summary)),
    )

    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 80mm))
        ax = Axis(fig[1, 1], xticks = (1:nrow(summary), summary.haplotype), xticklabelsize = 7pt, yticklabelsize = 6pt,
             ylabel = "proportion of total PPRs", ylabelsize = 8pt, yticklabelpad = -5)
        colors = [:sandybrown :lightgreen]
        barplot!(ax,tbl.cat,tbl.values;dodge = tbl.grp, color = colors[tbl.grp])
        save(joinpath(RESULTS_DIR, "Figures", "Figure_PPR_summary.svg"), fig)
    end
end
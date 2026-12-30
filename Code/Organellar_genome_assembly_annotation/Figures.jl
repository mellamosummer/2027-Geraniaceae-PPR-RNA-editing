const systematic_names = Dict(
    "atpF_2" => "atpFi145g2",
    "clpP1_2" => "clpPi71g2",
    "clpP1_4" => "clpPi363g2",
    "ndhA_2" => "ndhAi553g2",
    "ndhB_2" => "ndhBi726g2",
    "petB_2" => "petBi6g2",
    "petD_2" => "petDi8g2",
    "rpl2_2" => "rpl2i391g2",
    "rpl16_2" => "rpl16i9g2",
    "rpoC1_2" => "rpoC1i432g2",
    "rps12_2" => "rps12i114g2",
    "rps12_4" => "rps12i346g2",
    "rps16_2" => "rps16i40g2",
    "pafI_2" => "pafIi124g2",
    "pafI_4" => "pafIi354g2",
    "trnA-UGC_2" => "trnAi38g2",
    "trnG-UCC_2" => "trnGi23g2",
    "trnI-GAU_2" => "trnIi37g2",
    "trnK-UUU_2" => "trnKi37g2",
    "trnL-UAA_2" => "trnLi35g1",
    "trnV-UAC_2" => "trnVi39g2",
    "ccmFC_2" => "ccmFci829g2",
    "cox2_2" => "cox2i373g2",
    "cox2_4" => "cox2i691g2",
    "nad1_2" => "nad1i394g2",
    "nad1_4" => "nad1i477g2",
    "nad1_6" => "nad1i669g2",
    "nad1_8" => "nad1i728g2",
    "nad2_2" => "nad2i156g2",
    "nad2_4" => "nad2i542g2",
    "nad2_6" => "nad2i709g2",
    "nad2_8" => "nad2i1282g2",
    "nad4_2" => "nad4i461g2",
    "nad4_4" => "nad4i976g2",
    "nad4_6" => "nad4i1399g2",
    "nad5_2" => "nad5i230g2",
    "nad5_4" => "nad5i1455g2",
    "nad5_6" => "nad5i1477g2",
    "nad5_8" => "nad5i1872g2",
    "nad7_2" => "nad7i140g2",
    "nad7_4" => "nad7i209g2",
    "nad7_6" => "nad7i676g2",
    "nad7_8" => "nad7i917g2",
    "rpl2_2" => "rpl2i917g2",
    "rps3_2" => "rps3i74g2",
    "rps10_2" => "rps10i235g2"
)

function read_templates(organelle::String)
    templates = CSV.File(joinpath(DATA_DIR, organelle * "_genomes", "templates.tsv")) |> DataFrame
    cdsdf = filter(x -> x.feature == "CDS", templates)
    genes = unique(cdsdf.gene)
    intronsdf = filter!(x -> x.feature == "intron", templates)
    introns = unique!(intronsdf.gene .* "_" .* chop.(intronsdf.order))
    genes, introns
end

function presence_absence(annotations_dir, genes, introns)
    infiles = filter!(x -> endswith(x, ".chloe"), readdir(annotations_dir, join = true))
    genesdf = DataFrame(gene = genes)
    intronsdf = DataFrame(intron = introns)
    for chloe in infiles
        species = first(split(basename(chloe), "."))
        annotation = deserialize(chloe)
        genesdf[!, species] = falses(nrow(genesdf))
        intronsdf[!, species] = falses(nrow(intronsdf))
        for g in annotation.annotations
            genename = Chloe2M.gene(g)
            if genename ∈ genes
                genesdf[genesdf.gene .== genename, species] .= true
            end
            for f in g
                f.type == "intron" || continue
                for part in f.queryparts
                    intronsdf[startswith.(part, intronsdf.intron), species] .= true
                end
            end
        end
    end
    genesdf, intronsdf
end

# single column format
function figure_genes_and_introns()
    mt_genes, mt_introns = read_templates("mitochondrial")
    mt_genes_pa, mt_introns_pa = presence_absence(joinpath(RESULTS_DIR, "mitochondria", "annotations"), mt_genes, mt_introns)
    cp_genes, cp_introns = read_templates("plastid")
    cp_genes_pa, cp_introns_pa = presence_absence(joinpath(RESULTS_DIR, "plastids", "annotations"), cp_genes, cp_introns)

    mt_intron_names = [systematic_names[n] for n in mt_introns_pa.intron]
    cp_intron_names = [systematic_names[n] for n in cp_introns_pa.intron]

    with_theme(custom_theme) do
        fig = Figure(size = (500, 1400))
        axL = Axis(fig[1, 1], yticks = (1:nrow(mt_genes_pa), mt_genes_pa.gene), yticklabelsize = 9)
        heatmap!(axL, Matrix(Int.(select(mt_genes_pa, species_order)))';
            colormap = [:white, :red3],
            colorrange = (0, 1),
        )
        hidexdecorations!(axL)
        rowsize!(fig.layout, 1, Auto(1.5))
        axTR = Axis(fig[2, 1], yticks = (1:nrow(cp_genes_pa), cp_genes_pa.gene), yticklabelsize = 9)
        heatmap!(axTR, Matrix(Int.(select(cp_genes_pa, species_order)))';
            colormap = [:white, :green],
            colorrange = (0, 1),
        )
        hidexdecorations!(axTR)
        rowsize!(fig.layout, 2, Auto(2.5))
        axMR = Axis(fig[3, 1], yticks = (1:nrow(mt_introns_pa), mt_intron_names), yticklabelsize = 9)
        heatmap!(axMR, Matrix(Int.(select(mt_introns_pa, species_order)))';
            colormap = [:white, :red3],
            colorrange = (0, 1),
        )
        hidexdecorations!(axMR)
        rowsize!(fig.layout, 3, Auto(0.75))
        axBR = Axis(fig[4, 1], xticks = (1:16, names(select(cp_introns_pa, species_order))), yticks = (1:nrow(cp_introns_pa), cp_intron_names), yticklabelsize = 9)
        heatmap!(axBR, Matrix(Int.(select(cp_introns_pa, species_order)))';
            colormap = [:white, :green],
            colorrange = (0, 1),
        )
        rowsize!(fig.layout, 4, Auto(0.8))
        save("figure_gene_and_introns.svg", fig)
    end
end

# double column format
function figure_genes_and_introns2()
    mt_genes, mt_introns = read_templates("mitochondrial")
    mt_genes_pa, mt_introns_pa = presence_absence(joinpath(RESULTS_DIR, "mitochondria", "annotations"), mt_genes, mt_introns)
    cp_genes, cp_introns = read_templates("plastid")
    cp_genes_pa, cp_introns_pa = presence_absence(joinpath(RESULTS_DIR, "plastids", "annotations"), cp_genes, cp_introns)

    mt_intron_names = [systematic_names[n] for n in mt_introns_pa.intron]
    cp_intron_names = [systematic_names[n] for n in cp_introns_pa.intron]

    with_theme(custom_theme) do
        fig = Figure(size = (170mm, 200mm))
        axL = Axis(fig[1:3, 1], xticks = (1:16, names(select(cp_genes_pa, species_order))), yticks = (1:nrow(cp_genes_pa), cp_genes_pa.gene), yticklabelsize = 6pt)
        heatmap!(axL, Matrix(Int.(select(cp_genes_pa, species_order)))';
            colormap = [:white, :green],
            colorrange = (0, 1),
        )
        axTR = Axis(fig[1, 2], yticks = (1:nrow(mt_genes_pa), mt_genes_pa.gene), yticklabelsize = 6pt)
        heatmap!(axTR, Matrix(Int.(select(mt_genes_pa, species_order)))';
            colormap = [:white, :firebrick],
            colorrange = (0, 1),
        )
        hidexdecorations!(axTR)
        rowsize!(fig.layout, 1, Auto(1.75))
        axMR = Axis(fig[2, 2], yticks = (1:nrow(cp_introns_pa), cp_intron_names), yticklabelsize = 6pt)
        heatmap!(axMR, Matrix(Int.(select(cp_introns_pa, species_order)))';
            colormap = [:white, :palegreen4],
            colorrange = (0, 1),
        )
        hidexdecorations!(axMR)
        rowsize!(fig.layout, 2, Auto(1))
        axBR = Axis(fig[3, 2], xticks = (1:16, names(select(mt_introns_pa, species_order))), yticks = (1:nrow(mt_introns_pa), mt_intron_names), yticklabelsize = 6pt)
        heatmap!(axBR, Matrix(Int.(select(mt_introns_pa, species_order)))';
            colormap = [:white, :coral3],
            colorrange = (0, 1),
        )
        rowsize!(fig.layout, 3, Auto(1.1))
        save(joinpath(RESULTS_DIR, "figures", "Figure_gene_and_introns2.svg"), fig)
    end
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

function draw_vline(fig, ax, padding, top, bottom)
    top = exact_fig_point(ax, 0.5, top)
    bottom = exact_fig_point(ax, 0.5, bottom)
    pts = lift(top, bottom) do a, b
        [a - Point2f(padding, 0), b - Point2f(padding, 0)]
    end
    lines!(fig.scene, pts, color = :grey, linewidth = 1.0)
end

function parse_siteid(id::AbstractString)
    m = match(r"^([A-Za-z0-9]+)eU([0-9]+([A-Z\*])([A-Z\*]))$", id)
    if isnothing(m); println(id); end
    gene, position, unedited, edited = m.captures
end

function figure_cp_orthosites()
    orthositedf = CSV.File(joinpath(RESULTS_DIR, "mapping", "edit_sites", "cp.orthosites.tsv")) |> DataFrame
    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 160mm))
        ax = Axis(fig[1, 1],
            xticks = (1:16, names(select(orthositedf, species_order))),
            xticklabelsize = 9pt,
            yticks = (1:nrow(orthositedf), orthositedf.siteid),
            yticklabelsize = 6pt,
        )
        heatmap!(ax, Matrix(select(orthositedf, species_order))';
            colormap = :bam
        )
        save(joinpath(RESULTS_DIR, "figures", "figure_cp_orthosites.svg"), fig)
    end
end

function figure_mt_orthosites()
    orthositedf = CSV.File(joinpath(RESULTS_DIR, "mapping", "edit_sites", "mt.orthosites.tsv")) |> DataFrame
    genes = first.(parse_siteid.(orthositedf.siteid))
    generanges = UnitRange{Int}[]
    for g in unique(genes)
        push!(generanges, searchsorted(genes, g))
    end
    with_theme(custom_theme) do
        fig = Figure(size = (80mm, 226mm))
        ax = Axis(fig[1, 1],
            xticks = (1:16, names(select(orthositedf, species_order))),
            xticklabelsize = 9pt,
            yticks = (median.(generanges), unique(genes)),
            yticklabelsize = 6pt,
        )
        heatmap!(ax, Matrix(select(orthositedf, species_order))';
            colormap = :bam
        )
        for r in generanges
            draw_vline(fig, ax, 2, r.start, r.stop)
            #text!(ax, 0, 5; text = g, align = (:right, :center), fontsize = 10, font = :bold, color = :black)
        end
        save(joinpath(RESULTS_DIR, "figures", "figure_mt_orthosites.svg"), fig)
    end
end
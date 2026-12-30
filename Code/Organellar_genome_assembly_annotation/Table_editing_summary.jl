function table_editing_summary()
    table_editing_summary = DataFrame(species=String[],cp_unedited=Int[],cp_edited=Int[],mt_unedited=Int[],mt_edited=Int[])
    edit_files = filter!(x -> endswith(x, ".editing.tsv"), readdir(joinpath(RESULTS_DIR, "mapping", "edit_sites"); join = true))
    for file in edit_files
        species = first(split(basename(file), "."))
        df = CSV.File(file) |> DataFrame
        cp = filter(x -> x.organelle == "cp", df)
        cp_edited = nrow(filter(x -> x.binomial_edited < 0.05, cp))
        cp_unedited = nrow(filter(x -> x.binomial_unedited < 0.05, cp))
        mt = filter(x -> x.organelle == "mt", df)
        mt_edited = nrow(filter(x -> x.binomial_edited < 0.05, mt))
        mt_unedited = nrow(filter(x -> x.binomial_unedited < 0.05, mt))
        push!(table_editing_summary, (species, cp_unedited, cp_edited, mt_unedited, mt_edited))
    end
    sort!(table_editing_summary, order(:species, by = x -> get(species_rank, x, typemax(Int))))
    CSV.write(joinpath(RESULTS_DIR, "tables", "Table_editing_summary.tsv"), table_editing_summary; delim = "\t")
end
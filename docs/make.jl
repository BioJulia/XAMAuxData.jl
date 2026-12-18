using Documenter, XAMAuxData

meta = quote
    using XAMAuxData: SAM, BAM, AuxTag, Hex, Errors, Error, is_well_formed, setindex_nonexisting!, try_get, try_copy!
    using MemoryViews: MemoryView
    line = "AK:z:some string\ts1:i:2512\tst:A:+\tas:f:211.2\tar:B:c3,-16,21,-100"
end

DocMeta.setdocmeta!(XAMAuxData, :DocTestSetup, meta; recursive = true)

makedocs(;
    sitename = "XAMAuxData.jl",
    modules = [XAMAuxData],
    pages = ["Home" => "index.md", "Reference" => "reference.md", "Migrating to 0.2" => "migration.md"],
    authors = "Jakob Nybo Nissen",
    checkdocs = :public,
    remotes = nothing,
)

deploydocs(;
    repo = "github.com/BioJulia/XAMAuxData.jl.git",
    push_preview = true,
    deps = nothing,
    make = nothing,
)

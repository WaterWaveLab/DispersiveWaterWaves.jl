# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Aqua, Documenter, ExplicitImports

@test isnothing(check_no_implicit_imports(DispersiveWaterWaves))
@test isnothing(check_no_stale_explicit_imports(DispersiveWaterWaves))
@test isnothing(check_all_explicit_imports_are_public(DispersiveWaterWaves))

# Every help text is present, and each of its examples prints what it says.
@test passed(check_help(DispersiveWaterWaves))
@test mktempdir() do root
    mkdir(joinpath(root, "src"))
    format = Documenter.HTML(edit_link=nothing, disable_git=true)
    Documenter.makedocs(; root, format, sitename="DispersiveWaterWaves", remotes=nothing,
                        doctest=:only, modules=[DispersiveWaterWaves])
    true
end

# The programs of the first texts run as they are printed, each in a module of its own.
root = pkgdir(DispersiveWaterWaves)
for file in ("README.md", "AGENTS.md", "llms.txt")
    examples = collect(eachmatch(r"```julia\n(.*?)```"s, read(joinpath(root, file), String)))
    @test !isempty(examples)
    for block in examples
        @test (include_string(Module(), block[1], file); true)
    end
end
readme = read(joinpath(root, "README.md"), String)
@test length(split(readme)) <= 800
for block in eachmatch(r"```(?:sh|julia)\n(.*?)```"s, readme)
    @test all(line -> textwidth(line) <= 80, eachline(IOBuffer(block[1])))
end

# Every program of the book stands on a web page as well and fits the width of a page.
pages = join(read(joinpath(root, "docs", "src", page), String) for page in readdir(joinpath(root, "docs", "src")))
for file in readdir(joinpath(root, "docs", "examples"))
    path, name = joinpath(root, "docs", "examples", file), first(splitext(file))
    # A tutorial stands on its page in parts, which lines of ## separate.
    parts = count(==("##"), eachline(path)) + 1
    @test all(part -> occursin("[$part](@example)", pages), parts == 1 ? [name] : ["$name-$j" for j in 1:parts])
    @test all(line -> textwidth(line) <= 80, eachline(path))
    @test (include_string(Module(), read(path, String), path); true)
end

Aqua.test_all(DispersiveWaterWaves)

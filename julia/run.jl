# julia julia/run.jl                  one normal cell
# julia -t auto julia/run.jl search   smallest changes that break it
include("cell.jl")
using .Cell

if "search" in ARGS
    seconds = @elapsed found = Cell.search(Cell.Params())
    foreach(println, found)
else
    seconds = @elapsed result = Cell.examine(Cell.Params(), :fine)
    println(result)
end
println(round(seconds; digits = 1), " s")

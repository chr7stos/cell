# Small command-line program: each argument is length,min_d,min_e,release,speed.
module CellApp
include("cell.jl")

function (@main)(args::Vector{String})::Cint
    for arg in args
        v = [parse(Float64, x) for x in split(arg, ',')]
        length(v) == 5 || error("expected five numbers")
        start = time_ns()
        r = Cell.examine(Cell.Params(v[1], v[2], v[3], v[4], v[5]), :fine)
        ms = (time_ns() - start) ÷ 1_000_000
        print(Core.stdout, r.verdict)
        for x in (r.period, r.swing, r.low) print(Core.stdout, ",", x) end
        println(Core.stdout, ",", ms)
    end
    return 0
end
end

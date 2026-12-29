# julia julia/compare.jl
# Runs the same cells through Blood and Julia, one at a time, and checks that they agree.
include("cell.jl")
using .Cell, Printf

P = Cell.Params
cells = [
    "Normal"              => P(),
    "No MinE"             => P(min_e = 0),
    "MinE +2%"            => P(min_e = 357.664),
    "MinD -2%"            => P(min_d = 978.572),
    "Too short, 2 um"     => P(length = 2),
    "Long, 6.2 um"        => P(length = 6.2),
    "Reactions 25% slower" => P(speed = 0.75),
    "Reactions 2x faster" => P(speed = 2),
]

root = dirname(@__DIR__)
program = joinpath(mktempdir(), "compare")
run(pipeline(Cmd(`blood build cell.compare.main -o $program`; dir = root), stdout = devnull))
as_text(p) = join((getfield(p, k) for k in fieldnames(P)), ",")
blood = split.(readlines(`$program $([as_text(p) for (_, p) in cells])`), ",")
length(blood) == length(cells) || error("Blood returned $(length(blood)) results for $(length(cells)) cells")

Cell.examine(P(length = 1), :coarse)   # compile first, so it is not counted

near(a, b) = isapprox(a, b; rtol = 1e-6, atol = 1e-6)
function compare(cells, blood)
    agreed, blood_total, julia_total = 0, 0.0, 0.0
    println("| Cell | Outcome | Cycle | Blood | Julia | Julia faster by | Agree |\n|---|---|---|---|---|---|---|")
    for ((name, p), b) in zip(cells, blood)
        t = @elapsed j = Cell.examine(p, :fine)
        period, swing, low, ms = parse.(Float64, b[2:5])
        same = b[1] == string(j.verdict) && near(period, j.period) && near(swing, j.swing)
        # With no waves the profile is symmetric, so rounding picks which end is lowest.
        j.verdict == :no_waves || (same &= near(low, j.low))
        agreed += same
        blood_total += ms / 1000
        julia_total += t
        cycle = j.period > 0 ? @sprintf("%.1f s", j.period) : "none"
        @printf("| %s | %s | %s | %.1f s | %.1f s | %.1fx | %s |\n", name, j.verdict, cycle, ms / 1000, t, ms / 1000t, same ? "yes" : "NO")
    end
    @printf("\nTotal: Blood %.1f s, Julia %.1f s (%.1fx). %d of %d cells agree.\n",
            blood_total, julia_total, blood_total / julia_total, agreed, length(cells))
    agreed == length(cells)
end
compare(cells, blood) || exit(1)

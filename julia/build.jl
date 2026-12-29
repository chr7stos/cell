# Builds a standalone program that runs without Julia installed. Needs the JuliaC package.
#   julia julia/build.jl <new output folder>
#   <new output folder>/bin/cell 4,1000,350,0.7,1     length,min_d,min_e,release,speed
using JuliaC

length(ARGS) == 1 || error("give one output folder")
out = abspath(ARGS[1])
ispath(out) && error("$out already exists")
# JuliaC compiles a copy of the package folder, so cell.jl has to be inside it.
work = mktempdir()
app = joinpath(work, "CellApp")
cp(joinpath(@__DIR__, "app"), app)
cp(joinpath(@__DIR__, "cell.jl"), joinpath(app, "src", "cell.jl"))
# It also links in the current folder first, so work in the temporary one.
cd(() -> JuliaC.main(["--output-exe", "cell", "--bundle", out, "--trim=safe", "--experimental", app]), work)

# Break the cell

A live 2D simulation of how an *E. coli* cell finds its middle before dividing, written in
[Blood](https://github.com/anomalyco/blood) 0.0.26. It can also search for the smallest change that
stops the cell from doing so, or that repairs a broken one.

## Run

```sh
export PATH="$HOME/.blood/bin:$PATH"
blood run --release        # from this folder, then open http://localhost:8137
blood test --release       # about 25 s
```

## Julia version

Needs [Julia](https://julialang.org/downloads/) (tested with 1.13.6) and no packages.

```sh
julia julia/run.jl                  # one normal cell
julia -t auto julia/run.jl search   # smallest changes that break it
julia julia/compare.jl              # check Blood and Julia still agree, about a minute
```

On an M5 Max it takes 3.1 s for one cell and 12.7 s for the search; Blood takes 6.1 s and 20.4 s.

## Files

| File | What it does |
|---|---|
| `sim.blood` | The physics: diffusion in the cell, reactions on the membrane |
| `verdict.blood` | Decides whether a cell finds its middle |
| `breaker.blood` | Searches for the smallest change that flips the outcome |
| `server.blood`, `main.blood` | Local web server, reachable from this computer only |
| `web/index.html` | The page |
| `sim_tests.blood` | Tests |
| `compare.blood` | Command-line runner used by `julia/compare.jl` |
| `julia/` | The same physics and search in Julia, without the web page |

## The model

Huang, Meir & Wingreen, *PNAS* 100, 12724 (2003), with their rate constants. The cell is a cylinder,
1 µm wide and symmetric about its long axis, so a 2D grid of length by radius describes all of it.

- It is deterministic: concentrations, not individual molecules. Real cells are noisy.
- Ends are flat, not rounded, and the cell does not grow.
- "Finds its middle" is this project's own rule: waves persist, and membrane MinD averaged over whole
  cycles is lowest within 10% of the centre.
- Tipping points describe this model. They are not measurements of real bacteria.

## License

[MIT](LICENSE)

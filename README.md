# Break the cell

Before an *E. coli* cell divides, it has to find its own middle. Two proteins, MinD and MinE, do this
by sweeping from end to end in waves. This project simulates that live in 2D, lets you break it, and
searches for **the smallest change that stops the cell from finding its middle**.

It is written in [Blood](https://github.com/anomalyco/blood), a language that became public in December 2026,
with a second version in [Julia](https://julialang.org) to check the results and compare the two.

![A normal cell forms waves and finds its middle; then MinE is removed and the waves never form](docs/simulation.gif)

*Recorded from the running app at 30× real time. First a normal cell, then the same cell without MinE.*

**Contents:** [Is Blood the right language?](#is-blood-the-right-language-for-this) ·
[Comparison](#blood-and-julia-compared) · [What Blood does well](#what-blood-does-well) ·
[What Julia does well](#what-julia-does-well) · [Better uses for Blood](#what-blood-is-better-suited-to) ·
[Results](#what-the-simulation-found) · [Run it](#run-it) · [The model](#the-model) ·
[Limits](#limits)

## Is Blood the right language for this?

**For the science, no. Use Julia.** For the same physics, Julia takes about half the code
and gives you a mature scientific ecosystem to build on. The reasons, in order of weight:

1. **You write everything yourself.** I found no equation solvers, stochastic simulators or scientific
   plotting in Blood's own packages. This project's solver is hand-written. That is fine for one small
   model and a poor use of time for the next ten.
2. **Speed is not a reason either way.** After several rounds of tuning they are close: 1.24 s for Julia
   against 1.33 s for Blood, both with array bounds checks on. See [the race](#the-race).
3. **The next steps are harder.** Random molecular noise, 3D and GPU computing all have existing
   Julia packages. In Blood they would mostly start from zero.
4. **It is pre-alpha.** Syntax and libraries change between releases, and the ownership checker has
   [known gaps](https://github.com/anomalyco/blood/blob/dev/.github/SECURITY.md). Research code has to
   still run in five years.

**For the app around the science, Blood is a reasonable choice.** The physics, the parallel search and
the web server compile into one 0.9 MB program that starts almost instantly. It runs the normal cell
over 300× faster than real time.

**So why do it in Blood at all?** To find out where a new language holds up on a real problem instead
of a toy one. If you want to study cells, start from the Julia version. If you want to study Blood,
or to hand someone a small tool that just runs, start from the Blood one.

## Blood and Julia compared

Same equations, same grid, same time steps. Measured on an Apple M5 Max with Blood 0.0.26 and Julia 1.13.6.

### Measured

| | Blood | Julia | Better |
|---|---|---|---|
| One normal cell | 1.33 s | **1.24 s** | Julia, 1.07× |
| Full failure search, 18 threads | about 6 s | about 6 s | About even |
| Start-up, standalone program | **8 ms** | 29 ms | Blood |
| Memory for a small cell, standalone program | **2 MB** | 15 MB | Blood |
| Lines of code, physics and search | about 390 | **about 200** | Julia |
| Command-line program to ship | **0.3 MB** | 41 MB folder built with [JuliaC](https://github.com/JuliaLang/JuliaC.jl), over half of it an [unused maths library](https://github.com/JuliaLang/JuliaC.jl/issues/219) | Blood |
| Whole app to ship | **0.9 MB program and a web page** | No web page written | |

### The race

Both versions have been tuned since the first commit. Time for one normal cell:

| Round | Blood | Julia | What changed |
|---|---|---|---|
| Start | 6.0 s | 3.1 s | Direct ports of each other |
| 1 | **3.2 s** | 3.1 s | [Orestis Ioannou](https://github.com/oorestisime) moved [two hot loops](https://github.com/chr7stos/cell/pull/1) into functions that check array lengths once, so the compiler can use SIMD. Bounds checks stay on |
| 2, Julia | 3.2 s | **1.7 s** | Grid stored along the cell's length, four loops merged into one, multiply and add fused. Bounds checks stay off in the hot loops |
| 2, Blood | **1.3 s** | 1.7 s | Orestis brought [the same layout and a single loop per ring](https://github.com/chr7stos/cell/pull/2) to Blood, with bounds checks on |
| 3, Julia | 1.33 s | **1.24 s** | Track total MinD instead of the ATP form, so recharging needs no extra work; update five rings per loop; one checked view per block. No `@inbounds` left |

The round 3 ideas have not been tried in Blood. Pull requests in any language are welcome: same physics, same results.

### Do they agree?

Yes, on every cell tested: same outcome, with wave timing and strength equal to about one part in a million.

| Cell | Outcome | Wave cycle | Blood | Julia | Faster |
|---|---|---|---|---|---|
| Normal | Finds its middle | 35.8 s | 1.3 s | 1.2 s | Julia, 1.1× |
| No MinE | Waves die out | none | 1.3 s | 1.2 s | Julia, 1.1× |
| MinE +2% | Waves die out | none | 1.4 s | 1.2 s | Julia, 1.1× |
| MinD −2% | Waves die out | none | 1.4 s | 1.2 s | Julia, 1.1× |
| Too short, 2 µm | Waves die out | none | 0.8 s | 0.7 s | Julia, 1.1× |
| Long, 6.2 µm | Waves, but no clear dip at the middle | 55.3 s | 2.0 s | 1.7 s | Julia, 1.2× |
| Reactions 25% slower | Waves, but no clear dip at the middle | 43.9 s | 1.4 s | 1.2 s | Julia, 1.1× |
| Reactions 2× faster | Finds its middle | 24.7 s | 1.4 s | 1.2 s | Julia, 1.1× |

`julia julia/compare.jl` reruns this table and fails if the two versions stop agreeing.

### From documentation, not tested here

| | Blood | Julia | Better |
|---|---|---|---|
| Scientific libraries | None found for this kind of model | [Catalyst](https://pmc.ncbi.nlm.nih.gov/articles/PMC10584191/) for reaction networks, with random noise | Julia |
| Apple GPU computing | Low-level building blocks, plus an [experimental community library](https://github.com/sendilkumarn/blood-warp) | [Metal.jl](https://github.com/JuliaGPU/Metal.jl), 32-bit numbers only | Julia |
| Small standalone programs | Built in | [JuliaC](https://github.com/JuliaLang/JuliaC.jl), tested here | Blood |
| Browser use | Compiles to WebAssembly | Not looked into | |
| Stability | Pre-alpha, no compatibility promise before 1.0 | Mature, past 1.0 | Julia |

### How fair is this?

- Not a pure language contest. Julia currently has a small change to the maths that Blood doesn't. The
  results still agree.
- Both keep bounds checks on. Running Julia with `--check-bounds=yes` also turns on checks inside Julia's
  own library, which its compiler can't remove here; that takes 4.1 s.
- A plain, untuned C version took about 4.6 s, slower than both. Tuning matters more here than the language.
- The Julia code is written more compactly, which accounts for some of the difference in length.
- This is one program on one computer. It says nothing about other kinds of work.

## What Blood does well

Things that held up while building this:

- **Tests rerun only when they need to.** In debug mode, an unchanged physics test took 3.7 s the first
  time and 0.03 s after that. Editing the web server did not rerun it; editing the physics did.
  Release-mode tests were not cached: all 8 ran every time.
- **Small programs that start fast.** See the table above.
- **Access is visible in the code.** A function that reads files or uses threads says so in its
  signature, as in `needs { std.tasks.Tasks }`. The physics declares nothing, so it can't touch the disk or network.
- **Dependencies have to ask.** The HTTP package could not be added until `package.blood` listed what it may use.
- **Web handlers are easy to test.** The tests call the API directly, without opening a port.
- **Parallel code was simple.** The search spreads its trials across every core with one function call.
- **Clear compiler errors.** They named the line and usually the fix.

And what got in the way:

- A mutable slice of an array could not be named and written to, so the inner loop is clumsier than it should be.
- Number literals often needed type annotations.
- The project is pinned to one compiler version, because releases break things.

## What Julia does well

- **Numerical speed with little effort.** The port was faster than the first Blood version on its first working run.
- **Code that looks like the maths,** and much less of it.
- **Libraries for the next step:** differential equations, random noise, plotting, GPU computing.
- **Exploring.** Change a function in a running session and try it straight away.

Its costs are a large install, more memory, and a slower start.

## What Blood is better suited to

If this kind of simulation isn't its strength, what is? This is a judgement based on building this
project and on Blood's documentation. All of it assumes prototypes for now: it is pre-alpha, and its encryption is unaudited.

| Good fit | Why |
|---|---|
| Command-line tools | Small files, quick start, low memory |
| Small local apps and services | Web server, SQL and JSON come from the same project as the compiler |
| Code written by AI agents | Fast rechecks, tests that rerun selectively, and visible file and network access |
| Tools that use third-party packages | Packages you download get no file or network access unless you grant it |
| Checking rules and protocols | The `verify` library explores every state of a finite model, such as a booking flow or a retry policy |
| Timing-sensitive logic | Time, files and task scheduling can be replaced in tests, so rare bugs can be replayed |
| WebAssembly modules | Blood's own benchmark reports files 25–27% smaller than Rust's |

| Poor fit today | Use instead |
|---|---|
| Scientific computing and data analysis | Julia or Python |
| Heavy GPU computing | Julia, Python or C++ |
| Production systems, or anything with real secrets | Rust or Go |
| Code that must run unchanged for years | Almost anything past 1.0 |

## What the simulation found

In this model, the normal cell sits right beside a tipping point. These are the smallest single
changes that break it, each confirmed on the finer grid:

| Change | From → to | What happens |
|---|---|---|
| MinE amount +2% | 350 → 358 per µm³ | Waves die out |
| MinD amount −2% | 1000 → 979 per µm³ | Waves die out |
| MinE ejection rate +4% | 0.70 → 0.73 per s | Waves die out |
| Cell length −20% | 4.0 → 3.2 µm | Waves die out |
| Reaction speed −25% | 1.00× → 0.75× | Waves, but no clear dip at the middle |
| Cell length +54% | 4.0 → 6.2 µm | Waves, but no clear dip at the middle |
| Reaction speed +128% | 1.00× → 2.28× | Waves, but no clear dip at the middle |

It works in reverse too: a cell that is too short, at 2 µm, is repaired by 9% more MinD.

**How the search works:** it turns five settings up and down, up to 4× each way, on a coarse grid until
the outcome flips, then narrows down the tipping point. Each answer is checked again on a grid twice as fine.

## Run it

### Blood

Needs macOS on Apple Silicon or Linux, and [Blood](https://github.com/anomalyco/blood#get-started) 0.0.26.

```sh
export PATH="$HOME/.blood/bin:$PATH"
blood run --release        # from this folder, then open http://localhost:8137
blood test --release       # about 20 s
```

The server only accepts connections from your own computer.

### Julia

Needs [Julia](https://julialang.org/downloads/), tested with 1.13.6. No packages. It prints results and has no web page.

```sh
julia julia/run.jl                  # one normal cell
julia -t auto julia/run.jl search   # smallest changes that break it
julia julia/build.jl <new folder>   # standalone program; needs the JuliaC package
julia julia/compare.jl              # check both versions agree, about 30 s; needs Blood too
```

### Files

| File | What it does |
|---|---|
| `sim.blood` | The physics: diffusion in the cell, reactions on the membrane |
| `verdict.blood` | Decides whether a cell finds its middle |
| `breaker.blood` | Searches for the smallest change that flips the outcome |
| `server.blood`, `main.blood` | Local web server |
| `web/index.html` | The page |
| `sim_tests.blood` | Tests |
| `compare.blood` | Command-line runner used by `julia/compare.jl` |
| `julia/` | The same physics and search in Julia |

## The model

The equations and rate constants come from Huang, Meir & Wingreen, *PNAS* 100, 12724 (2003).

- MinD picks up ATP inside the cell and sticks to the membrane, more readily where MinD already is.
- MinE binds to MinD on the membrane and ejects it. MinD then has to recharge before it can stick again.
- That delay lets MinD gather at the far end, and the cycle repeats.

The cell is a cylinder 1 µm wide and symmetric about its long axis, so a 2D grid of length by radius
describes all of it. The fine grid has 0.05 µm cells and takes 5,000 steps per simulated second.

**Checks:** the tests confirm that proteins are never created, lost or negative, even at extreme
settings; that waves stop without MinE; and that cells which are too short or too long fail. The normal
cell's cycle of 35.8 s is close to the roughly 40 s in the paper.

## Limits

- It tracks concentrations, not individual molecules. Real cells are noisy.
- The ends are flat, not rounded, and the cell does not grow.
- "Finds its middle" is this project's own rule: waves persist, and membrane MinD averaged over whole
  cycles is lowest within 10% of the centre.
- The tipping points describe this model. They are not measurements of real bacteria.

## License

[MIT](LICENSE)

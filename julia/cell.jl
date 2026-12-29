# Julia port of sim.blood, verdict.blood and breaker.blood. Same physics, same results.
# Tuned for speed: grids are stored (z, r), so each loop runs along the cell and the membrane
# is one contiguous column. `@simd ivdep` promises the compiler that the arrays don't overlap,
# `muladd` lets it fuse multiply and add, and @inbounds turns off array bounds checks.
module Cell

const RADIUS = 0.5
const DIFFUSION = 2.5
const NUCLEOTIDE_EXCHANGE = 1.0
const ATTACH = 0.025
const ATTACH_COOPERATIVE = 0.0015
const MIN_E_BINDING = 0.093

Base.@kwdef struct Params
    length::Float64 = 4.0
    min_d::Float64 = 1000.0
    min_e::Float64 = 350.0
    release::Float64 = 0.7
    speed::Float64 = 1.0
end

mutable struct Sim
    const p::Params
    const nz::Int
    const nr::Int
    const h::Float64
    const dt::Float64
    steps::Int
    atp::Matrix{Float64}      # (z, r): z varies fastest, same memory order as Blood
    adp::Matrix{Float64}
    e::Matrix{Float64}
    const d::Vector{Float64}  # nz side sites, then nr sites on each end cap
    const de::Vector{Float64}
    const inner::Vector{Float64}
    const outer::Vector{Float64}
    next_atp::Matrix{Float64}
    next_adp::Matrix{Float64}
    next_e::Matrix{Float64}
end

clamped(p) = Params(clamp(p.length, 1, 12), clamp(p.min_d, 0, 4000), clamp(p.min_e, 0, 1400),
                    clamp(p.release, 0.05, 2.8), clamp(p.speed, 0.1, 4))

function Sim(p::Params, grid::Symbol)
    nr = grid == :fine ? 10 : 5
    h = RADIUS / nr
    nz = max(round(Int, p.length / h, RoundNearestTiesAway), 4)
    x = 0:nr-1
    inner = @. x / (x + 0.5)
    outer = [r < nr - 1 ? (r + 1) / (r + 0.5) : 0.0 for r in x]
    atp = [p.min_d * (2(z - 1) < nz ? 1.2 : 0.8) * 0.5 for z in 1:nz, _ in 1:nr]
    Sim(p, nz, nr, h, 0.2h^2 / DIFFUSION, 0, atp, copy(atp), fill(p.min_e, nz, nr),
        zeros(nz + 2nr), zeros(nz + 2nr), inner, outer,
        zeros(nz, nr), zeros(nz, nr), zeros(nz, nr))
end

time(s::Sim) = s.steps * s.dt

"One explicit diffusion step with sealed walls, plus MinD-ADP picking up ATP again."
function diffuse!(s::Sim, a, rate)
    (; atp, adp, e, next_atp, next_adp, next_e, inner, outer, nz, nr) = s
    @inbounds for r in 1:nr
        # At the axis and the wall one of these weights is zero, so the neighbour is never used.
        i, o = max(r - 1, 1), min(r + 1, nr)
        ai, ao = a * inner[r], a * outer[r]
        keep = 1 - 2a - ai - ao
        @inline spread(u, z, w, x) =
            muladd(keep, u[z, r], muladd(a, u[w, r] + u[x, r], muladd(ai, u[z, i], ao * u[z, o])))
        @inline function cell!(z, w, x)
            t = spread(adp, z, w, x)
            next_atp[z, r] = muladd(rate, t, spread(atp, z, w, x))
            next_adp[z, r] = muladd(-rate, t, t)
            next_e[z, r] = spread(e, z, w, x)
        end
        cell!(1, 1, 2)
        @simd ivdep for z in 2:nz-1
            cell!(z, z - 1, z + 1)
        end
        cell!(nz, nz - 1, nz)
    end
end

"Reactions on `n` membrane patches; patch j touches grid cell `at + j * stride`."
@inline function react!(s::Sim, k, ratio, n, site, at, stride)
    (; d, de) = s
    atp, adp, e = s.next_atp, s.next_adp, s.next_e
    kr, half = k * s.p.release, 0.5 / ratio
    @inbounds @simd ivdep for j in 1:n
        i, c = site + j, at + j * stride
        dj, ej, t, m = d[i], de[i], atp[c], e[c]
        # No step may take more than half of what is there, so nothing goes negative.
        # ifelse rather than min: min's NaN and signed-zero rules cost extra instructions.
        want = muladd(ATTACH_COOPERATIVE, dj + ej, ATTACH) * k * t
        attach = ifelse(want < half * t, want, half * t)
        want = MIN_E_BINDING * k * dj * m
        room = ifelse(half * m < 0.5dj, half * m, 0.5dj)
        bind = ifelse(want < room, want, room)
        release = kr * ej
        d[i] = dj + attach - bind
        de[i] = ej + bind - release
        atp[c] = muladd(-ratio, attach, t)
        adp[c] = muladd(ratio, release, adp[c])
        e[c] = muladd(ratio, release - bind, m)
    end
end

function step!(s::Sim)
    (; nz, nr, h) = s
    k = s.p.speed * s.dt
    diffuse!(s, DIFFUSION * s.dt / h^2, NUCLEOTIDE_EXCHANGE * k)
    # Membrane area over the volume of the grid cell it touches: side wall, then the two ends.
    react!(s, k, 2RADIUS / ((2nr - 1) * h^2), nz, 0, (nr - 1) * nz, 1)
    react!(s, k, 1 / h, nr, nz, 1 - nz, nz)
    react!(s, k, 1 / h, nr, nz + nr, 0, nz)
    s.atp, s.next_atp = s.next_atp, s.atp
    s.adp, s.next_adp = s.next_adp, s.adp
    s.e, s.next_e = s.next_e, s.e
    s.steps += 1
end

run!(s::Sim, seconds) = for _ in 1:round(Int, seconds / s.dt) step!(s) end

function polarity(s::Sim)
    left = right = 0.0
    for z in 1:s.nz
        m = s.d[z] + s.de[z]
        2(z - 1) < s.nz ? (left += m) : (right += m)
    end
    (left - right) / (left + right + 1e-9)
end

function lowest(profile)
    n = length(profile)
    skip = n ÷ 10 + 1
    best = skip + argmin(@view profile[skip+1:n-skip])
    (best - 0.5) / n
end

function examine(p::Params, grid::Symbol)
    s = Sim(p, grid)
    run!(s, 200.0)
    total, whole = zeros(s.nz), Float64[]
    swing = side = first = last = 0.0
    turns = 0
    for _ in 1:3
        swing = 0.0
        for _ in 1:1200
            run!(s, 0.2)
            q = polarity(s)
            swing = max(swing, abs(q))
            now = q > 0.05 ? 1.0 : q < -0.05 ? -1.0 : side
            if now != side && side != 0
                turns += 1
                last = time(s)
                if turns == 1
                    first = last
                    fill!(total, 0)
                elseif isodd(turns)
                    whole = copy(total)
                end
            end
            side = now
            for z in 1:s.nz total[z] += s.d[z] + s.de[z] end
        end
        (swing < 0.1 || turns >= 5) && break
    end
    low = lowest(isempty(whole) ? total : whole)
    period = turns > 1 ? 2(last - first) / (turns - 1) : 0.0
    verdict = swing < 0.1 ? :no_waves : turns < 3 ? :stuck : abs(low - 0.5) > 0.1 ? :wrong_place : :healthy
    (; verdict, period, swing, low)
end

const STEPS, STEP, BISECTIONS = 8, 0.25, 3
const KNOBS = (:length, :min_d, :min_e, :release, :speed)

turn(p, knob, f) = clamped(Params((k == knob ? getfield(p, k) * f : getfield(p, k) for k in KNOBS)...))
healthy(p, grid) = examine(p, grid).verdict == :healthy

"Parallel map that hands out one item at a time."
pmap1(f, xs) = fetch.([Threads.@spawn f(x) for x in xs])

function search(base::Params)
    ok = healthy(base, :coarse)
    probes = [(knob, sign) for knob in KNOBS for sign in (-1, 1)]
    flips((knob, sign), oct) = healthy(turn(base, knob, exp2(sign * oct)), :coarse) != ok
    flipped = pmap1(t -> flips(t...), [(p, i * STEP) for i in 1:STEPS, p in probes])
    edges = [(p, findfirst(flipped[:, j]) * STEP) for (j, p) in enumerate(probes) if any(flipped[:, j])]
    hits = pmap1(edges) do (p, bad)
        safe = bad - STEP
        for _ in 1:BISECTIONS
            mid = (safe + bad) / 2
            flips(p, mid) ? (bad = mid) : (safe = mid)
        end
        (p[1], exp2(p[2] * bad))
    end
    past(f) = f * exp2(f > 1 ? 0.1 : -0.1)
    settings = [[turn(base, k, g) for (k, f) in hits for g in (f, past(f))]; base]
    out = pmap1(p -> examine(p, :fine).verdict, settings)
    was = out[end] == :healthy
    found = map(enumerate(hits)) do (i, (k, f))
        exact = (out[2i-1] == :healthy) != was
        o = exact ? out[2i-1] : out[2i]
        (knob = k, factor = exact ? f : past(f), outcome = o, confirmed = (o == :healthy) != was)
    end
    sort(found; by = x -> abs(log2(x.factor)))
end
end

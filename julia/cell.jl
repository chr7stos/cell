# Julia port of sim.blood, verdict.blood and breaker.blood. Same physics, same results.
# @inbounds turns off array bounds checks in the hot loops; delete it to get them back.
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

struct Site
    at::Int
    area::Float64
    ratio::Float64
end

mutable struct Sim
    const p::Params
    const nz::Int
    const nr::Int
    const h::Float64
    const dt::Float64
    steps::Int
    atp::Matrix{Float64}      # (r, z): r varies fastest, same memory order as Blood
    adp::Matrix{Float64}
    e::Matrix{Float64}
    const d::Vector{Float64}
    const de::Vector{Float64}
    const sites::Vector{Site}
    const volume::Vector{Float64}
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
    volume = @. π * (2x + 1) * h^3
    inner = @. x / (x + 0.5)
    outer = [r < nr - 1 ? (r + 1) / (r + 0.5) : 0.0 for r in x]
    side = 2π * RADIUS * h
    sites = [Site(z * nr, side, side / volume[nr]) for z in 1:nz]
    for z in (1, nz), r in 1:nr
        area = volume[r] / h
        push!(sites, Site((z - 1) * nr + r, area, area / volume[r]))
    end
    atp = [p.min_d * (2(z - 1) < nz ? 1.2 : 0.8) * 0.5 for _ in 1:nr, z in 1:nz]
    Sim(p, nz, nr, h, 0.2h^2 / DIFFUSION, 0, atp, copy(atp), fill(p.min_e, nr, nz),
        zeros(length(sites)), zeros(length(sites)), sites, volume, inner, outer,
        zeros(nr, nz), zeros(nr, nz), zeros(nr, nz))
end

time(s::Sim) = s.steps * s.dt

function diffuse!(dst, src, inner, outer, a)
    nr, nz = size(src)
    @inbounds for z in 1:nz
        w, e = max(z - 1, 1), min(z + 1, nz)
        dst[1, z] = src[1, z] + a * (src[1, w] + src[1, e] - 2src[1, z] + outer[1] * (src[2, z] - src[1, z]))
        for r in 2:nr-1
            c = src[r, z]
            flow = src[r, w] + src[r, e] - 2c + inner[r] * (src[r-1, z] - c) + outer[r] * (src[r+1, z] - c)
            dst[r, z] = c + a * flow
        end
        dst[nr, z] = src[nr, z] + a * (src[nr, w] + src[nr, e] - 2src[nr, z] + inner[nr] * (src[nr-1, z] - src[nr, z]))
    end
end

function step!(s::Sim)
    a = DIFFUSION * s.dt / s.h^2
    atp, adp, e = s.next_atp, s.next_adp, s.next_e
    diffuse!(atp, s.atp, s.inner, s.outer, a)
    diffuse!(adp, s.adp, s.inner, s.outer, a)
    diffuse!(e, s.e, s.inner, s.outer, a)
    k = s.p.speed * s.dt
    @inbounds for i in eachindex(atp, adp)
        recharged = NUCLEOTIDE_EXCHANGE * k * adp[i]
        atp[i] += recharged
        adp[i] -= recharged
    end
    @inbounds for i in eachindex(s.sites, s.d, s.de)
        site = s.sites[i]
        at, d, de = site.at, s.d[i], s.de[i]
        attach = min((ATTACH + ATTACH_COOPERATIVE * (d + de)) * k * atp[at], 0.5atp[at] / site.ratio)
        bind = min(MIN_E_BINDING * d * k * e[at], min(0.5e[at] / site.ratio, 0.5d))
        release = s.p.release * k * de
        s.d[i] = d + attach - bind
        s.de[i] = de + bind - release
        atp[at] -= attach * site.ratio
        adp[at] += release * site.ratio
        e[at] += (release - bind) * site.ratio
    end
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

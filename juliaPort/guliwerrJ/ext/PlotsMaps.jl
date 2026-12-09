# =========================================================================================
# PlotsMaps.jl -- Makie plotting extension, "maps/heatmaps" group
#
# Real Makie implementations for 7 of the 26 `src/visual/PlotStubs.jl` stubs: plotGreenMap,
# plotDispersionMap, plotPolarHeatmap, plotAngularMap, plotRitzModeMap, plotRitzModeMapPlate,
# plotRitzSpectrumMap -- ports of `guliwerr/visual/@Vis/plot*.m` of the same names. This
# file is `include`d directly into `module GuliwerrJMakieExt` (see that file's own header),
# which already has `using GuliwerrJ`/`using Makie` in scope -- no repeated `using` here.
# Every method below is added to the REAL stub function via the fully-qualified
# `function GuliwerrJ.plotXxx(...)`, per the stub file's own instruction, never a bare
# `function plotXxx(...)` (which would silently create an unrelated second binding).
#
# All private helpers below are prefixed `_maps` (not just `_`): this file shares ONE Julia
# module namespace with the other three plotting groups
# (PlotsSurfaceCurve.jl/PlotsModalShape.jl/PlotsDiagnostic.jl), so a generically-named helper
# (`_newax`, `_finite_extrema`, ...) would be a real collision risk even though the FILES
# themselves never overlap.
#
# ---------------------------------------------------------------------------------------
# pcolorCenteredGrid vs. Makie's own heatmap! centring convention
# ---------------------------------------------------------------------------------------
# `pcolorCenteredGrid` exists because MATLAB's `pcolor(x,y,C)` treats `C(:,j)` as the cell
# spanning `x(j):x(j+1)` (a lower-left-CORNER convention), not centred on `x(j)` -- see the
# `pcolorCenteredGrid` docstring in VisData.jl and docs/pitfalls.md NUM3.
#
# A tiny 3x3 check (x=[1,2,3], y=[10,20,30], heatmap!(ax,x,y,C) then reading back
# the plot object's OWN converted x/y via `hm[1][]`/`hm[2][]`) shows Makie's `heatmap!`
# ALREADY performs exactly `pcolorCenteredGrid`'s own edge construction internally, whenever
# `length(x) == size(C,1)` (sample CENTRES, not edges): interior edges at consecutive
# midpoints, endpoints linearly extrapolated by the nearest interior half-gap -- e.g.
# x=[1,2,3] -> edges [0.5,1.5,2.5,3.5], bit-for-bit what `_local_edges` computes. The same holds
# on a DECREASING axis ([3,2,1] -> edges [3.5,2.5,1.5,0.5]) and a DEGENERATE
# single-sample axis ([5.0] -> edges [4.5,5.5]) -- both match `_local_edges` exactly, so
# `pcolorCenteredGrid`'s own "monotonic, not necessarily increasing" contract carries over
# for free. Passing `length(x) == size(C,1)+1` values instead makes Makie treat them as
# edges VERBATIM (no further shift) -- i.e. Makie's `heatmap!` cleanly supports BOTH
# conventions and auto-detects which one it was given from the length alone.
#
# CONCLUSION: **`pcolorCenteredGrid` must NOT be called before a Cartesian `heatmap!`** --
# passing the raw sample coordinates (angles, velAxis, kParRange, ...) straight to
# `heatmap!` already reproduces the exact centring `pcolorCenteredGrid` was built to force
# onto MATLAB's `pcolor`. The one real adaptation needed is a TRANSPOSE: this port's
# established data convention (`PlotData.jl`/`VisData.jl`, matching MATLAB's own
# `pcolor(x,y,C)`/`meshgrid(x,y)`) is `C[i,j] <-> (x[j], y[i])` (row = y-index, column =
# x-index; e.g. `ritzSpectrumMapData`'s `plotData` is `[nVel x nAngles]`), whereas Makie's
# `heatmap!(ax,x,y,z)` convention is `z[i,j] <-> (x[i], y[j])` (row = x-index, column =
# y-index) -- the OPPOSITE orientation. Every Cartesian heatmap call below therefore passes
# `permutedims(plotData)`, not `plotData` itself, with no other correction needed.
#
# `pcolorCenteredGrid` is NOT dead code for this group, though: `plotPolarHeatmap` still
# calls it directly (see below) -- it is exactly the right tool there, just not for the
# reason MATLAB used it.
#
# ---------------------------------------------------------------------------------------
# DEVIATION FROM THE MATLAB SOURCE -- polar maps use a hand-built quad mesh, NOT PolarAxis,
# for the same underlying reason plotGreenMap.m/plotPolarHeatmap.m give for their own choice
# ---------------------------------------------------------------------------------------
# MATLAB's `plotPolarHeatmap.m` docstring is explicit: hAx is "ALWAYS a plain axes(), never
# polaraxes(), for both plotTypes" -- because MATLAB's own `pcolor` cannot draw on a
# `polaraxes()` in any current release, so MATLAB manually converts (angle,radius) EDGES to
# Cartesian (X,Y) via `pol2cart` and draws a normal `pcolor(X,Y,CPadded)` on a plain axes,
# then hand-draws a substitute polar grid (`drawPolarGrid`, rings+spokes+labels).
#
# Makie has a native `PolarAxis`, and a check found the SAME split MATLAB's own
# docstring already flags: `scatter!`/`lines!` on a `PolarAxis` render correctly (verified),
# but `heatmap!`/`surface!` on a `PolarAxis` do NOT -- in this Makie/CairoMakie build
# (Makie 0.24.15 / CairoMakie 0.15.15), `heatmap!(polarAxis, theta, r, C)` silently renders a
# garbled/near-empty plot (constructs without error, but the drawn shape does not match the
# data at all -- reproduced on two independent test cases), and `surface!(ax, X, Y, zeros(...);
# color=C, shading=NoShading)` (the natural curvilinear-mesh alternative) throws inside
# CairoMakie's own mesh rasteriser (`MethodError: no method matching iterate(::RGBA{Float32})`
# in `CairoMakie.draw_pattern`). Both are almost certainly genuine upstream limitations/bugs,
# not a one-off misuse (reproduced on independent test cases).
#
# So: `plotPolarHeatmap` reproduces MATLAB's OWN workaround one-for-one, for the SAME reason
# (a native polar heatmap primitive is unreliable in both toolchains) -- `pcolorCenteredGrid`
# converts (angle,radius) to EDGE coordinates, each resulting quadrilateral cell is built as
# an explicit `Makie.Polygon` in Cartesian (x,y) = (r*cosd(a), r*sind(a)) space, and the whole
# batch is drawn with ONE `poly!(ax, polys; color = cellvalues, colormap, colorrange)` call
# (verified correct on a half-disc test case, and fast enough at ~91,000 cells: ~9s total
# including JIT warmup, dominated by first-call compilation). `plotAngularMap`'s polar branch,
# by contrast, is a plain SCATTER of discrete points (mirroring MATLAB's own `polarplot`, not
# `pcolor`) -- exactly the primitive that DOES work natively on `PolarAxis`, verified
# separately -- so it uses a real `PolarAxis`, matching MATLAB's `polaraxes()` choice there.
# This means `plotPolarHeatmap`/`plotGreenMap`/`plotDispersionMap`'s polar branches always
# return a plain `Makie.Axis` (never `PolarAxis`), while `plotAngularMap`'s polar branch
# returns a `PolarAxis` -- exactly mirroring MATLAB's own dual axes()/polaraxes() split
# (plotAngularMap.m's own docstring: "axes() for cartesian, polaraxes() for polar").
# =========================================================================================

const _MAPS_GREEN_CMAP = [RGBf(row[1], row[2], row[3]) for row in eachrow(ColMapGrayOrange())]

"""
    _maps_finite_extrema(A) -> (Float64, Float64)

`extrema` over the finite entries of `A` only (skips `NaN`/`Inf`, matching
[`scaleGreenData`](@ref)'s own `NaN`-means-"blank" contract used throughout this group).
Falls back to `(0.0, 1.0)` if nothing finite remains, and widens a degenerate `lo == hi` by
`0.5` either way so `Colorbar`/`colorrange` never receive a zero-width range.
"""
function _maps_finite_extrema(A)
    vals = filter(isfinite, vec(A))
    isempty(vals) && return (0.0, 1.0)
    lo, hi = extrema(vals)
    lo == hi && return (Float64(lo) - 0.5, Float64(hi) + 0.5)
    return (Float64(lo), Float64(hi))
end

"""
    _maps_newax(ax; xlabel="", ylabel="", title="") -> Axis

Shared "use `ax` if given, else make a fresh `Figure`+`Axis`" helper for this group's
Cartesian plots, setting axis labels/title either way (matching MATLAB's own
`xlabel(hAx,...)`/`ylabel(hAx,...)` calls, which run regardless of whether `hAx` was
freshly created or supplied by the caller).
"""
function _maps_newax(ax; xlabel = "", ylabel = "", title = "")
    if ax === nothing
        fig = Figure()
        _maps_key_layout!(fig.layout)   # the figure is the map's own: key at fig[1, 2]
        ax = Axis(fig[1, 1]; xlabel = _texlabel(xlabel), ylabel = _texlabel(ylabel),
                  title = _texlabel(title))
    else
        ax.xlabel = _texlabel(xlabel)
        ax.ylabel = _texlabel(ylabel)
        ax.title = _texlabel(title)
    end
    return ax
end

# Layouts that belong to one map axis and its key (colour bar / legend). A map draws its key
# beside or below the axis only inside such a layout, never in the caller's own grid: there
# the next cell is someone else's (a second panel at `fig[1, 2]` was
# squashed to a sliver by the first panel's colour bar). Weak keys: a deleted figure's
# layouts must not be kept alive (test_gui_leaks.jl).
const _MAPS_KEY_LAYOUTS = WeakKeyDict{GridLayout,Nothing}()

"""
    _maps_key_layout!(gl::GridLayout) -> gl

Mark `gl` as holding one map axis plus its key, so [`_maps_key_cells`](@ref) puts the key in
`gl`'s next column/row instead of nesting the axis again. For layouts made to hold exactly
one map axis: a fresh figure's (`_maps_newax`) and the GUI viewers' plot slot
(`guiPlotWithSidePanel`).
"""
function _maps_key_layout!(gl::GridLayout)
    _MAPS_KEY_LAYOUTS[gl] = nothing
    return gl
end

"""
    _maps_own_layout!(ax) -> Union{GridLayout,Nothing}

The layout holding `ax` and its key. If `ax` sits directly in a caller's grid (e.g.
`Axis(fig[1, 1])` of a multi-panel figure), a nested `GridLayout` is created in `ax`'s own
cell and `ax` is moved into its `[1, 1]`; the key then goes to that nested layout's `[1, 2]`
or `[2, 1]`, inside the cell the caller gave the axis. `nothing` for an axis outside any
layout.
"""
function _maps_own_layout!(ax)
    gc = ax.layoutobservables.gridcontent[]
    gc === nothing && return nothing
    haskey(_MAPS_KEY_LAYOUTS, gc.parent) && return gc.parent
    # fill the cell (`width/height = nothing`): a plain `Auto()` layout can shrink to its
    # content's natural size (guiGridLayout's docstring, JGUIA)
    sub = GridLayout(gc.parent[gc.span.rows, gc.span.cols]; width = nothing, height = nothing)
    sub[1, 1] = ax
    return _maps_key_layout!(sub)
end

"""
    _maps_key_cells(ax) -> (right, below)

The layout cells immediately to the right of and below `ax` inside its own key layout
([`_maps_own_layout!`](@ref)), where a map's colour bar and legend go, after deleting a
`Colorbar` left in the right cell or a `Legend` left in the one below by an earlier draw -- so
a viewer switching between a colour-mapped and a legend-keyed map never keeps both.
"""
function _maps_key_cells(ax)
    _maps_own_layout!(ax)
    function cells()
        gc = ax.layoutobservables.gridcontent[]
        gc === nothing && return ax.parent[1, end + 1], ax.parent[end + 1, 1]
        return (gc.parent[gc.span.rows, gc.span.cols.stop + 1],
                gc.parent[gc.span.rows.stop + 1, gc.span.cols])
    end
    right, below = cells()
    oldKeys = [filter(c -> c isa Colorbar, contents(right)); filter(c -> c isa Legend, contents(below))]
    isempty(oldKeys) && return right, below
    foreach(delete!, oldKeys)
    # the emptied row/column would otherwise keep its share of the space (the map shrank to a
    # third of the viewer after Confidence -> Mode type); trimming can renumber the cells
    gc = ax.layoutobservables.gridcontent[]
    gc === nothing || trim!(gc.parent)
    return cells()
end

"""
    _maps_legend_below(ax) -> Legend

Horizontal `Legend` of the labelled plots on `ax`, in the cell below it. For maps whose data
reach every corner, where an `axislegend` covers points (MATLAB's `'Location','best'` has no
Makie equivalent). Below rather than beside: in a side-by-side figure the cell to the right
is the next panel.
"""
function _maps_legend_below(ax)
    _, below = _maps_key_cells(ax)
    return Legend(below, ax; orientation = :horizontal, tellheight = true, tellwidth = false)
end

"""
    _maps_colorbar_beside(ax; colormap, colorrange, label="") -> Colorbar

Places a standalone `Colorbar` in the column immediately to the right of `ax` inside `ax`'s
own key layout ([`_maps_own_layout!`](@ref)): column 2 of a fresh figure made by
[`_maps_newax`](@ref), column 2 of the GUI viewers' plot slot, or -- for an axis the caller
put straight into a multi-panel `Figure` -- column 2 of a layout nested in that axis's own
cell, so the bar never takes the caller's next cell.

A `Colorbar` already in that cell (a viewer redrawing into the same axis) is deleted first,
so redraws never stack bars. The bar follows later changes to the colour range of the first
colour-mapped `Heatmap`/`Scatter` on `ax` (a viewer's colour fields, `setAxisRange!(…, :c, …)`):
built with fixed `limits`, it would otherwise keep showing the range it was drawn with.
"""
function _maps_colorbar_beside(ax; colormap, colorrange, label = "")
    pos, _ = _maps_key_cells(ax)
    cb = Colorbar(pos; colormap = colormap, limits = colorrange, label = _texlabel(label))
    for p in ax.scene.plots
        (p isa Makie.Heatmap || p isa Makie.Scatter || p isa Makie.Poly) || continue   # Poly: polar map
        p.colorrange[] isa Makie.Automatic && continue
        on(p.colorrange) do r
            cb.limits[] = (Float64(r[1]), Float64(r[2]))
        end
        break
    end
    return cb
end

"""
    _maps_range_selection(v, lims, argName) -> BitVector

Mask of the samples `v` inside `lims = (lo, hi)` (inclusive; a `NaN` entry, or `lims =
nothing`, sets no limit on that side) -- port of `plotPolarHeatmap.m`'s local function
`rangeSelection`, same errors and the same round-off tolerance (`1e-9 * maximum(abs, v)`, so a
limit typed from a printed sample value keeps that sample).
"""
function _maps_range_selection(v::AbstractVector{<:Real}, lims, argName::AbstractString)
    (lims === nothing || isempty(lims)) && return trues(length(v))
    (length(lims) == 2 && all(l -> l isa Real, lims)) ||
        throw(ArgumentError("plotPolarHeatmap: $argName must be (lo, hi), got $(repr(lims))"))
    lo, hi = Float64(lims[1]), Float64(lims[2])
    isnan(lo) && (lo = -Inf)
    isnan(hi) && (hi = Inf)
    hi <= lo && throw(ArgumentError("Vis:plotPolarHeatmap:invalidRange -- $argName " *
        "($(lims[1]), $(lims[2])) is empty or inverted."))
    tol = 1e-9 * maximum(abs, v)
    sel = (v .>= lo - tol) .& (v .<= hi + tol)
    count(sel) < min(2, length(v)) && throw(ArgumentError("Vis:plotPolarHeatmap:rangeTooNarrow -- " *
        "$argName ($(lims[1]), $(lims[2])) keeps $(count(sel)) sample(s); at least 2 are needed to draw a map."))
    return sel
end

"""
    _maps_polar_angle_edges(a, e) -> (e, isFull)

Outer angle edges of a polar heatmap -- port of `plotPolarHeatmap.m`'s local function
`polarAngleEdges`. `a` are the drawn angles [deg] (monotonic), `e` their cell edges from
[`pcolorCenteredGrid`](@ref). The outer two edges are moved onto the first/last angle, so the
wedge never reaches past the swept range; angles that go round the full circle (the gap from
the last angle back to the first, `360 - span`, is no larger than the largest step) instead
close one 360-degree disc, the wrap-round gap split between the two end cells (a repeated end
angle such as `0:30:360` stops at 0 and 360) -- no seam, no overlap.
"""
function _maps_polar_angle_edges(a::AbstractVector{<:Real}, e::AbstractVector{<:Real})
    e = Float64.(collect(e))
    length(a) < 2 && return e, false   # degenerate single angle -- keep the unit width
    span = abs(a[end] - a[1])
    gap = 360.0 - span                 # from the last angle round to the first
    s = sign(a[end] - a[1])            # angles may decrease (pcolorCenteredGrid allows it)
    if gap <= maximum(abs.(diff(a))) + 1e-9 * 360
        gap = max(gap, 0.0)            # span >= 360 (a repeated end angle): stop at the ends
        e[1] = a[1] - s * gap / 2
        e[end] = a[end] + s * gap / 2
        return e, true
    end
    e[1] = a[1]
    e[end] = a[end]
    return e, false
end

"""
    _maps_polar_grid!(ax, angles, radius, isFullCircle = false, innerRing = false) -> gridXY

Hand-drawn radial rings + angular spokes + labels, the decoration a real `PolarAxis` gives
for free -- needed here because [`plotPolarHeatmap`](@ref) draws on a plain `Axis` (see this
file's header for why). Port of `guliwerr/visual/@Vis/private/visPcolorCentered.m`'s sibling
local function `drawPolarGrid` (`plotPolarHeatmap.m`): 4 rings (skipping r=0), spokes every
30 degrees across the DATA's own angular extent (so a half-disc sweep draws a half-disc grid,
not a full circle implying data that isn't there); closed rings for a full circle. With
`innerRing` (radius cropped from below) the innermost ring is drawn too and the spokes start
there, so the grid and the axes fit the annulus.
"""
function _maps_polar_grid!(ax, angles, radius, isFullCircle::Bool = false, innerRing::Bool = false)
    gridXY = Point2f[]   # label anchors and spoke starts, for _maps_fit_polar_limits!
    rMin, rMax = minimum(radius), maximum(radius)
    rMax <= rMin && return gridXY   # degenerate single-radius input -- nothing sensible to draw

    angMin, angMax = minimum(angles), maximum(angles)
    thArc = isFullCircle ? range(0.0, 360.0, length = 200) : range(angMin, angMax, length = 200)
    gridColor = RGBf(0.55, 0.55, 0.55)

    nRings = 4
    ringRadii = collect(range(rMin, rMax, length = nRings + 1))
    innerRing || popfirst!(ringRadii)   # skip the innermost sample unless it is a cropped inner edge
    for r in ringRadii
        lines!(ax, r .* cosd.(thArc), r .* sind.(thArc); color = gridColor, linewidth = 0.75)
        anchor = Point2f(r * cosd(thArc[end]), r * sind(thArc[end]))
        push!(gridXY, anchor)
        text!(ax, anchor; text = " " * _maps_fmt_g(r, 3),   # MATLAB sprintf(' %.3g'), above the anchor
              color = gridColor, fontsize = 10, align = (:left, :bottom))
    end

    angStep = 30.0
    angTicks = collect(angMin:angStep:angMax)
    if isFullCircle
        filter!(t -> t < angMin + 360 - 1e-9, angTicks)   # no second spoke on top of the first
    elseif isempty(angTicks) || angTicks[end] != angMax
        push!(angTicks, angMax)
    end
    rSpoke0 = innerRing ? rMin : 0.0   # empty centre: the spokes start at the annulus
    for a in angTicks
        lines!(ax, [rSpoke0, rMax] .* cosd(a), [rSpoke0, rMax] .* sind(a); color = gridColor, linewidth = 0.75)
        anchor = Point2f(1.06 * rMax * cosd(a), 1.06 * rMax * sind(a))
        push!(gridXY, Point2f(rSpoke0 * cosd(a), rSpoke0 * sind(a)), anchor)
        text!(ax, anchor; text = _maps_fmt_g(a, 6) * "°",   # MATLAB sprintf('%g')
              color = gridColor, fontsize = 10, align = (:center, :center))
    end
    return gridXY
end

"""
    _maps_fmt_g(x, sig) -> String

`x` to `sig` significant digits without a trailing `.0` -- MATLAB's `%.<sig>g` for the polar
grid labels (`2`, `1.67`, `90°`, not `2.0`, `90.0°`).
"""
function _maps_fmt_g(x::Real, sig::Integer)
    v = round(Float64(x); sigdigits = sig)
    return isinteger(v) && abs(v) < 1e15 ? string(Int(v)) : string(v)
end

"""
    _maps_fit_polar_limits!(ax, pts) -> Nothing

Fix `ax`'s limits to the drawn cells, grid and label anchors `pts` plus a margin of 6 % of the
larger span for the label text -- port of `plotPolarHeatmap.m`'s `fitPolarLimits`. Makie's
auto limits count only a label's anchor, so the outer spoke labels (at 1.06 x rMax) were cut
at the axis edge.
"""
function _maps_fit_polar_limits!(ax, pts)
    isempty(pts) && return nothing
    xs, ys = first.(pts), last.(pts)
    span = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys))
    span > 0 || return nothing   # degenerate (a point) -- leave the auto limits
    pad = 0.06 * span
    limits!(ax, minimum(xs) - pad, maximum(xs) + pad, minimum(ys) - pad, maximum(ys) + pad)
    return nothing
end

# -----------------------------------------------------------------------------------------
# plotPolarHeatmap -- port of guliwerr/visual/@Vis/plotPolarHeatmap.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotPolarHeatmap(angles, radius, C; ax = nothing,
                                colormap = :viridis, colorrange = nothing,
                                angRange = nothing, radRange = nothing) -> Axis

Generic (angle, radius, colour) map drawn in polar form on a plain Cartesian `Axis` -- see
this file's header for why `PolarAxis` is not used here. `angles` [deg], `radius`
(nonnegative), `C` is `[length(radius) x length(angles)]`, already scaled by the caller
(colour scaling is this function's caller's job, matching MATLAB's own docstring: "Colour
scaling..., colormap, clim and colorbar are left to the CALLER").

`angRange = (lo, hi)` [deg] draws only the angle samples inside it (inclusive; a `NaN` entry
is that limit from the data), `radRange` the same for the radius -- MATLAB's optional 5th/6th
arguments. The radius stays the true radius (no re-basing), so a `radRange` minimum above
the smallest radius leaves an empty centre; the grid follows the drawn ranges (the innermost
ring marks a cropped inner edge, the spokes start there). An inverted range, or one keeping
fewer than 2 samples of an axis that has more, throws (`Vis:plotPolarHeatmap:invalidRange` /
`:rangeTooNarrow`). A caller that crops scales the WHOLE map first (and passes `colorrange`),
so a crop never changes the colours, as [`plotDispersionMap`](@ref) does.

The outer angle edges sit on the first/last drawn angle, so the wedge never reaches past the
swept range; angles that go round the full circle close one 360-degree disc instead
(`_maps_polar_angle_edges`).

`colormap`/`colorrange` are extra optional keywords beyond the stub's documented
`(angles, radius, C; ax=nothing)` -- an additive, backward-compatible extension (not part of
the ported MATLAB signature, which has no notion of a Makie colormap object) that lets a
direct standalone call render sensibly on its own (`colorrange` defaults to the data's own
finite extrema) AND lets [`plotGreenMap`](@ref)/[`plotDispersionMap`](@ref) pass through the
EXACT colour treatment their own Cartesian branch uses, for a consistent look between the two
`plotType`s.
"""
function GuliwerrJ.plotPolarHeatmap(angles::AbstractVector{<:Real}, radius::AbstractVector{<:Real},
                                     C::AbstractMatrix{<:Real}; ax = nothing,
                                     colormap = :viridis, colorrange = nothing,
                                     angRange = nothing, radRange = nothing)
    all(isfinite, angles) || throw(ArgumentError("plotPolarHeatmap: angles must be finite"))
    all(isfinite, radius) || throw(ArgumentError("plotPolarHeatmap: radius must be finite"))
    all(>=(0), radius) || throw(ArgumentError("plotPolarHeatmap: radius must be nonnegative"))
    size(C) == (length(radius), length(angles)) ||
        throw(ArgumentError("plotPolarHeatmap:incorrectSize -- C must be " *
            "$(length(radius))x$(length(angles)), got $(size(C))"))

    # crop to the requested ranges
    angSel = _maps_range_selection(angles, angRange, "angRange")
    radSel = _maps_range_selection(radius, radRange, "radRange")
    innerRing = minimum(radius[radSel]) > minimum(radius)   # cropped from below: mark the inner edge
    angles = angles[angSel]
    radius = radius[radSel]
    C = C[radSel, angSel]

    angEdges, radEdges, _ = pcolorCenteredGrid(angles, radius, C)
    angEdges, isFullCircle = _maps_polar_angle_edges(angles, angEdges)   # wedge stops at the range
    radEdges = max.(radEdges, 0.0)   # an extrapolated inner edge can dip below the innermost
                                       # sample; negative radius is meaningless here

    nR = length(radius)
    nA = length(angles)
    polys = Vector{Makie.Polygon}(undef, nR * nA)
    cols = Vector{Float64}(undef, nR * nA)
    k = 0
    for ia in 1:nA, ir in 1:nR
        k += 1
        a0, a1 = angEdges[ia], angEdges[ia + 1]
        r0, r1 = radEdges[ir], radEdges[ir + 1]
        polys[k] = Makie.Polygon(Point2f[
            (r0 * cosd(a0), r0 * sind(a0)),
            (r1 * cosd(a0), r1 * sind(a0)),
            (r1 * cosd(a1), r1 * sind(a1)),
            (r0 * cosd(a1), r0 * sind(a1)),
        ])
        cols[k] = C[ir, ia]
    end

    cr = colorrange === nothing ? _maps_finite_extrema(cols) : colorrange
    axOut = _maps_newax(ax)
    poly!(axOut, polys; color = cols, colormap = colormap, colorrange = cr, strokewidth = 0)
    axOut.aspect = DataAspect()
    hidedecorations!(axOut)
    hidespines!(axOut)
    gridXY = _maps_polar_grid!(axOut, angles, radius, isFullCircle, innerRing)
    _maps_fit_polar_limits!(axOut, vcat([pt for q in polys for pt in q.exterior], gridXY))
    return axOut
end

# -----------------------------------------------------------------------------------------
# plotGreenMap -- port of guliwerr/visual/@Vis/plotGreenMap.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotGreenMap(sweepResult, scaleMode = :log, climRange = (-4.0, -1.0),
                            plotType = :cartesian; ax = nothing, component = "G13eff")
        -> (Axis, Colorbar)

Green's-function angular map -- `|G13_eff|` (default; any `"GIJ"`/`"GIJeff"` is recomputed,
see [`greenComponentData`](@ref)) heatmap, angle x velocity. Port of `Vis.plotGreenMap`
(as MATLAB: standard clim `[-4, -1]`). Throws `Vis:greenComponentData:noGreenData` for a
`:ritzOnly` sweep. `plotType` -- `:cartesian` (default) | `:polar`
([`plotPolarHeatmap`](@ref), same colour treatment).
"""
function GuliwerrJ.plotGreenMap(sweepResult::Union{CalcAngSweepHS,CalcAngSweepLayered},
                                 scaleMode::Symbol = :log,
                                 climRange = (-4.0, -1.0),
                                 plotType::Symbol = :cartesian;
                                 ax = nothing, component = "G13eff")
    absMap, label, velAxis = greenComponentData(sweepResult, component)
    visValidateChoice(scaleMode, (:log, :linear), "plotGreenMap", "scaleMode")
    visValidateChoice(plotType, (:cartesian, :polar), "plotGreenMap", "plotType")

    plotData, cbLabel = scaleGreenData(absMap, scaleMode, label)
    colorrange = scaleMode === :log ? (Float64(climRange[1]), Float64(climRange[2])) :
                 _maps_finite_extrema(plotData)

    axOut = if plotType === :cartesian
        a = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "velocity [km/s]")
        heatmap!(a, sweepResult.angles, velAxis, permutedims(plotData);
                 colormap = _MAPS_GREEN_CMAP, colorrange = colorrange)
        a
    else
        GuliwerrJ.plotPolarHeatmap(sweepResult.angles, velAxis, plotData;
                                    ax = ax, colormap = _MAPS_GREEN_CMAP, colorrange = colorrange)
    end

    cb = _maps_colorbar_beside(axOut; colormap = _MAPS_GREEN_CMAP, colorrange = colorrange,
                                label = cbLabel)
    return axOut, cb
end

# -----------------------------------------------------------------------------------------
# plotDispersionMap -- port of guliwerr/visual/@Vis/plotDispersionMap.m
# -----------------------------------------------------------------------------------------

"""
    _maps_isofreq_heatmap(slice, scaleMode, climRange, plotType, ax, polarRange = nothing) -> Axis

Shared angle x kParRange Green `|G|` heatmap, used both directly (`CalcIsofreqAngSweepLayered`)
and for one selected omega0 slice of `CalcFreqAngSweep2Layered`. Port of
`guliwerr/visual/@Vis/plotDispersionMap.m`'s local function `plotIsofreqAngSweepHeatmap`.
`polarRange` crops the polar view AFTER the colour scaling (see [`plotDispersionMap`](@ref)).
"""
function _maps_isofreq_heatmap(slice, scaleMode::Symbol, climRange, plotType::Symbol, ax,
                               polarRange = nothing)
    visValidateChoice(scaleMode, (:log, :linear), "plotDispersionMap", "scaleMode")
    visValidateChoice(plotType, (:cartesian, :polar), "plotDispersionMap", "plotType")
    polarRange === nothing || isempty(polarRange) || length(polarRange) == 4 ||
        throw(ArgumentError("plotDispersionMap: polarRange must be (aMin, aMax, kMin, kMax), " *
                            "got $(repr(polarRange))"))
    angRange, kRange = (polarRange === nothing || isempty(polarRange)) ? (nothing, nothing) :
                       ((polarRange[1], polarRange[2]), (polarRange[3], polarRange[4]))

    plotData, cbLabel = scaleGreenData(slice.absGMap, scaleMode, "G_{33}")
    colorrange = scaleMode === :log ? (Float64(climRange[1]), Float64(climRange[2])) :
                 _maps_finite_extrema(plotData)

    axOut = if plotType === :cartesian
        a = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "kParRange")
        heatmap!(a, slice.angles, slice.kParRange, permutedims(plotData);
                 colormap = _MAPS_GREEN_CMAP, colorrange = colorrange)
        a
    else
        # colorrange comes from the WHOLE map (log: climRange; linear: its extrema), so a
        # crop leaves the colours as they are
        GuliwerrJ.plotPolarHeatmap(slice.angles, slice.kParRange, plotData;
                                    ax = ax, colormap = _MAPS_GREEN_CMAP, colorrange = colorrange,
                                    angRange = angRange, radRange = kRange)
    end

    _maps_colorbar_beside(axOut; colormap = _MAPS_GREEN_CMAP, colorrange = colorrange,
                           label = cbLabel)
    return axOut
end

"""
    GuliwerrJ.plotDispersionMap(sweepResult::CalcWavevecAngSweep2Layered, omegaIdx = 1,
                                 scaleMode = :log, climRange = (-5.0, -2.0),
                                 plotType = :cartesian; ax = nothing, polarRange = nothing) -> Axis

isoWavevec 2D case: scatter of classified SAW points (angle, wavelength), coloured by LOCAL
RANK within each point's own cluster (`sawVelMap2D[iw,ia]` is already velocity-sorted
ascending, so rank is position in that array). These are ranks, not tracked branches -- for
connected branch lines use `plotDispersionCurves`. No Green magnitude here, so
`scaleMode`/`climRange`/`plotType`/`polarRange` are ignored: always a Cartesian scatter,
matching MATLAB.
"""
function GuliwerrJ.plotDispersionMap(sweepResult::CalcWavevecAngSweep2Layered,
                                      omegaIdx::Integer = 1, scaleMode::Symbol = :log,
                                      climRange = (-5.0, -2.0), plotType::Symbol = :cartesian;
                                      ax = nothing, polarRange = nothing)
    nWav, nAngles = size(sweepResult.sawVelMap2D)
    allAng = Float64[]
    allWav = Float64[]
    allRank = Float64[]
    for iw in 1:nWav, ia in 1:nAngles
        v = sweepResult.sawVelMap2D[iw, ia]
        n = length(v)
        n == 0 && continue
        append!(allAng, fill(sweepResult.angles[ia], n))
        append!(allWav, fill(sweepResult.wavelengths[iw], n))
        append!(allRank, 1:n)
    end

    axOut = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "wavelength",
                         title = "colour = local branch rank (no branch tracking yet)")
    scatter!(axOut, allAng, allWav; color = allRank, colormap = :viridis, markersize = 8)
    _maps_colorbar_beside(axOut; colormap = :viridis, colorrange = _maps_finite_extrema(allRank))
    return axOut
end

"""
    GuliwerrJ.plotDispersionMap(sweepResult::CalcFreqAngSweep2Layered, omegaIdx = 1,
                                 scaleMode = :log, climRange = (-5.0, -2.0),
                                 plotType = :cartesian; ax = nothing, polarRange = nothing) -> Axis

isoFreq 2D case (angle x omega0, each omega0 its own angle x kParRange Green `|G|` heatmap
slice): plots ONE selected `omegaIdx` slice. `polarRange` as for the
`CalcIsofreqAngSweepLayered` method.
"""
function GuliwerrJ.plotDispersionMap(sweepResult::CalcFreqAngSweep2Layered,
                                      omegaIdx::Integer = 1, scaleMode::Symbol = :log,
                                      climRange = (-5.0, -2.0), plotType::Symbol = :cartesian;
                                      ax = nothing, polarRange = nothing)
    (1 <= omegaIdx <= length(sweepResult.omega0List)) ||
        throw(ArgumentError("plotDispersionMap: omegaIdx must be an integer in " *
            "1:$(length(sweepResult.omega0List)), got $omegaIdx"))
    slice = sweepResult.sweeps[omegaIdx]
    axOut = _maps_isofreq_heatmap(slice, scaleMode, climRange, plotType, ax, polarRange)
    axOut.title = "omega0 = $(round(sweepResult.omega0List[omegaIdx], sigdigits = 4))"
    return axOut
end

"""
    GuliwerrJ.plotDispersionMap(sweepResult::CalcIsofreqAngSweepLayered, omegaIdx = 1,
                                 scaleMode = :log, climRange = (-5.0, -2.0),
                                 plotType = :cartesian; ax = nothing, polarRange = nothing) -> Axis

isoFreq, one omega0 (angle x kParRange): Green `|G|` heatmap, the same `ColMapGrayOrange`
treatment [`plotGreenMap`](@ref) uses. `omegaIdx` is ignored (no outer omega0 loop here).

`polarRange = (aMin, aMax, kMin, kMax)` -- MATLAB's 7th argument: with `plotType = :polar`,
draw only the angles in `[aMin, aMax]` [deg] and the kParRange samples in `[kMin, kMax]`
([`plotPolarHeatmap`](@ref)'s `angRange`/`radRange`; a `NaN` entry is that limit from the
data). kParRange stays the true radius, so a `kMin` above the smallest kParRange leaves an
empty centre. The colour data are scaled on the WHOLE map before cropping (`:log` stays
normalised to the map's own peak, `:linear` keeps the whole map's extrema), so a crop never
changes the colours. Ignored for `:cartesian`, where axis limits do the same job.
"""
function GuliwerrJ.plotDispersionMap(sweepResult::CalcIsofreqAngSweepLayered,
                                      omegaIdx::Integer = 1, scaleMode::Symbol = :log,
                                      climRange = (-5.0, -2.0), plotType::Symbol = :cartesian;
                                      ax = nothing, polarRange = nothing)
    return _maps_isofreq_heatmap(sweepResult, scaleMode, climRange, plotType, ax, polarRange)
end

"""
    GuliwerrJ.plotDispersionMap(sweepResult::CalcIsofreqSingleLayered, omegaIdx = 1,
                                 scaleMode = :log, climRange = nothing,
                                 plotType = :cartesian; ax = nothing, polarRange = nothing) -> Axis

isoFreq, one angle, one omega0 (kParRange only): 1D line, `|G_{33}|` (scaled) vs. kParRange.
No angle axis at all, so `omegaIdx`/`plotType`/`polarRange` are ignored: always a Cartesian line.
`climRange` is the y-range for `:log`, default `(-5, 0)` (the normalised peak sits at 0);
the x-range always spans the whole kParRange.
"""
function GuliwerrJ.plotDispersionMap(sweepResult::CalcIsofreqSingleLayered,
                                      omegaIdx::Integer = 1, scaleMode::Symbol = :log,
                                      climRange = nothing, plotType::Symbol = :cartesian;
                                      ax = nothing, polarRange = nothing)
    visValidateChoice(scaleMode, (:log, :linear), "plotDispersionMap", "scaleMode")
    plotData, yLabelStr = scaleGreenData(sweepResult.absG, scaleMode, "G_{33}")
    axOut = _maps_newax(ax; xlabel = "kParRange", ylabel = yLabelStr)
    lines!(axOut, sweepResult.kParRange, plotData)
    if scaleMode === :log
        yr = climRange === nothing ? (-5.0, 0.0) : climRange
        ylims!(axOut, Float64(yr[1]), Float64(yr[2]))
    end
    xlims!(axOut, extrema(sweepResult.kParRange)...)
    return axOut
end

# -----------------------------------------------------------------------------------------
# plotAngularMap -- port of guliwerr/visual/@Vis/plotAngularMap.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotAngularMap(sweepResult, plotType = :cartesian; ax = nothing) -> Axis

SAW velocity vs. angle -- Cartesian (velocity) or polar (SLOWNESS = 1/velocity, the standard
slowness-surface representation -- a real behavioural difference from `:cartesian`, not just
a coordinate-system swap, matching MATLAB). Every `sawVelMap[ia]` entry may be empty or hold
several velocities; flattened into one flat series across every angle. Limiting-velocity
reference lines are deliberately NOT drawn here -- `plotClassificationDiagnostic` is where
they belong (matches MATLAB's own docstring).

`plotType = :polar` returns a `PolarAxis` (`:cartesian` returns a plain `Axis`) -- mirroring
MATLAB's own `axes()`/`polaraxes()` split for this function. Unlike
[`plotPolarHeatmap`](@ref)'s pcolor-style maps, this is a plain scatter of discrete points --
exactly the primitive Makie's native `PolarAxis` renders correctly (verified separately from
the heatmap-on-`PolarAxis` finding documented at the top of this file), so no manual
pol2cart/quad-mesh workaround is needed here.
"""
function GuliwerrJ.plotAngularMap(sweepResult::Union{CalcAngSweepHS,CalcAngSweepLayered},
                                   plotType::Symbol = :cartesian; ax = nothing)
    visValidateChoice(plotType, (:cartesian, :polar), "plotAngularMap", "plotType")

    angles = sweepResult.angles
    allAngles = Float64[]
    allVels = Float64[]
    for ia in eachindex(angles)
        v = sweepResult.sawVelMap[ia]
        append!(allAngles, fill(angles[ia], length(v)))
        append!(allVels, v)
    end

    if plotType === :cartesian
        axOut = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "SAW velocity [km/s]")
        scatter!(axOut, allAngles, allVels; marker = :xcross, color = :red, markersize = 10)
        return axOut
    else
        axOut = ax === nothing ? PolarAxis(Figure()[1, 1]) : ax
        scatter!(axOut, deg2rad.(allAngles), 1 ./ allVels; marker = :xcross, color = :red,
                 markersize = 10)
        return axOut
    end
end

# -----------------------------------------------------------------------------------------
# plotRitzModeMap -- port of guliwerr/visual/@Vis/plotRitzModeMap.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotRitzModeMap(sweepResult, criterion = :ritzScore,
                               velCutoffFactor = 1.10; ax = nothing) -> Axis

Every computed Ritz mode as an angle x velocity scatter, coloured by a Ritz-mode criterion
([`visRitzCriterion`](@ref)): `:ritzScore` (default, dB; modes supporting no candidate as
small dark-grey dots) | `:freqDisp` (half-space: red ramp below the veto
`RitzScore.MIN_FREQDISP`, grey above, colour range [0, 1]) | `:depthInsensitivity`. Port of
`Vis.plotRitzModeMap`. `velCutoffFactor` -- upper velocity cutoff as a
multiple of the sweep's max longitudinal limiting velocity (`nothing`/`Inf` disables it).
Sorted ascending so the highest values draw on top; black background.
"""
function GuliwerrJ.plotRitzModeMap(sweepResult::Union{CalcAngSweepHS,CalcAngSweepLayered},
                                    criterion::Symbol = :ritzScore,
                                    velCutoffFactor::Union{Real,Nothing} = 1.10;
                                    ax = nothing)
    visValidateChoice(criterion, visRitzCriterionNames(), "plotRitzModeMap", "criterion")

    velCutoff = if velCutoffFactor === nothing || !isfinite(velCutoffFactor)
        Inf
    else
        longVel = visPropOrEmpty(sweepResult, (:longVelMap, :subLongVelMap))
        if longVel === nothing || isempty(longVel) || all(isnan, longVel)
            longVel = [something(visPropOrEmpty(c, (:longLimVel, :subLongLimVel)), NaN)
                       for c in sweepResult.cs]
        end
        (isempty(longVel) || all(isnan, longVel)) &&
            throw(ArgumentError("Vis:plotRitzModeMap:noLongVel -- longitudinal limiting velocity " *
                "is unavailable (calcMode was not :full) -- cannot apply velCutoffFactor; " *
                "pass nothing or Inf to disable it."))
        velCutoffFactor * maximum(filter(!isnan, longVel))
    end

    angles = sweepResult.angles
    allAng = Float64[]; allVel = Float64[]; allCrit = Float64[]
    info = (label = String(criterion), vetoLevel = NaN)
    for iAngle in eachindex(angles)
        ritz = sweepResult.cs[iAngle].ritzSolver
        vels = ritz.vels[1:ritz.nCompModes]
        critVal, info = visRitzCriterion(sweepResult.cs[iAngle], criterion)
        keep = vels .<= velCutoff
        append!(allAng, fill(Float64(angles[iAngle]), count(keep)))
        append!(allVel, vels[keep])
        append!(allCrit, critVal[keep])
    end

    axOut = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "velocity [km/s]",
                         title = "Ritz mode map -- $(info.label)")
    axOut.backgroundcolor = :black
    faint = isnan.(allCrit)
    if criterion === :ritzScore && any(faint)
        scatter!(axOut, allAng[faint], allVel[faint]; color = Makie.RGBf(0.35, 0.35, 0.35),
                 markersize = 3)
    end
    keepC = .!faint
    order = sortperm(allCrit[keepC])   # highest plotted last (on top)
    cAng = allAng[keepC][order]; cVel = allVel[keepC][order]; cVal = allCrit[keepC][order]
    cmap, critRange = _maps_ritz_criterion_colour(info, cVal)
    scatter!(axOut, cAng, cVel; color = cVal, colormap = cmap, colorrange = critRange,
             markersize = 6)
    _maps_colorbar_beside(axOut; colormap = cmap, colorrange = critRange, label = info.label)
    return axOut
end

"""Colormap and range of a Ritz-mode criterion -- port of private/visRitzCriterionColour.m:
plain grey, auto range; with a veto level, a red ramp below the veto then grey, range [0, 1]."""
function _maps_ritz_criterion_colour(info, vals)
    N = 256
    isnan(info.vetoLevel) && return (Makie.to_colormap(:grays), _maps_finite_extrema(vals))
    nVeto = round(Int, N * info.vetoLevel)
    ramp = range(0.25, 1, length = nVeto)
    vetoRows = [Makie.RGBf(r, 0.25r, 0.25r) for r in ramp]
    keepRows = [Makie.RGBf(g, g, g) for g in range(0, 1, length = N - nVeto)]
    return (vcat(vetoRows, keepRows), (0.0, 1.0))
end

# -----------------------------------------------------------------------------------------
# plotRitzModeMapPlate -- port of guliwerr/visual/@Vis/plotRitzModeMapPlate.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotRitzModeMapPlate(sweepResult::CalcAngSweepPlate, criterion = :modeType,
                                    velCutoffFactor = 1.10; ax = nothing) -> Axis

Plate analogue of [`plotRitzModeMap`](@ref): every computed Ritz mode as an angle x velocity
scatter, shaded by mode-TYPE classification (`RitzSolverLamb.modesType`/
`modeTypeConfidence`) rather than SAW's `modeRecog` criteria -- and there is no Green's
function map option at all. `criterion = :modeType` (default) colours by the 4 discrete
Lamb/plate mode types ([`plateModeTypeStyle`](@ref)'s names/colours, one labelled `scatter!`
series per type plus a legend below the axis, a discrete classification having no natural colorbar);
`criterion = :confidence` uses a continuous `:grays` colormap + colorbar in `[0,1]`, as
[`plotRitzModeMap`](@ref) does. `velCutoffFactor` -- upper velocity cutoff as a multiple of
the MAXIMUM over every angle of the structure's bottom-layer (and top-layer, if different)
Christoffel longitudinal limiting velocity, computed fresh via [`visPlateLongLimVel`](@ref)
since `CalcAngSweepPlate` stores no `longVelMap` of its own (pass `nothing`/`Inf` to disable).
"""
function GuliwerrJ.plotRitzModeMapPlate(sweepResult::CalcAngSweepPlate,
                                         criterion::Symbol = :modeType,
                                         velCutoffFactor::Union{Real,Nothing} = 1.10;
                                         ax = nothing)
    visValidateChoice(criterion, (:modeType, :confidence), "plotRitzModeMapPlate", "criterion")
    angles = sweepResult.angles

    velCutoff = if velCutoffFactor === nothing || !isfinite(velCutoffFactor)
        Inf
    else
        longLimByAngle = [visPlateLongLimVel(sweepResult.structure, a) for a in angles]
        velCutoffFactor * maximum(longLimByAngle)
    end

    allAng = Float64[]
    allVel = Float64[]
    allType = Int[]
    allConf = Float64[]
    for iAngle in eachindex(angles)
        vels, types, conf = visPlateRitzModeData(sweepResult.cs[iAngle].ritzSolver)
        keep = vels .<= velCutoff
        append!(allAng, fill(angles[iAngle], count(keep)))
        append!(allVel, vels[keep])
        append!(allType, types[keep])
        append!(allConf, conf[keep])
    end

    axOut = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "velocity [km/s]",
                         title = "Ritz mode map (Plate) -- $criterion")

    if criterion === :modeType
        typeNames, typeColors = plateModeTypeStyle()
        for it in 1:4
            mask = allType .== it
            any(mask) || continue
            col = RGBf(typeColors[it, 1], typeColors[it, 2], typeColors[it, 3])
            scatter!(axOut, allAng[mask], allVel[mask]; color = col, label = typeNames[it],
                     markersize = 6)
        end
        axOut.backgroundcolor = :white
        _maps_legend_below(axOut)   # the branches reach every corner of the map
    else
        order = sortperm(allConf)   # highest confidence plotted last (on top)
        axOut.backgroundcolor = :black
        scatter!(axOut, allAng[order], allVel[order]; color = allConf[order], colormap = :grays,
                 colorrange = (0.0, 1.0), markersize = 6)
        _maps_colorbar_beside(axOut; colormap = :grays, colorrange = (0.0, 1.0),
                               label = "mode-type confidence")
    end
    return axOut
end

# -----------------------------------------------------------------------------------------
# plotRitzSpectrumMap -- port of guliwerr/visual/@Vis/plotRitzSpectrumMap.m
# -----------------------------------------------------------------------------------------

"""
    GuliwerrJ.plotRitzSpectrumMap(sweepResult, scaleMode = :log, climRange = (-4.0, -1.0),
                                   plotType = :cartesian; ax = nothing, showCands = false)
        -> (Axis, Colorbar)

Angle x velocity map of the Ritz spectrum `|S(v)|`, rebuilt from the stored modal numerators
(no solve; the default background of a `:ritzOnly` result). Same scale conventions as
[`plotGreenMap`](@ref) (clim `[-4, -1]`); `plotType` only `:cartesian` (the slot keeps the
argument order of `plotGreenMap`). `showCands` marks every angle's Ritz candidates at their
supporting modes' velocities (red dots). Port of `Vis.plotRitzSpectrumMap`; numeric half
[`ritzSpectrumMapData`](@ref).
"""
function GuliwerrJ.plotRitzSpectrumMap(sweepResult::Union{CalcAngSweepHS,CalcAngSweepLayered},
                                        scaleMode::Symbol = :log, climRange = (-4.0, -1.0),
                                        plotType::Symbol = :cartesian; ax = nothing,
                                        showCands::Bool = false)
    visValidateChoice(plotType, (:cartesian,), "plotRitzSpectrumMap", "plotType")
    angles, velAxis, plotData, cbLabel, _ = ritzSpectrumMapData(sweepResult, scaleMode)
    colorrange = scaleMode === :log ? (Float64(climRange[1]), Float64(climRange[2])) :
                 _maps_finite_extrema(plotData)
    axOut = _maps_newax(ax; xlabel = "angle [deg]", ylabel = "velocity [km/s]",
                         title = "Ritz spectrum map")
    heatmap!(axOut, angles, velAxis, permutedims(plotData); colormap = _MAPS_GREEN_CMAP,
             colorrange = colorrange)
    if showCands
        for (ia, c) in enumerate(sweepResult.cs)
            isempty(c.ritzScoreCands) && continue
            mv = [p.modeVel for p in c.ritzScoreCands]
            scatter!(axOut, fill(Float64(angles[ia]), length(mv)), mv; color = :red,
                     markersize = 5)
        end
    end
    cb = _maps_colorbar_beside(axOut; colormap = _MAPS_GREEN_CMAP, colorrange = colorrange,
                                label = cbLabel)
    return axOut, cb
end

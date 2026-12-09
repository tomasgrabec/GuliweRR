function [hOut, hAx] = plotPolarHeatmap(angles, radius, C, hAx, angRange, radRange)
%%% Draw a 2D angle x radius heatmap in polar form, on ordinary Cartesian axes
%%% >> [hOut, hAx] = plotPolarHeatmap(angles, radius, C, hAx, angRange, radRange)
%%%
%%% INPUT: 1. angles .. [nAngles x 1] angles [deg] -- plotted exactly as
%%%                     given, NOT mirrored/extended to a full circle. Pass
%%%                     a 0-360 deg array directly if a full disc is wanted;
%%%                     a 0-180 deg array draws a half-disc wedge.
%%%        2. radius  .. [nRadius x 1] radial axis (e.g. velocity, kParRange)
%%%        3. C       .. [nRadius x nAngles] colour data -- already scaled
%%%                     (log-normalised or not); this function does no
%%%                     scaling itself, it only draws
%%%  (opt) 4. hAx      .. target axes (created fresh if omitted) -- MUST be
%%%                     plain axes(), not polaraxes(): the latter cannot host
%%%                     pcolor/surf in any current MATLAB release (see
%%%                     docs/reference/architecture/visual.md).
%%%  (opt) 5. angRange .. [lo hi] [deg]: draw only the angle samples inside it
%%%                     (inclusive); a NaN entry is that limit from the data.
%%%                     Default [] (all angles)
%%%  (opt) 6. radRange .. [lo hi]: the same for the radius samples. The radius
%%%                     stays the true radius (no re-basing), so lo above the
%%%                     smallest radius leaves an empty centre. Default [] (all)
%%% OUTPUT: hOut .. pcolor handle
%%%         hAx  .. axes used (axis 'equal' and 'off' -- the hand-drawn grid
%%%                 replaces the default x/y ticks; x/y limits fixed to the
%%%                 drawn cells, grid and labels plus a margin, since auto
%%%                 limits leave text out and cut the outer labels)
%%%
%%% A range that is inverted, or keeps fewer than 2 samples of an axis that has
%%% more, errors (Vis:plotPolarHeatmap:invalidRange / :rangeTooNarrow). The grid
%%% (rings, spokes, labels) covers exactly the drawn ranges; when the radius is
%%% cropped from below, the innermost ring marks the inner edge and the spokes
%%% start there. A caller that crops must scale the colour data of the WHOLE map
%%% first, so cropping never changes the colours (Vis.plotDispersionMap does).
%%%
%%% Angle edges: the outer cell edges sit ON the first/last angle, so the wedge
%%% never reaches past the swept range (Vis.pcolorCenteredGrid alone would put
%%% them half a step beyond). Exception: angles that go round the full circle
%%% -- the gap from the last angle back to the first (360 - span) is no larger
%%% than the largest step -- are drawn as one closed 360 deg disc, the
%%% wrap-round gap split between the two end cells (for a repeated end angle
%%% such as 0:30:360, the end cells stop at 0 and 360), so the disc has neither
%%% a seam nor an overlap.
%%%
%%% Colour scaling (log/linear), colormap, clim and colorbar are left to the
%%% CALLER: this replaces only the pcolor + axis-decoration half of a Cartesian
%%% call, so both display modes get identical colour treatment.
%%%
%%% Generic over any (angle, radius, colour) map, not Green-function-specific.

    validateattributes(angles, {'double'}, {'vector', 'real', 'finite'}, ...
        'plotPolarHeatmap', 'angles');
    validateattributes(radius, {'double'}, {'vector', 'real', 'finite', 'nonnegative'}, ...
        'plotPolarHeatmap', 'radius');
    angles = angles(:)';
    radius = radius(:);
    validateattributes(C, {'double'}, {'size', [numel(radius), numel(angles)]}, ...
        'plotPolarHeatmap', 'C');
    if nargin < 5; angRange = []; end
    if nargin < 6; radRange = []; end

    %%% crop to the requested ranges
    angSel = rangeSelection(angles, angRange, 'angRange');
    radSel = rangeSelection(radius, radRange, 'radRange');
    innerRing = min(radius(radSel)) > min(radius);   % cropped from below: mark the inner edge
    angles = angles(angSel);
    radius = radius(radSel);
    C      = C(radSel, angSel);

    if nargin < 4 || isempty(hAx)
        figure();
        hAx = axes();
    end
    hold(hAx, 'on');

    [angEdges, radEdges, CPadded] = Vis.pcolorCenteredGrid(angles, radius, C);
    [angEdges, isFullCircle] = polarAngleEdges(angles, angEdges);
    radEdges = max(radEdges, 0);   % an extrapolated inner edge can dip below the
                                    % innermost sample; a negative radius is meaningless
                                    % here and would flip that ring to the opposite
                                    % angle under pol2cart
    [Theta, R] = meshgrid(deg2rad(angEdges), radEdges);
    [X, Y]     = pol2cart(Theta, R);
    hOut = pcolor(hAx, X, Y, CPadded);
    shading(hAx, 'flat');
    axis(hAx, 'equal');
    axis(hAx, 'off');

    gridXY = drawPolarGrid(hAx, angles, radius, isFullCircle, innerRing);
    fitPolarLimits(hAx, X, Y, gridXY);
end

function fitPolarLimits(hAx, X, Y, gridXY)
%%% Fix the axes limits to the drawn cells, the grid and its label anchors, plus
%%% a margin for the label text -- MATLAB's auto limits leave text out, so the
%%% outer spoke labels (at 1.06 x rMax) were cut off at the axes edge
%%% >> fitPolarLimits(hAx, X, Y, gridXY)
    allX = [X(:); gridXY(:, 1)];
    allY = [Y(:); gridXY(:, 2)];
    span = max(max(allX) - min(allX), max(allY) - min(allY));
    if ~(span > 0)
        return   % degenerate (a point) -- leave the auto limits
    end
    pad = 0.06 * span;   % about one label height/half-width at the usual sizes
    xlim(hAx, [min(allX) - pad, max(allX) + pad]);
    ylim(hAx, [min(allY) - pad, max(allY) + pad]);
end

function sel = rangeSelection(v, lims, argName)
%%% Logical mask of the samples v inside lims = [lo hi] (inclusive; a NaN
%%% entry, or lims = [], sets no limit on that side)
%%% >> sel = rangeSelection(v, lims, argName)
    if isempty(lims)
        sel = true(size(v));
        return
    end
    validateattributes(lims, {'double'}, {'numel', 2, 'real'}, 'plotPolarHeatmap', argName);
    lo = lims(1);
    hi = lims(2);
    if isnan(lo); lo = -Inf; end
    if isnan(hi); hi = Inf; end
    if hi <= lo
        error('Vis:plotPolarHeatmap:invalidRange', ...
            '%s [%g %g] is empty or inverted.', argName, lims(1), lims(2));
    end
    tol = 1e-9 * max(abs(v));   % a limit typed from a printed sample value must
                                % not drop that sample to round-off
    sel = v >= lo - tol & v <= hi + tol;
    if nnz(sel) < min(2, numel(v))
        error('Vis:plotPolarHeatmap:rangeTooNarrow', ...
            '%s [%g %g] keeps %d sample(s); at least 2 are needed to draw a map.', ...
            argName, lims(1), lims(2), nnz(sel));
    end
end

function [e, isFull] = polarAngleEdges(a, e)
%%% Outer angle edges: on the first/last angle, or closed round the full circle
%%% >> [e, isFull] = polarAngleEdges(a, e)
%%%
%%% INPUT: 1. a .. [1 x n] drawn angles [deg], monotonic
%%%        2. e .. [1 x (n+1)] cell edges from Vis.pcolorCenteredGrid
%%% OUTPUT: e      .. the same edges, outer two replaced (plotPolarHeatmap's docblock)
%%%         isFull .. true when a goes round the full circle
    isFull = false;
    if numel(a) < 2
        return   % degenerate single angle -- keep pcolorCenteredGrid's unit width
    end
    span = abs(a(end) - a(1));
    gap  = 360 - span;              % from the last angle round to the first
    s    = sign(a(end) - a(1));     % angles may decrease (pcolorCenteredGrid allows it)
    if gap <= max(abs(diff(a))) + 1e-9 * 360
        isFull = true;
        gap = max(gap, 0);          % span >= 360 (a repeated end angle): stop at the ends
        e(1)   = a(1)   - s * gap / 2;
        e(end) = a(end) + s * gap / 2;
    else
        e(1)   = a(1);
        e(end) = a(end);
    end
end

function gridXY = drawPolarGrid(hAx, angles, radius, isFullCircle, innerRing)
%%% Hand-drawn radial rings and angular spokes, labelled -- the decoration a real
%%% polaraxes() would give for free, needed here because pcolor requires a plain
%%% axes(). Rings span the drawn angles (closed for a full circle); with
%%% innerRing (radius cropped from below) the innermost ring is drawn too and the
%%% spokes start there, so the grid and the axes fit the annulus.
%%% >> gridXY = drawPolarGrid(hAx, angles, radius, isFullCircle, innerRing)
%%% OUTPUT: gridXY .. [n x 2] label anchors and spoke starts, for fitPolarLimits
    gridColor = [0.55, 0.55, 0.55];
    gridXY = zeros(0, 2);
    rMin = min(radius);
    rMax = max(radius);
    if rMax <= rMin
        return   % degenerate single-radius input -- nothing sensible to draw
    end

    angMin = min(angles);
    angMax = max(angles);
    if isFullCircle
        thArc = linspace(0, 2*pi, 200);
    else
        thArc = linspace(deg2rad(angMin), deg2rad(angMax), 200);   % the data's actual angular
                                                                     % extent, so a 0-180 deg input
                                                                     % draws half-rings and the grid
                                                                     % never implies absent data
    end

    nRings    = 4;
    ringRadii = linspace(rMin, rMax, nRings + 1);
    if ~innerRing
        ringRadii = ringRadii(2:end);   % skip the innermost sample (r=0 for a radius from 0: a point)
    end
    ringLabelXY = zeros(numel(ringRadii), 2);
    for iR = 1:numel(ringRadii)
        r = ringRadii(iR);
        plot(hAx, r * cos(thArc), r * sin(thArc), ':', ...
            'Color', gridColor, 'LineWidth', 0.75, 'HandleVisibility', 'off');
        ringLabelXY(iR, :) = [r * cos(thArc(end)), r * sin(thArc(end))];
        text(hAx, ringLabelXY(iR, 1), ringLabelXY(iR, 2), sprintf(' %.3g', r), ...
            'Color', gridColor, 'FontSize', 8, 'VerticalAlignment', 'bottom');
    end

    angStep  = 30;   % deg
    angTicks = angMin:angStep:angMax;
    if isFullCircle
        angTicks = angTicks(angTicks < angMin + 360 - 1e-9);   % no second spoke on top of the first
    elseif isempty(angTicks) || angTicks(end) ~= angMax
        angTicks = [angTicks, angMax];
    end
    rSpoke0 = 0;
    if innerRing
        rSpoke0 = rMin;   % empty centre: the spokes start at the annulus
    end
    spokeXY = zeros(2 * numel(angTicks), 2);   % spoke start + its label anchor
    for iA = 1:numel(angTicks)
        a = angTicks(iA);
        plot(hAx, [rSpoke0, rMax] * cosd(a), [rSpoke0, rMax] * sind(a), ':', ...
            'Color', gridColor, 'LineWidth', 0.75, 'HandleVisibility', 'off');
        spokeXY(2*iA - 1, :) = rSpoke0 * [cosd(a), sind(a)];
        spokeXY(2*iA, :)     = 1.06 * rMax * [cosd(a), sind(a)];
        text(hAx, spokeXY(2*iA, 1), spokeXY(2*iA, 2), sprintf('%g\xB0', a), ...
            'Color', gridColor, 'FontSize', 8, 'HorizontalAlignment', 'center');
    end
    gridXY = [ringLabelXY; spokeXY];
end

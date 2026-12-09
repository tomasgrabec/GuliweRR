function gs = setup(structure, angle, varargin)
%%% Build the velocity-independent part of a Green solve once, for many GreenSolver.calc calls.
%%% >> gs = GreenSolver.setup(structure, angle)
%%% >> gs = GreenSolver.setup(structure, angle, 'Eta', 3e-4, 'ScanMode', 'isoFreq', 'Omega0', w0)
%%% >> g  = GreenSolver.calc(gs, velRange, forceDir, displDir, 'ComputeMinus', tf)
%%%
%%% INPUT:  1. structure .. Structure object; mater(1)=substrate, mater(nLay)=surface
%%%         2. angle     .. propagation angle [degrees]
%%%  (opt)  Name-Value ([] = default), fixed for the setup:
%%%         'Eta'      .. limiting-absorption damping (default 3e-4)
%%%         'ScanMode' .. 'isoWavevec' (default) | 'isoFreq'
%%%         'Omega0'   .. isoFreq reference velocity [km/s]; default [] = max(velRange)
%%%                       of each calc call, as in the direct call
%%%
%%% OUTPUT: GreenSetup object: validated options, the rotated layers' sextic tables
%%%         (Calc_DetW_byChristoffel), traction and Christoffel contraction matrices,
%%%         near-isotropic flags and film depths.
%%%
%%% GreenSolver.calc(gs, velRange, I, J) gives the bitwise same object as
%%% GreenSolver.calc(structure, angle, velRange, I, J, <the same options>): the direct
%%% call builds its setup with this function and then runs the same per-velocity code.
%%% Only the setup work (rotation, anisotropy screen, sextic tables) is not repeated:
%%% it is roughly a quarter of a single-velocity call for cubic layers, and more for
%%% lower symmetries, whose anisotropy ratio is scanned per setup.
%%% Velocity range, (forceDir, displDir), 'ComputeMinus' and the full output (nargout > 1)
%%% are per call. Errors carry GreenSolver.calc's identifiers, since calc is the usual
%%% entry point. The near-isotropic and tiny-eta notices are raised here, i.e. once per
%%% setup. Julia counterpart: green_setup.
%%%
%%% See GreenSolver.calc (DAMPING, NEAR-ISOTROPIC NOTICE) and
%%% docs/reference/architecture/green.md.

%%% ------- numerical constants -----------------------------------------------
TINY_ETA_WARN_THRESH = 1e-7;  %%% below: low-order sextic coefficients near rounding (warning)

%%% ------- limiting absorption (see DAMPING in calc.m's docblock) -----------
%%% eta must sit far above roots()' accuracy on a DOUBLE root (~sqrt(eps) ~
%%% 1.5e-8) and far below the spacing between physically distinct roots (O(1)
%%% in these normalised units). 1e-5 to 1e-3 all satisfy that, so substrate
%%% classification alone does not pin the value down.
%%%
%%% What does: eta is threaded through the whole solve, so it also sets the
%%% SAW/Rayleigh peak's lineshape in G. A bound (non-leaky) Rayleigh peak is a
%%% true pole of the undamped problem, so at very small eta its raw peak HEIGHT
%%% does not converge under any finite velocity-axis sampling. Raising eta
%%% gives the pole a finite, sampling-independent width (Lorentzian-type
%%% broadening, peak height x FWHM conserved) at the cost of compressing the
%%% peak and broadening genuinely leaky (pseudo-SAW) modes: the damping adds
%%% eta*v/2 to a pole's own half-width, so a narrow leaky line can be dominated
%%% by it. 3e-4 is the chosen compromise: residual sampling noise on a bound
%%% peak of a few per cent (docs/reference/architecture/green.md).
LIMITING_ABSORPTION_ETA = 3e-4;

%%% ------- options and validation --------------------------------------------
%%% Name-Value options: a plain loop rather than inputParser (cheap per call)
opts = struct('ScanMode', 'isoWavevec', 'Omega0', [], 'Eta', LIMITING_ABSORPTION_ETA);
optNames = fieldnames(opts);
if mod(numel(varargin), 2) ~= 0
    error('GreenSolver:calc:badOption', 'Options must be Name-Value pairs.');
end
for iOpt = 1:2:numel(varargin)
    name = varargin{iOpt};
    hit  = [];
    if ischar(name) || (isstring(name) && isscalar(name))
        hit = find(strcmpi(char(name), optNames));
    end
    if isempty(hit)
        error('GreenSolver:calc:badOption', ...
            'Unknown setup option (expected ''ScanMode'', ''Omega0'' or ''Eta'').');
    end
    if ~isempty(varargin{iOpt + 1})
        opts.(optNames{hit}) = varargin{iOpt + 1};
    end
end
scanMode = opts.ScanMode;
omega0   = opts.Omega0;
eta      = opts.Eta;

validateattributes(structure, {'Structure'}, {'scalar'}, 'GreenSolver.calc', 'structure');
validateattributes(angle, {'double'}, {'scalar', 'real', 'finite'}, 'GreenSolver.calc', 'angle');
validateattributes(eta, {'double'}, {'scalar', 'real', 'finite', 'positive'}, 'GreenSolver.calc', 'Eta');
%%% Tiny eta: at (within ~1e-8 relative of) a bulk velocity along the surface where
%%% the two shear waves are degenerate (k3 -> 0, e.g. cubic [100] at sqrt(c44/rho)),
%%% the sextic's low-order coefficients (~eta^2) are differences of O(1e6) terms and
%%% fall below rounding, so the small k3 roots are noise
%%% (docs/reference/architecture/green.md, "Conditioning", "Tiny eta").
TINY_ETA_ID = 'GreenSolver:calc:tinyEta';
if eta < TINY_ETA_WARN_THRESH
    OnceWarning.issue(TINY_ETA_ID, ...
        ['Eta = %.3g < %.0e: at a degenerate shear bulk velocity along the surface ' ...
         '(e.g. cubic [100] at sqrt(c44/rho)) the small k3 roots are rounding noise; G ' ...
         'within ~1e-8 relative of it may be off by ~1e-4 relative, or NaN. See ' ...
         'docs/reference/architecture/green.md, ' ...
         '"Conditioning". (Shown once per session; warning(''on'', ''%s'') to re-enable.)'], ...
        eta, TINY_ETA_WARN_THRESH, TINY_ETA_ID);
end
if ~isempty(omega0)
    %%% [] stays: each calc call then takes max(velRange), as the direct call always did
    validateattributes(omega0, {'double'}, {'scalar', 'real', 'finite', 'positive'}, 'GreenSolver.calc', 'Omega0');
end
if ~(ischar(scanMode) || (isstring(scanMode) && isscalar(scanMode))) || ...
        ~ismember(char(scanMode), {'isoWavevec', 'isoFreq'})
    error('GreenSolver:calc:badScanMode', ...
        'ScanMode must be ''isoWavevec'' or ''isoFreq''; got ''%s''', string(scanMode));
end
if structure.nLay < 1
    error('GreenSolver:calc:emptyStructure', 'Structure must contain at least one layer (substrate).');
end

%%% ------- layer setup -------------------------------------------------------
%%% Internal ordering: iLay=1 = surface (top), iLay=nLay = substrate.
%%% Structure ordering: mater(1) = substrate (bottom), mater(nLay) = surface (top).
%%% The internal reversal matches the Every 2002 convention (free surface first).
nLay = structure.nLay;

elTen   = cell(nLay, 1);   %%% rotated elastic tensors, internal order
density = zeros(nLay, 1);  %%% densities [g/cm³], internal order

for iLay = 1:nLay
    vIdx = nLay - iLay + 1;  %%% index into structure.mater (reversed)
    mat0 = structure.mater(vIdx);

    %%% Standard (Every/Maznev) coordinate convention: x1=propagation, x3=surface
    %%% normal/depth, rotated within the native surface plane to the propagation angle.
    elTen{iLay}   = mat0.GetStandardElastTensor(angle);
    density(iLay) = mat0.rho;
end

%%% ------- near-isotropic material flag/warning -----------------------------
%%% The check is on the material's actual computed anisotropy ratio, not on
%%% symmClassNo. See docs/reference/architecture/green.md ("Near-isotropic materials").
NEAR_ISO_ANGLE_STEP  = 15;    %%% coarse angular scan step [deg] for the screen
NEAR_ISO_WARN_THRESH = 1.01;  %%% (fastest shear/slowest shear)^2 threshold
isIsotropic = false(nLay, 1);  %%% per layer: use Calc_U_allVel's closed-form
                                %%% SH/SV degenerate branch instead of eig()

%%% Dedup via MATLAB's own warning on/off state: a sweep calls calc() once per
%%% point, so without it this notice fires at every point. OnceWarning keeps it
%%% once per session in a parallel sweep too (the warning state is per thread; the
%%% parallel loops hand worker warnings to the client). TRADE-OFF: after the first material trips it,
%%% a second, genuinely different near-isotropic material on the same thread
%%% stays silent too — acceptable for a notice about an internal numerical
%%% branch, not a correctness warning.
WARN_ID = 'GreenSolver:calc:nearIsotropic';

for iLay = 1:nLay
    %%% The ratio is rotation-invariant: ElastConsts stores it exactly for isotropic
    %%% and cubic constants (shearAnisotropyRatio), so those need no scan here. NaN
    %%% (lower symmetry): scan this layer's rotated tensor.
    anisoRatio = structure.mater(nLay - iLay + 1).elConsts.shearAnisotropyRatio;
    if ~isfinite(anisoRatio)
        anisoRatio = ElastConsts.CalcAnisotropyRatio(elTen{iLay}, NEAR_ISO_ANGLE_STEP);
    end
    isIsotropic(iLay) = anisoRatio < NEAR_ISO_WARN_THRESH;
    if isIsotropic(iLay)
        OnceWarning.issue(WARN_ID, ...
            ['Layer %d/%d (internal order, surface-first) has shear anisotropy ' ...
             'ratio %.6f (< %.3f threshold) -- close enough to isotropic that ' ...
             'GreenSolver uses a closed-form SH/SV basis for the degenerate shear ' ...
             'branch instead of eig() (exact for isotropic, an approximation that ' ...
             'improves as the ratio -> 1 for near-isotropic materials). See ' ...
             'docs/reference/architecture/green.md, "Near-isotropic materials", for the full finding. ' ...
             '(Shown once per session -- further occurrences, including from OTHER near-' ...
             'isotropic materials, are suppressed; warning(''on'', ''%s'') to re-enable.)'], ...
            iLay, nLay, anisoRatio, NEAR_ISO_WARN_THRESH, WARN_ID);
    end
end

%%% Layer thicknesses in internal order (surface-first).
%%% relDepth = h/lambda is converted to the k_par=1 normalised units used
%%% here via h_norm = 2*pi*relDepth, matching GammaMatrix.rawByDepth's own
%%% convention. See docs/reference/architecture/green.md ("relDepth -> physical phase
%%% factor") for the derivation.
nFilm = nLay - 1;  %%% number of film layers (0 for half-space)
cumDepthFromBelow = zeros(0, 1);
if nFilm > 0
    h = zeros(nFilm, 1);
    for iLay = 1:nFilm
        vIdx    = nLay - iLay + 1;  %%% internal film iLay corresponds to Structure layer vIdx
        h(iLay) = 2*pi * structure.calcParams(vIdx).relDepth;
    end
    %%% cumDepthFromBelow(iLay) = sum of film thicknesses from film iLay to the bottom film.
    %%% This is the depth of the top of film iLay below the substrate interface (x3=0).
    H_total          = sum(h);
    cumDepthFromBelow = H_total - [0; cumsum(h(1:end-1))];  %%% nFilm × 1
end

%%% ------- per-layer kernel tables (velocity-independent) --------------------
%%% DetW [7 x 4]: the velocity-INDEPENDENT part of the sextic k3-finder (see
%%% Calc_DetW_byChristoffel); calc multiplies it by [1; w; w^2; w^3] for its axis.
%%% C3 for calcTractionCols, elTenPerm for Calc_U_allVel's Gamma: both depend only
%%% on the layer's elastic tensor. Only the k1=+1 branch is ever built (k1=-1
%%% follows by reciprocity, see calc.m's ±k PARITY); k2 is always 0.
k1 = 1;
k2 = 0;
DetW_lay      = cell(nLay, 1);
C3_lay        = cell(nLay, 1);
elTenPerm_lay = cell(nLay, 1);
for iLay = 1:nLay
    DetW_lay{iLay}      = Calc_DetW_byChristoffel(elTen{iLay}, density(iLay), k1, k2);
    C3_lay{iLay}        = reshape(squeeze(elTen{iLay}(3,:,:,:)), [3,9]);  %%% rows=l, cols=(q-1)*3+p
    elTenPerm_lay{iLay} = reshape(permute(elTen{iLay}, [1,3,2,4]), 9, 9);
end

%%% ------- wrap -------------------------------------------------------------
gs = GreenSetup(struct('nLay', nLay, 'nFilm', nFilm, 'density', density, ...
    'isIsotropic', isIsotropic, 'DetW_lay', {DetW_lay}, 'C3_lay', {C3_lay}, ...
    'elTenPerm_lay', {elTenPerm_lay}, 'cumDepthFromBelow', cumDepthFromBelow, ...
    'eta', eta, 'scanMode', char(scanMode), 'omega0', omega0));

end  %%% end of setup


%% ============================================================
%%  LOCAL FUNCTIONS
%% ============================================================

function DetW = Calc_DetW_byChristoffel(elTen, rho, k1, k2)
%%% Velocity-INDEPENDENT part of the sextic k3-finder.
%%% >> DetW = Calc_DetW_byChristoffel(elTen, rho, k1, k2)
%%%
%%% The k3-finder needs the determinant of a 3x3 matrix of quadratics in
%%% P (= -i k3)
%%%
%%%     d(ll,n)(P) = c_ln*P^2 + b_ln*P + (a_ln + rho*delta_ln*w),   w = omega^2
%%%
%%% a_ln, b_ln, c_ln contain no omega, so the ONLY velocity dependence is the
%%% additive rho*delta_ln*w on the three DIAGONAL entries. A determinant is
%%% multilinear in its rows and each row contributes at most one factor of w, so
%%%
%%%     Det(P; w) = D0(P) + D1(P)*w + D2(P)*w^2 + D3(P)*w^3
%%%
%%% exactly — a cubic in w with polynomial-in-P coefficients, which is what
%%% lets the whole velocity axis be evaluated in one matrix product.
%%%
%%% OUTPUT: DetW [7 x 4] — row i = coefficient of P^(7-i) (descending, roots()'
%%% convention), column j = coefficient of w^(j-1). The caller recovers the
%%% per-velocity polynomial as Det = DetW * [1; w; w^2; w^3].
%%%
%%% D0..D3 come out exactly (no fit, no Symbolic Math Toolbox) by writing each
%%% d entry as a BIVARIATE polynomial in (P, w) — a 3x2 coefficient matrix,
%%% rows = P^2/P^1/P^0, columns = w^0/w^1 — so each polynomial multiplication
%%% is a conv2(). Convolution is index-additive, so the mixed descending-P /
%%% ascending-w ordering is harmless as long as it stays consistent.
%%%
%%% NOTE: k1 enters a quadratically and b linearly, so DetW depends on the
%%% k-sign; setup() only ever builds k1=+1 (k1=-1 follows by reciprocity). k2 is
%%% architecturally 0 in this file but is kept general here.

d2 = cell(3, 3);   %%% d2{ll,n} = [3 x 2] bivariate coefficient matrix in (P, w)
for ll = 1:3
    for n = 1:3
        a_ln = -elTen(ll,1,n,1)*k1*k1 ...
               - (elTen(ll,1,n,2)+elTen(ll,2,n,1))*k1*k2 ...
               - elTen(ll,2,n,2)*k2*k2;
        b_ln = -1i*(elTen(ll,1,n,3)+elTen(ll,3,n,1))*k1 ...
               - 1i*(elTen(ll,2,n,3)+elTen(ll,3,n,2))*k2;
        c_ln =  elTen(ll,3,n,3);
        M = complex(zeros(3, 2));
        M(:,1) = [c_ln; b_ln; a_ln];       %%% w^0 column: the original quadratic
        M(3,2) = rho * (ll == n);           %%% w^1 column: only the P^0 diagonal term
        d2{ll,n} = M;
    end
end

tp = @(x, y, z) conv2(x, conv2(y, z));   % triple bivariate polynomial product

DetW = tp(d2{3,3}, d2{1,1}, d2{2,2}) ...
     + tp(d2{3,1}, d2{1,2}, d2{2,3}) ...
     + tp(d2{2,1}, d2{1,3}, d2{3,2}) ...
     - tp(d2{3,1}, d2{1,3}, d2{2,2}) ...
     - tp(d2{3,3}, d2{1,2}, d2{2,1}) ...
     - tp(d2{1,1}, d2{2,3}, d2{3,2});
end

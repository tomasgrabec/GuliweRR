classdef GreenSetup
%%% The velocity-independent part of a GreenSolver.calc solve, for one (structure, angle)
%%% and one set of setup options (Eta, ScanMode, Omega0). Built by GreenSolver.setup.
%%%
%%% Value class with read-only properties: a setup carries no state between calls, so
%%% one setup can serve any number of GreenSolver.calc(gs, velRange, I, J) calls (e.g. a
%%% peak refinement that evaluates one velocity at a time), also on parfor workers.
%%% Every such call gives the bitwise same result as the direct call
%%% GreenSolver.calc(structure, angle, velRange, I, J, 'Eta', ..., 'ScanMode', ...,
%%% 'Omega0', ...), which itself builds a setup and runs the same code.
%%%
%%% Julia counterpart: GreenSetup / green_setup (juliaPort/guliwerrJ).
%%%
%%% Usage:
%%%   gs = GreenSolver.setup(structure, angle, 'Eta', 3e-4)
%%%   g  = GreenSolver.calc(gs, 2.85, 1, 3);   % g.G_eff = G13_eff at 2.85 km/s
%%%
%%% Properties are in GreenSolver.calc's internal layer order: index 1 = surface film ...
%%% nLay = substrate (the reverse of Structure's order).
%%%
%%% GuliweRR v6.0

    properties (SetAccess = immutable)
        nLay(1,1)        double = 0    % number of layers (1 = half-space)
        nFilm(1,1)       double = 0    % number of films, nLay - 1
        density(:,1)     double        % [g/cm^3] per layer, internal order
        isIsotropic(:,1) logical       % per layer: closed-form SH/SV basis at degenerate shear roots
        DetW_lay                       % {nLay x 1} [7 x 4] velocity-independent sextic tables
        C3_lay                         % {nLay x 1} [3 x 9] traction contraction matrices
        elTenPerm_lay                  % {nLay x 1} [9 x 9] Christoffel (Gamma) contraction matrices
        cumDepthFromBelow(:,1) double  % nFilm x 1, normalised film-top depths (empty for a half-space)
        eta(1,1)         double = NaN  % limiting-absorption damping
        scanMode         char          % 'isoWavevec' | 'isoFreq'
        omega0           double        % isoFreq reference velocity [km/s]; [] = max of each call's velRange
    end

    methods (Access = {?GreenSolver})
        function obj = GreenSetup(s)
            %%% Wrap the fields computed by GreenSolver.setup (not for direct use).
            %%% >> obj = GreenSetup(s)
            %%%
            %%% INPUT: 1. s .. struct with one field per property
            obj.nLay              = s.nLay;
            obj.nFilm             = s.nFilm;
            obj.density           = s.density;
            obj.isIsotropic       = s.isIsotropic;
            obj.DetW_lay          = s.DetW_lay;
            obj.C3_lay            = s.C3_lay;
            obj.elTenPerm_lay     = s.elTenPerm_lay;
            obj.cumDepthFromBelow = s.cumDepthFromBelow;
            obj.eta               = s.eta;
            obj.scanMode          = s.scanMode;
            obj.omega0            = s.omega0;
        end
    end

end

%% Demo 2 -- angular sweep, Cu (001)
%
% A 'full' half-space sweep over 0-90 deg (Ritz, Christoffel and Green's function),
% opened in the combined viewer. Narrated in examples/tutorials/tutorial_02_angular_map.m
% and tutorial_03_modal_shape.m.
%
% Run run('guliwerr/init.m') from the project root first (tutorial_01 says why).

%% Structure
mat = Material.FromLibrary('Cu', [0 0 1; 1 0 0]);      % library constants and density, (001) orientation

relDepth = 20;
legOrder = 50;
str = Structure(mat, CalcParams(relDepth, legOrder), 'Cu_001', 500);

%% Sweep
anglesAll = 0:1:90;
sw = Calc.angSweepHS(str, anglesAll, 'full', 'full');   % angles, calcMode, retentionLevel
sw.greenVelStep = 0.004;                                % km/s
tic; sw = sw.calc(); toc

%% GUI -- combined viewer (interactive session only)
gui = Gui.combinedViewer(sw);
gui.setAxisRange('c',[-3 -1])
gui.show();


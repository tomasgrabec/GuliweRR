%% Demo 3 -- angle x wavelength double sweep, NiTi austenite film on MgO
%
% The epitaxial NiTi film on MgO(100) of Grabec et al. 2024, Ultrasonics 138, 107211:
% a 3.06 um film with the paper's austenite constants (the density is an example
% value; the paper gives none). The MgO substrate comes from the materials library;
% the paper's own fitted values are in the comment next to it. Opens the
% double-sweep viewer at 10 um. Narrated in examples/tutorials/tutorial_05_layered_green.m,
% tutorial_06_film_on_substrate.m and tutorial_07_dispersion_map_and_viewer.m.
%
% Run run('guliwerr/init.m') from the project root first (tutorial_01 says why).

%% Structure
matMgO  = Material.FromLibrary('MgO', [0 0 1; 1 0 0]);                     % library (Yoneda 1990)
% matMgO = Material(ElastConsts([290.2, 104.0, 149.1], 2), 3.58, [0 0 1; 1 0 0], 'MgO');   % values used in the paper
matNiTi = Material(ElastConsts([184.7, 151.5, 150.9, 183.3, 33.98, 33.70], 3), 6.45, ...
                   [0 0 1; 1 1 0], 'NiTi austenite');                      % tetragonal I; 45 deg epitaxy; fitted, not in the library
str = Structure(matMgO, CalcParams(20, 40), 'NiTi_on_MgO', 500);
str = str.AddLayer(matNiTi, CalcParams(1, 40, 3060));                    % 3.06 um film

%% Double sweep -- angle x wavelength
angles = (0:5:180)';
lambdas = (3:0.5:12) * 1000;                                             % nm
sw2 = Calc.wavevecAngSweep2Layered(str, angles, lambdas, 8, 'full', 'full');   % vMax 8 km/s
tic; sw2 = sw2.calc(); toc

%% GUI -- double-sweep viewer at 10 um (interactive session only)
gui = Gui.doubleSweepViewer(sw2);
gui.onWavChanged(find(lambdas == 10000));                                % angular map at 10 um
gui.setAxisRange('y', [NaN 7]);                                          % NaN = keep
gui.setAxisRange('c', [-3 0]);                                           % log10 |G|
gui.show();

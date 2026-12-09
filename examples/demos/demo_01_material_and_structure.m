%% Demo 1 -- material, elastic constants, orientation and a layered structure
%
% A material from the library, what its stiffness tensor gives, orientations from
% EBSD Euler angles or Miller indices, bulk-wave and Young's-modulus surfaces, and a
% Cu half-space with a polycrystalline Al film, opened in the structure builder.
% Narrated in examples/tutorials/tutorial_S1_material_from_literature.m and
% tutorial_04_3d_surfaces.m.
%
% Run run('guliwerr/init.m') from the project root first (tutorial_01 says why).

%% Material from the library -- constants, density, orientation
dmCu = [0 0 1; 1 0 0];                                  % row 1 surface normal, row 2 angle-0 direction
[matCu, entryCu] = Material.FromLibrary('Cu', dmCu);    % by hand: Material(ElastConsts([170 122 74], 2), 8.96, dmCu, 'Cu (001)')
fprintf('Cu (001) from the library: %s\n', entryCu.reference);

%% ElastConsts -- what the tensor gives
ecCu = matCu.elConsts;
fprintf('\nCu stiffness, 6x6 Voigt (GPa):\n');  disp(ecCu.voigt)
fprintf('Zener ratio:                 %.2f\n', ecCu.shearAnisotropyRatio);
fprintf('Bulk modulus:                %.1f GPa\n', ElastConsts.Voigt2Bulk(ecCu.voigt));
fprintf('Young''s modulus along [100]: %.1f GPa\n', ecCu.GetYoungsModulus());

%% Orientation -- EBSD Euler angles or Miller indices
dmEbsd = Material.Euler2DirMat(254.6, 30.1, 73.7);      % Bunge ZXZ (EBSD / MTEX / SRAS)
fprintf('\nOrientation matrix of an EBSD grain (254.6, 30.1, 73.7) deg:\n');  disp(dmEbsd)
n316 = Material.Miller2DirMat([3 1 6], 2, [], 'planeNormal');   % (316) normal
d130 = Material.Miller2DirMat([1 -3 0], 2);                       % [1-30], in plane
matFe3Al = Material(ElastConsts([179.5, 119.6, 129.9], 2), 6.62, [n316; d130], 'Fe3Al (316)');   % not in the library

%% Bulk-wave and Young's surfaces
Vis.plotVelSurface(matCu);
Vis.plotYoungsSurface(matCu);
Vis.plotVelCurve(matFe3Al);                             % phase velocities in the (316) plane

%% Structure -- Cu half-space with a 200 nm polycrystalline Al film
matAlX = Material.FromLibrary('Al');                    % Al single crystal
[c11H, c44H] = matAlX.elConsts.GetHillAverages();       % polycrystal (Hill)
fprintf('\nAl film, Hill averages: c11 = %.1f GPa, c44 = %.1f GPa\n', c11H, c44H);
matAlFilm = Material(ElastConsts([c11H, c44H], 1), matAlX.rho, [], 'Al film (Hill)');

str = Structure(matCu, CalcParams(20, 50), 'Cu_001', 500);      % relDepth, legOrder
str = str.AddLayer(matAlFilm, CalcParams(1, 50, 200));          % 200 nm film on top
fprintf('Structure: %d layers (substrate first)\n', str.nLay);

%% GUI -- structure builder (interactive session only; library dropdown per layer)
gui = Gui.structureControl(str);
gui.show();

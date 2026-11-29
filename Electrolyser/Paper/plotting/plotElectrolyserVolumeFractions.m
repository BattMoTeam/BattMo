%% Volume fractions in the Electrolyser model (1D-linear geometry case)
%
% This script sets up the Electrolyser model using the same material and
% geometry input as in :battmofile:`runElectrolyser.m<Electrolyser/Examples/runElectrolyser.m>`,
% but enables the piecewise-linear ionomer / porous-transport-layer volume
% fraction profiles in the catalyst-layer regions through the geometry case
% ``'1D-linear'`` (see :battmofile:`setupElectrolyserGridFromJson.m
% <Electrolyser/Utilities/setupElectrolyserGridFromJson.m>`), then plots the
% volume fraction of each model component against the physical x-coordinate
% of its grid cell centroids.

%% Setup input

jsonstruct_material = parseBattmoJson('Electrolyser/Parameters/alkalineElectrolyser.json');
jsonstruct_geometry = parseBattmoJson('Electrolyser/Parameters/electrolysergeometry1d.json');

jsonstruct_geometry.Geometry.case = '1D-linear';

refine = true;
if refine
    jsonstruct_geometry.IonomerMembrane.cellsize                                 =  1e-1* 2.5e-06    ;
    jsonstruct_geometry.OxygenEvolutionElectrode.PorousTransportLayer.cellsize   =  1e-1*   5e-06    ;
    jsonstruct_geometry.OxygenEvolutionElectrode.CatalystLayer.cellsize          =  1e-1*   1e-07    ;
    jsonstruct_geometry.HydrogenEvolutionElectrode.PorousTransportLayer.cellsize =  1e-1*   5e-06    ;
    jsonstruct_geometry.HydrogenEvolutionElectrode.CatalystLayer.cellsize        =  1e-1*   1e-07    ;
end

illusmodif = true;
if illusmodif
    jsonstruct_geometry.OxygenEvolutionElectrode.CatalystLayer.length          = 4*1e-05;
    jsonstruct_geometry.HydrogenEvolutionElectrode.CatalystLayer.length        = 4*1e-05;
end

jsonstruct = mergeStructs({jsonstruct_material, ...
                           jsonstruct_geometry});

simsetup = setupElectrolyserSimulation(jsonstruct);

model = simsetup.model;

%% Collect, for each model component, the volume fraction and the x-coordinate of the cell centroids
%
% The ionomer membrane has a single ``volumeFraction`` field (the ionomer volume
% fraction). Each porous transport layer has a single ``solidVolumeFraction``
% field (lumping together, in the catalyst-layer region, the catalyst and the
% ionomer that intrudes from the membrane).

inm = 'IonomerMembrane';
her = 'HydrogenEvolutionElectrode';
oer = 'OxygenEvolutionElectrode';
ptl = 'PorousTransportLayer';

components = {{oer, ptl}    , ...
              {her, ptl}, ...
              {inm}};

legendtexts = {'Oxygen porous transport layer (non-catalytic solid volume fraction)'  , ...
               'Hydrogen porous transport layer (non-catalytic solid volume fraction)', ...
               'Ionomer membrane'};

%% Plot the volume fractions

figure
hold on

xs  = cell(1, numel(components));
vfs = cell(1, numel(components));

for icomp = 1 : numel(components)

    comp = components{icomp};

    submodel = model;
    for ifield = 1 : numel(comp)
        submodel = submodel.(comp{ifield});
    end

    G = submodel.G;
    % getTPFVgeometry returns the parent grid's geometry, so we index it
    % through the sub-grid's own cellmap to get this component's own centroids
    % (same pattern as used internally by, e.g., getVolumes).
    x = G.getTPFVgeometry().cells.centroids(G.mappings.cellmap);

    if isfield(submodel, 'volumeFraction') || isprop(submodel, 'volumeFraction')
        vf = submodel.volumeFraction;
    else
        vf = submodel.solidVolumeFraction;
    end

    xs{icomp}  = x;
    vfs{icomp} = vf;

    plot(x/(micro*meter), vf, '-', 'linewidth', 1.5);

end

legend(legendtexts, 'location', 'best');
xlabel('x / micrometer');
ylabel('volume fraction  [-]');
title('Volume fractions of the electrolyser model components (1D-linear case)');
grid on

%% Plot the volume fractions as a stacked area plot
%
% Each component only occupies its own sub-region of the full x-domain, so
% all the profiles are first resampled onto one common x-grid (set to zero
% outside their own region) before being handed to ``area``, which then
% stacks them cumulatively on top of each other.

xcommon = sort(unique(vertcat(xs{:})));

Y = zeros(numel(xcommon), numel(components));
for icomp = 1 : numel(components)
    Y(:, icomp) = interp1(xs{icomp}, vfs{icomp}, xcommon, 'linear', 0);
end

%%
% For the PTL, the solid volume fraction is the total solid volume fraction, which includes the catalytic part. We remove it here
Y(:, 1) = max(Y(:, 1) - Y(:, 3), 0);
Y(:, 2) = max(Y(:, 2) - Y(:, 3), 0);

colors = [0.1647, 0.4706, 0.8392; ...  % blue   (Ionomer membrane)
          0.9216, 0.4078, 0.2039; ...  % orange (Oxygen porous transport layer)
          0.1059, 0.6863, 0.4784];     % aqua   (Hydrogen porous transport layer)

figure
h = area(xcommon/(micro*meter), Y);
% for icomp = 1 : numel(components)
%     h(icomp).FaceColor = colors(icomp, :);
%     h(icomp).EdgeColor = colors(icomp, :);
% end

legend(h, legendtexts, 'location', 'best');
xlabel('x / micrometer');
ylabel('volume fraction  [-]');
title('Stacked volume fractions of the electrolyser model components (1D-linear case)');
grid on


%{
Copyright 2021-2024 SINTEF Industry, Sustainable Energy Technology
and SINTEF Digital, Mathematics & Cybernetics.

This file is part of The Battery Modeling Toolbox BattMo

BattMo is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

BattMo is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with BattMo.  If not, see <http://www.gnu.org/licenses/>.
%}

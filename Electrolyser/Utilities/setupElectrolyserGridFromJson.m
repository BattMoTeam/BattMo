function inputparams = setupElectrolyserGridFromJson(inputparams, jsonstruct)

    inm = 'IonomerMembrane';
    her = 'HydrogenEvolutionElectrode';
    oer = 'OxygenEvolutionElectrode';
    ptl = 'PorousTransportLayer';
    ctl = 'CatalystLayer';
    
    switch jsonstruct.Geometry.case

      case '1D'

        xs = nan(5, 1);
        
        xs(1) = jsonstruct.(oer).(ptl).length;
        xs(2) = jsonstruct.(oer).(ctl).length;
        xs(3) = jsonstruct.(inm).length;
        xs(4) = jsonstruct.(her).(ctl).length;        
        xs(5) = jsonstruct.(her).(ptl).length;

        cxs = [jsonstruct.(oer).(ptl).cellsize;
               jsonstruct.(oer).(ctl).cellsize;
               jsonstruct.(inm).cellsize;
               jsonstruct.(her).(ctl).cellsize;        
               jsonstruct.(her).(ptl).cellsize];

       gen = ElectrolyserGridGenerator1D(xs, cxs);
       inputparams = gen.updateElectrolyserInputParams(inputparams);

       % We add the solid volume fraction. It is piecewise constant. The inactive solid
       % phase of the porous transport layer is given by
       % PorousTransportLayer.solidWidthFraction outside the catalyst layer region and by
       % PorousTransportLayer.externalBoundaryInactiveSolidWidthFraction inside it. In
       % the catalyst layer region, the ionomer is the active phase and its volume
       % fraction is given by IonomerMembrane.widthFractions, so the total solid volume
       % fraction there is the sum of the two. That region stays porous, so the sum is
       % kept below one.

       vf_inm = ones(inputparams.(inm).G.getNumberOfCells(), 1);

       eldes = {oer, her};
       
       for ielde = 1 : numel(eldes)
           
           elde = eldes{ielde};
           winact_plain   = jsonstruct.(elde).(ptl).solidWidthFraction;
           winact_memside = jsonstruct.(elde).(ptl).externalBoundaryInactiveSolidWidthFraction;
           svf_elde = winact_plain*ones(inputparams.(elde).(ptl).G.getNumberOfCells(), 1);
           
           coupterm = inputparams.(elde).couplingTerm;
           switch elde
             case oer
               side = 'oxygenCatalystSide';
             case her
               side = 'hydrogenCatalystSide';
           end
           w_inm = jsonstruct.(inm).widthFractions.(side);
           svf_elde(coupterm.couplingcells(:, 1)) = winact_memside + w_inm;
           
           coupterms = inputparams.couplingTerms;
           coupnames = cellfun(@(x) x.name, coupterms, 'uniformoutput', false);
           coupterm = getCoupTerm(coupterms, sprintf('%s-%s', elde, inm), coupnames);
           
           vf_inm(coupterm.couplingcells(:, 2)) = w_inm;

           assert(winact_memside + w_inm < 1, ...
                  ['The inactive solid and ionomer width fractions of %s sum to one or more in the catalyst ' ...
                   'layer region, which leaves no pore space there'], elde);

           inputparams.(elde).(ptl).solidVolumeFraction = svf_elde;
           
       end

       inputparams.(inm).volumeFraction = vf_inm;

      case '1D-linear'

        xs = nan(5, 1);

        xs(1) = jsonstruct.(oer).(ptl).length;
        xs(2) = jsonstruct.(oer).(ctl).length;
        xs(3) = jsonstruct.(inm).length;
        xs(4) = jsonstruct.(her).(ctl).length;
        xs(5) = jsonstruct.(her).(ptl).length;

        cxs = [jsonstruct.(oer).(ptl).cellsize;
               jsonstruct.(oer).(ctl).cellsize;
               jsonstruct.(inm).cellsize;
               jsonstruct.(her).(ctl).cellsize;
               jsonstruct.(her).(ptl).cellsize];

        gen = ElectrolyserGridGenerator1D(xs, cxs);
        inputparams = gen.updateElectrolyserInputParams(inputparams);

        % Piecewise-linear ionomer / porous transport layer volume fractions in
        % the catalyst-layer regions. Let E and I denote, respectively, the
        % external boundary (interface with the plain porous transport layer)
        % and internal boundary (interface with the bulk ionomer membrane) of
        % each catalyst-layer region:
        %
        % Note that internal and external are named relative to the component, so the two
        % conventions are opposite: the ionomer membrane calls E its external boundary and
        % I its internal one, while the porous transport layer calls E its internal
        % boundary and I its external one.
        %
        %  - the ionomer volume fraction, that of the active phase, goes from
        %    IonomerMembrane.externalBoundaryWidthFractions at E to
        %    IonomerMembrane.internalBoundaryWidthFractions at I (a strictly
        %    positive value at E avoids a zero ionomer volume fraction, which would
        %    make the ionomer concentration variables (computed as
        %    amount/volumeFraction) blow up there)
        %  - the inactive solid volume fraction of the porous transport layer goes from
        %    PorousTransportLayer.internalBoundaryInactiveSolidWidthFraction at E to
        %    PorousTransportLayer.externalBoundaryInactiveSolidWidthFraction at I. Outside
        %    the catalyst-layer region it is PorousTransportLayer.solidWidthFraction, which
        %    the value at E need not match, so the profile may jump at that interface
        %
        % The total solid volume fraction is the sum of the two, since the ionomer that
        % fills the pore space there counts as solid. The two are carried separately. The
        % catalyst layer region stays porous, so their sum is kept below one; a zero pore
        % space gives convergence problems.
        %
        % The piecewise-constant width fractions from the json file
        % (IonomerMembrane.widthFractions) are not used here.

        vf_inm = ones(inputparams.(inm).G.getNumberOfCells(), 1);

        eldes = {oer, her};

        for ielde = 1 : numel(eldes)

            elde = eldes{ielde};

            switch elde
              case oer
                side = 'oxygenCatalystSide';
              case her
                side = 'hydrogenCatalystSide';
            end
            
            w_E = jsonstruct.(inm).externalBoundaryWidthFractions.(side);
            w_I = jsonstruct.(inm).internalBoundaryWidthFractions.(side);

            winact_plain = jsonstruct.(elde).(ptl).solidWidthFraction;
            winact_E     = jsonstruct.(elde).(ptl).internalBoundaryInactiveSolidWidthFraction;
            winact_I     = jsonstruct.(elde).(ptl).externalBoundaryInactiveSolidWidthFraction;

            svf_elde = winact_plain*ones(inputparams.(elde).(ptl).G.getNumberOfCells(), 1);

            ptlctl_coupterm = inputparams.(elde).couplingTerm;

            coupterms = inputparams.couplingTerms;
            coupnames = cellfun(@(x) x.name, coupterms, 'uniformoutput', false);
            eldeinm_coupterm = getCoupTerm(coupterms, sprintf('%s-%s', elde, inm), coupnames);

            % Both coupling terms are indexed in the same (ascending x) catalyst
            % layer cell order, so the same normalized position s drives both assignments.
            % (getTPFVgeometry returns the parent grid's geometry, so we index it
            % through the sub-grid's own cellmap, as getVolumes does internally.)
            G_ctl = inputparams.(elde).(ctl).G;
            x = G_ctl.getTPFVgeometry().cells.centroids(G_ctl.mappings.cellmap);

            switch elde
              case oer
                % ascending x goes from E (interface with plain oer-ptl) to I (interface with membrane)
                s = (x - x(1)) ./ (x(end) - x(1));
              case her
                % ascending x goes from I (interface with membrane) to E (interface with plain her-ptl)
                s = (x(end) - x) ./ (x(end) - x(1));
            end

            svf_elde(ptlctl_coupterm.couplingcells(:, 1)) = (winact_E + w_E) + ((winact_I + w_I) - (winact_E + w_E)).*s;
            vf_inm(eldeinm_coupterm.couplingcells(:, 2)) = w_E + (w_I - w_E).*s;

            assert(winact_E + w_E < 1 && winact_I + w_I < 1, ...
                   ['The inactive solid and ionomer width fractions of %s sum to one or more at a boundary of ' ...
                    'the catalyst layer region, which leaves no pore space there'], elde);

            inputparams.(elde).(ptl).solidVolumeFraction = svf_elde;

        end

        inputparams.(inm).volumeFraction = vf_inm;

      otherwise
        
        error('Geometry case not implemented');
        
    end
        
end




%{
Copyright 2021-2026 SINTEF Industry, Sustainable Energy Technology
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

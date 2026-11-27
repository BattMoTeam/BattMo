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

       % We add the solid volume fraction 

       vf_inm = ones(inputparams.(inm).G.getNumberOfCells(), 1);

       eldes = {oer, her};
       
       for ielde = 1 : numel(eldes)
           
           elde = eldes{ielde};
           svf_elde = jsonstruct.(elde).(ptl).widthFraction;
           svf_elde = svf_elde*ones(inputparams.(elde).(ptl).G.getNumberOfCells(), 1);
           
           coupterm = inputparams.(elde).couplingTerm;
           w_elde = jsonstruct.(elde).(ctl).widthFraction;
           switch elde
             case oer
               side = 'oxygenCatalystSide';
             case her
               side = 'hydrogenCatalystSide';
           end
           w_inm = jsonstruct.(inm).widthFractions.(side);
           svf_elde(coupterm.couplingcells(:, 1)) = w_elde + w_inm;
           
           coupterms = inputparams.couplingTerms;
           coupnames = cellfun(@(x) x.name, coupterms, 'uniformoutput', false);
           coupterm = getCoupTerm(coupterms, sprintf('%s-%s', elde, inm), coupnames);
           
           vf_inm(coupterm.couplingcells(:, 2)) = w_inm;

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
        %  - the ionomer volume fraction goes from IonomerMembrane.externalBoundaryWidthFractions
        %    at E to IonomerMembrane.internalBoundaryWidthFractions at I (a strictly
        %    positive value at E avoids a zero ionomer volume fraction, which would
        %    make the ionomer concentration variables (computed as
        %    amount/volumeFraction) blow up there)
        %  - the porous transport layer (total) solid volume fraction goes from its
        %    (constant) plain-layer value at E up to (1 - extra_pore_space) at I, since the ionomer that
        %    fills the pore space there counts as solid. We add extra_pore_space to avoid problems with
        %    zero pore space
        %
        % The catalyst solid alone is the difference between the two, so at I it is
        % (1 - extra_pore_space) - internalBoundaryWidthFractions. Keeping the
        % internal boundary fraction below (1 - extra_pore_space) leaves a non-zero
        % catalyst solid fraction there, matching the COMSOL implementation, where
        % the two fractions are carried separately as eps_M and eps_S.
        %
        % The catalyst-layer width fractions from the json file
        % (CatalystLayer.widthFraction, IonomerMembrane.widthFractions) are not
        % used here.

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

            widthFraction_ptl = jsonstruct.(elde).(ptl).widthFraction;
            svf_elde = widthFraction_ptl*ones(inputparams.(elde).(ptl).G.getNumberOfCells(), 1);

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

            % We add a some pore space at the interface between the between the ionomer and catalyst layer to
            % avoid convergence issue
            extra_pore_space = 0.1;
            svf_elde(ptlctl_coupterm.couplingcells(:, 1)) = widthFraction_ptl + (1 - extra_pore_space - widthFraction_ptl).*s;
            vf_inm(eldeinm_coupterm.couplingcells(:, 2)) = w_E + (w_I - w_E).*s;

            assert(w_I <= 1 - extra_pore_space, ...
                   ['IonomerMembrane.internalBoundaryWidthFractions.%s exceeds the total solid volume ' ...
                    'fraction at the same point, which would give a negative catalyst solid fraction'], side);

            inputparams.(elde).(ptl).solidVolumeFraction = svf_elde;

        end

        inputparams.(inm).volumeFraction = vf_inm;

      otherwise
        
        error('Geometry case not implemented');
        
    end
        
end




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

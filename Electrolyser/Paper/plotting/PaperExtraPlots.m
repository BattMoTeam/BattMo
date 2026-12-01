classdef PaperExtraPlots < handle
% Two derived results that the csv pipeline does not cover, because neither is a profile along x
% and neither has a COMSOL counterpart exported:
%
%   - the split of the reaction current between the ionomer and the liquid electrolyte in each
%     catalyst layer, which is the quantity the two-pathway description of the catalyst layer exists
%     to predict
%   - the breakdown of the cell voltage into the equilibrium difference, the two activation
%     overpotentials and the remaining ionic (ohmic) drop
%
% Both are computed from the saved states, so no new solve is needed. Construct with the output of
% runSimulation, or with loadFromFile.

    properties (Constant)

        oer = 'OxygenEvolutionElectrode';
        her = 'HydrogenEvolutionElectrode';
        ctl = 'CatalystLayer';
        ptl = 'PorousTransportLayer';

    end

    properties

        states
        simsetup

        dosave  = true;
        savedir = fullfile(getenv('PAPER_DIR'), 'figs_new');
        csvdir  = getenv('PAPER_BATTMO_RESULTS_DIR');

        % computed by compute()
        J        % current density, A/cm^2
        E        % cell voltage, V
        fracInmr % ionomer share of the reaction current, [anode, cathode]
        etaAnode
        etaCathode
        dEeq
        ohmic

    end

    methods

        function pep = PaperExtraPlots(states, simsetup)

            pep.states   = states;
            pep.simsetup = simsetup;
            pep.compute();
            set(0, 'defaultlinelinewidth', 3);
            set(0, 'defaultaxesfontsize', 15);

        end

        function compute(pep)
        % Current-weighted averages over each catalyst layer. The reaction rates are volumetric
        % current densities, so weighting by rate times cell volume gives the share of the cell
        % current each contribution actually carries, which is what makes the breakdown add up.

            oer = pep.oer; her = pep.her; ctl = pep.ctl; ptl = pep.ptl;

            model = pep.simsetup.model;
            vol_a = model.getSubmodel({oer, ctl}).G.getVolumes();
            vol_c = model.getSubmodel({her, ctl}).G.getVolumes();

            n = numel(pep.states);
            [pep.J, pep.E, pep.etaAnode, pep.etaCathode, pep.dEeq] = deal(nan(n, 1));
            pep.fracInmr = nan(n, 2);

            for i = 1 : n

                st = pep.states{i};
                a  = st.(oer).(ctl);
                c  = st.(her).(ctl);

                pep.E(i) = st.(oer).(ptl).E;
                pep.J(i) = abs(a.I)/(1e4);

                wLa = a.elyteReactionRate.*vol_a; wMa = a.inmrReactionRate.*vol_a;
                wLc = c.elyteReactionRate.*vol_c; wMc = c.inmrReactionRate.*vol_c;

                Ta = sum(wLa) + sum(wMa);
                Tc = sum(wLc) + sum(wMc);

                pep.fracInmr(i, :) = [sum(wMa)/Ta, sum(wMc)/Tc];

                pep.etaAnode(i)   = (sum(wLa.*a.etaElyte) + sum(wMa.*a.etaInmr))/Ta;
                pep.etaCathode(i) = (sum(wLc.*c.etaElyte) + sum(wMc.*c.etaInmr))/Tc;

                Eeq_a = (sum(wLa.*a.Eelyte) + sum(wMa.*a.Einmr))/Ta;
                Eeq_c = (sum(wLc.*c.Eelyte) + sum(wMc.*c.Einmr))/Tc;

                pep.dEeq(i) = Eeq_a - Eeq_c;

            end

            % by difference, so that the four contributions sum to E exactly
            pep.ohmic = pep.E - pep.dEeq - (pep.etaAnode - pep.etaCathode);

        end

        function T = saveCurrentSplit(pep)

            T = table(pep.J, pep.fracInmr(:, 1), pep.fracInmr(:, 2), ...
                      'VariableNames', {'J / A cm^-2', 'ionomer fraction anode', ...
                                        'ionomer fraction cathode'});
            pep.savecsv(T, 'Ionomer current fraction');

        end

        function T = saveOvervoltageBreakdown(pep)

            T = table(pep.J, pep.E, pep.dEeq, pep.etaAnode, -pep.etaCathode, pep.ohmic, ...
                      'VariableNames', {'J / A cm^-2', 'E / V', 'dEeq / V', 'eta anode / V', ...
                                        'eta cathode / V', 'ohmic / V'});
            pep.savecsv(T, 'Overvoltage breakdown');

        end

        function plotCurrentSplit(pep)

            cmap = CsvPlotScripts.perceptualColormap('viridis', 4);

            h = figure();
            set(h, 'position', [10, 10, 800, 450]);
            hold on

            plot(pep.J, 100*pep.fracInmr(:, 1), 'color', cmap(1, :), 'DisplayName', 'anode (OER)');
            plot(pep.J, 100*pep.fracInmr(:, 2), 'color', cmap(3, :), 'DisplayName', 'cathode (HER)');
            yline(50, ':', 'Color', [0.5, 0.5, 0.5], 'HandleVisibility', 'off');

            title('Ionomer current fraction');
            xlabel('J  /  A cm^{-2}');
            ylabel('share of reaction current in ionomer  /  %');
            ylim([0, 100]);
            xlim([0, max(pep.J)]);
            legend('Location', 'east');
            grid on

            if pep.dosave
                pep.savefig('Ionomer current fraction');
            end

        end

        function plotOvervoltageBreakdown(pep)

            cmap = CsvPlotScripts.perceptualColormap('viridis', 4);

            h = figure();
            set(h, 'position', [10, 10, 800, 450]);
            hold on

            contributions = [pep.dEeq, pep.etaAnode, -pep.etaCathode, pep.ohmic];
            harea = area(pep.J, contributions, 'LineStyle', 'none');
            for i = 1 : numel(harea)
                set(harea(i), 'FaceColor', cmap(i, :));
            end
            hE = plot(pep.J, pep.E, 'k');

            legend([harea, hE], {'\DeltaE_{eq}', '\eta_{OER}', '|\eta_{HER}|', 'ionic drop', ...
                                 'cell voltage'}, 'Location', 'eastoutside');

            title('Overvoltage breakdown');
            xlabel('J  /  A cm^{-2}');
            ylabel('cell voltage  /  V');
            xlim([0, max(pep.J)]);
            ylim([0, 1.05*max(pep.E)]);

            if pep.dosave
                pep.savefig('Overvoltage breakdown');
            end

        end

        function saveAll(pep)

            pep.saveCurrentSplit();
            pep.saveOvervoltageBreakdown();

        end

        function plotAll(pep)

            pep.plotCurrentSplit();
            pep.plotOvervoltageBreakdown();

        end

        function savecsv(pep, T, tblname)

            if ~pep.dosave
                return
            end
            if ~exist(pep.csvdir, 'dir')
                mkdir(pep.csvdir);
            end
            writetable(T, fullfile(pep.csvdir, ...
                                   sprintf('%s.csv', CsvPlotScripts.cleanupstr(tblname))));

        end

        function savefig(pep, titlestr)

            if ~exist(pep.savedir, 'dir')
                mkdir(pep.savedir);
            end
            base = fullfile(pep.savedir, CsvPlotScripts.cleanupstr(titlestr));
            savefig(gcf, sprintf('%s.fig', base));
            exportgraphics(gcf, sprintf('%s.png', base), 'Resolution', 300);

        end

    end

    methods (Static)

        function pep = loadFromFile(filename)
        % The .mat written by runSimulation holds states and simsetup.

            L   = load(filename);
            pep = PaperExtraPlots(L.states, L.simsetup);

        end

    end

end

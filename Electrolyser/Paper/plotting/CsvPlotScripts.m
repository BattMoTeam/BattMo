classdef CsvPlotScripts < handle

    properties

        dosave       = false;
        battmocsvdir = '/home/xavier/Notes/2025-aem-paper/BattMo_results/';
        comsolcsvdir = '/home/xavier/Notes/2025-aem-paper/COMSOL_results_2026_11_9/';
        savedir      = '/home/xavier/Notes/2025-aem-paper/figs_comparison';

        files = {'H2 Pressure in Hydrogen Electrode'      , 'H2PressureinHydrogenElectrode.csv'     , 'Comsol_H2_GasPressure.csv';
                 'O2 Pressure in Oxygen Electrode'        , 'O2PressureinOxygenElectrode.csv'       , 'Comsol_O2_GasPressure.csv';
                 'OH concentration in Oxygen Electrode'   , 'OHconcentrationinOxygenElectrode.csv'  , 'Comsol_OH_concentration_anode.csv';
                 'OH concentration in Hydrogen Electrode' , 'OHconcentrationinHydrogenElectrode.csv', 'Comsol_OH_concentration_cathode.csv';
                 'pH distribution in Oxygen Electrode'    , 'pHdistributioninOxygenElectrode.csv'   , 'Comsol_pH_anode.csv';
                 'pH distribution in Hydrogen Electrode'  , 'pHdistributioninHydrogenElectrode.csv' , 'Comsol_pH_cathode.csv';
                 'Water Activity in Membrane'             , 'WaterActivityinMembrane.csv'           , 'Comsol_WaterActivity_IonomerMembrane.csv';
                 'Water Concentration in Membrane'        , 'WaterConcentrationinMembrane.csv'      , 'Comsol_WaterConcentration_IonomerMembrane.csv';
                 'Voltage'                                , 'voltage.csv'                           , 'Comsol_Cell_Voltage.csv'};

        ylabels = {'H2 pressure / Pa', 
                   'O2 Pressure / Pa',
                   'OH concentration / mol/m^3',
                   'OH concentration / mol/m^3',
                   'pH / -',
                   'pH / -',
                   'H2O activity',
                   'H2O concentration / mol/m^3',
                   'Voltage / V'};

        locs = {'northeast',
                'northwest',
                'northeast',
                'northeast',
                'northeast',
                'southwest',
                'southwest',
                'southwest',
                'southeast'};

        plotMethods = {'plotField',
                       'plotField',
                       'plotField',
                       'plotField',
                       'plotField',
                       'plotField',
                       'plotField',
                       'plotField',
                       'plotTimeFunc'};
        
        width  = 800
        height = 600

        comsolPoints = 10;
        
    end

    methods

        function cps = CsvPlotScripts()

            cps.setupDefaultPlotOptions();
            
        end


        function setupDefaultPlotOptions(cps);

            set(0, 'defaultlinelinewidth', 3)
            set(0, 'defaultaxesfontsize', 15)
            
        end
        

        function ind = getInd(cps, varname)
            
            titles = cps.files(:, 1);
            inds = regexpSelect(titles, varname);

            if numel(inds) > 1
                warning('several matches')
            end

            ind = inds(1);
            
        end

        function vals = loadBattMoData(cps, ind)
            
            filename = cps.files{ind, 2};
            filename = fullfile(cps.battmocsvdir, filename);
            T = readtable(filename, 'VariableNamingRule', 'preserve');
            vals = table2array(T);
            
        end

        function vals = loadComsolData(cps, ind)
            
            filename = cps.files{ind, 3};
            filename = fullfile(cps.comsolcsvdir, filename);
            try
                T = readtable(filename, 'NumHeaderLines', 8, 'VariableNamingRule', 'preserve');
                vals = table2array(T);
            catch
                fprintf('Missing file: %s\n', filename);
                vals = [];
                return
            end

            % remove the duplicated entries
            
            inds = find(diff(vals(:, 1)) == 0);
            vals(inds, :) = [];
            
            x = reshape(vals(:, 1), [], 5);
            x = x(:, 1);
            vals = reshape(vals(:, 2), [], 5);
            vals = [x, vals];
            vals(any(isnan(vals), 2), :) = [];
            
        end

        function vals = loadComsolTimeData(cps, ind)
            
            filename = cps.files{ind, 3};
            filename = fullfile(cps.comsolcsvdir, filename);
            try
                T = readtable(filename, 'NumHeaderLines', 8);
                vals = table2array(T);
            catch
                fprintf('Missing file: %s\n', filename);
                vals = [];
            end
            
        end
        
        function plotAll(cps)

            nplots = size(cps.files, 1);
            for inddata = 1 : nplots
                plotMethod = cps.plotMethods{inddata};
                cps.(plotMethod)(inddata);
            end
            
        end

        function plotField(cps, inddata)

            if nargin < 5
                func = @(x) x;
            end

            h = figure();
            set(h, 'position', [10, 10, 800, 450]);
            hold on

            vals_battmo = cps.loadBattMoData(inddata);

            cmap = parula(size(vals_battmo, 2) - 1);

            x = vals_battmo(:, 1);
            
            for ival = 1 : size(vals_battmo, 2) - 1;

                val = vals_battmo(:, ival + 1);
                plot(x/(milli*meter), val, 'color', cmap(ival, :));

            end

            vals_comsol = cps.loadComsolData(inddata);

            if ~isempty(vals_comsol)
                subinds = size(vals_comsol, 1);
                subinds = floor(linspace(1, subinds, cps.comsolPoints));
                vals_comsol = vals_comsol(subinds, :);
                
                x = vals_comsol(:, 1);
                
                for ival = 1 : size(vals_comsol, 2) - 1;

                    val = vals_comsol(:, ival + 1);
                    plot(x/(milli*meter), val, 'o', 'color', cmap(ival, :));

                end

            end
            
            colormap(cmap)
            hColorbar = colorbar;
            caxis([0 3]);
            hTitle = get(hColorbar, 'Title');
            set(hTitle, 'string', 'J (A/cm^2)');
            
            title(cps.files{inddata, 1});
            xlabel('x  /  mm');
            ylabel(cps.ylabels{inddata});

            % Use legend to indicate battmo (solid line) vs comsol (dots)
            % Dummy handles for legend (match line and marker styles)
            hBattmo = plot(NaN, NaN, '-', 'Color', 'k', 'LineWidth', 1.5);
            hComsol = plot(NaN, NaN, 'o', 'Color', 'k', 'MarkerFaceColor', 'k');
            legend([hBattmo, hComsol], {'battmo', 'comsol'}, 'Location', cps.locs{inddata});
            
            if cps.dosave
                cps.saveCurrentFig();
            end
            
        end

        function plotTimeFunc(cps, inddata)

            if nargin < 5
                func = @(x) x;
            end

            h = figure();
            set(h, 'position', [10, 10, 800, 450]);
            hold on

            vals_battmo = cps.loadBattMoData(inddata);

            t = vals_battmo(:, 1);
            y = vals_battmo(:, 2);

            plot(t, y, 'DisplayName', 'BattMo');

            vals_comsol = cps.loadComsolTimeData(inddata);
            if ~isempty(vals_comsol)
                t = vals_comsol(:, 1);
                y = vals_comsol(:, 2);
                plot(t, y, 'DisplayName', 'Comsol');
            end
            
            title(cps.files{inddata, 1});
            xlabel('time  / hour');
            ylabel(cps.ylabels{inddata});

            h = legend();
            set(h, 'Location', cps.locs{inddata});
            
            if cps.dosave
                cps.saveCurrentFig();
            end
            
        end


        function saveCurrentFig(cps)
            
            % Fetch the title of the current figure
            hTitle = get(get(gca, 'Title'), 'String');
            titlestr = cps.cleanupstr(hTitle);
            
            filetypes = {'fig', 'png'};
            
            for ift = 1:numel(filetypes)
                ft = filetypes{ift};
                filename = sprintf('%s.%s', titlestr, ft);
                filename = fullfile(cps.savedir, filename);
                if strcmp(ft, 'fig')
                    savefig(gcf, filename);
                else
                    exportgraphics(gcf, filename, 'Resolution', 300);
                end
            end

        end
            
    end


    methods (Static)
        
        function str = cleanupstr(str)

            str = regexprep(str, '[\[\]( ]', '');
            str = regexprep(str, '/', 'over');
            str = regexprep(str, '^', 'power');
            % to avoid problem with latex detecting file extension
            str = regexprep(str, '\.', ',');

        end

    end
end


    

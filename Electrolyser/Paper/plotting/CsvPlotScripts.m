classdef CsvPlotScripts < handle

    properties

        dosave       = false;

        % see function Electrolyser/Paper/setPaperEnvironmentVariables.m for the setup of these environment variable
        battmocsvdir = getenv('PAPER_BATTMO_RESULTS_DIR'); % directory where the csv output battmo result files are saved
        comsolcsvdir = getenv('PAPER_COMSOL_RESULTS_DIR'); % directory where the csv output COMSOL result files are saved
        savedir      = fullfile(getenv('PAPER_DIR'), 'figs_comparison');

        % This number corresponds to the number of profiles saved in the csv COMSOL output
        comsolNumberOfProfiles = 11;

        % The times, in hours, of those profiles. The COMSOL export writes its plot groups at
        % looplevelindices range(1, 10, 101) on a tlist of range(0, 0.1, 10) h, hence 0 : 10.
        comsolProfileTimes = 0 : 10;

        % The times, in hours, that BattMo writes, from SaveScripts.timestamps. Only the profiles
        % common to both are comparable, so the COMSOL columns are restricted to these before
        % plotting; otherwise the two sets of curves are at different currents.
        battmoProfileTimes = 2 : 2 : 10;

        % The second and third columns give the name of the csv files for BattMo and COMSOL, respectively
        files = {'H2 Pressure in Hydrogen Electrode'      , 'H2PressureinHydrogenElectrode.csv'     , 'P_H2_cathode_profile.csv';
                 'O2 Pressure in Oxygen Electrode'        , 'O2PressureinOxygenElectrode.csv'       , 'P_O2_anode_profile.csv';
                 'OH concentration in Oxygen Electrode'   , 'OHconcentrationinOxygenElectrode.csv'  , 'c_OH_anode_profile.csv';
                 'OH concentration in Hydrogen Electrode' , 'OHconcentrationinHydrogenElectrode.csv', 'c_OH_cathode_profile.csv';
                 'pH distribution in Oxygen Electrode'    , 'pHdistributioninOxygenElectrode.csv'   , 'Comsol_pH_anode.csv';
                 'pH distribution in Hydrogen Electrode'  , 'pHdistributioninHydrogenElectrode.csv' , 'Comsol_pH_cathode.csv';
                 'Water Activity in Membrane'             , 'WaterActivityinMembrane.csv'           , 'aw_profile.csv';
                 'Water Concentration in Membrane'        , 'WaterConcentrationinMembrane.csv'      , 'phis_vs_time.csv';
                 'Voltage'                                , 'voltage.csv'                           , 'polcurve_data.csv'};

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

        % number of "dots" that will be taken from the comsol data when comparing the curves
        comsolPoints = 10;

        % Colormap used to encode the current density. parula is not perceptually uniform and its
        % yellow end reproduces poorly in print and on projectors, so we use a perceptually uniform
        % map instead. Accepted values are 'viridis' and 'cividis'; see perceptualColormap.
        colormapName = 'viridis';
        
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

            nop = cps.comsolNumberOfProfiles;
            
            x = reshape(vals(:, 1), [], nop);
            x = x(:, 1);
            vals = reshape(vals(:, 2), [], nop);

            % keep only the profiles BattMo also writes, in the same order
            [found, cols] = ismember(cps.battmoProfileTimes, cps.comsolProfileTimes);
            if ~all(found)
                warning(['COMSOL profile times %s do not cover the BattMo times %s; the comparison ', ...
                         'plots only the ones that match'], mat2str(cps.comsolProfileTimes), ...
                        mat2str(cps.battmoProfileTimes));
            end
            vals = vals(:, cols(found));

            vals = [x, vals];
            vals(any(isnan(vals), 2), :) = [];
            
        end

        function vals = loadComsolTimeData(cps, ind)
            
            filename = cps.files{ind, 3};
            filename = fullfile(cps.comsolcsvdir, filename);
            try
                T = readtable(filename, 'NumHeaderLines', cps.countComsolHeaderLines(filename));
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

            cmap = cps.perceptualColormap(cps.colormapName, size(vals_battmo, 2) - 1);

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
                    plot(x/(milli*meter), val, 'o', 'color', cmap(ival, :), ...
                         'markerfacecolor', 'w', 'linewidth', 1.5);
                    
                end

            end
            
            colormap(cps.perceptualColormap(cps.colormapName, 256))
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

            vals_battmo = cps.loadBattMoData(inddata);
            vals_comsol = cps.loadComsolTimeData(inddata);

            t_bm = vals_battmo(:, 1);
            y_bm = vals_battmo(:, 2);

            % The two curves lie almost on top of each other, so the upper panel alone does not say
            % where or by how much they differ. The lower panel gives the relative difference, with
            % the COMSOL curve interpolated onto the BattMo time points.
            showdiff = ~isempty(vals_comsol);

            h = figure();
            if showdiff
                set(h, 'position', [10, 10, 800, 600]);
                tl = tiledlayout(h, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
                ax1 = nexttile(tl, 1, [2, 1]);
            else
                set(h, 'position', [10, 10, 800, 450]);
                ax1 = axes(h);
            end
            hold(ax1, 'on');

            plot(ax1, t_bm, y_bm, 'DisplayName', 'BattMo');

            if showdiff
                t_cs = vals_comsol(:, 1);
                y_cs = vals_comsol(:, 2);
                plot(ax1, t_cs, y_cs, 'DisplayName', 'Comsol');
            end

            title(ax1, cps.files{inddata, 1});
            ylabel(ax1, cps.ylabels{inddata});

            hleg = legend(ax1);
            set(hleg, 'Location', cps.locs{inddata});

            if showdiff

                % restrict to the overlap of the two time ranges before interpolating
                tmin = max(min(t_bm), min(t_cs));
                tmax = min(max(t_bm), max(t_cs));
                keep = (t_bm >= tmin) & (t_bm <= tmax);

                t_cmp   = t_bm(keep);
                y_cmp   = y_bm(keep);
                y_cs_at = interp1(t_cs, y_cs, t_cmp);

                reldiff = 100*(y_cmp - y_cs_at)./y_cs_at;

                ax2 = nexttile(tl, 3);
                plot(ax2, t_cmp, reldiff, 'k');
                yline(ax2, 0, ':', 'Color', [0.5, 0.5, 0.5]);
                ylabel(ax2, 'rel. diff.  /  %');
                xlabel(ax2, 'time  /  hour');
                grid(ax2, 'on');

                linkaxes([ax1, ax2], 'x');
                xlim(ax1, [min(t_cmp), max(t_cmp)]);
                set(ax1, 'XTickLabel', []);

                fprintf('%s: max relative difference %.3g %%\n', cps.files{inddata, 1}, ...
                        max(abs(reldiff)));
            else
                xlabel(ax1, 'time  /  hour');
            end
            
            if cps.dosave
                cps.saveCurrentFig(cps.files{inddata, 1});
            end
            
        end


        function saveCurrentFig(cps, titlestr)
            
            if nargin < 2
                % Fetch the title of the current figure. With a tiled layout gca is whichever tile
                % was drawn last, which may carry no title, so the caller passes it instead.
                titlestr = get(get(gca, 'Title'), 'String');
            end
            titlestr = cps.cleanupstr(titlestr);
            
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

        function n = countComsolHeaderLines(filename)
        % COMSOL prefixes its exports with comment lines starting with %. The number of them
        % differs between the probe tables and the line-graph exports, so we count rather than
        % assume.

            n = 0;
            fid = fopen(filename, 'r');
            if fid < 0
                return
            end
            cleanup = onCleanup(@() fclose(fid));
            line = fgetl(fid);
            while ischar(line) && ~isempty(line) && line(1) == '%'
                n = n + 1;
                line = fgetl(fid);
            end
            
        end

        function cmap = perceptualColormap(name, n)
        % Perceptually uniform colormaps, tabulated at 16 anchor points and interpolated. Both have
        % monotonically increasing lightness, so they stay readable in greyscale print and on a
        % projector, which parula does not.

            switch lower(name)
              case 'viridis'
                anchors = [0.2670, 0.0049, 0.3294
                           0.2827, 0.1002, 0.4222
                           0.2771, 0.1852, 0.4899
                           0.2539, 0.2653, 0.5300
                           0.2220, 0.3392, 0.5488
                           0.1906, 0.4071, 0.5561
                           0.1636, 0.4711, 0.5581
                           0.1391, 0.5338, 0.5553
                           0.1206, 0.5964, 0.5436
                           0.1347, 0.6586, 0.5176
                           0.2080, 0.7187, 0.4729
                           0.3278, 0.7740, 0.4066
                           0.4775, 0.8214, 0.3182
                           0.6473, 0.8584, 0.2099
                           0.8249, 0.8847, 0.1062
                           0.9932, 0.9062, 0.1439];
              case 'cividis'
                anchors = [0.0000, 0.1351, 0.3048
                           0.0000, 0.1816, 0.4219
                           0.1176, 0.2259, 0.4343
                           0.2089, 0.2725, 0.4248
                           0.2794, 0.3187, 0.4230
                           0.3422, 0.3649, 0.4286
                           0.4014, 0.4118, 0.4407
                           0.4584, 0.4596, 0.4605
                           0.5179, 0.5085, 0.4727
                           0.5821, 0.5587, 0.4681
                           0.6482, 0.6106, 0.4548
                           0.7162, 0.6644, 0.4324
                           0.7860, 0.7204, 0.3996
                           0.8578, 0.7790, 0.3533
                           0.9322, 0.8402, 0.2859
                           0.9957, 0.9093, 0.2178];
              otherwise
                error('Unknown colormap %s, expected viridis or cividis', name);
            end

            if n == 1
                cmap = anchors(1, :);
                return
            end

            src  = linspace(0, 1, size(anchors, 1));
            dst  = linspace(0, 1, n);
            cmap = interp1(src, anchors, dst);
            cmap = min(max(cmap, 0), 1);
            
        end
        
        function str = cleanupstr(str)

            str = regexprep(str, '[\[\]( ]', '');
            str = regexprep(str, '/', 'over');
            str = regexprep(str, '^', 'power');
            % to avoid problem with latex detecting file extension
            str = regexprep(str, '\.', ',');

        end

    end
end


    

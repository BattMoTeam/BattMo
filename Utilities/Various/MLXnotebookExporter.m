classdef MLXnotebookExporter
% Export BattMo example scripts (M-files) to live scripts (mlx) and Jupyter notebooks (ipynb).
%
% The notebooks are stored in the Notebooks submodule, mirroring the location of the source file
% in the BattMo tree: Examples/Basic/runBatteryP2D.m -> Notebooks/Examples/Basic/runBatteryP2D.mlx

    properties

        % Root directory of BattMo
        rootdir

        % Documentation sources rebuilt by updateDocumentationIpynbs.
        notebooknames = {'tutorial_1_a_simple_p2d_model_live'              , ...
                         'tutorial_2_changing_control_protocol_live'       , ...
                         'tutorial_3_modify_structural_parameters_live'    , ...
                         'tutorial_4_modify_material_parameters_live'      , ...
                         'tutorial_5_simulate_CCCV_cycling_live'           , ...
                         'tutorial_6_simulate_thermal_performance_live'    , ...
                         'tutorial_7_a_simple_p4d_model_live'              , ...
                         'tutorial_8_simulate_a_multilayer_pouch_cell_live', ...
                         'tutorial_9_simulate_a_cylindrical_cell_live'     , ...
                         'runImpedanceScript'                              , ...
                         'runCalibrateEcmFromP2D'                          , ...
                         'runGenericStepControlSimple'                     , ...
                         'runControlExamples'                              , ...
                         'functionInterfaceExample'                        , ...
                         'runFittingTime'                                  , ...
                         'runThermalExample'                               , ...
                         'runImpedanceExplorer'                            , ...
                         'runGenericStepControlCycle'                      , ...
                         'runEquivalentCircuitModel'                       , ...
                         'runOnlyThermal'                                  , ...
                         'runSPMplating'                                   , ...
                         'runBolaySEI'                                     , ...
                         'runSwellingExample'                              , ...
                         'exploreOutput'                                   , ...
                         'runSiliconGraphiteBattery'                       , ...
                         'runTimeControlExample'                           , ...
                         'runCellPlating'};

    end

    methods

        function mne = MLXnotebookExporter()

            [~, st] = fileattrib(battmoDir());
            mne.rootdir = st.Name;

        end

        function updateDocumentationIpynbs(mne, varargin)
            % Rebuild registered documentation notebooks; use 'run', true to refresh plots.

            options = struct('run', false);
            options = merge_options(options, varargin{:});

            for notebookIndex = 1 : numel(mne.notebooknames)
                notebookName = mne.notebooknames{notebookIndex};
                scriptFilename = which([notebookName, '.m']);

                if ~isempty(scriptFilename)
                    % Regenerate the intermediate live script so code edits reach the HTML.
                    mne.setupIpynbFromM(scriptFilename, 'run', options.run);
                else
                    % The modeling guides are authored directly as live scripts in the Notebooks submodule.
                    liveFilename = which([notebookName, '.mlx']);
                    if isempty(liveFilename)
                        liveFilename = fullfile(mne.rootdir, 'Notebooks', 'Examples', 'ModelingGuide', [notebookName, '.mlx']);
                    end
                    assert(exist(liveFilename, 'file') == 2, 'Notebook %s not found.', notebookName);
                    if options.run
                        MLXnotebookExporter.resetGraphicsDefaults();
                        matlab.internal.liveeditor.executeAndSave(liveFilename);
                    end
                    outputDirectory = fullfile(mne.rootdir, 'Documentation', 'modelingGuide');
                    mne.setupIpynbFromMlx(liveFilename, 'outputDirectory', outputDirectory);
                end
            end

        end

        function notebookDirectory = getNotebookDirectory(mne, fullfilename)
        % Directory in the Notebooks submodule that mirrors the location of fullfilename in the BattMo tree

            battmo_filename = strrep(fullfilename, strcat(mne.rootdir, filesep), '');
            notebook_prefix = fullfile(mne.rootdir, 'Notebooks');

            notebookDirectory = fileparts(fullfile(notebook_prefix, battmo_filename));

        end

        function [inputfile, outputfile] = getIOfiles(mne, filename, varargin)

            opt = struct('outputDirectory', [], ...
                         'outputFormat'   , 'mlx');
            opt = merge_options(opt, varargin{:});

            assert(exist(filename, 'file') == 2, 'File %s not found.', filename);
            fullfilename = which(filename);
            [~, filename, ext] = fileparts(fullfilename);
            assert(strcmp(ext, '.m'), 'function is meant to be used for m file')

            if isempty(opt.outputDirectory)
                outputDirectory = mne.getNotebookDirectory(fullfilename);
                if ~exist(outputDirectory, 'dir')
                    % Create the directory if it does not exist
                    mkdir(outputDirectory);
                end
            else
                outputDirectory = opt.outputDirectory;
            end

            switch opt.outputFormat
              case 'mlx'
                inputfile  = fullfilename;
                outputfile = fullfile(outputDirectory, [filename, '.mlx']);
              case 'ipynb'
                inputfile  = fullfile(outputDirectory, [filename, '.mlx']);
                outputfile = fullfile(outputDirectory, [filename, '.ipynb']);
              otherwise
                error('outputFormat not recognized');
            end

        end

        function setupMlxFromM(mne, filename, varargin)

            opt = struct('run'            , false, ...
                         'outputDirectory', []);
            opt = merge_options(opt, varargin{:});

            [inputfile, outputfile] = getIOfiles(mne, filename, ...
                                                 'outputDirectory', opt.outputDirectory, ...
                                                 'outputFormat'   , 'mlx');

            matlab.internal.liveeditor.openAndSave(inputfile, outputfile);

            if opt.run
                MLXnotebookExporter.resetGraphicsDefaults();
                matlab.internal.liveeditor.executeAndSave(outputfile);
            end

        end

        function setupIpynbFromMlx(mne, filename, varargin)

            opt = struct('outputDirectory'   , [], ...
                         'removeSolverOutput', true);
            opt = merge_options(opt, varargin{:});

            assert(exist(filename, 'file') == 2, 'File %s not found.', filename);

            fullfilename = which(filename);
            [dirpath, filename, ext] = fileparts(fullfilename);

            if strcmp(ext, '.mlx')
                % same directory
                inputfilename   = fullfilename;
                outputDirectory = dirpath;
            else
                % M-file given: the live script is in the Notebooks submodule
                [inputfilename, outputfilename] = mne.getIOfiles(fullfilename, 'outputFormat', 'ipynb');
                outputDirectory = fileparts(outputfilename);
            end

            if ~isempty(opt.outputDirectory)
                outputDirectory = opt.outputDirectory;
            end

            outputfilename = fullfile(outputDirectory, [filename, '.ipynb']);

            export(inputfilename, outputfilename, 'format', 'ipynb');

            if opt.removeSolverOutput
                % Remove the solver output
                fid = fopen(outputfilename, 'r+');
                txt = fread(fid, '*char')';
                fclose(fid);

                txt = mne.cleanup(txt);

                fid = fopen(outputfilename, 'w+');
                fwrite(fid, txt);
                fclose(fid);
            end

            pyfilename = fullfile(battmoDir(), 'Utilities', 'Various', 'setupIpynbForBattMo.py');

            pyrunfile([pyfilename ' ' outputfilename]);

        end

        function setupIpynbFromM(mne, filename, varargin)

        % From a M-file, generate the notebooks (mlx and ipynb) in the Notebooks submodule

            opt = struct('run'            , false, ...
                         'outputDirectory', []   , ...
                         'generateIpynb'  , true);
            opt = merge_options(opt, varargin{:});

            mne.setupMlxFromM(filename, ...
                              'run'            , opt.run, ...
                              'outputDirectory', opt.outputDirectory);

            if opt.generateIpynb
                mne.setupIpynbFromMlx(filename, 'outputDirectory', opt.outputDirectory);
            end

        end

        function runMlxAndSave(mne, filename)

        % To run and update the mlx notebook programmatically, it is possible to use:
        % matlab.internal.liveeditor.executeAndSave('fullpathnameto.mlx')

            matlab.internal.liveeditor.executeAndSave(filename);

        end

        function setupMfromMlx(mne, filename, varargin)
        % Setup M file from mlx. By default, a live script in the Notebooks submodule is exported to the
        % mirrored location in the BattMo tree.

            opt = struct('outputDirectory', []);
            opt = merge_options(opt, varargin{:});

            assert(exist(filename, 'file') == 2, 'File %s not found.', filename);
            fullfilename = which(filename);
            [dirpath, filename, ext] = fileparts(fullfilename);

            notebook_prefix = fullfile(mne.rootdir, 'Notebooks');

            if strcmp(ext, '.m')
                inputfilename   = fullfile(mne.getNotebookDirectory(fullfilename), [filename, '.mlx']);
                outputDirectory = dirpath;
            else
                inputfilename = fullfilename;
                if startsWith(dirpath, notebook_prefix)
                    outputDirectory = strrep(dirpath, notebook_prefix, mne.rootdir);
                else
                    outputDirectory = dirpath;
                end
            end

            if ~isempty(opt.outputDirectory)
                outputDirectory = opt.outputDirectory;
            end

            outputfilename = fullfile(outputDirectory, [filename, '.m']);

            export(inputfilename, outputfilename, 'format', 'm');

        end

    end

    methods (Static)

        function resetGraphicsDefaults()
        % Reset root graphics defaults (font size, line width, etc) to MATLAB's factory
        % values. Some example scripts change these with set(0, ...) without restoring
        % them, which otherwise leaks into the figures of whichever notebook happens to
        % run next in the same MATLAB session.

            set(0, 'defaulttextfontsize' , 'default');
            set(0, 'defaultaxesfontsize' , 'default');
            set(0, 'defaultlinelinewidth', 'default');

        end

        function txt = cleanup(txt)

            [txt, found_one] = MLXnotebookExporter.cleanup_one(txt);

            while found_one
                [txt, found_one] = MLXnotebookExporter.cleanup_one(txt);
            end

        end
        
        function [txt, found_one] = cleanup_one(txt)
            

            pos = strfind(txt, "Solving timestep");

            if isempty(pos)
                found_one = false;
                return
            else
                found_one = true;
            end
            
            pos = pos(1);

            %  find the first occurence of 'output' before 'Solving timestep'
            outputpos = strfind(txt, 'output');
            outputpos = outputpos(outputpos < pos);
            outputpos = outputpos(end);

            %% We now find the position of the matching square brackets after the occurence of 'output'
            
            bleft  = strfind(txt, '[');
            bright = strfind(txt, ']');

            bleft  = [bleft', ones(numel(bleft), 1)];
            bright = [bright', -ones(numel(bright), 1)];

            bracket = [bleft; bright];

            [~, ind] = sort(bracket(:, 1));

            bracket = bracket(ind, :);

            bracket(:, 2) = cumsum(bracket(:, 2));

            ind = find(bracket(:, 1) > outputpos, 1);

            bracket = bracket(ind : end, :);
            
            % Position after the opening square bracket
            startpos = bracket(1, 1) + 1;

            ind = find(bracket(:, 2) == bracket(1, 2) - 1, 1);

            % Position before the closing square bracket
            endpos = bracket(ind, 1) - 1;

            %% We remove the captured text
            txt = [txt(1 : startpos), ...
                   txt(endpos + 1: end)];

        end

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

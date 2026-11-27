function exportParameters(simsetup, outputdir, varargin)
%EXPORTPARAMETERS Write the paper's parameter tables from a built model.
%
%   exportParameters(simsetup, outputdir)
%   exportParameters(simsetup, outputdir, 'extraParams', s)
%
%   Emits two files into outputdir:
%
%   generated-parameters.tex   \newcommand definitions, one per parameter,
%                              consumed by the hand-written tables in main.tex.
%                              Each macro carries its own siunitx wrapper, so a
%                              table cell is just \paramInmConductivity, not
%                              \num{\paramInmConductivity}.
%   generated-dump.tex         the full longtblr body for parameters.tex
%
%   Values come from model.exportParams(), so they are what the model ran
%   with, not what the json said. Several parameters differ between the two:
%   IonomerMembrane.H2O.referenceConcentration is overwritten during
%   setupBcAndInitialState, PorousTransportLayer.molecularWeight is recomputed
%   in the constructor, and the volume fractions are graded profiles built by
%   setupElectrolyserGridFromJson.
%
%   Units are not recoverable from the model: convertUnitBattMo collapses the
%   {value, unit, symbol} objects to bare SI numbers before they reach it. They
%   are read instead from parameter-units.json, keyed by parameter path with
%   the electrode prefix stripped so the two electrodes share one entry. A path
%   with no entry is an error, so a newly added parameter cannot silently
%   appear in the table without a unit.
%
%   'extraParams' takes a struct of path -> value for quantities the model does
%   not hold, such as the inlet pressure and electrolyte concentration, which
%   are hard-coded in Electrolyser.setupBcAndInitialState.

    opt = struct('extraParams', struct(), ...
                 'dumpCaption' , ['Model parameters, generated from the BattMo model that produced the ' ...
                                  'results. Values are those the model ran with, which differ from the json ' ...
                                  'input where the code overwrites or recomputes them. A range denotes a ' ...
                                  'parameter that varies across the domain.']);
    opt = merge_options(opt, varargin{:});

    if ~exist(outputdir, 'dir')
        mkdir(outputdir);
    end

    jsonstruct = removeStructEmptyField(simsetup.model.exportParams());

    params = flatten(jsonstruct, '');
    params = [params; operatingConditions(simsetup); flatten(opt.extraParams, '')];
    params = dropMetadata(params);

    units = loadUnits();

    writeMacros(fullfile(outputdir, 'generated-parameters.tex'), params, units);
    writeDump(fullfile(outputdir, 'generated-dump.tex'), params, units, opt.dumpCaption);

    fprintf('exportParameters: wrote %d parameters to %s\n', numel(params), outputdir);

end

function params = flatten(s, prefix)
% Depth-first walk returning an n-by-1 struct array with fields path and value.

    params = struct('path', {}, 'value', {});

    if ~isstruct(s)
        return
    end

    fds = fieldnames(s);

    for ifd = 1 : numel(fds)

        fd   = fds{ifd};
        val  = s.(fd);
        path = fd;
        if ~isempty(prefix)
            path = [prefix '.' fd];
        end

        if isstruct(val)
            params = [params; flatten(val, path)];
        else
            params(end + 1, 1) = struct('path', path, 'value', {val});
        end

    end

end

function params = operatingConditions(simsetup)
% Temperature and the time stepping are recoverable from the setup itself.

    params = struct('path', {}, 'value', {});

    T = simsetup.initstate.T;
    params(end + 1, 1) = struct('path', 'OperatingConditions.temperature', 'value', T(1));

    if ~isempty(simsetup.schedule)
        total = sum(simsetup.schedule.step.val);
        params(end + 1, 1) = struct('path', 'OperatingConditions.duration', 'value', total);
        src = simsetup.schedule.control(1).src;
        params(end + 1, 1) = struct('path', 'OperatingConditions.currentDensity', 'value', abs(src(total)));
    end

end

function params = dropMetadata(params)
% genericRateFunctions carries the dispatch metadata alongside the kinetic
% constants. The metadata describes how the rate function is called, not what
% the model was parameterised with, so it has no place in a parameter table.

    metadata = {'functionFormat', 'className', 'methodName', 'argumentList'};

    keep = true(numel(params), 1);

    for i = 1 : numel(params)
        parts = strsplit(params(i).path, '.');
        if ismember(parts{end}, metadata)
            keep(i) = false;
        end
    end

    params = params(keep);

end

function units = loadUnits()
% The map is a json array, not an object, because MATLAB caps field names at 63
% characters and several parameter paths are longer than that.

    filename = fullfile(battmoDir(), 'Electrolyser', 'Paper', 'parameter-units.json');
    units    = battMojsondecode(fileread(filename));
    units    = units.units;

end

function u = lookupUnit(units, path)
% Units are keyed with the electrode prefix stripped, so the oxygen and hydrogen
% sides share a single entry.

    key = regexprep(path, '^(Oxygen|Hydrogen)EvolutionElectrode\.', '');

    paths = arrayfun(@(e) string(e.path), units);
    ind   = find(paths == string(key), 1);

    if isempty(ind)
        error(['exportParameters: no unit for parameter "%s" (key "%s"). ' ...
               'Add it to Electrolyser/Paper/parameter-units.json, using "" if ' ...
               'the parameter is dimensionless.'], path, key);
    end

    u = units(ind).unit;

end

function name = macroName(path)
% LaTeX control sequences take letters only, so digits are spelled out and the
% long component names are abbreviated.

    abbrev = {'OxygenEvolutionElectrode'  , 'Oer'; ...
              'HydrogenEvolutionElectrode', 'Her'; ...
              'PorousTransportLayer'      , 'Ptl'; ...
              'CatalystLayer'             , 'Ctl'; ...
              'IonomerMembrane'           , 'Inm'; ...
              'ExchangeReaction'          , 'Exr'; ...
              'DissolutionModel'          , 'Dsm'; ...
              'OperatingConditions'       , 'Op' ; ...
              'genericRateFunctions'      , 'Kin'; ...
              'species.'                  , ''   ; ...
              'parameters.'               , ''   };

    for i = 1 : size(abbrev, 1)
        path = strrep(path, abbrev{i, 1}, abbrev{i, 2});
    end

    digits = {'0', 'Zero'; '1', 'One'; '2', 'Two' ; '3', 'Three'; '4', 'Four'; ...
              '5', 'Five'; '6', 'Six'; '7', 'Seven'; '8', 'Eight'; '9', 'Nine'};

    for i = 1 : size(digits, 1)
        path = strrep(path, digits{i, 1}, digits{i, 2});
    end

    % Underscores are not legal in a control sequence name, so a path segment such
    % as include_dissolution is camel-cased rather than carried through.
    parts = strsplit(path, {'.', '_'});
    for i = 1 : numel(parts)
        if ~isempty(parts{i})
            parts{i}(1) = upper(parts{i}(1));
        end
    end

    name = ['param' strjoin(parts, '')];

    if ~all(isletter(name))
        error('exportParameters: macro name "%s" from path "%s" is not letters only', name, path);
    end

end

function str = texValue(val)

    if ischar(val)
        str = val;
    elseif islogical(val)
        str = num2str(double(val));
    elseif isnumeric(val) && isscalar(val)
        str = sprintf('%.6g', val);
    elseif isnumeric(val)
        parts = arrayfun(@(x) sprintf('%.6g', x), val(:)', 'uniformoutput', false);
        str   = strjoin(parts, ', ');
    elseif iscell(val)
        parts = cellfun(@(x) texValue(x), val(:)', 'uniformoutput', false);
        str   = strjoin(parts, ', ');
    else
        str = '';
    end

end

function writeMacros(filename, params, units)

    fid = fopen(filename, 'w');
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '%% Generated by Electrolyser/Paper/exportParameters.m -- DO NOT EDIT.\n');
    fprintf(fid, '%% One macro per model parameter, for use in the tables of main.tex.\n\n');

    seen = containers.Map();

    for i = 1 : numel(params)

        name = macroName(params(i).path);

        if isKey(seen, name)
            error('exportParameters: macro name collision on "%s" (paths "%s" and "%s")', ...
                  name, seen(name), params(i).path);
        end
        seen(name) = params(i).path;

        lookupUnit(units, params(i).path); % presence check, fails loudly if absent

        fprintf(fid, '\\newcommand{\\%s}{%s}\n', name, numValue(params(i).value));

    end

end

function writeDump(filename, params, units, caption)
% The complete longtblr for parameters.tex. Group headers are emitted when the
% path prefix changes, and the indent depth is the number of dots in the path,
% which is what the \addtabs macro in the paper expects.
%
% The whole environment is written, not just the rows, because tabularray parses
% a table body before expansion and so cannot \input it.

    fid = fopen(filename, 'w');
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '%% Generated by Electrolyser/Paper/exportParameters.m -- DO NOT EDIT.\n');
    fprintf(fid, '\\begin{longtblr}[\n');
    fprintf(fid, '  caption = {%s},\n', caption);
    fprintf(fid, '  label = {tab:parameter}\n');
    fprintf(fid, '  ]{vlines, hlines, colspec = {lrl}, column{2} = {halign = r}}\n');

    previous = {};

    for i = 1 : numel(params)

        parts = strsplit(params(i).path, '.');
        group = parts(1 : end - 1);
        leaf  = parts{end};

        for d = 1 : numel(group)
            if numel(previous) < d || ~strcmp(previous{d}, group{d})
                fprintf(fid, '  \\SetCell[c=3]{bg = lightgray!20, l} \\addtabs{%d} %s & & \\\\\n', ...
                        d - 1, texEscape(group{d}));
                previous = group(1 : d);
            end
        end
        previous = group;

        unit = lookupUnit(units, params(i).path);
        if ~isempty(unit)
            unit = ['\unit{' unit '}'];
        end
        fprintf(fid, '  \\addtabs{%d} %s & %s & %s \\\\\n', ...
                numel(group), texEscape(leaf), numValue(params(i).value), unit);

    end

    fprintf(fid, '\\end{longtblr}\n');

end

function str = numValue(val)
% Numeric values carry their own siunitx wrapper. A two-element value is a
% [min, max] range produced by exportCellParam for a graded profile, so it is
% emitted as \numrange; longer vectors, such as leverettCoefficients, as
% \numlist.

    if ~isnumeric(val) || isempty(val)
        str = texValue(val);
        return
    end

    parts = arrayfun(@(x) sprintf('%.6g', x), val(:)', 'uniformoutput', false);

    switch numel(parts)
      case 1
        str = ['\num{' parts{1} '}'];
      case 2
        str = ['\numrange{' parts{1} '}{' parts{2} '}'];
      otherwise
        str = ['\numlist{' strjoin(parts, ';') '}'];
    end

end

function str = texEscape(str)

    str = strrep(str, '_', '\_');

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

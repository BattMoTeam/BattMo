function ok = setupPythonExecutable(exec)

% Low level tool for setting the Python executable

    if nargin < 1
        exec = '';
    end

    % Candidates are tried in order and the first one MATLAB can actually load
    % wins. Setting pyenv only records a choice, it does not load the
    % interpreter, so each candidate is probed before we accept it. This is
    % what rules out a system python3 that is too new for this MATLAB release.
    % https://se.mathworks.com/support/requirements/python-compatibility.html

    candidates = {};

    if ~isempty(exec)
        candidates{end + 1} = exec;
    end

    envexec = getenv('BATTMO_PYTHON_EXECUTABLE');
    if ~isempty(envexec)
        candidates{end + 1} = envexec;
    end

    % Keep an already configured interpreter if it works, so that a loaded
    % Python session is not thrown away
    if pyenv().Version ~= ""
        candidates{end + 1} = char(pyenv().Executable);
    end

    if isunix || ismac
        [st, out] = system('which python3');
        if st == 0
            candidates{end + 1} = strtrim(out);
        end
        candidates = [candidates, {'/usr/bin/python3.13', ...
                                   '/usr/bin/python3.12', ...
                                   '/usr/bin/python3.11', ...
                                   '/usr/bin/python3.10', ...
                                   '/usr/bin/python3.9'}];
    else % windows
        candidates = [candidates, {'C:\Python313', ...
                                   'C:\Python312', ...
                                   'C:\Python311', ...
                                   'C:\Python310', ...
                                   'C:\Python39'}];
    end

    for k = 1 : numel(candidates)
        ok = setExec(candidates{k});
        if ok
            dispif(mrstVerbose, 'Python executable is %s\n', pyenv().Executable);
            return;
        end
    end

    error('No valid Python executable set. Tried: %s', strjoin(candidates, ', '));

end

function ok = setExec(exec)

    dispif(mrstVerbose, 'Trying to set Python executable to %s...\n', exec);

    % Put in try/catch to allow for errors
    try
        if pyenv().Version == "" || ~strcmp(char(pyenv().Executable), exec)
            pyenv('Version', exec);
        end
        ok = loadsOk();
    catch
        ok = false;
    end

    if ok
        dispif(mrstVerbose, 'Setting Python executable to %s\n', pyenv().Executable);
    else
        dispif(mrstVerbose, 'Unable to use Python executable %s\n', exec);
    end

end

function ok = loadsOk()

% Force MATLAB to load the interpreter, which is where an unsupported version
% is rejected

    try
        py.importlib.import_module('sys');
        ok = true;
    catch
        ok = false;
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

%% Script for running tests using github actions
% This file must be run in the directory battmoDir()/Tests

% Display matlab version
disp(version)

% Debug
%delete('../Externals/mrst/mrst/settings.mat')

%% Display git commit ids and other stats
testdir = pwd;
[st, res] = system('git rev-parse --short HEAD');
assert(st == 0, 'Failed to get git commit id of BattMo');
fprintf('%s %s', pwd, res);
cd('../Externals/mrst');
[st, res] = system('git rev-parse --short HEAD');
assert(st == 0, 'Failed to get git commit id of MRST');
fprintf('%s', res);
cd(testdir)

disp(pyenv)
try
    % Requires working py env, which may have not been set up
    disp(py.sys.path)
catch ME
    % Report why rather than failing silently. TestPython below turns this
    % into a test failure.
    fprintf('Python is not usable: %s\n', ME.message);
end

%% Setup BattMo
global MRST_BATCH
MRST_BATCH = true;

run('../startupBattMo.m')

% mrstSettings('set', 'allowDL', true);
% mrstSettings('set', 'promptDL', false);

import matlab.unittest.TestSuite;
import matlab.unittest.selectors.*;
import matlab.unittest.parameters.Parameter;
import matlab.unittest.TestRunner


%% Run tests

% Setup
mrstVerbose 'off';
stopOnError        = false;
doAssertSuccess    = true;
runTestsInParallel = false; % Always run serially for github runner

% Define which test cases to run (these are run in order)
testCases = {
    'TestPython'     , ... % Run first so a broken python env is reported as such
    'TestJsonFiles'  , ... % Run this serial to avoid unecessary parallel python problems
    'TestChen2020'   , ...
    'TestRunExamples', ...
    'TestMagnesium'};

% Setup test suite
for itestcase = 1 : numel(testCases)

    testCase = testCases{itestcase};
    suite =  TestSuite.fromClass(meta.class.fromName(testCase));

    if strcmp(testCase, 'TestRunExamples')

        % Tests that are not supported on github
        filenames = {'runJellyRoll'            , ...
                     'runBatteryLinearSolve'   , ...
                     'runBatteryPrecondTestP2D', ...
                     'runJuliaBridgeTest'           , ...
                     'runParameterSweep'};

        selector = HasParameter('Property', 'filename', 'Value', filenames{1});
        for ifile = 2 : numel(filenames)
            filename = filenames{ifile};
            selector = HasParameter('Property', 'filename', 'Value', filename) | selector;
        end
        suite = suite.selectIf(~selector);

    end

    suites{itestcase} = suite;

end

serialTest = ismember(testCases, {'TestPython', 'TestJsonFiles'});
suite0 = horzcat(suites{serialTest});
suite1 = horzcat(suites{~serialTest});

runner = testrunner('textoutput');

if stopOnError
    import matlab.unittest.plugins.StopOnFailuresPlugin;
    runner.addPlugin(StopOnFailuresPlugin);
end

% Run tests

if runTestsInParallel
    serialResults   = runner.run(suite0);
    parallelResults = runner.runInParallel(suite1);
    results = [serialResults, parallelResults];
else
    results = runner.run([suite0, suite1]);
end


t = table(results);
disp(t);

if doAssertSuccess
    assertSuccess(results);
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

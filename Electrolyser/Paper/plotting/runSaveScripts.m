outputdir = fullfile(battmoDir(), 'Electrolyser', 'Paper', 'output');
files = dir(fullfile(outputdir, '*.mat'));
[~, idx] = max([files.datenum]);
filename = fullfile(files(idx).folder, files(idx).name);
load(filename);

sc = SaveScripts(states, simsetup);
sc.dosave = true;
sc.saveAll();

doplot = false;

if doplot
    cps = CsvPlotScripts();

    close all
    cps.dosave = true;
    cps.battmocsvdir = sc.savedir;
    cps.plotTimeFunc(9);
    cps.plotAll()
end

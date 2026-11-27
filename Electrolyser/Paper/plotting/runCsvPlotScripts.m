cps = CsvPlotScripts();
% ind = cps.getInd('pH di Hy');
% vals_battmo = cps.loadBattMoData(ind);
% vals_comsol = cps.loadComsolData(ind);
close all
cps.dosave = true;
cps.battmocsvdir = '~/Notes/2025-aem-paper/BattMo_results2/';
cps.plotTimeFunc(9);
% cps.plotAll();

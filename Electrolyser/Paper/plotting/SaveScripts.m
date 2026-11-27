classdef SaveScripts < handle

    properties (Constant)

        inm = 'IonomerMembrane';
        her = 'HydrogenEvolutionElectrode';
        oer = 'OxygenEvolutionElectrode';
        ptl = 'PorousTransportLayer';
        exr = 'ExchangeReaction';
        ctl = 'CatalystLayer';
        
    end
    
    properties
        
        states
        simsetup

        timestamps
        inds
        
        time
        E
        I

        dosave = true;
        savedir = getenv('PAPER_BATTMO_RESULTS_DIR');
        
    end

    properties (Dependent)

        model
        cgit
        
    end
    
    methods

        function sc = SaveScripts(states, simsetup)

            sc.states = states;
            sc.simsetup = simsetup();

            sc.time = cellfun(@(state) state.time, states);
            sc.E    = cellfun(@(state) state.(sc.oer).(sc.ptl).E, states);
            sc.I    = cellfun(@(state) state.(sc.oer).(sc.ctl).I, states);
            
            sc.timestamps = (2 : 2 : 10)' * hour;

            for itime = 1 : numel(sc.timestamps)
                sc.inds(itime) = sc.findIndex(sc.timestamps(itime));
            end
            
        end

        function ind = findIndex(sc, giventime)

            ind = find(sc.time - giventime >= 0, 1);

            if isempty(ind)
                ind = numel(sc.time)
            end
            
        end
        
        function val = get.model(sc)
            
            val = sc.simsetup.model;
            
        end

        function val = get.cgit(sc)
            
            val = sc.model.cgit;
            
        end
                
        function T = saveField(sc, submodelname, varname, tblname, func)

            if nargin < 5
                func = @(x) x;
            end

            submodel = sc.model.getSubmodel(submodelname);
            x = submodel.grid.cells.centroids;
            T = table(x, 'VariableNames', {'x'});
            
            for iind = 1 : numel(sc.inds);
                ind =  sc.inds(iind);
                tblvarname = sprintf('time%dh', sc.timestamps(iind)/hour);
                % The method :code:`getProp` is used to recover the value from the state structure
                val = func(sc.model.getProp(sc.states{ind}, varname));
                T.(tblvarname) = val;
            end
            
            if sc.dosave
                sc.savecsv(T, tblname);
            end
            
        end

        function savecsv(sc, T, tblname)

            filename = sc.cleanupstr(tblname);
            filename = sprintf('%s.csv', filename);

            sc.checkDirectory();
            
            filename = fullfile(sc.savedir, filename);

            writetable(T, filename);
            
        end

        function checkDirectory(sc)

            savedir = regexprep(sc.savedir, '^~', getenv('HOME'));
            if ~exist(savedir, 'dir')
                mkdir(savedir);
            end
            sc.savedir = savedir;

        end
         
        function T = saveOerPh(sc)

            varname      = {'OxygenEvolutionElectrode', 'PorousTransportLayer', 'concentrations', 2};
            submodelname = varname(1 : 2);

            tblname = 'pH distribution in Oxygen Electrode';
            func         = @(x) 14 + log10(x/(mol/litre));
            
            T = sc.saveField(submodelname, varname, tblname, func);
            
        end

        function T = saveHerPh(sc)

            varname       = {'HydrogenEvolutionElectrode', 'PorousTransportLayer', 'concentrations', 2};
            submodelname = varname(1 : 2);

            tblname = 'pH distribution in Hydrogen Electrode';
            func         = @(x) 14 + log10(x/(mol/litre));

            T = sc.saveField(submodelname, varname, tblname, func);

        end

        function T = saveOerCOH(sc)

            varname      = {'OxygenEvolutionElectrode', 'PorousTransportLayer', 'concentrations', 2};
            submodelname = varname(1 : 2);

            tblname = 'OH concentration in Oxygen Electrode';
            T = sc.saveField(submodelname, varname, tblname);

        end

        function T = saveHerCOH(sc)

            varname      = {'HydrogenEvolutionElectrode', 'PorousTransportLayer', 'concentrations', 2};
            submodelname = varname(1 : 2);

            tblname = 'OH concentration in Hydrogen Electrode';
            T = sc.saveField(submodelname, varname, tblname);

        end

        function T = saveH2gaspressure(sc)

            varname      = {'HydrogenEvolutionElectrode', 'PorousTransportLayer', 'compGasPressures', 2};
            submodelname = varname(1 : 2);
            func         = @(x) x;
            
            tblname = 'H2 Pressure in Hydrogen Electrode';
            sc.saveField(submodelname, varname, tblname);

        end

        function T = saveO2gaspressure(sc)

            varname      = {'OxygenEvolutionElectrode', 'PorousTransportLayer', 'compGasPressures', 2};
            submodelname = varname(1 : 2);

            tblname = 'O2 Pressure in Oxygen Electrode';
            T = sc.saveField(submodelname, varname, tblname);

        end

        function T = saveWaterActivity(sc)

            varname      = {'IonomerMembrane', 'H2Oa'};
            submodelname = varname(1);
            func         = @(x) x;
            
            tblname = 'Water Activity in Membrane';
            sc.saveField(submodelname, varname, tblname);

        end

        function T = saveWaterConcentration(sc)

            varname      = {'IonomerMembrane', 'H2Oc'};
            submodelname = varname(1);

            tblname = 'Water Concentration in Membrane';
            T = sc.saveField(submodelname, varname, tblname);

        end

        function T = saveVoltage(sc)

            oer = 'OxygenEvolutionElectrode';
            ptl = 'PorousTransportLayer';

            time = cellfun(@(state) state.time/hour, sc.states);
            E    = cellfun(@(state) state.(oer).(ptl).E, sc.states);
            
            T = table(time, 'VariableNames', {'time / h'});
            T.voltage = E;

            tblname = 'voltage';
            
            if sc.dosave
                sc.savecsv(T, tblname);
            end
            
        end
        
        function saveAll(sc)

            sc.saveOerPh();
            sc.saveHerPh();
            sc.saveOerCOH();
            sc.saveHerCOH();
            sc.saveH2gaspressure();
            sc.saveO2gaspressure();
            sc.saveWaterActivity();
            sc.saveWaterConcentration();
            sc.saveVoltage();
            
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


    

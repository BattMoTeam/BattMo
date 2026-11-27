classdef IridiumKineticFunctions

    properties

    % Naming follows the Supporting Information of the paper, where K1 is the constant in the *denominator* of the
    % rate expression and K2 the prefactor. That is the opposite of what the names suggest, and the reverse of the
    % COMSOL implementation, where the prefactor is K11 and the denominator constant K12. Do not swap them.

        K1
        K2
         
        effectiveChargeTransferCoefficient
        
    end
    
    methods

        function kf = IridiumKineticFunctions(parameters)
            
            kf = setupParameters(kf, parameters);
            
        end

        function rate = computeRate(kf, eta, cOH, T)

            th = 1e-2;

            
            R = PhysicalConstants.R;
            F = PhysicalConstants.F;

            alpha = kf.effectiveChargeTransferCoefficient;
            K1    = kf.K1;
            K2    = kf.K2;
            
            falpha = exp((1 - alpha).*F.*eta./(R.*T));
            f      = exp(-F.*eta./(R.*T));

            rate = (2*F*K2*((cOH/1000).^alpha).*falpha)./(1 + K1*f);

        end
        
        function rate = computeIonomerRate(kf, eta, aH2O, cOH, T)

            rate = kf.computeRate(eta, cOH, T);

        end
        
        function rate = computeElyteRate(kf, eta, aH2O, cOH, T)
            
            rate = kf.computeRate(eta, cOH, T);
            
        end
        
    end
    
end

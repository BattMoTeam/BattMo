function val = exportCellParam(val)
%EXPORTCELLPARAM Collapse a cell-valued parameter for reporting.
%
%   Several Electrolyser parameters are stored as one value per grid cell even
%   though they originate from a single scalar in the json input, or from a
%   graded profile built by setupElectrolyserGridFromJson. For documentation
%   purposes we want the scalar back, or the range when the profile is graded.
%
%   A uniform array collapses to its scalar value, a varying one to
%   [min, max]. Anything else is returned untouched.
%
%   Use this only for parameters that genuinely are cell-valued. Vector
%   parameters whose entries are distinct by construction, such as
%   leverettCoefficients, must be exported as they are.

    if isnumeric(val) && ~isempty(val) && numel(val) > 1
        if all(val == val(1))
            val = val(1);
        else
            val = [min(val), max(val)];
        end
    end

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

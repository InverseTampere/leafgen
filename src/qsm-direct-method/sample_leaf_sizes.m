% This file is part of LeafGen
% 
% LeafGen is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
% 
% LeafGen is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License
% along with LeafGen.  If not, see <https://www.gnu.org/licenses/>.

function [leafScaleFactors,leafParent] = sample_leaf_sizes( ...
                                              Leaves, ...
                                              CylinderParameters, ...
                                              TargetDistributions, ...
                                              cylinderCandidateLeafArea)
% Leaf base area
baseArea = Leaves.base_area;

% LSD type and parameter function
dType = TargetDistributions.dTypeLSD;
fun_param = TargetDistributions.fun_pLSD;

% Total number of cylinders
nCyl = length(cylinderCandidateLeafArea);

% Cylinder structural variables
relH = CylinderParameters.relative_height;
relD = CylinderParameters.relative_distance_along_subbranch;
cDir = CylinderParameters.compass_direction;

% Initialize output vectors
leafScaleFactors = zeros(10000,3);
leafParent = zeros(10000,1);
nLeaves = 0;

for iCyl = 1:nCyl
    % Leaf area still to be generated on the cylinder
    areaMissing = cylinderCandidateLeafArea(iCyl);
    if areaMissing <= 0
        continue
    end

    % Leaf size distribution parameters and mean leaf area for the cylinder
    params = fun_param(relH(iCyl),relD(iCyl),cDir(iCyl));
    switch dType
        case 'constant'
            meanArea = params(1);
        case 'uniform'
            meanArea = (params(1)+params(2))/2;
        case 'normal'
            meanArea = params(1);
    end

    while areaMissing > 0
        % If less than one mean leaf is missing, add a last leaf with a
        % probability equal to the missing fraction. This way small budgets
        % are not lost, and the expected leaf area equals the budget.
        if areaMissing < meanArea && rand(1) >= areaMissing/meanArea
            break
        end

        % Sample leaf size
        switch dType
            case 'constant'
                sampledArea = params(1);
            case 'uniform'
                sampledArea = (params(2)-params(1))*rand(1) + params(1);
            case 'normal'
                sampledArea = sqrt(params(2))*randn(1) + params(1);
                % Resample negative and zero values
                while sampledArea <= 0
                    sampledArea = sqrt(params(2))*randn(1) + params(1);
                end
        end

        % Extend output variables if necessary
        nLeaves = nLeaves + 1;
        if nLeaves > size(leafScaleFactors,1)
            leafScaleFactors = [leafScaleFactors; zeros(10000,3)]; %#ok<AGROW>
            leafParent       = [leafParent;       zeros(10000,1)]; %#ok<AGROW>
        end
        leafScaleFactors(nLeaves,:) = sqrt(sampledArea/baseArea)*ones(1,3);
        leafParent(nLeaves) = iCyl;

        % The last, randomly added leaf completes the cylinder
        if areaMissing < meanArea
            break
        end
        areaMissing = areaMissing - sampledArea;
    end
end

% Remove empty rows from the end of output vector
leafScaleFactors = leafScaleFactors(1:nLeaves,:);
leafParent       = leafParent(1:nLeaves,:);

end
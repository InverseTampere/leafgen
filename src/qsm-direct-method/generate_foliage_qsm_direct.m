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

function [Leaves,QSM] = generate_foliage_qsm_direct(qsm, ...
                                              TargetDistributions, ...
                                              LeafProperties, ...
                                              totalLeafArea, ...
                                              varargin)

%% Initialize struct-based QSM as QSMBCylindrical-class object

if isa(qsm,'struct')
    QSM = QSMBCylindrical(qsm);
elseif isa(qsm,'QSMBCylindrical')
    QSM = qsm;
else
    error("Invalid QSM type. Input QSM should be a struct or " + ...
          "a QSMBCylindrical-class object.")
end

%% Check the correctness of inputs

if isfield(LeafProperties,'twigLengthLimits')
    LeafProperties.petioleLengthLimits = LeafProperties.twigLengthLimits;
    LeafProperties = rmfield(LeafProperties,'twigLengthLimits');
end

QSM = check_inputs_direct(QSM,TargetDistributions,LeafProperties, ...
                          totalLeafArea);

%% Optional input default values
intersectionPrevention = true;
overSamplingFactor = 2;
PetioleDirectionDistribution.flag = false;
Phyllotaxis.flag = false;
leaflessBranchInds = 1;

%% Read optional inputs

% Check additional parameters
i = 1;
NArg = numel(varargin);
while i <= NArg

    if ischar(varargin{i})

        switch lower(varargin{i})

            case 'preventintersections'
                assert(i < NArg && isa(varargin{i+1},'logical') && ...
                       isscalar(varargin{i+1}), ...
                       'Argument following ''PreventIntersections'' should be a boolean.')
                intersectionPrevention = varargin{i+1};
                i = i + 1;

            case 'oversamplingfactor'
                assert(i < NArg && isnumeric(varargin{i+1}) && ...
                       isscalar(varargin{i+1}) && varargin{i+1}>1, ...
                       'Argument following ''OverSamplingFactor'' should be a scalar above the value of 1.');
                overSamplingFactor = varargin{i+1};
                i = i + 1;

            case 'petioledirectiondistribution'
                assert(i < NArg && isa(varargin{i+1},'function_handle'),...
                       'Argument following ''PetioleDirectionDistribution'' should be a function handle.');
                PetioleDirectionDistribution.flag = true;
                PetioleDirectionDistribution.dist_fun = varargin{i+1};
                i = i + 1;

            case 'phyllotaxis'
                assert(i < NArg && isa(varargin{i+1},'struct'), ...
                       'Argument following ''Phyllotaxis'' should be a struct.')
                Phyllotaxis = varargin{i+1};
                Phyllotaxis.flag = true;
                if PetioleDirectionDistribution.flag == true
                    warning('Petiole direction distribution cannot be used simultaneously with phyllotaxis enabled.')
                end
                i = i + 1;

            case 'leaflessbranchinds'
                assert(i < NArg && isnumeric(varargin{i+1}), ...
                       'Argument following ''LeaflessBranchInds'' should be a vector of branch indices.')
                temp = varargin{i+1};
                if any(temp == 1)
                    leaflessBranchInds = temp(:)';
                else
                    leaflessBranchInds = [1; temp(:)]';
                end
                i = i + 1;

            otherwise
                warning(['Skipping unknown parameters: ''' varargin{i} '''']);
        end
    end
    i = i + 1;
end

%% Extract QSM properties
ParLabels = {'relative_height',...
             'relative_position',...
             'branch_order',...
             'axis',...
             'length',...
             'radius',...
             'is_last',...
             'start_point',...
             'branch_index',...
             'index_in_branch'};
CylinderParameters = QSM.get_block_properties(ParLabels);

% Cut cylinders to shorter ones to increase the discretization on relative
% distance on subbranch (when phyllotaxis is not in use)
if Phyllotaxis.flag == false
    [CylinderParameters,originalIndex] = preprocess_cylinders( ...
                                            CylinderParameters, ...
                                            [0 0.1], ...
                                            "relative branch");
else
    originalIndex = cumsum(ones(QSM.block_count,1));
end

% Calculate the relative distance of cylinders along subbranch
CylinderParameters.relative_distance_along_subbranch = ...
    calculate_relative_distance_along_subbranch(CylinderParameters);

% Calculate compass direction of cylinders with respect to mean value of
% horizontal cylinder location
CylinderParameters.compass_direction = ...
    calculate_compass_direction(CylinderParameters);

%% Determining leaf area budgets for cylinders

if all([strcmp(TargetDistributions.dTypeLADDh,'qsm') ...
        strcmp(TargetDistributions.dTypeLADDd,'qsm') ...
        strcmp(TargetDistributions.dTypeLADDc,'qsm')])
    % Relative leaf area budgets based on QSM
    relativeCylinderLeafArea = qsm_based_ladd(CylinderParameters, ...
                                              TargetDistributions, ...
                                              leaflessBranchInds);
else
    % Relative leaf area budgets based on parametric LADD
    relativeCylinderLeafArea = fun_leaf_area_density(CylinderParameters,...
                                                    TargetDistributions,...
                                                    leaflessBranchInds);
end

% Stop if all cylinders are leafless
if isscalar(relativeCylinderLeafArea)
    if relativeCylinderLeafArea == 0
        Leaves = LeafModelTriangle(LeafProperties.vertices, ...
                                   LeafProperties.triangles);
        if numel(leaflessBranchInds) > 1
            warning("None of the QSM cylinders were assigned leaf " + ...
                    "area. An empty LeafModelTriangle object was " + ...
                    "returned. If this was not the intention, check " + ...
                    "the leafless branch index assignments.")
        else
            warning("None of the QSM cylinders were assigned leaf " + ...
                    "area. An empty LeafModelTriangle object was " + ...
                    "returned.")
        end
        % Return empty LeafModelTriangle object and the QSMBCylindrical
        % object
        return
    end
end

%% Initialize leaf base area and candidate leaf area
LeavesInit = LeafModelTriangle(LeafProperties.vertices, ...
                           LeafProperties.triangles);
candidateArea = overSamplingFactor*totalLeafArea;
cylinderCandidateLeafArea = candidateArea*relativeCylinderLeafArea;

%% Sample leaf sizes
[leafScaleFactors,leafParentPP] = sample_leaf_sizes(LeavesInit, ...
                                                CylinderParameters, ...
                                                TargetDistributions, ...
                                                cylinderCandidateLeafArea);

%% Sample leaf orientations
[leafDir,leafNormal,petioleStart,petioleEnd,keptLeaves] = ...
    sample_leaf_orientations(...
        CylinderParameters,...
        leafParentPP,...
        TargetDistributions,...
        LeafProperties,...
        PetioleDirectionDistribution,...
        Phyllotaxis);

% Leave out the leaves that did not fit on their cylinder (phyllotaxis)
leafScaleFactors = leafScaleFactors(keptLeaves,:);
leafParentPP     = leafParentPP(keptLeaves);

%% Randomize the order of leaves

randOrder = randperm(size(leafScaleFactors,1));
leafScaleFactors = leafScaleFactors(randOrder,:);
leafParentPP     = leafParentPP(randOrder);
leafDir          = leafDir(randOrder,:);
leafNormal       = leafNormal(randOrder,:);
petioleStart     = petioleStart(randOrder,:);
petioleEnd       = petioleEnd(randOrder,:);

%% Add leaves on QSM

% Average leaf area
avgAr = mean(LeavesInit.base_area*(leafScaleFactors(:,1).^2));
% Estimate on total leaf count
leafCountEst = int64(1.1*round(totalLeafArea/avgAr));
% Initialize leaf object
Leaves = LeafModelTriangle(LeafProperties.vertices, ...
                           LeafProperties.triangles, ...
                           0,leafCountEst);

% Set the correct leaf parent cylinder indices (i.e. indices before
% pre-processing of cylinders)
leafParent = originalIndex(leafParentPP);

% Add leaves to the model
if intersectionPrevention == true
    Leaves = add_leaves_qsm(QSM,Leaves,leafScaleFactors,leafParent,...
                            leafDir,leafNormal,petioleStart,petioleEnd,...
                            totalLeafArea);
else
    iLeaf = 1;
    totalArea = 0;
    nLeaves = size(leafScaleFactors,1);
    while totalArea < totalLeafArea && iLeaf < nLeaves
        Leaves.add_leaf(petioleEnd(iLeaf,:),leafDir(iLeaf,:),...
                        leafNormal(iLeaf,:),leafScaleFactors(iLeaf,:), ...
                        1,petioleStart(iLeaf,:));
        totalArea = totalArea ...
                    + (leafScaleFactors(iLeaf,1)^2)*Leaves.base_area;
        iLeaf = iLeaf + 1;
    end
end

% Trim excess rows
Leaves.trim_slack;

% Display a warning if generated leaf area is lower than target leaf area
if Leaves.leaf_area < 0.99*totalLeafArea
    warning('Final leaf area %.2f m^2 is below the target %.2f m^2.', ...
            Leaves.leaf_area,totalLeafArea)
end

end
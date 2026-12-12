
clear; close all; clc;

%% Plot settings
fontSize=20;
faceAlpha1=0.8; %transparency
markerSize=40; %For plotted points
markerSize2=10; %For nodes on patches
lineWidth1=1; %For meshes
lineWidth2=2; %For boundary edges
cMap=spectral(250); %colormap


%% Correct Zimmer geometry parameters

length_cut = 29;
length_spacing = 3;
num_repeat_x = 15;
num_repeat_y = 2;

num_nodes_x = 1+(length_spacing+1)*(num_repeat_x+1);

num_nodes_y = num_repeat_y*length_cut+ length_spacing*(num_repeat_y+1);

plateEl = [num_nodes_x-1,num_nodes_y-1];
plateDim = plateEl;

layerThickness = 3;
elementType = 'hex8';
numRefine = 5;

appliedStretch = 1.4;

%Material parameter set

%% Material parameters from the second code


k_factor = 1000;

% 1-term Ogden matrix
c1_ini = 2.7271875051643106e+00;
m1_ini = 6.9027891844363305e+00;
k_ini  = c1_ini*k_factor;

% GOH fibers
k1_ini    = 9.8;
k2_ini    = 12.5;
kappa_ini = 1.0090000487746997e-01;
gamma     = 3.5638372469389381e+01;

% Very small GOH ground-matrix contribution
cGOH_ini = 1e-4;
kGOH_ini = cGOH_ini*k_factor;

% Ground-matrix damage
mu_matrix_ini    = 1.030;
sigma_matrix_ini = 0.378;
Dmax_matrix_ini  = 1;

% GOH damage
mu_GOH_ini       = 0.475;
sigma_GOH_ini    = 0.150;
Dmax_GOH_ini     = 1;



% FEA control settings
numTimeSteps=40; %Number of time steps desired
max_refs=100; %Max reforms
max_ups=0; %Set to zero to use full-Newton iterations
opt_iter=10; %Optimum number of iterations
max_retries=10; %Maximum number of retires
dtmin=(1/numTimeSteps)/100; %Minimum time step size
dtmax=(1/numTimeSteps); %Maximum time step size
runMode='internal';
runFEBio = true;

% Path names
defaultFolder = fileparts(fileparts(mfilename('fullpath')));
baseSavePath = 'C:\Users\G00425456@atu.ie\Downloads\chapter6\damaged';

savePath = baseSavePath;
if ~exist(savePath, 'dir')
    mkdir(savePath);
end


% Defining file names
febioFebFileNamePart='tempModel';
% febioFebFileName=fullfile(savePath,[febioFebFileNamePart,'.feb']); %FEB file name
% febioLogFileName=[febioFebFileNamePart,'.txt']; %FEBio log file name
% febioLogFileName_disp=[febioFebFileNamePart,'_disp_out.txt']; %Log file name for exporting displacement
% febioLogFileName_stress_prin=[febioFebFileNamePart,'_stress_prin_out.txt']; %Log file name for exporting principal stress
% febioLogFileName_force=[febioFebFileNamePart,'_force_out.txt']; %Log file name for exporting force

%%

[F,V] = quadPlate(plateDim,plateEl);

%%
ind = [];
indSplit = [];

s = ceil((length_cut+length_spacing)/2);

i_split1 = [];
i_split2 = [];

%% First slit pattern

p = length_spacing+2:length_cut-2+length_spacing+1;

i1 = [];

for i_s = 1:num_repeat_y+1

    ii = p + (i_s-1)*(length_spacing+length_cut);

    i_add = ii(ii<num_nodes_y);

    i1 = [i1 i_add];

    if ~isempty(i_add)

        i_split_add = [i_add(1)-1 i_add(end)+1];

        i_split1 = [i_split1 i_split_add(i_split_add>0 & i_split_add<num_nodes_y)];

    end
end

%% Second staggered slit pattern

p = length_spacing+2-s:length_cut-2+length_spacing+1-s;

i2 = [];

for i_s = 1:num_repeat_y+1

    ii = p + (i_s-1)*(length_spacing+length_cut);

    i_add = ii(ii<=num_nodes_y & ii>0);

    if ~isempty(i_add)

        i_split_add = [i_add(1)-1 i_add(end)+1];

        i_split2 = [i_split2 i_split_add(i_split_add>0 & i_split_add<num_nodes_y)];

    end

    i2 = [i2 i_add];

end

%% Save coordinates for boundary-condition patches

yBCLevels = sort(unique(V(i_split2,2)));

assert(numel(yBCLevels)==4, ...
    'Expected four BC-defining slit-tip levels.');
c = 1;
for j = (length_spacing+2):length_spacing+1:num_nodes_x-1

    if iseven(c)
        indAdd = sub2ind([num_nodes_y,num_nodes_x],i2,j*ones(size(i2)));
        indSplitAdd = sub2ind([num_nodes_y,num_nodes_x],i_split2,j*ones(size(i_split2)));
    else
        indAdd = sub2ind([num_nodes_y,num_nodes_x],i1,j*ones(size(i1)));
        indSplitAdd = sub2ind([num_nodes_y,num_nodes_x],i_split1,j*ones(size(i_split1)));
    end
    ind = [ind; indAdd(:)];
    indSplit = [indSplit; indSplitAdd(:)];
    c = c+1;
end

%%

cFigure; hold on;
title('grid');
hp=gpatch(F,V,'bw','k',0.9);
plotV(V(ind,:),'r.','MarkerSize',markerSize)
plotV(V(indSplit,:),'g.','MarkerSize',markerSize)
axisGeom; camlight headlight;
gdrawnow;

%%

for q = 1:1:numRefine
    indFacesRemove = [];
    C = patchConnectivity(F,V,{'vf'});

    for i_vs = 1:length(indSplit)
        i_v = indSplit(i_vs);
        V = [V; V(i_v,:)]; % Append copy of point
        indFacesNow = C.vertex.face(i_v,:);
        indFacesNow = indFacesNow(indFacesNow>0);
        indFacesRemove = [indFacesRemove indFacesNow];
        for i_f = indFacesNow
            f = F(i_f,:);
            % Reorder so split point is first
            iStart = find(f == i_v); % Index of split point
            if iStart>1
                f = [f(iStart:end) f(1:iStart-1)]; % reorder
            end
            e1 = [f(1),f(2)];
            e2 = [f(2),f(3)];
            e3 = [f(3),f(4)];
            e4 = [f(4),f(1)];
            if any(ismember(e1,ind))
                ind=[ind; length(V)+1];
            elseif any(ismember(e4,ind))
                ind=[ind; length(V)+3];
            end
            F_add = [f(1) length(V)+1 length(V)+2 length(V)+3;...
                length(V)+1 f(2) f(3) length(V)+2;...
                length(V)+3 length(V)+2 f(3) f(4)];
            F = [F; F_add];
            V = [V; mean(V(e1,:),1); mean(V(f,:),1); mean(V(e4,:),1)];
        end
    end
    L = true(size(F,1),1);
    L(indFacesRemove) = 0;
    F = F(L,:);

    [F,V,~,indFix] = mergeVertices(F,V);
    ind = indFix(ind);
    indSplit = indFix(indSplit);

    [F,V,indFix] = patchCleanUnused(F,V);
    ind = indFix(ind);
    indSplit = indFix(indSplit);

    ind = unique(ind);
end

%% Smooth the refined Zimmer mesh

Eb = patchBoundary(F,V);

smoothOpt.Method = 'HC';
smoothOpt.n = 250;
smoothOpt.RigidConstraints = unique(Eb(:));

V = patchSmooth(F,V,[],smoothOpt);

cFigure; hold on;
title('grid');
hp=gpatch(F,V,'bw','k',0.9);
plotV(V(ind,:),'r.','MarkerSize',markerSize)
plotV(V(indSplit,:),'g.','MarkerSize',markerSize)
axisGeom; camlight headlight;
gdrawnow;

%%

C = patchConnectivity(F,V,{'vf'});
VF = patchCentre(F,V);

indNew = [];
for i_v = ind(:)'
    V = [V; V(i_v,:)]; % Append copy of point
    indFacesNow = C.vertex.face(i_v,:);
    indFacesNow = indFacesNow(indFacesNow>0);
    for i_f = indFacesNow(:)'
        if VF(i_f,1)>V(i_v,1) % On the right side
            f = F(i_f,:);
            f(f==i_v)=length(V);
            F(i_f,:)=f;
            indNew = [indNew; length(V)];
        end
    end
end

%% Rotate Zimmer geometry by +90 degrees about Z

V_old = V;

V(:,1) = -V_old(:,2);
V(:,2) =  V_old(:,1);

xBCLevels = sort(-yBCLevels);

clear V_old;
%%

cFigure; hold on;
title('grid');
hp=gpatch(F,V,'bw','k',0.9);
plotV(V(ind,:),'r.','MarkerSize',markerSize)
plotV(V(indSplit,:),'g.','MarkerSize',markerSize)
plotV(V(indNew,:),'y.','MarkerSize',markerSize/2)
axisGeom; camlight headlight;
gdrawnow;

%%

%% Define element type and boundary conditions
searchtol=1e-3;

switch elementType
    case 'quad4'
        E = F;
        bcFixList = find(V(:,1)<(min(V(:,1))+searchtol));
        bcPrescribeList = find(V(:,1)>(max(V(:,1))-searchtol));

    case 'hex8'

        [E,V] = patchThick(F,V,1,layerThickness,ceil(layerThickness));
        F = element2patch(E);

        sampleWidth = max(V(:,2))-min(V(:,2));
        displacementMagnitude = sampleWidth*(appliedStretch-1);
        % Check initial hexahedral elements
        [elementVolume0,elementValid0] = hexVol(E,V);

        fprintf('Invalid initial elements: %d\n',sum(~elementValid0));
        fprintf('Minimum initial element volume: %.6g\n',min(elementVolume0));

        if any(~elementValid0)
            error('The initial mesh contains inverted or invalid hex elements.');
        end

        % Top and bottom boundary coordinates
        yMin = min(V(:,2));
        yMax = max(V(:,2));

        % Two local grip patches along X
        patch1 = V(:,1) >= xBCLevels(1)-searchtol & V(:,1) <= xBCLevels(2)+searchtol;

        patch2 = V(:,1) >= xBCLevels(3)-searchtol & V(:,1) <= xBCLevels(4)+searchtol;

        % Bottom support patches
        bcFixList = find(abs(V(:,2)-yMin)<searchtol & (patch1 | patch2));

        % Top loading patches
        bcPrescribeList = find(abs(V(:,2)-yMax)<searchtol & (patch1 | patch2));

        % Reference node on the bottom-left patch
        pinCandidates = find(abs(V(:,2)-yMin)<searchtol & patch1);

        xMid = mean(xBCLevels(1:2));
        zMid = mean([min(V(:,3)),max(V(:,3))]);

        [~,indPin] = min((V(pinCandidates,1)-xMid).^2 + (V(pinCandidates,3)-zMid).^2);

        bcPinList = pinCandidates(indPin);

        assert(~isempty(bcFixList),'Bottom support nodes not found.');

        assert(~isempty(bcPrescribeList),'Top loading nodes not found.');

        assert(numel(bcPinList)==1,'Exactly one reference node is required.');

        assert(ismember(bcPinList,bcFixList),'Reference node must belong to the bottom support.');

        assert(isempty(intersect(bcFixList,bcPrescribeList)),'Top and bottom node sets overlap.');

        fprintf('Sample dimensions X: %.4f mm\n',max(V(:,1))-min(V(:,1)));

        fprintf('Sample dimensions Y: %.4f mm\n',max(V(:,2))-min(V(:,2)));

        fprintf('Sample dimensions Z: %.4f mm\n',max(V(:,3))-min(V(:,3)));

        fprintf('Applied displacement: %.4f mm\n',displacementMagnitude);
end

%%

% V(:,3)=V(:,3)+1e-2*randn(size(V(:,3)));

%%
% Visualizing boundary conditions. Markers plotted on the semi-transparent
% model denote the nodes in the various boundary condition lists.

hf=cFigure;
title('Boundary conditions','FontSize',fontSize);
xlabel('X','FontSize',fontSize); ylabel('Y','FontSize',fontSize); zlabel('Z','FontSize',fontSize);
hold on;

gpatch(F,V,'w','none',0.5);

hl(1) = plotV(V(bcFixList,:),'g.','MarkerSize',markerSize);

hl(2) = plotV(V(bcPrescribeList,:),'r.','MarkerSize',markerSize);

hl(3) = plotV(V(bcPinList,:),'b.','MarkerSize',markerSize*1.5);

legend(hl, ...
    {'Bottom support','Top loading','Reference node'},'Location','best');

axisGeom(gca,fontSize);
view(2);
camlight headlight;
drawnow;

%% DEFINE FIBRE DIRECTIONS
nElem = size(E,1);

geometryTag = 'Zimmer';

savePath = fullfile(baseSavePath,geometryTag, ...
    sprintf('Elements_%d',nElem));
if ~exist(savePath, 'dir')
    mkdir(savePath);
end

%%
setenv('GIBBON_cFigure_close','0');

results = struct( ...
    'lambda',[], ...
    'force',[], ...
    'energy_mean',[], ...
    'energy_sum',[], ...
    'damage',[], ...
    'damage_max',[], ...
    'damage_fraction',[]);

results(2) = results;

angles_deg = [0 90];  % Loop from 0 to 90 degrees

for ia = 1:numel(angles_deg)
    ang = angles_deg(ia);

    %% Define fibre orientation relative to Y-loading

    if ang == 0
        angLabel = 'Perpendicular';
    elseif ang == 90
        angLabel = 'Parallel';
    else
        error('Only 0 and 90 degrees are supported.');
    end

    %% Local material coordinate system

    % Both material axes lie in the XY plane
    e1 = [cosd(ang), sind(ang), 0];
    e2 = [-sind(ang), cosd(ang), 0];

    e1_dir = repmat(e1,nElem,1);
    e2_dir = repmat(e2,nElem,1);

    % Through-thickness material direction
    e3_dir = cross(e1_dir,e2_dir,2);

    %% Two symmetric HGO mean fibre families

    a1_dir = cosd(gamma)*e1_dir +sind(gamma)*e2_dir;

    a2_dir = cosd(gamma)*e1_dir -sind(gamma)*e2_dir;

    %% Verify material axes and fibre plane

    assert(all(abs(a1_dir(:,3)) < 1e-10),'Fibre family 1 is outside the XY plane.');

    assert(all(abs(a2_dir(:,3)) < 1e-10),'Fibre family 2 is outside the XY plane.');

    assert(all(abs(sum(e1_dir.*e2_dir,2)) < 1e-10),'Material axes are not orthogonal.');

    %% Visualize both HGO fibre families

    VE = patchCentre(E,V);

    % Select elements in the front layer
    zFront = max(VE(:,3));

    indFront = find(abs(VE(:,3)-zFront) < 1e-6);

    % Reduce arrow density for visualization
    indPlot = indFront(1:5:end);

    cFigure;
    hold on;

    title(sprintf('HGO fibre families | %s',angLabel),'FontSize',fontSize);

    gpatch(F,V,'kw','none',0.15);

    h1 = quiverVec(VE(indPlot,:),a1_dir(indPlot,:),1,'r');

    h2 = quiverVec(VE(indPlot,:),a2_dir(indPlot,:),1,'b');

    legend([h1 h2],{'Fibre family +\gamma','Fibre family -\gamma'},'Location','best');

    xlabel('X');
    ylabel('Y');
    zlabel('Z');

    axisGeom(gca,fontSize);
    view(2);
    camlight headlight;
    drawnow;


    %% Defining the FEBio input structure
    % See also |febioStructTemplate| and |febioStruct2xml| and the FEBio user
    % manual.

    %Get a template with default settings
    [febio_spec]=febioStructTemplate;

    %febio_spec version
    febio_spec.ATTR.version='4.0';

    %Module section
    febio_spec.Module.ATTR.type='solid';

    %% Control settings for loading and unloading steps

    stepStruct.Control.analysis='STATIC';
    stepStruct.Control.time_steps=numTimeSteps;
    stepStruct.Control.step_size=1/numTimeSteps;

    stepStruct.Control.solver.max_refs=max_refs;
    stepStruct.Control.solver.qn_method.max_ups=max_ups;

    stepStruct.Control.time_stepper.dtmin=dtmin;
    stepStruct.Control.time_stepper.dtmax=dtmax;
    stepStruct.Control.time_stepper.max_retries=max_retries;
    stepStruct.Control.time_stepper.opt_iter=opt_iter;

    % Complete missing settings using the FEBio template
    stepStruct.Control = structComplete( stepStruct.Control,febio_spec.Control,1);

    % Remove the original global Control section
    febio_spec = rmfield(febio_spec,'Control');

    % Step 1: loading
    febio_spec.Step.step{1}.ATTR.id=1;
    febio_spec.Step.step{1}.ATTR.name='Loading';
    febio_spec.Step.step{1}.Control=stepStruct.Control;

    %% Material section: damaged Ogden matrix + two damaged HGO families

    materialName1 = 'Material1';

    febio_spec.Material.material{1}.ATTR.id   = 1;
    febio_spec.Material.material{1}.ATTR.name = materialName1;
    febio_spec.Material.material{1}.ATTR.type = 'solid mixture';

    %% Constituent 1: damaged Ogden ground matrix

    febio_spec.Material.material{1}.solid{1}.ATTR.type = 'uncoupled elastic damage';
    febio_spec.Material.material{1}.solid{1}.k = k_ini;

    % Elastic matrix
    febio_spec.Material.material{1}.solid{1}.elastic.ATTR.type = 'Ogden';
    febio_spec.Material.material{1}.solid{1}.elastic.density = 1;
    febio_spec.Material.material{1}.solid{1}.elastic.c1 = c1_ini;
    febio_spec.Material.material{1}.solid{1}.elastic.m1 = m1_ini;
    febio_spec.Material.material{1}.solid{1}.elastic.k  = k_ini;

    % Matrix damage
    febio_spec.Material.material{1}.solid{1}.damage.ATTR.type = 'CDF log-normal';
    febio_spec.Material.material{1}.solid{1}.damage.mu = mu_matrix_ini;
    febio_spec.Material.material{1}.solid{1}.damage.sigma = sigma_matrix_ini;
    febio_spec.Material.material{1}.solid{1}.damage.Dmax = Dmax_matrix_ini;
    febio_spec.Material.material{1}.solid{1}.criterion.ATTR.type = 'DC max normal Lagrange strain';


    %% Constituent 2: damaged HGO with two symmetric fibre families

    febio_spec.Material.material{1}.solid{2}.ATTR.type = 'elastic damage';
    febio_spec.Material.material{1}.solid{2}.elastic.ATTR.type = 'HGO unconstrained';
    febio_spec.Material.material{1}.solid{2}.elastic.c = cGOH_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.k1 = k1_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.k2 = k2_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.kappa = kappa_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.gamma = gamma;
    febio_spec.Material.material{1}.solid{2}.elastic.k = kGOH_ini;

    % Fibre damage
    febio_spec.Material.material{1}.solid{2}.damage.ATTR.type = 'CDF log-normal';
    febio_spec.Material.material{1}.solid{2}.damage.mu = mu_GOH_ini;
    febio_spec.Material.material{1}.solid{2}.damage.sigma = sigma_GOH_ini;
    febio_spec.Material.material{1}.solid{2}.damage.Dmax = Dmax_GOH_ini;
    febio_spec.Material.material{1}.solid{2}.criterion.ATTR.type = 'DC max normal Lagrange strain';



    % Mesh section
    % -> Nodes

    %%Area of interest
    febio_spec.Mesh.Nodes{1}.ATTR.name='Object1'; %The node set name
    febio_spec.Mesh.Nodes{1}.node.ATTR.id=(1:size(V,1))'; %The node id's
    febio_spec.Mesh.Nodes{1}.node.VAL=V; %The nodel coordinates

    % -> Elements
    partName1='Part1';
    febio_spec.Mesh.Elements{1}.ATTR.name=partName1; %Name of this part
    febio_spec.Mesh.Elements{1}.ATTR.type=elementType; %Element type
    febio_spec.Mesh.Elements{1}.elem.ATTR.id=(1:1:size(E,1))'; %Element id's
    febio_spec.Mesh.Elements{1}.elem.VAL=E; %The element matrix

    % -> NodeSets
    nodeSetName1='bcPrescribeList1';
    nodeSetName2='bcFixList2';

    nodeSetName1='bcPrescribeList1';
    nodeSetName2='bcFixList2';
    nodeSetName3='bcPinList3';

    febio_spec.Mesh.NodeSet{1}.ATTR.name=nodeSetName1;
    febio_spec.Mesh.NodeSet{1}.VAL=mrow(bcPrescribeList);

    febio_spec.Mesh.NodeSet{2}.ATTR.name=nodeSetName2;
    febio_spec.Mesh.NodeSet{2}.VAL=mrow(bcFixList);

    febio_spec.Mesh.NodeSet{3}.ATTR.name=nodeSetName3;
    febio_spec.Mesh.NodeSet{3}.VAL=mrow(bcPinList);

    %MeshDomains section
    switch elementType
        case 'quad4'
            febio_spec.MeshDomains.ShellDomain{1}.ATTR.name=partName1;
            febio_spec.MeshDomains.ShellDomain{1}.ATTR.mat=materialName1;
            febio_spec.MeshDomains.ShellDomain{1}.shell_thickness=layerThickness;
        case 'hex8'
            febio_spec.MeshDomains.SolidDomain{1}.ATTR.name=partName1;
            febio_spec.MeshDomains.SolidDomain{1}.ATTR.mat=materialName1;
    end

    febio_spec.MeshData.ElementData{1}.ATTR.elem_set = partName1;
    febio_spec.MeshData.ElementData{1}.ATTR.type = 'mat_axis';

    for q = 1:size(E,1)
        febio_spec.MeshData.ElementData{1}.elem{q}.ATTR.lid = q;
        febio_spec.MeshData.ElementData{1}.elem{q}.a = e1_dir(q,:);
        febio_spec.MeshData.ElementData{1}.elem{q}.d = e2_dir(q,:);
    end
    %% Boundary conditions for rotated Zimmer geometry

    % Top grip patches: allow x motion, fix z
    febio_spec.Boundary.bc{1}.ATTR.name = 'zero_displacement_z_top';
    febio_spec.Boundary.bc{1}.ATTR.type = 'zero displacement';
    febio_spec.Boundary.bc{1}.ATTR.node_set = nodeSetName1;

    febio_spec.Boundary.bc{1}.x_dof = 0;
    febio_spec.Boundary.bc{1}.y_dof = 0;
    febio_spec.Boundary.bc{1}.z_dof = 1;


    % Bottom grip patches: fix y and z, allow x motion
    febio_spec.Boundary.bc{2}.ATTR.name = 'zero_displacement_yz_bottom';
    febio_spec.Boundary.bc{2}.ATTR.type = 'zero displacement';
    febio_spec.Boundary.bc{2}.ATTR.node_set = nodeSetName2;

    febio_spec.Boundary.bc{2}.x_dof = 0;
    febio_spec.Boundary.bc{2}.y_dof = 1;
    febio_spec.Boundary.bc{2}.z_dof = 1;


    % One bottom reference node: prevent rigid-body x motion
    febio_spec.Boundary.bc{3}.ATTR.name = 'zero_displacement_x_pin';
    febio_spec.Boundary.bc{3}.ATTR.type = 'zero displacement';
    febio_spec.Boundary.bc{3}.ATTR.node_set = nodeSetName3;

    febio_spec.Boundary.bc{3}.x_dof = 1;
    febio_spec.Boundary.bc{3}.y_dof = 0;
    febio_spec.Boundary.bc{3}.z_dof = 0;


    %% STEP 1: Loading in the positive Y-direction

    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.name = 'prescribed_displacement_y_top';
    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.type = 'prescribed displacement';
    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.node_set = nodeSetName1;

    febio_spec.Step.step{1}.Boundary.bc{1}.dof = 'y';
    febio_spec.Step.step{1}.Boundary.bc{1}.value.ATTR.lc = 1;
    febio_spec.Step.step{1}.Boundary.bc{1}.value.VAL = displacementMagnitude;
    febio_spec.Step.step{1}.Boundary.bc{1}.relative = 0;

    %% Load controllers

    % Step 1 loading
    febio_spec.LoadData.load_controller{1}.ATTR.id = 1;
    febio_spec.LoadData.load_controller{1}.ATTR.name = 'LC_Loading';
    febio_spec.LoadData.load_controller{1}.ATTR.type = 'loadcurve';
    febio_spec.LoadData.load_controller{1}.interpolate = 'LINEAR';
    febio_spec.LoadData.load_controller{1}.extend = 'CONSTANT';
    febio_spec.LoadData.load_controller{1}.points.pt.VAL = ...
        [0 0; 1 1];

    %Output section
    % -> log file
    logNamePrefix = sprintf('ang_%03d', ang);
    febioLogFileName      = [logNamePrefix, '.txt'];
    febioLogFileName_disp = [logNamePrefix, '_disp_out.txt'];
    febioLogFileName_stress_prin = [logNamePrefix, '_stress_prin_out.txt'];
    febioLogFileName_force = [logNamePrefix, '_force_out.txt'];
    febioLogFileName_stress_y = ...
        [logNamePrefix, '_stress_y_out.txt'];

    febioLogFileName_stretch_y = ...
        [logNamePrefix, '_stretch_y_out.txt'];

    febio_spec.Output.logfile.ATTR.file=febioLogFileName;
    febio_spec.Output.logfile.node_data{1}.ATTR.file=febioLogFileName_disp;
    febio_spec.Output.logfile.node_data{1}.ATTR.data='ux;uy;uz';
    febio_spec.Output.logfile.node_data{1}.ATTR.delim=',';

    febio_spec.Output.logfile.node_data{2}.ATTR.file = febioLogFileName_force;

    febio_spec.Output.logfile.node_data{2}.ATTR.data ='Rx;Ry;Rz';

    febio_spec.Output.logfile.node_data{2}.ATTR.delim=',';

    % Export reactions from the top Y-loading grip patches
    febio_spec.Output.logfile.node_data{2}.VAL = mrow(bcPrescribeList);


    febio_spec.Output.logfile.element_data{1}.ATTR.file=febioLogFileName_stress_prin;
    febio_spec.Output.logfile.element_data{1}.ATTR.data='s1;s2;s3';
    febio_spec.Output.logfile.element_data{1}.ATTR.delim=',';

    % strain energy density
    febioLogFileName_energy = [logNamePrefix, '_energy_out.txt'];
    febio_spec.Output.logfile.element_data{2}.ATTR.file = febioLogFileName_energy;
    febio_spec.Output.logfile.element_data{2}.ATTR.data = 'sed';
    febio_spec.Output.logfile.element_data{2}.ATTR.delim = ',';

    % damage
    febioLogFileName_damage = [logNamePrefix, '_damage_out.txt'];
    febio_spec.Output.logfile.element_data{3}.ATTR.file = febioLogFileName_damage;
    febio_spec.Output.logfile.element_data{3}.ATTR.data = 'D';
    febio_spec.Output.logfile.element_data{3}.ATTR.delim = ',';

    % Axial Cauchy stress in the Y-direction
    febio_spec.Output.logfile.element_data{4}.ATTR.file = febioLogFileName_stress_y;

    febio_spec.Output.logfile.element_data{4}.ATTR.data = 'sy';
    febio_spec.Output.logfile.element_data{4}.ATTR.delim = ',';

    % YY component of the right stretch tensor
    febio_spec.Output.logfile.element_data{5}.ATTR.file = febioLogFileName_stretch_y;

    febio_spec.Output.logfile.element_data{5}.ATTR.data = 'Uy';
    febio_spec.Output.logfile.element_data{5}.ATTR.delim = ',';



    % Plotfile section
    febio_spec.Output.plotfile.compression=0;


    %% Quick viewing of the FEBio input file structure
    % The |febView| function can be used to view the xml structure in a MATLAB
    % figure window.

    %%
    %%|febView(febio_spec); %Viewing the febio file|

    %% Exporting the FEBio input file
    % Exporting the febio_spec structure to an FEBio input file is done using
    % the |febioStruct2xml| function.

    % febioStruct2xml(febio_spec,febioFebFileName); %Exporting to file and domNode
    %system(['gedit ',febioFebFileName,' &']);

    %% Running the FEBio analysis
    % To run the analysis defined by the created FEBio input file the
    % |runMonitorFEBio| function is used. The input for this function is a
    % structure defining job settings e.g. the FEBio input file name. The
    % optional output runFlag informs the user if the analysis was run
    % succesfully.

    % febioAnalysis.run_filename=febioFebFileName; %The input file name

    if runFEBio


        if exist(fullfile(savePath,febioLogFileName),'file')
            delete(fullfile(savePath,febioLogFileName));
        end

        if exist(fullfile(savePath,febioLogFileName_disp),'file')
            delete(fullfile(savePath,febioLogFileName_disp));
        end

        if exist(fullfile(savePath,febioLogFileName_stress_prin),'file')
            delete(fullfile(savePath,febioLogFileName_stress_prin));
        end

        if exist(fullfile(savePath,febioLogFileName_force),'file')
            delete(fullfile(savePath,febioLogFileName_force));
        end

        if exist(fullfile(savePath,febioLogFileName_energy),'file')
            delete(fullfile(savePath,febioLogFileName_energy));
        end

        if exist(fullfile(savePath,febioLogFileName_damage),'file')
            delete(fullfile(savePath,febioLogFileName_damage));
        end

        if exist(fullfile(savePath,febioLogFileName_stress_y),'file')
            delete(fullfile(savePath,febioLogFileName_stress_y));
        end

        if exist(fullfile(savePath,febioLogFileName_stretch_y),'file')
            delete(fullfile(savePath,febioLogFileName_stretch_y));
        end
        febFileName = fullfile(savePath, sprintf('%s_ang_%03d.feb', febioFebFileNamePart, ang));
        febioStruct2xml(febio_spec,febFileName);

        febioAnalysis.run_filename = febFileName;
        febioAnalysis.run_logname  = fullfile(savePath,febioLogFileName);
        febioAnalysis.disp_on=0; %Display information on the command window
        febioAnalysis.runMode=runMode;
        febioAnalysis.maxLogCheckTime=300; % Allow slow FEBio increments, seconds

        [runFlag]=runMonitorFEBio(febioAnalysis);%START FEBio NOW!!!!!!!!

        if runFlag ~= 1
            error('FEBio failed at %d degrees.',ang);
        end

        fprintf('Export Ry from XPLT as:\n%s\n',fullfile(savePath,sprintf('ang_%03d_Ry_xplt.csv',ang)));

        continue

    else
        runFlag = 1;
    end

    %% Import FEBio results


    if runFlag==1 %i.e. a succesful run

        %%

        % Importing nodal displacements from a log file
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_disp),0,1);

        %Access data
        N_disp_mat=dataStruct.data; %Displacement
        timeVec=dataStruct.time; %Time

        %Create deformed coordinate set
        V_DEF=N_disp_mat+repmat(V,[1 1 size(N_disp_mat,3)]);

        %%
        % Importing element stress from a log file
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_stress_prin),0,1);

        %Access data
        E_stress_mat=dataStruct.data;

        % Import axial Cauchy stress
        dataStruct = importFEBio_logfile(fullfile(savePath,febioLogFileName_stress_y),0,1);

        E_stress_y_mat = dataStruct.data;

        % Import axial stretch
        dataStruct = importFEBio_logfile(fullfile(savePath,febioLogFileName_stretch_y),0,1);

        E_stretch_y_mat = dataStruct.data;

        %% Import reaction forces exported from the XPLT file

        forceExportFile = fullfile(savePath,sprintf('ang_%03d_Ry_xplt.csv',ang));

        if ~isfile(forceExportFile)
            error('Cannot find force file: %s',forceExportFile);
        end

        % FEBio Studio export has two header lines
        forceExport = readmatrix( forceExportFile,'FileType','text','NumHeaderLines',2);

        % Remove completely empty rows and columns
        forceExport = forceExport( ~all(isnan(forceExport),2),:);

        forceExport = forceExport(:,~all(isnan(forceExport),1));

        if size(forceExport,2) < 2
            error('The exported force file was not imported correctly.');
        end

        % Column 1 is time
        timeForceVec = forceExport(:,1);

        % Remaining columns are nodal y-reaction forces
        Ry_selected_nodes = forceExport(:,2:end);

        fprintf('Imported time points: %d\n',numel(timeForceVec));
        fprintf('Imported nodal force curves: %d\n',size(Ry_selected_nodes,2));


        % Import strain energy density
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_energy),0,1);
        E_energy_mat=dataStruct.data;

        % Import damage
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_damage),0,1);
        E_damage_mat=dataStruct.data;

        %% Verify consistency of FEBio output increments

        nOutputSteps = size(N_disp_mat,3);

        assert(size(E_stress_mat,3)==nOutputSteps,'Principal stress output increment mismatch.');

        assert(size(E_stress_y_mat,3)==nOutputSteps,'Axial stress output increment mismatch.');

        assert(size(E_stretch_y_mat,3)==nOutputSteps, 'Axial stretch output increment mismatch.');

        assert(size(E_energy_mat,3)==nOutputSteps,'Energy output increment mismatch.');

        assert(size(E_damage_mat,3)==nOutputSteps,'Damage output increment mismatch.');

        fprintf('Output increment counts are consistent: %d\n', nOutputSteps);

        %% Calculations transferred from the second code

        %% Calculations transferred from the second code

        % Mean YY component of the right stretch tensor
        stretch_sim = squeeze(mean(E_stretch_y_mat,1));
        stretch_sim = stretch_sim(:);

        % Mean axial Cauchy stress
        stress_y_sim = squeeze(mean(E_stress_y_mat,1));
        stress_y_sim = stress_y_sim(:);

        % Hydrostatic pressure calculated from principal stresses
        pressure_sim = squeeze( ...
            -1/3 .* mean(sum(E_stress_mat,2),1));

        pressure_sim = pressure_sim(:);

        %% Sum the XPLT nodal reactions over the selected grip

        Fy_signed = sum(Ry_selected_nodes,2,'omitnan');

        % Find the end of loading, approximately time = 1
        [~,iPeak] = min(abs(timeForceVec(:)-1));

        % Display tensile force as positive
        if Fy_signed(iPeak) < 0
            Fy_total = -Fy_signed;
        else
            Fy_total = Fy_signed;
        end

        fprintf('Peak total force: %.6g N\n',max(Fy_total));
        fprintf('Final loading force: %.6g N\n',Fy_total(end));


        %% Axial stress versus mean YY stretch tensor component

        cFigure; hold on;

        plot(stretch_sim,stress_y_sim,'r-','LineWidth',3);

        title(sprintf('Axial stress-stretch | %s',angLabel),'FontSize',fontSize);

        xlabel('Mean U_{yy}','FontSize',fontSize);
        ylabel('\sigma_{yy} [MPa]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);

        %% Pressure-stretch curve

        cFigure; hold on;

        plot(stretch_sim,pressure_sim,'r-','LineWidth',3);

        title(sprintf('Pressure-stretch | %s',angLabel),'FontSize',fontSize);

        xlabel('Mean U_{yy}','FontSize',fontSize);
        ylabel('Pressure [MPa]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);


        %% Time-reaction-force curve

        cFigure; hold on;

        plot(timeForceVec(:),Fy_total,'b-','LineWidth',3);

        title(sprintf('Reaction force history | %s',angLabel),'FontSize',fontSize);

        xlabel('Time','FontSize',fontSize);
        ylabel('F_y [N]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);

        %% Global stretch and force history

        w0 = max(V(:,1)) - min(V(:,1)); % Transverse
        h0 = max(V(:,2)) - min(V(:,2)); % Axial
        A0 = w0*h0;

        L0 = mean(V(bcPrescribeList,2)) - mean(V(bcFixList,2));

        assert(L0 > 0,'Invalid initial grip separation.');

        nSteps = size(V_DEF,3);

        lambda_x_vec = zeros(nSteps,1);
        lambda_y_vec = zeros(nSteps,1);
        lambda_axial_vec = zeros(nSteps,1);
        J_vec = zeros(nSteps,1);

        for i = 1:nSteps

            V_temp = V_DEF(:,:,i);

            w = max(V_temp(:,1)) - min(V_temp(:,1));
            h = max(V_temp(:,2)) - min(V_temp(:,2));

            lambda_x_vec(i) = w/w0;
            lambda_y_vec(i) = h/h0;

            L = mean(V_temp(bcPrescribeList,2)) -mean(V_temp(bcFixList,2));

            lambda_axial_vec(i) = L/L0;

            J_vec(i) = (w*h)/A0;

        end

        % Match total Y-reaction force to displacement-output times
        Fy_vec = interp1(timeForceVec(:),Fy_total(:), ...
            timeVec(:),'linear',NaN);

        assert(all(isfinite(Fy_vec)), ...
            'Reaction force and displacement times do not match.');

        fprintf('Final axial stretch: %.6f\n',lambda_axial_vec(end));

        % Energy and damage history
        nSteps = size(E_energy_mat,3);

        energy_total_vec = zeros(nSteps,1);
        energy_total_sum = zeros(nSteps,1);
        damage_vec     = zeros(nSteps,1);
        damage_max_vec = zeros(nSteps,1);


        % Elements with D >= 0.99 are considered fully damaged
        fullDamageThreshold = 0.99;

        damage_fraction_vec = zeros(nSteps,1);

        % Initial element volumes
        elementWeights = elementVolume0(:);

        if numel(elementWeights) ~= size(E_damage_mat,1)
            error(['Number of element volumes does not match ' 'the number of damage values.']);
        end

        totalVolume = sum(elementWeights,'omitnan');
        for i = 1:nSteps
            E_step = E_energy_mat(:,1,i);
            D_step = E_damage_mat(:,1,i);

            energy_total_sum(i) = sum(E_step(:).*elementWeights);

            energy_total_vec(i) = energy_total_sum(i)/totalVolume;

            damage_vec(i) = sum(D_step(:).*elementWeights)/totalVolume;
            damage_max_vec(i) = max(D_step,[],'omitnan');
            % Volume fraction occupied by damaged elements
            isFullyDamaged = D_step >= fullDamageThreshold;

            damage_fraction_vec(i) = sum(elementWeights(isFullyDamaged),'omitnan') / totalVolume;
        end

        %% Damage versus actual global axial stretch

        cFigure; hold on;

        plot(lambda_axial_vec,damage_vec,'m-','LineWidth',3);

        plot(lambda_axial_vec,damage_max_vec,'k--','LineWidth',3);

        legend({'Mean damage','Maximum element damage'}, ...
            'Location','best');

        xlabel('\lambda_y');
        ylabel('Damage');

        title(sprintf( ...
            'Damage versus axial stretch | %s',angLabel));

        grid on;
        box on;
        axis square;


        %% Reaction force versus actual global axial stretch

        cFigure; hold on;

        plot(lambda_axial_vec,Fy_vec,'b-','LineWidth',3);

        xlabel('\lambda_y');
        ylabel('Reaction force F_y [N]');

        title(sprintf('Loading response | %s',angLabel));

        grid on;
        box on;
        axis square;

        E_stress_mat_VM=sqrt(( (E_stress_mat(:,1,:)-E_stress_mat(:,2,:)).^2 + ...
            (E_stress_mat(:,2,:)-E_stress_mat(:,3,:)).^2 + ...
            (E_stress_mat(:,1,:)-E_stress_mat(:,3,:)).^2  )/2); %Von Mises stress

        %% Reference-volume-weighted p90 von Mises stress

        elementWeights = elementVolume0(:);

        assert(all(isfinite(elementWeights) & elementWeights > 0), ...
            'Invalid reference element volumes.');

        totalVolume = sum(elementWeights);

        nStepsStress = size(E_stress_mat_VM,3);

        p90_vec = zeros(nStepsStress,1);
        maxVM_vec = zeros(nStepsStress,1);

        for qt = 1:nStepsStress

            sigmaVM = E_stress_mat_VM(:,:,qt);
            sigmaVM = sigmaVM(:);

            assert(numel(sigmaVM) == numel(elementWeights) && all(isfinite(sigmaVM)),'Invalid element stress data.');

            [sigmaSorted,sortIdx] = sort(sigmaVM);

            volumeSorted = elementWeights(sortIdx);
            cumulativeVolume = cumsum(volumeSorted)/totalVolume;

            idx90 = find(cumulativeVolume >= 0.90,1,'first');

            p90_vec(qt) = sigmaSorted(idx90);
            maxVM_vec(qt) = max(sigmaVM);

        end

        cFigure; hold on;
        plot(lambda_axial_vec,p90_vec,'r-o','LineWidth',3,'MarkerFaceColor','r');
        xlabel('\lambda_y');
        ylabel('p90 von Mises stress [MPa]');
        title(sprintf('p90 stress vs axial stretch | %s',angLabel));
        axis square; grid on; box on;
        %% ADDED PLOTS

        % Effective logarithmic Poisson ratio

        nu_true = nan(size(lambda_axial_vec));

        validNu = lambda_axial_vec > 0 & lambda_x_vec > 0 & abs(log(lambda_axial_vec)) > 1e-10;

        nu_true(validNu) = -log(lambda_x_vec(validNu)) ./log(lambda_axial_vec(validNu));

        cFigure; hold on;
        plot(lambda_axial_vec,nu_true,'b-','LineWidth',5);
        xlabel('\lambda_y');
        ylabel('\nu_{true}');
        title(sprintf('Effective Poisson ratio vs axial stretch | %s',angLabel));
        axis square; grid on; box on;

        % Bounding-box area ratio

        cFigure; hold on;
        plot(lambda_axial_vec,J_vec,'k-','LineWidth',5);
        xlabel('\lambda_y');
        ylabel('A_{bbox}/A_{bbox,0}');
        title(sprintf('Bounding-box area ratio vs axial stretch | %s',angLabel));
        axis square; grid on; box on;

        % Damage contour
        CVd = faceToVertexMeasure(E,V,E_damage_mat(:,:,end));

        hf = cFigure;
        title(sprintf('Damage contour | %s',angLabel));
        hp = gpatch(F,V_DEF(:,:,end),CVd,'none',1,lineWidth1);
        hp.FaceColor = 'interp';
        axisGeom(gca,fontSize);
        colormap(parula); colorbar;
        cMax = max(E_damage_mat(:),[],'omitnan');
        if ~isfinite(cMax) || cMax <= 0
            cMax = 1;
        end
        caxis([0 cMax]);
        camlight headlight;

        % Damage animation
        hf = cFigure;
        title(sprintf('Damage animation | %s',angLabel));

        CVd = faceToVertexMeasure(E,V,E_damage_mat(:,:,end));
        hp = gpatch(F,V_DEF(:,:,end),CVd,'none',1,lineWidth1);
        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(parula); colorbar;
        cMax = max(E_damage_mat(:),[],'omitnan');

        if isempty(cMax) || ~isfinite(cMax) || cMax <= 0
            cMax = 1;
        end

        caxis([0 cMax]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct = [];
        animStruct.Time = timeVec;

        for qt = 1:size(N_disp_mat,3)
            CVd = faceToVertexMeasure(E,V,E_damage_mat(:,:,qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = {V_DEF(:,:,qt),CVd};
        end

        anim8(hf,animStruct);

        % p90 stress animation
        hf = cFigure;
        title(sprintf('p90 clipped stress animation | %s',angLabel));

        CV = faceToVertexMeasure(E,V,E_stress_mat_VM(:,:,end));
        CV = min(CV,p90_vec(end));

        hp = gpatch(F,V_DEF(:,:,end),CV,'none',1,lineWidth1);
        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(cMap); colorbar;
        cMax = max(p90_vec,[],'omitnan');
        if ~isfinite(cMax) || cMax <= 0
            cMax = 1;
        end
        caxis([0 cMax]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct = [];
        animStruct.Time = timeVec;

        for qt = 1:size(N_disp_mat,3)
            sigmaVM = E_stress_mat_VM(:,:,qt);
            CV = faceToVertexMeasure(E,V,sigmaVM);
            CV = min(CV,p90_vec(qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = {V_DEF(:,:,qt),CV};
        end

        anim8(hf,animStruct);

        %% Y-displacement animation

        hf = cFigure;
        title(sprintf('Y-displacement animation | %s',angLabel));

        CV = abs(N_disp_mat(:,2,end));
        hp = gpatch(F,V_DEF(:,:,end),CV,'none',1,lineWidth1);
        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(cMap); colorbar;

        cMax = max(abs(N_disp_mat(:,2,:)),[],'all','omitnan');

        if ~isfinite(cMax) || cMax <= 0
            cMax = 1;
        end

        caxis([0 cMax]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct = [];
        animStruct.Time = timeVec;

        for qt = 1:size(N_disp_mat,3)
            CV = abs(N_disp_mat(:,2,qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = {V_DEF(:,:,qt),CV};
        end

        anim8(hf,animStruct);

        %% Total displacement-magnitude animation

        DN_magnitude = sqrt(sum(N_disp_mat(:,:,end).^2,2));

        hf = cFigure;

        title(sprintf('Displacement magnitude | %s',angLabel), ...
            'FontSize',fontSize);

        hp = gpatch(F,V_DEF(:,:,end),DN_magnitude,'none',1,lineWidth1);

        hp.FaceColor='interp';

        axisGeom(gca,fontSize);
        colormap(cMap);
        colorbar;

        DN_all = sqrt(sum(N_disp_mat.^2,2));
        cMax = max(DN_all,[],'all','omitnan');

        if ~isfinite(cMax) || cMax <= 0
            cMax = 1;
        end

        caxis([0 cMax]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct=[];
        animStruct.Time=timeVec;

        for qt=1:size(N_disp_mat,3)

            DN_magnitude = sqrt(sum(N_disp_mat(:,:,qt).^2,2));

            animStruct.Handles{qt}=hp;
            animStruct.Props{qt}={'Vertices','CData'};
            animStruct.Set{qt} ={V_DEF(:,:,qt),DN_magnitude};
        end

        anim8(hf,animStruct);



        %% Axial Y-direction Cauchy-stress animation

        CV = faceToVertexMeasure(E,V,E_stress_y_mat(:,:,end));

        hf = cFigure;

        title(sprintf('\\sigma_{yy} animation | %s',angLabel),'FontSize',fontSize);

        hp = gpatch(F,V_DEF(:,:,end),CV,'none',1,lineWidth1);

        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(cMap);
        colorbar;

        cMin = min(E_stress_y_mat(:),[],'omitnan');
        cMax = max(E_stress_y_mat(:),[],'omitnan');

        if ~isfinite(cMin)
            cMin = 0;
        end

        if ~isfinite(cMax) || cMax <= cMin
            cMax = cMin + 1;
        end

        caxis([cMin cMax]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct = [];
        animStruct.Time = timeVec;

        for qt = 1:size(N_disp_mat,3)

            CV = faceToVertexMeasure(E,V,E_stress_y_mat(:,:,qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = {V_DEF(:,:,qt),CV};
        end

        anim8(hf,animStruct);



        %%
        % Plotting the simulated results using |anim8| to visualize and animate
        % deformations

        [CV]=faceToVertexMeasure(E,V,E_stress_mat_VM(:,:,end));

        % Create basic view and store graphics handle to initiate animation
        hf=cFigure; %Open figure  /usr/local/MATLAB/R2020a/bin/glnxa64/jcef_helper: symbol lookup error: /lib/x86_64-linux-gnu/libpango-1.0.so.0: undefined symbol: g_ptr_array_copy

        gtitle([febioFebFileNamePart,': Press play to animate']);
        title('$\sigma_{vm}$ [MPa]','Interpreter','Latex')
        hp1=gpatch(F,V_DEF(:,:,end),CV,'k',1,0.5); %Add graphics object to animate
        hp1.FaceColor='interp';

        axisGeom(gca,fontSize);
        colormap(cMap); colorbar;
        caxis([min(E_stress_mat_VM(:)) max(E_stress_mat_VM(:))]);
        axis(axisLim(V_DEF)); %Set axis limits statically
        camlight headlight;

        % Set up animation features
        animStruct.Time=timeVec; %The time vector
        for qt=1:1:size(N_disp_mat,3) %Loop over time increments

            [CV]=faceToVertexMeasure(E,V,E_stress_mat_VM(:,:,qt));

            %Set entries in animation structure
            animStruct.Handles{qt}=hp1;
            animStruct.Props{qt}={'Vertices','CData'};
            animStruct.Set{qt}={V_DEF(:,:,qt),CV};
        end
        anim8(hf,animStruct); %Initiate animation feature

        results(ia).lambda      = lambda_axial_vec;
        results(ia).force       = Fy_vec;
        results(ia).energy_mean = energy_total_vec;
        results(ia).energy_sum  = energy_total_sum;
        results(ia).damage      = damage_vec;
        results(ia).damage_max = damage_max_vec;
        results(ia).damage_fraction = damage_fraction_vec;

        results(ia).p90 = p90_vec;
        results(ia).maxVM = maxVM_vec;
        results(ia).J = J_vec;
        results(ia).nu_true = nu_true;
        results(ia).time = timeVec;
        results(ia).angle = ang;
        results(ia).direction = angLabel;

        results(ia).lambda_axial = lambda_axial_vec;
        results(ia).lambda_transverse = lambda_x_vec;
        results(ia).lambda_y_bbox = lambda_y_vec;

        results(ia).fibre_family_1 = a1_dir(1,:);
        results(ia).fibre_family_2 = a2_dir(1,:);

        save(fullfile(savePath, ...
            sprintf('%s_processed_results.mat',geometryTag)), ...
            'results','nElem','geometryTag','angles_deg', ...
            'appliedStretch','elementVolume0','numRefine', ...
            'layerThickness','c1_ini','m1_ini', ...
            'k1_ini','k2_ini','kappa_ini','gamma', ...
            'mu_matrix_ini','sigma_matrix_ini','Dmax_matrix_ini', ...
            'mu_GOH_ini','sigma_GOH_ini','Dmax_GOH_ini','-v7.3');
        gdrawnow;

    end
end

if runFEBio
    return
end

plotComparison(results,'force','Reaction Force F_y [N]','Force vs Axial Stretch (Perpendicular vs Parallel)');

plotComparison(results,'energy_sum','Total Strain Energy','Energy vs Axial Stretch (Perpendicular vs Parallel)');

plotComparison(results,'p90','p90 von Mises stress [MPa]','p90 Stress vs Axial Stretch');

plotComparison(results,'J','A_{bbox}/A_{bbox,0}','Bounding-box Area Ratio vs Axial Stretch');

plotComparison(results,'nu_true','Effective Logarithmic Poisson Ratio','Poisson Ratio vs Axial Stretch');

plotComparison(results,'damage','Volume-weighted Mean Damage','Damage vs Axial Stretch');

plotComparison(results,'maxVM','Maximum von Mises Stress [MPa]','Maximum Stress vs Axial Stretch');


function plotComparison(results, fieldName, yLabelText, titleText)

cFigure; hold on;

lambda1 = results(1).lambda(:);
data1   = results(1).(fieldName);
data1   = data1(:);

lambda2 = results(2).lambda(:);
data2   = results(2).(fieldName);
data2   = data2(:);

h1 = plot(lambda1,data1,'-','Color',[0.85 0.15 0.15],'LineWidth',5);

h2 = plot(lambda2,data2,'-','Color',[0.15 0.35 0.85],'LineWidth',5);

xlabel('\lambda (Axial Stretch)','Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

ylabel(yLabelText,'Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

title(titleText,'Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

legend([h1 h2], {results(1).direction,results(2).direction},'FontSize',14,'Location','best');

set(gca, 'FontSize', 16, 'FontWeight', 'bold');

lambdaAll = [];

for k = 1:numel(results)
    lambdaAll = [lambdaAll; results(k).lambda(:)];
end

lambdaAll = lambdaAll(isfinite(lambdaAll));

if ~isempty(lambdaAll) && max(lambdaAll) > 1
    xlim([1 max(lambdaAll)]);
else
    xlim('auto');
    warning('No valid lambda data found. Check whether the FEBio runs completed successfully.');
end

axis square;
box on;
grid on;

end

% DEMO_febio_0090_expanding_lattice_01

%%
clear; close all; clc;

%% Plot settings
fontSize=20;
faceAlpha1=0.8; %transparency
markerSize=40; %For plotted points
markerSize2=10; %For nodes on patches
lineWidth1=1; %For meshes
lineWidth2=2; %For boundary edges
cMap=spectral(250); %colormap

%%

% Geometry parameters
length_cut = 26;
length_spacing = 3;
num_repeat_x = 14;
num_repeat_y = 2;

num_nodes_x = 1+(length_spacing+1)*(num_repeat_x+1);
num_nodes_y = num_repeat_y*length_cut + length_spacing*(num_repeat_y+1);

plateEl = [num_nodes_x-1,num_nodes_y-1];
plateDim = plateEl;

layerThickness = 3;
elementType = 'hex8';%'quad4';
numRefine = 2;

appliedStretch = 1.4;        % 40% engineering strain
% sampleWidth = 60;             % mm, loading direction
% displacementMagnitude = sampleWidth*(appliedStretch-1);  % 18 mm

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



LangerAngle_perp = 0/180*pi; % Angle of Langer line with loading direction
LangerAngle_para = 90/180*pi; % Angle of Langer line with loading direction
angleSelection=1;%1 perpendicular to LL and 2 parallel
LangerAngles = [LangerAngle_perp, LangerAngle_para];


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
baseSavePath = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'results','mesh-models','damage','zimmer_stretch_1p4');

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

p = length_spacing+2:length_cut-2+length_spacing+1;
i1 = [];

for i_s = 1:1:num_repeat_y+1

    ii = p + ((i_s-1)*(length_spacing+length_cut));

    if all(ii > 1 & ii < num_nodes_y)

        i_add = ii;

        i_split_add = [i_add(1)-1 i_add(end)+1];
        i_split1 = [i_split1 i_split_add(i_split_add>0 & i_split_add<num_nodes_y)];

        i1 = [i1 i_add];

    end

end

p = length_spacing+2-s:length_cut-2+length_spacing+1-s;
i2 = [];

for i_s = 1:1:num_repeat_y+1

    ii = p + ((i_s-1)*(length_spacing+length_cut));

    if all(ii > 1 & ii < num_nodes_y)

        i_add = ii;

        i_split_add = [i_add(1)-1 i_add(end)+1];
        i_split2 = [i_split2 i_split_add(i_split_add>0 & i_split_add<num_nodes_y)];

        i2 = [i2 i_add];

    end

end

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

        sampleWidth = max(V(:,1))-min(V(:,1));
        displacementMagnitude = sampleWidth*(appliedStretch-1);

        % Check initial hexahedral elements
        [elementVolume0,elementValid0] = hexVol(E,V);

        fprintf('Invalid initial elements: %d\n',sum(~elementValid0));
        fprintf('Minimum initial element volume: %.6g\n',min(elementVolume0));

        if any(~elementValid0)
            error('The initial mesh contains inverted or invalid hex elements.');
        end

        % Full left and right boundary surfaces through the thickness
        bcFixList       = find(V(:,1) < min(V(:,1)) + searchtol);
        bcPrescribeList = find(V(:,1) > max(V(:,1)) - searchtol);

        % One node only, to prevent free rigid-body motion in y
        [~,indPin] = min(sum((V(bcFixList,:) - mean(V(bcFixList,:),1)).^2,2));
        bcPinList = bcFixList(indPin);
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

hl(1)=plotV(V(bcFixList,:),'r.','MarkerSize',markerSize);
hl(2)=plotV(V(bcPrescribeList,:),'g.','MarkerSize',markerSize);

axisGeom(gca,fontSize);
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

    if ang == 0
        % mu_ini_local    = mu_para_ini;
        % sigma_ini_local = sigma_para_ini;
        % Dmax_ini_local  = Dmax_para_ini;
        angLabel        = 'Parallel';
    elseif ang == 90
        % mu_ini_local    = mu_perp_ini;
        % sigma_ini_local = sigma_perp_ini;
        % Dmax_ini_local  = Dmax_perp_ini;
        angLabel        = 'Perpendicular';
    else
        error('Only 0 and 90 degrees are supported.');
    end


    % Define fiber direction by rotating vector [1 0 0] around z-axis
    R = euler2DCM([0,0,-ang*pi/180]);

    e1 = (R*[1 0 0]')';
    e2 = (R*[0 1 0]')';

    e1_dir = repmat(e1,nElem,1);
    e2_dir = repmat(e2,nElem,1);
    e3_dir = cross(e1_dir,e2_dir,2);

    % Plot material directions
    VE = patchCentre(E, V);  % Make sure VE is defined

    cFigure; hold on;
    title(sprintf('Fiber direction = %d°', ang), 'FontSize', 20);
    gpatch(F, V, 'kw', 'none', 0.25);
    quiverVec(VE, e1_dir, 1, 'r');
    quiverVec(VE, e2_dir, 0.5, 'g');
    quiverVec(VE, e3_dir, 0.5, 'b');
    axisGeom(gca, fontSize);
    camlight headlight;
    drawnow;

    %%
    % Visualizing material directions

    [VE]=patchCentre(E,V);

    hf=cFigure; hold on;
    title(sprintf('Material directions  |  Fiber Direction = %s', angLabel), 'FontSize', fontSize);

    gpatch(F,V,'kw','none',0.25);
    hf(1)=quiverVec(VE,e1_dir,1,'r');
    hf(2)=quiverVec(VE,e2_dir,0.5,'g');
    hf(3)=quiverVec(VE,e3_dir,0.5,'b');
    legend(hf,{'e1-direction','e2-direction','e3-direction'});
    axisGeom(gca,fontSize);
    camlight headlight;


    legend(hf,{'e1-direction (fiber)','e2-direction','e3-direction'});
    axisGeom(gca,fontSize);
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


    %% Constituent 2: damaged HGO fibre family at +gamma

    febio_spec.Material.material{1}.solid{2}.ATTR.type = 'elastic damage';
    febio_spec.Material.material{1}.solid{2}.elastic.ATTR.type = 'HGO unconstrained';
    febio_spec.Material.material{1}.solid{2}.elastic.c = cGOH_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.k1 = k1_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.k2 = k2_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.kappa = kappa_ini;
    febio_spec.Material.material{1}.solid{2}.elastic.gamma = +gamma;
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
    %% Boundary conditions retained from the FIRST code

    % Right side: keep z fixed, allow y contraction
    febio_spec.Boundary.bc{1}.ATTR.name = 'zero_displacement_z_right';
    febio_spec.Boundary.bc{1}.ATTR.type = 'zero displacement';

    febio_spec.Boundary.bc{1}.ATTR.node_set = nodeSetName1;

    febio_spec.Boundary.bc{1}.x_dof = 0;
    febio_spec.Boundary.bc{1}.y_dof = 0;
    febio_spec.Boundary.bc{1}.z_dof = 1;


    % Left side: fix x and z, allow y contraction
    febio_spec.Boundary.bc{2}.ATTR.name = 'zero_displacement_xz_left';
    febio_spec.Boundary.bc{2}.ATTR.type = 'zero displacement';

    febio_spec.Boundary.bc{2}.ATTR.node_set = nodeSetName2;

    febio_spec.Boundary.bc{2}.x_dof = 1;
    febio_spec.Boundary.bc{2}.y_dof = 0;
    febio_spec.Boundary.bc{2}.z_dof = 1;


    % One left-side node: fix y to prevent rigid-body drift
    febio_spec.Boundary.bc{3}.ATTR.name = 'zero_displacement_y_pin';
    febio_spec.Boundary.bc{3}.ATTR.type = 'zero displacement';
    febio_spec.Boundary.bc{3}.ATTR.node_set = nodeSetName3;

    febio_spec.Boundary.bc{3}.x_dof = 0;
    febio_spec.Boundary.bc{3}.y_dof = 1;
    febio_spec.Boundary.bc{3}.z_dof = 0;


    %% STEP 1: original loading from the FIRST code

    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.name = 'prescribed_displacement_x_right';
    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.type = 'prescribed displacement';
    febio_spec.Step.step{1}.Boundary.bc{1}.ATTR.node_set = nodeSetName1;
    febio_spec.Step.step{1}.Boundary.bc{1}.dof = 'x';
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
    febioLogFileName_stress_x = ...
        [logNamePrefix, '_stress_x_out.txt'];

    febioLogFileName_stretch_x = ...
        [logNamePrefix, '_stretch_x_out.txt'];

    febio_spec.Output.logfile.ATTR.file=febioLogFileName;
    febio_spec.Output.logfile.node_data{1}.ATTR.file=febioLogFileName_disp;
    febio_spec.Output.logfile.node_data{1}.ATTR.data='ux;uy;uz';
    febio_spec.Output.logfile.node_data{1}.ATTR.delim=',';

    febio_spec.Output.logfile.node_data{2}.ATTR.file = ...
        febioLogFileName_force;

    febio_spec.Output.logfile.node_data{2}.ATTR.data = ...
        'Rx;Ry;Rz';

    febio_spec.Output.logfile.node_data{2}.ATTR.delim=',';

    % Export reactions from the left x-fixed boundary
    % This boundary remains constrained during loading and unloading
    febio_spec.Output.logfile.node_data{2}.VAL = ...
        mrow(bcPrescribeList);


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

    % Axial Cauchy stress in the x-direction
    febio_spec.Output.logfile.element_data{4}.ATTR.file = febioLogFileName_stress_x;
    febio_spec.Output.logfile.element_data{4}.ATTR.data = 'sx';
    febio_spec.Output.logfile.element_data{4}.ATTR.delim = ',';

    % Axial stretch in the x-direction
    febio_spec.Output.logfile.element_data{5}.ATTR.file = febioLogFileName_stretch_x;
    febio_spec.Output.logfile.element_data{5}.ATTR.data ='Ux';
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

        if exist(fullfile(savePath,febioLogFileName_stress_x),'file')
            delete(fullfile(savePath,febioLogFileName_stress_x));
        end

        if exist(fullfile(savePath,febioLogFileName_stretch_x),'file')
            delete(fullfile(savePath,febioLogFileName_stretch_x));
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

        fprintf('Export Rx from XPLT as:\n%s\n', ...
            fullfile(savePath,sprintf('ang_%03d_Rx_xplt.csv',ang)));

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
        dataStruct = importFEBio_logfile( ...
            fullfile(savePath,febioLogFileName_stress_x),0,1);

        E_stress_x_mat = dataStruct.data;

        % Import axial stretch
        dataStruct = importFEBio_logfile( ...
            fullfile(savePath,febioLogFileName_stretch_x),0,1);

        E_stretch_x_mat = dataStruct.data;

        %% Import reaction forces exported from the XPLT file

        forceExportFile = fullfile( ...
            savePath,sprintf('ang_%03d_Rx_xplt.csv',ang));

        if ~isfile(forceExportFile)
            error('Cannot find force file: %s',forceExportFile);
        end

        % FEBio Studio export has two header lines
        forceExport = readmatrix( ...
            forceExportFile, ...
            'FileType','text', ...
            'NumHeaderLines',2);

        % Remove completely empty rows and columns
        forceExport = forceExport( ...
            ~all(isnan(forceExport),2),:);

        forceExport = forceExport(:, ...
            ~all(isnan(forceExport),1));

        if size(forceExport,2) < 2
            error('The exported force file was not imported correctly.');
        end

        % Column 1 is time
        timeForceVec = forceExport(:,1);

        % Remaining columns are nodal x-reaction forces
        Rx_selected_nodes = forceExport(:,2:end);

        fprintf('Imported time points: %d\n',numel(timeForceVec));
        fprintf('Imported nodal force curves: %d\n', ...
            size(Rx_selected_nodes,2));


        % Import strain energy density
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_energy),0,1);
        E_energy_mat=dataStruct.data;

        % Import damage
        dataStruct=importFEBio_logfile(fullfile(savePath,febioLogFileName_damage),0,1);
        E_damage_mat=dataStruct.data;

        %% Calculations transferred from the second code

        % Mean axial stretch
        stretch_sim = squeeze(mean(E_stretch_x_mat,1));
        stretch_sim = stretch_sim(:);

        % Mean axial Cauchy stress
        stress_x_sim = squeeze(mean(E_stress_x_mat,1));
        stress_x_sim = stress_x_sim(:);

        % Hydrostatic pressure calculated from principal stresses
        pressure_sim = squeeze( ...
            -1/3 .* mean(sum(E_stress_mat,2),1));

        pressure_sim = pressure_sim(:);

        %% Sum the XPLT nodal reactions over the selected grip

        Fx_signed = sum(Rx_selected_nodes,2,'omitnan');

        % Find the end of loading, approximately time = 1
        [~,iPeak] = min(abs(timeForceVec(:)-1));

        % Display tensile force as positive
        if Fx_signed(iPeak) < 0
            Fx_total = -Fx_signed;
        else
            Fx_total = Fx_signed;
        end

        fprintf('Peak total force: %.6g N\n',max(Fx_total));
        fprintf('Final loading force: %.6g N\n',Fx_total(end));


        %% Axial stress-stretch curve

        cFigure; hold on;

        plot(stretch_sim,stress_x_sim, ...
            'r-','LineWidth',3);

        title(sprintf( ...
            'Axial stress-stretch | %s',angLabel), ...
            'FontSize',fontSize);

        xlabel('\lambda_x','FontSize',fontSize);
        ylabel('\sigma_{xx} [MPa]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);


        %% Pressure-stretch curve

        cFigure; hold on;

        plot(stretch_sim,pressure_sim, ...
            'r-','LineWidth',3);

        title(sprintf( ...
            'Pressure-stretch | %s',angLabel), ...
            'FontSize',fontSize);

        xlabel('\lambda_x','FontSize',fontSize);
        ylabel('Pressure [MPa]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);


        %% Time-reaction-force curve

        cFigure; hold on;

        plot(timeForceVec(:),Fx_total, ...
            'b-','LineWidth',3);

        title(sprintf( ...
            'Reaction force history | %s',angLabel), ...
            'FontSize',fontSize);

        xlabel('Time','FontSize',fontSize);
        ylabel('F_x [N]','FontSize',fontSize);

        grid on;
        box on;
        axis square;
        set(gca,'FontSize',fontSize);

        % Stretch and force history
        w0 = max(V(:,1)) - min(V(:,1));   % loading direction
        h0 = max(V(:,2)) - min(V(:,2));
        A0 = w0*h0;

        nSteps = size(V_DEF,3);
        lambda_x_vec = zeros(nSteps,1);
        lambda_y_vec = zeros(nSteps,1);
        J_vec        = zeros(nSteps,1);
        Fx_vec       = zeros(nSteps,1);

        for i = 1:nSteps
            V_temp = V_DEF(:,:,i);

            w = max(V_temp(:,1)) - min(V_temp(:,1));
            h = max(V_temp(:,2)) - min(V_temp(:,2));
            A = w*h;

            lambda_x_vec(i) = w/w0;
            lambda_y_vec(i) = h/h0;
            J_vec(i) = A/A0;

            % Fx_vec(i) = sum(N_force_mat(:,1,i)); % x-direction loading
        end

        % Match total force values to the displacement-output times
        Fx_vec = interp1( ...
            timeForceVec(:),Fx_total,timeVec(:), ...
            'linear','extrap');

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
            error(['Number of element volumes does not match ' ...
                'the number of damage values.']);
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

            damage_fraction_vec(i) = ...
                sum(elementWeights(isFullyDamaged),'omitnan') / totalVolume;
        end

        %% Damage versus actual global stretch

        cFigure; hold on;

        plot(lambda_x_vec,damage_vec, ...
            'm-','LineWidth',3);

        plot(lambda_x_vec,damage_max_vec, ...
            'k--','LineWidth',3);

        legend({'Mean damage','Maximum element damage'}, ...
            'Location','best');

        xlabel('\lambda_x');
        ylabel('Mean damage');

        title(sprintf( ...
            'Damage versus stretch | %s',angLabel));

        grid on;
        box on;
        axis square;


        %% Reaction force versus actual global stretch

        cFigure; hold on;

        plot(lambda_x_vec,Fx_vec,'b-','LineWidth',3);

        xlabel('\lambda_x');
        ylabel('Reaction force F_x [N]');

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

            assert(numel(sigmaVM) == numel(elementWeights) ...
                && all(isfinite(sigmaVM)), ...
                'Invalid element stress data.');

            [sigmaSorted,sortIdx] = sort(sigmaVM);

            volumeSorted = elementWeights(sortIdx);
            cumulativeVolume = cumsum(volumeSorted)/totalVolume;

            idx90 = find(cumulativeVolume >= 0.90,1,'first');

            p90_vec(qt) = sigmaSorted(idx90);
            maxVM_vec(qt) = max(sigmaVM);

        end

        cFigure; hold on;
        plot(lambda_x_vec,p90_vec,'r-o','LineWidth',3,'MarkerFaceColor','r');
        xlabel('\lambda_x');
        ylabel('p90 stress');
        title(sprintf('p90 stress vs stretch | %s',angLabel));
        axis square; grid on; box on;
        %% ADDED PLOTS

        % Poisson ratio
        nu_true = nan(size(lambda_x_vec));

        validNu = abs(log(lambda_x_vec)) > 1e-10;

        nu_true(validNu) = ...
            -log(lambda_y_vec(validNu)) ./ ...
            log(lambda_x_vec(validNu));

        cFigure; hold on;
        plot(lambda_x_vec,nu_true,'b-','LineWidth',5);
        xlabel('\lambda_x');
        ylabel('\nu_{true}');
        title(sprintf('Poisson ratio vs stretch | %s',angLabel));
        axis square; grid on; box on;

        % Area ratio
        cFigure; hold on;
        plot(lambda_x_vec,J_vec,'k-','LineWidth',5);
        xlabel('\lambda_x');
        ylabel('J');
        title(sprintf('Area ratio vs stretch | %s',angLabel));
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

        % % p90 stress plot
        % p90_vec = zeros(size(N_disp_mat,3),1);
        %
        % for qt = 1:size(N_disp_mat,3)
        %     sigmaVM = E_stress_mat_VM(:,:,qt);
        %     p90_vec(qt) = prctile(sigmaVM(:),90);
        % end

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

        % x-displacement animation
        hf = cFigure;
        title(sprintf('x-displacement animation | %s',angLabel));

        CV = abs(N_disp_mat(:,1,end));
        hp = gpatch(F,V_DEF(:,:,end),CV,'none',1,lineWidth1);
        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(cMap); colorbar;
        caxis([0 max(abs(N_disp_mat(:,1,:)),[],'all')]);
        axis(axisLim(V_DEF));
        camlight headlight;

        animStruct = [];
        animStruct.Time = timeVec;

        for qt = 1:size(N_disp_mat,3)
            CV = abs(N_disp_mat(:,1,qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = {V_DEF(:,:,qt),CV};
        end

        anim8(hf,animStruct);

        %% Total displacement-magnitude animation

        DN_magnitude = sqrt( ...
            sum(N_disp_mat(:,:,end).^2,2));

        hf = cFigure;

        title(sprintf( ...
            'Displacement magnitude | %s',angLabel), ...
            'FontSize',fontSize);

        hp = gpatch( ...
            F,V_DEF(:,:,end),DN_magnitude, ...
            'none',1,lineWidth1);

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

            DN_magnitude = sqrt( ...
                sum(N_disp_mat(:,:,qt).^2,2));

            animStruct.Handles{qt}=hp;
            animStruct.Props{qt}={'Vertices','CData'};
            animStruct.Set{qt} = ...
                {V_DEF(:,:,qt),DN_magnitude};
        end

        anim8(hf,animStruct);



        %% Axial Cauchy-stress animation

        CV = faceToVertexMeasure( ...
            E,V,E_stress_x_mat(:,:,end));

        hf = cFigure;

        title(sprintf( ...
            '\\sigma_{xx} animation | %s',angLabel), ...
            'FontSize',fontSize);

        hp = gpatch( ...
            F,V_DEF(:,:,end),CV, ...
            'none',1,lineWidth1);

        hp.FaceColor = 'interp';

        axisGeom(gca,fontSize);
        colormap(cMap);
        colorbar;

        cMin = min(E_stress_x_mat(:),[],'omitnan');
        cMax = max(E_stress_x_mat(:),[],'omitnan');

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

            CV = faceToVertexMeasure( ...
                E,V,E_stress_x_mat(:,:,qt));

            animStruct.Handles{qt} = hp;
            animStruct.Props{qt} = {'Vertices','CData'};
            animStruct.Set{qt} = ...
                {V_DEF(:,:,qt),CV};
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

        results(ia).lambda      = lambda_x_vec;
        results(ia).force       = Fx_vec;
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

plotComparison(results, 'force', ...
    'Reaction Force F_x', ...
    'Force vs Axial Stretch (Perpendicular vs Parallel)');

plotComparison(results, 'energy_sum', ...
    'Total Strain Energy', ...
    'Energy vs Axial Stretch (Perpendicular vs Parallel)');


plotComparison(results,'p90', ...
    'p90 von Mises stress [MPa]', ...
    'p90 Stress vs Axial Stretch');

plotComparison(results,'J', ...
    'Area Ratio J', ...
    'Area Ratio vs Axial Stretch');

plotComparison(results,'nu_true', ...
    'True Poisson Ratio', ...
    'Poisson Ratio vs Axial Stretch');

plotComparison(results,'damage', ...
    'Volume-weighted Mean Damage', ...
    'Damage vs Axial Stretch');

plotComparison(results,'maxVM', ...
    'Maximum von Mises Stress [MPa]', ...
    'Maximum Stress vs Axial Stretch');


function plotComparison(results, fieldName, yLabelText, titleText)

cFigure; hold on;

lambda1 = results(1).lambda(:);
data1   = results(1).(fieldName);
data1   = data1(:);

lambda2 = results(2).lambda(:);
data2   = results(2).(fieldName);
data2   = data2(:);

h1 = plot(lambda1,data1, ...
    '-','Color',[0.85 0.15 0.15],'LineWidth',5);

h2 = plot(lambda2,data2, ...
    '-','Color',[0.15 0.35 0.85],'LineWidth',5);

xlabel('\lambda (Axial Stretch)', ...
    'Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

ylabel(yLabelText, ...
    'Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

title(titleText, ...
    'Interpreter', 'tex', 'FontSize', 20, 'FontWeight', 'bold');

legend([h1 h2], ...
    {'Parallel','Perpendicular'}, ...
    'FontSize',14, ...
    'Location','best');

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
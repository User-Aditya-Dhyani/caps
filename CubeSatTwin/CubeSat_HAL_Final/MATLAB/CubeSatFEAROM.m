%% CUBESAT FEA + ROM | MATLAB R2021a or later + PDE Toolbox
% Save as CubeSatFEAROM.m, place the solid STL in the same folder, run.
% All physics is SI. CSV geometry is in m; displayed geometry is in mm.
% DOF order: ux1,uy1,uz1,ux2,uy2,uz2,...
% Strain: exx,eyy,ezz,gxy,gyz,gxz (engineering shear).
% Stress: sxx,syy,szz,txy,tyz,txz. Element IDs are 1-based.
clear; clc; close all;
cd(fileparts(mfilename('fullpath')));

%% 1. EDIT CONFIGURATION
cfg.stl = 'CubeSat.stl';
cfg.scale = 1e-3;                 % STL in mm: 1e-3; STL in m: 1
cfg.axisOrder = [3 1 2];          % CAD axes mapped to analysis X,Y,Z; Z = height
materialDB=jsondecode(fileread('ABS_material.json'));
materialInput=materialDB.(materialDB.active);
settings=jsondecode(fileread('settings.json'));
cfg.materialName='ABS';
cfg.materialSource=materialInput.source;
cfg.poissonSource=materialInput.source;
cfg.E=materialInput.E_Pa;
cfg.nu=materialInput.nu;
cfg.rho=materialInput.rho_kg_m3;
cfg.yieldStrengthPa=materialInput.yield_reference_Pa;
cfg.materialProfile=materialDB.active;
cfg.materialConfirmed=materialInput.confirmed;
cfg.hmaxMM = settings.mesh_mm;                   % target linear tetrahedron size
cfg.hminMM = 0.5;
cfg.baseFaceIDs = [];             % empty = planar bottom end; or CAD face IDs
cfg.loadFaceIDs = [];             % empty = planar top end; or CAD face IDs
cfg.endToleranceMM = 0.05;
cfg.referenceForceN = 10;
cfg.modeCount = 40;               % FOM eigenpairs available for ROM sweep
cfg.romModes = 20;
cfg.enrichStatic = true;          % append up to 3 static residual/Ritz vectors
cfg.dampingRatio = settings.damping_ratio;          % assumed Rayleigh fit at two frequencies
cfg.freqHz = (1:40)';
cfg.frfInput = 1;                 % 1=X bend, 2=Y bend, 3=Z compression
cfg.runFullFRF = false;            % set false for quick initial run
cfg.gaugeCentersMM = [];          % rows [x y z] in analysis coordinates, see setup plot
cfg.gaugeDirections = [];         % rows [dx dy dz]; empty = Z for all
cfg.gaugeLengthMM = 3;             % illustrative; use actual active grid length
cfg.gaugeSamples = 7;
cfg.gaugeMaxDistanceMM = 1;       % warning for inaccurate gauge placement
cfg.previewOnly = false;
cfg.makePlots = true;
cfg.writeCSV = false;
cfg.outputDir = 'StructuralResults';
fprintf('Material: %s, E=%.0f MPa, nu=%.3f, rho=%.0f kg/m^3\n',cfg.materialName,cfg.E/1e6,cfg.nu,cfg.rho);
if ~cfg.materialConfirmed, warning('Material profile is provisional: %s',cfg.materialSource); end

assert(cfg.scale>0 && cfg.E>0 && cfg.rho>0 && cfg.nu>-1 && cfg.nu<0.5);
assert(isequal(sort(cfg.axisOrder),[1 2 3]));
assert(cfg.hmaxMM>=cfg.hminMM && cfg.hminMM>0 && cfg.referenceForceN>0);
assert(cfg.romModes>=1 && cfg.modeCount>=2 && cfg.dampingRatio>0);
assert(all(cfg.freqHz>=0) && ismember(cfg.frfInput,1:3));
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end
out = cfg.outputDir;
if ~isfile(cfg.stl)
    [f,p] = uigetfile({'*.stl','STL geometry'},'Select the watertight CubeSat STL');
    if isequal(f,0), error('No STL selected. Set cfg.stl and run again.'); end
    cfg.stl = fullfile(p,f);
end

%% 2. GEOMETRY AND MESH (PDE Toolbox used only for solid meshing)
tic;
model = createpde;
importGeometry(model,cfg.stl);
if cfg.makePlots || cfg.previewOnly
    figure('Name','CAD face IDs');
    pdegplot(model,'FaceLabels','on','FaceAlpha',0.25); axis equal; view(35,25);
    title('CAD face IDs (native STL coordinates)');
    saveas(gcf,fullfile(out,'01_CAD_face_IDs.png'));
end
mesh = generateMesh(model,'Hmax',cfg.hmaxMM*1e-3/cfg.scale, ...
    'Hmin',cfg.hminMM*1e-3/cfg.scale,'GeometricOrder','linear');
raw = mesh.Nodes';
raw = raw(:,cfg.axisOrder);
originNative = min(raw,[],1);
P = (raw-originNative)*cfg.scale;
T = mesh.Elements';
assert(size(T,2)==4,'Expected a 3-D solid mesh with four-node tetrahedra.');
n = size(P,1); ne = size(T,1); nd = 3*n;
span = max(P,[],1)-min(P,[],1);
assert(all(span>0),'Geometry must have nonzero X, Y and Z extent.');
meshSeconds = toc;
fprintf('Mesh: %d nodes, %d elements, %d DOFs\n',n,ne,nd);
fprintf('Dimensions (mm): %.3f x %.3f x %.3f\n',span*1000);
assert(all(abs(span*1000-[100 100 210])<0.1),'Geometry dimensions differ from supplied Creo STL. Check scale and axisOrder.');
if max(span)>0.5 || max(span)<0.05, warning('Unexpected model scale. Check cfg.scale.'); end
[F,owner] = boundaryFaces(T,P);
A = P(F(:,1),:); B = P(F(:,2),:); C = P(F(:,3),:);
normals = cross(B-A,C-A,2);
faceArea = sqrt(sum(normals.^2,2))/2;
faceNormal = normals./(2*faceArea);
faceCenter = (A+B+C)/3;
assert(all(faceArea>0),'Degenerate boundary triangle.');

%% 3. CONSTRAINTS AND UNIT FORCE PATTERNS
zface = reshape(P(F(:),3),size(F));
tol = cfg.endToleranceMM*1e-3;
if isempty(cfg.baseFaceIDs)
    baseMask = all(abs(zface-min(P(:,3)))<=tol,2);
    baseNodes = unique(F(baseMask,:));
else
    baseNodes = unique(findNodes(mesh,'region','Face',cfg.baseFaceIDs));
end
if isempty(cfg.loadFaceIDs)
    loadMask = all(abs(zface-max(P(:,3)))<=tol,2);
else
    loadFaceNodes = findNodes(mesh,'region','Face',cfg.loadFaceIDs);
    loadMask = all(ismember(F,loadFaceNodes),2);
end
assert(numel(baseNodes)>=3 && any(loadMask),'No valid base/load patch. Set CAD face IDs.');
assert(isempty(intersect(baseNodes,unique(F(loadMask,:)))), ...
    'Fixed and loaded patches overlap. Check face IDs.');
fixed = sort(reshape(dofs(baseNodes),[],1));
free = setdiff((1:nd)',fixed);
loadNodes = unique(F(loadMask,:));
assert(all(abs(P(baseNodes,3))<=tol),'Base is not at Z=0.');
assert(all(abs(P(loadNodes,3)-span(3))<=tol),'Load patch is not at Z=210 mm.');
% Consistent surface traction: each triangle contributes area/3 per node.
weights = accumarray(reshape(F(loadMask,:),[],1), ...
    repmat(faceArea(loadMask)/3,3,1),[n 1]);
weights = weights/sum(weights);
L = sparse(nd,3);                 % 1 N total per column
L(1:3:end,1) = weights;
L(2:3:end,2) = weights;
L(3:3:end,3) = -weights;
caseNames = {'BendX';'BendY';'CompressionZ'};
assert(all(abs(full(sum(L,1))-[1 1 -1])<1e-10));

%% 4. VIRTUAL STRAIN GAUGES (surface owner tetrahedra)
if isempty(cfg.gaugeCentersMM)
    % Demonstration positions near the four lower rail corners.
    target = [0 0;span(1) 0;span(1) span(2);0 span(2)];
    target = [target,repmat(0.25*span(3),4,1)];
    side = find(abs(faceNormal(:,3))<0.35);
    assert(~isempty(side),'No vertical side faces found. Enter gauge centers manually.');
    gaugeCenters = zeros(4,3);
    for j=1:4
        [~,i] = min(sum((faceCenter(side,:)-target(j,:)).^2,2));
        gaugeCenters(j,:) = faceCenter(side(i),:);
    end
    warning('Automatic gauge locations are illustrative. Replace with physical gauge coordinates.');
else
    gaugeCenters = cfg.gaugeCentersMM*1e-3;
end
ng = size(gaugeCenters,1);
assert(size(gaugeCenters,2)==3 && ng>=1);
if isempty(cfg.gaugeDirections), gaugeDir = repmat([0 0 1],ng,1);
else, gaugeDir = cfg.gaugeDirections; end
assert(isequal(size(gaugeDir),[ng 3]) && all(vecnorm(gaugeDir,2,2)>0));
gaugeDir = gaugeDir./vecnorm(gaugeDir,2,2);
assert(cfg.gaugeSamples>=2 && cfg.gaugeSamples==round(cfg.gaugeSamples));
if isscalar(cfg.gaugeLengthMM), gaugeLengths = repmat(cfg.gaugeLengthMM,ng,1);
else, gaugeLengths = cfg.gaugeLengthMM(:); end
assert(numel(gaugeLengths)==ng && all(gaugeLengths>0));
gaugeIDs = arrayfun(@(i)sprintf('SG%d',i),(1:ng)','UniformOutput',false);
if cfg.makePlots || cfg.previewOnly
    figure('Name','Mesh, constraints and gauges');
    patch('Faces',F,'Vertices',P*1000,'FaceColor',[.8 .85 .9], ...
        'FaceAlpha',.2,'EdgeColor',[.65 .65 .65]); hold on;
    scatter3(P(baseNodes,1)*1000,P(baseNodes,2)*1000,P(baseNodes,3)*1000,12,'b','filled');
    scatter3(P(loadNodes,1)*1000,P(loadNodes,2)*1000,P(loadNodes,3)*1000,12,'r','filled');
    scatter3(gaugeCenters(:,1)*1000,gaugeCenters(:,2)*1000,gaugeCenters(:,3)*1000,65,'k','filled');
    text(gaugeCenters(:,1)*1000,gaugeCenters(:,2)*1000,gaugeCenters(:,3)*1000,gaugeIDs);
    for j=1:ng
        g = gaugeCenters(j,:)*1000 + [-.5;.5]*gaugeLengths(j)*gaugeDir(j,:);
        plot3(g(:,1),g(:,2),g(:,3),'k-','LineWidth',2);
    end
    axis equal; grid on; view(35,25); xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
    title('Blue=fixed, red=loaded, black=virtual strain gauges');
    saveas(gcf,fullfile(out,'02_mesh_setup.png'));
end
if cfg.previewOnly, fprintf('Preview complete. Correct face IDs/gauges and rerun.\n'); return; end

%% 5. ASSEMBLE FULL-ORDER STIFFNESS, MASS AND STRAIN OPERATORS
% Tet4 is a constant-strain solid element; refine the mesh for bending.
% Isotropic, small-displacement, linear elastic constitutive matrix.
tic;
G = cfg.E/(2*(1+cfg.nu));
lam = cfg.E*cfg.nu/((1+cfg.nu)*(1-2*cfg.nu));
D = zeros(6); D(1:3,1:3) = lam; D(1:3,1:3) = D(1:3,1:3)+2*G*eye(3);
D(4:6,4:6) = G*eye(3);
[K,M,S,vol,quality] = assembleTet(P,T,D,cfg.rho);
assemblySeconds = toc;
Kf = K(free,free); Mf = M(free,free); Lf = L(free,:);
Sf = S(:,free);
% Numerical sanity checks on the actual mesh (affine displacement patch test).
% u=[2*x+3*y,4*y+5*z,6*z+7*x]*1e-4; exact engineering strains below.
affineU = 1e-4*[2*P(:,1)+3*P(:,2),4*P(:,2)+5*P(:,3),6*P(:,3)+7*P(:,1)];
exactStrain = repmat(1e-4*[2;4;6;3;5;7],ne,1);
patchError = norm(S*reshape(affineU',[],1)-exactStrain)/norm(exactStrain);
unitTranslation = repmat([1;0;0],n,1);
massError = abs(unitTranslation'*M*unitTranslation-cfg.rho*sum(vol))/(cfg.rho*sum(vol));
assert(patchError<1e-8 && massError<1e-8,'FE assembly consistency test failed.');
fprintf('Affine strain patch test residual %.3g; mass residual %.3g\n',patchError,massError);
% Cholesky failure detects missing constraints, disconnected bodies, etc.
try
    kSolver = decomposition(Kf,'chol');
catch ME
    error('Stiffness not SPD. Check solid connectivity and supports: %s',ME.message);
end
fprintf('Solid volume = %.3f cm^3; model mass = %.3f g\n',sum(vol)*1e6,cfg.rho*sum(vol)*1000);
fprintf('Minimum tetra quality = %.4g (1=regular, 0=degenerate)\n',min(quality));
if min(quality)<0.03, warning('Very poor tetrahedron quality. Inspect mesh.'); end

% H maps displacement (m) to directional gauge strain (dimensionless).
% Gauge averages use trapezoidal samples across the active grid length.
H = sparse(ng,nd); samplePoints = cell(ng,1); sampleElementIDs = cell(ng,1);
maxGaugeDistance = zeros(ng,1); maxNormalDot = zeros(ng,1);
for j=1:ng
    d = gaugeDir(j,:); a = [d(1)^2 d(2)^2 d(3)^2 d(1)*d(2) d(2)*d(3) d(1)*d(3)];
    ss = linspace(-.5,.5,cfg.gaugeSamples)';
    points = gaugeCenters(j,:)+ss*gaugeLengths(j)*1e-3*d;
    sw = ones(cfg.gaugeSamples,1); sw([1 end])=.5; sw=sw/sum(sw);
    ids = zeros(cfg.gaugeSamples,1); snapped = zeros(cfg.gaugeSamples,3);
    for k=1:cfg.gaugeSamples
        [fi,dist,pt] = nearestTriangle(points(k,:),A,B,C);
        ids(k)=owner(fi); snapped(k,:)=pt;
        maxGaugeDistance(j)=max(maxGaugeDistance(j),dist);
        maxNormalDot(j)=max(maxNormalDot(j),abs(dot(d,faceNormal(fi,:))));
        rows=6*(ids(k)-1)+(1:6);
        H(j,:) = H(j,:)+sw(k)*(a*S(rows,:));
    end
    samplePoints{j}=snapped; sampleElementIDs{j}=ids;
    if maxGaugeDistance(j)>cfg.gaugeMaxDistanceMM*1e-3 || maxNormalDot(j)>.35
        warning('%s may be misplaced or not tangent to surface. Inspect gauge_map.csv.',gaugeIDs{j});
    end
end
Hf = H(:,free);
gaugeTable = table(gaugeIDs,gaugeCenters(:,1)*1000,gaugeCenters(:,2)*1000, ...
    gaugeCenters(:,3)*1000,gaugeDir(:,1),gaugeDir(:,2),gaugeDir(:,3),gaugeLengths, ...
    maxGaugeDistance*1000,maxNormalDot,'VariableNames',{'Gauge','X_mm','Y_mm','Z_mm', ...
    'DirX','DirY','DirZ','GridLength_mm','MaxSnap_mm','MaxAbsNormalDot'});
disp(gaugeTable);

%% 6. STATIC FEA: ALL THREE REFERENCE LOAD CASES
Fref = cfg.referenceForceN*full(Lf);
tic; Uf = kSolver\Fref; staticSeconds = toc;
U = zeros(nd,3); U(free,:) = Uf;
reaction = K*U-cfg.referenceForceN*L;
strain = zeros(ne,6,3); stress = strain; vm = zeros(ne,3);
maxU = zeros(3,1); maxVM = maxU; maxStrain = maxU; energy = maxU; balance = maxU;
for j=1:3
    strain(:,:,j)=reshape(S*U(:,j),6,[])';
    stress(:,:,j)=strain(:,:,j)*D';
    vm(:,j)=vonMises(stress(:,:,j));
    uv=reshape(U(:,j),3,[])';
    maxU(j)=max(vecnorm(uv,2,2)); maxVM(j)=max(vm(:,j));
    maxStrain(j)=max(abs(strain(:,3,j)));
    energy(j)=0.5*Uf(:,j)'*Fref(:,j);
    fixedReaction=zeros(nd,1); fixedReaction(fixed)=reaction(fixed,j);
    total=sum(reshape(fixedReaction,3,[])',1)+cfg.referenceForceN*sum(reshape(full(L(:,j)),3,[])',1);
    balance(j)=norm(total);
end
gaugeMicrostrain = full(H*U)*1e6;
staticTable=table(caseNames,repmat(cfg.referenceForceN,3,1),maxU*1000,maxVM/1e6, ...
    maxStrain*1e6,energy,balance,'VariableNames',{'Case','Force_N','MaxDisplacement_mm', ...
    'MaxVonMises_MPa','MaxAbsEzz_microstrain','StrainEnergy_J','ForceBalanceResidual_N'});
staticTable.ReferenceYieldRatio = cfg.yieldStrengthPa./maxVM;
staticTable.MaxDisplacementOverHeight = maxU/span(3);
disp(staticTable);
% Comparison to Creo RWD legend maxima, assuming identical force magnitude only.
% Direction/support/mesh/material assignment are NOT confirmed equivalent.
creoDisp = 0.015825665*cfg.referenceForceN;
creoVM = 0.235912109*cfg.referenceForceN;
creoComparison = table(caseNames,maxU*1000,maxVM/1e6, ...
    repmat(creoDisp,3,1),repmat(creoVM,3,1), ...
    100*(maxU*1000/creoDisp-1),100*(maxVM/1e6/creoVM-1), ...
    'VariableNames',{'Case','MATLAB_mm','MATLAB_MPa','CreoLegend_mm','CreoLegend_MPa','DisplacementDifference_pct','StressDifference_pct'});
writetable(creoComparison,fullfile(out,'creo_preliminary_comparison.csv'));
material = table({cfg.materialName},cfg.E/1e6,cfg.nu,cfg.rho,cfg.yieldStrengthPa/1e6, ...
    {cfg.materialSource},{cfg.poissonSource},'VariableNames', ...
    {'Material','E_MPa','PoissonRatio','Density_kg_m3','ReferenceYield_MPa','MaterialSource','PoissonSource'});
writetable(material,fullfile(out,'material_properties.csv'));

%% 7. FULL-ORDER MODAL ANALYSIS
% Solve Kf*phi = omega^2*Mf*phi; mass-normalized real modes.
nf=numel(free); nm=min(cfg.modeCount,nf-1);
assert(nm>=2,'Mesh has too few unconstrained DOFs.');
tic;
[Phi,Lambda,flag] = eigs(Kf,Mf,nm,'smallestabs','Tolerance',1e-9,'MaxIterations',1000);
assert(flag==0,'Modal eigensolver did not converge.');
[eigenvalues,ix]=sort(real(diag(Lambda))); Phi=real(Phi(:,ix));
assert(all(eigenvalues>0),'Nonpositive eigenvalues: check constraints/connectivity.');
for j=1:nm, Phi(:,j)=Phi(:,j)/sqrt(Phi(:,j)'*Mf*Phi(:,j)); end
omega=sqrt(eigenvalues); freqNatural=omega/(2*pi);
modalSeconds=toc;
modalResidual=zeros(nm,1);
for j=1:nm
    a=Kf*Phi(:,j); b=eigenvalues(j)*Mf*Phi(:,j);
    modalResidual(j)=norm(a-b)/max(norm(a)+norm(b),eps);
end
modalOrthogonality=norm(Phi'*Mf*Phi-eye(nm),'fro');
if modalOrthogonality>1e-5, warning('Modal mass orthogonality residual is large.'); end
rModal=min(cfg.romModes,nm);
% Damping fit at the first and last RETAINED natural frequencies.
w1=omega(1); w2=omega(rModal);
alpha=2*cfg.dampingRatio*w1*w2/(w1+w2);
beta=2*cfg.dampingRatio/(w1+w2);
Cf=alpha*Mf+beta*Kf;
modeTable=table((1:nm)',freqNatural,omega,modalResidual,alpha./(2*omega)+beta*omega/2, ...
    'VariableNames',{'Mode','Frequency_Hz','Omega_rad_s','EigenResidual','DampingRatio'});
disp(modeTable(1:min(10,nm),:));

%% 8. MODAL REDUCTION BY GALERKIN PROJECTION
% u_free ~= V*q; M_r*qdd + C_r*qd + K_r*q = L_r*f.
V=Phi(:,1:rModal);
if cfg.enrichStatic
    % Residual flexibility directions retain static accuracy for modeled loads.
    % This is still a Galerkin ROM; extra vectors are not normal modes.
    residual=Uf-V*(V'*Mf*Uf);
    residual=residual-V*(V'*Mf*residual);
    Rg=residual'*Mf*residual; Rg=(Rg+Rg')/2;
    [Wg,Dg]=eig(Rg); [rg,ig]=sort(real(diag(Dg)),'descend');
    threshold=max(max(rg)*1e-10,norm(Uf'*Mf*Uf,2)*1e-12);
    keepRitz=find(rg>threshold);
    if ~isempty(keepRitz)
        V=[V,residual*Wg(:,ig(keepRitz))*diag(1./sqrt(rg(keepRitz)))];
    end
end
V=V/chol((V'*Mf*V+(V'*Mf*V)')/2);
r=size(V,2);
fprintf('ROM: %d normal modes + %d static residual vectors.\n',rModal,r-rModal);
Mr=V'*Mf*V; Kr=V'*Kf*V; Cr=V'*Cf*V; Lr=V'*Lf;
Mr=(Mr+Mr')/2; Kr=(Kr+Kr')/2; Cr=(Cr+Cr')/2;
Hr=full(Hf*V);                      % strain per modal coordinate
Vfull=zeros(nd,r); Vfull(free,:)=V;
Qr=Kr\(Lr*cfg.referenceForceN); Ur=V*Qr;
Urom=zeros(nd,3); Urom(free,:)=Ur;
ROMFreq=sqrt(sort(real(eig(Kr,Mr))))/(2*pi);
% Dynamic state-space, no Control System Toolbox needed.
% x=[q;qdot]; input forces [Fx,Fy,Fcompression], output microstrain.
Ar=[zeros(r),eye(r);-(Mr\Kr),-(Mr\Cr)];
Br=[zeros(r,3);Mr\Lr];
Cout=1e6*[Hr,zeros(ng,r)]; Dout=zeros(ng,3);

%% 9. STATIC ROM CONVERGENCE AND VALIDATION
orders=unique([1 2 5 10 20 rModal nm]); orders=orders(orders<=nm);
errU=zeros(numel(orders),3); errE=errU; errS=errU; errGauge=errU; errEnergy=errU;
romSeconds=zeros(numel(orders),1);
for k=1:numel(orders)
    W=Phi(:,1:orders(k)); Kk=W'*Kf*W; Lk=W'*Lf;
    tic; uk=W*(Kk\(Lk*cfg.referenceForceN)); romSeconds(k)=toc;
    for j=1:3
        du=uk(:,j)-Uf(:,j);
        errU(k,j)=relativeError(uk(:,j),Uf(:,j));
        errE(k,j)=relativeError(Sf*uk(:,j),Sf*Uf(:,j));
        sr=reshape(Sf*uk(:,j),6,[])'*D';
        errS(k,j)=relativeError(sr,stress(:,:,j));
        errGauge(k,j)=relativeError(Hf*uk(:,j),Hf*Uf(:,j));
        errEnergy(k,j)=sqrt(max(0,du'*Kf*du)/max(Uf(:,j)'*Kf*Uf(:,j),eps))*100;
    end
end
validationTable=table(repelem(orders(:),3),repmat(caseNames,numel(orders),1), ...
    reshape(errU',[],1),reshape(errE',[],1),reshape(errS',[],1), ...
    reshape(errGauge',[],1),reshape(errEnergy',[],1),'VariableNames', ...
    {'ROMModes','Case','DisplacementError_pct','ElementStrainError_pct', ...
    'ElementStressError_pct','GaugeError_pct','EnergyNormError_pct'});
disp(validationTable(validationTable.ROMModes==rModal,:));
% Validate the chosen basis (including any enrichment) separately.
chosenError=zeros(3,4);
for j=1:3
    chosenError(j,1)=relativeError(Ur(:,j),Uf(:,j));
    chosenError(j,2)=relativeError(Sf*Ur(:,j),Sf*Uf(:,j));
    chosenError(j,3)=relativeError(reshape(Sf*Ur(:,j),6,[])'*D',stress(:,:,j));
    chosenError(j,4)=relativeError(Hf*Ur(:,j),Hf*Uf(:,j));
end
chosenROMTable=table(caseNames,repmat(r,3,1),chosenError(:,1),chosenError(:,2), ...
    chosenError(:,3),chosenError(:,4),'VariableNames',{'Case','ROMDOFs', ...
    'DisplacementError_pct','ElementStrainError_pct','ElementStressError_pct','GaugeError_pct'});
disp(chosenROMTable);
% Held-out spatial load: 1 N X traction on one half of the selected top patch.
% Project this NEW force pattern for testing only (not an online input channel).
loadFi=find(loadMask); [~,ix]=sort(faceCenter(loadFi,2));
heldOutFi=loadFi(ix(ceil(numel(ix)/2)+1:end));
heldOutTable=table;
if ~isempty(heldOutFi)
    wh=accumarray(reshape(F(heldOutFi,:),[],1),repmat(faceArea(heldOutFi)/3,3,1),[n 1]);
    wh=wh/sum(wh); ftest=zeros(nd,1); ftest(1:3:end)=wh; ftest=ftest(free);
    ucheck=kSolver\ftest; urcheck=V*(Kr\(V'*ftest));
    heldOutTable=table(relativeError(urcheck,ucheck),relativeError(Sf*urcheck,Sf*ucheck), ...
        relativeError(Hf*urcheck,Hf*ucheck),'VariableNames', ...
        {'DisplacementError_pct','ElementStrainError_pct','GaugeError_pct'});
    disp(heldOutTable);
end
% Reduced natural frequency errors against the corresponding low FOM modes.
ncmp=min(rModal,numel(ROMFreq));
romFrequencyTable=table((1:ncmp)',freqNatural(1:ncmp),ROMFreq(1:ncmp), ...
    100*abs(ROMFreq(1:ncmp)-freqNatural(1:ncmp))./freqNatural(1:ncmp), ...
    'VariableNames',{'Mode','FOM_Hz','ROM_Hz','RelativeError_pct'});
% Online comparison: reused full and reduced stiffness factorizations.
% Both times include gauge prediction, not offline assembly or plotting.
rSolver=decomposition(Kr,'chol');
fullOnline=timeit(@() Hf*(kSolver\Fref(:,1)));
romOnline=timeit(@() Hr*(rSolver\(Lr(:,1)*cfg.referenceForceN)));

%% 10. HARMONIC FREQUENCY RESPONSE (1 N EXCITATION)
% Solve (K-w^2*M+i*w*C)*u=L. Complex amplitude includes phase.
ff=cfg.freqHz(:); nfreq=numel(ff); p=cfg.frfInput;
FRFgaugeROM=complex(zeros(nfreq,ng)); FRFgaugeFull=complex(nan(nfreq,ng));
FRFmaxROM=zeros(nfreq,1); FRFmaxFull=nan(nfreq,1);
FRFerror=nan(nfreq,1); tFRFfull=0; tFRFrom=0;
for k=1:nfreq
    w=2*pi*ff(k);
    tic; q=(Kr-w^2*Mr+1i*w*Cr)\Lr(:,p); ur=V*q;
    FRFgaugeROM(k,:)=1e6*(Hr*q).'; tFRFrom=tFRFrom+toc;
    uu=zeros(nd,1); uu(free)=ur;
    FRFmaxROM(k)=max(vecnorm(reshape(uu,3,[])',2,2));
    if cfg.runFullFRF
        tic; uf=(Kf-w^2*Mf+1i*w*Cf)\Lf(:,p);
        FRFgaugeFull(k,:)=1e6*(Hf*uf).'; tFRFfull=tFRFfull+toc;
        uu(free)=uf; FRFmaxFull(k)=max(vecnorm(reshape(uu,3,[])',2,2));
        FRFerror(k)=relativeError(FRFgaugeROM(k,:),FRFgaugeFull(k,:));
    end
end
if ~cfg.runFullFRF, tFRFfull=NaN; end
frfTable=table(ff,FRFmaxFull*1000,FRFmaxROM*1000,FRFerror, ...
    'VariableNames',{'Frequency_Hz','FOM_MaxDisplacement_mm_per_N','ROM_MaxDisplacement_mm_per_N','GaugeError_pct'});
for j=1:ng
    name=gaugeIDs{j};
    frfTable.([name '_FOM_microstrain_per_N'])=abs(FRFgaugeFull(:,j));
    frfTable.([name '_ROM_microstrain_per_N'])=abs(FRFgaugeROM(:,j));
    frfTable.([name '_FOM_phase_deg'])=angle(FRFgaugeFull(:,j))*180/pi;
    frfTable.([name '_ROM_phase_deg'])=angle(FRFgaugeROM(:,j))*180/pi;
end

%% 11. SENSOR-DRIVEN QUASI-STATIC RECONSTRUCTION
% Recover at most three modeled load amplitudes, NOT arbitrary modal states.
% Gstatic maps applied load amplitudes in N to gauge readings in microstrain.
Gstatic=1e6*Hr*(Kr\Lr);
GstaticFull=1e6*full(Hf*(kSolver\full(Lf)));
sing=svd(Gstatic); tolInv=max(size(Gstatic))*eps(max(sing));
observableRank=sum(sing>tolInv);
if observableRank<3
    warning('Only %d independent load combinations observable. Reposition gauges or reduce load model.',observableRank);
end
if isempty(sing) || observableRank<3, inverseCondition=Inf;
else, inverseCondition=sing(1)/sing(end); end
if inverseCondition>100, warning('Gauge inverse problem poorly conditioned: %g',inverseCondition); end
% Truncated pseudoinverse: do not amplify singular directions below threshold.
[Us,~,Vs]=svd(Gstatic,'econ'); sv=sing;
cut=max(tolInv,max(sv)*1e-6); keep=find(sv>cut);
loadEstimator=Vs(:,keep)*diag(1./sv(keep))*Us(:,keep)';
effectiveRank=numel(keep);
if effectiveRank<observableRank, warning('Inverse truncated to %d usable singular directions.',effectiveRank); end
% Synthetic mixed load from FOM (same modeled patterns, not experimental validation).
trueLoad=cfg.referenceForceN*[0.6;-0.3;0.5];
yTest=GstaticFull*trueLoad;
estimatedLoad=loadEstimator*yTest;
qTest=Kr\(Lr*estimatedLoad);
uTest=V*qTest;
uTrue=kSolver\(full(Lf)*trueLoad);
reconstructionError=relativeError(uTest,uTrue);
loadTable=table(caseNames,trueLoad,estimatedLoad,'VariableNames',{'Load','True_N','Estimated_N'});
disp(loadTable);
fprintf('Sensor reconstruction: rank %d/3, condition %.4g, displacement error %.3f%%\n', ...
    observableRank,inverseCondition,reconstructionError);

%% 12. DIGITAL TWIN MODEL EXPORT
% Surface face-to-element map lets the desktop viewer compute local stresses.
% Store linear stress tensor basis, NOT a basis of nonlinear von Mises values.
[surfaceElementIDs,~,surfaceFaceToElementRow]=unique(owner);
surfaceRows=reshape((6*(surfaceElementIDs-1)+(1:6))',[],1);
strainBasisSurface=full(S(surfaceRows,:)*Vfull);
stressBasisSurface=zeros(size(strainBasisSurface));
for j=1:r
    temp=reshape(strainBasisSurface(:,j),6,[])';
    stressBasisSurface(:,j)=reshape((temp*D')',[],1);
end
ROM=struct('P',P,'surfaceFaces',F,'surfaceElementIDs',surfaceElementIDs, ...
    'surfaceFaceToElementRow',surfaceFaceToElementRow,'PhiFull',Vfull, ...
    'Mr',Mr,'Kr',Kr,'Cr',Cr,'Lr',Lr,'Hr',Hr,'Ar',Ar,'Br',Br,'Cout',Cout,'Dout',Dout, ...
    'strainBasisSurface',strainBasisSurface,'stressBasisSurface',stressBasisSurface, ...
    'Gstatic',Gstatic,'loadEstimator',loadEstimator,'freqHz',ROMFreq, ...
    'gaugeCenters',gaugeCenters,'gaugeDirections',gaugeDir,'gaugeIDs',{gaugeIDs}, ...
    'axisOrder',cfg.axisOrder,'originNative',originNative,'scale',cfg.scale, ...
    'freeDOFs',free,'fixedDOFs',fixed,'observableRank',observableRank,'effectiveRank',effectiveRank, ...
    'normalModeCount',rModal,'materialName',cfg.materialName,'E',cfg.E,'nu',cfg.nu,'rho',cfg.rho, ...
    'yieldStrengthPa',cfg.yieldStrengthPa);
save(fullfile(out,'ROM.mat'),'ROM','cfg','-v7.3');
FOM=struct('P',P,'T',T,'F',F,'surfaceOwner',owner,'K',K,'M',M,'S',S,'D',D, ...
    'Kf',Kf,'Mf',Mf,'Cf',Cf,'L',L,'Lf',Lf,'H',H,'free',free,'fixed',fixed, ...
    'Phi',Phi,'freqNatural',freqNatural,'U',U,'reaction',reaction,'strain',strain, ...
    'stress',stress,'vonMises',vm,'elementVolume',vol,'elementQuality',quality, ...
    'gaugeMicrostrain',gaugeMicrostrain,'samplePoints',{samplePoints}, ...
    'sampleElementIDs',{sampleElementIDs},'gaugeTable',gaugeTable,'staticTable',staticTable, ...
    'modeTable',modeTable,'validationTable',validationTable,'chosenROMTable',chosenROMTable, ...
    'heldOutTable',heldOutTable,'romFrequencyTable',romFrequencyTable,'frfTable',frfTable, ...
    'FRFgaugeFull',FRFgaugeFull,'FRFgaugeROM',FRFgaugeROM,'GstaticFull',GstaticFull);
save(fullfile(out,'FOM.mat'),'FOM','cfg','-v7.3');
summary=table(n,ne,nd,nf,r,rModal,100*(1-r/nf),sum(vol),cfg.rho*sum(vol), ...
    meshSeconds,assemblySeconds,staticSeconds,modalSeconds,fullOnline,romOnline, ...
    fullOnline/romOnline,tFRFfull,tFRFrom,observableRank,inverseCondition,reconstructionError, ...
    modalOrthogonality,patchError,massError,effectiveRank,'VariableNames',{'Nodes','Elements','TotalDOFs','FreeDOFs','ROMDOFs', ...
    'NormalModes','DOFReduction_pct','Volume_m3','Mass_kg','Mesh_s','Assembly_s','StaticSolve3RHS_s', ...
    'ModalSolve_s','FOMOnlineGauge_s','ROMOnlineGauge_s','OnlineGaugeSpeedup', ...
    'FOMFRF_s','ROMFRF_s','GaugeMapRank','GaugeMapCondition','SensorReconstructionError_pct', ...
    'ModalMassOrthogonalityResidual','AffinePatchResidual','MassConsistencyResidual','EffectiveInverseRank'});
disp(summary);
writetable(summary,fullfile(out,'summary.csv'));
writetable(staticTable,fullfile(out,'static_summary.csv'));
writetable(modeTable,fullfile(out,'natural_frequencies.csv'));
writetable(validationTable,fullfile(out,'rom_validation.csv'));
writetable(chosenROMTable,fullfile(out,'chosen_ROM_validation.csv'));
writetable(romFrequencyTable,fullfile(out,'rom_frequency_validation.csv'));
if ~isempty(heldOutTable), writetable(heldOutTable,fullfile(out,'held_out_load_validation.csv')); end
writetable(gaugeTable,fullfile(out,'gauge_map.csv'));
writetable(frfTable,fullfile(out,'frequency_response.csv'));
writetable(loadTable,fullfile(out,'sensor_reconstruction_test.csv'));
writetable(array2table(gaugeMicrostrain,'VariableNames',caseNames','RowNames',gaugeIDs), ...
    fullfile(out,'gauge_static_microstrain.csv'),'WriteRowNames',true);
if cfg.writeCSV
    exportMatrix(out,'nodes_m',P); exportMatrix(out,'tetrahedra_1based',T);
    exportMatrix(out,'surface_faces_1based',F); exportMatrix(out,'surface_face_to_element_row_1based',surfaceFaceToElementRow);
    exportMatrix(out,'surface_element_ids_1based',surfaceElementIDs);
    exportMatrix(out,'fixed_dofs_1based',fixed); exportMatrix(out,'free_dofs_1based',free);
    exportMatrix(out,'element_volume_m3',vol); exportMatrix(out,'element_quality',quality);
    exportMatrix(out,'Phi_full',Vfull); exportMatrix(out,'Mr',Mr); exportMatrix(out,'Kr',Kr);
    exportMatrix(out,'Cr',Cr); exportMatrix(out,'Lr',Lr); exportMatrix(out,'Hr_strain',Hr);
    exportMatrix(out,'state_A',Ar); exportMatrix(out,'state_B',Br);
    exportMatrix(out,'state_C_microstrain',Cout); exportMatrix(out,'state_D',Dout);
    exportMatrix(out,'surface_strain_basis',strainBasisSurface);
    exportMatrix(out,'surface_stress_basis_Pa',stressBasisSurface);
    exportMatrix(out,'gauge_static_map_microstrain_per_N',Gstatic);
    exportMatrix(out,'load_estimator_N_per_microstrain',loadEstimator);
    exportMatrix(out,'modal_frequencies_rom_Hz',ROMFreq);
    for j=1:3
        label=caseNames{j};
        exportMatrix(out,[label '_displacement_m'],reshape(U(:,j),3,[])');
        exportMatrix(out,[label '_ROM_displacement_m'],reshape(Urom(:,j),3,[])');
        exportMatrix(out,[label '_element_strain'],strain(:,:,j));
        exportMatrix(out,[label '_element_stress_Pa'],stress(:,:,j));
        exportMatrix(out,[label '_element_vonMises_Pa'],vm(:,j));
        exportMatrix(out,[label '_reaction_N'],reshape(reaction(:,j),3,[])');
    end
    fid=fopen(fullfile(out,'metadata.json'),'w');
    assert(fid>=0,'Could not write metadata.json');
    meta=struct('indexBase',1,'dofOrder','node-major xyz','strainOrder', ...
        'exx eyy ezz gxy gyz gxz (engineering shear)','stressOrder','sxx syy szz txy tyz txz', ...
        'forceOrder','Fx Fy Fcompression (positive compression = -Z)','gaugeOrder',{gaugeIDs}, ...
        'coordinateUnits','m','stressUnits','Pa','gaugeInputUnits','microstrain', ...
        'axisOrder',cfg.axisOrder,'originNative',originNative,'scale',cfg.scale,'romDOFs',r,'normalModes',rModal);
    fprintf(fid,'%s',jsonencode(meta)); fclose(fid);
end

%% 13. REPORT FIGURES
if cfg.makePlots
    for j=1:3
        uv=reshape(U(:,j),3,[])';
        mag=vecnorm(uv,2,2); amp=0.06*max(span)/max(max(mag),eps);
        deformed=P+amp*uv;
        fieldPlot(F,deformed,mag*1000,'interp',sprintf('%s displacement (mm), shape x%.2g',caseNames{j},amp));
        saveas(gcf,fullfile(out,[caseNames{j} '_displacement.png']));
        fieldPlot(F,deformed,vm(owner,j)/1e6,'flat',sprintf('%s von Mises (MPa)',caseNames{j}));
        saveas(gcf,fullfile(out,[caseNames{j} '_stress.png']));
        fieldPlot(F,deformed,strain(owner,3,j)*1e6,'flat',sprintf('%s axial strain (microstrain)',caseNames{j}));
        saveas(gcf,fullfile(out,[caseNames{j} '_strain.png']));
    end
    for j=1:min(6,nm)
        temp=zeros(nd,1); temp(free)=Phi(:,j); v=reshape(temp,3,[])';
        mag=vecnorm(v,2,2); amp=.06*max(span)/max(max(mag),eps);
        fieldPlot(F,P+amp*v,mag/max(max(mag),eps),'interp',sprintf('Mode %d: %.3f Hz (normalized)',j,freqNatural(j)));
        saveas(gcf,fullfile(out,sprintf('mode_%02d.png',j)));
    end
    figure('Name','ROM convergence');
    semilogy(orders,max(errGauge,1e-12),'o-','LineWidth',1.2); grid on;
    xlabel('Retained normal modes (without static enrichment)'); ylabel('Gauge vector error (%)'); legend(caseNames,'Location','best');
    saveas(gcf,fullfile(out,'ROM_convergence.png'));
    figure('Name','Gauge frequency response');
    plot(ff,abs(FRFgaugeROM(:,1)),'-','LineWidth',1.5); hold on;
    if cfg.runFullFRF, plot(ff,abs(FRFgaugeFull(:,1)),'--','LineWidth',1.5); legend('ROM','FOM'); end
    grid on; xlabel('Frequency (Hz)'); ylabel('SG1 response (microstrain/N)');
    title(['Harmonic response: ' caseNames{p}]); saveas(gcf,fullfile(out,'frequency_response.png'));
end
fprintf('\nCompleted. Files saved to: %s\n',fullfile(pwd,out));

%% LOCAL FUNCTIONS (keep these at end of script)
function dd=dofs(nodes)
    nodes=nodes(:)'; dd=[3*nodes-2;3*nodes-1;3*nodes];
end

function [faces,owner]=boundaryFaces(T,P)
    ne=size(T,1);
    allfaces=[T(:,[1 2 3]);T(:,[1 2 4]);T(:,[1 3 4]);T(:,[2 3 4])];
    allowner=repmat((1:ne)',4,1);
    [~,~,ic]=unique(sort(allfaces,2),'rows');
    count=accumarray(ic,1); assert(all(count<=2),'Nonmanifold tetrahedral connectivity.');
    take=count(ic)==1; faces=allfaces(take,:); owner=allowner(take);
    % Orient surface triangles outward for rendering in the digital twin.
    fc=(P(faces(:,1),:)+P(faces(:,2),:)+P(faces(:,3),:))/3;
    tc=(P(T(owner,1),:)+P(T(owner,2),:)+P(T(owner,3),:)+P(T(owner,4),:))/4;
    normal=cross(P(faces(:,2),:)-P(faces(:,1),:),P(faces(:,3),:)-P(faces(:,1),:),2);
    flip=sum(normal.*(tc-fc),2)>0;
    faces(flip,[2 3])=faces(flip,[3 2]);
end

function [K,M,S,vol,quality]=assembleTet(P,T,D,rho)
    n=size(P,1); ne=size(T,1); nd=3*n;
    % Chunked sparse assembly avoids allocating 144*ne temporary entries at once.
    K=sparse(nd,nd); M=sparse(nd,nd); S=sparse(6*ne,nd);
    vol=zeros(ne,1); quality=vol; block=4000;
    massTemplate=kron(ones(4)+eye(4),eye(3));
    edges=[1 2;1 3;1 4;2 3;2 4;3 4];
    for first=1:block:ne
        last=min(ne,first+block-1); nb=last-first+1;
        ii=zeros(144*nb,1); jj=ii; kv=ii; mv=ii;
        si=zeros(36*nb,1); sj=si; sv=si; sc=0;
        for e=first:last
            X=P(T(e,:),:); J=(X(2:4,:)-X(1,:))';
            ve=abs(det(J))/6; assert(ve>0 && rcond(J)>1e-12,'Degenerate tetrahedron %d.',e);
            % Each row of grad is the gradient of one shape function.
            grad=[-ones(1,3);eye(3)]/J;
            b=zeros(6,12);
            for a=1:4
                x=grad(a,1); y=grad(a,2); z=grad(a,3); cols=3*a-2:3*a;
                b(:,cols)=[x 0 0;0 y 0;0 0 z;y x 0;0 z y;z 0 x];
            end
            ke=ve*(b'*D*b); me=rho*ve/20*massTemplate;
            d=reshape(dofs(T(e,:)),[],1); [i,j]=ndgrid(d,d);
            loc=144*(e-first)+(1:144); ii(loc)=i(:); jj(loc)=j(:); kv(loc)=ke(:); mv(loc)=me(:);
            [i,j,v]=find(b); locs=sc+(1:numel(v)); sc=sc+numel(v);
            si(locs)=6*(e-1)+i; sj(locs)=d(j); sv(locs)=v;
            vol(e)=ve; edgeSum=sum(sum((X(edges(:,1),:)-X(edges(:,2),:)).^2,2));
            quality(e)=12*(3*ve)^(2/3)/edgeSum;
        end
        K=K+sparse(ii,jj,kv,nd,nd); M=M+sparse(ii,jj,mv,nd,nd);
        S=S+sparse(si(1:sc),sj(1:sc),sv(1:sc),6*ne,nd);
    end
    K=(K+K')/2; M=(M+M')/2;
end

function [fi,dist,pt]=nearestTriangle(p,A,B,C)
    % Euclidean closest point: use plane projection if inside triangle,
    % otherwise closest point on one of its three edges. Vectorized over faces.
    ab=B-A; ac=C-A; ap=p-A;
    aa=sum(ab.*ab,2); bb=sum(ab.*ac,2); cc=sum(ac.*ac,2);
    da=sum(ap.*ab,2); dc=sum(ap.*ac,2); den=aa.*cc-bb.^2;
    v=(cc.*da-bb.*dc)./den; w=(aa.*dc-bb.*da)./den;
    Q=A+v.*ab+w.*ac;
    d2=sum((Q-p).^2,2); d2(v<0 | w<0 | v+w>1 | ~isfinite(d2))=Inf;
    [best,fi]=min(d2); pt=Q(fi,:);
    ends1={A,B,C}; ends2={B,C,A};
    for k=1:3
        X=ends1{k}; edge=ends2{k}-X;
        t=sum((p-X).*edge,2)./sum(edge.^2,2); t=max(0,min(1,t));
        Q=X+t.*edge; [d2,i]=min(sum((Q-p).^2,2));
        if d2<best, best=d2; fi=i; pt=Q(i,:); end
    end
    dist=sqrt(best);
end

function v=vonMises(s)
    v=sqrt(max(0,0.5*((s(:,1)-s(:,2)).^2+(s(:,2)-s(:,3)).^2+ ...
        (s(:,3)-s(:,1)).^2)+3*sum(s(:,4:6).^2,2)));
end

function e=relativeError(a,b)
    n=norm(b(:));
    if n<1e-20
        if norm(a(:)-b(:))<1e-20, e=0; else, e=NaN; end
    else, e=100*norm(a(:)-b(:))/n; end
end

function exportMatrix(out,name,X)
    writematrix(full(X),fullfile(out,[name '.csv']));
end

function fieldPlot(F,P,data,style,label)
    figure('Name',label);
    patch('Faces',F,'Vertices',P*1000,'FaceVertexCData',data, ...
        'FaceColor',style,'EdgeColor','none');
    axis equal tight; grid on; view(35,25); colorbar;
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)'); title(label,'Interpreter','none');
end

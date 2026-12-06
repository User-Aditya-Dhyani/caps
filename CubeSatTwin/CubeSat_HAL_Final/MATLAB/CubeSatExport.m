%% Map 14 bending half bridges and export standalone Python model
clear; clc; close all;
root=fileparts(mfilename('fullpath')); cd(root);
assert(isfile(fullfile(root,'sensor_locations.csv')),'Put sensor_locations.csv beside CubeSatExport.m');
% Invalidate previous transfer archive before building a new configuration.
if isfile('FEM_Model.zip'), delete('FEM_Model.zip'); end
s=jsondecode(fileread('settings.json'));
materialDB=jsondecode(fileread('ABS_material.json'));
A=load(fullfile('StructuralResults','FOM.mat')); FOM=A.FOM; cfg=A.cfg;
B=load(fullfile('StructuralResults','ROM.mat')); ROM=B.ROM;
mat=materialDB.(materialDB.active);
assert(cfg.E==mat.E_Pa && cfg.nu==mat.nu && cfg.rho==mat.rho_kg_m3 && cfg.hmaxMM==s.mesh_mm && cfg.dampingRatio==s.damping_ratio,'Material/mesh/damping changed: rerun CubeSatFEAROM first.');
assert(isequal(FOM.P,ROM.P),'FOM and ROM geometry differ.');
P=FOM.P; F=FOM.F; T=FOM.T; nd=3*size(P,1); free=FOM.free;
assert(max(abs(max(P)*1000-[100 100 210]))<0.01,'Rail shorthand expects 100 x 100 x 210 mm geometry.');
opts=detectImportOptions('sensor_locations.csv','TextType','string');
opts=setvartype(opts,{'Ax','Ay','Az','Bx','By','Bz','ADx','ADy','ADz','BDx','BDy','BDz'},'double');
opts=setvartype(opts,{'Channel','Rail','Height_mm','Polarity','Scale','Grid_mm'},'double');
opts=setvartype(opts,{'Pair','Beam'},'string'); opts=setvartype(opts,{'Along_mm','Installed'},'double'); S=readtable('sensor_locations.csv',opts); S=sortrows(S,'Channel');
assert(height(S)==14 && isequal(S.Channel(:),(0:13)'),'Exactly channels 0 through 13 are required.');
assert(all(ismember(S.Polarity,[-1 1])) && all(isfinite(S.Scale)&S.Scale>0),'Check polarity/scale.');
assert(all(isfinite(S.Grid_mm)&S.Grid_mm>0),'Grid length must be positive.');
assert(all(ismember(S.Installed,[0 1])) && any(S.Installed==1),'Installed must contain 0/1 and at least one active channel.');
active=logical(S.Installed); gaugeActive=repelem(active,2);
C=zeros(28,3); dirs=C; normal=C; gridLengths=repelem(S.Grid_mm,2);
corner=[0 0;95.5 0;95.5 95.5;0 95.5];
beamTable=CubeSatBeamReference(false);
for i=find(active)'
    k=2*i-1; coords=table2array(S(i,{'Ax','Ay','Az','Bx','By','Bz','ADx','ADy','ADz','BDx','BDy','BDz'}));
    if iscell(coords) || isstring(coords), coords=str2double(string(coords)); end
    if all(isfinite(coords))
        C(k:k+1,:)=[coords(1:3);coords(4:6)]; dirs(k:k+1,:)=[coords(7:9);coords(10:12)];
    elseif ~ismissing(S.Beam(i)) && strlength(strtrim(S.Beam(i)))>0
        assert(all(isnan(coords)),'Do not mix beam shorthand and explicit coordinates.');
        b=find(beamTable.Beam==S.Beam(i)); assert(isscalar(b),'Unknown beam ID at channel %d',i-1);
        memberAxis=beamTable.Axis(b); pair=[]; if upper(S.Pair(i))=="X", pair=1; end
        if upper(S.Pair(i))=="Y", pair=2; elseif upper(S.Pair(i))=="Z", pair=3; end
        assert(isscalar(pair)&&pair~=memberAxis,'Pair is a transverse global X/Y/Z normal.');
        lo=table2array(beamTable(b,{'Xmin','Ymin','Zmin'})); hi=table2array(beamTable(b,{'Xmax','Ymax','Zmax'}));
        q=(lo+hi)/2; q(memberAxis)=S.Along_mm(i);
        assert(isfinite(q(memberAxis))&&q(memberAxis)-gridLengths(k)/2>lo(memberAxis)&&q(memberAxis)+gridLengths(k)/2<hi(memberAxis),'Active grid outside clear beam span.');
        C(k:k+1,:)=repmat(q,2,1); C(k,pair)=lo(pair); C(k+1,pair)=hi(pair);
        dirs(k:k+1,memberAxis)=1; normal(k,pair)=-1; normal(k+1,pair)=1;
    else
        assert(all(isnan(coords)), 'Channel %d explicit coordinate fields must all be filled or all blank.',i-1);
        r=S.Rail(i); z=S.Height_mm(i); pair=upper(S.Pair(i));
        assert(ismember(r,1:4)&&isfinite(z)&&ismember(pair,["X","Y"]),'Invalid rail shorthand at channel %d.',i-1);
        x=corner(r,1); y=corner(r,2);
        if pair=="X"
            C(k:k+1,:)=[x y+2.25 z;x+4.5 y+2.25 z]; normal(k:k+1,:)=[-1 0 0;1 0 0];
        else
            C(k:k+1,:)=[x+2.25 y z;x+2.25 y+4.5 z]; normal(k:k+1,:)=[0 -1 0;0 1 0];
        end
        dirs(k:k+1,:)=repmat([0 0 1],2,1);
    end
end
assert(all(vecnorm(dirs(gaugeActive,:),2,2)>0),'Gauge direction cannot be zero.'); dirs(gaugeActive,:)=dirs(gaugeActive,:)./vecnorm(dirs(gaugeActive,:),2,2);
assert(all(vecnorm(C(2*find(active)-1,:)-C(2*find(active),:),2,2)>0),'Each bridge needs distinct gauge centers.');
assert(size(unique(round(C(gaugeActive,:),5),'rows'),1)==nnz(gaugeActive),'Duplicate physical gauge centers.');
A=P(F(:,1),:)*1000; B=P(F(:,2),:)*1000; D=P(F(:,3),:)*1000;
N=cross(B-A,D-A,2); area=vecnorm(N,2,2)/2; N=N./(2*area);
H=sparse(28,nd); snap=zeros(28,1); usedNormals=zeros(28,3);
for i=find(gaugeActive)'
    d=dirs(i,:); a=[d.^2 d(1)*d(2) d(2)*d(3) d(1)*d(3)];
    % Select a tangent surface, then lock normal for all grid samples.
    tangent=abs(N*d')<0.1;
    if norm(normal(i,:))>0
        tangent=tangent & N*normal(i,:)'>0.99;
    end
    ids=find(tangent); assert(~isempty(ids),'No tangent surface for gauge %d',i);
    [j,dist]=nearest(C(i,:),A(ids,:),B(ids,:),D(ids,:));
    assert(dist<=s.surface_tolerance_mm,'Gauge %d centre is off the mesh (%.3f mm).',i,dist);
    face=ids(j); chosen=N(face,:); usedNormals(i,:)=chosen;
    % Reject an ambiguous nearest face at a corner, not coplanar mesh triangles.
    alt=ids(N(ids,:)*chosen'<0.99);
    if norm(normal(i,:))==0 && ~isempty(alt)
        [~,other]=nearest(C(i,:),A(alt,:),B(alt,:),D(alt,:));
        assert(other>dist+0.05,'Gauge %d near ambiguous corner; use face centre coordinates.',i);
    end
    same=ids(N(ids,:)*chosen'>0.99 & abs((A(ids,:)-C(i,:))*chosen')<=s.surface_tolerance_mm);
    assert(~isempty(same),'Gauge %d cannot find mounting plane.',i);
    t=linspace(-.5,.5,9); w=ones(1,9); w([1 end])=.5; w=w/sum(w);
    for j=1:9
        q=C(i,:)+gridLengths(i)*t(j)*d;
        [ii,dist]=nearest(q,A(same,:),B(same,:),D(same,:)); snap(i)=max(snap(i),dist);
        assert(dist<=s.surface_tolerance_mm,'Gauge %d active grid crosses an edge or gap.',i);
        e=FOM.surfaceOwner(same(ii)); H(i,:)=H(i,:)+w(j)*a*FOM.S(6*(e-1)+(1:6),:);
    end
end
for i=find(active)'
    k=2*i-1;
    assert(dot(usedNormals(k,:),usedNormals(k+1,:))<-.95,'Channel %d gauges must have opposing mounting normals.',i-1);
    assert(abs(dot(dirs(k,:),dirs(k+1,:)))>.99,'Channel %d gauge directions must be parallel.',i-1);
end
% Pair output is equivalent bending strain. Electrical sign is applied ONCE in Python.
Hb=(H(1:2:end,:)-H(2:2:end,:))/2;
L=FOM.Lf; names={'Top Fx','Top Fy','Top compression'};
if strcmp(s.modeled_loads,'top_and_middle')
    for z=[70.75 139.25]
        % Traction on exposed outer rail/frame faces near the given height.
        zc=(A(:,3)+B(:,3)+D(:,3))/3;
        for loadAxis=1:2
            pick=abs(zc-z)<=2.25 & N(:,loadAxis)<-.99 & min([A(:,loadAxis),B(:,loadAxis),D(:,loadAxis)],[],2)<.01;
            assert(any(pick),'No intermediate load faces.');
            weights=accumarray(reshape(F(pick,:),[],1),repmat(area(pick)/3,3,1),[size(P,1) 1]);
            weights=weights/sum(weights); l=zeros(nd,1); l(loadAxis:3:end)=weights;
            L(:,end+1)=l(free); names{end+1}=sprintf('Side F%c at %.2f mm','X'+loadAxis-1,z);
        end
    end
else
    assert(strcmp(s.modeled_loads,'top_xyz'),'Unknown modeled_loads setting.');
end
% Enrich existing basis with residuals of every configured static load pattern.
U=FOM.Kf\full(L); V=ROM.PhiFull(free,:); M=FOM.Mf; K=FOM.Kf;
R=U-V*(V'*M*U); R=R-V*(V'*M*R); Gram=R'*M*R; [W,Q]=eig((Gram+Gram')/2);
lambda=diag(Q); keep=lambda>max(max(lambda)*1e-10,norm(U'*M*U,2)*1e-12);
V=[V,R*W(:,keep)*diag(1./sqrt(lambda(keep)))]; G=V'*M*V; V=V/chol((G+G')/2);
Phi=zeros(nd,size(V,2)); Phi(free,:)=V;
Kr=V'*K*V; Mr=V'*M*V; Cr=V'*FOM.Cf*V; Lr=V'*L; Hr=full(Hb*Phi);
staticQ=Kr\Lr; map=1e6*Hr*staticQ; fullMap=1e6*full(Hb(:,free)*U);
[~,sv,~]=svd(map(active,:),'econ'); sv=diag(sv); cut=max(s.min_singular_ue_per_N,s.relative_singular_cutoff*sv(1));
rankEff=sum(sv>=cut); fprintf('Observable load combinations: %d / %d; singular values (ue/N):\n',rankEff,size(L,2)); disp(sv');
if rankEff<size(L,2), warning('Some loads unobservable: Python displays observable projection only, never a unique full field.'); end
if rankEff==0, warning('No observable load combinations. Check positions and orientations.'); end
surfaceIDs=unique(FOM.surfaceOwner); [~,faceMap]=ismember(FOM.surfaceOwner,surfaceIDs);
rows=reshape((6*(surfaceIDs-1)+(1:6))',[],1); strainSurface=full(FOM.S(rows,:)*Phi);
stressSurface=stressBasis(strainSurface,FOM.D); strainAll=full(FOM.S*Phi);
% Plot the physical gauges A/B and permanent rail IDs.
figure('Name','Actual half-bridge mapping'); patch('Faces',F,'Vertices',P*1000,'FaceColor',[.7 .75 .8],'EdgeColor','none','FaceAlpha',.45); hold on;
ia=2*find(active)-1; ib=ia+1; scatter3(C(ia,1),C(ia,2),C(ia,3),35,'r','filled'); scatter3(C(ib,1),C(ib,2),C(ib,3),35,'b','filled');
labels=compose('CH%d%s',repelem((1:14)',2),repmat(["A";"B"],14,1)); text(C(gaugeActive,1),C(gaugeActive,2),C(gaugeActive,3),labels(gaugeActive),'FontSize',8);
axis equal; grid on; view(35,25); xlabel('X mm'); ylabel('Y mm'); zlabel('Z mm'); title('Red A / blue B, hardware CH1-14');
out='FEM_Model'; if isfolder(out),rmdir(out,'s');end; mkdir(out);
saveas(gcf,fullfile(out,'sensor_mapping.png'));
gaugeTable=table(repelem((1:14)',2),labels,C(:,1),C(:,2),C(:,3),dirs(:,1),dirs(:,2),dirs(:,3),snap,'VariableNames',{'HardwareChannel','Gauge','X_mm','Y_mm','Z_mm','Dx','Dy','Dz','Snap_mm'});
writetable(gaugeTable(gaugeActive,:),fullfile(out,'gauge_map.csv'));
writetable(S,fullfile(out,'sensor_locations.csv')); copyfile(fullfile(root,'ABS_material.json'),fullfile(out,'ABS_material.json'));
% Full field bases retained for click/inspect/export; only surface is needed for live display.
fields={'nodes_m',P;'tetrahedra_1based',T;'surface_faces_1based',F;'face_to_surface_element_1based',faceMap;'Phi_full',Phi;'strain_basis_surface',strainSurface;'stress_basis_surface_Pa',stressSurface;'strain_basis_all',strainAll;'Kr',Kr;'Mr',Mr;'Cr',Cr;'Lr',Lr;'Hr',Hr;'Gstatic_full_ue_per_N',fullMap;'gauge_centers_mm',C;'natural_frequencies_Hz',FOM.freqNatural};
for i=1:size(fields,1), writematrix(fields{i,2},fullfile(out,[fields{i,1} '.csv']));end
meta=struct('schema',1,'index_base',1,'material',mat,'material_profile',materialDB.active,'layout_confirmed',s.layout_confirmed,'installed_channels',active','load_names',{names},'relative_singular_cutoff',s.relative_singular_cutoff,'min_singular_ue_per_N',s.min_singular_ue_per_N,'noise_ue',s.noise_ue,'gauge_factor',s.gauge_factor,'bridge_factor',s.bridge_factor,'excitation_ratio',s.excitation_ratio,'gauge_factor_confirmed',s.gauge_factor_confirmed,'excitation_ratio_confirmed',s.excitation_ratio_confirmed,'mesh_mm',cfg.hmaxMM,'modeled_loads',s.modeled_loads,'static_only_live',true,'nodes',size(P,1),'elements',size(T,1),'rom_dofs',size(V,2));
fid=fopen(fullfile(out,'metadata.json'),'w'); fprintf(fid,'%s',jsonencode(meta)); fclose(fid);
% Independent FEM reference at configured patterns; compare all field components.
Ur=V*staticQ; err=100*vecnorm(Ur-U)./max(vecnorm(U),eps);
E0=FOM.S(:,free)*U; E1=FOM.S(:,free)*Ur;
errE=100*vecnorm(E1-E0)./max(vecnorm(E0),eps);
errH=100*vecnorm(map-fullMap)./max(vecnorm(fullMap),eps);
writetable(table(string(names(:)),err(:),errE(:),errH(:),'VariableNames',{'Load','DisplacementError_pct','StrainError_pct','BridgeError_pct'}),fullfile(out,'validation.csv'));
% Noise and single-channel loss observability audit.
drops=[0;find(active)]; report=zeros(numel(drops),3);
for j=1:numel(drops)
    i=drops(j); take=active; if i>0,take(i)=false;end
    v=svd(map(take,:)); k=0; smallest=0;
    if ~isempty(v), k=sum(v>=max(s.min_singular_ue_per_N,s.relative_singular_cutoff*v(1))); if numel(v)==size(map,2), smallest=v(end); end; end
    report(j,:)=[i-1,k,smallest];
end
writetable(array2table(report,'VariableNames',{'DroppedChannel_minus1None','EffectiveRank','MinSingular_ue_per_N'}),fullfile(out,'observability.csv'));
% Held-out spatial load on half the top rim; reconstruct with configured load basis.
pick=all(abs([A(:,3),B(:,3),D(:,3)]-210)<.05,2) & (A(:,2)+B(:,2)+D(:,2))/3>50;
if any(pick)
    w=accumarray(reshape(F(pick,:),[],1),repmat(area(pick)/3,3,1),[size(P,1) 1]); w=w/sum(w);
    ff=zeros(nd,1); ff(1:3:end)=w; uTest=FOM.Kf\ff(free); yTest=1e6*Hb(:,free)*uTest;
    [Uobs,Sobs,Vobs]=svd(map(active,:),'econ'); svObs=diag(Sobs); retained=svObs>=cut;
    fHat=Vobs(:,retained)*diag(1./svObs(retained))*Uobs(:,retained)'*yTest(active);
    uHat=V*staticQ*fHat; eTest=FOM.S(:,free)*uTest; eHat=FOM.S(:,free)*uHat;
    vTest=reshape(eTest,6,[])'*FOM.D'; vHat=reshape(eHat,6,[])'*FOM.D';
    val=[100*norm(uHat-uTest)/max(norm(uTest),eps),100*norm(eHat-eTest)/max(norm(eTest),eps),100*norm(vHat(:)-vTest(:))/max(norm(vTest(:)),eps),sqrt(mean((map(active,:)*fHat-yTest(active)).^2))];
    writetable(array2table(val,'VariableNames',{'DisplacementError_pct','StrainError_pct','StressError_pct','BridgeResidual_ue'}),fullfile(out,'held_out_validation.csv'));
end
% Only exported model folder in the transfer archive, not huge FOM MAT files.
files=dir(fullfile(out,'*')); files=files(~[files.isdir]); paths=fullfile(out,{files.name});
if isfile('FEM_Model.zip'),delete('FEM_Model.zip');end
zip('FEM_Model.zip',paths); fprintf('Export complete: FEM_Model.zip\n');

function result=stressBasis(E,D)
result=zeros(size(E)); for j=1:size(E,2), v=reshape(E(:,j),6,[])'; result(:,j)=reshape((v*D')',[],1);end
end
function [fi,dist]=nearest(p,A,B,C)
ab=B-A; ac=C-A; ap=p-A; aa=sum(ab.*ab,2); bb=sum(ab.*ac,2); cc=sum(ac.*ac,2); da=sum(ap.*ab,2); dc=sum(ap.*ac,2); den=aa.*cc-bb.^2;
v=(cc.*da-bb.*dc)./den; w=(aa.*dc-bb.*da)./den; Q=A+v.*ab+w.*ac; d2=sum((Q-p).^2,2); d2(v<0|w<0|v+w>1|~isfinite(d2))=Inf; [best,fi]=min(d2);
X={A,B,C}; Y={B,C,A}; for k=1:3, edge=Y{k}-X{k}; t=sum((p-X{k}).*edge,2)./sum(edge.^2,2); t=max(0,min(1,t)); Q=X{k}+t.*edge; [b,i]=min(sum((Q-p).^2,2)); if b<best,best=b;fi=i;end,end
dist=sqrt(best);
end

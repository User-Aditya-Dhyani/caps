function B=CubeSatBeamReference(showPlot)
% Stable geometric IDs for the verified 100 x 100 x 210 mm Creo STL.
% Along_mm is a GLOBAL coordinate, not distance from the end of a member.
if nargin==0, showPlot=true; end
bounds=[0 4.5;68.5 73;137 141.5;205.5 210];
corner=[0 0;95.5 0;95.5 95.5;0 95.5]; names=strings(0,1); axesN=[]; lo=[]; hi=[];
for r=1:4
 for span=1:3
  names(end+1,1)=sprintf('V%dS%d',r,span); axesN(end+1,1)=3;
  lo(end+1,:)=[corner(r,:),bounds(span,2)]; hi(end+1,:)=[corner(r,:)+4.5,bounds(span+1,1)];
 end
end
for level=0:3
 for side=0:1
  q=95.5*side;
  names(end+1,1)=sprintf('H%dX%d',level,side); axesN(end+1,1)=1;
  lo(end+1,:)=[4.5,q,bounds(level+1,1)]; hi(end+1,:)=[95.5,q+4.5,bounds(level+1,2)];
  names(end+1,1)=sprintf('H%dY%d',level,side); axesN(end+1,1)=2;
  lo(end+1,:)=[q,4.5,bounds(level+1,1)]; hi(end+1,:)=[q+4.5,95.5,bounds(level+1,2)];
 end
end
B=table(names,axesN,lo(:,1),lo(:,2),lo(:,3),hi(:,1),hi(:,2),hi(:,3),'VariableNames',{'Beam','Axis','Xmin','Ymin','Zmin','Xmax','Ymax','Zmax'});
if ~showPlot,return;end
writetable(B,'beam_reference.csv'); disp(B);
figure('Name','Beam IDs: rotate or inspect orthogonal views','Color','w');
views=[35 25;0 0;90 0;0 90];
for k=1:4
 subplot(2,2,k); hold on;
 for j=1:height(B)
  c=(lo(j,:)+hi(j,:))/2; a=c; b=c; ax=axesN(j); a(ax)=lo(j,ax); b(ax)=hi(j,ax);
  plot3([a(1),b(1)],[a(2),b(2)],[a(3),b(3)],'LineWidth',3); text(c(1),c(2),c(3),names(j),'FontSize',8);
 end
 axis equal; grid on; xlabel('X mm');ylabel('Y mm');zlabel('Z mm');view(views(k,:));
end
sgtitle('Global X/Y/Z reference: choose a pair transverse to member axis');
saveas(gcf,'beam_reference.png');
end

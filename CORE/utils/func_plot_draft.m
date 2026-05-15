% plot result
%{
defnode=node+u(:,1:3)*u_norm; % apply to displacement
figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(30,30); axis equal;
plot1.FaceColor='interp';
% figure; plot2=trisurf(EL,defnode(:,1),defnode(:,2),defnode(:,3),'FaceColor','interp');  view(15,75); axis equal;
% gap=1/100*L
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
n = get(gcf,'Number')
figname=strcat('scordelis\figure',num2str(n))
print(figname,'-dpng')
%}

%{
%normalize result for ID node, normalize and scale node for plotting
trisurf(EL,node(:,1),node(:,2),node(:,3),'FaceAlpha',1,'EdgeColor','flat','FaceColor',[1 0.35 0.35],'EdgeColor',[0.75 0 0])
hold on

sur_res=result.N_node(:,1)
sur_norm=1/max(abs(sur_res))
% quiver3(node(:,1),node(:,2),node(:,3),n_avg(:,1).*result.M_node(:,2),n_avg(:,2).*result.M_node(:,2),n_avg(:,3).*result.M_node(:,2))
trisurf(EL,node(:,1)+n_avg(:,1).*sur_res*sur_norm,node(:,2)+n_avg(:,2).*sur_res*sur_norm,node(:,3)+n_avg(:,3).*sur_res*sur_norm,'FaceAlpha',0.25,'EdgeColor','flat','FaceColor',[0 0 0],'EdgeColor',[0.35 0.35 0.35])
axis equal
xlabel('x')
ylabel('y')
zlabel('z')
hold off
%}
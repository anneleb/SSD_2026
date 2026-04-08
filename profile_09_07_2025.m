function [F,Ri_up,Ri_down,Rey_up,Rey_mid,Rey_down] = profile_09_07_2025 (time)

[h,mean_u,mean_mu,mean_rho,mean_av,nu,den_loc,lines] = Output_reader_09_07_2025(time); 


%%%%%%%%%%%%%%%%%%%%%%%%%%%
U = [mean_u mean_rho h];

vals = [den_loc*2.5, den_loc*1.5, den_loc*0.5];
index= dsearchn(U(:,3),vals(:));
u_1 = U(index(1),1)
u_2 = U(index(2),1)
u_3 = U(index(3),1)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%mu_up = mean(U(U(:,2)> den_loc*2,1))

%mu_mid = mean(U(U(:,2)< den_loc*2 & U(:,2)>den_loc,1))

%mu_down = mean(U(U(:,2)< den_loc,1))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%R = [mean_rho h];

rho_1 = U(index(1),2)
rho_2 = U(index(2),2)
rho_3 = U(index(3),2)


%lines = readlines("para.txt");

%myString1 = lines(3);
%rho_2 = (str2num(regexp(myString1,'\d?\.?\d+','match')));
%myString2 = lines(4);
%rho_3 = (str2num(regexp(myString2,'\d?\.?\d+','match')));

%rho_1 = 1230;
%rho_2 = 1600;
%rho_3 = 1750;

%Ri_up = -(u_1-u_2)^2/(den_loc*9.8*2*(rho_1-rho_2)/(rho_1+rho_2));

Ri_up = -9.8*den_loc*(rho_1-rho_2)/((rho_1+rho_2)*(u_1-u_2)^2/2);

Ri_down = -9.8*den_loc*(rho_2-rho_3)/((rho_2+rho_3)*(u_2-u_3)^2/2);

%Ri_down = -(u_2-u_3)^2/(den_loc*9.8*2*(rho_2-rho_3)/(rho_2+rho_3));

%%% du/dz %%%%%%%%%%%%%%%%

%dudz = gradient(mean_u,h);

%%%%%%% drho/dz %%%%%%%%%%

%drhodz = gradient(mean_rho,h);

%%%%%%%%%%%%%%%%%%%%%%%%%%

Reynolds = mean_u.*den_loc./nu;

V = [Reynolds h];


Rey_up = mean(V(V(:,2)> den_loc*2 & V(:,2)<3*den_loc,1));

Rey_mid = mean(V(V(:,2)< den_loc*2 & V(:,2)>den_loc,1));

Rey_down = mean(V(V(:,2)< 1.5*den_loc,1));

%Rey_down =0;
%%%%%%%%%%%%%%%%%%%%%%%%%%

%Ri = (dudz.^2)./(-9.8*drhodz./mean_rho);


%%%%%%% read image %%%%%%%%%

str = sprintf ("Snap%5.4f.png",time);

[inpict,map]= imread(str); % an indexed color image

%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%parameters into figure %%%%%%%%%%%%%

fig = figure('units','normalized','outerposition',[0 0 1 1]);

% Create a 3x6 tiled layout

t = tiledlayout(7, 10);

t.TileSpacing = 'compact';
t.Padding = 'compact';

nexttile(t, [3, 10]);

%inpict = imresize(inpict,[1220 8192]);
inpict = imresize(inpict,[266 8192]);
imshow(inpict,map);

nexttile(t, [2,2]);

text_str{3} = convertStringsToChars(lines(11));
text_str{2} = convertStringsToChars(lines(12));
text_str{1} = convertStringsToChars(lines(13));
text_str{4} = convertStringsToChars(lines(15));

box_color = {"white","white","white","white"};

imshow(insertText(ones(400,700),[100 300; 100 250; 100 200; 100 150],text_str,FontSize=40,TextBoxColor=box_color, ...
    BoxOpacity=0.9,TextColor="black"))

nexttile(t, [2,2]);

text_str2{1} = convertStringsToChars(lines(1));
text_str2{2} = convertStringsToChars(lines(14));
text_str2{3} = ['Runtime : ' num2str(time)];

%position = [23 373; 35 185; 77 107]; 
box_color = {"white","white","white"};

%imshow(insertText(zeros(200,700),[100 100],'Acc_x = 3.5\n Total Layer Thickness = 0.5','BoxOpacity',0,'FontSize',50,'TextColor','r'))

imshow(insertText(ones(400,700),[100 300; 100 250; 100 200],text_str2,FontSize=40,TextBoxColor=box_color, ...
    BoxOpacity=0.9,TextColor="black"))



nexttile(t, [2, 2]);

plot(1*mean_u,h,'b',LineWidth=2)
% 
hold on
plot(1*(0:0.001:18),den_loc+0*1*(0:0.001:18),LineWidth=2)
hold on
plot(1*(0:0.001:18),2*den_loc+0*1*(0:0.001:18),LineWidth=2)
title('u')
axis square
ylim([0 3*den_loc])
xlim([0 18])

nexttile(t, [2, 2]);
plot(mean_rho,h,'b',LineWidth=2)
hold on
plot(mean_rho,den_loc+0*mean_rho,LineWidth=2)
hold on
plot(mean_rho,2*den_loc+0*mean_rho,LineWidth=2)
title('rho')
axis square
ylim([0 3*den_loc])


nexttile(t, [2, 2]);

plot(log10(mean_mu),h,'b',LineWidth=2)
hold on
plot((-3:0.001:3),den_loc+0*(-3:0.001:3),LineWidth=2)
hold on
plot((-3:0.001:3),2*den_loc+0*(-3:0.001:3),LineWidth=2)
title(strcat('mu'))
xlabel('log_{10}\mu')
ylabel('z')
axis square
ylim([0 3*den_loc])
xlim([-3 3])




nexttile(t, [2, 2]);

plot(log10(nu),h,'b',LineWidth=2)
hold on
plot(log10(nu),den_loc+0*log10(nu),LineWidth=2)
hold on
plot(log10(nu),2*den_loc+0*log10(nu),LineWidth=2)
title('nu')
axis square
xlabel('log_{10}\nu')
ylim([0 3*den_loc])


% nexttile(t, [1, 1]);
% plot(mean_av,h,'b',LineWidth=2)
% % 
% hold on
% plot(mean_av,den_loc+0*mean_av,LineWidth=2)
% hold on
% plot(mean_av,2*den_loc+0*mean_av,LineWidth=2)
% title('av')
% axis square
% ylim([0 3*den_loc])
% 
% 
% 
nexttile(t, [2, 2]);
plot(log10(Reynolds),h,'b',LineWidth=2)
hold on
plot(log10(Reynolds),den_loc+0*log10(Reynolds),LineWidth=2)
hold on
plot(log10(Reynolds),2*den_loc+0*log10(Reynolds),LineWidth=2)
title('Reynolds')
axis square
xlabel('log_{10}Re')
ylim([0 3*den_loc])

nexttile(t, [2, 2]);

Rey_down = round(Rey_down,2);
Rey_mid = round(Rey_mid,2);
Rey_up = round(Rey_up,2);
Ri_up = round(Ri_up,2);
Ri_down = round(Ri_down,2);


text_str3{3} = ['Rey_down:' num2str(Rey_down)];
text_str3{4} = ['Rey_mid:' num2str(Rey_mid)];
text_str3{5} = ['Rey_up:' num2str(Rey_up)];
text_str3{2} = ['Ri_up:' num2str(Ri_up)];
text_str3{1} = ['Ri_down:' num2str(Ri_down)];

box_color = {"white","white","white","white","white"};

imshow(insertText(ones(400,700),[100 300; 100 250; 100 200; 100 150; 100 100 ],text_str3,FontSize=40,TextBoxColor=box_color, ...
    BoxOpacity=0.9,TextColor="black"))


str3 = sprintf ("new_t%5.3f.png",time);
saveas(gca,str3);

F = getframe(fig);

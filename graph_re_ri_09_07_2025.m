function [] = graph_re_ri_09_07_2025 ()

ii = 1;
time=0.1:0.1:3.0;

while ii<=length(time)

    [~,Ri_up(ii),Ri_down(ii),Rey_up(ii),Rey_mid(ii),Rey_down(ii)] = profile_09_07_2025 (time(ii));
    
    ii = ii+1;
end

figure('units','normalized','outerposition',[0 0 1 1])


%Create a 4x4 tiled layout

%t = tiledlayout(4, 4);

t = tiledlayout(2, 4);
%t.TileSpacing = 'compact';
%t.Padding = 'compact';


%nexttile(t, [2, 2]);
%scatter(time,[log10(Ri_down)',log10(Ri_up)'],'filled')
%legend('log_{10}(Ri down)','log_{10}(Ri up)')

nexttile(t, [2, 2]);
%axes('FontSize', 18, 'NextPlot', 'add');
scatter(time,[log10(Rey_up)',log10(Rey_mid)',log10(Rey_down)'],'filled')
legend('log_{10}Rey up','log_{10}Rey mid','log_{10}Rey down','FontSize',18)
xlabel('time(s)','FontSize',18);
ax = gca; 
ax.FontSize = 16;

nexttile(t, [2, 2]);

scatter(time,[Ri_down',Ri_up'],'filled')

hold on 
plot(time,time*0+0.25,'-.','Color', 'k',LineWidth=3)
xlabel('time(s)','FontSize',18);


legend('Ri down','Ri up','Ri = 0.25','FontSize',18)
ax = gca; 
ax.FontSize = 16;

%nexttile(t, [2, 2]);
%scatter(time,[Rey_up',Rey_mid',Rey_down'],'filled')
%legend('Rey up','Rey mid','Rey down')

str3 = sprintf ("Re_Ri_2.png");
saveas(gca,str3);

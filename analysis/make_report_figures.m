%% ========================================================================
%  make_report_figures.m —— 出版级报告图
%  修复: x轴=离plant距离(消除节点编号造成的锯齿); 统一配色; 300dpi导出
%  ========================================================================
clear; clc; close all;
load('scenario1.mat');
load('scenario23.mat');
load('temperature.mat');

%% ===== 统一样式 =====
CS=[0.85 0.15 0.15];   % 供水 红
CR=[0.10 0.35 0.75];   % 回水 蓝
set(0,'defaultAxesFontSize',11);

%% ===== 离 plant 的管长距离 (简单松弛, 无队列) =====
distT=inf(n_nodes,1); distT(1)=0;
for it=1:n_nodes
    for b=1:n_br
        if distT(fn(b))+L(b)<distT(tn(b)), distT(tn(b))=distT(fn(b))+L(b); end
        if distT(tn(b))+L(b)<distT(fn(b)), distT(fn(b))=distT(tn(b))+L(b); end
    end
end
distL=inf(n_nodes,1); distL(1)=0;
for it=1:n_nodes
    for b=1:n_brL
        if distL(fnL(b))+L_loop(b)<distL(tnL(b)), distL(tnL(b))=distL(fnL(b))+L_loop(b); end
        if distL(tnL(b))+L_loop(b)<distL(fnL(b)), distL(fnL(b))=distL(tnL(b))+L_loop(b); end
    end
end
[dT,oT]=sort(distT);
[dL,oL]=sort(distL);

%% ===== Fig: Sc1 压力-距离 =====
figure('Position',[100 100 640 420]);
plot(dT,P_supply(oT)/1e5,'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dT,P_return(oT)/1e5,'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
yline(2.5,'k--'); grid on;
xlabel('distance from plant [m]'); ylabel('pressure [bar]');
title('Scenario 1: pressure profiles');
legend('supply','return','p_{min}','Location','best');
print(gcf,'fig_sc1_pressure.png','-dpng','-r300');

%% ===== Fig: Sc2 压力-距离 =====
figure('Position',[100 100 640 420]);
plot(dL,P_sup2(oL)/1e5,'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dL,P_ret2(oL)/1e5,'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
yline(2.5,'k--'); grid on;
xlabel('distance from plant [m]'); ylabel('pressure [bar]');
title('Scenario 2: pressure profiles');
legend('supply','return','p_{min}','Location','best');
print(gcf,'fig_sc2_pressure.png','-dpng','-r300');

%% ===== Fig: 2.4 压力比较 =====
figure('Position',[100 100 1000 400]);
subplot(1,2,1);
plot(dT,P_supply(oT)/1e5,'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dL,P_sup2(oL)/1e5,'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
yline(2.5,'k--'); grid on;
xlabel('distance [m]'); ylabel('P_{supply} [bar]'); title('2.4 Supply pressure');
legend('Sc1 tree','Sc2 loop','p_{min}');
subplot(1,2,2);
plot(dT,P_return(oT)/1e5,'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dL,P_ret2(oL)/1e5,'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
yline(2.5,'k--'); grid on;
xlabel('distance [m]'); ylabel('P_{return} [bar]'); title('2.4 Return pressure');
legend('Sc1 tree','Sc2 loop','p_{min}');
print(gcf,'fig_compare_pressure.png','-dpng','-r300');

%% ===== Fig: 2.8 温度比较 =====
figure('Position',[100 100 1000 400]);
subplot(1,2,1);
plot(dL,Tsup2(oL),'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dL,Tsup3(oL),'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
grid on; xlabel('distance [m]'); ylabel('T_{supply} [°C]'); title('2.8 Supply temperature');
legend('Sc2 100%','Sc3 25%');
subplot(1,2,2);
plot(dL,Tret2(oL),'-o','Color',CS,'MarkerFaceColor',CS,'MarkerSize',4); hold on;
plot(dL,Tret3(oL),'-s','Color',CR,'MarkerFaceColor',CR,'MarkerSize',4);
grid on; xlabel('distance [m]'); ylabel('T_{return} [°C]'); title('2.8 Return temperature');
legend('Sc2 100%','Sc3 25%');
print(gcf,'fig_compare_temp.png','-dpng','-r300');

fprintf('已导出 4 张 300dpi PNG\n');
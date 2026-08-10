%% ========================================================================
%  题目 2.9: Annual Duration Curve
%  ========================================================================
clear; clc; close all;

%% ===== 参数 =====
k_bld=0.85; T_in=20; T_design=-8; T_bal=16;
A_grp=20; B_grp=30;
Vol_User=[231.1,395-A_grp,315.1,386.6-B_grp,516.8+2*A_grp,151.3,...
          470.6+B_grp,268.9+B_grp,37.8,651.3-B_grp,437+2*A_grp,...
          382.4-B_grp,100.8+B_grp,403.4-A_grp]*1000;
Q_des=sum(k_bld*Vol_User*(T_in-T_design));

%% ===== 假定年外部温度 (正弦) =====
hours=1:8760;
T_mean=13.5; T_amp=21.5;
T_ext=T_mean - T_amp*cos(2*pi*(hours-1)/8760);

%% ===== 需求参数化 + 线性热损失 =====
Q_load=max(0, Q_des*(T_bal-T_ext)/(T_bal-T_design));
alpha_loss=0.10;
Q_total=Q_load*(1+alpha_loss);

%% ===== 持续曲线 (降序) =====
Q_load_s=sort(Q_load,'descend');
Q_total_s=sort(Q_total,'descend');

%% ===== 年能耗 (GWh) =====
E_load=sum(Q_load)/1e9;
E_total=sum(Q_total)/1e9;
FLH=E_load*1e3/(Q_des/1e6);
fprintf('设计负荷 = %.3f MW\n', Q_des/1e6);
fprintf('年供热能耗 = %.1f GWh\n', E_load);
fprintf('年热损失 = %.1f GWh (%.0f%%)\n', E_total-E_load, alpha_loss*100);
fprintf('年总能耗 = %.1f GWh\n', E_total);
fprintf('满负荷等效小时 = %.0f h\n', FLH);

%% ===== 图1: 假定温度剖面 =====
figure;
plot(hours,T_ext,'k-','LineWidth',1.2); hold on;
yline(T_bal,'b--'); yline(T_design,'r--'); yline(T_in,'g--');
xlabel('Hour of year'); ylabel('T_{ext} [°C]');
title('Assumed annual external temperature profile');
legend('T_{ext}','T_{bal}=16','T_{des}=-8','T_{in}=20'); grid on;

%% ===== 图2: 年持续曲线 =====
figure;
plot(hours,Q_load_s/1e6,'b-','LineWidth',1.5); hold on;
plot(hours,Q_total_s/1e6,'r-','LineWidth',1.5);
xlabel('Hours [h]'); ylabel('Thermal Load [MW]');
title('Annual Duration Curve (2.9)');
legend('用户需求','总需求(含热损失)','Location','best'); grid on;

save('annual_curve.mat','Q_load_s','Q_total_s','E_load','E_total','FLH');
fprintf('已保存 annual_curve.mat\n');
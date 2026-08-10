%% 题目 2.4: 比较 Scenario 1 和 Scenario 2 的压力
clear; clc; close all;
load('scenario1.mat');
load('scenario23.mat');
figure('Position',[100 100 1000 450]);
subplot(1,2,1);
plot(1:n_nodes,P_supply/1e5,'ro-','LineWidth',1.2); hold on;
plot(1:n_nodes,P_sup2/1e5,'bs-','LineWidth',1.2); grid on;
yline(2.5,'k--');
xlabel('Node'); ylabel('P_{supply} [bar]'); title('供水压力比较 (2.4)');
legend('Sc1 Tree','Sc2 Loop','P_{min}');
subplot(1,2,2);
plot(1:n_nodes,P_return/1e5,'ro-','LineWidth',1.2); hold on;
plot(1:n_nodes,P_ret2/1e5,'bs-','LineWidth',1.2); grid on;
yline(2.5,'k--');
xlabel('Node'); ylabel('P_{return} [bar]'); title('回水压力比较 (2.4)');
legend('Sc1 Tree','Sc2 Loop','P_{min}');
fprintf('已生成 2.4 压力比较图\n');
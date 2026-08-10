%% ========================================================================
%  Scenario 1: Tree (WITHOUT Dashed) —— 纯线性代数, 无迭代无BFS
%  题目 2.1(管径) + 2.2(泵压升/流量/压力)   Group 9: A=20, B=30
%  ========================================================================
clear; clc; close all;

%% ===== 题目给定参数 =====
k_bld=0.85; T_in=20; T_out=-8; dT_user=45;
cp=4185; rho=990; f=0.014; v_max=1.5;

P_min=2.5e5; dP_user=2e5; P_ref=2.5e5;   % 回水参考压力=题目下限(约束激活)

%% ===== Group 9 用户数据 =====
A_grp=20; B_grp=30;
User_nodes=[8,13,14,15,17,19,20,21,22,23,24,25,26,27];
Vol_User=[231.1,395-A_grp,315.1,386.6-B_grp,516.8+2*A_grp,151.3,...
          470.6+B_grp,268.9+B_grp,37.8,651.3-B_grp,437+2*A_grp,...
          382.4-B_grp,100.8+B_grp,403.4-A_grp]*1000;
Q_user=k_bld*Vol_User*(T_in-T_out);
m_user=Q_user/(cp*dT_user);
m_plant=sum(m_user);
fprintf('总热负荷: %.3f MW | 总流量: %.2f kg/s\n\n', sum(Q_user)/1e6, m_plant);

%% ===== 树状拓扑 (26条): [from,to,L,Beta]  代码节点=原始+1 =====
edges=[
  1  2  660 2.6;   % 0-1
  2  3  260 4.0;   % 1-2
  3  4  500 4.3;   % 2-3
  4  5  100 4.0;   % 3-4
  5  6  380 4.0;   % 4-5
  6  7  400 4.3;   % 5-6
  7  8  140 2.0;   % 6-7
  10 9  180 3.8;   % 8-9
  11 10  60 4.0;   % 9-10 (br9)
  3  11 360 4.0;   % 2-10
  10 12 180 4.0;   % 9-11
  12 13 160 2.9;   % 11-12
  12 14 120 2.9;   % 11-13
  18 15 720 2.0;   % 17-14
  11 16 330 4.9;   % 10-15
  5  17 240 2.9;   % 4-16
  6  18 180 4.3;   % 5-17
  2  19  20 2.0;   % 1-18
  3  20  20 2.0;   % 2-19
  11 21  20 2.0;   % 10-20
  4  22  20 2.0;   % 3-21
  5  23  20 2.0;   % 4-22
  6  24  50 2.0;   % 5-23
  7  25  50 2.0;   % 6-24
  16 26  50 2.0;   % 15-25
  9  27  70 2.0];  % 8-26
n_nodes=27; n_br=26;
fn=edges(:,1); tn=edges(:,2); L=edges(:,3); Beta=edges(:,4);

%% ===== 关联矩阵 =====
A=zeros(n_nodes,n_br);
for b=1:n_br
    A(fn(b),b)=1; A(tn(b),b)=-1;
end
if rank(A)<n_nodes-1, error('拓扑有误'); end

%% ===== 流量: 直接求解 =====
q=zeros(n_nodes,1); q(1)=m_plant; q(User_nodes)=-m_user';
G=A(2:end,:)\q(2:end);
fprintf('质量守恒残差: %.2e kg/s\n', max(abs(A*G-q)));

%% ===== 管径选择 (2.1) =====
D_req=sqrt(4*G./(pi*rho*v_max))*1000;
Dc=[50,75,100,125,250,300,350,400,450,500,600,800];
DN=zeros(n_br,1);
for b=1:n_br
    ix=find(Dc>=D_req(b),1);
    if isempty(ix), DN(b)=Dc(end); else, DN(b)=Dc(ix); end
end
DN(9)=400;   % br9(9-10): 环网工况需≥352.9mm, 升至400

%% ===== 压降 =====
Sc=pi*(DN*1e-3).^2/4;
F=(f*L./(DN*1e-3)+Beta)./(2*rho*Sc.^2);
dp=F.*G.^2;

%% ===== 压力: 一次线性求解 (无BFS) =====
% 回水: P_fn - P_tn = -dp  =>  A'*P = -dp, 固定 P(1)=P_ref
P_return=zeros(n_nodes,1);
P_return(2:end)=A(2:end,:)'\(-dp-A(1,:)'*P_ref);
P_return(1)=P_ref;
% 泵压升: 最不利用户压差=2bar
path_dp=P_return-P_ref;
[maxdp,crit]=max(path_dp(User_nodes));
dp_pump=2*maxdp+dP_user;
% 供水: 镜像
P_supply=dp_pump+2*P_ref-P_return;

fprintf('泵压升: %.3f bar | 最不利用户 Node %d\n', dp_pump/1e5, User_nodes(crit));
fprintf('min(P_sup)=%.3f | min(P_ret)=%.3f | min(用户压差)=%.3f bar\n\n',...
        min(P_supply)/1e5, min(P_return)/1e5,...
        min(P_supply(User_nodes)-P_return(User_nodes))/1e5);

%% ===== 绘图 + 保存 =====
figure;
plot(1:n_nodes,P_supply/1e5,'ro-','LineWidth',1.2); hold on;
plot(1:n_nodes,P_return/1e5,'bs-','LineWidth',1.2);
yline(2.5,'k--'); grid on;
xlabel('Node'); ylabel('P [bar]'); title('Scenario 1: Tree');
legend('Supply','Return','P_{min}');
save('scenario1.mat','G','DN','dp','F','L','Beta','fn','tn','A','q',...
     'P_supply','P_return','dp_pump','path_dp','User_nodes','m_user','m_plant',...
     'Vol_User','Q_user','edges','n_nodes','n_br','Sc','D_req');
fprintf('已保存 scenario1.mat\n');
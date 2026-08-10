%% ========================================================================
%  Scenario 2 & 3 温度 —— 题目 2.5 / 2.7 / 2.8
%  ========================================================================
clear; clc; close all;
load('scenario23.mat');

%% ===== 热参数 =====
cp=4185; T_plant=115; T_ground=15; dT_user=45;
lam=0.03; t_ins=0.005;
D_m=DN_loop*1e-3;
U=2*pi*lam./log((D_m+2*t_ins)./D_m);

%% ===== 温度计算 =====
[Tsup2,Tret2]=calc_temp(G2,fnL,tnL,L_loop,U,cp,T_plant,T_ground,dT_user,User_nodes,n_nodes,n_brL);
[Tsup3,Tret3]=calc_temp(G3,fnL,tnL,L_loop,U,cp,T_plant,T_ground,dT_user,User_nodes,n_nodes,n_brL);

fprintf('===== Scenario 2 温度 (2.5) =====\n');
fprintf('供水 [%.2f, %.2f] | 回水 [%.2f, %.2f] °C\n',min(Tsup2),max(Tsup2),min(Tret2),max(Tret2));
fprintf('===== Scenario 3 温度 (2.7) =====\n');
fprintf('供水 [%.2f, %.2f] | 回水 [%.2f, %.2f] °C\n',min(Tsup3),max(Tsup3),min(Tret3),max(Tret3));
fprintf('===== 2.8 比较 =====\n');
fprintf('末端用户%d: Sc2=%.2f°C  Sc3=%.2f°C (流量小→温降大)\n',...
        User_nodes(end), Tsup2(User_nodes(end)), Tsup3(User_nodes(end)));

%% ===== 绘图 =====
figure('Position',[100 100 1000 700]);
subplot(2,2,1);
plot(1:n_nodes,Tsup2,'r*-','LineWidth',1.2); hold on;
plot(1:n_nodes,Tsup3,'b*-','LineWidth',1.2); grid on;
xlabel('Node'); ylabel('T_{supply} [°C]'); title('供水温度 (2.8)'); legend('Sc2','Sc3');
subplot(2,2,2);
plot(1:n_nodes,Tret2,'r*-','LineWidth',1.2); hold on;
plot(1:n_nodes,Tret3,'b*-','LineWidth',1.2); grid on;
xlabel('Node'); ylabel('T_{return} [°C]'); title('回水温度 (2.8)'); legend('Sc2','Sc3');
subplot(2,2,3);
bar([Tsup2(User_nodes),Tsup3(User_nodes)]); grid on;
set(gca,'XTickLabel',User_nodes); ylabel('°C'); title('用户供水温度'); legend('Sc2','Sc3');
subplot(2,2,4);
bar([Tret2(User_nodes),Tret3(User_nodes)]); grid on;
set(gca,'XTickLabel',User_nodes); ylabel('°C'); title('用户回水温度'); legend('Sc2','Sc3');

save('temperature.mat','Tsup2','Tret2','Tsup3','Tret3');
fprintf('已保存 temperature.mat\n');

%% ================= 温度计算 (沿管扫描, 无队列) =================
function [Tsup,Tret]=calc_temp(G,fn,tn,L,U,cp,T_plant,T_gnd,dT_u,User_nodes,n_nodes,n_br)
    Tsup=T_plant*ones(n_nodes,1);
    for iter=1:500
        Told=Tsup;
        Tsum=zeros(n_nodes,1); Wsum=zeros(n_nodes,1);
        for b=1:n_br
            if abs(G(b))<1e-9, continue; end
            if G(b)>0, a=fn(b); c=tn(b); else, a=tn(b); c=fn(b); end
            m=abs(G(b));
            Tout=T_gnd+(Tsup(a)-T_gnd)*exp(-U(b)*L(b)/(m*cp));
            Tsum(c)=Tsum(c)+m*Tout; Wsum(c)=Wsum(c)+m;
        end
        for i=1:n_nodes
            if Wsum(i)>1e-9, Tsup(i)=Tsum(i)/Wsum(i); end
        end
        Tsup(1)=T_plant;
        if max(abs(Tsup-Told))<1e-8, break; end
    end
    Tret=zeros(n_nodes,1);
    for u=1:numel(User_nodes)
        Tret(User_nodes(u))=Tsup(User_nodes(u))-dT_u;
    end
    for iter=1:500
        Told=Tret;
        Tsum=zeros(n_nodes,1); Wsum=zeros(n_nodes,1);
        for b=1:n_br
            if abs(G(b))<1e-9, continue; end
            if G(b)>0, a=tn(b); c=fn(b); else, a=fn(b); c=tn(b); end
            m=abs(G(b));
            Tout=T_gnd+(Tret(a)-T_gnd)*exp(-U(b)*L(b)/(m*cp));
            Tsum(c)=Tsum(c)+m*Tout; Wsum(c)=Wsum(c)+m;
        end
        for i=1:n_nodes
            if Wsum(i)>1e-9 && ~ismember(i,User_nodes), Tret(i)=Tsum(i)/Wsum(i); end
        end
        for u=1:numel(User_nodes)
            Tret(User_nodes(u))=Tsup(User_nodes(u))-dT_u;
        end
        if max(abs(Tret-Told))<1e-8, break; end
    end
end
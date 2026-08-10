%% ========================================================================
%  Scenario 2 & 3: Loop (WITH Dashed) —— SIMPLE (精确动量更新)
%  题目 2.3(Sc2) + 2.6(Sc3)
%  ========================================================================
clear; clc; close all;
load('scenario1.mat');

%% ===== 题目参数 =====
rho=990; f=0.014; v_max=1.5;
P_min=2.5e5; dP_user=2e5;

%% ===== 添加 3 条虚线 [from,to,L,Beta] =====
edges_dashed=[
  7  9  300 4.0;   % 6-8
  4  18 400 4.0;   % 3-17
  2  16 380 4.0];  % 1-15
DN_dashed=[500;500;500];   % 虚线管径(备用路径)

%% ===== 合并环网 (29条) =====
edges_loop=[edges; edges_dashed];
Beta_loop=[Beta; edges_dashed(:,4)];
L_loop   =[L; edges_dashed(:,3)];
DN_loop  =[DN; DN_dashed];
n_brL=size(edges_loop,1);
fnL=edges_loop(:,1); tnL=edges_loop(:,2);

%% ===== 关联矩阵 + 阻力 =====
AL=zeros(n_nodes,n_brL);
for b=1:n_brL, AL(fnL(b),b)=1; AL(tnL(b),b)=-1; end
fprintf('环网秩=%d (应为%d)\n', rank(AL), n_nodes-1);
if rank(AL)<n_nodes-1, error('环网拓扑有误'); end
ScL=pi*(DN_loop*1e-3).^2/4;
FL=(f*L_loop./(DN_loop*1e-3)+Beta_loop)./(2*rho*ScL.^2);

%% ===== Scenario 2: 100% =====
q2=zeros(n_nodes,1); q2(1)=m_plant; q2(User_nodes)=-m_user';
G_init=[G; 0.05*m_plant; 0.05*m_plant; 0.05*m_plant];
[G2,Ps2,hist2,it2]=simple_solve(AL,FL,q2,n_nodes,n_brL,0.3,0.7,1e-9,20000,1,0,G_init);
[dp_pump2,P_sup2,P_ret2,res2]=post_process(G2,Ps2,AL,FL,q2,User_nodes,dP_user);
fprintf('\n===== Scenario 2 (100%%) =====\n');
fprintf('SIMPLE收敛于 %d 次 | 泵压升=%.3f bar\n', it2, dp_pump2/1e5);
fprintf('质量残差=%.3e | 动量残差=%.3e\n', res2.mass, res2.mom);
fprintf('min(P_sup)=%.3f | min(P_ret)=%.3f | min(用户压差)=%.3f bar\n',...
        min(P_sup2)/1e5, min(P_ret2)/1e5,...
        min(P_sup2(User_nodes)-P_ret2(User_nodes))/1e5);

%% ===== Scenario 3: 25% =====
q3=0.25*q2;
[G3,Ps3,hist3,it3]=simple_solve(AL,FL,q3,n_nodes,n_brL,0.3,0.7,1e-9,20000,1,0,0.25*G_init);
[dp_pump3,P_sup3,P_ret3,res3]=post_process(G3,Ps3,AL,FL,q3,User_nodes,dP_user);
fprintf('\n===== Scenario 3 (25%%) =====\n');
fprintf('SIMPLE收敛于 %d 次 | 泵压升=%.3f bar\n', it3, dp_pump3/1e5);
fprintf('质量残差=%.3e | 动量残差=%.3e\n', res3.mass, res3.mom);
fprintf('min(P_sup)=%.3f | min(P_ret)=%.3f | min(用户压差)=%.3f bar\n',...
        min(P_sup3)/1e5, min(P_ret3)/1e5,...
        min(P_sup3(User_nodes)-P_ret3(User_nodes))/1e5);

%% ===== 流速诊断 =====
v2=abs(G2)./(rho*ScL); v3=abs(G3)./(rho*ScL);
fprintf('\nSc2 max流速=%.3f | Sc3 max流速=%.3f m/s (需≤%.1f)\n',max(v2),max(v3),v_max);
if max(v2)>v_max, warning('Sc2 有分支超限'); end
fprintf('虚线流量(Sc2): %.2f / %.2f / %.2f kg/s\n', G2(27), G2(28), G2(29));

%% ===== 绘图 =====
figure('Position',[100 100 1150 450]);
subplot(1,3,1);
semilogy(hist2,'b-','LineWidth',1.5); hold on;
semilogy(hist3,'r-','LineWidth',1.5); grid on;
xlabel('iteration'); ylabel('max|ΔG|');
title('SIMPLE 收敛 (残差检查)'); legend('Sc2','Sc3');
subplot(1,3,2);
plot(P_sup2/1e5,'ro-','LineWidth',1.2); hold on;
plot(P_ret2/1e5,'bs-','LineWidth',1.2);
yline(2.5,'k--'); grid on;
xlabel('Node'); ylabel('P [bar]'); title('Scenario 2');
legend('Supply','Return','P_{min}');
subplot(1,3,3);
plot(P_sup3/1e5,'ro-','LineWidth',1.2); hold on;
plot(P_ret3/1e5,'bs-','LineWidth',1.2);
yline(2.5,'k--'); grid on;
xlabel('Node'); ylabel('P [bar]'); title('Scenario 3');
legend('Supply','Return','P_{min}');

save('scenario23.mat','G2','G3','Ps2','Ps3','P_sup2','P_ret2','P_sup3','P_ret3',...
     'dp_pump2','dp_pump3','AL','FL','edges_loop','Beta_loop','L_loop','DN_loop',...
     'ScL','fnL','tnL','n_brL','hist2','hist3','res2','res3','q2','q3',...
     'User_nodes','m_user','m_plant','n_nodes');
fprintf('\n已保存 scenario23.mat\n');

%% ================= SIMPLE 求解器 (精确动量更新) =================
function [G,P,hist,iter]=simple_solve(A,F,q,n_nodes,n_br,ap,aG,tol,max_it,ref,P_ref,G_init)
    G=G_init; P=P_ref*ones(n_nodes,1); hist=[];
    for it=1:max_it
        dPm=A'*P;
        Gnew=sign(dPm).*sqrt(abs(dPm)./F);      % 动量方程解析解
        G=aG*Gnew+(1-aG)*G;
        mr=A*G-q; mr(ref)=0;
        R=F.*abs(G); R(R<1e-8)=1e-8;
        H=A*diag(1./R)*A';
        H(ref,:)=0; H(:,ref)=0; H(ref,ref)=1;
        b=-mr; b(ref)=0;
        Pp=H\b; Pp(ref)=0;
        Gp=(1./R).*(A'*Pp);
        P=P+ap*Pp; P(ref)=P_ref;
        G=G+aG*Gp;
        hist=[hist; max(abs(Gp))];
        if any(~isfinite(G))||any(~isfinite(P))||max(abs(G))>1e8
            iter=it; return;
        end
        if max(abs(Gp))<tol && max(abs(Pp))<tol && max(abs(A*G-q))<1e-7
            iter=it; return;
        end
    end
    iter=max_it;
end

%% ================= 后处理 =================
function [dp_pump,P_supply,P_return,res]=post_process(G,Ps,A,F,q,User_nodes,dP_user)
    P_ref_ret=2.5e5;
    res.mass=max(abs(A*G-q));
    res.mom=max(abs(A'*Ps-F.*G.*abs(G)));
    [Ps_min,~]=min(Ps(User_nodes));
    dp_pump=dP_user-2*Ps_min;
    P_supply=(P_ref_ret+dp_pump)+Ps;
    P_return=P_ref_ret-Ps;
end
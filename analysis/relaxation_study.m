%% ========================================================================
%  松弛因子敏感性分析 —— 最终完整版 (直接覆盖运行)
%  依赖: scenario1.mat, scenario23.mat
%  ========================================================================
clear; clc; close all;

%% ===== 加载数据 =====
load('scenario1.mat');            % G (树状流量), m_plant
S=load('scenario23.mat');
AL=S.AL; FL=S.FL; q2=S.q2;
n_nodes=S.n_nodes; n_brL=S.n_brL;
G_ref=S.G2;

dP_user=2e5;
tol=1e-9; max_it=20000;           % 大预算, 给保守组合足够迭代

%% ===== 组合 =====
comb=[0.1 1.0; 0.3 0.7; 0.5 0.5; 0.7 0.3; 0.9 0.1; 1.0 1.0];
names={'0.1/1.0 (orig.)','0.3/0.7 (adopt.)','0.5/0.5',...
       '0.7/0.3','0.9/0.1','1.0/1.0'};
G_init=[G; 0.05*m_plant; 0.05*m_plant; 0.05*m_plant];

%% ===== 逐组运行 =====
nC=size(comb,1);
iters=zeros(nC,1); convflag=false(nC,1); hists=cell(nC,1); pumps=nan(nC,1);
fprintf('==============================================================\n');
fprintf(' alpha_p alpha_G  iter   final_res    conv   pump[bar]  max|dG|\n');
fprintf('==============================================================\n');
for c=1:nC
    ap=comb(c,1); aG=comb(c,2);
    [Gc,Pc,hc,itc]=simple_solve(AL,FL,q2,n_nodes,n_brL,ap,aG,tol,max_it,1,0,G_init);
    iters(c)=itc; hists{c}=hc;
    % 收敛与否用"真实质量残差"判定 (防假收敛)
    convflag(c)=(itc<max_it) && all(isfinite(hc)) && max(abs(AL*Gc-q2))<1e-6;
    if convflag(c)
        dG=max(abs(Gc-G_ref));
        [Ps_min,~]=min(Pc(S.User_nodes));
        pumps(c)=(dP_user-2*Ps_min)/1e5;
        fprintf('  %4.1f    %4.1f   %6d  %.2e   YES    %.3f     %.1e\n',...
                ap,aG,itc,hc(end),pumps(c),dG);
    else
        fprintf('  %4.1f    %4.1f   %6d  %.2e   NO      ---      (diverged)\n',...
                ap,aG,itc,hc(end));
    end
end
fprintf('==============================================================\n');

%% ===== 图1: 迭代次数柱状图 (发散组红色) =====
figure('Position',[100 100 720 420]);
bar(iters,0.6,'FaceColor',[0.25 0.55 0.8]); hold on;
itD=iters; itD(convflag)=NaN;
bar(itD,0.6,'FaceColor',[0.85 0.2 0.2]);
set(gca,'XTickLabel',names,'XTickLabelRotation',25,'FontSize',10);
ylabel('iterations to convergence');
title('Effect of under-relaxation factors on SIMPLE convergence');
legend('converged','diverged','Location','northwest'); grid on;

%% ===== 图2: 收敛曲线 (log, 裁x轴) =====
figure('Position',[100 100 900 500]); hold on;
cols=[0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; ...
      0.49 0.18 0.56; 0.47 0.67 0.19; 0.55 0.55 0.55];
sty={'-','-','-','-','-','--'};
for c=1:nC
    hp=clean_hist(hists{c});
    plot(1:numel(hp),hp,'LineWidth',1.6,'Color',cols(c,:),'LineStyle',sty{c});
end
set(gca,'YScale','log');
xlim([1 1200]); ylim([1e-12 1e4]);
xlabel('iteration'); ylabel('max|ΔG| [kg/s]');
title('SIMPLE convergence histories');
legend(names,'Location','northeast'); grid on;

save('relaxation_study.mat','comb','iters','convflag','pumps');
fprintf('已保存 relaxation_study.mat\n');

%% ================= SIMPLE 求解器 (精确动量更新版) =================
function [G,P,hist,iter]=simple_solve(A,F,q,n_nodes,n_br,ap,aG,tol,max_it,ref,P_ref,G_init)
    G=G_init; P=P_ref*ones(n_nodes,1); hist=[];
    for it=1:max_it
        % 动量方程直接解析求解 (不再用边际收敛的内迭代)
        dPm=A'*P;
        Gnew=sign(dPm).*sqrt(abs(dPm)./F);
        G=aG*Gnew+(1-aG)*G;

        mr=A*G-q; mr(ref)=0;                        % 质量残差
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
            iter=it; return;                        % 发散保护
        end
        if max(abs(Gp))<tol && max(abs(Pp))<tol && max(abs(A*G-q))<1e-7
            iter=it; return;                        % 真收敛
        end
    end
    iter=max_it;
end

%% ================= 切尾巴函数 =================
function hp=clean_hist(hc)
    hp=hc(isfinite(hc));
    for i=2:numel(hp)
        if hp(i) > 10*hp(i-1)        % 残差抬头 = 发散起点, 切掉
            hp=hp(1:i-1);
            break;
        end
    end
    hp(hp<1e-12)=NaN;
end
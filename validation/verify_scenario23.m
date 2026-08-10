function verify_scenario23()
%% Scenario 2 & 3 验证 (结构体load, 避免 hist3 撞内置函数)
    S=load('scenario23.mat');
    T=load('temperature.mat');
    res2=S.res2; res3=S.res3;
    hist2d=S.hist2; hist3d=S.hist3;
    P_sup2=S.P_sup2; P_ret2=S.P_ret2;
    P_sup3=S.P_sup3; P_ret3=S.P_ret3;
    User_nodes=S.User_nodes;
    G2=S.G2; G3=S.G3; ScL=S.ScL;
    dp_pump2=S.dp_pump2; dp_pump3=S.dp_pump3;
    Tsup2=T.Tsup2; Tret2=T.Tret2;
    Tsup3=T.Tsup3; Tret3=T.Tret3;

    rho=990; v_max=1.5; P_min=2.5e5; dP_user=2e5;
    n2=numel(hist2d); r2=hist2d(n2);
    n3=numel(hist3d); r3=hist3d(n3);

    fprintf('========================================\n');
    fprintf('   Scenario 2 & 3 (环网) 验证报告\n');
    fprintf('========================================\n');
    fprintf('[1] 质量残差: Sc2=%.2e[%s] Sc3=%.2e[%s]\n',...
        res2.mass, pf(res2.mass<1e-6), res3.mass, pf(res3.mass<1e-6));
    fprintf('[2] 动量残差: Sc2=%.2e[%s] Sc3=%.2e[%s]\n',...
        res2.mom, pf(res2.mom<1e-3), res3.mom, pf(res3.mom<1e-3));
    fprintf('[3] 收敛: Sc2=%d次[%s] Sc3=%d次[%s]\n',...
        n2, pf(r2<1e-6), n3, pf(r3<1e-6));
    tol_p=1e-3;
    du2=P_sup2(User_nodes)-P_ret2(User_nodes);
    du3=P_sup3(User_nodes)-P_ret3(User_nodes);
    fprintf('[4] Sc2: P_sup=%.3f[%s] P_ret=%.3f[%s] 压差=%.3f[%s]\n',...
        min(P_sup2)/1e5, pf(min(P_sup2)>=P_min), min(P_ret2)/1e5, pf(min(P_ret2)>=P_min),...
        min(du2)/1e5, pf(min(du2)>=dP_user-tol_p));
    fprintf('    Sc3: P_sup=%.3f[%s] P_ret=%.3f[%s] 压差=%.3f[%s]\n',...
        min(P_sup3)/1e5, pf(min(P_sup3)>=P_min), min(P_ret3)/1e5, pf(min(P_ret3)>=P_min),...
        min(du3)/1e5, pf(min(du3)>=dP_user-tol_p));
    v2=abs(G2)./(rho*ScL); v3=abs(G3)./(rho*ScL);
    fprintf('[5] 流速: Sc2=%.3f[%s] Sc3=%.3f[%s]\n',...
        max(v2), pf(max(v2)<=v_max), max(v3), pf(max(v3)<=v_max));
    fric2=dp_pump2-dP_user; fric3=dp_pump3-dP_user;
    fprintf('[6] 平方律: 比值=%.4f (理论0.0625) [%s]\n',...
        fric3/fric2, pf(abs(fric3/fric2-0.0625)<0.01));
    dT2=Tsup2(User_nodes)-Tret2(User_nodes);
    dT3=Tsup3(User_nodes)-Tret3(User_nodes);
    fprintf('[7] 温差: Sc2=[%.3f,%.3f][%s] Sc3=[%.3f,%.3f][%s]\n',...
        min(dT2),max(dT2), pf(max(abs(dT2-45))<0.1),...
        min(dT3),max(dT3), pf(max(abs(dT3-45))<0.1));
    fprintf('========================================\n');

    figure;
    semilogy(hist2d,'b-','LineWidth',1.5); hold on;
    semilogy(hist3d,'r-','LineWidth',1.5); grid on;
    yline(1e-6,'k--');
    xlabel('iteration'); ylabel('残差');
    title('SIMPLE 收敛验证'); legend('Sc2','Sc3','tol');
end

function s=pf(c)
    if c, s='PASS'; else, s='FAIL'; end
end
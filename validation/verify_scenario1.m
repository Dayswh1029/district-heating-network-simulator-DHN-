function verify_scenario1()
%% Scenario 1 验证 (无遍历: 用户是叶子节点, 直接 find)
    load('scenario1.mat');
    rho=990; v_max=1.5; P_min=2.5e5; dP_user=2e5; tol_p=1e-3;
    fprintf('========================================\n');
    fprintf('   Scenario 1 (树状网络) 验证报告\n');
    fprintf('========================================\n');
    fprintf('[1] 节点守恒 max|A*G-q| = %.2e  [%s]\n', max(abs(A*G-q)), pf(max(abs(A*G-q))<1e-6));
    fprintf('[2] |G(1)-Sum(m_user)| = %.2e  [%s]\n', abs(G(1)-sum(m_user)), pf(abs(G(1)-sum(m_user))<1e-6));
    err=0;
    for u=1:numel(User_nodes)
        b=find(fn==User_nodes(u)|tn==User_nodes(u));
        err=max(err, abs(G(b)-m_user(u)));
    end
    fprintf('[3] 用户支管流量误差 = %.2e  [%s]\n', err, pf(err<1e-6));
    du=P_supply(User_nodes)-P_return(User_nodes);
    fprintf('[4] min(P_sup)=%.3f[%s] min(P_ret)=%.3f[%s] min压差=%.3f[%s]\n',...
        min(P_supply)/1e5, pf(min(P_supply)>=P_min),...
        min(P_return)/1e5, pf(min(P_return)>=P_min),...
        min(du)/1e5, pf(min(du)>=dP_user-tol_p));
    v=abs(G)./(rho*Sc);
    fprintf('[5] max v=%.3f (需≤%.1f) [%s]\n', max(v), v_max, pf(max(v)<=v_max));
    fprintf('========================================\n');
    figure; bar([G,G],0.8); xlabel('Branch'); ylabel('kg/s');
    title('Scenario 1: branch flow rates'); grid on;
end

function s=pf(c)
    if c, s='PASS'; else, s='FAIL'; end
end
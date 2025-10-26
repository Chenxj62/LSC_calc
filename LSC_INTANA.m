% 对比Phi(0,0,0) sigr vs sigz：原始三重积分 vs 对q数值积分 vs 闭式解析解
clear; clc;
close all;

% 物理常数
epsilon0 = 8.854e-12;
Ne = 1e10;
sigz = 1e-2;  % 固定 σz = 10 mm

% 改变 σr/σz 的比值
sigr_sigz_ratios = linspace(1e-4, 1e-3, 10);

fprintf('三种方法对比：原始三重积分 vs 对q数值积分 vs 闭式解析解\n');
fprintf('固定 σz = %.2e m = %.1f mm, Ne = %.2e\n', sigz, sigz*1e3, Ne);
fprintf('====================================================================================================\n');
fprintf('σr/σz\t  σr(mm)  原始积分\t\t对q数值积分\t\t闭式解析解\t\t误差1\t  误差2\t    时间比\n');
fprintf('----------------------------------------------------------------------------------------------------\n');

results_original = zeros(size(sigr_sigz_ratios));
results_q_integral = zeros(size(sigr_sigz_ratios));
results_closed = zeros(size(sigr_sigz_ratios));
time_original = zeros(size(sigr_sigz_ratios));
time_q_integral = zeros(size(sigr_sigz_ratios));
time_closed = zeros(size(sigr_sigz_ratios));

for idx = 1:length(sigr_sigz_ratios)
    ratio = sigr_sigz_ratios(idx);
    sigr = ratio * sigz;
    sigx = sigr;
    sigy = sigr;
    
    fprintf('%.6f  %.4f   ', ratio, sigr*1e3);
    
    %% 方法1: 原始三重积分电势法
    tic;
    norm_const = Ne / ((2*pi)^(3/2) * sigx * sigy * sigz);
    
    integrand_original = @(x, y, z) norm_const .* ...
        exp(-x.^2./(2*sigx^2) - y.^2./(2*sigy^2) - z.^2./(2*sigz^2)) ./ ...
        (4*pi*epsilon0 .* sqrt(x.^2 + y.^2 + z.^2 + 1e-20));
    
    x_range = 4 * sigx;
    y_range = 4 * sigy;
    z_range = 4 * sigz;
    
    try
        phi_original = integral3(integrand_original, ...
                              -x_range, x_range, ...
                              -y_range, y_range, ...
                              -z_range, z_range, ...
                              'AbsTol', 1e-12, 'RelTol', 1e-5, ...
                              'Method', 'iterated');
        time_original(idx) = toc;
        results_original(idx) = phi_original;
        fprintf('%.8e\t', phi_original);
    catch ME
        time_original(idx) = NaN;
        results_original(idx) = NaN;
        fprintf('(失败)\t\t\t');
    end
    
    %% 方法2: 对q数值积分
    tic;
    integrand_q = @(q) 1 ./ sqrt((2*sigx^2+q).*(2*sigy^2+q).*(2*sigz^2+q));
    I_q = integral(integrand_q,0, Inf, 'AbsTol', 1e-15, 'RelTol', 1e-10);
    phi_q = Ne / (4*pi*epsilon0*sqrt(pi)) * I_q;
    time_q_integral(idx) = toc;
    results_q_integral(idx) = phi_q;
    fprintf('%.8e\t', phi_q);
    
    %% 方法3: 闭式解析解
    % I = [1/√(b-a)] × ln[(√b + √(b-a))/(√b - √(b-a))]
    % 其中 a = 2σr², b = 2σz²
    
    tic;
    a = 2*sigr^2;
    b = 2*sigz^2;
    
    if b > a  % σz > σr (我们的情况)
        sqrt_b = sqrt(b);
        sqrt_b_minus_a = sqrt(b - a);
        
        % 使用 ln 形式
        I_closed = log((sqrt_b + sqrt_b_minus_a) / (sqrt_b - sqrt_b_minus_a)) / sqrt(b - a);
        
        % 或者等价的 arctan 形式（数值更稳定）
        % I_closed = 2 / sqrt(b - a) * atan(sqrt((b - a) / a));
        
    elseif a > b  % σr > σz
        I_closed = 2 / sqrt(a - b) * atanh(sqrt((a - b) / a));
    else  % a = b
        I_closed = 2 / sqrt(a);
    end
    
    phi_closed = Ne / (4*pi*epsilon0*sqrt(pi)) * I_closed;
    time_closed(idx) = toc;
    results_closed(idx) = phi_closed;
    fprintf('%.8e\t', phi_closed);
    
    %% 计算误差和时间比
    if ~isnan(results_original(idx))
        error1 = abs(phi_original - phi_closed) / phi_closed * 100;
        fprintf('%.3f%%\t', error1);
    else
        fprintf('---\t');
    end
    
    error2 = abs(phi_q - phi_closed) / phi_closed * 100;
    fprintf('  %.2e%%', error2);
    
    if ~isnan(time_original(idx))
        time_ratio = time_original(idx) / time_closed(idx);
        fprintf('  %.0fx\n', time_ratio);
    else
        fprintf('  ---\n');
    end
end

fprintf('====================================================================================================\n');
fprintf('总计算时间:\n');
fprintf('  原始三重积分法: %.2f s\n', sum(time_original(~isnan(time_original))));
fprintf('  对q数值积分法:  %.4f s\n', sum(time_q_integral));
fprintf('  闭式解析解:     %.6f s\n', sum(time_closed));
if any(~isnan(time_original))
    fprintf('  闭式解加速比: %.0fx (vs 原始), %.0fx (vs 对q积分)\n', ...
            mean(time_original(~isnan(time_original)))/mean(time_closed(~isnan(time_closed))), ...
            mean(time_q_integral)/mean(time_closed));
end

%% 绘图
valid_idx = ~isnan(results_original);
sigr_values = sigr_sigz_ratios * sigz * 1e3; % mm




if any(valid_idx)
    plot(sigr_values(valid_idx), results_original(valid_idx), ...
         'bo', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Coulomb Potential');
    hold on;
end
plot(sigr_values, results_q_integral, 's', 'Color', [0.8 0.4 0], ...
     'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Integration');
plot(sigr_values, results_closed, '-', ...
     'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Analy');
xlabel('\sigma_r (mm)');
ylabel('\Phi(0,0,0) (V)');
title(sprintf('电势随 \\sigma_r 变化 (\\sigma_z = %.1f mm)', sigz*1e3));
legend('Location', 'best');
grid on;





%% 详细展示一个案例
fprintf('\n详细计算示例 (σr/σz = %.6f):\n', sigr_sigz_ratios(5));
fprintf('====================================================================================================\n');
ratio_example = sigr_sigz_ratios(5);
sigr_example = ratio_example * sigz;
a = 2*sigr_example^2;
b = 2*sigz^2;

fprintf('参数:\n');
fprintf('  σr = %.6e m = %.4f mm\n', sigr_example, sigr_example*1e3);
fprintf('  σz = %.6e m = %.1f mm\n', sigz, sigz*1e3);
fprintf('  a = 2σr² = %.6e m²\n', a);
fprintf('  b = 2σz² = %.6e m²\n', b);
fprintf('  b/a = %.2f\n\n', b/a);

sqrt_b = sqrt(b);
sqrt_b_minus_a = sqrt(b - a);

fprintf('闭式解计算:\n');
fprintf('  √b = %.6e m\n', sqrt_b);
fprintf('  √(b-a) = %.6e m\n', sqrt_b_minus_a);
fprintf('  (√b + √(b-a))/(√b - √(b-a)) = %.6f\n', ...
        (sqrt_b + sqrt_b_minus_a)/(sqrt_b - sqrt_b_minus_a));
fprintf('  ln[...] = %.6f\n', log((sqrt_b + sqrt_b_minus_a)/(sqrt_b - sqrt_b_minus_a)));
fprintf('  I = %.6e\n', log((sqrt_b + sqrt_b_minus_a)/(sqrt_b - sqrt_b_minus_a))/sqrt(b-a));
fprintf('  φ = %.6e V\n', results_closed(5));

fprintf('====================================================================================================\n\n');

%% 公式总结
fprintf('闭式解析解公式 (σz > σr):\n');
fprintf('====================================================================================================\n');
fprintf('I = ∫₀^∞ dq/[(a+q)√(b+q)]\n\n');
fprintf('其中: a = 2σr², b = 2σz²\n\n');
fprintf('闭式解:\n');
fprintf('  I = [1/√(b-a)] × ln[(√b + √(b-a))/(√b - √(b-a))]\n');
fprintf('    = [1/√(2σz²-2σr²)] × ln[(√(2σz²) + √(2σz²-2σr²))/(√(2σz²) - √(2σz²-2σr²))]\n\n');
fprintf('等价形式:\n');
fprintf('  I = [2/√(b-a)] × arctan(√((b-a)/a))\n');
fprintf('    = [√2/√(σz²-σr²)] × arctan(√((σz²-σr²)/σr²))\n\n');
fprintf('最终电势:\n');
fprintf('  φ(0,0,0) = Ne/(4πε₀√π) × I\n');
fprintf('====================================================================================================\n');
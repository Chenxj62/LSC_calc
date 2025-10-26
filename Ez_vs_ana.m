% 对比Ez(zval)：对q数值积分法的数值微分 vs 解析近似公式
% 计算 z = σz 处的电场（通过数值微分）
% 椭圆束团：σx = 10σy, 两者都远小于 σz
clear; clc;
close all;

% 物理常数
epsilon0 = 8.854e-12;
e = 1.602e-19;  % 电子电荷
Ne = 1e10;  % 粒子数
sigz = 1e-3;  % 固定 σz = 1 mm

% 椭圆比例
ellipse_ratio = 10;  % σx/σy = 10

% 改变 √(σx·σy)/σz 的比值（扁平度参数的倒数）- 使用对数分布
geom_mean_sigz_ratios = logspace(-4, -1, 20);  % 从1e-4到1e-1的对数分布

fprintf('电场计算对比：数值微分 vs 解析近似\n');
fprintf('椭圆束团：σx = %.0f × σy\n', ellipse_ratio);
fprintf('固定 σz = %.2e m = %.1f mm, Ne = %.2e\n', sigz, sigz*1e3, Ne);
fprintf('计算位置：z = σz = %.1f mm\n', sigz*1e3);
fprintf('=====================================================================================================\n');
fprintf('√(σx·σy)/σz  σy(mm)  σx(mm)  Ez_数值微分\t\tEz_近似\t\t\t归一化误差\t时间比\n');
fprintf('-----------------------------------------------------------------------------------------------------\n');

results_numerical = zeros(size(geom_mean_sigz_ratios));
results_approx = zeros(size(geom_mean_sigz_ratios));
time_numerical = zeros(size(geom_mean_sigz_ratios));
time_approx = zeros(size(geom_mean_sigz_ratios));

z_eval = sigz;  % 计算位置

for idx = 1:length(geom_mean_sigz_ratios)
    ratio = geom_mean_sigz_ratios(idx);
    
    % 从几何平均值计算 σx 和 σy
    sigy = ratio * sigz / sqrt(ellipse_ratio);
    sigx = ellipse_ratio * sigy;
    
    fprintf('%.6f    %.4f   %.4f  ', ratio, sigy*1e3, sigx*1e3);
    
    %% 方法1: 数值微分法求电场
    % Ez(0,0,z) = -∂φ/∂z ≈ -(φ(z+h) - φ(z-h))/(2h)
    
    tic;
    
    % 定义电势函数
    phi_func = @(z) compute_potential(z, sigx, sigy, sigz, Ne, e, epsilon0);
    
    % 使用中心差分法计算数值导数
    h = sigz * 1e-10;  % 步长
    phi_plus = phi_func(z_eval + h);
    phi_minus = phi_func(z_eval - h);
    
    Ez_numerical = -(phi_plus - phi_minus) / (2*h);
    
    time_numerical(idx) = toc;
    results_numerical(idx) = Ez_numerical;
    fprintf('%.8e\t', Ez_numerical);
    
    %% 方法2: 解析近似公式
    % 当 σx, σy << σz 时，电场近似为：
    % Ez(0,0,z) ≈ (Ne·e)/(4πε₀) · (z/σz²) · ln[4√b/(√a1+√a2)] · exp(-z²/(2σz²))
    
    tic;
    
    a1 = 2*sigx^2;
    a2 = 2*sigy^2;
    b = 2*sigz^2;
    
    % 近似公式
    Ez_approx =  log(sqrt(4)*sqrt(b) / (sqrt(a1) + sqrt(a2))) * 1;
        
    
    time_approx(idx) = toc;
    results_approx(idx) = Ez_approx;
    fprintf('%.8e\t', Ez_approx);
    
    time_ratio = time_numerical(idx) / time_approx(idx);
    fprintf('  ---\t\t  %.0fx\n', time_ratio);
end

fprintf('=====================================================================================================\n');
fprintf('总计算时间:\n');
fprintf('  数值微分法:    %.4f s\n', sum(time_numerical));
fprintf('  解析近似公式:  %.6f s\n', sum(time_approx));
fprintf('  解析近似加速比: %.0fx\n', mean(time_numerical./time_approx));

%% 计算归一化
max_numerical = max(abs(results_numerical));
max_approx = max(abs(results_approx));

results_numerical_norm = results_numerical / max_numerical;
results_approx_norm = results_approx / max_approx;

fprintf('\n归一化误差统计:\n');
fprintf('=====================================================================================================\n');
fprintf('√(σx·σy)/σz  Ez_数值_归一化  Ez_近似_归一化  归一化相对误差\n');
fprintf('-----------------------------------------------------------------------------------------------------\n');

for idx = 1:length(geom_mean_sigz_ratios)
    error_norm = abs(results_numerical_norm(idx) - results_approx_norm(idx)) / results_approx_norm(idx) * 100;
    fprintf('%.6f    %.8f         %.8f         %.4f%%\n', ...
        geom_mean_sigz_ratios(idx), results_numerical_norm(idx), results_approx_norm(idx), error_norm);
end

%% 为近似公式生成更密集的点（用于光滑曲线）
geom_mean_sigz_ratios_dense = logspace(log10(min(geom_mean_sigz_ratios)), ...
    log10(max(geom_mean_sigz_ratios)), 1000);
results_approx_dense = zeros(size(geom_mean_sigz_ratios_dense));

for idx = 1:length(geom_mean_sigz_ratios_dense)
    ratio = geom_mean_sigz_ratios_dense(idx);
    sigy = ratio * sigz / sqrt(ellipse_ratio);
    sigx = ellipse_ratio * sigy;
    a1 = 2*sigx^2;
    a2 = 2*sigy^2;
    b = 2*sigz^2;
    Ez_approx =  log(sqrt(4)*sqrt(b) / (sqrt(a1) + sqrt(a2))) * ...
       1;
    
    results_approx_dense(idx) = Ez_approx;
end

%% 绘图1: 电场对比（归一化到各自最大值）
figure('Position', [100, 100, 1400, 500]);

max_approx_dense = max(abs(results_approx_dense));

results_approx_dense_norm = results_approx_dense / max_approx_dense;

subplot(1,2,1);
semilogx(geom_mean_sigz_ratios, results_numerical_norm, ...
    's', 'Color', [0.8 0.4 0], 'LineWidth', 2, 'MarkerSize', 8, ...
    'DisplayName', 'Numerical Differentiation');
hold on;
semilogx(geom_mean_sigz_ratios_dense, results_approx_dense_norm, 'r-', ...
    'LineWidth', 2, 'DisplayName', 'Analytical Approximation');

xlabel('\surd(\sigma_x\cdot\sigma_y)/\sigma_z', 'FontSize', 12);
ylabel('E_z(0,0,\sigma_z) / max(E_z)', 'FontSize', 12);
legend('Location', 'best', 'FontSize', 11);
grid off;
ax = gca;
ax.LineWidth = 1.2;
title('Normalized Electric Field at z = \sigma_z', 'FontSize', 13);

%% 绘图2: 归一化误差（对数横坐标）
subplot(1,2,2);

% 归一化误差：|Ez_数值_归一化 - Ez_近似_归一化| / Ez_近似_归一化
error_normalized = abs(results_numerical_norm - results_approx_norm) ./ results_approx_norm * 100;

semilogx(geom_mean_sigz_ratios, error_normalized, 'k-', 'LineWidth', 2.5);
xlabel('\surd(\sigma_x\cdot\sigma_y)/\sigma_z', 'FontSize', 12);
ylabel('Normalized Error: |E_{num,norm} - E_{approx,norm}| / E_{approx,norm} (%)', 'FontSize', 12);
grid off;
ax = gca;
ax.LineWidth = 1.2;
title('Normalized Approximation Error', 'FontSize', 13);

% 添加平均误差线
hold on;
yline(mean(error_normalized), 'r--', 'LineWidth', 1.5, ...
    'Label', sprintf('Mean: %.4f%%', mean(error_normalized)), ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 10);

%% 详细展示一个案例
fprintf('\n详细计算示例 (√(σx·σy)/σz = %.6f):\n', geom_mean_sigz_ratios(10));
fprintf('=====================================================================================================\n');
ratio_example = geom_mean_sigz_ratios(10);
sigy_example = ratio_example * sigz / sqrt(ellipse_ratio);
sigx_example = ellipse_ratio * sigy_example;

fprintf('参数:\n');
fprintf('  σx = %.6e m = %.4f mm\n', sigx_example, sigx_example*1e3);
fprintf('  σy = %.6e m = %.4f mm\n', sigy_example, sigy_example*1e3);
fprintf('  σz = %.6e m = %.1f mm\n', sigz, sigz*1e3);
fprintf('  √(σx·σy) = %.6e m = %.4f mm\n', sqrt(sigx_example*sigy_example), ...
    sqrt(sigx_example*sigy_example)*1e3);
fprintf('  计算位置：z = σz = %.6e m\n\n', z_eval);

% 重新计算以显示详细信息
h = sigz * 1e-6;
phi_plus = compute_potential(z_eval + h, sigx_example, sigy_example, sigz, Ne, e, epsilon0);
phi_minus = compute_potential(z_eval - h, sigx_example, sigy_example, sigz, Ne, e, epsilon0);
phi_center = compute_potential(z_eval, sigx_example, sigy_example, sigz, Ne, e, epsilon0);

fprintf('数值微分计算:\n');
fprintf('  步长 h = %.6e m\n', h);
fprintf('  φ(z-h) = φ(%.6e) = %.6e V\n', z_eval-h, phi_minus);
fprintf('  φ(z)   = φ(%.6e) = %.6e V\n', z_eval, phi_center);
fprintf('  φ(z+h) = φ(%.6e) = %.6e V\n', z_eval+h, phi_plus);
fprintf('  Ez = -(φ(z+h) - φ(z-h))/(2h) = %.6e V/m\n', results_numerical(10));

a1_ex = 2*sigx_example^2;
a2_ex = 2*sigy_example^2;
b_ex = 2*sigz^2;

fprintf('\n解析近似计算:\n');
fprintf('  Ne·e/(4πε₀) = %.6e V·m\n', Ne*e/(4*pi*epsilon0));
fprintf('  a1 = 2σx² = %.6e m²\n', a1_ex);
fprintf('  a2 = 2σy² = %.6e m²\n', a2_ex);
fprintf('  b = 2σz² = %.6e m²\n', b_ex);
fprintf('  ln[4√b/(√a1+√a2)] = %.6f\n', log(4*sqrt(b_ex)/(sqrt(a1_ex)+sqrt(a2_ex))));
fprintf('  z/σz² = %.6e m⁻¹\n', z_eval/sigz^2);
fprintf('  exp(-z²/(2σz²)) = exp(-1/2) = %.6f\n', exp(-0.5));
fprintf('  Ez(解析) = %.6e V/m\n', results_approx(10));

fprintf('\n误差分析:\n');
fprintf('  Ez(数值) = %.6e V/m\n', results_numerical(10));
fprintf('  Ez(解析) = %.6e V/m\n', results_approx(10));

fprintf('\n归一化结果:\n');
fprintf('  max(Ez_数值) = %.6e V/m\n', max_numerical);
fprintf('  max(Ez_解析) = %.6e V/m\n', max_approx);
fprintf('  Ez(数值,归一化) = %.6f\n', results_numerical_norm(10));
fprintf('  Ez(解析,归一化) = %.6f\n', results_approx_norm(10));
fprintf('  归一化相对误差 = |Ez_数值_归一化 - Ez_解析_归一化| / Ez_解析_归一化 = %.4f%%\n', ...
    error_normalized(10));

fprintf('=====================================================================================================\n\n');

%% 辅助函数：计算电势
function phi = compute_potential(z, sigx, sigy, sigz, Ne, e, epsilon0)
    % 使用对q积分法计算电势
    % φ(0,0,z) = (Ne·e/(4πε₀√π)) ∫₀^∞ exp(-z²/(2σz²+q)) / √[(2σx²+q)(2σy²+q)(2σz²+q)] dq
    
    integrand_phi = @(q) exp(-z.^2./(2*sigz^2+q)) ./ ...
        sqrt((2*sigx^2+q).*(2*sigy^2+q).*(2*sigz^2+q));
    
    I_phi = integral(integrand_phi, 0,20, 'AbsTol', 1e-15, 'RelTol', 1e-10);
    
    phi = (Ne * e) / (4*pi*epsilon0*sqrt(pi)) * I_phi;
end
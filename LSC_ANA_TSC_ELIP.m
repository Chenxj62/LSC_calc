% 对比Phi(0,0,0)：原始三重积分 vs 对q数值积分 vs 对数近似公式
% 椭圆束团：σx = 10σy, 两者都远小于 σz
clear; clc;
close all;

% 物理常数
epsilon0 = 8.854e-12;
Ne = 1e-12;
sigz = 1;  % 固定 σz = 10 mm

% 椭圆比例
ellipse_ratio = 10;  % σx/σy = 10

% 改变 √(σx·σy)/σz 的比值（扁平度参数的倒数）- 使用对数分布
geom_mean_sigz_ratios = logspace(-4, -1, 20);  % 从1e-4到1e-1的对数分布

fprintf('三种方法对比：原始三重积分 vs 对q数值积分 vs 对数近似公式\n');
fprintf('椭圆束团：σx = %.0f × σy\n', ellipse_ratio);
fprintf('固定 σz = %.2e m = %.1f mm, Ne = %.2e\n', sigz, sigz*1e3, Ne);
fprintf('================================================================================================================\n');
fprintf('√(σx·σy)/σz  σy(mm)  σx(mm)  原始积分\t\t对q数值积分\t\t对数近似\t\t误差1\t  误差2\t    时间比\n');
fprintf('----------------------------------------------------------------------------------------------------------------\n');

results_original = zeros(size(geom_mean_sigz_ratios));
results_q_integral = zeros(size(geom_mean_sigz_ratios));
results_approx = zeros(size(geom_mean_sigz_ratios));
time_original = zeros(size(geom_mean_sigz_ratios));
time_q_integral = zeros(size(geom_mean_sigz_ratios));
time_approx = zeros(size(geom_mean_sigz_ratios));

for idx = 1:length(geom_mean_sigz_ratios)
    ratio = geom_mean_sigz_ratios(idx);
    
    % 从几何平均值计算 σx 和 σy
    % √(σx·σy) = ratio × σz
    % σx = 10σy
    % 所以 √(10σy²) = ratio × σz
    % σy = ratio × σz / √10
    sigy = ratio * sigz / sqrt(ellipse_ratio);
    sigx = ellipse_ratio * sigy;
    
    fprintf('%.6f    %.4f   %.4f  ', ratio, sigy*1e3, sigx*1e3);
    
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
    I_q = integral(integrand_q, 0, Inf, 'AbsTol', 1e-15, 'RelTol', 1e-10);
    phi_q = Ne / (4*pi*epsilon0*sqrt(pi)) * I_q;
    time_q_integral(idx) = toc;
    results_q_integral(idx) = phi_q;
    fprintf('%.8e\t', phi_q);
    
    %% 方法3: 对数近似公式
    % I ≈ (1/√b) × ln(2b/√(a1·a2))
    % 其中 a1 = 2σx², a2 = 2σy², b = 2σz²
    
    tic;
    a1 = 2*sigx^2;
    a2 = 2*sigy^2;
    b = 2*sigz^2;
    
    % 对数近似公式（适用于 a1, a2 << b）
    I_approx = (2/sqrt(b)) * log(4*sqrt(b) / (sqrt(a1) + sqrt(a2)));
    
    phi_approx = Ne / (4*pi*epsilon0*sqrt(pi)) * I_approx;
    time_approx(idx) = toc;
    results_approx(idx) = phi_approx;
    fprintf('%.8e\t', phi_approx);
    
    %% 计算误差和时间比
    if ~isnan(results_original(idx))
        error1 = abs(phi_original - phi_approx) / phi_q * 100;  % 相对于数值积分
        fprintf('%.3f%%\t', error1);
    else
        fprintf('---\t');
    end
    
    error2 = abs(phi_q - phi_approx) / phi_q * 100;
    fprintf('  %.2e%%', error2);
    
    if ~isnan(time_original(idx))
        time_ratio = time_original(idx) / time_approx(idx);
        fprintf('  %.0fx\n', time_ratio);
    else
        fprintf('  ---\n');
    end
end

fprintf('================================================================================================================\n');
fprintf('总计算时间:\n');
fprintf('  原始三重积分法: %.2f s\n', sum(time_original(~isnan(time_original))));
fprintf('  对q数值积分法:  %.4f s\n', sum(time_q_integral));
fprintf('  对数近似公式:   %.6f s\n', sum(time_approx));
if any(~isnan(time_original))
    fprintf('  对数近似加速比: %.0fx (vs 原始), %.0fx (vs 对q积分)\n', ...
            mean(time_original(~isnan(time_original))./time_approx(~isnan(time_approx))), ...
            mean(time_q_integral./time_approx));
end

%% 为近似公式生成更密集的点（用于光滑曲线）
geom_mean_sigz_ratios_dense = logspace(log10(min(geom_mean_sigz_ratios)), log10(max(geom_mean_sigz_ratios)), 1000);
results_approx_dense = zeros(size(geom_mean_sigz_ratios_dense));

for idx = 1:length(geom_mean_sigz_ratios_dense)
    ratio = geom_mean_sigz_ratios_dense(idx);
    sigy = ratio * sigz / sqrt(ellipse_ratio);
    sigx = ellipse_ratio * sigy;
    
    a1 = 2*sigx^2;
    a2 = 2*sigy^2;
    b = 2*sigz^2;
    
    I_approx =(2/sqrt(b)) * log(4*sqrt(b) / (sqrt(a1) + sqrt(a2)));
    phi_approx = Ne / (4*pi*epsilon0*sqrt(pi)) * I_approx;
    results_approx_dense(idx) = phi_approx;
end

%% 绘图1: 电势对比（对数横坐标）
figure('Position', [00, 00, 1400, 500]);

valid_idx = ~isnan(results_original);

subplot(1,2,1);
if any(valid_idx)
    semilogx(geom_mean_sigz_ratios(valid_idx), results_original(valid_idx), ...
         'bo', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Coulomb Potential');
    hold on;
end
semilogx(geom_mean_sigz_ratios, results_q_integral, 's', 'Color', [0.8 0.4 0], ...
     'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Integration');
semilogx(geom_mean_sigz_ratios_dense, results_approx_dense, 'r-', ...
     'LineWidth', 2, 'DisplayName', 'Analytical');
xlabel('\surd(\sigma_x·\sigma_y)/\sigma_z', 'FontSize', 12);
ylabel('\Phi(0,0,0) (V)', 'FontSize', 12);
legend('Location', 'best', 'FontSize', 11);
grid off;
ax = gca;
ax.LineWidth = 1;
%% 绘图2: 相对误差（对数横坐标）
subplot(1,2,2);
% 相对于对q数值积分的误差
error_vs_q = abs(results_q_integral - results_approx) ./ results_q_integral * 100;

semilogx(geom_mean_sigz_ratios, error_vs_q, 'k-', 'LineWidth', 2.5);
xlabel('\surd(\sigma_x·\sigma_y)/\sigma_z', 'FontSize', 12);
ylabel('Relative Error (%)', 'FontSize', 12);
grid off;

ax = gca;
ax.LineWidth = 1;

% 添加平均误差线
hold on;
yline(mean(error_vs_q), 'r--', 'LineWidth', 1.5, ...
    'Label', sprintf('Mean: %.4f%%', mean(error_vs_q)), ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 10);

%% 详细展示一个案例
fprintf('\n详细计算示例 (√(σx·σy)/σz = %.6f):\n', geom_mean_sigz_ratios(20));
fprintf('================================================================================================================\n');
ratio_example = geom_mean_sigz_ratios(20);
sigy_example = ratio_example * sigz / sqrt(ellipse_ratio);
sigx_example = ellipse_ratio * sigy_example;
a1 = 2*sigx_example^2;
a2 = 2*sigy_example^2;
b = 2*sigz^2;

fprintf('参数:\n');
fprintf('  σx = %.6e m = %.4f mm\n', sigx_example, sigx_example*1e3);
fprintf('  σy = %.6e m = %.4f mm\n', sigy_example, sigy_example*1e3);
fprintf('  σz = %.6e m = %.1f mm\n', sigz, sigz*1e3);
fprintf('  σx/σy = %.2f\n', sigx_example/sigy_example);
fprintf('  √(σx·σy) = %.6e m = %.4f mm\n', sqrt(sigx_example*sigy_example), sqrt(sigx_example*sigy_example)*1e3);
fprintf('  a1 = 2σx² = %.6e m²\n', a1);
fprintf('  a2 = 2σy² = %.6e m²\n', a2);
fprintf('  b = 2σz² = %.6e m²\n', b);
fprintf('  b/√(a1·a2) = %.2f\n\n', b/sqrt(a1*a2));

sqrt_b = sqrt(b);
sqrt_a1a2 = sqrt(a1*a2);

fprintf('对数近似计算:\n');
fprintf('  √b = %.6e m\n', sqrt_b);
fprintf('  √(a1·a2) = %.6e m\n', sqrt_a1a2);
fprintf('  4√b/(√a1 + √a2) = %.6f\n', 4*sqrt_b/(sqrt(a1)+sqrt(a2)));
fprintf('  ln[4√b/(√a1 + √a2)] = %.6f\n', log(4*sqrt_b/(sqrt(a1)+sqrt(a2))));
fprintf('  I = (2/√b) × ln[...] = %.6e\n', (2/sqrt_b)*log(4*sqrt_b/(sqrt(a1)+sqrt(a2))));
fprintf('  φ = %.6e V\n', results_approx(20));

fprintf('\n数值积分结果:\n');
fprintf('  φ(对q积分) = %.6e V\n', results_q_integral(20));
fprintf('  相对误差 = %.4f%%\n', error_vs_q(20));

fprintf('================================================================================================================\n\n');
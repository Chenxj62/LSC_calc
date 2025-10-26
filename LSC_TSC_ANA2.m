clear; clc; close all;
%%%%% error analysis from gauss law and q-integ
%% Physical constants
epsilon0 = 8.854187817e-12; % F/m
e = 1.602176634e-19; % C

%% Beam parameters
Ne = 1e10; % Number of electrons
Q = Ne * e; % Total charge

sigma_r = 0.1e-3; % 0.1 mm (transverse beam size, sigma_x = sigma_y = sigma_r)
sigma_z = 1.0e-3; % 1.0 mm (longitudinal beam size)

%% Calculation parameters
z = 0; % Calculate at z=0 plane

% r from 0.01*sigma_r to 100*sigma_r (avoid r=0 singularity)
r_normalized = linspace(0.01, 100, 300); % r/sigma_r range
r_values = r_normalized * sigma_r; % Actual r values

%% Method 1: Analytical approximation formula
fprintf('Calculating analytical Er...\n');
Er_analytic = zeros(size(r_values));

% Prefactor constant
C_analytic = Q / (2*pi*epsilon0*sqrt(2*pi)*sigma_z) * exp(-z^2/(2*sigma_z^2));

for i = 1:length(r_values)
    r = r_values(i);
    Er_analytic(i) = C_analytic * (1 - exp(-r^2/(2*sigma_r^2))) / r;
end

%% Method 2: Numerical derivative from potential integral
fprintf('Calculating numerical integration and derivative...\n');

% Define potential function
phi_func = @(r_val, z_val) potential_from_q_integral(r_val, z_val, Ne, e, ...
                                                       sigma_r, sigma_z, epsilon0);

% Central difference derivative
Er_numerical = zeros(size(r_values));
dr = 1e-7; % Small step (0.1 μm)

for i = 1:length(r_values)
    r = r_values(i);
    
    % Central difference: E_r = -∂φ/∂r
    phi_plus = phi_func(r + dr, z);
    phi_minus = phi_func(r - dr, z);
    Er_numerical(i) = -(phi_plus - phi_minus) / (2*dr);
    
    if mod(i, 30) == 0
        fprintf('  Progress: %d/%d\n', i, length(r_values));
    end
end

%% Calculate relative error
relative_error = abs(Er_analytic - Er_numerical) ./ abs(Er_numerical) * 100;

%% Plotting
figure('Position', [100, 100, 1200, 800]);

% Subplot 1: Er comparison
subplot(3,1,1);
plot(r_normalized, Er_analytic, 'b-', 'LineWidth', 2, 'DisplayName', 'Analytical');
hold on;
plot(r_normalized, Er_numerical, 'r--', 'LineWidth', 2, 'DisplayName', 'Numerical');
xlabel('r/\sigma_r');
ylabel('E_r (V/m)');
title('Radial Electric Field E_r Comparison');
legend('Location', 'best');
grid on;
xlim([0, 100]);

% Subplot 2: Relative error (linear scale)
subplot(3,1,2);
plot(r_normalized, relative_error, 'k-', 'LineWidth', 1.5);
xlabel('r/\sigma_r');
ylabel('Relative Error (%)');
title('Relative Error vs r/\sigma_r');
grid on;
xlim([0, 100]);
ylim([0, max(relative_error)*1.1]);

% Subplot 3: Relative error (log scale)
subplot(3,1,3);
semilogy(r_normalized, relative_error, 'k-', 'LineWidth', 1.5);
xlabel('r/\sigma_r');
ylabel('Relative Error (%)');
title('Relative Error vs r/\sigma_r (Log Scale)');
grid on;
xlim([0, 100]);

sgtitle(sprintf('E_r: Analytical vs Numerical (\\sigma_r = %.1f mm, \\sigma_z = %.1f mm)', ...
                sigma_r*1e3, sigma_z*1e3), 'FontSize', 14, 'FontWeight', 'bold');

%% Statistics
fprintf('\n========== Error Statistics ==========\n');
fprintf('Beam parameters:\n');
fprintf('  sigma_r = %.3f mm\n', sigma_r*1e3);
fprintf('  sigma_z = %.3f mm\n', sigma_z*1e3);
fprintf('  Range: r = 0.01*sigma_r to 100*sigma_r\n\n');

fprintf('Global error:\n');
fprintf('  Mean relative error: %.4f%%\n', mean(relative_error));
fprintf('  Max relative error: %.4f%% (at r/sigma_r = %.2f)\n', ...
        max(relative_error), r_normalized(find(relative_error == max(relative_error), 1)));
fprintf('  Min relative error: %.4f%% (at r/sigma_r = %.2f)\n', ...
        min(relative_error), r_normalized(find(relative_error == min(relative_error), 1)));
fprintf('  Median relative error: %.4f%%\n\n', median(relative_error));

% Regional errors
idx_small = r_normalized < 1; % r < sigma_r
idx_medium = (r_normalized >= 1) & (r_normalized <= 10); % sigma_r <= r <= 10*sigma_r
idx_large = r_normalized > 10; % r > 10*sigma_r

fprintf('Regional errors:\n');
fprintf('  Small radius (r < sigma_r):\n');
fprintf('    Mean error: %.4f%%\n', mean(relative_error(idx_small)));
fprintf('    Max error: %.4f%%\n', max(relative_error(idx_small)));

fprintf('  Medium radius (sigma_r <= r <= 10*sigma_r):\n');
fprintf('    Mean error: %.4f%%\n', mean(relative_error(idx_medium)));
fprintf('    Max error: %.4f%%\n', max(relative_error(idx_medium)));

fprintf('  Large radius (r > 10*sigma_r):\n');
fprintf('    Mean error: %.4f%%\n', mean(relative_error(idx_large)));
fprintf('    Max error: %.4f%%\n', max(relative_error(idx_large)));

%% Save data
save('Er_comparison_results.mat', 'r_values', 'r_normalized', 'Er_analytic', ...
     'Er_numerical', 'relative_error', 'sigma_r', 'sigma_z');
fprintf('\nData saved to Er_comparison_results.mat\n');

%% ========== Helper Function ==========

function phi = potential_from_q_integral(r, z, Ne, e, sigma_r, sigma_z, epsilon0)
    % Calculate potential through q integral (axisymmetric case)
    
    a = 2*sigma_r^2;
    c = 2*sigma_z^2;
    
    % Prefactor constant
    C = Ne * e / (4*pi*epsilon0*sqrt(pi));
    
    % Define integrand
    integrand = @(q) exp(-r.^2./(a+q) - z.^2./(c+q)) ./ ...
                     sqrt((a+q).^2 .* (c+q));
    
    % Numerical integration with high precision
    phi = C * integral(integrand, 0, Inf, 'RelTol', 1e-10, 'AbsTol', 1e-20);
end
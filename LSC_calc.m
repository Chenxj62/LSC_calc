clear all;
%close all;
%%%%%% 网格计算
% 参数设置
gam = 16000;
infile1 = 'beam_tail.out';
z_bins = 200;
x_bins = 20;
y_bins = 20;

% 启动并行池
if isempty(gcp('nocreate'))
    parpool;
end

% 读取文件
[np1] = textread(infile1,'%f%*s%*s%*s',1,'headerlines',3);  
[nc] = textread(infile1,'%f%*s%*s%*s',1,'headerlines',6);  

% 读取粒子数据
[x, xp, y, yp, z, p] = textread(infile1,'%n%n%n%n%n%n%*f%*f%*f%*f%*f%*f%*f',np1,'headerlines',9);

% 数据预处理
x=x;
z = z .* gam;  % z坐标乘以gamma
sigma_x = std(x);
sigma_y = std(y);

% 定义宏粒子电荷
macro_charge = nc / np1;  % 每个宏粒子代表的真实粒子数
e = 1.602e-19;           % 基本电荷
epsilon_0 = 8.854e-12;   % 真空介电常数

% 创建3D网格
x_range = [min(x) - sigma_x, max(x) + sigma_x];
y_range = [min(y) - sigma_y, max(y) + sigma_y];
z_range = [min(z), max(z)];

x_grid = linspace(x_range(1), x_range(2), x_bins);
y_grid = linspace(y_range(1), y_range(2), y_bins);
z_grid = linspace(z_range(1), z_range(2), z_bins);

dx = x_grid(2) - x_grid(1);
dy = y_grid(2) - y_grid(1);
dz = z_grid(2) - z_grid(1);

% 计算3D电荷密度 - 使用老版本兼容方法
fprintf('计算电荷密度...\n');
tic;
counts = calculate_3d_histogram(x, y, z, x_grid, y_grid, z_grid);
charge_density = counts * macro_charge * e / (dx * dy * dz);

% 对电荷密度进行平滑处理
fprintf('对电荷密度进行平滑处理...\n');
charge_density = smooth_3d_data(charge_density);
fprintf('电荷密度计算完成，用时: %.2f 秒\n', toc);

% 计算电势（并行版本）
fprintf('计算电势...\n');
tic;
phi = calculate_potential_3D_parallel(charge_density, x_grid, y_grid, z_grid, dx, dy, dz, epsilon_0);
fprintf('电势计算完成，用时: %.2f 秒\n', toc);

% 计算电场（电势的负梯度）
fprintf('计算电场...\n');
tic;
[Ey, Ex, Ez] = gradient(phi, dy, dx, dz);
Ex = -Ex;
Ey = -Ey;
Ez = -Ez;
fprintf('电场计算完成，用时: %.2f 秒\n', toc);

% 对电场进行平滑处理
fprintf('对电场进行平滑处理...\n');
tic;
Ez = smooth_3d_data(Ez);
Ex = smooth_3d_data(Ex);
Ey = smooth_3d_data(Ey);
fprintf('电场平滑完成，用时: %.2f 秒\n', toc);

% 提取特定位置的Ez
% 找到最接近(0,0)和(sigma_x, sigma_y)的网格点
[~, x_center_idx] = min(abs(x_grid - 0));
[~, y_center_idx] = min(abs(y_grid - 0));
[~, x_sigma_idx] = min(abs(x_grid - sigma_x));
[~, y_sigma_idx] = min(abs(y_grid - sigma_y));

% 提取Ez分布
Ez_center = squeeze(Ez(y_center_idx, x_center_idx, :));
Ez_sigma = squeeze(Ez(y_sigma_idx, x_sigma_idx, :));

% 对1D数据进一步平滑
Ez_center_smooth = smooth(Ez_center, 5);  % 5点移动平均
Ez_sigma_smooth = smooth(Ez_sigma, 5);

% 绘图比较原始和平滑结果
figure;
subplot(3,1,1);

plot(z_grid, Ez_center_smooth, 'b-', 'LineWidth', 2);
xlabel('z [m]');
ylabel('Ez [V/m]');


grid on;

subplot(3,1,2);

plot(z_grid, Ez_sigma_smooth, 'r-', 'LineWidth', 2 );
xlabel(' [m]');
ylabel('Ez [V/m]');
%title('σ位置处电场分布 (x=σ, y=σ)');
%legend('show');
grid on;

subplot(3,1,3);
plot(z_grid, Ez_center_smooth, 'b-', 'LineWidth', 2, 'DisplayName', ' (0,0)');
hold on;
plot(z_grid, Ez_sigma_smooth, 'r-', 'LineWidth', 2, 'DisplayName', '(σ,σ)');
xlabel('z [m]');
ylabel('Ez [V/m]');

legend('show');
grid on;

% 计算电场梯度作为额外分析
dEz_dz_center = gradient(Ez_center_smooth, dz);
dEz_dz_sigma = gradient(Ez_sigma_smooth, dz);


% 显示一些基本信息
fprintf('粒子总数: %d\n', np1);
fprintf('总电荷数: %.2e\n', nc);
fprintf('每个宏粒子代表: %.2e 个真实粒子\n', macro_charge);
fprintf('σx = %.6f m\n', sigma_x);
fprintf('σy = %.6f m\n', sigma_y);

% 兼容老版本的3D直方图计算函数
function counts = calculate_3d_histogram(x, y, z, x_grid, y_grid, z_grid)
    nx = length(x_grid);
    ny = length(y_grid);
    nz = length(z_grid);
    
    counts = zeros(ny, nx, nz);
    
    % 计算网格间距
    dx = x_grid(2) - x_grid(1);
    dy = y_grid(2) - y_grid(1);
    dz = z_grid(2) - z_grid(1);
    
    % 为每个粒子找到对应的网格索引
    for i = 1:length(x)
        % 找到x索引
        x_idx = round((x(i) - x_grid(1)) / dx) + 1;
        x_idx = max(1, min(nx, x_idx));
        
        % 找到y索引
        y_idx = round((y(i) - y_grid(1)) / dy) + 1;
        y_idx = max(1, min(ny, y_idx));
        
        % 找到z索引
        z_idx = round((z(i) - z_grid(1)) / dz) + 1;
        z_idx = max(1, min(nz, z_idx));
        
        % 增加计数
        counts(y_idx, x_idx, z_idx) = counts(y_idx, x_idx, z_idx) + 1;
    end
end

% 3D数据平滑函数
function data_smooth = smooth_3d_data(data)
    % 使用3D高斯滤波器进行平滑
    sigma = 1.0;  % 高斯核标准差
    kernel_size = 3;  % 核大小
    
    % 创建3D高斯核
    [X, Y, Z] = meshgrid(-kernel_size:kernel_size, -kernel_size:kernel_size, -kernel_size:kernel_size);
    kernel = exp(-(X.^2 + Y.^2 + Z.^2) / (2 * sigma^2));
    kernel = kernel / sum(kernel(:));
    
    % 使用convn进行3D卷积
    data_smooth = convn(data, kernel, 'same');
end

% 并行计算电势的函数 - 保持与原版本完全相同的计算逻辑
function phi = calculate_potential_3D_parallel(rho, x_grid, y_grid, z_grid, dx, dy, dz, epsilon_0)
    [ny, nx, nz] = size(rho);
    phi = zeros(ny, nx, nz);
    
    % 总进度点数
    total_points = nx * ny * nz;
    
    % 按x方向分块进行并行处理
    phi_blocks = cell(nx, 1);
    
    parfor i = 1:nx
        x_obs = x_grid(i);
        phi_block = zeros(ny, nz);
        
        for j = 1:ny
            y_obs = y_grid(j);
            
            for k = 1:nz
                z_obs = z_grid(k);
                
                phi_sum = 0;
                
                % 对所有源点积分 - 完全按照原版本的逻辑
                for i_src = 1:nx
                    for j_src = 1:ny
                        for k_src = 1:nz
                            if rho(j_src, i_src, k_src) > 0
                                % 源点坐标
                                x_src = x_grid(i_src);
                                y_src = y_grid(j_src);
                                z_src = z_grid(k_src);
                                
                                % 距离
                                r = sqrt((x_obs-x_src)^2 + (y_obs-y_src)^2 + (z_obs-z_src)^2);
                                
                                if r > 1e-12
                                    % 电势贡献
                                    dq = rho(j_src, i_src, k_src) * dx * dy * dz;
                                    phi_sum = phi_sum + dq / (4 * pi * epsilon_0 * r);
                                end
                            end
                        end
                    end
                end
                
                phi_block(j, k) = phi_sum;
            end
        end
        
        phi_blocks{i} = phi_block;
    end
    
    % 合并结果
    for i = 1:nx
        phi(:, i, :) = phi_blocks{i};
    end
    
    fprintf('电势计算完成\n');
end
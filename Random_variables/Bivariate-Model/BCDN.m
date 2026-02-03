%%
% 联合CDF拟合 
% -------------------------------------------------------------------------
% 输入：
%   excel_file_path - Excel文件路径 - 包含两列数据的表格
%   output_file - 输出CDF数据文件名
% -------------------------------------------------------------------------
% 输出：
%   CDF_Results.xlsx - CDF计算结果
%   CDF.png - CDF拟合图
% -------------------------------------------------------------------------
% Reference:
% Li, Xiang-Wei, et al. "Bivariate Cubic Normal Distribution for Non-Gaussian Problems." 
% Structural Safety, vol. 112, 2025, p. 102541.
% -------------------------------------------------------------------------
clear; clc; close all;
tic

%% 加载必要函数路径
addpath(genpath('BCD_1'));

%% 1. 从Excel读取实际数据
excel_file_path = 'K:\Graduate\phD1\上\联合概率密度随机场\BCND\non-Gaussian\Raw_Input_Data.xlsx';

% 读取Excel数据
try
    raw_data = readtable(excel_file_path);
    
    fprintf('列名列表:\n');
    for i = 1:size(raw_data, 2)
        fprintf('  列%d: %s\n', i, raw_data.Properties.VariableNames{i});
    end
catch ME
    error('读取文件失败: %s\n请检查文件格式或权限。', ME.message);
end

% 提取数据（默认使用前两列）
actual_data.x1 = raw_data{:, 1};
actual_data.x2 = raw_data{:, 2};
actual_data.col1_name = raw_data.Properties.VariableNames{1};
actual_data.col2_name = raw_data.Properties.VariableNames{2};

%% 2. 计算统计矩
mu_x1  = mean(actual_data.x1);
std_x1 = std(actual_data.x1);
sk_x1  = skewness(actual_data.x1);
ku_x1  = kurtosis(actual_data.x1);

mu_x2  = mean(actual_data.x2);
std_x2 = std(actual_data.x2);
sk_x2  = skewness(actual_data.x2);
ku_x2  = kurtosis(actual_data.x2);

%% 3. 定义评估网格
length_axis = 30;             % 设置网格密度（可调整）

x1_min = min(actual_data.x1);
x1_max = max(actual_data.x1);
x2_min = min(actual_data.x2);
x2_max = max(actual_data.x2);

margin_x1 = 0.05 * (x1_max - x1_min);
margin_x2 = 0.05 * (x2_max - x2_min);

ddx = linspace(x1_min - margin_x1, x1_max + margin_x1, length_axis);
ddy = linspace(x2_min - margin_x2, x2_max + margin_x2, length_axis);

[x_grid, y_grid] = meshgrid(ddx, ddy);
xy_index = [x_grid(:), y_grid(:)];
GridID = (1:numel(x_grid))';

%% 4. 计算CDF值
CDF_proposed = zeros(numel(x_grid), 1);
total_points = numel(x_grid);

progress_interval = ceil(total_points / 20);
fprintf('进度: [');
for i = 1:20
    fprintf('.');
end
fprintf(']\n进度: [');

for i = 1:total_points
    X = xy_index(i, 1);
    Y = xy_index(i, 2);

    Fxy = (actual_data.x1 - X) .* (actual_data.x2 - Y);
    
    alpha = boxcox_sign_power(Fxy, 0.5);
    Boxtry = sign(Fxy) .* abs(Fxy).^alpha;
    mu_b = mean(Boxtry);
    sd_b = std(Boxtry);
    sk_b = skewness(Boxtry);
    ku_b = kurtosis(Boxtry);
    
    % 边缘CDF和联合CDF
    cdfx = normcdf(xuFMNT(mu_x1, std_x1, sk_x1, ku_x1, X));
    cdfy = normcdf(xuFMNT(mu_x2, std_x2, sk_x2, ku_x2, Y));
    cdfxy = normcdf(xuFMNT(mu_b, sd_b, sk_b, ku_b, 0));
    
    CDF_proposed(i) = 0.5 * (cdfx + cdfy - cdfxy);
    
    % 更新进度条
    if mod(i, progress_interval) == 0
        fprintf('#');
    end
end
fprintf('] 100%%\n');
fprintf('CDF计算完成！\n\n');

%% 5. 保存CDF结果到Excel
output_file = 'CDF_Results.xlsx';
full_output_path = fullfile(pwd, output_file);

results_table = table();
results_table.GridID = GridID;
results_table.X = xy_index(:, 1);
results_table.Y = xy_index(:, 2);
results_table.CDF = CDF_proposed;

writetable(results_table, full_output_path, 'Sheet', 'CDF_Results');
fprintf('CDF数据已保存到:\n%s\n\n', full_output_path);

%% 6. 生成简洁的CDF曲面图和等高线图
CDF_matrix = reshape(CDF_proposed, size(x_grid));
fig = figure('Position', [100, 100, 1200, 500], 'Color', 'white');

% 左侧：CDF曲面图 
ax_3d = subplot(1, 2, 1);
hold on;

surf(x_grid, y_grid, CDF_matrix, ...
    'FaceColor', [0.7, 0.85, 1.0], ...    % 浅蓝色填充
    'EdgeColor', [0.3, 0.5, 0.7], ...     % 深蓝色边缘
    'EdgeAlpha', 0.15, ...                % 边缘透明度更低
    'FaceAlpha', 0.9);                    % 表面透明度

xlabel('X', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y', 'FontSize', 12, 'FontWeight', 'bold');
zlabel('CDF', 'FontSize', 12, 'FontWeight', 'bold');
title('CDF曲面图', 'FontSize', 14, 'FontWeight', 'bold');

view(42, 32);
grid on;
light('Position', [1, 1, 0.5], 'Style', 'infinite');
light('Position', [-1, -0.5, 1], 'Style', 'infinite');
lighting gouraud;

x_margin = 0.03;  % X轴边距比例
y_margin = 0.03;  % Y轴边距比例

x_min = min(x_grid(:));
x_max = max(x_grid(:));
y_min = min(y_grid(:));
y_max = max(y_grid(:));

x_range = x_max - x_min;
y_range = y_max - y_min;

xlim([x_min - x_margin*x_range, x_max + x_margin*x_range]);
ylim([y_min - y_margin*y_range, y_max + y_margin*y_range]);
zlim([0, 1]);

x_limits = xlim(ax_3d);
y_limits = ylim(ax_3d);

if x_range > 10
    x_decimals = 0;  
elseif x_range > 1
    x_decimals = 1;  
elseif x_range > 0.1
    x_decimals = 2;  
else
    x_decimals = 3;  
end

if y_range > 10
    y_decimals = 0;
elseif y_range > 1
    y_decimals = 1;
elseif y_range > 0.1
    y_decimals = 2;
else
    y_decimals = 3;
end

x_ticks = linspace(x_limits(1), x_limits(2), 5);
y_ticks = linspace(y_limits(1), y_limits(2), 5);

x_ticks = round(x_ticks, x_decimals);
y_ticks = round(y_ticks, y_decimals);

x_ticks(1) = round(x_limits(1), x_decimals);
x_ticks(end) = round(x_limits(2), x_decimals);
y_ticks(1) = round(y_limits(1), y_decimals);
y_ticks(end) = round(y_limits(2), y_decimals);

x_ticks = unique(x_ticks);
y_ticks = unique(y_ticks);

set(ax_3d, 'XTick', x_ticks);
set(ax_3d, 'YTick', y_ticks);
set(ax_3d, 'ZTick', 0:0.2:1);

if x_decimals == 0
    xticklabels(ax_3d, arrayfun(@(x) sprintf('%d', x), x_ticks, 'UniformOutput', false));
else
    xticklabels(ax_3d, arrayfun(@(x) sprintf('%.*f', x_decimals, x), x_ticks, 'UniformOutput', false));
end

if y_decimals == 0
    yticklabels(ax_3d, arrayfun(@(y) sprintf('%d', y), y_ticks, 'UniformOutput', false));
else
    yticklabels(ax_3d, arrayfun(@(y) sprintf('%.*f', y_decimals, y), y_ticks, 'UniformOutput', false));
end

set(ax_3d, 'XColor', [0.2, 0.2, 0.2], 'YColor', [0.2, 0.2, 0.2], 'ZColor', [0.2, 0.2, 0.2]);
set(ax_3d, 'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.2);

% 右侧：等高线图 
ax_contour = subplot(1, 2, 2);
hold on;

contour_levels = [0.1, 0.3, 0.5, 0.7, 0.9];

[C, h] = contour(x_grid, y_grid, CDF_matrix, contour_levels, ...
    'LineWidth', 2.0, ...
    'Color', [0.1, 0.3, 0.7], ...  
    'ShowText', 'off');  

contour(x_grid, y_grid, CDF_matrix, contour_levels, ...
    'LineWidth', 2.0, ...
    'Color', [0.1, 0.3, 0.7]);

% 手动选择位置标注（每个等高线只标注一次）
% 找到每条等高线的中点进行标注
for i = 1:length(contour_levels)
    level = contour_levels(i);
    
    % 找到该等高线的数据
    [C_level, h_level] = contour(x_grid, y_grid, CDF_matrix, [level level]);
    
    if ~isempty(C_level)
        % 提取等高线数据
        idx = 1;
        while idx < size(C_level, 2)
            n_points = C_level(2, idx);
            if n_points > 0
                
                x_points = C_level(1, idx+1:idx+n_points);
                y_points = C_level(2, idx+1:idx+n_points);
                
                mid_idx = round(n_points/2);
                x_mid = x_points(mid_idx);
                y_mid = y_points(mid_idx);
                
                text(x_mid, y_mid, sprintf('%.1f', level), ...
                    'FontSize', 11, ...
                    'FontWeight', 'bold', ...
                    'Color', [0.1, 0.1, 0.1], ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle', ...
                    'BackgroundColor', 'white');
                
                break;  
            end
            idx = idx + n_points + 1;
        end
    end
end

xlabel('X', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y', 'FontSize', 12, 'FontWeight', 'bold');
title('CDF等高线图', 'FontSize', 14, 'FontWeight', 'bold');

xlim(ax_contour, x_limits);
ylim(ax_contour, y_limits);

grid on;
set(ax_contour, 'GridLineStyle', ':', 'GridAlpha', 0.15);
box on;

set(ax_contour, 'XTick', x_ticks);
set(ax_contour, 'YTick', y_ticks);

if x_decimals == 0
    xticklabels(ax_contour, arrayfun(@(x) sprintf('%d', x), x_ticks, 'UniformOutput', false));
else
    xticklabels(ax_contour, arrayfun(@(x) sprintf('%.*f', x_decimals, x), x_ticks, 'UniformOutput', false));
end

if y_decimals == 0
    yticklabels(ax_contour, arrayfun(@(y) sprintf('%d', y), y_ticks, 'UniformOutput', false));
else
    yticklabels(ax_contour, arrayfun(@(y) sprintf('%.*f', y_decimals, y), y_ticks, 'UniformOutput', false));
end

set(ax_contour, 'XColor', [0.2, 0.2, 0.2], 'YColor', [0.2, 0.2, 0.2]);
set(ax_contour, 'TickDir', 'out');

legend(ax_3d, {'CDF'}, ...
    'Location', 'northeast', ...
    'FontSize', 11, ...
    'Box', 'off', ...
    'TextColor', [0.2, 0.2, 0.2]);

set(gcf, 'Position', [100, 100, 1200, 500]);
set(gcf, 'Color', [0.98, 0.98, 0.98]);  

print(fig, 'CDF_600dpi.png', '-dpng', '-r600');
fprintf('图像已保存为: CDF_600dpi.png\n\n');

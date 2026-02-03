%% Joint CDF Fitting Bivariate Distribution 
% -------------------------------------------------------------------------
% Purpose:
%   Fit/compute a joint CDF surface on a 2D grid based on two columns of
%   observed data stored in an Excel file.
%
% Inputs:
%   - Excel file in the same folder (default: "Raw_Input_Data.xlsx")
%     containing two columns of data
%
% Outputs:
%   - CDF_Results.xlsx : grid points and computed CDF values
%   - CDF_600dpi.png   : CDF surface + contour plot
%
% Reference:
%   Li, Xiang-Wei, et al. "Bivariate Cubic Normal Distribution for
%   Non-Gaussian Problems." Structural Safety, vol. 112, 2025, p. 102541.
% -------------------------------------------------------------------------

clear; clc; close all;
tStart = tic;

%% 0) Add all required paths (portable)
baseFolder = pwd;                 % Use current working directory
addpath(genpath(baseFolder));

defaultExcel = fullfile(baseFolder, 'Raw_Input_Data.xlsx');

% Ensure required functions exist:
requiredFcns = {'xuFMNT','boxcox_sign_power'};
for k = 1:numel(requiredFcns)
    if exist(requiredFcns{k}, 'file') ~= 2
        error('Required function "%s" not found on path. Make sure it is under:\n%s', ...
            requiredFcns{k}, thisFolder);
    end
end

%% 1) Read observed data from Excel

% If you want to manually set a file, uncomment and edit the next line:
% excel_file_path = 'Raw_Input_Data.xlsx';

if exist('excel_file_path', 'var') ~= 1 || isempty(excel_file_path)
    excel_file_path = defaultExcel;
else
    % If user provided a relative path, interpret it relative to the script folder
    if ~isfile(excel_file_path)
        excel_file_path = fullfile(thisFolder, excel_file_path);
    end
end

if ~isfile(excel_file_path)
    error(['Excel file not found.\nExpected at:\n%s\n\n' ...
           'Tip: Put the Excel file in the same folder as this script,\n' ...
           'or set "excel_file_path" to the correct location.'], excel_file_path);
end

try
    raw_data = readtable(excel_file_path);
catch ME
    error('Failed to read Excel file:\n%s\nCheck file format/permission.', ME.message);
end

% Print column names for quick inspection
fprintf('Excel file: %s\n', excel_file_path);
fprintf('Detected columns:\n');
for iCol = 1:width(raw_data)
    fprintf('  Col %d: %s\n', iCol, raw_data.Properties.VariableNames{iCol});
end
fprintf('\n');

% Extract first two columns by default
x1 = raw_data{:, 1};
x2 = raw_data{:, 2};
col1_name = raw_data.Properties.VariableNames{1};
col2_name = raw_data.Properties.VariableNames{2};

% Basic sanity check
if ~isnumeric(x1) || ~isnumeric(x2)
    error('The first two columns must be numeric.');
end
x1 = x1(:); x2 = x2(:);

% Remove NaNs if present (keep paired samples)
validMask = isfinite(x1) & isfinite(x2);
if nnz(~validMask) > 0
    fprintf('Warning: %d rows contain NaN/Inf and will be removed.\n', nnz(~validMask));
end
x1 = x1(validMask);
x2 = x2(validMask);

if numel(x1) < 5
    error('Not enough valid data points after filtering NaN/Inf.');
end

%% 2) Compute sample moments (mean, std, skewness, kurtosis)
mu_x1  = mean(x1);
sd_x1  = std(x1);
sk_x1  = skewness(x1);
ku_x1  = kurtosis(x1);

mu_x2  = mean(x2);
sd_x2  = std(x2);
sk_x2  = skewness(x2);
ku_x2  = kurtosis(x2);

%% 3) Define evaluation grid
gridN = 30;  % Grid density (adjust as needed)

x1_min = min(x1); x1_max = max(x1);
x2_min = min(x2); x2_max = max(x2);

margin_x1 = 0.05 * (x1_max - x1_min);
margin_x2 = 0.05 * (x2_max - x2_min);

ddx = linspace(x1_min - margin_x1, x1_max + margin_x1, gridN);
ddy = linspace(x2_min - margin_x2, x2_max + margin_x2, gridN);

[x_grid, y_grid] = meshgrid(ddx, ddy);
xy_index = [x_grid(:), y_grid(:)];
GridID = (1:numel(x_grid))';

%% 4) Compute CDF on grid
total_points = size(xy_index, 1);
CDF_proposed = zeros(total_points, 1);

% Progress bar settings
nTicks = 20;
progress_interval = max(1, floor(total_points / nTicks));

fprintf('Progress: [');
fprintf(repmat('.', 1, nTicks));
fprintf(']\nProgress: [');

for i = 1:total_points
    X = xy_index(i, 1);
    Y = xy_index(i, 2);

    % Build transformed variable for joint term
    Fxy = (x1 - X) .* (x2 - Y);

    alpha  = boxcox_sign_power(Fxy, 0.5);
    Boxtry = sign(Fxy) .* abs(Fxy).^alpha;

    mu_b = mean(Boxtry);
    sd_b = std(Boxtry);
    sk_b = skewness(Boxtry);
    ku_b = kurtosis(Boxtry);

    % Marginal CDFs and joint CDF term
    cdfx  = normcdf(xuFMNT(mu_x1, sd_x1, sk_x1, ku_x1, X));
    cdfy  = normcdf(xuFMNT(mu_x2, sd_x2, sk_x2, ku_x2, Y));
    cdfxy = normcdf(xuFMNT(mu_b,  sd_b,  sk_b,  ku_b,  0));

    CDF_proposed(i) = 0.5 * (cdfx + cdfy - cdfxy);

    % Update progress
    if mod(i, progress_interval) == 0 || i == total_points
        fprintf('#');
    end
end
fprintf('CDF computation finished.\n\n');

%% 5) Save results to Excel
output_file = 'CDF_Results.xlsx';
full_output_path = fullfile(baseFolder, output_file);

results_table = table(GridID, xy_index(:,1), xy_index(:,2), CDF_proposed, ...
    'VariableNames', {'GridID','X','Y','CDF'});

writetable(results_table, full_output_path, 'Sheet', 'CDF_Results');
fprintf('CDF results saved to:\n%s\n\n', full_output_path);

%% 6) Plot CDF surface + contour
CDF_matrix = reshape(CDF_proposed, size(x_grid));

%% 6) Plot CDF surface + contour (LaTeX style)
fig = figure('Color','w','Position',[100, 100, 1200, 520]);

t = tiledlayout(fig, 1, 2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Font sizes (LaTeX-style)
baseFS  = 12;
titleFS = 14;
lw      = 1.2;

cmap = parula(256);

%% ---------------- Left: 3D surface ----------------
ax1 = nexttile(t,1);
hold(ax1,'on'); box(ax1,'on');

s = surf(ax1, x_grid, y_grid, CDF_matrix);
s.EdgeColor = 'none';
shading(ax1,'interp');
colormap(ax1, cmap);

cb1 = colorbar(ax1);
cb1.Label.String = '$F_{X,Y}(x,y)$';
cb1.Label.Interpreter = 'latex';
cb1.FontSize = baseFS;

camlight(ax1,'headlight');
lighting(ax1,'gouraud');
material(ax1,'dull');

xlabel(ax1, ['$' col1_name '$'], ...
    'Interpreter','latex', ...
    'FontSize',baseFS);

ylabel(ax1, ['$' col2_name '$'], ...
    'Interpreter','latex', ...
    'FontSize',baseFS);

zlabel(ax1, '$\mathrm{CDF}$', ...
    'Interpreter','latex', ...
    'FontSize',baseFS);

title(ax1, 'Joint CDF surface', ...
    'Interpreter','latex', ...
    'FontSize',titleFS);

zlim(ax1,[0 1]);
view(ax1,40,28);
grid(ax1,'on');

ax1.GridAlpha = 0.12;
ax1.LineWidth = 1.0;
ax1.TickDir   = 'out';

% Tick labels in LaTeX
ax1.TickLabelInterpreter = 'latex';

%% ---------------- Right: contour plot ----------------
ax2 = nexttile(t,2);
hold(ax2,'on'); box(ax2,'on');

levels = [0.05 0.1 0.2 0.3 0.5 0.7 0.9 0.95];

% Filled contours
contourf(ax2, x_grid, y_grid, CDF_matrix, levels, ...
    'LineStyle','none');
colormap(ax2, cmap);

cb2 = colorbar(ax2);
cb2.Label.String = '$F_{X,Y}(x,y)$';
cb2.Label.Interpreter = 'latex';
cb2.FontSize = baseFS;

% Contour lines
[C,hc] = contour(ax2, x_grid, y_grid, CDF_matrix, levels, ...
    'LineColor',[0.15 0.15 0.15], ...
    'LineWidth',lw);

clabel(C,hc, ...
    'Interpreter','latex', ...
    'FontSize',10, ...
    'Color',[0.1 0.1 0.1], ...
    'LabelSpacing',400);

xlabel(ax2, ['$' col1_name '$'], ...
    'Interpreter','latex', ...
    'FontSize',baseFS);

ylabel(ax2, ['$' col2_name '$'], ...
    'Interpreter','latex', ...
    'FontSize',baseFS);

title(ax2, 'Joint CDF contours', ...
    'Interpreter','latex', ...
    'FontSize',titleFS);

grid(ax2,'on');
ax2.GridAlpha = 0.12;
ax2.LineWidth = 1.0;
ax2.TickDir   = 'out';

ax2.TickLabelInterpreter = 'latex';

axis(ax2,'tight');

% Match axes
xlim(ax2, xlim(ax1));
ylim(ax2, ylim(ax1));

% Export (LaTeX-safe)
outPng = fullfile(baseFolder,'CDF_600dpi.png');
exportgraphics(fig, outPng, 'Resolution',600);
fprintf('Figure saved as:\n%s\n\n', outPng);


%%
fprintf('Done. Elapsed time: %.2f s\n', toc(tStart));

%% -------- Local helper functions --------
function d = chooseDecimals(rangeVal)
% Choose number of decimals based on axis range
    if rangeVal > 10
        d = 0;
    elseif rangeVal > 1
        d = 1;
    elseif rangeVal > 0.1
        d = 2;
    else
        d = 3;
    end
end

function labels = formatTicks(ticks, decimals)
% Format tick labels with specified decimals
    if decimals == 0
        labels = arrayfun(@(x) sprintf('%d', round(x)), ticks, 'UniformOutput', false);
    else
        labels = arrayfun(@(x) sprintf(['%0.', num2str(decimals), 'f'], x), ticks, 'UniformOutput', false);
    end
end

function labelContourOnce(ax, C, levels)
% Place one text label per contour level using the contour matrix C.
% C format: [level; nPoints] followed by nPoints of [x;y].
    idx = 1;
    placed = containers.Map('KeyType','double','ValueType','logical');
    for lv = levels
        placed(lv) = false;
    end

    while idx < size(C,2)
        level = C(1, idx);
        nPts  = C(2, idx);

        if isKey(placed, level) && ~placed(level) && nPts > 2
            pts = C(:, idx+1:idx+nPts);
            midIdx = max(1, round(nPts/2));
            x_mid = pts(1, midIdx);
            y_mid = pts(2, midIdx);

            text(ax, x_mid, y_mid, sprintf('%.1f', level), ...
                'FontSize', 11, 'FontWeight', 'bold', 'Color', [0.1 0.1 0.1], ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'BackgroundColor', 'white');
            placed(level) = true;
        end

        idx = idx + nPts + 1;
    end
end

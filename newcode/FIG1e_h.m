% 四子图时空斑图 - 4x1垂直排列
clc, clear, close all;

% 基础参数设置
n = 83;           % 振荡器数量
r = 2;            % 耦合范围
sigma = 1;        % 成对耦合强度
base_sigma_delta = 5;  % 基础三元耦合强度
frequency = 0.01; % 周期信号频率

% 模拟参数
T = 1000;          
dt = 0.01;
steps = T/dt;

% 参数组合
D_values = [0, 0, 1, 1];
A_values = [0, 4.5, 0, 4.5];
labels = {'(a) D=0, A=0', '(b) D=0, A=4.5', '(c) D=1, A=0', '(d) D=1, A=4.5'};

% 创建大图窗 - 4x1垂直布局
figure('Position', [100, 50, 1400, 1200], 'Color', 'white');

% 颜色映射设置
color_positions = [0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 1.0];
base_colors = [
    0.8, 0.2, 0.2;     % 红色 (-π)
    0.9, 0.4, 0.2;     % 红橙色
    0.9, 0.6, 0.2;     % 橙色
    0.9, 0.8, 0.3;     % 黄橙色
    0.7, 0.9, 0.4;     % 黄绿色
    0.3, 0.8, 0.6;     % 青绿色
    0.2, 0.5, 0.8;     % 蓝色
    0.2, 0.3, 0.7;     % 深蓝色 (π)
];

n_colors = 512;
interp_positions = linspace(0, 1, n_colors);
custom_colormap = zeros(n_colors, 3);
for i = 1:3
    custom_colormap(:, i) = interp1(color_positions, base_colors(:, i), ...
                                   interp_positions, 'pchip');
end

% 对每个参数组合运行仿真并绘制子图
for p = 1:4
    D = D_values(p);
    amplitude = A_values(p);
    
    fprintf('正在计算 %s...\n', labels{p});
    
    % 初始化
    theta = 2*pi*rand(n, 1) - pi;
    theta_history = zeros(steps, n);
    
    % 时间演化
    for t = 1:steps
        current_time = t * dt;
        sigma_delta = base_sigma_delta + amplitude * sin(2*pi*frequency*current_time);
        theta_history(t, :) = theta';
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        noise = sqrt(2*D*dt) * randn(n, 1);
        theta = theta + dtheta * dt + noise;
        theta = mod(theta + pi, 2*pi) - pi;
    end
    
    % 创建子图 - 4行1列排列
    subplot(4, 1, p);
    
    time_axis = (1:steps) * dt;
    oscillator_indices = 0:(n-1);
    imagesc(time_axis, oscillator_indices, theta_history');
    
    % 应用颜色映射
    colormap(custom_colormap);
    caxis([-pi, pi]);
    
    % 设置坐标轴
    xlabel('时间', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('node idx', 'FontSize', 11, 'FontWeight', 'bold');
    title(labels{p}, 'FontSize', 13, 'FontWeight', 'bold');
    
    set(gca, 'FontSize', 10);
    set(gca, 'LineWidth', 1);
    set(gca, 'TickDir', 'out');
    set(gca, 'Box', 'on');
    xlim([0, T]);
    ylim([0, n-1]);
    set(gca, 'YDir', 'normal');
    
    % 压扁振荡器方向
    pos = get(gca, 'Position');
    pos(4) = pos(4) * 0.7;  % 压扁高度
    set(gca, 'Position', pos);
end

% 添加总标题
sgtitle('时空斑图：不同噪声和驱动参数的影响', 'FontSize', 16, 'FontWeight', 'bold');

% 添加共同的颜色条
h = colorbar('Position', [0.92, 0.15, 0.02, 0.7]);
h.Label.String = '相位 (弧度)';
h.Label.FontSize = 12;
h.Label.FontWeight = 'bold';
h.Ticks = [-pi, -pi/2, 0, pi/2, pi];
h.TickLabels = {'-π', '-π/2', '0', 'π/2', 'π'};
h.FontSize = 10;

% 添加参数说明
annotation('textbox', [0.02, 0.02, 0.5, 0.03], ...
    'String', sprintf('基础参数: n=%d, r=%d, σ=%d, σ_Δ=%d±A, f=%.3f Hz', ...
                     n, r, sigma, base_sigma_delta, frequency), ...
    'FontSize', 10, 'BackgroundColor', 'white', 'EdgeColor', 'black');

fprintf('四行一列时空斑图绘制完成！\n');

function dtheta = compute_interactions(theta, n, r, sigma, sigma_delta)
    dtheta = zeros(n, 1);
    for i = 1:n
        pair_interaction = 0;
        for j = i-r:i+r
            j_idx = mod(j-1, n) + 1;
            if j_idx ~= i
                pair_interaction = pair_interaction + sin(theta(j_idx) - theta(i));
            end
        end
        pair_interaction = sigma * pair_interaction / (2*r);
        
        triad_interaction = 0;
        count = 0;
        for j = i-r:i+r
            for k = i-r:i+r
                j_idx = mod(j-1, n) + 1;
                k_idx = mod(k-1, n) + 1;
                if j_idx ~= i && k_idx ~= i && j_idx ~= k_idx
                    triad_interaction = triad_interaction + sin(theta(j_idx) + theta(k_idx) - 2*theta(i));
                    count = count + 1;
                end
            end
        end
        if count > 0
            triad_interaction = sigma_delta * triad_interaction / (2*r*(2*r-1));
        end
        dtheta(i) = pair_interaction + triad_interaction;
    end
end
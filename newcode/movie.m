clc, clear, close all;

% Set two different random seeds
initial_seed = 145;    % For initial conditions
noise_seed = 6790;     % For noise

fprintf('Initial condition seed: %d\n', initial_seed);
fprintf('Noise seed: %d\n', noise_seed);

% Parameter settings
n = 83;          
r = 1;           
sigma = 1;       
base_sigma_delta = 5;     
frequency = 0.01;         

% Simulation parameters
T = 600;          
dt = 0.01;        
steps = T/dt;

% Four conditions
conditions = [
    struct('A', 0, 'D', 0, 'title', 'A=0, D=0')
    struct('A', 4.5, 'D', 0, 'title', 'A=4.5, D=0')
    struct('A', 0, 'D', 1, 'title', 'A=0, D=1')
    struct('A', 4.5, 'D', 1, 'title', 'A=4.5, D=1')
];

% Animation parameters - different conditions use different frame intervals
frame_intervals = [60, 60, 60, 60];  % Conditions 1,2 use 200, conditions 3,4 use 60

% Calculate frame count for each condition
all_save_frames = cell(4, 1);
all_num_frames = zeros(4, 1);
for cond = 1:4
    all_save_frames{cond} = 1:frame_intervals(cond):steps;
    all_num_frames(cond) = length(all_save_frames{cond});
end

max_frames = max(all_num_frames);

% Pre-generate all noise sequences
fprintf('Pre-generating noise sequences...\n');
rng(noise_seed);
all_noise_sequences = cell(4, 1);
for cond = 1:4
    if conditions(cond).D > 0
        all_noise_sequences{cond} = sqrt(2*conditions(cond).D*dt) * randn(n, steps);
    else
        all_noise_sequences{cond} = zeros(n, steps);
    end
end

% Pre-generate all initial conditions
fprintf('Pre-generating initial conditions...\n');
rng(initial_seed);
all_initial_conditions = cell(4, 1);
for cond = 1:4
    all_initial_conditions{cond} = 2*pi*rand(n, 1) - pi;
end

% Store all data
all_theta_history = cell(4, 1);
all_p_order_history = cell(4, 1);
all_spacetime_data = cell(4, 1);
all_time_history = cell(4, 1);

fprintf('Starting simulation of four conditions...\n');

% Simulate each condition
for cond = 1:4
    fprintf('Condition %d: %s (Frame interval: %d, Total frames: %d)\n', cond, conditions(cond).title, frame_intervals(cond), all_num_frames(cond));
    
    A = conditions(cond).A;
    D = conditions(cond).D;
    
    current_frames = all_num_frames(cond);
    theta_history = zeros(n, current_frames);
    p_order_history = zeros(current_frames, 1);
    time_history = zeros(current_frames, 1);
    spacetime_data = zeros(steps, n);
    
    % Use pre-generated initial conditions
    theta = all_initial_conditions{cond};
    
    frame_idx = 1;
    for t = 1:steps
        current_time = t * dt;
        sigma_delta = base_sigma_delta + A * sin(2*pi*frequency*current_time);
        
        % Save spacetime data
        spacetime_data(t, :) = theta';
        
        % Save animation frame data
        if any(all_save_frames{cond} == t)
            theta_history(:, frame_idx) = theta;
            p_order_history(frame_idx) = calculate_p_order(theta, n, r);
            time_history(frame_idx) = current_time;
            frame_idx = frame_idx + 1;
        end
        
        % Calculate interactions
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        
        % Use pre-generated noise
        noise = all_noise_sequences{cond}(:, t);
        
        % Update phases
        theta = theta + dtheta * dt + noise;
        theta = mod(theta + pi, 2*pi) - pi;
    end
    
    all_theta_history{cond} = theta_history;
    all_p_order_history{cond} = p_order_history;
    all_spacetime_data{cond} = spacetime_data;
    all_time_history{cond} = time_history;
end

% Save all data and seeds
save_data = struct();
save_data.initial_seed = initial_seed;
save_data.noise_seed = noise_seed;
save_data.initial_conditions = all_initial_conditions;
save_data.noise_sequences = all_noise_sequences;
save_data.parameters.n = n;
save_data.parameters.r = r;
save_data.parameters.sigma = sigma;
save_data.parameters.base_sigma_delta = base_sigma_delta;
save_data.parameters.frequency = frequency;
save_data.parameters.T = T;
save_data.parameters.dt = dt;
save_data.conditions = conditions;
save_data.frame_intervals = frame_intervals;

save('simulation_data.mat', 'save_data');
fprintf('All data has been saved to simulation_data.mat\n');

fprintf('Simulation complete, starting animation creation...\n');

% Create color mapping
color_positions = [0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 1.0];
base_colors = [
    0.8, 0.2, 0.2;     % Red (-π)
    0.9, 0.4, 0.2;     
    0.9, 0.6, 0.2;     
    0.9, 0.8, 0.3;     
    0.7, 0.9, 0.4;     
    0.3, 0.8, 0.6;     
    0.2, 0.5, 0.8;     
    0.2, 0.3, 0.7;     % Deep blue (π)
];

n_colors = 512;
interp_positions = linspace(0, 1, n_colors);
custom_colormap = zeros(n_colors, 3);
for i = 1:3
    custom_colormap(:, i) = interp1(color_positions, base_colors(:, i), ...
                                   interp_positions, 'pchip');
end

% Create fixed-size animation window (2000x1250)
fig = figure('Position', [100, 100, 2000, 1250], 'Color', 'white');
set(fig, 'Resize', 'off');

% Pre-create all subplots
subplot_handles = cell(3, 4);
for row = 1:3
    for col = 1:4
        subplot_handles{row, col} = subplot(3, 4, (row-1)*4 + col);
    end
end

% Initialize first row: P_order plots
p_order_handles = cell(4, 1);
for col = 1:4
    axes(subplot_handles{1, col});
    plot(all_time_history{col}, all_p_order_history{col}, 'b-', 'LineWidth', 2);
    hold on;
    p_order_handles{col}.marker = plot(all_time_history{col}(1), all_p_order_history{col}(1), ...
        'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'red');
    p_order_handles{col}.vline = plot([all_time_history{col}(1), all_time_history{col}(1)], ...
        [0, 1], 'r--', 'LineWidth', 2);
    
    title(conditions(col).title, 'FontSize', 16, 'FontWeight', 'bold');
    xlabel('Time', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('R', 'FontSize', 14, 'FontWeight', 'bold');
    xlim([0, T]);
    ylim([0, 1]);
    grid off;
    set(gca, 'FontSize', 13, 'LineWidth', 2.5);
end

% Initialize second row: spacetime patterns
spacetime_handles = cell(4, 1);
for col = 1:4
    axes(subplot_handles{2, col});
    
    time_axis = (1:steps) * dt;
    oscillator_indices = 0:(n-1);
    spacetime_handles{col}.img = imagesc(time_axis, oscillator_indices, all_spacetime_data{col}');
    colormap(custom_colormap);
    caxis([-pi, pi]);
    
    hold on;
    spacetime_handles{col}.vline = plot([all_time_history{col}(1), all_time_history{col}(1)], ...
        [0, n-1], 'r-', 'LineWidth', 3);
    
    xlabel('Time', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('Node Index', 'FontSize', 14, 'FontWeight', 'bold');
    xlim([0, T]);
    ylim([0, n-1]);
    set(gca, 'YDir', 'normal');
    grid off;
    set(gca, 'FontSize', 13, 'LineWidth', 2.5);
end

% Initialize third row: phase animation (with colors)
phase_handles = cell(4, 1);
for col = 1:4
    axes(subplot_handles{3, col});
    
    % Calculate initial local order parameter to determine colors (using 0.93 threshold)
    theta_initial = all_theta_history{col}(:, 1);
    local_order = calculate_local_order(theta_initial, n, r);
    colors = zeros(n, 3);
    for i = 1:n
        if local_order(i) >= 0.93  % Keep 0.93 threshold for color determination
            colors(i, :) = [1, 0, 0];
        else
            colors(i, :) = [0, 0, 1];
        end
    end
    
    phase_handles{col}.scatter = scatter(1:n, theta_initial, 60, colors, 'filled', 'o');
    
    xlabel('Node Index', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('Phase (rad)', 'FontSize', 14, 'FontWeight', 'bold');
    ylim([-pi, pi]);
    xlim([1, n]);
    yticks([-pi, -pi/2, 0, pi/2, pi]);
    yticklabels({'-π', '-π/2', '0', 'π/2', 'π'});
    grid off;
    set(gca, 'FontSize', 13, 'LineWidth', 2.5);
end

sgtitle('Network stochastic resonance under higher-order interaction', 'FontSize', 20, 'FontWeight', 'bold');

% Time display
time_text = annotation('textbox', [0.44, 0.89, 0.10, 0.03], ...
    'String', sprintf('Time: %.2f', all_time_history{1}(1)), ...
    'FontSize', 18, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
    'BackgroundColor', 'white', 'EdgeColor', 'black');

% Add color legend
annotation('textbox', [0.01, 0, 0.25, 0.06], ...
    'String', 'Red: Locally Ordered (O_j≥0.85)   Blue: Locally Disordered (O_j<0.85)', ...
    'FontSize', 11, 'FontWeight', 'bold', 'Color', 'black', ...
    'BackgroundColor', 'none', 'EdgeColor', 'none');

% Precisely adjust subplot positions
subplot_width = 0.18;
subplot_height = 0.22;
left_margin = 0.08;
bottom_margin = 0.10;
h_spacing = 0.04;
v_spacing = 0.06;

for row = 1:3
    for col = 1:4
        left = left_margin + (col-1) * (subplot_width + h_spacing);
        bottom = bottom_margin + (3-row) * (subplot_height + v_spacing);
        set(subplot_handles{row, col}, 'Position', [left, bottom, subplot_width, subplot_height]);
    end
end

fprintf('Starting animation playback and saving...\n');

% Start saving MP4 directly
video_filename = 'network_stochastic_resonance.mp4';
writerObj = VideoWriter(video_filename, 'MPEG-4');
writerObj.FrameRate = 15;
writerObj.Quality = 95;
open(writerObj);

% Play animation and save simultaneously - using time synchronization instead of frame synchronization
for frame = 1:max_frames
    % Calculate current animation time progress (0 to 1)
    time_progress = (frame - 1) / (max_frames - 1);
    
    % Update all graphics
    for col = 1:4
        % Calculate corresponding frame index based on time progress
        actual_frame = round(1 + time_progress * (all_num_frames(col) - 1));
        actual_frame = max(1, min(actual_frame, all_num_frames(col)));
        
        current_time = all_time_history{col}(actual_frame);
        
        % Update P_order plot
        if isvalid(p_order_handles{col}.marker)
            set(p_order_handles{col}.marker, 'XData', current_time, ...
                'YData', all_p_order_history{col}(actual_frame));
            set(p_order_handles{col}.vline, 'XData', [current_time, current_time]);
        end
        
        % Update spacetime pattern timeline
        if isvalid(spacetime_handles{col}.vline)
            set(spacetime_handles{col}.vline, 'XData', [current_time, current_time]);
        end
        
        % Update phase plot
        theta_current = all_theta_history{col}(:, actual_frame);
        local_order = calculate_local_order(theta_current, n, r);
        colors = zeros(n, 3);
        for i = 1:n
            if local_order(i) >= 0.85
                colors(i, :) = [1, 0, 0];
            else
                colors(i, :) = [0, 0, 1];
            end
        end
        
        if isvalid(phase_handles{col}.scatter)
            set(phase_handles{col}.scatter, 'YData', theta_current, 'CData', colors);
        end
    end
    
    % Update time display (using first condition's time)
    display_frame = round(1 + time_progress * (all_num_frames(1) - 1));
    display_frame = max(1, min(display_frame, all_num_frames(1)));
    display_time = all_time_history{1}(display_frame);
    set(time_text, 'String', sprintf('Time: %.2f', display_time));
    
    drawnow;
    
    frame_data = getframe(gcf);
    writeVideo(writerObj, frame_data);
    
    if mod(frame, 20) == 0
        fprintf('Progress: %.1f%%\n', 100*frame/max_frames);
    end
end

close(writerObj);
fprintf('MP4 animation saved as: %s\n', video_filename);

% Helper functions
function dtheta = compute_interactions(theta, n, r, sigma, sigma_delta)
    dtheta = zeros(n, 1);
    for i = 1:n
        pair_sum = 0;
        for j = i-r:i+r
            j_idx = mod(j-1, n) + 1;
            if j_idx ~= i
                pair_sum = pair_sum + sin(theta(j_idx) - theta(i));
            end
        end
        
        triad_sum = 0;
        for j = i-r:i+r
            for k = i-r:i+r
                j_idx = mod(j-1, n) + 1;
                k_idx = mod(k-1, n) + 1;
                if j_idx ~= i && k_idx ~= i && j_idx ~= k_idx
                    triad_sum = triad_sum + sin(theta(j_idx) + theta(k_idx) - 2*theta(i));
                end
            end
        end
        
        dtheta(i) = sigma * pair_sum / (2*r) + sigma_delta * triad_sum / (2*r*(2*r-1));
    end
end

function p_order = calculate_p_order(theta, n, r)
    local_order = calculate_local_order(theta, n, r);
    disordered_count = sum(local_order < 0.85);  % Keep 0.85 for P_order calculation
    p_order = 1 - disordered_count/n;
end

function local_order = calculate_local_order(theta, n, r)
    local_order = zeros(n, 1);
    for j = 1:n
        local_sum = 0;
        for k = j-r:j+r
            k_idx = mod(k-1, n) + 1;
            local_sum = local_sum + exp(1i*theta(k_idx));
        end
        local_order(j) = abs(local_sum)/(2*r+1);
    end
end
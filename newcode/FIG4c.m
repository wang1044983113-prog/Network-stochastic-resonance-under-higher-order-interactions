clc, clear, close all;

% Record start time
tic;

% Basic parameter settings
n = 83;          % Number of oscillators
r = 2;           % Fixed coupling range

% Different pairwise coupling strengths
sigma_values = 1:1:5;
num_sigma = length(sigma_values);

% Periodic signal parameters
base_sigma_delta = 5;     % Base triad coupling strength
amplitude = 4.5;          % Periodic signal amplitude
frequency = 0.01;         % Periodic signal frequency

% Simulation parameters
T = 2000;         % Total simulation time
dt = 0.01;        % Time step
steps = T/dt;
num_samples = 160; % Number of samples

% Noise intensity range
D_values = 0.1:0.1:3;
num_D = length(D_values);

% Store results - 3D array: [sigma_index, D_index, sample]
all_results = zeros(num_sigma, num_D, num_samples);
mean_amplitudes = zeros(num_sigma, num_D);

fprintf('Starting parallel computation of average response amplitude for different pairwise coupling strengths...\n');
fprintf('Total simulation time: %.1f\n', T);
fprintf('Number of samples: %d\n', num_samples);
fprintf('Fixed coupling range: r = %d\n', r);
fprintf('Pairwise coupling strength range: [%.1f, %.1f]\n', min(sigma_values), max(sigma_values));
fprintf('Noise intensity range: [%.1f, %.1f]\n', min(D_values), max(D_values));

% Compute for each pairwise coupling strength
for sigma_idx = 1:num_sigma
    sigma = sigma_values(sigma_idx);
    fprintf('\n=== Computing pairwise coupling strength sigma = %.1f ===\n', sigma);
    
    % Parallel computation of response amplitudes for different samples
    parfor sample = 1:num_samples
        fprintf('  Sample %d/%d (sigma=%.1f)...\n', sample, num_samples, sigma);
        
        % Store response amplitudes for all D values under current sample
        amplitudes_for_sample = zeros(num_D, 1);
        
        % Simulate for each D value
        for d_idx = 1:num_D
            D = D_values(d_idx);
            
            % Random initial phases
            theta = 2*pi*rand(n, 1) - pi;
            
            % Store P_order time series
            p_order_series = zeros(steps, 1);
            
            % Time evolution simulation
            for t = 1:steps
                current_time = t * dt;
                
                % Calculate triad coupling strength at current time
                sigma_delta = base_sigma_delta + amplitude * sin(2*pi*frequency*current_time);
                
                % Calculate and store P_order
                p_order_series(t) = calculate_p_order(theta, n, r);
                
                % Calculate interaction forces
                dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
                
                % Generate Gaussian white noise
                noise = sqrt(2*D*dt) * randn(n, 1);
                
                % Update phases
                theta = theta + dtheta * dt + noise;
                
                % Ensure phases are within [-π, π] range
                theta = mod(theta + pi, 2*pi) - pi;
            end
            
            % Calculate response amplitude
            amplitudes_for_sample(d_idx) = calculate_response_amplitude(p_order_series, frequency, T);
        end
        
        % Store results for current sample
        all_results(sigma_idx, :, sample) = amplitudes_for_sample;
    end
    
    % Calculate average response amplitude across all samples for current sigma value
    for d_idx = 1:num_D
        mean_amplitudes(sigma_idx, d_idx) = mean(squeeze(all_results(sigma_idx, d_idx, :)));
    end
    
    fprintf('Pairwise coupling strength sigma = %.1f completed\n', sigma);
end

% Calculate total runtime
total_time = toc;
fprintf('\nAll computations completed! Total runtime: %.2f seconds\n', total_time);

% Plot comparison results
figure('Position', [100, 100, 1000, 700], 'Color', 'white');

% Define colors and line styles - prepared for 9 lines
colors = [
    0.8, 0.2, 0.2;  % Red
    0.2, 0.6, 0.8;  % Blue
    0.2, 0.8, 0.2;  % Green
    0.8, 0.4, 0.2;  % Orange
    0.6, 0.2, 0.8;  % Purple
    0.8, 0.8, 0.2;  % Yellow
    0.2, 0.8, 0.8;  % Cyan
    0.8, 0.2, 0.8;  % Magenta
    0.4, 0.4, 0.4   % Gray
];

line_styles = {'-', '--', '-.', ':', '-', '--', '-.', ':', '-'};
markers = {'o', 's', '^', 'd', 'v', 'p', 'h', '*', '+'};

hold on;
legend_entries = cell(num_sigma, 1);

for sigma_idx = 1:num_sigma
    plot(D_values, mean_amplitudes(sigma_idx, :), ...
         'LineStyle', line_styles{sigma_idx}, ...
         'Marker', markers{sigma_idx}, ...
         'LineWidth', 2.5, ...
         'MarkerSize', 8, ...
         'Color', colors(sigma_idx, :), ...
         'MarkerFaceColor', colors(sigma_idx, :) * 0.7 + [0.3, 0.3, 0.3]);
    
    legend_entries{sigma_idx} = sprintf('\\sigma = %.1f', sigma_values(sigma_idx));
end

hold off;

% Beautify plot
title(sprintf('Average Response Amplitude vs Noise Intensity for Different Pairwise Coupling Strengths (r = %d)', r), 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Noise Intensity D', 'FontSize', 14);
ylabel('Average Response Amplitude', 'FontSize', 14);
legend(legend_entries, 'Location', 'best', 'FontSize', 11, 'NumColumns', 2);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Set axis ranges
xlim([min(D_values)-0.1, max(D_values)+0.1]);
ylim([0, max(mean_amplitudes(:))*1.1]);

% Output detailed statistical results
fprintf('\n=== Detailed Results Statistics ===\n');
for sigma_idx = 1:num_sigma
    sigma = sigma_values(sigma_idx);
    max_amp = max(mean_amplitudes(sigma_idx, :));
    min_amp = min(mean_amplitudes(sigma_idx, :));
    [~, max_idx] = max(mean_amplitudes(sigma_idx, :));
    [~, min_idx] = min(mean_amplitudes(sigma_idx, :));
    
    fprintf('σ = %.1f:\n', sigma);
    fprintf('  Maximum response amplitude: %.6f (D = %.2f)\n', max_amp, D_values(max_idx));
    fprintf('  Minimum response amplitude: %.6f (D = %.2f)\n', min_amp, D_values(min_idx));
    fprintf('  Dynamic range: %.6f\n', max_amp - min_amp);
    fprintf('  Optimal noise intensity: D = %.2f\n', D_values(max_idx));
    fprintf('\n');
end

% Find global optimum
[global_max, global_indices] = max(mean_amplitudes(:));
[sigma_opt_idx, d_opt_idx] = ind2sub(size(mean_amplitudes), global_indices);
fprintf('=== Global Optimum ===\n');
fprintf('Optimal configuration: σ = %.1f, D = %.2f\n', sigma_values(sigma_opt_idx), D_values(d_opt_idx));
fprintf('Maximum response amplitude: %.6f\n', global_max);

% Analyze the effect of pairwise coupling strength
fprintf('\n=== Pairwise Coupling Strength Effect Analysis ===\n');
% Calculate average response amplitude for each sigma value (averaged over all D)
avg_response_by_sigma = mean(mean_amplitudes, 2);
max_response_by_sigma = max(mean_amplitudes, [], 2);

for sigma_idx = 1:num_sigma
    fprintf('σ = %.1f: Average response = %.6f, Maximum response = %.6f\n', ...
        sigma_values(sigma_idx), avg_response_by_sigma(sigma_idx), max_response_by_sigma(sigma_idx));
end

% Analyze optimal noise intensity variation with sigma
fprintf('\n=== Optimal Noise Intensity Trend ===\n');
optimal_D_by_sigma = zeros(num_sigma, 1);
for sigma_idx = 1:num_sigma
    [~, opt_idx] = max(mean_amplitudes(sigma_idx, :));
    optimal_D_by_sigma(sigma_idx) = D_values(opt_idx);
    fprintf('σ = %.1f: Optimal D = %.2f\n', sigma_values(sigma_idx), optimal_D_by_sigma(sigma_idx));
end

% Helper function 1: Calculate interactions
function dtheta = compute_interactions(theta, n, r, sigma, sigma_delta)
    dtheta = zeros(n, 1);
    
    for i = 1:n
        % Pairwise interaction term
        pair_interaction = 0;
        for j = i-r:i+r
            j_idx = mod(j-1, n) + 1;
            if j_idx ~= i
                pair_interaction = pair_interaction + sin(theta(j_idx) - theta(i));
            end
        end
        pair_interaction = sigma * pair_interaction / (2*r);
        
        % Triad interaction term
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

% Helper function 2: Calculate P_order
function p_order = calculate_p_order(theta, n, r)
    local_order = zeros(n, 1);
    for j = 1:n
        local_sum = 0;
        for k = j-r:j+r
            k_idx = mod(k-1, n) + 1;
            local_sum = local_sum + exp(1i*theta(k_idx));
        end
        local_order(j) = abs(local_sum)/(2*r+1);
    end
    
    disordered_count = sum(local_order < 0.85);
    p_order = 1 - disordered_count/n;
end

% Helper function 3: Calculate response amplitude
function amplitude = calculate_response_amplitude(x_series, w, T)
    % Calculate response amplitude according to given formula
    % x_series: P_order time series
    % w: frequency (not angular frequency)
    % T: total time
    
    dt = T / length(x_series);
    w_angular = 2 * pi * w;
    
    % Use cumulative summation instead of creating large arrays to avoid memory issues
    N = length(x_series);
    B_S_sum = 0;
    B_C_sum = 0;
    
    for i = 1:N
        t_i = (i-1) * dt;
        B_S_sum = B_S_sum + x_series(i) * sin(w_angular * t_i) * dt;
        B_C_sum = B_C_sum + x_series(i) * cos(w_angular * t_i) * dt;
    end
    
    % Calculate B_S and B_C
    B_S = (2/T) * B_S_sum;
    B_C = (2/T) * B_C_sum;
    
    % Calculate response amplitude
    amplitude = sqrt(B_S^2 + B_C^2);
end
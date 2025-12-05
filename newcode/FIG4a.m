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
mean_SNR = zeros(num_sigma, num_D);

fprintf('Starting parallel computation of SNR for different pairwise coupling strengths...\n');
fprintf('Total simulation time: %.1f\n', T);
fprintf('Number of samples: %d\n', num_samples);
fprintf('Fixed coupling range: r = %d\n', r);
fprintf('Pairwise coupling strength range: [%.1f, %.1f]\n', min(sigma_values), max(sigma_values));
fprintf('Noise intensity range: [%.1f, %.1f]\n', min(D_values), max(D_values));

% Store computation time for each sigma value
sigma_computation_times = zeros(num_sigma, 1);
total_samples_completed = 0;

% Compute for each pairwise coupling strength
for sigma_idx = 1:num_sigma
    sigma = sigma_values(sigma_idx);
    fprintf('\n=== Computing pairwise coupling strength sigma = %.1f (%d/%d) ===\n', sigma, sigma_idx, num_sigma);
    
    % Record start time for current sigma value
    sigma_start_time = tic;
    
    % Parallel computation of SNR for different samples
    parfor sample = 1:num_samples
        fprintf('  Sample %d/%d (sigma=%.1f)...\n', sample, num_samples, sigma);
        
        % Store SNR for all D values under current sample
        SNR_for_sample = zeros(num_D, 1);
        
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
            
            % Calculate SNR
            SNR_for_sample(d_idx) = calculate_SNR(p_order_series, frequency, T);
        end
        
        % Store results for current sample
        all_results(sigma_idx, :, sample) = SNR_for_sample;
    end
    
    % Calculate average SNR across all samples for current sigma value
    for d_idx = 1:num_D
        mean_SNR(sigma_idx, d_idx) = mean(squeeze(all_results(sigma_idx, d_idx, :)));
    end
    
    % Record computation time for current sigma value
    sigma_computation_times(sigma_idx) = toc(sigma_start_time);
    total_samples_completed = total_samples_completed + num_samples;
    
    % Output computation statistics for current sigma
    fprintf('Pairwise coupling strength sigma = %.1f completed\n', sigma);
    fprintf('  Computation time: %.2f seconds\n', sigma_computation_times(sigma_idx));
    fprintf('  Average time per sample: %.2f seconds\n', sigma_computation_times(sigma_idx) / num_samples);
    fprintf('  Total samples completed: %d/%d\n', total_samples_completed, num_sigma * num_samples);
    
    % Estimate remaining time
    if sigma_idx < num_sigma
        avg_time_per_sigma = mean(sigma_computation_times(1:sigma_idx));
        remaining_sigma = num_sigma - sigma_idx;
        estimated_remaining_time = avg_time_per_sigma * remaining_sigma;
        fprintf('  Estimated remaining time: %.2f seconds (%.1f minutes)\n', estimated_remaining_time, estimated_remaining_time/60);
    end
end

% Calculate total runtime
total_time = toc;
fprintf('\nAll computations completed! Total runtime: %.2f seconds (%.1f minutes)\n', total_time, total_time/60);

% Output detailed time statistics
fprintf('\n=== Detailed Computation Time Statistics ===\n');
for sigma_idx = 1:num_sigma
    fprintf('σ = %.1f: %.2f seconds (%.1f minutes, %.2f seconds/sample)\n', ...
        sigma_values(sigma_idx), sigma_computation_times(sigma_idx), ...
        sigma_computation_times(sigma_idx)/60, sigma_computation_times(sigma_idx)/num_samples);
end

fprintf('\nTime statistics summary:\n');
fprintf('  Total computation time: %.2f seconds (%.1f minutes)\n', total_time, total_time/60);
fprintf('  Average per σ value: %.2f seconds (%.1f minutes)\n', mean(sigma_computation_times), mean(sigma_computation_times)/60);
fprintf('  Fastest σ value: %.2f seconds (σ = %.1f)\n', min(sigma_computation_times), sigma_values(sigma_computation_times == min(sigma_computation_times)));
fprintf('  Slowest σ value: %.2f seconds (σ = %.1f)\n', max(sigma_computation_times), sigma_values(sigma_computation_times == max(sigma_computation_times)));
fprintf('  Total sample count: %d\n', num_sigma * num_samples);
fprintf('  Average time per sample: %.2f seconds\n', total_time / (num_sigma * num_samples));

% Apply light smoothing to results
smoothed_SNR = zeros(size(mean_SNR));
for sigma_idx = 1:num_sigma
    smoothed_SNR(sigma_idx, :) = smooth(mean_SNR(sigma_idx, :), 3, 'moving');
end

% Plot comparison results
figure('Position', [100, 100, 1000, 700], 'Color', 'white');

% Use same colors and line styles as response amplitude analysis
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
    plot(D_values, smoothed_SNR(sigma_idx, :), ...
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
title(sprintf('SNR vs Noise Intensity for Different Pairwise Coupling Strengths (r = %d)', r), 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Noise Intensity D', 'FontSize', 14);
ylabel('Signal-to-Noise Ratio SNR (dB)', 'FontSize', 14);
legend(legend_entries, 'Location', 'best', 'FontSize', 11, 'NumColumns', 2);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Set axis ranges
xlim([min(D_values)-0.1, max(D_values)+0.1]);
ylim([min(smoothed_SNR(:))-2, max(smoothed_SNR(:))+2]);

% Output detailed statistical results
fprintf('\n=== Detailed Results Statistics ===\n');
for sigma_idx = 1:num_sigma
    sigma = sigma_values(sigma_idx);
    max_snr = max(smoothed_SNR(sigma_idx, :));
    min_snr = min(smoothed_SNR(sigma_idx, :));
    [~, max_idx] = max(smoothed_SNR(sigma_idx, :));
    [~, min_idx] = min(smoothed_SNR(sigma_idx, :));
    
    fprintf('σ = %.1f:\n', sigma);
    fprintf('  Maximum SNR: %.4f dB (D = %.2f)\n', max_snr, D_values(max_idx));
    fprintf('  Minimum SNR: %.4f dB (D = %.2f)\n', min_snr, D_values(min_idx));
    fprintf('  SNR improvement: %.4f dB\n', max_snr - min_snr);
    fprintf('  Optimal noise intensity: D = %.2f\n', D_values(max_idx));
    
    % Stochastic resonance analysis
    if max_snr > 0
        fprintf('  ✓ Stochastic resonance phenomenon detected\n');
    else
        fprintf('  ✗ No obvious stochastic resonance detected\n');
    end
    fprintf('\n');
end

% Find global optimum
[global_max_snr, global_indices] = max(smoothed_SNR(:));
[sigma_opt_idx, d_opt_idx] = ind2sub(size(smoothed_SNR), global_indices);
fprintf('=== Global Optimum ===\n');
fprintf('Optimal configuration: σ = %.1f, D = %.2f\n', sigma_values(sigma_opt_idx), D_values(d_opt_idx));
fprintf('Maximum SNR: %.4f dB\n', global_max_snr);

% Analyze the effect of pairwise coupling strength
fprintf('\n=== Pairwise Coupling Strength Effect Analysis ===\n');
% Calculate average SNR and maximum SNR for each sigma value
avg_SNR_by_sigma = mean(smoothed_SNR, 2);
max_SNR_by_sigma = max(smoothed_SNR, [], 2);
min_SNR_by_sigma = min(smoothed_SNR, [], 2);

for sigma_idx = 1:num_sigma
    fprintf('σ = %.1f: Average SNR = %.4f dB, Maximum SNR = %.4f dB, Minimum SNR = %.4f dB\n', ...
        sigma_values(sigma_idx), avg_SNR_by_sigma(sigma_idx), ...
        max_SNR_by_sigma(sigma_idx), min_SNR_by_sigma(sigma_idx));
end

% Analyze optimal noise intensity variation with sigma
fprintf('\n=== Optimal Noise Intensity Trend ===\n');
optimal_D_by_sigma = zeros(num_sigma, 1);
for sigma_idx = 1:num_sigma
    [~, opt_idx] = max(smoothed_SNR(sigma_idx, :));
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

% Helper function 3: Calculate signal-to-noise ratio (SNR)
function SNR_dB = calculate_SNR(x_series, w, T)
    dt = T / length(x_series);
    N = length(x_series);
    
    x_clean = x_series - mean(x_series);
    
    window = hamming(N);
    x_windowed = x_clean .* window;
    
    % Correct window function normalization
    window_power = sum(window.^2) / N;
    
    Y = fft(x_windowed);
    P = abs(Y).^2 / (N * window_power);
    
    fs = 1/dt;
    f = (0:floor(N/2)) * fs / N;
    P_single = P(1:floor(N/2)+1);
    
    [~, signal_idx] = min(abs(f - w));

    if signal_idx <= 5 || signal_idx >= length(P_single)-5
        SNR_dB = -20;
        return;
    end

    % Directly take power at signal frequency point
    P_signal = P_single(signal_idx);
    
    % Reduce exclusion region
    noise_mask = true(size(P_single));
    exclude_region = max(1, signal_idx-20):min(length(P_single), signal_idx+20);
    noise_mask(exclude_region) = false;

    if sum(noise_mask) < 10
        SNR_dB = -20;
        return;
    end

    P_noise = mean(P_single(noise_mask));
    P_noise = max(P_noise, 1e-12);
    
    SNR_linear = P_signal / P_noise;
    SNR_dB = 10 * log10(max(SNR_linear, 1e-12));
end
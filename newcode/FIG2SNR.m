clc, clear, close all;

% Record start time
tic;

% Basic parameter settings
n = 83;          % Number of oscillators
r = 2;           % Coupling range
sigma = 1;       % Pairwise coupling strength

% Periodic signal parameters
base_sigma_delta = 5;     % Base triad coupling strength
amplitude = 4.5;          % Periodic signal amplitude
frequency = 0.01;         % Periodic signal frequency

% Simulation parameters
T = 2000;         % Total simulation time
dt = 0.01;        % Time step
steps = T/dt;
num_samples = 16; % Number of samples

% Noise intensity range
D_values = 0.1:0.1:2;
num_D = length(D_values);

% Store results
mean_SNR = zeros(num_D, 1);
sample_results = zeros(num_samples, num_D);

fprintf('Starting parallel computation of signal-to-noise ratio (SNR)...\n');
fprintf('Total simulation time: %.1f\n', T);
fprintf('Number of samples: %d\n', num_samples);
fprintf('Noise intensity range: [%.1f, %.1f]\n', min(D_values), max(D_values));

% Parallel computation of SNR for different samples
parfor sample = 1:num_samples
    fprintf('Computing sample %d/%d...\n', sample, num_samples);
    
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
    sample_results(sample, :) = SNR_for_sample;
    
    fprintf('Sample %d completed\n', sample);
end

% Calculate average SNR across all samples
for d_idx = 1:num_D
    mean_SNR(d_idx) = mean(sample_results(:, d_idx));
    fprintf('D = %.2f completed, average SNR = %.4f dB\n', D_values(d_idx), mean_SNR(d_idx));
end

% Calculate total runtime
total_time = toc;
fprintf('All computations completed! Total runtime: %.2f seconds\n', total_time);

% Apply light smoothing to results
smoothed_SNR = smooth(mean_SNR, 3, 'moving');  % 3-point moving average, light smoothing

% Plot results
figure('Position', [100, 100, 800, 600], 'Color', 'white');
plot(D_values, smoothed_SNR, 'o-', 'LineWidth', 2.5, 'MarkerSize', 8, ...
     'Color', [0.8, 0.2, 0.2], 'MarkerFaceColor', [1.0, 0.8, 0.8]);
title('Signal-to-Noise Ratio (SNR) vs Noise Intensity', 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Noise Intensity D', 'FontSize', 14);
ylabel('SNR (dB)', 'FontSize', 14);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Beautify plot
xlim([min(D_values)-0.1, max(D_values)+0.1]);
ylim([min(smoothed_SNR)-2, max(smoothed_SNR)+2]);

[max_SNR, max_idx] = max(smoothed_SNR);
[min_SNR, min_idx] = min(smoothed_SNR);

% Find optimal noise intensity (stochastic resonance point)
fprintf('\n=== Stochastic Resonance Analysis ===\n');
if max_SNR > 0
    fprintf('Stochastic resonance phenomenon detected!\n');
    fprintf('Optimal noise intensity: D = %.2f, SNR = %.4f dB\n', D_values(max_idx), max_SNR);
else
    fprintf('No obvious stochastic resonance phenomenon detected\n');
end

SNR_improvement = max_SNR - min_SNR;
fprintf('SNR improvement: %.4f dB\n', SNR_improvement);

% Save result data
results.D_values = D_values;
results.mean_SNR = mean_SNR;
results.smoothed_SNR = smoothed_SNR;
results.sample_results = sample_results;
results.optimal_D = D_values(max_idx);
results.max_SNR = max_SNR;
results.SNR_improvement = SNR_improvement;
results.parameters.n = n;
results.parameters.r = r;
results.parameters.sigma = sigma;
results.parameters.base_sigma_delta = base_sigma_delta;
results.parameters.amplitude = amplitude;
results.parameters.frequency = frequency;
results.parameters.T = T;
results.parameters.num_samples = num_samples;

save('SNR_analysis_results.mat', 'results');
fprintf('Results saved to SNR_analysis_results.mat\n');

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
clc, clear, close all;

% Record start time
tic;

% Basic parameter settings
n = 83;          % Number of oscillators
r = 2;           % Coupling range
sigma = 1;       % Pairwise coupling strength

% Periodic signal parameters
base_sigma_delta = 5;     % Base triad coupling strength
frequency = 0.01;         % Periodic signal frequency

% Fixed noise intensity
D = 1;                  % Fixed noise intensity

% Simulation parameters
T = 2000;         % Total simulation time
dt = 0.01;        % Time step
steps = T/dt;
num_samples = 16; % Number of samples

% Signal strength range (periodic signal amplitude)
amplitude_values = 0.1:0.4:4.5;    % amplitude from 0.1 to 4.5, step size 0.4
num_amplitude = length(amplitude_values);

% Store results
mean_amplitudes = zeros(num_amplitude, 1);
sample_results = zeros(num_samples, num_amplitude);

fprintf('Starting parallel computation of average response amplitude as function of signal strength...\n');
fprintf('Total simulation time: %.1f\n', T);
fprintf('Number of samples: %d\n', num_samples);
fprintf('Fixed noise intensity D = %.2f\n', D);
fprintf('Signal strength range: [%.1f, %.1f]\n', min(amplitude_values), max(amplitude_values));

% Parallel computation of response amplitudes for different samples
parfor sample = 1:num_samples
    fprintf('Computing sample %d/%d...\n', sample, num_samples);
    
    % Store response amplitudes for all amplitude values under current sample
    amplitudes_for_sample = zeros(num_amplitude, 1);
    
    % Simulate for each amplitude value
    for amp_idx = 1:num_amplitude
        amplitude = amplitude_values(amp_idx);
        
        % Random initial phases
        theta = 2*pi*rand(n, 1) - pi;
        
        % Store P_order time series
        p_order_series = zeros(steps, 1);
        
        % Time evolution simulation
        for t = 1:steps
            current_time = t * dt;
            
            % Calculate triad coupling strength at current time (using current amplitude value)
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
        amplitudes_for_sample(amp_idx) = calculate_response_amplitude(p_order_series, frequency, T);
    end
    
    % Store results for current sample
    sample_results(sample, :) = amplitudes_for_sample;
    
    fprintf('Sample %d completed\n', sample);
end

% Calculate average response amplitude across all samples
for amp_idx = 1:num_amplitude
    mean_amplitudes(amp_idx) = mean(sample_results(:, amp_idx));
    fprintf('Amplitude = %.2f completed, average response amplitude = %.6f\n', amplitude_values(amp_idx), mean_amplitudes(amp_idx));
end

% Calculate total runtime
total_time = toc;
fprintf('All computations completed! Total runtime: %.2f seconds\n', total_time);

% Apply light smoothing to results
smoothed_amplitudes = smooth(mean_amplitudes, 3, 'moving');  % 3-point moving average, light smoothing

% Plot results
figure('Position', [100, 100, 800, 600], 'Color', 'white');
plot(amplitude_values, smoothed_amplitudes, 'o-', 'LineWidth', 2.5, 'MarkerSize', 8, ...
     'Color', [0.2, 0.6, 0.2], 'MarkerFaceColor', [0.8, 1.0, 0.8]);
title('Average Response Amplitude vs Signal Strength (D = 0.9)', 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Signal Strength (Periodic Signal Amplitude)', 'FontSize', 14);
ylabel('Average Response Amplitude \bar{x}', 'FontSize', 14);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Beautify plot
xlim([min(amplitude_values)-0.1, max(amplitude_values)+0.1]);
ylim([0, max(smoothed_amplitudes)*1.1]);

% Output result statistics
fprintf('\n=== Result Statistics ===\n');
fprintf('Maximum response amplitude: %.6f (signal strength = %.2f)\n', max(smoothed_amplitudes), amplitude_values(smoothed_amplitudes == max(smoothed_amplitudes)));
fprintf('Minimum response amplitude: %.6f (signal strength = %.2f)\n', min(smoothed_amplitudes), amplitude_values(smoothed_amplitudes == min(smoothed_amplitudes)));

% Calculate linearity analysis
correlation_coef = corr(amplitude_values', smoothed_amplitudes);
fprintf('Correlation coefficient between signal strength and response amplitude: %.4f\n', correlation_coef);
% 
% % Save result data
% results.amplitude_values = amplitude_values;
% results.mean_amplitudes = mean_amplitudes;
% results.smoothed_amplitudes = smoothed_amplitudes;
% results.sample_results = sample_results;
% results.correlation_coefficient = correlation_coef;
% results.parameters.n = n;
% results.parameters.r = r;
% results.parameters.sigma = sigma;
% results.parameters.base_sigma_delta = base_sigma_delta;
% results.parameters.frequency = frequency;
% results.parameters.D = D;
% results.parameters.T = T;
% results.parameters.num_samples = num_samples;
% 
% save('amplitude_response_signal_strength_results.mat', 'results');
% fprintf('Results saved to amplitude_response_signal_strength_results.mat\n');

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
        
        % Combine both interactions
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
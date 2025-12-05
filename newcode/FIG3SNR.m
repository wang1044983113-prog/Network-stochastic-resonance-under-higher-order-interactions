clc, clear, close all;

% Record start time
tic;

% Basic parameter settings
n = 83;          % Number of oscillators
r = 2;           % Coupling range
sigma = 1;       % Pairwise coupling strength
base_sigma_delta = 5;     % Base triad coupling strength
D = 1;                    % Fixed noise intensity
dt = 0.01;               % Time step
num_samples = 16;         % Number of samples

% Four test frequencies
test_frequencies = [0.0001, 0.001, 0.01, 0.1];
num_frequencies = length(test_frequencies);

% Signal strength range
amplitude_values = 0.1:0.4:4.5;
num_amplitudes = length(amplitude_values);

% Store results: [frequency index, amplitude index]
mean_SNR = zeros(num_frequencies, num_amplitudes);
std_SNR = zeros(num_frequencies, num_amplitudes);

% Create temporary storage arrays for parfor
temp_mean_SNR = zeros(num_frequencies * num_amplitudes, 1);
temp_std_SNR = zeros(num_frequencies * num_amplitudes, 1);

fprintf('=== Four-Frequency SNR vs Signal Strength Analysis ===\n');
fprintf('Test frequencies: ');
for i = 1:num_frequencies
    fprintf('%.6f ', test_frequencies(i));
end
fprintf('\n');
fprintf('Signal strength range: %.1f to %.1f (step size %.1f)\n', min(amplitude_values), max(amplitude_values), amplitude_values(2)-amplitude_values(1));
fprintf('Number of samples: %d\n', num_samples);

% Parallel computation of different frequency and signal strength combinations
parfor combo_idx = 1:(num_frequencies * num_amplitudes)
    % Decode combination index
    freq_idx = mod(combo_idx - 1, num_frequencies) + 1;
    amp_idx = ceil(combo_idx / num_frequencies);
    
    frequency = test_frequencies(freq_idx);
    amplitude = amplitude_values(amp_idx);
    T = 50/frequency;  % Time length = 50 periods
    steps = T/dt;
    
    fprintf('Computing frequency %.6f, amplitude %.1f...\n', frequency, amplitude);
    
    % Average over multiple samples
    sample_SNR = zeros(num_samples, 1);
    
    for sample = 1:num_samples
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
        sample_SNR(sample) = calculate_SNR(p_order_series, frequency, T);
    end
    
    % Store in temporary arrays
    temp_mean_SNR(combo_idx) = mean(sample_SNR);
    temp_std_SNR(combo_idx) = std(sample_SNR);
    
    fprintf('Frequency %.6f, amplitude %.1f completed: SNR=%.2f ± %.2f dB\n', frequency, amplitude, temp_mean_SNR(combo_idx), temp_std_SNR(combo_idx));
end

% Reorganize results into 2D arrays
for combo_idx = 1:(num_frequencies * num_amplitudes)
    freq_idx = mod(combo_idx - 1, num_frequencies) + 1;
    amp_idx = ceil(combo_idx / num_frequencies);
    mean_SNR(freq_idx, amp_idx) = temp_mean_SNR(combo_idx);
    std_SNR(freq_idx, amp_idx) = temp_std_SNR(combo_idx);
end

% Calculate total runtime
total_time = toc;
fprintf('\nAll computations completed! Total runtime: %.2f seconds\n', total_time);

% Plot results
figure('Position', [100, 100, 1000, 700], 'Color', 'white');

% Use same colors and markers
colors = {[0.8, 0.2, 0.2], [0.2, 0.6, 0.2], [0.2, 0.2, 0.8], [0.8, 0.4, 0.8]};
light_colors = {[1.0, 0.8, 0.8], [0.8, 1.0, 0.8], [0.8, 0.8, 1.0], [1.0, 0.9, 1.0]};
markers = {'o', 's', '^', 'd'};
line_styles = {'-', '--', '-.', ':'};

% Plot four curves
hold on;
legend_entries = cell(num_frequencies, 1);

for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    
    % Plot main curve
    plot(amplitude_values, mean_SNR(freq_idx, :), ...
         [markers{freq_idx} line_styles{freq_idx}], 'LineWidth', 2.5, 'MarkerSize', 8, ...
         'Color', colors{freq_idx}, 'MarkerFaceColor', light_colors{freq_idx});
    
    legend_entries{freq_idx} = sprintf('f = %.6f', frequency);
end

% Add 0 dB reference line
plot([min(amplitude_values)-0.1, max(amplitude_values)+0.1], [0, 0], '--', ...
     'LineWidth', 1.5, 'Color', [0.5, 0.5, 0.5], 'DisplayName', '0 dB reference');

% Beautify plot
xlabel('Signal Strength A (Modulation Amplitude)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Signal-to-Noise Ratio SNR (dB)', 'FontSize', 14, 'FontWeight', 'bold');
title('SNR vs Signal Strength at Different Frequencies', 'FontSize', 16, 'FontWeight', 'bold');
legend([legend_entries; {'0 dB reference'}], 'Location', 'northwest', 'FontSize', 12);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);
xlim([min(amplitude_values)-0.1, max(amplitude_values)+0.1]);

% Dynamically adjust y-axis range
y_min = min(mean_SNR(:)) - 5;
y_max = max(mean_SNR(:)) + 5;
ylim([y_min, y_max]);

% Add parameter information
text(0.02, 0.98, sprintf('D = %.1f, n = %d, T = 50/f', D, n), ...
     'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, ...
     'BackgroundColor', 'white', 'EdgeColor', 'black');

% Data analysis
fprintf('\n=== SNR Data Analysis ===\n');

for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    snr_values = mean_SNR(freq_idx, :);
    
    fprintf('\nFrequency %.6f:\n', frequency);
    fprintf('  Minimum SNR: %.2f dB (A=%.1f)\n', min(snr_values), amplitude_values(snr_values == min(snr_values)));
    fprintf('  Maximum SNR: %.2f dB (A=%.1f)\n', max(snr_values), amplitude_values(snr_values == max(snr_values)));
    fprintf('  SNR improvement: %.2f dB\n', max(snr_values) - min(snr_values));
    
    % Calculate linearity
    correlation = corrcoef(amplitude_values, snr_values);
    fprintf('  Correlation coefficient with A: %.4f\n', correlation(1,2));
    
    % Check for positive SNR
    positive_snr_count = sum(snr_values > 0);
    fprintf('  Positive SNR points: %d/%d\n', positive_snr_count, length(snr_values));
end

% Display detailed results for each frequency
for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    fprintf('\n--- Frequency %.6f SNR Results Summary ---\n', frequency);
    for amp_idx = 1:num_amplitudes
        amplitude = amplitude_values(amp_idx);
        fprintf('A=%.1f: SNR=%.2f ± %.2f dB\n', amplitude, mean_SNR(freq_idx, amp_idx), std_SNR(freq_idx, amp_idx));
    end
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
    
    % Check if frequency index is valid
    if signal_idx <= 5 || signal_idx >= length(P_single)-5
        if signal_idx <= 5
            signal_idx = 6;
        elseif signal_idx >= length(P_single)-5
            signal_idx = length(P_single)-6;
        end
    end
    
    % Directly take power at signal frequency point
    P_signal = P_single(signal_idx);
    
    % Calculate noise power
    noise_mask = true(size(P_single));
    exclude_region = max(1, signal_idx-20):min(length(P_single), signal_idx+20);
    noise_mask(exclude_region) = false;
    
    % Ensure sufficient noise samples
    if sum(noise_mask) < 10
        noise_mask = true(size(P_single));
        exclude_region = max(1, signal_idx-10):min(length(P_single), signal_idx+10);
        noise_mask(exclude_region) = false;
        
        if sum(noise_mask) < 10
            noise_mask = true(size(P_single));
            exclude_region = max(1, signal_idx-5):min(length(P_single), signal_idx+5);
            noise_mask(exclude_region) = false;
        end
    end
    
    P_noise = mean(P_single(noise_mask));
    
    % Avoid division by zero
    P_noise = max(P_noise, eps);
    P_signal = max(P_signal, eps);
    
    SNR_linear = P_signal / P_noise;
    SNR_dB = 10 * log10(SNR_linear);
end
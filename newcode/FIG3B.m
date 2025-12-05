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
num_samples = 160;         % Number of samples

% Four test frequencies
test_frequencies = [0.0001, 0.001, 0.01, 0.1];
num_frequencies = length(test_frequencies);

% Signal strength range
amplitude_values = 0.1:0.4:4.5;
num_amplitudes = length(amplitude_values);

% Store results: [frequency index, amplitude index]
mean_responses = zeros(num_frequencies, num_amplitudes);
std_responses = zeros(num_frequencies, num_amplitudes);

% Create temporary storage arrays for parfor
temp_mean_responses = zeros(num_frequencies * num_amplitudes, 1);
temp_std_responses = zeros(num_frequencies * num_amplitudes, 1);

fprintf('=== Four-Frequency Response Amplitude vs Signal Strength Analysis ===\n');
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
    T = 10/frequency;  % Time length = 10 periods
    steps = T/dt;
    
    fprintf('Computing frequency %.6f, amplitude %.1f...\n', frequency, amplitude);
    
    % Average over multiple samples
    sample_responses = zeros(num_samples, 1);
    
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
        
        % Calculate response amplitude
        sample_responses(sample) = calculate_response_amplitude(p_order_series, frequency, T);
    end
    
    % Store in temporary arrays
    temp_mean_responses(combo_idx) = mean(sample_responses);
    temp_std_responses(combo_idx) = std(sample_responses);
    
    fprintf('Frequency %.6f, amplitude %.1f completed: response amplitude=%.6f ± %.6f\n', frequency, amplitude, temp_mean_responses(combo_idx), temp_std_responses(combo_idx));
end

% Reorganize results into 2D arrays
for combo_idx = 1:(num_frequencies * num_amplitudes)
    freq_idx = mod(combo_idx - 1, num_frequencies) + 1;
    amp_idx = ceil(combo_idx / num_frequencies);
    mean_responses(freq_idx, amp_idx) = temp_mean_responses(combo_idx);
    std_responses(freq_idx, amp_idx) = temp_std_responses(combo_idx);
end

% Calculate total runtime
total_time = toc;
fprintf('\nAll computations completed! Total runtime: %.2f seconds\n', total_time);

% Plot results
figure('Position', [100, 100, 1000, 700], 'Color', 'white');

% Define colors and markers
colors = {[0.8, 0.2, 0.2], [0.2, 0.6, 0.2], [0.2, 0.2, 0.8], [0.8, 0.4, 0.8]};
markers = {'o', 's', '^', 'd'};
line_styles = {'-', '--', '-.', ':'};

% Plot four curves
hold on;
legend_entries = cell(num_frequencies, 1);

for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    
    % Plot main curve
    plot(amplitude_values, mean_responses(freq_idx, :), ...
         [markers{freq_idx} line_styles{freq_idx}], 'LineWidth', 2.5, 'MarkerSize', 8, ...
         'Color', colors{freq_idx}, 'MarkerFaceColor', colors{freq_idx});
    
    legend_entries{freq_idx} = sprintf('f = %.6f', frequency);
end

% Beautify plot
xlabel('Signal Strength A (Modulation Amplitude)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Response Amplitude B', 'FontSize', 14, 'FontWeight', 'bold');
title('Response Amplitude vs Signal Strength at Different Frequencies', 'FontSize', 16, 'FontWeight', 'bold');
legend(legend_entries, 'Location', 'northwest', 'FontSize', 12);
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);
xlim([min(amplitude_values)-0.1, max(amplitude_values)+0.1]);
ylim([0, max(mean_responses(:))*1.1]);

% Add parameter information
text(0.02, 0.98, sprintf('D = %.1f, n = %d, T = 10/f', D, n), ...
     'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, ...
     'BackgroundColor', 'white', 'EdgeColor', 'black');

% Data analysis
fprintf('\n=== Data Analysis ===\n');

for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    responses = mean_responses(freq_idx, :);
    
    fprintf('\nFrequency %.6f:\n', frequency);
    fprintf('  Minimum response: %.6f (A=%.1f)\n', min(responses), amplitude_values(responses == min(responses)));
    fprintf('  Maximum response: %.6f (A=%.1f)\n', max(responses), amplitude_values(responses == max(responses)));
    fprintf('  Dynamic range: %.6f\n', max(responses) - min(responses));
    
    % Calculate linearity
    correlation = corrcoef(amplitude_values, responses);
    fprintf('  Correlation coefficient with A: %.4f\n', correlation(1,2));
end

% Display detailed results for each frequency
for freq_idx = 1:num_frequencies
    frequency = test_frequencies(freq_idx);
    fprintf('\n--- Frequency %.6f Results Summary ---\n', frequency);
    for amp_idx = 1:num_amplitudes
        amplitude = amplitude_values(amp_idx);
        fprintf('A=%.1f: Response amplitude=%.6f ± %.6f\n', amplitude, mean_responses(freq_idx, amp_idx), std_responses(freq_idx, amp_idx));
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
   
    x_series = x_series - mean(x_series);
    
    dt = T / length(x_series);
    w_angular = 2 * pi * w;
    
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
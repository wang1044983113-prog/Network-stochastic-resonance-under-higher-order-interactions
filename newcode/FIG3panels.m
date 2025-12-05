clc, clear, close all;

% Record start time
tic;

% Parameter settings
n = 83;          % Number of oscillators
r = 2;           % Coupling range
sigma = 1;       % Pairwise coupling strength

% Fixed parameters
base_sigma_delta = 5;     % Base triad coupling strength
amplitude = 4.5;          % Periodic signal amplitude
D = 1;                    % Noise intensity

% Simulation parameters
dt = 1;        % Time step

% Four frequency conditions
frequency_conditions = [0.1, 0.01, 0.001, 0.0001];
total_times = [100, 1000, 10000, 100000];  % Corresponding total times
condition_titles = {
    'f=0.1 (High frequency)'
    'f=0.01 (Medium frequency)'  
    'f=0.001 (Low frequency)'
    'f=0.0001 (Very low frequency)'
};
condition_colors = {
    [0.8, 0.4, 0.8]    % Purple - f=0.1 (very high frequency)
    [0.2, 0.2, 0.8]    % Blue - f=0.01 (medium frequency)  
    [0.2, 0.6, 0.2]    % Green - f=0.001 (low frequency)
    [0.8, 0.2, 0.2]    % Red - f=0.0001 (very low frequency)
};

% Store results
results = cell(4, 1);
time_points_all = cell(4, 1);

fprintf('Starting comparative simulation of four frequency conditions (D=0.9, A=4.5)...\n');
fprintf('Base triad coupling strength: %.2f\n', base_sigma_delta);

% Simulate each frequency condition
for cond = 1:4
    fprintf('\n=== Condition %d: %s ===\n', cond, condition_titles{cond});
    
    % Record start time for current condition
    cond_start_time = tic;
    
    % Current condition parameters
    curr_frequency = frequency_conditions(cond);
    curr_T = total_times(cond);
    curr_steps = curr_T/dt;
    
    fprintf('Frequency: %.4f, Total time: %d, Total steps: %d\n', curr_frequency, curr_T, curr_steps);
    
    % Store time points
    time_points_all{cond} = (1:curr_steps) * dt;
    
    % Store results for current condition
    p_order_history = zeros(curr_steps, 1);
    
    % Random initial phases
    theta = 2*pi*rand(n, 1) - pi;
    
    % Run time evolution simulation
    for t = 1:curr_steps
        current_time = t * dt;
        
        % Calculate triad coupling strength at current time
        sigma_delta = base_sigma_delta + amplitude * sin(2*pi*curr_frequency*current_time);
        
        % Save P_order
        p_order_history(t) = calculate_p_order(theta, n, r);
        
        % Calculate interaction forces
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        
        % Generate noise
        noise = sqrt(2*D*dt) * randn(n, 1);
        
        % Update phases
        theta = theta + dtheta * dt + noise;
        
        % Ensure phases are within [-π, π] range
        theta = mod(theta + pi, 2*pi) - pi;
        
        % Show progress
        if mod(t, 10000) == 0
            fprintf('Progress: %.1f%%, P_order: %.4f\n', 100*t/curr_steps, p_order_history(t));
        end
    end
    
    % Store results
    results{cond} = p_order_history;
    
    % Calculate runtime for current condition
    cond_time = toc(cond_start_time);
    
    fprintf('Condition %d completed, average P_order: %.4f ± %.4f, runtime: %.2f seconds\n', ...
        cond, mean(p_order_history), std(p_order_history), cond_time);
end

% Calculate and display total runtime
sim_time = toc;
fprintf('\nAll simulations completed! Total runtime: %.2f seconds\n', sim_time);

%% Plot four-row subplot comparison
fig_start = tic;
figure('Position', [100, 100, 1200, 1200], 'Color', 'white');

for cond = 1:4
    subplot(4, 1, cond);
    plot(time_points_all{cond}, results{cond}, 'LineWidth', 2.5, 'Color', condition_colors{cond});
    title(sprintf('R time series: D=0.9, A=4.5, %s', condition_titles{cond}), ...
          'FontSize', 16, 'FontWeight', 'bold');
    xlabel('Time', 'FontSize', 14);
    ylabel('R', 'FontSize', 14);
    grid on;
    set(gca, 'GridAlpha', 0.3, 'FontSize', 12);
    ylim([0, 1.05]);
    
    % Set axis style
    ax = gca;
    ax.LineWidth = 2.5;  % Axis line thickness
    ax.Box = 'off';      % Remove top and right frame lines
end

% Adjust subplot spacing
set(gcf, 'Color', 'white');
fig_time = toc(fig_start);
fprintf('Figure plotting completed, time taken: %.2f seconds\n', fig_time);

% Calculate and display total runtime
total_time = toc;
fprintf('\n=== Runtime Statistics ===\n');
fprintf('Simulation time: %.2f seconds\n', sim_time);
fprintf('Plotting time: %.2f seconds\n', fig_time);
fprintf('Total program runtime: %.2f seconds\n', total_time);

% Output statistical analysis
fprintf('\n=== Statistical Analysis Results ===\n');
for cond = 1:4
    mean_val = mean(results{cond});
    std_val = std(results{cond});
    fprintf('Condition %d (%s):\n', cond, condition_titles{cond});
    fprintf('  Frequency: %.4f\n', frequency_conditions(cond));
    fprintf('  Total time: %d\n', total_times(cond));
    fprintf('  R: %.4f ± %.4f\n', mean_val, std_val);
    fprintf('  Min: %.4f, Max: %.4f\n', min(results{cond}), max(results{cond}));
    fprintf('  Coefficient of variation: %.4f\n', std_val/mean_val);
end

% Frequency effect analysis
fprintf('\n=== Frequency Effect Analysis ===\n');
fprintf('Effect of frequency on R mean:\n');
for cond = 1:4
    mean_val = mean(results{cond});
    fprintf('  f=%.4f: R mean = %.4f\n', frequency_conditions(cond), mean_val);
end

fprintf('\nEffect of frequency on R fluctuation:\n');
for cond = 1:4
    std_val = std(results{cond});
    fprintf('  f=%.4f: R standard deviation = %.4f\n', frequency_conditions(cond), std_val);
end

% Periodicity analysis
fprintf('\n=== Periodicity Analysis ===\n');
for cond = 1:4
    period = 1/frequency_conditions(cond);
    fprintf('Condition %d (f=%.4f): Theoretical period = %.1f time units\n', cond, frequency_conditions(cond), period);
end

% Helper function 1: Calculate interactions
function dtheta = compute_interactions(theta, n, r, sigma, sigma_delta)
    dtheta = zeros(n, 1);
    
    % Calculate phase changes for all oscillators
    for i = 1:n
        % Calculate pairwise interaction term
        pair_interaction = 0;
        for j = i-r:i+r
            % Handle periodic boundary conditions
            j_idx = mod(j-1, n) + 1;
            if j_idx ~= i
                pair_interaction = pair_interaction + sin(theta(j_idx) - theta(i));
            end
        end
        pair_interaction = sigma * pair_interaction / (2*r);
        
        % Calculate triad interaction term
        triad_interaction = 0;
        count = 0;
        for j = i-r:i+r
            for k = i-r:i+r
                % Handle periodic boundary conditions
                j_idx = mod(j-1, n) + 1;
                k_idx = mod(k-1, n) + 1;
                % Ensure triad involves three different nodes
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
    % Calculate local order parameter
    local_order = zeros(n, 1);
    for j = 1:n
        % Calculate local average
        local_sum = 0;
        for k = j-r:j+r
            % Handle periodic boundary conditions
            k_idx = mod(k-1, n) + 1;
            local_sum = local_sum + exp(1i*theta(k_idx));
        end
        local_order(j) = abs(local_sum)/(2*r+1);
    end
    
    % Calculate proportion of ordered oscillators
    disordered_count = sum(local_order < 0.85);
    p_order = 1 - disordered_count/n;
end
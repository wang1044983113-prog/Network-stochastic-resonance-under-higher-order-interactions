clc, clear, close all;

% Record start time
tic;

% Parameter settings
n = 83;          % Number of oscillators
r = 2;           % Coupling range
sigma = 1;       % Pairwise coupling strength

% Periodic signal parameters
base_sigma_delta = 5;     % Base triad coupling strength
amplitude = 4.5;          % Periodic signal amplitude
frequency = 0.01;         % Periodic signal frequency

% Simulation parameters
T = 1000;         % Total simulation time
dt = 0.01;        % Time step
steps = T/dt;

% Store time points
time_points = (1:steps) * dt;

% Three noise intensity conditions
noise_conditions = [0.2, 1, 2.0];
condition_titles = {
    'D=0.2 (Low noise)'
    'D=1 (Moderate noise)'
    'D=2.0 (High noise)'
};
condition_colors = {
    [0.6, 0.2, 0.8]    % Purple - low noise
    [0.2, 0.6, 0.6]    % Cyan - moderate noise
    [0.8, 0.5, 0.2]    % Orange - high noise
};

% Store results
results = cell(3, 1);

fprintf('Starting comparative simulation of three noise intensity conditions (A=4.5)...\n');
fprintf('Base triad coupling strength: %.2f\n', base_sigma_delta);
fprintf('Total steps: %d\n', steps);

% Simulate each noise condition
for cond = 1:3
    fprintf('\n=== Condition %d: %s ===\n', cond, condition_titles{cond});
    
    % Record start time for current condition
    cond_start_time = tic;
    
    % Current condition parameters
    curr_D = noise_conditions(cond);
    
    % Store results for current condition
    p_order_history = zeros(steps, 1);
    
    % Random initial phases
    theta = 2*pi*rand(n, 1) - pi;
    
    % Run time evolution simulation
    for t = 1:steps
        current_time = t * dt;
        
        % Calculate triad coupling strength at current time
        sigma_delta = base_sigma_delta + amplitude * sin(2*pi*frequency*current_time);
        
        % Save P_order
        p_order_history(t) = calculate_p_order(theta, n, r);
        
        % Calculate interaction forces
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        
        % Generate noise
        noise = sqrt(2*curr_D*dt) * randn(n, 1);
        
        % Update phases
        theta = theta + dtheta * dt + noise;
        
        % Ensure phases are within [-π, π] range
        theta = mod(theta + pi, 2*pi) - pi;
        
        % Show progress
        if mod(t, 5000) == 0
            fprintf('Progress: %.1f%%, P_order: %.4f\n', 100*t/steps, p_order_history(t));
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

%% Plot three-row subplot comparison
fig_start = tic;
figure('Position', [100, 100, 1200, 1000], 'Color', 'white');

for cond = 1:3
    subplot(3, 1, cond);
    plot(time_points, results{cond}, 'LineWidth', 2.5, 'Color', condition_colors{cond});
    title(sprintf('P_{order} time series: A=4.5, %s', condition_titles{cond}), ...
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
for cond = 1:3
    mean_val = mean(results{cond});
    std_val = std(results{cond});
    fprintf('Condition %d (%s):\n', cond, condition_titles{cond});
    fprintf('  P_order: %.4f ± %.4f\n', mean_val, std_val);
    fprintf('  Min: %.4f, Max: %.4f\n', min(results{cond}), max(results{cond}));
    fprintf('  Coefficient of variation: %.4f\n', std_val/mean_val);
end

% Noise effect analysis
fprintf('\n=== Noise Effect Analysis ===\n');
fprintf('Effect of noise intensity on P_order mean:\n');
for cond = 1:3
    mean_val = mean(results{cond});
    fprintf('  D=%.1f: P_order mean = %.4f\n', noise_conditions(cond), mean_val);
end

fprintf('\nEffect of noise intensity on P_order fluctuation:\n');
for cond = 1:3
    std_val = std(results{cond});
    fprintf('  D=%.1f: P_order standard deviation = %.4f\n', noise_conditions(cond), std_val);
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
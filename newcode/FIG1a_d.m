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

% Parameter settings for four conditions
conditions = {
    struct('amplitude', 0, 'D', 0, 'title', 'A=0, D=0 (No periodic signal, No noise)', 'color', [0.2, 0.6, 0.2])
    struct('amplitude', amplitude, 'D', 0, 'title', 'A=4.5, D=0 (With periodic signal, No noise)', 'color', [0.8, 0.4, 0.2])
    struct('amplitude', 0, 'D', 1, 'title', 'A=0, D=1 (No periodic signal, With noise)', 'color', [0.6, 0.2, 0.6])
    struct('amplitude', amplitude, 'D', 1, 'title', 'A=4.5, D=1 (With periodic signal, With noise)', 'color', [0.2, 0.4, 0.8])
};

% Store results
results = cell(4, 1);
final_phases = cell(4, 1);  % Store final phases

fprintf('Starting comparative simulation of four conditions...\n');
fprintf('Base triad coupling strength: %.2f\n', base_sigma_delta);
fprintf('Total steps: %d\n', steps);

% Simulate each condition
for cond = 1:4
    fprintf('\n=== Condition %d: %s ===\n', cond, conditions{cond}.title);
    
    % Record start time for current condition
    cond_start_time = tic;
    
    % Current condition parameters
    curr_amplitude = conditions{cond}.amplitude;
    curr_D = conditions{cond}.D;
    
    % Store results for current condition
    p_order_history = zeros(steps, 1);
    
    % Random initial phases
    theta = 2*pi*rand(n, 1) - pi;
    
    % Run time evolution simulation
    for t = 1:steps
        current_time = t * dt;
        
        % Calculate triad coupling strength at current time
        sigma_delta = base_sigma_delta + curr_amplitude * sin(2*pi*frequency*current_time);
        
        % Save P_order
        p_order_history(t) = calculate_p_order(theta, n, r);
        
        % Calculate interaction forces
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        
        % Generate noise
        if curr_D > 0
            noise = sqrt(2*curr_D*dt) * randn(n, 1);
        else
            noise = zeros(n, 1);
        end
        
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
    final_phases{cond} = theta;  % Save final phases
    
    % Calculate runtime for current condition
    cond_time = toc(cond_start_time);
    
    fprintf('Condition %d completed, average P_order: %.4f ± %.4f, runtime: %.2f seconds\n', ...
        cond, mean(p_order_history), std(p_order_history), cond_time);
end

% Calculate and display total runtime
sim_time = toc;
fprintf('\nAll simulations completed! Total runtime: %.2f seconds\n', sim_time);

%% Figure 1: P_order time series comparison (4 rows, 1 column)
fig1_start = tic;
figure('Position', [100, 100, 1200, 1200], 'Color', 'white');

for cond = 1:4
    subplot(4, 1, cond);
    plot(time_points, results{cond}, 'LineWidth', 2.5, 'Color', conditions{cond}.color);
    title(conditions{cond}.title, 'FontSize', 16, 'FontWeight', 'bold');
    xlabel('Time', 'FontSize', 14);
    ylabel('P_{order}', 'FontSize', 14);
    grid on;
    set(gca, 'GridAlpha', 0.3, 'FontSize', 12);
    ylim([0, 1.05]);
    

end

% Adjust subplot spacing
set(gcf, 'Color', 'white');
fig1_time = toc(fig1_start);
fprintf('Figure 1 plotting completed, time taken: %.2f seconds\n', fig1_time);

%% Figure 2: Final phase distribution for Condition 1 (separate figure)
fig2_start = tic;
figure('Position', [200, 200, 1000, 600], 'Color', 'white');

theta1 = final_phases{1};
plot(1:n, theta1, 'o', 'LineWidth', 2, 'Color', conditions{1}.color, ...
     'MarkerSize', 8, 'MarkerFaceColor', conditions{1}.color);
title('Condition 1 Final Phase Distribution: A=0, D=0 (No periodic signal, No noise)', 'FontSize', 18, 'FontWeight', 'bold');
xlabel('Oscillator Index', 'FontSize', 16);
ylabel('Phase \theta (rad)', 'FontSize', 16);
ylim([-pi, pi]);
yticks([-pi, -pi/2, 0, pi/2, pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 14);

% Add statistical information
phase_mean = angle(mean(exp(1i*theta1)));
phase_std = sqrt(-2*log(abs(mean(exp(1i*theta1)))));
text(0.02, 0.95, sprintf('Circular mean: %.3f rad\nCircular std: %.3f rad', ...
     phase_mean, phase_std), 'Units', 'normalized', 'FontSize', 12, ...
     'BackgroundColor', 'white', 'EdgeColor', 'black', 'VerticalAlignment', 'top');

fig2_time = toc(fig2_start);
fprintf('Figure 2 plotting completed, time taken: %.2f seconds\n', fig2_time);

%% Figure 3: Final phase distribution for Condition 2
fig3_start = tic;
figure('Position', [300, 300, 1000, 600], 'Color', 'white');

theta2 = final_phases{2};
plot(1:n, theta2, 'o', 'LineWidth', 2, 'Color', conditions{2}.color, ...
     'MarkerSize', 8, 'MarkerFaceColor', conditions{2}.color);
title('Condition 2 Final Phase Distribution: A=4.5, D=0 (With periodic signal, No noise)', 'FontSize', 18, 'FontWeight', 'bold');
xlabel('Oscillator Index', 'FontSize', 16);
ylabel('Phase \theta (rad)', 'FontSize', 16);
ylim([-pi, pi]);
yticks([-pi, -pi/2, 0, pi/2, pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 14);

% Add statistical information
phase_mean = angle(mean(exp(1i*theta2)));
phase_std = sqrt(-2*log(abs(mean(exp(1i*theta2)))));
text(0.02, 0.95, sprintf('Circular mean: %.3f rad\nCircular std: %.3f rad', ...
     phase_mean, phase_std), 'Units', 'normalized', 'FontSize', 12, ...
     'BackgroundColor', 'white', 'EdgeColor', 'black', 'VerticalAlignment', 'top');

fig3_time = toc(fig3_start);
fprintf('Figure 3 plotting completed, time taken: %.2f seconds\n', fig3_time);

% Output statistical analysis
fprintf('\n=== Statistical Analysis Results ===\n');
total_plotting_time = fig1_time + fig2_time + fig3_time;
fprintf('Total plotting time: %.2f seconds\n', total_plotting_time);
fprintf('Total program runtime: %.2f seconds\n', sim_time + total_plotting_time);
fprintf('\n');

for cond = 1:4
    mean_val = mean(results{cond});
    std_val = std(results{cond});
    fprintf('Condition %d (%s):\n', cond, conditions{cond}.title);
    fprintf('  P_order: %.4f ± %.4f\n', mean_val, std_val);
    fprintf('  Min: %.4f, Max: %.4f\n', min(results{cond}), max(results{cond}));
end

% Phase distribution statistics
fprintf('\n=== Final Phase Distribution Statistics ===\n');
for cond = [1, 2]  % Analyze conditions 1 and 2
    theta_final = final_phases{cond};
    phase_mean = angle(mean(exp(1i*theta_final)));  % Circular mean
    phase_std = sqrt(-2*log(abs(mean(exp(1i*theta_final)))));  % Circular standard deviation
    
    fprintf('Condition %d final phase distribution:\n', cond);
    fprintf('  Circular mean phase: %.4f rad (%.1f°)\n', phase_mean, phase_mean*180/pi);
    fprintf('  Circular standard deviation: %.4f rad (%.1f°)\n', phase_std, phase_std*180/pi);
    fprintf('  Phase range: [%.4f, %.4f] rad\n', min(theta_final), max(theta_final));
end

% Cross-condition correlation analysis
fprintf('\n=== Cross-Condition Correlations ===\n');
corr_12 = corr(results{1}, results{2});
corr_13 = corr(results{1}, results{3});
corr_14 = corr(results{1}, results{4});
corr_23 = corr(results{2}, results{3});
corr_24 = corr(results{2}, results{4});
corr_34 = corr(results{3}, results{4});

fprintf('Correlation between Condition 1 and Condition 2: %.4f\n', corr_12);
fprintf('Correlation between Condition 1 and Condition 3: %.4f\n', corr_13);
fprintf('Correlation between Condition 1 and Condition 4: %.4f\n', corr_14);
fprintf('Correlation between Condition 2 and Condition 3: %.4f\n', corr_23);
fprintf('Correlation between Condition 2 and Condition 4: %.4f\n', corr_24);
fprintf('Correlation between Condition 3 and Condition 4: %.4f\n', corr_34);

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
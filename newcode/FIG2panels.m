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
dt = 0.05;        % Time step
steps = T/dt;
D = 1;            % Noise intensity

% Noise-free stabilization parameters
stabilize_time = 100;      % Stabilization time after noise removal
stabilize_steps = stabilize_time/dt;

fprintf('Starting simulation analysis under D=1 condition...\n');
fprintf('Finding moments of maximum and minimum P_order values\n');

% Phase 1: Noisy simulation to find extreme moments
fprintf('\n=== Phase 1: Noisy simulation ===\n');
sim_start_time = tic;

% Store results
p_order_history = zeros(steps, 1);
all_phases = zeros(n, steps);  % Store phases at all time points

% Random initial phases
theta = 2*pi*rand(n, 1) - pi;

% Run time evolution simulation
for t = 1:steps
    current_time = t * dt;
    
    % Calculate triad coupling strength at current time
    sigma_delta = base_sigma_delta + amplitude * sin(2*pi*frequency*current_time);
    
    % Save P_order and phases
    p_order_history(t) = calculate_p_order(theta, n, r);
    all_phases(:, t) = theta;
    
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
        fprintf('Progress: %.1f%%, P_order: %.4f\n', 100*t/steps, p_order_history(t));
    end
end

% Find moments of maximum and minimum P_order
[max_porder, max_idx] = max(p_order_history);
[min_porder, min_idx] = min(p_order_history);

fprintf('Found extreme moments:\n');
fprintf('Maximum P_order: %.4f (at time t=%.2f)\n', max_porder, max_idx*dt);
fprintf('Minimum P_order: %.4f (at time t=%.2f)\n', min_porder, min_idx*dt);

sim_time = toc(sim_start_time);
fprintf('Phase 1 completed, time taken: %.2f seconds\n', sim_time);

%% Phase 2: Noise-free stabilization analysis
fprintf('\n=== Phase 2: Noise-free stabilization analysis ===\n');

% Analyze stable state at maximum value moment
fprintf('Analyzing stable state at maximum P_order moment...\n');
theta_max_initial = all_phases(:, max_idx);
theta_max_stable = stabilize_without_noise(theta_max_initial, n, r, sigma, base_sigma_delta, max_idx*dt, stabilize_steps, dt);

% Analyze stable state at minimum value moment
fprintf('Analyzing stable state at minimum P_order moment...\n');
theta_min_initial = all_phases(:, min_idx);
theta_min_stable = stabilize_without_noise(theta_min_initial, n, r, sigma, base_sigma_delta, min_idx*dt, stabilize_steps, dt);

% Calculate P_order after stabilization
stable_max_porder = calculate_p_order(theta_max_stable, n, r);
stable_min_porder = calculate_p_order(theta_min_stable, n, r);

fprintf('Stabilization results:\n');
fprintf('Maximum moment stabilized P_order: %.4f -> %.4f\n', max_porder, stable_max_porder);
fprintf('Minimum moment stabilized P_order: %.4f -> %.4f\n', min_porder, stable_min_porder);

%% Plot phase distribution comparison
fig_start = tic;
figure('Position', [100, 100, 1200, 800], 'Color', 'white');

% Define colors (avoiding previous color repetition)
color_max = [0.8, 0.1, 0.4];  % Dark red
color_min = [0.1, 0.5, 0.1];  % Dark green

% Upper half: Phase distribution at maximum P_order moment
subplot(2, 1, 1);
plot(1:n, theta_max_stable, 'o', 'LineWidth', 2, 'Color', color_max, ...
     'MarkerSize', 8, 'MarkerFaceColor', color_max);
title(sprintf('Stable State Phase Distribution at Maximum P_{order} (t=%.1f, P_{order}=%.3f→%.3f)', ...
      max_idx*dt, max_porder, stable_max_porder), 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Oscillator Index', 'FontSize', 14);
ylabel('Phase \theta (rad)', 'FontSize', 14);
ylim([-pi, pi]);
yticks([-pi, -pi/2, 0, pi/2, pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Set axis style
ax1 = gca;
ax1.LineWidth = 2.5;
ax1.Box = 'off';

% Lower half: Phase distribution at minimum P_order moment
subplot(2, 1, 2);
plot(1:n, theta_min_stable, 'o', 'LineWidth', 2, 'Color', color_min, ...
     'MarkerSize', 8, 'MarkerFaceColor', color_min);
title(sprintf('Stable State Phase Distribution at Minimum P_{order} (t=%.1f, P_{order}=%.3f→%.3f)', ...
      min_idx*dt, min_porder, stable_min_porder), 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Oscillator Index', 'FontSize', 14);
ylabel('Phase \theta (rad)', 'FontSize', 14);
ylim([-pi, pi]);
yticks([-pi, -pi/2, 0, pi/2, pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
grid on;
set(gca, 'GridAlpha', 0.3, 'FontSize', 12);

% Set axis style
ax2 = gca;
ax2.LineWidth = 2.5;
ax2.Box = 'off';

set(gcf, 'Color', 'white');
fig_time = toc(fig_start);

% Calculate total time
total_time = toc;
fprintf('\n=== Runtime Statistics ===\n');
fprintf('Simulation time: %.2f seconds\n', sim_time);
fprintf('Plotting time: %.2f seconds\n', fig_time);
fprintf('Total runtime: %.2f seconds\n', total_time);

% Output detailed analysis
fprintf('\n=== Phase Distribution Analysis ===\n');
phase_mean_max = angle(mean(exp(1i*theta_max_stable)));
phase_std_max = sqrt(-2*log(abs(mean(exp(1i*theta_max_stable)))));
fprintf('Maximum P_order moment (t=%.1f):\n', max_idx*dt);
fprintf('  Noisy P_order: %.4f\n', max_porder);
fprintf('  Stabilized P_order: %.4f\n', stable_max_porder);
fprintf('  Circular mean phase: %.4f rad (%.1f°)\n', phase_mean_max, phase_mean_max*180/pi);
fprintf('  Circular standard deviation: %.4f rad (%.1f°)\n', phase_std_max, phase_std_max*180/pi);

phase_mean_min = angle(mean(exp(1i*theta_min_stable)));
phase_std_min = sqrt(-2*log(abs(mean(exp(1i*theta_min_stable)))));
fprintf('\nMinimum P_order moment (t=%.1f):\n', min_idx*dt);
fprintf('  Noisy P_order: %.4f\n', min_porder);
fprintf('  Stabilized P_order: %.4f\n', stable_min_porder);
fprintf('  Circular mean phase: %.4f rad (%.1f°)\n', phase_mean_min, phase_mean_min*180/pi);
fprintf('  Circular standard deviation: %.4f rad (%.1f°)\n', phase_std_min, phase_std_min*180/pi);

%% Helper functions

% Noise-free stabilization function
function theta_stable = stabilize_without_noise(theta_initial, n, r, sigma, base_sigma_delta, start_time, stabilize_steps, dt)
    theta = theta_initial;
    
    for t = 1:stabilize_steps
        current_time = start_time + t * dt;
        
        % Set amplitude to 0 during stabilization (no periodic signal)
        amplitude_stabilization = 0;
        sigma_delta = base_sigma_delta + amplitude_stabilization * sin(2*pi*0.01*current_time);
        
        % Calculate interaction forces (no noise)
        dtheta = compute_interactions(theta, n, r, sigma, sigma_delta);
        
        % Update phases (no noise)
        theta = theta + dtheta * dt;
        
        % Ensure phases are within [-π, π] range
        theta = mod(theta + pi, 2*pi) - pi;
    end
    
    theta_stable = theta;
end

% Calculate interactions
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

% Calculate P_order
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
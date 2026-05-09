
    % Clear workspace and figures.
    clear; clc; close all;

    %% Model and discretization parameters
    beta = 0.2;
    gamma = 0.1;
    tau = 17;       
    n = 10;
    
    T_final = tau*30; % final simulation time
    h = tau/10000; % time step
    
    % Compute the required numbers of time steps.
    delay_steps = round(tau / h);       
    total_steps = round(T_final / h);   
    
    %% Array initialization
    num_points = delay_steps + total_steps + 1;
    x = zeros(num_points, 1);
    t = linspace(-tau, T_final, num_points);
    
    % Prescribe the history data for t <= 0.
    x(1:delay_steps+1) = 1.2; 
    
    %% Model and discretization parameters
    % Precompute the denominator in the backward Euler update.
    
    % Precompute the denominator in the backward Euler update.
    denom = 1 + h * gamma;
    
    start_idx = delay_steps + 1; 
    
    for i = start_idx : (num_points - 1)
        % Prepare the delayed history data used by the propagators.
        idx_lag_next = i + 1 - delay_steps;
        
        % Delayed solution value.
        x_lag_next = x(idx_lag_next);
        
        % Nonlinear Mackey--Glass feedback term.
        g_next = (beta * x_lag_next) / (1 + x_lag_next^n);
        
        % Backward Euler update.
        x(i+1) = (x(i) + h * g_next) / denom;
    end

    %% Post-processing
    % Remove the initial transient before plotting.
    transient_time = 1;
    transient_idx = round((transient_time + tau) / h); 
    
    valid_range = transient_idx : num_points;
    t_plot = t(valid_range);
    x_plot = x(valid_range);
    
    % Delayed data used for the phase plot.
    x_lag_plot = x(valid_range - delay_steps);

    %% Plot results
    figure(1);
    set(gcf, 'Color', 'w', 'Position', [100, 100, 700, 500]);
    
    % Plot the numerical error curve.
    plot(t_plot, x_plot, 'Color', [0.1 0.2 0.6], 'LineWidth', 1.5);
    
    xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 22);
    ylabel('$u(t)$', 'Interpreter', 'latex', 'FontSize', 22);
    
    box on;
    grid off; % omit the grid in this plot
    set(gca, 'LineWidth', 1.3, 'FontSize', 22, 'FontName', 'Times New Roman');
    xlim([min(t_plot), max(t_plot)]);

    %% Plot results
    figure(2);
    set(gcf, 'Color', 'w', 'Position', [850, 100, 600, 500]);
    
    % Plot the numerical error curve.
    plot(x_plot, x_lag_plot, 'Color', [0.6 0.1 0.1], 'LineWidth', 1.5);
    
    xlabel('$u(t)$', 'Interpreter', 'latex', 'FontSize', 30);
    ylabel('$u(t-\tau)$', 'Interpreter', 'latex', 'FontSize', 30);
    
    box on;
    grid off; % omit the grid in this plot
    axis tight;
    set(gca, 'LineWidth', 1.3, 'FontSize', 22, 'FontName', 'Times New Roman');

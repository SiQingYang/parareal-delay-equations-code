clear
clc
close all

% Set model parameters.
lambda = -1; 
p = 2; 
K = 5; 
tau = 2; 

% Set temporal discretization parameters.
NN = [20, 40, 60, 80, 100]; 

It_max = 12; 
It_err = 10^(-16); 
Nc = 1; 
Nf = 20; 

% Plot styles used to distinguish parameter values.
my_colors = [
    0.00, 0.45, 0.74;  % Classic Blue
    0.85, 0.33, 0.10;  % Red/Orange
    0.93, 0.69, 0.13;  % Yellow/Gold
    0.49, 0.18, 0.56;  % Purple
    0.47, 0.67, 0.19   % Green
];
my_markers = {'o', 's', 'd', '^', 'v'}; % marker styles for parameter curves

figure(1)
% Use a white figure background.
set(gcf, 'Color', 'w'); 
hold on

for m = 1:length(NN)
    N = NN(m);
    
    % Compute the theoretical convergence factor.
    dT = tau / N;
    dt = dT / Nf;
    
    R_coarse = 1 / (1 - lambda * dT);
    R_fine   = (1 / (1 - lambda * dt))^Nf; 
    
    mu  = abs(R_coarse);
    eta = abs(R_fine - R_coarse);
    gamma = eta / (1 - mu);
    
    fprintf('N=%d, Theoretical Gamma = %.4f\n', N, gamma);
    % -----------------------
    
    It_solution = zeros(It_max+1, N*K+1); 
    
    % Initialize the zeroth Parareal iterate with the coarse propagator.
    for k = 1:K
        if k == 1
            His = solver(0, fun_psi(0), tau, fun_psi(-tau+tau/(N*Nc):tau/(N*Nc):0), Nc*N, lambda, p);
            It_solution(1, 1:N+1) = His(1:Nc:end);
        else
            His = solver((k-1)*tau, It_solution(1, (k-1)*N+1), tau, His(2:end), Nc*N, lambda, p);
            It_solution(1, (k-1)*N+1:k*N+1) = His(1:Nc:end);
        end
    end
    It_solution(:, 1) = fun_psi(zeros(It_max+1, 1)); 
    
    % Compute the serial fine-grid reference solution.
    It_fine_solution = fine_solver(0, tau, K, Nf*N, lambda, p);
    It_fine_solution = It_fine_solution(N*Nf+1:Nf:end); 
    
    Fn = zeros(N*Nf*K+1, 1);
    Gn = zeros(N*Nc*K+1, 1);
    Gn1 = zeros(N*Nc*K+1, 1);
    
    Err(1) = max(abs(It_solution(1, :) - It_fine_solution));

    % Perform the Parareal iterations.
    for i = 1:It_max 
        for k = 1:K 
            for n = 1:N 
                if k == 1
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nf)+(n-1)*tau/N:tau/(N*Nf):-tau+n*tau/N+10^-14), Nf, lambda, p);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-14), Nc, lambda, p);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-14), Nc, lambda, p);
                    It_solution(i+1,(k-1)*N+n+1) = Gn1((k-1)*N*Nc+n*Nc+1) + Fn((k-1)*N*Nf+n*Nf+1) - Gn((k-1)*N*Nc+n*Nc+1);
                else
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Fn((k-2)*N*Nf+(n-1)*Nf+2:(k-2)*N*Nf+n*Nf+1), Nf, lambda, p);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Gn((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1), Nc, lambda, p);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, Gn1((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1), Nc, lambda, p);
                    It_solution(i+1,(k-1)*N+n+1) = Gn1((k-1)*N*Nc+n*Nc+1) + Fn((k-1)*N*Nf+n*Nf+1) - Gn((k-1)*N*Nc+n*Nc+1);
                end
            end
        end
        Err(i+1) = max(abs(It_solution(i+1, :) - It_fine_solution));
        if Err(i+1) < It_err 
            break
        end
    end
    
    % Select the color and marker for the current curve.
    
    % Select the color and marker for the current curve.
    current_color = my_colors(m, :);
    current_marker = my_markers{m};
    
    % Plot the numerical error curve.
    semilogy(0:i, Err(1:i+1), ...
        'Color', current_color, ...
        'Marker', current_marker, ...
        'MarkerFaceColor', 'w', ... % use hollow markers for readability
        'LineStyle', '-', ...
        'LineWidth', 1.5, ... % use thicker lines in the plot
        'DisplayName', ['N = ' num2str(N)]);
    
    % Plot the theoretical reference slope when it is contractive.
    if gamma < 1
        iters = 0:i;
        theory_line = Err(1) * (gamma .^ iters);
        semilogy(iters, theory_line, ...
            'Color', current_color, ...
            'LineStyle', '--', ...
            'LineWidth', 1.5, ...
            'HandleVisibility', 'off'); % hide the reference line from the legend
    end
end

% Format the figure.
grid on; % show the major grid
grid minor; % show the minor grid on the log scale
box on; % draw the axes box

% Format the figure.
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');

% Format the figure.
xlabel('Iteration number $k$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('Max Error $E_{k}$', 'Interpreter', 'latex', 'FontSize', 14);
%title('Convergence w.r.t $N$ (Solid: Exp, Dashed: Theory)', 'Interpreter', 'latex', 'FontSize', 14);

% Format the figure.
legend('Location', 'best', 'Interpreter', 'latex', 'FontSize', 18);

% Format the figure.
set(gca, 'YScale', 'log');
set(gca,'FontName','Times New Roman','FontSize',18);
set(gcf,'Units','centimeters','Position',[5 5 16 13]);
ylim([10^(-17),10^2]);  


% Local helper functions.
function result = solver(t0, u0, dt, u_his, Nc, lambda, p)
    coarse_ht = dt/Nc;
    u_coarse = zeros(1, Nc+1);
    u_coarse(1) = u0;
    for n = 1:Nc
        u_coarse(n+1) = ( u_coarse(n) + fun_f(t0+n*coarse_ht)* coarse_ht + p*u_his(n)* coarse_ht )/(1-lambda* coarse_ht);
    end
    result = u_coarse;
end
function result = fun_psi(t)
    result = sin(t);  
end
function result = fun_f(t)
    result = cos(t);  
end
function result = fine_solver(t0, tau, K, Nf, lambda, p)
    fine_ht = tau/Nf;
    u_fine = zeros(1, (K+1)*Nf+1);
    u_fine(1:Nf+1) = fun_psi(-tau:fine_ht:0);
    for n = 1:K*Nf
        u_fine(n+1+Nf) = ( u_fine(n+Nf) + fun_f(t0+n*fine_ht)* fine_ht + p*u_fine(n+1)* fine_ht )/(1-lambda* fine_ht);
    end
    result = u_fine;
end

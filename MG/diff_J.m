clear
clc
close all



% Set model parameters.
lambda = -0.1; 
p = 0.2;
nmg=10;

K = 5; 
tau = 17; 

% Set temporal discretization parameters.
N = 50; 

It_max = 15; 
It_err = 10^(-20); 
Nc = 1; 
J_list = [20, 40, 60, 80, 100]; 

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

for m = 1:length(J_list)
    Nf = J_list(m); % fine-grid refinement factor
    
    % Compute the theoretical convergence factor.
    dT = tau / N;
    dt = dT / Nf;
    
    It_solution = zeros(It_max+1, N*K+1); 
    
    % Initialize the zeroth Parareal iterate with the coarse propagator.
    for k = 1:K
        if k == 1
            His = solver(0, fun_psi(0), tau, fun_psi(-tau+tau/(N*Nc):tau/(N*Nc):0), Nc*N, lambda, p, nmg);
            It_solution(1, 1:N+1) = His(1:Nc:end);
        else
            His = solver((k-1)*tau, It_solution(1, (k-1)*N+1), tau, His(2:end), Nc*N, lambda, p, nmg);
            It_solution(1, (k-1)*N+1:k*N+1) = His(1:Nc:end);
        end
    end
    It_solution(:, 1) = fun_psi(zeros(It_max+1, 1)); 
    
    % Compute the serial fine-grid reference solution.
    It_fine_solution = fine_solver(0, tau, K, Nf*N, lambda, p, nmg);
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
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nf)+(n-1)*tau/N:tau/(N*Nf):-tau+n*tau/N+10^-14), Nf, lambda, p, nmg);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-14), Nc, lambda, p, nmg);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, fun_psi(-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-14), Nc, lambda, p, nmg);
                    It_solution(i+1,(k-1)*N+n+1) = Gn1((k-1)*N*Nc+n*Nc+1) + Fn((k-1)*N*Nf+n*Nf+1) - Gn((k-1)*N*Nc+n*Nc+1);
                else
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Fn((k-2)*N*Nf+(n-1)*Nf+2:(k-2)*N*Nf+n*Nf+1), Nf, lambda, p, nmg);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Gn((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1), Nc, lambda, p, nmg);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, Gn1((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1), Nc, lambda, p, nmg);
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
        'DisplayName', ['J = ' num2str(Nf)]);
end

% Format the figure.
grid on; % show the major grid
grid minor; % show the minor grid on the log scale
box on; % draw the axes box

% Format the figure.
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');

% Format the figure.
xlabel('Iteration number $k$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Max Error $E_{k}$', 'Interpreter', 'latex', 'FontSize', 20);
%title('Convergence w.r.t $N$ (Solid: Exp, Dashed: Theory)', 'Interpreter', 'latex', 'FontSize', 14);

% Format the figure.
legend('Location', 'best', 'Interpreter', 'latex', 'FontSize', 20);

% Format the figure.
set(gca, 'YScale', 'log');
ylim([10^(-17),10^2]);  
set(gcf,'Units','centimeters','Position',[5 5 16 13]);

% Local helper functions.
function result = solver(t0, u0, dt, u_his, Nc, lambda, p, nmg)
    coarse_ht = dt/Nc;
    u_coarse = zeros(1, Nc+1);
    u_coarse(1) = u0;
    for n = 1:Nc
        u_coarse(n+1) = (u_coarse(n) + p*u_his(n)/(1+u_his(n)^nmg)* coarse_ht)/(1-lambda*coarse_ht);
    end
    result = u_coarse;
end
function result = fun_psi(t)
    result = 1.2+t-t; 
end
function result = fine_solver(t0, tau, K, Nf, lambda, p, nmg)
    fine_ht = tau/Nf;
    u_fine = zeros(1, (K+1)*Nf+1);
    u_fine(1:Nf+1) = fun_psi(-tau:fine_ht:0);
    for n = 1:K*Nf
        u_fine(n+1+Nf) = ( u_fine(n+Nf) + p*u_fine(n+1)/(1+u_fine(n+1)^nmg)* fine_ht )/(1-lambda* fine_ht);
    end
    result = u_fine;
end

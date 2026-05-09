clear
clc
close all

% Set model parameters.
lambda = -1; 
p = 2; 
tau = 2; 

% Set temporal discretization parameters.
N = 50; % number of coarse subintervals per delay interval
Nf = 100; % fine-grid refinement factor
Nc = 1;         

% Compute the theoretical convergence factor.
dT = tau / N;   
dt = dT / Nf;   

% Delay-interval counts to be tested.
% Numbers of delay intervals to be tested.
K_list = [4, 8, 12, 16, 20]; 

It_max = 15; % maximum number of Parareal iterations
It_err = 10^(-16); 

% Plot styles used to distinguish parameter values.
my_colors = [
    0.00, 0.45, 0.74;  % Blue
    0.85, 0.33, 0.10;  % Red
    0.93, 0.69, 0.13;  % Yellow
    0.49, 0.18, 0.56;  % Purple
    0.47, 0.67, 0.19   % Green
];
my_markers = {'o', 's', 'd', '^', 'v'};

figure(1)
set(gcf, 'Color', 'w'); 
hold on

% Compute the theoretical convergence factor.
R_coarse = 1 / (1 - lambda * dT);
R_fine   = (1 / (1 - lambda * dt))^Nf; 
mu  = abs(R_coarse);
eta = abs(R_fine - R_coarse);
gamma = eta / (1 - mu);

fprintf('Fixed Parameters: N=%d, J=%d\n', N, Nf);
fprintf('Theoretical Geometric Slope Gamma = %.4f (Same for all K)\n', gamma);

for m = 1:length(K_list)
    K = K_list(m); % number of delay intervals
    
    fprintf('Running K=%d (Total time T=%.1f) ...\n', K, K*tau);
    
    % Allocate storage for the Parareal solution.
    It_solution = zeros(It_max+1, N*K+1); 
    
    % Use history data in the first delay interval; otherwise use data from the previous delay interval.
    Fn  = zeros(N*Nf*K+1, 1);
    Gn  = zeros(N*Nc*K+1, 1);
    Gn1 = zeros(N*Nc*K+1, 1);
    
    err = zeros(It_max + 1, 1);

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
    
    % Compute the initial error.
    err(1) = max(abs(It_solution(1, :) - It_fine_solution));

    % Perform the Parareal iterations.
    for i = 1:It_max 
        for k = 1:K 
            for n = 1:N 
                % Use history data in the first delay interval; otherwise use data from the previous delay interval.
                if k == 1
                    hist_f_gen = -tau+tau/(N*Nf)+(n-1)*tau/N : tau/(N*Nf) : -tau+n*tau/N+10^-14;
                    hist_c_gen = -tau+tau/(N*Nc)+(n-1)*tau/N : tau/(N*Nc) : -tau+n*tau/N+10^-14;
                    
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(hist_f_gen), Nf, lambda, p);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, fun_psi(hist_c_gen), Nc, lambda, p);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, fun_psi(hist_c_gen), Nc, lambda, p);
                    It_solution(i+1,(k-1)*N+n+1) = Gn1((k-1)*N*Nc+n*Nc+1) + Fn((k-1)*N*Nf+n*Nf+1) - Gn((k-1)*N*Nc+n*Nc+1);
                else
                    idx_f_prev = (k-2)*N*Nf+(n-1)*Nf+2 : (k-2)*N*Nf+n*Nf+1;
                    idx_c_prev = (k-2)*N*Nc+(n-1)*Nc+2 : (k-2)*N*Nc+n*Nc+1;
                    
                    Fn((k-1)*N*Nf+(n-1)*Nf+1:(k-1)*N*Nf+n*Nf+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Fn(idx_f_prev), Nf, lambda, p);
                    Gn((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n), tau/N, Gn(idx_c_prev), Nc, lambda, p);
                    Gn1((k-1)*N*Nc+(n-1)*Nc+1:(k-1)*N*Nc+n*Nc+1) = solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n), tau/N, Gn1(idx_c_prev), Nc, lambda, p);
                    It_solution(i+1,(k-1)*N+n+1) = Gn1((k-1)*N*Nc+n*Nc+1) + Fn((k-1)*N*Nf+n*Nf+1) - Gn((k-1)*N*Nc+n*Nc+1);
                end
            end
        end
        err(i+1) = max(abs(It_solution(i+1, :) - It_fine_solution));
        if err(i+1) < It_err 
            break
        end
    end
    
    % Select the color and marker for the current curve.
    current_color = my_colors(mod(m-1,5)+1, :);
    current_marker = my_markers{mod(m-1,5)+1};
    
    % Plot the numerical error curve.
    semilogy(0:i, err(1:i+1), ...
        'Color', current_color, ...
        'Marker', current_marker, ...
        'MarkerFaceColor', 'w', ...
        'LineStyle', '-', ...
        'LineWidth', 1.5, ...
        'DisplayName', ['K = ' num2str(K)]);
    
    % Plot the theoretical reference slope when it is contractive.
    if gamma < 1
        iters = 0:i;
        theory_line = err(1) * (gamma .^ iters);
        
        % Plot the numerical error curve.
        semilogy(iters, theory_line, ...
            'Color', current_color, ...
            'LineStyle', '--', ...
            'LineWidth', 1.0, ...
            'HandleVisibility', 'off'); 
    end
end

% Format the figure.
grid on; grid minor; box on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlabel('Iteration number $k$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('Max Error $E_{k}$', 'Interpreter', 'latex', 'FontSize', 14);
%title(['Convergence w.r.t Delay Intervals $K$ ($N=' num2str(N) ', J=' num2str(Nf) '$)'], 'Interpreter', 'latex', 'FontSize', 14);
legend('Location', 'best', 'Interpreter', 'latex', 'FontSize', 18);
set(gca, 'YScale', 'log');
set(gca,'FontName','Times New Roman','FontSize',18);
set(gcf,'Units','centimeters','Position',[5 5 16 13]);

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

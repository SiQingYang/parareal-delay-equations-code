%% Theoretical speedup plots (no file saving) -- theta2 curves
clear; close all; clc;

% Model A + linear comm split:
%   C_comm = theta1*K*N*C_c + theta2*K*C_f,  and C_f = J*C_c
% ==> S(J,N,k;theta1,theta2) = NJ / ( N + k*((1+theta1)N + (1+theta2)J) )
S = @(J,N,k,theta1,theta2) (N.*J) ./ ( N + k.*( (1+theta1).*N + (1+theta2).*J ) );

% -------- Fix theta1 (baseline comm, delay-independent) --------
theta1 = 0.05;   % you can adjust, e.g., 0.01 or 0.02

% -------- Choose theta2 set (delay-induced overhead) --------
theta2s = [0, 0.3, 0.6, 0.9];

% LaTeX-safe legend labels
theta2Labels = arrayfun(@(x) sprintf('$\\theta_2=%.3g$', x), theta2s, 'UniformOutput', false);

% Line styles / markers to distinguish curves (no manual colors needed)
styles  = {'-','--',':','-.'};
markers = {'o','s','^','d'};

% Legend appearance (bigger)
legendFontSize = 20;

%% (1) Speedup vs J (curves: theta2)
N_fix = 100;
k_fix = 5;
Jvals = 20:20:1500;

figure('Name','Speedup vs J','Color','w');
hold on; grid on; box on;

for i = 1:numel(theta2s)
    y = S(Jvals, N_fix, k_fix, theta1, theta2s(i));
    plot(Jvals, y, ...
        'LineStyle', styles{mod(i-1,numel(styles))+1}, ...
        'Marker', markers{mod(i-1,numel(markers))+1}, ...
        'MarkerIndices', 1:20:numel(Jvals), ...
        'LineWidth', 1.8, 'MarkerSize', 5);
end

xlabel('$J$','Interpreter','latex');
ylabel('speedup $S$','Interpreter','latex');
%title(sprintf('Predicted speedup vs $J$ (fixed $N=%d$, $k=%d$, $\\theta_1=%.3g$)', ...
%    N_fix, k_fix, theta1), 'Interpreter','latex');

lgd = legend(theta2Labels, 'Interpreter','latex', 'Location','southeast');
lgd.FontSize = legendFontSize;
lgd.Box = 'on';

set(gca,'FontName','Times New Roman','FontSize',20);

%% (2) Speedup vs N (curves: theta2)
J_fix = 100;
k_fix2 = 5;
Nvals = 20:20:1500;

figure('Name','Speedup vs N','Color','w');
hold on; grid on; box on;

for i = 1:numel(theta2s)
    y = S(J_fix, Nvals, k_fix2, theta1, theta2s(i));
    plot(Nvals, y, ...
        'LineStyle', styles{mod(i-1,numel(styles))+1}, ...
        'Marker', markers{mod(i-1,numel(markers))+1}, ...
        'MarkerIndices', 1:20:numel(Nvals), ...
        'LineWidth', 1.8, 'MarkerSize', 5);
end

xlabel('$N$','Interpreter','latex');
ylabel('speedup $S$','Interpreter','latex');
%title(sprintf('Predicted speedup vs $N$ (fixed $J=%d$, $k=%d$, $\\theta_1=%.3g$)', ...
%    J_fix, k_fix2, theta1), 'Interpreter','latex');

lgd = legend(theta2Labels, 'Interpreter','latex', 'Location','southeast');
lgd.FontSize = legendFontSize;
lgd.Box = 'on';

set(gca,'FontName','Times New Roman','FontSize',20);

%% (3) Speedup vs k (curves: theta2)
J_fix3 = 100;
N_fix3 = 100;
kvals = 1:1:15;

figure('Name','Speedup vs k','Color','w');
hold on; grid on; box on;

for i = 1:numel(theta2s)
    y = S(J_fix3, N_fix3, kvals, theta1, theta2s(i));
    plot(kvals, y, ...
        'LineStyle', styles{mod(i-1,numel(styles))+1}, ...
        'Marker', markers{mod(i-1,numel(markers))+1}, ...
        'LineWidth', 1.8, 'MarkerSize', 6);
end

xlabel('$k$','Interpreter','latex');
ylabel('speedup $S$','Interpreter','latex');
%title(sprintf('Predicted speedup vs $k$ (fixed $J=%d$, $N=%d$, $\\theta_1=%.3g$)', ...
%    J_fix3, N_fix3, theta1), 'Interpreter','latex');

lgd = legend(theta2Labels, 'Interpreter','latex', 'Location','northeast');
lgd.FontSize = legendFontSize;
lgd.Box = 'on';

set(gca,'FontName','Times New Roman','FontSize',20);

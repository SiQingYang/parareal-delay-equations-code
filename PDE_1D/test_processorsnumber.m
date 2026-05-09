clear
clc

% Set model parameters.
% Model equation with a delayed term.
%U(x,t)=fun_psi(x,t), t=<0
% History and boundary data used in the numerical experiment.

% Set model parameters.
% Parareal update: u_{n+1}^{k+1}=G(u_n^{k+1})+F(u_n^k)-G(u_n^k).
% The fine-minus-coarse correction can be evaluated independently over coarse subintervals.
% The new coarse propagation is evaluated sequentially in the Parareal correction.

lambda=2; % equation coefficient
p=4; % coefficient of the delayed term
K=5; % number of delay intervals
tau=2; % delay length
% Time interval is [0, K*tau].

xl=0;xr=1; % spatial domain
Nx=50;hx=(xr-xl)/Nx; % number of spatial subintervals and mesh size
X=(xl:hx:xr)';

NN=[50,60,70,80,90]; % tested values of N
It_max=25; % maximum number of Parareal iterations
It_err=10^(-16); % stopping tolerance for the iteration error

Nc=1; % number of coarse solver steps in one coarse interval
Nf=100; % fine-grid refinement factor


[KK,M]=slove_martix(xl,hx,Nx); % assemble stiffness and mass matrices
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

for m=1:5
    N=NN(m);
    It_solution=zeros(It_max+1,N*K+1,Nx+1); % storage for Parareal iterates
% Initialize the zeroth Parareal iterate with the coarse propagator.
for k=1:K
    if k==1
        His=solver(0, fun_psi((xl:hx:xr)',0),tau,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc):tau/(N*Nc):0)',Nc*N,lambda,p,KK,M);
        It_solution(1,1:N+1,:)=His(1:Nc:end,:);
    else
        His=solver((k-1)*tau, It_solution(1,(k-1)*N+1,:),tau,xl,xr,hx,His(2:end,:),Nc*N,lambda,p,KK,M);
        It_solution(1,(k-1)*N+1:k*N+1,:)=His(1:Nc:end,:);
    end
end
for i=1:It_max
It_solution(i+1,1,:)=fun_psi((xl:hx:xr)',0); % fixed initial value for each Parareal iteration
end
It_fine_solution=fine_solver(0,tau,K,xl,xr,hx,Nf*N,lambda,p,KK,M); % serial fine-grid reference solution
It_fine_solution=It_fine_solution(N*Nf+1:Nf:end,:); % sample the fine solution at coarse-grid points

Fn=zeros(N*Nf*K+1,Nx+1);
Gn=zeros(N*Nc*K+1,Nx+1);
Gn1=zeros(N*Nc*K+1,Nx+1);
Err(1)=max(max(abs(squeeze(It_solution(1,:,:))-It_fine_solution)));
%% Main computation loop
for i=1:It_max % Parareal iteration loop
    for k=1:K % loop over delay intervals
        Nkf=(k-1)*N*Nf+1; Nkc=(k-1)*N*Nc+1;
        for n=1:N % loop over coarse subintervals in one delay interval
            if k==1
                % Use history data for the first delay interval.
                Fn(Nkf+(n-1)*Nf:Nkf+n*Nf,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nf)+(n-1)*tau/N:tau/(N*Nf):-tau+n*tau/N+10^-15)',Nf,lambda,p,KK,M);
                Gn(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-15)',Nc,lambda,p,KK,M);
                Gn1(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-15)',Nc,lambda,p,KK,M);
                It_solution(i+1,(k-1)*N+n+1,:)=Gn1((k-1)*N*Nc+n*Nc+1,:)+Fn((k-1)*N*Nf+n*Nf+1,:)-Gn((k-1)*N*Nc+n*Nc+1,:);
            else
                % Use delayed data from the previous delay interval.
                Fn(Nkf+(n-1)*Nf:Nkf+n*Nf,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, Fn((k-2)*N*Nf+(n-1)*Nf+2:(k-2)*N*Nf+n*Nf+1,:),Nf,lambda,p,KK,M);
                Gn(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, Gn((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1,:),Nc,lambda,p,KK,M);
                Gn1(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n,:),tau/N,xl,xr,hx, Gn1((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1,:),Nc,lambda,p,KK,M);
                It_solution(i+1,(k-1)*N+n+1,:)=Gn1((k-1)*N*Nc+n*Nc+1,:)+Fn((k-1)*N*Nf+n*Nf+1,:)-Gn((k-1)*N*Nc+n*Nc+1,:);
            end
        end
    end
     Err(i+1)=max(max(abs(squeeze(It_solution(i+1,:,:))-It_fine_solution)));
     if Err(i+1)<It_err % stopping criterion
        break
    end
end

% Select the color and marker for the current curve.
    current_color = my_colors(mod(m-1,5)+1, :);
    current_marker = my_markers{mod(m-1,5)+1};
semilogy(0:i, Err(1:i+1), 'Color', current_color, ...
        'Marker', current_marker, ...
        'MarkerFaceColor', 'w', ...
        'LineStyle', '-', ...
        'LineWidth', 1.5, ...
        'DisplayName', ['N = ' num2str(N)])
hold on
end
%legend(sprintf('\tau=%d', TTau(1)), sprintf('\tau=%d', TTau(2)), sprintf('\tau=%d', TTau(3)), sprintf('\tau=%d', TTau(4)), sprintf('\tau=%d', TTau(5)));
legend(sprintf('N=%d', NN(1)), ...
       sprintf('N=%d', NN(2)), ...
       sprintf('N=%d', NN(3)), ...
       sprintf('N=%d', NN(4)), ...
       sprintf('N=%d', NN(5)));
xlabel('Number of iterations')
ylabel('Max error')

% Format the figure.
grid on; grid minor; box on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlabel('Iteration number $k$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Max Error $E_{k}$', 'Interpreter', 'latex', 'FontSize', 20);
%title(['Convergence w.r.t Delay Intervals $K$ ($N=' num2str(N) ', J=' num2str(Nf) '$)'], 'Interpreter', 'latex', 'FontSize', 14);
legend('Location', 'best', 'Interpreter', 'latex', 'FontSize', 20);
set(gca, 'YScale', 'log');
set(gcf,'Units','centimeters','Position',[5 5 16 13]);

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

lambda=1; % equation coefficient
p=2; % coefficient of the delayed term
K=5; % number of delay intervals
tau=2; % delay length
% Time interval is [0, K*tau].

xl=0;xr=1; % spatial domain
Nx=20;hx=(xr-xl)/Nx; % number of spatial subintervals and mesh size
X=(xl:hx:xr)';

NN=[100,150,200]; % tested values of N
It_max=30; % maximum number of Parareal iterations
It_err=10^(-5); % stopping tolerance for the iteration error

Nc=1; % number of coarse solver steps in one coarse interval
NNf=[80,100,120]; % tested fine-grid refinement factors


[KK,M,Pb]=slove_martix(xr,xr,Nx); % assemble stiffness and mass matrices
boundary_nodes=generate_2D_element_boundarynodes(Nx,Nx,[-1,-1,-1,-1],201); % Dirichlet boundary nodes

Kiters=zeros(3,3);
for jj=1:length(NN)
    N=NN(jj);
for m=1:length(NNf)
    Nf=NNf(m);
    It_solution=zeros(It_max+1,N*K+1,(Nx+1)^2); % storage for Parareal iterates
% Initialize the zeroth Parareal iterate with the coarse propagator.
for k=1:K
    if k==1
        His=solver(0, fun_psi(X,0),tau,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc):tau/(N*Nc):0)',Nc*N,lambda,p,KK,M,Pb,boundary_nodes);
        It_solution(1,1:N+1,:)=His(1:Nc:end,:);
    else
        His=solver((k-1)*tau, It_solution(1,(k-1)*N+1,:),tau,xl,xr,hx,His(2:end,:),Nc*N,lambda,p,KK,M,Pb,boundary_nodes);
        It_solution(1,(k-1)*N+1:k*N+1,:)=His(1:Nc:end,:);
    end
end
for i=1:It_max
It_solution(i+1,1,:)=fun_psi((xl:hx:xr)',0); % fixed initial value for each Parareal iteration
end
Fn=zeros(N*Nf*K+1,(Nx+1)^2);
Gn=zeros(N*Nc*K+1,(Nx+1)^2);
Gn1=zeros(N*Nc*K+1,(Nx+1)^2);
Err=zeros(It_max+1,1); % stopping error between successive Parareal iterates
%% Main computation loop
for i=1:It_max % Parareal iteration loop
    for k=1:K % loop over delay intervals
        Nkf=(k-1)*N*Nf+1; Nkc=(k-1)*N*Nc+1;
        for n=1:N % loop over coarse subintervals in one delay interval
            if k==1
                % Use history data for the first delay interval.
                Fn(Nkf+(n-1)*Nf:Nkf+n*Nf,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nf)+(n-1)*tau/N:tau/(N*Nf):-tau+n*tau/N+10^-15)',Nf,lambda,p,KK,M,Pb,boundary_nodes);
                Gn(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-15)',Nc,lambda,p,KK,M,Pb,boundary_nodes);
                Gn1(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n,:),tau/N,xl,xr,hx, fun_psi(X,-tau+tau/(N*Nc)+(n-1)*tau/N:tau/(N*Nc):-tau+n*tau/N+10^-15)',Nc,lambda,p,KK,M,Pb,boundary_nodes);
                It_solution(i+1,(k-1)*N+n+1,:)=Gn1((k-1)*N*Nc+n*Nc+1,:)+Fn((k-1)*N*Nf+n*Nf+1,:)-Gn((k-1)*N*Nc+n*Nc+1,:);
            else
                % Use delayed data from the previous delay interval.
                Fn(Nkf+(n-1)*Nf:Nkf+n*Nf,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, Fn((k-2)*N*Nf+(n-1)*Nf+2:(k-2)*N*Nf+n*Nf+1,:),Nf,lambda,p,KK,M,Pb,boundary_nodes);
                Gn(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i,(k-1)*N+n,:),tau/N,xl,xr,hx, Gn((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1,:),Nc,lambda,p,KK,M,Pb,boundary_nodes);
                Gn1(Nkc+(n-1)*Nc:Nkc+n*Nc,:)=solver((k-1)*tau+(n-1)*tau/N, It_solution(i+1,(k-1)*N+n,:),tau/N,xl,xr,hx, Gn1((k-2)*N*Nc+(n-1)*Nc+2:(k-2)*N*Nc+n*Nc+1,:),Nc,lambda,p,KK,M,Pb,boundary_nodes);
                It_solution(i+1,(k-1)*N+n+1,:)=Gn1((k-1)*N*Nc+n*Nc+1,:)+Fn((k-1)*N*Nf+n*Nf+1,:)-Gn((k-1)*N*Nc+n*Nc+1,:);
            end
        end
    end
     Err(i+1)=max(max(abs(squeeze(It_solution(i+1,:,:))-squeeze(It_solution(i,:,:)) )));
     if Err(i+1)<It_err % stopping criterion
        break
    end
end
Kiters(jj,m)=i;
end
end


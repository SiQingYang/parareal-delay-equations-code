clear
clc

% This script produces the timing and model-predicted speedup data used in
% Table 5.2 of the manuscript for the two-dimensional delay diffusion
% equation.
%
% The script measures the average costs of one coarse propagator evaluation
% and one fine propagator evaluation. These measured costs are denoted by
% C_c and C_f in the manuscript. The cost ratio rho=C_f/C_c and the
% observed Parareal iteration count k are then used in the speedup model.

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
It_err=10^(-18); % stopping tolerance for the iteration error

Nc=1; % number of coarse solver steps in one coarse interval
NNf=[80,100,120]; % tested fine-grid refinement factors


[KK,M,Pb]=slove_martix(xr,xr,Nx); % assemble stiffness and mass matrices
boundary_nodes=generate_2D_element_boundarynodes(Nx,Nx,[-1,-1,-1,-1],201); % Dirichlet boundary nodes


% ttc(m,j): measured coarse propagator cost C_c for NN(m), NNf(j).
% ttf(m,j): measured fine propagator cost C_f for NN(m), NNf(j).
ttc=zeros(3,3);
ttf=zeros(3,3);
for m=1:length(NN)
    N=NN(m);
    for j=1:length(NNf)
        Nf=NNf(j);
        tc=zeros(100,1);tf=zeros(100,1);
        for i=1:100 % repetitions used to compute an average runtime
            % Random vectors with matching dimensions are used only for
            % timing the propagator calls.
            U0=rand(1,(Nx+1)^2);
            Hisc=rand(Nc,(Nx+1)^2);
            Hisf=rand(Nf,(Nx+1)^2);
            % Measure the cost of one coarse propagator evaluation.
            tic
            solver(0, U0,tau/N,xl,xr,hx, Hisc,Nc,lambda,p,KK,M,Pb,boundary_nodes);
            tc(i)=toc;
            % Measure the cost of one fine propagator evaluation.
            tic
            solver(0, U0,tau/N,xl,xr,hx, Hisf,Nf,lambda,p,KK,M,Pb,boundary_nodes);
            tf(i)=toc;
        end
        % Store the averaged costs used as C_c and C_f in Table 5.2.
        ttc(m,j)=mean(tc(11:end));
        ttf(m,j)=mean(tf(11:end));
    end
end

% Cost ratio rho=C_f/C_c.
pho=ttf./ttc;

% Observed Parareal iteration numbers used in Table 5.2. Each entry ks(m,j)
% is the measured number of iterations needed to reach the tolerance
% epsilon for the corresponding pair NN(m), NNf(j). These values are not
% theoretical iteration counts.
ks=[6,6,6;5,5,5;5,5,5];

% Communication-overhead parameters used in the speedup model. theta1 is
% fixed, while theta2 varies to represent increasing delay-induced
% data-exchange overhead.
theta1=0.05; theta2s=[0,0.3,0.6,0.9];

% Scf(i,m,j): model-predicted speedup for theta2s(i), NN(m), and NNf(j).
Scf=zeros(4,3,3);
K=5;
for i=1:length(theta2s)
    theta2=theta2s(i);
for m=1:length(NN)
    N=NN(m);
    for j=1:length(NNf)
        Nf=NNf(j);
        k=ks(m,j);
        % Linear communication-overhead model:
        % C_comm = theta1*K*N*C_c + theta2*K*C_f.
        Tc=(theta1*K*N*ttc(m,j)+theta2*K*ttf(m,j));
        % Model-predicted speedup reported in Table 5.2.
        Scf(i,m,j)=(K*N*ttf(m,j))/(K*N*ttc(m,j)+ k*(K*N*ttc(m,j)+K*ttf(m,j)+Tc) );
    end
end
end

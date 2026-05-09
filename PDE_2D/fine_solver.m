% Local helper functions.
function result = fine_solver(t0,tau,K,xl,xr,hx,Nf,lambda,p,KK,M,Pb,boundary_nodes)
    fine_ht=tau/Nf;
    Nx=(xr-xl)/hx;
     u_fine = zeros( (K+1)*Nf+1,(Nx+1)^2);
    u_fine(1:Nf+1,:) = fun_psi((xl:hx:xr)',-tau:fine_ht:0)';
    for n = 1:K*Nf
        AA=M/fine_ht+lambda*KK;
        F=( u_fine(n+Nf,:)/fine_ht+fun_f(xl:hx:xr,xl:hx:xr,t0+n*fine_ht)'+p*u_fine(n+1,:) )*M;
        [AA,F]=traet_boundary_nodes(boundary_nodes,Pb,AA,F);
        u_fine(n+1+Nf,:)=AA\F';
    end
result=u_fine;
  

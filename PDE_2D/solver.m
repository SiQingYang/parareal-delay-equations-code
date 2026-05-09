function result = solver(t0, u0, dt,xl,xr,hx,u_his,Nc,lambda,p,KK,M,Pb,boundary_nodes)
    coarse_ht=dt/Nc;
    Nx=(xr-xl)/hx;
     u_coarse = zeros( Nc+1,(Nx+1)^2);
    u_coarse(1,:) = u0;
    for n = 1:Nc
        AA=M/coarse_ht+lambda*KK;
        F=( u_coarse(n,:)/coarse_ht+fun_f(xl:hx:xr,xl:hx:xr,t0+n*coarse_ht)'+p*u_his(n,:) )*M;
        [AA,F]=traet_boundary_nodes(boundary_nodes,Pb,AA,F);
        u_coarse(n+1,:)=AA\F';
    end
result=u_coarse;

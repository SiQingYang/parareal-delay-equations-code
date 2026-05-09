function result = solver(t0, u0, dt,xl,xr,hx,u_his,Nc,lambda,p,KK,M)
    coarse_ht=dt/Nc;
    Nx=(xr-xl)/hx;
     u_coarse = zeros( Nc+1,Nx+1);
    u_coarse(1,:) = u0;
    for n = 1:Nc
        AA=M/coarse_ht+lambda*KK;
        F=( u_coarse(n,:)/coarse_ht+fun_f(xl:hx:xr,t0+n*coarse_ht)+p*u_his(n,:) )*M;
        AA(1,:)=0;AA(end,:)=0; AA(1,1)=1;AA(end,end)=1;
        F(1)=0;F(end)=0;
        u_coarse(n+1,:)=AA\F';
    end
result=u_coarse;

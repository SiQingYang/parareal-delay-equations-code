function [P,T]=generate_2D_PT(N1,N2,left,right,bottom,top)
n=(N1+1)*(N2+1);
h1=(right-left)/N1; % mesh size in the x-direction
h2=(top-bottom)/N2;
P=zeros(2,(N1+1)*(N2+1));
for i=0:n-1
    cn=floor(i/(N2+1));
    rn=rem(i,(N2+1));
    x=left+(cn)*h1;
    y=bottom+(rn)*h2;
    P(:,i+1)=[x,y];
end
T=zeros(3,2*N1*N2);
for k=0:2*N1*N2-1
    ce=floor(k/(2*N2))+1;
    re=rem(k,(2*N2))+1;
    if ce<N1+1 && re<N2+1
    k1=(ce-1)*2*N2+2*re-1;
    j1=(ce-1)*(N2+1)+re;j2=(ce)*(N2+1)+re;j3=(ce-1)*(N2+1)+re+1;
    T(:,k1)=[j1,j2,j3];
    k2=(ce-1)*2*N2+2*re;
    j1=(ce-1)*(N2+1)+re+1;j2=(ce)*(N2+1)+re;j3=(ce)*(N2+1)+re+1;
    T(:,k2)=[j1,j2,j3];
    end
end

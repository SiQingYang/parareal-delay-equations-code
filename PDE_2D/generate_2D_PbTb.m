function [P,T]=generate_2D_PbTb(N1,N2,left,right,bottom,top)
n=(2*N1+1)*(2*N2+1);
h1=(right-left)/(2*N1); % mesh size in the x-direction
h2=(top-bottom)/(2*N2);
P=zeros(2,n);
for i=0:n-1
    cn=floor(i/(2*N2+1));
    rn=rem(i,(2*N2+1));
    x=left+(cn)*h1;
    y=bottom+(rn)*h2;
    P(:,i+1)=[x,y];
end
T=zeros(6,2*N1*N2);
for k=0:2*N1*N2-1
    ce=floor(k/(2*N2))+1;
    re=rem(k,(2*N2))+1;
    if ce<N1+1 && re<N2+1
    k1=(ce-1)*2*N2+2*re-1;
    j1=(ce-1)*(2*2*N2+2)+2*re-1;j2=(ce)*(2*2*N2+2)+2*re-1;j3=(ce-1)*(2*2*N2+2)+2*re-1+2;
    j4=(2*ce-1)*(2*N2+1)+2*re-1;j5=(2*ce-1)*(2*N2+1)+2*re-1+1;j6=(ce-1)*(2*2*N2+2)+2*re-1+1;
    T(:,k1)=[j1,j2,j3,j4,j5,j6];
    k2=(ce-1)*2*N2+2*re;
    j1=(ce-1)*(2*2*N2+2)+2*re-1+2;j2=(ce)*(2*2*N2+2)+2*re-1;j3=(ce)*(2*2*N2+2)+2*re-1+2;
    j4=(2*ce-1)*(2*N2+1)+2*re-1+1;j5=(ce)*(2*2*N2+2)+2*re-1+1;j6=(2*ce-1)*(2*N2+1)+2*re-1+2;
    T(:,k2)=[j1,j2,j3,j4,j5,j6];
    end
end

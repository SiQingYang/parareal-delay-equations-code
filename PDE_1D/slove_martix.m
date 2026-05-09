function [K,M]=slove_martix(xl,hx,nx)
h=hx;
p=xl+(0:1:nx)'*hx;% grid nodes
np=length(p);
% Assemble the one-dimensional finite-element matrices.
elem(1:np-1,1)=1:np-1;elem(1:np-1,2)=2:np;
boundary=[1;np];
Elem=struct('node',p,'elem',elem,'boundary',boundary);
B=[-1,1]/h;
e=zeros(2,2,np-1);ee=zeros(2,2,np-1);
for i=1:np-1
    e(:,:,i)=h*(B')*B;
    ee(:,:,i)=h*[1/3,1/6;1/6,1/3];
end
K=zeros(np,np);M=zeros(np,np);
for j=1:np-1
    K(elem(j,:),elem(j,:))=K(elem(j,:),elem(j,:))+e(:,:,j);
    M(elem(j,:),elem(j,:))=M(elem(j,:),elem(j,:))+ee(:,:,j);
end

function [A,b]=traet_boundary_nodes(boundary_nodes,Pb_test,A,b)
nb=size(boundary_nodes);
nbn=nb(2);
for k=1:nbn
    i=boundary_nodes(2,k);
    A(i,:)=0;
    A(i,i)=1;
    b(i)=u_true(Pb_test(1,i),Pb_test(2,i));
end

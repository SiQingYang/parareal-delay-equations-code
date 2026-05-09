function [K,M,Pb_test]=slove_martix(x1,x2,nx)
basis_type_trial=201;basis_type_test=201; % element type: 201 for linear elements and 202 for quadratic elements
N1=nx;N2=nx;
left=0;right=x1;bottom=0;top=x2; % computational domain
[P,T]=generate_2D_PT(N1,N2,left,right,bottom,top); % generate the triangular finite-element mesh
%% Select finite-element bases
if basis_type_trial==201 
    Pb_trial=P;
    Tb_trial=T;
    number_of_loacal_basis_fun_trial=3; % number of local trial basis functions
elseif basis_type_trial==202
     [Pb_trial,Tb_trial]=generate_2D_PbTb(N1,N2,left,right,bottom,top);
number_of_loacal_basis_fun_trial=6; % number of local trial basis functions
end
if basis_type_test==201
    Pb_test=P;
    Tb_test=T;
    number_of_loacal_basis_fun_test=3;
elseif basis_type_test==202
    [Pb_test,Tb_test]=generate_2D_PbTb(N1,N2,left,right,bottom,top);
    number_of_loacal_basis_fun_test=6;
end
H1=size(Pb_trial);H2=size(Pb_test);
matrix_size=[H2(2),H1(2)]; % matrix dimension
number_of_elements=size(T,2); % number of triangular elements

%% Assemble stiffness and mass matrices
A1=assemble_martix_2D(@function_c,matrix_size,number_of_elements,P,T,Tb_trial,Tb_test,number_of_loacal_basis_fun_trial,number_of_loacal_basis_fun_test,basis_type_trial,1,0,basis_type_test,1,0);
A4=assemble_martix_2D(@function_c,matrix_size,number_of_elements,P,T,Tb_trial,Tb_test,number_of_loacal_basis_fun_trial,number_of_loacal_basis_fun_test,basis_type_trial,0,1,basis_type_test,0,1);
K=A1+A4;
M=assemble_martix_2D(@function_c,matrix_size,number_of_elements,P,T,Tb_trial,Tb_test,number_of_loacal_basis_fun_trial,number_of_loacal_basis_fun_test,basis_type_trial,0,0,basis_type_test,0,0);

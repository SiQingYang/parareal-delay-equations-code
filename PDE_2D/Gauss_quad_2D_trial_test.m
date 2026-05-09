function int_value=Gauss_quad_2D_trial_test(coe_fun,Gauss_weights,Gauss_nodes,vertices,basis_type_trial,basis_index_trial,basis_der_trial_x,basis_der_trial_y,basis_type_test,basis_index_test,basis_der_test_x,basis_der_test_y)
% Evaluate the local finite-element quadrature.
Gpn=length(Gauss_weights);
int_value=0;
Gauss_nodes=Gauss_nodes';
for k=1:Gpn
    int_value=int_value+Gauss_weights(k)*coe_fun(Gauss_nodes(1,k),Gauss_nodes(2,k))*local_basis_2D(Gauss_nodes(1,k),Gauss_nodes(2,k),vertices,basis_type_trial,basis_index_trial,basis_der_trial_x,basis_der_trial_y)*local_basis_2D(Gauss_nodes(1,k),Gauss_nodes(2,k),vertices,basis_type_test,basis_index_test,basis_der_test_x,basis_der_test_y);
    %feval;
end

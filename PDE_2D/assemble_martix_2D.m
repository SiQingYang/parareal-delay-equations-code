function A=assemble_martix_2D(coe_fun,matrix_size,number_of_elements,P,T,Tb_trial,Tb_test,number_of_loacal_basis_fun_trial,number_of_loacal_basis_fun_test,basis_type_trial,basis_der_trial_x,basis_der_trial_y,basis_type_test,basis_der_test_x,basis_der_test_y)

A=sparse(matrix_size(1),matrix_size(2));

for n=1:number_of_elements
    vertices=P(:,T(:,n));
    [Gauss_coefficient_reference_triangle,Gauss_point_reference_triangle]=generate_Gauss_reference_triangle(9);
    [Gauss_weights,Gauss_nodes]=generate_Gauss_local_triangle(Gauss_coefficient_reference_triangle,Gauss_point_reference_triangle,vertices);
    %%[Gauss_weights,Gauss_nodes]=generate_Gauss_local(vetrices,Gauss_type);
    for alpha=1:number_of_loacal_basis_fun_trial
        for beta=1:number_of_loacal_basis_fun_test
            int_value=Gauss_quad_2D_trial_test(coe_fun,Gauss_weights,Gauss_nodes,vertices,basis_type_trial,alpha,basis_der_trial_x,basis_der_trial_y,basis_type_test,beta,basis_der_test_x,basis_der_test_y);
            %S(beta,alpha)=int_value;
            i=Tb_test(beta,n);
            j=Tb_trial(alpha,n);
            A(i,j)=A(i,j)+int_value;
        end
    end
end

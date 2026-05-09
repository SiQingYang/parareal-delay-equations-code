function boundarynodes=generate_2D_element_boundarynodes(N1,N2,boundary_type,type)
if type==201
else
    N1=2*N1;
    N2=2*N2;
end
boundarynodes=zeros(2,2*N1+2*N2);
i=1;
for cn1=1:N1
    rn1=1;
    boundarynodes(1,i)=boundary_type(1);
    boundarynodes(2,i)=(cn1-1)*(N2+1)+rn1;
    i=i+1;
end
for rn2=1:N2
    cn2=N1;
    boundarynodes(1,i)=boundary_type(2);
    boundarynodes(2,i)=cn2*(N2+1)+rn2;
    i=i+1;
end
for c3=1:N1
    cn3=N1-c3+1;
    rn3=N2;
    boundarynodes(1,i)=boundary_type(3);
    boundarynodes(2,i)=cn3*(N2+1)+rn3+1;
    i=i+1;
end
for r4=1:N2
    rn4=N2-r4+1;
    cn4=1;
    boundarynodes(1,i)=boundary_type(4);
    boundarynodes(2,i)=(cn4-1)*(N2+1)+rn4+1;
    i=i+1;
end

% Local helper functions.
function result = fun_psi(x,t)
    result = cos(x)*sin(x');  
    result=reshape(result,length(x)^2,1);
    result=result.*t;

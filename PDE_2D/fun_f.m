function result=fun_f(x,y,t)
result=sin(2*pi*x')*cos(2*pi*y)*exp(-t/5)*t+x'*y;
result=reshape(result,length(x)^2,1);

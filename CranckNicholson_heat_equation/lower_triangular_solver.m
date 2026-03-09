function [X0] = lower_triangular_solver(C,d)
n=length(d);
 X0 = zeros(n,1);

 X0(1, 1)=d(1)/C(1,1);
 for i=2:n
    S=d(i);
 for j=1:i-1
       S=S-C(i,j)*X0(j);
    endfor
    X0(i, 1)=S/C(i,i);
endfor
endfunction

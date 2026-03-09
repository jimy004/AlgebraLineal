function [X0]=Forwardsubs(A,b)
 [n,m]=size(b);
 X0(1,1)=b(1,1)/A(1,1);
 for i=2:1:n
    S=b(i,1);
    for j=1:i-1
       S=S-A(i,j)*X0(j,1);
    endfor
    X0(i,1)=S/A(i,i);
 endfor
endfunction

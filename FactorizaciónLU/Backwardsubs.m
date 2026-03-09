function [X0]=Backwardsubs(A,b)
 [n,m]=size(b);
 X0(n,1)=b(n,1)/A(n,n);
 for i=n-1:-1:1
    S=b(i,1);
    for j=i+1:n
       S=S-A(i,j)*X0(j,1);
    endfor
    X0(i,1)=S/A(i,i);
 endfor
endfunction
